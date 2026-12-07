import pdb
import math
import re
import sys
import numpy as np
import xml.etree.ElementTree as ET
import time

from SBL.Params_base import *
from SBL.Clustering_tools import *
from SBL.SESC_solver_approx_BFGS import *
from SBL.SESC_solver_approx_grid import *
from SBL.SESC_solver_Clarke import *
from SBL.Projection_median import *

from SBL.Params_base import *

def counter_to_xml(data: Counter, root_tag):
    root = ET.Element(root_tag)
    for key, value in data.items():
        # Handle different key types
        if hasattr(key, "name"):   # Enum-like object
            tag = key.name
        else:
            tag = str(key)

        # XML tag names cannot start with digits, so fix them
        if tag[0].isdigit():
            tag = f"mul_{tag}"

        child = ET.SubElement(root, tag)
        child.text = str(value)

    return ET.tostring(root, encoding="unicode", method="xml") + "\n"


def write_xml_nvp(out, nvp):
    msg = "<" + str(nvp[0]) + ">" + str(nvp[1]) + "</" + str(nvp[0]) + ">\n"
    out.write(msg)

# pair (name, vector) pair: nvp
def write_xml_nVp(out, nVp):

    out.write("<" + str(nVp[0]) + ">")
    vec = nVp[1]
    for i in range(0, len(vec)):
        out.write( str(vec[i]) )
        if i<len(vec)-1:
            out.write(", ")
    out.write("</" + str(nVp[0]) + ">\n")

def center_certifier(data, eta, center):
    n,d = data.shape

    sigma2 = 0
    for i in range(n):
        sigma2 += np.linalg.norm(data[i]-center)**2
    sigma2 = sigma2 / (n - 1) # variance estimator

    res=0
    for i in range(n):
        res += max(0, np.linalg.norm(data[i]-center)**2 - eta*sigma2)
    return res

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical,SESC_model::Params_run_SESC,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################



class Params_run_SESC(Params_base, Params_zero):

    def __init__(self, ioi_tuple: IOI_tuple, eta, options):
       # set manually the options for IO and interaction
        Params_base.__init__(self, ioi_tuple)

        # set automatically the options for the AF analysis application
        needed = ["m_trajectory", "m_scan_cells", "m_random_init", "m_bfgs"]
        defaults = [False, False, False, "LBFGS"]
        params_defaults = dict(zip(needed, defaults))
        Params_zero.configure(self, params_defaults, **vars(options))

        self.m_n = None
        self.m_d = None

        # SC
        self.m_sesc_mu = 1
        self.m_sesc_eta = eta
        self.m_rd_index = 0
        # self.m_sesc_bic = None

        # SESC
        self.m_pca_explained_var = -1

        # grid

        self.m_grid_num_pts = None

        # millesecond mod 1000 of the time when the randinit is called
        self.time_ms3 = 0

        self.m_rd_index = 0
    def set_rd_index(self, rd_index):
        self.m_rd_index = rd_index

    def set_time_ms(self, time_ms):
        self.time_ms3 = time_ms % 1000

    def get_rd_index(self):
        return self.m_rd_index

    def set_rd_index(self, i):
        self.m_rd_index = i

    def get_params_signature(self):
            return "-sescmu%.2f-sesceta%.2f--randinit%d" % (self.get_mu(), self.get_eta(), self.m_rd_index+1) #auparavant le dernier était self.time_ms3

    def get_BFGS_method(self):
        return self.m_bfgs

    def get_scan_cells(self):
        return self.m_scan_cells
    def set_shape(self, n,d):
        self.m_n = n
        self.m_d = d
    def get_shape(self):
        return (self.m_n, self.m_d)

    def get_mu(self):
        return self.m_sesc_mu
    def get_eta(self):
        return self.m_sesc_eta
    def get_pca_explained_var(self):
        return self.m_pca_explained_var
    def set_params_SESC_grid(self, num_pts):
        self.m_grid_num_pts = num_pts
    def get_grid_num_pts(self):
        return self.m_grid_num_pts

    # def set_params_SESC(self, sesc_mu=0.3, sesc_sigma=0.9, scan_cells=False): # , sesc_bic=False):
    #     self.m_sesc_mu = sesc_mu
    #     self.m_sesc_eta = sesc_sigma
    #     self.m_scan_cells = scan_cells

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical,SESC_model::SESC_model,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################


class SESC_stats(Params_IOI):

    def __init__(self, ioi_tuple: IOI_tuple):
        super().__init__(ioi_tuple)

        #super().__init__(fpath)
        # self.m_sesc_dim = None

        self.m_n = None
        self.m_d = None
        self.m_stats_bfgs = None
        self.m_stats_exact = None
        self.m_stats_approx = None

        self.m_outliers_COM_cost = None
        self.m_outliers_COM_num = None

        self.m_projection_plot_ofpath = None

        self.m_rd_index = 0

    def get_outliers_COM_ave_cost(self):
        return self.m_outliers_COM_cost / self.m_outliers_COM_num
    def set_outliers_num_cost(self, n, cost):
        self.m_outliers_COM_num, self.m_outliers_COM_cost =n,cost

    def get_SESC_R2(self):
        assert(self.m_stats_exact is not None)
        return self.m_stats_exact.get_R2()

    def get_ofpath(self, run_signature, suffix):
        return self._get_ofpath(run_signature, suffix)

    def set_shape(self, n,d):
        self.m_n = n
        self.m_d = d
    def get_n(self):
        return self.m_n
    def get_d(self):
        return self.m_d
    def get_shape(self):
        return (self.m_n, self.m_d)

    # index of the random trajectory
    def set_rd_index(self, i):
        self.m_rd_index = i

    # stats PM
    def set_stats_PM(self, stats):
        self.m_stats_pm = stats

    # using BFGS
    def set_stats_bfgs(self, stats):
        self.m_stats_bfgs = stats
    def get_stats_bfgs(self):
        return self.m_stats_bfgs

    # Exact calculation
    def set_stats_exact(self, stats):
        self.m_stats_exact = stats
    def get_stats_exact(self):
        return self.m_stats_exact

    def get_value_exact(self):
        return self.m_stats_exact.get_value()
    def get_value_bfgs(self):
        return self.m_stats_bfgs.get_value()

    # Grid based calculation
    def set_stats_approx(self, stats):
        self.m_stats_approx = stats
    def get_stats_exact(self):
        return self.m_stats_approx

    def set_projection_plot_ofpath(self, fpath):
        self.m_projection_plot_ofpath = fpath
    def get_projection_plot_ofpath(self):
        return self.m_projection_plot_ofpath
    def get_projection_plot_ofname(self):
        return os.path.split(self.m_projection_plot_ofpath)[1]



    def dump_xml(self, params_run):

        ofpath = self.get_ofpath(params_run.get_params_signature(), r"-stats.xml")

        fp = open(ofpath, "w")
        fp.write("<statistics>\n")

        (n,d) = params_run.get_shape()

        write_xml_nvp(fp, ("fname", params_run.get_ifname_ns()))
        write_xml_nvp(fp, ("n", n))
        write_xml_nvp(fp, ("d", d))
        write_xml_nvp(fp, ("algo-xBFGS", params_run.get_BFGS_method().upper()))
        write_xml_nvp(fp, ("mu", params_run.get_mu()))
        write_xml_nvp(fp, ("eta", params_run.get_eta()))
        write_xml_nvp(fp, ("Exact-converged", self.m_stats_exact.has_converged()))
        write_xml_nvp(fp, ("Exact-sanity", self.m_stats_exact.is_sane()))
        write_xml_nvp(fp, ("Exact-value", self.m_stats_exact.get_value()))
        write_xml_nvp(fp, ("Exact-R2", self.m_stats_exact.get_R2()))

        write_xml_nvp(fp, ("Outlier-SESC-ave-cost", self.m_stats_exact.get_ave_outlier_cost()))
        write_xml_nvp(fp, ("Outlier-SESC-num", self.m_stats_exact.get_num_outliers()))

        write_xml_nvp(fp, ("Outlier-COM-ave-cost", self.get_outliers_COM_ave_cost()))
        write_xml_nvp(fp, ("Outlier-COM-num", self.m_outliers_COM_num))

        write_xml_nvp(fp, ("Exact-time", self.m_stats_exact.get_time()))

        write_xml_nvp(fp, ("xBFGS-value", self.m_stats_bfgs.get_value()))
        write_xml_nvp(fp, ("xBFGS-R2", self.m_stats_bfgs.get_R2()))
        write_xml_nvp(fp, ("xBFGS-time", self.m_stats_bfgs.get_time()))

        write_xml_nvp(fp, ("Ratio-values-exact-xBFGS", self.m_stats_exact.get_value()/self.m_stats_bfgs.get_value()))
        write_xml_nvp(fp, ("Ratio-time-exact-xBFGS", self.m_stats_exact.get_time()/self.m_stats_bfgs.get_time()))

        opt_exact = self.m_stats_exact.get_center()
        opt_bfgs = self.m_stats_bfgs.get_center()
        pm = self.m_stats_pm.get_projection_median()

        distance = np.linalg.norm(opt_exact - opt_bfgs)
        write_xml_nvp(fp, ("Distance-exact-xBFGS", distance))

        distance = np.linalg.norm(opt_exact - pm)
        write_xml_nvp(fp, ("Distance-exact-PM", distance))

        fp.write( counter_to_xml(self.m_stats_exact.get_traj_counts(), "traj-segments") )
        if  self.m_stats_exact.get_cells_multiplicity_counts() is not None:
            fp.write( counter_to_xml( self.m_stats_exact.get_cells_multiplicity_counts(), "cells-multiplicities") )

            max_multiplicity = max( self.m_stats_exact.get_cells_multiplicity_counts().keys() )
            write_xml_nvp(fp, ("max-multiplicity", max_multiplicity) )

        fp.write("</statistics>\n")
        return ofpath


# SESC model
#i################################################################################
#i################################################################################
##\sbl_add_package_main_class{Cluster_ksubspace, SBL::Cluster_ksubspace::SESC_model ,
##  Long: Class implementing the spherical cluster model
##  Short: Class implementing the spherical cluster model
##
## }
#i################################################################################

class Spherical_outlier_detector:
    @staticmethod
    def count_outliers_wrt_com(data, eta):
        # c = data.mean(axis=0)
        # # Euclidean distances to the center
        # dists = np.linalg.norm(data - c, axis=1)
        # # radius = eta * std of distances
        # R = eta * dists.std()
        # # count how many points are outside the sphere
        # count = np.sum(dists > R)
        # return count

        # center of mass
        c = data.mean(axis=0)
        # Euclidean distances
        dists = np.linalg.norm(data - c, axis=1)

        # radius. NB: compuation is not R = eta * dists.std()
        #R2 = eta * np.sqrt(np.sum(np.linalg.norm(data - c, axis=1)**2) / (len(data) - 1))
        R2 = eta * np.linalg.norm(data - c) / np.sqrt(len(data) - 1) # nb: Frobenius norm

        # mask of outliers
        mask_out = dists > math.sqrt(R2)
        # compute power distances for outliers only:
        # π(x_i) = ||x_i - c||^2 - R^2
        power_distances = dists[mask_out]**2 - R2
        # sum of power distances of outliers
        total_power = power_distances.sum()
        # number of outliers
        count = mask_out.sum()
        return count, total_power

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical,SBL::SESC_model::SESC_model,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################
class SESC_model:

    @staticmethod
    def analysis_SESC_PCA(data, params_run):
        # removed while working on the SC model
        #pca = PCA(n_components=params_run.pca_explained_var, svd_solver='full') # 'mle')
        if params_run.get_pca_explained_var()>0 and params_run.get_pca_explained_var()<1:
            pca = PCA(n_components=params_run.pca_explained_var, svd_solver='full') # 'mle')
        else:
            pca = PCA(svd_solver='full') # 'mle')

        pca.fit(data)
        directions = pca.components_
        sqradius = np.sum(pca.explained_variance_) # was pca.explained_variance_[0]

    @staticmethod
    def analysis_SESC(params_run):

        cstats = SESC_stats(params_run.get_IOI_tuple())

        data =   np.loadtxt(params_run.get_ifpath())
        (n,d) = data.shape
        params_run.set_shape(n,d)
        cstats.set_shape(n,d)

        msg = "\n=== SESC with params are: explained variance: %.2f mu:%.2f eta:%.2f" % \
            (params_run.get_pca_explained_var(), params_run.get_mu(), params_run.get_eta())
        params_run.write(msg)

        # removed while working on the SESC model
        #SESC_model.analysis_sesc_pca(data, params_run, params_int):

        special_pts = []
        special_names = []
        special_colors = []

        # dataset and COM
        (n,d) = data.shape
        msg = "Processing data with shape %d x %d" %(n,d); params_run.write(msg)
        COM = np.mean(data, axis = 0)
        special_pts.append( COM ); special_names.append("COM"); special_colors.append("red")
        # count outliers wrt COM
        num_com_outliers,cost = Spherical_outlier_detector.count_outliers_wrt_com(data, params_run.get_eta())
        cstats.set_outliers_num_cost(num_com_outliers,cost)

        # with Clarke: call the solver directly
        solver_exact = SESC_solver_Clarke(params_run)
        solver_exact(data) # __call__() also computes the value of the function at the min
        stats_exact = solver_exact.get_stats()
        labels_exact = [solver_exact.label_point(row) for row in data]
        n1 = sum(labels_exact); n2 = solver_exact.m_sc_stats.get_num_outliers(); assert(n1==n2)

        cstats.set_stats_exact(stats_exact)
        special_pts.append(stats_exact.get_center() ); special_names.append("Exact center"); special_colors.append("blue")

        # with BFGS: create SESC class instance and call the solver
        #sesc_bfgs = SESC(center, directions, sqradius, "bfgs", params_run.sesc_mu, params_run.get_eta())
        if params_run.get_vbl() >= 1:
            msg = "* Starting solver %s..." % params_run.m_bfgs
            params_run.write(msg)
        solver_bfgs =  SESC_solver_BFGS(params_run.get_eta(), params_run.get_BFGS_method())
        solver_bfgs(data)
        stats_bfgs = solver_bfgs.get_stats()
        cstats.set_stats_bfgs(stats_bfgs)
        special_pts.append(stats_bfgs.get_center() );  special_names.append("BFGS center"); special_colors.append("cyan")

        # with grid approx
        approx = False
        if approx:
            solver_approx = SESC_solver_grid(params_run.get_eta(),  params_int, params_run.get_grid_num_pts())
            solver_approx(data) # __call__() also computes the value of the function at the min
            stats_approx = solver_approx.get_stats()

        check_bfgs   = center_certifier(data, params_run.get_eta(),  solver_bfgs.get_center())
        check_exact  = center_certifier(data, params_run.get_eta(),  stats_exact.get_center())
        if approx:
            check_approx = center_certifier(data, params_run.get_eta(),  stats_approx.get_center())
            special_pts.append( stats_approx.get_center() ); special_names.append("Grid approx"); special_colors.append("purple")

        value_bfgs   = stats_bfgs.get_value();   R2_bfgs   = stats_bfgs.get_R2()
        value_exact  = stats_exact.get_value();  R2_exact  = stats_exact.get_R2()
        value_approx = -1; R2_approx = -1 # not computed

        # recap
        msg = "\tFunction values, Clarke, BFGS, approx: %.6f %.6f %.6f" % (value_exact, value_bfgs, value_approx); params_run.write(msg)
        msg = "\tFunction ratio Clarke/BFGS: %.6f" % (value_exact/value_bfgs); params_run.write(msg)
        msg = "\tR2 value,        Clarke, BFGS, approx: %.6f %.6f %.6f" % (R2_exact, R2_bfgs, R2_approx); params_run.write(msg)

        # compute pairwise distances between special points
        msg = ""
        for i in range(0, len(special_pts)-1):
            for j in range(i+1, len(special_pts)):
                d = np.linalg.norm(special_pts[i] - special_pts[j])
                msg +=  "d(%s,%s) = %.2f\n" % (special_names[i], special_names[j], d)
        params_run.write("\n=== Stats on clusters...")
        params_run.write(msg)

        # verrue projection median
        # params_pm = Params_projection_median(params_run.get_ifpath(), params_run.get_odpath(), *params_run.get_init_triple())
        params_pm = Params_projection_median(params_run.get_IOI_tuple())
        params_pm.set_params_projection_median(pm_eps=0.01)
        stats_pm = Projection_median.analysis_projection_median(params_pm)
        pm = stats_pm.get_projection_median()
        special_pts.append(pm); special_names.append("Projection median"); special_colors.append("purple")
        cstats.set_stats_PM(stats_pm)

        # projection plot
        ofpath = params_run.get_ofpath(r"projection-plot.png")
        tag = "; eta = %.2f" % params_run.get_eta()
        ofpath = Cluster_tools.projection_plot(data, special_pts, special_names, special_colors, ofpath, params_run, tag, labels_exact)
        cstats.set_projection_plot_ofpath(ofpath)
        msg = "Dumped %s" % ofpath; params_run.write(msg)

        # xml file
        ofpath = cstats.dump_xml(params_run)
        msg = "Dumped %s" % ofpath; params_run.write(msg)

        return cstats

        # old
        # if params_run.sesc_bic:
        #     bic_ana = BIC_analysis(odir=params_run.odname, verbose_level=params_int.get_vb())
        #     bic_ofpath = bic_ana.analyse_cluster(cstats.cid, sesc, data)
        # else:
        #     bic_ofpath = None
        # cstats.set_sesc(sesc_bfgs.get_dim(), sesc_bfgs.get_center(), sesc_bfgs.get_sqradius(), sesc_bfgs.get_function_value(), bic_ofpath)
