import os
import pdb
import sys
import glob
from tqdm import tqdm
from collections import defaultdict
import math
import subprocess
import multiprocessing

import matplotlib.pyplot as plt

import scipy.stats
from scipy.signal import find_peaks



import numpy as np
from sklearn.neighbors import BallTree

from SBL.SBL_pytools import *
from SBL.SBL_PDB_toolbox import *
from SBL.SBL_pymol_toolbox import *
from SBL.SBL_plots import *
from SBL.AF_toolbox import *
from SBL.Union_find import *
from SBL.Polyline_persistence_simplifier import *
from SBL.Clustering_visu import *

from SBL.Union_find import *
from SBL.Union_find_with_pvalue import *


import ot
import ot.plot


def emd(args):
    max_arity, i, j, Yi_prime, Yj_prime = args

    bins = np.arange(max_arity, dtype=np.float64) # bin positions:range 0..n-1
    M = ot.dist(bins.reshape((max_arity, 1)), bins.reshape((max_arity, 1)))
    d = ot.emd2(Yi_prime, Yj_prime, M)  # cost since emd() returns the matrix
    return (i, j, d)

#i################################################################################
# class Arity_triple
#i################################################################################
# NB: arity_signature is a list of trippe (quantile_target, arity, quantile_real)
class Arity_triple:
    def __init__(self, quantile, arity, cdf_value):
        self.m_triple = [quantile, arity, cdf_value]

    def get_arity(self):
        return self.m_triple[1]
    def get_quantile(self):
        return self.m_triple[0]
    def get_str(self):
        a,b,c=self.m_triple
        return "quantile arity cdf_value: %.2f %d %.2f" % (a,b,c)


class Persistent_maximum_triple:
    def __init__(self, persistence_threshold, num_loc_maxima, max_nlm):
        self.m_triple = [persistence_threshold, num_loc_maxima, max_nlm]

    def get_pt(self):
        return self.m_triple[0]
    def get_nlm(self):
        return self.m_triple[1]
    def get_ncc_max(self):
        return self.m_triple[2]

#i################################################################################
##\sbl_add_package_main_class{sbl-package-name, SBL::AF_filtrations::AF_filtrations_result ,
##  Long: Class storing all results for the pLDDT/arity analysis using filtrations
##  Short: Class storing all results for the pLDDT/arity analysis using filtrations
## }
#i################################################################################


class AF_filtrations_result:
    def __init__(self, pdb_fname, radius, num_aa, unique_arities, Ca_histo, arity_triples, plots):
        self.m_pdb_fname = pdb_fname
        self.m_radius = radius
        self.m_num_aa = num_aa

        self.m_unique_arities = unique_arities
        self.m_Ca_histo = Ca_histo

        self.m_arity_triple_list = arity_triples
        self.m_plots = plots

        self.m_PDstats_pLDDT = None
        self.m_PDstats_arity = None

        # we store pairs (pers_value, num persistent loc max)
        self.m_UFcc_locmax_arity = []
        self.m_UFcc_locmax_pLDDT = []

    def get_fname(self):
        return self.m_pdb_fname

    def get_extreme_arities(self):
        return (int(self.m_arity_triple_list[0].get_arity()), int(self.m_arity_triple_list[-1].get_arity()))

    def record_persistent_maxima(self, triple, label):
        if re.search("arity", label, re.IGNORECASE):
            self.m_UFcc_locmax_arity.append(triple)
        elif re.search("plddt", label, re.IGNORECASE):
            self.m_UFcc_locmax_pLDDT.append(triple)

    def set_PDstats_pLDDT(self, pLDDT_ent):
        self.m_PDstats_pLDDT = pLDDT_ent
    def set_PDstats_arity(self, arity_ent):
        self.m_PDstats_pLDDT = arity_ent

    def pretty_print(self):
        line = self.m_pdb_fname + ',' + str(self.m_num_aa)
        values = []

        # arity signature
        for p in self.m_arity_triple_list:
            values.append(str(p.m_triple[0]))
            values.append(str(p.m_triple[1]))
            values.append(str(round(p.m_triple[2],2)))

        # [fpcp: fraction of pos crit pts, persE: mean pers, persH]
        assert(self.m_PDstats_pLDDT is not None)
        values.extend(self.m_PDstats_pLDDT.get_three_values_str() )

        # persistent loc maximia: add the consecutive pairs
        for triple in self.m_UFcc_locmax_pLDDT:
            values.append(str(triple.get_pt())); values.append(str(triple.get_nlm()))
        # finally: add the max num of LM observed for arity and pLDDT
        values.append(str(-1)) # xfc bug self.m_UFcc_locmax_arity[0].get_ncc_max())) # not recorded actually
        values.append(str(self.m_UFcc_locmax_pLDDT[0].get_ncc_max()))

        line +=  ',' + ','.join(values) + "\n"
        return line

    @staticmethod
    def infer_integer(a):
        if a == 0:
            return 0
        # Count the number of decimal places
        n = abs(math.floor(math.log10(abs(a)))) + 1
        return int(a * (10 ** n))

    def pretty_print_comment_and_header(self):
        tokens = ["name", "num_aa"]
        indices = [0,1]
        cc = 2
        # arity signature
        for p in self.m_arity_triple_list:
            s = "q%s" % AF_filtrations_result.infer_integer( p.m_triple[0] ) # quantile converted to ingeger
            a = "ar%s" % AF_filtrations_result.infer_integer( p.m_triple[0] ) # quantile converted to ingeger
            c = "cdf%s" % AF_filtrations_result.infer_integer( p.m_triple[0] ) # quantile converted to ingeger

            tokens.append(s); tokens.append(a); tokens.append(c)
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1

        # persent
        tokens.append("FPCP"); tokens.append("meanP");  tokens.append("persH");
        indices.append(cc); cc += 1; indices.append(cc); cc += 1; indices.append(cc); cc += 1

        # persistent local maxima
        for triple in self.m_UFcc_locmax_pLDDT:
            t = triple.get_pt();             count = triple.get_nlm()
            vt  = "t%s" % re.sub(r"\.", "dot", str(t))
            vplm = "PLM%s" % re.sub(r"\.", "dot", str(t))
            tokens.append(vt); tokens.append(vplm)
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1
        # and max num of LM observed
        tokens.append("NCC_max_arity"); indices.append(cc); cc += 1
        tokens.append("NCC_max_pLDDT");   indices.append(cc); cc += 1

        pairs = ["%d:%s" % (indices[i],tokens[i]) for i in range(0, len(tokens))]
        comment = "#" + ','.join(pairs) + "\n"
        header =  ','.join(tokens) + "\n"
        # print(len(tokens))
        return comment+header



#i################################################################################
# Does the arity analysis on a single file ie pdb_fpath
#i################################################################################
# AF_imode: interactive mode/flags
class AF_imode:
    def __init__(self, verb, dpm, view):
        self.m_verbose = verb
        self.m_dump_per_model = dpm
        self.m_view = view

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_finder,
##  Long: class implementing the arity based operations
##  Short: class implementing the arity based operations
## }
#i################################################################################

def group_pairs_into_cc(pairs, min_val, max_val):
    # Step 1: filter by value range
    filtered = [(i, v) for i, v in pairs if min_val <= v <= max_val]
    if not filtered:
        return []

    # Step 2: sort by integer part (just in case input isn’t sorted)
    filtered.sort(key=lambda x: x[0])

    # Step 3: group consecutive integers
    groups = []
    current_group = [filtered[0]]

    for (i, v) in filtered[1:]:
        if i == current_group[-1][0] + 1:
            current_group.append((i, v))
        else:
            groups.append(current_group)
            current_group = [(i, v)]
    groups.append(current_group)
    return groups

def merge_intervals(L, eta):
    if not L:
        return []

    merged = [L[0]]

    for current in L[1:]:
        prev = merged[-1]

        a1, _ = prev[0]
        b1, _ = prev[-1]
        a2, _ = current[0]
        b2, _ = current[-1]

        gap = a2 - b1 - 1
        len1 = b1 - a1 + 1
        len2 = b2 - a2 + 1
        threshold = eta * (len1 * len2)

        if gap < threshold:
            # Merge by concatenating the lists
            merged[-1] = prev + current
        else:
            merged.append(current)

    return merged


class AF_filtrations_analysis:

    def __init__(self, pdb_fpath, radii=None, quantiles=None, imode=None, B_factor_range=None):

        self.m_pdb_fpath = pdb_fpath
        self.m_imode = imode

        self.m_pdb_dir = os.path.split(pdb_fpath)[0]
        self.m_pdb_fname = re.sub(r"\.pdb", "", os.path.split(pdb_fpath)[1])

        self.m_is_AF_model = False
        if re.search("AF-", self.m_pdb_fname) is not None:
            self.m_is_AF_model = True

        self.m_odir = "%s/perfile-gen-arity" % self.m_pdb_dir
        if not os.path.exists(self.m_odir):
            os.system( ("mkdir %s" % self.m_odir) )
        self.m_tex_incl_dir = "perfile-gen-arity"

        # radii for arity
        if radii is None or len(radii)==0:
            self.m_radii = [10]
        else:
            self.m_radii = radii

        # quantiles
        if quantiles is None or len(quantiles)==0:
            self.m_quantiles = [0.25, 0.75]
        else:
            self.m_quantiles = quantiles

        # to highlit certains regions
        self.m_B_factor_range = B_factor_range

        # persistence values for find_peaks()
        self.m_persistence_thresholds = [0.025, 0.05, 0.15]
        self.m_persistence_colors = ["violet", "blue", "green", "orange", "red"]

        #self.m_N = None # num points
        self.m_points = None
        self.m_arity_pairs = []

        self.m_pLDDT_pairs = None
        self.m_pLDDT_pairs_reindexed = None # used to run UF on a subset of a.a.
        self.m_uf_wrapper_pLDDT = None

        self.m_figs_infos = []
        self.m_filtrations_result = None

        self.m_PDstats_pLDDT = None
        self.m_PDstats_arity = None

    def get_N(self):
        assert(self.m_pLDDT_pairs is not None)
        return len(self.m_pLDDT_pairs)

    def set_persistence_thresholds(self, values):
        self.m_persistence_thresholds  = values

    def UF_null_model(self, N, values_range, model):
        if model == 'flat':
            #values = np.random.uniform(0, values_range, N)
            n = N
            values = UF_null_model.flat_model(values_range, N)
        elif model == 'stairs':
            #values = np.concatenate( (np.random.uniform(0, values_range/2-1, N), np.random.uniform(values_range/2, values_range, N)) )
            n = 2*N
            values = UF_null_model.stairs_model(values_range, N)
        else:
            sys.exit("Fictitious protein model unknown, exiting")

        #saved = self.m_imode.m_verbose
        #self.m_imode.m_verbose = True
        tmp = [(i, -values[i]) for i in range(0, len(values))]
        self.m_pLDDT_pairs = sorted(tmp, key=lambda p: p[1])   # sort by increasing -pLDDT
        self.uf_pLDDT()


    def get_pLDDT_values(self):
        assert(self.m_pLDDT_pairs is not None)
        return [p[1] for p in self.m_pLDDT_pairs]


    def uf_pLDDT(self):
        # # 0. possibly select contiguous indices with values in the targetted pLDDT range
        # # range passed: focus on the largest cc for that range of values
        # if self.m_B_factor_range is not None:
        #     self.filter_uf_pLDDT_pairs()

        # # 1. Run UF and possible compute pvalue
        # self.m_uf_wrapper_pLDDT = Union_find_wrapper(self.get_N())
        # self.m_uf_wrapper_pLDDT.run_UF(self.m_pLDDT_pairs)

        # if self.m_B_factor_range is not None:
        #     nn = len(self.m_pLDDT_pairs)
        #     Ck_seq = self.m_uf_wrapper_pLDDT.get_num_ccs_seq()
        #     print("Max Ck and n/4 are ", max(Ck_seq), int(nn*0.25))
        #     pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        #     print("pvalue is", pval, f"{pval:.2e}")

        # 0. possibly select contiguous indices with values in the targetted pLDDT range
        # range passed: focus on the largest cc for that range of values
        if self.m_B_factor_range is not None:
            self.m_pLDDT_pairs = Intervals_tools.filter_uf_pLDDT_pairs(self.m_pLDDT_pairs, -self.m_B_factor_range[1], -self.m_B_factor_range[0])
            imin = min
            self.m_pLDDT_pairs_reindexed = Intervals_tools.reindex_regularized_interval(self.m_pLDDT_pairs )

        # 1. Run UF and possible compute pvalue
        self.m_uf_wrapper_pLDDT = Union_find_wrapper_pval(self.get_N())
        if self.m_B_factor_range is None:
            self.m_uf_wrapper_pLDDT.run_UF(self.m_pLDDT_pairs)
        else:
            self.m_uf_wrapper_pLDDT.run_UF(self.m_pLDDT_pairs_reindexed)

        self.m_uf_wrapper_pLDDT.scatter()
        if self.m_B_factor_range is not None:
            nn = self.m_uf_wrapper_pLDDT.get_N()
            Ck_seq = self.m_uf_wrapper_pLDDT.get_num_ccs_seq()
            print("Max Ck and n/4 are ", max(Ck_seq), int(nn*0.25))
            pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
            print("pvalue is", pval, f"{pval:.2e}", " for #residues ",len(self.m_pLDDT_pairs_reindexed))


        # 2. PD plot
        filetag = "pLDDT"
        ofname = "%s-UFpd--%s.pdf" % (self.m_pdb_fname, filetag)
        ofpath = "%s/%s" % (self.m_odir, ofname)
        title = "Persistence diagram using pLDDT"
        self.m_uf_wrapper_pLDDT.plot_PD(ofpath, title, self.m_imode.m_dump_per_model, view=False)
        self.m_figs_infos.append( (ofname, title) )

        # 3. arity plot
        title = "Union-Find using -pLDDT"
        self.plot_uf_pairs_xyz_np(np.array(self.get_pLDDT_values()), np.array(self.m_uf_wrapper_pLDDT.get_num_ccs_seq()), self.m_uf_wrapper_pLDDT.get_cdf(), \
                               "-pLDDT", "#connected components", "fraction of a.a.", title, filetag)
        #self.plot_uf_pairs_xy(pairs, "num-cc=f(pLDDT)", "pLDDT",  "num connected components", "numCC-pLDDT")


        # 4. entropy
        ofpath = None
        if self.m_imode.m_dump_per_model:
            ofname = "%s-afstats-histo.png" % self.m_pdb_fname
            ofpath = "%s/%s" % (self.m_odir, ofname)
        self.m_PDstats_pLDDT = self.m_uf_wrapper_pLDDT.get_PD().entropy(ofpath, self.m_imode.m_verbose)



    # Here comes the analysis on numNN
    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    def range_tree_query(self, tree, query, radius):
        # Search for all points within a distance of 0.2 from the query point
        query = query.reshape(1,3)
        indices = tree.query_radius(query, r=radius)

        # Points within the specified radius
        result1_points = self.m_points[indices[0]]
        # print(f"Number of points found: {len(result_points)}")
        return len(indices[0])

    # arity needed to reach q% of the number of a.a.
    def CDF_inverse(self, unique_arities, cdf):
        n = cdf.shape[0]
        #cdf = np.cumsum(counts)
        #cdf = cdf / cdf[-1]  # Normalize the CDF
        arity_triples = []
        for q in self.m_quantiles:
            for i in range(0,n):
                if cdf[i]>q:
                    break
            arity_triples.append( Arity_triple(q, unique_arities[i], round(cdf[i],2)) )
        return arity_triples

    # plot 2 polylines (x_i, y_i) and (x_i, z_i)
    def plot_uf_pairs_xyz_np(self, x, y_num, z_cdf, xlabel, ylabel, zlabel, title, filetag, with_arity_sig_tags=False):
        # Plot the first polyline (x, y) on ax1
        # Create a figure and axis
        fig, ax1 = plt.subplots()
        ax1.plot(x, y_num, color='blue')# , label='Polyline (x, y)')
        ax1.set_xlabel(xlabel)
        ax1.set_ylabel(ylabel)
        ax1.tick_params(axis='y', labelcolor='blue')

        ## salient extrema on on the cc curve -- ax1
        for i in range(0, len(self.m_persistence_thresholds)):
            pers_value = int(self.m_persistence_thresholds[i] * self.get_N())
            # x_peaks,y_peaks = self.uf_find_persistent_peaks(x, y_num, pers_value)
            ps = PL_simplify_np(x, y_num, pers_value, self.m_imode.m_verbose, self.m_imode.m_view)
            peaks = ps.simplify(None) # indices of the critical points
            num_loc_maxima = int((len(peaks)-1)/2)
            #print(self.m_persistence_thresholds[i], pers_value, num_loc_maxima)
            x_peaks = x[peaks]; y_peaks = y_num[peaks]

            # is this  a tall peak wrt n/4 for a random model ?
            pm_triple = Persistent_maximum_triple(self.m_persistence_thresholds[i], num_loc_maxima, np.max(np.array(y_peaks)))
            # nb: do not record when this function is called for the null model
            if self.m_filtrations_result is not None:
                self.m_filtrations_result.record_persistent_maxima( pm_triple, xlabel )

            ax1.scatter(x_peaks, y_peaks, color=self.m_persistence_colors[i])
            if  True: # i == len(self.m_persistence_thresholds)-1:
                for j in range(0,len(x_peaks)):
                    label = "%d,%d" % (x_peaks[j],y_peaks[j])
                    ax1.text(x_peaks[j], y_peaks[j], label, fontsize=10, ha='right', va='bottom')

        # Create a second y-axis sharing the same x-axis
        ax2 = ax1.twinx()

        # Plot the second polyline (x, z) on ax2
        ax2.plot(x, z_cdf, color='red')# , label='Polyline (x, z)')
        ax2.set_ylabel(zlabel)
        ax2.tick_params(axis='y', labelcolor='red')

        # arity signature: plot on the graph (quantile, arity, arity_proba)
        if with_arity_sig_tags:
            # [(0.25, 7, 0.43), (0.75, 13, 0.93)]
            tmp = self.m_filtrations_result.m_arity_triple_list
            xx = [p.m_triple[1] for p in tmp] # arities
            yy = [p.m_triple[2] for p in tmp] # probas associated with the arity

            ax2.scatter(xx, yy, color='red')
            xx_min, xx_max = ax2.get_xlim()
            yy_min, yy_max = ax2.get_ylim()


            for i in range(0, len(xx)):
                # ax2.axvline(x=xx[i], color='b', linestyle='--', color='red')
                ax2.plot([xx[i], xx[i]], [0, yy[i]], color="red", linestyle="--")

                # ax2.axhline(y=yy[i], color='b', linestyle='--', color='red')
                ax2.plot([xx[i], xx_max], [yy[i], yy[i]], color="red", linestyle="--")

                label = "%d,%.2f" % (xx[i], yy[i])
                ax2.text(xx[i], yy[i], label, fontsize=10, ha='right', va='bottom')

        plt.grid()
        plt.title(title)

        # Display the plot
        #plt.legend()
        ofname = "%s-UFcc--%s.pdf" % (self.m_pdb_fname,filetag)
        ofpath = "%s/%s" % (self.m_odir, ofname)

        if self.m_imode.m_dump_per_model:
            plt.savefig(ofpath)
            print("Dumped ",ofpath)
        self.m_figs_infos.append( (ofname, title) )

        if self.m_imode.m_view:
            plt.show()
        plt.close()

    def compute_arity_per_Calpha(self, radius):
        # Build a BallTree
        tree = BallTree(self.m_points, metric='euclidean')

        self.m_arity_pairs = [] # reset in case a different radius was used
        for i in range(0, self.get_N()):
            self.m_arity_pairs.append( (i, self.range_tree_query(tree, self.m_points[i], radius)) )

    # this analysis performs UF on the num of neighbors
    def uf_num_neighbors(self, radius):

        # 1. individual arities
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        num_nns = np.array( [ar[1] for ar in self.m_arity_pairs] )
        num_nns_min = min(num_nns)
        num_nns_max = max(num_nns)

        # plt.hist(data, bins=np.arange(min(data), max(data) + 2) - 0.5, edgecolor='black')
        plt.hist(num_nns, bins=np.arange(num_nns_min, num_nns_max + 2) - 0.5, edgecolor='black')
        title = "Histo. of the num of neighbors, r=%.2f" % radius
        plt.title(title)
        if self.m_imode.m_view:
            plt.show()
        plt.close()

        # 2. compute unique arities
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        # Let us find all indices having a given number of neighbors
        # Then, add these into Union-Find
        self.m_unique_arities = np.array(sorted(list(set(num_nns))))
        msg = "num neighbors within %.2f ang. are " % radius
        if self.m_imode.m_verbose:
            print(msg, self.m_unique_arities)

        # 3. UF
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        self.m_uf_wrapper_arity = Union_find_wrapper(self.get_N())

        num_ccs_seq = []
        Ca_histo = []
        Ca_cdf = []
        Ca_cumsum = 0
        for arity in self.m_unique_arities:
            indices = np.where(num_nns == arity)[0]
            arities = [arity]*len(indices)
            Ca_cumsum += len(indices)

            Ca_histo.append(len(indices))
            Ca_cdf.append(Ca_cumsum)

            tmp = list(zip(indices, arities))
            self.m_uf_wrapper_arity.run_UF(tmp , batch_mode=True)


        # Convert to numpy to ease processing
        num_ccs_seq = np.array(num_ccs_seq)
        num_ccs_seq = np.array(self.m_uf_wrapper_arity.get_num_ccs_seq())


        #cdf = np.cumsum(counts)
        #cdf = cdf / cdf[-1]  # Normalize the CDF
        Ca_histo = np.array(Ca_histo)
        Ca_histo = Ca_histo/Ca_cumsum

        Ca_cdf = np.array(Ca_cdf)
        Ca_cdf = Ca_cdf / Ca_cdf[-1]

        # arity signature
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        arity_triples = self.CDF_inverse(self.m_unique_arities, Ca_cdf)
        self.m_filtrations_result = AF_filtrations_result(self.m_pdb_fname, radius, self.get_N(), self.m_unique_arities, Ca_histo, arity_triples, self.m_figs_infos)
        self.m_filtrations_result.set_PDstats_arity(self.m_PDstats_arity)
        title = r"Union-Find using arity at $r=%.2f$" % radius
        filetag = "arity-r%.0f" % radius

        self.plot_uf_pairs_xyz_np(self.m_unique_arities, num_ccs_seq, Ca_cdf, \
                               "Arity", "#connected components", "fraction of a.a.", title, filetag, True)


        title = r"Persistence diagram using arity at $r=%.2f$" % radius
        PD_pts = np.array(self.m_uf_wrapper_arity.get_PD().get_points())

        filetag = "arity"
        # xfc
        #self.plot_PD(PD_pts, title, filetag)
        ofname = "%s-UFpd--%s.pdf" % (self.m_pdb_fname, filetag)
        ofpath = "%s/%s" % (self.m_odir, ofname)
        # self.plot_PD(PD_pts, title, filetag)
        Persistence_diagram_mini.plot_PD(PD_pts, title, ofpath, self.m_imode.m_dump_per_model, view=False)
        self.m_figs_infos.append( (ofname, title) )


        # Final result
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        self.m_filtrations_result = AF_filtrations_result(self.m_pdb_fname, radius, self.get_N(), self.m_unique_arities, Ca_histo, arity_triples, self.m_figs_infos)

    def arity_pLDDT_scatter_plot(self, radius):
        ofname = "%s-arity-r%d-x-pLDDT.png" % (self.m_pdb_fname, radius)
        ofpath = "%s/%s" % (self.m_odir, ofname)

        xx = [p[1] for p in self.m_arity_pairs]
        yy = [p[1] for p in self.m_pLDDT_pairs]
        r, p = scipy.stats.pearsonr(xx, yy)
        title = r"Arity at $r=%d$ x pLDDT. Pearson $r=%0.2f$" % (radius,r)

        plt.scatter(xx,yy); plt.xlabel("Arity"); plt.ylabel("pLDDT")
        plt.savefig(ofpath)
        plt.savefig(ofpath)
        plt.close()
        print("Dumped ",ofpath)
        self.m_figs_infos.append( (ofname, title) )

    def run(self):
        # loading the model
        pairs, self.m_points = AF_toolbox.AF_PDB_loader_pLDDT_coords(self.m_pdb_fpath)

        #if self.m_imode.m_view:
        print("=== Processing ", self.m_pdb_fpath, self.m_pdb_fname, len(pairs))
        print("\t B factor range is ", str(self.m_B_factor_range))


        if pairs == False:
            return False

        pairs_neg = [(p[0], -p[1]) for p in pairs]
        self.m_pLDDT_pairs = sorted(pairs_neg, key=lambda p: p[1])   # sort by increasing -pLDDT

        # run UF using the num of neighbors
        for r in self.m_radii:
            self.compute_arity_per_Calpha(r)

            # do not plot if this is not an AF model
            if self.m_imode.m_dump_per_model and  self.m_is_AF_model:
                self.arity_pLDDT_scatter_plot(r)

            self.uf_num_neighbors(r)

        # run UF by increasing pLDDT ... if AF model
        if self.m_is_AF_model:
            self.uf_pLDDT()
            self.m_filtrations_result.set_PDstats_pLDDT(self.m_PDstats_pLDDT)

        # finalize report -- todo:fix gen-arity
        # print(self.m_figs_infos)
        caption = "%s; %d amino acids" % (re.sub("_", r"\_", self.m_pdb_fname), self.get_N())
        caption += ". Quantile-arity signature " + str(self.m_filtrations_result.m_arity_triple_list)

        tex_label = "fig:arity-analysis-%s" % self.m_pdb_fname
        tex = SBL_pytools_latex.figs_in_tabular(caption, tex_label, self.m_figs_infos, self.m_tex_incl_dir, 2, True)
        tex_fpath = "%s/%s-figs.tex" % (self.m_odir, self.m_pdb_fname)
        if self.m_imode.m_dump_per_model:
            fp = open(tex_fpath, "w")
            fp.write(tex); fp.close()

        if self.m_imode.m_verbose:
            print("Dumped ", tex_fpath)


        # dump all statistics for that file
        if self.m_imode.m_dump_per_model:
            ofpath = "%s/%s-afstats.csv"  % (self.m_odir, self.m_pdb_fname)
            fp = open(ofpath, "w")
            fp.write(self.m_filtrations_result.pretty_print_comment_and_header())
            fp.write(self.m_filtrations_result.pretty_print())
            fp.close()
            print("Dumped ",ofpath)

        # pymol picture
        if self.m_imode.m_dump_per_model:
            pict_fname = "%s-struct.png" % self.m_pdb_fname
            pict_fpath = "%s/%s" % (self.m_odir, pict_fname)
            #ofpaths = SBL_pymol_toolbox.pymol_render_many([self.m_pdb_fpath], self.m_odir, self.m_imode.m_verbose)
            # ofpaths = SBL_pymol_toolbox.pymol_render_many_with_Xtreme_Bfactors([self.m_pdb_fpath], self.m_odir,  self.m_B_factor_range, self.m_imode.m_verbose)

            if self.m_pLDDT_pairs_reindexed is not None:
                indices = [p[0] for p in self.m_pLDDT_pairs]
                ofpaths = SBL_pymol_toolbox.pymol_render_many_bis([self.m_pdb_fpath],  self.m_odir, self.m_B_factor_range, indices, True, self.m_imode.m_verbose)
            else:
                ofpaths = SBL_pymol_toolbox.pymol_render_many_bis([self.m_pdb_fpath],  self.m_odir, self.m_B_factor_range, None, True, self.m_imode.m_verbose)


            if len(ofpaths)==1:
                print("Dumped ",ofpaths[0])
            else:
                print("Dumped ",ofpaths)
            self.m_figs_infos.append( (pict_fname, "3D view") )
            if self.m_imode.m_view:
                for p in ofpaths:
                    os.system( ("display %s" % p) )
            print("\n")
        return self.m_filtrations_result

#i################################################################################
# Arity analysis for an entire directory
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_directory,
##  Long: class implementing the arity based operations for all files in a directory
##  Short: class implementing the arity based operations for all files in a directory
## }
#i################################################################################


class AF_filtrations_directory:

    def __init__(self, dpath, af_imode):
        self.m_dpath = dpath
        self.m_af_imode = af_imode

        self.m_dname = os.path.basename(dpath)
        self.m_odir = "%s/%s-gen-arity" % (self.m_dpath, self.m_dname)
        self.m_tex_incl_dir = "%s-gen-arity" % self.m_dname
        self.m_results = None

        if not os.path.exists(self.m_odir):
            cmd = "mkdir -p %s" % self.m_odir
            os.system( cmd )

    def _run(self, pdbs):
        pdbs_imode = [ [p, self.m_af_imode] for p in pdbs ]
        #print(len(pdbs_imode), pdbs_imode[0], pdbs_imode[0][1].m_view); sys.exit()
        # Create a multiprocessing Pool but save 2 processors
        total_cpus = multiprocessing.cpu_count()
        pool = multiprocessing.Pool(total_cpus-2)

        # If you're using Pool.map(), try using Pool.imap() or Pool.map_async() instead,
        # as these functions allow lazy iteration and reduce memory load.
        #results = pool.map(AF_filtrations_parallel.AF_arity_one_file, pdbs)
        #pool.close()  # Close the pool
        #pool.join()  # Wait for all processes to finish

        self.m_results = []
        with tqdm(total=len(pdbs)) as pbar:
            # Apply tasks to the pool with a callback to update the progress bar

            for result in pool.imap_unordered(AF_filtrations_parallel.AF_filtrations_one_file__pool, pdbs_imode):
                if result == False:
                    continue
                self.m_results.append(result)
                #print(sys.getsizeof(result))
                pbar.update(1)  # Update the progress bar as each task completes


    def dump_results_into_csv(self):
        ## output file: pLDDT entropy
        ofpath = "%s/%s-afstats.csv"  % (self.m_odir, self.m_dname)
        fp = open(ofpath, "w")
        fp.write(self.m_results[0].pretty_print_comment_and_header())
        for res in self.m_results:
            fp.write(res.pretty_print())
        fp.close()
        print("Dumped ",ofpath)

    def process_results_entropies(self):
        # entropies for all models in the directory
        entropies = np.array([res.m_PDstats_pLDDT for res in self.m_results])
        dat_cpf = np.array([round(e.m_fpcp,2) for e in entropies])
        dat_mpe  = np.array([round(e.m_persE,2) for e in entropies])
        dat_ent = np.array([round(e.m_persH,2) for e in entropies])

        dat_cpf_ent = np.array( [[round(e.m_fpcp,2), round(e.m_persH,2)] for e in entropies    ])
        dat_cpf_mpe = np.array( [[round(e.m_fpcp,2), round(e.m_persE,2)] for e in entropies    ])
        dat_mpe_ent = np.array( [[round(e.m_persE, 2), round(e.m_persH,2)] for e in entropies    ])

        # print("cp", dat_cpf); print("mp", dat_mp); print("en", dat_ent)
        ofname = "%s-afstats-fcp-x-H-hmap.png" % self.m_dname
        ofpath = "%s/%s" % (self.m_odir,ofname)
        SBL_plots.density_estimate_2D_heatmap(dat_cpf_ent, 0.05, "Fraction of positive critical points", "Persistence norm. entropy", "", ofpath, True, False, True)

        ofname = "%s-afstats-cpf-x-mp-hmap.png" % self.m_dname
        ofpath = "%s/%s" % (self.m_odir,ofname)
        SBL_plots.density_estimate_2D_heatmap(dat_cpf_mpe, 0.05, "Fraction of positive critical points", "Mean. persistence", "", ofpath, True, False, True)

        ofname = "%s-afstats-mp-x-ent-hmap.png" % self.m_dname
        ofpath = "%s/%s" % (self.m_odir,ofname)
        SBL_plots.density_estimate_2D_heatmap(dat_mpe_ent, 0.05, "Mean persistence", "Persistence norm. entropy", "", ofpath, True, False, True)



    def process_results_arity(self):

        # check: all experiments with the same radius
        radii = list(set([res.m_radius for res in self.m_results]))
        assert(len(radii)==1)
        radius = radii[0]

        ## plots
        figs_infos = []
        # [ [(0.25, 6), (0.5, 7), (0.75, 8)],          [(0.25, 7), (0.5, 8), (0.75, 11)], ...]
        sigs = [res.m_arity_triple_list for res in self.m_results]
        xx = []; yy = []
        # nb: we use here the 1st and last entries in the list
        for triples in sigs:
            xx.append(triples[0].get_arity()); assert(triples[0].get_quantile() == 0.25)
            yy.append(triples[-1].get_arity()); assert(triples[-1].get_quantile() == 0.75)

        plt.scatter(xx,yy)
        # line y=x
        plt.plot([0, max(xx)], [0, max(xx)], color='red', linestyle='--', label="y = x")

        plt.xlabel("arity for CDF>=0.25")
        plt.ylabel("arity for CDF>=0.75")
        title = "%s: arity of Calphas for the 0.25 and 0.75 percentiles" % self.m_dname
        plt.legend()
        plt.title(title)
        ofname = "%s-arity-r%d-scatter.png" % (self.m_dname, int(radius))
        ofpath = "%s/%s" % (self.m_odir,ofname)
        plt.savefig(ofpath)
        print("Dumped ",ofpath)
        figs_infos.append( (ofname, "Arity signatures") )
        plt.close()
        # plt.show()

        points = np.column_stack((xx,yy))

        # KDE
        #ofname = "%s-arity-kde.png" % self.m_dname
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        #SBL_plots.density_estimate_2D_heatmap(points, 5, "arity at q=0.25", "arity at q=0.75", "", ofpath, True, False)
        #figs_infos.append( (ofname, "Arity signatures: KDE") )
        ofname = "%s-arity-hmul-r%d.png" % (self.m_dname, int(radius))
        ofpath = "%s/%s" % (self.m_odir,ofname)
        SBL_plots.histogram_2D_multiplicities(points, "arity at q=0.25", "arity at q=0.75", "", ofpath, True, False)
        #SBL_plots.histogram_2D_multiplicities_and_diagonal(points, "arity at q=0.25", "arity at q=0.75", "", ofpath, True, False)
        figs_infos.append( (ofname, "Arity signatures: histogram") )

        # print(figs_infos)
        caption = "Arity analysis for %s" % self.m_dname
        tex_label = "fig:arity-analysis-%s" % self.m_dname
        tex = SBL_pytools_latex.figs_in_tabular(caption, tex_label, figs_infos, self.m_tex_incl_dir, 2, True)
        tex_fpath = "%s/%s-arity-analysis-r%d.tex" % (self.m_odir,self.m_dname, int(radius))
        fp = open(tex_fpath, "w")
        fp.write(tex); fp.close()
        print("Dumped ",tex_fpath)

    def run_directory(self):
        print("Starting // calculation for ",self.m_dpath)

        # untar / gunzip if necessary and gather PDB files
        AF_toolbox.prepare_directory(self.m_dpath)
        pdbs = glob.glob(os.path.join(self.m_dpath, "*.pdb"))
        self._run(pdbs)

        self.dump_results_into_csv()
        self.process_results_arity()
        self.process_results_entropies()
        # self.process_results_UFcc_locmax()



    # NB: used on sbl-alphafold-dbquery
    def run_EMD_clustering(self, filtered_structures):
        pdbs = []
        # process only structures in the file passed as argument
        if filtered_structures is not None:
            with open(filtered_structures, "r") as f:
                for line in f:
                    matches = re.findall(r'\S+\.pdb', line)
                    for m in matches:
                        fpath = "%s/%s" % (self.m_dpath, m)
                        assert( os.path.exists(fpath) )
                        pdbs.append( fpath )
        # process all structures from the directory
        else:
            # print("Starting // calculation for selection of size", len(selection_set))
            pdbs = glob.glob(os.path.join(self.m_dpath, "*.pdb"))

        self._run(pdbs)

        # https://pythonot.github.io/auto_examples/plot_OT_1D.html#sphx-glr-auto-examples-plot-ot-1d-py
        # compue pairwise distances and dendogram
        N = len(self.m_results)

        # fnames = [chr(65+i) for i in range(0,N)]
        #fnames = [re.sub("-model_v4", "", res.m_pdb_fname) for res in self.m_results]
        fnames = [res.m_pdb_fname for res in self.m_results]

        matrix_dists = np.zeros( (N,N) )
        five_tuples = []
        for i in range(0, N-1):
            for j in range(i+1, N):
                res_i = self.m_results[i]; Xi = res_i.m_unique_arities; Yi = res_i.m_Ca_histo # normalized histo of Ca counts for i
                res_j = self.m_results[j]; Xj = res_j.m_unique_arities; Yj = res_j.m_Ca_histo # normalized histo of Ca counts for j

                max_arity = int(max(Xi.max(), Xj.max())) + 1  # +1 to include the largest index

                # The 2 histograms must have the same num of bins
                Yi_prime = np.zeros(max_arity)
                Yj_prime = np.zeros(max_arity)
                # Assign values to Y1prime and Y2prime at the specified indices
                Yi_prime[Xi] = Yi
                Yj_prime[Xj] = Yj

                #g0 = ot.emd_1d(bins, bins, np_i, np_j)
                five_tuples.append( (max_arity, i,j, Yi_prime, Yj_prime) )


        # parallel calculation
        pool = multiprocessing.Pool()  # Create a multiprocessing Pool
        results = pool.map(emd, five_tuples)  # Use starmap for functions with multiple arguments
        pool.close()  # Close the pool
        pool.join()

        dists_emd = {}
        for r in results:
            i,j,d=r
            matrix_dists[i, j] = d
            matrix_dists[j, i] = d
            f_i = self.m_results[i].get_fname(); f_i = re.sub(r"\.pdb", "", f_i)
            f_j = self.m_results[j].get_fname(); f_j = re.sub(r"\.pdb", "", f_j)
            dists_emd[ (min(f_i,f_j), max(f_i,f_j)) ] = d

        # print(matrix_dists)
        clust_method = "ward"

        with_labels=False; view=False
        sel_tag = "clustering"
        Dendograms.dendrogram_and_clusters(fnames, "OT distance", matrix_dists, clust_method, self.m_odir, sel_tag, with_labels, view)

        ofpath = "%s/distances-emd.txt" % self.m_dpath
        fp = open(ofpath, "w")
        for k,v in dists_emd.items():
            fp.write( ("%s %s %.3f\n" % (k[0], k[1], v)) )
        fp.close()
        print("Dumped ",ofpath)

    def run_sample_arity_map(self, nmax=5):
        # print("Starting // calculation for selection of size", len(selection_set))
        pdbs = glob.glob(os.path.join(self.m_dpath, "*.pdb"))

        pdbs_sel = pdbs
        print("Sizes: ", len(pdbs), len(pdbs_sel))
        self._run(pdbs_sel)
        print("Results", len(self.m_results))

        selection = defaultdict(list)
        for r in self.m_results:
            (ar_min, ar_max) = r.get_extreme_arities()
            if len(selection[ (ar_min, ar_max) ]) < nmax:
                selection[ (ar_min, ar_max) ].append(r.get_fname())

        ofpath = "%s/arity-based-selection.txt" % self.m_dpath

        fp = open(ofpath, "w")
        num_cells=0; num_structs=0
        for k,v in selection.items():
            # print(k, len(v))
            num_cells += 1; num_structs += len(v)
            fp.write( ("%s %s"  % (k[0], k[1])) )
            for f in v:
                fp.write(" " + f+".pdb")
            fp.write("\n")
        print("Num cells and num structs:", num_cells, num_structs, (1.0*num_cells)/num_structs, (1.0*num_structs)/len(pdbs))
        fp.close()
        print("Dumped ", ofpath)


#i################################################################################
# Parralel version on all files of a directory
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_parallel,
##  Long: class implementing the arity based operations for a directory in parallel mode
##  Short: class implementing the arity based operations for a directory in parallel mode
## }
#i################################################################################


class AF_filtrations_parallel:

    # Create one instance of AF_filtrations_analysis, and return the result
    # NB: we also pass the imode ... finally!
    @staticmethod
    def AF_filtrations_one_file__pool(p): # pdb_fpath):
        pdb_fpath = p[0]
        af_imode = p[1]

        radii = [10]
        quantiles = [0.25, 0.75]
        #af_imode = AF_imode(False, False, False)
        rf = AF_filtrations_analysis(pdb_fpath, radii, quantiles, af_imode)
        return rf.run()

    @staticmethod
    def AF_filtrations_directory_parallel(dpath, af_imode):
        afd = AF_filtrations_directory(dpath, af_imode)
        afd.run_directory()

    @staticmethod
    def AF_filtrations_directory_EMD_clustering(dpath, filtered_structures, af_imode):
        afd = AF_filtrations_directory(dpath, af_imode)
        afd.run_EMD_clustering(filtered_structures)

    @staticmethod
    def AF_filtrations_directory_sample_arity_map(dpath, af_imode):
        afd = AF_filtrations_directory(dpath, af_imode)
        afd.run_sample_arity_map()



#i################################################################################
# Simple statistics: protein size per genome
#i################################################################################
class AA_count:
        @staticmethod
        def protein_size_per_genome(dpath):
            bn = os.path.basename(dpath)

            # files = glob.glob('/user/fcazals/home/mols-archives/AFDB/tests/*.pdb')
            files = glob.glob( dpath + "/*.pdb" )
            command = ["ack", "--no-color", "^TER"] + files

            ofpath = "/tmp/%s-result.txt" % bn # '/tmp/result.txt'
            with open(ofpath, 'w') as output_file:
                subprocess.run(command, stdout=output_file, stderr=output_file)#subprocess.PIPE)
                #result = subprocess.run(command, capture_output=True, text=True,  shell=True)
                #print("STDOUT:", result.stdout)
                #print("STDERR:", result.stderr)
                print("Command executed. Output written to ",ofpath)

            num_re = re.compile(r"\s+[A-Z]\s*(\d+)$")
            lines = open(ofpath, "r")
            values = []
            for line in lines:
                rem = num_re.search(line.rstrip())
                if rem:
                    values.append(int(rem.group(1)))

            unique, counts = np.unique(values, return_counts=True)
            plt.hist(values, bins=100)
            title = "%s: protein sizes" % bn
            plt.title(title)
            ofpath = "/tmp/%s-aacount.png" % bn
            plt.savefig(ofpath)
            print("Dumped ",ofpath)
