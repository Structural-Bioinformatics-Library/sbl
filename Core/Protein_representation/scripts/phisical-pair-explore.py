#! /usr/bin/python3
# queyras23-fcazals> ./sbl-phisical-explore.py --aa all -b -L

#from minepy import MINE

import sys
import os
import argparse
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pdb
import re
import pandas as pd
import statistics
import math

class Td_graphics:
    @staticmethod
    def draw_rectangle_periodic(ax, coordinates, width, height, skiplong):
        if skiplong and (width>np.pi/2 or  height>np.pi/2):
            return

        color =  'blue'
        if width>np.pi/2 or  height>np.pi/2:
            color = 'green'
        #print("with wh ", width, height)
        ax.add_patch(Rectangle((coordinates[0], coordinates[1]), width, height, color=color, alpha=1, fill=None))

        # Easiest way to be periodic
        ax.add_patch(Rectangle((coordinates[0] + 2*np.pi, coordinates[1]), width, height, color=color, alpha=1, fill=None))
        ax.add_patch(Rectangle((coordinates[0] - 2*np.pi, coordinates[1]), width, height, color=color, alpha=1, fill=None))
        ax.add_patch(Rectangle((coordinates[0], coordinates[1] + 2*np.pi), width, height, color=color, alpha=1, fill=None))
        ax.add_patch(Rectangle((coordinates[0], coordinates[1] - 2*np.pi), width, height, color=color, alpha=1, fill=None))


#    PhiSiCal xxx v.1 HIGH-RESOLUTION Mixture Model for ILE
#    https://lcb.infotech.monash.edu.au/phisical/ (Monash University)
#    Date/Time stamp = 26/03/2023 14:04:55
#      weight   phi(mu1) rad      kappa1   psi(mu2) rad      kappa2  chi1(mu3) rad      kappa3  chi2(mu4) rad      kappa4
#    0.0005426     -0.9877726     57.6457     -0.7556839     70.1166     -1.7688737      0.7159      2.7234641      1.1007
#    ...
class Phisical_mixture:

    def __init__(self, aa_name, fname):
        self.aa_name = aa_name
        self.torsion_angles_names = ["Phi", "Psi", "Chi1", "Chi2", "Chi3", "Chi4", "Chi5"]

        df = pd.read_csv(fname, sep=",", skiprows=1, header=None) 
        self.dfn = df.to_numpy()
        (n,d) = self.dfn.shape

        self.num_values = n
#        self.num_angles = int((d-1)/2)
        self.num_angles = d
        print(n)
        print(d)

        self.aa_angles = dict()

        self.aa_angles["ALA"] = 3
        self.aa_angles["ARG"] = 8
        self.aa_angles["ASN"] = 5
        self.aa_angles["ASP"] = 5
        self.aa_angles["CYS"] = 4
        self.aa_angles["GLN"] = 6
        self.aa_angles["GLU"] = 6
        self.aa_angles["GLY"] = 3
        self.aa_angles["HIS"] = 5
        self.aa_angles["ILE"] = 5
        self.aa_angles["LEU"] = 5
        self.aa_angles["LYS"] = 7
        self.aa_angles["MET"] = 6
        self.aa_angles["PHE"] = 5
        self.aa_angles["PRO"] = 5
        self.aa_angles["SER"] = 4
        self.aa_angles["THR"] = 4
        self.aa_angles["TRP"] = 5
        self.aa_angles["TYR"] = 5
        self.aa_angles["VAL"] = 4


    def get_num_components(self):
        return self.num_components
    def get_num_angles(self):
        return self.num_angles

    def stats(self):
        weights = list(self.dfn[:,0])
        r = max(weights)/min(weights)

        # num angles: num rows-1 / 2 since (mu, kappa) for each model
        msg = "\n%s has 2+%d angles and %d models" % (self.aa_name,  self.num_angles-2, self.num_components)
        msg += "; Max/min weights ratio is %.2f " % r
        print(msg)

        mins_kappas = []
        maxs_kappas = []
        meds_kappas = []
        for i in range(0, self.num_angles):
            kappas = self.get_kappas_of_angle(i)
            maxs_kappas.append( math.sqrt(1/min(list(kappas))) )
            meds_kappas.append( math.sqrt(1/statistics.median(list(kappas))) )
            mins_kappas.append(math.sqrt(1/ max(list(kappas))))

        mins =     [round(x, 4) for x in mins_kappas]
        mins_deg = [round(180*x/3.14, 4) for x in mins_kappas]

        meds =     [round(x, 4) for x in meds_kappas]
        meds_deg = [round(180*x/3.14, 4) for x in meds_kappas]


        maxs =     [round(x, 4) for x in maxs_kappas]
        maxs_deg = [round(180*x/3.14, 4) for x in maxs_kappas]

        msg = "(radians) min median max stdev %s %s %s:" % (str(mins), str(meds), str(maxs)); print(msg)
        msg = "(degrees) min median max stdev %s %s %s:" % (str(mins_deg), str(meds_deg), str(maxs_deg)); print(msg)


    def get_means_of_angle(self, angle_index):
        assert(angle_index <= self.num_angles)
        return self.dfn[:, angle_index]

    def get_kappas_of_angle(self, angle_index):
        assert(angle_index <= self.num_angles)
        return self.dfn[:, 1+2*angle_index+1]

    def assign_group_index(self, index):
        last = self.num_angles-1
        if index <= 1:
            return 0
        elif index == last:
            return 2
        return 1

    def get_thickness(self, kappa):
        # TODO find a way for the rectangle shape to depend on kappa
        # Using kappa directly doesnt work, values range from 0.5 to >150
        # Maybe through rectangle transparency?
        # return 0.1
        return 1/math.sqrt(kappa)

    def get_torsion_angles_names(self, index):
        postfix = "-A"
        num_angles = self.aa_angles[self.aa_name[:3]]
        if index >= num_angles:
            postfix = "-B"
            return self.torsion_angles_names[index - num_angles] + postfix
        
        return self.torsion_angles_names[index] + postfix

    def plot_mixture_components(self, indices, blind):
        # todo assert(len(components[0][0]) > self.options.indices[0] and len(components[0][0]) > self.options.indices[1])

        msg = "Plot for %s and angles [%s,%s] out of %d" % (self.aa_name, indices[0], indices[1], self.num_angles)
        print(msg)

        fig = plt.figure()
        ax = fig.add_subplot(projection="3d")

        ax.set_xlim([-np.pi, np.pi])
        ax.set_ylim([-np.pi, np.pi])
        ax.set_zlim([-np.pi, np.pi])

        ta_name1 = self.get_torsion_angles_names(indices[0])
        ta_name2 = self.get_torsion_angles_names(indices[1])
        ta_name3 = self.get_torsion_angles_names(indices[2])

        ax.set_xlabel(ta_name1, fontsize=20)
        ax.set_ylabel(ta_name2, fontsize=20)
        ax.set_zlabel(ta_name3, fontsize=20)

        angle1_means = self.get_means_of_angle( indices[0] )
        angle2_means = self.get_means_of_angle( indices[1] )
        angle3_means = self.get_means_of_angle( indices[2] )

        ax.scatter(angle1_means, angle2_means, angle3_means)

        title = "%s : %s x %s x %s" % \
            (self.aa_name, ta_name1, ta_name2, ta_name3)
        plt.title(title, fontsize=20)


        if not blind:
            plt.show()
        else:
            odir = "fig-phisical"
            if not os.path.exists(odir):
                os.system( ("mkdir -p %s" % odir) )
            ofname = "%s/%s-%s%s.png" % (odir, self.aa_name,indices[0], indices[1])
            plt.savefig(ofname)
            plt.clf()
            return ofname
            # todo: save fig
            #self.tex_commands += "\\centerline{\\includegraphics[width=.5\linewidth]{%s}}\n\n" % ofname

# Main class
#i################################################################################
class Phisical_explorer:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, options):
        self.options = options
        aa_list = ["ALA",  "CYS",  "HIS",  "MET",  "THR", "ARG",  "GLN",  "ILE",  "PHE",  "TRP",\
                        "ASN",  "GLU",  "LEU",  "PRO",  "TYR", "ASP",  "GLY",  "LYS",  "SER",  "VAL"]

   
        self.aa_pair_list = []
        for aa in aa_list:
            for aa2 in aa_list:
                self.aa_pair_list.append(aa + "_" + aa2)

        
    def get_filepath(self, aa_name):
        return "%s/%s_HighRes_model.txt" % (self.phisical_dir, aa_name)


    def dump_latex(self):
        fp = open("all.tex", "w")
        section_title =  "\\section{$\\phisical$ mixtures: representations}\n"
        fp.write( section_title )

        for aa_name in self.aa_list:
            plots = self.aa_to_figs[aa_name]
            num_chunks = int(len(plots)/4)
            remaining = len(plots)-4*num_chunks

            #n = self.aa_to_num_angles[aa_name]
            #n_pairs = int(n*(n-1)/2)
            #section_title =  "\\section{%s with %s angles and %s pairs}\n" % (aa_name, n, n_pairs)


            fp.write("\\begin{figure}[htb]\\begin{center}\n")
            fp.write("\\begin{tabular}{cccc}\n")
            for i in range(0, num_chunks):
               tex = "\\includegraphics[width=.25\\linewidth]{%s}&\n" % plots[4*i]; fp.write(tex)
               tex = "\\includegraphics[width=.25\\linewidth]{%s}&\n" % plots[4*i+1]; fp.write(tex)
               tex = "\\includegraphics[width=.25\\linewidth]{%s}&\n"  %  plots[4*i+2]; fp.write(tex)
               tex = "\\includegraphics[width=.25\\linewidth]{%s}\\\\\n" %  plots[4*i+3]; fp.write(tex)
            tex = ""
            for i in range(0, remaining):
                tex += "\\includegraphics[width=.25\\linewidth]{%s}& " % plots[4*num_chunks+i]
            tex = tex[:-2]; fp.write(tex + "\n")
            fp.write("\\end{tabular}\n")
            fp.write("\\end{center}\n")
            caption = "\\caption{{\\bf $\phisical$ for %s: pairwise torsion angle plots}}\n" % aa_name
            fp.write(caption)
            label = "\\label{fig:%s-plots}\n" % aa_name
            fp.write(label)
            fp.write("\\end{figure}\n\n")

        fp.close()


    def parse_all_models(self):
        files = [f for f in os.listdir(self.phisical_dir)]
        print("====== parsing " + str(len(files)) + " models")
        N = 0
        # for f in files:
        for aa_name in self.aa_list:
            #filepath = self.phisical_dir + "/" + f
            filepath = self.get_filepath(aa_name)
            mixture = Phisical_mixture(aa_name, filepath, self.options.skiplong)
            N += mixture.get_num_components()

            if not self.options.noplot:
                for i in range(0, mixture.get_num_angles()-1):
                    for j in range(i+1, mixture.get_num_angles()):
                        indices = [i,j] # default: phi, psi
                        ofname = mixture.plot_mixture_components(indices, blind=True)
                        print(ofname)
                        self.aa_to_figs[aa_name].append(ofname)

        print("Total num of models is ", N)
        if not self.options.noplot:
            self.dump_latex()

    def run(self):
        if self.options.aa_name == "all" or self.options.aa_name == "ALL":
            self.parse_all_models()

        else:
            mixture =  Phisical_mixture(self.options.aa_name, "../src/Protein_representation/dataset/" + self.options.aa_name)
            if not self.options.noplot:
                mixture.plot_mixture_components(self.options.indices, self.options.blind)


# Main
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-a", "--aa", dest="aa_name", help="Amino acid name--or all to process all of them")
parser.add_argument("--noplot", action="store_true", dest="noplot", default=False, help="Plot Ramachandrans")
parser.add_argument("-b", action="store_true", dest="blind", default=False, help=" Dump pict -- no interactive window")
parser.add_argument("-L", action="store_true", dest="skiplong", default=False, help="Skip long rectangles")

parser.add_argument("--test", action="store_true", dest="test", default=False, help="Test run ... on 3 a.a.")


parser.add_argument("--indices", nargs='+', type=int, default=[0, 1, 2], dest="indices", help="Indices to plot")
options = parser.parse_args()
phiex  = Phisical_explorer(options)

phiex.run()
