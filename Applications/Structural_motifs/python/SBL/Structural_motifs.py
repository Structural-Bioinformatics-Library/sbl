import pdb

from SBL import PALSE
from PALSE import *

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

import numpy as np



#i################################################################################
class Structural_motifs_computer_for_list:

    def __init__(self, options):
        self.options = options
        self.tuples = []

        self.scatter_plots = {}
        self.hasse_diagrams = {}

        # make sure output directory for plots exists
        if not os.path.exists(self.options.odir_main):
             os.system( ("mkdir -p %s" % self.options.odir_main) )

        self.odir_plots = "%s/plots"  % self.options.odir_main
        if not os.path.exists(self.odir_plots):
            os.system( ("mkdir -p %s" % self.odir_plots) )

        # we may use one, two or three aligners
        self.aligners = []
        if self.options.aligner == "kpax"     :
            self.aligners.append("kpax")
        elif self.options.aligner == "apurva" :
            self.aligners.append("apurva")
        # kpax and apurva
        elif self.options.aligner == "two" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
        # kpax and apurva and fatact
        elif self.options.aligner == "three" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
            self.aligners.append("fatcat")

        else: sys.exit("Aligner not valid: kpax or apurva or two")

        self.filtration = "cd"
        self.lrmsd_ratio = 0.8
        self.min_motif_size = 10
        self.PD_dist_threshold = 0 # PD distance  threshold


    def load_tuples(self):
        if not self.options.ifname: sys.exit("File not provided: use option -f")
        lines  = open(self.options.ifname, "r").readlines()
        for line in lines:
            if re.search("^#", line): continue
            aux = re.split("\s+", line)
            self.tuples.append(aux)

    def latex(self):

        tex = "\\documentclass{article}\n\\usepackage{graphicx}\n\\usepackage{float}\n\\usepackage[usenames,dvipsnames]{xcolor}\n\\usepackage{fullpage}\n"
        tex += "\\title{}\n\\author{ABS}\n"
        tex += "\\begin{document}\n"

        # process all cases
        for k in self.scatter_plots.iterkeys():

            tex += "\\clearpage\n\\centerline{\includegraphics[width=10cm]{%s}}\n\n" % os.path.split(self.scatter_plots[k])[1]
            hds = self.hasse_diagrams[k]


            tex += "\\begin{center}\n"
            tex += "\\begin{tabular}{cc}\n"

            if len(hds) >= 2:
                pdf1 = os.path.split(hds[0])[1]; pdf2 = os.path.split(hds[1])[1]
                tex += "\includegraphics[width=7cm]{%s} &  \includegraphics[width=7cm]{%s}\\\\\n"  % (pdf1, pdf2)
                tex += "%s & %s\\\\\n" % (pdf1, pdf2)

            if len(hds) >= 4:
                pdf1 = os.path.split(hds[2])[1]; pdf2 = os.path.split(hds[3])[1]
                tex += "\includegraphics[width=7cm]{%s} &  \includegraphics[width=7cm]{%s}\\\\\n"  % (pdf1, pdf2)
                tex += "%s & %s\\\\\n" % (pdf1, pdf2)

            tex += "\end{tabular}\n"
            tex += "\\end{center}\n\n"

        tex += "\\end{document}\n"
        fp = open( ("%s/report.tex" % self.odir_plots), "w")
        fp.write(tex)
        fp.close()

    def run(self):
        # list of cases to process: one case <=> one comparison
        self.load_tuples()


        # process all cases
        for i in range(0, len(self.tuples)):
            self.process_pair_from_4tuple( self.tuples[i] )

        # cleanup
        os.system("rm tmp__persistence_diagram.txt tmp__persistence_diagram.plot tmp__persistence_diagram.pdf tmp__disconnectivity_forest.eps tmp__disconnectivity_forest.pdf score_points.txt iterative_alignment_statistics.txt")

        # check
        print(self.scatter_plots)
        print(self.hasse_diagrams)
        self.latex()



toto



class Structural_motifs_computer_for_pair:

    def __init__(self, options):
        self.pdbid1 = ""
        self.pdbid2 = ""
        self.pdbid12 = ""

    def process_two_structures(self, aligner, aligner_tag, t):
        # output directory
        ifname1 = t[0]; chain1 = t[1]; ifname2 = t[2]; chain2 = t[3]
        odir = "%s/%s/%s-%s--%s-%s" % (self.options.odir_main, aligner_tag, ifname1, chain1, ifname2, chain2)
        if os.path.exists(odir):
            os.system( ("rm %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )

        # run command
        cmd = "%s  --motif-size %s --lrmsd-threshold %s" % (aligner, self.min_motif_size, self.lrmsd_ratio)

        # PDB loader: occupancy policy
        cmd += " --allow-incomplete-chains -p %s" % self.options.occupancy

        # chains
        cmd += " --pdb-file %s/%s --chains %s --pdb-file %s/%s --chains %s --directory-output %s  --module-uid --log" % \
        (self.options.idir, ifname1, chain1, self.options.idir, ifname2, chain2, odir)

        # nb: for CD: PD are identiical, so that we compare the same points of the PD -> dist-threshold = 0
        if self.filtration == "sfd":
            cmd += " --use-sfd-filtration"

        if self.options.show_diagrams:
            cmd += " --show-diagrams"

        print(cmd)
        if self.options.dry:
            sys.exit()
        if self.options.verbose:
            print("Executing ",cmd)
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = sblpyt.find_file_in_output_directory("log.txt",  odir)
        print("Log file:", log_fn)

        # generate and store the pdf files for Hasse diagrams
        hasse1 = Structural_motifs_plotter.generate_hasse_pdf(self.pdbid12, odir, aligner_tag, "hasse_diagram_one.dot", "one", self.odir_plots)
        hasse2 = Structural_motifs_plotter.generate_hasse_pdf(self.pdbid12, odir, aligner_tag, "hasse_diagram_two.dot", "two", self.odir_plots)

        if not self.hasse_diagrams.has_key(self.pdbid12):
            self.hasse_diagrams[self.pdbid12] = [hasse1, hasse2]
        else:
            self.hasse_diagrams[self.pdbid12].append(hasse1)
            self.hasse_diagrams[self.pdbid12].append(hasse2)

        return odir



    # process four - tuple t (pdb1, chain1, pdb2, chain2)
    def process_pair_from_4tuple(self, t):

            self.pdbid1 = re.sub(".pdb", "", t[0])
            self.pdbid2 = re.sub(".pdb", "", t[2])
            self.pdbid12 = "%s-%s" % (self.pdbid1, self.pdbid2)

            scatter_plot_title = "%s-%s" % (self.pdbid1, self.pdbid2)
            ofn_scatter_plot = "%s/%s-%s-p%s.pdf" % (self.odir_plots, self.pdbid1, self.pdbid2, self.options.occupancy)

            motifs_collector = Motifs_calculation_collector(ofn_scatter_plot)
            for aligner in self.aligners:
                if aligner == "kpax":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-kpax.exe", "kpax", t)
                    motifs_collector.process_alignment(odir)
                elif aligner == "apurva":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-apurva.exe", "apurva", t)
                    motifs_collector.process_alignment(odir)
                elif aligner == "fatcat":
                    motifs_collector.process_fatcat_entry(t[0])

            # all aligners used: prepare aggregate figure
            Structural_motifs_plotter.plot(motifs_collector, scatter_plot_title,  ofn_scatter_plot, self.options.show_diagrams)
            self.scatter_plots[self.pdbid12] = ofn_scatter_plot




# Class parsing the results of a structural-motifs run, and storing all the information
#i################################################################################
class Structural_motifs_parser:

    def __init__(self, results_directory, ):
        self.__results_directory__ = results_directory

        self.persistent_motifs = []
        self.aligner = "None"


        self.__initial_alignment_size = 0
        self.__initial_alignment_lrmsd = 0

        self.__motif_indices = []
        self.__motif_lrmsds = []
        self.__motif_sizes = []

        # list of list of resid, for each molecule
        self.__motifs_resids_mol1 = []
        self.__motifs_resids_mol2 = []

        # do not proceed  only for fatcat ... since values artificially stored using function set_size_lrmsd_values()
        if os.path.exists(results_directory):
            # make sure we have the required files: xml and log
            # 1TEN.pdb-A--3HHR.pdb-B/sbl-structural-motifs-chains-kpax__persistent_motifs.xml
            fn_pm = sblpyt.find_file_in_output_directory("persistent_motifs.xml",  self.__results_directory__)
            if not os.path.isfile(fn_pm):
                sys.exit( ("File for persistent motifs not found in dir %s" % results_directory) )
            else:
                print( ("Motif file is %s" % fn_pm) )
            #Log file for  initial alignment
            fn_log = sblpyt.find_file_in_output_directory("log.txt",  self.__results_directory__)
            if not os.path.isfile(fn_log):
                sys.exit( ("Log file for persistent motifs not found in dir %s" % results_directory) )
            else:
                print( ("Log file is %s" % fn_log) )
                self.stats_from_log_file(fn_log)

    def get_initial_alignment_size(self): return self.__initial_alignment_size
    def get_initial_alignment_lrmsd(self): return self.__initial_alignment_lrmsd

    def get_motif_indices(self): return self.__motif_indices
    def get_motif_lrmsds(self): return self.__motif_lrmsds
    def get_motif_sizes(self): return self.__motif_sizes

    def get_aligner(self): return self.aligner


    # special case for fatcat since we only have the total alignment size and lrmsd value
    def set_size_lrmsd_values(self, aligner, s, lrmsd):
        self.aligner = aligner
        self.__initial_alignment_size = s
        self.__initial_alignment_lrmsd = lrmsd

    def stats_from_log_file(self, log_fn):
        alignment_lrmsd_re = re.compile("Alignment lRMSD : (\d+\.\d+)")
        alignment_length_re = re.compile("Alignment length: (\d+)")
        aligner_chain_re = re.compile("sbl-structural-motifs-chains-(\w+)__log.txt")
        aligner_conf_re = re.compile("sbl-structural-motifs-conformations__log.txt")


        aligner_chain_rem = aligner_chain_re.search(log_fn)
        aligner_conf_rem = aligner_conf_re.search(log_fn)
        if aligner_chain_rem:
            self.aligner = aligner_chain_rem.group(1)
        elif aligner_conf_rem:
            self.aligner = "identity"
        else:
            sys.exit(("Could not infer the aligner name from string %s" % log_fn))

        log_file = open(log_fn)
        self.__initial_alignment_size = 0
        self.__initial_alignment_lrmsd = 0
        for line in log_file:
            lrmsd_rem = alignment_lrmsd_re.search(line)
            length_rem = alignment_length_re.search(line)
            if(lrmsd_rem):
                self.__initial_alignment_lrmsd = float(lrmsd_rem.group(1))
                print("Initial alignment lRMSD: %s" % self.__initial_alignment_lrmsd)
            if(length_rem):
                self.__initial_alignment_size = float(length_rem.group(1))
                print("Initial alignment size: %s" % self.__initial_alignment_size)

            # todo: change this ... be removing the salad at the end of the log file
            # due to the structure of the log file, we MUST take the first occurence of the regexp
            if self.__initial_alignment_lrmsd>0 and self.__initial_alignment_size>0: break

        log_file.close()

        #Return initial alignment stats
        return self.__initial_alignment_size, self.__initial_alignment_lrmsd

    def load_motifs(self):
        #For motifs
        database = PALSE_xml_DB()
        database.load_from_directory(self.__results_directory__, ".*motifs.xml")

        #Get all motifs
        self.persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_elements_from_database("persistent_motif"))

        #Record stats
        lrmsd_set = set()
        for pm in self.persistent_motifs:
            size = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "alignment_size", int))
            lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "lrmsd", float))
            motif_index = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "motif_index", int))

            # todo romain: add a comment here; why do we need this trick?
            #to avoid redundant motifs
            if lrmsd[0] in lrmsd_set :
                continue
            lrmsd_set.add(lrmsd[0])

            self.__motif_indices.append(motif_index[0])
            self.__motif_lrmsds.append(lrmsd[0])
            self.__motif_sizes.append(size[0])

            # resids for motif in molecule 1
            tmp = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "first_motif_atoms/item/atom/residue_sequence_number", int))
            resids_motif_mol1 = sorted(set(tmp)) # since multiplicity of each resid = #atoms in that residue
            #print(resids_motif_mol1)
            self.__motifs_resids_mol1.append(resids_motif_mol1)

            # resids for motif in molecule 2
            # resids for motif in molecule 1
            tmp = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "second_motif_atoms/item/atom/residue_sequence_number", int))
            resids_motif_mol2 = sorted(set(tmp)) # since multiplicity of each resid = #atoms in that residue
            #print(resids_motif_mol2)
            self.__motifs_resids_mol2.append(resids_motif_mol2)




    def dump_stats(self):
        print("Motif indices:", self.__motif_indices)
        print("Motif lrmsds:", self.__motif_lrmsds)
        print("Motif sizes:", self.__motif_sizes)

    def get_resids_in_motif(self, mid, dump=True):

        try:
            r = self.__motif_indices.index(mid)
            if dump:
                print( ("\nList of the %s resids in molecule 1 for motif index %s:" % (self.__motif_sizes[r], mid) ))
                print(self.__motifs_resids_mol1[r])

                print( ("List of the %s resids in molecule 2 for motif index %s:" % (self.__motif_sizes[r], mid) ))
                print(self.__motifs_resids_mol2[r])

            return (self.__motifs_resids_mol1[r], self.__motifs_resids_mol2[r])
        except ValueError:
            print( ("\nERROR: index %s not found in list %s" % (mid, self.__motif_indices)) )


# Motif collector
#i################################################################################
class Motifs_calculation_collector:

    ## since we do not have fatact
    #i################################################################################
    fatcat_results = {
        "1FXI" : (63, 3.01),
        "1TEN" : (87, 1.9),
        "3HLA" : (79, 2.81),
        "2AZA" : (87, 3.01),
        "1CEW" : (83, 2.44),
        "1CID" : (100, 3.11),
        "1CRL" : (269, 3.55),
        "2SIM" : (286, 3.07),
        "1BGE" : (100, 3.19),
        "1TIE" : (117, 3.05)
    }

    def __init__(self, ofname_plot):
        self.motifs = []
        self.ofname_plot = ofname_plot

    def get_motifs(self):
        return self.motifs

    def process_alignment(self, odir):
        mp = Structural_motifs_parser(odir)
        mp.load_motifs()
        self.motifs.append(mp)

    def process_fatcat_entry(self, pdb1):
        mp = Structural_motifs_parser("irrelevant")

        if re.sub(".pdb", "", pdb1)  in Motifs_calculation_collector.fatcat_results:
            t = Motifs_calculation_collector.fatcat_results[re.sub(".pdb", "", pdb1) ]
            mp.set_size_lrmsd_values( "fatcat", t[0], t[1] )
            self.motifs.append(mp)
        else:
            sys.exit( ("Following entry unknown in fatcat table %s" % pdb1) )


# Structural motifs plotter
#i################################################################################
class Structural_motifs_plotter:

    Aligner_color = {"apurva":"red" , "kpax":"blue" , "fatcat":"green", "identity":"orange"}

    @staticmethod
    def get_color(aligner):
        if aligner in Structural_motifs_plotter.Aligner_color:
            return Structural_motifs_plotter.Aligner_color[aligner]
        else: sys.exit( ("Aligner %s unknown") % aligner )

    # aggregated scatter plot that may contain the results for several aligners
    @staticmethod
    def plot(motifs_collector, title, ofname_scatter_plot, show_plot=True):
        plt.title(title)

        # successively add the data for all comparisons to the plot
        motifs = motifs_collector.get_motifs()
        for mt in motifs:

            color = Structural_motifs_plotter.get_color(mt.get_aligner())
            label_motifs = "%s motifs" % mt.get_aligner()
            #pdb.set_trace()

            plt.axvline(x=mt.get_initial_alignment_size(), color=color, label=mt.get_aligner())
            plt.axhline(y=mt.get_initial_alignment_lrmsd(), color=color)

            plt.scatter(mt.get_motif_sizes(), mt.get_motif_lrmsds(), marker='+', color=color, label=label_motifs)
            for i, label in enumerate(mt.get_motif_indices()):
                plt.annotate(label, (mt.get_motif_sizes()[i], mt.get_motif_lrmsds()[i]))

        plt.legend(bbox_to_anchor=(0., 1.02, 1., .102), loc=3, ncol=2, mode="expand", borderaxespad=0.)
        plt.savefig(ofname_scatter_plot, bbox_inches="tight", format="pdf")

        if show_plot:
            plt.show()
        plt.close()

    # tag: one or two ie molecule1 or molecule2
    # self.generate_hasse_pdf(odir, "hasse_diagram_one.dot", "one")
    # self.generate_hasse_pdf(odir, "hasse_diagram_two.dot", "two")
    @staticmethod
    def generate_hasse_pdf(pdbid12, idir, aligner_tag, dot_suffix, dot_tag, odir):
        # generate the pdf file
        dot = sblpyt.find_file_in_output_directory(dot_suffix,  idir)
        ofn_hasse_pdf = "%s-%s-hasse-%s.pdf" % (pdbid12, aligner_tag, dot_tag)
        cmd = "dot %s -Tpdf -o %s/%s" % (dot, odir, ofn_hasse_pdf)
        os.system(cmd)

        # return the pdf file of the Hasse diagram generated
        dot_pdf = sblpyt.find_file_in_output_directory(ofn_hasse_pdf,  odir)
        return dot_pdf

    # score plot
    @staticmethod
    def score_plot(odir):
        print("Score plot:")
        score = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__score.txt" % odir), unpack=True)
        plt.plot(score)
        plt.xlabel('CA rank')
        plt.ylabel('s_ij')
        plt.show()

    @staticmethod
    def CA_distance_plot(odir):
        print("CA distance plots:")

        CA_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__CA_distance_one.txt" % odir), unpack=True)
        CA_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__CA_distance_two.txt" % odir), unpack=True)

        plt.subplot(121)
        plt.plot(CA_one)
        plt.xlabel('CA rank')
        plt.ylabel('|CA_i - CA_j|')
        plt.subplot(122)
        plt.plot(CA_two)
        plt.xlabel('CA rank')
        plt.ylabel('|CA_i\' - CA_j\'|')
        plt.tight_layout()
        plt.show()

    @staticmethod
    def sequence_shift_plot(odir):

        print("Sequence shift plots:")
        seqshift_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__resid_diff_one.txt" % odir), unpack=True)
        seqshift_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__resid_diff_two.txt" % odir), unpack=True)

        plt.subplot(121)
        plt.plot(seqshift_one)
        plt.xlabel('CA rank')
        plt.ylabel('|i - j|')
        plt.subplot(122)
        plt.plot(seqshift_two)
        plt.xlabel('CA rank')
        plt.ylabel('|i\' - j\'|')
        plt.tight_layout()
        plt.show()

    @staticmethod
    def plot_persistence_diagrams(odir):
        print("Persistence diagrams:")
        pd_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__2__persistence_diagram.txt" % odir), unpack=True)
        pd_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__3__persistence_diagram.txt" % odir), unpack=True)

        plt.scatter(pd_one[1], pd_one[2], marker="+")
        plt.scatter(pd_two[1], pd_two[2], marker="+", color="red")
        plt.show()
