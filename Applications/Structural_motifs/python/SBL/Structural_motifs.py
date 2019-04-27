import pdb

from SBL import PALSE
from PALSE import *

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

import numpy as np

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

        if not show_plot:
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
