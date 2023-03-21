import pdb

from SBL.PALSE import *

from SBL.SBL_pytools import SBL_pytools as sblpyt

import numpy as np
import shutil

# List of classes
#i################################################################################
# todo:  check aligner vs aligner_exe
"""
class Structural_motifs_general_options: options used in the exe sbl-motifs-*.exe
class Structural_motifs_res_triple: triple aligner+pdb1_pdb2+odir
class Structural_motifs_computer_for_pair: calling the  sbl-motifs-*.exe for a pair
class Structural_motifs_computer_for_list: calling the  sbl-motifs-*.exe for a list
class Structural_motifs_parser: persistent_motifs.xml *log.txt
class Structural_motifs_sets:
class Structural_motifs_plot_utils: dot file + __score.txt __CA_distance_one.txt __CA_distance_two.txt
class Structural_motifs_renderer:
"""
#i################################################################################

#i################################################################################
# Utilities: options and directories
#i################################################################################
# smgo
class Structural_motifs_general_options:

    # Map of default options
    def __init__(self):
        self.options = {
            # Input
            "input_dir" : "",
            "input_list" : "",

            # PDB files
            "occupancy_policy" : 4,

            # Algo used and options
            "mode" : "proteins-kpax",

            "use_sfd" : False,
            "min_motif_size" : 10,
            "lrmsd_ratio" : 0.8,
            "pd_dist_threshold" : 0.8,
            "show_diagrams" : False,
            "odir_root" : "results",

            # General
            "verbose" : False,
            "dry" : False
        }
        self.modes = {"conformations", "proteins-kpax", "proteins-apurva", "proteins-two", "proteins-three"}
        self.update_mode(self.options["mode"])

    def __str__(self):
        return str(self.options)

    # Modes: conformations,  proteins-kpax, proteins-apurva, proteins-two (ie kpax+apurva), proteins-three (ie kpax+apurva+fatcat)"
    def update_mode(self, mode):
        if not mode in self.modes: sys.exit( ("Unknow mode %s" % mode) )
        self.options["mode"] = mode

        if mode == "conformations":
            self.options["aligner"] = "identity"
            self.options["exe"] = shutil.which("sbl-structural-motifs-conformations.exe")

        elif mode == "proteins-kpax":
            self.options["aligner"] = "kpax"
            self.options["exe"] = shutil.which("sbl-structural-motifs-chains-kpax.exe")

        elif mode == "proteins-apurva":
            self.options["aligner"] = "apurva"
            self.options["exe"] = shutil.which("sbl-structural-motifs-chains-apurva.exe")

        else:
            print("To be implemented"); sys.exit()


    def get(self, key):
        if key in self.options.keys():
            return self.options[key]
        else:
            print( ("Unknown key %s" % key) )
            sys.exit()
            return ""

    def set(self, key, value):
        if key in self.options.keys():
            self.options[key] = value
        else:
            print( ("Unknown key %s" % key) )
            sys.exit()


    # Options passed from the command line
    def update_options(self, options_dic):

        # Checking options
        old_keys = set(self.options.keys())
        new_keys = set(options_dic.keys()) # old

        if len(list(new_keys - old_keys)):
            print( "options introduced, exiting:", new_keys-old_keys )
            sys.exit()

        # Update values and check that no keys were introduced
        self.options.update( options_dic )

        self.update_mode(self.options["mode"])

    # four_tuple, example: ['1n75.pdb', 'A', '3afh.pdb', 'A']
    def prepare_directories(self, four_tuple):
        pdb1 = os.path.split(four_tuple[0])[1]; chain1 = four_tuple[1];
        pdb2 = os.path.split(four_tuple[2])[1]; chain2 = four_tuple[3]
        pdbid1 = re.sub(".pdb", "", os.path.split(pdb1)[1])
        chain1 = chain1

        pdbid2 = re.sub(".pdb", "", os.path.split(pdb2)[1])
        chain2 = chain2

        pdbid1_pdbid2 = "%s-%s" % (pdbid1, pdbid2)

        cd_sfd_tag = "cd"
        if self.options.get("use_sfd"):
             cd_sfd_tag = "sfd"
        odir = "%s/%s-%s/%s-%s--%s-%s" % (self.options["odir_root"], self.options.get("aligner"), cd_sfd_tag, pdbid1, chain1, pdbid2, chain2)
        if os.path.exists(odir):
            os.system( ("rm %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )
        return (pdbid1_pdbid2, odir)


#i################################################################################
# Class processe a tuple (pdb1, chain1, pdb2, chain2)
#i################################################################################
class Structural_motifs_res_triple:
    def __init__(self,  aligner, pdb1_pdb2, odir):
        self.aligner = aligner
        self.pdb1_pdb2 =  pdb1_pdb2
        self.odir =  odir

    def __str__(self):
        return "Res-triple:<%s|%s|%s>" % (self.aligner, self.pdb1_pdb2, self.odir)


    def dump(self):
        print("\nRes-triple:")
        print("Aligner:", self.aligner)
        print("Concatenation of pdb ids:", self.pdb1_pdb2)
        print("Output directory:", self.odir)


# Nb: individual calculation requires the input dir and the 4-tuple, independently
class Structural_motifs_computer_for_pair:

    def __init__(self,  sm_gen_options):
        self.smgo = sm_gen_options

       # shared directory for plots
        self.odir_plots = "%s/plots"  % self.smgo.get("odir_root")
        if not os.path.exists(self.odir_plots):
            os.system( ("mkdir -p %s" % self.odir_plots) )

    def process_two_structures(self, four_tuple):
        # output directory
        pdb1 = four_tuple[0]; chain1 = four_tuple[1]; pdb2 = four_tuple[2]; chain2 = four_tuple[3]

        (pdbid1_pdbid2, odir) = self.smgo.prepare_directories(four_tuple)
        #sys.exit( ("finally %s %s" % (pdbid1_pdbid2, odir) ) )

        # run command
        cmd = "%s  --motif-size %s --lrmsd-threshold %s" % \
            (self.smgo.get("exe"), self.smgo.get("min_motif_size"), self.smgo.get("lrmsd_ratio"))

        # PDB loader: occupancy_policy policy
        cmd += " --allow-incomplete-chains -p %s" % self.smgo.get("occupancy_policy")

        # chains
        cmd += " --pdb-file %s/%s --chains %s --pdb-file %s/%s --chains %s --directory-output %s  --module-uid --log" % \
        (self.smgo.get("input_dir"), pdb1, chain1, self.smgo.get("input_dir"), pdb2, chain2, odir)

        # nb: for CD: PD are identiical, so that we compare the same points of the PD -> dist-threshold = 0
        if self.smgo.get("use_sfd"):
            cmd += " --use-sfd-filtration"

        if self.smgo.get("show_diagrams"):
            cmd += " --show-diagrams"

        print(cmd)
        if self.smgo.get("dry"):
            sys.exit()
        if self.smgo.get("verbose"):
            print("Executing ",cmd)
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = sblpyt.find_file_in_output_directory("log.txt",  odir)
        print("Log file:", log_fn)

        return Structural_motifs_res_triple(self.smgo.get("aligner"), pdbid1_pdbid2, odir)

    def process_two_structures_several_aligners(self, t):
        res_triples = []
        for aligner in self.aligners:
            if aligner == "kpax":
                self.smgo.set("exe",  "sbl-structural-motifs-chains-kpax.exe")
                (pdbid1_pdbid2, odir) = self.process_two_structures(t)
                odirs.append( Structural_motifs_res_triple("kpax", pdbid1_pdbid2, odir) )
            elif aligner == "apurva":
                self.smgo.set("exe", "sbl-structural-motifs-chains-apurva.exe")
                (pdbid1_pdbid2, odir) = self.process_two_structures(t)
                odirs.append( Structural_motifs_res_triple("apurva", pdbid1_pdbid2, odir) )
            elif aligner == "fatcat":
                odirs.append( Structural_motifs_res_triple("fatcat", None, None) )
        return res_triples



            # # all aligners used: prepare aggregate figure
            # scatter_plot_title = "%s-%s" % (self.pdbid1, self.pdbid2)
            # ofn_scatter_plot = "%s/%s-%s-p%s.pdf" % (self.odir_plots, self.pdbid1, self.pdbid2, self.smgo.occupancy_policy)
            # motifs_sets = Structural_motifs_sets(ofn_scatter_plot)
           # Structural_motifs_plot_utils.plot(motifs_sets, scatter_plot_title,  ofn_scatter_plot, self.smgo.show_diagrams)
            # self.scatter_plots[pdbid1_pdbid2] = ofn_scatter_plot





#i################################################################################
# Process a list of pairs located in the given directory
# Preparing the latex report
#i################################################################################
# todo: use  idir
class Structural_motifs_computer_for_list:


    def __init__(self, smgo): #,  idir, ifn_list):
        self.smgo = smgo

        self.tuples = []
        self.res_triples = []

    def __str__(self):
        tmp = ""
        for r in self.res_triples:
            tmp += str(r) + "\n"
        return tmp


    def load_tuples_list(self):
        ifn_list = self.smgo.get("input_list")
        if not ifn_list: sys.exit("File not provided: use option -f")
        lines  = open(ifn_list, "r").readlines()
        for line in lines:
            if re.search("^#", line): continue
            aux = re.split("\s+", line.rstrip())
            if len(aux) != 4:
                print(line)
                print(aux)
                sys.exit("Expected per line: pdb1 chain1 pdb2 chain2")
            # add the input directory
            #bux = ("%s/%s" % (self.smgo.get("input_dir"), aux[0]), aux[1], "%s/%s" % (self.smgo.get("input_dir"), aux[2]), aux[3])
            self.tuples.append( aux )


    def run(self):
        # list of cases to process: one case <=> one comparison
        self.load_tuples_list()

        # process all cases
        sm_for_pairs = Structural_motifs_computer_for_pair(self.smgo)
        for i in range(0, len(self.tuples)):
            # todo: re-insert __several_aligners
            #self.process_two_structures_several_aligners( self.tuples[i] )

            res_triple = sm_for_pairs.process_two_structures( self.tuples[i] )
            print(str(res_triple))
            self.res_triples.append(res_triple)
        #print(str(self.res_triples))
        return self.res_triples

    def get_res_triples(self):
        return self.res_triples

#i################################################################################
# Class parsing the results of one structural-motifs run, and storing all the information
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

    # extracts the global stats on this run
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

    def load_persistent_motifs(self):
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

            # old: reids from atom list; the xml now contains the list of resids
            # resids for motif in molecule 1
            # tmp = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "first_motif_atoms/item/atom/residue_sequence_number", int))
            # resids_motif_mol1 = sorted(set(tmp)) # since multiplicity of each resid = #atoms in that residue
            # #print(resids_motif_mol1)
            # self.__motifs_resids_mol1.append(resids_motif_mol1)

            res_ids_1 = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "first_motif_resids/item", int))
            self.__motifs_resids_mol1.append(res_ids_1)

            # # resids for motif in molecule 2
            # tmp = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "second_motif_atoms/item/atom/residue_sequence_number", int))
            # resids_motif_mol2 = sorted(set(tmp)) # since multiplicity of each resid = #atoms in that residue
            # #print(resids_motif_mol2)
            # self.__motifs_resids_mol2.append(resids_motif_mol2)

            res_ids_2 = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "second_motif_resids/item", int))
            self.__motifs_resids_mol1.append(res_ids_2)


    def dump_stats(self):
        print("Motif indices:", self.__motif_indices)
        print("Motif lrmsds:", self.__motif_lrmsds)
        print("Motif sizes:", self.__motif_sizes)

    def get_motif_lrmsd(self, mid):
        try:
            r = self.__motif_indices.index(mid)
            return self.__motif_lrmsds(r)
        except ValueError:
            print( ("\nERROR: index %s not found in list %s" % (mid, self.__motif_indices)) )

     # was   get_resids_in_motif
    def get_motif_resids(self, mid, dump=True):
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
# Uses one Structural_motifs_parser for each directory parsed
#i################################################################################
class Structural_motifs_sets:

    ## since we do not have fatact
    ## Static attribute of the class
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

    def __init__(self, res_triples_list):
        self.motifs = []

        # Res_triple: Res_triple(aligner, pdbid1_pdbid2, odir)
        self.res_triples_list = res_triples_list


        # loading results from a lit of results_triple
        for t in res_triples_list:
            if t.aligner == "facat":
                aux = re.split("-", t.pdbid1_pdbid2)
                self.process_fatcat_entry(aux[1])
            else:
                self.collect_motifs_computed(t.odir)

    def get_motifs(self):
        return self.motifs

    # processes the output of our program
    # was: process_alignment
    def collect_motifs_computed(self, odir):
        mp = Structural_motifs_parser(odir)
        mp.load_persistent_motifs()
        self.motifs.append(mp)

    # for fatcat motifs only since we do not have the executable
    # was process_fatcat_entry
    def collect_motifs_fatcat(self, pdb1):
        mp = Structural_motifs_parser("irrelevant")

        # if re.sub(".pdb", "", pdb1)  in Structural_motifs_sets.fatcat_results:
        #     t = Structural_motifs_sets.fatcat_results[re.sub(".pdb", "", pdb1) ]
        #     mp.set_size_lrmsd_values( "fatcat", four_tuple[0], four_tuple[1] )
        #     self.motifs.append(mp)
        # else:
        #     sys.exit( ("Following entry unknown in fatcat table %s" % pdb1) )

        if pdb1 in Structural_motifs_sets.fatcat_results:
            t = Structural_motifs_sets.fatcat_results[re.sub(".pdb", "", pdb1) ]
            mp.set_size_lrmsd_values( "fatcat", t[0], t[1] )
            self.motifs.append(mp)
        else:
            sys.exit( ("Following entry unknown in fatcat table %s" % pdb1) )





#i################################################################################
# Structural motifs plot_utils
#i################################################################################
class Structural_motifs_plot_utils:

    Aligner_color = {"apurva":"red" , "kpax":"blue" , "fatcat":"green", "identity":"orange"}

    @staticmethod
    def get_color(aligner):
        if aligner in Structural_motifs_plot_utils.Aligner_color:
            return Structural_motifs_plot_utils.Aligner_color[aligner]
        else: sys.exit( ("Aligner %s unknown") % aligner )

    # aggregated scatter plot that may contain the results for several aligners
    @staticmethod
    def scatter_plot_lrmsd_size(motifs_sets, title, ofname_scatter_plot, show_plot=True):
        plt.title(title)

        # successively add the data for all comparisons to the plot
        motifs = motifs_sets.get_motifs()
        for mt in motifs:

            color = Structural_motifs_plot_utils.get_color(mt.get_aligner())
            label_motifs = "%s motifs" % mt.get_aligner()

            plt.axvline(x=mt.get_initial_alignment_size(), color=color, label=mt.get_aligner())
            plt.axhline(y=mt.get_initial_alignment_lrmsd(), color=color)

            plt.xlabel("Num. a.a.")
            plt.ylabel("lRMSD")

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
    def generate_hasse_pdf(pdbid12, idir, aligner, dot_suffix, dot_tag, odir):
        # generate the pdf file
        dot = sblpyt.find_file_in_output_directory(dot_suffix,  idir)
        ofn_hasse_pdf = "%s-%s-hasse-%s.pdf" % (pdbid12, aligner, dot_tag)
        cmd = "dot %s -Tpdf -o %s/%s" % (dot, odir, ofn_hasse_pdf)
        os.system(cmd)

        # return the pdf file of the Hasse diagram generated
        dot_pdf = sblpyt.find_file_in_output_directory(ofn_hasse_pdf,  odir)
        return dot_pdf

    # score plot
    @staticmethod
    def score_plot(odir):
        print("Score plot:")

        ifn = sblpyt.find_file_in_output_directory("__score.txt", odir)
        score = np.loadtxt(ifn, unpack=True)

        plt.plot(score)
        plt.xlabel('CA rank')
        plt.ylabel('s_ij')
        plt.show()

    @staticmethod
    def CA_distance_plot(odir):
        print("CA distance plots:")

        ifn_one = sblpyt.find_file_in_output_directory("__CA_distance_one.txt", odir)
        CA_one = np.loadtxt( ifn_one, unpack=True)

        ifn_two = sblpyt.find_file_in_output_directory("__CA_distance_two.txt", odir)
        CA_two = np.loadtxt( ifn_two,  unpack=True)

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
        ifn_one = sblpyt.find_file_in_output_directory("resid_diff_one.txt", odir)
        seqshift_one = np.loadtxt(ifn_one, unpack=True)

        ifn_two = sblpyt.find_file_in_output_directory("resid_diff_two.txt", odir)
        seqshift_two = np.loadtxt( ifn_two, unpack=True)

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


# Rendering a calculation
#i################################################################################
class Structural_motifs_renderer:
    def __init__(self, res_triples):
        self.res_triples = res_triples

    # Function typically used in the jupyter notebook
    # idir    results/kpax-cd/1TEN-A--3HHR-B
    @staticmethod
    def render_pairwise_comparison_one_aligner(res_triple):
        # load motifs
        motifs_sets = Structural_motifs_sets( [res_triple] )

        aligner = res_triple.aligner
        iodir = res_triple.odir
        pdb1_pdb2 = res_triple.pdb1_pdb2

        ofn_scatter_plot = "%s/size-vs-lrmsd-scatter-plot.pdf" % iodir
        print("Generating the scatter plot " + ofn_scatter_plot)

        init_size = motifs_sets.get_motifs()[0].get_initial_alignment_size()
        init_lrmsd = motifs_sets.get_motifs()[0].get_initial_alignment_lrmsd()

        stats_lrmsd = motifs_sets.get_motifs()[0].get_motif_lrmsds()
        stats_size = motifs_sets.get_motifs()[0].get_motif_sizes()

        # perform the scatter plot lrmsd x size
        Structural_motifs_plot_utils.scatter_plot_lrmsd_size(motifs_sets, pdb1_pdb2,  ofn_scatter_plot)

        # score plot + CA_distance plot + seq shift plot
        Structural_motifs_plot_utils.score_plot(iodir)
        Structural_motifs_plot_utils.CA_distance_plot(iodir)
        Structural_motifs_plot_utils.sequence_shift_plot(iodir)

        # todo
        # hasse1 = Structural_motifs_plot_utils.generate_hasse_pdf(pdb1_pdb2, iodir, aligner, "hasse_diagram_one.dot", "one", iodir)
        # hasse2 = Structural_motifs_plot_utils.generate_hasse_pdf(pdb1_pdb2, iodir, aligner, "hasse_diagram_two.dot", "two", iodir)
        # print("Disconnectivity forest and Hasse diagram of motifs for both structures:")
        # images = []
        # images.append( sblpyt.find_and_convert("__2__disconnectivity_forest.eps", iodir, 100) )
        # images.append( sblpyt.find_and_convert("__3__disconnectivity_forest.eps", iodir, 100) )
        # images.append( sblpyt.find_and_convert("-hasse-one.pdf", iodir, 100) )
        # images.append( sblpyt.find_and_convert("-hasse-two.pdf", iodir, 100) )
        # sblpyt.show_row_n_images(images, 100)


        # Intitial alignment: size and lrmsd
        return (stats_size, stats_lrmsd)


    # one cmp but
    # pairwise_comparison_whole_analysis_multiple_aligners
    def render_aggregate_scatter_plot(self, res_triples):

        # todo: check pieces of information are coherent for all triples
        rest = res_triple[0]
        aligner = rest.aligner
        iodir = rest.odir
        pdb1_pdb2 = rest.pdb1_pdb2

        motifs_sets = Structural_motifs_sets( res_triples )

        # all aligners used: prepare aggregate figure
        scatter_plot_title = "%s-%s" % (self.pdbid1, self.pdbid2)
        ofn_scatter_plot = "%s/%s-p%s.pdf" % (iodir, pdb1_pdb2, self.smgo.get("occupancy_policy"))

        Structural_motifs_plotter.plot(motifs_sets, scatter_plot_title,  ofn_scatter_plot, self.smgo.get("show_diagrams"))
        self.scatter_plots[pdbid1_pdbid2] = ofn_scatter_plot
