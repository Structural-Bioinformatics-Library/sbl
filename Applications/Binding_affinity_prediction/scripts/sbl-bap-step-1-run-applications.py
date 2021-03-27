#\sbl_add_program_to_Applications{sbl-bap-step-1-run-applications.py, Runs applications from the SBL on PDB files. Results in a hierarchy of directories and files. , Binding_affinity_prediction}

#!/usr/bin/python3


import sys
import os
import optparse
import multiprocessing as mp
import shutil

from SBL import PDB_complex_to_unbound_partners_matchings as cup_match
from SBL import Binding_affinity_utils as ba_utils

"""
Runs various SBL programs on the data to be analysed in the context of
affinity prediction or Delta Delta G prediction

"""
class SBL_runner_for_affinity(object):
  
    
    def __init__(self, icfp=None, pdp=None, sfp=None, nbp=1, bo=False, gca=False,
                 verb=False, alt={}, ep=None, opi=4, aip=False):
        self._id_and_chains_fpath   = icfp if icfp is None else os.path.abspath(icfp)
        self._pdb_dir_path          = pdp if pdp is None else os.path.abspath(pdp)
        self._solv_fpath            = sfp if sfp is None else os.path.abspath(sfp)
        self._nb_process            = nbp
        self._bound_only            = bo
        self._get_contacts_area     = gca
        self._directory_output      = os.getcwd()
        self._overwrite             = False
        self._verbose               = verb
        self._defined_alternates    = alt
        # see the SBL's doc (1 = All, 2 = forbidden, 3 = None, 4 = Max, 5 = min)
        self._occupancy_policy      = opi
        #
        self._exec_path             = ep if ep is None else os.path.abspath(ep)
        self._vorshell                = None
        self._vorlume_wo              = None
        self._aligner_path            = None
        # self._intervor                = None
        self._vorshell_opts           = None
        self._bound_vorlume_wo_opts   = None
        # self._intervor_opts           = None
        self._unbound_vorlume_wo_opts = None
        self._runner = None
        #
        self._current_out_dir = None
        self._current_bound_partner_r_chains = None
        self._current_bound_partner_l_chains = None
        self._current_complex_pdb_file_path = None
        #

    def parse_command_line(self):
        
        parser = optparse.OptionParser(description="Run SBL binaries for affinity prediction.")
        parser.add_option("-v", "--verbose", dest="verbose", action="store_true", help="Verbose output")

       

        group_inputs = optparse.OptionGroup(parser, "Input Data")
        group_inputs.add_option("-i", "--ids-and-chains-file-path", dest="id_and_chains_fpath",
                                  help="File containing the PDB ids and chains of the complexes and unbound partners")
        group_inputs.add_option("-p", "--pdb-dir-path", dest="pdb_dir_path", action="store", type=str,
                                  help="Directory containing the PDB files")
        group_inputs.add_option("-s", "--solvation-file-path", dest="solv_fpath", action="store", type=str,
                                   help="Annotation file for the atomic solvation parameters")
        group_inputs.add_option("-o", "--occupancy-policy", dest="occupancy_policy", action="store", type=int,
                                  help="Occupancy policy for atoms to be passed to the SBL executables", default=4)
        parser.add_option_group(group_inputs)
        
        
        group_outputs = optparse.OptionGroup(parser, "Output Data")
        group_outputs.add_option("-d", "--directory-output", dest="directory_output", action="store",
                                 help="Path to the output directory", default=".")       
        group_outputs.add_option("-O", "--Overwrite", dest="overwrite", action="store_true",
                                 help="Force the program to overwrite existing data", default=False)
        parser.add_option_group(group_outputs)

        
        group_executables = optparse.OptionGroup(parser, "Executables Path")
        group_executables.add_option("-x", "--executables-path", dest="exec_path", action="store", type=str,
                                       help="Location of the executable to be run (if not provided, $SBL_BIN_DIR must be set)",
                                       default=None)
        group_executables.add_option("--vorlume-path", dest="vorlume_path", action="store", type=str,
                                       help="Location of the executable sbl-vorlume-pdb-whole-output.exe",
                                       default=None)
        group_executables.add_option("--vorshell-path", dest="vorshell_path", action="store", type=str,
                                       help="Location of the executable sbl-vorshell-bp-ABW-atomic.exe",
                                       default=None)
        group_executables.add_option("--aligner-path", dest="aligner_path", action="store", type=str,
                                       help="Location of the executable sbl-match-PDB-residues-and-atoms.exe",
                                       default=None)
        parser.add_option_group(group_executables)


        
        group_compute = optparse.OptionGroup(parser, "Computation Parameters")
        group_compute.add_option("-n", "--nb-process", dest="nb_process", action="store", type=int,
                                   help="Number of parallel processes to spawn", default=1)
        group_compute.add_option("-b", "--bound-only", dest="bound_only", action="store_true",
                                   help="Do not run on the unbound structures")
        group_compute.add_option("-c", "--contacts-area", dest="get_contacts_area", action="store_true",
                                   help="Compute the area of the Voronoi facet between atoms and residues")
        parser.add_option_group(group_compute)

        
        (options, args) = parser.parse_args()
        
        if not options.id_and_chains_fpath:
            parser.error("option -i/--ids-and-chains-file-path is required")
        if not options.pdb_dir_path:
            parser.error("option -p/--pdb-dir-path is required")
        if not options.solv_fpath:
            parser.error("option -s/--solvation-file-path is required")
        self._id_and_chains_fpath = options.id_and_chains_fpath
        self._pdb_dir_path = options.pdb_dir_path
        self._solv_fpath = options.solv_fpath
        self._nb_process = options.nb_process
        self._bound_only = options.bound_only
        self._get_contacts_area = options.get_contacts_area
        self._directory_output = os.path.abspath(options.directory_output)
        self._overwrite = options.overwrite
        self._verbose = options.verbose       
        self._exec_path = options.exec_path
        if options.vorlume_path and os.path.isfile(options.vorlume_path):
            self._vorlume_wo = os.path.abspath(options.vorlume_path)
        if options.vorshell_path and os.path.isfile(options.vorshell_path):
            self._vorshell = os.path.abspath(options.vorshell_path)
        if options.aligner_path and os.path.isfile(options.aligner_path):
            self._aligner_path = os.path.abspath(options.aligner_path)
        self._occupancy_policy = options.occupancy_policy
        
    def _run_match(self, match_object):
        match_object.write_matchings_files()

    def _prepare_runner(self, options_template, ex, file_path, chainsa, chainsb, out_dir, option_alternates):
        opts = "-f %s " % file_path 
        opts += options_template.replace("_PARTS1_", chainsa).replace("_PARTS2_", chainsb)
        opts = opts.replace("_OUT_DIR_", out_dir)
        opts += option_alternates
        self._runner.bind_args_to_executable(opts, ex)


    def _prepare_bound_run(self, entry, option_alternates, complex_pdb_id):
        self._current_bound_partner_r_chains = entry.find("chainsA").text
        self._current_bound_partner_l_chains = entry.find("chainsB").text
        self._current_complex_pdb_file_path = os.path.join(self._pdb_dir_path, complex_pdb_id + ".pdb")

        self._current_out_dir = os.path.join(self._directory_output, "%s_%s_%s" % \
                                             (complex_pdb_id,
                                              self._current_bound_partner_r_chains,
                                              self._current_bound_partner_l_chains))
        if os.path.exists(self._current_out_dir):
            if not self._overwrite:
                print("Directory %s already_exists. Skipped." % self._current_out_dir)
                return
            else:
                shutil.rmtree(self._current_out_dir)
            
        else:
            os.makedirs(self._current_out_dir)

        self._prepare_runner(self._vorshell_opts, self._vorshell,
                             self._current_complex_pdb_file_path,
                             self._current_bound_partner_r_chains,
                             self._current_bound_partner_l_chains,
                             self._current_out_dir,
                             option_alternates)

        self._prepare_runner(self._bound_vorlume_wo_opts, self._vorlume_wo,
                             self._current_complex_pdb_file_path,
                             self._current_bound_partner_r_chains,
                             self._current_bound_partner_l_chains,
                             self._current_out_dir,
                             option_alternates)    

        # self._prepare_runner(self._intervor_opts, self._intervor,
        #                      self._current_complex_pdb_file_path,
        #                      self._current_bound_partner_r_chains,
        #                      self._current_bound_partner_l_chains,
        #                      self._current_out_dir,
        #                      option_alternates)    

    # NB: Assumes out_dir has been created by prepare_unbound_run()
    def _prepare_unbound_run(self, entry, option_alternates, complex_pdb_id):
        unbound_partner_r_pdb_id = entry.find("UnboundPDBA").text
        unbound_partner_l_pdb_id = entry.find("UnboundPDBB").text
        unbound_partner_r_chains = entry.find("chainsUA").text
        unbound_partner_l_chains = entry.find("chainsUB").text

        matchers = []

        # complex_pdb_file_path = os.path.join(self._pdb_dir_path, complex_pdb_id + ".pdb")
        unbound_receptor_pdb_path = os.path.join(self._pdb_dir_path, unbound_partner_r_pdb_id + ".pdb")
        unbound_ligand_pdb_path = os.path.join(self._pdb_dir_path, unbound_partner_l_pdb_id + ".pdb")


        id_and_chains = "%s_%s" % (unbound_partner_r_pdb_id, unbound_partner_r_chains)
        sub_out_dir = os.path.join(self._current_out_dir, id_and_chains)
        os.makedirs(sub_out_dir)

        self._prepare_runner(self._unbound_vorlume_wo_opts, self._vorlume_wo,
                             unbound_receptor_pdb_path,
                             unbound_partner_r_chains, "", sub_out_dir,
                             option_alternates)
        #
        id_and_chains = "%s_%s" % (unbound_partner_l_pdb_id, unbound_partner_l_chains)
        sub_out_dir = os.path.join(self._current_out_dir, id_and_chains)
        os.makedirs(sub_out_dir)

        self._prepare_runner(self._unbound_vorlume_wo_opts, self._vorlume_wo,
                             unbound_ligand_pdb_path, "",
                             unbound_partner_l_chains, sub_out_dir,
                             option_alternates)

        # NB: parameter "occ" occupancy policy < 1" see
        # SBL::Models::PDB_file_loader
        receptor_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(self._aligner_path,
                                                                             self._current_complex_pdb_file_path,
                                                                             unbound_receptor_pdb_path,
                                                                             self._current_bound_partner_r_chains,
                                                                             unbound_partner_r_chains,
                                                                             self._current_out_dir, occ=self._occupancy_policy,
                                                                             #tod=os.path.join(self._current_out_dir, "_tmp_receptor"),
                                                                             verb=self._verbose)
        matchers.append(receptor_matcher)

        ligand_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(self._aligner_path,
                                                                           self._current_complex_pdb_file_path,
                                                                           unbound_ligand_pdb_path,
                                                                           self._current_bound_partner_l_chains,
                                                                           unbound_partner_l_chains, 
                                                                           self._current_out_dir, occ=self._occupancy_policy,
                                                                           #tod=os.path.join(self._current_out_dir, "_tmp_ligand_mod"),
                                                                           verb=self._verbose)
        matchers.append(ligand_matcher)
        # parallel execution of the matchers
        if self._nb_process == 1:
            map(self._run_match, matchers)
        else:
            pool = mp.Pool(self._nb_process)
            pool.map(self._run_match, matchers)


    def _init(self):
        self._runner = ba_utils.Exec_runner(nb_cores=self._nb_process, verbose=self._verbose)
        
        if self._id_and_chains_fpath is None:
            sys.exit("SBL_runner_for_affinity Error: id_and_chains_fpath must be specified")
        if self._pdb_dir_path is None:
            sys.exit("SBL_runner_for_affinity Error: pdb_dir_path must be specified")
        if self._solv_fpath is None:
            sys.exit("SBL_runner_for_affinity Error: solv_fpath must be specified")
        if not self._exec_path and (not self._vorshell or not self._vorlume_wo or not self._aligner_path):
            try:
                EXEC_DIR = os.environ["SBL_BIN_DIR"]
            except KeyError:
                sys.exit("Error: no path to the exectuables was provided (-x flag) and $SBL_BIN_DIR is not set")
        else:
            EXEC_DIR = self._exec_path

        solv_fname = os.path.splitext(os.path.basename(self._solv_fpath))[0]
        self._vorshell_opts            = ("--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ --no-boundary-shell "
                                          "-v -l --hetatoms -p %s --volume --packing -d _OUT_DIR_" % \
                                          self._occupancy_policy)
        # DEBUG
        # self._vorshell_opts += "--patch-viewer vmd"
        #
        self._bound_vorlume_wo_opts    = ("--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --annotations-file %s "
                                          "-p %s -d _OUT_DIR_" % \
                                          # "-o %s%s -p %s -d _OUT_DIR_" % \
                                          # (self._solv_fpath, "sbl-vorlume_", solv_fname, self._occupancy_policy))
                                          (self._solv_fpath, self._occupancy_policy))

        # DEBUG
        # self._bound_vorlume_wo_opts += " --boundary-viewer vmd"
        #
        # self._intervor_opts            = ("--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ -v -l --hetatoms -p %s "
        #                                   "--extra-interfaces -d _OUT_DIR_" % \
        #                                   self._occupancy_policy)
        # self._unbound_vorlume_wo_opts  = ("--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --annotations-file %s -o %s%s "
        self._unbound_vorlume_wo_opts  = ("--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --annotations-file %s "
                                          "-p %s -d _OUT_DIR_" % \
                                          # (self._solv_fpath, "sbl-vorlume_", solv_fname, self._occupancy_policy))
                                          (self._solv_fpath, self._occupancy_policy))
        #
        if self._get_contacts_area:
            self._bound_vorlume_wo_opts += " --restrictions-area"
            self._unbound_vorlume_wo_opts += " --restrictions-area"
        #
        if not self._vorshell:
            self._vorshell   = os.path.join(EXEC_DIR, "sbl-vorshell-bp-ABW-atomic.exe")
        if not self._vorlume_wo:
            self._vorlume_wo = os.path.join(EXEC_DIR, "sbl-vorlume-pdb-whole-output.exe")
        if not self._aligner_path:
            self._aligner_path = os.path.join(EXEC_DIR, "sbl-match-PDB-residues-and-atoms.exe")
        # self._intervor = os.path.join(EXEC_DIR, "sbl-intervor-ABW-atomic.exe")
        self._runner.add_exec(self._vorshell)
        self._runner.add_exec(self._vorlume_wo)
        # self._runner.add_exec(self._intervor)


    def run(self):
        self._init()
        
        ids_and_chains_path, ids_and_chains_fname = os.path.split(self._id_and_chains_fpath)
        db = ba_utils.prepare_PALSE_database(ids_and_chains_path, ids_and_chains_fname)
        entries = db.get_all_elements_from_database("entry")[0]

        # DEBUG
        # for entry in entries[34:40]:
        for entry in entries:
            complex_pdb_id = entry.find("complex_pdb").text
            if self._verbose:
                print("Currently processing: %s" % complex_pdb_id)
            option_alternates = ""
            if complex_pdb_id in self._defined_alternates:
                option_alternates = " -a %s" % self._defined_alternates[complex_pdb_id]
            self._prepare_bound_run(entry, option_alternates, complex_pdb_id)
            if (not self._bound_only):
                self._prepare_unbound_run(entry, option_alternates, complex_pdb_id)
            # DEBUG
            # break

        self._runner.run()

        

if __name__ == "__main__":
    # manually curated alternate conformations for the SAB
    defined_alternates = {"1AY7":"A", "1DQJ":"A", "1R0R":"A",
                          "1XD3":"A", "2HQS":"A", "2O3B":"A",
                          "2UUY":"A", "2WPT":"A"}

    sr = SBL_runner_for_affinity(alt=defined_alternates)
    sr.parse_command_line()
    sr.run()
