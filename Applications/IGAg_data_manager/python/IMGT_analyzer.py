#!/usr/bin/env python

from __future__ import print_function

import os
import os.path
import re  #regular expressions 
import sys #misc system
import shutil
import pdb # debug
import glob

import IMGT_parser                              # IMGT parsing
# import Intervor_handler                       # for calling intervor
import SBL_IGAg_handler                              # to call SBL applications
from HL_chain_enum import HL_enum
from Exception_handling import *

# Globals
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# logging stuff
import logging
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)
# create a file handler
log_handler = logging.FileHandler('IGAg_data_manager_log.txt')
log_handler.setLevel(logging.INFO)
logger.addHandler(log_handler)
# No output on stdout
logger.propagate = False
# end logging stuff

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

## DEBUG: dump a hash table
def dump_hash_table(dico, msg):

    print("Dumping dictionary [%s] with %d keys" % (msg,len(dico)))
    #for key in iter(dico):
    for k in sorted(dico.iterkeys()):    
        #print(key,"->",imgtId_to_pdbIdMapOfH[key])
            str1 = "[%s->%s] " % (k,dico[k])
            sys.stdout.write(str1+'\n')
    print("---end of hash table")


##\sbl_add_package_main_class{IGAg_data_manager, IMGT_analyzer::IMGT_analyzer, 
##                     Runs the whole analysis on a set of files.,
##                     This module parses IMGT files. For a given
##                     file\, one ore more instances of the class
##                     IMGT_IG_Ag_specification is (are) filled.
##
##                     The summaries IMGT_IG_Ag_specification are
##                     stored into a list; this list can be filtered
##                     to retain IGs with specific properties
##  }
class IMGT_analyzer(object):

    def __init__(self, options):
        # where to find the files
        self.imgt_dir = getenv_or_die("IMGT_DIR")
        # command line options provided by optparser
        self.prog_options = options
        # contains all the results
        self.IGs = list()
        self.IGs_selected = list()
        # summary for the files
        self.submitted_files = 0 
        self.processed_files = 0
        # file handle for the report
        try:
            self.report_file_handler = open("IGAg_data_manager_log_report.txt", 'w')
        except IOError as e:
            sys.exit("Error: could not create report file (%s)" % e)
        self.exception_handlers = {"special": Special_exception_handler(self.report_file_handler),
                                   "parsing": Parsing_exception_handler(self.report_file_handler),
                                   "post_processing": Post_processing_exception_handler(self.report_file_handler)}
        self.global_out_dir = "IGAg_data_manager_results"
        self.vmd_out_dir = "vmd_saved_states"
        # for redundancy
        self.triplets = {}
        self.remove_redundancy = self.prog_options.remove_redundancy
        # handler for SBL applications 
        if self.prog_options.sbl_configuration_file:
            self.sbl_igag_handler = SBL_IGAg_handler.SBL_IGAg_handler(self.prog_options.sbl_configuration_file)
            # buggy => forkbomb
            # self.sbl_igag_handler = SBL_IGAg_handler.SBL_IGAg_handler_parallel(self.prog_options.sbl_configuration_file)
        self.current_file = ""
        self.current_allowed_chains = set()
        self.imgt_parser = None
 
    def __del__(self):
        self.report_file_handler.close()

    # controller    
    def run_application(self):
        # with -f: process one file
        if self.prog_options.imgt_pdb_filename:
            self.current_file = self.prog_options.imgt_pdb_filename
            self.process_current_file()
            
        # with -l : process a list of files : make sure we have a filter specification, and launch the calculation
        elif self.prog_options.imgt_list_filenames:
            self.process_files(self.prog_options.imgt_list_filenames)

        self.print_report()

    def __init__per__file(self):
        # creating instances of classes
        self.imgt_parser = IMGT_parser.IMGT_PDB_parser(self.exception_handlers,
                                                       self.prog_options.proteolytic_labels_file_name,
                                                       self.prog_options.forbidden_ligands_regexp,
                                                       self.current_allowed_chains,
                                                       self.prog_options.verbose_dump_flag)
        self.ig_ag_specs = list()
        
    def __reset__per__file(self):
        # creating instances of classes
        del self.imgt_parser
        
        # creating the instance of the class
        del self.ig_ag_specs

        self.current_allowed_chains.clear()

    # if no filter was passed, all files are kept    
    def filter_results(self):
        keep_file = True 
        if not self.prog_options.filter_specification:
            return

        self.imgt_filter = IMGT_parser.IMGT_filter()
        if self.prog_options.filter_specification:
            self.imgt_filter.load_filter_config(self.prog_options.filter_specification)
        n = 0
        self.IGs_selected = list()
        for ig in self.IGs:
            #pdb.set_trace()
            ok = self.imgt_filter.filter_file(ig)
            if ok:
                self.IGs_selected.append(ig)
                
            n += int(ok)
        logger.info("+-+Filtering results: kept %s files out of %s" % (n,len(self.IGs)))
        
        for ig in  self.IGs_selected:
            logger.info(str(ig))

    ## write various information about the complex
    def write_complex_information(self, ig_ag_spec, out_dir):
        # output a file containing some info about the complex 
        fh = open(out_dir + "/complex_info.txt", "w")
        # ligand types
        for info in ig_ag_spec.ligands_infos:
            fh.write(info.ligand_type + " ")
        # species
        fh.write("\n" + ig_ag_spec.receptor_info.species + "\n")
        # HV, HJ, LV, LJ alleles
        fh.write(ig_ag_spec.h_chain.v_gene_allele + " ")
        fh.write(ig_ag_spec.h_chain.j_gene_allele + "\n")
        fh.write(ig_ag_spec.l_chain.v_gene_allele + " ")
        fh.write(ig_ag_spec.l_chain.j_gene_allele + "\n")
        # cdr lengths
        fh.write(" ".join(map(str, ig_ag_spec.h_chain.get_cdr_lengths())) + "\n")
        fh.write(" ".join(map(str, ig_ag_spec.l_chain.get_cdr_lengths())) + "\n")
        # total atom number of the ligand
        vals = 0
        for linf in ig_ag_spec.ligands_infos:
            for lchain in linf.chain_ids:
                vals += linf.get_atom_number(lchain)
        fh.write(str(vals) + "\n")
        # ligand names
        for info in ig_ag_spec.ligands_infos:
            fh.write(info.ligand_info + " + ")
        fh.write("\n")
        # IG name (contains the isotype)
        fh.write(ig_ag_spec.receptor_info.receptor_label)
        fh.write("\n")
        resolution = ig_ag_spec.resolution
        if (resolution == -1):
            fh.write("NA")
        else:
            fh.write(str(resolution))
        fh.write("\n")
        fh.close()

    def process_with_sbl(self, ig_ag_spec, out_dir, vmd_dir, sub):
        # prepare the partners
        h_partner = ig_ag_spec.H_chain_id
        l_partner = ig_ag_spec.L_chain_id
        ag_partner = ""
        for info in ig_ag_spec.ligands_infos:
            for chain in info.chain_ids:
                ag_partner += chain

        h_cdr_bounds = (ig_ag_spec.h_chain.cdr1.pdb_bounds, 
                        ig_ag_spec.h_chain.cdr2.pdb_bounds,
                        ig_ag_spec.h_chain.cdr3.pdb_bounds)
        l_cdr_bounds = (ig_ag_spec.l_chain.cdr1.pdb_bounds, 
                        ig_ag_spec.l_chain.cdr2.pdb_bounds,
                        ig_ag_spec.l_chain.cdr3.pdb_bounds)
        h_v_region_bounds = ig_ag_spec.h_chain.v_region_bounds
        l_v_region_bounds = ig_ag_spec.l_chain.v_region_bounds
        self.sbl_igag_handler.run(self.current_file, 
                                  h_partner, h_cdr_bounds, h_v_region_bounds,
                                  l_partner, l_cdr_bounds, l_v_region_bounds, 
                                  ag_partner, out_dir)
        try:
            # Add Voronoi cells to the original VMD representation
            vmd_file = os.path.basename(self.current_file).replace('.pdb', '_' + str(sub) + '.vmd')

            test_xml_instead_of_vmd = glob.glob("%s/*intervor*AgIG*interfaces*xml" % out_dir)
            # DEBUG
            # print(out_dir)
            # print(test_xml_instead_of_vmd)
            #if len(interface_vmd_file > 1):
            #    sys.exit("Several files found!")
            return
            # END DEBUG
            with open(vmd_dir +  '/' + vmd_file, 'a') as vmd:
                with open(interface_vmd_file, 'r') as intervor_in:
                    for line in intervor_in:
                        vmd.write(line)
                vmd.write("\n# Turn representations on\n")
                vmd.write("mol on $tripAg\n")
                vmd.write("mol on $tripIG\n")
                vmd.write("mol on $tripW\n")
                vmd.write("mol on $tricAgIGW\n")
                vmd.write("mol on $trifAgIGW\n")
                vmd.write("display resetview\n")
        # no interface found
        except IOError as e:
            logger.error(e)
            print(e, file=sys.stderr)

    ## check that the current IG_Ag_specification does not have the 
    ## same chain labels and ligand name.
    ## Returns False if the complex shoud not be kept (redundant)
    ## and True if it should (new)
    def check_and_update_redundancy(self, ig_ag_spec):
        ig_ag_fn = os.path.basename(ig_ag_spec.file_name) 
        # triplet = H label + L label + ligands names
        key = [ig_ag_spec.h_chain.chain_description, 
               ig_ag_spec.l_chain.chain_description]
        key += [x.ligand_info for x in ig_ag_spec.ligands_infos]
        key = tuple(key)
        # already found in the dataset
        if key in self.triplets:
            self.triplets[key][0] += 1
            self.triplets[key][1].append(ig_ag_fn)
            if (self.remove_redundancy):
                return False
            else:
                return True
        else:
            self.triplets[key] = [1, [ig_ag_fn]]
            return True

    def process_current_file(self):
        # preparing the variables for the run on this file, namely self.current_file
        self.__init__per__file()
        # global_out_dir = "IGAg_data_manager_results"
        self.submitted_files += 1 
        # parse the file
        # DEBUG
        # print("Allowed chains %s" % self.current_allowed_chains)
        if not self.imgt_parser.parse_IMGT_pdb(self.current_file, self.ig_ag_specs):
            logger.info("Processing failed, see the report")
            return
        vmd_dir = self.global_out_dir + "/"+ self.vmd_out_dir
        # TODO: replace by h_chain-l_chain-ag_chain(s)
        # to uniquely identify results even if several complexes come from the same file
        sub = 0
        for ig_ag_spec in self.ig_ag_specs:
            if not self.check_and_update_redundancy(ig_ag_spec):
                continue

            suffix = "".join([ig_ag_spec.h_chain.chain_id, 
                              ig_ag_spec.l_chain.chain_id,
                              "".join(
                                  ["".join(info.chain_ids) for info in ig_ag_spec.ligands_infos]
                               )])

            # make a vmd file  with highlighted CDRs
            ig_ag_spec.vmd_all(self.current_file, sub, vmd_dir)

            # prepare the output directory
            out_dir = self.global_out_dir + "/" + \
                      os.path.splitext(os.path.basename(self.current_file))[0]
            out_dir = out_dir + "_" + str(sub)
            
            # skip if directory exists
            if os.path.isdir(out_dir):
                msg = "Directory %s already exists, skipped" % out_dir
                logger.info(msg)
                print(msg)
                continue
                # shutil.rmtree(out_dir)
            os.makedirs(out_dir)

            # output global information about the complex
            self.write_complex_information(ig_ag_spec, out_dir)
            
            # possibly run some SBL applications
            if self.prog_options.sbl_configuration_file:
                self.process_with_sbl(ig_ag_spec, out_dir, vmd_dir, sub)
                
            # store the results
            self.IGs.append(ig_ag_spec)
            sub += 1
            
        logger.info("Successfully processed")
        self.__reset__per__file()
        self.processed_files += 1

    ## Process a list of files
    # Assumes file names are separated by whitespaces
    def prepare_file(self, fn):
        candidate = ""
        # make sure we have it... possibly untar
        find_cmd = "find %s/IMGT3DFlatFiles -iname \"[^.#~]*%s*\" " % (self.imgt_dir,fn)

        for file in os.popen(find_cmd).readlines():     # run find command
            candidate = file[:-1]                       # strip '\n'
            if re.search("\.gz", candidate):
                cmd = "gunzip %s" % candidate
                os.system(cmd)
                candidate = re.sub("\.gz", "", candidate)
        return candidate  

    def process_files(self, imgt_list_fns):
        try:
            imgt_list_fp = open(imgt_list_fns, "r")
        except IOError:
            sys.exit("Error: Could not open file %s" % imgt_list_fns)
            
        # read IDs in the list
        for line in imgt_list_fp:
            if re.match("^#",line) or len(line.strip()) == 0:
                continue
            line_elts = " ".join(line.split())
            line_elts = line_elts.split(" ")
            # check if we have a pre-defined list of allowed chains
            if len(line_elts) > 1:
                fn = self.prepare_file(line_elts[0])
                self.current_allowed_chains.update(line_elts[1:])
            else:
                fn = self.prepare_file(line.strip())
            if fn == "":
                logger.info("\nFile not found: %s" % line)
                continue
            
            logger.info("\n-->File number:%d" % (self.submitted_files + 1))
            self.current_file = fn
            short_fn = os.path.basename(fn)
            self.exception_handlers["parsing"].add_file_name(short_fn)
            self.exception_handlers["post_processing"].add_file_name(short_fn)
            self.exception_handlers["special"].add_file_name(short_fn)
            
            self.process_current_file()

        logger.info("\n--- %s file names submitted. Processed files: %s" % \
                    (self.submitted_files, self.processed_files))
        logger.info("--- %s complexes were extracted \n" % len(self.IGs))

        imgt_list_fp.close()

        # print redundancy counts 
        logger.info("Redundancy removed: %s" % self.remove_redundancy)
        logger.info("Number of complexes with a given triplet ")
        for key in self.triplets:
            nbt = self.triplets[key][0]
            spc = " "*(6 - len(str(nbt))) # pretty printing
            ids = " ".join(self.triplets[key][1])
            logger.info("%d%s %s    %s" % (nbt, spc, key, ids))
        

        #self.filter_results()

    def print_report(self):
        # no exception type thrown
        safe_file_names = self.exception_handlers["parsing"].safe_file_names & \
                          self.exception_handlers["post_processing"].safe_file_names
        # both exception type thrown
        both_file_names = set(self.exception_handlers["parsing"].exception_container.keys()) & \
                          set(self.exception_handlers["post_processing"].exception_container.keys())
        # exactly one type exception thrown
        one_file_names =  (set(self.exception_handlers["parsing"].exception_container.keys()) | \
                          set(self.exception_handlers["post_processing"].exception_container.keys())) - \
                          both_file_names

        self.report_file_handler.write("%s files submitted. Processed: %s\n" % \
                                       (self.submitted_files, self.processed_files))
        self.report_file_handler.write("%s complexes were extracted\n\n" % len(self.IGs))

        self.exception_handlers["special"].generate_report()
        self.exception_handlers["parsing"].generate_report()
        self.exception_handlers["post_processing"].generate_report()
    
        self.report_file_handler.write("\n####################\n")
        self.report_file_handler.write("## Files with no exception: %s\n" % len(safe_file_names))
        for elt in safe_file_names:
            self.report_file_handler.write(elt + "\n")
        
        self.report_file_handler.write("\n## Files with either Parsing or Post-processing exceptions: %s\n" % len(one_file_names))
        for elt in one_file_names:
            self.report_file_handler.write(elt + "\n")
            
        self.report_file_handler.write("\n## Files with both exceptions: %s\n" % len(both_file_names))
        for elt in both_file_names:
            self.report_file_handler.write(elt + "\n")
