#!/usr/bin/env python

from __future__ import print_function

import os
import re  #regular expressions 
import sys #misc system
import shutil
import pdb # debug

import IMGT_parser                              # IMGT parsing
import Intervor_handler                         # calling intervor
from HL_chain_enum import HL_enum
from Exception_handling import *

# Globals
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# logging stuff
import logging
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)
# create a file handler
log_handler = logging.FileHandler('IGAg_data_manager_log')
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


##\addPackageComponent{IGAg_data_manager, IMGT_analyzer::IMGT_analyzer, 
##                     Runs the whole analysis on one or a list of files., 
##                     This module parses IMGT files. For a given
##                     file\, one ore more instances of the class
##                     IMGT_IG_Ag_specification is (are) filled.
##
##                     The summaries IMGT_IG_Ag_specification are
##                     stored into a list; this list can be filtered
##                     to retain IGs with specific properties
##  }
class IMGT_analyzer:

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
        # for redundancy
        self.triplets = {}
        self.no_redundancy = True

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
                                                       self.prog_options.verbose_dump_flag)
        # self.imgt_renumberer=IMGT_parser.IMGT_renumbering()
        self.intervor_handler = Intervor_handler.Intervor_handler()
        self.ig_ag_specs = list()
        
    def __reset__per__file(self):
        # creating instances of classes
        del self.imgt_parser
        # del self.imgt_renumberer
        del self.intervor_handler
        
        # creating the instance of the class
        del self.ig_ag_specs

        #del self.hll_key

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

    def dump_infos_for_binding_patches_for_noel(self):
        logger.info("Number of files parsed:  %s; size of selection:%s" % 
                    (len(self.IGs),len(self.IGs_selected)))
        logger.info("Specification of the partners:\n")
        for ig in self.IGs_selected:
            ig.dump_infos_for_binding_patches_for_noel()

    def process_current_file(self):
        # preparing the variables for the run on this file, namely self.current_file
        self.__init__per__file()
        global_out_dir = "IGAg_data_manager_results"
        self.submitted_files += 1 

        # parse the file
        if not self.imgt_parser.parse_IMGT_pdb(self.current_file, self.ig_ag_specs):
            logger.info("Processing failed, see the report")
            return

        # append to the file name if several complexes come from the same file
        vmd_dir = global_out_dir + "/vmd_saved_states"
        # to uniquely identify results even if several complexes come from the same file
        sub = 0
        for ig_ag_spec in self.ig_ag_specs:
            ig_ag_spec.vmd_all(self.current_file, sub, vmd_dir)
            
            # redundancy 
            # triplet = H label + L label + ligands names
            key = [ig_ag_spec.h_chain.chain_description, 
                   ig_ag_spec.l_chain.chain_description]
            key += [x.ligand_info for x in ig_ag_spec.ligands_infos]
            key = tuple(key)
            if key in self.triplets:
                self.triplets[key] += 1
                # already found, do not run intervor
                if (self.no_redundancy):
                    continue
            else:
                self.triplets[key] = 1
            
            # possibly run Intervor
            if self.prog_options.execute_intervor:
                # prepare the output directory
                out_dir = global_out_dir + "/results_" + \
                          os.path.splitext(os.path.basename(self.current_file))[0]
                intervor_exec_name, dummy_sep, summy_ext = self.prog_options.intervor_exec.partition('.') # remove ".exe"

                out_dir = out_dir + "_" + str(sub)
                # Remove directory if it exists
                if os.path.isdir(out_dir):
                    shutil.rmtree(out_dir)
                os.makedirs(out_dir)   

                # prepare the partners
                h_partner = ig_ag_spec.get_H_chain_id()
                l_partner = ig_ag_spec.get_L_chain_id()
                s_partner = ""
                
                # output a file containing some more info for palse_intervor
                fh = open(out_dir + "/complex_info.txt", "w")

                for info in ig_ag_spec.ligands_infos:
                    fh.write(info.ligand_type + " ")
                    for chain in info.chain_ids:
                        s_partner += chain
                fh.write("\n" + ig_ag_spec.receptor_info.species + "\n")
                fh.write(ig_ag_spec.h_chain.v_gene_allele + " ")
                fh.write(ig_ag_spec.h_chain.j_gene_allele + "\n")
                fh.write(ig_ag_spec.l_chain.v_gene_allele + " ")
                fh.write(ig_ag_spec.l_chain.j_gene_allele + "\n")
                fh.write(" ".join(map(str, ig_ag_spec.h_chain.cdrl)) + "\n")
                fh.write(" ".join(map(str, ig_ag_spec.l_chain.cdrl)) + "\n")
                vals = 0
                for linf in ig_ag_spec.ligands_infos:
                    for lchain in linf.chain_ids:
                        vals += linf.get_chain_length(lchain)
                fh.write(str(vals) + "\n")
                fh.close()

                # prepare the command-line
                intervor_opts = "--igH %s --igL %s --ag %s -w --buried-surface-area -X -E  -l --VMD-alpha-max 25" % \
                                   (h_partner, l_partner, s_partner)

                if self.prog_options.intervor_exec:
                    self.intervor_handler.run_intervor(self.current_file, self.prog_options.intervor_exec,
                                                       intervor_opts, out_dir)
                else:
                    sys.exit("Please provide an executable name for Intervor (-i switch)")

                try:
                    # Add Voronoi cells to the original VMD representation
                    vmd_file = os.path.basename(self.current_file).replace('.pdb', '_' + str(sub) + '.vmd')
                    with open(vmd_dir +  '/' + vmd_file, 'a') as vmd:
                        with open(out_dir + "/" + intervor_exec_name + "__AgIG-interfaces.vmd", 'r') as intervor_in:
                            for line in intervor_in:
                                vmd.write(line)
                # no interface found
                except IOError as e:
                    logger.error(e)
                    print(e, file=sys.stderr)
                    
                    
            # store the results
            self.IGs.append(ig_ag_spec)
            sub += 1
            
        logger.info("Successfully processed")
        self.__reset__per__file()
        self.processed_files += 1

    ## Process a list of files
    # Assumes file names are separated by whitespaces
    def prepare_file(self,fn):
        candidate = ""
        # make sure we have it... possibly untar
        find_cmd = "find %s/IMGT3DFlatFiles -iname \"*%s*\" " % (self.imgt_dir,fn)

        for file in os.popen(find_cmd).readlines():     # run find command
            candidate = file[:-1]                       # strip '\n'
            if re.search("\.gz",candidate):
                cmd = "gunzip %s" % candidate
                os.system(cmd)
                candidate = re.sub("\.gz", "", candidate)
        return candidate  

    def process_files(self, imgt_list_fns):
        try:
            imgt_list_fp = open(imgt_list_fns, "r")
        except IOError:
            sys.exit("Fatal error, as I Could not open %s" % imgt_list_fns)
            
        # read IDs in the list
        for line in imgt_list_fp:
            if re.match("^#",line) or len(line.strip()) == 0:
                continue
            fn = self.prepare_file(line.strip())
            if fn == "":
                logger.info("Not found %s" % line)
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

        # redundancy 
        logger.info("Redundancy information: number of complexes with a given triplet ")
        for key in self.triplets:
            nbt = self.triplets[key]
            spc = " "*(6 - len(str(nbt))) # pretty printing
            logger.info("%d%s %s" % (nbt, spc, key))
        

        #self.filter_results()
        # self.dump_infos_for_binding_patches_for_noel()


    def print_report(self):
        # no exception thrown
        safe_file_names = self.exception_handlers["parsing"].safe_file_names & \
                          self.exception_handlers["post_processing"].safe_file_names
        # both exception thrown
        both_file_names = set(self.exception_handlers["parsing"].exception_container.keys()) & \
                          set(self.exception_handlers["post_processing"].exception_container.keys())
        # exactly one exception thrown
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

