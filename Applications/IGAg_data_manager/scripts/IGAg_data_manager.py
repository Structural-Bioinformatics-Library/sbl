#!/usr/bin/env python

import sys
import optparse
import time

# my debuging functions
import user

from IMGT_analyzer import IMGT_analyzer

##################################################################################
## Main program
##################################################################################

"""@package docstring
Documentation for this module.
\mainpage Overview of the package

More details.
"""


class IMGT_application_manager:

    """

    I. PRE-REQUISITES AND EXPECTED DIRECTORIES FROM 
    #i################################################################################

    1. The env variables must be defined:
     $IMGT_DIR must be defined, and the directory pointed must contain
       IMGT3DFlatFiles/ 
     To run the complete analysis, $INTERVOR  shuould be defined and $PYTHONPATH 
       should contain the path to the PALSE library.

    2. Expected files
       data/txt/IMGT_Ig_proteolytic_fragments_labels.txt in the current directory,
       
    II. USING IGAg_data_manager.py
    #i################################################################################
    -- This class runs the main application. run with -h to get the options. 
    Example calls:
    
    -> processing a single file:
    ./IGAg_data_manager.py -f $IMGT_DIR/IMGT3DFlatFiles/IMGT-1VFB.pdb
    
    -> processing a collection of files listed in the filename passed as argument:
    ./IGAg_data_manager.py -l data/IG_Ag_IMGT_all_IDs.txt
    ./IGAg_data_manager.py -l data/IG_Ag_IMGT_all_IDs.txt -s sbl_config.txt
    
    -> selecting the files a some IMGT version matching the criteria specified in txt/filter.txt
    ./IGAg_data_manager.py -l data/IG_Ag_IMGT_all_IDs.txt -x data/txt/filter.txt
    
    """

    def __init__(self):
        # input IMGT file
        parser = optparse.OptionParser()

        #parser.add_option("-c", action="store_true", dest="do_cc", default=False, help="Do the cc analysis")
        parser.add_option("-f", "--imgpdbtfile", dest="imgt_pdb_filename",  metavar="FILE", 
                          help="input FILE; Example: IGAg_data_manager -f december30_2010/IMGT-1VFB.pdb.")

        parser.add_option("-l", "--imgtlistfile", dest="imgt_list_filenames",  metavar="FILE", 
                          help="input FILE; Example: IGAg_data_manager -l rfiles/PDB_IG_Ag_FAB__5files.txt")
        
        # dump IG specification on the fly while parsing?
        parser.add_option("-v", action="store_true", dest="verbose_dump_flag", default=False, 
                          help="Dump IG specification on the fly while parsing")
        
        # passing a filter config file is not compulsory anymore
        parser.add_option("-x", "--filterconfig", dest="filter_specification",  metavar="FILE", 
                          help="File specifying the way to filter (retain) complexes\n WARNING untested")

        # name of the file containing general commands for SBL applications to be executed on each complex
        parser.add_option("-s", "--sbl_config_file", dest="sbl_configuration_file", metavar="FILE",
                          help="File containing general commands for SBL applications to be executed on each complex." + \
                          "<imgt_pdb_file_name>, <h_chain>, <l_chain>, <ag_chain> will be replaced by the suitable values")
        
        parser.add_option("-r", action="store_true", dest="remove_redundancy", default=False, 
                          help="Remove redundancy: among complexes with the same triplet" + \
                          "(H chain label, L chain label, Ag name), only the first encountered will be kept.")

        if len(sys.argv) == 1:
            parser.print_help()
            sys.exit()

        (options, args) = parser.parse_args()

        analyzer = IMGT_analyzer(options)

        start = time.time()
        analyzer.run_application()
        end = time.time()
        print("Execution terminated. Time elapsed (clock wall seconds): %s" % (end - start))
        

man = IMGT_application_manager()

