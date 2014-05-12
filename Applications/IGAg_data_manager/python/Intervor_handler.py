#!/usr/bin/env python
from __future__ import print_function

import sys
import os.path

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

#i################################################################################

## Class Intervor_handler: handles interface calculation with Intervor.

#i################################################################################
##\addPackageComponent{IGAg_data_manager, Intervor_handler::Intervor_handler, Interface to run Intervor., Interface to run Intervor.}
class Intervor_handler:

    """
    A call to Intervor is performed to characterize the interface of the IG-Ag complex.
    """

    def run_intervor(self, ori_pdb_fn, intervor_exec, options, \
                     out_dir):
        
        # check whether we can find the intervor bin directory easily
        if not os.getenv("INTERVOR"):
            err_msg = "Environment variable $INTERVOR is not set"
            logger.error(err_msg)
            print(err_msg, file=sys.stderr)
            return False

        # prepare the executable, the environment variable $INTERVOR is mandatory
        self.int_exec = os.getenv("INTERVOR") + "/" + intervor_exec

        # make sure the Intervor executable exists
        if not os.path.isfile(self.int_exec):
            err_msg = "Could not find Intervor executable <%s>" % self.int_exec
            logger.error(err_msg)
            print(err_msg, file=sys.stderr)
            return False

        # make sure the input file exists
        if not os.path.isfile(ori_pdb_fn):
            err_msg = "Could not find input file for intervor <%s>" % ori_pdb_fn
            logger.error(err_msg)
            print(err_msg, file=sys.stderr)
            return False

        # make sur the output directory exists
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)

        # run Intervor    
        cmd="%s -f %s %s -d %s" % (self.int_exec, ori_pdb_fn, options, out_dir)
        logger.info("Executing intervor as <%s>" % cmd)
        os.system(cmd)

        return True
