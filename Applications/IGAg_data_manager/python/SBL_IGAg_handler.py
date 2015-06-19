#!/usr/bin/env python
from __future__ import print_function

import sys
import os.path
import sys

# parallel stuff
# import multiprocessing as mp
# import copy_reg
# import types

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

#i#

#i#
##\addPackageComponent{IGAg_data_manager, SBL_handler::SBL_IGAg_handler, 
##                     Interface with SBL applications., 
##                     Interface with SBL applications.
## }
class SBL_IGAg_handler(object):
    """
    Interface between IGAg_data_manager and SBL applications.
    Virtually any program can be used provided its executables can be
    found in $SBL_BIN_DIR.
    """
    
    def __init__(self, configuration_file_name = ""):
        self.config_fname = configuration_file_name
        # General commands to run an executable
        # examples 
        # sbl-vorshell-bp-IGAgW-atomic.exe -f <imgt_pdb_file_name> --igH <h_chain> --igL <l_chain> --ag <ag_chain> -v -w -l
        # sbl-vorpack-ABW.exe -f <imgt_pdb_file_name> -P <h_chain><l_chain> -P <ag_chain> -v -w -l 
        # <imgt_pdb_file_name>, <h_chain>, <l_chain>, <ag_chain> are
        # replaced on the fly when self.run() is called
        self.run_instances = []

        try:
            fh = open(self.config_fname, "r")
            for line in fh:
                l = line.strip()
                if (l == "") or (l[0] == "#"):
                    continue
                self.run_instances.append(l)
            fh.close()
        except IOError:
            err_msg = "Could not open SBL applications configuration file <%s>" % \
                      self.config_fname
            logger.error(err_msg)
            sys.exit(err_msg)
            
        # where to find the executables
        self.sbl_binaries_directory = os.getenv("SBL_BIN_DIR")
        if not self.sbl_binaries_directory:
            err_msg = "Error: Environment variable $SBL_BIN_DIR is not set"
            logger.error(err_msg)
            sys.exit(err_msg)

    def _bounds_to_string(self, bounds):
        return ",".join(map(str, bounds))

    def run(self, original_pdb_filename, 
            h_chain_id, h_cdr_bounds, h_v_region_bounds, 
            l_chain_id, l_cdr_bounds, l_v_region_bounds, 
            ag_chain_id, out_dir):
        # make sure the input file exists
        if not os.path.isfile(original_pdb_filename):
            err_msg = "Could not find input file <%s> for SBL application" % \
                      ori_pdb_fn
            logger.error(err_msg)
            print(err_msg, file=sys.stderr)
            return False
        #
        # make sure the output directory exists
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)
        #
        for instance in self.run_instances:
            current_exec = self.sbl_binaries_directory + "/" + instance.split(" ")[0]
            # make sure the executable exists
            if not os.path.isfile(current_exec):
                err_msg = "Could not find executable <%s>" % current_exec
                logger.error(err_msg)
                sys.exit(err_msg)
            #
            # run the application
            # merge multiple whitespaces in a single space
            instance = ' '.join(instance.split())
            # make sure h and l chain ids are together if needed
            # instance = instance.replace("<h_chain> <l_chain>", "<h_chain><l_chain>")
            # instance = instance.replace("<l_chain> <h_chain>", "<l_chain><h_chain>")
            instance = instance.replace("<imgt_pdb_file_name>", original_pdb_filename)
            instance = instance.replace("<h_chain>", h_chain_id)
            #
            instance = instance.replace("<h_cdr1_bounds>", self._bounds_to_string(h_cdr_bounds[0]))
            instance = instance.replace("<h_cdr2_bounds>", self._bounds_to_string(h_cdr_bounds[1]))
            instance = instance.replace("<h_cdr3_bounds>", self._bounds_to_string(h_cdr_bounds[2]))
            instance = instance.replace("<h_v-region_bounds>", self._bounds_to_string(h_v_region_bounds))            
            #
            instance = instance.replace("<l_cdr1_bounds>", self._bounds_to_string(l_cdr_bounds[0]))
            instance = instance.replace("<l_cdr2_bounds>", self._bounds_to_string(l_cdr_bounds[1]))
            instance = instance.replace("<l_cdr3_bounds>", self._bounds_to_string(l_cdr_bounds[2]))
            instance = instance.replace("<l_v-region_bounds>", self._bounds_to_string(l_v_region_bounds))            
            #
            instance = instance.replace("<l_chain>", l_chain_id)
            ag_chain_id_no_spaces = ''.join(ag_chain_id.split())
            instance = instance.replace("<ag_chain>", ag_chain_id_no_spaces)
            #
            command = self.sbl_binaries_directory + "/" + instance + " -d " + out_dir
            logger.info("Executing <%s>" % command)
            # DEBUG
            #print(original_pdb_filename)
            #print(h_chain_id, h_cdr_bounds, h_v_region_bounds, 
            #      l_chain_id, l_cdr_bounds, l_v_region_bounds)
            os.system(command)
        return True


# #i################################################################################

# # experimental.
# # dangerous so far because it results in a forkbomb

# # Methods must necessary be pickable to use multiprocessing but
# # are not by default. The following functinos and the code in the
# # constructor take care of that
    
# def _unpickle_method(func_name, obj, cls):
#     for cls in cls.mro():
#         try:
#             func = cls.__dict__[func_name]
#         except KeyError:
#             pass
#         else:
#             break
#     return func.__get__(obj, cls)

# def _pickle_method(method):
#     func_name = method.im_func.__name__
#     obj = method.im_self
#     cls = method.im_class
#     return _unpickle_method, (func_name, obj, cls)


# class SBL_IGAg_handler_parallel(SBL_IGAg_handler):
#     """
#     Interface between IGAg_data_manager and SBL applications.
#     Virtually any program can be used provided its executables can be
#     found in $SBL_BIN_DIR.  Experimental parallel version: runs each
#     executable in a separated process (their should be no collision if
#     the programs output their results in different files, which they
#     are supposed to do).
#     """

#     def __init__(self, configuration_file_name = ""):
#         super(SBL_IGAg_handler_parallel, self).__init__(configuration_file_name)
#         copy_reg.pickle(types.MethodType, _pickle_method, _unpickle_method)
#         # temporary, keep 2 procs for working besides :)
#         self.nb_cpu = mp.cpu_count() - 2
#         info_msg = "Info: SBL_IGAg_handler Multithreaded version, Using %s CPU(s)" % self.nb_cpu
#         print(info_msg)
#         logger.info(info_msg)

    
#     def run(self, original_pdb_filename, h_chain_id, l_chain_id, ag_chain_id, out_dir):
#         # make sure the input file exists
#         if not os.path.isfile(original_pdb_filename):
#             err_msg = "Could not find input file <%s> for SBL application" % \
#                       ori_pdb_fn
#             logger.error(err_msg)
#             print(err_msg, file=sys.stderr)
#             return False
#         # make sure the output directory exists
#         if not os.path.isdir(out_dir):
#             os.makedirs(out_dir)

#         p = mp.Pool(self.nb_cpu)
#         # putting everything in a tuple is the only way to feed it to
#         # the function with map (it only accepts functions with one parameter)
#         whole_instances = [(i, original_pdb_filename, h_chain_id, l_chain_id, ag_chain_id, out_dir)
#                            for i in self.run_instances]
#         p.map(self.run_one, whole_instances)
            
#     def run_one(self, args):
#         instance, original_pdb_filename, h_chain_id, l_chain_id, ag_chain_id, out_dir = args

#         current_exec = self.sbl_binaries_directory + "/" + instance.split(" ")[0]
#         # make sure the executable exists
#         if not os.path.isfile(current_exec):
#             err_msg = "Could not find executable <%s>" % current_exec
#             logger.error(err_msg)
#             sys.exit(err_msg)
#         # run the application
#         # merge multiple whitespaces in a single space
#         instance = ' '.join(instance.split())
#         # make sure h and l chain ids are together if needed
#         instance = instance.replace("<h_chain> <l_chain>", "<h_chain><l_chain>")
#         instance = instance.replace("<l_chain> <h_chain>", "<l_chain><h_chain>")
#         instance = instance.replace("<imgt_pdb_file_name>", original_pdb_filename)
#         instance = instance.replace("<h_chain>", h_chain_id)
#         instance = instance.replace("<l_chain>", l_chain_id)
#         ag_chain_id_no_spaces = ''.join(ag_chain_id.split())
#         instance = instance.replace("<ag_chain>", ag_chain_id_no_spaces)
#         command = self.sbl_binaries_directory + "/" + instance + " -d " + out_dir
#         logger.info("Executing <%s>" % command)
#         # print(command)
#         os.system(command)
#         return True
