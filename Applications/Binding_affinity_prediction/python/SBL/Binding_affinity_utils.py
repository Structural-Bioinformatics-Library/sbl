import sys
import os
import subprocess
import re
import multiprocessing as mp

from copy_reg import pickle
from types import MethodType

from SBL import PALSE

# Specifies a way to pickle class methods which is necessary to
# use them with mutiprocessing.
#
# Taken from Stack Overflow's answer
# http://stackoverflow.com/questions/1816958/cant-pickle-type-instancemethod-when-using-pythons-multiprocessing-pool-ma/7309686#7309686
# By Eric H. http://stackoverflow.com/users/703421/eric-h
# Therefore, licenced under CC BY-SA 3.0 https://creativecommons.org/licenses/by-sa/3.0/
def _pickle_method(method):
    func_name = method.im_func.__name__
    obj = method.im_self
    cls = method.im_class
    return _unpickle_method, (func_name, obj, cls)

def _unpickle_method(func_name, obj, cls):
    for cls in cls.mro():
        try:
            func = cls.__dict__[func_name]
        except KeyError:
            pass
        else:
            break
    return func.__get__(obj, cls)

pickle(MethodType, _pickle_method, _unpickle_method)

## \sbl_add_package_main_class{Binding_affinity_prediction, Exec_runner,
##  Runs a set of commands with their corresponding parameters.Possible on multiple processes. ,
##
## \details This class\, once instanciated\, can be used in three steps:
##   First add the paths to executable programs using add_exec(path_to_program).
##   Second bind the parameters to their corresponding executables using bind_args_to_executable(parameters\, path_to_program).
##   Finally\, run all the commands with run().
##   }
class Exec_runner(object):    
    def __init__(self, nb_cores=2, verbose=True):
        self._nb_cores = nb_cores
        self._verbose = verbose
        self._executable_paths = set()
        self._executable_args = {}
        self._base_dir = os.getcwd()
        
    def add_exec(self, exec_path):
        if os.path.isfile(exec_path) and os.access(exec_path, os.X_OK):
            self._executable_paths.add(exec_path)
        else:
            sys.exit('Error in Exec_runner::add_exec: could not find executable "%s"' % exec_path)

    def bind_args_to_executable(self, args, exec_path):
        if exec_path not in self._executable_paths:
            sys.exit("Exec_runner::bind_args_to_executable() Error: "
                     "Path < %s > was not found in executable paths" % exec_path)
        #
        if exec_path not in self._executable_args:
            self._executable_args[exec_path] = set()
        self._executable_args[exec_path].add(args)
            
    def _prepare_commands(self):
        commands = []
        for executable in self._executable_args:
            for args in self._executable_args[executable]:
                cmd = executable + " " + args
                # cmd = cmd.split(" ")
                commands.append(cmd)
        return commands      

    def run(self):
        if self._nb_cores == 1:
            map(self._run, self._prepare_commands())
        else:
            pool = mp.Pool(self._nb_cores)
            pool.map(self._run, self._prepare_commands())

    def _run(self, args):
        cmd = args
        if self._verbose:
            print("Exec_runner::run(): Running < %s >\n\n" % cmd)
        split_cmd = re.sub("[ ]+", " ", cmd).split(" ")
        #
        try:
            subprocess.check_call(split_cmd)
            if self._verbose:
                print("Exec_runner::_run(): Done < %s >\n\n" % cmd)
        except subprocess.CalledProcessError as e:
            sys.stderr.write("Exec_runner::_run(): Exception raised < %s >\n" % e)
        #
        os.chdir(self._base_dir)

## Returns 0 instead of failing. Must be used with caution and only
## when it makes sense to do so!
def safediv(x, y):
    if y == 0:
        return 0
    return x / y

## Wrapper around PALSE suited to our needs
def prepare_PALSE_database(m_dir, fname):
    palse_db = PALSE.PALSE_xml_DB()
    # temporary disabling of PALSE output on stdout
    tmp = sys.stdout
    sys.stdout = open("/dev/null", "w")
    # PALSE actually takes a regex as its second parameter.
    # Here we make sure the file is uniquely identified
    fname_exact = "".join(["^", fname.replace(".", r"\."), "$"])
    if not m_dir.strip():
        m_dir = "."
    palse_db.load_from_directory(m_dir, fname_exact)
    sys.stdout.close()
    sys.stdout = tmp
    if len(palse_db.database) == 0: # empty file
        sys.stderr.write("    File %s was empty\n" % os.path.join(m_dir, fname))
        return None
    return palse_db

