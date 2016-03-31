import os
import sys
import imp
import re
from modulegraph.modulegraph import ModuleGraph

## accessing env variable
##################################################################################
def get_env(name):
    if not(name in os.environ.keys()):
        return None 
    else:
        return os.environ.get(name)
    
def get_env_or_die(name):
    env = get_env(name)
    if env is None:
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return env

## Loading all modules of SBL, if they were not installed
##################################################################################
SBL_DIR = get_env("SBL_DIR")
__all__ = []
if SBL_DIR is not None:
    SBL_APPLICATIONS_DIR = "%s/Applications" % SBL_DIR
    if os.path.isdir(SBL_APPLICATIONS_DIR):

        #Here, we need to add to the modules, but not to import them
        #directly (only the user should load them if required): it
        #will solve dependencies issues + speed up the module loading.
        for application in os.listdir(SBL_APPLICATIONS_DIR):
            modules_path = "%s/python/SBL" % os.path.join(SBL_APPLICATIONS_DIR, application)
            sys.path.append(modules_path)
            error_in_import_application = False
            if os.path.isdir(modules_path):
                __path__.append(modules_path)
