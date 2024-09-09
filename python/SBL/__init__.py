import os
import sys
#import imp
import re

## accessing env variable
##################################################################################
class SBL_init_tools:

    @staticmethod
    def get_env(name):
        if not(name in os.environ.keys()):
            return None
        else:
            return os.environ.get(name)

    @staticmethod
    def get_env_or_die(name):
        env = SBL_init_tools.get_env(name)
        if env is None:
            sys.exit(("The env. %s must be defined. exiting." % name))
        else:
            return env

    ## Loading all modules of SBL, if they were not installed
    @staticmethod
    def make_modules_path(directory):
        #Here, we need to add to the modules, but not to import them
        #directly (only the user should load them if required): it
        #will solve dependencies issues + speed up the module loading.
        for subdir in os.listdir(directory):
            modules_path = "%s/python/SBL" % os.path.join(directory, subdir)
            sys.path.append(modules_path)
            error_in_import_subdir = False
            if os.path.isdir(modules_path):
                __path__.append(modules_path)

SBL_DIR = SBL_init_tools.get_env("SBL_DIR")
__all__ = []

if SBL_DIR is not None:
    SBL_APPLICATIONS_DIR = "%s/Applications" % SBL_DIR
    SBL_CORE_DIR = "%s/Core" % SBL_DIR
    if os.path.isdir(SBL_APPLICATIONS_DIR):
        SBL_init_tools.make_modules_path(SBL_APPLICATIONS_DIR)
    if os.path.isdir(SBL_CORE_DIR):
        SBL_init_tools.make_modules_path(SBL_CORE_DIR)
