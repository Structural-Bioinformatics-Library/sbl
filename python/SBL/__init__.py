import os
import sys
import imp
import re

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
        for application in os.listdir(SBL_APPLICATIONS_DIR):
            modules_path = "%s/python/SBL" % os.path.join(SBL_APPLICATIONS_DIR, application)
            sys.path.append(modules_path)
            error_in_import_application = False
            if os.path.isdir(modules_path):
                for module in os.listdir(modules_path):
                    if os.path.isfile(os.path.join(modules_path, module)):
                        rem_pyfile = re.search(r'(.*)\.py$', module)
                        if rem_pyfile:
                            try:
                                globals()[rem_pyfile.group(1)] = imp.load_source(rem_pyfile.group(1), os.path.join(modules_path, module))
                                __all__.append(rem_pyfile.group(1))
                            except:
                                print("Cannot import from %s" % (application))
                                print("%s in %s: %s" % (sys.exc_info()[0], rem_pyfile.group(1), sys.exc_info()[1]))
                                error_in_import_application = True
                    if error_in_import_application:
                        break

## Simon: temporary hack
globals()["complex_analysis_molecular_data_structures"] = imp.load_source("complex_analysis_molecular_data_structures", os.path.join(SBL_APPLICATIONS_DIR, "Immuno/python/SBL/complex_analysis_molecular_data_structures.py"))
