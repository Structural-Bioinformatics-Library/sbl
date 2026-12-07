import pdb
import sys
import re
import os
import argparse
from typing import override
from dataclasses import dataclass
from pathlib import Path

"""
class Params_zero: A base class to automatically setup data members from kwargs
class Params_IO: A base class handling paths and filenames for outputs
class Params_interaction: A base class handling all interaction parameters ie verbose/view/logfile
class Params_base(Params_IO, Params_interaction): The base class to inherit from to enjoy automatic handling of output and interaction modes
class SBL_base_parser: A base parser providing default ubiquitous options
"""


#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::Params_base::Params_zero,
##  Long: A base class to automatically setup data members from kwargs
##  Short: A base class to automatically setup data members from kwargs
## }
#i################################################################################
class Params_zero:
    def configure(self, params_defaults, **kwargs):
        needed = params_defaults.keys()

        for key, value in kwargs.items():
            if key in needed:
                setattr(self, key, value)

        # create with the default value from params_defaults if absent from **kwargs
        for k in needed:
            if getattr(self, k, None) is None:
                setattr(self, k, params_defaults[k])

    def getattr(self, aname):
        return getattr(self, aname, None)
    def get_attr(self, aname):
        return getattr(self, aname, None)

#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::Params_base::IOI_tuple,
##  Long: A dataclass storing the data members to initialize IO and interaction
##  Short: A dataclass storing the data members to initialize IO and interaction
## }
#i################################################################################
@dataclass
class IOI_tuple:
    ifpath: str = ""
    odpath: str = ""
    verbose_level: int = 0
    viewflag: bool = False
    logflag: bool = False

    def subs_ifpath(self, ifpath_new):
        ifpath = ifpath_new

#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::Params_base::Params_IO,
##  Long: A base class handling paths and filenames for outputs
##  Short: A base class handling paths and filenames for outputs
## }
#i################################################################################
def split_path(path_str):
    p = Path(path_str)
    if p.suffix:  # has a file extension → treat as file
        return str(p.parent), p.name
    else:  # no extension → treat as directory
        return str(p), None

class Params_IOI:
    def __init__(self, ioi_tuple: IOI_tuple):

        assert(ioi_tuple.ifpath is not None or ioi_tuple.odpath is not None)
        self.m_ifpath = None   # input file path
        self.m_ifname = None   # input file name
        self.m_ifname_nosuffix = None # input file name without suffix

        self.m_idpath = None   # directory of the previous
        self.m_odbasename = None      # output directory basename

        self.m_odpath = None          # output directory path
        self.configure_paths(ioi_tuple.ifpath, ioi_tuple.odpath)

        # new
        self.m_verbose_level = ioi_tuple.verbose_level  # verbose level
        self.m_viewflag = ioi_tuple.viewflag            # pop up windows during execution
        self.m_logflag = ioi_tuple.logflag              # log file flag
        # NB: not opened here since TextIOWrapper not compatible with multiprocessing/pickling
        self.m_logfile = None

    def get_IOI_tuple(self):
        return IOI_tuple(self.m_ifpath, self.m_odpath, self.m_verbose_level, self.m_viewflag, self.m_logflag)
    def get_IOI_tuple_ifpath(self, ifpath_new):
         return IOI_tuple(ifpath_new, self.m_odpath, self.m_verbose_level, self.m_viewflag, self.m_logflag)


    def configure_paths(self, ifpath, odpath):

        #print("debugging odpath ", ifpath, odpath)
        # info about the file, if any
        if ifpath is not None:
            # self.m_ifname = os.path.basename(ifpath)
            # self.m_ifname_nosuffix = re.sub(r"\.\w+", "", self.m_ifname)
            # self.m_ifpath = ifpath
            # self.m_idpath = os.path.dirname(ifpath)
            df = split_path(ifpath)
            self.m_ifname = df[1]
            self.m_ifname_nosuffix = re.sub(r"\.\w+", "", self.m_ifname) if self.m_ifname is not None else None
            self.m_ifpath = ifpath
            self.m_idpath = df[0]

            if self.m_idpath == '':
                self.m_idpath = '.'
        else:
            self.m_ifpath = None
            self.m_ifname = None
            self.m_ifname_nosuffix = None
            self.m_idpath = None

        # we need to set
        self.m_odbasename = None
        self.m_odpath = None

        # do it all with odname, which must be an absolute path
        if odpath is not None:
            # case 1: absolute output directory passed: use it
            if re.match("^/", odpath):
                self.m_odpath = odpath
            # case 2: relative output directory path passed: use as subdir of self.m_odpath
            else:
                if not odpath.endswith("/results"):
                    # assert(ifpath is not None)
                    if self.m_idpath is None:
                        self.m_idpath = "./"
                    self.m_odpath = self.m_idpath + "/" + odpath
                else:
                    self.m_odpath = odpath
        # case 3: output directory is self.m_idpath + "/results"
        else:
             self.m_odpath = self.m_idpath + "/results"

        # finally
        self.m_odbasename = os.path.basename(self.m_odpath)


    def _get_ofpath(self, params_signature, suffix):
        """
        Compose the output file from the four tuple (odpath, ofname, params_sig, suffix).
        Note that params_sig is assembled by a derived class to exploit all relevant params in the file naming
        """
        # output directory
        if not os.path.exists(self.m_odpath):
            os.system( f"mkdir -p {self.m_odpath}" ) # -p in case it already exists

        # input params
        params_sig = re.sub(r"\.", "dot", params_signature)

        # finally ofpath
        ofpath = "%s/%s-%s-%s" % (self.m_odpath, self.m_ifname_nosuffix, params_sig, suffix)
        return ofpath


    def get_odpath(self):
        return self.m_odpath
    def get_odbasename(self):
        return self.m_odbasename
    def get_params_init(self):
        return (self.m_ifpath, self.m_odpath)
    def get_init_params(self):
        return (self.m_ifpath, self.m_odpath)
    def get_ifpath(self):
        return self.m_ifpath
    def get_idpath(self):
        return self.m_idpath
    def get_ifname_nosuffix(self):
        return self.m_ifname_nosuffix
    def get_ifname_ns(self):
        return self.m_ifname_nosuffix
    def get_ifname(self):
        return self.m_ifname

    # management of the log file
    def dump(self):
        msg = "verbose_level:%d; viewflag:%s; logflag:%s" % (self.m_verbose_level,self.m_viewflag,  self.m_logflag)
        print(msg)
    def view(self):
        return self.m_viewflag
    def get_vbl(self):
        return self.m_verbose_level
    def get_verbose_level(self):
        return self.m_verbose_level
    def get_viewflag(self):
        return self.m_viewflag
    def get_logflag(self):
        return self.m_logflag
    def getattr(self, aname):
        return getattr(self, aname, None)

    def log_exists(self):
        ofpath = self.get_ofpath("-log.txt")
        return os.path.exists(ofpath)

    def open(self):
        if self.m_logflag:
            if not os.path.exists(self.m_odpath):
                os.system( "mkdir -p " + self.m_odpath )
            #ofpath = self._get_ofpath(self, self.m_ifname_nosuffix, "-log.txt")
            ofpath = self.get_ofpath("-log.txt")
            self.m_logfile = open(ofpath, "a")

    # write on sys.stdout or into file
    # nb: file handle TextIOWrapper will be closed automatically
    def write(self, msg):
        if self.m_logflag is False:
            print(msg)
        else:
            if self.m_logfile is None:
                self.open()
            self.m_logfile.write(msg + "\n")



#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::Params_base::Params_base,
##  Long: The base class to inherit from to enjoy automatic handling of output and interaction modes
##  Short: The base class to inherit from to enjoy automatic handling of output and interaction modes
## }
#i################################################################################
class Params_base(Params_IOI):
    def __init__(self, ioi_tuple: IOI_tuple):
        Params_IOI.__init__(self, ioi_tuple)

    def get_params_signature(self):
        return ""

    def get_ofpath(self, suffix):
        return self._get_ofpath(self.get_params_signature(), suffix)

#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::Params_base::SBL_base_parser,
##  Long: A base parser providing default ubiquitous options
##  Short: A base parser providing default ubiquitous options
## }
#i################################################################################
class SBL_base_parser:
    @staticmethod
    def get_base_parser(discarded=None):
        """
        A base parser providing basic actions.
        Can be used in two ways:
        1. by providing a list of options to keep
        2. by copying selection options only
        for action in base_parser._actions:
          if '--repeats' in action.option_strings:
            continue
          parser._add_action(action)
        """

        base = argparse.ArgumentParser(add_help=False)    # <-- important!
        discarded = {} if discarded is None else discarded # to ease conditions

        if "--ifpath" not in discarded:
            base.add_argument("-f", "--ifpaths", dest="m_ifpaths", nargs='+', default=[], help="File path for the cluster to be analyzed -- matrix n x d format")

        if "--idpath" not in discarded:
            base.add_argument("--idpath", dest="m_idpath", default=".",  help="Input directory path")

        if "--odpath" not in discarded:
            base.add_argument("--odpath", dest="m_odpath", default="results", help="Output directory path --relative or absolute")

        if "--repeats" not in discarded:
            base.add_argument("--repeats", type=int, default=2, dest="m_repeats", help="Number of repeats")

        if "--inclfig" not in discarded:
            base.add_argument("--inclfig", dest="m_inclfig", default=None, help="Include figure prefix--e.g. fig")

        if "--view" not in discarded:
            base.add_argument("--view", dest="m_viewflag", action="store_true", default=False, help="View plots")

        if "--verbose" not in discarded:
            base.add_argument("--verbose", dest="m_verbose_level", type=int, default=1, help="Verbose level: 0:none 1:main step 2:with intermediate info 3:with full details")

        if "--log" not in discarded:
            base.add_argument("--log", dest="m_logflag", action="store_true", default=False, help="Log file")

        if "--no-par" not in discarded:
            base.add_argument("--no-par", dest="m_noparflag", action="store_true", default=False, help="Turn parallel calculation off")

        return base
