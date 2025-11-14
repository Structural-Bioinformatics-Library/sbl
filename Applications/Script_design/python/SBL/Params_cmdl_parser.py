import pdb
import sys
import re
import os
import argparse

# class SBL_base_parser
#i################################################################################
class SBL_base_parser:
    @staticmethod
    def get_base_parser():
        """
        A base parser for the following options:
        * input/output: input file paths + idpath (if whole dir to be processed) + odpath
        * interaction params: view + verbose + log
        * calculation in parallel or not
        * repeats of the calculation
        """
        base = argparse.ArgumentParser(add_help=False)  # <-- important!
        base.add_argument("-f", "--ifpaths", dest="m_ifpaths", nargs='+', default=[], help="File path for the cluster to be analyzed -- matrix n x d format")
        base.add_argument("--idpath", dest="m_idpath", default=".",  help="Input directory path")
        base.add_argument("--odpath", dest="m_odpath", default=None, help="Output directory path --relative or absolute")
        base.add_argument("--repeats", type=int, default=2, dest="m_repeats", help="Number of repeats")

        base.add_argument("--inclfig", dest="m_inclfig", default=None, help="Include figure prefix--e.g. fig")
        base.add_argument("--view", dest="m_viewflag", action="store_true", default=False, help="View plots")
        base.add_argument("--verbose", dest="m_verbose_level", type=int, default=0, help="Verbose level")
        base.add_argument("--log", dest="m_logflag", action="store_true", default=False, help="Log file")
        base.add_argument("--no-par", dest="m_no_parallelism", action="store_true", default=False, help="Turn parallel calculation off")

        return base
