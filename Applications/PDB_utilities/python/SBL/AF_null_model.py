import numpy as np
import os
import pdb
import sys
import re
import multiprocessing
import bisect

from SBL.Union_find import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::PDB_utilities::AF_null_model ,
##  Long: this class implements the null model for filtrations
##  Short: this class implements the null model for filtrations
## }
#i################################################################################

class AF_null_model:

    @staticmethod
    def flat_model(values_range, N):
        return np.random.uniform(0, values_range, N)

    @staticmethod
    def stairs_model(values_range, N):
        return np.concatenate( (np.random.uniform(0, values_range/2-1, N), np.random.uniform(values_range/2, values_range, N)) )

    @staticmethod
    def get_muk_seq(n):
        return [ k*(n+1-k)/n for k in range(1,n+1)]

    @staticmethod
    def get_max_Ck_muk_statistic(n, B):
        T_stats = []
        for i in range(0, B):

            uf_wrapper = Union_find_wrapper(n)

            values = AF_null_model.flat_model(100, n)
            pairs = [(i, values[i]) for i in range(0, len(values))]
            pairs = sorted(pairs, key=lambda p: p[1])
            uf_wrapper.run_UF(pairs)

            # seq of num ccs
            Ck_seq = uf_wrapper.get_num_ccs_seq()

            # expected value for each k
            muk_seq = AF_null_model.get_muk_seq(n)
            diff = [np.abs(Ck_seq[i] - muk_seq[i]) for  i in range(0, n)]
            m = max(diff)
            T_stats.append(float(m))

        T_stats = sorted(T_stats)
        line = "%d " % n
        line += " ".join(f"{x:.3g}" for x in T_stats) + "\n"
        #print(n, " ", min(T_stats), max(T_stats))
        return line

    # for each value of n in nmin..nmax
    @staticmethod
    def compute_max_Ck_muk_table(nmin, nmax, B):
        pairs = [(n, B) for n in range(nmin, nmax+1)]

        pool = multiprocessing.Pool()  # Create a multiprocessing Pool
        # Use starmap for functions with multiple arguments
        results = pool.starmap(AF_null_model.get_max_Ck_muk_statistic, pairs)
        pool.close()  # Close the pool
        pool.join()  # Wait for all processes to finish

        # since B is large: one file for each value of n
        for line in results:
            aux = re.split(r"\s+", line.rstrip())
            n = aux[0]
            ofpath = AF_null_model.get_MC_pvalue_ofpath(n, B)
            fp = open(ofpath, "w")
            fp.write(line)
            fp.close()
            print("Dumped ",ofpath)

    @staticmethod
    def get_MC_pvalue_ofpath(n, B):
        odir = getenv_or_die("afdb") + "/pval-B%d" % B
        if not os.path.exists(odir):
            cmd = "mkdir %s" % odir
            os.system(cmd)
        return "%s/Ck-MC-pval-n%s.txt" % (odir, n)

    @staticmethod
    def get_MC_pvalue_from_file(Tobs, ifpath):
        assert( os.path.exists(ifpath) )
        line = open(ifpath).readlines()[0]
        floats = re.findall(r"[-+]?\d*\.\d+|\d+", line.rstrip())
        floats = [float(x) for x in floats[1:]]
        B = len(floats)
        # position where we would insert Tobs
        count = bisect.bisect_left( floats[1:], Tobs)
        R = B-count # num permutations yielding a larger statistic T
        pval = (1+R)/(1+B)
        return pval

    @staticmethod
    def get_MC_pvalue(n, Tobs, B=2000):
        sought = AF_null_model.get_MC_pvalue_ofpath(n, B)
        if not os.path.exists(sought):
            print("On the fly calculation of the MC p-value...")
            AF_null_model.compute_max_Ck_muk_table(n, n, B)
        pval = AF_null_model.get_MC_pvalue_from_file(Tobs, sought)
        return pval
        # https://docs.python.org/3/library/bisect.html

    @staticmethod
    def get_MC_pvalue_from_seq(Ck_seq, B=2000):
        n = len(Ck_seq)
        muk_seq = AF_null_model.get_muk_seq(n)
        diff = [np.abs(Ck_seq[i] - muk_seq[i]) for  i in range(0, n)]
        Tobs = max(diff)
        return AF_null_model.get_MC_pvalue(n, Tobs, B)
