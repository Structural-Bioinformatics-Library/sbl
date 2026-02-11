import numpy as np
import os
import pdb
import sys
import re
import multiprocessing
import bisect

from SBL.Union_find import *

def getenv_or_die(name, msg=None):
    if not(name in os.environ.keys()):
        err = "The env. %s must be defined. exiting." % name
        if msg is not None:
           err += msg
        sys.exit(err)
    else:
        return os.environ.get(name)

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::PDB_utilities::UF_null_model ,
##  Long: this class implements the null model for filtrations
##  Short: this class implements the null model for filtrations
## }
#i################################################################################

class UF_null_model:

    @staticmethod
    def flat_model(values_range, N):
        return np.random.uniform(0, values_range, N)

    @staticmethod
    def stairs_model(values_range, N):
        return np.concatenate( (np.random.uniform(0, values_range/2-1, N), np.random.uniform(values_range/2, values_range, N)) )

    @staticmethod
    def get_muk_seq(n):
        return [ k*(n+1-k)/n for k in range(1,n+1)]


    # runs B union find of the flat model and record all values of the stat of interest
    @staticmethod
    def get_max_Ck_muk_statistic(n, B):
        T_stats = []
        for i in range(0, B):

            uf_wrapper = Union_find_wrapper(n)

            values = UF_null_model.flat_model(100, n)
            pairs = [(i, values[i]) for i in range(0, len(values))]
            pairs = sorted(pairs, key=lambda p: p[1])
            uf_wrapper.run_UF(pairs)

            # seq of num ccs
            Ck_seq = uf_wrapper.get_num_ccs_seq()

            # expected value for each k
            muk_seq = UF_null_model.get_muk_seq(n)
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
        pairs_all = [(n, B) for n in range(nmin, nmax+1)]
        pairs = []
        for n in range(nmin, nmax+1):
            sought = UF_null_model.get_MC_pvalue_ofpath(n, B)
            if not os.path.exists(sought):
                pairs.append( (n,B) )

        values = [p[0] for p in pairs]
        if len(values)==0:
            print("B values already available")
            return

        msg = "Filling the pvalue table: %d to be computed out of %d" % (len(pairs), len(pairs_all)); print(msg)
        msg = "nmin and nmax values: %d %d" % (min(values), max(values)); print(msg)

        # Use 'fork' context to avoid spawn-related issues on macOS/Python 3.12+
        ctx = multiprocessing.get_context('fork')
        pool = ctx.Pool()  # Create a multiprocessing Pool
        # Use starmap for functions with multiple arguments
        results = pool.starmap(UF_null_model.get_max_Ck_muk_statistic, pairs)
        pool.close()  # Close the pool
        pool.join()  # Wait for all processes to finish

        # since B is large: one file for each value of n
        for line in results:
            aux = re.split(r"\s+", line.rstrip())
            n = aux[0]
            ofpath = UF_null_model.get_MC_pvalue_ofpath(n, B)
            fp = open(ofpath, "w")
            fp.write(line)
            fp.close()
            print("Dumped ",ofpath)

    @staticmethod
    def get_MC_pvalue_ofpath(n, B):
        odir = getenv_or_die("AFDB", "From get_MC_pvalue_ofpath") + "/pval-B%d" % B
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

        pval_upper = (1+R)/(1+B)
        pval_lower = (1+count)/(1+B)

        # one-sided
        return pval_upper

        # two-sided
        #return min(1, 2*min(pval_upper, pval_lower))


    @staticmethod
    def get_MC_pvalue(n, Tobs, B=2000):
        sought = UF_null_model.get_MC_pvalue_ofpath(n, B)
        if not os.path.exists(sought):
            if n>1000:
                print("Too large: run offline.\n")
                pval = -1  # which it should never be
            else:
                print("On the fly calculation of the MC p-value...")
                UF_null_model.compute_max_Ck_muk_table(n, n, B)
                pval = UF_null_model.get_MC_pvalue_from_file(Tobs, sought)
        else:
            pval = UF_null_model.get_MC_pvalue_from_file(Tobs, sought)
        return pval
        # https://docs.python.org/3/library/bisect.html

    @staticmethod
    def get_MC_pvalue_from_seq(Ck_seq, B=2000):
        n = len(Ck_seq)
        muk_seq = UF_null_model.get_muk_seq(n)
        diff = [np.abs(Ck_seq[i] - muk_seq[i]) for  i in range(0, n)]
        Tobs = max(diff)
        return UF_null_model.get_MC_pvalue(n, Tobs, B)


# Manipulations of lists for the pvalue calculation
#i################################################################################

class Intervals_tools:
    @staticmethod
    def group_pairs_into_cc(pairs, min_val, max_val):
        # Step 1: filter by value range
        filtered = [(i, v) for i, v in pairs if min_val <= v <= max_val]
        if not filtered:
            return []

        # Step 2: sort by integer part (just in case input isn’t sorted)
        filtered.sort(key=lambda x: x[0])

        # Step 3: group consecutive integers
        groups = []
        current_group = [filtered[0]]

        for (i, v) in filtered[1:]:
            if i == current_group[-1][0] + 1:
                current_group.append((i, v))
            else:
                groups.append(current_group)
                current_group = [(i, v)]
        groups.append(current_group)
        return groups

    @staticmethod
    def merge_intervals(L, pairs_all, Umin, Umax, eta):
        if not L:
            return []

        merged = [L[0]]

        # current: list of values
        for current in L[1:]:
            prev = merged[-1] # prev is a list

            a1, v1 = prev[0]  # first in list prev
            b1, w1 = prev[-1] # last in list prev
            a2, v2 = current[0] # first in list current
            b2, w2 = current[-1] # last in list current

            min_in_gap = min( [p[1] for p in pairs_all if p[0]>a1 and p[0]<a2] )
            max_in_gap = max( [p[1] for p in pairs_all if p[0]>a1 and p[0]<a2] )

            assert(Umin<=0 and Umax<=0)
            ok_min  = min_in_gap > (1+eta)*Umin
            ok_max = max_in_gap < (1-eta)*Umax
            print("OKs ", Umin, Umax, min_in_gap, max_in_gap, ok_min, ok_max)
            gap_indices = a2 - b1 - 1
            len1 = b1 - a1 + 1
            len2 = b2 - a2 + 1
            threshold_indices = eta * (len1 + len2)

            if gap_indices < threshold_indices and ok_min and ok_max:
                # Merge by concatenating the lists
                merged[-1] = prev + current
            else:
                merged.append(current)

        return merged

    @staticmethod
    def regularize_interval(interval, pairs_all):
        imin = min( [p[0] for p in interval] )
        imax = max( [p[0] for p in interval] )
        reg = [p for p in pairs_all if p[0]>=imin and p[0]<=imax]
        print("Regularization: initianl and final lengths are ",len(interval), len(reg))
        return reg

    @staticmethod
    def reindex_regularized_interval(interval):
        imin = min( [p[0] for p in interval] )
        reg = [ (p[0]-imin, p[1]) for p in interval]
        return reg

    @staticmethod
    def filter_uf_pLDDT_pairs(pLDDT_pairs, Umin, Umax):
        Ls = []
        pairs_all = pLDDT_pairs
        intervals = Intervals_tools.group_pairs_into_cc(pLDDT_pairs, Umin, Umax)
        Ls.append( max( [len(cc) for cc in intervals] ) )

        # merging intervals with gaps at threshold eta
        eta = 0.2
        intervals = Intervals_tools.merge_intervals(intervals, pairs_all, Umin, Umax, eta)
        lengths = [len(cc) for cc in intervals]
        lmax = max(lengths)
        imax = lengths.index(lmax)
        Ls.append( lmax )

        interval = intervals[ imax ]
        interval = Intervals_tools.regularize_interval(interval, pairs_all)
        umin = min( [p[1] for p in interval] )
        umax = max( [p[1] for p in interval] )
        Ls.append(len(interval))

        print("Lengths:", Ls)
        print("pLDDT values after regularization:", umin, umax, Umin, Umax)

        pLDDT_pairs = sorted(interval, key=lambda p: p[1])   # sort by increasing -pLDDT
        return pLDDT_pairs


    @staticmethod
    def filter_uf_pLDDT_pairs__old(pLDDT_pairs, Umin, Umax):

        pairs_all = pLDDT_pairs
        intervals = Intervals_tools.group_pairs_into_cc(pLDDT_pairs, Umin, Umax)
        lengths_before = [len(cc) for cc in intervals]
        total_before = np.sum(np.array(lengths_before))
        max_length_before = max( lengths_before )

        msg = "Connected components along the sequences for pLDDT values in [%s,%s] have lengths:" % \
            (Umin, Umax)
        print(msg)
        print(lengths_before)

        # merging intervals with gaps at threshold eta
        eta = 0.1
        intervals = Intervals_tools.merge_intervals(intervals, eta)

        # choosing the largest interval
        lengths = [len(cc) for cc in intervals]
        max_length_after = max(lengths)
        interval = intervals[ lengths.index(max_length_after) ] # largest interval

        interval = Intervals_tools.regularize_interval(interval, pairs_all)


        pLDDT_pairs = sorted(interval, key=lambda p: p[1])   # sort by increasing -pLDDT

        msg = "Intervals max lengths before and after merge at threshold %s: %s %s" % (eta, max_length_before, max_length_after)
        print(msg)
        print("Pairs, all and selected: ", len(pairs_all), len(pLDDT_pairs))
        return pLDDT_pairs
