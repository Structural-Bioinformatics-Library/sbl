import numpy as np
import os
import pdb
import sys
import re
import gzip
import shutil
import multiprocessing
import bisect
from pathlib import Path

from SBL.Union_find import *

def getenv_or_die(name, msg=None):
    if not(name in os.environ.keys()):
        err = "The env. %s must be defined. exiting." % name
        if msg is not None:
           err += msg
        sys.exit(err)
    else:
        return os.environ.get(name)

def _getenv_or_none(name):
    return os.environ.get(name, None)

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::PDB_utilities::UF_null_model ,
##  Long: this class implements the null model for filtrations
##  Short: this class implements the null model for filtrations
## }
#i################################################################################

class UF_null_model:

    # In-memory cache: {n (int): raw_line (str)} loaded from bundled pval-B2000.txt.gz
    _pval_cache = {}
    _pval_cache_loaded = False

    # ------------------------------------------------------------------
    # Bundled pval data helpers
    # ------------------------------------------------------------------
    @staticmethod
    def _find_bundled_pval_path(B=2000):
        """Locate the shipped pval-B<B>.txt.gz inside the parameters/ directory."""
        fname = f"pval-B{B}.txt.gz"
        # 1. Next to the installed script in PATH
        script = shutil.which("sbl-alphafold-abstraqt.py")
        if script:
            candidate = Path(script).parent / "parameters" / fname
            if candidate.exists():
                return candidate
        # 2. Via SBL_DIR environment variable
        sbl_dir = _getenv_or_none("SBL_DIR")
        if sbl_dir:
            candidate = (Path(sbl_dir) /
                         "Applications/Alphafold_analysis/scripts/parameters" / fname)
            if candidate.exists():
                return candidate
        return None

    @classmethod
    def _ensure_pval_cache(cls, B=2000):
        """Load the bundled pval-B<B>.txt.gz into *_pval_cache* (once)."""
        if cls._pval_cache_loaded:
            return
        path = cls._find_bundled_pval_path(B)
        if path is not None:
            with gzip.open(str(path), 'rt') as fh:
                for line in fh:
                    line = line.rstrip()
                    if not line:
                        continue
                    n_str = line.split(None, 1)[0]
                    try:
                        n = int(n_str)
                    except ValueError:
                        continue
                    cls._pval_cache[n] = line
        cls._pval_cache_loaded = True

    @classmethod
    def _flush_pval_cache(cls, B=2000):
        """Rewrite the bundled pval-B<B>.txt.gz from the in-memory cache."""
        path = cls._find_bundled_pval_path(B)
        if path is None:
            # Try to create it in a writable location
            script = shutil.which("sbl-alphafold-abstraqt.py")
            if script:
                params_dir = Path(script).parent / "parameters"
                params_dir.mkdir(parents=True, exist_ok=True)
                path = params_dir / f"pval-B{B}.txt.gz"
            else:
                sbl_dir = _getenv_or_none("SBL_DIR")
                if sbl_dir:
                    params_dir = (Path(sbl_dir) /
                                  "Applications/Alphafold_analysis/scripts/parameters")
                    params_dir.mkdir(parents=True, exist_ok=True)
                    path = params_dir / f"pval-B{B}.txt.gz"
        if path is None:
            return
        # Write all cached lines sorted by n
        with gzip.open(str(path), 'wt') as fh:
            for n in sorted(cls._pval_cache.keys()):
                fh.write(cls._pval_cache[n].rstrip() + '\n')
        print(f"Updated bundled pval archive: {path}")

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
        UF_null_model._ensure_pval_cache(B)
        pairs_all = [(n, B) for n in range(nmin, nmax+1)]
        pairs = []
        for n in range(nmin, nmax+1):
            # Already in bundled cache?
            if n in UF_null_model._pval_cache:
                continue
            sought = UF_null_model.get_MC_pvalue_ofpath(n, B)
            if sought is None or not os.path.exists(sought):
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

        # since B is large: store in cache and optionally write individual files
        for line in results:
            aux = re.split(r"\s+", line.rstrip())
            n = aux[0]
            # Always store in memory cache
            try:
                UF_null_model._pval_cache[int(n)] = line.rstrip()
            except ValueError:
                pass
            ofpath = UF_null_model.get_MC_pvalue_ofpath(n, B)
            if ofpath is not None:
                fp = open(ofpath, "w")
                fp.write(line)
                fp.close()
                print("Dumped ",ofpath)

        # Persist newly computed values into the bundled .gz archive
        UF_null_model._flush_pval_cache(B)

    @staticmethod
    def get_MC_pvalue_ofpath(n, B):
        """Return path for a per-n pval file under $AFDB. Returns None if $AFDB is unset."""
        afdb = _getenv_or_none("AFDB")
        if afdb is None:
            afdb = _getenv_or_none("afdb")
        if afdb is None:
            return None
        odir = afdb + "/pval-B%d" % B
        if not os.path.exists(odir):
            os.makedirs(odir, exist_ok=True)
        return "%s/Ck-MC-pval-n%s.txt" % (odir, n)

    @staticmethod
    def get_MC_pvalue_from_file(Tobs, ifpath):
        assert( os.path.exists(ifpath) )
        line = open(ifpath).readlines()[0]
        return UF_null_model._pvalue_from_line(Tobs, line)

    @staticmethod
    def _pvalue_from_line(Tobs, line):
        """Compute the MC p-value from a single text line (shared by file and cache paths)."""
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
        # 1. Try bundled compressed archive first
        UF_null_model._ensure_pval_cache(B)
        if n in UF_null_model._pval_cache:
            return UF_null_model._pvalue_from_line(Tobs, UF_null_model._pval_cache[n])

        # 2. Fall back to individual file under $AFDB
        sought = UF_null_model.get_MC_pvalue_ofpath(n, B)
        if sought is not None and os.path.exists(sought):
            return UF_null_model.get_MC_pvalue_from_file(Tobs, sought)

        # 3. Compute on the fly (if small enough)
        if n > 1000:
            print("Too large: run offline.\n")
            return -1  # which it should never be
        else:
            print("On the fly calculation of the MC p-value...")
            if sought is not None:
                UF_null_model.compute_max_Ck_muk_table(n, n, B)
                return UF_null_model.get_MC_pvalue_from_file(Tobs, sought)
            else:
                # No $AFDB — compute, cache, persist to .gz, and return
                line = UF_null_model.get_max_Ck_muk_statistic(n, B)
                UF_null_model._pval_cache[n] = line.rstrip()
                UF_null_model._flush_pval_cache(B)
                return UF_null_model._pvalue_from_line(Tobs, line)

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
