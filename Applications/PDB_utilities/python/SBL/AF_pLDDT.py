import os
import pdb
import sys
import glob
from tqdm import tqdm

from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

import statistics
import numpy as np

from Bio import SearchIO
from Bio.PDB.PDBParser import PDBParser
from Bio import PDB
from Bio.PDB import PDBIO
from Bio import SeqIO
from Bio.PDB.Polypeptide import PPBuilder

from SBL import SBL_pytools
from SBL_pytools import *

from SBL import SBL_PDB_toolbox
from SBL_PDB_toolbox  import *

from SBL import AF_toolbox
from AF_toolbox import *

# Stats for a chain
#i################################################################################
class Chain_pLDDT_stats:
    def __init__(self, pdb_id, values):
        self.m_pdb_id = pdb_id
        self.m_values = values
        self.m_size = len(values)

        self.m_min = min(values)
        self.m_median = statistics.median(values)
        self.m_mean = np.mean(values)
        self.m_max = max(values)

    def pretty_print(self):
        msg = "File %s has %d a.a.; " %  \
            (os.path.basename(os.path.dirname(self.m_pdb_id))+"/"+os.path.basename(self.m_pdb_id), self.m_size)
        msg += "pLDDT min/med/max: %.2f %.2f %.2f" % (self.m_min, self.m_median, self.m_max)
        return msg


#
#i################################################################################
class AF_pLDDT_directory:

    def __init__(self, dpath, dump=True):
        self.m_dpath = dpath
        self.m_dname = os.path.basename(dpath)
        self.m_odir = "%s/%s-gen-pLDDT" % (self.m_dpath, self.m_dname)
        self.m_tex_incl_dir = "%s-gen-pLDDT" % self.m_dname

        if not os.path.exists(self.m_odir):
            cmd = "mkdir -p %s" % self.m_odir
            os.system( cmd )


    def run(self):
        print("\n=== Processing ", self.m_dpath)

        # untar / gunzip if necessary
        AF_toolbox.prepare_directory(self.m_dpath)
        pdbs = glob.glob(os.path.join(self.m_dpath, "*.pdb"))

        figs_infos = []

        print("Starting // calculation")
        pool = multiprocessing.Pool()  # Create a multiprocessing Pool

        # # Working: changed to have the progress bar
        # # If you're using Pool.map(), try using Pool.imap() or Pool.map_async() instead,
        # # as these functions allow lazy iteration and reduce memory load.
        # results = pool.map(AF_pLDDT_parallel.AF_pLDDT_one_file, pdbs)
        # pool.close()  # Close the pool
        # pool.join()  # Wait for all processes to finish
        # # merged = list(itertools.chain(*results))

        results = []
        with tqdm(total=len(pdbs)) as pbar:
            for result in pool.imap_unordered(AF_pLDDT_parallel.AF_pLDDT_one_file, pdbs):
                results.append(result)
                pbar.update(1)  # Update the progress bar as each task completes

        merged = list(itertools.chain(*[res.m_values for res in results]))
        medians = [l.m_median for l in results]
        means =   [l.m_mean for l in results]

        # # with imap()
        # results_iter = pool.imap(AF_toolbox.AF_pLDDT, pdbs)
        # pool.close()  # Close the pool
        # pool.join()  # Wait for all processes to finish
        # merged = list(itertools.chain(*results_iter))

        # # with map_async()
        # results_async = pool.map_async(AF_toolbox.AF_pLDDT, pdbs)
        # pool.close()  # Close the pool
        # pool.join()  # Wait for all processes to finish
        # results = results_async.get()
        # merged = list(itertools.chain(*results))

        print("Calculation done")
        num_prot = len(results)
        num_aa = len(merged)

        print("All pLDDT values for ", self.m_dname, len(results), len(merged))

        title = self.m_dname + " pLDDT all values"
        suf_all = "%s-pLDDT-all-histogram.png" % self.m_dname
        figs_infos.append( (suf_all, "pLDDT all") )
        ofpath = "%s/%s" % (self.m_odir, suf_all)
        values_all = AF_pLDDT_parallel.histo_pLDDT_organism(merged, title, ofpath)

        title = self.m_dname + " pLDDT median values"
        suf_median = "%s-pLDDT-median-histogram.png" % self.m_dname
        figs_infos.append( (suf_median, "pLDDT median") )
        ofpath = "%s/%s" % (self.m_odir, suf_median)
        values_median = AF_pLDDT_parallel.histo_pLDDT_organism(medians, title, ofpath)

        title = self.m_dname + " pLDDT mean values"
        suf_mean = "%s-pLDDT-mean-histogram.png" % self.m_dname
        figs_infos.append( (suf_mean, "pLDDT mean") )
        ofpath = "%s/%s" % (self.m_odir, suf_mean)
        values_mean = AF_pLDDT_parallel.histo_pLDDT_organism(means, title, ofpath)

        tex = (r"\subsection{%s}" % self.m_dname) + "\n\n"
        caption = "%s: pLDDT statistics" % self.m_dname
        tex_label = "fig:pLDDT-%s" % self.m_dname

        # 1. Figures
        tex = SBL_pytools_latex.figs_in_tabular(caption, tex_label, figs_infos, self.m_tex_incl_dir, 3)

        # 2. Table: statistics on pLDDT
        cols = ["50", "70", "90"]
        rows = [("%s/all" % self.m_dname), ("%s/median" % self.m_dname),  ("%s/mean" % self.m_dname)]
        values = np.stack( (values_all, values_median, values_mean), axis=0)
        caption = "%s: CDF pLDDT" % self.m_dname
        label = re.sub("_", r"\_", ("CDF-pLDDT-%s" % self.m_dname) )
        tex += SBL_pytools_latex.tabular_in_table(cols, rows, values, caption, label)

        # 3. Finally, let us collect to worst and best medians
        results_sorted_median = sorted(results, key=lambda res: res.m_median)

        M = len(results)//2
        bad = [r.pretty_print() for r in results_sorted_median[0:3]]
        top = [r.pretty_print() for r in results_sorted_median[-3:]]
        med = [r.pretty_print() for r in results_sorted_median[M-1:M+2]]

        tex += "\n" + r"\begin{itemize}" + "\n"
        tex += r"\item " + "Worst cases, top 3: " + re.sub("_", r"\_", str(bad)) + "\n"
        tex += r"\item " + "Median cases, 3 of them: " + re.sub("_", r"\_", str(med)) + "\n"
        tex += r"\item " + "Top   cases, top 3: " + re.sub("_", r"\_", str(top)) + "\n"
        tex += r"\end{itemize}" + "\n"



        fpath = "%s/%s-pLDDT-analysis.tex" % (self.m_odir, self.m_dname)
        fp = open(fpath, "w") # append mode
        fp.write(tex)
        fp.close()
        print("Written ", fpath)


#
#i################################################################################

def get_x_for(x, bins, cdf):
    n = cdf.size
    for i in range(0,n):
        if bins[i]>x:
            return cdf[i]

class AF_pLDDT_parallel:
    # https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.hist.html
    # https://docs.astropy.org/en/latest/visualization/histogram.html#bayesian-models
    @staticmethod
    def histo_pLDDT_organism(values, title, fpath):
        plt.title(title)

        fig, ax1 = plt.subplots()
        # left axis
        # options for bins: 'scott' 'fd'
        counts, bins, _ = ax1.hist(values, bins='fd', density=True, alpha=0.6, color='g', label='Histogram')
        ax1.set_ylabel('Density')
        ax1.set_xlabel('Values')

        # right axis
        ax2 = ax1.twinx()
        cdf = np.cumsum(counts)
        cdf = cdf / cdf[-1]  # Normalize the CDF
        ax2.plot(bins[:-1], cdf, color='b', label='CDF', linewidth=2)
        ax2.set_ylabel('Cumulative Probability')

        # Vertical lines for pLDDT confidence values
        #ax1.axvline(x=50, color='r', linestyle='--', linewidth=2, label='x=50')
        #ax1.axvline(x=75, color='b', linestyle='-', linewidth=2, label='x=75')
        ax1.axvline(x=90, color='b', linestyle='--', linewidth=2, label='pLDDT=90')
        ax1.axvline(x=70, color='c', linestyle='-', linewidth=2, label='pLDDT=70')
        ax1.axvline(x=50, color='k', linestyle='-', linewidth=2, label='pLDDT=50')

        # nb: bins has n+1 numbers
        # interp requires the same num of values in x an y  => ignore the left edge of 1st bin
        x1 = 50; y1 = np.interp(x1, bins[1:], cdf); yy1 = get_x_for(x1, bins, cdf)
        x2 = 70; y2 = np.interp(x2, bins[1:], cdf); yy2 = get_x_for(x2, bins, cdf)
        x3 = 90; y3 = np.interp(x3, bins[1:], cdf); yy3 = get_x_for(x3, bins, cdf)
        # print("vvalues ",y1,y2,y3)
        # print("vvalues ",yy1,yy2,yy3)

        # Add a legend for the histogram and CDF
        fig.legend(loc='upper left')
        plt.savefig(fpath)
        print("Dumped  ", fpath)
        plt.close()

        return [y1,y2,y3]

    @staticmethod
    def AF_pLDDT_one_file(pdb_fpath, dump=True, verbose=False):

        model = AF_toolbox.AF_PDB_loader(pdb_fpath, dump)
        pLDDT_values=[]  # of this chain

        for chain in model:
            for res in chain:
                for atom in res:
                    if atom.name == "CA":
                        pLDDT_values.append(atom.bfactor)

        stats = Chain_pLDDT_stats(pdb_fpath, pLDDT_values)
        if verbose:
            stats.pretty_print()
        return stats

    @staticmethod
    def AF_pLDDT_directory_parallel(dpath, dump=True):
        afd = AF_pLDDT_directory(dpath, dump)
        afd.run()
