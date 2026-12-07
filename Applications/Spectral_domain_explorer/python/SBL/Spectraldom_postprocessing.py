import os
import sys
import glob
import argparse
import subprocess

from SBL.Spectraldom_VMD_DFAM import Spectraldom_VMD_DFAM
from SBL.Spectraldom_stats_utils import VoI
from SBL.DFamily_metaclusters import DFamily_metaclusters

class Postprocessing:
    # nb: keys not set have value None
    def __init__(self, options):
        self.options = options # options map
        if self.options["results_dir"] is None:
            sys.exit("Provide path to SPECTRUS results directory")

        if not os.path.exists(self.options["results_dir"]):
            sys.exit("Path to SPECTRUS results directory does not exist: {0}".format(self.options["results_dir"]))

        if options["pdb_structure"] and options["pdb_chain"]:
            self.pdb_fn = options["pdb_structure"]
            self.chain = options["pdb_chain"]
        else:
            with open(self.options["results_dir"] + "/command.txt") as f:
                words = f.readlines()[0].split()
                if self.options["pdb_structure"] and self.options["pdb_chain"]:
                    self.pdb_fn = self.options["pdb_structure"]
                    self.chain = self.options["pdb_chain"]
                elif "--filename" in words:
                    self.pdb_fn = words[words.index("--filename")+1]
                    self.chain = words[words.index("--load-chains")+1]
        self.pdb_id = os.path.basename(self.pdb_fn).replace(".pdb", "")

        if options["clust_fn1"]:
            cl_fn = options["clust_fn1"]
        else:
            try:
                cl_fn = glob.glob(self.options["results_dir"] + "/spectraldom-clustering-*-?-k?.txt")[0]
            except:
                cl_fn = glob.glob(self.options["results_dir"] + "/spectraldom-clustering-*_?-k?.txt")[0]
        resid = []
        with open(cl_fn) as f:
            for line in f:
                if not line.startswith("#"):
                    resid.append(int(line.split()[0]))
        self.n_resid = len(resid)
        self.nclust_thr = int(self.n_resid / 35)

        if options["clust_fn1"] and options["clust_fn2"]:
            clust_fn1 = options["clust_fn1"]
            clust_fn2 = options["clust_fn2"]
            dfam_fn1 = os.path.dirname(options["clust_fn1"]) + f"/dfam-{self.pdb_id}-{self.chain}-k1000.txt"
            dfam_fn2 = os.path.dirname(options["clust_fn2"]) + f"/dfam-{self.pdb_id}-{self.chain}-k2000.txt"
            subprocess.run(f"awk 'NR>1{{print $2}}' {clust_fn1} > {dfam_fn1}", shell=True)
            subprocess.run(f"awk 'NR>1{{print $2}}' {clust_fn2} > {dfam_fn2}", shell=True)
        else:
            k_peaks = self.retrieve_peaks_from_results_dir()
            print("Peaks: ", k_peaks)
            dfam_fns = glob.glob(self.options["results_dir"] + "/dfam-*-?-k*.txt")
            if len(k_peaks) > 1:
                dfam_fn1 = [fn for fn in dfam_fns if fn.endswith("-k"+str(k_peaks[0])+".txt")][0]
                dfam_fn2 = [fn for fn in dfam_fns if fn.endswith("-k"+str(k_peaks[1])+".txt")][0]
            else:
                sys.exit("Only 1 peak - Nothing can be done. You can force this and use -kf1 and -kf2")

        DFM = DFamily_metaclusters(dfam_fn1, dfam_fn2)
        clust1, clust2 = DFM.find_metaclusters()
        print("Postprocessing_Metaclusters_VoI", VoI([int(x) for x in clust1], [int(x) for x in clust2]))

        """
        stretches = self.find_stretches(clust1)
        print("STRETCHES TOP", stretches)
        print("CLUSTERS CORR", clust2)
        clust, clust_fn = self.reassign_stretches(stretches, clust2, resid)
        print("REASSIGNED CLUST", clust)
        """

        print("CLUSTERS 1", clust1)
        print("CLUSTERS 2", clust2)
        stretches2 = self.find_stretches(clust2)
        print("STRETCHES 2", stretches2)
        clust2_pass1, clust_fn = self.reassign_stretches(stretches2, clust1, resid, noprint=True)
        print("CLUSTERS 2 PASS 1", clust2_pass1)
        stretches1 = self.find_stretches(clust1)
        print("STRETCHES 2", stretches1)
        clust, clust_fn = self.reassign_stretches(stretches1, clust2_pass1, resid)
        print("CLUSTERS 1 PASS 2", clust)

        visu = Spectraldom_VMD_DFAM(self.options["results_dir"], self.pdb_fn, self.pdb_id, self.chain, [clust_fn], [])


    def _find_peaks_in_list(self, l):
        if len(l) < 2:
            sys.exit("The list provided contains less than 2 elements: no peak can be found")

        peaks = []
        left, right = None, None
        for i in range(len(l)):
            left = i-1 if i-1 >= 0 else None
            right = i+1 if i+1 < len(l) else None
            if (left is None and right is not None and l[i] > l[right]) or (right is None and left is not None and l[i] > l[left]) or (right is not None and left is not None and l[i] > l[right] and l[i] > l[left]):
                peaks.append(i)
        return peaks


    def retrieve_peaks_from_results_dir(self):
        best_scores_fn = f"{self.options['results_dir']}/{[x for x in self.options['results_dir'].split('/') if x][-1]}-quality-score-plot.txt"

        if not os.path.exists(best_scores_fn):
            sys.exit("Best scores CSV file not found: {0}".format(best_scores_fn))

        with open(best_scores_fn) as f:
            k_list, score_list = [], []
            for line in f.readlines()[1:]:
                fields = line.split() #line.split(",")
                k = int(fields[0])
                if k < self.nclust_thr:
                    score = float(fields[3])
                    k_list.append(k)
                    score_list.append(score)

        k_peaks = [k_list[y] for y in self._find_peaks_in_list(score_list)]
        if len(k_peaks) < 2 and len(k_list) > 1:
            k_score = list(zip(k_list, score_list))
            second_best_k = sorted(k_score, key= lambda x:x[1])[-2]
            k_peaks.append(second_best_k[0])
        return k_peaks


    def find_stretches(self, clust):
        stretches = []
        c_old = ""
        i_old = -1
        for i, c in enumerate(clust):
            if c != c_old:
                if i_old >= 0:
                    stretches.append(((i_old, i-1), c_old))
                c_old = c
                i_old = i
        stretches.append(((i_old, i), c_old))
        return stretches


    def find_stretches_d(self, clust):
        stretches = {}
        c_old = ""
        i_old = -1
        for i, c in enumerate(clust):
            if c != c_old:
                if i_old >= 0:
                    if c_old not in stretches:
                        stretches[c_old] = []
                    stretches[c_old].append((i_old, i-1))
                c_old = c
                i_old = i
        stretches.append(((i_old, i), c_old))
        return stretches


    def reassign_stretches(self, stretches, clust, resid, noprint=False):
        assert len(clust) == len(resid), "ERROR: clust and resid not the same length\n{0}\n{1}".format(clust, resid)

        new_clust = []
        for stretch in stretches:
            print(stretch)
            clust_s = set(clust[stretch[0][0]:stretch[0][1]+1])
            print(clust_s)
            c_max = sorted([(clust[stretch[0][0]:stretch[0][1]+1].count(c), c) for c in clust_s], key= lambda x: x[0])[-1][1]
            print(c_max)
            new_clust += [c_max]*(stretch[0][1]+1-stretch[0][0])
            print(new_clust)

        if noprint:
            return new_clust, ""

        newk = 0
        new_clust_fn = self.options["results_dir"] + f"/postprocessing-clustering-k{newk}.txt"
        with open(new_clust_fn, "w") as f:
            f.write("#resid cluster_index\n")
            for i in range(len(resid)):
                f.write("{0} {1}\n".format(resid[i], new_clust[i]))

        return new_clust, new_clust_fn
