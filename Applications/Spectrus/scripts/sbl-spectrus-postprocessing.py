import os
import sys
import glob
import argparse
import subprocess

from SBL.Spectrus_VMD_DFAM import Spectrus_VMD_DFAM

class Postprocessing:
    # nb: keys not set have value None
    def __init__(self, options):
        self.options = options # options map
        if self.options["results_dir"] is None:
            sys.exit("Provide path to SPECTRUS results directory")

        if not os.path.exists(self.options["results_dir"]):
            sys.exit("Path to SPECTRUS results directory does not exist: {0}".format(self.options["results_dir"]))

        with open(self.options["results_dir"] + "/command.txt") as f:
            words = f.readlines()[0].split()
            self.pdb_fn = words[words.index("--filename")+1]
            self.pdb_id = os.path.basename(self.pdb_fn).replace(".pdb", "")
            self.chain = words[words.index("--load-chains")+1]

        cl_fn = glob.glob(self.options["results_dir"] + "/spectrus-clustering-????-?-k?.txt")[0]
        self.n_resid = int(subprocess.run(f"wc -l {cl_fn}", shell=True, stdout=subprocess.PIPE).stdout.decode('utf-8').split()[0])
        print("NRESID", self.n_resid)
        self.nclust_thr = int(self.n_resid / 35)
        k_peaks = self.retrieve_peaks_from_results_dir()
        print("Peaks: ", k_peaks)
        if len(k_peaks) > 1:
            resid, clust1, clust2 = self.find_metaclusters(k_peaks[0], k_peaks[1])
            stretches = self.find_stretches(clust1)
            clust, clust_fn = self.reassign_stretches(stretches, clust2, resid)
            """
            cuts = self.find_cuts(clust1, clust2)
            clust, clust_fn = self.generate_clust_from_cuts(resid, clust1, cuts)
            print(clust)
            print(self.options["results_dir"], self.pdb_fn, self.pdb_id, self.chain, [clust_fn], [])
            """
            print(self.options["results_dir"], self.pdb_fn, self.pdb_id, self.chain, [clust_fn], [])
            visu = Spectrus_VMD_DFAM(self.options["results_dir"], self.pdb_fn, self.pdb_id, self.chain, [clust_fn], [])

    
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
        best_scores_fn = self.options["results_dir"] + "/scores-best.csv"

        if not os.path.exists(best_scores_fn):
            sys.exit("Best scores CSV file not found: {0}".format(best_scores_fn))

        with open(best_scores_fn) as f:
            k_list, score_list = [], []
            for line in f.readlines()[1:]:
                fields = line.split(",")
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


    def launch_dfamily(self, k1, k2):
        lines =  os.popen('which sbl-cmp-clust-dfam.exe').readlines()

        if len(lines)!=1:
            sys.exit("Problem in retrieving the executable sbl-cmp-clust-dfam.exe. Make sure it is in your PATH")

        pdb_id = self.pdb_id
        chain = self.chain
        dfam1 = self.options["results_dir"] + f"/dfam-{pdb_id}-{chain}-k{k1}.txt"
        dfam2 = self.options["results_dir"] + f"/dfam-{pdb_id}-{chain}-k{k2}.txt"
        print(f"sbl-cmp-clust-dfam.exe -f {dfam1} -f {dfam2} --diameter-constraint 2 --num-iterations 100")
        subprocess.run(f"sbl-cmp-clust-dfam.exe -f {dfam1} -f {dfam2} --diameter-constraint 2 --num-iterations 100", shell=True) 


    def find_metaclusters(self, k1, k2):
        self.launch_dfamily(k1, k2)

        meta_conv1 = {}
        with open("sbl-d-family-matching__clust1_meta_clusters.txt") as f:
            for line in f:
                fields = line.split()
                meta_conv1[fields[0]] = fields[1]

        meta_conv2 = {}
        with open("sbl-d-family-matching__clust2_meta_clusters.txt") as f:
            for line in f:
                fields = line.split()
                meta_conv2[fields[0]] = fields[1]

        resid = []
        clust1 = []
        clust1_query = self.options["results_dir"] + f"spectrus-clustering-????-?-k{k1}.txt"
        clust1_fn = glob.glob(clust1_query)[0]
        with open(clust1_fn) as f:
            for line in f.readlines()[1:]:
                fields = line.split()
                resid.append(fields[0])
                clust1.append(fields[1])
 
        clust2 = []
        clust2_query = self.options["results_dir"] + f"spectrus-clustering-????-?-k{k2}.txt"
        clust2_fn = glob.glob(clust2_query)[0]
        with open(clust2_fn) as f:
            for line in f.readlines()[1:]:
                fields = line.split()
                clust2.append(fields[1])

        print("CLUSTS", set(clust1), set(clust2), set([x for x in meta_conv1]), set([x for x in meta_conv2])) 
        for i in range(len(clust1)):
            clust1[i] = meta_conv1[clust1[i]]
            clust2[i] = meta_conv2[clust2[i]]
 
        return resid, clust1, clust2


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


    def reassign_stretches(self, stretches, clust, resid):
        new_clust = []
        for stretch in stretches:
            clust_s = set(clust[stretch[0][0]:stretch[0][1]+1])
            c_max = sorted([(clust[stretch[0][0]:stretch[0][1]+1].count(c), c) for c in clust_s], key= lambda x: x[0])[-1][1]
            if stretch[1] != c_max:
                print("REASSIGNMENT", stretch, "BECOMES", c_max)
            new_clust += [c_max]*(stretch[0][1]+1-stretch[0][0])

        newk = 0
        new_clust_fn = self.options["results_dir"] + f"postprocessing-clustering-k{newk}.txt"
        with open(new_clust_fn, "w") as f:
            f.write("#resid cluster_index\n")
            for i in range(len(resid)):
                f.write("{0} {1}\n".format(resid[i], new_clust[i]))        

        return new_clust, new_clust_fn
 

    def _find_cuts(self, clust):
        cuts = []

        for i in range(1,len(clust)):
            if clust[i-1] != clust[i]:
                cuts.append((i, (clust[i-1], clust[i])))

        return cuts

        
    def find_cuts(self, clust1, clust2, perc_thr=0.05):
        assert len(clust1) == len(clust2), "The two lists must be the same size"

        cuts1 = self._find_cuts(clust1)
        cuts2 = self._find_cuts(clust2)

        print("CUTS1", cuts1)
        print("CUTS2", cuts2)

        # ASYMMETRY HERE: cuts1 seek confirmation in cuts2
        confirmed_cuts1 = []
        thr = int(perc_thr*len(clust1))
        for cut in cuts1:
            ic_found = None
            for ic in range(len(cuts2)):
                if abs(cut[0]-cuts2[ic][0]) < thr and cut[1] == cuts2[ic][1]:
                    confirmed_cuts1.append(cut)
                    ic_found = ic
                    break
            if ic_found is not None:
                cuts2.pop(ic_found)

        print("CONFIRMED CUTS1", confirmed_cuts1)

        return confirmed_cuts1


    def generate_clust_from_cuts(self, resid, orig_clust, cuts):
        orig_cuts = self._find_cuts(orig_clust)
        
        clust_len = len(resid)
        cut_idx = [x[0] for x in cuts]
        orig_cuts = [x for x in orig_cuts if x[0] in cut_idx]
        print("CONFIRMED ORIG CUTS1", orig_cuts)
        c = orig_cuts[0][1][0]
        new_clust = []
        for i in range(clust_len):
            if i in cut_idx:
                idx = cut_idx.index(i)
                c = orig_cuts[idx][1][1]
            new_clust.append(c)

        newk = len(set(new_clust))
        newk = 0
        new_clust_fn = self.options["results_dir"] + f"postprocessing-clustering-k{newk}.txt"
        with open(new_clust_fn, "w") as f:
            f.write("#resid cluster_index\n")
            for i in range(len(resid)):
                f.write("{0} {1}\n".format(resid[i], new_clust[i]))

        return new_clust, new_clust_fn
       

#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-r", "--results-dir", dest="results_dir", help="Path to results directory")

options = parser.parse_args()
options_map = vars(options)
proj = Postprocessing(options_map)
