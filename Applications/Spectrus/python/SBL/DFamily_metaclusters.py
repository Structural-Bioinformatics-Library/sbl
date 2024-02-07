import os
import sys
import subprocess

from SBL.Spectrus_stats_utils import VoI

class DFamily_metaclusters():
    def __init__(self, f1, f2):
        self.dfam1, self.dfam2 = f1, f2
        if not os.path.exists(self.dfam1):
            sys.exit(f"Error: file {self.dfam1} does not exist")
        if not os.path.exists(self.dfam2):
            sys.exit(f"Error: file {self.dfam2} does not exist")
        with open(self.dfam1) as f:
            for line in f:
                if line.startswith("#") or len(line.split()) != 1:
                    sys.exit(f"Error: file {self.dfam1} not in the good format (only one column, no header)")
        with open(self.dfam2) as f:
            for line in f:
                if line.startswith("#") or len(line.split()) != 1:
                    sys.exit(f"Error: file {self.dfam2} not in the good format (only one column, no header)")


    def launch_dfamily(self):
        lines =  os.popen('which sbl-cmp-clust-dfam.exe').readlines()

        if len(lines)!=1:
            sys.exit("Problem in retrieving the executable sbl-cmp-clust-dfam.exe. Make sure it is in your PATH")

        dfam1, dfam2 = self.dfam1, self.dfam2
        print(f"sbl-cmp-clust-dfam.exe -f {dfam1} -f {dfam2} --diameter-constraint 2 --num-iterations 100")
        subprocess.run(f"sbl-cmp-clust-dfam.exe -f {dfam1} -f {dfam2} --diameter-constraint 2 --num-iterations 100", shell=True) 


    def find_metaclusters(self):
        self.launch_dfamily()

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

        clust1 = []
        with open(self.dfam1) as f:
            for line in f.readlines():
                fields = line.split()
                clust1.append(fields[0])
 
        clust2 = []
        with open(self.dfam2) as f:
            for line in f.readlines():
                fields = line.split()
                clust2.append(fields[0])

        #print("CLUSTS", set(clust1), set(clust2), set([x for x in meta_conv1]), set([x for x in meta_conv2])) 
        for i in range(len(clust1)):
            clust1[i] = meta_conv1[clust1[i]]
            clust2[i] = meta_conv2[clust2[i]]
 
        return clust1, clust2


    def metaclusters_VoI():
        clust1, clust2 = find_metaclusters()
        print("Metaclusters_VoI", VoI(clust1, clust2))


if __name__ == "__main__":
    clust_fn1, clust_fn2 = sys.argv[1], sys.argv[2]
    DFM = DFamily_metaclusters(clust_fn1, clust_fn2)
    DFM.metaclusters_VoI()
