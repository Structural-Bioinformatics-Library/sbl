import os
import re
import sys
import pdb

# A file dumping one VMD file for each clustering produced by Spectrus
class Spectrus_VMD_visu:

    def __init__(self, odir, pdb_fpath, pdb_id, chain, cluster_files, k_best, original_spectrus=False):
        self.odir = odir
        self.chainid = chain
        self.original_spectrus = original_spectrus
        self.resids = []
        self.vmd_cmd_best = ""

        self.collect_resids(pdb_fpath)
        for f in cluster_files:
            self.dump_cluster(pdb_fpath, pdb_id, chain, f.rstrip(), k_best)
        print("View best cluster:", self.vmd_cmd_best)

    def collect_resids(self, pdb_fpath):
        with open(pdb_fpath) as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA" and line[21] == self.chainid:
                    resid = line[22:26].strip()
                    if resid in self.resids:
                        print("WARNING: double CA", resid, file=sys.stderr)
                        continue
                    self.resids.append(line[22:26].strip())

    def dump_cluster(self, pdb_fpath, pdb_id, chain, cluster_fpath, k_best):
        clusters = []
        with open(cluster_fpath) as cf:
            for line in cf:
                if line.strip() and line[0] != "#":
                    clusters.append(line.split()[1].strip() if self.original_spectrus else line.strip())

        # make sure each resid has its cluster index
        if len(self.resids) != len(clusters):
            print("ERROR since len(resids) != len(clusters): ", len(self.resids), len(clusters), file=sys.stderr)

        # groups all resids of the same cluster
        cl_rid = {}
        for i in range(len(self.resids)):
            if clusters[i] not in cl_rid:
                cl_rid[clusters[i]] = set()
            cl_rid[clusters[i]].add(self.resids[i])

        # dump selection
        re_cid = re.compile("-k(\d+).txt")
        rem = re_cid.search(os.path.basename(cluster_fpath))
        if not rem:
            print(os.path.basename(cluster_fpath))
            sys.exit("Cluster filename dot not end with -k(\d+).txt")
        clust_id = int(rem.group(1))
        ofp = "%s/vmd-%s-%s-%s.vmd" % (self.odir, pdb_id, chain, clust_id)
        if clust_id == k_best:
            self.vmd_cmd_best = "vmd -e %s" % ofp

        fp = open(ofp, "w")
        fp.write( "mol new {0}\n".format(os.path.abspath(pdb_fpath)) )
        for cl in cl_rid:
            # fp.write("mol representation Licorice 0.300000 12.000000 12.000000\n")
            fp.write("mol representation NewCartoon 0.300000 10.000000 4.100000 0\n")

            fp.write("mol color ColorID {0}\n".format(cl))
            # fp.write("mol selection {{resid {0}}}\n".format(" ".join(sorted(list(cl_rid[cl])))))
            fp.write( ("mol selection {chain %s and (resid %s)}\n" % (self.chainid, format(" ".join(sorted(list(cl_rid[cl])))))) )
            fp.write("mol material Opaque\n")
            fp.write("mol addrep top\n\n")
        fp.write( "display resetview\n")
        fp.close()
        print( ("Dumped " + ofp) )
