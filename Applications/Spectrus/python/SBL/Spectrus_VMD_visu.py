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

        self.collect_resids_in_PDB(pdb_fpath)
        for f in cluster_files:
            self.dump_cluster(pdb_fpath, pdb_id, chain, f.rstrip(), k_best)
        print("View best cluster:", self.vmd_cmd_best)

    def collect_resids_in_PDB(self, pdb_fpath):
        with open(pdb_fpath) as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA" and line[21] == self.chainid:
                    resid = line[22:26].strip()
                    if resid in self.resids:
                        print("Spectrus VMD visu -- WARNING: double CA", resid, file=sys.stderr)
                        continue

                    self.resids.append(line[22:26].strip())

# Example clustering file
# #resid cluster_index
# 1 1
# 2 1
# 3 1
# 4 1
# 5 1
# 6 1
# 7 1
# 8 1
# 9 0
# 10 0
# 11 0
    def dump_cluster(self, pdb_fpath, pdb_id, chain, clustering_fpath, k_best):
        clusters = []
        pairs = []
        with open(clustering_fpath) as cf:
            for line in cf:
                if line[0] == "#":
                    continue
                p = line.split()
                pairs.append( (int(p[0]), int(p[1])) )
        cid_values =  [p[1]  for p in pairs]
        cid_set    = set(cid_values)

        # make sure each resid has its cluster index
        if len(self.resids) != len(clusters):
            print("ERROR since len(resids) != len(clusters): ", len(self.resids), len(clusters), file=sys.stderr)

        # groups all resids of the same cluster
        cluster_to_resids = {}
        for cid in list(cid_set):
            resids = [p[0] for p in pairs if p[1]==cid]
            cluster_to_resids[cid] = resids

        # dump selection
        re_cid = re.compile("-k(\d+).txt")
        rem = re_cid.search(os.path.basename(clustering_fpath))
        if not rem:
            print(os.path.basename(clustering_fpath))
            sys.exit("Cluster filename dot not end with -k(\d+).txt")
        clust_k = int(rem.group(1))
        ofp = "%s/vmd-%s-%s-k%s.vmd" % (self.odir, pdb_id, chain, clust_k)
        if clust_k == k_best:
            self.vmd_cmd_best = "vmd -e %s" % ofp

        fp = open(ofp, "w")
        fp.write( "mol new {0}\n".format(os.path.abspath(pdb_fpath)) )
        for cl in list(cid_set):
            fp.write("mol representation NewCartoon 0.300000 10.000000 4.100000 0\n")

            fp.write("mol color ColorID {0}\n".format(cl))
            resids_str = [str(r) for r in cluster_to_resids[cl]]
            fp.write( ("mol selection {chain %s and (resid %s)}\n" % (self.chainid, format(" ".join(sorted(list(resids_str)))))) )
            fp.write("mol material Opaque\n")
            fp.write("mol addrep top\n\n")
        fp.write( "display resetview\n")
        fp.close()
        print( ("Dumped " + ofp) )
