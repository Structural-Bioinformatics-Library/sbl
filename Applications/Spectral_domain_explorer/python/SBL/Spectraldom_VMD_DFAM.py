import os
import re
import sys
import pdb

from SBL.SBL_PDB_toolbox  import SBL_PDB_toolbox

# A class dumping (i) one VMD file for each clustering produced by Spectraldom (ii) one file for DFAM matching
class Spectraldom_VMD_DFAM:

    def __init__(self, odir, pdb_fpath, pdb_id, chain, clusterings, k_values, original_spectrus=False):
        self.odir = odir
        self.chainid = chain
        self.original_spectrus = original_spectrus
        self.resids = []
        self.combined_rmsd_args = ""
        self.dfam_files = []

        # self.collect_resids_in_PDB(pdb_fpath)
        list_of_chains = []
        cs = SBL_PDB_toolbox.list_chains(pdb_fpath, list_of_chains)
        resids = cs[chain].get_resids_set()

        re_cid = re.compile("-k(\d+).txt")
        vmd_commands = []
        for f in clusterings:
            f = f.rstrip()
            rem = re_cid.search(os.path.basename(f))
            if not rem:
                print(os.path.basename(f))
                sys.exit("Cluster filename dot not end with -k(\d+).txt")
            clust_k = int(rem.group(1)) #
            ofp_vmd = "%s/vmd-%s-%s-k%s.vmd" % (self.odir, pdb_id, chain, clust_k)
            self.dump_clustering_vmd(pdb_fpath, resids, f.rstrip(), ofp_vmd) # for VMD

            ofp_dfam = "%s/dfam-%s-%s-k%s.txt" % (self.odir, pdb_id, chain, clust_k)
            self.dump_clustering_dfam(pdb_fpath, f.rstrip(), ofp_dfam)       # for DFAM

            if clust_k in k_values:
                vmd_cmd = "vmd -e %s" % ofp_vmd
                vmd_commands.append( vmd_cmd )

            # special processing for local maxima
            if clust_k in k_values:
                self.combined_rmsd_args += SBL_PDB_toolbox.dump_clustering_into_rmsdcomb_spec_file(self.odir, pdb_id, chain, f)



        print("\n=== (vmd) Commands for local maxima--in order of decreasing score:")
        for cmd in vmd_commands:
            print(cmd)

    def get_combined_rmsd_args(self):
        return self.combined_rmsd_args

# Example clustering file
# #resid cluster_index
# 1 1
# 2 1
# ...
# 9 0
# 10 0
# ...
    def dump_clustering_dfam(self, pdb_fpath, clustering_fpath, ofp_dfam):
        fp =  open(ofp_dfam, "w")
        for line in open(clustering_fpath):
            if line[0] == "#":
                continue
            p = line.split() # pair (resid, cluster_index or cid)
            fp.write(p[1]+"\n")
        fp.close()
        print( ("(dfam) Dumped " + ofp_dfam) )
        self.dfam_files.append(ofp_dfam)

    def get_dfam_files(self):
        return self.dfam_files

# Example clustering file
# #resid cluster_index
# 1 1
# 2 1
# ...
# 9 0
# 10 0
# ...
    def dump_clustering_vmd(self, pdb_fpath, chain_resids_set, clustering_fpath, ofp_vmd):
        clusters = []
        pairs = []
        with open(clustering_fpath) as cf:
            for line in cf:
                if line[0] == "#":
                    continue
                p = line.split() # pair (resid, cluster_index or cid)
                pairs.append( (int(p[0]), int(p[1])) )
        cid_values =  [p[1]  for p in pairs]
        cid_set    = set(cid_values)

        # all resids present in clusters
        resids_in_clusters = set( [p[0] for p in pairs] )

        # groups all resids of the same cluster
        cluster_to_resids = {}

        for cid in list(cid_set): # process cluster whose index is cid
            resids = [p[0] for p in pairs if p[1]==cid]
            cluster_to_resids[cid] = sorted(resids) # int type to sort by ascending value

        # print("Num res. in clusters and in chain:", len(resids_in_clusters), len(chain_resids_set))
        # index -1: missing residues
        missing = chain_resids_set - resids_in_clusters
        if len(missing)>0:
            cluster_to_resids[-1] = missing

        # dump selection
        fp = open(ofp_vmd, "w")
        fp.write( "mol new {0}\n".format(os.path.abspath(pdb_fpath)) )
        fp.write( "mol showrep top 0 0\n\n")

        # for cl in list(cid_set):
        for k in list(cluster_to_resids.keys()):
            # k==-1: residues from the structure which are absent from the clusters/domains
            if k==-1:
                # fp.write("mol representation CPK 1.000000 0.300000 12.000000 12.000000\n")
                fp.write("mol representation CPK 1.000000 0.300000 12.000000 12.000000\n")
                fp.write("mol color Element\n")
                resids_str = [str(r) for r in cluster_to_resids[k]]
                fp.write( ("mol selection {chain %s and backbone and (resid %s)}\n" % (self.chainid, format(" ".join(sorted(list( resids_str )))))) )
            # other clusters,each corresponding to a cluster/domain
            else:
                fp.write("mol representation NewCartoon 0.300000 10.000000 4.100000 0\n")
                fp.write("mol color ColorID {0}\n".format(1+k)) #+1 to avoid negative ids since -1 is the key for missing residues
                resids_str = [str(r) for r in cluster_to_resids[k]]
                fp.write( ("mol selection {chain %s and (resid %s)}\n" % (self.chainid, format(" ".join(sorted(list( resids_str )))))) )

            fp.write("mol material Opaque\n")
            fp.write("mol addrep top\n\n")
        fp.write( "display resetview\n")
        fp.write("render TachyonInternal  tmp.tga\n")
        fp.close()
        # print( ("Dumped " + ofp_vmd) )
