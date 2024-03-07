import os
import re
import sys
import pdb

# A file dumping one VMD file for each clustering produced by Chainsaw
class Chainsaw_VMD_visu:

    def __init__(self, odir, ifn_pdb, chain, cluster_files):
        self.odir = odir
        self.chainid = chain
        self.resids = []
        self.ifn_pdb = ifn_pdb
        self.cluster_files = cluster_files
        self.collect_resids(self.ifn_pdb)


    def dump_all_vmd(self):
        for f in self.cluster_files:
            self.dump_cluster(self.ifn_pdb, f.rstrip())


    def collect_resids(self, ifn_pdb):
        with open(ifn_pdb) as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA" and line[21] == self.chainid:
                    resid = line[22:26].strip()
                    if resid in self.resids:
                        print("WARNING: double CA", resid, file=sys.stderr)
                        continue
                    self.resids.append(line[22:26].strip())


    def dump_cluster(self, ifn_clustering, on_txt=False):
        ifn_pdb = self.ifn_pdb
        with open(ifn_clustering) as cf:
            for line in cf.readlines()[1:]:
                if line.strip() and line[0] != "#":
                    pdbi, _, nres, ndom, doms_txt, uncertainty = line.split("\t")
                    nres, ndom, uncertainty = int(nres), int(ndom), float(uncertainty)

                    clusters = [-1]*nres # All residues initialized as linker residues (no cluster)
                    doms = doms_txt.split(',')
                    for idom, dom in enumerate(doms):
                        intervals = dom.split("_")
                        for interval in intervals:
                            print("INTERVAL", interval, ifn_clustering)
                            b, e = interval.split("-")
                            b, e = int(b), int(e)  #This does not fail because they are not resids but resnums
                            for i in range(b, e+1):
                                clusters[i] = idom

        # make sure chainsaw and script agree on number of residuess
        if len(self.resids) != nres:
            print("ERROR since len(resids) != nres: ", len(self.resids), nres, file=sys.stderr)

        # groups all resids of the same cluster
        cl_rid = {}
        res_cl = []
        for i in range(len(self.resids)):
            if clusters[i] not in cl_rid:
                cl_rid[clusters[i]] = set()
            cl_rid[clusters[i]].add(self.resids[i])
            res_cl.append((self.resids[i], clusters[i]))
        maxp = max([x[1] for x in res_cl]) + 1

        # dump selection
        adir = os.path.split(ifn_pdb)[0]
        if on_txt:
            ofn = "%s/chainsaw_clusters_%s.txt" % (self.odir, re.sub("\.\w{3}$", "", os.path.basename(ifn_clustering)))
            with open(ofn, "w") as f:
                f.write("#resid cluster_index\n")
                for res, cl in res_cl:
                    if cl > -1:
                        f.write(f"{res} {cl}\n")
                    else:
                        f.write(f"{res} {maxp}\n")
            print(f"DUMPED on {ofn}")
            return

        ofn = "%s/vmd-%s.vmd" % (self.odir, re.sub("\.\w{3}$", "", os.path.basename(ifn_clustering)))
        fp = open(ofn, "w")
        fp.write( "mol new {0}\n".format(os.path.abspath(ifn_pdb)) )
        for cl in cl_rid:
            if cl < 0:
                continue
            # fp.write("mol representation Licorice 0.300000 12.000000 12.000000\n")
            fp.write("mol representation NewCartoon 0.300000 10.000000 4.100000 0\n")

            fp.write("mol color ColorID {0}\n".format(cl))
            # fp.write("mol selection {{resid {0}}}\n".format(" ".join(sorted(list(cl_rid[cl])))))
            fp.write( ("mol selection {chain %s and (resid %s)}\n" % (self.chainid, format(" ".join(sorted(list(cl_rid[cl])))))) )
            fp.write("mol material Opaque\n")
            fp.write("mol addrep top\n\n")
        fp.write( "display resetview\n")
        fp.close()
        print( ("Dumped " + ofn) )
