#! /usr/bin/python3
import os
import sys
import subprocess
from SBL import Spectrus_stats_utils
from SBL import DFamily_metaclusters
from DFamily_metaclusters import DFamily_metaclusters
from SBL.Spectrus_stats_utils import VoI

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


def extract_chain_resids_from_coords(pdb_fn, ch):
    resids_list = []
    with open(pdb_fn) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == ch:
                resid = line[22:26].strip()
                if resid not in resids_list:
                    resids_list.append(resid)
    return resids_list


def extract_domains_spectrus(results_fn, resids_list):
    cluster_ids_list = []

    with open(results_fn) as f:
        for line in f:
            if not line.startswith("#"):
                cid = line.split()[1]
                cluster_ids_list.append(int(cid))
    cluster_ids_set = set(cluster_ids_list)

    if len(resids_list) != len(cluster_ids_list):
        print(len(resids_list), len(cluster_ids_list))
        print(resids_list)
        print(cluster_ids_list)
        sys.exit("Discrepancy between residues in clustering results and residues in pdb chain")

    all_ranges = []
    for cid in sorted(list(cluster_ids_set)):
        ranges = []
        consecutive = False
        for i in range(len(cluster_ids_list)):
            if cluster_ids_list[i] == cid:
                if consecutive:
                    if len(ranges[-1]) == 2:
                        ranges[-1][1] = resids_list[i]
                    else:
                        ranges[-1].append(resids_list[i])
                else:
                    ranges.append([resids_list[i]])
                consecutive = True
            else:
                if ranges and len(ranges[-1]) == 1:
                    ranges[-1].append(ranges[-1][0])
                consecutive = False
        all_ranges.append((cid, ranges))

    # Format cluster files
    for i, resid in enumerate(resids_list):
        cluster_ids_list[i]

    return sorted(all_ranges, key= lambda x:int((x[1][0][0]))), cluster_ids_list

def extract_domains_ecod(pdbid, ch, ecod_fn):
    pdbid = os.path.basename(pdb_fn)[:4]
    ecod_fn = "${SBL_DIR}/Applications/Spectrus/prod/ecod.latest.domains.txt"
    current_dir = os.path.dirname(__file__)
    p = subprocess.run(f"bash {current_dir}/sblprod-get-domains-ecod.sh {pdbid} {ch} {ecod_fn}", shell=True, stdout=subprocess.PIPE)
    domains_ecod_txt_list = p.stdout.decode('utf-8').split()

    domains_list = []
    for dom_txt in domains_ecod_txt_list:
        ranges = [x.split(":")[1].split("-") for x in dom_txt.split(",")]
        domains_list.append(ranges)
    return domains_list


def perform_d_family_matching(clust_fn1, clust_fn2, out_dir):
    subprocess.run(f"sbl-cmp-clust-dfam.exe -f {clust_fn1} -f {clust_fn2} -d {out_dir} --diameter-constraint 1 --log", shell=True)


def compare_domains(results_fn, pdb_fn, ch, out_dir):
    resids_list = extract_chain_resids_from_coords(pdb_fn, ch)
    domains_spectrus_with_names, clusters_ids_spectrus_list = extract_domains_spectrus(results_fn, resids_list)
    #clusters_ids_spectrus_list = [x+1 for x in clusters_ids_spectrus_list]

    # ECOD
    ecod_fn = getenv_or_die("ECOD_DB")
    if not os.path.exists(ecod_fn):
        sys.exit(f"ECOD database file ${ecod_fn} not found.")
    pdbid = os.path.basename(pdb_fn)[:4]
    domains_ecod = extract_domains_ecod(pdbid, ch, ecod_fn)

    # Spectrus
    domains_spectrus = []
    for cid, r in domains_spectrus_with_names:
        domains_spectrus.append(r)

    print("SPECTRUS", domains_spectrus)
    print("ECOD", domains_ecod)

    clusters_ids_ecod_list = [-1]*len(resids_list)
    for idom, dom in enumerate(domains_ecod):
        for r in dom:
            b = resids_list.index(r[0])
            e = resids_list.index(r[1])
            for i in range(b, e+1):
                clusters_ids_ecod_list[i] = idom
    sup = max(clusters_ids_ecod_list)+1
    for i in range(len(clusters_ids_ecod_list)):
        if clusters_ids_ecod_list[i] == -1:
            clusters_ids_ecod_list[i] = sup
    #clusters_ids_ecod_list = [x+1 for x in clusters_ids_ecod_list]


    for i in range(len(resids_list)):
        print(resids_list[i], clusters_ids_spectrus_list[i], clusters_ids_ecod_list[i])

    # VoI
    print(clusters_ids_spectrus_list)
    print(clusters_ids_ecod_list)
    print(Spectrus_stats_utils.VoI(clusters_ids_spectrus_list, clusters_ids_ecod_list))

    spectrus_clust_fn = "spectrus_clust.txt"
    with open(spectrus_clust_fn, "w") as f:
        for i in clusters_ids_spectrus_list:
            f.write(str(i)+"\n")
    ecod_clust_fn = "ecod_clust.txt"
    with open(ecod_clust_fn, "w") as f:
        for i in clusters_ids_ecod_list:
            f.write(str(i)+"\n")

    perform_d_family_matching(spectrus_clust_fn, ecod_clust_fn, out_dir)
    DFM = DFamily_metaclusters(spectrus_clust_fn, ecod_clust_fn)
    metaclust1, metaclust2 = DFM.find_metaclusters()
    print("Metaclusters_VoI", VoI([int(x) for x in metaclust1], [int(x) for x in metaclust2]))


if __name__ == "__main__":
    results_fn = sys.argv[1]
    pdb_fn = sys.argv[2]
    ch = sys.argv[3]
    out_dir = sys.argv[4]

    compare_domains(results_fn, pdb_fn, ch, out_dir)
