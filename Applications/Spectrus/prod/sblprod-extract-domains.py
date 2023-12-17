import os
import sys
import subprocess

results_fn = sys.argv[1]
pdb_fn = sys.argv[2]
ch = sys.argv[3]

def extract_domains_spectrus(results_fn, pdb_fn, ch):
    cluster_ids_list = []

    with open(results_fn) as f:
        for line in f:
            if not line.startswith("#"):
                cid = line.split()[1]
                cluster_ids_list.append(cid)
    cluster_ids_set = set(cluster_ids_list)
    
    resids_list = []
    with open(pdb_fn) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == ch:
                resid = line[22:26].strip()
                if resid not in resids_list:
                    resids_list.append(resid)
    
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
    
    return sorted(all_ranges, key= lambda x:int((x[1][0][0])))


def compare_domains(results_fn, pdb_fn, ch):
    domains_spectrus = []
    for cid, r in extract_domains_spectrus(results_fn, pdb_fn, ch):
        domains_spectrus.append(r)
    pdbid = os.path.basename(pdb_fn)[:4]
    ecod_fn = "${SBL_DIR}/Applications/Spectrus/prod/ecod.latest.domains.txt"
    p = subprocess.run(f"bash get_domains_ecod.sh {pdbid} {ch} {ecod_fn}", shell=True, stdout=subprocess.PIPE)
    domains_ecod = p.stdout.decode('utf-8').split()

    print(domains_spectrus)
    print(domains_ecod)


if __name__ == "__main__":
    results_fn = sys.argv[1]
    pdb_fn = sys.argv[2]
    ch = sys.argv[3]

    compare_domains(results_fn, pdb_fn, ch)
