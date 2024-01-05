
# Version with multiple chains

* Polypeptide_chain_contacts_map: int -> (char,int)
*  T_Polypeptide_chain_contacts_finder / collect non covalent contacts: process multiple chains

* Elastic_network_model:  on residue signature (chain, resid, insertion code) and not resseqnum

  (i) convert_contact_maps_to_sorted_triplets() : resseqnum_i -> ressig_i for residue signature + 
  (ii) collect Calphas per chain ???

* Spectrus, mode DM/ENM (MSA: not affected)
  
  valid indices ... aggregate contig indices/signatures for several chains ?


# Todolist

* package_main classes for the packages used/modified
* arguments of spectrus.exe
* notebook
* website

queyras23-fcazals> sbl-spectrus.exe --msa-fpath 1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn.txt


* Spectrus_Experiment_T :

Parameters:



# Typical use cases
# i ##############################################################################

NB: -f for .exe BUT --pdb-fpath for .py
(DM)

sbl-spectrus.exe    -f DB-molecular-motions/7kgq.pdb --load-chains A
sbl-spectrus-run.py --pdb-fpath DB-molecular-motions/7kgq.pdb --load-chains A

sbl-spectrus.exe    --f AF2/AF-Q9UJ70-F1-model_v4.pdb --load-chains A
sbl-spectrus-run.py --pdb-fpath AF2/AF-Q9UJ70-F1-model_v4.pdb --load-chains A




# Debug
# i ##############################################################################


* @Edo: what is the command line which fails ?

* @Fred: sbl-spectrus.exe --result-dir compare_DM_ENM_DMDSSP/fusion/results_fusion_ENM --msa-file ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/aligned.afa --pdb-path-file ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/sorted_pdb.txt --pdb-path-file-prefix ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/ --ncov-dist-threshold 10 --mode MSA


 run --result-dir compare_DM_ENM_DMDSSP/fusion/results_fusion_ENM --msa-file ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/aligned.afa --pdb-path-file ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/sorted_pdb.txt --pdb-path-file-prefix ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/ --mode MSA --verbose --sim-max-dist 20


# Tests
# i ##############################################################################

* (stiff) @Edo: can you make sense out of the results?
* (MSA) check/fix ./sblprod-spectrus-MSA.py --dataset fusion

# python
# i ##############################################################################





# C++
# i ##############################################################################

## Frederic
* init plus plus
* check num clusters
* doc
*   // todo xfc: k-means: for each sample add ratio to 2 nearest clusters

## contacts_finder:
* extract Point_with_xyz_atom : used on ENM
* att to contact_map: use pointer + destructor
* define types for contact_map and covalent_contact_map

using P.get_number_of_residues() => replace
 std::list<Point_xyz_with_atom> C_alphas;

std::vector<Point_xyz_with_atom> C_alphas;

# Edoardo

- cutoff for contact map
- max number of domains
- min number of domains
- number of iterations of k-medoids

1. Build contact map
todo: easy with
Nearest_neighbors_graph_builder or directly using the neighbors in the delaunay triangulation or CGAL

2. Compute distance fluctuation matrix from normal modes of ENM
todo: normal modes???
question: which ones? NOLB from Sergei?
ask Sergei whether he would be interested in contributing a package?

3. Compute the median and mean of distance fluctuations in contact map (new version: take the mean)

4. Compute symmetric Laplacian
- Compute similarity matrix Sij = e^((-Fij^2)/2mean^2)
- Compute degree matrix Dii = SUMj(Sij)
- Check diagonal consistency (no eigenvalue <= 0)
- Compute symmetric laplacian Lij = -Si{c(j)} / (DiiDjj)^0.5 i>j,  Lii = 1
  * This is done with a sparse matrix for convenience!

5. Spectral analysis of the Laplacian
- Krylov-Shur method (?) for computing the requested eigvect-eigvals (input: number of requested eigvects = max. dom + 2)
todo/question: why this specific method?

- Check number of null eigenvalues: if nullev > 0, graph is disconnected and spectral clustering is not well-defined

6. Cycle: for each number of domains q
- normalize eigenvectors on the unitary q-dimensional sphere
- for zero-norm vectors throw a warning and skip

- k-medoids on those points
todo: implement package next to Kmeans?

- output results

7. Collect results from cycle
