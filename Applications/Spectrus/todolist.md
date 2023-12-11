1/ cluster_engine_k_means_center_of_mass.hpp  Cluster_engine_k_means_seed_selectors.hpp
Cluster_engine_k_means_generic.hpp         Cluster_engine_spectral_clustering.hpp






queyras23-fcazals> sbl-spectrus.exe --msa-fpath 1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn.txt




* Spectrus_Experiment_T :

Parameters:

Debug:
* msa, k=5 6 : provide kmin kmax to spectrus


sbl-spectrus.exe --msa-fpath /user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/aligned-2prots.fst --structures-fpath-fpath /user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/sorted-2prots.txt --result-dir results_aligned-2prots_DM_10_1_5

./sbl-spectrus.py --msa-fpath /user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/aligned-2prots.fst --structures-fpath /user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/sorted-2prots.txt --result-dir results_aligned-2prots_DM_10_1_5



default values:

* general mode: DM
* mode for non covalent stiffness : soft ie k = k_0 * exp ( -(dij- d_0)^2/s/sigma^2 )
* dist for non cov contacts: 8 A

# Typical use cases
# i ##############################################################################

NB: -f for .exe BUT --pdb-fpath for .py
(DM)

sbl-spectrus.exe --mode DM -f ../data/datasets/paper/7kgq.pdb --load-chains A
./sbl-spectrus-run.py  --mode DM --pdb-fpath ../data/datasets/paper/7kgq.pdb --load-chains A

sbl-spectrus.exe --f ../data/datasets/glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb --load-chains A
./sbl-spectrus-run.py --pdb-fpath ../data/datasets/glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb --load-chains A

./sbl-spectrus-run.py --pdb-fpath ../data/datasets/class_II_fusion/1URZ.pdb --load-chain A
./sbl-spectrus-run.py --msa-fpath 1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn.txt



(MSA)

* todo 1: debug with --kmin 5 : why infinite .. or very large values ?
* todo 2: check vmd outputs

sbl-spectrus.exe --msa-fpath ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/aligned-2prots.afa --structures-fpath ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/sorted-2prots.txt --sim-max-dist 20

./sbl-spectrus-run.py --msa-fpath ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/aligned-2prots.afa --structures-fpath ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/sorted-2prots.txt --sim-max-dist 20



sbl-spectrus.exe --result-dir msa
--msa-fpath         ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/aligned.afa
--structures-fpath ${SBL_DIR}/Applications/Spectrus/data/datasets/class_II_fusion/sorted_pdb.txt
--mode MSA --verbose --sim-max-dist 20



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
