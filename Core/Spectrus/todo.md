Parameters:
- number of atoms
- cutoff for contact map
- max number of domains
- min number of domains
- number of iterations of k-medoids 

1. Build contact map

2. Compute distance fluctuation matrix from normal modes of ENM

3. Compute the median and mean of distance fluctuations in contact map (new version: take the mean)

4. Compute symmetric Laplacian
- Compute similarity matrix Sij = e^((-Fij^2)/2mean^2)
- Compute degree matrix Dii = SUMj(Sij)
- Check diagonal consistency (no eigenvalue <= 0)
- Compute symmetric laplacian Lij = -Si{c(j)} / (DiiDjj)^0.5 i>j,  Lii = 1
  * This is done with a sparse matrix for convenience!

5. Spetral analysis of the Laplacian
- Krylov-Shur method (?) for computing the requested eigvect-eigvals (input: number of requested eigvects = max. dom + 2)
- Check number of null eigenvalues: if nullev > 0, graph is disconnected and spectral clustering is not well-defined

6. Cycle: for each number of domains q
- normalize eigenvectors on the unitary q-dimensional sphere
- for zero-norm vectors throw a warning and skip
- k-medoids on those points
- output results

7. Collect results from cycle
