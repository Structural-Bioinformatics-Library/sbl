import os
import warnings
from collections import Counter
from functools import partial
from multiprocessing import Pool, cpu_count

import joblib
import numpy as np
import pandas as pd
import scipy.stats
import joblib as jl
from Bio.PDB import DSSP, PDBParser, MMCIFParser, PDBIO
from matplotlib import cm
from matplotlib import pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.manifold import trustworthiness
from sklearn.metrics import RocCurveDisplay, roc_curve
from sklearn.neighbors import NearestNeighbors, BallTree
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier


# ===========================================================================
# Utility functions
# ===========================================================================

def _find_dssp_path():
    """Find DSSP executable path from environment or PATH."""
    if "MKDSSP" in os.environ:
        return os.environ["MKDSSP"]
    import shutil
    for name in ("mkdssp", "dssp"):
        path = shutil.which(name)
        if path:
            return path
    return None


def _get_structure_parser(fn):
    """Return a BioPython parser matching the file extension (PDB or mmCIF)."""
    if str(fn).lower().endswith((".cif", ".mmcif")):
        return MMCIFParser(QUIET=True)
    return PDBParser(QUIET=True)


# ===========================================================================
# Helper classes
# ===========================================================================

class Arity:
    def __init__(self):
        pass

    @staticmethod
    def calculate_neighbors(coords, cutoff=10.0):
        """Compute number of neighboring Cα atoms within cutoff Å for each residue."""
        n = coords.shape[0]
        neighbor_counts = np.zeros(n, dtype=int)

        for i in range(n):
            distances = np.linalg.norm(coords - coords[i], axis=1)
            neighbor_counts[i] = np.sum((distances <= cutoff) & (distances > 0))

        return neighbor_counts

    @staticmethod
    def calculate_statistics(neighbor_counts):
        """Return dict mapping neighbor_count -> (percentage, cumulative percentage)."""
        total = len(neighbor_counts)
        freq = Counter(neighbor_counts)
        sorted_counts = sorted(freq.items())

        percentages = {k: (v / total) for k, v in freq.items()}
        soft_percentages = {}
        for k in freq:
            soft_percentages[k] = freq[k]
            if k - 1 in freq:
                soft_percentages[k] += freq[k - 1]
            if k + 1 in freq:
                soft_percentages[k] += freq[k + 1]
            soft_percentages[k] /= total

        cumulative = {}
        running = 0.0
        for k, _ in sorted_counts:
            running += percentages[k]
            cumulative[k] = running

        return soft_percentages, cumulative

    @staticmethod
    def calculate_arity(coords, radius=10, percents=[25, 75]):
        r2 = radius*radius

        counts = []
        for i, (x, y, z) in enumerate(coords):
            diffs = coords - (x, y, z)
            d2 = np.sum(diffs*diffs, axis=1)
            c = np.count_nonzero((d2 <= r2) & (d2 > 0))
            counts.append(c)

        arity = np.percentile(counts, percents)
        return arity


class PDBUtil:
    def __init__(self):
        pass

    @staticmethod
    def extended_coil_detection(secondary_structure, extension_thr=10):
        l = 0
        is_extended_coil = []
        for i, d in enumerate(secondary_structure):
            if d == "C" or d == "-":
                l += 1
            else:
                if l >= extension_thr:
                    is_extended_coil += l*[True] + [False]
                else:
                    is_extended_coil += (l+1)*[False]
                l = 0
        if l >= extension_thr:
            is_extended_coil += l*[True]
        else:
            is_extended_coil += l*[False]

        return is_extended_coil

    @staticmethod
    def get_ca_atoms(model):
        """Extract all Cα atoms and their residue identifiers."""
        ca_atoms = []
        residue_ids = []
        for chain in model:
            for residue in chain:
                if "CA" in residue:
                    ca_atoms.append(residue["CA"])
                    chain_id = chain.id
                    res_id = residue.get_id()[1]
                    res_name = residue.get_resname()
                    residue_ids.append((chain_id, res_name, res_id))
        return ca_atoms, residue_ids


# ===========================================================================
# Main class
# ===========================================================================

class AbstraqtDist:
    def __init__(
        self,
        local_cutoffs=(6, 10, 14)
    ):
        self.local_cutoffs = local_cutoffs
        self.params_fn = "params.txt"

    def calculate_local_arity_histo(self, arity, cutoff):
        pass

    def fit(self, dataset_fn, pdb_dir):
        pass

    def predict(self, pdb_fn):
        pass


class Abstraqt:
    def __init__(self,
                 cutoffs=(10.0,),  # Distance cutoffs for local arity histograms
                 k=100,  # kNN parameter
                 percents=(25, 75)  # percents to build percentiles (global arity)
                 ):
        self.radii = cutoffs
        self.percents = percents
        self.trees = []
        self.labels = []
        self.k = k
        self.perc_list = np.arange(1, 101, 1)
        self.global_hist = None
        self.log_global = None
        self.dssp_path = _find_dssp_path()

    # ---------------------------
    # --- PDB processing --------
    # ---------------------------
    def _load_structure(self,
                        pdb_file,
                        chains=None,
                        return_model0=False
                        ):
        """Parse PDB/mmCIF file with BioPython and returns coords and residues"""
        parser = _get_structure_parser(pdb_file)
        structure = parser.get_structure("prot", pdb_file)

        coords = []
        residues = []

        for chain in structure[0]:
            if not (chains is None) and chain.id not in chains:
                continue
            for res in chain:
                if "CA" in res:
                    coords.append(res["CA"].get_coord())
                    residues.append((chain.id, res.id[1]))

        if return_model0:
            return np.array(coords), residues, structure[0]
        return np.array(coords), residues

    def _compute_neighbors(self,
                           coords,
                           radius
                           ):
        """Computes neighbors within a certain radius"""
        tree = cKDTree(coords)
        neighbors = tree.query_ball_tree(tree, radius)
        return neighbors

    # ---------------------------
    # --- Histogram features ----
    # ---------------------------
    def nres_in_spherical_volume(self, r):
        """Estimates how many residues can fit a ball of radius r"""
        return int(0.01 * 4 / 3 * np.pi * r ** 3) + 9

    def _compute_base_arity(self, coords):
        base_arity = []
        for r in self.radii:
            neigh = self._compute_neighbors(coords, r)
            base_arity.append(np.array([len(n) for n in neigh]))
        base_arity = np.stack(base_arity, axis=1)  # shape (n, len(radii))
        return base_arity

    def _compute_base_histograms(self, coords, pdb_name=None):
        """
        For each residue:
        histogram of neighbor arities within radius r
        """
        N = len(coords)
        all_hist_features = []

        # first compute base arity
        base_arity = self._compute_base_arity(coords)
        arity2d = [np.percentile(base_arity[:, ridx], self.percents, method='nearest') for ridx, r in enumerate(self.radii)]

        for ridx, r in enumerate(self.radii):
            expected_max_nres = self.nres_in_spherical_volume(r)
            expected_max_nres += int(expected_max_nres*0.1) + 1
            hist = np.bincount(base_arity[:, ridx],
                minlength=expected_max_nres
            )

            # ---- CDF transform ----
            cdf = np.cumsum(hist)
            cdf = cdf / (cdf[-1] + 1e-8)

            all_hist_features.append(cdf)

        return all_hist_features, arity2d

    # This is just the inverse of the cumulative sums
    def _compute_base_quantiles(self, coords, pdb_name=None):
        cdfs, a2d = self._compute_base_histograms(coords, pdb_name=pdb_name)

        percentiles = np.linspace(0, 1, 100)

        quantiles = []
        for ridx, r in enumerate(self.radii):
            bin_edges = np.linspace(0, 1, len(cdfs[ridx]+1))
            bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
            values = np.interp(percentiles, cdfs[ridx], bin_edges)
            quantiles.append(values)

        return quantiles, a2d

    def _quantile_from_bincount(self, hist, q_list):
        cdf = np.cumsum(hist)
        cdf = cdf / (cdf[-1] + 1e-8)
        return cdf, np.searchsorted(cdf, q_list, + cdf[-1], side="left")

    def _compute_histograms(self, coords, pdb_name=None):
        """
        For each residue:
        histogram of neighbor arities within radius r
        """
        N = len(coords)
        all_hist_features = []

        # first compute base arity
        base_arity = self._compute_base_arity(coords)

        for ridx, r in enumerate(self.radii):
            feat_vec = []
            all_neighbors = self._compute_neighbors(coords, r)
            for i in range(N):
                neigh = all_neighbors[i]

                # collect neighbor arities (same radius)
                neighbor_arities = base_arity[neigh, ridx]

                expected_max_nres = self.nres_in_spherical_volume(r)
                expected_max_nres += int(expected_max_nres*0.1) + 1
                hist = np.bincount(neighbor_arities,
                    minlength=expected_max_nres
                )

                # ---- CDF transform ----
                cdf = np.cumsum(hist)

                # ---- quantiles
                quantiles = np.percentile(cdf, self.perc_list, method='nearest')

                feat_vec.append(quantiles)

            try:
                np.array(feat_vec)
            except:
                print("ERROR!! SOMETHING IS WRONG IN FEAT VEC")
                print("PDB NAME", pdb_name)
                print([f.shape[0] for f in feat_vec])
                exit(1)

            all_hist_features.append(np.array(feat_vec))

        return all_hist_features

    # ---------------------------
    # --- Global prior ----------
    # ---------------------------
    def load_global_histogram(self, filename):
        hist = np.loadtxt(filename)
        hist = hist / np.sum(hist)
        hist += 1e-8

        self.global_hist = hist
        self.log_global = np.log(hist)

    def _compute_global_score(self, arity):
        n_bins = self.global_hist.shape[0]

        ranks1 = np.argsort(np.argsort(arity[:, 0]))
        ranks2 = np.argsort(np.argsort(arity[:, -1]))

        q1 = np.floor(ranks1 / len(arity) * n_bins).astype(int)
        q2 = np.floor(ranks2 / len(arity) * n_bins).astype(int)

        q1 = np.clip(q1, 0, n_bins - 1)
        q2 = np.clip(q2, 0, n_bins - 1)

        return self.log_global[q1, q2]

    # ---------------------------
    # --- Training --------------
    # ---------------------------
    def _process_structure(self, pdb_name, group):
        """"""
        coords, residues = self._load_structure(f"{pdb_name}")
        res_map = {res[1]: i for i, res in enumerate(residues)}
        sel_coords, sel_residues = [], []
        for _, row in group.iterrows():
            if row["res_id"] in res_map:
                sel_coords.append(coords[res_map[row["res_id"]]])
                sel_residues.append(residues[res_map[row["res_id"]]])

        hist_features = self._compute_histograms(coords, pdb_name=pdb_name)

        X, y = [[] for i in range(len(self.radii))], [[] for i in range(len(self.radii))]
        for _, row in group.iterrows():
            if row["res_id"] not in res_map:
                continue
            idx = res_map[row["res_id"]]

            for ir, radius in enumerate(self.radii):
                X[ir].append(hist_features[ir][idx])
                y[ir].append(row["label"])

        # VERY dangerous condition, replace with flag
        if "CATH" in pdb_name:
            hist_features = self._compute_histograms(sel_coords, pdb_name=pdb_name)

            ig = 0
            for _, row in group.iterrows():
                if row["res_id"] not in res_map:
                    continue
                idx = res_map[row["res_id"]]

                for ir, radius in enumerate(self.radii):
                    X[ir].append(hist_features[ir][ig])
                    y[ir].append(row["label"])
                ig += 1

        for ir, radius in enumerate(self.radii):
            X[ir] = np.array(X[ir])
            y[ir] = np.array(y[ir])

        return X, y

    def _process_base_structure(self, pdb_name, chain=None):
        coords, residues = self._load_structure(f"{pdb_name}")

        quantiles, a2d = self._compute_base_quantiles(coords, pdb_name=pdb_name)

        return quantiles, a2d  # List with 1 numpy.array per radius

    def _compute_base_arity_structure(self, pdb_name, chain=None):
        coords, residues, model0 = self._load_structure(f"{pdb_name}", return_model0=True)

        base_arity = self._compute_base_arity(coords)
        arity2d = [np.percentile(base_arity[:, ridx], self.percents, method="nearest") for ridx, r in enumerate(self.radii)]

        # Calculate DSSP
        dssp = DSSP(model0, pdb_name, dssp=self.dssp_path)
        dssp_dict = dict(dssp)
        dssp_ss = [dssp_dict.get((residue.get_full_id()[2], residue.id))[2] for residue in model0.get_residues() if not residue.id[0].strip()]

        return pdb_name, arity2d, residues, dssp_ss

    def knn_overlap(self, X1, X2, k=15):
        nn1 = NearestNeighbors(n_neighbors=k+1).fit(X1)
        nn2 = NearestNeighbors(n_neighbors=k+1).fit(X2)

        idx1 = nn1.kneighbors(return_distance=False)[:, 1:]
        idx2 = nn2.kneighbors(return_distance=False)[:, 1:]

        overlaps = []

        for a, b in zip(idx1, idx2):
            overlaps.append(len(set(a) & set(b))/k)

        return np.mean(overlaps)

    def characterize_arity_map(self, pdblist_fn, ss_report_fn, dis_report_fn, n_jobs=None):
        print("CHARACTERIZE PROTEOME")
        df0 = pd.read_csv(pdblist_fn, sep=r"\t", header=None)
        df0.columns = ["pdb", "chain"]

        df = pd.read_csv(ss_report_fn, sep=r"\t", header=None)
        df.columns = ["pdb", "chain", "begin_rid", "end_rid", "ss_type", "fault_type", "_"]
        ss_report = {}
        for i, row in df.iterrows():
            len_seg = int(row["end_rid"]) - int(row["begin_rid"]) + 1
            name = row["pdb"].split("/")[-1]
            if name not in ss_report:
                ss_report[name] = []
            ss_report[name].append((len_seg, row["ss_type"]))

        print("SS_REPORT")
        print(ss_report)

        df = pd.read_csv(dis_report_fn, sep=r"\t", header=None)
        df.columns = ["pdb", "chain", "rid", "_"]
        incoherent_dis_report = {}
        for i, row in df.iterrows():
            name = row["pdb"].split("/")[-1]
            if name not in incoherent_dis_report:
                incoherent_dis_report[name] = []
            incoherent_dis_report[name].append((row["rid"]))

        print("INC_DIS_REPORT")
        print(incoherent_dis_report)

        if n_jobs is None:
            n_jobs = cpu_count() - 4

        worker = partial(self._compute_base_arity_structure)

        with Pool(n_jobs) as pool:
            results = pool.starmap(
                worker,
                [(row[1]["pdb"], row[1]["chain"]) for row in df0.iterrows()]
            )

        print("AGGREGATE")
        for ir, radius in enumerate(self.radii):
            if radius != 10:
                continue

            A = np.vstack([r[1][ir] for r in results if len(r[2]) > 0])
            nres = np.array([len(r[2]) for r in results if len(r[2]) > 0])
            name_list = [r[0].split("/")[-1] for r in results if len(r[2]) > 0]
            print("NAME_LIST")
            print(name_list)
            alpha_nres = np.array([r[3].count("H") + r[3].count("G") + r[3].count("I") for r in results if len(r[2]) > 0])
            beta_nres = np.array([r[3].count("E") for r in results if len(r[2]) > 0])

            N = nres.shape[0]
            ss_reports_alpha = np.zeros(N)
            ss_reports_beta = np.zeros(N)
            incoherent_dis = np.zeros(N)
            for i, name in enumerate(name_list):
                if name in ss_report:
                    for len_seg, ss_type in ss_report[name]:
                        if ss_type == "helices":
                            ss_reports_alpha[i] += len_seg
                        elif ss_type == "strands":
                            ss_reports_beta[i] += len_seg
                if name in incoherent_dis_report:
                    incoherent_dis[i] = len(incoherent_dis_report[name])

            # Find unique rows and their counts
            unique_rows, inverse, counts = np.unique(
                A,
                axis=0,
                return_inverse=True,
                return_counts=True
            )

            print("UNIQUE:")
            print(unique_rows)
            print("INVERSE")
            print(inverse)
            print("COUNTS")
            print(counts)
            print("COUNTS[INVERSE]")
            print(counts[inverse])

            # Percentage for each row
            percentages = counts[inverse]

            # Append as third column
            A = np.column_stack((A, percentages))

            perc_rep_alpha_ss = ss_reports_alpha / (alpha_nres + 1e-8) * (1*(A[:, 2]*len(A) > 10))
            perc_rep_beta_ss = ss_reports_beta / (beta_nres + 1e-8) * (1*(A[:, 2]*len(A) > 10))
            disordered = nres - alpha_nres - beta_nres
            perc_incoherent_dis = incoherent_dis / (disordered + 1e-8) * 1*(A[:, 2]*len(A) > 10)

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', weights=np.ones(A.shape[0])/A[:, 2], range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Density')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("CHECK WEIGHTS")
            plt.savefig(f"CHECKWEIGHTS.png")

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', range=[[4.5, 30.5], [4.5, 30.5]], density=True)
            plt.colorbar(label='Density')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Arity map (check)")
            plt.savefig(f"arity_{radius}.png")

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', weights=perc_rep_alpha_ss/A[:, 2], range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Average percentage')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Unphysical alpha secondary structures")
            plt.savefig(f"wrong_alpha_ss_{radius}.png")

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', weights=perc_rep_beta_ss/A[:, 2], range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Average percentage')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Unphysical beta secondary structures")
            plt.savefig(f"wrong_beta_ss_{radius}.png")

            print("CHECK")
            for i in range(A.shape[0]):
                if disordered[i]/nres[i] > 1:
                    print(A[i], disordered[i], nres[i], disordered[i]/(nres[i]*A[i, 2]))

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', weights=(disordered/(nres*A[:, 2])), range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Average percentage')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Disordered residues (10+ aa segments)")
            plt.savefig(f"disorder_{radius}.png")

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='Blues', weights=perc_incoherent_dis/A[:, 2], range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Average percentage')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Incoherent disordered residues")
            plt.savefig(f"inc_disorder_{radius}.png")

    def distance_map(self, pdblist_fn, n_jobs=None, label=""):
        print("CALCULATE ARITY DISTANCE MAP")
        df = pd.read_csv(pdblist_fn, sep=r"\t", header=None)
        df.columns = ["pdb", "chain"]

        if n_jobs is None:
            n_jobs = cpu_count() - 4

        worker = partial(self._process_base_structure)

        with Pool(n_jobs) as pool:
            results = pool.starmap(
                worker,
                [(row[1]["pdb"], row[1]["chain"]) for row in df.iterrows()]
            )

        print("AGGREGATE")
        correlations = [[] for i in range(len(self.radii))]
        pca = PCA(n_components=2)
        pca10 = PCA(n_components=10)
        X_pca_list = []
        for ir, radius in enumerate(self.radii):
            Q = np.vstack([r[0][ir] for r in results if len(r[0][ir]) > 0])
            A = np.vstack([r[1][ir] for r in results if len(r[1][ir]) > 0])
            N, q = Q.shape
            q_bar = np.matmul(np.ones(N), Q)
            Q_tilde = Q - q_bar
            X_pca = pca.fit_transform(Q_tilde)
            _ = pca10.fit_transform(Q_tilde)
            print("EXPLAINED VARIANCE", radius, pca.explained_variance_, pca10.explained_variance_)
            X_pca_list.append(X_pca)

            plt.clf()
            plt.hist2d(X_pca[:, 0], X_pca[:, 1], bins=50, cmap='viridis')
            plt.colorbar(label='Counts')
            plt.xlabel("PC1")
            plt.ylabel("PC2")
            plt.title("2D Histogram of PCA projection")
            plt.savefig(f"2dhist_{radius}.png")

            if radius != 10:
                continue

            plt.clf()
            mask_IDP = (A[:, 0] <= 6) & (A[:, 1] <= 10)
            X_pca_sel_IDP = X_pca[mask_IDP]
            plt.hist2d(X_pca_sel_IDP[:, 0], X_pca_sel_IDP[:, 1], bins=26, cmap='viridis')
            plt.colorbar(label='Counts')
            plt.xlabel("PC1")
            plt.ylabel("PC2")
            plt.title("2D Histogram of PCA projection")
            plt.savefig(f"2dhist_0.0.6.10_{radius}_{label}.png")

            plt.clf()
            mask_folded = (A[:, 0] >= 11) & (A[:, 0] <= 16) & (A[:, 1] >= 18) & (A[:, 1] <= 25)
            X_pca_sel_folded = X_pca[mask_folded]
            plt.hist2d(X_pca_sel_folded[:, 0], X_pca_sel_folded[:, 1], bins=26, cmap='viridis')
            plt.colorbar(label='Counts')
            plt.xlabel("PC1")
            plt.ylabel("PC2")
            plt.title("2D Histogram of PCA projection")
            plt.savefig(f"2dhist_11.18.16.25_{radius}_{label}.png")

            plt.clf()
            mask_hallucinations = (A[:, 0] >= 5) & (A[:, 0] <= 7) & (A[:, 1] > 10) & (A[:, 1] <= 14)
            X_pca_sel_hallucinations = X_pca[mask_hallucinations]
            plt.hist2d(X_pca_sel_hallucinations[:, 0], X_pca_sel_hallucinations[:, 1], bins=26, cmap='viridis')
            plt.colorbar(label='Counts')
            plt.xlabel("PC1")
            plt.ylabel("PC2")
            plt.title("2D Histogram of PCA projection")
            plt.savefig(f"2dhist_5.10.7.14_{radius}_{label}.png")

            plt.clf()
            X_pca_sel_rest = X_pca[(~(mask_IDP | mask_folded | mask_hallucinations))]
            plt.scatter(X_pca_sel_rest[:, 0], X_pca_sel_rest[:, 1], c="0.5", s=2)
            plt.scatter(X_pca_sel_IDP[:, 0], X_pca_sel_IDP[:, 1], c="y", s=2)
            plt.scatter(X_pca_sel_folded[:, 0], X_pca_sel_folded[:, 1], c="b", s=2)
            plt.scatter(X_pca_sel_hallucinations[:, 0], X_pca_sel_hallucinations[:, 1], c="r", s=2)
            plt.xlabel("PC1")
            plt.ylabel("PC2")
            plt.title("2D Histogram of PCA projection")
            plt.savefig(f"scatter_regions_{radius}_{label}.png")

            plt.clf()
            plt.hist2d(A[:, 0], A[:, 1], bins=26, cmap='viridis', range=[[4.5, 30.5], [4.5, 30.5]])
            plt.colorbar(label='Counts')
            plt.xlabel("q1")
            plt.ylabel("q3")
            plt.title("Arity map (check)")
            plt.savefig(f"arity_{radius}.png")

            # TESTS ARITY-PCA
            # MANTEL TEST (SPEARMAN CORRELATION BTW DISTANCES)
            d_A = pdist(A)
            d_pca = pdist(X_pca)

            rho, p = spearmanr(d_A, d_pca)

            plt.clf()
            plt.scatter(d_pca, d_A, s=2, alpha=0.2)
            plt.xlabel("distance in PCA")
            plt.ylabel("distance in Arity map")
            plt.savefig(f"map_distance_{label}.png")

            print(label, "SPEARMAN CORRELATION BTW ARITY AND PCA DISTANCES", rho)

            # NEIGHBORHOODS TEST
            for k in [10, 20, 50, 100]:
                score = self.knn_overlap(A, X_pca, k=k)
                print(label, f"NEIGHBORHOOD OVERLAP k={k}", score)

                # Two-way trustworthiness (neighbors in X2 were already neighbors in X1?)
                tw_A_pca = trustworthiness(A, X_pca, n_neighbors=k)
                tw_pca_A = trustworthiness(X_pca, A, n_neighbors=k)
                print(label, f"TRUSTWORTHINESS ARITY->PCA k={k}", tw_A_pca)
                print(label, f"TRUSTWORTHINESS PCA->ARITY k={k}", tw_pca_A)

        k = len(X_pca_list)
        if k < 2:
            return

        X_all = np.vstack(X_pca_list)
        x_min, y_min = X_all.min(axis=0)
        x_max, y_max = X_all.max(axis=0)

        nx, ny = 50, 50  # resolution

        x_edges = np.linspace(x_min, x_max, nx + 1)
        y_edges = np.linspace(y_min, y_max, ny + 1)

        H_list = []
        for X in X_pca_list:
            H, _, _ = np.histogram2d(
                X[:, 0], X[:, 1],
                bins=[x_edges, y_edges],
                density=True
            )
            H_list.append(H.T)  # transpose for plotting consistency

        H = np.stack(H_list)  # shape (k, ny, nx)

        # VOXELS
        # H shape: (k, ny, nx) → reorder to (nx, ny, k)
        V = np.transpose(H, (2, 1, 0))

        # threshold to avoid full opacity everywhere
        threshold = 0.05 * V.max()

        filled = V > threshold

        colors = np.zeros(filled.shape + (4,))  # RGBA

        # map intensity → alpha
        norm = V / V.max()

        colors[..., 0] = 0.2  # R
        colors[..., 1] = 0.6  # G
        colors[..., 2] = 1.0  # B
        colors[..., 3] = norm  # alpha = density

        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        ax.voxels(filled, facecolors=colors, edgecolor=None)

        plt.savefig(f"{label}_voxels.png")

        # STACKED SPHERES DATA
        plt.clf()
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        k = len(X_pca_list)
        cmap = cm.cool
        for t, X in enumerate(X_pca_list):
            z = np.full(X.shape[0], 6+t)
            color = cmap(t / (k - 1))  # normalize to [0,1]
            ax.scatter(
                X[:, 0],
                X[:, 1],
                z,
                s=5,
                alpha=0.01,
                c=color
            )

        ax.set_xlim((-1.5, 1.))
        ax.set_ylim((-0.5, 0.7))

        ax.set_xlabel("PC1")
        ax.set_ylabel("PC2")
        ax.set_zlabel("radius")

        plt.savefig(f"{label}_spheres.png")

        # STACKED SURFACES
        plt.clf()
        k = H.shape[0]
        nx, ny = H.shape[2], H.shape[1]

        x = np.arange(nx)
        y = np.arange(ny)
        Xg, Yg = np.meshgrid(x, y)

        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        for t in range(k):
            Z = H[t]

            ax.plot_surface(
                Xg,
                Yg,
                Z + t,   # stack along parameter axis
                alpha=0.6,
                linewidth=0
            )

        ax.set_xlabel("X bin")
        ax.set_ylabel("Y bin")
        ax.set_zlabel("parameter + density")

        plt.savefig("stacked_surfaces.png")

        # STACKED HEATMAPS
        plt.clf()
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        Xg, Yg = np.meshgrid(np.arange(nx), np.arange(ny))

        for t in range(k):
            Z = np.full_like(H[t], t)

            colors = cm.viridis(H[t] / H.max())

            ax.plot_surface(
                Xg, Yg, Z,
                facecolors=colors,
                shade=False,
                alpha=0.9
            )

        plt.savefig("stacked_heatmaps")

        # CONTOUR PLOT
        plt.clf()
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        for t in range(k):
            ax.contour(
                Xg, Yg, H[t],
                zdir='z',
                offset=t,
                levels=10,
                cmap='viridis'
            )

        ax.set_zlim(0, k)

        plt.savefig("contours_3d.png")

        return  # correlations

    def fit(self, label_file, n_jobs=None):
        if n_jobs is None:
            n_jobs = cpu_count() - 4

        print(f"Training on file {label_file}\nUsing {n_jobs} cores")
        df = pd.read_csv(label_file, sep=r"\t", header=None)
        df.columns = ["pdb", "chain", "res_id", "label"]

        X, y = [[] for i in range(len(self.radii))], [[] for i in range(len(self.radii))]

        grouped = list(df.groupby("pdb"))

        # PARALLEL
        worker = partial(self._process_structure)

        print("[Parallel] Process structures...")
        with Pool(n_jobs) as pool:
            results = pool.starmap(
                worker,
                [(pdb_name, group) for pdb_name, group in grouped]
            )

        print("Aggregate results")
        for ir, radius in enumerate(self.radii):
            X[ir] = np.vstack([r[0][ir] for r in results if len(r[0][ir]) > 0])
            y[ir] = np.hstack([r[1][ir] for r in results if len(r[1][ir]) > 0])

            self.trees.append(BallTree(X[ir]))
            self.labels.append(y[ir])

    # ---------------------------
    # --- Prediction ------------
    # ---------------------------
    def predict(self, pdb_file, set_radius=None):
        coords, residues = self._load_structure(pdb_file)
        # residues: (chain, rid_INT)

        hist_features = self._compute_histograms(coords)

        final_score = [[] for i in range(0, hist_features[0].shape[0])]
        for ir, radius in enumerate(self.radii):
            if set_radius is not None and radius != set_radius:
                continue
            X = hist_features[ir]

            for i in range(0, X.shape[0]):
                query = X[i].reshape(1, -1)
                _, indices = self.trees[ir].query(query, k=self.k)
                prob = self.labels[ir][indices].sum()/self.k

                final_score[i].append(prob)

        results = {
            residues[i]: final_score[i]
            for i in range(len(residues))
        }

        return pdb_file, results

    def validate(self, validation_fn, n_jobs=None):
        df = pd.read_csv(validation_fn, sep=r"\t", header=None)
        df.columns = ["pdb", "chain", "rid", "label"]
        validation = {}
        pdb_files = []
        for i, row in df.iterrows():
            validation[(row["pdb"], row["chain"], int(row["rid"]))] = row["label"]
            if row["pdb"] not in pdb_files:
                pdb_files.append(row["pdb"])

        print(pdb_files)

        # PARALLEL
        worker = partial(self.predict)

        if n_jobs is None:
            n_jobs = cpu_count() - 4

        print("PARALLEL")
        with Pool(n_jobs) as pool:
            results = pool.starmap(
                worker,
                [(pdb_file,) for pdb_file in pdb_files]
            )

        print("AGGREGATE")
        results_dict = {}
        for pdb_file, r in results:
            results_dict[pdb_file] = r

        for x in results_dict:
            print(x)
            print(results_dict[x])

        y, y_label = [], []
        for pdb_file, chain, rid in validation:
            if (chain, rid) in results_dict[pdb_file]:   # REMOVE THIS CONDITION! IT SHOULD WORK WITHOUT!!!
                y_label.append(validation[(pdb_file, chain, rid)])
                y.append(results_dict[pdb_file][(chain, rid)])

        fpr, tpr, _ = roc_curve(y_label, y)
        roc_display = RocCurveDisplay(fpr=fpr, tpr=tpr).plot()
        plt.savefig("validation_roc.png")

    def assign_b_factors(self, input_pdb, output_pdb, values, set_occupancy=False):
        parser = _get_structure_parser(input_pdb)
        structure = parser.get_structure("protein", input_pdb)

        # Flatten residues (excluding heteroatoms and water)
        residues = [res for res in structure[0].get_residues() if res.id[0] == ' ']

        if len(values) != len(residues):
            raise ValueError(f"Number of provided values ({len(values)}) "
                             f"does not match number of residues ({len(residues)}).")

        if set_occupancy:
            # Assign occupancy
            for res, b in zip(residues, values):
                for atom in res:
                    atom.set_occupancy(float(b))
            for atom in residues[0]:
                atom.set_occupancy(0.0)
            for atom in residues[-1]:
                atom.set_occupancy(1.0)
        else:
            # Assign B-factors
            for res, b in zip(residues, values):
                for atom in res:
                    atom.set_bfactor(float(b)*100)
            for atom in residues[0]:
                atom.set_bfactor(0.0)
            for atom in residues[-1]:
                atom.set_bfactor(100.0)

        # Write updated structure
        io = PDBIO()
        io.set_structure(structure[0])
        io.save(output_pdb)

    def plot_correlation(self, plddt_pdb_fn, abstraqt_pdb_fn, corr_out_fn, one_file=False):
        plddt = {}
        abstraqt = {}

        if one_file:
            with open(abstraqt_pdb_fn) as f:
                for line in f:
                    if line.startswith("ATOM") and line[12:16].strip() == "CA":
                        resid = line[22:27]
                        plddt[resid] = float(line[60:66])
                        abstraqt[resid] = float(line[54:60])*100
        else:
            # input may be PDB or mmCIF: read pLDDT (B factor column) via BioPython
            structure = _get_structure_parser(plddt_pdb_fn).get_structure("protein", plddt_pdb_fn)
            for res in structure[0].get_residues():
                if res.id[0] == ' ' and "CA" in res:
                    resid = f"{res.id[1]:4d}{res.id[2]}"
                    plddt[resid] = res["CA"].get_bfactor()

            abstraqt = {}
            with open(abstraqt_pdb_fn) as f:
                for line in f:
                    if line.startswith("ATOM") and line[12:16].strip() == "CA":
                        resid = line[22:27]
                        abstraqt[resid] = float(line[60:66])

        x, y = [], []
        for i in plddt:
            x.append(plddt[i])
            y.append(abstraqt[i])

        plt.clf()
        sc = plt.scatter(x, y, c=np.arange(len(x)), cmap='viridis', s=2)
        plt.xlim(0, 100)
        cbar = plt.colorbar(sc)
        cbar.set_label('Residue order')

        plt.xlabel('pLDDT')
        plt.ylabel('abstraqt')
        plt.savefig(corr_out_fn)
        plt.close()

    def predict_pdb(self, input_pdb, output_pdb, corr_out_fn="plddt-abstraqt-corr.pdf", set_occupancy=False, radius=None):
        _, results = self.predict(input_pdb, set_radius=radius)

        y_preds = []
        if radius is None:
            for ridx, r in enumerate(self.radii):
                y_pred = [x[1][ridx] for x in sorted([(k, results[k]) for k in results], key=lambda x: x[0][1])]
                y_preds.append(y_pred)

                self.assign_b_factors(input_pdb, output_pdb, y_pred, set_occupancy=set_occupancy)
                if corr_out_fn is not None:
                    self.plot_correlation(input_pdb, output_pdb, corr_out_fn, one_file=set_occupancy)
        else:
            y_pred = [x[1][0] for x in sorted([(k, results[k]) for k in results], key=lambda x: x[0][1])]
            self.assign_b_factors(input_pdb, output_pdb, y_pred, set_occupancy=set_occupancy)
            if corr_out_fn is not None:
                self.plot_correlation(input_pdb, output_pdb, corr_out_fn, one_file=set_occupancy)

    # ---------------------------
    # --- Save/Load -------------
    # ---------------------------
    def save(self, path):
        dirname = os.path.dirname(path)
        if dirname:
            os.makedirs(dirname, exist_ok=True)
        jl.dump((self.trees, self.labels, self.radii, self.percents), path)


    @classmethod
    def unpack(cls, path):
        trees, labels, radii, percents = jl.load(path)
        scorer = cls()
        scorer.trees = trees
        scorer.labels = labels
        scorer.radii = radii
        scorer.percents = percents
        return scorer


    @classmethod
    def load(cls, path):
        """
        Supports compressed files (*.tar.gz): the archive is
        decompressed into a temporary file before deserialisation.
        """
        if str(path).endswith('.tar.gz'):
            import tarfile, tempfile, shutil as _sh
            with tarfile.open(str(path), 'r:gz') as tar:
                member = None
                for m in tar.getmembers():
                    if m.isfile() and os.path.basename(m.name) == 'abstraqt.pkl':
                        member = m
                        break
                if member is None:
                    raise FileNotFoundError(
                        f"'abstraqt.pkl' not found in archive {path}"
                    )
                with tempfile.NamedTemporaryFile(suffix='.pkl', delete=False) as tmp:
                    with tar.extractfile(member) as f_in:
                        _sh.copyfileobj(f_in, tmp)
                    tmp_path = tmp.name
        else:
            tmp_path = None
        try:
            trees, labels, radii, percents = jl.load(tmp_path if tmp_path else path)
            scorer = cls()
            scorer.trees = trees
            scorer.labels = labels
            scorer.radii = radii
            scorer.percents = percents
            return scorer
        finally:
            if tmp_path:
                os.unlink(tmp_path)


class TestDistanceMapPercents:
    def __init__(self, percents=[25, 75]):
        self.dm = Abstraqt(
           radii=[6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0],
           percents=percents
        )

    def run(self):
        # 1. Distance map
        self.dm.distance_map(
            pdblist_fn="distance_dataset.tsv",
            label=f"{self.dm.percents[0]}-{self.dm.percents[1]}"
        )


class CharacterizeProteome:
    def __init__(self):
        self.dm = Abstraqt(
           radii=[10.0]
        )

    def run(self):
        # 1. Characterization
        self.dm.characterize_arity_map(
            pdblist_fn="distance_dataset.tsv",
            ss_report_fn="report_on_all_human.tsv",
            dis_report_fn="training_list_unconfirmed_disorder_aiupred.tsv"
        )

class TestAbstraqt:
    def __init__(self):
        self.scorer = Abstraqt(
           radii=[6.0, 10.0, 14.0]
        )

    def run(self):
        # 1. Load global prior (VERY IMPORTANT)
        #self.scorer.load_global_histogram("global_hist.txt")

        # 2. Train
        self.scorer.fit(
            label_file="equilibrated_dataset.tsv"
        )

        self.scorer.save("test_params_tree")

        # 3. Predict on a new structure
        _, scores = self.scorer.predict("complicated.pdb")
        for k in scores:
            print(k, scores[k])


class Validation:
    def __init__(self):
        self.scorer = Abstraqt(
           radii=[10.0]
        )

    def run(self):
        self.scorer.fit(
            label_file="equilibrated_validation_dataset.tsv"
        )

        self.scorer.validate("equilibrated_validation_dataset.tsv")


class TestVspLDDT:
    def __init__(self):
        self.scorer = Abstraqt.load("test_params_tree")

    def run(self, list_fn, out_dir, only_recap=False):
        with open(list_fn) as f:
            for line in f:
                fn = line.strip()
                basename = fn.split("/")[-1]
                out_fn = out_dir + "/abstraqt_" + basename

                if not only_recap:
                    self.scorer.predict_pdb(fn, out_fn, corr_out_fn=out_dir + "/" + basename[:-4] + '.pdf', set_occupancy=True, radius=10.0)

                with open(out_fn) as g:
                    norm, diff = 0, []
                    for gline in g:
                        if gline.startswith("ATOM") and gline[13:15] == "CA":
                            norm += 1
                            occ = float(gline[54:60])
                            bf = float(gline[60:66])
                            resid = (gline[21], int(gline[22:26]))
                            if bf >= 70 and occ <= 0.3:
                                diff.append(resid)
                disagreement = len(diff) / norm
                if disagreement > 0.1 and len(diff) >= 10:
                    print("DISAGREEMENT", basename, disagreement, diff)


# ===========================================================================
# Entry point
# ===========================================================================

if __name__ == "__main__":
    tds = TestDistanceMapPercents()
    tds.run()
