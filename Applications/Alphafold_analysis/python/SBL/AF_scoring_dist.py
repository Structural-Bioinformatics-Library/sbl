import os, sys
import numpy as np
import pickle as pkl
import mpld3
from joblib import dump, load
from xgboost import XGBClassifier
#from neighbor_analysis_per_residue import *
from Bio.PDB import DSSP, PDBParser, PDBIO
from sklearn.svm import SVR, SVC
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.compose import TransformedTargetRegressor
from scipy.special import logit, expit
from collections import Counter
import warnings

from SBL.AF_filtrations import *

from matplotlib import pyplot as plt
import plotly.express as px
import pandas as pd
import shap
import seaborn as sns
import pdb
import random

from scipy.spatial import cKDTree
from xgboost import XGBClassifier
from sklearn.preprocessing import StandardScaler

def logit_safe(y):
    eps = 1e-6
    y = np.clip(y, eps, 1-eps)
    return logit(y)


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

        percentages = {k: (v / total) for k, v in freq.items()}   # = {k: (v, v / total) * 100 for k, v in freq.items()}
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
        for i, (x,y,z) in enumerate(coords):
            diffs = coords - (x,y,z)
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
        #print("SS", secondary_structure)
        for i, d in enumerate(secondary_structure):
            #print(i, d)
            if d == "C" or d == "-":
                l += 1
            else:
                if l >= extension_thr:
                    #print(l*[True] + [False])
                    is_extended_coil += l*[True] + [False]
                else:
                    #print((l+1)*[False])
                    is_extended_coil += (l+1)*[False]
                l = 0
        if l >= extension_thr:
            #print(l*[True])
            is_extended_coil += l*[True]
        else:
            #print(l*[False])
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


class FeatureExtractor:
    def __init__(
        self,
        local_cutoffs=(6, 10),
        arity_cutoff=10,
        arity_percents=(25, 75),
        dssp_path=None,
    ):
        self.local_cutoffs = local_cutoffs
        self.arity_cutoff = arity_cutoff
        self.arity_percents = arity_percents
        self.dssp_path = _find_dssp_path()


    @staticmethod
    def calculate_features(pdb_file, resid_interval=None, local_cutoffs=(6, 10), arity_cutoff=10, arity_percents=(25, 75), dssp_path=None):
        dssp_path = _find_dssp_path()

        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("input", pdb_file)
        ca_atoms, residue_ids = PDBUtil.get_ca_atoms(structure[0])
        if resid_interval is not None:
            idx_interval = [None, None]
            for i, r3 in enumerate(residue_ids):
                _, _, r  = r3
                #print(r, r3, resid_interval)
                if r == resid_interval[0]:
                    idx_interval[0] = i
                elif r == resid_interval[1]:
                    idx_interval[1] = i
            if idx_interval[0] is None or idx_interval[1] is None:
                print(f"Interval {resid_interval} not found in pdb file {pdb_file}")
                exit(1)
        else:
            idx_interval = None
        coords = np.array([atom.coord for atom in ca_atoms])

        # Calculate DSSP
        dssp = DSSP(structure[0], pdb_file, dssp=dssp_path, )  # WARNING Check the path of mkdssp
        dssp_dict = dict(dssp)
        resids = [residue.id[1] for residue in structure[0].get_residues() if not residue.id[0].strip()]
        dssp_ss = [dssp_dict.get((residue.get_full_id()[2], residue.id))[2] for residue in structure[0].get_residues() if not residue.id[0].strip()]
        to_regressor_orig = PDBUtil.extended_coil_detection(dssp_ss)

        if len(dssp_ss) != len(resids):
            print("ERROR", "DSSP_SS", len(to_regressor_orig), "RESIDS", len(resids))
            exit(1)
        elif len(to_regressor_orig) != len(resids):
            print("ERROR", "TO_REGRESSOR", len(to_regressor_orig), "RESIDS", len(resids))
            exit(1)

        if idx_interval is not None:
            s, e = idx_interval
            to_regressor = to_regressor_orig[s:e]
        else:
            to_regressor = to_regressor_orig

        if not ca_atoms:
            print("No Cα atoms found in the structure.")
            exit(1)

        # locarity: percentage of residues having at most the same number of neighbors
        # Dlocarity: percentage of residues having the same number of neighbors (+/- 1)
        Dlocarity = []
        locarity = []
        neighbors = []
        arity_interval = []
        for cutoff in local_cutoffs:
            NORM = 0.05*cutoff**3
            neighbor_counts = Arity.calculate_neighbors(coords, cutoff=cutoff)
            #print(cutoff, len(to_regressor_orig), len(neighbor_counts), len(coords), len(list(structure[0].get_residues())))
            if idx_interval is not None:
                s, e = idx_interval
                neighbor_counts = neighbor_counts[s:e]
            perc, cum = Arity.calculate_statistics(neighbor_counts)
            Dlocarity.append(perc)
            locarity.append(cum)
            neighbors.append(neighbor_counts)

            arity = np.percentile(neighbor_counts, arity_percents).tolist()

            arint = {}
            minNC = min(neighbor_counts)
            maxNC = max(neighbor_counts)
            for x in cum:
                if cum[x]*100 <= arity_percents[0]:
                    arint[x]= [minNC/NORM,arity[0]/NORM]
                    #print("MINSLOT", cum[x]*100, arity_percents, arity, minNC)
                elif cum[x]*100 > arity_percents[-1]:
                    arint[x] = [arity[-1]/NORM, maxNC/NORM]
                    #print("MAXSLOT", cum[x]*100, arity_percents, arity, maxNC)
                else:
                    for i, c in [(a,b) for a, b in enumerate(arity_percents)][1:]:
                        if cum[x]*100 <= c:
                            #arint[x] = [arity[i-1], arity[i]]
                            arint[x] = [arity[i-1]/NORM, arity[i]/NORM]
            arity_interval.append(arint)

        # Arity
        neighbor_counts = Arity.calculate_neighbors(coords, cutoff=arity_cutoff)
        #print("arity", len(to_regressor_orig), len(neighbor_counts), len(coords), len(list(structure[0].get_residues())))
        if idx_interval is not None:
            s, e = idx_interval
            neighbor_counts = neighbor_counts[s:e]
        L = len(neighbor_counts)
        arity2D = np.percentile(neighbor_counts, [25, 75]).tolist()
        arity2D = tuple(int(x) for x in arity2D)

        #print("ARITY2D", arity2D)

        #print("ARITY", arity)
        #print("LOCARITY", locarity)
        #print("DLOCARITY", Dlocarity)

        #print(pdb_file, idx_interval, len(neighbor_counts), len(to_regressor))
        #print(neighbor_counts)
        #print(to_regressor)

        features = []
        for i in range(L):
            #print([to_regressor[i]] + sum([arity_interval[j][neighbors[j][i]] for j in range(len(local_cutoffs))], []) + [neighbors[j][i] for j in range(len(local_cutoffs))] + [Dlocarity[j][neighbors[j][i]] for j in range(len(local_cutoffs))])
            #features.append([to_regressor[i]] + arity + [locarity[j][neighbors[j][i]] for j in range(len(local_cutoffs))] + [Dlocarity[j][neighbors[j][i]] for j in range(len(local_cutoffs))])
            features.append([to_regressor[i]] + sum([arity_interval[j][neighbors[j][i]] for j in range(len(local_cutoffs))], []) + [neighbors[j][i]/(0.05*local_cutoffs[j]**3) for j in range(len(local_cutoffs))] + [Dlocarity[j][neighbors[j][i]] for j in range(len(local_cutoffs))])
        #colnames = ["ForRegressor"] + ["Arity"+str(int(perc))+"%" for perc in arity_percents] + ["LocalArity"+str(int(loc))+"A" for loc in local_cutoffs] + ["LocalDArity"+str(int(loc))+"A" for loc in local_cutoffs]
        colnames = ["ForRegressor"] + ["ArityInterval"+str(int(loc))+"%"+x for loc in local_cutoffs for x in ("Min", "Max")] + ["Neighbors"+str(int(loc))+"A" for loc in local_cutoffs] + ["LocalDArity"+str(int(loc))+"A" for loc in local_cutoffs]

        additional_data = {"Resids" : resids, "DSSP_SS" : dssp_ss, "arity2D" : arity2D}

        return np.array(features), colnames, additional_data  # to_regressor, **global_arity, **res_arity, **Dres_arity


    def transform(self, pdb_file, resid_interval=None):
        return self.calculate_features(
            pdb_file,
            resid_interval=resid_interval,
            local_cutoffs=self.local_cutoffs,
            arity_cutoff=self.arity_cutoff,
            arity_percents=self.arity_percents,
            dssp_path=self.dssp_path,
        )



class AF_filtrations_localhistos(AF_filtrations_analysis):
    def __init__(self, params_run):
        super().__init__(params_run)

    def get_Ncoords(self):
        assert(self.m_points is not None)
        return self.m_points.shape[0]

    def compute_localhistos(self, radius, selection_idx=None):
        # Build a BallTree
        tree = BallTree(self.m_points, metric='euclidean')

        # Search for all points within a distance of radius from the query point 
        indices = []
        for i in range(0, self.get_Ncoords()):
            query = self.m_points[i].reshape(1,3)
            ind = tree.query_radius(query, r=radius)
            indices.append(ind[0])

        Ca_histos_counts = []  # Local histograms: for each neighbor in radius, counts how many neighbors in radius
        if selection_idx is None:
            selection_idx = [i for i in range(0, self.get_Ncoords())]
        for i in selection_idx:
            Ca_neighbors_count = []
            for j in indices[i]:
                Ca_neighbors_count.append(len(indices[j]))
            h = np.bincount(Ca_neighbors_count)
            Ca_histos_counts.append(h)

        return Ca_histos_counts


    def run_localhistos(self, selection=None):
        pdb_fn = self.m_params_run.get_ifpath()
        model = AF_toolbox.AF_PDB_loader(pdb_fn, dump=True)
        resids = []
        coords = []
        Ca_index = 0
        pLDDT_pairs = []
        for chain in model:
            for res in chain:
                if PDB.is_aa(res):
                    fid = res.get_full_id()   # ('my-name.pdb', 0, 'A', (' ', 2, ' ')) pdb/model/chain/residue
                    resids.append(fid)
                    for atom in res:
                        if atom.name == "CA":
                            coords.append(atom.coord)
        self.m_points = np.stack(coords)

        selection_idx = None
        if not (selection is None):
            if not selection:
                print(f"\n\nERROR: selection on PDB file {pdb_fn} is not None but is empty")
                exit(1)
            selection_idx = [i for i, fid in enumerate(resids) if fid in selection]
            reduced_selection = [fid for fid in resids if fid in selection]
            #if not selection_idx:
            #    print(f"\n\nERROR: selection on PDB file {pdb_fn} resulted in empty list")
            #    print(f"selection list:", selection)
            #    print(f"selected indices:", selection_idx)
            #    print(f"residues:", [x for x in resids])
            #    exit(1)
            #if len(selection) != len(selection_idx):
            #    print(f"\n\nWARNING: selection on PDB file {pdb_fn} has different list lengths")
            #    print(f"selection list:", selection)
            #    print(f"selected indices:", selection_idx)
            #    print(f"residues:", [x for x in resids])
               

        self.m_local_histos_count_radii = {r : [] for r in self.m_params_run.m_radii} # Local histograms (neighbor counts) per Ca, per radius
        for r in self.m_params_run.m_radii:
            self.m_local_histos_count_radii[r] += self.compute_localhistos(r, selection_idx=selection_idx)

        return reduced_selection


class ParseTrainingFile:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.dataset = self._run()

    def _run(self):
        dataset = []
        with open(self.m_options.m_training_set_fn) as f:
            for pline in f:
                # Remove empty lines
                if not pline.strip():
                    continue

                # Remove hashtag comments
                m = re.match(r'^([^#]*)#(.*)$', pline) # matches lines with at least one hashtag
                if m:
                    line = m.group(1) # only keeps what's before the first hashtag
                else:
                    line = pline

                # Checks format
                # Example: "/path/to/file.pdb  A   156B    0"
                fields = line.split("\t")
                if len(fields) != 4 or\
                   (not (fields[2].strip()[:-1].isnumeric() or (fields[2].isnumeric() and len(fields[2].strip())==1))) or\
                   (fields[3].strip() not in ["0", "1"]):
                    print("\n\nERROR: training tsv file must have 4 fields:")
                    print("PDB file path (str) \\t chain name (str) \\t residue index (int or int followed by one-char str) \\t plausibility label {0,1}")
                    print("Incorrect line:")
                    print(line)
                    exit(1)

                # Stores residue information in BioPython format
                pdb_fn = fields[0]
                #pdb_fn = pdb_fn.split("/")[-1]  # If it is a path, only keep basename (everything must be in the same directory anyway)
                chain = fields[1]
                resid = fields[2]
                ins_code = ' '
                if not resid.isnumeric():
                    ins_code = resid[-1]
                    resid = resid[:-1]
                resid = int(resid)
                fid = (pdb_fn, 0, chain, (' ', resid, ins_code))  # ('my-name.pdb', 0, 'A', (' ', 2, ' ')) pdb/model/chain/residue

                # Dataset is made of pairs (residue, binary_label)
                plausibility = int(fields[3])
                dataset.append((fid, plausibility))

            #pdb_paths = {self.m_options.m_training_set_dn + "/" + d[0][0] for d in dataset}
            pdb_paths = {d[0][0] for d in dataset}
            for pdb_path in pdb_paths:
                if not os.path.exists(pdb_path):
                    print(f"\n\nERROR: cannot find PDB file {pdb_path}")
                    exit(1)

        return dataset



class ArityScorer:
    def __init__(self, radii=[6.0, 10.0, 14.0], n_bins=16, lambda_global=0.5):
        self.radii = radii
        self.n_bins = n_bins
        self.lambda_global = lambda_global

        self.model = XGBClassifier(
            n_jobs=-1,
            n_estimators=300,
            max_depth=4,
            learning_rate=0.05,
            subsample=0.8,
            colsample_bytree=0.8,
            eval_metric="logloss"
        )

        self.scaler = StandardScaler()

        self.global_hist = None
        self.log_global = None

    # ---------------------------
    # --- PDB processing --------
    # ---------------------------
    def _load_structure(self, pdb_file):
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("prot", pdb_file)

        coords = []
        residues = []

        for model in structure:
            for chain in model:
                for res in chain:
                    if "CA" in res:
                        coords.append(res["CA"].get_coord())
                        residues.append((chain.id, res.id[1]))

        return np.array(coords), residues

    def _compute_neighbors(self, coords, radius):
        tree = cKDTree(coords)
        neighbors = tree.query_ball_tree(tree, radius)
        return neighbors

    # ---------------------------
    # --- Histogram features ----
    # ---------------------------i
    def nres_in_spherical_volume(r):
        return int(0.01 * 4 / 3 * np.pi * r ** 3) + 1


    def _compute_histograms(self, coords):
        """
        For each residue:
        histogram of neighbor arities within radius r
        """
        N = len(coords)
        all_hist_features = []

        # first compute base arity
        base_arity = []
        for r in self.radii:
            neigh = self._compute_neighbors(coords, r)
            base_arity.append(np.array([len(n) - 1 for n in neigh]))
        base_arity = np.stack(base_arity, axis=1)  # shape (N, len(radii))

        for i in range(N):
            feat_vec = []

            for ridx, r in enumerate(self.radii):
                neigh = self._compute_neighbors(coords, r)[i]

                # collect neighbor arities (same radius)
                neighbor_arities = base_arity[neigh, ridx]

                # histogram
                #hist, _ = np.histogram(
                #    neighbor_arities,
                #    bins=self.n_bins,
                #    range=(0, np.max(base_arity[:, ridx]) + 1),
                #    density=True
                #)
                expected_max_nres = nres_in_spherical_volume(r)
                expected_max_nres += int(expected_max_nres*0.1) + 1
                hist = np.bincount(neighbor_arities,
                    minlength = expected_max_nres    # How many neighbors can a residue have for maximum radius
                )

                # ---- CDF transform ----
                cdf = np.cumsum(hist)
                cdf = cdf / (cdf[-1] + 1e-8)

                feat_vec.extend(cdf)

            all_hist_features.append(feat_vec)

        return np.array(all_hist_features)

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
    def fit(self, label_file):
        df = pd.read_csv(label_file, sep=r"\t", header=None)
        df.columns = ["pdb", "chain", "res_id", "label"]

        X, y = [], []

        for pdb_path, group in df.groupby("pdb"):
            print(pdb_path, group)
            coords, residues = self._load_structure(f"{pdb_path}")

            hist_features = self._compute_histograms(coords)

            res_map = {res[1]: i for i, res in enumerate(residues)}

            for _, row in group.iterrows():
                if row["res_id"] not in res_map:
                    continue

                idx = res_map[row["res_id"]]

                X.append(hist_features[idx])
                y.append(row["label"])

        X = np.array(X)
        y = np.array(y)

        X = self.scaler.fit_transform(X)
        self.model.fit(X, y)

    # ---------------------------
    # --- Prediction ------------
    # ---------------------------
    def predict(self, pdb_file):
        coords, residues = self._load_structure(pdb_file)

        hist_features = self._compute_histograms(coords)

        X = hist_features

        X = self.scaler.transform(X)

        probs = self.model.predict_proba(X)[:, 1]
        final_score = probs #+ self.lambda_global * global_score

        return {
            residues[i]: final_score[i]
            for i in range(len(residues))
        }

    # ---------------------------
    # --- Save/Load ------------
    # ---------------------------
    def save(self, path):
        os.makedirs(path, exist_ok=True)
    
        # 1. Save XGBoost model (fast + stable)
        self.model.save_model(os.path.join(path, "xgb_model.json"))
    
        # 2. Save scaler
        joblib.dump(self.scaler, os.path.join(path, "scaler.joblib"))
    
        # 3. Save custom parameters
        metadata = {
            "radii": self.radii,
            "n_bins": self.n_bins,
            "lambda_global": self.lambda_global,
            "global_hist": self.global_hist
        }
    
        joblib.dump(metadata, os.path.join(path, "metadata.joblib"))
    
    
    @classmethod
    def load(cls, path):
        # 1. Load metadata
        metadata = joblib.load(os.path.join(path, "metadata.joblib"))
    
        # 2. Recreate object
        obj = cls(
            radii=metadata["radii"],
            n_bins=metadata["n_bins"],
            lambda_global=metadata["lambda_global"]
        )
    
        # 3. Restore global histogram
        obj.global_hist = metadata["global_hist"]
        obj.log_global = np.log(obj.global_hist + 1e-8)
    
        # 4. Load scaler
        obj.scaler = joblib.load(os.path.join(path, "scaler.joblib"))
    
        # 5. Load model
        obj.model = XGBClassifier()
        obj.model.load_model(os.path.join(path, "xgb_model.json"))
    
        return obj


class TestArityScorer:
    def __init__(self):
        self.scorer = ArityScorer(
           radii=[6.0, 10.0, 14.0],
           n_bins=16,
           lambda_global=0.5
        )

    def run(self):
        # 1. Load global prior (VERY IMPORTANT)
        #self.scorer.load_global_histogram("global_hist.txt")

        # 2. Train
        self.scorer.fit(
            label_file="/user/esarti/home/projects/af-analysis/prod/scripts/abstraqt/create_db/equilibrated_dataset.tsv"
        )

        self.scorer.save("test_params")

        # 3. Predict on a new structure
        scores = self.scorer.predict("/user/esarti/home/projects/af-analysis/prod/results/abstraqt/complicated.pdb")
        for p in scores:
            chres, s = p
            ch, res = chres
            print(ch, res, s)


# USAGE
# scorer = ArityScorer.load("my_model")
#
# # predict
# scores = scorer.predict("test.pdb")


class TestLocalHistos:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()
        self.histos = {0 : {r : {} for r in self.m_options.m_radii}, 1 : {r : {} for r in self.m_options.m_radii}}
        self.bins = {0 : {r : {} for r in self.m_options.m_radii}, 1 : {r : {} for r in self.m_options.m_radii}}
        self.max_arity = {r : 0 for r in self.m_options.m_radii}

    def run(self):
        parser = ParseTrainingFile(self.m_options)
        dataset = parser.dataset
        #grouped_ds = {self.m_options.m_training_set_dn + "/" + d[0][0] : [] for d in dataset}  # fpath -> list of indices for dataset
        grouped_ds = {d[0][0] : [] for d in dataset}  # fpath -> list of indices for dataset
        for i, d in enumerate(dataset):
            #k = self.m_options.m_training_set_dn + "/" + d[0][0]
            k = d[0][0]
            grouped_ds[k].append(i)

        for fpath in grouped_ds:
            ioi_tuple = IOI_tuple(fpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
            params_run = Params_run_AF(ioi_tuple, self.m_options)
            rf = AF_filtrations_localhistos(params_run)
            selection_list = [dataset[i][0] for i in grouped_ds[fpath]]
            reduced_selection_list = rf.run_localhistos(selection=selection_list)  # List of residues that are actually parsed from struct
            for i, r in enumerate(params_run.m_radii):
                for j, fid in enumerate(reduced_selection_list):
                    label = dataset[grouped_ds[fpath][j]][1]
                    self.histos[label][r][dataset[grouped_ds[fpath][j]][0]] = rf.m_local_histos_count_radii[r][j]
                    m = rf.m_local_histos_count_radii[r][j].shape[0]
                    if m > self.max_arity[r]:
                        self.max_arity[r] = m


        for l in self.histos:
            for r in self.histos[l]:
                for i in self.histos[l][r]:
                    self.histos[l][r][i] = np.hstack((self.histos[l][r][i], np.zeros(self.max_arity[r] + 1 - self.histos[l][r][i].shape[0]))) / np.sum(self.histos[l][r][i])

        for r in params_run.m_radii:
            intra_d = []
            neg_list = [k for k in self.histos[0][r]]
            pos_list = [k for k in self.histos[1][r]]
            all_list = {0 : neg_list, 1 : pos_list}
            print("RADIUS", r)
            print("MANN-WHITNEY U TEST")
            res = self.mannwhitney(r, all_list)
            print(res)

            N_neg, N_pos = len(neg_list), len(pos_list)
            shuffled_idxs = np.random.choice(N_neg+N_pos, size=N_neg+N_pos, replace=False)
            L = neg_list + pos_list
            shuffled_list = [L[i] for i in shuffled_idxs]
            cneg_list = shuffled_list[:N_neg]
            cpos_list = shuffled_list[N_neg:]
            neg_histos = [self.histos[0][r][l] for l in cneg_list if l in neg_list] + [self.histos[1][r][l] for l in cneg_list if l in pos_list]
            pos_histos = [self.histos[0][r][l] for l in cpos_list if l in neg_list] + [self.histos[1][r][l] for l in cpos_list if l in pos_list]
            print("CONTROL (SHUFFLED LABELS)")
            res = self.mannwhitney(r, {0 : shuffled_list[:N_neg], 1 : shuffled_list[N_neg:]}, histos={0:neg_histos, 1:pos_histos})
            print(res)

    def mannwhitney(self, r, all_list, histos=None):
        intra_d, inter_d = [], []
        if histos is None:
            for label in [0, 1]:
                for i1, k1 in enumerate(all_list[label]):
                    h1 = self.histos[label][r][k1]
                    for i2, k2 in [(i,k) for i, k in enumerate(all_list[label])][i1+1:]:
                        h2 = self.histos[label][r][k2]
                        _, _, d = emd((self.max_arity[r]+1, i1, i2, h1, h2))
                        intra_d.append(d)
            for i1, k1 in enumerate(all_list[0]):
                h1 = self.histos[0][r][k1]
                for i2, k2 in enumerate(all_list[1]):
                    h2 = self.histos[1][r][k2]
                    _, _, d = emd((self.max_arity[r]+1, i1, i2, h1, h2))
                    inter_d.append(d)
        else:
            for label in [0, 1]:
                for i1, h1 in enumerate(histos[label]):
                    for i2, h2 in [(i,k) for i, k in enumerate(histos[label])][i1+1:]:
                        _, _, d = emd((self.max_arity[r]+1, i1, i2, h1, h2))
                        intra_d.append(d)
            for i1, h1 in enumerate(histos[0]):
                for i2, h2 in enumerate(histos[1]):
                    _, _, d = emd((self.max_arity[r]+1, i1, i2, h1, h2))
                    inter_d.append(d)
                
        return scipy.stats.mannwhitneyu(intra_d, inter_d)
        

        """
        # Work on a list of PDB files
        if self.m_options.m_ifpaths:
            # force per file dump for each file passed
            self.m_options.m_dump_per_model = True

            for fpath in self.m_options.m_ifpaths:
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_one_file(fpath, True, True)

                elif re.search("^filt", self.m_options.m_mode.lower()):
                    ioi_tuple = IOI_tuple(fpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                    params_run = Params_run_AF(ioi_tuple, self.m_options)
                    rf = AF_filtrations_localhistos(params_run)
                    rf.run_localhistos()
                    print("LOCAL HISTOGRAMS")
                    for i, r in enumerate(params_run.m_radii):
                        for j in range(len(rf.m_local_histos_count_radii[i])):
                            print("RADIUS", r, "RESIDUE", j)
                            print(rf.m_local_histos_count_radii[i][j])
        else:
            print("ERROR: Not implemented")
            exit(1)
        """


class AbstraqtDist:
    def __init__(
        self,
        options,
        local_cutoffs=(6, 10, 14),
        training_params_fn="params.txt"
    ):
        self.local_cutoffs = local_cutoffs
        self.m_options = options
        self.local_cutoffs = local_cutoffs
        self.training_params_fn = training_params_fn

    def _AF_filtrations_run_directory(self):
        ioi_tuple = IOI_tuple(self.m_options.idpath+"/fake.pdb", self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
        params_run = Params_run_AF(ioi_tuple, self.m_options)
        rf = AF_filtrations_directory(params_run)
        rf.run_directory()
        return rf
        

    def calculate_local_arity_histo(self):
        rf = self._AF_filtrations_run_directory()
        rf.m_results

    def fit(self, dataset_fn, pdb_dir):
        pass

    def predict(self, pdb_fn):
        pass 


class Abstraqt:
    """
    Sklearn-like estimator for ABSTRAQT.
    """

    def __init__(
        self,
        local_cutoffs=(6, 10),
        arity_cutoff=10,
        arity_percents=(25, 75),
        classifier=None,
        regressor=None,
        score2d_fn=None,
    ):
        self.feature_extractor = FeatureExtractor(
            local_cutoffs=local_cutoffs,
            arity_cutoff=arity_cutoff,
            arity_percents=arity_percents,
        )

        self.classifier = classifier or SVC(
            kernel="rbf", C=10, gamma="scale", probability=True
        )

        self.regressor = regressor or TransformedTargetRegressor(
            regressor=SVR(),
            func=logit_safe,
            inverse_func=expit,
            check_inverse=False,
        )
        self.score2d_fn = score2d_fn
        self.is_fitted_ = False

    # ------------------------------------------------------------------
    # Training
    # ------------------------------------------------------------------
    def fit(self, dataset_fn, pdb_dir, pre_calculated=True):
        """
        Equivalent to train_abstraqt()
        """
        if not pre_calculated:
            data = pkl.load(open(dataset_fn, "rb"))
            data = sorted(set(data))

            regr_X, regr_y = [], []
            clf_X, clf_y = [], []

            for name, start, end, label_type, label in data:
                pdb_fn = os.path.join(pdb_dir, name.replace(".pdb", "") + ".pdb")
                feats, featnames, _ = self.feature_extractor.transform(
                    pdb_fn, resid_interval=(start, end)
                )

                if label_type == "normreal":
                    for f in feats:
                        if f[0] == 1:
                            regr_X.append(f[1:])
                            regr_y.append(float(label))

                elif label_type == "binary":
                    for f in feats:
                        if f[0] == 0:
                            clf_X.append(f[1:])
                            clf_y.append(int(label))

            self.featnames_ = featnames[1:]
            self.regr_X_ = np.array(regr_X)
            self.regr_y_ = np.array(regr_y)
            self.clf_X_ = np.array(clf_X)
            self.clf_y_ = np.array(clf_y)

        else:
            f = pkl.load(open(dataset_fn, "rb"))
            self.clf_X_, self.clf_y_ = f["classifier"]
            self.regr_X_, self.regr_y_ = f["regressor"]
            self.featnames_ = f["featnames"]

        self.classifier.fit(self.clf_X_, self.clf_y_)
        self.regressor.fit(self.regr_X_, self.regr_y_)

        self.is_fitted_ = True
        return self


    def _load_score2d(self):
        score2d = {}
        with open(self.score2d_fn) as f:
            for line in f:
                ax, ay, s = line.split()
                score2d[(int(ax), int(ay))] = logit_safe(float(s))
        return score2d


    def predict(self, pdb_file):
        if not self.is_fitted_:
            raise RuntimeError("Model is not fitted")

        feats, featlabels, additional = self.feature_extractor.transform(pdb_file)
        arity2D = additional["arity2D"]
        score2d = self._load_score2d()

        regr_X, regr_idx = [], []
        clf_X, clf_idx = [], []

        for i, f in enumerate(feats):
            if f[0] == 1:
                regr_X.append(f[1:])
                regr_idx.append(i)
            else:
                clf_X.append(f[1:])
                clf_idx.append(i)

        y_pred = np.zeros(len(feats))

        if regr_X:
            r = self.regressor.predict(regr_X)
            r = expit(
                (np.array([logit_safe(x) for x in r]) * 3
                 + score2d[arity2D]) / 4
            )
            for i, idx in enumerate(regr_idx):
                y_pred[idx] = r[i]

        if clf_X:
            c = self.classifier.predict_proba(clf_X)[:, 1]
            c = np.convolve(c, np.ones(11) / 11, mode="same")
            c = expit(
                (np.array([logit_safe(x) for x in c]) * 3
                 + score2d[arity2D]) / 4
            )
            for i, idx in enumerate(clf_idx):
                y_pred[idx] = c[i]

        return y_pred, featlabels, additional


    def assign_b_factors(self, input_pdb, output_pdb, values):
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("protein", input_pdb)

        # Flatten residues (excluding heteroatoms and water)
        residues = [res for res in structure.get_residues() if res.id[0] == ' ']

        if len(values) != len(residues):
            raise ValueError(f"Number of provided values ({len(values)}) "
                             f"does not match number of residues ({len(residues)}).")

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
        io.set_structure(structure)
        io.save(output_pdb)
        print(f"Wrote {output_pdb} with updated B-factors.")


    def plot_correlation(self, plddt_pdb_fn, abstraqt_pdb_fn, corr_out_fn):
        plddt = {}
        with open(plddt_pdb_fn) as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    resid = line[22:27]
                    plddt[resid] = float(line[60:66])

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

        sc = plt.scatter(x, y, c=np.arange(len(x)), cmap='viridis', s=2)
        cbar = plt.colorbar(sc)
        cbar.set_label('Residue order')

        plt.xlabel('pLDDT')
        plt.ylabel('abstraqt')
        plt.savefig(corr_out_fn)


    def predict_pdb(self, input_pdb, output_pdb, corr_out_fn="plddt-abstraqt-corr.pdf"):
        y_pred, featlabels, additional = self.predict(input_pdb)

        df = pd.DataFrame(
            {featlabels[i]: col for i, col in enumerate(FeatureExtractor.calculate_features(input_pdb)[0].T)}
        )

        #for k, v in additional.items():
        #    df.insert(0, k, v)

        df["Prediction"] = y_pred
        df.to_csv(output_pdb.replace(".pdb", ".tsv"),
                  sep="\t", index=False, float_format="%.3f")

        self.assign_b_factors(input_pdb, output_pdb, y_pred)
        self.plot_correlation(input_pdb, output_pdb, corr_out_fn)
        return df


    def save(self, path):
        dump(self, path)

    @staticmethod
    def load(path):
        """Load an Abstraqt model from *path*.

        Supports gzip-compressed files (*.gz): the archive is
        decompressed into a temporary file before deserialisation.
        """
        if str(path).endswith('.gz'):
            import gzip, tempfile, shutil as _sh
            with tempfile.NamedTemporaryFile(suffix='.joblib', delete=False) as tmp:
                with gzip.open(str(path), 'rb') as f_in:
                    _sh.copyfileobj(f_in, tmp)
                tmp_path = tmp.name
            try:
                return load(tmp_path)
            finally:
                os.unlink(tmp_path)
        return load(path)


def test():
    discarded = {"--idpath", "--repeats"}
    base_parser = SBL_base_parser.get_base_parser(discarded)
    parser = argparse.ArgumentParser(description="My specific parser",  parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)


    parser.add_argument("--idpaths", nargs='+',  dest="m_idpaths", default=[], help="Input directory with input PDB/mmcif files")
    parser.add_argument("--radii", nargs='*',  dest="m_radii", type=int, default=[10], help="Radii for UF based persistence analysis")
    parser.add_argument("--quantiles", nargs='+', dest="m_quantiles", default=[0.25, 0.75], type=float,  help="Quantiles")
    parser.add_argument("--dpm",  dest="m_dump_per_model", action="store_true", default=False, help="View per model")
    parser.add_argument("--BFR", nargs='+', dest="m_B_factor_range", type=float, default=None,   help="B factor range to select a.a. in the structure. NB: pLDDT stored in the B factor column.")
    parser.add_argument("--pval-alpha", dest="m_pvalue_alpha", type=float, default=0.05,  help="pvalue alpha level")


    parser.add_argument("--filter", dest="m_filtered_structures", help="List of PDB fnames used to restrain a directory")
    parser.add_argument("--nm-N", dest="m_N", type=int, default=100,  help="Number of nodes N for the null model")
    parser.add_argument("--nm-mode", dest="m_nm_mode", default='flat', help="Null model predefined types: flat twins stairs")
    parser.add_argument("--nm-val-range", dest="m_nm_range", type=int,  default=100, help="Range of values sampled uniformly to define the null model")

    parser.add_argument("--pval-N-range", nargs='+', dest="m_pval_N_range", type=int,  help="Range of values for which the B values of the test statistic are computed")

    parser.add_argument("--mode", dest="m_mode", default='filtrations', help="Modes offered: filtrations pLDDT/plddt null pval(-table) cluster")

    parser.add_argument("--training-tsv", dest="m_training_set_fn", type=str, help="Training set text file with PDB file and residue specification, and plausibility label")
    #parser.add_argument("--training-dir", dest="m_training_set_dn", type=str, help="Training set directory containing all pertinent PDB files")


    options = parser.parse_args()
    proj   = TestLocalHistos(options)
    proj.run()


if __name__ == "__main__":
    tas = TestArityScorer()
    tas.run()

    #test()
    exit(1)

    # Training
    model = Abstraqt(local_cutoffs=(6, 8, 10, 12, 14),
                     arity_percents=(10, 30, 50, 70, 90))
    model.fit(dataset_fn, pdb_dir)
    model.save("abstraqt.joblib")

    # Prediction
    model = Abstraqt.load("abstraqt.joblib")
    model.predict_pdb("input.pdb", "output.abstraqt.pdb")
