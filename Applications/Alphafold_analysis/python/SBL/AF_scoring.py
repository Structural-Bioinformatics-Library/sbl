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

from matplotlib import pyplot as plt
import plotly.express as px
import pandas as pd
import shap
import seaborn as sns
import pdb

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

        Supports gzip-compressed files (\*.gz): the archive is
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


if __name__ == "__main__":
    # Training
    model = Abstraqt(local_cutoffs=(6, 8, 10, 12, 14),
                     arity_percents=(10, 30, 50, 70, 90))
    model.fit(dataset_fn, pdb_dir)
    model.save("abstraqt.joblib")

    # Prediction
    model = Abstraqt.load("abstraqt.joblib")
    model.predict_pdb("input.pdb", "output.abstraqt.pdb")
