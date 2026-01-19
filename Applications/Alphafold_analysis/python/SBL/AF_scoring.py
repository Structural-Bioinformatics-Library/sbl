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


class FeatureExtractor:
    def __init__(
        self,
        local_cutoffs=(6, 10),
        arity_cutoff=10,
        arity_percents=(25, 75),
        dssp_path=os.environ["MKDSSP"],
    ):
        self.local_cutoffs = local_cutoffs
        self.arity_cutoff = arity_cutoff
        self.arity_percents = arity_percents
        self.dssp_path = dssp_path

    def transform(self, pdb_file, resid_interval=None):
        return calculate_features(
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
        score2d_fn=os.environ["PKGRESULTS"] + "/abstraqt/reliability.txt",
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
    def fit(self, dataset_fn, pdb_dir, pre_calculated=False):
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


    def predict_pdb(self, input_pdb, output_pdb):
        y_pred, featlabels, additional = self.predict(input_pdb)

        df = pd.DataFrame(
            {featlabels[i]: col for i, col in enumerate(calculate_features(input_pdb)[0].T)}
        )

        for k, v in additional.items():
            df.insert(0, k, v)

        df["Prediction"] = y_pred
        df.to_csv(output_pdb.replace(".pdb", ".tsv"),
                  sep="\t", index=False, float_format="%.3f")

        assign_b_factors(input_pdb, output_pdb, y_pred)
        return df


    def save(self, path):
        dump(self, path)

    @staticmethod
    def load(path):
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

