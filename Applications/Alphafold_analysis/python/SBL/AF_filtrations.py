import os
import pdb
import sys
import glob
import subprocess
import shutil
from pathlib import Path
from tqdm import tqdm
from collections import defaultdict
import math
from typing import override

import scipy.stats
from scipy.signal import find_peaks
import numpy as np
from sklearn.neighbors import BallTree
import matplotlib.pyplot as plt


from SBL.SBL_pytools import *
from SBL.SBL_PDB_toolbox import *
from SBL.SBL_pymol_toolbox import *
from SBL.SBL_plots import *
from SBL.AF_toolbox import *
from SBL.Union_find import *
from SBL.Polyline_persistence_simplifier import *
from SBL.Clustering_visu import *

from SBL.Union_find_with_pvalue import *
from SBL.Params_base import *
from SBL.AF_scoring import Abstraqt

from SBL.AIUPred_integration import *

import ot
import ot.plot

def emd(args):
    max_arity, i, j, Yi_prime, Yj_prime = args
    bins = np.arange(max_arity, dtype=np.float64) # bin positions:range 0..n-1
    M = ot.dist(bins.reshape((max_arity, 1)), bins.reshape((max_arity, 1)))
    d = ot.emd2(Yi_prime, Yj_prime, M)  # cost since emd() returns the matrix
    return (i, j, d)

#i################################################################################
# class AbstraqtRunner
# Load the Abstraqt model and run scoring directly.
#i################################################################################
class AbstraqtRunner:
    """Load and run the Abstraqt model to produce a scored PDB and correlation figure."""

    def __init__(self, weights_path=None):
        """Initialize the Abstraqt runner.

        Args:
            weights_path: Explicit path to abstraqt.pkl.tar.gz. When *None* the
                          file is looked up next to the installed script.
        """
        self._weights_path = None
        self._reliability_path = None
        self._model = None

        if weights_path is not None:
            self._weights_path = Path(weights_path)
        else:
            script_in_path = shutil.which("sbl-alphafold-abstraqt.py")
            if script_in_path:
                scripts_dir = Path(script_in_path).parent
                candidate = scripts_dir / "parameters" / "abstraqt.pkl.tar.gz"
                if candidate.exists():
                    self._weights_path = candidate

    def _ensure_model(self):
        """Load the model lazily. Returns True on success."""
        if self._model is not None:
            return True
        if self._weights_path is None or not self._weights_path.exists():
            print("Warning: Could not find Abstraqt weights file")
            return False
        try:
            self._model = Abstraqt.load(str(self._weights_path))
            return True
        except Exception as e:
            print(f"Warning: Failed to load Abstraqt model: {e}")
            return False

    def run(self, input_pdb, output_pdb, corr_out_fn=None):
        """Run Abstraqt scoring on input PDB and write to output_pdb.

        Args:
            input_pdb:   Path to input PDB file (with pLDDT in B-factor).
            output_pdb:  Path for output PDB file (with Abstraqt score in B-factor).
            corr_out_fn: Path for the pLDDT vs Abstraqt correlation figure.
                         When *None* no figure is produced.

        Returns:
            True if successful, False otherwise.
        """
        if not self._ensure_model():
            return False

        try:
            self._model.predict_pdb(str(input_pdb), str(output_pdb),
                                    corr_out_fn=str(corr_out_fn) if corr_out_fn else None)
            return Path(output_pdb).exists()
        except Exception as e:
            print(f"Warning: Abstraqt scoring failed: {e}")
            return False


#i################################################################################
# class Params_run_AF
# options passed explicitely: for classes with explicit __init__()
# options passed via kwargs: for classes with members dynamically initialized with setattr()
#i################################################################################
class Params_run_AF(Params_base, Params_zero):
    def __init__(self, ioi_tuple, options):
        # set manually the options for IO and interaction
        Params_base.__init__(self, ioi_tuple)

        # set automatically the options for the AF analysis application
        needed =   ["m_radii", "m_quantiles", "m_B_factor_range", "m_pvalue_alpha", "m_pvalue_cc_size", "m_AIU_pred", "m_dump_per_model", "m_inclfig", "m_no_per_entry_files"]
        defaults = [ [10]    , [0.25, 0.75] ,  None             , 0.05            , 15, False, False, "fig", False]
        params_defaults = dict(zip(needed, defaults))
        Params_zero.configure(self, params_defaults, **vars(options))

        # used when creating instances to process a directory
        self.m_options = options

    # no params of real interest to add them to the ofnames
    @override
    def get_params_signature(self):
        return ""


#i################################################################################
# class Arity_triple
#i################################################################################
# NB: arity_signature is a list of trippe (quantile_target, arity, quantile_real)
class Arity_triple_QAF:
    def __init__(self, quantile, arity, cdf_value):
        self.m_triple = [quantile, arity, cdf_value]

    def get_arity(self):
        return self.m_triple[1]
    def get_quantile(self):
        return self.m_triple[0]
    def get_str(self):
        a,b,c=self.m_triple
        return "quantile arity cdf_value: %.2f %d %.2f" % (a,b,c)

class Persistent_maximum_triple:
    def __init__(self, persistence_threshold, num_loc_maxima, max_nlm):
        self.m_triple = [persistence_threshold, num_loc_maxima, max_nlm]

    def get_pt(self):
        return self.m_triple[0]
    def get_nlm(self):
        return self.m_triple[1]
    def get_ncc_max(self):
        return self.m_triple[2]

#i################################################################################
##\sbl_add_package_main_class{sbl-package-name, SBL::AF_filtrations::AF_filtrations_result ,
##  Long: Class storing all results for the pLDDT/arity analysis using filtrations
##  Short: Class storing all results for the pLDDT/arity analysis using filtrations
## }
#i################################################################################

class AF_filtrations_results:

    def __init__(self, pdb_fname,  num_aa):
        self.m_pdb_fname = pdb_fname
        self.m_num_aa = num_aa

        self.m_PDstats_arity = None
        self.m_PDstats_pLDDT = None
        self.m_PDstats_Abstraqt = None

        # Abstraqt score summary statistics (min, mean, median, max)
        self.m_Abstraqt_score_stats = None  # dict with keys: min, mean, median, max

        # we store pairs (pers_value, num persistent loc max)
        self.m_UFcc_locmax_arity = []
        self.m_UFcc_locmax_pLDDT = []
        self.m_UFcc_locmax_Abstraqt = []

        # and we also store the max number of cc
        self.m_numcc_max = {"arity": 0, "pLDDT": 0, "Abstraqt": 0}


    def update_plots(self, plots):
        self.m_plots = plots
    def set_fig_pairs(self, pairs):
        self.m_figs_fpathTitle_pairs = pairs
        self.m_plots = pairs

    def set_arity_infos(self, radius, unique_arities, Ca_histo_count, arity_triples):
        self.m_radius = radius
        self.m_unique_arities = unique_arities
        self.m_Ca_histo_count = Ca_histo_count
        self.m_Ca_histo = Ca_histo_count / np.sum(Ca_histo_count)
        self.m_arity_triple_list = arity_triples


    def set_numcc_max(self, num_cc_max, label):
        self.m_numcc_max[label] = num_cc_max

    def get_fname(self):
        return self.m_pdb_fname

    def get_extreme_arities(self):
        return (int(self.m_arity_triple_list[0].get_arity()), int(self.m_arity_triple_list[-1].get_arity()))

    def record_persistent_maxima(self, triple, label):
        if re.search("arity", label, re.IGNORECASE):
            self.m_UFcc_locmax_arity.append(triple)
        elif re.search("plddt", label, re.IGNORECASE):
            self.m_UFcc_locmax_pLDDT.append(triple)
        elif re.search("abstraqt", label, re.IGNORECASE):
            self.m_UFcc_locmax_Abstraqt.append(triple)

    def set_PDstats_pLDDT(self, pLDDT_ent):
        self.m_PDstats_pLDDT = pLDDT_ent
    def set_PDstats_arity(self, arity_ent):
        self.m_PDstats_arity = arity_ent
    def set_PDstats_Abstraqt(self, abstraqt_ent):
        self.m_PDstats_Abstraqt = abstraqt_ent

    def set_Abstraqt_score_stats(self, abstraqt_pairs):
        """Compute and store min/mean/median/max of Abstraqt scores.

        Args:
            abstraqt_pairs: List of (index, score) tuples
        """
        if abstraqt_pairs is None or len(abstraqt_pairs) == 0:
            self.m_Abstraqt_score_stats = None
            return
        # Scores are negative in abstraqt_pairs (for UF filtration from high to low),
        # so negate them back to get positive original scores
        scores = [-p[1] for p in abstraqt_pairs]
        self.m_Abstraqt_score_stats = {
            'min': float(np.min(scores)),
            'mean': float(np.mean(scores)),
            'median': float(np.median(scores)),
            'max': float(np.max(scores))
        }

    def pretty_print_values(self):
        line = self.m_pdb_fname + ',' + str(self.m_num_aa)
        values = []

        # === Arity-based statistics ===
        # arity signature: q25, ar25, cdf25, q75, ar75, cdf75
        for p in self.m_arity_triple_list:
            values.append(str(p.m_triple[0]))
            values.append(str(p.m_triple[1]))
            values.append(str(round(p.m_triple[2],2)))
        # NCC_max_arity
        values.append(str(self.m_numcc_max["arity"]))

        # === pLDDT-based statistics ===
        # FPCP, meanP, persH

        assert(self.m_PDstats_pLDDT is not None)
        values.extend(self.m_PDstats_pLDDT.get_three_values_str())
        # persistent loc maxima: t0dot025, PLM0dot025, t0dot05, PLM0dot05, t0dot15, PLM0dot15
        for triple in self.m_UFcc_locmax_pLDDT:
            values.append(str(triple.get_pt())); values.append(str(triple.get_nlm()))
        # NCC_max_pLDDT
        # values.append(str(self.m_UFcc_locmax_pLDDT[0].get_ncc_max()))
        values.append( str(self.m_numcc_max["pLDDT"]) )

        # === Abstraqt-based statistics ===
        # FPCP_A, meanA, persH_A
        if self.m_PDstats_Abstraqt is not None:
            values.extend(self.m_PDstats_Abstraqt.get_three_values_str())
        else:
            values.extend(["NA", "NA", "NA"])
        values.append( str(self.m_numcc_max["Abstraqt"]) )
        # Abstraqt score summary: minA, meanA_score, medianA, maxA
        if self.m_Abstraqt_score_stats is not None:
            values.append(str(round(self.m_Abstraqt_score_stats['min'], 3)))
            values.append(str(round(self.m_Abstraqt_score_stats['mean'], 3)))
            values.append(str(round(self.m_Abstraqt_score_stats['median'], 3)))
            values.append(str(round(self.m_Abstraqt_score_stats['max'], 3)))
        else:
            values.extend(["NA", "NA", "NA", "NA"])

        line +=  ',' + ','.join(values) + "\n"
        return line

    @staticmethod
    def infer_integer(a):
        if a == 0:
            return 0
        # Count the number of decimal places
        n = abs(math.floor(math.log10(abs(a)))) + 1
        return int(a * (10 ** n))

    def pretty_print_header(self):
        tokens = ["name", "num_aa"]
        indices = [0,1]
        cc = 2

        # === Arity-based statistics ===
        # arity signature
        for p in self.m_arity_triple_list:
            s = "q%s" % AF_filtrations_results.infer_integer( p.m_triple[0] ) # quantile converted to ingeger
            a = "ar%s" % AF_filtrations_results.infer_integer( p.m_triple[0] ) # quantile converted to ingeger
            c = "cdf%s" % AF_filtrations_results.infer_integer( p.m_triple[0] ) # quantile converted to ingeger

            tokens.append(s); tokens.append(a); tokens.append(c)
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1
        # max num of CC observed for arity
        tokens.append("NCC_max_arity"); indices.append(cc); cc += 1

        # === pLDDT-based statistics ===
        # persistence stats
        tokens.append("FPCP"); tokens.append("meanP"); tokens.append("persH")
        indices.append(cc); cc += 1; indices.append(cc); cc += 1; indices.append(cc); cc += 1
        # persistent local maxima
        for triple in self.m_UFcc_locmax_pLDDT:
            t = triple.get_pt()
            vt  = "t%s" % re.sub(r"\.", "dot", str(t))
            vplm = "PLM%s" % re.sub(r"\.", "dot", str(t))
            tokens.append(vt); tokens.append(vplm)
            indices.append(cc); cc += 1
            indices.append(cc); cc += 1
        # max num of CC observed for pLDDT
        tokens.append("NCC_max_pLDDT"); indices.append(cc); cc += 1

        # === Abstraqt-based statistics ===
        tokens.append("FPCP_A"); tokens.append("meanA"); tokens.append("persH_A")
        indices.append(cc); cc += 1; indices.append(cc); cc += 1; indices.append(cc); cc += 1
        # max num of CC observed for Abstraqt
        tokens.append("NCC_max_Abstraqt"); indices.append(cc); cc += 1
        # Abstraqt score summary statistics
        tokens.append("minA_score"); indices.append(cc); cc += 1
        tokens.append("meanA_score"); indices.append(cc); cc += 1
        tokens.append("medianA_score"); indices.append(cc); cc += 1
        tokens.append("maxA_score"); indices.append(cc); cc += 1

        pairs = ["%d:%s" % (indices[i],tokens[i]) for i in range(0, len(tokens))]
        comment = "#" + ','.join(pairs) + "\n"
        header =  ','.join(tokens) + "\n"
        # print(len(tokens))
        return comment+header



#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_finder,
##  Long: class implementing the arity based operations
##  Short: class implementing the arity based operations
## }
#i################################################################################

def group_pairs_into_cc(pairs, min_val, max_val):
    # Step 1: filter by value range
    filtered = [(i, v) for i, v in pairs if min_val <= v <= max_val]
    if not filtered:
        return []

    # Step 2: sort by integer part (just in case input isn’t sorted)
    filtered.sort(key=lambda x: x[0])

    # Step 3: group consecutive integers
    groups = []
    current_group = [filtered[0]]

    for (i, v) in filtered[1:]:
        if i == current_group[-1][0] + 1:
            current_group.append((i, v))
        else:
            groups.append(current_group)
            current_group = [(i, v)]
    groups.append(current_group)
    return groups

def merge_intervals(L, eta):
    if not L:
        return []

    merged = [L[0]]

    for current in L[1:]:
        prev = merged[-1]

        a1, _ = prev[0]
        b1, _ = prev[-1]
        a2, _ = current[0]
        b2, _ = current[-1]

        gap = a2 - b1 - 1
        len1 = b1 - a1 + 1
        len2 = b2 - a2 + 1
        threshold = eta * (len1 * len2)

        if gap < threshold:
            # Merge by concatenating the lists
            merged[-1] = prev + current
        else:
            merged.append(current)

    return merged

#i################################################################################
# Main class
#i################################################################################

class AF_filtrations_analysis:

    def __init__(self, params_run):
        self.m_params_run = params_run

        self.m_is_AF_model = False
        ifpath = params_run.get_attr("m_ifpath")

        # old: intial code geared towards files from AFDB only
        #if ifpath is None or re.search("AF-", ifpath) is not None:
        #    self.m_is_AF_model = True

        # if we are here: consider this is a file whose B values are pLDDT values
        assert(ifpath is not None)
        self.m_is_AF_model = True

        # radii for arity
        if len(params_run.m_radii)==0:
            self.m_params_run.m_radii = [10]
        # quantiles
        if len(params_run.m_quantiles)==0:
            self.m_params_run.m_quantiles = [0.25, 0.75]

        # persistence values for find_peaks()
        # self.m_persistence_thresholds = [0.025, 0.05, 0.15]
        self.m_persistence_thresholds = [0.025, 0.05, 0.15]

        self.m_persistence_colors = ["violet", "blue", "green", "orange", "red"]

        #self.m_N = None # num points
        self.m_sequence = None  # aa sequence
        self.m_points = None    # coordinates
        self.m_arity_pairs = []

        self.m_pLDDT_pairs = None
        self.m_pLDDT_pairs_reindexed = None # used to run UF on a subset of a.a.

        self.m_Abstraqt_pairs = None  # [(index, Abstraqt_score), ...]
        self.m_abstraqt_pdb_path = None  # Path to generated Abstraqt PDB file

        self.m_figs_fpathTitle_pairs = []
        self.m_filtrations_result = None

        self.m_PDstats_pLDDT = None
        self.m_PDstats_arity = None
        self.m_PDstats_Abstraqt = None



    def get_N(self):
        assert(self.m_pLDDT_pairs is not None)
        return len(self.m_pLDDT_pairs)

    def set_persistence_thresholds(self, values):
        self.m_persistence_thresholds  = values

    def UF_null_model(self, N, values_range, model):
        if model == 'flat':
            #values = np.random.uniform(0, values_range, N)
            n = N
            values = UF_null_model.flat_model(values_range, N)
        elif model == 'stairs':
            #values = np.concatenate( (np.random.uniform(0, values_range/2-1, N), np.random.uniform(values_range/2, values_range, N)) )
            n = 2*N
            values = UF_null_model.stairs_model(values_range, N)
        else:
            sys.exit("Fictitious protein model unknown, exiting")

        tmp = [(i, -values[i]) for i in range(0, len(values))]
        self.m_pLDDT_pairs = sorted(tmp, key=lambda p: p[1])   # sort by increasing -pLDDT
        self.uf_scores(self.m_pLDDT_pairs, "pLDDT", False)


    # def get_pLDDT_values(self):
    #     assert(self.m_pLDDT_pairs is not None)
    #     return [p[1] for p in self.m_pLDDT_pairs]


    def prep_pairs_pLDDT(self):
        # 0. possibly select contiguous indices with values in the targetted pLDDT range
        # range passed: focus on the largest cc for that range of values
        if self.m_params_run.m_B_factor_range is not None:
            self.m_pLDDT_pairs = Intervals_tools.filter_uf_pLDDT_pairs(self.m_pLDDT_pairs, -self.m_params_run.m_B_factor_range[1], -self.m_params_run.m_B_factor_range[0])
            # imin = min
            self.m_pLDDT_pairs_reindexed = Intervals_tools.reindex_regularized_interval(self.m_pLDDT_pairs )

        if self.m_params_run.m_B_factor_range is None:
            return self.m_pLDDT_pairs
        else:
            return self.m_pLDDT_pairs_reindexed

    def generate_abstraqt_pdb(self):
        """Generate Abstraqt-scored PDB file and correlation figure.

        Both the scored PDB and the pLDDT-vs-Abstraqt correlation PDF are
        written to the output folder.

        Returns:
            Path to the generated Abstraqt PDB file, or None if generation failed.
        """
        input_pdb = self.m_params_run.get_ifpath()
        pdb_basename = os.path.basename(input_pdb)
        pdb_name = os.path.splitext(pdb_basename)[0]
        odpath = Path(self.m_params_run.get_odpath())
        output_pdb = odpath / f"{pdb_name}_abstraqt.pdb"
        # no correlation figure when per-entry files are disabled
        corr_out_fn = None if self.m_params_run.m_no_per_entry_files else odpath / f"{pdb_name}_abstraqt_corr.pdf"

        runner = AbstraqtRunner()
        if runner.run(input_pdb, output_pdb, corr_out_fn=corr_out_fn):
            self.m_abstraqt_pdb_path = str(output_pdb)
            self.m_params_run.write(f"Generated Abstraqt-scored PDB: {output_pdb}")

            if corr_out_fn is not None:
                self.m_params_run.write(f"Generated correlation figure: {corr_out_fn}")
            return str(output_pdb)
        else:
            self.m_params_run.write("Warning: Failed to generate Abstraqt-scored PDB")
            return None

    def prep_pairs_Abstraqt(self):
        """Prepare Abstraqt score pairs from the Abstraqt-scored PDB file.

        The Abstraqt scores are stored in the B-factor column of the PDB file.
        Returns pairs as [(index, Abstraqt_score), ...] where index is 0 to N-1.

        Returns:
            List of (index, Abstraqt_score) pairs sorted by increasing Abstraqt score,
            or None if Abstraqt PDB is not available.
        """
        if self.m_abstraqt_pdb_path is None:
            # Try to generate if not already done
            if self.generate_abstraqt_pdb() is None:
                return None

        # Load Abstraqt scores from the PDB file (scores are in B-factor column)
        pairs, _, _ = AF_toolbox.AF_PDB_loader_pLDDT_coords(self.m_abstraqt_pdb_path)
        if pairs == False:
            self.m_params_run.write("Warning: Failed to load Abstraqt scores from PDB")
            return None

        # pairs is [(index, bfactor), ...] where bfactor now contains Abstraqt score
        # Negate scores (like pLDDT) so UF processes from high to low reliability
        pairs_neg = [(p[0], -p[1]) for p in pairs]
        # Sort by increasing -Abstraqt score (i.e., decreasing reliability)
        self.m_Abstraqt_pairs = sorted(pairs_neg, key=lambda p: p[1])

        return self.m_Abstraqt_pairs

    def get_abstraqt_pdb_path(self):
        """Return the path to the generated Abstraqt PDB file."""
        return self.m_abstraqt_pdb_path



    # tag: pLDDT or Abstraqt
    # pLDDT: [ (index, -pLDDT) ]
    # Abstraqt: [ (index, score) ]
    def uf_scores(self, pairs, filetag, IDR_analysis):
        n = self.get_N()
        if n > 2000:
            print(f"n={n} > 2000: pvalue computation skipped.")
            # set the attributes filled by a regular run, with NaN placeholders
            nan_stats = PD_stats(np.nan, np.nan, np.nan)
            if filetag == "pLDDT":
                self.m_PDstats_pLDDT = nan_stats
            elif filetag == "Abstraqt":
                self.m_PDstats_Abstraqt = nan_stats
            if self.m_filtrations_result is not None:
                self.m_filtrations_result.set_numcc_max(np.nan, filetag)
                for pt in self.m_persistence_thresholds:
                    self.m_filtrations_result.record_persistent_maxima(Persistent_maximum_triple(pt, np.nan, np.nan), filetag)
            return
        scores = [p[1] for p in pairs]
        assert(-100 <= s <= 0 for s in scores) # negated to insert the top ones first

        # 1. Run UF and possible compute pvalue
        uf_wrapper = Union_find_wrapper_pval(n, self.m_params_run.m_pvalue_alpha, self.m_params_run.m_pvalue_cc_size, self.m_params_run.get_vbl())
        uf_wrapper.run_UF(pairs)


        if not self.m_params_run.m_no_per_entry_files:
            ofpath = self.m_params_run.get_ofpath(f"UF{filetag}-pvalues-scatter.pdf")
            uf_wrapper.scatter(ofpath)

        # 2. PD plot
        if self.m_params_run.m_dump_per_model:
            ofpath = self.m_params_run.get_ofpath(f"UFpd--{filetag}.pdf")
            title = f"Persistence diagram using {filetag}"
            uf_wrapper.plot_PD(ofpath, title, self.m_params_run.m_dump_per_model, view=False)
            self.m_figs_fpathTitle_pairs.append( (ofpath, title) )

        # 3. arity plot
        title = f"Union-Find using {filetag}"
        self.simplify_and_plot_uf_pairs(np.array(scores), np.array(uf_wrapper.get_num_ccs_seq()), uf_wrapper.get_cdf(), \
                                        f"{filetag}", "#connected components", "fraction of a.a.", title, filetag)

        # 4. entropy
        ofpath = None
        if self.m_params_run.m_dump_per_model:
            ofpath = self.m_params_run.get_ofpath("afstats-histo.png")

        # 5. AIUpred_analysis
        if self.m_params_run.m_AIU_pred and IDR_analysis and not self.m_params_run.m_no_per_entry_files:
            AIUPred_filtrations(self.m_sequence, self.m_params_run, uf_wrapper)
        if self.m_filtrations_result is not None:
            self.m_filtrations_result.set_numcc_max( uf_wrapper.get_max_num_ccs(), filetag)
        if filetag == "pLDDT":
            self.m_PDstats_pLDDT = uf_wrapper.get_PD().entropy(ofpath, self.m_params_run.get_vbl())
        elif filetag == "Abstraqt":
             self.m_PDstats_Abstraqt = uf_wrapper.get_PD().entropy(ofpath, self.m_params_run.get_vbl())

    # Here comes the analysis on numNN
    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    def range_tree_query(self, tree, query, radius):
        # Search for all points within a distance of 0.2 from the query point
        query = query.reshape(1,3)
        indices = tree.query_radius(query, r=radius)

        # Points within the specified radius
        result1_points = self.m_points[indices[0]]
        # print(f"Number of points found: {len(result_points)}")
        return len(indices[0])

    # arity needed to reach q% of the number of a.a.
    def CDF_inverse(self, unique_arities, cdf):
        n = cdf.shape[0]
        #cdf = np.cumsum(counts)
        #cdf = cdf / cdf[-1]  # Normalize the CDF
        arity_triples = []
        for q in self.m_params_run.m_quantiles:
            for i in range(0,n):
                if cdf[i]>q:
                    break
            arity_triples.append( Arity_triple_QAF(q, unique_arities[i], round(cdf[i],2)) )
        return arity_triples

    # plot 2 polylines (x_i, y_i) and (x_i, z_i)
    def simplify_and_plot_uf_pairs(self, x, y_num, z_cdf, xlabel, ylabel, zlabel, title, filetag, with_arity_sig_tags=False):
        # Plot the first polyline (x, y) on ax1
        # Create a figure and axis
        fig, ax1 = plt.subplots()
        ax1.plot(x, y_num, color='blue')# , label='Polyline (x, y)')
        ax1.set_xlabel(xlabel)
        ax1.set_ylabel(ylabel)
        ax1.tick_params(axis='y', labelcolor='blue')

        ## salient extrema on on the cc curve -- ax1
        for i in range(0, len(self.m_persistence_thresholds)):
            pers_value = int(self.m_persistence_thresholds[i] * self.get_N())
            # x_peaks,y_peaks = self.uf_find_persistent_peaks(x, y_num, pers_value)
            ps = PL_simplify_np(x, y_num, pers_value, self.m_params_run.get_vbl(), self.m_params_run.view())
            peaks = ps.simplify(None) # indices of the critical points
            num_loc_maxima = int((len(peaks)-1)/2)
            #print(self.m_persistence_thresholds[i], pers_value, num_loc_maxima)
            x_peaks = x[peaks]; y_peaks = y_num[peaks]

            # is this  a tall peak wrt n/4 for a random model ?
            pm_triple = Persistent_maximum_triple(self.m_persistence_thresholds[i], num_loc_maxima, np.max(np.array(y_peaks)))
            # nb: do not record when this function is called for the null model
            if self.m_filtrations_result is not None:
                self.m_filtrations_result.record_persistent_maxima( pm_triple, xlabel )

            ax1.scatter(x_peaks, y_peaks, color=self.m_persistence_colors[i])
            if  True: # i == len(self.m_persistence_thresholds)-1:
                offset = 0.015 * (ax1.get_ylim()[1] - ax1.get_ylim()[0])
                for j in range(0,len(x_peaks)):
                    jmod = j % 3; jsign = 1 if j%2==0 else -1
                    dy = offset * jmod * jsign
                    label = "%d,%d" % (x_peaks[j],y_peaks[j])
                    ax1.text(x_peaks[j], y_peaks[j]+dy, label, fontsize=5, ha='right', va='bottom', zorder=10)

        # Create a second y-axis sharing the same x-axis
        ax2 = ax1.twinx()

        # Plot the second polyline (x, z) on ax2
        ax2.plot(x, z_cdf, color='red')# , label='Polyline (x, z)')
        ax2.set_ylabel(zlabel)
        ax2.tick_params(axis='y', labelcolor='red')

        # arity signature: plot on the graph (quantile, arity, arity_proba)
        if with_arity_sig_tags:
            # [(0.25, 7, 0.43), (0.75, 13, 0.93)]
            tmp = self.m_filtrations_result.m_arity_triple_list
            xx = [p.m_triple[1] for p in tmp] # arities
            yy = [p.m_triple[2] for p in tmp] # probas associated with the arity

            ax2.scatter(xx, yy, color='red')
            xx_min, xx_max = ax2.get_xlim()
            yy_min, yy_max = ax2.get_ylim()


            for i in range(0, len(xx)):
                # ax2.axvline(x=xx[i], color='b', linestyle='--', color='red')
                ax2.plot([xx[i], xx[i]], [0, yy[i]], color="red", linestyle="--")

                # ax2.axhline(y=yy[i], color='b', linestyle='--', color='red')
                ax2.plot([xx[i], xx_max], [yy[i], yy[i]], color="red", linestyle="--")

                label = "%d,%.2f" % (xx[i], yy[i])
                ax2.text(xx[i], yy[i], label, fontsize=10, ha='right', va='bottom')

        plt.grid()
        plt.title(title)

        # Display the plot
        #plt.legend()
        #ofname = "%s-UFcc--%s.pdf" % (self.m_pdb_fname,filetag)
        #ofpath = "%s/%s" % (self.m_odir, ofname)
        ofpath = self.m_params_run.get_ofpath( ("UFcc--%s.pdf" % filetag) )

        if self.m_params_run.m_dump_per_model:
            plt.savefig(ofpath)
            if self.m_params_run.get_vbl():
                print("Dumped ",ofpath)
            self.m_figs_fpathTitle_pairs.append( (ofpath, title) )

        if self.m_params_run.view():
            plt.show()
        plt.close()

    def compute_arity_per_Calpha(self, radius):
        # Build a BallTree
        tree = BallTree(self.m_points, metric='euclidean')

        self.m_arity_pairs = [] # reset in case a different radius was used
        for i in range(0, self.get_N()):
            self.m_arity_pairs.append( (i, self.range_tree_query(tree, self.m_points[i], radius)) )

    # this analysis performs UF on the num of neighbors
    def uf_num_neighbors(self, radius):

        # 1. individual arities
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        num_nns = np.array( [ar[1] for ar in self.m_arity_pairs] )
        num_nns_min = min(num_nns)
        num_nns_max = max(num_nns)

        # plt.hist(data, bins=np.arange(min(data), max(data) + 2) - 0.5, edgecolor='black')
        plt.hist(num_nns, bins=np.arange(num_nns_min, num_nns_max + 2) - 0.5, edgecolor='black')
        title = "Histo. of the num of neighbors, r=%.2f" % radius
        plt.title(title)
        if self.m_params_run.view():
            plt.show()
        plt.close()

        # 2. compute unique arities
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        # Let us find all indices having a given number of neighbors
        # Then, add these into Union-Find
        self.m_unique_arities = np.array(sorted(list(set(num_nns))))
        msg = "num neighbors within %.2f ang. are " % radius
        if self.m_params_run.get_vbl():
            print(msg, self.m_unique_arities)

        # 3. UF
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        self.m_uf_wrapper_arity = Union_find_wrapper(self.get_N(), self.m_params_run.get_vbl())

        num_ccs_seq = []
        Ca_histo_count = []
        Ca_cdf = []
        Ca_cumsum = 0
        for arity in self.m_unique_arities:
            indices = np.where(num_nns == arity)[0]
            arities = [arity]*len(indices) # for UF
            Ca_cumsum += len(indices)      # list of cumulated sums

            Ca_histo_count.append(len(indices))
            Ca_cdf.append(Ca_cumsum)

            tmp = list(zip(indices, arities))
            self.m_uf_wrapper_arity.run_UF(tmp , batch_mode=True)

        # Convert to numpy to ease processing
        num_ccs_seq = np.array(num_ccs_seq)
        num_ccs_seq = np.array(self.m_uf_wrapper_arity.get_num_ccs_seq())

        #cdf = np.cumsum(counts)
        #cdf = cdf / cdf[-1]  # Normalize the CDF
        Ca_histo_count = np.array(Ca_histo_count)
        Ca_histo = Ca_histo_count/Ca_cumsum
        Ca_cdf = np.array(Ca_cdf)
        Ca_cdf = Ca_cdf / Ca_cdf[-1] # now the last entry is 1

        # arity signature
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        arity_triples = self.CDF_inverse(self.m_unique_arities, Ca_cdf)
        #self.m_filtrations_result = AF_filtrations_results(self.m_params_run.get_ifname(), radius, self.get_N(), self.m_unique_arities, Ca_histo_count, arity_triples, self.m_figs_fpathTitle_pairs)
        self.m_filtrations_result.set_arity_infos(radius, self.m_unique_arities, Ca_histo_count, arity_triples)
        self.m_filtrations_result.set_fig_pairs(self.m_figs_fpathTitle_pairs)

        self.m_filtrations_result.set_PDstats_arity(self.m_PDstats_arity)
        self.m_filtrations_result.set_numcc_max(max(num_ccs_seq), "arity")
        title = r"Union-Find using arity at $r=%.2f$" % radius
        filetag = "arity-r%.0f" % radius

        self.simplify_and_plot_uf_pairs(self.m_unique_arities, num_ccs_seq, Ca_cdf, "Arity", "#connected components", "fraction of a.a.", title, filetag, True)

        if self.m_params_run.m_dump_per_model:
            title = r"Persistence diagram using arity at $r=%.2f$" % radius
            PD_pts = np.array(self.m_uf_wrapper_arity.get_PD().get_points())
            filetag = "arity"
            ofpath = self.m_params_run.get_ofpath( f"UFpd--{filetag}.pdf" )
            # self.plot_PD(PD_pts, title, filetag)
            Persistence_diagram_mini.plot_PD(PD_pts, title, ofpath, self.m_params_run.m_dump_per_model, view=False)
            self.m_figs_fpathTitle_pairs.append( (ofpath, title) )

        # Final result
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        self.m_filtrations_result.update_plots(self.m_figs_fpathTitle_pairs)

    def arity_pLDDT_scatter_plot(self, radius):
        #ofname = "%s-arity-r%d-x-pLDDT.png" % (self.m_pdb_fname, radius)
        #ofpath = "%s/%s" % (self.m_odir, ofname)
        ofpath = self.m_params_run.get_ofpath( ("arity-r%d-x-pLDDT.png" % radius) )

        xx = [p[1] for p in self.m_arity_pairs]
        yy = [p[1] for p in self.m_pLDDT_pairs]
        r, p = scipy.stats.pearsonr(xx, yy)
        title = r"Arity at $r=%d$ x pLDDT. Pearson $r=%0.2f$" % (radius,r)

        plt.scatter(xx,yy); plt.xlabel("Arity"); plt.ylabel("pLDDT")
        plt.savefig(ofpath)
        plt.savefig(ofpath)
        plt.close()
        if self.m_params_run.get_vbl():
            print("Dumped ",ofpath)
        self.m_figs_fpathTitle_pairs.append( (ofpath, title) )


    def run(self):
        # skip empty input files (e.g. failed predictions)
        if os.path.getsize(self.m_params_run.get_ifpath()) == 0:
            print(f"Warning: empty file skipped: {self.m_params_run.get_ifpath()}")
            return False

        # loading the model
        pairs, self.m_points, self.m_sequence = AF_toolbox.AF_PDB_loader_pLDDT_coords(self.m_params_run.get_ifpath())
        msg = "=== Processing " + str(self.m_params_run.get_ifpath()) + str(self.m_params_run.get_ifname()) + ", #a.a. " + str(len(pairs))
        self.m_params_run.write(msg)
        #self.m_params_run.write(("\t B factor range is " + str(self.m_params_run.m_B_factor_range)))

        if pairs == False:
            return False

        pairs_neg = [(p[0], -p[1]) for p in pairs]
        self.m_pLDDT_pairs = sorted(pairs_neg, key=lambda p: p[1])   # sort by increasing -pLDDT

        # to store all results
        self.m_filtrations_result = AF_filtrations_results(self.m_params_run.get_ifname(), self.get_N())
        # run UF using the num of neighbors
        for r in self.m_params_run.m_radii:
            self.compute_arity_per_Calpha(r)

            # do not plot if this is not an AF model
            if self.m_params_run.m_dump_per_model and  self.m_is_AF_model:
                self.arity_pLDDT_scatter_plot(r)
            self.uf_num_neighbors(r)

        # If AF model, run UF by increasing -pLDDT
        if self.m_is_AF_model:
            pairs = self.prep_pairs_pLDDT()
            self.uf_scores(pairs, "pLDDT", True)
            self.m_filtrations_result.set_PDstats_pLDDT(self.m_PDstats_pLDDT)

            # Generate Abstraqt-scored PDB and run UF analysis on Abstraqt scores
            abstraqt_pairs = self.prep_pairs_Abstraqt()
            if abstraqt_pairs is not None:
                self.uf_scores(abstraqt_pairs, "Abstraqt", False)
                self.m_filtrations_result.set_PDstats_Abstraqt(self.m_PDstats_Abstraqt)
                self.m_filtrations_result.set_Abstraqt_score_stats(abstraqt_pairs)
            else:
                self.m_params_run.write("Warning: Skipping Abstraqt analysis (PDB generation failed)")

        # finalize report -- todo:fix gen-arity
        # print(self.m_figs_fpathTitle_pairs)
        caption = "%s; %d amino acids" % (re.sub("_", r"\_", self.m_params_run.getattr("m_ifname")), self.get_N())
        caption += ". Quantile-arity signature " + str(self.m_filtrations_result.m_arity_triple_list)
        caption = "pipo"
        tex_label = "fig:arity-analysis-%s" % self.m_params_run.get_ifname_ns()

        # NB: tex report generated in the directory containing the images
        # NB: when running on a directory, in general self.m_params_run.m_dump_per_model==False
        if len(self.m_figs_fpathTitle_pairs)>0:
            tex = SBL_pytools_latex.figs_in_tabular(caption, tex_label, self.m_figs_fpathTitle_pairs, 2, None, True)
        tex_fpath = self.m_params_run.get_ofpath("-figs.tex")

        if self.m_params_run.m_dump_per_model:
            fp = open(tex_fpath, "w")
            fp.write(tex); fp.close()

        if self.m_params_run.get_vbl():
            self.m_params_run.write("Dumped " + tex_fpath)


        # dump all statistics for that file
        if self.m_params_run.m_dump_per_model:
            # ofpath = "%s/%s-afstats.csv"  % (self.m_odir, self.m_pdb_fname)
            ofpath = self.m_params_run.get_ofpath("afstats.csv")

            fp = open(ofpath, "w")
            fp.write(self.m_filtrations_result.pretty_print_header())
            fp.write(self.m_filtrations_result.pretty_print_values())
            fp.close()
            self.m_params_run.write("Dumped " + ofpath)

        # pymol picture
        if self.m_params_run.m_dump_per_model:
            #pict_fname = "%s-struct.png" % self.m_pdb_fname
            #pict_fpath = "%s/%s" % (self.m_odir, pict_fname)
            pict_fpath = self.m_params_run.get_ofpath("struct.png")

            af_tag = True
            chains = None
            if self.m_pLDDT_pairs_reindexed is not None:
                indices = [p[0] for p in self.m_pLDDT_pairs]
                ofpaths = SBL_pymol_toolbox.pymol_render_many_bis([self.m_params_run.get_ifpath()],  self.m_params_run.get_odpath(), self.m_params_run.m_B_factor_range, indices, af_tag, chains, self.m_params_run.get_vbl())
            else:

                ofpaths = SBL_pymol_toolbox.pymol_render_many_bis([self.m_params_run.get_ifpath()],  self.m_params_run.get_odpath(), self.m_params_run.m_B_factor_range, None, af_tag, chains, self.m_params_run.get_vbl())


            if len(ofpaths)==1:
                self.m_params_run.write("Dumped " + ofpaths[0])
                print("Dumped", ofpaths[0])
                self.m_figs_fpathTitle_pairs.append( (ofpaths[0], "3D view") )

            else:
                self.m_params_run.write("Dumped " + ofpaths)

            if self.m_params_run.view():
                for p in ofpaths:
                    os.system( ("display %s" % p) )
            print("\n")
        return self.m_filtrations_result
