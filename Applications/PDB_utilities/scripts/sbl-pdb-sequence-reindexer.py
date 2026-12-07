#!/usr/bin/env python3
# -W ignore
# adapted from https://gist.github.com/andersx/6354971#file-align-py

import sys
import argparse
import os.path
import pdb
import re
import warnings

from Bio.PDB import PDBParser, PDBIO, is_aa
from Bio.Align import PairwiseAligner
from copy import deepcopy



from SBL.SBL_PDB_toolbox2 import *

def reindex_chain_from_alignment(ref_chain, target_chain, target_threshold, standard_only=True):
    """
    Reindex target_chain in place using residue IDs from ref_chain,
    based on global sequence alignment.
    """
    ref_residues = get_polymer_residues(ref_chain, standard_only)
    target_residues = get_polymer_residues(target_chain, standard_only)

    ref_seq = "".join(residue_one_letter(r) for r in ref_residues)
    target_seq = "".join(residue_one_letter(r) for r in target_residues)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(ref_seq, target_seq)[0]

    # make sure the alignment is ok
    #stats = alignment_statistics(ref_seq, target_seq, alignment)
    stats = alignment_statistics_target_focused(ref_seq, target_seq, alignment)
    print("\n=== Alignment sanify check", str(stats)); print("===\n")

    print("===Format\n")
    #print(format_alignment_text(ref_seq, target_seq, alignment, width=80))  # entire alignment
    print(format_target_alignment(ref_seq, target_seq, alignment, width=80)) # target region
    print("===Done\n")

    if stats["target_identity_aligned"] < target_threshold:
        print(f"{stats["target_identity_aligned"]} < {target_threshold}")
        raise ValueError("Sequence identity too low")

    # nb: no control on ref_coverage: stats["ref_coverage"] < target_threshold
    if stats["target_coverage"] < target_threshold:
        msg = f"Target coverage too low: target_coverage:{stats["target_coverage"]}"
        raise ValueError(msg)
    #if abs(stats["length_difference"]) > 5:
    #    raise ValueError("Large chain length difference")


    mapping = {}
    ref_blocks, target_blocks = alignment.aligned

    for (ref_start, ref_end), (target_start, target_end) in zip(ref_blocks, target_blocks):
        for ref_i, target_i in zip(
            range(ref_start, ref_end),
            range(target_start, target_end),
        ):
            ref_res = ref_residues[ref_i]
            target_res = target_residues[target_i]
            mapping[target_res.id] = ref_res.id

    # Detach first to avoid collisions during renumbering
    all_residues = list(target_chain)

    for residue in all_residues:
        target_chain.detach_child(residue.id)

    for residue in all_residues:
        if residue.id in mapping:
            residue.id = mapping[residue.id]
        target_chain.add(residue)

    return mapping, alignment




def reindex_structure(reference_filename,  target_filename,  chains_ref, chains_target, threshold):

    """
     Reindex residue IDs in target_filename using residue IDs from reference_filename.

     Parameters
     ----------
      reference_filename : str
            PDB or mmCIF file providing the reference numbering.
        target_filename : str
            PDB or mmCIF file to be renumbered.
        chain_ids : list[str] or None
            Chains to process. If None, process chains common to both structures.
        reference_model_id : int
            Model index in the reference structure.
        target_model_id : int
            Model index in the target structure.
        standard_only : bool
            If True, align only standard amino acids.

        Returns
        -------
        results : dict
            Dictionary indexed by chain ID, containing mapping and alignment.
     """

    # ref params: could be changed
    reference_model_id=0
    target_model_id=0
    standard_only=True

    ref_structure =    SBL_PDB_toolbox_base.get_structure(reference_filename, "reference")
    target_structure = SBL_PDB_toolbox_base.get_structure(target_filename, "target")

    ref_model = ref_structure[reference_model_id]
    target_model = target_structure[target_model_id]

    # if chain_ids is None:
    #     ref_chains = {chain.id for chain in ref_model}
    #     target_chains = {chain.id for chain in target_model}
    #     chain_ids = sorted(ref_chains & target_chains)

    results = {}

    for (chain_ref,chain_target) in zip(chains_ref, chains_target):
        if chain_ref not in ref_model:
            raise KeyError(f"Chain {chain_ref} not found in reference structure")
        if chain_target not in target_model:
            raise KeyError(f"Chain {chain_target} not found in target structure")

        mapping, alignment = reindex_chain_from_alignment(ref_model[chain_ref], target_model[chain_target], threshold, standard_only=standard_only)

        results[ ''.join( [chain_ref, chain_target] ) ] = {
            "n_mapped": len(mapping),
            "mapping": mapping,
            "alignment": alignment,
        }


    #output_filename = re.sub(r'(\.[A-Za-z0-9]{3})$', r'-reindexed\1', target_filename)
    pdbid = os.path.splitext(os.path.basename(reference_filename))[0].lower()    # Reference PDBID (filename without extension, lower case)
    chain_label = "".join(c.upper() for c in chains_ref)     # Chain label(s) in upper case
    suffix = f"-reindexedto-{pdbid}{chain_label}"
    output_filename = re.sub(    r'(\.[A-Za-z0-9]+)$',    rf'{suffix}\1',    target_filename)

    SBL_PDB_toolbox_base.write_structure(target_structure, output_filename)
    print(f"Dumped {output_filename}")
    return results

# Interface
#i################################################################################
class PDB_sequence_reindexer:
    """
    Programe to reindex the residues of one chain, using an alignment with a reference structure.
    Exple:  use the source 6vyb.pdb/A to re-index C2--260629-RBD-C2-AF3.cif/chain A:
    sbl-pdb-sequence-reindexer.py -f 6vyb.pdb C2--260629-RBD-C2-AF3.cif -c A A

    Rewrites the entire PDB/cif file, including
    all models / all chains / all residues / all atoms / all metadata that Biopython has retained,
    with the only modification being that you changed the Residue.id of one chain.
    """

    def __init__(self, options):
        self.m_options = options

        # make sure we have 2 chains and 2 files
        assert(len(self.m_options.fnames) == 2)
        assert(len(self.m_options.chains) == 2)

        chains_ref    = list(self.m_options.chains[0])
        chains_target = list(self.m_options.chains[1])
        assert(len(chains_ref) == len(chains_target))

        print(f"=== Reindexing: Source/chain: {self.m_options.fnames[0]}/{self.m_options.chains[0]} Target:chain: {self.m_options.fnames[1]}/{self.m_options.chains[1]}")
        reindex_structure(self.m_options.fnames[0], self.m_options.fnames[1], chains_ref, chains_target, self.m_options.threshold)



# Main
#i################################################################################
#parser = argparse.ArgumentParser(description='My parser')
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", default=[], help="Files: source and target to be reindexed")
parser.add_argument("-c","--chains", nargs='+', dest="chains", default=[], help="Chains in ref and target structure, eg AB EF i.e. A with E and B with F")

parser.add_argument("-t", type=float, default=0.85, dest="threshold", help="Threshold for identity")

#parser.add_argument("--range", nargs='+', type=int, dest="resid_range", help="Range of resids to use")
#parser.add_argument("--asel", nargs='+', dest="atoms_selection", default=["N", "CA", "C"], help="Names of backbone atoms used in the selection")
#parser.add_argument("-a", "--ali", nargs='+', dest="ali", help="Alignment type: s:seq S:struct")
#parser.add_argument("--output-dir", dest="output_dir", help="Output directory -- created from options if void")

options = parser.parse_args()
ali = PDB_sequence_reindexer(options)
