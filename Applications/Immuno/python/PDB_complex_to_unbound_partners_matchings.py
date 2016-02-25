import sys
import os
import subprocess
import shutil

# get an unbuffered stdout to cope with the unbuffered output of the
# c++ code
unbuffered_std_out = os.fdopen(sys.stdout.fileno(), 'w', 0)
sys.stdout.close()
sys.stdout = unbuffered_std_out

class PDB_complex_to_unbound_partners_matcher(object):
    """
    Given two PDB files and their respective selected chains, infer
      the matchings at the chain, residue and atom level. This is
      straightforward if there is one chain specified per PDB.
    If there are several, we assume that several chains in the complex
      can be matched to the same chain in the unbound version. This is
      motivated mostly by the cases when the receptor is an homodimer
      and one of the two chains has more missing atoms that the other.
    NB: the default occupancy policy is set to <all> because multiple 
      conformations do not matter for sequence alignment.
      see the SBL's doc (1 = All, 2 = forbidden, 3 = None, 4 = Max, 
      5 = min).
    """

    def __init__(self, bpfp, upfp, bc, uc, od=".", 
                 pdbxp=None, # enxp=None, ensmp=None, 
                 amfs="_atom_matchings.txt", 
                 rmfs="_residue_matchings.txt",
                 occ=1, mn1=1, mn2=1,
                 tod = "_tmp_matchings_dir",
                 cm={}, verb=False,
                 gos=-3, ges=-1):
        #
        self._bound_pdb_file_path = bpfp
        self._unbound_pdb_file_path = upfp
        self._bound_chains = bc
        self._unbound_chains = uc
        self._output_directory = od
        self._atom_matchings_file_suffix = amfs
        self._residue_matchings_file_suffix = rmfs
        self._occupancy_policy_index = occ
        self._model_number1 = mn1
        self._model_number2 = mn2
        self._tmp_out_dir = tod
        self._chain_matchings = cm
        self._base_dir = os.getcwd()
        self._verbose = verb
        #
        self._gap_open_score = gos
        self._gap_extend_score = ges
        #
        if pdbxp is None:
            self._pdb_sequence_alignment_executable_path = os.path.join(os.environ["SBL_BIN_DIR"],
                                                                        "align_PDB_sequences.exe")
        else:
            self._pdb_sequence_alignment_executable_path = pdbxp
        #
        # if enxp is None:
        #     self._emboss_needle_executable_path = os.path.join(os.environ["SBL_DIR"],
        #                                                        "Third_party_libraries/EMBOSS-6.6.0/emboss/needle")
        # else:
        #     self._emboss_needle_executable_path = enxp
        #
        # if ensmp is None:
        #     self._emboss_needle_scoring_matrix_path = os.path.join(os.environ["SBL_DIR"],
        #                                                            "Applications/Immuno/src/protein_sequence_alignment/data/id_matrix.txt")
        # else:
        #     self._emboss_needle_scoring_matrix_path = ensmp

        # DEBUG
        assert(os.path.isfile(self._pdb_sequence_alignment_executable_path))
        # assert(os.path.isfile(self._emboss_needle_executable_path))
        # assert(os.path.isfile(self._emboss_needle_scoring_matrix_path))

    def _get_unbound_pdb_id(self):
        fname = os.path.basename(self._unbound_pdb_file_path)
        return fname.replace(".pdb", "")

    def write_matchings_files(self):
        # The number of bound chains may be greater than the number of
        # unbound chains for homo-multimers with only one unbound
        # chain corresponding to all the bound ones
        assert(len(self._bound_chains) >= len(self._unbound_chains))
        try:
            # multiple bound chains corresponding to the same single
            # unbound chain
            if self._chain_matchings:
                for bound_chain in self._chain_matchings:
                    unbound_chain = self._chain_matchings[bound_chain]
                    prefix = "%s_%s_%s" % (self._get_unbound_pdb_id(), bound_chain,
                                            unbound_chain)
                    self._write_one_to_one_matchings(bound_chain, unbound_chain,
                                                     self._output_directory, prefix)
            # one bound chain corresponding to one unbound chain
            elif len(self._bound_chains) == 1:
                prefix = "%s_%s_%s" % (self._get_unbound_pdb_id(), self._bound_chains[0], 
                                        self._unbound_chains[0])
                self._write_one_to_one_matchings(self._bound_chains[0], self._unbound_chains[0],
                                                 self._output_directory, prefix)
            # All other cases where pairwise alignments are needed to
            # find out which bound chain corresponding to which
            # unbound chain
            else:
                self._write_best_matchings()
        except subprocess.CalledProcessError as e:
            sys.stderr.write("PDB_complex_to_unbound_partners_matcher::_write_best_matchings(): Exception raised < %s >\n\n" % e)

    # Matching between two chains
    def _write_one_to_one_matchings(self, bound_chain, unbound_chain, out_dir, prefix, cleanup=True):       
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)
        if not os.path.isdir(self._tmp_out_dir):
            os.mkdir(self._tmp_out_dir)
        # run external programs in the result directory
        os.chdir(self._tmp_out_dir)

        command = " ".join([self._pdb_sequence_alignment_executable_path, 
                            "-f", os.path.join(self._base_dir, self._bound_pdb_file_path),
                            "-f", os.path.join(self._base_dir, self._unbound_pdb_file_path),
                            "--load-chains", bound_chain, 
                            "--load-chains", unbound_chain, 
                            # "-x", os.path.join(self._base_dir, self._emboss_needle_executable_path),
                            # "--matrix", os.path.join(self._base_dir, self._emboss_needle_scoring_matrix_path),
                            "--output-dir-and-prefix", os.path.join(self._base_dir, out_dir, prefix),
                            "-p ", str(self._occupancy_policy_index),
                            "--model-number1", str(self._model_number1),
                            "--model-number2", str(self._model_number2),
                            "--gapopen", str(self._gap_open_score),
                            "--gapextend", str(self._gap_extend_score),
                            "-v" if self._verbose else ""])
        
        if self._verbose:
            print("PDB_complex_to_unbound_partners_matcher::_write_one_to_one_matchings(): Running < %s >\n\n" % command)
        try:
            subprocess.check_call(command, shell=True)
        except subprocess.CalledProcessError as e:
            os.chdir(self._base_dir)
            raise e
        if self._verbose:
            print("PDB_complex_to_unbound_partners_matcher::_write_one_to_one_matchings(): Done < %s >\n\n" % command)
        #
        os.chdir(self._base_dir)
        if cleanup:
            shutil.rmtree(self._tmp_out_dir)

    # Find the pairs of most similar (after alignment) bound and
    # unbound chains For now the algo is very naive: take the best
    # scoring pair iteratively until none are left.
    def _write_best_matchings(self):
        # which chains have already been matched
        used_complex_chains = set()
        if not os.path.isdir(self._tmp_out_dir):
            os.mkdir(self._tmp_out_dir)
        #
        # try all combinations of chains
        for bound_chain in self._bound_chains:
            match_props = {}
            for unbound_chain in self._unbound_chains:
                tmp_prefix = "%s_%s_%s" % (self._get_unbound_pdb_id(), bound_chain, unbound_chain)
                tmp_fprefix = os.path.join(self._tmp_out_dir, tmp_prefix)
                tmp_fpath = tmp_fprefix + self._atom_matchings_file_suffix

                self._write_one_to_one_matchings(bound_chain, unbound_chain, self._tmp_out_dir, tmp_prefix, False)

                # get the match_prop between the chains
                with open(tmp_fpath) as fh:
                    for line in fh:
                        if '# Residue sequence identity' in line:
                            match_prop = float(line.strip().split(" ")[4])
                            match_props[(match_prop, tmp_fpath)] = (bound_chain, unbound_chain)
                            break
            # keep, rename and move file with highest match_props
            match_props_sorted = sorted([(x, match_props[x]) for x in match_props], 
                                       key=lambda x: x[0][0], 
                                       reverse=True)
            # DEBUG
            assert(match_props_sorted)
            #
            for elt in match_props_sorted:
                current_bound_chain = elt[1][0]
                current_matching_path = elt[0][1]
                if current_bound_chain not in used_complex_chains:
                    used_complex_chains.add(current_bound_chain)
                    max_atom_fpath = current_matching_path
                    break

            max_residue_fpath = max_atom_fpath.replace("atom", "residue")
            
            atom_out_fpath = max_atom_fpath.replace(self._tmp_out_dir, self._output_directory)
            residue_out_fpath = max_residue_fpath.replace(self._tmp_out_dir, self._output_directory)
            os.rename(max_atom_fpath, atom_out_fpath)
            os.rename(max_residue_fpath, residue_out_fpath)

        shutil.rmtree(self._tmp_out_dir)

    @property
    def bound_pdb_file_path(self):
        return self._bound_pdb_file_path

    @property
    def unbound_pdb_file_path(self):
        return self._unbound_pdb_file_path

    @property
    def bound_chains(self):
        return self._bound_chains

    @property
    def unbound_chains(self):
        return self._unbound_chains

    @property
    def output_directory(self):
        return self._output_directory

    @property
    def atom_matchings_file_suffix(self):
        return self._atom_matchings_file_suffix

    @property
    def residue_matchings_file_suffix(self):
        return self._residue_matchings_file_suffix

    @property
    def occupancy_policy_index(self):
        return self._occupancy_policy_index

    @property
    def pdb_sequence_alignment_executable_path(self):
        return self._pdb_sequence_alignment_executable_path

    # @property
    # def emboss_needle_executable_path(self):
    #     return self._emboss_needle_executable_path

    # @property
    # def emboss_needle_scoring_matrix_path(self):
    #     return self._emboss_needle_scoring_matrix_path

    def __str__(self):
        ret = ["PDB_complex_to_unbound_partners_matcher:\n"]
        ret.append("  bound_pdb_file_path: %s\n" %                    self._bound_pdb_file_path)
        ret.append("  unbound_pdb_file_path: %s\n" %                  self._unbound_pdb_file_path)
        ret.append("  bound_chains: %s\n" %                           self._bound_chains)
        ret.append("  unbound_chains: %s\n" %                         self._unbound_chains)
        ret.append("  output_directory: %s\n" %                       self._output_directory)
        ret.append("  atom_matchings_file_suffix: %s\n" %             self._atom_matchings_file_suffix)
        ret.append("  residue_matchings_file_suffix: %s\n" %          self._residue_matchings_file_suffix)
        ret.append("  occupancy_policy_index: %s\n" %                 self._occupancy_policy_index)
        ret.append("  pdb_sequence_alignment_executable_path: %s\n" % self._pdb_sequence_alignment_executable_path)
        # ret.append("  emboss_needle_executable_path: %s\n" %          self._emboss_needle_executable_path)
        # ret.append("  emboss_needle_scoring_matrix_path: %s\n" %      self._emboss_needle_scoring_matrix_path)
        ret.append("  base_dir: %s\n" %                               self._base_dir)
        return "".join(ret)
