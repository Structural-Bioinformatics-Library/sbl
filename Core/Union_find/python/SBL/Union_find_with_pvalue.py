
from SBL.Union_find import *
from SBL.Union_find_null_model import *

class Union_find_wrapper_pval(Union_find_wrapper):

    def __init__(self, N):
        super().__init__(N)
        self.m_N_threshold = 10

    def pvalue_calculation_for_dying_cc(self, index, indices, values):
        # point will merge 2 ccs: record the one that will die
        cc_left = self.m_uf_ds.get_cc_of(index-1)
        birth_left = self.m_uf_ds.get_cc_global_min(cc_left)

        cc_right = self.m_uf_ds.get_cc_of(index+1)
        birth_right = self.m_uf_ds.get_cc_global_min(cc_right)

        # the most recent one dies
        dying_cc = set(cc_left if birth_left > birth_right else cc_right)
        dying_num  = len(dying_cc)

        if len(dying_cc) < self.m_N_threshold:
            return -1

        # we collect the indices in the cc
        indices_upto = []
        values_upto = []

        for i in range( indices.index(index) ):
            idx = indices[i]; val = values[i]
            if idx in dying_cc:
                indices_upto.append(idx)
                values_upto.append(val)
        assert(len(indices_upto) == len(dying_cc))
        min_idx = min(indices_upto); max_idx = max(indices_upto)
        min_val = min(values_upto); max_val = max(values_upto)
        assert(max_idx - min_idx+1 == len(indices_upto)) # since we have a connected sequence
        indices_upto = [idx-min_idx for idx in indices_upto]

        loc_uf_for_pval = Union_find_wrapper(dying_num)
        loc_uf_for_pval.run_UF( list(zip(indices_upto, values_upto)) )
        Ck_seq = loc_uf_for_pval.get_num_ccs_seq()
        #print(Ck_seq)
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        msg = "pvalue for %d residues in %d-%d with values in range [%.2f,%.2f] is %.3f (%f)" \
            % (len(indices_upto), min_idx, max_idx, min_val, max_val, pval, pval)
        print(msg)
        return pval
