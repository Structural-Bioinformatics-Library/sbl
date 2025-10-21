
from SBL.Union_find import *
from SBL.Union_find_null_model import *

class Union_find_wrapper_pval(Union_find_wrapper):

    def __init__(self, N):
        super().__init__(N)
        self.m_N_threshold = 2
        self.m_pvalues_for_cc = []

    def pvalue_calculation_for_dying_cc(self, index, indices, values):
        # point will merge 2 ccs: record the one that will die
        cc_left = None
        birth_left = None
        if index>0 and self.m_uf_ds.exists(index-1):
            cc_left = self.m_uf_ds.get_cc_of(index-1)
            birth_left = self.m_uf_ds.get_cc_global_min(cc_left)

        cc_right = None
        birth_right = None
        if index<self.m_N-1 and self.m_uf_ds.exists(index+1):
            cc_right = self.m_uf_ds.get_cc_of(index+1)
            birth_right = self.m_uf_ds.get_cc_global_min(cc_right)

        # the most recent one dies
        if cc_left is not None and cc_right is not None:
            dying_cc = set(cc_left if birth_left > birth_right else cc_right)
        # the following was also testing the non dying cc: of possible interest to study every connected
        # region even if not defining a point of the PD
        # elif cc_left is not None:
        #     dying_cc = set(cc_left)
        # elif cc_right is not None:
        #     dying_cc = set(cc_right)
        # else:
        #     return
        else:
            return

        if len(dying_cc) < self.m_N_threshold:
            return

        # we collect the indices in the cc
        dying_num  = len(dying_cc)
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
        msg = "(%d, %.2e); residues: %d-%d; Urange: [%.2f,%.2f]" % (len(indices_upto), pval, min_idx, max_idx, min_val, max_val); print(msg)

        self.m_pvalues_for_cc.append( (max_idx - min_idx+1, pval) )

    def pvalue_whole_sequence(self):
        nn = self.get_N()
        Ck_seq = self.get_num_ccs_seq()
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        min_idx = 0; max_idx = -1; min_val =0; max_val = 0
        # msg = "(%d, %.3e); residues: %d-%d; Urange: [%.2e,%.2e]" % (nn, pval, min_idx, max_idx, min_val, max_val); print(msg)
        msg = "(%d, %.3e); residues: 1-%d" % (nn, pval, nn); print(msg)

        self.m_pvalues_for_cc.append( (nn, pval) )


    def scatter(self, ofpath):
        plt.figure(figsize=(6, 6))
        plt.scatter([x[0] for x in self.m_pvalues_for_cc],
                    [x[1] for x in self.m_pvalues_for_cc], s=10)

        plt.axhline(y=0.05, color='r', linestyle='--', label='y = 0.05')
        plt.axvline(x=20, color='b', linestyle='-', label='x = 20')

        plt.xlabel("C.C. size")
        plt.ylabel("pvalue")
        plt.title("Connected component size x pvalue")
        plt.legend()

        plt.savefig(ofpath)
        print("Dumped ",ofpath)
        plt.savefig(re.sub(r".pdf", ".png", ofpath))
        print("Dumped ", re.sub(r".pdf", ".png", ofpath))
        plt.close()
