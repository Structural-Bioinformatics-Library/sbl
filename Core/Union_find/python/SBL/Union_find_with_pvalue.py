
from SBL.Union_find import *
from SBL.Union_find_null_model import *

class Union_find_wrapper_pval(Union_find_wrapper):

    def __init__(self, N, pvalue_alpha):
        super().__init__(N)
        self.m_cc_size_threshold = 20
        self.m_pvalues_for_cc = []
        self.m_pvalues_for_cc_indices_values = []
        self.m_pvalue_alpha = pvalue_alpha

    def pvalue_calculation_for_dying_cc(self, dying_cc, index, indices, values):
        if dying_cc is None:
            return

        min_idx = min(dying_cc); max_idx = max(dying_cc); dying_size = len(dying_cc)
        dying_cc_shifted = [x-min_idx for x in dying_cc]

        dying_values = [ values[indices.index(x)] for x in dying_cc ]
        min_val = min(dying_values); max_val = max(dying_values)

        pairs = list(zip(dying_cc_shifted, dying_values))
        pairs_sorted = sorted(pairs, key=lambda p: p[1])

        loc_uf_for_pval = Union_find_wrapper(dying_size)
        loc_uf_for_pval.run_UF(pairs_sorted)
        Ck_seq = loc_uf_for_pval.get_num_ccs_seq()
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        # msg = "(%d, %.2e); residues: %d-%d; Urange: [%.2f,%.2f]" % (dying_size, pval, min_idx, max_idx, min_val, max_val); print(msg)

        self.m_pvalues_for_cc.append( (dying_size, pval) )
        self.m_pvalues_for_cc_indices_values.append( (min_idx, max_idx, min_val, max_val) )

    def pvalue_whole_sequence(self):
        nn = self.get_N()
        Ck_seq = self.get_num_ccs_seq()
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        min_idx = 0; max_idx = nn-1; min_val =0; max_val = 0

        self.m_pvalues_for_cc.append( (nn, pval) )
        self.m_pvalues_for_cc_indices_values.append( (min_idx, max_idx, min_val, max_val) )

        for i in range(0, len(self.m_pvalues_for_cc)):
            nn,pval = self.m_pvalues_for_cc[i]
            min_idx, max_idx, min_val, max_val = self.m_pvalues_for_cc_indices_values[i]

            H = "H0" if pval>self.m_pvalue_alpha else "H1"
            if nn>= self.m_cc_size_threshold:
                # msg = "%s, (%d, %.2e)" % (H, nn, pval)
                msg = "%s (%d, %.2e); indices(add 1 for resid): %d %d; Urange: [%.2f,%.2f]" % (H, nn, pval, min_idx, max_idx, min_val, max_val)

                print(msg)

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
