import statistics

from SBL.Union_find import *
from SBL.Union_find_null_model import *

class H0_H1_summary:
    def __init__(self, min_idx, max_idx, min_value, median_value, max_value, pvalue, pvalue_alpha):
        self.m_min_idx = min_idx # nb: in 0..n-1 => +1 for resid
        self.m_max_idx = max_idx
        self.m_size = max_idx - min_idx + 1

        self.m_min_value = min_value
        self.m_median_value = median_value
        self.m_max_value = max_value
        self.m_pvalue = pvalue
        self.m_tag = "H1" if self.m_pvalue < pvalue_alpha else "H0"

        self.m_extra_score = None  # eg for aiupred

    def set_extra_score(self, s):
        self.m_extra_score = s
    def get_resid_range_str(self):
        return f"{self.m_min_idx+1}-{self.m_max_idx+1}"

    def size(self):
        return self.m_size

    def get_str(self, extra_tag=None):
        msg = "%s (%d, %.2e); indices(add 1 for resid): %d %d; values: [%.2f,%.2f, %.2f]" % \
            (self.m_tag, self.m_size, self.m_pvalue, self.m_min_idx, self.m_max_idx, self.m_min_value, self.m_median_value, self.m_max_value)
        if self.m_extra_score is not None and extra_tag is not None:
            msg += "%s: %.2f" % (extra_tag, self.m_extra_score)
        return msg

class Union_find_wrapper_pval(Union_find_wrapper):

    def __init__(self, N, pvalue_alpha=0.05, pvalue_cc_size=10, verbose_level=0):
        super().__init__(N, verbose_level)

        self.m_pvalue_alpha               = pvalue_alpha
        self.m_cc_size_threshold_for_pval = pvalue_cc_size
        self.m_pvalues_for_cc = []
        self.m_H0_H1_summaries = []

    def get_cases(self, range, min_size):
        # cases H0
        cases_H0 = [r for r in self.m_H0_H1_summaries if r.m_tag == "H0" and r.m_size >= min_size and (range[0] < r.m_median_value <= range[1])]
        # idem with H1
        cases_H1 = [r for r in self.m_H0_H1_summaries if r.m_tag == "H1" and r.m_size >= min_size and (range[0] < r.m_median_value <= range[1])]

        return (cases_H0, cases_H1)

    def set_cc_size_threshold_for_pval(self, v):
        assert(v > 2) # arbitrary
        self.m_cc_size_threshold_for_pval = v

    @override
    def pvalue_calculation_for_dying_cc(self, dying_cc):
        if dying_cc is None:
            return

        min_idx = min(dying_cc); max_idx = max(dying_cc); dying_size = len(dying_cc)
        assert( dying_size == max_idx-min_idx+1 )
        dying_cc_shifted = [x-min_idx for x in dying_cc]

        dying_values = [ self.m_values[self.m_indices.index(x)] for x in dying_cc ]
        min_val = min(dying_values); max_val = max(dying_values); median_val = statistics.median(dying_values)

        pairs = list(zip(dying_cc_shifted, dying_values))
        pairs_sorted = sorted(pairs, key=lambda p: p[1])

        loc_uf_for_pval = Union_find_wrapper(dying_size)
        loc_uf_for_pval.run_UF(pairs_sorted)
        Ck_seq = loc_uf_for_pval.get_num_ccs_seq()
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)

        self.m_pvalues_for_cc.append( (dying_size, pval) )
        self.m_H0_H1_summaries.append( H0_H1_summary(min_idx, max_idx, min_val, median_val, max_val, pval, self.m_pvalue_alpha) )

    def pvalue_whole_sequence(self):
        nn = self.get_N()
        Ck_seq = self.get_num_ccs_seq()
        pval = UF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        min_idx = 0; max_idx = nn-1;
        min_val = min(self.m_values); max_val = max(self.m_values);  median_val = statistics.median(self.m_values)

        self.m_pvalues_for_cc.append( (nn, pval) )
        self.m_H0_H1_summaries.append( H0_H1_summary(min_idx, max_idx, min_val, median_val, max_val, pval, self.m_pvalue_alpha) )

        H0_cases = [r for r in self.m_H0_H1_summaries if r.m_tag == "H0" and r.m_size >= self.m_cc_size_threshold_for_pval]
        H1_cases = [r for r in self.m_H0_H1_summaries if r.m_tag == "H1" and r.m_size >= self.m_cc_size_threshold_for_pval]

        # if self.m_verbose_level>0:
        #     msg = f"+++UF with pvalue: calculation with parameters cc size={self.m_cc_size_threshold_for_pval} and threhsold={self.m_pvalue_alpha}"
        #     print(msg)
        #     for rec in H0_cases:
        #             print( rec.get_str() )
        # print(f"Counting cases: H0: {len(H0_cases)}; H1: {len(H1_cases)}; Total: {len(H0_cases)+len(H1_cases)}" + "\n")

    def scatter(self, ofpath):
        plt.figure(figsize=(6, 6))
        plt.scatter([x[0] for x in self.m_pvalues_for_cc],
                    [x[1] for x in self.m_pvalues_for_cc], s=10)

        plt.axhline(y=0.05, color='r', linestyle='--', label='y = 0.05')
        plt.axvline(x=self.m_cc_size_threshold_for_pval, color='b', linestyle='-', label= f"x={self.m_cc_size_threshold_for_pval}")

        plt.xlabel("C.C. size")
        plt.ylabel("pvalue")
        plt.title("Connected component size x pvalue")
        plt.legend()

        plt.savefig(ofpath)
        if self.m_verbose_level>0:
            print("Dumped ",ofpath)
        plt.savefig(re.sub(r".pdf", ".png", ofpath))
        if self.m_verbose_level>0:
            print("Dumped ", re.sub(r".pdf", ".png", ofpath))
        plt.close()
