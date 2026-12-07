
import numpy as np
import matplotlib.pyplot as plt
import statistics
from matplotlib.ticker import MaxNLocator

from aiupred import AIUPred

# AIUPred interface
# i ##############################################################################
class AIUPred_integration:
    def __init__(self, sequence: str, threshold: float = 0.5, verbose=False):
        self.m_sequence = sequence.strip().upper()
        self.m_threshold = threshold
        self.m_verbose = verbose

        self.m_predictor = AIUPred()

        self.m_scores = self.m_predictor.predict_disorder(sequence)
        self.m_is_disordered_mask = [float(s) >= self.m_threshold for s in self.m_scores]

        if self.m_verbose:
            for i, (aa, score, dis) in enumerate(zip(self.m_sequence, self.m_scores, self.m_is_disordered_mask), start=1):
                state = "DISORDERED" if dis else "ORDERED"
                print(f"{i:4d} {aa}  {float(score):.4f}  {state}")

    def get_median_score(self):
        return statistics.median( self.m_scores )

    def plot_disorder_profile(self):
        """
        Plot disorder profile.
        """

        # convert to float (in case it's a tensor/np type)
        # scores = [float(s) for s in scores]
        # is_disordered_mask disorder mask
        #is_disordered_mask = [1 if s >= threshold else 0 for s in scores]
        neg_is_disordered_mask = [-b for b in self.m_is_disordered_mask]

        x = list(range(len(self.m_sequence)))
        labels = list(self.m_sequence)

        plt.figure()

        # positive: disorder scores
        plt.plot(x, self.m_scores)

        # negative: is_disordered_mask disorder
        plt.plot(x, neg_is_disordered_mask)

        # axis formatting
        plt.xticks(x, labels, rotation=90)
        plt.xlabel("Sequence")
        ylabel = "Top: disorder score / Bottom: 01 mask wrt threshold"
        plt.ylabel(ylabel)

        # reference lines
        plt.axhline(0)
        plt.axhline(self.m_threshold)

        title = f"Disorder Profile for {len(self.m_sequence)} a.a."
        plt.title(title)

        plt.tight_layout()
        plt.show()

    @staticmethod
    def AIUPred_integration_test():
        threshold=0.5
        sequence = "MEEPQSDPSVEPPLSQETFSDLWKLL"
        pred = AIUPred_integration(sequence, threshold)
        pred.plot_disorder_profile()


# Using it in AF_filtrations
#i################################################################################
class AIUPred_filtrations:
    def __init__(self, sequence, params_run, uf_wrapper):
        self.m_sequence = sequence
        self.m_params_run = params_run
        self.analysis(uf_wrapper, params_run)

    def analysis(self, uf_wrapper, params_run):
        def print_aligned(label, a1, b1, width):
            tmp = self.m_params_run.get_vbl()
            self.m_params_run.write( f"{label:<{width}}: {a1:>2} {b1:>2}" )

        # for each plddt range: cases in H0 and cases in H1
        titles_short = ["Very high","High", "Low", "Very low"]
        titles_long  = ["Very high pLDDT - 90-100", "High pLDDT - 70-90", "Low pLDDT - 50-70", "Very low pLDDT - 0-50"]

        H0H1_very_high = uf_wrapper.get_cases([-100, -90], self.m_params_run.m_pvalue_cc_size); label1="Very high"
        H0H1_high = uf_wrapper.get_cases([-90, -70], self.m_params_run.m_pvalue_cc_size); label2="High"
        H0H1_low = uf_wrapper.get_cases([-70, -50], self.m_params_run.m_pvalue_cc_size); label3="Low"
        H0H1_very_low = uf_wrapper.get_cases([-50, 0], self.m_params_run.m_pvalue_cc_size); label4="Very low"
        H0H1 = [H0H1_very_high, H0H1_high, H0H1_low, H0H1_very_low]

        # if self.m_params_run.get_vbl():
        #     width = 30  # adjust for longest label
        #     print_aligned("AIUPred_analysis/Very high: ", len(H0H1_very_high[0]), len(H0H1_very_high[1]), width)
        #     print_aligned("AIUPred_analysis/High: ", len(H0H1_high[0]), len(H0H1_high[1]), width)
        #     print_aligned("AIUPred_analysis/Low: ", len(H0H1_low[0]), len(H0H1_low[1]), width)
        #     print_aligned("AIUPred_analysis/Very low: ", len(H0H1_very_low[0]), len(H0H1_very_low[1]), width)

        # Computing the AIUPred scores for each pLDDT bucket
        pairs_of_scores = []
        scores_H0_all = []; scores_H1_all = []

        text = ""
        for i in range(0,4):
            (H0_regions, H1_regions) = H0H1[i]
            text += f"Processing group {titles_short[i]} with H0:{len(H0_regions)} and H1:{len(H1_regions)} cases" + "\n"

            # NB: s = "123456789",  s[0:2] == '12'
            scores_H0 = []
            for c in H0_regions:
                seq = self.m_sequence[ c.m_min_idx :  c.m_max_idx+1 ] # start and past-the-end
                pred = AIUPred_integration( seq )
                s = float(pred.get_median_score()); c.set_extra_score(s)
                scores_H0.append(s); scores_H0_all.append(s)
                # pred.plot_disorder_profile()
                text += c.get_str(" AIUPred-score") + "\n"

            scores_H1 = []
            for c in H1_regions:
                seq = self.m_sequence[ c.m_min_idx :  c.m_max_idx+1 ] # start and past-the-end
                pred = AIUPred_integration( seq )
                s = float(pred.get_median_score()); c.set_extra_score(s)
                scores_H1.append(s); scores_H1_all.append(s)
                text += c.get_str("AIUPred-score") + "\n"
            #print("checking scores ", scores_H0, scores_H1)
            pairs_of_scores.append( (scores_H0, scores_H1) )

        ofpath = self.m_params_run.get_ofpath( "-AIUPred.txt" )
        fp = open(ofpath, "w"); fp.write(text); fp.close()
        self.m_params_run.write(  f"Dumped {ofpath}" )
        if  self.m_params_run.get_vbl()>1:
            print(text)

        # Global overlaid histogram
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        #plt.hist(scores_H0_all, bins=30, alpha=0.5, color='blue', label='H0')
        #plt.hist(scores_H1_all, bins=30, alpha=0.5, color='red', label='H1')
        plt.hist([scores_H0_all, scores_H1_all], bins=30, alpha=0.5, color=['blue', 'red'], label=['H0', 'H1'])

        plt.xlabel("Median AIUpred score on the connected component")
        count = len(scores_H0_all)+len(scores_H1_all)
        plt.ylabel(f"# regions with #a.a. >= {self.m_params_run.m_pvalue_cc_size}. Total: {count}")

        plt.legend()
        ofpath = self.m_params_run.get_ofpath(f"AIUPred-all.pdf")
        plt.savefig(ofpath)
        self.m_params_run.write(  f"Dumped {ofpath}" )
        if self.m_params_run.view():
            plt.show()
        plt.close()

        # Quadrige/polyptych plot of the four overlaid histograms
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        fig, axes = plt.subplots(2, 2, figsize=(10, 8))
        for i, (x, y) in enumerate(pairs_of_scores):
            ax = axes[i // 2, i % 2]

            # Use same bins for both series in this subplot
            # bins = np.linspace(min(x.min(), y.min()), max(x.max(), y.max()), 30)
            bins = np.linspace(0, 1, 30)

            ax.hist(x, bins=bins, alpha=0.5, color='blue', label='H0')
            ax.hist(y, bins=bins, alpha=0.5, color='red', label='H1')

            # ax.set_title(f'H{i+1}')
            ax.set_title(f'{titles_long[i]}')
            ax.legend()

            # Axis labels
            ax.set_xlabel("Median AIUpred score on the connected component")
            count = len(x)+len(y)
            ax.set_ylabel(f"# regions with #a.a. >= {self.m_params_run.m_pvalue_cc_size}. Total: {count}")

            # force int tick
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))

        plt.tight_layout()

        # dump fig
        ofpath = self.m_params_run.get_ofpath(f"AIUPred-polyptych.pdf")
        plt.savefig(ofpath)
        self.m_params_run.write(  f"Dumped {ofpath}" )
        if self.m_params_run.view():
            plt.show()
        plt.close()
