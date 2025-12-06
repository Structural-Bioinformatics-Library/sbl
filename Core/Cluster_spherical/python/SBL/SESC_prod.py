import glob
import numpy as np
import sys
import pdb
import statistics

from SBL.PALSE import *
from SBL.SBL_pytools import *

"""
def glob_analysis(dpath):
def tex_report(dpath, pattern):

def eta_to_scatter(etas, ratios, params_int, title, ofpath):
def eta_to_stacked_barplot(etas, xml_data_list, params_int, title, ofpath):
def plot_eva_four_curves(etas,y1,y2,yy1,yy2, params_int, title, ofpath):
"""

class SESC_prod:

# <Distance-exact-bfgs>0.0007304069556512021</Distance-exact-bfgs>
# <Distance-exact-PM>0.8890535905515531</Distance-exact-PM>

    # @staticmethod
    # def glob_analysis(dpath):
    #     where = "%s/*.xml" % dpath
    #     files = glob.glob(where)
    #     print("Num xml files is ", len(files))

    #     database = PALSE_xml_DB()
    #     database.load_from_files(files)
    #     n = [x[0] for x in database.get_all_data_values_from_database("n", float)]
    #     ratios_values = [x[0] for x in database.get_all_data_values_from_database("Ratio-values-exact-bfgs", float)]
    #     print("Ratio-values-exact-bfgs", min(ratios_values), statistics.median(ratios_values), max(ratios_values))
    #     ratios_times = [x[0] for x in database.get_all_data_values_from_database("Ratio-time-exact-bfgs", float)]
    #     print("Ratio-times-exact-bfgs", min(ratios_times), statistics.median(ratios_times), max(ratios_times))
    #     times_exact =  [x[0] for x in database.get_all_data_values_from_database("Exact-time", float)]
    #     times_bfgs  =  [x[0] for x in database.get_all_data_values_from_database("BFGS-time", float)]
    #     print("Times exact ", min(times_exact), statistics.median(times_exact), max(times_exact))
    #     print("Times BFGS ", min(times_bfgs), statistics.median(times_bfgs), max(times_bfgs))
    #     print("Num values for time=f(num samples)",len(n))
    #     plt.scatter(n, times_exact, color='blue', marker='o')  # marker can be 'o', 'x', etc.
    #     plt.scatter(n, times_bfgs, color='red', marker='x')  # marker can be 'o', 'x', etc.
    #     plt.xlabel('n')
    #     plt.ylabel('time (s)')
    #     plt.title('Blue: ExactSolver; red: BFGS')
    #     plt.show()

    # ^ : start of string
    # (.*?) : non-greedy capture of any characters
    # (?=-SC) : lookahead that ensures -SC follows immediately
    @staticmethod
    def figcaption(basename):
        # match = re.search(r"^(.*?)(?=-SC)(.*).png", basename)
        match1 = re.match(r"^(.*?)\-SC\-(.*).png$", basename)
        if match1:
            model = match1.group(1)
            plot = match1.group(2)
            msg = "Dataset " + model + ": "
            if plot == "values-R2-function-of-eta":
                msg += r"dual plot $\Feta$ and R2"
            elif plot == "stacked-barplot":
                msg += "step types in trajectory"
            elif plot == "time-ratios":
                msg = "Ratio " + r"$\timeexact / \timebfgs$"
            elif plot == "dist-comparisons":
                msg = "Distance between points"
            elif plot == "mean-SESC-outlier-cost":
                msg = "Mean SESC outlier cost"
            elif plot == "mean-COM-outlier-cost":
                msg = "Mean COM outlier cost"
            elif plot == "outlier-num-ratio":
                msg = "Outliers: num(COM)/num(SESC)"
            return msg
        # basename = "iris-4D-sescmu1dot00-sesceta0dot90-projection-plot"
        elif re.search("projection-plot.png$", basename):
            # matches = re.findall(r"(.*)(sesc(?:mu|eta)\d+dot\d+)", basename)
            # nb: (?: ) => non capturing
            matches = re.findall(r"sesc(?:mu|eta)(\d+dot\d+)", basename)
            values = [float(m.replace("dot", ".")) for m in matches] # (mu, eta)

            name = re.findall(r"(.*)-sescmu", basename)[0]
            msg = "Projection plot " + name + fr", $\eta={values[1]}$"
            return msg
        else:
            print("failed ",basename)
            return basename



    @staticmethod
    def eta_to_scatter(etas, values, params_int, xlabel, ylabel, title, ofpath):
        # Sort by eta (if not already sorted)
        etas, values = zip(*sorted(zip(etas, values)))

        # Plot
        x = np.arange(len(etas))  # positions for bars
        fig, ax = plt.subplots(figsize=(6, 4))

        # ax.bar(x, values, color="skyblue")
        ax.scatter(x, values, color="skyblue")

        ax.set_xticks(x)
        # ax.set_xticklabels([f"eta={eta}" for eta in etas])
        ax.set_xticklabels([f"{eta}" for eta in etas])

        ax.set_xlabel("eta")
        ax.set_ylabel(ylabel)
        ax.set_title(title)

        plt.title(title)
        plt.tight_layout()

        plt.savefig(ofpath)
        if params_int.view():
            plt.show()

        print("\tdisplay ", ofpath)
        plt.clf()

    @staticmethod
    def eta_to_scatter_two(etas, values1, values2, params_int, title, ofpath):
        # Sort by eta (if not already sorted)
        etas, values1, values2 = zip(*sorted(zip(etas, values1, values2)))

        # Plot
        x = np.arange(len(etas))  # positions for bars
        fig, ax = plt.subplots(figsize=(6, 4))

        # ax.bar(x, values, color="skyblue")
        ax.scatter(x, values1, color="skyblue", label="Dist. OptExact-OptBFGS")
        ax.scatter(x, values2, color="orange",  label="Dist OptExact-ProjMedian")
        ax.legend()
        ax.set_xticks(x)
        #ax.set_xticklabels([f"eta={eta}" for eta in etas])
        ax.set_xticklabels([f"{eta}" for eta in etas])

        ax.set_ylabel("Distance")
        ax.set_xlabel("eta")
        ax.set_title(title)

        plt.title(title)
        plt.tight_layout()

        plt.savefig(ofpath)
        if params_int.view():
            plt.show()

        print("\tdisplay ", ofpath)
        plt.clf()

    @staticmethod
    def eta_to_stacked_barplot(etas, xml_data_list, params_int, title, ofpath):

        if len(xml_data_list)==0:
            print("Error, empty list when plotting " + title)
            return
        # Sort by eta
        etas, xml_data_list = zip(*sorted(zip(etas, xml_data_list)))

        # Sort by eta
        etas, xml_data_list = zip(*sorted(zip(etas, xml_data_list)))

        # Collect all possible segment types
        all_labels = set()
        for xml_data in xml_data_list:
            root = ET.fromstring(xml_data)
            all_labels.update([child.tag for child in root])
        all_labels = sorted(all_labels)

        # Build a matrix: rows = etas, cols = segment types
        counts_matrix = []
        for xml_data in xml_data_list:
            root = ET.fromstring(xml_data)
            counts = []
            for label in all_labels:
                elem = root.find(label)
                counts.append(int(elem.text) if elem is not None else 0)
            counts_matrix.append(counts)

        counts_matrix = np.array(counts_matrix)  # shape = (len(etas), len(all_labels))

        # Plot stacked barplot: one bar per eta
        x = np.arange(len(etas))  # one bar per eta
        fig, ax = plt.subplots(figsize=(8, 5))

        bottom = np.zeros(len(etas))
        for j, label in enumerate(all_labels):
            ax.bar(x, counts_matrix[:, j], bottom=bottom, label=label)
            bottom += counts_matrix[:, j]

        ax.set_xticks(x)
        # ax.set_xticklabels([f"eta={eta}" for eta in etas])
        ax.set_xticklabels([f"{eta}" for eta in etas])

        ax.set_ylabel("Number of Steps")
        ax.set_xlabel("Eta")
        ax.set_title(title)
        ax.legend(title="Segment Type")

        plt.title(title)
        plt.tight_layout()

        plt.savefig(ofpath)
        if params_int.view():
            plt.show()

        #print("\tdisplay ", ofpath)
        plt.clf()


    @staticmethod
    def plot_eva_four_curves(etas,y1,y2,yy1,yy2, params_int, title, ofpath):
        fig, ax = plt.subplots(figsize=(8, 6))

        # --- Upward curves ---
        # --- Downward curves (negative values) ---
        #ax.plot(etas, y1, 'b-', label="y1 (up)")
        #ax.plot(etas, y2, 'g-', label="y2 (up)")
        #ax.plot(etas, [-v for v in yy1], 'r--', label="yy1 (down)")
        #ax.plot(etas, [-v for v in yy2], 'm--', label="yy2 (down)")

        ax.scatter(etas, y1, facecolors='none', edgecolors='blue', marker="o", alpha=0.5, label="Value/BFGS")  # color="blue",
        ax.scatter(etas, y2, facecolors='none', edgecolors='green',  marker="s", alpha=0.5, label="Value/Exact") # color="green",
        ax.scatter(etas, [-v for v in yy1], color="red", marker="^", alpha=0.5, label="R2/BFGS")
        ax.scatter(etas, [-v for v in yy2], color="magenta", marker="x", alpha=0.5, label="R2/Exact")
        ax.set_yscale('symlog')  # 'symlog' handles both positive and negative

        # --- Move x-axis spine to y=0 ---
        ax.spines['bottom'].set_position(('data', 0))
        ax.spines['top'].set_visible(False)

        # Set labels
        ax.set_xlabel("eta values")
        ax.set_ylabel("Values")

        # Add legend
        ax.legend(loc="upper right")

        # --- Add labels at very top and very bottom of y-axis ---
        ymin, ymax = ax.get_ylim()
        xpos = ax.get_xlim()[0]  # align with left side of axis

        ax.text(xpos, ymax, "Function values", va="bottom", ha="left", fontsize=10, color="black")
        ax.text(xpos, ymin, "-R2", va="top", ha="left", fontsize=10, color="black")

        plt.title(title)
        plt.tight_layout()

        plt.savefig(ofpath)
        if params_int.view():
            plt.show()

        #print("\tdisplay ", ofpath)
        plt.clf()

    # we need to collect all results file for fname
    @staticmethod
    def per_file_plot(dpath, params_base, fname):
        #dpath = params_base.get_odpath()
        filter = f"{dpath}/{fname}--*xml"
        files3 = glob.glob(filter)

        etas_unique=[]
        for f in files3:
            m = re.search(r'sesceta(\d+dot\d+)', f)
            if m:
                val = m.group(1); val = float(val.replace("dot", "."))
                etas_unique.append(val)
        etas_unique = sorted(list(set(etas_unique)))
        #print(etas_unique)

        database = PALSE_xml_DB()
        database.load_from_files(files3)
        etas = [x[0] for x in database.get_all_data_values_from_database("eta", float)]
        etas = [round(eta,2) for eta in etas]

        if len(etas)==0:
            sys.exit("no eta values found: exiting. check the input direcotry and the xml files.")

        bfgs_algo = [x[0] for x in database.get_all_data_values_from_database("algo-xBFGS", str)]
        assert(len(set(bfgs_algo))==1)

        fnames = [x[0] for x in database.get_all_data_values_from_database("fname", str)]
        values_bfgs  = [x[0] for x in database.get_all_data_values_from_database("xBFGS-value", float)]
        values_exact  = [x[0] for x in database.get_all_data_values_from_database("Exact-value", float)]
        time_ratios = [x[0] for x in database.get_all_data_values_from_database("Ratio-time-exact-xBFGS", float)]
        values_ratios =  [x[0] for x in database.get_all_data_values_from_database("Ratio-values-exact-xBFGS", float)]
        outlier_SESC_mean_cost =  [x[0] for x in database.get_all_data_values_from_database("Outlier-SESC-ave-cost", float)]
        outlier_SESC_num       =  [x[0] for x in database.get_all_data_values_from_database("Outlier-SESC-num", int)]
        outlier_COM_mean_cost =  [x[0] for x in database.get_all_data_values_from_database("Outlier-COM-ave-cost", float)]
        outlier_COM_num       =  [x[0] for x in database.get_all_data_values_from_database("Outlier-COM-num", int)]
        outlier_num_ratio     = [outlier_COM_num[i]/float(outlier_SESC_num[i]) for i in range(0, len(outlier_COM_num))]

        R2_bfgs  = [x[0] for x in database.get_all_data_values_from_database("xBFGS-R2", float)]
        R2_exact  = [x[0] for x in database.get_all_data_values_from_database("Exact-R2", float)]

        dist_exact_to_bfgs = [x[0] for x in database.get_all_data_values_from_database("Distance-exact-xBFGS", float)]
        dist_exact_to_pm = [x[0] for x in database.get_all_data_values_from_database("Distance-exact-PM", float)]

        print(etas)
        print(values_exact)
        print(values_bfgs)

        # Comparison of BFGS and exact
        title = f"{fname}: comparison of F_eta and squared radius R2"
        ofpath = f"{dpath}/{fname}-SC-values-R2-function-of-eta.png"
        SESC_prod.plot_eva_four_curves(etas,values_bfgs, values_exact, R2_bfgs, R2_exact, params_base, title, ofpath)

        # stacked barplot
        title = f"{fname}: num. steps by type in Exact"
        ofpath = f"{dpath}/{fname}-SC-stacked-barplot.png"

        xml_data_list = []
        for fpath in files3:
            lines = open(fpath).readlines()
            traj = [line for line in lines if re.search(r"^<traj-segments>", line.rstrip())]
            print(fpath, len(traj))
            assert(len(traj)==1)
            xml_data_list.append(traj[0])
        SESC_prod.eta_to_stacked_barplot(etas, xml_data_list, params_base, title, ofpath)

        ## Time ratios
        title = f"{fname}: time ratio Exact/%s" % bfgs_algo[0]
        ofpath = f"{dpath}/{fname}-SC-time-ratios.png"
        SESC_prod.eta_to_scatter(etas, time_ratios, params_base, "eta", "Time ratio", title, ofpath)

        ## Outliers
        title = f"Average SESC outlier cost for {fname}"
        ofpath = f"{dpath}/{fname}-SC-mean-SESC-outlier-cost.png"
        SESC_prod.eta_to_scatter(etas, outlier_SESC_mean_cost, params_base, "eta", "Mean SESC outlier cost", title, ofpath)
        #ofpath_ascii = f"{dpath}/{fname}-SC-mean-SESC-outlier-cost-ascii.txt"
        # write_xy_coords_file(etas, outlier_SESC_mean_cost, ofpath_ascii)

        title = f"Average COM outlier cost for {fname}"
        ofpath = f"{dpath}/{fname}-SC-mean-COM-outlier-cost.png"
        SESC_prod.eta_to_scatter(etas, outlier_COM_mean_cost, params_base, "eta", "Mean SESC outlier cost", title, ofpath)

        title = f"Num. of outliers: num(COM)/num(SESC) for {fname}"
        ofpath = f"{dpath}/{fname}-SC-outlier-num-ratio.png"
        SESC_prod.eta_to_scatter(etas, outlier_num_ratio, params_base, "eta", "#Outliers(COM)/#Outliers(SESC)", title, ofpath)

        # Useless: all Feta values \sim 1
        # title = f"Values ratio Exact/BFGS for {fname}"
        # ofpath = f"{dpath}/{fname}-SC-Feta-ratios.png"
        # SESC_prod.eta_to_scatter(etas, values_ratios, params_base, "eta", "Value ratio", title, ofpath)

        # Distances
        title = rf"Distances OptExact x (OptBFGS,ProjMedian) to OptExact for {fname}"
        ofpath = f"{dpath}/{fname}-SC-dist-comparisons.png"
        SESC_prod.eta_to_scatter_two(etas, dist_exact_to_bfgs,dist_exact_to_pm , params_base, title, ofpath)


    @staticmethod
    def per_file_tex_report(dpath, fname):
        # ppp: projection plots
        # qqq: all other plots

        # all projection plots: wine-13D-sescmu1dot00-sesceta0dot30-projection-plot.png
        filter = "%s/%s--*-projection-plot.png" % (dpath, fname)
        pp = glob.glob(filter)
        # sort them by increasing eta value using the pattern sesceta0dot30
        pp_pairs = []
        for ifpath in pp:
            match = match = re.search(r'sesceta(\d+dot\d+)', os.path.basename(ifpath))
            if match:
                pp_pairs.append( (ifpath, float(match.group(1).replace('dot', '.'))) )
        pp = sorted(pp_pairs, key=lambda p: p[1])# sort by increasing eta
        pp = [p[0] for p in pp] # discard eta
        # finally, store (fpath, fname)
        ppp_pairs = [(os.path.split(p)[1], SESC_prod.figcaption(os.path.split(p)[1])) for p in pp]

        # all other plots: form the pairs (fpath, fname)
        filter = "%s/%s*-SC*.png" % (dpath, fname)
        qq = glob.glob(filter)
        qqq_pairs = [(os.path.split(q)[1], SESC_prod.figcaption(os.path.split(q)[1])) for q in qq] # (fpath, fname)
        #print(pp, len(pp))
        #print(qq, len(qq))

        texfname_main = "%s/report-%s.tex" % (dpath, fname)
        texfname_fig = "%s/figures-%s.tex" % (dpath, fname)

        fp = open(texfname_main, "w")
        fp.write( SBL_pytools_latex.latex_begin() )
        fp.write( SBL_pytools_latex.latex_input( os.path.basename(texfname_fig)) )
        fp.write( SBL_pytools_latex.latex_end() )
        fp.close()

        fp = open(texfname_fig, "w")

        ## all other plots
        num_cols=2
        caption="Dataset " + fname.replace("_", r"\_"); tex_label="fig:qq-" + f"{fname}"
        two  = SBL_pytools_latex.figs_in_tabular(caption, tex_label, qqq_pairs, num_cols, ".", with_ABCD=False)
        fp.write(two)

        # projection plots
        num_cols = 2 if len(ppp_pairs)<=10 else 3
        caption="Dataset " + fname.replace("_", r"\_"); tex_label="fig:pp-" + f"{fname}"
        one  = SBL_pytools_latex.figs_in_tabular(caption, tex_label, ppp_pairs, num_cols, ".", with_ABCD=False)
        fp.write(one)
        fp.write(r"\FloatBarrier" + "\n\n")

        fp.close()
