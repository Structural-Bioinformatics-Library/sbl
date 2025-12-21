import glob
import numpy as np
import sys
import pdb
import statistics
import matplotlib.pyplot as plt

from SBL.PALSE import *
from SBL.SBL_pytools import *

#i################################################################################
# Misc functions
#i################################################################################

class SESC_prod_dataset:
    # @staticmethod
    # def get_models(fpaths_list):
    #     models = []
    #     lines = open(fpaths_list).readlines()
    #     for line in lines:
    #         if re.search("^#", line):
    #             continue
    #         mods = line.rstrip().split()
    #         models.extend(mods)
    #     dirname = os.path.dirname(fpaths_list)
    #     models = [ os.path.join(dirname, mod) for mod in models]
    #     return models

    # extract algo name from <algo-xBFGS>LBFGS</algo-xBFGS>
    @staticmethod
    def extract_BFGS_algo_from_results_for_cluster(dpath, pattern):
        tag = f"{dpath}/{pattern}*.xml"
        files = glob.glob( tag )

        lines = open(files[0]).readlines()
        for line in lines:
            match = re.search(r'<algo-[^>]+>([^<]+)</algo-[^>]+>', line)
            if match:
                return match.group(1)


    # cluster_2--sescmu1dot00-sesceta0dot10--randinit0--stats.xml
    @staticmethod
    def extract_eta_values_from_results_for_cluster(dpath, pattern):
        etas = []
        etas_str = []

        tag = f"{dpath}/{pattern}*.xml"
        files = glob.glob( tag )

        for f in files:
            m = re.search(r'sesceta(\d+dot\d+)', f)
            if m:
                etas_str.append(m.group(0))

                val = m.group(1)              # "0dot10"
                val = val.replace("dot", ".") # "0.10"
                num = float(val)              # 0.1
                etas.append(num)
        return etas_str, etas


    # in a given line: convert sci notation to latex
    @staticmethod
    def sci_to_latex(line):
        # Extract numbers in scientific notation
        nums = re.findall(r'[-+]?\d+\.\d+e[-+]?\d+', line, flags=re.IGNORECASE)

        latex_nums = []
        for n in nums:
            base, exp = n.split('e')
            exp = int(exp)  # remove leading zeros
            latex_nums.append(f"{base} \\times 10^{{{exp}}}")

        # Join back into LaTeX vector form
        #return "\\left[ " + " \\, ".join(latex_nums) + " \\right]"
        # return " & ".join(latex_nums) + "\\\\"
        return " & ".join(f"${n}$" for n in latex_nums) + "\\\\"

    @staticmethod
    def extract_lines_with_tag_in_xml_files(dpath, tag, etas_str):
        ofnames = []
        for eta_str in etas_str:
            ofname = f"{dpath}/{tag}-{eta_str}.txt"
            ofnames.append(ofname)
            cmd = f"ack --no-color -i {tag} {dpath}/*{eta_str}*.xml > {ofname}"
            # print(cmd)
            os.system(cmd)
        return ofnames

    @staticmethod
    def get_values_in_collective_file(fpath, pattern):
        lines = open(fpath).readlines()
        values = []
        for line in lines:
            match = re.search(pattern, line.rstrip(), flags = re.IGNORECASE)
            if match:
                value = float(match.group())
                values.append(value)
        return values

    @staticmethod
    def moustache_plot(data, xlabels, ylabel, title, ofname):

        #vmin = np.min(data); vmax = np.max(data)
        #vmin = min(vmin*0.995, 0.99); vmax = 1
        plt.figure(figsize=(8, 5))
        plt.boxplot(data, tick_labels=xlabels)
        #plt.ylim(vmin, vmax)

        ##plt.ticklabel_format(style='plain')
        ##plt.ticklabel_format(useOffset=False)
        ## plt.gca().yaxis.set_major_formatter('{x:.8f}') # OK
        ## plt.gca().yaxis.set_major_formatter('{x:.3e}') # OK
        ##ax = plt.gca()
        ##print("YSCALE =", ax.get_yscale())
        ##print("YLIM =", ax.get_ylim())
        ##print("DATA RANGE =", np.min(data), np.max(data))

        plt.title(title)
        plt.xlabel("Values of eta")
        plt.ylabel(ylabel)
        plt.grid(axis="y", linestyle="--", alpha=0.6)
        plt.savefig(ofname)
        plt.close()


    @staticmethod
    def dataset_analysis(idpath, ifpaths_list, ifpaths, dsname):

        m_pattern_value = r"(?<=<Ratio-values-exact-xBFGS>)[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?(?=</Ratio-values-exact-xBFGS>)"
        m_pattern_time = rf"(?<=<Ratio-time-exact-xBFGS>)[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?(?=</Ratio-time-exact-xBFGS>)"

        #models = SESC_prod_dataset.get_models(ifpaths_list)
        one_fn_ns = re.sub(r"\.[\w]+", "", os.path.basename(ifpaths[0]))

        # digits = [1, 3, 5, 7, 9]
        # labels = ["eta=0.1", "eta=0.3", "eta=0.5", "eta=0.7", "eta=0.9"]
        bfgs_algo = SESC_prod_dataset.extract_BFGS_algo_from_results_for_cluster(idpath, one_fn_ns)
        etas_str, etas = SESC_prod_dataset.extract_eta_values_from_results_for_cluster(idpath, one_fn_ns)
        pairs = zip(etas_str, etas)
        etas_str, etas = zip(* sorted(pairs, key=lambda p: p[1]) )
        etas_tex = [rf"$\eta={x:.2f}$" for x in etas]

        #labels = [f"eta={eta:.2f}" for eta in etas]
        labels = [f"{eta:.2f}" for eta in etas]

        print(labels)

        # 1. create the files
        ofnames_times = SESC_prod_dataset.extract_lines_with_tag_in_xml_files(idpath, "Ratio-time-exact-xBFGS", etas_str)
        ofnames_values = SESC_prod_dataset.extract_lines_with_tag_in_xml_files(idpath, "Ratio-values", etas_str)

        assert(len(ofnames_times) == len(ofnames_values))

        # 2. get values in these files
        data_times = []
        data_values = []

        for i  in range(0, len(etas)):
            a = SESC_prod_dataset.get_values_in_collective_file ( ofnames_times[i],  m_pattern_time)
            b =  SESC_prod_dataset.get_values_in_collective_file( ofnames_values[i], m_pattern_value)

            data_times.append(  SESC_prod_dataset.get_values_in_collective_file ( ofnames_times[i],  m_pattern_time) )
            data_values.append( SESC_prod_dataset.get_values_in_collective_file( ofnames_values[i], m_pattern_value) )

        if len(data_times) != len(etas):
            sys.exit("Check bfgs/lbfgs option. exiting.")

        #print("Check times", data_times)
        #print("check values", data_values)

        #. stats
        print("=== Median: time ratio for ", bfgs_algo)
        sci_time = ""
        tex_time = ""
        np_times = np.zeros( (len(etas),3) )

        for i in range(0, len(etas)):
            val_min = min(data_times[i])
            val_med = statistics.median(data_times[i])
            val_max = max(data_times[i])
            np_times[i] = [val_min, val_med, val_max]

            sci_line = f"min med max: {val_min:.3e} {val_med:.3e} {val_max:.3e}"
            sci_time += labels[i] + ":" + sci_line + "\n"
            tex_time += bfgs_algo + " & " + labels[i] + " & " + SESC_prod_dataset.sci_to_latex(sci_line) + "\n"
        #print("here sci"); print(sci_time)
        #print("here tex"); print(tex_time)

        # ratio times: png
        ylabel = f"t_Exact/t_{bfgs_algo}"
        dirname = os.path.basename(idpath)
        ofname_times_plot = f"{idpath}/{dsname}-dataset-SC-ratios-times-{bfgs_algo}.png"
        title = "Moustache plot for times ratios"
        SESC_prod_dataset.moustache_plot(data_times, labels, ylabel, title, ofname_times_plot)
        print("Dumped ",ofname_times_plot)

        # ratio times: tabular
        # tabular_times = SBL_pytools_latex.tabular(["min", "median", "max"], etas_tex, np_times, fmt="%.3e")
        ofname_times_tex = f"{idpath}/{dsname}-dataset-SC-ratios-times-{bfgs_algo}.tex"
        fp = open(ofname_times_tex, "w")
        col_names = ["min", "median", "max"]
        if bfgs_algo.upper() == "BFGS":
            caption = fr"{dsname}: $\timeexact / \timebfgs$."
        else:
            caption = fr"{dsname}: $\timeexact / \timelbfgs$."
        # should be {tab:datasetHMM-values-exact-bfgs}
        label = f"tab:{dsname}-times-exact-{bfgs_algo}"
        fp.write(SBL_pytools_latex.table_from_data(col_names, etas_tex, np_times, caption, label, fmt="%.3e"))
        fp.close()
        #### END TIMES

        #### BEG VALUES
        print("\n\n=== Median: value ratio for ", bfgs_algo)
        sci_value = ""
        tex_value = ""
        np_values =  np.zeros( (len(etas),3) )
        for i in range(0, len(etas)):
            val_min = min(data_values[i])
            val_med = statistics.median(data_values[i])
            val_max = min(data_values[i])
            np_values[i] = [val_min, val_med, val_max]

            sci_line = f"min med max: {val_min:.3e} {val_med:.3e} {val_max:.3e}"
            sci_value += labels[i] + ":" + sci_line + "\n"
            tex_value += bfgs_algo + " & " + labels[i] + " & " + SESC_prod_dataset.sci_to_latex(sci_line) + "\n"

        #print("here sci"); print(sci_value)
        #print("here tex"); print(tex_value)

        # ratio values: png
        ylabel = "F_eta(opt_Exact)/F_eta(opt_%s)" % bfgs_algo
        ofname_values_plot = f"{idpath}/{dsname}-dataset-SC-ratios-values-{bfgs_algo}.png"
        title = "Moustache plot for values ratios"
        SESC_prod_dataset.moustache_plot(data_values, labels, ylabel, title, ofname_values_plot)
        print("Dumped ",ofname_values_plot)

        # ratio values: tabular
        ofname_values_tex = f"{idpath}/{dsname}-dataset-SC-ratios-values-{bfgs_algo}.tex"
        fp = open(ofname_values_tex, "w")
        col_names = ["min", "median", "max"]
        #caption = fr"{dsname}: $\Feta{{\optexact}} /" + r"\Feta{{\optbfgs}}$." if bfgs_algo.upper() == "BFGS" else r"\Feta{\optlbfgs}$."
        if bfgs_algo.upper() == "BFGS":
            caption = fr"{dsname}: $\Feta{{\optexact}} / \Feta{{\optbfgs}}$."
        else:
            caption = fr"{dsname}: $\Feta{{\optexact}} / \Feta{{\optlbfgs}}$."

        # should be {tab:datasetHMM-times-exact-bfgs}
        label = f"tab:{dsname}-values-exact-{bfgs_algo}"
        fp.write(SBL_pytools_latex.table_from_data(col_names, etas_tex, np_values, caption, label, fmt="%.3e"))
        fp.close()

        return (ofname_times_tex, ofname_times_plot, ofname_values_tex, ofname_values_plot)
