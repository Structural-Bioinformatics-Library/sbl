#! /usr/bin/python

import re
import sys
import os
import pdb
import glob

import matplotlib.pyplot as plt
import statistics

import subprocess
import argparse

#i################################################################################
# Misc functions
#i################################################################################
def get_models(fpaths_list):
    models = []
    lines = open(fpaths_list).readlines()
    for line in lines:
        if re.search("^#", line):
            continue
        mods = line.rstrip().split()
        models.extend(mods)
    dirname = os.path.dirname(fpaths_list)
    models = [ os.path.join(dirname, mod) for mod in models]
    return models

# extract algo name from <algo-xBFGS>LBFGS</algo-xBFGS>
def extract_BFGS_algo_from_results_for_cluster(dpath, pattern):
    tag = f"{dpath}/{pattern}*.xml"
    files = glob.glob( tag )

    lines = open(files[0]).readlines()
    for line in lines:
        match = re.search(r'<algo-[^>]+>([^<]+)</algo-[^>]+>', line)
        if match:
            return match.group(1)


# cluster_2--sescmu1dot00-sesceta0dot10--randinit0--stats.xml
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

def extract_lines_with_tag_in_xml_files(dpath, tag, etas_str):
    ofnames = []
    for eta_str in etas_str:
        ofname = f"{dpath}/{tag}-{eta_str}.txt"
        ofnames.append(ofname)
        cmd = f"ack --no-color -i {tag} {dpath}/*{eta_str}*.xml > {ofname}"
        # print(cmd)
        os.system(cmd)
    return ofnames

def get_values_in_collective_file(fpath, pattern):
    lines = open(fpath).readlines()
    values = []
    for line in lines:
        match = re.search(pattern, line.rstrip(), flags = re.IGNORECASE)
        if match:
            value = float(match.group())
            values.append(value)
    return values


def plot(data, xlabels, ylabel, ofname):
    plt.figure(figsize=(8, 5))
    plt.boxplot(data, tick_labels=xlabels)
    plt.title("Moustache Plot of time ratios")
    plt.xlabel("Values of eta")
    plt.ylabel(ylabel)
    plt.grid(axis="y", linestyle="--", alpha=0.6)
    #plt.show()
    plt.savefig(ofname)


#i################################################################################
# Main
#i################################################################################

class Project:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, options):
        self.m_options = options
        assert(self.m_options.m_ifpaths_list is not None)
        assert(self.m_options.m_idpath is not None and os.path.exists(self.m_options.m_idpath))


    def __call__(self):

        self.m_pattern_value = r"(?<=<Ratio-values-exact-xBFGS>)[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?(?=</Ratio-values-exact-xBFGS>)"
        self.m_pattern_time = rf"(?<=<Ratio-time-exact-xBFGS>)[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?(?=</Ratio-time-exact-xBFGS>)"

        if self.m_options.m_dsname is None:
            sys.exit("Dataset name missing: provide it. exiting")

        models = get_models(self.m_options.m_ifpaths_list)
        one_fn_ns = re.sub(r"\.[\w]+", "", os.path.basename(models[0]))

        # digits = [1, 3, 5, 7, 9]
        # labels = ["eta=0.1", "eta=0.3", "eta=0.5", "eta=0.7", "eta=0.9"]
        self.m_bfgs = extract_BFGS_algo_from_results_for_cluster(self.m_options.m_idpath, one_fn_ns)
        etas_str, etas = extract_eta_values_from_results_for_cluster(self.m_options.m_idpath, one_fn_ns)
        pairs = zip(etas_str, etas)
        etas_str, etas = zip(* sorted(pairs, key=lambda p: p[1]) )

        labels = [f"eta={eta:.2f}" for eta in etas]
        print(labels)

        # 1. create the files
        ofnames_times = extract_lines_with_tag_in_xml_files(self.m_options.m_idpath, "Ratio-time-exact-xBFGS", etas_str)
        ofnames_values = extract_lines_with_tag_in_xml_files(self.m_options.m_idpath, "Ratio-values", etas_str)

        assert(len(ofnames_times) == len(ofnames_values))

        if self.m_options.m_check:
            print("Check: ",ofnames_times[0], ofnames_values[0])

        # 2. get values in these files
        data_times = []
        data_values = []

        for i  in range(0, len(etas)):
            a = get_values_in_collective_file ( ofnames_times[i], self.m_pattern_time)
            b =  get_values_in_collective_file( ofnames_values[i], self.m_pattern_value)

            data_times.append( get_values_in_collective_file ( ofnames_times[i], self.m_pattern_time) )
            data_values.append( get_values_in_collective_file( ofnames_values[i], self.m_pattern_value) )
        if len(data_times) != len(etas):
            sys.exit("Check bfgs/lbfgs option. exiting.")

        if self.m_options.m_check:
            print("Check times", data_times)
            print("check values", data_values)

        #. stats
        print("=== Median: time ratio for ", self.m_bfgs)
        sci = ""
        tex = ""
        for i in range(0, len(etas)):
            val_min = min(data_times[i])
            val_med = statistics.median(data_times[i])
            val_max = max(data_times[i])
            sci_line = f"min med max: {val_min:.3e} {val_med:.3e} {val_max:.3e}"
            sci += labels[i] + ":" + sci_line + "\n"
            tex += self.m_bfgs + " & " + labels[i] + " & " + sci_to_latex(sci_line) + "\n"

        print("here sci"); print(sci)
        print("here tex"); print(tex)

        ylabel = f"t_Exact/t_{self.m_bfgs}"
        dirname = os.path.basename(self.m_options.m_idpath)
        ofname = f"{self.m_options.m_idpath}/{self.m_options.m_dsname}-SC-ratios-times-{self.m_bfgs}.png"
        plot(data_times, labels, ylabel, ofname)
        print("Dumped ",ofname)

        print("\n\n=== Median: value ratio for ", self.m_bfgs)
        sci = ""
        tex = ""
        for i in range(0, len(etas)):
            val_min = min(data_values[i])
            val_med = statistics.median(data_values[i])
            val_max = min(data_values[i])
            sci_line = f"min med max: {val_min:.3e} {val_med:.3e} {val_max:.3e}"
            sci += labels[i] + ":" + sci_line + "\n"
            tex += self.m_bfgs + " & " + labels[i] + " & " + sci_to_latex(sci_line) + "\n"

        print("here sci"); print(sci)
        print("here tex"); print(tex)

        ylabel = "F_eta(opt_Exact)/F_eta(opt_%s)" % self.m_bfgs
        ofname = f"{self.m_options.m_idpath}/{self.m_options.m_dsname}-SC-ratios-values-{self.m_bfgs}.png"
        plot(data_values, labels, ylabel, ofname)
        print("Dumped ",ofname)



# Options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)
#parser.add_argument("-p", "--pattern", dest="m_pattern_file", default=None, help="pattern to identify all output for a given cluster--and collect all values of eta")
parser.add_argument("-F", "--Fnames", dest="m_ifpaths_list", help="fname containing clusters' names")
parser.add_argument("--idpath", dest="m_idpath", default=None, help="Input directory path")
parser.add_argument("--ds", "--dsname", dest="m_dsname", default=None, help="Dataset name")
parser.add_argument("--check", action="store_true", dest="m_check", default=False, help="Check values")

options = parser.parse_args()
proj   = Project(options)
proj()
