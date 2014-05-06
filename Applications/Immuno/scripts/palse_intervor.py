#! /usr/bin/python

from __future__ import division
import sys
from PALSE import *
import re
import glob
import numpy as np
import matplotlib.pyplot as plt
import ntpath
import math
# from mpl_toolkits.mplot3d import Axes3D
import colorsys

RND_CONST = 3
RND_PRCT_CONST = 1

### begin functions
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# fill nested dictionnaries
def fill_with_values(data, value, category):
    indx = -1
    try:
        indx = data[0].index(category)
    except ValueError:
        print("Unknown label %s" % category)
        sys.exit()
    data[-1][indx] = value

def get_avg(data_dict, partition_key_count):
    for key in data_dict.keys():
        for key2 in data_dict[key]:
            if partition_key_count[key2] == 0:
                data_dict[key][key2] = 0
            else:
                data_dict[key][key2] /= partition_key_count[key2]

def filter_data(data, cond, condindx):
    res = [data[0]]
    for elt in data:
        if cond(elt[condindx]):
            res.append(elt)
    return res

def multi_zip(data, indx):
    res = []
    first = True
    for elt in data:
        if first:
            first = False
            continue
        res.append(elt[indx])
    return res

def div_zero_safe(x, y):
    if y == 0:
        return 0
    return x / y

def print_stats_by_label(data, title):
    # stats across ligand types
    print("\\begin{table}[H]")
    print("\\begin{tabular}{| l | c c c c |}")
    print("\\hline")
    print("label & min  & average & median & max \\\\")
    print("\\hline")
    for i in range(2, len(data[0])):
        cur_data = multi_zip(data, i)
        label = data[0][i]
        minval = round(min(cur_data), RND_CONST)
        avg = round(np.mean(cur_data), RND_CONST)
        median = round(np.median(cur_data), RND_CONST)
        maxval = round(max(cur_data), RND_CONST)

        # proportions stats
        if "H_CDR" in label:
            indx_cdr = 4
        elif "L_CDR" in label:
            indx_cdr = 15
        else:
            print("%s (\\AA$^2$) & %.3f & %.3f & %.3f & %.3f \\\\" % (label, minval, avg, median, maxval))
            print("\\hline")
            continue

        cdr = multi_zip(data, indx_cdr) 
        rel_data = map(div_zero_safe, cur_data, cdr)
        min_rel_cdr = round(100 * min(rel_data), RND_PRCT_CONST)
        avg_rel_cdr = round(100 * np.mean(rel_data), RND_PRCT_CONST)
        median_rel_cdr = round(100 * np.median(rel_data) , RND_PRCT_CONST)
        max_rel_cdr = round(100 * max(rel_data), RND_PRCT_CONST)
        
        agig = multi_zip(data, 2)
        rel_data = map(div_zero_safe, cur_data, agig)
        min_rel_agig = round(100 * min(rel_data), RND_PRCT_CONST)
        avg_rel_agig = round(100 * np.mean(rel_data), RND_PRCT_CONST)
        median_rel_agig = round(100 * np.median(rel_data), RND_PRCT_CONST)
        max_rel_agig = round(100 * max(rel_data), RND_PRCT_CONST)

        print("%s (\\AA$^2$) & %.3f & %.3f & %.3f & %.3f \\\\" % (label, minval, avg, median, maxval))
        print("%s/CDRs (\\%%) & %.1f & %.1f & %.1f & %.1f \\\\" % \
              (label, min_rel_cdr, avg_rel_cdr, median_rel_cdr, max_rel_cdr))
        print("%s/AgIG (\\%%) & %.1f & %.1f & %.1f & %.1f \\\\" % \
              (label, min_rel_agig, avg_rel_agig, median_rel_agig, max_rel_agig))
        print("\\hline")
    print("\\end{tabular}")
    print("\\caption{%s}" % title)
    print("\\end{table}")
    print("\\clearpage")

def print_stats_by_partition_key(data, partition_key_counts, title):
    for ltype in partition_key_counts:
        filtered_data = filter_data(data, lambda x: x == ltype, 1)
        #print("%s %s \\" % (ltype, len(filtered_data) - 1))
        #print("#------------")
        print_stats_by_label(filtered_data, title + ": %s (%d)" % (ltype, partition_key_counts[ltype]))
        print("")


def prepare_multiple_barplots(data, partition_key_count, figure):
    # colors, see: http://www.imgt.org/IMGTScientificChart/RepresentationRules/colormenu.php
    cols = ["white", "gray", "#FED2DD", "#C80000", "#FFA900", "#9C41D7", "gray", "gray", "gray", "gray", "gray", "gray", \
            "gray", "#D7FEF9", "#6060E4", "#46D500", "#3F9D3F", "gray", "gray", "gray", "gray", "gray", "gray"]
    slots_nb = 23
    labels = data[0][2:25]
    height = math.ceil(math.sqrt(len(partition_key_count)))
    width = math.ceil(len(partition_key_count) / height)
    i = 0
    for ltype in partition_key_count:
        filtered_data = filter_data(data, lambda x: x == ltype, 1)
        values = [np.median(multi_zip(filtered_data, x)) for x in range(2, slots_nb + 2)]
        ax = figure.add_subplot(height, width, i+1)
        ax.bar(range(slots_nb), values, color=cols)
        ax.set_xticks([x + 0.5 for x in range(slots_nb)])
        ax.set_xticklabels(labels, rotation="vertical")
        ax.set_xbound((0, slots_nb + 1))
        ax.set_title("%s (%s)" % (ltype, partition_key_count[ltype]))
        i += 1
 

def prepare_multiple_histograms(data, partition_key_count, figure, indx, title):
    height = math.ceil(math.sqrt(len(partition_key_count)))
    width = math.ceil(len(partition_key_count) / height)
    i = 0
    for ltype in partition_key_count:
        filtered_data = filter_data(data, lambda x: x == ltype, 1)
        ax = figure.add_subplot(height, width, i+1)
        ax.hist(multi_zip(filtered_data, indx), color="LightGrey")
        ax.set_title("%s for %s (%s)" % (title, ltype, partition_key_count[ltype]))
        i += 1

def prepare_boxplots(data, partition_key_count, figure, indx, title):
    values = []
    labels = []
    for ltype in partition_key_count:
        filtered_data = filter_data(data, lambda x: x == ltype, 1)
        values.append(multi_zip(filtered_data, indx))
        labels.append(ltype + " (%s)" % partition_key_count[ltype])

    ax = figure.add_subplot("111")
    ax.boxplot(values)
    ax.set_title("%s" % title)
    ax.set_xticklabels(labels)


def prepare_scatterplot(x, y, xlab, ylab, figure):
    ax = figure.add_subplot("111")
    ax.scatter(x, y, c='r', alpha=0.3, s=45)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
       
# messy data strikes again
def clean_species(name):
    if "humanized" in name.lower():
        return "Humanized"
    if "chimeric" in name.lower():
        return "Chimeric"
    return name

# map containing various information about the complex
# can be used for e.g. filtering
def get_complex_info(result_dir):
    info = {}
    with open(result_dir + "/complex_info.txt", "r") as fh:
        info["ag_types"] = fh.readline().strip().split()
        info["species"] = clean_species(fh.readline().strip())
        HVJ_allele = fh.readline().strip().split(" ")
        info["hv_allele"] = HVJ_allele[0]
        info["hj_allele"] = HVJ_allele[1]
        LVJ_allele = fh.readline().strip().split(" ")
        info["lv_allele"] = LVJ_allele[0]
        info["lj_allele"] = LVJ_allele[1]
        info["h_cdr_lengths"] = map(int, fh.readline().strip().split())
        info["l_cdr_lengths"] = map(int, fh.readline().strip().split())
        info["ag_size"] = int(fh.readline().strip())
    return info

### end functions
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#



### Main

# which value will be used to categorize complexes
# e.g. ag type, species ...
#partition_key = "species"
#partition_key = "ag_types"
partition_key = "hv_allele"
#partition_key = "hj_allele"
#partition_key = "lv_allele"
#partition_key = "lj_allele"
#partition_key = "h_cdr_lengths"
#partition_key = "l_cdr_lengths"
#partition_key = "ag_size"

base_file_name = "intervor-IGAgW-fine-grained-atomic__"

name_re = re.compile(base_file_name + "([^-]+)")
dir_paths = glob.glob("STRIM_results/results_IMGT-*")
#dir_paths = glob.glob("STRIM_results/results_IMGT-*")

# Number of complexes having a given partition key
partition_key_count = {}

# number of IG atoms at the interface by ligand type
atoms = {}

# number of mediator atoms at the interface by ligand type
med = {}

# Discard files if several IG types
forbid_multiple_ag_types = True

data = [["","","AgIG", "AgH", "AgH_CDR", "AgH_CDR1", "AgH_CDR2", "AgH_CDR3", "AgH_FR", "AgH_FR1", "AgH_FR2", "AgH_FR3", "AgH_FR4", "AgH_OTHER", "AgL", "AgL_CDR", "AgL_CDR1", "AgL_CDR2", "AgL_CDR3", "AgL_FR", "AgL_FR1", "AgL_FR2", "AgL_FR3", "AgL_FR4", "AgL_OTHER", "mediator_mol_nb", "sidechain_proportion"]]

print("\\documentclass{article}")
print("\\usepackage[T1]{fontenc}")
print("\\usepackage{longtable}")
print("\\catcode`_=12")
print("\\begingroup\lccode`~=`_\\lowercase{\\endgroup\\let~\\sb}")
print("\\begin{document}")
print("\\begin{verbatim}")
print("")

for result_dir in dir_paths:
    # DEBUG
    # print(result_dir)
    filepaths = glob.glob("%s/%sAg*-interfaces.xml" % (result_dir, base_file_name))
    
    # print("#i################################################################################")

    if len(filepaths) == 0:
        print("%s: Empty interface" % result_dir)
        continue
    # no contact with the Fab? Discard, probably non-specific contact
    if not (("%s/%sAgH_CDR-interfaces.xml" % (result_dir, base_file_name)) in filepaths or \
            ("%s/%sAgL_CDR-interfaces.xml" % (result_dir, base_file_name)) in filepaths or \
            ("%s/%sAgH_FR-interfaces.xml" % (result_dir, base_file_name)) in filepaths or \
            ("%s/%sAgL_FR-interfaces.xml" % (result_dir, base_file_name)) in filepaths):
        print("%s: No Fab" % result_dir)
        continue
    
    pdb_id = result_dir[-6:]
    
    # information about the complex
    try:
        complex_info = get_complex_info(result_dir)
    except IndexError:
        # missing H/L VJ allele information
        continue

    partition_value = complex_info[partition_key]
    # DEBUG
    # print(partition_value)
    
    # filtering on the partition value: only keep complexes
    # with a single ag type.
    if partition_key == "ag_types":
        if len(partition_value) > 1: 
            continue
        else:
            partition_value = partition_value[0]
    
    data.append([])
    data[-1].append(pdb_id)
    data[-1].append(partition_value)
    data[-1].extend([0.0] * (len(data[0]) - 2))

    if partition_value in partition_key_count:
        partition_key_count[partition_value] += 1
    else:
        partition_key_count[partition_value] = 1
        
    check_values = {}


    # Parse result files
    for filepath in filepaths:
        # DEBUG
        # print filepath
        filename = ntpath.basename(filepath) 
        cplx_name = name_re.match(filename).group(1) # e.g. AgH_CDR1 
        ig_side_name = cplx_name[2:] # e.g H_CDR1 
        # if there is only a mediated interface
        name_med = "AgW-" + ig_side_name + "W"
        # if there is a bicolor or a (bicolor + mediated interface = tricolor) interface
        name_bi_or_tri = cplx_name + "W"
        name = name_bi_or_tri # used to retrieve info from the XML files
        # Used to group the values found into groups (HCDR, FR, ...)
        disp_name = name.replace("W-", "").replace("W", "") 

        intervor_interf_DB = PALSE_xml_DB()

        # temporary disabing of  PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        intervor_interf_DB.load_from_directory(result_dir,filename)
        sys.stdout.close()
        sys.stdout = tmp

        if len(intervor_interf_DB.database) == 0: # empty file
            print("File %s was empty" % filename)
            continue


        ### general statistics:
        # Hack to avoid an error when the tag does not have the expect name. 
        # This should be handled with exceptions in PALSE!
        # temporarily disable PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        try:
            first_partner = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/first_partner" % (name, name))[0]
        except SystemExit:
            name = name_med
            # DEBUG
            # print("Searching for %s instead" % name)
            disp_name = name.replace("W-", "").replace("W", "")
            # NB: this will exit if this second try did not work. This is the expected 
            # behaviour because every file should have either a tricolor (possibly only 
            # bicolor) or a mediated interface.
            first_partner = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/first_partner" % (name, name))[0]
        sys.stdout.close()
        sys.stdout = tmp
            

        if first_partner == "Ag":
            total_area_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_second_partner")
            nb_particles_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))
        else:
            total_area_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_first_partner")
            nb_particles_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))
            
        # used to check that values are consistent
        check_values[disp_name] = total_area_w[0]

        # record data
        fill_with_values(data, total_area_w[0], disp_name)

        ### mediator statistics
        if (cplx_name == "AgIG"): # only for the whole complex
            nb_med_part = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_mediator" % (name, name))
            fill_with_values(data, nb_med_part[0], "mediator_mol_nb")
   
        ### backbone vs sidechain statistics:
        if (cplx_name == "AgIG"): # only for the whole complex
            particles = intervor_interf_DB.get_all_elements_from_database(
                "%s_interface_output/%s_interface_details/connected_component/particles/particle" % (name, name))
            backbone_atom_count = 0
            sidechain_atom_count = 0

            for part in particles[0]:
                if part.find("label_str").text != "Ag":
                    if part.find("atom_name").text in ("CA", "N", "C", "O"):
                        backbone_atom_count += 1
                    else:
                        sidechain_atom_count += 1

            total_atom_count = backbone_atom_count + sidechain_atom_count
            sidechain_prop =  sidechain_atom_count/total_atom_count
            fill_with_values(data, sidechain_prop, "sidechain_proportion")
            """
            backbone_prop = backbone_atom_count/total_atom_count
            if partition_value in atoms:
                atoms[partition_value].append([backbone_prop, sidechain_prop])
            else:
                atoms[partition_value] = []
                atoms[partition_value].append([backbone_prop, sidechain_prop])

            """

    
    # Checking that areas are consistent
    sum_cdrh = 0
    sum_cdrl = 0
    sum_frh = 0
    sum_frl = 0
    sumh = 0
    suml = 0
    sumig = 0
    for elt in check_values:
        if elt == "AgH_CDR1" or elt == "AgH_CDR2" or elt == "AgH_CDR3":
            sum_cdrh += check_values[elt]
        elif elt == "AgL_CDR1" or elt == "AgL_CDR2" or elt == "AgL_CDR3":
            sum_cdrl += check_values[elt]
        if elt == "AgH_FR1" or elt == "AgH_FR2" or elt == "AgH_FR3" or elt == "AgH_FR4":
            sum_frh += check_values[elt]
        elif elt == "AgL_FR1" or elt == "AgL_FR2" or elt == "AgL_FR3" or elt == "AgL_FR4":
            sum_frl += check_values[elt]

    if "AgH_OTHER" in check_values:
        sumh = sum_cdrh + sum_frh + check_values["AgH_OTHER"]
    else:
        sumh = sum_cdrh + sum_frh
        
    if "AgL_OTHER" in check_values:
        suml = sum_cdrl + sum_frl + check_values["AgL_OTHER"]
    else:
        suml = sum_cdrl + sum_frl

    sumig = sumh + suml
    
    if "AgH_CDR" in check_values:
        if(abs(sum_cdrh - check_values["AgH_CDR"]) > 0.00001):
            print("@AgH_CDR")
            print(sum_cdrh, check_values["AgH_CDR"])
    if "AgL_CDR" in check_values:
        if(abs(sum_cdrl - check_values["AgL_CDR"]) > 0.00001):
            print("@AgL_CDR")
            print(sum_cdrl, check_values["AgL_CDR"])
    if "AgH_FR" in check_values:
        if(abs(sum_frh - check_values["AgH_FR"]) > 0.00001):
            print("@AgH_FR")
            print(sum_frh, check_values["AgH_FR"])
    if "AgL_FR" in check_values:
        if(abs(sum_frl - check_values["AgL_FR"]) > 0.00001):
            print("@AgL_FR")
            print(sum_frl, check_values["AgL_FR"])
    if "AgH" in check_values:
        if(abs(sumh - check_values["AgH"]) > 0.00001):
            print("@AgH")
            print(sumh, check_values["AgH"])
    if "AgL" in check_values:
        if(abs(suml - check_values["AgL"]) > 0.00001):
            print("@AgL")
            print(suml, check_values["AgL"])
    if "AgIG" in check_values:
        if(abs(sumig - check_values["AgIG"]) > 0.00001):
            print("@AgIG")
            print(sumig, check_values["AgIG"])
    

#for elt in data:
#    print data

print("\\end{verbatim}")

# correlations between number of mediator molecules and total area
med = multi_zip(data, 25)
tar = multi_zip(data, 2)
PALSE_statistic_handle.pearson(med, tar, "number of mediator molecules", "total interface area")
print("")

fig_mediator_mol_nb_vs_total_interface_area_scat = plt.figure(figsize=(14,11))
prepare_scatterplot(med, tar, "number of mediator molecules", "total interface area", 
                    fig_mediator_mol_nb_vs_total_interface_area_scat)
fig_mediator_mol_nb_vs_total_interface_area_scat.savefig(
    "%s__mediator_molecule_number_vs_total_interface_area_scatterplot.pdf" % partition_key, type="pdf")

# correlation between HCDR1 + HCDR2 and HCDR3
hcdr12 = map(lambda x,y: x + y, multi_zip(data, 5), multi_zip(data, 6))
hcdr3 = multi_zip(data, 7)
PALSE_statistic_handle.pearson(hcdr12, hcdr3, "HCDR1 + HCDR2 areas", "HCDR3 area")
print("")

hcdr12_vs_hcdr3_area_scat = plt.figure(figsize=(14,11))
prepare_scatterplot(hcdr12, hcdr3, "HCDR1 + HCDR2 areas", "HCDR3 area",
                    hcdr12_vs_hcdr3_area_scat)
hcdr12_vs_hcdr3_area_scat.savefig(
    "%s__hcdr1+2_vs_hcdr3_area_scatterplot.pdf" % partition_key, type="pdf")

# correlation between LCDR1 + LCDR2 and LCDR3
lcdr12 = map(lambda x,y: x + y, multi_zip(data, 16), multi_zip(data, 17))
lcdr3 = multi_zip(data, 18)
PALSE_statistic_handle.pearson(lcdr12, lcdr3, "LCDR1 + LCDR2 areas", "LCDR3 area")
print("")

lcdr12_vs_lcdr3_area_scat = plt.figure(figsize=(14,11))
prepare_scatterplot(lcdr12, lcdr3, "LCDR1 + LCDR2 areas", "LCDR3 area",
                    lcdr12_vs_lcdr3_area_scat)
lcdr12_vs_lcdr3_area_scat.savefig(
    "%s__lcdr1+2_vs_lcdr3_area_scatterplot.pdf" % partition_key, type="pdf")


### print some statistics
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

#print("\\begin{table}[H]")
#print("\\begin{tabular}{l | c}")
print("\\begin{longtable}{l | c}")
print("\\caption{Ag types count}\\\\")
print("\\hline")
print("Ag type & count \\\\")
print("\\hline")
for key in partition_key_count:
    print "%s & %s \\\\" % (key, partition_key_count[key])
print("")
#print("\\end{tabular}")
#print("\\caption{Ag types count}")
#print("\\end{table}")
print("\\end{longtable}")
print("\\clearpage")

print_stats_by_label(data, "Statistics for the area across %s" % partition_key)
print("")

print_stats_by_partition_key(data, partition_key_count, "Statistics for the area by %s" % partition_key)

print("\\end{document}")


### plotting
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

fig_bb_vs_sc_hist = plt.figure(figsize=(14,11))
prepare_multiple_histograms(data, partition_key_count, fig_bb_vs_sc_hist, 26, "Proportion of sidechain atoms")
plt.tight_layout()
fig_bb_vs_sc_hist.savefig("%s__backbone_vs_sidechain_histograms.pdf" % partition_key, format="pdf") #dpi=140,

fig_bb_vs_sc_bxp = plt.figure(figsize=(14,11))
prepare_boxplots(data, partition_key_count, fig_bb_vs_sc_bxp, 26, "Proportion of sidechain atoms")
plt.tight_layout()
fig_bb_vs_sc_bxp.savefig("%s__backbone_vs_sidechain_boxplots.pdf" % partition_key, format="pdf") #dpi=140,


fig_area_by_ltype_and_ligand_brp = plt.figure(figsize=(14,11))
prepare_multiple_barplots(data, partition_key_count, fig_area_by_ltype_and_ligand_brp)
plt.tight_layout()
fig_area_by_ltype_and_ligand_brp.savefig("%s__area_by_%s_and_label_barplots.pdf" % (partition_key, partition_key), 
                                         format="pdf")


fig_total_area_by_ltype_hist = plt.figure(figsize=(14,11))
prepare_multiple_histograms(data, partition_key_count, fig_total_area_by_ltype_hist, 2, "Total area of interface")
plt.tight_layout()
fig_total_area_by_ltype_hist.savefig("%s__total_area_by_%s_histograms.pdf" % (partition_key, partition_key)
                                     , format="pdf")

fig_total_area_by_ltype_bxp = plt.figure(figsize=(14,11))
prepare_boxplots(data, partition_key_count, fig_total_area_by_ltype_bxp, 2, "Total area of interface")
plt.tight_layout()
fig_total_area_by_ltype_bxp.savefig("%s__total_area_by_%s_boxplots.pdf" % (partition_key, partition_key), format="pdf")


fig_mediator_mol_nb_by_ltype_hist = plt.figure(figsize=(14,11))
prepare_multiple_histograms(data, partition_key_count, fig_mediator_mol_nb_by_ltype_hist, 25, "Number of mediator molecules")
plt.tight_layout()
fig_mediator_mol_nb_by_ltype_hist.savefig("%s__mediator_molecules_number_by_%s_histograms.pdf" % (partition_key, partition_key),
                                          format="pdf")

fig_mediator_mol_nb_by_ltype_bxp = plt.figure(figsize=(14,11))
prepare_boxplots(data, partition_key_count, fig_mediator_mol_nb_by_ltype_bxp, 25, "Number of mediator molecules")
plt.tight_layout()
fig_mediator_mol_nb_by_ltype_bxp.savefig("%s__mediator_molecules_number_by_%s_boxplots.pdf" % (partition_key, partition_key), 
                                         format="pdf")


#PALSE_statistic_handle.gnuplot2d(, , "q1.eps")
#PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, nb_interface_atoms_AB, "q1.eps")
#PALSE_statistic_handle.gnuplot2d(nb_interface_atoms_AB, nb_interface_atoms_Wi_AB, "q2.eps")
#PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, area_AB, "q3.eps")


"""
Obsolete and not used: here for records
# 3D batplots need the data to be formatted as follows:
# x_pos: x voordinates for all data points
# y_pos: y coordinates for all data points
# z_pos: z coordinates for all data points
# Therefore we set x = [0 0 0 ... 1 1 1 ... 2 2 2 ...]
# y = [data values]
# z = [1 2 3 ... 1 2 3 ... 1 2 3 ...]
def prepare_3d_barplot(data, sizes, ag_types_set, figure, coords, title):

    # convert to list and sort according to labels (CDR, FR, ...)
    sorted_data = [x for x in data.iteritems()]
    sorted_data.sort(key=lambda x: x[0])

    # list instead of set to get indexes
    #ag_types_list = list(ag_types_set)

    # positions of the points/bars in the plot
    x_pos = []
    x_labels = []
    y_pos = []
    y_labels = []
    z_pos = []

    for key in ag_types_set:
        y_labels.append("%s (%s)" % (key, sizes[key]))

    i = 0
    for elt in sorted_data:
        # exclude AgIG
        if elt[0] == "AgIG":
            continue
        x_pos.extend([i]*len(ag_types_set))
        x_labels.append(elt[0])
        for val in ag_types_set:
            if val in elt[1]:
                y_pos.append(elt[1][val])
            else:
                y_pos.append(0)
        z_pos.extend(range(len(ag_types_set)))
        i += 1

    y_pos = [val if np.isfinite(val) else 0 for val in y_pos]

    # colors by Ag type
    nb_cols = len(y_labels)
    hsv_tuples = [(x*1.0/nb_cols, 0.7, 0.7)for x in range(nb_cols)]
    rgb_tuples = map(lambda x: colorsys.hsv_to_rgb(*x), hsv_tuples)
    cols = rgb_tuples
    
    ax = fig.add_subplot(coords, projection='3d')
    ax.bar(x_pos, y_pos, z_pos, zdir="y", alpha=0.8, color=cols)
    ax.set_xticks([x + 0.5 for x in range(len(x_labels))])
    ax.set_xticklabels(x_labels, rotation="vertical", fontsize=8)
    ax.set_xbound((0, len(x_labels) + 1))
    # ax.set_yticks([y + 0.5 for y in range(len(y_labels))])
    ax.set_yticks(range(len(y_labels)))
    ax.set_yticklabels(y_labels, fontsize=8)
    ax.set_title(title)


#obsolete
def prepare_multiple_boxplots(data, sizes, figure, labels):
    data_size = len(data)
    height = math.ceil(math.sqrt(data_size))
    width =  math.ceil(data_size / height)
    i = 0
    for elt in data:
        zipped = zip(*data[elt])
        ax = figure.add_subplot(height,width,i+1)
        ax.boxplot(zipped)
        ax.set_title("%s (%s)" % (elt, sizes[elt]))
        ax.set_xticklabels(labels)
        i += 1

"""
