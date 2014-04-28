#! /usr/bin/python

from __future__ import division
import sys
from PALSE import *
import re
import glob
import numpy as np
import matplotlib.pyplot as plt
import operator
import pylab
import ntpath
import math
from mpl_toolkits.mplot3d import Axes3D
import colorsys


### begin functions
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# fill nested dictionnaries
def fill_with_values(data, value, category, ag_type):
    if not category in data:
        data[category] = {}
        data[category][ag_type] = value
    elif not ag_type in data[category]:
        data[category][ag_type] = value
    else:
        data[category][ag_type] += value
    

def get_avg(data_dict, ag_count):
    for key in data_dict.keys():
        for key2 in data_dict[key]:
            if ag_count[key2] == 0:
                data_dict[key][key2] = 0
            else:
                data_dict[key][key2] /= ag_count[key2]


def print_stats_by_label(data, nb_compx):
    sums = {}
    
    for key1 in data: # name
        temp = 0
        for key2 in data[key1]: # ag type
            temp += data[key1][key2]
        sums[key1] = temp

    #print sums
    print ("Averages across ligand types:" )
    print ("#----------------------------" )
    for key in sums:
        print ("    %s: %s" % (key, sums[key]/nb_compx))
    print("")

    print("Average proportion of the Fab across ligand types")
    print("#--------------------------------------")
    print("    HCDR/AgIG: %s %%" % (100 * sums['AgH_CDR'] / sums['AgIG']))
    print("    LCDR/AgIG: %s %%" % (100 * sums['AgL_CDR'] / sums['AgIG']))
    print("    HFR/AgIG: %s %%" % (100 * sums['AgH_FR'] / sums['AgIG']))
    print("    LFR/AgIG: %s %%" % (100 * sums['AgL_FR'] / sums['AgIG']))   
    print("")

    print("    HCDR1/HCDR: %s %%" % (100 * sums['AgH_CDR1'] / sums['AgH_CDR']))
    print("    HCDR2/HCDR: %s %%" % (100 * sums['AgH_CDR2'] / sums['AgH_CDR']))
    print("    HCDR3/HCDR: %s %%" % (100 * sums['AgH_CDR3'] / sums['AgH_CDR']))
    print("")

    print("    HCDR1/AgIG: %s %%" % (100 * sums['AgH_CDR1'] / sums['AgIG']))
    print("    HCDR2/AgIG: %s %%" % (100 * sums['AgH_CDR2'] / sums['AgIG']))
    print("    HCDR3/AgIG: %s %%" % (100 * sums['AgH_CDR3'] / sums['AgIG']))
    print("")
    
    print("    LCDR1/LCDR: %s %%" % (100 * sums['AgL_CDR1'] / sums['AgL_CDR']))
    print("    LCDR2/LCDR: %s %%" % (100 * sums['AgL_CDR2'] / sums['AgL_CDR']))
    print("    LCDR3/LCDR: %s %%" % (100 * sums['AgL_CDR3'] / sums['AgL_CDR']))
    print("")

    print("    LCDR1/AgIG: %s %%" % (100 * sums['AgL_CDR1'] / sums['AgIG']))
    print("    LCDR2/AgIG: %s %%" % (100 * sums['AgL_CDR2'] / sums['AgIG']))
    print("    LCDR3/AgIG: %s %%" % (100 * sums['AgL_CDR3'] / sums['AgIG']))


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


def prepare_multiple_boxplots(data, sizes, figure, labels):
    data_size = len(data)
    height = math.ceil(math.sqrt(data_size))
    width =  math.ceil(data_size / height)

    i = 0
    
    for elt in data:
        zipped = zip(*data[elt])
        ax = figure.add_subplot(height,width,i+1)
        ax.boxplot(zipped)
        ax.set_title("%s (%s)" % (elt, sizes[elt]), fontsize=10)
        ax.set_xticklabels(labels, fontsize=8)
        i += 1


def prepare_multiple_barplots(data, sizes, ag_types_set, figure):
    # colors, see: http://www.imgt.org/IMGTScientificChart/RepresentationRules/colormenu.php
    cols = ["gray", "#FED2DD", "#C80000", "#FFA900", "#9C41D7", "gray", "gray", "gray", "gray", "gray", "gray", \
              "#D7FEF9", "#6060E4", "#46D500", "#3F9D3F", "gray", "gray", "gray", "gray", "gray", "gray"]
    bp = {}
    # sort by alphabbetically by H/L, CDR/FR 

    sorted_data = [x for x in data.iteritems()]
    sorted_data.sort(key=lambda x: x[0])
    labels = []

    # data is indexed by H/L, CDR/FR
    # reindex by ligand type
    for elt in sorted_data:
        if elt[0] == "AgIG":
            continue
        labels.append(elt[0])
        for ag_type in ag_types_set:
            if ag_type in elt[1]:
                if ag_type in bp:
                    bp[ag_type].append(elt[1][ag_type])
                else:
                    bp[ag_type] = [elt[1][ag_type]]
            else:
                if ag_type in bp:
                    bp[ag_type].append(0)
                else:
                    bp[ag_type] = [0]
                    
    # Prepare the grid displaying the plots
    bp_len = len(bp)
    height = math.ceil(math.sqrt(bp_len))
    width = math.ceil(bp_len / height)
    i = 0
    for ag_type in bp:
        ax = figure.add_subplot(height,width,(i+1))
        ax.bar(range(len(bp[ag_type])), bp[ag_type], color=cols)
  
        ax.set_xticks([x + 0.5 for x in range(len(labels))])
        ax.set_xticklabels(labels, rotation="vertical", fontsize=8)
        ax.set_xbound((0, len(labels) + 1))
        ax.set_title("%s (%s)" % (ag_type, sizes[ag_type]), fontsize=10)
        i += 1

### end functions
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#


### Main

base_file_name = "intervor-IGAgW-fine-grained-atomic__"

name_re = re.compile(base_file_name + "([^-]+)")
dir_paths = glob.glob("STRIM_results/results_IMGT-*")
#dir_paths = glob.glob("STRIM_results/results_IMGT-*")

# data containers
area = {} # sum by name and antigen type
part_nb = {} # sum by name and antigen type
area_list = [] # all values
part_nb_list = [] # all values

# Number of complexes having a given Ag type
ag_count = {}
ag_types_set = set()

# list of atoms at the interface
atoms = {}

# Discard files if several IG types
forbid_multiple_ag_types = True

total_complexes = 0

for result_dir in dir_paths:
    # DEBUG
    #print(result_dir)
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
    

    pdb_id = result_dir[-4:]

    # type of Ag
    with open(result_dir + "/ligand_types.txt","r") as fh:
        cur_ag_type = fh.read().strip()

    if forbid_multiple_ag_types and len(cur_ag_type.split(" ")) > 1:
        continue

    #if cur_ag_type != "Protein":
    #    continue

    if cur_ag_type in ag_count:
        ag_count[cur_ag_type] += 1
    else:
        ag_count[cur_ag_type] = 1
        
    ag_types_set.add(cur_ag_type)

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
        fill_with_values(area, total_area_w[0], disp_name, cur_ag_type)
        fill_with_values(part_nb, nb_particles_w[0], disp_name, cur_ag_type)
        area_list.append(total_area_w[0])
        part_nb_list.append(nb_particles_w[0])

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
            backbone_prop = backbone_atom_count/total_atom_count
            sidechain_prop =  sidechain_atom_count/total_atom_count
            if cur_ag_type in atoms:
                atoms[cur_ag_type].append([backbone_prop, sidechain_prop])
            else:
                atoms[cur_ag_type] = []
                atoms[cur_ag_type].append([backbone_prop, sidechain_prop])

    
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
    
    total_complexes += 1

#print ag_count
#print area
#print part_nb

### print some statistics
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
print("")
PALSE_statistic_handle.pearson(area_list, part_nb_list, "Area", "Atom number")
print("")

print("Ag types count:")
print("Ag type | count")
print("###############")
for key in ag_count:
    print "%s: %s" % (key, ag_count[key])
print("")

print("Statistics for the area across ligand types")
print("###########################################")
print_stats_by_label(area, total_complexes)
print("")

print("Statistics for the atom number across ligand types")
print("##################################################")
print_stats_by_label(part_nb, total_complexes)
print("")

# Normalize by the number of structure with a given Ag type
# Careful! it mutates the data, which is why we call it here.
# It would have been needed for the figures anyway.
get_avg(area, ag_count)
get_avg(part_nb, ag_count)

print("Averages by ligand type")
print("########################")
print("Area:")
print("#----")
print("Ag type | Area |  Proportion of the Fab")
for key1 in area: # name
    print("%s: " % key1)
    for key2 in area[key1]: # ag type
        print ("    %s: %s    %s %%" % (key2, area[key1][key2], (100 * area[key1][key2] / area['AgIG'][key2]) ))
print("")

print("Atom number:")
print("#-----------")
print("Ag type | Area |  Proportion of the Fab")
for key1 in part_nb: # name
    print("%s: " % key1)
    for key2 in part_nb[key1]: # ag type
        print ("    %s: %s    %s %%" % (key2, part_nb[key1][key2], (100 * part_nb[key1][key2] / part_nb['AgIG'][key2])))


### plotting
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

fig_cor = plt.figure()
ax = fig_cor.add_subplot('111')
ax.scatter(area_list, part_nb_list, c="r", marker="x")
ax.set_title("Area vs atom number")
ax.set_xlabel("Area")
ax.set_ylabel("Atom number")

# plt.subplots_adjust(top=0.85)
#fig = plt.figure(figsize=(14,7))
#prepare_3d_barplot(area, ag_count, ag_types_set, fig, 121, "Area")
#plt.tight_layout()
#prepare_3d_barplot(part_nb, ag_count, ag_types_set, fig, 122, "#Atoms")
#plt.tight_layout()
# plt.show()

fig2 = plt.figure()
# fig2.suptitle("backbone vs sidechain contacts", fontsize=20)
prepare_multiple_boxplots(atoms, ag_count, fig2, ["backbone", "sidechain"])
plt.tight_layout()
#plt.show()

fig3 = plt.figure(figsize=(14,11))
# fig3.suptitle("Area", fontsize=20)
prepare_multiple_barplots(area, ag_count, ag_types_set, fig3)
plt.tight_layout()

#fig4 = plt.figure(figsize=(14,9))
#fig4.suptitle("#Contacts", fontsize=20)
#prepare_multiple_barplots(cont, ag_count, ag_types_set, fig4)
#plt.tight_layout()

fig5 = plt.figure(figsize=(14,11))
# fig5.suptitle("#Atoms", fontsize=20)
prepare_multiple_barplots(part_nb, ag_count, ag_types_set, fig5)
plt.tight_layout()
#plt.show()

fig_cor.savefig("area_atom_nb_correlation.pdf", format="pdf")
#fig.savefig("3D-barplots.pdf", format="pdf")
fig2.savefig("boxplots.pdf", dpi=140, format="pdf")
fig3.savefig("barplots_area.pdf", format="pdf")
# fig4.savefig("barplots_contacts.pdf", format="pdf")
fig5.savefig("barplots_atoms.pdf", format="pdf")


#PALSE_statistic_handle.gnuplot2d(, , "q1.eps")
#PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, nb_interface_atoms_AB, "q1.eps")
#PALSE_statistic_handle.gnuplot2d(nb_interface_atoms_AB, nb_interface_atoms_Wi_AB, "q2.eps")
#PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, area_AB, "q3.eps")
