#!/usr/bin/python3

import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

#from SBL import sbl_jupyter as sblj
from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import PALSE
from PALSE import *

import numpy as np
import matplotlib.pyplot as plt



def process_two_structures(ifname1, ifname2, use_cd=False):
    odir = "results/conformations-sfd"
    if use_cd:
        odir = "results/conformations-cd"

    if os.path.exists(odir):
        os.system( ("rm %s" % odir) )
    os.system( ("mkdir -p %s" % odir) )

    # check executable exists and is visible
    exe = shutil.which("sbl-structural-motifs-conformations.exe")
    print( ("Using executable %s\n" % exe) )


    # run command
    cmd = "sbl-structural-motifs-conformations.exe --dist-threshold 10 --lrmsd-threshold 0.5 --size-diff 5 --allow-incomplete-chains\
        --pdb-file %s --chains A --pdb-file %s --chains A --directory-output %s  --module-uid --log" % (ifname1, ifname2, odir)

    if use_cd:
        cmd += " --use-cd-filtration"

    print(cmd)
    os.system(cmd)

    # list output files
    cmd = "ls %s" % odir
    ofnames = os.popen(cmd).readlines()

    # find the lof file and display log file
    sblpyt.show_log_file(odir)
    return odir

def stats_on_seed_alignment(odir):
    log_file = open( ( "%s/sbl-structural-motifs-conformations__log.txt" % odir) )

    #recover the stats from the log file with regular expressions
    #these stats will be displayed first, we can break after recovering lrmsd
    size_re = re.compile("Alignment length: (\d+)")
    lrmsd_re = re.compile("Alignment lRMSD : (\d+\.\d+)")
    seed_size = 0
    seed_lrmsd = 0
    for line in log_file:
        size_line = size_re.search(line)
        lrmsd_line = lrmsd_re.search(line)
        if(size_line):
            seed_size = int(size_line.group(1))
        if(lrmsd_line):
            seed_lrmsd = float(lrmsd_line.group(1))
            break

    print("Seed alignment size: %s\nSeed alignment lRMSD: %s\n" % (seed_size, seed_lrmsd))
    return (seed_size, seed_lrmsd)




def motifs_size_vs_lrmsd_sacetter_plot(odir, seed_size, seed_lrmsd):
    print("Scatter plot for motifs: lrmsd vs motifs size:")
    data_base = PALSE_xml_DB()
    data_base.load_from_directory(odir, "sbl-structural-motifs-conformations__persistent_motifs.xml")

    reference_lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_database("reference_lrmsd", float))
    persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_elements_from_database("persistent_motif"))

    lrmsd_stats = []
    size_stats = []
    lrmsd_set = set()
    for pm in persistent_motifs:
        motif_index = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "motif_index"))
        size = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "alignment_size", int))
        lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "lrmsd", float))

        #to avoid redundant motifs
        if lrmsd[0] in lrmsd_set :
            continue
        lrmsd_set.add(lrmsd[0])
        lrmsd_stats.append(lrmsd[0])
        size_stats.append(size[0])

    plt.axvline(x=seed_lrmsd, color='red')
    plt.axhline(y=seed_size, color='red')
    plt.scatter(lrmsd_stats, size_stats, marker='+')
    plt.xlabel('lRMSD')
    plt.ylabel('Size')
    plt.show()
    return (lrmsd_stats, size_stats)

# score plot
def score_plot(odir):
    print("Score plot:")
    score = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__score.txt" % odir), unpack=True)
    plt.plot(score)
    plt.xlabel('CA rank')
    plt.ylabel('s_ij')
    plt.show()


def CA_distance_plot(odir):
    print("CA distance plots:")

    CA_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__CA_distance_one.txt" % odir), unpack=True)
    CA_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__CA_distance_two.txt" % odir), unpack=True)

    plt.subplot(121)
    plt.plot(CA_one)
    plt.xlabel('CA rank')
    plt.ylabel('|CA_i - CA_j|')
    plt.subplot(122)
    plt.plot(CA_two)
    plt.xlabel('CA rank')
    plt.ylabel('|CA_i\' - CA_j\'|')
    plt.tight_layout()
    plt.show()


def sequence_shift_plot(odir):

    print("Sequence shift plots:")
    seqshift_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__resid_diff_one.txt" % odir), unpack=True)
    seqshift_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__1__resid_diff_two.txt" % odir), unpack=True)

    plt.subplot(121)
    plt.plot(seqshift_one)
    plt.xlabel('CA rank')
    plt.ylabel('|i - j|')
    plt.subplot(122)
    plt.plot(seqshift_two)
    plt.xlabel('CA rank')
    plt.ylabel('|i\' - j\'|')
    plt.tight_layout()
    plt.show()

def plot_persistence_diagrams(odir):
    print("Persistence diagrams:")
    pd_one = np.loadtxt( ("%s/sbl-structural-motifs-conformations__2__persistence_diagram.txt" % odir), unpack=True)
    pd_two = np.loadtxt( ("%s/sbl-structural-motifs-conformations__3__persistence_diagram.txt" % odir), unpack=True)

    plt.scatter(pd_one[1], pd_one[2], marker="+")
    plt.scatter(pd_two[1], pd_two[2], marker="+", color="red")
    plt.show()

# Final function
#i################################################################################
def perform_analysis(odir):
    (seed_size, seed_lrmsd) = stats_on_seed_alignment(odir)

    (lrmsd_stats, size_stats) = motifs_size_vs_lrmsd_sacetter_plot(odir, seed_size, seed_lrmsd)

    score_plot(odir)
    CA_distance_plot(odir)
    sequence_shift_plot(odir)

    #plot_persistence_diagrams(odir)

    print("Disconnectivity forest and persistence diagram for both structures:")
    images = []
    images.append( sblpyt.find_and_convert("__2__disconnectivity_forest.eps", odir, 100) )
    images.append( sblpyt.find_and_convert("__3__disconnectivity_forest.eps", odir, 100) )

    images.append( sblpyt.find_and_convert("__2__persistence_diagram.pdf", odir, 100) )
    images.append( sblpyt.find_and_convert("__3__persistence_diagram.pdf", odir, 100) )
    #sblpyt.show_row_n_images(images, 100)
    return (lrmsd_stats, size_stats)


# Pareto
#i################################################################################

def compute_pareto_envelope(lrmsd_stats, size_stats):
    #create motif points
    motif_points = [[lrmsd_stats[i], size_stats[i]] for i in range(0, len(lrmsd_stats))]

    #sort motifs by increasing lRMSD
    motif_points = sorted(motif_points, key=lambda motifs: motifs[0])

    #find dominated points
    dominated_points = []
    for i in range(0, len(motif_points)):
        for j in range(i+1, len(motif_points)):
            if(motif_points[i][1] >= motif_points[j][1]):
                dominated_points.append(motif_points[j])

    #exclude them from the pareto envelope
    pareto_envelope = list(zip(*[motif for motif in motif_points if (motif not in dominated_points)]))
    motif_points = list(zip(*motif_points))

    # just for plotting purposes  (so the limits are will defined)
    min_lrmsd = min(pareto_envelope[0])
    pareto_envelope[0] = [min_lrmsd] + list(pareto_envelope[0])
    pareto_envelope[1] = [0] + list(pareto_envelope[1])

    return motif_points, pareto_envelope

def pareto(cd_lrmsd_stats, cd_size_stats, sfd_lrmsd_stats, sfd_size_stats):
    #just to define the bounds of the pareto envelope (for esthetic purposes)
    max_lrmsd = max(max(cd_lrmsd_stats), max(sfd_lrmsd_stats))
    max_size = max(max(cd_size_stats), max(sfd_size_stats))

    cd_motif_points, cd_pareto_env = compute_pareto_envelope(cd_lrmsd_stats, cd_size_stats)
    sfd_motif_points, sfd_pareto_env = compute_pareto_envelope(sfd_lrmsd_stats, sfd_size_stats)

    cd_pareto_env[0].append(max_lrmsd+5)
    cd_pareto_env[1].append(max(cd_pareto_env[1]))
    sfd_pareto_env[0].append(max_lrmsd+5)
    sfd_pareto_env[1].append(max(sfd_pareto_env[1]))

    plt.plot(cd_pareto_env[0], cd_pareto_env[1])
    plt.scatter(cd_motif_points[0], cd_motif_points[1])

    plt.plot(sfd_pareto_env[0], sfd_pareto_env[1], color='red')
    plt.scatter(sfd_motif_points[0], sfd_motif_points[1], color='red')

    plt.xlabel('lRMSD')
    plt.ylabel('Size')

    plt.show()



# sfd
#i################################################################################
ifname1 = "data/1SVB.pdb"
ifname2 = "data/1URZ.pdb"
odir_sfd = process_two_structures(ifname1, ifname2) #, use_cd=True)

(lrmsd_stats_sfd, size_stats_sfd) = perform_analysis(odir_sfd)

ifname1 = "data/1SVB.pdb"
ifname2 = "data/1URZ.pdb"
odir_cd = process_two_structures(ifname1, ifname2, use_cd=True)

(lrmsd_stats_cd, size_stats_cd) = perform_analysis(odir_cd)

pareto(lrmsd_stats_cd, size_stats_cd, lrmsd_stats_sfd, size_stats_sfd)

# cd
#i################################################################################
