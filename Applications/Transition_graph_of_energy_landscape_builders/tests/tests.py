#!/usr/bin/python3

from SBL import TG_builders
from TG_builders import *


def test_from_DB():
    sbl_exe_name = "sbl-tg-builder-lrmsd.exe"
    odir = "tmp-results-db-lrmsd"

    tg = TG_builders.build_transition_graph_fromDB(sbl_exe_name,
                                        "../demos/data/bln69_database_minima_conformations.txt",  "../demos/data/bln69_database_minima_energies.txt",
                                        "../demos/data/bln69_database_transitions_conformations.txt",  "../demos/data/bln69_database_transitions_energies.txt",
                                        "../demos/data/bln69_database_transitions.txt",
                                        odir,
                                        "../demos/data/bln69_database_minima_weights.txt")
    print(tg)
    sblpyt.list_directory_content(odir)

def test_from_minima():
    sbl_exe_name = "sbl-tg-builder-lrmsd.exe"
    odir = "tmp-results-quench-lrmsd"

    tg = TG_builders.build_transition_graph_from_minima(sbl_exe_name,
                                                        "../demos/data/bln69_sampling_samples_conformations.txt", "../demos/data/bln69_sampling_samples_energies.txt",
                                                        "../demos/data/bln69_sampling_quenched_conformations.txt", "../demos/data/bln69_sampling_quenched_energies.txt",
                                                        "../demos/data/bln69_sampling_samples_to_quench.txt", odir)
    print(tg)
    sblpyt.list_directory_content(odir)

def test_from_sampling():
    sbl_exe_name = "sbl-tg-builder-euclid.exe"
    odir = "tmp-results-sampling"

    tg = TG_builders.build_transition_graph_from_sampling(sbl_exe_name, "../demos/data/himmelblau_rand_points.txt", "../demos/data/himmelblau_rand_heights.txt", odir)
    print(tg)

test_from_DB()
#test_from_minima()
#test_from_sampling()
