
import os
import subprocess
import shutil
from SBL import SBL_PPIN_analysis
from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import SBL_PPIN_gene_to_protein
from SBL_PPIN_gene_to_protein import *

from SBL import SBL_PPIN_gene_radar_scatter_plot
from SBL_PPIN_gene_radar_scatter_plot import PPIN_gene_radar, PPIN_gene_radar_scatter_plot


def test_preprocessing():
    genes  = [line.rstrip() for line in open("data/proteins-targets-apoptosis-103-entries.in").readlines()]
    print(genes)
    translator = PPIN_GeneProteinTranslator('hsapiens', direction='protein2gene')
    translations = translator.translate(genes)
    print(translations)
    translations.summary()


def test_markov_chains_generation():
    odir = "test5s"
    if os.path.exists(odir):
        pass
        #os.system( ("rm -rf %s" % odir))
    os.system( ("mkdir -p %s" % odir))

    pgo = PPIN_general_options()
    pgo.set("odir_main", odir)
    pgo.set("ifn_ppi_graph", "data/MINT-ppin-human-july-2019-weighted-acyclic.in")
    pgo.set("ifn_sources",  "data/proteins-sources-example-5-entries.in")
    pgo.set("ifn_targets", "data/proteins-targets-apoptosis-103-entries-fixed.in")
    pgo.set("idn_pathways", "data/pathways")
    pgo.set("restart_proba", [0.01, 0.3])
    pgo.set("sym_mode", ['ST', 'TS'])

    proj = PPIN_analysis(pgo)
    proj.prepare_input_output_directories()

    proj.run_step1()

# Individual tests
test_preprocessing()
test_markov_chains_generation()
