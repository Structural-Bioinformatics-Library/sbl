#! /usr/bin/python

import re  #regular expressions
import sys #misc system
import os
import shutil # python 3 only
import matplotlib.pyplot as plt

import matplotlib.pyplot as plt
from PIL import Image

import pdb

odir = "results"
if not os.path.exists(odir): os.system( ("mkdir %s" % odir) )

# cell1
# i ##############################################################################
ifiles = ["data/1vfb.pdb",  "data/2ajf.pdb"]
partners = [("AB", "C"),   ("A", "E")]
def compute_AB_interface(ifile, partners, radius = 0., bsa = False):
    if not os.path.exists(odir): os.system( ("mkdir %s" % odir) )

    exe = shutil.which("sbl-intervor-ABW-atomic.exe")
    if not exe:
        print("Executable sbl-intervor-ABW-atomic.exe not found, exiting")
        return

    cmd = "%s -f %s -P %s -P %s --directory %s --verbose --output-prefix \
          --log --interface-viewer vmd --radius-water %f" \
          % (exe,ifile, partners[0], partners[1],odir, radius)
    if bsa:
        cmd += " --bsa"
    print(("Running %s" % cmd))

    pdb.set_trace()

    os.system(cmd)

    # list output files
    cmd = "ls %s" % odir
    ofnames = os.popen(cmd).readlines()
    print("\nAll output files:",ofnames)


def cell1():
    print("Marker : Calculation Started")
    #compute_AB_interface(ifiles[0], partners[0], 1.4, bsa = False) # True
    compute_AB_interface(ifiles[1], partners[1], 1.4)
    print("Marker : Calculation Ended")
cell1()



# cell1
# i ##############################################################################

def cell2():
    fig, ax = plt.subplots(2, 4, figsize=(15,15))
    map(lambda axi: axi.set_xticks([]), ax.ravel())

    images_1vfb = ["fig/1vfb-complex.png", "fig/1vfb-interface-atoms.png", "fig/1vfb-voronoi-interface.png", "fig/1vfb-interface-residues-all-atoms.png"]
    images_2ajf = ["fig/2ajf-complex.png", "fig/2ajf-interface-atoms.png", "fig/2ajf-voronoi-interface.png",     "fig/2ajf-interface-residues-all-atoms.png"]

    print("Top row: antibody-antigen complex")
    print("Top row: portion of spike of SARS-COV-2 in complex with its RBD")

    for i in range(0,4):
        ax[0, i].set_xticks([]); ax[0, i].set_yticks([])
        ax[0, i].imshow( Image.open(images_1vfb[i]) )

        ax[1, i].set_xticks([]); ax[1, i].set_yticks([])
        ax[1, i].imshow( Image.open(images_2ajf[i]) )

    fig.show()
cell2()
