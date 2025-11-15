import re
import os
import pdb

import pymol
from pymol import cmd as pymol_cmd
from pymol import stored

class SBL_pymol_toolbox:

    @staticmethod
    def pymol_render(fpath_pdb, ofpath, verbose=False):

        # Start PyMOL in headless mode (without GUI)
        pymol.finish_launching(['pymol', '-qc'])  # '-qc' means quiet and no GUI

        # Load the PDB file
        pymol_cmd.load(fpath_pdb)
        pymol_cmd.show("cartoon") # Optional: apply any visualization style
        pymol_cmd.bg_color("white")  # Set background color to white
        pymol_cmd.png(ofpath, width=800, height=600, dpi=300, ray=1)  # ray=1 adds rendering

        # Quit PyMOL
        pymol_cmd.quit()
        if verbose:
            print("Dumped ", ofpath)


    #cmd.select("protein_only", "polymer.protein")  # Selects only the protein part
    #cmd.hide("everything", "all")  # Hide all atoms initially
    # odir not provided: that containing the PDF file is used
    @staticmethod
    def pymol_render_many(fpaths_pdb, odir, AF_coloring=False, verbose=False):
        # Start PyMOL in headless mode (without GUI)
        pymol.finish_launching(['pymol', '-qc'])  # '-qc' means quiet and no GUI

        MIN = 20; MAX=80

        ofpaths = []
        for fpath_pdb in fpaths_pdb:
            ofname = re.sub(r"\.pdb", "-struct.png", os.path.split(fpath_pdb)[1] )
            ofpath = "%s/%s" % (odir, ofname)
            ofpaths.append(ofpath)

            #pymol_cmd.load(fpath_pdb, "structure")
            #pymol_cmd.show("cartoon") # Optional: apply any visualization style
            pymol_cmd.load(fpath_pdb, "structure")

            pymol_cmd.select("protein_only", "polymer.protein")  # Selects only the protein part
            pymol_cmd.hide("everything", "all")  # Hide all atoms initially
            pymol_cmd.show("cartoon", "protein_only") # Optional: apply any visualization style

            # AF models: 50 70 90
            if AF_coloring:
                pymol_cmd.color("blue", "protein_only and b>89.999")  # Blue for B-factor < 50
                pymol_cmd.color("cyan", "protein_only and b>69.000 and b<90")  # Blue for B-factor < 50
                pymol_cmd.color("yellow", "protein_only and b>49.999 and b<70")  # Red for B-factor >= 50
                pymol_cmd.color("orange", "protein_only and b<50")  # Blue for B-factor < 50

            pymol_cmd.bg_color("white")  # Set background color to white
            pymol_cmd.png(ofpath, width=800, height=600, dpi=300, ray=1)  # ray=1 adds rendering
            pymol_cmd.delete("structure")

            if verbose:
                print("Dumped ", ofpath)
        # Quit PyMOL
        pymol_cmd.quit()
        return ofpaths

    #cmd.select("protein_only", "polymer.protein")  # Selects only the protein part
    #cmd.hide("everything", "all")  # Hide all atoms initially
    # odir not provided: that containing the PDF file is used
    @staticmethod
    def pymol_render_many_bis(fpaths_pdb, odir, B_factor_range, resids=None, AF_coloring=False, verbose=False):
        # Start PyMOL in headless mode (without GUI)
        pymol.finish_launching(['pymol', '-qc'])  # '-qc' means quiet and no GUI
        #B_factor_range = [int(x) for x in B_factor_range]
        if B_factor_range is not None and len(B_factor_range)==2:
            MIN =  min(B_factor_range[0], B_factor_range[1]); MAX = max(B_factor_range[0], B_factor_range[1])
        else:
            MIN=0; MAX=100

        # suffix = "-struct.png"
        # if B_factor_range is not None:
        #     suffix = "-struct-pLDDT%s-%s.png" % (str(int(B_factor_range[0])), str(int(B_factor_range[1])))
        if resids is not None:
            suffix = "-struct-pLDDT-resids-%s-%s.png" % (min(resids), max(resids))
        elif B_factor_range is not None:
            suffix = "-struct-pLDDT-values-%s-%s.png" % (str(int(B_factor_range[0])), str(int(B_factor_range[1])))
        else:
            suffix = "-struct.png"

        ofpaths = []
        for fpath_pdb in fpaths_pdb:
            ofname = re.sub(r"\.pdb", suffix, os.path.split(fpath_pdb)[1] )
            ofpath = "%s/%s" % (odir, ofname)
            ofpaths.append(ofpath)

            pymol_cmd.load(fpath_pdb, "structure")
            pymol_cmd.select("protein_only", "structure and polymer.protein")

            # if resids have been passed : use  them to filter
            if resids is not None:
                resid_str = "+".join(str(r) for r in resids)
                pymol_cmd.select("filtered", f"protein_only and  resi {resid_str}")
            # else: use the B_factor_range
            else:
                pymol_cmd.select("filtered", f"protein_only and b > {MIN} and b < {MAX}")


            # Hide everything, show only the filtered selection
            pymol_cmd.hide("everything", "all")
            pymol_cmd.show("cartoon", "filtered")

            # AF models: 50 70 90
            if AF_coloring:
                pymol_cmd.color("blue", "filtered and b>89.999")  # Blue for B-factor < 50
                pymol_cmd.color("cyan", "filtered and b>69.000 and b<90")  # Blue for B-factor < 50
                pymol_cmd.color("yellow", "filtered and b>49.999 and b<70")  # Red for B-factor >= 50
                pymol_cmd.color("orange", "filtered and b<50")  # Blue for B-factor < 50

            pymol_cmd.bg_color("white")  # Set background color to white
            pymol_cmd.png(ofpath, width=800, height=600, dpi=300, ray=1)  # ray=1 adds rendering
            pymol_cmd.delete("structure")

            if verbose:
                print("Dumped ", ofpath)
        # Quit PyMOL
        pymol_cmd.quit()
        return ofpaths

    @staticmethod
    def get_pLDDT_color(value):
        if value>=90:
            return "blue"
        elif value>=70:
            return "cyan"
        elif value>=50:
            return "yellow"
        else:
            return "orange"

    @staticmethod
    def pymol_render_many_with_Xtreme_Bfactors(fpaths_pdb, odir, B_factor_range=None, verbose=False):
        # Start PyMOL in headless mode (without GUI)
        pymol.finish_launching(['pymol', '-qc'])  # '-qc' means quiet and no GUI

        ofpaths = []
        suffix = "-struct.png"
        if B_factor_range is not None:
            suffix = "-struct-pLDDT%s-%s.png" % (str(int(B_factor_range[0])), str(int(B_factor_range[1])))

        for fpath_pdb in fpaths_pdb:
            ofname = re.sub(r"\.pdb", suffix, os.path.split(fpath_pdb)[1])
            ofpath = "%s/%s" % (odir, ofname)
            ofpaths.append(ofpath)

            pymol_cmd.load(fpath_pdb, "structure")
            pymol_cmd.select("protein_only", "polymer.protein")  # Selects only the protein part
            pymol_cmd.hide("everything", "all")  # Hide all atoms initially
            pymol_cmd.show("cartoon", "protein_only") # Optional: apply any visualization style

            # AF models: 50 70 90
            pymol_cmd.color("blue", "protein_only and b>89.999")  # Blue for B-factor < 50
            pymol_cmd.color("cyan", "protein_only and b>69.000 and b<90")  # Blue for B-factor < 50
            pymol_cmd.color("yellow", "protein_only and b>49.999 and b<70")  # Red for B-factor >= 50
            pymol_cmd.color("orange", "protein_only and b<50")  # Blue for B-factor < 50

            # Step 1: Identify the residue with the highest B-factor for Cα atoms
            #stored.b_factors = []
            #pymol_cmd.iterate("name CA", "stored.b_factors.append((resi, b))", space=stored)
            b_factors = []
            # nb: b is a string
            pymol_cmd.iterate("name CA", "b_factors.append((resi, b))", space={'b_factors': b_factors})
            b_factors = [[float(b[0]), b[1]] for b in b_factors]

            # Find the residue ID with the maximum B-factor
            highest_bfactor_residue = max(b_factors, key=lambda x: x[1])[0]
            lowest_bfactor_residue = min(b_factors, key=lambda x: x[1])[0]

            col_high = SBL_pymol_toolbox.get_pLDDT_color(highest_bfactor_residue)
            col_low  = SBL_pymol_toolbox.get_pLDDT_color(lowest_bfactor_residue)

            # Step 2: Select the backbone atoms (N, CA, C) of the identified residue
            pymol_cmd.select("backbone_highest_bfactor", f"resi {highest_bfactor_residue} and name N+CA+C")
            pymol_cmd.select("backbone_lowest_bfactor", f"resi {lowest_bfactor_residue} and name N+CA+C")

            # Step 3: Apply a rendering style to highlight the selected backbone atoms
            pymol_cmd.show("sphere", "backbone_highest_bfactor")
            pymol_cmd.color(col_high, "backbone_highest_bfactor")

            pymol_cmd.show("sphere", "backbone_lowest_bfactor")
            pymol_cmd.color(col_low, "backbone_lowest_bfactor")

            # selection if a B factor range was passed
            if B_factor_range is not None:
                pymol_cmd.select("b_factor_range", f"(b > {B_factor_range[0]}) and (b < {B_factor_range[1]})")
                pymol_cmd.show("ribbon", "b_factor_range")
                pymol_cmd.color("orange", "b_factor_range")

            pymol_cmd.bg_color("white")  # Set background color to white
            pymol_cmd.png(ofpath, width=800, height=600, dpi=300, ray=1)  # ray=1 adds rendering
            pymol_cmd.delete("structure")
            if verbose:
                print("Dumped ", ofpath)

        # Quit PyMOL
        pymol_cmd.quit()
        return ofpaths
