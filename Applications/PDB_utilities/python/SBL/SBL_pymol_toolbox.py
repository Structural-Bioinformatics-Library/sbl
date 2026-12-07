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
            pymol_cmd.orient("protein_only")
            pymol_cmd.zoom("protein_only")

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
    # Selection is made in three steps:
    # 1. filter the protein using chains if any
    # 2. create a selection for resids if any, and for the complement.
    # 3. render the resids in carton+sticks, and the complement in cartoon mode
    # 4. use AFcol if passed

    @staticmethod
    def select_residue_ranges(selection_name, base_selection, ranges):
        if not ranges:
            pymol_cmd.select(selection_name, "none")
            return

        range_parts = [f"(resi {start}-{end})" for start, end in ranges]
        selection_str = " or ".join(range_parts)



    @staticmethod
    def pymol_render_many_bis(fpaths_pdb, odir, B_factor_range, resids_ranges=None, AF_coloring=False, chains=None, verbose=False):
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
        if resids_ranges is not None:
            imin = resids_ranges[0][0]; imax = resids_ranges[-1][1]
            suffix = "-struct-pLDDT-resids-%s-%s.png" % (imin, imax)

        elif B_factor_range is not None:
            suffix = "-struct-pLDDT-values-%s-%s.png" % (str(int(B_factor_range[0])), str(int(B_factor_range[1])))
        else:
            suffix = "-struct.png"

        ofpaths = []
        for fpath_pdb in fpaths_pdb:
            ofname = re.sub(r"\.pdb", suffix, os.path.split(fpath_pdb)[1] )
            ofpath = "%s/%s" % (odir, ofname)
            ofpaths.append(ofpath)

            ##---new start
            pymol_cmd.load(fpath_pdb, "structure")
            pymol_cmd.select("protein_only", "structure and polymer.protein")

            # 1. Principal selection: protein, optionally filtered by chains
            if chains is not None:
                #pdb.set_trace()
                chars = list(chains)
                chain_selection = " or ".join([f"chain {c}" for c in chars])
                pymol_cmd.select("principal", f"protein_only and ({chain_selection})")
            else:
                pymol_cmd.select("principal", "protein_only")

            # 2. Sub-selections: residues and complement
            if resids_ranges is not None and len(resids_ranges) > 0:
                #resid_str = "+".join(str(r) for r in resids)
                #pymol_cmd.select("selected_residues", f"principal and resi {resid_str}")
                range_parts = [f"(resi {start}-{end})" for start, end in resids_ranges]
                selection_str = " or ".join(range_parts)
                pymol_cmd.select("selected_residues", f"principal and ({selection_str})")
            else:
                pymol_cmd.select("selected_residues", "none")

            pymol_cmd.select("complement", "principal and not selected_residues")

            # Display
            pymol_cmd.hide("everything", "all")

            # Complement: transparent cartoon
            pymol_cmd.show("cartoon", "complement")
            pymol_cmd.set("cartoon_transparency", 0.65, "complement")

            # Selected residues: licorice-style sticks
            # Selected residues: keep cartoon + add licorice
            pymol_cmd.show("cartoon", "selected_residues")
            pymol_cmd.show("sticks", "selected_residues")
            pymol_cmd.set("stick_radius", 0.25, "selected_residues")

            # Coloring
            if AF_coloring:
                for sel in ["selected_residues", "complement"]:
                    pymol_cmd.color("blue",   f"{sel} and b > 89.999")
                    pymol_cmd.color("cyan",   f"{sel} and b > 69.000 and b < 90")
                    pymol_cmd.color("yellow", f"{sel} and b > 49.999 and b < 70")
                    pymol_cmd.color("orange", f"{sel} and b < 50")
            else:
                pymol_cmd.util.cbc("principal")

            pymol_cmd.orient("principal")
            pymol_cmd.zoom("principal")

            pymol_cmd.bg_color("white")
            pymol_cmd.png(ofpath, width=800, height=600, dpi=300, ray=1)
            pymol_cmd.delete("structure")
            ##---new end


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
