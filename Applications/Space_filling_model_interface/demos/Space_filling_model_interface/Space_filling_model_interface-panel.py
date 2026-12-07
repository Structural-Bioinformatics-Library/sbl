import sys
import os
import glob
import xml.etree.ElementTree as ET
import panel as pn
import pandas as pd
import numpy as np
from bokeh.models.widgets.tables import NumberFormatter
from SBL.PALSE import *

from supporting_functions import *
from nglwrp import *

data_dir = os.path.dirname(__file__) + "/data/"
support_dir = os.path.dirname(__file__) + "/support/"

class SpaceFillingDashboard(AppStructureTemplate):
    def __init__(self, **params):
        super(SpaceFillingDashboard, self).__init__(**params)

        # User-defined parameters
        ## Selections of chains for the 2 partners
        self.sel_A = pn.widgets.MultiChoice(name="Selection A")
        self.sel_B = pn.widgets.MultiChoice(name="Selection B")

        # Configure figures
        self.ab_interface_df = pd.DataFrame(
            columns=["# of patches", "# of contacts", "Area (angstrom^2)"],
            index =['AB'],
            dtype=np.int32
        )
        self.ab_interface_tb = DisplayTabulator(
            self.ab_interface_df,
            formatters = {
                "# of patches": NumberFormatter(format='0'),
                "# of contacts": NumberFormatter(format='0'),
                "Area (angstrom^2)": NumberFormatter(format='0.00')
            }
        )
        
        self.awbw_interface_patches_df = pd.DataFrame(
            columns=["# of patches"],
            index =['AWBW'],
            dtype=np.int32
        )
        self.awbw_interface_patches_tb = DisplayTabulator(
            self.awbw_interface_patches_df,
            formatters = {
                "# of patches": NumberFormatter(format='0')
            }
        )
        self.awbw_interface_df = pd.DataFrame(
            columns=["# of contacts", "Area (angstrom^2)"],
            index=["A", "B"],
            dtype=np.int32
        )
        self.awbw_interface_tb = DisplayTabulator(
            self.awbw_interface_df,
            show_index=True,
            formatters = {
                "# of contacts": NumberFormatter(format='0'),
                "Area (angstrom^2)": NumberFormatter(format='0.00')
            }
        )

        self.abw_interface_patches_df = pd.DataFrame(
            columns=["# of patches"],
            index =['ABW'],
            dtype=np.int32
        )
        self.abw_interface_patches_tb = DisplayTabulator(
            self.awbw_interface_patches_df,
            formatters = {
                "# of patches": NumberFormatter(format='0')
            }
        )
        self.abw_interface_df = pd.DataFrame(
            columns=["# of contacts", "Area (angstrom^2)"],
            index=["A", "B"],
            dtype=np.int32            
        )
        self.abw_interface_tb = DisplayTabulator(
            self.abw_interface_df,
            show_index=True,
            formatters = {
                "# of contacts": NumberFormatter(format='0'),
                "Area (angstrom^2)": NumberFormatter(format='0.00')
            }
        )

        self.atomic_statistics_df = pd.DataFrame(
            columns=["AB Interface", "AW-BW Interface", "ABW Interface"],
            index=["Number of atoms", "Number of atoms of A", "Number of atoms of B", "Number of water molecules", "Number of contacts", "Number of buried atoms of A", "Number of exposed atoms of A", "Number of buried atoms of B", "Number of exposed atoms of B", "Total perimeter"],
            dtype=np.int32
        )
        self.atomic_statistics_table = DisplayTabulator(
            self.atomic_statistics_df,
            show_index=True,
            formatters = {
                "AB Interface": NumberFormatter(format='0'),
                "AW-BW Interface": NumberFormatter(format='0'),
                "ABW Interface": NumberFormatter(format='0')
            }
        )

        self.rcsb_input_watcher = self.rcsb_input.param.watch(self._update_selector, 'value', onlychanged=True)
        self.file_input_watcher = self.file_input.param.watch(self._update_selector, 'value', onlychanged=True)

        self.initParams()
        self.initDashboard()

    def initParams(self):
        col = pn.Column()
        col.append(pn.Row(self.sel_A))
        col.append(pn.Row(self.sel_B))

        return col

    def introBar(self):
        text = """<b>How do chains of a complex directly interact?</b><br>

    We use the <a href="https://sbl.inria.fr/doc/Space_filling_model_interface-user-manual.html">sbl-intervor-ABW-atomic.exe</a> application to investigate the Voronoi interface between two sets of chains.
"""
        col = pn.Column()
        col.append('##Introduction')
        col.append(pn.Row(pn.pane.PNG(support_dir + "Space_filling_model_interface_logo.png", width=300)))
        col.append(pn.Row(pn.widgets.StaticText(value=text)))
        col.append(self.example_button)
        return col

    def load_example(self):
        self.rcsb_input.value = "1vfb"
        self.sel_A.value = ['A', 'B']
        self.sel_B.value = ['C']

    def executable_name(self):
        return "sbl-intervor-ABW-atomic.exe"

    def application_name(self):
        return 'Space filling model interface'

    def run_computation(self):

        if not os.path.exists(self.ifname):
            self.display_input_error("A structure must be selected prior to running the algorithm.")
            return

        cmd = [self.executable_name(),
                   "-f", self.ifname,
                   "-P", self.sel_A.value,
                   "-P", self.sel_B.value,
                   "-p", 4,
                   "--interface-viewer", "pymol",
                   "--directory", self.wdir + "/output",
                   "--verbose",
                   "--output-prefix",
                   "--log"]

        success = self.run_core(cmd)

        if success:
            triangles_fn = self.find_file_in_output_directory(".py")
            if triangles_fn == "ERROR":
                msg = "No interaction between the two chains."
                self.display_output_error(msg)
            else:
                (triangles, colors) = self.find_triangles(triangles_fn)
                self.draw_triangles(triangles, colors)
                self.update_table()

    def water_particles(self, interface, tree, water_particle_ids) :
        root = tree.getroot()
        water_particle_set = set()
        for interface_output in root.findall(".//" + interface + "_interface_output"):
            for contact in interface_output.findall(".//contact"):
                # There are 2 and only 2 particles for this type of contacts (AW-BW)
                p1 = contact.find('particle_1').get('object_id_reference')
                if  p1 == None :
                    p1 = contact.find('particle_1').get('object_id')

                p2 = contact.find('particle_2').get('object_id_reference')
                if  p2 == None :
                    p2 = contact.find('particle_2').get('object_id')

                if p1 in water_particle_ids.keys() :
                    water_particle_set.add(water_particle_ids[p1])
                if p2 in water_particle_ids.keys() :
                    water_particle_set.add(water_particle_ids[p2])
        return water_particle_set

    def water_particle_ids(self, tree) :
        root = tree.getroot()
        water_particle_ids = {}
        for particle in root.findall(".//residue_name[.='HOH']/.."):
            water_particle_ids[particle.get('object_id')] = particle.find('residue_sequence_number').text + ":" + particle.find('chain_identifier').text + "." + particle.find('atom_name').text
        return water_particle_ids
        
    def update_table(self):
        database = PALSE_xml_DB()
        database.load_from_directory(self.wdir + "/output/","./*interfaces.xml")
        
        pathname = self.wdir + "/output/*" + "interfaces.xml"
        files = glob.glob(pathname)
        tree = ET.parse(files[0])
        water_particle_ids = self.water_particle_ids(tree)
        
        def values(interface):
            vals = {}
            vals["number_of_particles"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles", float))[0]
            vals["number_of_particles_of_first_partner"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles_of_first_partner", float))[0]
            vals["number_of_particles_of_second_partner"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles_of_second_partner", float))[0]
            vals["number_of_water_molecules"] = len(self.water_particles(interface, tree, water_particle_ids))
            vals["number_of_contacts"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_contacts", float))[0]
            vals["number_of_buried_particles_A"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_buried_particles_A", float))[0]
            vals["number_of_exposed_particles_A"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_exposed_particles_A", float))[0]
            vals["number_of_buried_particles_B"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_buried_particles_B", float))[0]
            vals["number_of_exposed_particles_B"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_exposed_particles_B", float))[0]
            vals["total_perimeter"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/total_perimeter", float))[0]
            return vals

        try:
            self.atomic_statistics_df["AB Interface"] = values("AB").values()
        except:
            pass

        try:
            self.atomic_statistics_df["AW-BW Interface"] = values("AW-BW").values()
        except:
            pass

        try:
            self.atomic_statistics_df["ABW Interface"] = values("ABW").values()
        except:
            pass

        logfname = self.find_file_in_output_directory('__log.txt')
        with open(logfname) as lf:
            section = 0
            subsection = 0
            for line in lf:
                fields = line.split()
                if line.startswith('Bicolor interface AB statistics:') or line.startswith('Empty bicolor interface AB')\
                   or line.startswith('Mediated interface AW-BW statistics:') or line.startswith('Empty mediated interface AW-BW') \
                   or line.startswith('Tricolor interface ABW statistics:') or line.startswith('Empty tricolor interface ABW'):
                    section += 1
                    subsection = 0
                if line.startswith("-- number of contacts per connected component with interface area (in squared Angstrom):") \
                   or line.startswith("-- size of frontier per connected component with perimeter (in Angstrom):") \
                   or line.startswith("-- mean signed curvature per connected component (both sides):") \
                   or line.startswith("-- mean unsigned curvature per connected component (both sides):") \
                   or line.startswith("-- number of contacts (A side) per connected component with interface area (in squared Angstrom)") \
                   or line.startswith("-- number of contacts (B side) per connected component with interface area (in squared Angstrom)") \
                   or line.startswith("-- size of frontier per connected component with perimeter (in Angstrom):") :
                    subsection += 1

                if line.startswith("-- number of connected components:"):
                    if section == 1:
                        self.ab_interface_df['# of patches']['AB'] = int(fields[-1])
                    if section == 2:
                        self.awbw_interface_patches_df['# of patches']['AWBW'] = int(fields[-1])
                    if section == 3:
                        self.abw_interface_patches_df['# of patches']['ABW'] = int(fields[-1])

                if line.startswith("-- -- Total:"):
                    if section == 1 and subsection == 1:
                        self.ab_interface_df['# of contacts']['AB'] = int(fields[-2].strip("(,"))
                        self.ab_interface_df['Area (angstrom^2)']['AB'] = float(fields[-1].strip(")"))
                    if section == 2 and subsection == 1:
                        self.awbw_interface_df['# of contacts']['A'] = int(fields[-2].strip("(,"))
                        self.awbw_interface_df['Area (angstrom^2)']['A'] = float(fields[-1].strip(")"))
                    if section == 2 and subsection == 2:
                        self.awbw_interface_df['# of contacts']['B'] = int(fields[-2].strip("(,"))
                        self.awbw_interface_df['Area (angstrom^2)']['B'] = float(fields[-1].strip(")"))
                    if section == 3 and subsection == 1:
                        self.abw_interface_df['# of contacts']['A'] = int(fields[-2].strip("(,"))
                        self.abw_interface_df['Area (angstrom^2)']['A'] = float(fields[-1].strip(")"))
                    if section == 3 and subsection == 2:
                        self.abw_interface_df['# of contacts']['B'] = int(fields[-2].strip("(,"))
                        self.abw_interface_df['Area (angstrom^2)']['B'] = float(fields[-1].strip(")"))


        self.atomic_statistics_table.value = self.atomic_statistics_df
        self.ab_interface_tb.value =  self.ab_interface_df
        self.awbw_interface_patches_tb.value =  self.awbw_interface_patches_df
        self.awbw_interface_tb.value =  self.awbw_interface_df
        self.abw_interface_patches_tb.value =  self.abw_interface_patches_df
        self.abw_interface_tb.value =  self.abw_interface_df


    def find_triangles(self, fn):
        triangles = []
        colors = []
        with open(fn, 'r') as f:
            token = False
            for line in f:
                if line.strip().startswith("if"):
                    token = True
                    continue
                if token:
                    if "TRIANGLES" in line:
                        v1 = [float(x.replace(",", "")) for x in line.split()[9:12]]
                        v2 = [float(x.replace(",", "")) for x in line.split()[13:16]]
                        v3 = [float(x.replace(",", "")) for x in line.split()[17:20]]
                        triangles.append([v1, v2, v3])
                        colors.append([float(x.replace(",", "")) for x in line.split()[5:8]])
                    token = False
        return (triangles, colors)

    def draw_interfaces(self):
        database = PALSE_xml_DB()
        database.load_from_directory(self.wdir + "/output/","./*interfaces.xml")

        def selection(interface, chains):
            atom_name = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_details/connected_component/particles/particle/atom_name"))
            residue_sequence_number = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_details/connected_component/particles/particle/residue_sequence_number", int))
            chain_identifier = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_details/connected_component/particles/particle/chain_identifier"))
            selection = " or ".join([str(a) + ":" + str(b) + "." + str(c)  for (a, b, c) in zip(residue_sequence_number, chain_identifier, atom_name) if b in chains])
            return selection

        try:
            AWBW_A_sele = selection("AW-BW", self.sel_A.value)
            AWBW_B_sele = selection("AW-BW", self.sel_B.value)
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='ball+stick', name="A of AW interface", visible=True, properties={'sele': AWBW_A_sele, 'color': 'red', 'radius': 1.}))
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='ball+stick', name="B of BW interface", visible=True, properties={'sele': AWBW_B_sele, 'color': 'blue', 'radius': 1.}))
        except:
            pass 

        try:
            AB_A_sele = selection("AB", self.sel_A.value)
            AB_B_sele = selection("AB", self.sel_B.value)
            light_red = "#fc9680"
            light_blue = "#8082fc"
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='ball+stick', name="A of AB interface", visible=True, properties={'sele': AB_A_sele, 'color': light_red, 'radius': 1.}))
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='ball+stick', name="B of AB interface", visible=True, properties={'sele': AB_B_sele, 'color': light_blue, 'radius': 1.}))
        except:
            pass

        # Recovers interfaces description result file and get all water molecules part of the interface
        pathname = self.wdir + "/output/*" + "interfaces.xml"
        files = glob.glob(pathname)
        tree = ET.parse(files[0])
        # Creates a selection to display water molecules
        residue_sequence_number = []
        chain_identifier = []
        atom_name = []

        water_particle_ids = self.water_particle_ids(tree)
        water_particle_set = self.water_particles("AW-BW", tree, water_particle_ids)        
        if water_particle_set:
            water_selection = " or ".join(water_particle_set)
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='ball+stick', name="Water molecules at the interface AW-BW", visible=True, properties={'sele': water_selection, 'representation': 'ball+stick', 'color': 'grey', 'radius': 1.}))

        self.ngl_html.update()


    def draw_triangles(self, triangles, colors):
        mesh = []
        cols = []
        for (t, c) in zip(triangles, colors):
            mesh += sum(t, [])
            cols += c * 3
        self.ngl_html.add_mesh_structure("AW-BW interface", mesh, cols)
        self.draw_interfaces()

    def _update_selector(self, a=None):
        self.chains = []
        with open(self.wdir + "/input/structure.pdb") as f:
            for line in f:
                if line.startswith("ATOM"):
                    ch = line[21]
                    if ch not in self.chains:
                        self.chains.append(ch)
        self.sel_A.options = self.chains
        self.sel_B.options = self.chains

    def make_graphs(self,pdbid,of_interf_dot,of_biochem_dot):
        pdb_prefix = os.path.basename(pdbid).rsplit(".")[0]
        ifname = data_dir + "%s" % pdbid
        odir = self.wdir + "/output"

        img_format ="png"

        # Set resolution if it's not there
        RESOLUTION = 300
        for dotfn in [of_interf_dot, of_biochem_dot]:
            lines = []
            with open(dotfn) as dotf:
                for line in dotf:
                    lines.append(line)
                    if line.startswith("graph") and line.strip() and line.strip()[-1] == "{":
                        lines.append(f"graph [dpi = {RESOLUTION}];\n")
            with open(dotfn, 'w') as dotf:
                dotf.write("".join(lines))

        # plot and display image
        of_geom_png = "%s-geom_interfaces.%s" % (pdb_prefix,img_format)
        cmd = "dot -T%s %s -o %s" % (img_format,of_interf_dot,of_geom_png)
        os.system(cmd)

        print("Interfaces within chains of   PDB file:")
        #img_geom = Image(filename = of_geom_png, width=300, height=300);  display(img_geom)

        # plot and display image
        of_biochem_png = "%s-biochem_interfaces.%s" % (pdb_prefix,img_format)
        cmd = "dot -T%s %s -o %s" % (img_format,of_biochem_dot, of_biochem_png)
        os.system(cmd)

        print("S-S bonds and salt bridges within PDB file:")
        #img_biochem = Image(filename = of_biochem_png, width=300, height=300); display(img_biochem)

        for png_fn in [of_geom_png, of_biochem_png]:
            cmd = "cp {0} {1}".format(png_fn, odir)
            os.system(cmd)

        for idash, png_fn in [(3, of_geom_png), (6, of_biochem_png)]:
            im = Image.open(png_fn)
            sz = im.size
            if np.argmax(sz) == 0 and sz[0] > 500:
                self.result_section[idash] =  pn.pane.PNG(png_fn, width=400, scale_width=True)
            elif np.argmax(sz) == 1 and sz[1] > 400:
                self.result_section[idash] =  pn.pane.PNG(png_fn, height=500, scale_height=True)
            else:
                self.result_section[idash] =  pn.pane.PNG(png_fn)

    def resultSection(self):
        col = pn.Column()
        col.append("##Results")
        col.append("#### AB interface statistics")
        col.append(self.ab_interface_tb)
        col.append("#### AW and BW interface statistics")
        col.append(self.awbw_interface_patches_tb)
        col.append(self.awbw_interface_tb)
        col.append("#### ABW interface statistics")
        col.append(self.abw_interface_patches_tb)
        col.append(self.abw_interface_tb)
        col.append("###Atomic statistics")
        col.append(self.atomic_statistics_table)
        return col

app = SpaceFillingDashboard(header_background='red')
app.servable()
