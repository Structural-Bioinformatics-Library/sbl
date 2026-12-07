import sys
import os
import matplotlib.pyplot as plt
import matplotlib.colors as cls
import panel as pn
import re

from SBL.supporting_functions import *
from SBL.nglwrp import *

data_dir = os.path.dirname(__file__) + "/data/"
support_dir = os.path.dirname(__file__) + "/support/"

class SpaceFillingFinderDashboard(AppStructureTemplate):
    def __init__(self, **params):
        super(SpaceFillingFinderDashboard, self).__init__(**params)

        self.salt_distance = pn.widgets.FloatSlider(name='SB bridges max distance (A)', start = 0., end = 12., value = 4.)

        # Configure figures
        self.gfig, self.gax = plt.subplots()
        self.bfig, self.bax = plt.subplots()
        self.figs = [self.gfig, self.bfig]
        self.axs = [self.gax, self.bax]

        self.axs[0].set_xticks([])
        self.axs[0].set_yticks([])
        self.axs[1].set_xticks([])
        self.axs[1].set_yticks([])

        self.initDashboard()

    def initParams(self):
        col = pn.Column()
        col.append(self.salt_distance)
        return col

    def resultSection(self):
        gtext = """This plot illustrates all residue-residue contacts between each pair of subunits. Each subunit is represented by a vertex. Edges represent interfaces between pairs of subunits. Each edge indicates the number of atoms involved and the number of connected components (patches) at this interface."""

        btext = """This plot illustrates salt and disulfide bridges (respectively SB and S-S) across a pair of subunits."""

        col = pn.Column()
        col.append("##Results")
        col.append("###Geometrical interfaces")
        col.append(pn.widgets.StaticText(value=gtext, width=500))
        col.append(self.gfig)
        col.append("###Biochemical interfaces")
        col.append(pn.widgets.StaticText(value=btext, width=500))
        col.append(self.bfig)
        return col

    def introBar(self):
        col = pn.Column()
        col.append('##Introduction')
        col.append(pn.Row(pn.pane.PNG(support_dir + "Space_filling_model_interface_finder_logo.png", width=300)))
        text = """<b>Which chains of a complex directly interact?</b><br>We use the <a href="https://sbl.inria.fr/doc/Space_filling_model_interface_finder-user-manual.html">sbl-bif-chainsW-atomic.exe</a> application to investigate geometrical and biochemical contacts between all chains of a proteic complex."""
        col.append(pn.Row(pn.widgets.StaticText(value=text)))
        col.append(self.example_button)
        return col

    def load_example(self):
        self.rcsb_input.value = "4d10"

    def executable_name(self):
        return "sbl-bif-chainsW-atomic.exe"

    def application_name(self):
        return 'Space filling model interface finder between all chains'

    def run_computation(self):

        if not os.path.exists(self.ifname):
            self.display_input_error("A structure must be selected prior to running the algorithm.")
            return

        cmd = [self.executable_name(),
               "-f", self.ifname,
               "-p", 4,
               "--salt-distance", self.salt_distance.value,
               "--directory", self.wdir + "/output",
               "--verbose",
               "--output-prefix",
               "--log"]

        success = self.run_core(cmd)

        if success:
            # find output files
            of_geom_dot = self.find_file_in_output_directory("vor_interfaces_graph.dot")
            of_geom_xml = self.find_file_in_output_directory("vor_interfaces_graph.xml")
            of_biochem_dot = self.find_file_in_output_directory("biochemical_interfaces_graph.dot")
            of_biochem_xml =  self.find_file_in_output_directory("biochemical_interfaces_graph.xml")

            # display figures
            self.display_graphs(of_geom_dot, of_biochem_dot)

            # update viewer
            pairs = self.find_pairs(of_biochem_xml)
            self.draw_pairs(pairs)

    def extract_simple_tag(self,text):
        return text.split(">")[1].split("<")[0]

    def find_pairs(self,of_xml):
        with open(of_xml) as f:
            pairs = []
            active = False
            for line in f:
                if "<edge_property" in line:
                    active = True
                    pair = []
                if "</edge_property" in line:
                    active = False
                    pairs.append(pair)
                if active:
                    try:
                        v = self.extract_simple_tag(line)
                    except:
                        pass
                    if "<chain_id" in line:
                        # This part has to go!
                        # It's compensating for an SBL format error
                        try:
                            vv = chr(int(v))
                        except:
                            vv = v
                        pair.append([vv])
                    elif "<res_id" in line or "<ins_code" in line:
                        if "<ins_code" in line:
                            try:
                                vv = chr(int(v))
                            except:
                                vv = v
                        else:
                            vv = v
                        pair[-1].append(vv)
        return pairs

    def draw_pairs(self,pairs):
        sele = ""
        seleCA = ""
        for pp in pairs:
            for p in pp:
                if p[2]:
                    if not p[2].strip():
                        p[2] = ""
                    else:
                        p[2] = "^"+p[2]
                sele += f"{p[1]}{p[2]}:{p[0]} or "
                seleCA += f"{p[1]}{p[2]}:{p[0]}.CA or "
        if sele:
            sele = sele[:-4]
            seleCA = seleCA[:-4]
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(name="Bridge residues", representation='licorice', properties={'sele': sele}, visible=True))
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(name="Bridge alpha C", representation='ball+stick', properties={'sele': seleCA, 'color' : 'lime', 'radius' : 0.7}, visible=True))
            self.ngl_html.update()
        return

    def display_graphs(self, of_geom_dot, of_biochem_dot):
        odir = self.wdir + "/output"

        def get_nb_chains(file_lines):
            nb_chains = 0
            for line in file_lines:
                s = re.search('''^[0-9]*\[label''', line)
                if s :
                    nb_chains += 1
            return nb_chains

        def update_color_geom(file_lines, colormap):
            nb_chains = get_nb_chains(file_lines)
            chain_id = 0
            for l_i, line in enumerate(file_lines):
                s = re.search('''^[0-9]*\[label=[A-Z]*''', line)
                if s :
                    file_lines[l_i] = re.sub('''label=([A-Z]*)''', '''label=\g<1>, style=filled, fillcolor="''' + cls.rgb2hex(colormap(chain_id  / (nb_chains - 1))) + '''"''', line)
                    chain_id += 1
            return file_lines

        def update_color_biochem(file_lines, colormap):
            nb_chains = get_nb_chains(file_lines)
            chain_id = 0
            for l_i, line in enumerate(file_lines):
                s = re.search('''^[0-9]*\[label=[A-Z]*''', line)
                if s :
                    file_lines[l_i] = re.sub('''label=("[A-Z]*, [0-9]* \/ [0-9]*")''', '''label=\g<1>, style=filled, fillcolor="''' + cls.rgb2hex(colormap(chain_id  / (nb_chains - 1))) + '''"''', line)
                    chain_id += 1
            return file_lines

        def update_color_dot_file(file, colormap, type) :
            file_handle = open(file, 'r')
            file_lines = file_handle.readlines()
            file_handle.close()

            if type == 'geom' :
                file_lines = update_color_geom(file_lines, colormap)
            elif type == 'biochem' :
                file_lines = update_color_biochem(file_lines, colormap)
            else :
                self.dlog("Issue with type of file")

            file_handle = open(file, 'w')
            file_handle.writelines(file_lines)
            file_handle.close()

        spectral = plt.get_cmap('Spectral')
        update_color_dot_file(of_geom_dot, spectral, 'geom')
        update_color_dot_file(of_biochem_dot, spectral, 'biochem')

        of_geom_svg = odir + "/*-geom_interfaces.svg"
        cmd = "dot -Tsvg %s -o %s" % (of_geom_dot, of_geom_svg)
        os.system(cmd)

        of_biochem_svg = odir + "/*-biochem_interfaces.svg"
        cmd = "dot -Tsvg %s -o %s" % (of_biochem_dot, of_biochem_svg)
        os.system(cmd)

        for idash, svg_file_path in [(3, of_geom_svg), (6, of_biochem_svg)]:
            self.result_section[idash] = SVGViewer(svg_file_path)

app = SpaceFillingFinderDashboard(header_background='red')
app.servable()
