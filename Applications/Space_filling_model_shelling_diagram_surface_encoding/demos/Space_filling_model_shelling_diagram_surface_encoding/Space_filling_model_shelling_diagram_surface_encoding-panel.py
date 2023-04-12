import sys
import os
import re
import glob
import panel as pn
import matplotlib.pyplot as plt
import matplotlib.colors as cls
import xml.etree.ElementTree as ET
import subprocess

from supporting_functions import *
from nglwrp import *

data_dir = os.path.dirname(__file__) + "/data/"
support_dir = os.path.dirname(__file__) + "/support/"

class SpaceFillingShellingDashboard(AppStructureTemplate):
    def __init__(self, **params):
        super(SpaceFillingShellingDashboard, self).__init__(**params)

        # Configure figures
        self.gfig, self.gax = plt.subplots()
        self.bfig, self.bax = plt.subplots()
        self.figs = [self.gfig, self.bfig]
        self.axs = [self.gax, self.bax]

        self.axs[0].set_xticks([])
        self.axs[0].set_yticks([])
        self.axs[1].set_xticks([])
        self.axs[1].set_yticks([])

        self.forest_comparison_result = pn.widgets.StaticText(value="<h4>Dissimilarity score:- </h4>", width=500)

        # User-defined parameters
        ## Selections of chains for the 2 partners
        self.sel_A = pn.widgets.MultiChoice(name="Selection A")
        self.sel_B = pn.widgets.MultiChoice(name="Selection B")

        self.initParams()
        self.initDashboard()

        self.rcsb_input_watcher = self.rcsb_input.param.watch(self._update_selector, 'value', onlychanged=True)
        self.file_input_watcher = self.file_input.param.watch(self._update_selector, 'value', onlychanged=True)

    def initParams(self):
        col = pn.Column()
        col.append(pn.Row(self.sel_A))
        col.append(pn.Row(self.sel_B))
        return col

    def introBar(self):
        text = """<b>What is the persistence of the topology of interfaces between sets of chains?</b><br> We use the <a href="https://sbl.inria.fr/doc/Space_filling_model_shelling_diagram_surface_encoding-user-manual.html">sbl-vorshell-bp-ABW=atomic.exe</a> application to investigate the interface between two sets of chains and the persistence of their topology."""
        col = pn.Column()
        col.append('##Introduction')
        col.append(pn.Row(pn.pane.PNG(support_dir + "Space_filling_model_shelling_diagram_surface_encoding_logo.png", width=300)))
        col.append(pn.Row(pn.widgets.StaticText(value=text)))
        col.append(self.example_button)
        return col

    def resultSection(self):
        rtext = """The two following graphs represent the hierarchical ordering of the interface shells in each of the two binding patches on selections A and B. The root (topmost node) of each graph represents the outermost layer of each patch. Each subsequent level in the tree represents inner shells: level 1, 2, 3 will report atoms that are buried under 1, 2, 3, etc. layers with respect to the external border of the binding interface."""

        col = pn.Column()
        col.append("##Results")
        col.append(pn.widgets.StaticText(value=rtext, width=500))
        col.append("###Binding patch on A (interacting with B)")
        col.append(self.gfig)
        col.append("###Binding patch on B (interacting with A)")
        col.append(self.bfig)
        col.append('###Shelling forests comparison')
        col.append(self.forest_comparison_result)
        return col

    def load_example(self):
        self.rcsb_input.value = "1vfb"
        self.sel_A.value = ['A', 'B']
        self.sel_B.value = ['C']

    def display_shells(self):

        def selections(interface):
            pathname = self.wdir + "/output/*" + interface + "_ball_shelling_forest.xml"
            selections = []
            files = glob.glob(pathname)
            tree = ET.parse(files[0])
            root = tree.getroot()
            for cells_of_shell in root.findall('ball_shelling_forest/cells_of_shell'):
                atom_name = []
                residue_sequence_number = []
                chain_identifier = []
                for item in cells_of_shell.findall('item'):
                    atom_name.append(item.find('atom_name').text)
                    residue_sequence_number.append(item.find('residue_sequence_number').text)
                    chain_identifier.append(item.find('chain_identifier').text)
                selections.append(" or ".join([str(a) + ":" + str(b) + "." + str(c)  for (a, b, c) in zip(residue_sequence_number, chain_identifier, atom_name)]))
            return selections

        AB_seles = selections("AB")
        BA_seles = selections("BA")

        reds = plt.get_cmap('Reds')
        blues = plt.get_cmap('Blues')
        # Hypothesis :
        # xml output file list the shells from the innermost to outermost
        for (s_i, s) in enumerate(AB_seles) :
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(name="Shells AB " + str((len(AB_seles) - 1) - s_i + 1), visible=True, representation='ball+stick', properties={'sele': s, 'color_scheme': 'uniform', 'color': cls.rgb2hex(blues(s_i / (len(AB_seles) - 1))) , 'radius': 1.4}))

        for (s_i, s) in enumerate(BA_seles) :
            self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(name="Shells BA " + str((len(AB_seles) - 1) - s_i + 1), visible=True, representation='ball+stick', properties={'sele': s, 'color_scheme': 'uniform', 'color': cls.rgb2hex(reds(s_i / (len(BA_seles) - 1))), 'radius': 1.4}))

        self.ngl_html.update();

    def executable_name(self):
        return "sbl-vorshell-bp-ABW-atomic.exe"

    def application_name(self):
        return 'Space filling model shelling diagram surface encoding'

    def run_computation(self):

        if not os.path.exists(self.ifname):
            self.display_input_error("A structure must be selected prior to running the algorithm.")
            return

        cmd = [self.executable_name(),
                   "-f", self.ifname,
                   "-P", str(self.sel_A.value).replace(', ',','),
                   "-P", str(self.sel_B.value).replace(', ',','),
                   "-p", 4,
                   "--is-tree",
                   "--directory", self.wdir + "/output",
                   "--verbose",
                   "--output-prefix", '',
                   "--log"]

        success = self.run_core(cmd)

        if success:
            #Dirty way to check that there are interactions
            files = glob.glob( self.wdir + "/output/*_ball_shelling_forest.xml")
            if len(files) == 0:
                errmsg = "No interaction between the two chains."
                self.display_output_error(errmsg)
            else:
                self.display_shells()
                self.display_graphs()

                cmd = ["sbl-compatch.exe",
                   "--shelling-forest", files[0],
                   "--shelling-forest", files[1],
                   "--comparison-mode", "g",
                   "--directory", self.wdir + "/output/",
                   "--verbose",
                   "--output-prefix",
                   "--log"]

                logcmd = open("run.log", "w")
                return_code = subprocess.call(cmd, stderr=logcmd)
                logcmd.close()

                if return_code == 0 :
                    self._parse_log()

    def _parse_log(self):
        logfname = self.find_file_in_output_directory('forest__log.txt')
        if os.path.exists(logfname) :
            with open(logfname) as lf:
                for line in lf:
                    fields = line.split()
                    if line.startswith('-- Dissimilarity Score:'):
                        self.forest_comparison_result.value = "<h4>Dissimilarity score: " + fields[-1] + "</h4>"
        return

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

    def display_graphs(self):
        odir = self.wdir + "/output"

        ab_bsf_file = glob.glob( self.wdir + "/output/*AB_ball_shelling_forest.dot")[0]
        ba_bsf_file = glob.glob( self.wdir + "/output/*BA_ball_shelling_forest.dot")[0]

        def get_max_rank(file_lines):
            max_rank = 0
            for line in file_lines:
                s = re.search('''(?<=rank=)\d+''', line)
                if s :
                    # Hypothesis : rank only appears once in a line, or the first one is recovered
                    rank = int(s.group(0))
                    if rank > max_rank :
                        max_rank = rank
            return max_rank

        def update_color(file_lines, colormap):
            max_rank = get_max_rank(file_lines)

            for l_i, line in enumerate(file_lines):
                s = re.search('''(?<=rank=)\d+''', line)
                if s :
                    rank = int(s.group(0))
                    file_lines[l_i] = re.sub('''fillcolor="[a-z]*"''', '''fillcolor="''' + cls.rgb2hex(colormap((max_rank - rank) / max_rank)) + '''"''', line)
            return file_lines

        def update_color_dot_file(file, colormap) :
            file_handle = open(file, 'r')
            file_lines = file_handle.readlines()
            file_handle.close()

            file_lines = update_color(file_lines, colormap)

            file_handle = open(file, 'w')
            file_handle.writelines(file_lines)
            file_handle.close()

        blues = plt.get_cmap('Blues')
        update_color_dot_file(ab_bsf_file, blues)
        reds = plt.get_cmap('Reds')
        update_color_dot_file(ba_bsf_file, reds)

        ab_bsf_svg = re.sub('''dot$''', '''svg''', ab_bsf_file)
        cmd = '''dot -Tsvg "%s" -o "%s"''' % (ab_bsf_file, ab_bsf_svg)
        os.system(cmd)

        ba_bsf_svg = re.sub('''dot$''', '''svg''', ba_bsf_file)
        cmd = '''dot -Tsvg "%s" -o "%s"''' % (ba_bsf_file, ba_bsf_svg)
        os.system(cmd)

        for idash, svg_file_path in [(3, ab_bsf_svg), (5, ba_bsf_svg)]:
            self.result_section[idash] = SVGViewer(svg_file_path)

app = SpaceFillingShellingDashboard(header_background='red')
app.servable()
