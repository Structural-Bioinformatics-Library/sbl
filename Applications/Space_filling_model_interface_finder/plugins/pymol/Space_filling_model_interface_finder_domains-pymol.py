# Space filling model interface
##
##Use the option -DSBL_PYMOL_PLUGINS=ON of cmake when installing the library for an auto-install of this plugin
##For a manual installation, just put this file in the directory $HOME/.pymol/startup
##

import os, sys, zlib, os, re, glob

import pymol
from pymol.Qt import QtWidgets
from pymol.Qt import QtCore

from PyQt5 import QtSvg

from pymol.plugins import addmenuitemqt

import numpy as np
import pandas as pd
import xml.etree.ElementTree as ET
import matplotlib.colors as cls

from SBL.PALSE import *

class DoubleSlider(QtWidgets.QSlider):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.decimals = 5
        self._max_int = 10 ** self.decimals

        super().setMinimum(0)
        super().setMaximum(self._max_int)

        self._min_value = 0.0
        self._max_value = 1.0

    @property
    def _value_range(self):
        return self._max_value - self._min_value

    def value(self):
        return float(super().value()) / self._max_int * self._value_range + self._min_value

    def setValue(self, value):
        super().setValue(int((value - self._min_value) / self._value_range * self._max_int))

    def setMinimum(self, value):
        if value > self._max_value:
            raise ValueError("Minimum limit cannot be higher than maximum")

        self._min_value = value
        self.setValue(self.value())

    def setMaximum(self, value):
        if value < self._min_value:
            raise ValueError("Minimum limit cannot be higher than maximum")

        self._max_value = value
        self.setValue(self.value())

    def minimum(self):
        return self._min_value

    def maximum(self):
        return self._max_value

class PluginGui():
    def __init__(self):
        self.dialog = None
        self.dialog_layout = None
        self.file_dialog = None
        self.file_dialog_button = None
        self.filename = None
        self.domain_pair_filename = None
        self.run_button = None

    def exec(self):
        if self.dialog is None :
            #Inputs
            self.file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.file_dialog.setNameFilters(["PDB files (*.pdb)"]);
            self.file_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.file_dialog_button.clicked.connect(self._on_file_dialog_button_clicked)

            self.domain_pair_dialog = QtWidgets.QFileDialog(self.dialog)
            self.domain_pair_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.domain_pair_dialog.setNameFilters(["Domain pair files (*.txt)"]);
            self.domain_pair_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.domain_pair_dialog_button.clicked.connect(self._on_domain_pair_dialog_button_clicked)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.dialog_parameters_layout = QtWidgets.QFormLayout()
            self.dialog_parameters_layout.addRow("Input File", self.file_dialog_button)
            self.dialog_parameters_layout.addRow("Domain pairs", self.domain_pair_dialog_button)
            self.dialog_parameters_layout.addRow("", self.run_button)

            self.dialog_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_results_layout.addWidget(QtWidgets.QLabel("<h2>Geometrical interfaces</h2>"))
            label = QtWidgets.QLabel("This plot illustrates all residue-residue contacts between each pair of subunits. Each subunit is represented by a vertex. Edges represent interfaces between pairs of subunits. Each edge indicates the number of atoms involved and the number of connected components (patches) at this interface.")
            label.setWordWrap(True)
            self.dialog_results_layout.addWidget(label)
            self.geometrical_svg = QtSvg.QSvgWidget()
            self.dialog_results_layout.addWidget(self.geometrical_svg)
            self.dialog_results_layout.addWidget(QtWidgets.QLabel("<h2>Biochemical interfaces</h2>"))
            label = QtWidgets.QLabel("This plot illustrates salt and disulfide bridges (respectively SB and S-S) across a pair of subunits.")
            label.setWordWrap(True)
            self.dialog_results_layout.addWidget(label)
            self.biochemical_svg = QtSvg.QSvgWidget()
            self.dialog_results_layout.addWidget(self.biochemical_svg)

            self.dialog_parameters_pane = QtWidgets.QWidget()
            self.dialog_parameters_pane.setLayout(self.dialog_parameters_layout)
            self.dialog_results_pane = QtWidgets.QWidget()
            self.dialog_results_pane.setLayout(self.dialog_results_layout)

            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_parameters_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)

            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Space filling model surface volume')
            self.dialog.setLayout(self.dialog_layout)

        self.dialog.show()

    def _on_file_dialog_button_clicked(self):
        self.file_dialog.exec()
        self.filename = self.file_dialog.selectedFiles()[0]
        self.file_dialog_button.setText(os.path.basename(self.filename))
        self.file_dialog_button.setToolTip(self.filename)

    def _on_domain_pair_dialog_button_clicked(self):
        self.domain_pair_dialog.exec()
        self.domain_pair_filename = self.domain_pair_dialog.selectedFiles()[0]
        self.domain_pair_dialog_button.setText(os.path.basename(self.domain_pair_filename))
        self.domain_pair_dialog_button.setToolTip(self.domain_pair_filename)

    def _reset(self):
        return

    def _on_run_button_clicked(self):
        self._reset()

        self.run_button.setText("Running...")
        self.run_button.setStyleSheet("background-color : red")

        ## Check user input
        if not self.filename :
            print("A PDB file must be provided.")
            return

        if not self.domain_pair_filename :
            print("A domain pair file must be provided.")
            return

        cmd = "sbl-bif-domainsW-atomic.exe --log --verbose -d . -p 4 --output-prefix"
        cmd += " --filename %s " % self.filename
        cmd += " --domain-labels %s " % self.domain_pair_filename

        ## Run command
        print("Running %s" % cmd)
        os.system(cmd)
        print("Loading Input PDB...")
        pymol.cmd.load(self.filename)
        pymol.cmd.refresh()
        print("Loading Output...")

        ## Parse output
        of_geom_dot = glob.glob("./*vor_interfaces_graph.dot")[0]
        #of_geom_xml = glob.glob(("./vor_interfaces_graph.xml")[0]
        of_biochem_dot = glob.glob("./*biochemical_interfaces_graph.dot")[0]
        #of_biochem_xml =  glob.glob("./biochemical_interfaces_graph.xml")[0]

        def get_nb_chains(file_lines):
            nb_chains = 0
            for line in file_lines:
                s = re.search('''^[0-9]*\[label''', line)
                if s :
                    nb_chains += 1
            return nb_chains

        def update_color_geom(file_lines, colormap):
            nb_chains = get_nb_chains(file_lines)
            if nb_chains == 0:
                for l_i, line in enumerate(file_lines):
                    s = re.search('''^[0-9]*\[label=[A-Z]*''', line)
                    if s :
                        file_lines[l_i] = re.sub('''label=("[A-Z]*, [0-9]* \/ [0-9]*")''', '''label=\g<1>, style=filled, fillcolor="''' + cls.rgb2hex(colormap(1)) + '''"''', line)
                return file_lines
            chain_id = 0
            for l_i, line in enumerate(file_lines):
                s = re.search('''^[0-9]*\[label=[A-Z]*''', line)
                if s :
                    file_lines[l_i] = re.sub('''label=([A-Z]*)''', '''label=\g<1>, style=filled, fillcolor="''' + cls.rgb2hex(colormap(chain_id  / (nb_chains - 1))) + '''"''', line)
                    chain_id += 1
            return file_lines

        def update_color_biochem(file_lines, colormap):
            nb_chains = get_nb_chains(file_lines)
            if nb_chains == 0:
                for l_i, line in enumerate(file_lines):
                    s = re.search('''^[0-9]*\[label=[A-Z]*''', line)
                    if s :
                        file_lines[l_i] = re.sub('''label=("[A-Z]*, [0-9]* \/ [0-9]*")''', '''label=\g<1>, style=filled, fillcolor="''' + cls.rgb2hex(colormap(1)) + '''"''', line)
                return file_lines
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

        of_geom_svg = of_geom_dot.replace("dot", "svg")
        cmd = "dot -Tsvg %s -o %s" % (of_geom_dot, of_geom_svg)
        os.system(cmd)

        of_biochem_svg = of_biochem_dot.replace("dot", "svg")
        cmd = "dot -Tsvg %s -o %s" % (of_biochem_dot, of_biochem_svg)
        os.system(cmd)

        self.geometrical_svg.load(of_geom_svg)
        self.biochemical_svg.load(of_biochem_svg)

        self.run_button.setText("Run")
        self.run_button.setStyleSheet("background-color : green")

plugin_gui = None
def __init_plugin__(app=None):

    global plugin_gui

    if not plugin_gui:
        plugin_gui = PluginGui()

    addmenuitemqt('Space filling model interface finder domains', plugin_gui.exec)
