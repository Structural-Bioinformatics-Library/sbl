##
##Use the option -DSBL_PYMOL_PLUGINS=ON of cmake when installing the library for an auto-install of this plugin
##For a manual installation, just put this file in the directory $HOME/.pymol/startup
##

import os, sys, zlib, os, re, subprocess, glob

import pymol
from pymol.Qt import QtWidgets
from pymol.plugins import addmenuitemqt
from pymol import gui

from PyQt5 import QtSvg

import numpy as np
import pandas as pd
import xml.etree.ElementTree as ET
import matplotlib.colors as cls
import matplotlib.pyplot as plt

class PluginGui():
    def __init__(self):
        self.dialog = None
        self.dialog_layout = None
        self.file_dialog = None
        self.file_dialog_button = None
        self.filename = None
        self.partner_A_widget = None
        self.partner_B_widget = None
        self.run_button = None

    def exec(self):
        if self.dialog is None :
            #Intro
            self.dialog_introduction_layout = QtWidgets.QVBoxLayout()
            label = QtWidgets.QLabel("<h1> Which chains of a complex directly interact? </h1>")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)
            label = QtWidgets.QLabel("We use the sbl-bif-chainsW-atomic.exe application to investigate geometrical and biochemical contacts between all chains of a proteic complex.")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)

            #Inputs
            self.file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.file_dialog.setNameFilters(["PDB files (*.pdb)"]);

            self.file_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.file_dialog_button.clicked.connect(self._on_file_dialog_button_clicked)

            self.salt_distance = QtWidgets.QDoubleSpinBox(self.dialog)
            self.salt_distance.setMinimum(0.)
            self.salt_distance.setMaximum(12.)
            self.salt_distance.setValue(4.)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.dialog_parameters_layout = QtWidgets.QFormLayout()
            self.dialog_parameters_layout.addRow("Input File", self.file_dialog_button)
            self.dialog_parameters_layout.addRow("SB bridges max distance (A)", self.salt_distance)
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


            self.dialog_introduction_pane = QtWidgets.QWidget()
            self.dialog_introduction_pane.setLayout(self.dialog_introduction_layout)
            self.dialog_parameters_pane = QtWidgets.QWidget()
            self.dialog_parameters_pane.setLayout(self.dialog_parameters_layout)
            self.dialog_results_pane = QtWidgets.QWidget()
            self.dialog_results_pane.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
            self.dialog_results_pane.setLayout(self.dialog_results_layout)

            self.dialog_left_layout = QtWidgets.QVBoxLayout()
            self.dialog_left_layout.addWidget(self.dialog_introduction_pane)
            self.dialog_left_layout.addWidget(self.dialog_parameters_pane)
            self.dialog_left_pane = QtWidgets.QWidget()
            self.dialog_left_pane.setSizePolicy(QtWidgets.QSizePolicy.Maximum, QtWidgets.QSizePolicy.Expanding)
            self.dialog_left_pane.setLayout(self.dialog_left_layout)
            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_left_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)

            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Space filling model interface finder chains')
            self.dialog.setLayout(self.dialog_layout)

        self.dialog.show()

    def _on_file_dialog_button_clicked(self):
        self.file_dialog.exec()
        self.filename = self.file_dialog.selectedFiles()[0]
        self.file_dialog_button.setText(os.path.basename(self.filename))
        self.file_dialog_button.setToolTip(self.filename)

    def _reset(self):
        return

    def _on_run_button_clicked(self):
        self._reset()

        self.run_button.setText("Running...")
        self.run_button.setDisabled(True)
        self.run_button.setStyleSheet("background-color : red")

        ## Check user input
        if not self.filename :
            print("A PDB file must be provided.")
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        cmd = ["sbl-bif-chainsW-atomic.exe",
               "--log",
               "--verbose",
               "--water",
               "--directory", ".",
               "-p", "4"]
        cmd += ["--filename", self.filename]
        cmd += ["--salt-distance", str(self.salt_distance.value())]

        return_code = subprocess.call(cmd)

        if return_code != 0:
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        # Load output
        pymol.cmd.load(self.filename)
        pymol.cmd.refresh()

        ## Parse output
        of_geom_dot = glob.glob("./sbl-bif-chainsW-atomic_vor_interfaces_graph.dot")[0]
        of_biochem_dot = glob.glob("./sbl-bif-chainsW-atomic__biochemical_interfaces_graph.dot")[0]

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
        self.run_button.setDisabled(False)
        self.run_button.setStyleSheet("background-color : green")

plugin_gui = None
def __init_plugin__(app=None):

    global plugin_gui

    if not plugin_gui:
        plugin_gui = PluginGui()

    pmgapp = pymol.gui.get_pmgapp()

    if "SBL" not in pmgapp.menuBar._menudict :
        pmgapp.menuBar.addcascademenu("PluginQt", "SBL")

    addmenuitemqt('Space filling model interface finder chains', plugin_gui.exec, menuName="SBL")
