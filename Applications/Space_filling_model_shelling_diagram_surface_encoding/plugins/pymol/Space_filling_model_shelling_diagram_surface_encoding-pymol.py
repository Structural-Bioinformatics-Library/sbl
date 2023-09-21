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
            label = QtWidgets.QLabel("<h1> What is the persistence of the topology of interfaces between sets of chains? </h1>")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)
            label = QtWidgets.QLabel("We use the sbl-vorshell-bp-ABW-atomic.exe application to investigate the interface between two sets of chains and the persistence of their topology.")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)

            #Inputs
            self.file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.file_dialog.setNameFilters(["PDB files (*.pdb)"]);

            self.file_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.file_dialog_button.clicked.connect(self._on_file_dialog_button_clicked)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.partner_A_widget = QtWidgets.QListWidget(self.dialog)
            self.partner_A_widget.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
            self.partner_B_widget = QtWidgets.QListWidget(self.dialog)
            self.partner_B_widget.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)

            self.dialog_parameters_layout = QtWidgets.QFormLayout()
            self.dialog_parameters_layout.addRow("Input File", self.file_dialog_button)
            self.dialog_parameters_layout.addRow("Partner A", self.partner_A_widget)
            self.dialog_parameters_layout.addRow("Partner B", self.partner_B_widget)
            self.dialog_parameters_layout.addRow("", self.run_button)

            self.dialog_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_results_layout.addWidget(QtWidgets.QLabel("Results"))
            label = QtWidgets.QLabel("The two following graphs represent the hierarchical ordering of the interface shells in each of the two binding patches on selections A and B. The root (topmost node) of each graph represents the outermost layer of each patch. Each subsequent level in the tree represents inner shells: level 1, 2, 3 will report atoms that are buried under 1, 2, 3, etc. layers with respect to the external border of the binding interface.")
            label.setWordWrap(True)
            self.dialog_results_layout.addWidget(label)
            self.dialog_results_layout.addWidget(QtWidgets.QLabel("<h2> Binding patch on A (interacting with B) </h2>"))
            self.binding_patch_A = QtSvg.QSvgWidget()
            self.dialog_results_layout.addWidget(self.binding_patch_A)
            self.dialog_results_layout.addWidget(QtWidgets.QLabel("<h2> Binding patch on B (interacting with A) </h2>"))
            self.binding_patch_B = QtSvg.QSvgWidget()
            self.dialog_results_layout.addWidget(self.binding_patch_B)

            self.dialog_introduction_pane = QtWidgets.QWidget()
            self.dialog_introduction_pane.setLayout(self.dialog_introduction_layout)
            self.dialog_parameters_pane = QtWidgets.QWidget()
            self.dialog_parameters_pane.setLayout(self.dialog_parameters_layout)
            self.dialog_results_pane = QtWidgets.QWidget()
            self.dialog_results_pane.setLayout(self.dialog_results_layout)

            self.dialog_left_layout = QtWidgets.QVBoxLayout()
            self.dialog_left_layout.addWidget(self.dialog_introduction_pane)
            self.dialog_left_layout.addWidget(self.dialog_parameters_pane)
            self.dialog_left_pane = QtWidgets.QWidget()
            self.dialog_left_pane.setLayout(self.dialog_left_layout)
            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_left_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)
            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Space filling model shelling diagram surface encoding')
            self.dialog.setLayout(self.dialog_layout)

        self.dialog.show()

    def _on_file_dialog_button_clicked(self):
        self.file_dialog.exec()
        self.filename = self.file_dialog.selectedFiles()[0]
        self.file_dialog_button.setText(os.path.basename(self.filename))
        self.file_dialog_button.setToolTip(self.filename)
        chains = []
        with open(self.filename) as f:
            for line in f:
                if line.startswith("ATOM"):
                    ch = line[21]
                    if ch not in chains:
                        chains.append(ch)
        self.partner_A_widget.clear()
        self.partner_A_widget.addItems(chains)
        self.partner_B_widget.clear()
        self.partner_B_widget.addItems(chains)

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

        partner_A_selection = self.partner_A_widget.selectedItems()
        if not partner_A_selection :
            print("A selection must be made for partner A.")
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        partner_B_selection = self.partner_B_widget.selectedItems()
        if not partner_B_selection :
            print("A selection must be made for partner B.")
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        cmd = ["sbl-vorshell-bp-ABW-atomic.exe",
               "--log",
               "--verbose",
               "--water",
               "--directory", ".",
               "-p", "4",
               "--is-tree"]
        cmd += ["--filename", self.filename]
        cmd += ["-P", str([item.text() for item in partner_A_selection]).replace(" ", "")]
        cmd += ["-P", str([item.text() for item in partner_B_selection]).replace(" ", "")]

        return_code = subprocess.call(cmd)

        if return_code != 0:
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        # Load output
        pymol.cmd.load(self.filename)

        interface_files = glob.glob('sbl-vorshell-bp-ABW-atomic*.pdb')
        for f in interface_files:
            pymol.cmd.load(f)
        pymol.cmd.refresh()

        ## Parse output
        odir = "."

        ab_bsf_file = glob.glob("./*AB_ball_shelling_forest.dot")[0]
        ba_bsf_file = glob.glob("./*BA_ball_shelling_forest.dot")[0]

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

        self.binding_patch_A.load(ab_bsf_svg)
        self.binding_patch_B.load(ba_bsf_svg)

        self.run_button.setText("Run")
        self.run_button.setStyleSheet("background-color : green")

plugin_gui = None
def __init_plugin__(app=None):

    global plugin_gui

    if not plugin_gui:
        plugin_gui = PluginGui()

    pmgapp = pymol.gui.get_pmgapp()

    if "SBL" not in pmgapp.menuBar._menudict :
        pmgapp.menuBar.addcascademenu("PluginQt", "SBL")

    addmenuitemqt('Space filling model shelling diagram surface encoding', plugin_gui.exec, menuName="SBL")
