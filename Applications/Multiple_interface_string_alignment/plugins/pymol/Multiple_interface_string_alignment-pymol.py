##
##Use the option -DSBL_PYMOL_PLUGINS=ON of cmake when installing the library for an auto-install of this plugin
##For a manual installation, just put this file in the directory $HOME/.pymol/startup
##

import os, sys, zlib, os, re, subprocess, glob, shutil

import pymol
from pymol.Qt import QtWidgets
from pymol.plugins import addmenuitemqt
from pymol import gui

from PyQt5 import QtGui, QtPrintSupport, QtCore

import numpy as np
import pandas as pd

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
matplotlib.use('Qt5Agg')
plt.style.use("dark_background")
plt.rcParams['axes.facecolor'] = (1., 1., 1., 0.)

from SBL.PALSE import *

from SBL.Multiple_interface_string_alignment import MISA_preprocessor
from SBL.Multiple_interface_string_alignment import MISA_constructor
from SBL.Colored_MISA import cMISA_constructor
from SBL.Colored_MISA import cMISA_recorder

class PluginGui():
    def __init__(self):
        self.dialog = None
        self.dialog_layout = None
        self.file_dialog = None
        self.file_dialog_button = None
        self.filename = None
        self.run_button = None
        self.water_molecules_cb = None
        self.hetatoms_cb = None
        self.sampler_cb = None
        self.sampling_epsilon_sb = None
        self.area_canvas = None
        self.volume_canvas = None
        self.residue_df = None

    def exec(self):
        if self.dialog is None :
            # Intro
            self.dialog_introduction_layout = QtWidgets.QVBoxLayout()
            label = QtWidgets.QLabel("Alignments of strings coding properties of a.a. found at protein-protein interfaces.")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)

            #Inputs
            self.file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.file_dialog.setNameFilters(["MISA file (*.txt)"]);
            self.file_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.file_dialog_button.clicked.connect(self._on_file_dialog_button_clicked)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.dialog_parameters_layout = QtWidgets.QFormLayout()
            self.dialog_parameters_layout.addRow("MISA input file", self.file_dialog_button)
            self.dialog_parameters_layout.addRow("", self.run_button)

            self.printer = QtPrintSupport.QPrinter(QtPrintSupport.QPrinter.HighResolution)
            self.printer.setFullPage(True)

            self.textedit = QtWidgets.QTextEdit()
            self.textedit.setReadOnly(True)

            self.dialog_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_results_layout.addWidget(self.textedit)

            self.dialog_introduction_pane = QtWidgets.QWidget()
            self.dialog_introduction_pane.setLayout(self.dialog_introduction_layout)
            self.dialog_parameters_pane = QtWidgets.QWidget()
            self.dialog_parameters_pane.setLayout(self.dialog_parameters_layout)
            self.dialog_results_pane = QtWidgets.QWidget()

            self.dialog_results_pane.setLayout(self.dialog_results_layout)
            self.dialog_results_pane.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)

            self.dialog_left_layout = QtWidgets.QVBoxLayout()
            self.dialog_left_layout.addWidget(self.dialog_introduction_pane)
            self.dialog_left_layout.addWidget(self.dialog_parameters_pane)
            self.dialog_left_pane = QtWidgets.QWidget()
            self.dialog_left_pane.setLayout(self.dialog_left_layout)
            self.dialog_left_pane.setSizePolicy(QtWidgets.QSizePolicy.Maximum, QtWidgets.QSizePolicy.Expanding)
            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_left_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)

            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Multiple interface string alignment')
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

        if not self.filename :
            return

        with open(self.filename, "r") as file:
            for l in file :
                # don't fetch if already loaded
                # TODO: use regexp instead
                pdb = l.split(' ')[0].split('.')[0]
                objects = pymol.cmd.get_names("objects")
                if pdb not in objects:
                    pymol.cmd.fetch(pdb, type="pdb")

            if not os.path.isdir('./Multiple_interface_string_aligment') :
                os.mkdir('./Multiple_interface_string_aligment')

            odir = "./Multiple_interface_string_aligment"
            input_dir = '.'

            raw_dir = os.path.join(odir, 'raw-data/')
            idir = odir
            pdir = odir
            odir = odir
            rdir = odir
            vdir = odir
            adir = odir

            verbose = 0

            for directory in [input_dir, idir, pdir, odir, rdir, vdir, raw_dir, adir]:
                if not os.path.exists(directory):
                    os.mkdir(directory)

            preprocessor = MISA_preprocessor(self.filename, idir, pdir, True, vdir, True, verbose, 4, pymol_export=True)
            file_specs, pdb_complexes, pdb_id2path, windows = preprocessor.run()

            pymol_files = glob.glob(os.path.join(odir, "./*__interfaces.py"))
            for f in pymol_files :
                fi = re.findall('f_(.*?)__', f)
                ps = re.findall('P_(.*?)__', f)
                # Hypothesis : only two partners
                pref = fi[0] + "_P_" + ps[0] + "__P_" + ps[1] + "__"

                file_handle = open(f, 'r')
                file_lines = file_handle.readlines()
                file_handle.close()

                for l_i, line in enumerate(file_lines):
                    file_lines[l_i] = re.sub('''AB_Interface''', pref + '''AB_Interface''', line)
                for l_i, line in enumerate(file_lines):
                    file_lines[l_i] = re.sub('''AB_Partner_A''', pref + '''AB_Partner_A''', line)
                for l_i, line in enumerate(file_lines):
                    file_lines[l_i] = re.sub('''AB_Partner_B''', pref + '''AB_Partner_B''', line)

                file_handle = open(f, 'w')
                file_handle.writelines(file_lines)
                file_handle.close()

                pymol.cmd.load(f)

                pymol.cmd.refresh()

            constructor  = MISA_constructor(pdir, idir, odir, adir, verbose, 'misa-demo', [], file_specs, pdb_complexes, pdb_id2path, windows)
            all_MISA     = constructor.run()

            c_constructor = cMISA_constructor(verbose, all_MISA, idir, vdir, odir, pdb_id2path, 2)
            all_cMISA    = c_constructor.run()

            c_recorder    = cMISA_recorder(verbose, 'misa-demo', all_cMISA, odir, True)
            c_recorder.run()
            file_path = glob.glob(os.path.join(odir, "./*.html"))[0]

            if file_path :
                file = QtCore.QFile(file_path);
                file.open(QtCore.QFile.ReadOnly | QtCore.QFile.Text);
                ts_file = QtCore.QTextStream(file);
                self.textedit.setHtml(ts_file.readAll())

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

    addmenuitemqt('Multiple interface string alignment', plugin_gui.exec, menuName="SBL")
