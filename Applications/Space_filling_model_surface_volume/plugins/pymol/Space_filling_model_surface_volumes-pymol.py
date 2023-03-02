##
##Use the option -DSBL_PYMOL_PLUGINS=ON of cmake when installing the library for an auto-install of this plugin
##For a manual installation, just put this file in the directory $HOME/.pymol/startup
##

import os, sys, zlib, os, re, subprocess, glob

import pymol
from pymol.Qt import QtWidgets
from pymol.plugins import addmenuitemqt
from pymol import gui

import numpy as np
import pandas as pd

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
matplotlib.use('Qt5Agg')
plt.style.use("dark_background")
plt.rcParams['axes.facecolor'] = (1., 1., 1., 0.)

from SBL.PALSE import *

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
            label = QtWidgets.QLabel("Surface areas and volumes of molecular models are fundamental quantities in structural bioinformatics. The application sbl-vorlume-pdb.exe precisely calculates the surface area and volumes of a molecular structure (molecule or complex), as well as the main topological invariants .")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)

            #Inputs
            self.file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.file_dialog.setNameFilters(["PDB files (*.pdb)"]);
            self.file_dialog_button = QtWidgets.QPushButton('Browse', self.dialog)
            self.file_dialog_button.clicked.connect(self._on_file_dialog_button_clicked)

            self.water_molecules_cb = QtWidgets.QCheckBox(self.dialog)

            self.hetatoms_cb = QtWidgets.QCheckBox(self.dialog)

            self.sampler_cb = QtWidgets.QCheckBox(self.dialog)

            self.sampling_epsilon_sb = QtWidgets.QDoubleSpinBox(self.dialog)
            self.sampling_epsilon_sb.setMinimum(0.1)
            self.sampling_epsilon_sb.setMaximum(3.)
            self.sampling_epsilon_sb.setValue(1.)

            self.water_radius_sb = QtWidgets.QDoubleSpinBox(self.dialog)
            self.water_radius_sb.setMinimum(0.)
            self.water_radius_sb.setMaximum(2)
            self.water_radius_sb.setValue(1.4)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.dialog_parameters_layout = QtWidgets.QFormLayout()
            self.dialog_parameters_layout.addRow("Input File", self.file_dialog_button)
            self.dialog_parameters_layout.addRow("Water molecules", self.water_molecules_cb)
            self.dialog_parameters_layout.addRow("Water radius", self.water_radius_sb)
            self.dialog_parameters_layout.addRow("Hetatoms", self.hetatoms_cb)
            self.dialog_parameters_layout.addRow("Sampler", self.sampler_cb)
            self.dialog_parameters_layout.addRow("Sampling epsilon", self.sampling_epsilon_sb)
            self.dialog_parameters_layout.addRow("", self.run_button)

            ## Histograms
            self.area_canvas = FigureCanvasQTAgg()
            self.area_canvas.figure.set_facecolor("none")
            self.area_canvas.setStyleSheet("background-color:transparent;")
            self.area_canvas.axes = self.area_canvas.figure.add_subplot(111)
            self.area_canvas.axes.set_title("Residue area distribution")
            self.area_canvas.axes.plot()

            self.volume_canvas = FigureCanvasQTAgg()
            self.volume_canvas.figure.set_facecolor("none")
            self.volume_canvas.setStyleSheet("background-color:transparent;")
            self.volume_canvas.axes = self.volume_canvas.figure.add_subplot(111)
            self.volume_canvas.axes.set_title("Residue volume distribution")
            self.volume_canvas.axes.plot()

            # self.statistics_table = QtWidgets.QTableWidget()
            # self.statistics_table.setRowCount(1)
            # self.statistics_table.setColumnCount(2)
            # self.statistics_table.setHorizontalHeaderLabels(["Per-residue average surface [A^2]", "Per-residue average volume [A^3]"])
            # self.statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            # self.statistics_table.verticalHeader().setVisible(False)

            self.dialog_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_results_layout.addWidget(self.area_canvas)
            self.dialog_results_layout.addWidget(self.volume_canvas)
            # self.dialog_results_layout.addWidget(self.statistics_table)

            ## Molecular
            self.topology_table = QtWidgets.QTableWidget()
            self.topology_table.setRowCount(3)
            self.topology_table.setColumnCount(2)
            self.topology_table.setHorizontalHeaderLabels(["Type", "Value"])
            self.topology_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
            self.topology_table.verticalHeader().setVisible(False)

            self.geometry_table = QtWidgets.QTableWidget()
            self.geometry_table.setRowCount(3)
            self.geometry_table.setColumnCount(2)
            self.geometry_table.setHorizontalHeaderLabels(["Statistic", "Value"])
            self.geometry_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
            self.geometry_table.verticalHeader().setVisible(False)

            self.dialog_molecular_structure_statistics_layout = QtWidgets.QVBoxLayout()
            self.dialog_molecular_structure_statistics_layout.addWidget(QtWidgets.QLabel("<h1>Molecular structure analysis</h1>"))
            self.dialog_molecular_structure_statistics_layout.addWidget(QtWidgets.QLabel("<h2>Topology (Betti numbers)</h2>"))
            self.dialog_molecular_structure_statistics_layout.addWidget(self.topology_table)
            self.dialog_molecular_structure_statistics_layout.addWidget(QtWidgets.QLabel("<h2>Geometry</h2>"))
            self.dialog_molecular_structure_statistics_layout.addWidget(self.geometry_table)

            self.dialog_introduction_pane = QtWidgets.QWidget()
            self.dialog_introduction_pane.setLayout(self.dialog_introduction_layout)
            self.dialog_parameters_pane = QtWidgets.QWidget()
            self.dialog_parameters_pane.setLayout(self.dialog_parameters_layout)
            self.dialog_results_pane = QtWidgets.QWidget()
            self.dialog_results_pane.setLayout(self.dialog_results_layout)
            self.dialog_results_pane.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
            self.dialog_molecular_structure_statistics_pane = QtWidgets.QWidget()
            self.dialog_molecular_structure_statistics_pane.setLayout(self.dialog_molecular_structure_statistics_layout)
            self.dialog_molecular_structure_statistics_pane.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)

            self.dialog_left_layout = QtWidgets.QVBoxLayout()
            self.dialog_left_layout.addWidget(self.dialog_introduction_pane)
            self.dialog_left_layout.addWidget(self.dialog_parameters_pane)
            self.dialog_left_pane = QtWidgets.QWidget()
            self.dialog_left_pane.setLayout(self.dialog_left_layout)
            self.dialog_left_pane.setSizePolicy(QtWidgets.QSizePolicy.Maximum, QtWidgets.QSizePolicy.Expanding)
            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_left_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)
            self.dialog_layout.addWidget(self.dialog_molecular_structure_statistics_pane)

            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Space filling model surface volume')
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

        cmd = ["sbl-vorlume-pdb.exe",
               "--radius-water", str(self.water_radius_sb.value()),
               "--directory", ".",
               "-p", "4",
               "--verbose",
               "--log"]

        cmd += ["--filename", self.filename]

        if not self.water_molecules_cb.isChecked():
            cmd += ["--no-water"]
        if self.hetatoms_cb.isChecked():
            cmd += ["--hetatoms"]
        if self.sampler_cb.isChecked():
            cmd += ["--sampler"]
            cmd += ["--sampling-epsilon", str(self.sampling_epsilon_sb.value())]
            cmd += ["--boundary-viewer", "pymol"]
            cmd += ["--sampling-viewer", "pymol"]

        return_code = subprocess.call(cmd)

        if return_code != 0:
            self.run_button.setDisabled(False)
            self.run_button.setText("Failed")
            return

        # Load output
        pymol.cmd.load(self.filename)
        for item in os.listdir('.'):
            if re.search(r'sbl-vorlume-pdb*\.py', item):
                pymol.cmd.load(item)
        pymol.cmd.refresh()

        def residue_selection(database):
            volume = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("residues/item/volume", float))
            area = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("residues/item/area", float))
            residue_name = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("residues/item/residue_name"))
            residue_sequence_number = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("residues/item/residue_sequence_number", int))
            chain_identifier = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("residues/item/chain_identifier"))
            data= {
                "name": [str(a) + ":" + str(b)  for (a, b) in zip(residue_sequence_number, chain_identifier)],
                "residue_name": residue_name,
                "area": area,
                "volume": volume
            }
            residue_df = pd.DataFrame(data)
            return residue_df

        logfname = glob.glob('./sbl-vorlume-pdb__log.txt')[0]

        topology_df = pd.DataFrame(columns = ['Type', 'Value'])
        geometry_df = pd.DataFrame(columns = ['Statistic', 'Value'])
        if os.path.exists(logfname) :
            with open(logfname) as lf:
                for line in lf:
                    fields = line.split()
                    if line.startswith('-- Betti numbers'):
                        topology_df.loc[len(topology_df.index)] = ['Connected components', int(fields[-3])]
                        topology_df.loc[len(topology_df.index)] = ['Tunnels', int(fields[-2])]
                        topology_df.loc[len(topology_df.index)] = ['Cavities', int(fields[-1])]
                    elif line.startswith(' -- Exterior'):
                        geometry_df.loc[len(geometry_df.index)] = ['External surface [A^2]', round(float(fields[-1]), 0)]
                    elif line.startswith(' -- Cavities'):
                        geometry_df.loc[len(geometry_df.index)] = ['Total cavity surface [A^2]', round(float(fields[-1]), 0)]
                    elif line.startswith(' -- Total'):
                        geometry_df.loc[len(geometry_df.index)] = ['Total surface (external+cavities) [A^2]', round(float(fields[-1]), 0)]
                    elif line.startswith(' -- Inside'):
                        geometry_df.loc[len(geometry_df.index)] = ['Total atomic volume [A^3]', round(float(fields[-1]), 0)]

        for i, (s, v) in enumerate(zip(topology_df['Type'], topology_df['Value'])) :
            self.topology_table.setItem(i, 0, QtWidgets.QTableWidgetItem(s))
            self.topology_table.setItem(i, 1, QtWidgets.QTableWidgetItem(str(v)))

        for i, (s, v) in enumerate(zip(geometry_df['Statistic'], geometry_df['Value'])) :
            self.geometry_table.setItem(i, 0, QtWidgets.QTableWidgetItem(s))
            self.geometry_table.setItem(i, 1, QtWidgets.QTableWidgetItem(str(v)))

        database = PALSE_xml_DB()
        database.load_from_directory("./","./*residues_volume.xml")
        self.residue_df = residue_selection(database)

        self.area_canvas.axes.hist(self.residue_df["area"], density=True, alpha=0.5, label=os.path.basename(self.filename))
        self.area_canvas.axes.legend()

        self.volume_canvas.axes.hist(self.residue_df["volume"], density=True, alpha=0.5, label=os.path.basename(self.filename))
        self.volume_canvas.axes.legend()

        self.area_canvas.draw()
        self.volume_canvas.draw()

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

    addmenuitemqt('Space filling model surface volume', plugin_gui.exec, menuName="SBL")
