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
import xml.etree.ElementTree as ET

from SBL.PALSE import *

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
            label = QtWidgets.QLabel("<h1> How do chains of a complex directly interact? </h1>")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)
            label = QtWidgets.QLabel("We use the sbl-intervor-ABW-atomic.exe application to investigate the Voronoi interface between two sets of chains.")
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

            self.ab_interface_statistics_table = QtWidgets.QTableWidget()
            self.ab_interface_statistics_table.setRowCount(1)
            self.ab_interface_statistics_table.setColumnCount(3)
            self.ab_interface_statistics_table.setHorizontalHeaderLabels(["# of patches", "# of contacts", "Area (A^2)"])
            self.ab_interface_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.ab_interface_statistics_table.verticalHeader().setVisible(False)

            self.awbw_interface_patches_statistics_table = QtWidgets.QTableWidget()
            self.awbw_interface_patches_statistics_table.setRowCount(1)
            self.awbw_interface_patches_statistics_table.setColumnCount(1)
            self.awbw_interface_patches_statistics_table.setHorizontalHeaderLabels(["# of patches"])
            self.awbw_interface_patches_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.awbw_interface_patches_statistics_table.verticalHeader().setVisible(False)

            self.awbw_interface_statistics_table = QtWidgets.QTableWidget()
            self.awbw_interface_statistics_table.setRowCount(2)
            self.awbw_interface_statistics_table.setColumnCount(2)
            self.awbw_interface_statistics_table.setHorizontalHeaderLabels(["# of contacts", "Area (A^2)"])
            self.awbw_interface_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.awbw_interface_statistics_table.verticalHeader().setVisible(True)
            self.awbw_interface_statistics_table.setVerticalHeaderLabels(["A", "B"])

            self.abw_interface_patches_statistics_table = QtWidgets.QTableWidget()
            self.abw_interface_patches_statistics_table.setRowCount(1)
            self.abw_interface_patches_statistics_table.setColumnCount(1)
            self.abw_interface_patches_statistics_table.setHorizontalHeaderLabels(["# of patches"])
            self.abw_interface_patches_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.abw_interface_patches_statistics_table.verticalHeader().setVisible(False)

            self.abw_interface_statistics_table = QtWidgets.QTableWidget()
            self.abw_interface_statistics_table.setRowCount(2)
            self.abw_interface_statistics_table.setColumnCount(2)
            self.abw_interface_statistics_table.setHorizontalHeaderLabels(["# of contacts", "Area (A^2)"])
            self.abw_interface_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.abw_interface_statistics_table.verticalHeader().setVisible(True)
            self.abw_interface_statistics_table.setVerticalHeaderLabels(["A", "B"])

            self.atomic_statistics_table = QtWidgets.QTableWidget()
            self.atomic_statistics_table.setRowCount(10)
            self.atomic_statistics_table.setColumnCount(3)
            self.atomic_statistics_table.setHorizontalHeaderLabels(["AB interface", "AW-BW interface", "ABW interface"])
            self.atomic_statistics_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
            self.atomic_statistics_table.verticalHeader().setVisible(True)
            self.atomic_statistics_table.setVerticalHeaderLabels(["# of atoms", "# of atoms of A", "# of atoms of B", "# of water molecules", "# of contacts", "# of buried atoms of A", "# of exposed atoms of A", "# of buried atoms of B", "# of exposed atoms of B", "Total perimeter"])

            self.dialog_left_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_left_results_layout.addWidget(QtWidgets.QLabel("<h2>AB interface statistics</h2>"))
            self.dialog_left_results_layout.addWidget(self.ab_interface_statistics_table)
            self.dialog_left_results_layout.addWidget(QtWidgets.QLabel("<h2>AW and BW interface statistics</h2>"))
            self.dialog_left_results_layout.addWidget(self.awbw_interface_patches_statistics_table)
            self.dialog_left_results_layout.addWidget(self.awbw_interface_statistics_table)
            self.dialog_left_results_layout.addWidget(QtWidgets.QLabel("<h2>ABW interface statistics</h2>"))
            self.dialog_left_results_layout.addWidget(self.abw_interface_patches_statistics_table)
            self.dialog_left_results_layout.addWidget(self.abw_interface_statistics_table)
            self.dialog_right_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_right_results_layout.addWidget(QtWidgets.QLabel("<h2>Atomic statistics</h2>"))
            self.dialog_right_results_layout.addWidget(self.atomic_statistics_table)

            self.dialog_left_results_pane = QtWidgets.QWidget()
            self.dialog_left_results_pane.setLayout(self.dialog_left_results_layout)
            self.dialog_right_results_pane = QtWidgets.QWidget()
            self.dialog_right_results_pane.setLayout(self.dialog_right_results_layout)
            self.dialog_results_layout = QtWidgets.QHBoxLayout()
            self.dialog_results_layout.addWidget(self.dialog_left_results_pane)
            self.dialog_results_layout.addWidget(self.dialog_right_results_pane)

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
            self.dialog_left_pane.setLayout(self.dialog_left_layout)
            self.dialog_left_pane.setSizePolicy(QtWidgets.QSizePolicy.Maximum, QtWidgets.QSizePolicy.Expanding)
            self.dialog_layout = QtWidgets.QHBoxLayout()
            self.dialog_layout.addWidget(self.dialog_left_pane)
            self.dialog_layout.addWidget(self.dialog_results_pane)

            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Space filling model interface')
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

        cmd = ["sbl-intervor-ABW-atomic.exe",
               "--log",
               "--verbose",
               "--directory", ".",
               "-p",  "4",
               "--water",
               "--interface-viewer", "pymol"]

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
        pymol.cmd.refresh()

        interface_files = glob.glob('sbl-intervor-ABW-atomic*.py')
        for f in interface_files:
            pymol.cmd.load(f)
        pymol.cmd.refresh()

        ## Parse output
        def water_particles(interface, tree, water_particle_ids) :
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

        def water_particle_ids(tree) :
            root = tree.getroot()
            water_particle_ids = {}
            for particle in root.findall(".//residue_name[.='HOH']/.."):
                water_particle_ids[particle.get('object_id')] = particle.find('residue_sequence_number').text + ":" + particle.find('chain_identifier').text + "." + particle.find('atom_name').text
            return water_particle_ids

        database = PALSE_xml_DB()
        database.load_from_directory("./", "./*interfaces.xml")

        files = glob.glob("./*interfaces.xml")
        tree = ET.parse(files[0])
        water_particle_ids = water_particle_ids(tree)

        atomic_statistics_df = pd.DataFrame(
            columns=["AB Interface", "AW-BW Interface", "ABW Interface"],
            index=["# of atoms", "# of atoms of A", "# of atoms of B", "# of water molecules", "# of contacts", "# of buried atoms of A", "# of exposed atoms of A", "# of buried atoms of B", "# of exposed atoms of B", "Total perimeter"],
            dtype=np.int32
        )
        ab_interface_df = pd.DataFrame(
            columns=["# of patches", "# of contacts", "Area (A^2)"],
            index =['AB'],
            dtype=np.int32
        )
        awbw_interface_patches_df = pd.DataFrame(
            columns=["# of patches"],
            index =['AWBW'],
            dtype=np.int32
        )
        awbw_interface_df = pd.DataFrame(
            columns=["# of contacts", "Area (A^2)"],
            index=["A", "B"],
            dtype=np.int32
        )
        abw_interface_patches_df = pd.DataFrame(
            columns=["# of patches"],
            index =['ABW'],
            dtype=np.int32
        )
        abw_interface_df = pd.DataFrame(
            columns=["# of contacts", "Area (A^2)"],
            index=["A", "B"],
            dtype=np.int32
        )

        def values(database, interface):
            vals = {}
            vals["number_of_particles"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles", float))[0]
            vals["number_of_particles_of_first_partner"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles_of_first_partner", float))[0]
            vals["number_of_particles_of_second_partner"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_particles_of_second_partner", float))[0]
            vals["number_of_water_molecules"] = len(water_particles(interface, tree, water_particle_ids))
            vals["number_of_contacts"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/" + interface + "_interface_statistics/number_of_contacts", float))[0]
            vals["number_of_buried_particles_A"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_buried_particles_A", float))[0]
            vals["number_of_exposed_particles_A"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_exposed_particles_A", float))[0]
            vals["number_of_buried_particles_B"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_buried_particles_B", float))[0]
            vals["number_of_exposed_particles_B"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/number_of_exposed_particles_B", float))[0]
            vals["total_perimeter"] = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database(interface + "_interface_output/total_perimeter", float))[0]
            return vals

        try:
            atomic_statistics_df["AB Interface"] = values(database, "AB").values()
        except:
            pass

        awbw_interface_in_output = False
        try:
            atomic_statistics_df["AW-BW Interface"] = values(database, "AW-BW").values()
            awbw_interface_in_output = True
        except:
            pass

        abw_interface_in_output = False
        try:
            atomic_statistics_df["ABW Interface"] = values(database, "ABW").values()
            abw_interface_in_output = True
        except:
            pass

        logfname = glob.glob('./sbl-intervor-ABW-atomic__log.txt')[0]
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
                            ab_interface_df['# of patches']['AB'] = int(fields[-1])
                    if section == 2:
                        if awbw_interface_in_output :
                            awbw_interface_patches_df['# of patches']['AWBW'] = int(fields[-1])
                    if section == 3:
                        if abw_interface_in_output :
                            abw_interface_patches_df['# of patches']['ABW'] = int(fields[-1])

                if line.startswith("-- -- Total:"):
                    if section == 1 and subsection == 1:
                        ab_interface_df['# of contacts']['AB'] = int(fields[-2].strip("(,"))
                        ab_interface_df['Area (A^2)']['AB'] = float(fields[-1].strip(")"))
                    if section == 2 :
                        if awbw_interface_in_output :
                            if subsection == 1:
                                awbw_interface_df['# of contacts']['A'] = int(fields[-2].strip("(,"))
                                awbw_interface_df['Area (A^2)']['A'] = float(fields[-1].strip(")"))
                            if subsection == 2:
                                awbw_interface_df['# of contacts']['B'] = int(fields[-2].strip("(,"))
                                awbw_interface_df['Area (A^2)']['B'] = float(fields[-1].strip(")"))
                    if section == 3:
                        if abw_interface_in_output:
                            if subsection == 1:
                                abw_interface_df['# of contacts']['A'] = int(fields[-2].strip("(,"))
                                abw_interface_df['Area (A^2)']['A'] = float(fields[-1].strip(")"))
                            if subsection == 2:
                                abw_interface_df['# of contacts']['B'] = int(fields[-2].strip("(,"))
                                abw_interface_df['Area (A^2)']['B'] = float(fields[-1].strip(")"))

        for i, (p, c, a) in enumerate(zip(ab_interface_df['# of patches'], ab_interface_df['# of contacts'], ab_interface_df['Area (A^2)'])) :
            self.ab_interface_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(str(int(p))))
            self.ab_interface_statistics_table.setItem(i, 1, QtWidgets.QTableWidgetItem(str(int(c))))
            self.ab_interface_statistics_table.setItem(i, 2, QtWidgets.QTableWidgetItem(format(a, '.2f')))

        if awbw_interface_in_output:
            for i, p in enumerate(awbw_interface_patches_df['# of patches']) :
                self.awbw_interface_patches_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(str(int(p))))

            for i, (c, a) in enumerate(zip(awbw_interface_df['# of contacts'], awbw_interface_df['Area (A^2)'])) :
                self.awbw_interface_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(str(int(c))))
                self.awbw_interface_statistics_table.setItem(i, 1, QtWidgets.QTableWidgetItem(format(a, '.2f')))

        if awbw_interface_in_output:
            for i, p in enumerate(abw_interface_patches_df['# of patches']) :
                self.abw_interface_patches_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(str(int(p))))

            for i, (c, a) in enumerate(zip(abw_interface_df['# of contacts'], abw_interface_df['Area (A^2)'])) :
                self.abw_interface_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(str(int(c))))
                self.abw_interface_statistics_table.setItem(i, 1, QtWidgets.QTableWidgetItem(str(format(a, '.2f'))))

        for i, (ab, awbw, abw) in enumerate(zip(atomic_statistics_df['AB Interface'], atomic_statistics_df['AW-BW Interface'], atomic_statistics_df['ABW Interface'])) :
            self.atomic_statistics_table.setItem(i, 0, QtWidgets.QTableWidgetItem(format(ab, '.2f')))
            if awbw_interface_in_output:
                self.atomic_statistics_table.setItem(i, 1, QtWidgets.QTableWidgetItem(format(awbw, '.2f')))
            if abw_interface_in_output:
                self.atomic_statistics_table.setItem(i, 2, QtWidgets.QTableWidgetItem(format(abw, '.2f')))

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

    addmenuitemqt('Space filling model interface', plugin_gui.exec, menuName="SBL")
