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
from PyQt5.QtCore import QThread, QObject, pyqtSignal
from PyQt5.QtWidgets import QProgressBar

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

class ComplexesWidget(QtWidgets.QWidget):
    def __init__(self):

        super().__init__()

        self.complexes_layout = QtWidgets.QHBoxLayout(self)
        self.complexes_layout.setDirection(QtWidgets.QBoxLayout.RightToLeft)
        self.setLayout(self.complexes_layout)

        self.init()

    def init(self) :
        self.plus_button = QtWidgets.QPushButton()
        self.plus_button.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.plus_button.setText("+")

        self.complexes_layout.addWidget(self.plus_button)

        self.plus_button.clicked.connect(self.on_plus_button_clicked)

        self.complex_widgets = []

        self.residue_selection = []

    def clear(self):
        # Removes proteins
        pymol.cmd.delete('all')

        self.plus_button.deleteLater()

        for cw in self.complex_widgets :
            cw.deleteLater()

        # Initialize again
        self.init()

    def on_plus_button_clicked(self) :
        complex_widget = ComplexWidget()

        self.complex_widgets.append(complex_widget)

        self.complexes_layout.addWidget(complex_widget)

    def get_configuration_as_text(self) :
        text = "[MISA Configuration"
        for rs in self.residue_selection :
            text += " (" + str(rs[0]) + ", " + str(rs[1]) + ")"
        text += "]"
        text += "\n"
        text += "\n"

        for cw in self.complex_widgets :
            name = cw.partner_name.text()
            chain_A = cw.partner_chains_A.currentItem()
            chain_B = cw.partner_chains_B.currentItem()

            # The letter of the complex partner is ignored (meaning C, D = A, B)
            if chain_A and chain_B :
                text += name + ".pdb (A, " + chain_A.text() + ", DocA, docA) (B, " + chain_B.text() + ", DocB, docB)\n"
            elif chain_A:
                text += name + ".pdb (A, " + chain_A.text() + ", DocA, docA)\n"
            else :
                #We could potentially consider chain_B as chain_A if only chain_B is provided
                print("Missing chain for parnter A.")

        return text

    def set_configuration_as_text(self, text) :

        self.clear()

        data = []

        i = 0


        for l in text :
            if i == 0 :
                pattern = r"\((.*?)\)"
                matches = re.findall(pattern, l)
                for m in matches :
                    split = m.split(",")
                    self.residue_selection.append([int(split[0]), int(split[1])])

            if i < 2 :
                i += 1
                continue

            extension = ".pdb"

            els = l.split(" ")
            name = els[0].replace(".pdb", "")

            chain_A = els[2].strip("()").replace(",", "")

            # There may only be one partner (i.e. protein unbound form)
            chain_B = None
            if len(els) > 5 :
                chain_B = els[6].strip("()").replace(",", "")

            data.append([name, chain_A, chain_B])

        for e in data :
            complex_widget = ComplexWidget()

            self.complexes_layout.addWidget(complex_widget)

            self.complex_widgets.append(complex_widget)

            complex_widget.partner_name.setText(e[0])
            r = pymol.cmd.fetch(e[0], type="pdb", async_=0)
            if r != -1:
                pymol.cmd.refresh()
                complex_widget.partner_chains_A.addItems(pymol.cmd.get_chains(e[0]))
                complex_widget.partner_chains_B.addItems(pymol.cmd.get_chains(e[0]))

            for i in range(complex_widget.partner_chains_A.count()) :
                item = complex_widget.partner_chains_A.item(i)
                if item.text() == e[1] :
                    complex_widget.partner_chains_A.setCurrentItem(item)
                    # item.setSelected(True)

            if e[2]:
                for i in range(complex_widget.partner_chains_B.count()) :
                    item = complex_widget.partner_chains_B.item(i)
                    if item.text() == e[2] :
                        complex_widget.partner_chains_B.setCurrentItem(item)
                        # item.setSelected(True)

class ComplexWidget(QtWidgets.QWidget):
    def __init__(self):

        super().__init__()

        self.complex_layout = QtWidgets.QVBoxLayout()
        self.setLayout(self.complex_layout)

        self.partner_name = QtWidgets.QLineEdit(self)

        self.partner_chains_A = QtWidgets.QListWidget(self)

        self.partner_chains_B = QtWidgets.QListWidget(self)

        self.complex_layout.addWidget(self.partner_name)
        self.complex_layout.addWidget(self.partner_chains_A)
        self.complex_layout.addWidget(self.partner_chains_B)

        self.partner_name.returnPressed.connect(self.on_partner_name_returnPressed)
        self.partner_chains_A.itemSelectionChanged.connect(self.on_partner_chains_A_itemSelectionChanged)
        self.partner_chains_B.itemSelectionChanged.connect(self.on_partner_chains_B_itemSelectionChanged)

        self.previous_pdb_name = None

    def on_partner_name_returnPressed(self):
        pdb_name = self.partner_name.text()

        if self.previous_pdb_name != None :
            pymol.cmd.delete(self.previous_pdb_name)
            self.partner_chains_A.clear()
            self.partner_chains_B.clear()

            self.previous_pdb_name = None

        r = pymol.cmd.fetch(pdb_name, type="pdb", async_=0)
        if r != -1:
            pymol.cmd.refresh()
            self.partner_chains_A.addItems(pymol.cmd.get_chains(pdb_name))
            self.partner_chains_B.addItems(pymol.cmd.get_chains(pdb_name))
            self.previous_pdb_name = r

    def update_chain_colors(self) :
        pdb_name = self.partner_name.text()

        chains = set(pymol.cmd.get_chains(pdb_name))
        selected_chains_A = set([e.text() for e in self.partner_chains_A.selectedItems()])
        selected_chains_B = set([e.text() for e in self.partner_chains_B.selectedItems()])

        for c in chains :
            pymol.cmd.color("grey", pdb_name + " and chain " + c)

        for c_A in selected_chains_A :
            pymol.cmd.color("blue", pdb_name + " and chain " + c_A)

        for c_B in selected_chains_B :
            pymol.cmd.color("red", pdb_name + " and chain " + c_B)

        #If there is a double selection ?
        double_selection = selected_chains_A.intersection(selected_chains_B)
        for c_D in double_selection :
            pymol.cmd.color("purple", pdb_name + " and chain " + c_D)

    def on_partner_chains_A_itemSelectionChanged(self) :
        self.update_chain_colors()

    def on_partner_chains_B_itemSelectionChanged(self) :
        self.update_chain_colors()

class Worker(QObject):
    updated = pyqtSignal(int)  # Signal emitted when the task is advancing
    html_text_updated = pyqtSignal(str) # Signal emitted when the result html text is generated
    finished = pyqtSignal(int)  # Signal emitted when the task is finished : 0 for sucess, 1 for failure

    plugin = None

    def run(self):
        self.updated.emit(0)

        odir = "./Multiple_interface_string_aligment"
        input_dir = '.'

        if os.path.isdir(odir) :
            shutil.rmtree(odir)
        os.mkdir(odir)

        config_path = os.path.join(odir, "MISA_config.txt")
        f = open(config_path, "w")
        f.write(self.plugin.complexes_pane.get_configuration_as_text())
        f.close()

        with open(config_path, "r") as file:
            for l in file :
                # don't fetch if already loaded
                # The following loads all mentionned pdb files (as *.pdb)
                extension = ".pdb"
                match = re.search(r'(?<=\b)\w+(?=' + re.escape(extension) + r'\b)', l)
                if match:
                    pdb = match.group(0)
                    objects = pymol.cmd.get_names("objects")
                    if pdb not in objects:
                        pymol.cmd.fetch(pdb, type="pdb")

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

            preprocessor = MISA_preprocessor(config_path, idir, pdir, True, vdir, True, verbose, 4, pymol_export=True)
            file_specs, pdb_complex, pdb_id2path, windows = preprocessor.run()

            self.updated.emit(20)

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

            self.updated.emit(40)

            constructor  = MISA_constructor(pdir, idir, odir, adir, verbose, 'misa-demo', [], file_specs, pdb_complex, pdb_id2path, windows)
            all_MISA     = constructor.run()

            self.updated.emit(70)

            c_constructor = cMISA_constructor(verbose, all_MISA, idir, vdir, odir, pdb_id2path, 2)
            all_cMISA    = c_constructor.run()

            self.updated.emit(90)

            c_constructor = cMISA_constructor(verbose, all_MISA, idir, vdir, odir, pdb_id2path, 2)
            c_recorder    = cMISA_recorder(verbose, 'misa-demo', all_cMISA, odir, True)
            c_recorder.run()
            file_paths = glob.glob(os.path.join(odir, "./*.html"))

            html_text = ""
            for fp in file_paths :
                file = QtCore.QFile(fp);
                file.open(QtCore.QFile.ReadOnly | QtCore.QFile.Text);
                ts_file = QtCore.QTextStream(file);
                html_text += ts_file.readAll()
            self.html_text_updated.emit(html_text)

        self.updated.emit(100)

        self.finished.emit(0)

        return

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
            # Thread
            self.thread = QThread()
            self.worker = Worker()
            self.worker.moveToThread(self.thread)
            self.worker.finished.connect(self.finish)
            self.worker.finished.connect(self.thread.quit)
            self.worker.updated.connect(self.update_progress)
            self.worker.html_text_updated.connect(self.update_html_text)
            self.thread.started.connect(self.worker.run)
            #self.worker.finished.connect(self.worker.deleteLater)
            #self.thread.finished.connect(self.thread.deleteLater)

            # Intro
            self.dialog_introduction_layout = QtWidgets.QVBoxLayout()
            label = QtWidgets.QLabel("Alignments of strings coding properties of a.a. found at protein-protein interfaces.")
            label.setWordWrap(True)
            self.dialog_introduction_layout.addWidget(label)

            #Inputs
            self.load_file_dialog = QtWidgets.QFileDialog(self.dialog)
            self.load_file_dialog.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
            self.load_file_dialog.setNameFilters(["MISA file (*.txt)"]);
            self.load_file_dialog_button = QtWidgets.QPushButton('Load MISA configuration file', self.dialog)
            self.load_file_dialog_button.clicked.connect(self._on_load_file_dialog_button_clicked)

            ## Dynamic complex selections
            self.complexes_pane = ComplexesWidget()
            self.complexes_pane_scroller = QtWidgets.QScrollArea()
            self.complexes_pane_scroller.setWidgetResizable(True)
            self.complexes_pane_scroller.setWidget(self.complexes_pane)
            
            self.save_file_dialog_button = QtWidgets.QPushButton('Save MISA configuration file', self.dialog)
            self.save_file_dialog_button.clicked.connect(self._on_save_file_dialog_button_clicked)

            self.run_button = QtWidgets.QPushButton('Run', self.dialog)
            self.run_button.setStyleSheet("background-color : green")
            self.run_button.clicked.connect(self._on_run_button_clicked)

            self.progress_bar = QProgressBar()

            self.dialog_parameters_layout = QtWidgets.QVBoxLayout()
            self.dialog_parameters_layout.addWidget(self.load_file_dialog_button)
            self.dialog_parameters_layout.addWidget(self.complexes_pane_scroller)
            self.dialog_parameters_layout.addWidget(self.save_file_dialog_button)
            self.dialog_parameters_layout.addWidget(self.run_button)
            self.dialog_parameters_layout.addWidget(self.progress_bar)

            self.printer = QtPrintSupport.QPrinter(QtPrintSupport.QPrinter.HighResolution)
            self.printer.setFullPage(True)

            self.textedit = QtWidgets.QTextEdit()
            self.textedit.setReadOnly(True)

            self.save_result_button = QtWidgets.QPushButton('Save results', self.dialog)
            self.save_result_button.clicked.connect(self._on_save_result_button_clicked)

            self.dialog_results_layout = QtWidgets.QVBoxLayout()
            self.dialog_results_layout.addWidget(self.textedit)
            self.dialog_results_layout.addWidget(self.save_result_button)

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
            self.dialog_splitter = QtWidgets.QSplitter()
            self.dialog_splitter.addWidget(self.dialog_left_pane)
            self.dialog_splitter.addWidget(self.dialog_results_pane)
            self.dialog_layout.addWidget(self.dialog_splitter)


            self.dialog = QtWidgets.QWidget()
            self.dialog.setWindowTitle('Multiple interface string alignment')
            self.dialog.setLayout(self.dialog_layout)

        self.dialog.show()

    def _on_load_file_dialog_button_clicked(self):
        if self.load_file_dialog.exec() :
            selected_files = self.load_file_dialog.selectedFiles()
            if len(self.load_file_dialog.selectedFiles()) > 0 :
                self.filename = selected_files[0]
                self.load_file_dialog_button.setText(os.path.basename(self.filename))
                self.load_file_dialog_button.setToolTip(self.filename)

                with open(self.filename, "r") as file:
                    self.complexes_pane.set_configuration_as_text(file.readlines())


    def _on_save_file_dialog_button_clicked(self):
        file_name = QtWidgets.QFileDialog.getSaveFileName(None, "Save MISA configuration", "", "Text file (*.txt)")
        if file_name[0] != '':
            f = open(file_name[0], "w")
            f.write(self.complexes_pane.get_configuration_as_text())
            f.close()

    def _reset(self):
        return

    def _on_run_button_clicked(self):
        self._reset()
        self.run_button.setText("Running...")
        self.run_button.setDisabled(True)
        self.run_button.setStyleSheet("background-color : orange")
        self.load_file_dialog_button.setDisabled(True)
        self.complexes_pane.setDisabled(True)

        self.worker.plugin = self
        self.thread.start()

    def finish(self, value):
        if value == 0:
            self.run_button.setText("Run")
            self.run_button.setDisabled(False)
            self.run_button.setStyleSheet("background-color : green")

            self.load_file_dialog_button.setDisabled(False)
            self.complexes_pane.setDisabled(False)
            pymol.cmd.reset()

        else :
            self.run_button.setText("Failed")
            self.run_button.setDisabled(False)
            self.run_button.setStyleSheet("background-color : red")

            self.load_file_dialog_button.setDisabled(False)
            self.complexes_pane.setDisabled(False)

    def update_progress(self, value):
        self.progress_bar.setValue(value)

    def update_html_text(self, html_text):
        self.textedit.setHtml(html_text)

    def _on_save_result_button_clicked(self):
        file_name = QtWidgets.QFileDialog.getSaveFileName(None, "Save results", "", "HTML file (*.html)")
        if file_name[0] != '':
            f = open(file_name[0], "w")
            f.write(self.textedit.toHtml())
            f.close()


plugin_gui = None
def __init_plugin__(app=None):

    global plugin_gui

    if not plugin_gui:
        plugin_gui = PluginGui()

    pmgapp = pymol.gui.get_pmgapp()

    if "SBL" not in pmgapp.menuBar._menudict :
        pmgapp.menuBar.addcascademenu("PluginQt", "SBL")

    addmenuitemqt('Multiple interface string alignment', plugin_gui.exec, menuName="SBL")
