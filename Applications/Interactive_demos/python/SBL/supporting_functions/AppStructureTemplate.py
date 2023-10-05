import panel as pn
import param
import urllib.request
import subprocess
import pdb
import panel as pn

from nglwrp import *

from .NGLViewer import NGLViewer
from .AppTemplate import AppTemplate

pn.config.js_files["ngl"]="ext/ngl.js"

class AppStructureTemplate(AppTemplate):

    def __init__(self, **params):
        super().__init__(**params)

        # Fixed parameters
        self.zip_file_name = f"{self.init_time}.zip"
        self.ifname = self.wdir + "/input/structure.pdb"

        self.param_tabs = pn.Column()
        # Create buttons
        ## Download button
        self.download = pn.widgets.FileDownload(name="", label="Download results", filename=self.zip_file_name, callback=self._download_callback, button_type="primary")

        ## Create example button
        self.example_button = pn.widgets.Button(name='Example', button_type="warning")
        self.example_button.on_click(self._on_example_button_click)

        self.additional_parameter_button = pn.widgets.Button(name='Additional parameters', button_type="default")
        self.additional_parameter_button.on_click(self._on_additional_parameter_button_click)

        ## Create progress bar
        self.progress_bar = pn.widgets.Progress(sizing_mode='stretch_width')
        self.progress_bar.visible = False

        # User-defined parameters
        ## Input structure PDB code
        self.rcsb_input = pn.widgets.TextInput(name='RCSB Input', placeholder='Enter a PDB ID')
        ## Input structure filename
        self.file_input = pn.widgets.FileInput(accept='.pdb')

        # NGLViewer instance
        self.ngl_html = NGLViewer(height=500, width=650)

        # Callbacks
        self.rcsb_input_watcher = self.rcsb_input.param.watch(self._load_structure_from_rcsb, 'value', onlychanged=True)
        self.file_input_watcher = self.file_input.param.watch(self._load_structure_from_file, 'value', onlychanged=True)

    def _on_additional_parameter_button_click(self, event) :
        exe_name = self.executable_name()
        if exe_name :
            cmd = [exe_name, "--help"]
            help_output = subprocess.check_output(cmd).decode("utf-8")
            help_output = "<span style='white-space: pre-line'><span style='font-weight: bold'> Available options when lauching from shell : </span> \n \n" + help_output + "</span>"
            self.modal[0].clear()
            self.modal[0].append(pn.pane.HTML(help_output))
            self.open_modal()

    def _download_callback(self):
        """
        A FileDownload callback will return a file-like object which can be serialized
        and sent to the client.
        """
        self.download.filename = self.zip_file_name
        file = os.path.basename(self.zip_file_name)
        self.dlog("Creating zip file " + os.path.splitext(file)[0])
        shutil.make_archive(os.path.splitext(file)[0], 'zip', self.wdir)
        file = open(self.zip_file_name,"rb")
        return file

    def save_command(self, conn, id):
        # Adds specific requirements
        cursor = conn.cursor()

        # Check whether the complex is provided through rcsb or file
        if self.rcsb_input.value and self.file_input.value :
            print("Error as rcsb and file_input can't be set at the same time.")
            return

        if self.rcsb_input.value :
            sql = "INSERT INTO sbl.structures (id, structure_id) VALUES(%s, %s)"
            val = (id, self.rcsb_input.value);
            cursor.execute(sql, val)
            conn.commit()
        elif self.file_input.value:
            sql = "INSERT INTO sbl.structures (id, structure_blob) VALUES(%s, %s)"
            val = (id, self.file_input.value);
            cursor.execute(sql, val)
            conn.commit()
        else :
            print("Error as nor rcsb nor file_input is set.")

        return

    def display_images(self, images, locations):
        for i in range(len(images)):
            self.axs[i].set_xticks([]); self.axs[i].set_yticks([])
            self.axs[i].imshow(Image.open(images[i]))
            self.figs[i].set_tight_layout(True)

    def executable_name(self):
        print("To implement")

    def _on_example_button_click(self, event) :
        self.load_example()

    def load_example(self):
        print("To implement")

    def _load_structure_from_rcsb(self, event=None):
        with urllib.request.urlopen("https://files.rcsb.org/download/{0}.pdb".format(event.new.upper())) as response:
            self.ngl_html.pdb_string = response.read().decode()
            structure_file = open(self.ifname, 'w')
            structure_file.write(self.ngl_html.pdb_string)
            structure_file.close()
            self.ngl_html._update_object_from_pdb_string()

    def _load_structure_from_file(self, event=None):
        self.ngl_html.pdb_string = self.file_input.value.decode()
        structure_file = open(self.ifname, 'w')
        structure_file.write(self.ngl_html.pdb_string)
        structure_file.close()
        self.ngl_html._update_object_from_pdb_string()

    def initParams():
        return pn.Column()

    def paramBar(self):
        col = pn.Column()
        col.append('### Input structure')
        col.append(pn.Row(self.file_input))
        col.append(pn.Row(self.rcsb_input))
        col.append('### Parameters')
        col.append(self.initParams())
        col.append(self.additional_parameter_button)
        return col

    def runParamBar(self):
        col = pn.Column()
        col.append(self.run_button)
        col.append(self.progress_bar)
        col.append(self.download)
        return col

    def viewSection(self):
        col = pn.Column()
        col.append(pn.Row("##Structure"))
        col.append(pn.Row(self.ngl_html))
        col.append(pn.Row(pn.Column(pn.Row(self.ngl_html.protein_structures, self.ngl_html.selection), pn.Row(self.ngl_html.representation, self.ngl_html.color_scheme, self.ngl_html.color)), pn.layout.HSpacer(), pn.Column(pn.layout.VSpacer(), self.ngl_html.add_button, pn.layout.VSpacer()), background='WhiteSmoke', width=660))
        col.append(pn.Row(self.ngl_html.structure_tb))
        col.append(pn.Row(self.ngl_html.representation_tb))
        return col

    def runSection(self):
        col = pn.Column()
        col.append(self.paramBar())
        col.append(self.runParamBar())
        return col
