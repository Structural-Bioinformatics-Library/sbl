import sys
import os
import glob
import panel as pn
import pandas as pd
import numpy as np
from bokeh.models.widgets.tables import NumberFormatter
from SBL.PALSE import *

from supporting_functions import *
from nglwrp import *

import holoviews as hv
from holoviews.util.transform import dim
from holoviews.selection import link_selections
from holoviews.operation.element import histogram
from holoviews import opts

data_dir = os.path.dirname(__file__) + "/data/"
support_dir = os.path.dirname(__file__) + "/support/"

hv.extension('bokeh')

class SpaceSurfaceVolumeDashboard(AppStructureTemplate):
    def __init__(self, **params):
        super(SpaceSurfaceVolumeDashboard, self).__init__(**params)

        # User-defined parameters
        ## Whether to compute and display the exposed surface area as a wireframe
        self.display_wire = pn.widgets.Checkbox(name='Display exposed surface area as wireframe')
        self.water_radius = pn.widgets.FloatSlider(name='Water radius', start = 0., end = 2., value = 1.4)

        self.statistics_df = pd.DataFrame(columns=["Per-residue average surface [A^2]", "Per-residue average volume [A^3]"])
        self.statistics_tb = DisplayTabulator(
            self.statistics_df,
            show_index=False,
            formatters = {
                "Per-residue average surface [A^2]": NumberFormatter(format='0.00'),
                "Per-residue average volume [A^3]": NumberFormatter(format='0.00')
            },
            widths={
                "Per-residue average surface [A^2]":230,
                "Per-residue average volume [A^3]":240}
        )

        self.initDashboard()

    def initParams(self):
        col = pn.Column()
        col.append(self.water_radius)
        col.append(self.display_wire)
        return col

    def resultSection(self):
        stext = """This histogram plots the per-residue surface of the complex"""

        vtext = """This histogram plots the per-residue volume of the complex"""

        col = pn.Column(width=600)

        col.append("##Results")
        col.append("###Molecular structure analysis")
        col.append(self.summary_table())
        col.append("###Area")
        col.append(pn.widgets.StaticText(value=stext))
        col.append(pn.Spacer(sizing_mode='stretch_both'))
        col.append("###Volume")
        col.append(pn.widgets.StaticText(value=vtext))
        col.append(pn.Spacer(sizing_mode='stretch_both'))
        col.append("###Statistics")
        col.append(self.statistics_tb)
        return col

    def introBar(self):
        text = """Surface areas and volumes of molecular models are fundamental quantities in structural bioinformatics.
    The application <a href="https://sbl.inria.fr/doc/Space_filling_model_surface_volume-user-manual.html">sbl-vorlume-pdb.exe</a>
    precisely calculates the surface area and volumes of a molecular structure (molecule or complex), as well as the main topological invariants
"""

        col = pn.Column()
        col.append('##Introduction')
        col.append(pn.Row(pn.pane.PNG(support_dir + "Space_filling_model_surface_volume_logo.png", width=300)))
        col.append(pn.Row(pn.widgets.StaticText(value=text)))
        col.append(self.example_button)
        return col

    def load_example(self):
        self.rcsb_input.value = "1occ"

    def executable_name(self):
        return "sbl-vorlume-pdb.exe"

    def application_name(self):
        return 'Space filling model surface volume'

    def run_computation(self):

        if not os.path.exists(self.ifname):
            self.display_input_error("A structure must be provided prior to running the algorithm.")
            return

        cmd = [self.executable_name(),
                   "-f", self.ifname,
                   "--directory", self.wdir + "/output",
                   "--radius-water", self.water_radius.value,
                   "-p", 4,
                   "--verbose",
                   "--output-prefix",
                   "--log"]
        if self.display_wire.value :
            cmd += ["--boundary-viewer", "vmd"]

        success = self.run_core(cmd)

        if success:
            self.update_statistics_tb()
            self.update_plot()
            self.result_section[2] = self.summary_table()

            if self.display_wire.value :
                self.display_exposed_surface_area_wireframe()

    def update_statistics_tb(self):
        database = PALSE_xml_DB()
        database.load_from_directory(self.wdir + "/output/","./*residues_volume.xml")

        # from the XML files, retrive the  volume of atomic restrictions and compute the average
        self.volumes = database.get_all_data_values_from_database("residues/item/volume", float)
        self.volumes = PALSE_DS_manipulator.convert_listoflists_to_list(self.volumes)
        ave_volume = sum(self.volumes)/float(len(self.volumes))

        # from the XML files, retrive the  surface areas of atomic restrictions and compute the average
        self.areas = database.get_all_data_values_from_database("residues/item/area", float)
        self.areas = PALSE_DS_manipulator.convert_listoflists_to_list(self.areas)
        ave_area = sum(self.areas)/float(len(self.areas))

        self.statistics_df['Per-residue average volume [A^3]']= [ave_volume]
        self.statistics_df['Per-residue average surface [A^2]'] = [ave_area]
        self.statistics_tb.value = self.statistics_df

    def summary_table(self):
        """
        Returns
        --------
        table : DisplayTabulator
            A table visualization displaying information available in the log
            file generated by the algorithm executed in run_computation.
            If called as the log file has not been generated, it returns an
            empty table.
        """

        col = pn.Column(width=600)

        topology_df = pd.DataFrame(columns = ['Type', 'Value'])
        geometry_df = pd.DataFrame(columns = ['Statistic', 'Value'])

        logfname = self.find_file_in_output_directory('__log.txt')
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
                col.append(pn.pane.Markdown('####Topology (Betti numbers)'))
                betti_tabulator = DisplayTabulator(
                    topology_df,
                    widths = {'Type': 250, 'Value':200},
                    formatters = {'Value': NumberFormatter(format='0')}
                )
                col.append(betti_tabulator)
                col.append('####Geometry')

                geometry_table = DisplayTabulator(
                    geometry_df,
                    widths = {'Statistic': 250, 'Value':200},
                    formatters = {'Value': NumberFormatter(format='0.00')}
                )
                col.append(geometry_table)
        return col

    def display_exposed_surface_area_wireframe(self):
        ##########
        pathname = self.wdir + "/output/*.vmd"
        files = glob.glob(pathname)
        if len(files) == 1:
            with open(files[0]) as f:
                position_1 = []
                position_2 = []
                color_1 = []
                color_2 = []
                radius = []
                for l in f:
                    if l.startswith('graphics top cylinder'):
                        fields = l.split()
                        position_1 += [fields[3].strip("{"), fields[4], fields[5].strip("}")]
                        position_2 += [fields[6].strip("{"), fields[7], fields[8].strip("}")]
                        color_1    += [1, 0, 0]
                        color_2    += [1, 0, 0]
                        radius     += [float(fields[10])]

                self.ngl_html.add_cylinder_structure('Molecular surface', position_1, position_2, color_1, color_2, radius)
                self.ngl_html.update()

    def update_plot(self):

        database = PALSE_xml_DB()
        database.load_from_directory(self.wdir + "/output/","./*residues_volume.xml")

        def residue_selection():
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

        self.lsi = link_selections.instance()

        residue_df = residue_selection()

        ds = hv.Dataset(residue_df, ['name', 'residue_name', 'area', 'volume'])
        area_hist = self.lsi(histogram(ds, dimension='area', normed=False).opts(color="green"))
        volume_hist = self.lsi(histogram(ds, dimension='volume', normed=False).opts(color="red"))

        def update_ngl_viewer(plot, element):
            if self.lsi.selection_expr is not None:
                selection = self.lsi.selection_expr.apply(ds)
                selection = ds.data[selection]['name'].to_numpy()
                selection = " or ".join(selection)
                self.ngl_html.add_structure_representation("Structure", NGLStructureRepresentationProtein(representation='licorice', name="Histogram selection", visible=True, properties={'sele': selection}))
                self.ngl_html.update()

        area_hist.opts(opts.Histogram(width=550, hooks=[update_ngl_viewer]))
        volume_hist.opts(opts.Histogram(width=550, hooks=[update_ngl_viewer]))

        self.result_section[5] = pn.pane.HoloViews(area_hist)
        self.result_section[8] = pn.pane.HoloViews(volume_hist)

app = SpaceSurfaceVolumeDashboard(header_background='red')
app.servable()
