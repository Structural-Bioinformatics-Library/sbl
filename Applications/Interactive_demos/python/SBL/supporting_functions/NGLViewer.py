import os
import panel as pn
import param
import pandas as pd
from bokeh.models.widgets.tables import NumberFormatter, BooleanFormatter

from nglwrp import *

from .DisplayTabulator import DisplayTabulator

pn.extension('tabulator', css_files=[pn.io.resources.CSS_URLS['font-awesome']])

class NGLViewer(pn.pane.HTML):
    def __init__(self, **params):
        pn.config.js_files["ngl"]="ext/ngl.js"

        super().__init__(**params)

        self.pdb_string = param.String()

        self.selection = pn.widgets.TextInput(name='Atom selection', placeholder='(:A and 3-19 and .CA) or...')

        self.protein_structures = pn.widgets.Select(name='Proteic structure', options=[], width=100)

        self.representation_options =['ribbon', 'backbone', 'ball+stick', 'cartoon', 'hyperball', 'licorice', 'rope', 'spacefill', 'surface']
        self.representation = pn.widgets.Select(name='Representation', options=self.representation_options, width=100)

        self.color_scheme_options = ['chainid', 'resname', 'element', 'residueindex', 'bfactor', 'atomindex', 'occupancy', 'uniform']
        self.color_scheme = pn.widgets.Select(name='Color scheme', options=self.color_scheme_options, width=100)
        self.color_options = ['red', 'blue', 'green', 'purple', 'yellow', 'cyan', 'grey', 'brown', 'pink', 'orange', 'magenta']
        self.color = pn.widgets.Select(name='Color', options=[''] + self.color_options, width=100, disabled=True)

        def on_color_scheme_updated(event):
            if self.color_scheme.value == 'uniform':
                self.color.disabled = False
            else:
                self.color.value = ''
                self.color.disabled = True
        self.color_scheme.param.watch(on_color_scheme_updated, 'value', onlychanged=True)

        self.structure_df = pd.DataFrame(columns=['Structure \n name'])
        structure_editors={
            'Structure \n name': None
        }
        self.structure_tb = DisplayTabulator(
            self.structure_df,
            buttons={'Delete': '<i class="fa fa-trash"></i>'},
            editors=structure_editors,
            widths={'Structure \n name':570, 'Delete':20},
            selectable=1,
            layout='fit_columns'
        )

        self.representation_df = pd.DataFrame(columns=['Representation \n name', 'Selection', 'View mode', 'Color scheme', 'Color', 'Visibility'])
        representation_editors={
            'Representation \n name': None,
            'Selection': None,
            'View mode': None,
            'Color scheme': None,
            'Color': None,
            'Visibility': None
        }
        self.representation_tb = DisplayTabulator(
            self.representation_df,
            formatters={'Visibility': BooleanFormatter()},
            buttons={'Delete': '<i class="fa fa-trash"></i>'},
            editors=representation_editors,
            selectable=1,
            widths={'Selection':80, 'Representation \n name':150,'View mode':90, 'Color scheme':110, 'Color':60, 'Visibility':80, 'Delete':20},
            layout='fit_columns'
        )

        def on_structure_tb_click(e) :
            if e.column == "Delete":
                self.structures.pop(self.structure_tb.value.loc[e.row, 'Structure \n name'])
                self.update()
            else :
                clicked_struct_name = self.structure_tb.value.loc[e.row, 'Structure \n name']
                self.display_representations(clicked_struct_name)
            return

        self.structure_tb.on_click(on_structure_tb_click)

        def on_representation_tb_click(e) :
            if e.column == "Delete":
                current_struct_row = self.structure_tb.selection[0]
                current_struct_name = self.structure_tb.value.loc[current_struct_row, 'Structure \n name']
                s = self.structures[current_struct_name]
                s.representations.pop(self.representation_tb.value.loc[e.row, 'Representation \n name'])

                self.update()

                self.display_representations(current_struct_name)


            elif e.column == "Visibility":
                current_struct_row = self.structure_tb.selection[0]
                current_struct_name = self.structure_tb.value.loc[current_struct_row, 'Structure \n name']
                s = self.structures[current_struct_name]
                sr = s.representations[self.representation_tb.value.loc[e.row, 'Representation \n name']]
                visible = sr.visible
                sr.visible = not visible

                self.update()

                self.display_representations(current_struct_name)

            return

        self.representation_tb.on_click(on_representation_tb_click)

        self.add_button = pn.widgets.Button(name='Add', button_type="success", width=50)
        self.add_button.on_click(self.add_to_repdf)

        # Structures
        self.structures = {}

        self.ngl_header = '''
        <div id='viewport' style='width:100%; height:100%;'></div>
        <script>
          stage = new NGL.Stage('viewport', { backgroundColor: 'white'});
          if (window.ngl_orientationMatrix) {
            stage.viewerControls.orient(window.ngl_orientationMatrix);
            stage.viewerControls.distance(window.ngl_cameraPosition);
          } else {
            stage.autoView();
          }
        '''

        self.ngl_body = '''
          stage.loadFile();
        '''

        self.ngl_footer = '''
          stage.signals.hovered.add(function (dx, dy) {
            window.ngl_orientationMatrix = stage.viewerControls.getOrientation();
          });
          stage.mouseObserver.signals.scrolled.add(function (delta) {
            window.ngl_cameraPosition = stage.viewer.camera.position.z;
          });
          setTimeout(function () {
            if (window.ngl_orientationMatrix) {
                stage.viewerControls.orient(window.ngl_orientationMatrix);
                stage.viewerControls.distance(window.ngl_cameraPosition);
              } else {
                stage.autoView();
              }
            }, 100);

        </script>
        '''

        self.object = self.ngl_header + self.ngl_body + self.ngl_footer

    # Displays in the representation_tb the representation properties of a structure given by structure_name
    def display_representations(self, structure_name) :
        s = self.structures[structure_name]
        if not s :
            print('NGLViewer::display_representation : structure_name not existing in structures.')
            return

        self.representation_df.drop(self.representation_df.index, inplace=True)
        for sr in s.representations.values():
            representation_entry = {
                'Representation \n name' : sr.name,
                'Selection': sr.properties.get('sele'),
                'View mode': sr.representation,
                'Color scheme': sr.properties.get('color_scheme'),
                'Color': sr.properties.get('color'),
                'Visibility' : sr.visible
            }
            self.representation_df.loc[len(self.representation_df.index)] = representation_entry
        self.update_representation_tb()
        return

    def add_to_repdf(self, event):
        def first_free_index_manual_representations(name) :
            manuals = []
            for srk in self.structures[name].representations.keys():
                if srk.startswith("Manual "):
                    manuals.append(int(srk.split()[-1]))
            if len(manuals) == 0:
                return 1

            missing = [x for x in range(manuals[0], manuals[-1]+1)if x not in manuals]
            if len(missing) == 0:
                return len(manuals) + 1
            return missing[0]

        self.add_structure_representation(self.protein_structures.value, NGLStructureRepresentationProtein(name="Manual " + str(first_free_index_manual_representations(self.protein_structures.value)), representation=self.representation.value, visible=True, properties={'sele': self.selection.value_input, 'color_scheme' : self.color_scheme.value, 'color' : self.color.value}))

        self.update()

        current_struct_row = self.structure_tb.selection[0]
        current_struct_name = self.structure_tb.value.loc[current_struct_row, 'Structure \n name']
        self.display_representations(current_struct_name)


    def add_structure(self, structure):
        self.structures[structure.name] = structure

    def add_structure_representation(self, structure_name, representation):
        if structure_name not in self.structures:
            print("Unkown structure")
            return
        self.structures[structure_name].add_representation(representation)

    def update_structure_tb(self):
        self.structure_tb.value = self.structure_df

    def update_representation_tb(self):
        self.representation_tb.value = self.representation_df

    def add_structure_representations_to_repdf(self, s):
        structure_entry = {
            'Structure \n name': s.name
        }
        self.structure_df.loc[len(self.structure_df.index)] = structure_entry
        return

    def add_mesh_structure(self, name, mesh, colors):
        structure = NGLStructureMesh(name = name,
                                     loader_js = "var shape = new NGL.Shape('shape', { disableImpostor: true }); shape.addMesh(" + str(mesh) + "," + str(colors) + "); var o = stage.addComponentFromObject(shape)");
        structure.add_representation(NGLStructureRepresentationMesh(name="Mesh", representation='buffer', visible=True, properties={}));
        self.add_structure(structure);
        self.update();

    def add_cylinder_structure(self, name, position_1, position_2, color_1, color_2, radius):
        structure = NGLStructureCylinderBuffer(name = name,
                                               loader_js = "var shape = new NGL.Shape('shape', { disableImpostor: true }); var cylinder_buffer = new NGL.CylinderBuffer({ position1: new Float32Array(" + str(position_1) + "), position2: new Float32Array(" + str(position_2) + "), color: new Float32Array(" + str(color_1) + "), color2: new Float32Array(" +  str(color_2) + "), radius: new Float32Array(" + str(radius) + ")}); shape.addBuffer(cylinder_buffer);  var o = stage.addComponentFromObject(shape);");
        structure.add_representation(NGLStructureRepresentationCylinderBuffer(name="Wire", representation='buffer', visible=True, properties={}));
        self.add_structure(structure);
        self.update();

    def _update_object_from_pdb_string(self):
        structure = NGLStructureProtein(name ='Structure',
                                        loader_js = "var PDBString = `" + self.pdb_string + "`; stage.loadFile(new Blob([PDBString], {type: 'text/plain'}), { ext:'pdb', name: 'Structure'})")
        structure.add_representation(NGLStructureRepresentationProtein(name="Default", representation=self.representation.value, visible=True, properties={'sele': 'all', 'color_scheme': self.color_scheme.value}))
        self.add_structure(structure=structure);
        self.update();

    def update(self):
        self.structure_df.drop(self.structure_df.index, inplace=True)
        self.representation_df.drop(self.representation_df.index, inplace=True)

        self.ngl_body = ""
        for s in self.structures.values():
            self.ngl_body += s.js_code_with_representations();

        protein_options = []
        for s in self.structures.values():
            self.add_structure_representations_to_repdf(s)
            if isinstance(s, NGLStructureProtein) :
                protein_options.append(s.name)

        self.protein_structures.options = protein_options
        self.update_structure_tb()
        self.update_representation_tb()
        self.object = self.ngl_header + self.ngl_body + self.ngl_footer

    def reset(self):
        self.ngl_body = "stage.loadFile();"
        self.object = self.ngl_header + self.ngl_body + self.ngl_footer;
