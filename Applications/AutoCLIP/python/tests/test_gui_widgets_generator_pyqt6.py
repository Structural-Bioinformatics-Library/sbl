import os
import sys
import pytest
from unittest.mock import patch, MagicMock, call

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_widgets_generator_pyqt6 import _WidgetGeneratorPyQt6
from SBL.gui_json_schema import Widget


def W(widget_type: str, **kwargs) -> Widget:
    return Widget(type=widget_type, **kwargs)


class TestWidgetGeneratorPyQt6:
    # ---------- Label ----------
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE_ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='parent_obj')
    def test_label_simple(self, mock_parent, mock_abs, mock_safe):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('Label', label='Hello'))
        assert any("QLabel('Hello', parent_obj)" in ln for ln in lines)
        assert any('#SAFE_ADD' in ln for ln in lines)
        assert not any('setToolTip' in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='p')
    def test_label_bold_and_info_tooltip(self, mock_parent, mock_abs, mock_safe):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('Label', label='ⓘ', style='bold', hint='Help text'))
        assert any("setStyleSheet('font-weight: bold;')" in ln for ln in lines)
        assert any("setToolTip('Help text')" in ln for ln in lines)

    # ---------- Entry ----------
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_entry_basic_with_default_string(self, mock_parent, mock_abs, mock_safe):
        w = W('Entry', label='Input', widgetvariable='varname', defaultvalue='default_text')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("QLabel('Input', P)" in ln for ln in lines)
        assert any("QLineEdit(P)" in ln for ln in lines)
        assert any("self.vars['varname']" in ln for ln in lines)
        assert any("setPlaceholderText('Input')" in ln for ln in lines)
        assert any("setText('default_text')" in ln for ln in lines)
        assert any('#ADD' in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_entry_default_fstring(self, mock_parent, mock_abs, mock_safe):
        w = W('Entry', label='Path', widgetvariable='out', defaultvalue="f'/tmp/test'")
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("setText(f'/tmp/test')" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_entry_default_numeric(self, mock_parent, mock_abs, mock_safe):
        # Exercise non-string default -> setText(str(default)) path
        w = W('Entry', label='Number', widgetvariable='n', defaultvalue=42)  # type: ignore[arg-type]
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("setText(str(42))" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_entry_directory_special_cases(self, mock_parent, mock_abs, mock_safe):
        labels = ["--directory-output", "--output-dir", "z --odir w"]
        for lbl in labels:
            w = W('Entry', label=lbl, widgetvariable='v')
            lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
            assert any("setText(f'/tmp/run_{uuid.uuid4()}')" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_entry_prefix_dir_has_no_generated_tmp_default(self, mock_parent, mock_abs, mock_safe):
        w = W('Entry', label='--prefix-dir', widgetvariable='prefix_dir')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert not any("run_{uuid.uuid4()}" in ln for ln in lines)

    # ---------- Checkbox ----------
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#ADD')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_checkbox_basic(self, mock_parent, mock_abs, mock_safe):
        w = W('Checkbox', label='Verbose', flag='--verbose')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("QCheckBox('Verbose', P)" in ln for ln in lines)
        assert any("self.vars['verbose']" in ln for ln in lines)
        # Has stylesheet block
        assert any('QCheckBox {' in ln for ln in lines)
        assert any('#ADD' in ln for ln in lines)

    # ---------- Buttons ----------
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_button_file_dialog(self, mock_parent, mock_abs, mock_safe):
        w = W('Button', label='Select File', action='file_dialog', widgetvariable='file_var')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("QPushButton('Select File', P)" in ln for ln in lines)
        assert any("clicked.connect(lambda: on_select_file('file_var'))" in ln for ln in lines)
        assert any('#SAFE' in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_button_dir_dialog(self, mock_parent, mock_abs, mock_safe):
        w = W('Button', label='Select Dir', action='dir_dialog', widgetvariable='dir_var')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("clicked.connect(lambda: on_select_dir('dir_var'))" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_button_load_file(self, mock_parent, mock_abs, mock_safe):
        w = W('Button', label='Load', action='load_file_to_viewer', widgetvariable='v')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("clicked.connect(lambda: on_load_file('v'))" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    def test_button_run_command(self, mock_abs, mock_safe):
        # parent resolved only used for non-run/update; for run, QPushButton created without parent in code
        w = W('Button', label='Run Analysis', action='run_command', hint='Execute')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("QPushButton('▶ Run Analysis')" in ln for ln in lines)
        assert any("setFont(QFont('Helvetica', 12, QFont.Weight.Bold))" in ln for ln in lines)
        assert any("clicked.connect(on_run)" in ln for ln in lines)
        assert any("setToolTip('Execute')" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    def test_button_update_analysis(self, mock_abs, mock_safe):
        w = W('Button', label='Update Results', action='update_analysis')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("QPushButton('⟳ Update Results')" in ln for ln in lines)
        assert any("clicked.connect(on_update)" in ln for ln in lines)

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_button_unknown_action(self, mock_parent, mock_abs, mock_safe):
        w = W('Button', label='Unknown', action='mystery')
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(w)
        assert any("clicked.connect(self.dummy_action)" in ln for ln in lines)

    # ---------- Frame ----------
    @patch('SBL.gui_widgets_generator_pyqt6._WidgetGeneratorPyQt6.generate_pyqt_widget')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add', return_value='#SAFE')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=False)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_frame_flow_layout(self, mock_parent, mock_abs, mock_safe, mock_child_gen):
        mock_child_gen.side_effect = [["# child1"], ["# child2"]]
        frame = W('Frame', layout='horizontal', children=[W('Label', label='A'), W('Entry', label='B')])
        lines = _WidgetGeneratorPyQt6._pyqt_frame(frame, 'main_layout', '    ', set())
        assert any("QHBoxLayout()" in ln for ln in lines)
        assert any(".setLayout(" in ln for ln in lines)
        # child code included
        assert any('# child1' in ln for ln in lines)
        assert any('# child2' in ln for ln in lines)
        # safe add called with frame var name
        calls = mock_safe.call_args_list
        assert any(c.args[0] == 'main_layout' and str(c.args[1]).startswith('frame_') for c in calls)

    @patch('SBL.gui_widgets_generator_pyqt6._WidgetGeneratorPyQt6.generate_pyqt_widget')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_safe_add')
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._has_absolute_positioning', return_value=True)
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_resolve_parent', return_value='P')
    def test_frame_absolute_scroll_area(self, mock_parent, mock_abs, mock_safe, mock_child_gen):
        mock_child_gen.return_value = ["# child"]
        frame = W('Frame', x=10, y=20, width=300, height=200, children=[W('Label', label='X')])
        lines = _WidgetGeneratorPyQt6._pyqt_frame(frame, 'main_layout', '    ', set())
        # QScrollArea created and geometry set
        assert any('QScrollArea' in ln for ln in lines)
        assert any('.setGeometry(10, 20, 300, 200)' in ln for ln in lines)
        # layout created and _compact used
        assert any('QVBoxLayout()' in ln for ln in lines)
        assert any('self._compact(' in ln for ln in lines)
        # child emitted
        assert any('# child' in ln for ln in lines)

    # ---------- Output widgets dispatch ----------
    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_text_area', return_value=['#TA'])
    def test_dispatch_text_area(self, mock_ta):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('TextArea'))
        assert lines == ['#TA']
        mock_ta.assert_called()

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_image_view', return_value=['#IV'])
    def test_dispatch_image_view(self, mock_iv):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('ImageView'))
        assert lines == ['#IV']

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_table_view', return_value=['#TV'])
    def test_dispatch_table_view(self, mock_tv):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('TableView'))
        assert lines == ['#TV']

    @patch('SBL.gui_widgets_generator_pyqt6._PanelsGeneratorPyQt6._pyqt_html_view', return_value=['#HV'])
    def test_dispatch_html_view(self, mock_hv):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('HtmlView'))
        assert lines == ['#HV']

    def test_dispatch_unknown(self):
        lines = _WidgetGeneratorPyQt6.generate_pyqt_widget(W('Unknown'))
        assert lines == []

    def test_frame_emits_viewer_model_button_only_for_input_structure(self):
        struct_row = W(
            'Frame',
            layout='horizontal',
            children=[
                W('Entry', label='--filename', widgetvariable='filename_0', entry_type='isInputStructure'),
                W('Button', label='Select file', action='file_dialog', widgetvariable='filename_0'),
                W('Button', label='Load', action='load_file_to_viewer', widgetvariable='filename_0'),
            ],
        )
        plain_row = W(
            'Frame',
            layout='horizontal',
            children=[
                W('Entry', label='--msa-fpath', widgetvariable='msa_fpath_0'),
                W('Button', label='Select file', action='file_dialog', widgetvariable='msa_fpath_0'),
            ],
        )
        struct_code = "\n".join(_WidgetGeneratorPyQt6.generate_pyqt_widget(struct_row, 'parent_layout'))
        plain_code = "\n".join(_WidgetGeneratorPyQt6.generate_pyqt_widget(plain_row, 'parent_layout'))
        assert "self.entry_types['filename_0'] = 'isInputStructure'" in struct_code
        assert "v='filename_0': on_select_viewer_model(v)" in struct_code
        assert "self.viewer_button_label" in struct_code
        assert "on_select_viewer_model" not in plain_code


@pytest.mark.parametrize("template", ["pyqt6", "pymol", os.path.join("chimerax", "src")])
def test_qt_templates_accept_the_viewer_model_wiring(template):
    """The generated input panel uses entry_types, viewer_button_label and on_select_viewer_model."""
    import ast

    path = os.path.join(PKG_ROOT, os.pardir, "template_files", template, "mvp", "ui", "widget_builders.py")
    with open(path, encoding="utf-8") as f:
        tree = ast.parse(f.read())
    builder = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "WidgetBuilder")
    class_attrs = {t.id for n in builder.body if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name)}
    methods = {n.name: n for n in builder.body if isinstance(n, ast.FunctionDef)}
    init_attrs = {
        t.attr for n in ast.walk(methods["__init__"]) if isinstance(n, (ast.Assign, ast.AnnAssign))
        for t in (n.targets if isinstance(n, ast.Assign) else [n.target]) if isinstance(t, ast.Attribute)
    }
    build_args = {a.arg for a in methods["build_input_widgets"].args.args}
    assert "viewer_button_label" in class_attrs
    assert "entry_types" in init_attrs
    assert "on_select_viewer_model" in build_args
