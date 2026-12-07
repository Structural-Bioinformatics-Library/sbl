import os
import sys
import pytest
from unittest.mock import patch, MagicMock

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_widgets_generator_tkinter import _WidgetGeneratorTkinter
from SBL.gui_json_schema import Widget


def create_widget(widget_type: str, **kwargs) -> Widget:
    """Helper to create Widget instances for testing."""
    return Widget(type=widget_type, **kwargs)


class TestWidgetGeneratorTkinter:
    """Test suite for _WidgetGeneratorTkinter class."""

    def test_generate_tkinter_widget_label_simple(self):
        """Test generation of simple label widget."""
        widget = create_widget("Label", label="Test Label")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert len(lines) == 1
        assert "ttk.Label(test_parent, text='Test Label'" in lines[0]
        assert "font=('Helvetica', 12, 'bold')" in lines[0]
        assert "grid(row=row, column=0, sticky='w')" in lines[0]

    def test_generate_tkinter_widget_label_info_with_hint(self):
        """Test generation of info label with hint tooltip."""
        widget = create_widget("Label", label="ⓘ", hint="This is helpful information")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=1
        )
        
        assert len(lines) == 3
        assert "info_lbl = ttk.Label(test_parent, text='ⓘ')" in lines[0]
        assert "info_lbl.grid(row=row, column=1, sticky='w', padx=2)" in lines[1]
        assert "Hovertip(info_lbl, 'This is helpful information', hover_delay=500)" in lines[2]

    def test_generate_tkinter_widget_label_info_with_question_mark(self):
        """Test generation of info label with question mark."""
        widget = create_widget("Label", label="?", hint="Help text")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="", row_var="row", col=0
        )
        
        assert len(lines) == 3
        assert "text='?'" in lines[0]
        assert "Hovertip" in lines[2]

    def test_generate_tkinter_widget_entry_basic(self):
        """Test generation of basic entry widget."""
        widget = create_widget("Entry", label="Input Field", widgetvariable="test_var")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert len(lines) == 4
        assert "self.vars['test_var'] = tk.StringVar()" in lines[0]
        assert "ttk.Label(test_parent, text='Input Field'" in lines[1]
        assert "entry = ttk.Entry(test_parent, textvariable=self.vars['test_var'])" in lines[2]
        assert "entry.grid(row=row, column=1, sticky='ew', pady=2)" in lines[3]

    def test_generate_tkinter_widget_entry_with_default_string(self):
        """Test generation of entry widget with string default value."""
        widget = create_widget("Entry", label="Input", widgetvariable="test_var", defaultvalue="default_text")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert len(lines) == 5
        assert "self.vars['test_var'] = tk.StringVar()" in lines[0]
        assert "self.vars['test_var'].set('default_text')" in lines[3]

    def test_generate_tkinter_widget_entry_with_f_string_default(self):
        """Test generation of entry widget with f-string default value."""
        widget = create_widget("Entry", label="Output Dir", widgetvariable="output_dir", defaultvalue="f'/tmp/test'")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert any("self.vars['output_dir'].set(f'/tmp/test')" in line for line in lines)

    def test_generate_tkinter_widget_entry_directory_output_special_case(self):
        """Test special handling for directory output entries."""
        widget = create_widget("Entry", label="--directory-output", widgetvariable="dir_out")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should have special default value for directory output
        assert any("f'/tmp/run_{uuid.uuid4()}'" in line for line in lines)

    def test_generate_tkinter_widget_entry_output_dir_special_case(self):
        """Test special handling for --output-dir entries."""
        widget = create_widget("Entry", label="--output-dir", widgetvariable="output_dir")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert any("f'/tmp/run_{uuid.uuid4()}'" in line for line in lines)

    def test_generate_tkinter_widget_entry_no_default_or_empty_list(self):
        """Test entry widget with no default or empty list default."""
        widget1 = create_widget("Entry", label="No Default", widgetvariable="var1")
        widget2 = create_widget("Entry", label="Empty List", widgetvariable="var2", defaultvalue="[]")
        
        created_vars = set()
        lines1 = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget1, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        lines2 = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget2, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should not have .set() calls for no default or empty list
        assert not any(".set(" in line for line in lines1)
        assert not any(".set(" in line for line in lines2)

    def test_generate_tkinter_widget_entry_reuse_existing_var(self):
        """Test that existing variables are not recreated."""
        widget = create_widget("Entry", label="Input", widgetvariable="existing_var")
        
        created_vars = {"existing_var"}  # Variable already exists
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should not recreate the variable
        assert not any("self.vars['existing_var'] = tk.StringVar()" in line for line in lines)

    def test_generate_tkinter_widget_checkbox(self):
        """Test generation of checkbox widget."""
        widget = create_widget("Checkbox", label="Enable feature", flag="--enable-feature")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert len(lines) == 3
        assert "self.vars['enable_feature'] = tk.BooleanVar()" in lines[0]
        assert "cb = ttk.Checkbutton(test_parent, text='Enable feature', variable=self.vars['enable_feature'])" in lines[1]
        assert "cb.grid(row=row, column=0, sticky='w', pady=2)" in lines[2]

    def test_generate_tkinter_widget_checkbox_flag_sanitization(self):
        """Test checkbox flag name sanitization."""
        widget = create_widget("Checkbox", label="Verbose", flag="--verbose-mode")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        assert "self.vars['verbose_mode'] = tk.BooleanVar()" in lines[0]

    def test_generate_tkinter_widget_button_file_dialog(self):
        """Test generation of file dialog button."""
        widget = create_widget("Button", label="Select File", action="file_dialog", widgetvariable="file_var")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert len(lines) == 2
        assert "btn = ttk.Button(test_parent, text='Select File', command=(lambda v='file_var': on_select_file(v)))" in lines[0]
        assert "btn.grid(row=row, column=0, sticky='w', pady=2)" in lines[1]

    def test_generate_tkinter_widget_button_dir_dialog(self):
        """Test generation of directory dialog button."""
        widget = create_widget("Button", label="Select Dir", action="dir_dialog", widgetvariable="dir_var")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert "command=(lambda v='dir_var': on_select_dir(v))" in lines[0]

    def test_generate_tkinter_widget_button_run_command(self):
        """Test generation of run command button."""
        widget = create_widget("Button", label="Run Analysis", action="run_command", hint="Execute the analysis")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert len(lines) == 3
        assert "btn = tk.Button(test_parent, text='▶ Run Analysis'" in lines[0]
        assert 'font=("Helvetica", 12, "bold")' in lines[0]
        assert "command=on_run" in lines[0]
        assert "btn.grid(row=row, column=1, sticky='w', pady=2)" in lines[1]
        assert "Hovertip(btn, 'Execute the analysis', hover_delay=500)" in lines[2]

    def test_generate_tkinter_widget_button_update_analysis(self):
        """Test generation of update analysis button."""
        widget = create_widget("Button", label="Update Results", action="update_analysis")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert "text='⟳ Update Results'" in lines[0]
        assert "command=on_update" in lines[0]

    def test_generate_tkinter_widget_button_load_file_to_viewer(self):
        """Test generation of load file button."""
        widget = create_widget("Button", label="Load", action="load_file_to_viewer", widgetvariable="file_var")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert "command=(lambda v='file_var': on_load_file(v))" in lines[0]

    def test_generate_tkinter_widget_button_unknown_action(self):
        """Test generation of button with unknown action."""
        widget = create_widget("Button", label="Unknown", action="unknown_action")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert "command=self.dummy_action" in lines[0]

    def test_generate_tkinter_widget_button_no_action(self):
        """Test generation of button with no action."""
        widget = create_widget("Button", label="No Action")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert "command=self.dummy_action" in lines[0]

    def test_generate_tkinter_widget_frame_with_children(self):
        """Test generation of frame with child widgets."""
        child1 = create_widget("Label", label="Child 1")
        child2 = create_widget("Entry", label="Child 2", widgetvariable="child2_var")
        child3 = create_widget("Button", label="Child 3", action="file_dialog", widgetvariable="child3_var")
        
        widget = create_widget("Frame", children=[child1, child2, child3])
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should contain widgets for all children plus row increment
        assert any("Child 1" in line for line in lines)
        assert any("Child 2" in line for line in lines)
        assert any("Child 3" in line for line in lines)
        assert "row += 1" in lines[-1]

    def test_generate_tkinter_widget_frame_empty(self):
        """Test generation of frame with no children."""
        widget = create_widget("Frame", children=[])
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert len(lines) == 0

    def test_generate_tkinter_widget_frame_column_counting(self):
        """Test that frame correctly counts columns for entry widgets."""
        # Entry widgets should take 2 columns (label + entry)
        child1 = create_widget("Label", label="Label")  # 1 column
        child2 = create_widget("Entry", label="Entry", widgetvariable="entry_var")  # 2 columns
        child3 = create_widget("Button", label="Button", action="file_dialog", widgetvariable="btn_var")  # 1 column
        
        widget = create_widget("Frame", children=[child1, child2, child3])
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Check that column assignments are correct
        label_line = next(line for line in lines if "Label" in line and "grid" in line)
        entry_label_line = next(line for line in lines if "text='Entry'" in line and "grid" in line)
        entry_line = next(line for line in lines if "entry.grid" in line)
        button_line = next(line for line in lines if "btn.grid" in line)
        
        assert "column=0" in label_line
        assert "column=1" in entry_label_line  # Entry label should be in column 1
        assert "column=2" in entry_line  # Entry should be in column 2
        assert "column=3" in button_line  # Button should be in column 3 (after entry's 2 columns)

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_abs_text_area')
    def test_generate_tkinter_widget_absolute_text_area(self, mock_abs_text_area, mock_has_absolute):
        """Test delegation to absolute positioning for TextArea."""
        mock_has_absolute.return_value = True
        mock_abs_text_area.return_value = ["# TextArea code"]
        
        widget = create_widget("TextArea", x=10, y=20, width=300, height=200)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        mock_has_absolute.assert_called_once_with(widget)
        mock_abs_text_area.assert_called_once_with(widget, "test_parent", "    ")
        assert lines == ["# TextArea code"]

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_abs_image_view')
    def test_generate_tkinter_widget_absolute_image_view(self, mock_abs_image_view, mock_has_absolute):
        """Test delegation to absolute positioning for ImageView."""
        mock_has_absolute.return_value = True
        mock_abs_image_view.return_value = ["# ImageView code"]
        
        widget = create_widget("ImageView", x=50, y=60, width=400, height=300)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        mock_has_absolute.assert_called_once_with(widget)
        mock_abs_image_view.assert_called_once_with(widget, "test_parent", "    ")
        assert lines == ["# ImageView code"]

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_abs_table_view')
    def test_generate_tkinter_widget_absolute_table_view(self, mock_abs_table_view, mock_has_absolute):
        """Test delegation to absolute positioning for TableView."""
        mock_has_absolute.return_value = True
        mock_abs_table_view.return_value = ["# TableView code"]
        
        widget = create_widget("TableView", x=0, y=0, width=500, height=400)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        mock_abs_table_view.assert_called_once_with(widget, "test_parent", "    ")

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_abs_html_view')
    def test_generate_tkinter_widget_absolute_html_view(self, mock_abs_html_view, mock_has_absolute):
        """Test delegation to absolute positioning for HtmlView."""
        mock_has_absolute.return_value = True
        mock_abs_html_view.return_value = ["# HtmlView code"]
        
        widget = create_widget("HtmlView", x=100, y=100, width=600, height=500)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        mock_abs_html_view.assert_called_once_with(widget, "test_parent", "    ")

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_abs_frame')
    def test_generate_tkinter_widget_absolute_frame(self, mock_abs_frame, mock_has_absolute):
        """Test delegation to absolute positioning for Frame."""
        mock_has_absolute.return_value = True
        mock_abs_frame.return_value = ["# Frame code"]
        
        widget = create_widget("Frame", x=25, y=25, width=200, height=150)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        mock_abs_frame.assert_called_once_with(widget, "test_parent", "    ")

    @patch('SBL.gui_widgets_generator_tkinter._PanelsGeneratorTkinter._tk_has_absolute_positioning')
    def test_generate_tkinter_widget_absolute_unknown_type(self, mock_has_absolute):
        """Test handling of unknown absolute widget type."""
        mock_has_absolute.return_value = True
        
        widget = create_widget("UnknownType", x=10, y=10, width=100, height=100)
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    "
        )
        
        assert lines == []

    def test_generate_tkinter_widget_unknown_type_no_absolute(self):
        """Test handling of unknown widget type without absolute positioning."""
        widget = create_widget("UnknownWidget")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0
        )
        
        assert lines == []

    def test_generate_tkinter_widget_default_parameters(self):
        """Test generation with default parameters."""
        widget = create_widget("Label", label="Default Test")
        
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(widget)
        
        # Should use default parameters
        assert len(lines) == 1
        assert "main_frame" in lines[0]  # default parent
        assert "row" in lines[0]  # default row_var
        assert "column=0" in lines[0]  # default col

    def test_generate_tkinter_widget_complex_frame_structure(self):
        """Test complex nested frame structure."""
        inner_child1 = create_widget("Label", label="Inner Label")
        inner_child2 = create_widget("Checkbox", label="Inner Check", flag="--inner")
        inner_frame = create_widget("Frame", children=[inner_child1, inner_child2])
        
        outer_child1 = create_widget("Entry", label="Outer Entry", widgetvariable="outer_var")
        outer_child2 = inner_frame
        outer_child3 = create_widget("Button", label="Outer Button", action="run_command")
        
        outer_frame = create_widget("Frame", children=[outer_child1, outer_child2, outer_child3])
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            outer_frame, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should contain elements from all nested widgets
        assert any("Outer Entry" in line for line in lines)
        assert any("Inner Label" in line for line in lines)
        assert any("Inner Check" in line for line in lines)
        assert any("Outer Button" in line for line in lines)
        
        # Should have multiple row increments for nested frames
        row_increments = [line for line in lines if "row += 1" in line]
        assert len(row_increments) >= 2  # At least one for each frame level

    def test_generate_tkinter_widget_checkbox_flag_fallback(self):
        """Test checkbox with empty flag falls back to default name."""
        widget = create_widget("Checkbox", label="Test Checkbox", flag="")
        
        created_vars = set()
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
        )
        
        # Should use 'flag' as default variable name
        assert any("self.vars['flag']" in line for line in lines)

    def test_generate_tkinter_widget_special_directory_flags(self):
        """Test special handling of various directory-related flags."""
        test_cases = [
            ("--odir", "odir"),
            ("contains --odir somewhere", "contains___odir_somewhere"),
        ]
        
        for label, expected_var in test_cases:
            widget = create_widget("Entry", label=label, widgetvariable=expected_var)
            
            created_vars = set()
            lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
                widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=created_vars
            )
            
            # Should have the UUID-based default value
            assert any("f'/tmp/run_{uuid.uuid4()}'" in line for line in lines), f"Failed for label: {label}"

    def test_generate_tkinter_widget_prefix_dir_has_no_generated_tmp_default(self):
        widget = create_widget("Entry", label="--prefix-dir", widgetvariable="prefix_dir")

        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=set()
        )

        assert not any("run_{uuid.uuid4()}" in line for line in lines)

    def test_generate_tkinter_widget_spinbox_has_numeric_validation(self):
        widget = create_widget("Spinbox", label="--rounds", widgetvariable="rounds_0", step=1.0, defaultvalue="3")
        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            widget, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=set()
        )
        code = "\n".join(lines)
        assert "ttk.Spinbox" in code
        assert "validate='key'" in code
        assert "as_int=True" in code

        # Verify the template validator rejects non-numeric strings
        import importlib.util
        wb_path = os.path.join(PKG_ROOT, os.pardir, "template_files", "vmd", "mvp", "ui", "widget_builders.py")
        spec = importlib.util.spec_from_file_location("vmd_wb_test", wb_path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        v = mod.WidgetBuilder._validate_numeric
        assert v("42", as_int=True) and v("-3", as_int=True) and v("", as_int=True)
        assert not v("abc", as_int=True) and not v("1.5", as_int=True)
        assert v("1.5", as_int=False) and v("-0.25", as_int=False) and v("1e-3", as_int=False)
        assert not v("abc", as_int=False)

    def test_generate_tkinter_widget_input_structure_row_adds_viewer_button_and_advances_col(self):
        entry = create_widget("Entry", label="--filename", widgetvariable="filename_0", entry_type="isInputStructure")
        select_btn = create_widget("Button", label="Select file", action="file_dialog", widgetvariable="filename_0")
        load_btn = create_widget("Button", label="Load", action="load_file_to_viewer", widgetvariable="filename_0")
        frame = create_widget("Frame", children=[entry, select_btn, load_btn])

        lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
            frame, parent="test_parent", indent="    ", row_var="row", col=0, created_vars=set()
        )
        code = "\n".join(lines)
        assert "self.entry_types['filename_0'] = 'isInputStructure'" in code
        assert "v='filename_0': on_select_viewer_model(v)" in code
        assert "text=self.viewer_button_label" in code
        # Columns: 0 label, 1 entry, 2 Select file, 3 From VMD, 4 Load
        select_idx = next(i for i, ln in enumerate(lines) if "text='Select file'" in ln)
        viewer_idx = next(i for i, ln in enumerate(lines) if "self.viewer_button_label" in ln)
        load_idx = next(i for i, ln in enumerate(lines) if "text='Load'" in ln)
        assert "column=2" in lines[select_idx + 1]
        assert "column=3" in lines[viewer_idx + 1]
        assert "column=4" in lines[load_idx + 1]

        # Plain file row without isInputStructure must NOT emit on_select_viewer_model
        plain = create_widget("Frame", children=[
            create_widget("Entry", label="--ifile", widgetvariable="ifile_0"),
            create_widget("Button", label="Select file", action="file_dialog", widgetvariable="ifile_0"),
        ])
        plain_code = "\n".join(
            _WidgetGeneratorTkinter.generate_tkinter_widget(plain, parent="test_parent", created_vars=set())
        )
        assert "on_select_viewer_model" not in plain_code
