import os
import sys
import pytest
from unittest.mock import patch

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_widgets_generator_panel import _WidgetGeneratorPanel
from SBL.gui_json_schema import Widget


def W(widget_type: str, **kwargs) -> Widget:
	return Widget(type=widget_type, **kwargs)


class TestWidgetGeneratorPanel:
	# -------- Label --------
	def test_label_plain_markdown(self):
		lines = _WidgetGeneratorPanel._panel_block_label(W('Label', label='Title'), pad='    ')
		assert any("pn.pane.Markdown('Title')" in ln for ln in lines)
		assert any("input_panel[input_row_index, 3]" in ln for ln in lines)

	def test_label_bold_markdown(self):
		lines = _WidgetGeneratorPanel._panel_block_label(W('Label', label='Section', style='bold'), pad='')
		assert any("pn.pane.Markdown('## Section')" in ln for ln in lines)

	def test_label_info_tooltip(self):
		lines = _WidgetGeneratorPanel._panel_block_label(W('Label', label='ⓘ', hint='Help here'), pad='')
		assert any('pn.widgets.TooltipIcon' in ln for ln in lines)
		assert any("value='Help here'" in ln for ln in lines)

	# -------- Entry --------
	def test_entry_textinput_with_default_string(self):
		w = W('Entry', label='Input Path', widgetvariable='V-ar 1', defaultvalue='abc')
		lines = _WidgetGeneratorPanel._panel_block_entry(w, pad='  ')
		# variable name sanitized and created
		assert any("created_widgets['V_ar_1']" in ln for ln in lines)
		# TextInput created with quoted default
		assert any("pn.widgets.TextInput(value='abc')" in ln for ln in lines)
		# label placed in StaticText and input placed in columns 1:3
		assert any("StaticText(name='Input Path')" in ln for ln in lines)
		assert any("input_panel[input_row_index, 1:3]" in ln for ln in lines)

	def test_entry_textinput_with_numeric_default(self):
		w = W('Entry', label='Number', widgetvariable='n', defaultvalue=42)  # type: ignore[arg-type]
		lines = _WidgetGeneratorPanel._panel_block_entry(w, pad='')
		assert any("TextInput(value=str(42))" in ln for ln in lines)

	def test_entry_fileinput_detection(self):
		w = W('Entry', label='input_file', widgetvariable='f')
		lines = _WidgetGeneratorPanel._panel_block_entry(w, pad='')
		assert any("pn.widgets.FileInput(name='input_file')" in ln for ln in lines)
		assert any("created_widgets['f']" in ln for ln in lines)

	def test_entry_directory_defaults(self):
		labels = ["--directory-output", "--output-dir", "z --odir w"]
		for lbl in labels:
			w = W('Entry', label=lbl, widgetvariable='out')
			lines = _WidgetGeneratorPanel._panel_block_entry(w, pad='')
			assert any("TextInput(value=f'/tmp/run_{uuid.uuid4()}')" in ln for ln in lines)

	def test_entry_prefix_dir_has_no_generated_tmp_default(self):
		w = W('Entry', label='--prefix-dir', widgetvariable='prefix_dir')
		lines = _WidgetGeneratorPanel._panel_block_entry(w, pad='')
		assert not any("run_{uuid.uuid4()}" in ln for ln in lines)

	# -------- Checkbox --------
	def test_checkbox_basic(self):
		w = W('Checkbox', label='Verbose', widgetvariable='verbose')
		lines = _WidgetGeneratorPanel._panel_block_checkbox(w, pad='\t')
		assert any("Checkbox(name='Verbose')" in ln for ln in lines)
		# created_widgets entry with sanitized key
		assert any("created_widgets['verbose']" in ln for ln in lines)
		assert any("input_panel[input_row_index, 0:3]" in ln for ln in lines)

	# -------- Buttons --------
	def test_button_run_command_with_hint(self):
		w = W('Button', label='Run Analysis', action='run_command', hint='Executes the CLI')
		lines = _WidgetGeneratorPanel._panel_block_button_run(w, pad='')
		assert any("pn.widgets.Button(name='Run Analysis', button_type='primary')" in ln for ln in lines)
		assert any("created_widgets['run_btn'] = run_btn" in ln for ln in lines)
		assert any("input_panel[input_row_index, :3] = run_btn" in ln for ln in lines)
		assert any("pn.widgets.TooltipIcon(value='Executes the CLI')" in ln for ln in lines)

	def test_button_update_analysis(self):
		w = W('Button', label='Update Results', action='update_analysis')
		lines = _WidgetGeneratorPanel._panel_block_button_update(w, pad='  ')
		assert any("Button(name='Update Results', button_type='default')" in ln for ln in lines)
		assert any("created_widgets['update_btn'] = update_btn" in ln for ln in lines)
		assert any("input_panel[input_row_index, :3] = update_btn" in ln for ln in lines)

	def test_button_load_file_strip_info_and_key(self):
		w = W('Button', label='Loadⓘ', action='load_file_to_viewer', widgetvariable='some var')
		lines = _WidgetGeneratorPanel._panel_block_button_load(w, pad='')
		# label should have trailing info glyph stripped
		assert any("Button(name='Load', button_type='default')" in ln for ln in lines)
		# key includes sanitized widgetvariable
		assert any("created_widgets['load_btn_some_var']" in ln for ln in lines)
		# placed at column 4
		assert any("input_panel[input_row_index, 4]" in ln for ln in lines)

	# -------- Frame behavior --------
	def test_frame_input_panel_scaffold_and_slice(self):
		# 1-based coords in schema; expect 0-based in slice
		frame = W(
			'Frame',
			row_start=1, row_end=3,
			col_start=2, col_end=4,
			children=[W('Label', label='A'), W('Entry', label='B')]
		)
		lines = _WidgetGeneratorPanel.generate_panel_widget(frame, pad='')
		# Input panel scaffold
		assert any('input_row_index = 0' in ln for ln in lines)
		assert any('input_panel = pn.GridSpec' in ln for ln in lines)
		# Per-child increments
		assert sum(1 for ln in lines if 'input_row_index += 1' in ln) == 2
		# Slice indices decremented: rows 0:3, cols 1:4
		assert any("self.gspec[0:3, 1:4] = input_panel" in ln for ln in lines)

	def test_frame_output_panel_no_scaffold(self):
		# row_start omitted -> internal becomes -2 and takes else branch
		frame = W('Frame', children=[W('Label', label='Only')])
		lines = _WidgetGeneratorPanel.generate_panel_widget(frame, pad='')
		assert not any('pn.GridSpec' in ln for ln in lines)
		assert not any('self.gspec[' in ln for ln in lines)
		# Child emitted nonetheless (Markdown line)
		assert any('pn.pane.Markdown' in ln for ln in lines)

	# -------- Dispatch to PanelsGenerator (output widgets) --------
	@patch('SBL.gui_widgets_generator_panel._PanelsGeneratorPanel._panel_block_textarea', return_value=['#TA'])
	def test_dispatch_text_area_indices(self, mock_ta):
		lines = _WidgetGeneratorPanel.generate_panel_widget(
			W('TextArea', row_start=2, row_end=4, col_start=3, col_end=5), pad=' '
		)
		assert lines == ['#TA']
		mock_ta.assert_called_once()
		args = mock_ta.call_args[0]
		# args: (widget, pad, row_start-1, row_end-1, col_start-1, col_end-1)
		assert args[2:] == (1, 3, 2, 4)

	@patch('SBL.gui_widgets_generator_panel._PanelsGeneratorPanel._panel_block_image', return_value=['#IV'])
	def test_dispatch_image_view_indices(self, mock_iv):
		lines = _WidgetGeneratorPanel.generate_panel_widget(
			W('ImageView', row_start=2, row_end=3, col_start=2, col_end=2), pad=''
		)
		assert lines == ['#IV']
		args = mock_iv.call_args[0]
		assert args[2:] == (1, 2, 1, 1)

	@patch('SBL.gui_widgets_generator_panel._PanelsGeneratorPanel._panel_block_table', return_value=['#TV'])
	def test_dispatch_table_view_indices(self, mock_tv):
		lines = _WidgetGeneratorPanel.generate_panel_widget(
			W('TableView', row_start=5, row_end=6, col_start=7, col_end=8), pad=''
		)
		assert lines == ['#TV']
		args = mock_tv.call_args[0]
		assert args[2:] == (4, 5, 6, 7)

	@patch('SBL.gui_widgets_generator_panel._PanelsGeneratorPanel._panel_block_html', return_value=['#HV'])
	def test_dispatch_html_view_indices(self, mock_hv):
		lines = _WidgetGeneratorPanel.generate_panel_widget(
			W('HtmlView', row_start=10, row_end=12, col_start=1, col_end=2), pad=''
		)
		assert lines == ['#HV']
		args = mock_hv.call_args[0]
		assert args[2:] == (9, 11, 0, 1)
