import os
import sys

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_panels_generator_panel import _PanelsGeneratorPanel
from SBL.gui_json_schema import Widget


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


class TestPanelsGeneratorPanel:
	# ---- helper predicate ----
	def test_is_output_widget(self):
		assert _PanelsGeneratorPanel._panel_is_output_widget(W('TextArea'))
		assert _PanelsGeneratorPanel._panel_is_output_widget(W('ImageView'))
		assert _PanelsGeneratorPanel._panel_is_output_widget(W('TableView'))
		assert _PanelsGeneratorPanel._panel_is_output_widget(W('HtmlView'))
		assert not _PanelsGeneratorPanel._panel_is_output_widget(W('Label'))

	# ---- TextArea block ----
	def test_panel_block_textarea_no_file(self):
		rs, re, cs, ce = 1, 3, 2, 4
		w = W('TextArea')
		lines = _PanelsGeneratorPanel._panel_block_textarea(w, pad='  ', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"text_output_{rs}_{re}_{cs}_{ce}"
		# construction with monospace
		assert any("pn.widgets.TextAreaInput(value='Results will appear here'" in ln for ln in lines)
		assert any('Consolas, "Courier New", monospace' in ln for ln in lines)
		# no file registration when file_path missing
		assert not any('output_widgets.append' in ln for ln in lines)
		# gspec slice uses end+1
		assert any(f"self.gspec[{rs}:{re+1}, {cs}:{ce+1}] = {var}" in ln for ln in lines)

	def test_panel_block_textarea_with_file(self):
		rs, re, cs, ce = 0, 0, 0, 1
		w = W('TextArea', file_path='/tmp/out.txt')
		lines = _PanelsGeneratorPanel._panel_block_textarea(w, pad='', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"text_output_{rs}_{re}_{cs}_{ce}"
		assert any(f"{var}.file_path = '/tmp/out.txt'" in ln for ln in lines)
		assert any(f"output_widgets.append({var})" in ln for ln in lines)

	# ---- Image block ----
	def test_panel_block_image_defaults_and_slice(self):
		rs, re, cs, ce = 5, 6, 1, 1
		w = W('ImageView')
		lines = _PanelsGeneratorPanel._panel_block_image(w, pad='', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"img_{rs}_{re}_{cs}_{ce}"
		inner = f"{var}_pane"
		# inner pane with fixed sizing and default dims
		assert any(f"{inner} = pn.pane.PNG(None, sizing_mode='fixed', width=600, height=400)" in ln for ln in lines)
		# column wrapper and img_width/img_height set
		assert any(f"{var} = pn.Column({inner}, sizing_mode='stretch_both')" in ln for ln in lines)
		assert any(f"{var}.img_width = 600" in ln for ln in lines)
		assert any(f"{var}.img_height = 400" in ln for ln in lines)
		assert any(f"self.gspec[{rs}:{re+1}, {cs}:{ce+1}] = {var}" in ln for ln in lines)

	def test_panel_block_image_with_file_and_dims(self):
		rs, re, cs, ce = 2, 2, 3, 3
		w = W('ImageView', width=512, height=256, file_path='img.png')
		lines = _PanelsGeneratorPanel._panel_block_image(w, pad='  ', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"img_{rs}_{re}_{cs}_{ce}"
		assert any(f"{var}.file_path = 'img.png'" in ln for ln in lines)
		assert any(f"output_widgets.append({var})" in ln for ln in lines)
		assert any("width=512, height=256" in ln for ln in lines)
		assert any(f"{var}.img_width = 512" in ln for ln in lines)
		assert any(f"{var}.img_height = 256" in ln for ln in lines)

	# ---- Table block ----
	def test_panel_block_table_and_file(self):
		rs, re, cs, ce = 0, 1, 0, 2
		w = W('TableView', file_path='table.csv')
		lines = _PanelsGeneratorPanel._panel_block_table(w, pad='', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"table_{rs}_{re}_{cs}_{ce}"
		assert any("pn.widgets.Tabulator(pd.DataFrame([[" in ln for ln in lines)
		assert any(f"{var}.file_path = 'table.csv'" in ln for ln in lines)
		assert any(f"output_widgets.append({var})" in ln for ln in lines)
		assert any(f"self.gspec[{rs}:{re+1}, {cs}:{ce+1}] = {var}" in ln for ln in lines)

	# ---- Html block ----
	def test_panel_block_html_with_glob(self):
		rs, re, cs, ce = 1, 1, 1, 1
		w = W('HtmlView', files_glob='out/*.html', width=800, height=600)
		lines = _PanelsGeneratorPanel._panel_block_html(w, pad='    ', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"html_{rs}_{re}_{cs}_{ce}"
		assert any(f"{var} = pn.Tabs(sizing_mode='fixed', width=800, height=600)" in ln for ln in lines)
		assert any(f"{var}.is_html_view = True" in ln for ln in lines)
		assert any(f"{var}.files_glob = 'out/*.html'" in ln for ln in lines)
		assert any(f"output_widgets.append({var})" in ln for ln in lines)
		assert any(f"self.gspec[{rs}:{re+1}, {cs}:{ce+1}] = {var}" in ln for ln in lines)

	def test_panel_block_html_with_file(self):
		rs, re, cs, ce = 0, 0, 0, 0
		w = W('HtmlView', file_path='/tmp/index.html')
		lines = _PanelsGeneratorPanel._panel_block_html(w, pad='', row_start=rs, row_end=re, col_start=cs, col_end=ce)
		var = f"html_{rs}_{re}_{cs}_{ce}"
		# Tabs created with defaults (900x700), is_html_view set, file_path mapped
		assert any(f"{var} = pn.Tabs(sizing_mode='fixed', width=900, height=700)" in ln for ln in lines)
		assert any(f"{var}.is_html_view = True" in ln for ln in lines)
		assert any(f"{var}.file_path = '/tmp/index.html'" in ln for ln in lines)
		assert any(f"output_widgets.append({var})" in ln for ln in lines)
		assert any(f"self.gspec[{rs}:{re+1}, {cs}:{ce+1}] = {var}" in ln for ln in lines)

