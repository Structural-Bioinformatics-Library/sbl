import os
import sys
from unittest.mock import patch, MagicMock
import importlib

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_panels_generator_tkinter import _PanelsGeneratorTkinter
from SBL.gui_json_schema import Widget
import SBL.gui_widgets_generator_tkinter as _tk_widgets_mod

# Alias top-level import name used inside _tk_abs_frame
sys.modules.setdefault('gui_widgets_generator_tkinter', _tk_widgets_mod)


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


class TestPanelsGeneratorTkinter:
	# ---- helpers ----
	def test_is_output_widget(self):
		assert _PanelsGeneratorTkinter._tk_is_output_widget(W('TextArea'))
		assert _PanelsGeneratorTkinter._tk_is_output_widget(W('ImageView'))
		assert _PanelsGeneratorTkinter._tk_is_output_widget(W('TableView'))
		assert _PanelsGeneratorTkinter._tk_is_output_widget(W('HtmlView'))
		assert not _PanelsGeneratorTkinter._tk_is_output_widget(W('Label'))

	def test_has_absolute_positioning(self):
		w_ok = W('TextArea', x=1, y=2, width=300, height=200)
		assert _PanelsGeneratorTkinter._tk_has_absolute_positioning(w_ok)
		w_missing = W('TextArea', x=1, y=2, width=None, height=200)
		assert not _PanelsGeneratorTkinter._tk_has_absolute_positioning(w_missing)

	def test_place_line(self):
		w = W('ImageView', x=10, y=20, width=400, height=250)
		line = _PanelsGeneratorTkinter._tk_place_line('var1', w, '    ')
		assert line == "    var1.place(x=10, y=20, width=400, height=250)"

	# ---- absolute TextArea ----
	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='ID')
	def test_abs_text_area_basic(self, _):
		w = W('TextArea', x=5, y=6, width=100, height=80)
		lines = _PanelsGeneratorTkinter._tk_abs_text_area(w, parent='parent_frame', indent='')
		assert any("text_area_ID = tk.Text(parent_frame, wrap='word', state='disabled')" in ln for ln in lines)
		assert any("insert('1.0', 'Results will appear here" in ln for ln in lines)
		assert any("configure(state='disabled', font=mono_font)" in ln for ln in lines)
		# No output registration when no file_path
		assert not any('output_widgets' in ln for ln in lines)
		# Placed and resizable registered
		assert any('.place(x=5, y=6, width=100, height=80)' in ln for ln in lines)
		assert any("self.resizable_widgets.append({" in ln for ln in lines)

	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='ID')
	def test_abs_text_area_with_file_path(self, _):
		w = W('TextArea', x=0, y=0, width=10, height=10, file_path='/tmp/out.txt')
		lines = _PanelsGeneratorTkinter._tk_abs_text_area(w, parent='parent_frame', indent='    ')
		assert any("text_area_ID.file_path = r'/tmp/out.txt'" in ln for ln in lines)
		assert any("if not hasattr(self, 'output_widgets')" in ln for ln in lines)
		assert any("self.output_widgets.append(text_area_ID)" in ln for ln in lines)

	# ---- absolute ImageView ----
	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='X')
	def test_abs_image_view_basic(self, _):
		w = W('ImageView', x=1, y=2, width=300, height=150)
		lines = _PanelsGeneratorTkinter._tk_abs_image_view(w, parent='parent_frame', indent='')
		assert any("image_view_X = ttk.Label(parent_frame, text='Interactive image will appear here')" in ln for ln in lines)
		assert any(".configure(relief='solid', borderwidth=1)" in ln for ln in lines)
		assert not any('output_widgets' in ln for ln in lines)
		assert any('.place(x=1, y=2, width=300, height=150)' in ln for ln in lines)

	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='Y')
	def test_abs_image_view_with_file_path_and_max_dims(self, _):
		w = W('ImageView', x=0, y=0, width=500, height=320, file_path='img.png')
		lines = _PanelsGeneratorTkinter._tk_abs_image_view(w, parent='parent_frame', indent='')
		assert any("image_view_Y.file_path = r'img.png'" in ln for ln in lines)
		assert any('image_view_Y.max_width = 500' in ln for ln in lines)
		assert any('image_view_Y.max_height = 320' in ln for ln in lines)
		assert any('self.output_widgets.append(image_view_Y)' in ln for ln in lines)

	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='Z')
	def test_abs_image_view_default_max_dims_when_missing(self, _):
		# width/height missing or falsy -> defaults 600/400
		w = W('ImageView', x=0, y=0, width=None, height=None, file_path='img.png')
		lines = _PanelsGeneratorTkinter._tk_abs_image_view(w, parent='parent_frame', indent='')
		assert any('image_view_Z.max_width = 600' in ln for ln in lines)
		assert any('image_view_Z.max_height = 400' in ln for ln in lines)

	# ---- absolute TableView ----
	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='T')
	def test_abs_table_view_with_file_path(self, _):
		w = W('TableView', x=7, y=8, width=200, height=160, file_path='table.csv')
		lines = _PanelsGeneratorTkinter._tk_abs_table_view(w, parent='parent_frame', indent='  ')
		assert any("table_view_T = ttk.Treeview(parent_frame)" in ln for ln in lines)
		assert any("table_view_T.file_path = r'table.csv'" in ln for ln in lines)
		assert any("self.output_widgets.append(table_view_T)" in ln for ln in lines)
		assert any('.place(x=7, y=8, width=200, height=160)' in ln for ln in lines)

	# ---- absolute HtmlView ----
	@patch('SBL.gui_panels_generator_tkinter.generate_unique_id', return_value='H')
	def test_abs_html_view_with_single_and_glob(self, _):
		w = W('HtmlView', x=2, y=3, width=400, height=300, file_path='/tmp/index.html', files_glob='out/*.html')
		lines = _PanelsGeneratorTkinter._tk_abs_html_view(w, parent='PARENT', indent='')
		assert any('html_view_H = tk.Frame(PARENT)' in ln for ln in lines)
		assert any(".configure(relief='solid', borderwidth=1, bg='white')" in ln for ln in lines)
		assert any('html_view_H.is_html_view = True' in ln for ln in lines)
		assert any("html_view_H.file_path = r'/tmp/index.html'" in ln for ln in lines)
		assert any("html_view_H.files_glob = r'out/*.html'" in ln for ln in lines)
		assert any('self.output_widgets.append(html_view_H)' in ln for ln in lines)
		assert any('.place(x=2, y=3, width=400, height=300)' in ln for ln in lines)

