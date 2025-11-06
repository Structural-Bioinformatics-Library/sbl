import os
import sys
from unittest.mock import patch

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_panels_generator_pyqt6 import _PanelsGeneratorPyQt6
from SBL.gui_json_schema import Widget


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


class TestPanelsGeneratorPyQt6:
	# ---- helpers ----
	def test_is_output_widget(self):
		assert _PanelsGeneratorPyQt6._pyqt_is_output_widget(W('TextArea'))
		assert _PanelsGeneratorPyQt6._pyqt_is_output_widget(W('ImageView'))
		assert _PanelsGeneratorPyQt6._pyqt_is_output_widget(W('TableView'))
		assert _PanelsGeneratorPyQt6._pyqt_is_output_widget(W('HtmlView'))
		assert not _PanelsGeneratorPyQt6._pyqt_is_output_widget(W('Label'))

	def test_has_absolute_positioning(self):
		w_ok = W('TextArea', x=1, y=2, width=300, height=200)
		assert _PanelsGeneratorPyQt6._has_absolute_positioning(w_ok)
		w_missing = W('TextArea', x=1, y=2, width=None, height=200)
		assert not _PanelsGeneratorPyQt6._has_absolute_positioning(w_missing)

	def test_resolve_parent_and_geometry(self):
		assert _PanelsGeneratorPyQt6._pyqt_resolve_parent('container') == 'container'
		assert _PanelsGeneratorPyQt6._pyqt_resolve_parent('main_layout') == 'None'
		w = W('ImageView', x=10, y=20, width=400, height=250)
		line = _PanelsGeneratorPyQt6._pyqt_apply_geometry('var1', w, '    ')
		assert line == '    var1.setGeometry(10, 20, 400, 250)'

	def test_safe_add(self):
		line_layout = _PanelsGeneratorPyQt6._pyqt_safe_add('main_layout', 'child', '')
		assert line_layout == 'main_layout.addWidget(child)'
		lines_parent = _PanelsGeneratorPyQt6._pyqt_safe_add('parent', 'child', '    ')
		# Multi-line string with layout creation guard
		assert "if parent.layout() is None:" in lines_parent
		assert "parent.setLayout(QVBoxLayout())" in lines_parent
		assert "parent.layout().addWidget(child)" in lines_parent

	# ---- TextArea ----
	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='A')
	def test_text_area_absolute_with_file_path(self, _):
		w = W('TextArea', x=5, y=6, width=100, height=80, file_path='/tmp/out.txt')
		lines = _PanelsGeneratorPyQt6._pyqt_text_area(w, layout_var='container', indent='')
		assert any('QTextEdit(container)' in ln for ln in lines)
		assert any('.setReadOnly(True)' in ln for ln in lines)
		assert any("text_area_A.file_path = r'/tmp/out.txt'" in ln for ln in lines)
		assert any('self.output_widgets.append(text_area_A)' in ln for ln in lines)
		assert any('.setGeometry(5, 6, 100, 80)' in ln for ln in lines)
		# resizable registration appended
		assert any('self.resizable_widgets.append({' in ln for ln in lines)

	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='B')
	def test_text_area_layout_safe_add(self, _):
		# Missing geometry -> safe add; parent resolved to None when layout_var endswith _layout
		w = W('TextArea')
		lines = _PanelsGeneratorPyQt6._pyqt_text_area(w, layout_var='main_layout', indent='    ')
		# Parent is None for construction
		assert any('QTextEdit(None)' in ln for ln in lines)
		# Safe add line is present
		assert any('main_layout.addWidget(text_area_B)' in ln for ln in lines)
		# No resizable registration when not absolute
		assert not any('self.resizable_widgets.append({' in ln for ln in lines)

	# ---- ImageView ----
	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='I')
	def test_image_view_absolute_with_file_path(self, _):
		w = W('ImageView', x=1, y=2, width=500, height=320, file_path='img.png')
		lines = _PanelsGeneratorPyQt6._pyqt_image_view(w, layout_var='P', indent='')
		assert any('image_view_I = QLabel(P)' in ln for ln in lines)
		assert any("image_view_I.file_path = r'img.png'" in ln for ln in lines)
		assert any('image_view_I.max_width = 500' in ln for ln in lines)
		assert any('image_view_I.max_height = 320' in ln for ln in lines)
		assert any('self.output_widgets.append(image_view_I)' in ln for ln in lines)
		assert any('.setGeometry(1, 2, 500, 320)' in ln for ln in lines)
		assert any('self.resizable_widgets.append({' in ln for ln in lines)

	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='J')
	def test_image_view_default_max_dims_when_missing(self, _):
		w = W('ImageView', x=0, y=0, width=None, height=None, file_path='img.png')
		lines = _PanelsGeneratorPyQt6._pyqt_image_view(w, layout_var='parent', indent='')
		assert any('image_view_J.max_width = 600' in ln for ln in lines)
		assert any('image_view_J.max_height = 400' in ln for ln in lines)

	# ---- TableView ----
	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='T')
	def test_table_view_absolute_with_file_path(self, _):
		w = W('TableView', x=7, y=8, width=200, height=160, file_path='table.csv')
		lines = _PanelsGeneratorPyQt6._pyqt_table_view(w, layout_var='parent', indent='  ')
		assert any('table_view_T = QTableWidget(parent)' in ln for ln in lines)
		assert any("table_view_T.file_path = r'table.csv'" in ln for ln in lines)
		assert any('self.output_widgets.append(table_view_T)' in ln for ln in lines)
		assert any('.setGeometry(7, 8, 200, 160)' in ln for ln in lines)

	# ---- HtmlView ----
	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='H')
	def test_html_view_with_single_and_glob_absolute(self, _):
		w = W('HtmlView', x=2, y=3, width=400, height=300, file_path='/tmp/index.html', files_glob='out/*.html')
		lines = _PanelsGeneratorPyQt6._pyqt_html_view(w, layout_var='parent', indent='')
		assert any('html_view_H = QWidget(parent)' in ln for ln in lines)
		assert any("html_view_H.file_path = r'/tmp/index.html'" in ln for ln in lines)
		assert any("html_view_H.files_glob = r'out/*.html'" in ln for ln in lines)
		assert any('self.output_widgets.append(html_view_H)' in ln for ln in lines)
		assert any('.setGeometry(2, 3, 400, 300)' in ln for ln in lines)
		assert any('self.resizable_widgets.append({' in ln for ln in lines)

	@patch('SBL.gui_panels_generator_pyqt6.generate_unique_id', return_value='Q')
	def test_html_view_layout_safe_add(self, _):
		w = W('HtmlView')
		lines = _PanelsGeneratorPyQt6._pyqt_html_view(w, layout_var='outer_layout', indent='    ')
		# Parent None since layout var endswith _layout
		assert any('html_view_Q = QWidget(None)' in ln for ln in lines)
		assert any('outer_layout.addWidget(html_view_Q)' in ln for ln in lines)
		assert not any('self.resizable_widgets.append({' in ln for ln in lines)

