import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_codegen_PyQt6 import GeneratorPyQt6
from SBL.gui_json_schema import GUI, Window, Widget, Metadata


def make_template(root: Path) -> None:
	(root / 'mvp' / 'ui').mkdir(parents=True, exist_ok=True)
	(root / 'mvp').mkdir(parents=True, exist_ok=True)
	# Minimal config.py with fields to replace
	(root / 'mvp' / 'config.py').write_text(
		"""
exe_name: str = 'old-exe'
post_script: str = 'old-script'
window_title: str = 'Old Title'
window_geometry: str = '100x100'
""".strip(),
		encoding='utf-8',
	)
	# Minimal widget_builders.py with placeholders
	(root / 'mvp' / 'ui' / 'widget_builders.py').write_text(
		"""
def build_widgets(parent_frame):
        
        # TOGEN: The input widgets need to be built here
        pass
        
        # TOGEN: The output widgets need to be built here
        
""".lstrip(),
		encoding='utf-8',
	)


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


def test_generate_codes_injects_values_and_widgets_pyqt6():
	with TemporaryDirectory() as td:
		tpl = Path(td)
		make_template(tpl)

		# GUI: one input and one output
		window = Window(title='Qt App', width=900, height=600, children=[
			W('Label', label='Param'),
			W('TextArea', x=10, y=20, width=300, height=200),
		])
		gui = GUI(window=window, metadata=Metadata(exe_name='qt-exe', post_script='post_qt.py'))

		# Patch emitters
		with patch('SBL.gui_codegen_PyQt6._WidgetGeneratorPyQt6.generate_pyqt_widget', return_value=['# QT-INPUT']) as gen_input, \
			 patch('SBL.gui_codegen_PyQt6._PanelsGeneratorPyQt6._pyqt_text_area', return_value=['# QT-OUTPUT-TA']) as gen_ta:

			g = GeneratorPyQt6(gui, exe_name='qt-exe', post_script='post_qt.py', template_folder=tpl)
			out = g.generate_codes()

		# Files produced
		assert set(out.keys()) == {"mvp/config.py", "mvp/ui/widget_builders.py"}

		# Config replaced
		cfg = out["mvp/config.py"]
		assert "exe_name: str = 'qt-exe'" in cfg
		assert "post_script: str = 'post_qt.py'" in cfg
		assert "window_title: str = 'Qt App'" in cfg
		assert "window_geometry: str = '900x600'" in cfg

		# Widget builders injected
		wb = out["mvp/ui/widget_builders.py"]
		assert '# QT-INPUT' in wb
		assert '# QT-OUTPUT-TA' in wb
		assert 'TOGEN: The input widgets need to be built here' not in wb
		assert '\n        pass\n' not in wb
		assert 'TOGEN: The output widgets need to be built here' not in wb

		# Emitters were called
		gen_input.assert_called()
		gen_ta.assert_called()

