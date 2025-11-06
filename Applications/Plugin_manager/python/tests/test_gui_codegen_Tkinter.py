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

from SBL.gui_codegen_Tkinter import GeneratorTkinter
from SBL.gui_json_schema import GUI, Window, Widget, Metadata


def make_template(root: Path, window_dims=(111, 222)) -> None:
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
	# Minimal widget_builders.py with placeholders and a window size to replace
	w, h = window_dims
	(root / 'mvp' / 'ui' / 'widget_builders.py').write_text(
		f"""
def setup_scrolling(main_frame):
	main_frame.configure(width={w}, height={h})

def build_widgets(main_frame, parent_frame):
        
        # TOGEN: The input widgets need to be built here
        pass
        
        # TOGEN: The output widgets need to be built here
        
""".lstrip(),
		encoding='utf-8',
	)


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


def test_generate_codes_injects_values_and_widgets():
	with TemporaryDirectory() as td:
		tpl = Path(td)
		make_template(tpl, window_dims=(320, 240))

		# Build a GUI schema: one input (Label) and one output (TextArea)
		window = Window(title='My App', width=1234, height=567, children=[
			W('Label', label='Name'),
			W('TextArea', x=10, y=20, width=300, height=200),
		])
		gui = GUI(window=window, metadata=Metadata(exe_name='myexe', post_script='post.sh'))

		# Patch emitters to deterministic lines
		with patch('SBL.gui_codegen_Tkinter._WidgetGeneratorTkinter.generate_tkinter_widget', return_value=['# INPUT-LINE-1', '# INPUT-LINE-2']) as gen_input, \
			 patch('SBL.gui_codegen_Tkinter._PanelsGeneratorTkinter._tk_abs_text_area', return_value=['# OUTPUT-TEXTAREA']) as gen_ta:

			g = GeneratorTkinter(gui, exe_name='myexe', post_script='post.sh', template_folder=tpl)
			out = g.generate_codes()

		# Two files produced
		assert set(out.keys()) == {"mvp/config.py", "mvp/ui/widget_builders.py"}

		# Config replaced
		cfg = out["mvp/config.py"]
		assert "exe_name: str = 'myexe'" in cfg
		assert "post_script: str = 'post.sh'" in cfg
		assert "window_title: str = 'My App'" in cfg
		assert "window_geometry: str = '1234x567'" in cfg

		# Widget builders injected and window dims replaced
		wb = out["mvp/ui/widget_builders.py"]
		# Window dimensions should be replaced with generator's width/height
		assert f"main_frame.configure(width={g.width}, height={g.height})" in wb

		# Input block injected instead of the placeholder lines
		assert '# INPUT-LINE-1' in wb and '# INPUT-LINE-2' in wb
		assert 'TOGEN: The input widgets need to be built here' not in wb
		assert '\n        pass\n' not in wb

		# Output block injected
		assert '# OUTPUT-TEXTAREA' in wb
		assert 'TOGEN: The output widgets need to be built here' not in wb

		# Emission helpers were called with expected arguments
		gen_input.assert_called()
		gen_ta.assert_called()

