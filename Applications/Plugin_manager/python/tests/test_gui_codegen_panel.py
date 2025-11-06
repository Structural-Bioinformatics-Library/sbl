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

from SBL.gui_codegen_panel import GeneratorPanel
from SBL.gui_json_schema import GUI, Window, Widget, Metadata


def make_template(root: Path) -> None:
	(root / 'mvp' / 'ui').mkdir(parents=True, exist_ok=True)
	(root / 'mvp').mkdir(parents=True, exist_ok=True)
	# Minimal config.py with fields to replace
	(root / 'mvp' / 'config.py').write_text(
		"""
exe_name: str = 'old-exe'
post_script: str = 'old-script'
""".strip(),
		encoding='utf-8',
	)
	# Minimal widget_builders.py with placeholders for build/place of input/output
	(root / 'mvp' / 'ui' / 'widget_builders.py').write_text(
		"""
def build_widgets(parent):
        # TOGEN: The input widgets need to be built here
        # TOGEN: The input widgets need to be placed here

def build_outputs(parent):
        # TOGEN: The output widgets need to be built here
        # TOGEN: The output widgets need to be placed here
""".lstrip(),
		encoding='utf-8',
	)


def W(typ: str, **kwargs) -> Widget:
	return Widget(type=typ, **kwargs)


def test_generate_codes_injects_values_and_widgets_panel():
	with TemporaryDirectory() as td:
		tpl = Path(td)
		make_template(tpl)

		# GUI: one input and one output (with grid indices for output)
		window = Window(title='Panel App', width=1000, height=700, children=[
			W('Label', label='Param'),
			W('TextArea', row_start=0, row_end=5, col_start=0, col_end=6),
		])
		gui = GUI(window=window, metadata=Metadata(exe_name='panel-exe', post_script='panel_post.py'))

		with patch('SBL.gui_codegen_panel._WidgetGeneratorPanel.generate_panel_widget', return_value=['# PANEL-INPUT', '# PANEL-INPUT-2']) as gen_input, \
			 patch('SBL.gui_codegen_panel._PanelsGeneratorPanel._panel_block_textarea', return_value=['# PANEL-OUTPUT-TA']) as gen_ta, \
			 patch.object(GeneratorPanel, '_place_input_widgets_code', return_value='# PLACE-IN\n') as place_in, \
			 patch.object(GeneratorPanel, '_place_output_widgets_code', return_value='# PLACE-OUT\n') as place_out:

			g = GeneratorPanel(gui, exe_name='panel-exe', post_script='panel_post.py', template_folder=tpl)
			out = g.generate_codes()

		# Files produced
		assert set(out.keys()) == {"mvp/config.py", "mvp/ui/widget_builders.py"}

		# Config replaced only for exe_name and post_script
		cfg = out["mvp/config.py"]
		assert "exe_name: str = 'panel-exe'" in cfg
		assert "post_script: str = 'panel_post.py'" in cfg

		# Widget builders: input build, input placement, output build, output placement
		wb = out["mvp/ui/widget_builders.py"]
		# Input build injected
		assert '# PANEL-INPUT' in wb and '# PANEL-INPUT-2' in wb
		# Output build injected
		assert '# PANEL-OUTPUT-TA' in wb
		# Placement injections present
		assert '# PLACE-IN' in wb
		assert '# PLACE-OUT' in wb
		# Placeholders removed
		assert 'TOGEN: The input widgets need to be built here' not in wb
		assert 'TOGEN: The input widgets need to be placed here' not in wb
		assert 'TOGEN: The output widgets need to be built here' not in wb
		assert 'TOGEN: The output widgets need to be placed here' not in wb

		# Emitters were called
		gen_input.assert_called()
		gen_ta.assert_called()
		place_in.assert_called_once()
		place_out.assert_called_once()

