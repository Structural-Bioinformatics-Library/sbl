import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch, MagicMock

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_generator_manager import GUIGeneratorManager


def _make_template_tree(sbl_dir: Path, subdir: str) -> Path:
	"""Create a minimal template tree under SBL_DIR for a given backend subdir.

	Returns the path to the template directory.
	"""
	tpl = sbl_dir / 'Applications' / 'AutoCLIP' / 'template_files' / subdir
	(tpl / 'mvp' / 'ui').mkdir(parents=True, exist_ok=True)
	# A static file to verify recursive copy
	(tpl / 'mvp' / 'ui' / 'static.txt').write_text('STATIC', encoding='utf-8')
	return tpl


def test_run_builds_pyqt_project_and_writes_codes(monkeypatch):
	with TemporaryDirectory() as td:
		tmp = Path(td)
		sbl_root = tmp / 'SBLROOT'
		os.environ['SBL_DIR'] = str(sbl_root)
		_make_template_tree(sbl_root, 'pymol')

		# Patch pipeline components
		mock_ui2json = MagicMock()
		mock_ui2json.return_value.convert.return_value = {'json': True}
		mock_input_gen = MagicMock()
		mock_update_gen = MagicMock()
		mock_codegen = MagicMock(return_value={'mvp/config.py': 'CONFIG', 'mvp/ui/widget_builders.py': 'WIDGETS'})

		out_base = tmp / 'out'
		mgr = GUIGeneratorManager(
			ui_file='design.ui',
			exe_name='sbl-myapp.exe',
			plugin_title='myapp',
			flags_file='flags.txt',
			post_script='post.py',
			update_flags_file=None,
			gui_format='pyqt',
			output_folder=str(out_base),
		)

		with patch('SBL.gui_generator_manager.UiToJsonConverter', mock_ui2json), \
			 patch('SBL.gui_generator_manager.GUIInputPanelJsonGenerator', mock_input_gen), \
			 patch('SBL.gui_generator_manager.GUIUpdatePanelJsonGenerator', mock_update_gen), \
			 patch('SBL.gui_generator_manager.CodeGenerator.generate_codes', side_effect=mock_codegen):
			mgr.run()

		# Output folder should have platform appended (pymol)
		expected_out = out_base / 'pymol'
		assert mgr.output_folder == str(expected_out)
		assert expected_out.exists()

		# Template static file copied
		assert (expected_out / 'mvp' / 'ui' / 'static.txt').read_text(encoding='utf-8') == 'STATIC'

		# Generated codes written
		assert (expected_out / 'mvp' / 'config.py').read_text(encoding='utf-8') == 'CONFIG'
		assert (expected_out / 'mvp' / 'ui' / 'widget_builders.py').read_text(encoding='utf-8') == 'WIDGETS'

		# UiToJsonConverter invoked with ui_file and convert called
		mock_ui2json.assert_called_once_with('design.ui')
		mock_ui2json.return_value.convert.assert_called_once()

		# Input panel generator called with expected args
		# app_name is the explicit plugin title supplied to the manager.
		mock_input_gen.assert_called_once()
		args, kwargs = mock_input_gen.call_args
		assert args[0] == 'myapp'  # app_name
		assert args[1] == 'sbl-myapp.exe'  # exe_name
		assert args[2] == {'json': True}  # json_content
		assert args[3] == 'flags.txt'  # flags_file
		assert args[4] == 'post.py'  # post_script
		assert args[5] == 'myapp_gui.json'  # json_file
		mock_input_gen.return_value.generate.assert_called_once()

		# Update generator not used when update_flags_file is None
		mock_update_gen.assert_not_called()

		# CodeGenerator called with json_file, gui_format, exe_name, post_script
		mock_codegen.assert_called_once_with('myapp_gui.json', 'pyqt', 'sbl-myapp.exe', 'post.py', capture_env=True)


def test_run_builds_tk_project_and_calls_update_generator():
	with TemporaryDirectory() as td:
		tmp = Path(td)
		sbl_root = tmp / 'SBLROOT'
		os.environ['SBL_DIR'] = str(sbl_root)
		_make_template_tree(sbl_root, 'vmd')

		mock_ui2json = MagicMock()
		mock_ui2json.return_value.convert.return_value = {'json': True}
		mock_input_gen = MagicMock()
		mock_update_gen = MagicMock()
		mock_codegen = MagicMock(return_value={'mvp/config.py': 'CFG', 'mvp/ui/widget_builders.py': 'WB'})

		out_base = tmp / 'tkout'
		mgr = GUIGeneratorManager(
			ui_file='design.ui',
			exe_name='tool',
			plugin_title='tool',
			flags_file='flags.txt',
			post_script=None,
			update_flags_file='update_flags.txt',
			gui_format='tk',
			output_folder=str(out_base),
		)

		with patch('SBL.gui_generator_manager.UiToJsonConverter', mock_ui2json), \
			 patch('SBL.gui_generator_manager.GUIInputPanelJsonGenerator', mock_input_gen), \
			 patch('SBL.gui_generator_manager.GUIUpdatePanelJsonGenerator', mock_update_gen), \
			 patch('SBL.gui_generator_manager.CodeGenerator.generate_codes', side_effect=mock_codegen):
			mgr.run()

		expected_out = out_base / 'vmd'
		assert mgr.output_folder == str(expected_out)
		assert (expected_out / 'mvp' / 'ui' / 'static.txt').exists()
		assert (expected_out / 'mvp' / 'config.py').read_text(encoding='utf-8') == 'CFG'
		assert (expected_out / 'mvp' / 'ui' / 'widget_builders.py').read_text(encoding='utf-8') == 'WB'

		# None is normalized to an empty string so generated runtime code skips
		# post-analysis rather than serializing the literal string 'None'.
		assert mgr.post_script == ''
		input_args, _ = mock_input_gen.call_args
		assert input_args[4] == ''
		mock_codegen.assert_called_once_with(
			'tool_gui.json',
			'tk',
			'tool',
			'',
			capture_env=True,
		)

		# Update generator called with (json_content, update_flags_file, json_file)
		mock_update_gen.assert_called_once()
		args, _ = mock_update_gen.call_args
		assert args[0] == {'json': True}
		assert args[1] == 'update_flags.txt'
		assert args[2] == 'tool_gui.json'
		mock_update_gen.return_value.generate.assert_called_once()


def test_run_panel_threejs_respects_output_suffix_web():
	with TemporaryDirectory() as td:
		tmp = Path(td)
		sbl_root = tmp / 'SBLROOT'
		os.environ['SBL_DIR'] = str(sbl_root)
		_make_template_tree(sbl_root, 'web-threejs')

		mock_ui2json = MagicMock()
		mock_ui2json.return_value.convert.return_value = {'json': True}
		mock_input_gen = MagicMock()
		mock_update_gen = MagicMock()
		mock_codegen = MagicMock(return_value={'mvp/config.py': 'C', 'mvp/ui/widget_builders.py': 'W'})

		out_dir = tmp / 'custom' / 'web'  # already ends with web; should not append again
		out_dir.mkdir(parents=True, exist_ok=True)
		mgr = GUIGeneratorManager(
			ui_file='design.ui',
			exe_name='anapp',
			plugin_title='anapp',
			flags_file='flags.txt',
			post_script='ps.py',
			update_flags_file=None,
			gui_format='panel-threejs',
			output_folder=str(out_dir),
		)

		with patch('SBL.gui_generator_manager.UiToJsonConverter', mock_ui2json), \
			 patch('SBL.gui_generator_manager.GUIInputPanelJsonGenerator', mock_input_gen), \
			 patch('SBL.gui_generator_manager.GUIUpdatePanelJsonGenerator', mock_update_gen), \
			 patch('SBL.gui_generator_manager.CodeGenerator.generate_codes', side_effect=mock_codegen):
			mgr.run()

		# Should keep the provided 'web' suffix unchanged
		assert mgr.output_folder == str(out_dir)
		# Files exist from template copy and code injection
		assert (out_dir / 'mvp' / 'ui' / 'static.txt').exists()
		assert (out_dir / 'mvp' / 'config.py').read_text(encoding='utf-8') == 'C'
		assert (out_dir / 'mvp' / 'ui' / 'widget_builders.py').read_text(encoding='utf-8') == 'W'
