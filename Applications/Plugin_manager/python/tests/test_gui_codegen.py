import os
import sys
import json
import types
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
	sys.path.insert(0, PKG_ROOT)

from SBL.gui_codegen import CodeGenerator


def _make_spec(tmp: Path) -> str:
	spec_path = tmp / 'spec.json'
	spec_path.write_text(json.dumps({"dummy": True}), encoding='utf-8')
	return str(spec_path)


class _FakePyQtGen:
	def __init__(self, gui, exe_name, post_script):
		self.gui = gui
		self.exe = exe_name
		self.post = post_script

	def generate_codes(self):
		return {"backend": "pyqt", "exe": self.exe, "post": self.post}


class _FakeTkGen:
	def __init__(self, gui, exe_name, post_script):
		self.gui = gui
		self.exe = exe_name
		self.post = post_script

	def generate_codes(self):
		return {"backend": "tk", "exe": self.exe, "post": self.post}


class _FakePanelGen:
	def __init__(self, gui, exe_name, post_script, viewer_type="ngljs"):
		self.gui = gui
		self.exe = exe_name
		self.post = post_script
		self.viewer_type = viewer_type

	def generate_codes(self):
		return {"backend": "panel", "viewer": self.viewer_type, "exe": self.exe}


def test_codegen_dispatch_pyqt_aliases():
	with TemporaryDirectory() as td:
		spec = _make_spec(Path(td))
		fake_pyqt_mod = types.SimpleNamespace(GeneratorPyQt6=_FakePyQtGen)
		fake_tk_mod = types.SimpleNamespace(GeneratorTkinter=_FakeTkGen)
		fake_panel_mod = types.SimpleNamespace(GeneratorPanel=_FakePanelGen)
		with patch.dict(sys.modules, {
			'gui_codegen_PyQt6': fake_pyqt_mod,
			'gui_codegen_Tkinter': fake_tk_mod,
			'gui_codegen_panel': fake_panel_mod,
		}), patch('SBL.gui_codegen.ParseGUI.parse_gui', return_value=object()):
			for alias in ("qt", "pyqt", "pymol"):
				res = CodeGenerator.generate_codes(spec, alias, exe_name='X', post_script='P')
				assert res == {"backend": "pyqt", "exe": 'X', "post": 'P'}


def test_codegen_dispatch_tk_aliases():
	with TemporaryDirectory() as td:
		spec = _make_spec(Path(td))
		fake_pyqt_mod = types.SimpleNamespace(GeneratorPyQt6=_FakePyQtGen)
		fake_tk_mod = types.SimpleNamespace(GeneratorTkinter=_FakeTkGen)
		fake_panel_mod = types.SimpleNamespace(GeneratorPanel=_FakePanelGen)
		with patch.dict(sys.modules, {
			'gui_codegen_PyQt6': fake_pyqt_mod,
			'gui_codegen_Tkinter': fake_tk_mod,
			'gui_codegen_panel': fake_panel_mod,
		}), patch('SBL.gui_codegen.ParseGUI.parse_gui', return_value=object()):
			for alias in ("tk", "tkinter", "vmd"):
				res = CodeGenerator.generate_codes(spec, alias, exe_name='Y', post_script='Q')
				assert res == {"backend": "tk", "exe": 'Y', "post": 'Q'}


def test_codegen_dispatch_panel_variants():
	with TemporaryDirectory() as td:
		spec = _make_spec(Path(td))
		fake_pyqt_mod = types.SimpleNamespace(GeneratorPyQt6=_FakePyQtGen)
		fake_tk_mod = types.SimpleNamespace(GeneratorTkinter=_FakeTkGen)
		fake_panel_mod = types.SimpleNamespace(GeneratorPanel=_FakePanelGen)
		with patch.dict(sys.modules, {
			'gui_codegen_PyQt6': fake_pyqt_mod,
			'gui_codegen_Tkinter': fake_tk_mod,
			'gui_codegen_panel': fake_panel_mod,
		}), patch('SBL.gui_codegen.ParseGUI.parse_gui', return_value=object()):
			res1 = CodeGenerator.generate_codes(spec, 'panel-ngljs', exe_name='E', post_script='PS')
			res2 = CodeGenerator.generate_codes(spec, 'web-ngljs', exe_name='E', post_script='PS')
			res3 = CodeGenerator.generate_codes(spec, 'panel-threejs', exe_name='E', post_script='PS')
			res4 = CodeGenerator.generate_codes(spec, 'web-threejs', exe_name='E', post_script='PS')
			assert res1 == {"backend": "panel", "viewer": "ngljs", "exe": 'E'}
			assert res2 == {"backend": "panel", "viewer": "ngljs", "exe": 'E'}
			assert res3 == {"backend": "panel", "viewer": "threejs", "exe": 'E'}
			assert res4 == {"backend": "panel", "viewer": "threejs", "exe": 'E'}


def test_codegen_unsupported_framework_raises():
	with TemporaryDirectory() as td:
		spec = _make_spec(Path(td))
		fake_pyqt_mod = types.SimpleNamespace(GeneratorPyQt6=_FakePyQtGen)
		fake_tk_mod = types.SimpleNamespace(GeneratorTkinter=_FakeTkGen)
		fake_panel_mod = types.SimpleNamespace(GeneratorPanel=_FakePanelGen)
		with patch.dict(sys.modules, {
			'gui_codegen_PyQt6': fake_pyqt_mod,
			'gui_codegen_Tkinter': fake_tk_mod,
			'gui_codegen_panel': fake_panel_mod,
		}), patch('SBL.gui_codegen.ParseGUI.parse_gui', return_value=object()):
			try:
				CodeGenerator.generate_codes(spec, 'unknown', exe_name='E', post_script='P')
				assert False, 'Expected ValueError for unsupported framework'
			except ValueError as e:
				assert 'Unsupported framework' in str(e)

