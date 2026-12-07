"""Regression tests for the generated VMD visualization service."""

from __future__ import annotations

import io
import importlib.util
import sys
import types
from pathlib import Path

import pytest


PLUGIN_ROOT = Path(__file__).resolve().parents[2]


def _load_vmd_service():
    module_name = "test_vmd_service_template"
    module_path = (
        PLUGIN_ROOT
        / "template_files"
        / "vmd"
        / "mvp"
        / "services"
        / "vmd_service.py"
    )
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    previous_dont_write_bytecode = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous_dont_write_bytecode
    return module


def _service_with_molecule_filenames(module, *filenames: str):
    interpreter = module.tk.Tcl()
    interpreter.call("set", "::test_molecule_filenames", filenames)
    # As VMD: one list of files per requested keyword
    interpreter.eval(
        "proc molinfo {molid action field} {return [list $::test_molecule_filenames]}"
    )
    service = module.VMDService()
    service.eval_tcl = interpreter.eval
    return service


def test_get_top_molecule_filename_normalizes_relative_path_in_vmd(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _load_vmd_service()
    launch_dir = tmp_path / "launch"
    input_path = launch_dir / "data" / "1vfb.pdb"
    input_path.parent.mkdir(parents=True)
    input_path.write_text("ATOM\n", encoding="utf-8")
    monkeypatch.chdir(launch_dir)

    service = _service_with_molecule_filenames(module, "data/1vfb.pdb")

    assert service.get_top_molecule_filename() == str(input_path.resolve())


def test_get_top_molecule_filename_preserves_absolute_path(tmp_path: Path) -> None:
    module = _load_vmd_service()
    input_path = tmp_path / "1vfb.pdb"
    input_path.write_text("ATOM\n", encoding="utf-8")
    service = _service_with_molecule_filenames(module, str(input_path))

    assert service.get_top_molecule_filename() == str(input_path.resolve())


def test_get_top_molecule_filename_preserves_spaces_and_selects_first_file(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _load_vmd_service()
    launch_dir = tmp_path / "launch"
    input_path = launch_dir / "data" / "file with spaces.pdb"
    input_path.parent.mkdir(parents=True)
    input_path.write_text("ATOM\n", encoding="utf-8")
    monkeypatch.chdir(launch_dir)
    service = _service_with_molecule_filenames(
        module,
        "data/file with spaces.pdb",
        "data/second.pdb",
    )

    assert service.get_top_molecule_filename() == str(input_path.resolve())


@pytest.mark.parametrize("filename", ["", "-"])
def test_get_top_molecule_filename_ignores_missing_filename(filename: str) -> None:
    module = _load_vmd_service()
    service = _service_with_molecule_filenames(module, filename)

    assert service.get_top_molecule_filename() is None


def test_get_top_molecule_filename_returns_none_when_vmd_is_unavailable() -> None:
    module = _load_vmd_service()
    service = module.VMDService()
    service.eval_tcl = lambda *_args, **_kwargs: None

    assert service.get_top_molecule_filename() is None


def test_get_top_molecule_filename_returns_none_when_vmd_returns_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _load_vmd_service()

    class ErrorSocket:
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        def settimeout(self, _timeout):
            pass

        def connect(self, _address):
            pass

        def sendall(self, _payload):
            pass

        def makefile(self, *_args, **_kwargs):
            return io.StringIO("SBL_ERROR: no molecule is loaded\n")

    monkeypatch.setattr(module.socket, "socket", lambda *_args, **_kwargs: ErrorSocket())

    assert module.VMDService().get_top_molecule_filename() is None


def test_visualize_skips_vmd_when_post_dir_has_no_vmd_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    module = _load_vmd_service()
    (tmp_path / "outputText1.txt").write_text("results\n", encoding="utf-8")

    def unexpected_socket(*_args, **_kwargs):
        raise AssertionError("VMD socket should not be opened without .vmd output")

    monkeypatch.setattr(module.socket, "socket", unexpected_socket)
    monkeypatch.setattr(
        module.messagebox,
        "showwarning",
        lambda *_args, **_kwargs: pytest.fail("unexpected VMD warning"),
    )

    module.VMDService().visualize(tmp_path)

    assert "No VMD visualization files found" in capsys.readouterr().out


def test_visualize_sends_command_when_vmd_output_exists(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _load_vmd_service()
    (tmp_path / "view.vmd").write_text("display projection Orthographic\n", encoding="utf-8")

    class FakeSocket:
        address = None
        payload = None

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        def connect(self, address):
            self.address = address

        def send(self, payload):
            self.payload = payload

    fake_socket = FakeSocket()
    monkeypatch.setattr(module.socket, "socket", lambda *_args, **_kwargs: fake_socket)

    module.VMDService(vmd_port=4321).visualize(tmp_path)

    assert fake_socket.address == ("localhost", 4321)
    assert fake_socket.payload == (
        f'vmd_visualize_sbl_plugin "{tmp_path}"\n'.encode()
    )


def test_visualize_warns_when_vmd_output_exists_but_vmd_is_unavailable(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    module = _load_vmd_service()
    (tmp_path / "view.vmd").write_text("display projection Orthographic\n", encoding="utf-8")

    class RefusingSocket:
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        def connect(self, _address):
            raise ConnectionRefusedError(61, "Connection refused")

    warnings = []
    monkeypatch.setattr(module.socket, "socket", lambda *_args, **_kwargs: RefusingSocket())
    monkeypatch.setattr(
        module.messagebox,
        "showwarning",
        lambda title, message: warnings.append((title, message)),
    )

    module.VMDService().visualize(tmp_path)

    assert "Could not connect to VMD socket" in capsys.readouterr().out
    assert warnings == [
        (
            "VMD Connection Warning",
            "Could not connect to VMD on port 5555.\n"
            "Error: [Errno 61] Connection refused",
        )
    ]


def _service_with_vmd_molecules(
    module, molecules: list[dict], fail_writepdb: bool = False, fail_pdbx: bool = False
):
    """Build a VMDService backed by a real Tcl interpreter simulating molinfo/atomselect/animate.

    ::test_writes records the formats written: "pdb" (atomselect writepdb) and "pdbx" (animate write).
    """
    interpreter = module.tk.Tcl()
    interpreter.eval("array unset ::test_mols")
    interpreter.eval("set ::test_mol_ids {}")
    interpreter.eval("set ::test_deleted_sels {}")
    interpreter.eval("set ::test_writes {}")
    for m in molecules:
        mid = str(m["id"])
        interpreter.eval(f"lappend ::test_mol_ids {mid}")
        interpreter.call("set", f"::test_mols({mid},name)", m["name"])
        interpreter.call("set", f"::test_mols({mid},filename)", m["filename"])
        interpreter.call("set", f"::test_mols({mid},numatoms)", str(m["numatoms"]))
        interpreter.call("set", f"::test_mols({mid},chain)", tuple(m.get("chains", ["A"])))

    # As VMD, "molinfo $m get filename" returns one list of files per keyword
    interpreter.eval(
        "proc molinfo {molid {action {}} {field {}}} {"
        "  if {$molid eq \"list\"} {return $::test_mol_ids}; "
        "  if {$field eq \"frame\"} {return 0}; "
        "  if {$field eq \"filename\"} {return [list [list $::test_mols($molid,filename)]]}; "
        "  return $::test_mols($molid,$field)"
        "}"
    )
    write_pdb = 'error "cannot write PDB"' if fail_writepdb else (
        'set fh [open [lindex $args 0] w]; '
        'puts $fh "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00"; '
        'close $fh'
    )
    interpreter.eval(
        "proc atomselect {molid sel} {"
        "  set h \"::sel_${molid}\"; "
        "  set ::test_sel_mol($h) $molid; "
        "  proc $h {cmd args} {"
        "    set me [lindex [info level 0] 0]; set molid $::test_sel_mol($me); "
        "    switch -- $cmd {"
        "      get {return $::test_mols($molid,chain)} "
        "      num {return $::test_mols($molid,numatoms)} "
        f"      writepdb {{lappend ::test_writes pdb; {write_pdb}}} "
        "      delete {lappend ::test_deleted_sels delete; rename $me \"\"}"
        "    }"
        "  }; "
        "  return $h"
        "}"
    )
    write_pdbx = 'error "no pdbx writer"' if fail_pdbx else 'set fh [open $outpath w]; puts $fh "data_vmd"; close $fh'
    interpreter.eval(
        "proc animate {action fmt outpath args} {"
        f"  lappend ::test_writes $fmt; {write_pdbx}"
        "}"
    )
    service = module.VMDService()

    def _eval(cmd: str, timeout_s: float = 1.0):
        try:
            res = interpreter.eval(cmd)
        except module.tk.TclError:
            return None
        return res.strip() if res and res.strip() else None

    service.eval_tcl = _eval
    return service, interpreter


def test_vmd_list_open_structures_filters_graphics_and_preserves_fetched_id(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = _load_vmd_service()
    local_pdb = tmp_path / "1vfb.pdb"
    local_pdb.write_text("ATOM\n", encoding="utf-8")
    spaced_cif = tmp_path / "my data" / "8big.cif"
    spaced_cif.parent.mkdir()
    spaced_cif.write_text("data_8big\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)

    service, _ = _service_with_vmd_molecules(
        module,
        [
            {"id": 0, "name": "1ubq", "filename": "1ubq", "numatoms": 602},
            {"id": 1, "name": "1vfb.pdb", "filename": "1vfb.pdb", "numatoms": 1200},
            {"id": 2, "name": "graphics", "filename": "-", "numatoms": 0},
            {"id": 3, "name": "8big.cif", "filename": "my data/8big.cif", "numatoms": 5000},
        ],
    )
    listed = service.list_open_structures()
    assert [m["id"] for m in listed] == ["0", "1", "3"]
    # Fetched Web-PDB molecule does not invent a nonexistent local path
    assert listed[0]["filename"] == "1ubq"
    assert listed[1]["filename"] == str(local_pdb.resolve())
    # A path with a space is a path, not a Tcl list
    assert listed[2]["filename"] == str(spaced_cif.resolve())
    assert listed[2]["label"] == "#3: 8big.cif"


def test_vmd_export_structure_writes_pdb_and_cleans_up_selection(tmp_path: Path) -> None:
    module = _load_vmd_service()
    service, interp = _service_with_vmd_molecules(
        module,
        [{"id": 0, "name": "1ubq", "filename": "1ubq", "numatoms": 602}],
    )
    out = service.export_structure("0", staging_dir=tmp_path)
    assert out == tmp_path / "m_0" / "1ubq.pdb"
    assert out.is_file() and "ATOM" in out.read_text(encoding="utf-8")
    assert interp.eval("set ::test_deleted_sels") == "delete"


def test_vmd_export_structure_falls_back_to_existing_cif_when_writepdb_fails(tmp_path: Path) -> None:
    module = _load_vmd_service()
    src_cif = tmp_path / "src" / "8big.cif"
    src_cif.parent.mkdir()
    src_cif.write_text("data_8big\n", encoding="utf-8")

    service, interp = _service_with_vmd_molecules(
        module,
        [{"id": 3, "name": "8big.cif", "filename": str(src_cif), "numatoms": 50000}],
        fail_writepdb=True,
    )
    out = service.export_structure("3", staging_dir=tmp_path / "stage")
    assert out == tmp_path / "stage" / "m_3" / "8big.cif"
    assert out.read_text(encoding="utf-8") == "data_8big\n"
    assert interp.eval("set ::test_deleted_sels") == "delete"


def test_vmd_export_structure_skips_pdb_for_multi_character_chains(tmp_path: Path) -> None:
    """writepdb keeps only the first character of each chain ID, without any error."""
    module = _load_vmd_service()
    src_cif = tmp_path / "my data" / "8big.cif"
    src_cif.parent.mkdir()
    src_cif.write_text("data_8big\n", encoding="utf-8")
    service, interp = _service_with_vmd_molecules(
        module,
        [
            {"id": 3, "name": "8big.cif", "filename": str(src_cif), "numatoms": 5000, "chains": ["AA", "AB"]},
            {"id": 4, "name": "built", "filename": "", "numatoms": 120, "chains": ["A", "BC"]},
            {"id": 5, "name": "ribosome", "filename": "", "numatoms": 250000},
        ],
    )
    # Read from an mmCIF file: that file is staged, PDB is never written
    out = service.export_structure("3", staging_dir=tmp_path / "stage")
    assert out == tmp_path / "stage" / "m_3" / "8big.cif"
    assert out.read_text(encoding="utf-8") == "data_8big\n"
    assert interp.eval("set ::test_writes") == ""

    # No mmCIF file to stage: VMD writes the current frame as PDBx/mmCIF
    out = service.export_structure("4", staging_dir=tmp_path / "stage")
    assert out == tmp_path / "stage" / "m_4" / "built.cif"
    assert out.read_text(encoding="utf-8") == "data_vmd\n"
    out = service.export_structure("5", staging_dir=tmp_path / "stage")
    assert out == tmp_path / "stage" / "m_5" / "ribosome.cif"
    assert interp.eval("set ::test_writes") == "pdbx pdbx"
    assert interp.eval("set ::test_deleted_sels") == "delete delete delete delete delete"


def test_vmd_export_structure_fails_when_no_format_can_hold_the_molecule(tmp_path: Path) -> None:
    module = _load_vmd_service()
    service, _ = _service_with_vmd_molecules(
        module,
        [{"id": 4, "name": "built", "filename": "", "numatoms": 120, "chains": ["AB"]}],
        fail_pdbx=True,
    )
    with pytest.raises(RuntimeError, match="chain IDs or atom count"):
        service.export_structure("4", staging_dir=tmp_path)
    assert list((tmp_path / "m_4").iterdir()) == []


def test_vmd_refresh_export_re_exports_the_same_loaded_molecule(tmp_path: Path) -> None:
    module = _load_vmd_service()
    service, interp = _service_with_vmd_molecules(
        module,
        [{"id": 0, "name": "1ubq", "filename": "1ubq", "numatoms": 602}],
    )
    out = service.export_structure("0", staging_dir=tmp_path)
    assert service.refresh_export(str(out)) == out
    assert interp.eval("set ::test_writes") == "pdb pdb"
    assert service.refresh_export(str(tmp_path / "mine.pdb")) is None

    # A restarted VMD reuses molecule IDs: another molecule #0 is not re-exported
    interp.call("set", "::test_mols(0,name)", "other")
    assert service.refresh_export(str(out)) is None
    interp.eval("set ::test_mol_ids {}")
    assert service.refresh_export(str(out)) is None
    assert interp.eval("set ::test_writes") == "pdb pdb"


@pytest.fixture
def vmd_gui_module(monkeypatch: pytest.MonkeyPatch):
    """The VMD template gui.py, imported with the template's own mvp package (restored afterwards)."""
    template = PLUGIN_ROOT / "template_files" / "vmd"
    is_mvp = lambda name: name == "mvp" or name.startswith("mvp.")  # noqa: E731
    saved = {k: v for k, v in sys.modules.items() if is_mvp(k)}
    for k in saved:
        del sys.modules[k]
    monkeypatch.syspath_prepend(str(template))
    spec = importlib.util.spec_from_file_location("test_vmd_gui_template", template / "gui.py")
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
        yield module
    finally:
        for k in [k for k in sys.modules if is_mvp(k)]:
            del sys.modules[k]
        sys.modules.update(saved)


def test_vmd_gui_run_re_exports_picked_molecules(vmd_gui_module, tmp_path: Path) -> None:
    class Var:
        def __init__(self, value: str):
            self.value = value

        def get(self) -> str:
            return self.value

        def set(self, value: str) -> None:
            self.value = value

    staged = str(tmp_path / "m_0" / "1ubq.pdb")
    refreshed = tmp_path / "m_0" / "1ubq.cif"
    warnings: list[str] = []
    app = types.SimpleNamespace(
        widget_builder=types.SimpleNamespace(
            entry_types={"filename_0": "isInputStructure", "out_0": "isOutputDir"},
            vars={"filename_0": Var(staged), "out_0": Var(str(tmp_path))},
        ),
        vmd_service=types.SimpleNamespace(refresh_export=lambda path: refreshed if path == staged else None),
        notify_service=types.SimpleNamespace(
            show_warning=lambda title, _msg: warnings.append(title), print_message=lambda _msg: None),
        input_file=staged,
        _structure_run_dir=lambda: None,
        _confirm_structure_input=lambda *_args: True,
    )
    assert vmd_gui_module.VMDApp._refresh_viewer_exports(app)
    assert app.widget_builder.vars["filename_0"].get() == str(refreshed)
    assert app.input_file == str(refreshed)

    # A molecule that is still loaded but cannot be exported stops the run with a warning
    def _refresh_fails(_path):
        raise RuntimeError("VMD is busy")

    app.vmd_service.refresh_export = _refresh_fails
    assert not vmd_gui_module.VMDApp._refresh_viewer_exports(app)
    assert warnings == ["From VMD"]


def test_vmd_resolve_matches_open_molecule_and_fetches_webpdb(tmp_path: Path) -> None:
    module = _load_vmd_service()
    service, interp = _service_with_vmd_molecules(
        module,
        [{"id": 0, "name": "1vfb.cif", "filename": "1vfb.cif", "numatoms": 1200}],
    )
    # Add a fake 'mol' command to the Tcl interpreter to test 'mol new <code> type webpdb waitfor all' and 'mol off'
    interp.eval("set ::test_fetched {}")
    interp.eval("set ::test_hidden {}")
    interp.eval(
        "proc mol {sub arg args} {"
        "  if {$sub eq \"new\"} {"
        "    lappend ::test_fetched $arg; "
        "    set mid [llength $::test_mol_ids]; "
        "    lappend ::test_mol_ids $mid; "
        "    set ::test_mols($mid,name) $arg; "
        "    set ::test_mols($mid,filename) $arg; "
        "    set ::test_mols($mid,numatoms) 602; "
        "    set ::test_mols($mid,chain) {A}; "
        "    return $mid"
        "  } elseif {$sub eq \"off\"} {"
        "    lappend ::test_hidden $arg"
        "  }"
        "}"
    )

    # 1. Matches already-open molecule by '1vfb', '1vfb.pdb', or '#0' without calling mol new or hiding it
    for query in ("1vfb", "1vfb.pdb", "#0"):
        out = service.resolve_structure_input(query, staging_dir=tmp_path / "s1")
        assert out == tmp_path / "s1" / "m_0" / "1vfb.pdb"
    assert interp.eval("set ::test_fetched") == ""
    assert interp.eval("set ::test_hidden") == ""

    # 2. Unloaded PDB ID ('1ubq' or '1ubq.pdb') -> fetches via VMD webpdb, exports .pdb, and hides it (mol off)
    out_ubq = service.resolve_structure_input("1ubq.pdb", staging_dir=tmp_path / "s2")
    assert out_ubq == tmp_path / "s2" / "m_1" / "1ubq.pdb" and out_ubq.is_file()
    assert interp.eval("set ::test_fetched") == "1ubq"
    assert interp.eval("set ::test_hidden") == "1"

    # 3. Missing non-ID filename -> returns None without attempting fetch
    assert service.resolve_structure_input("nonexistent_model.pdb", staging_dir=tmp_path / "s3") is None
    assert interp.eval("set ::test_fetched") == "1ubq"

    # 4. A relative path found in the folder the executable runs in is a file: left as is
    run_dir = tmp_path / "data"
    run_dir.mkdir()
    (run_dir / "1xyz.pdb").write_text("ATOM\n", encoding="utf-8")
    assert service.resolve_structure_input("1xyz.pdb", base_dir=run_dir, staging_dir=tmp_path / "s4") is None
    assert interp.eval("set ::test_fetched") == "1ubq"

    # 5. Substitutions are confirmed first; declining fetches nothing
    asked: list[tuple[str, str]] = []

    def decline(value, replacement):
        asked.append((value, replacement))
        return False

    with pytest.raises(module.StructureInputDeclined):
        service.resolve_structure_input("2abc.pdb", staging_dir=tmp_path / "s5", confirm=decline)
    with pytest.raises(module.StructureInputDeclined):
        service.resolve_structure_input("1vfb", staging_dir=tmp_path / "s5", confirm=decline)
    assert asked == [("2abc.pdb", "pdb:2abc, fetched by VMD"), ("1vfb", "the loaded molecule #0: 1vfb.cif")]
    assert interp.eval("set ::test_fetched") == "1ubq"
