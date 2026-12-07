"""Regression tests for generated Panel command services."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import panel as pn
import pytest


PLUGIN_ROOT = Path(__file__).resolve().parents[2]


def _load_module(backend: str):
    module_name = f"test_{backend.replace('-', '_')}_cmd_service"
    module_path = (
        PLUGIN_ROOT
        / "template_files"
        / backend
        / "mvp"
        / "services"
        / "cmd_service.py"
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


def _load_cmd_service(backend: str):
    return _load_module(backend).CmdService


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_build_args_for_generic_uploaded_file(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    uploaded = pn.widgets.FileInput(
        name="--input-file",
        filename="numbers.txt",
        value=b"1\n2\n",
    )

    upload_dir = tmp_path / "uploads"
    args = _load_cmd_service(backend)(upload_dir).build_args({"input_file_0": uploaded})

    assert args == ["--input-file", str(upload_dir / "tmp_numbers.txt")]
    assert (upload_dir / "tmp_numbers.txt").read_bytes() == b"1\n2\n"


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_build_args_for_empty_generic_upload(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    uploaded = pn.widgets.FileInput(
        name="--input-file",
        filename="empty.txt",
        value=b"",
    )

    upload_dir = tmp_path / "uploads"
    args = _load_cmd_service(backend)(upload_dir).build_args({"input_file_0": uploaded})

    assert args == ["--input-file", str(upload_dir / "tmp_empty.txt")]
    assert (upload_dir / "tmp_empty.txt").read_bytes() == b""


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_build_args_skips_file_input_without_upload(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    uploaded = pn.widgets.FileInput(name="--input-file")

    args = _load_cmd_service(backend)(tmp_path / "uploads").build_args({"input_file_0": uploaded})

    assert args == []
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_build_args_preserves_legacy_ifile_behavior(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    uploaded = pn.widgets.FileInput(
        name="--ifile",
        filename="legacy.txt",
        value=b"legacy\n",
    )

    upload_dir = tmp_path / "uploads"
    args = _load_cmd_service(backend)(upload_dir).build_args({"ifile_0": uploaded})

    assert args == ["--ifile", str(upload_dir / "tmp_legacy.txt")]
    assert (upload_dir / "tmp_legacy.txt").read_bytes() == b"legacy\n"


# --- security regressions (reviewer report: shell injection, upload names) ---

@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_text_field_is_never_interpreted_by_a_shell(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    marker = tmp_path / "pwned"
    field = pn.widgets.TextInput(name="--chains", value=f"A; touch {marker}")
    service = _load_cmd_service(backend)(tmp_path / "uploads")

    args = service.build_args({"chains_0": field})
    assert args == ["--chains", "A;", "touch", str(marker)]

    # Run through the real execute() with a harmless executable that echoes its argv.
    echo = tmp_path / "echo_args.py"
    echo.write_text("import sys\nprint(repr(sys.argv[1:]))\n")
    result = service.execute(f"{sys.executable} {echo}", args, tmp_path / "out")
    assert result.returncode == 0
    assert "'A;'" in result.stdout
    assert not marker.exists()


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
@pytest.mark.parametrize(
    "client_name, expected",
    [
        ("../../etc/passwd", "tmp_passwd"),
        ("..\\..\\evil.pdb", "tmp_evil.pdb"),
        ("a b;$(touch x).pdb", "tmp_a_b_touch_x_.pdb"),
        ("..", "tmp_uploaded.data"),
    ],
)
def test_uploaded_file_names_are_sanitized(
    backend: str,
    client_name: str,
    expected: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    upload_dir = tmp_path / "uploads"
    uploaded = pn.widgets.FileInput(name="--input-file", filename=client_name, value=b"x")

    args = _load_cmd_service(backend)(upload_dir).build_args({"input_file_0": uploaded})

    assert args == ["--input-file", str(upload_dir / expected)]
    assert sorted(p.name for p in upload_dir.iterdir()) == [expected]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["uploads"]


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_additional_options_are_split_without_a_shell(backend: str, tmp_path: Path) -> None:
    extra = pn.widgets.TextInput(name="additional_options", value="--alpha 0 'two words' | rm -rf x")

    args = _load_cmd_service(backend)(tmp_path).build_args({"additional_options": extra})

    assert args == ["--alpha", "0", "two words", "|", "rm", "-rf", "x"]


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_no_shell_in_command_service_source(backend: str) -> None:
    source = (PLUGIN_ROOT / "template_files" / backend / "mvp" / "services" / "cmd_service.py").read_text()
    assert "shell=True" not in source


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_build_args_handles_spinbox_and_combobox(backend: str, tmp_path: Path) -> None:
    service = _load_cmd_service(backend)(tmp_path / "uploads")
    widgets = {
        "rounds_0": pn.widgets.IntInput(name="--rounds", value=3),
        "alpha_0": pn.widgets.FloatInput(name="--alpha", value=0.5),
        "mode_0": pn.widgets.Select(name="--mode", options=["fast", "slow"], value="slow"),
    }
    args = service.build_args(widgets)
    assert args == ["--rounds", "3", "--alpha", "0.5", "--mode", "slow"]


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_execute_rejects_unsafe_and_outside_root_output_dir(backend: str, tmp_path: Path) -> None:
    root = tmp_path / "session_root"
    root.mkdir()
    outside = tmp_path / "victim"
    outside.mkdir()
    (outside / "keep.txt").write_text("important", encoding="utf-8")

    service = _load_cmd_service(backend)(tmp_path / "uploads", allowed_output_root=root)
    with pytest.raises(PermissionError):
        service.execute(f"{sys.executable} -c pass", [], outside)
    assert (outside / "keep.txt").read_text(encoding="utf-8") == "important"

    with pytest.raises(PermissionError):
        _load_cmd_service(backend)(tmp_path / "uploads").execute(
            f"{sys.executable} -c pass", [], Path.home()
        )


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_execute_does_not_mutate_process_cwd(backend: str, tmp_path: Path) -> None:
    import os
    run_cwd = tmp_path / "workdir"
    run_cwd.mkdir()
    out_dir = tmp_path / "out"
    before = os.getcwd()
    echo_cwd = tmp_path / "echo_cwd.py"
    echo_cwd.write_text("import os; print(os.getcwd())\n", encoding="utf-8")

    service = _load_cmd_service(backend)(tmp_path / "uploads")
    res = service.execute(f"{sys.executable} {echo_cwd}", [], out_dir, run_cwd=run_cwd)

    assert os.getcwd() == before
    assert res.returncode == 0
    assert Path(res.stdout.strip()).resolve() == run_cwd.resolve()


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_cleanup_removes_owned_upload_dir(backend: str, tmp_path: Path) -> None:
    service = _load_cmd_service(backend)()
    udir = service.upload_dir()
    assert udir.is_dir()
    service.cleanup()
    assert not udir.exists()

    # Caller-provided upload_dir is not deleted by cleanup()
    external = tmp_path / "external_uploads"
    external.mkdir()
    service2 = _load_cmd_service(backend)(upload_dir=external)
    service2.cleanup()
    assert external.is_dir()


def test_web_threejs_post_uses_threejs_viewer(tmp_path: Path) -> None:
    recorder = tmp_path / "post_echo.py"
    recorder.write_text(
        "import sys; from pathlib import Path; "
        "Path(sys.argv[sys.argv.index('-p')+1]).joinpath('args.txt').write_text(' '.join(sys.argv[1:]))\n",
        encoding="utf-8",
    )
    base_dir = tmp_path / "raw"
    base_dir.mkdir()
    post_dir = tmp_path / "post"
    service = _load_cmd_service("web-threejs")(tmp_path / "uploads")
    service.run_post(f"{sys.executable} {recorder}", base_dir, post_dir)
    assert "--viewer threejs" in (post_dir / "args.txt").read_text(encoding="utf-8")


CLEANING_BACKENDS = ["web-ngljs", "web-threejs", "vmd"]


def _previous_run(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "keep.txt").write_text("important", encoding="utf-8")
    (out_dir / "sub").mkdir(exist_ok=True)


@pytest.mark.parametrize("backend", CLEANING_BACKENDS)
def test_failed_backup_keeps_the_files(backend: str, tmp_path: Path, monkeypatch) -> None:
    module = _load_module(backend)
    out_dir = tmp_path / "out"
    _previous_run(out_dir)

    def no_copy(*args, **kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(module.shutil, "copytree", no_copy)
    res = module.CmdService().execute(f"{sys.executable} -c pass", [], out_dir)
    assert res.returncode == 0
    assert (out_dir / "keep.txt").is_file() and (out_dir / "sub").is_dir()


@pytest.mark.parametrize("backend", CLEANING_BACKENDS)
def test_working_directory_is_never_cleaned(backend: str, tmp_path: Path, monkeypatch) -> None:
    module = _load_module(backend)
    work = tmp_path / "work"
    _previous_run(work)
    monkeypatch.chdir(work)
    for out_dir in (work, tmp_path):  # the working directory and one of its parents
        module.CmdService().execute(f"{sys.executable} -c pass", [], out_dir)
        assert (work / "keep.txt").is_file() and (work / "sub").is_dir()
    assert not list(tmp_path.glob("work_v*"))  # no backup either


@pytest.mark.parametrize("backend", CLEANING_BACKENDS)
def test_previous_results_are_backed_up_then_cleaned(backend: str, tmp_path: Path) -> None:
    module = _load_module(backend)
    out_dir = tmp_path / "out"
    _previous_run(out_dir)
    module.CmdService().execute(f"{sys.executable} -c pass", [], out_dir)
    assert not (out_dir / "keep.txt").exists()
    assert (tmp_path / "out_v1" / "keep.txt").is_file()


@pytest.mark.parametrize("backend", CLEANING_BACKENDS)
@pytest.mark.parametrize("unsafe", ["home", "tmp", "/usr"])
def test_unsafe_output_dirs_are_refused(backend: str, unsafe: str) -> None:
    import tempfile
    module = _load_module(backend)
    path = {"home": Path.home(), "tmp": Path(tempfile.gettempdir())}.get(unsafe, Path(unsafe))
    with pytest.raises(PermissionError):
        module.CmdService().execute(f"{sys.executable} -c pass", [], path)


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_output_dir_marked_in_the_spec_is_confined(backend: str, tmp_path: Path, monkeypatch) -> None:
    module = _load_module(backend)
    monkeypatch.setattr(module, "OUTPUT_DIR_KEYS", {"outdir_0"})
    assert module.is_output_dir_key("outdir_0")
    assert module.is_output_dir_key("directory_output_0")  # known names still work
    assert not module.is_output_dir_key("chains_0")

    root = tmp_path / "session_root"
    root.mkdir()
    service = module.CmdService(tmp_path / "uploads", allowed_output_root=root)
    widgets = {"outdir_0": pn.widgets.TextInput(name="--outdir", value=str(root / "run"))}
    assert service.resolve_output_dir(widgets) == root / "run"


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_remote_cli_without_output_option_runs_in_the_session_root(backend: str, tmp_path: Path) -> None:
    writer = tmp_path / "writer.py"
    writer.write_text("open('result.txt', 'w').write('ok')\n", encoding="utf-8")
    root = tmp_path / "session_root"
    root.mkdir()
    service = _load_cmd_service(backend)(tmp_path / "uploads", allowed_output_root=root)
    run = service.run_main_and_maybe_post(f"{sys.executable} {writer}", {}, None)
    assert run["result"].returncode == 0, run["result"].stderr
    assert Path(run["output_dir"]).resolve() == (root / "run").resolve()
    assert (root / "run" / "result.txt").read_text(encoding="utf-8") == "ok"


@pytest.mark.parametrize("backend", ["web-ngljs", "web-threejs"])
def test_session_cleanup_is_registered_with_panel(backend: str) -> None:
    source = (PLUGIN_ROOT / "template_files" / backend / "gui.py").read_text(encoding="utf-8")
    assert hasattr(pn.state, "on_session_destroyed")
    assert "pn.state.on_session_destroyed(" in source
    assert "_safe_clean_dir" not in source  # the plugin folder is never emptied
