import panel as pn
import os
from pathlib import Path
import shutil
import time

from mvp.config import AppConfig
from mvp.services.file_service import FileService
from mvp.services.viewer_service import ViewerService
from mvp.services.notify_service import NotifyService
from mvp.presenter import Presenter
from mvp.services.output_service import OutputService
from mvp.services.cmd_service import CmdService
from mvp.services.server_manager import AppServerManager
from mvp.ui.widget_builders import WidgetBuilder
from mvp.ui.preview_modal import PreviewModal


pn.extension('tabulator', 'plotly')

# Minimal CSS so tooltips are not clipped and icon has pointer
pn.config.raw_css = ["""
.bk-tabulator .tabulator-cell { overflow: visible !important; }
.sbl-row-tip { cursor: help; color: #1f77b4; font-weight: 600; margin-right: 4px; }
"""]


class SBLApp:
    def __init__(self):
        # Config and services
        self._config = AppConfig.discover(Path(__file__).resolve().parent)
        self._files = FileService()
        self._viewer = ViewerService(self._files)
        self._notify = NotifyService()
        self._outputs = OutputService()
        self._cmds = CmdService()
        self._server_manager = AppServerManager(root_dir=self._config.root_dir, port=self._config.server_port)

        # Actual NGL viewer HTTP server port (may differ from preferred
        # config.server_port if that port is already in use).
        self._viewer_port = None

        # UI state holders
        self._created_widgets = {}
        self._output_widgets = {}
        self._placement = {}
        self._gspec = None
        self._ngl_iframe = None
        self._ngl_iframe_url = None

        # Presenter with view adapter
        self._presenter = Presenter(config=self._config, files=self._files, viewer=self._viewer, notify=self._notify, view=self._ViewAdapter(self))

        # Reusable modal
        self._preview_modal = PreviewModal()

    class _ViewAdapter:
        def __init__(self, app: "SBLApp"):
            self._app = app

        def reload_viewer(self, view_name=None):
            try:
                self._app._reload_viewer(view_name=view_name)
            except Exception:
                pass

        def refresh_outputs(self, post_dir: Path):
            try:
                self._app._refresh_output_panel(str(post_dir))
            except Exception:
                pass

    # --- lifecycle ---
    def _prepare_session_viewer(self) -> None:
        """Create a per-session viewer directory with symlinked static assets.

        This ensures each Panel session gets its own isolated viewer directory
        so that result files (JSON, PDB) from concurrent sessions do not
        interfere with each other.
        """
        vd = self._config.viewer_dir
        vd.mkdir(parents=True, exist_ok=True)
        assets_src = self._config.ngl_assets_dir
        if not assets_src.exists():
            print(f'Warning: NGL assets directory not found at {assets_src}')
            return
        for item in assets_src.iterdir():
            target = vd / item.name
            if target.exists():
                continue
            try:
                target.symlink_to(item.resolve())
            except OSError:
                # Symlinks may fail on some systems; fall back to copy
                if item.is_dir():
                    shutil.copytree(item, target)
                else:
                    shutil.copy2(item, target)

    def start_server(self):
        # Prepare isolated session viewer directory
        self._prepare_session_viewer()
        # Start the lightweight HTTP server that serves the NGL viewer
        # assets, choosing a free port so multiple apps can run
        # concurrently without conflicts.
        self._server_manager.start()
        self._viewer_port = self._server_manager.port
        if self._viewer_port is not None:
            url_path = self._config.viewer_url_path
            print(
                f'Starting NGL viewer server at http://localhost:{self._viewer_port}/{url_path}/index.html (cwd={self._config.root_dir})'
            )
            print(
                f'NGL viewer server started at http://localhost:{self._viewer_port}/{url_path}/index.html'
            )

    def cleanup(self):
        """Remove the per-session viewer directory and stop the server."""
        try:
            script_dir = str(self._config.root_dir)
            self._safe_clean_dir(script_dir)
            # Remove the entire per-session viewer directory
            viewer_dir = self._config.viewer_dir
            if viewer_dir.exists():
                shutil.rmtree(viewer_dir, ignore_errors=True)
        except Exception:
            pass
        try:
            # Stop server if running
            self._server_manager.stop()
        except Exception:
            pass

    @staticmethod
    def _safe_clean_dir(dir_path, exts=(".pdb", ".json", ".txt")):
        try:
            if not dir_path:
                return
            dir_path = os.path.abspath(dir_path)
            if not os.path.isdir(dir_path):
                return
            exts_lower = {e.lower() for e in exts}
            for name in os.listdir(dir_path):
                f = os.path.join(dir_path, name)
                try:
                    if os.path.isfile(f) and os.path.splitext(name)[1].lower() in exts_lower:
                        os.remove(f)
                except Exception:
                    # Best-effort cleanup
                    pass
        except Exception:
            pass

    # --- UI assembly ---
    def build(self) -> pn.viewable.Viewable:
        # Ensure server is started
        self.start_server()

        # Build widgets via WidgetBuilder class
        builder = WidgetBuilder()
        self._created_widgets, input_panel = builder.build_input_widgets()
        self._output_widgets, self._placement = builder.build_output_widgets()
        self._gspec, self._ngl_iframe, self._ngl_iframe_url = builder.assemble_layout(
            input_panel,
            self._output_widgets,
            self._placement,
            self._viewer_port or self._config.server_port,
            self._config.viewer_url_path,
        )

        # Attach callbacks
        for k, btn in self._created_widgets.items():
            if k.startswith('load_btn_'):
                base = k.replace('load_btn_', '')
                btn.on_click(lambda ev, b=base: self._load_file_to_viewer(b))

        if 'run_btn' in self._created_widgets:
            self._created_widgets['run_btn'].on_click(self._run_command)
        if 'update_btn' in self._created_widgets:
            self._created_widgets['update_btn'].on_click(self._update_analysis)

        return pn.Row(self._gspec, self._ngl_iframe)

    # --- actions ---
    def _reload_viewer(self, event=None, view_name=None):
        ts = int(time.time())
        url = f"{self._ngl_iframe_url}?reload={ts}"
        if view_name:
            url += f"&view={view_name}?t={ts}"
        self._ngl_iframe.object = (
            f'<iframe id="ngl_frame" src="{url}" width="800" height="600"></iframe>'
        )

    def _run_command(self, event=None):
        try:
            run_info = self._cmds.run_main_and_maybe_post(
                self._config.exe_name, self._created_widgets, self._config.post_script
            )
            result = run_info['result']
            post_dir = run_info['post_dir']

            print('Executing completed. Return code:', result.returncode)
            if result.returncode == 0:
                print('Execution completed successfully')
                if post_dir and os.path.isdir(post_dir):
                    try:
                        self._presenter.on_post_complete(Path(post_dir))
                    except Exception as e:
                        self._notify.show('error', f'Post-complete handling failed: {e}', duration=0)
                    if not os.listdir(post_dir):
                        self._notify.show('warning', 'Post-analysis directory is empty; check the command output in terminal.', duration=0)
            else:
                self._notify.show('error', f'Command failed: {result.stderr}', duration=0)
        except Exception as e:
            self._notify.show('error', f'Execution failed: {e}', duration=0)

    def _refresh_output_panel(self, post_dir):
        self._outputs.refresh(self._output_widgets, Path(post_dir))

    def _update_analysis(self, event=None):
        print('Running update analysis...')
        try:
            if not self._config.post_script:
                self._notify.show('warning', 'No post-analysis script is configured.', duration=3000)
                return
            upd = self._cmds.run_update(self._config.post_script, self._created_widgets)
            result = upd['result']
            post_dir = upd['post_dir']
            if result.returncode == 0:
                print('Update analysis completed successfully')
                self._presenter.on_post_complete(Path(post_dir))
                self._notify.show('success', 'Update analysis completed successfully!', duration=3000)
            else:
                self._notify.show('error', f'Update analysis failed: {result.stderr}', duration=5000)
        except Exception as e:
            self._notify.show('error', f'Error running update analysis: {e}', duration=5000)

    # --- util ---
    def _load_file_to_viewer(self, var_base):
        try:
            candidates = [
                (k, w)
                for k, w in self._created_widgets.items()
                if (k.startswith(var_base) or k == var_base)
                and isinstance(w, (pn.widgets.TextInput, pn.widgets.FileInput))
            ]
            if not candidates:
                self._notify.show('warning', f'No input widget found for {var_base}', 4000)
                return
            key, widget = candidates[0]
            viewer_dir = Path(self._config.viewer_dir)
            viewer_dir.mkdir(parents=True, exist_ok=True)
            if isinstance(widget, pn.widgets.FileInput):
                if not widget.value:
                    self._notify.show('warning', 'No file uploaded.', 3000)
                    return
                fname = widget.filename or 'uploaded.data'
                file_path = viewer_dir / fname
                with open(file_path, 'wb') as f:
                    f.write(widget.value)
            else:
                candidate = widget.value.strip()
                if not candidate:
                    self._notify.show('warning', 'Empty path.', 3000)
                    return
                if not os.path.exists(candidate):
                    self._notify.show('error', f'Path not found: {candidate}', 6000)
                    return
                fname = os.path.basename(candidate)
                file_path = viewer_dir / fname
                if os.path.abspath(candidate) != os.path.abspath(str(file_path)):
                    try:
                        shutil.copy2(candidate, str(file_path))
                    except Exception as e:
                        self._notify.show('error', f'Copy failed: {e}', 6000)
                        return
            ext = os.path.splitext(file_path)[1].lower()
            if ext in ('.pdb', '.cif', '.mmcif'):
                try:
                    pdb_basename = os.path.basename(str(file_path))
                    payload = {
                        "cylinders": [],
                        "structures": [
                            {
                                "file": pdb_basename,
                                "rep": "cartoon",
                                "selection": "protein",
                                "opacity": 0.8,
                            }
                        ],
                    }
                    # Clean previous ad-hoc JSONs to avoid stale views
                    try:
                        for old in viewer_dir.glob('*.json'):
                            try:
                                old.unlink()
                            except Exception:
                                pass
                    except Exception:
                        pass
                    json_path = viewer_dir / '1.json'
                    json_path.write_text(__import__('json').dumps(payload, indent=2), encoding='utf-8')
                    self._notify.show('success', f'Viewer updated with {pdb_basename}', 4000)
                except Exception as e:
                    self._notify.show('warning', f'Failed to stage viewer JSON: {e}', 6000)
                # Reload viewer iframe
                try:
                    self._reload_viewer()
                except Exception:
                    pass
            else:
                self._notify.show('error', f'Unsupported file type: {ext}', 6000)
        except Exception as e:
            self._notify.show('error', f'Load failed: {e}', 6000)


_app = SBLApp()
_view = _app.build()
_view.servable()

# Ensure cleanup runs when the server/session ends so *.pdb/*.json are removed
try:
    import atexit
    atexit.register(_app.cleanup)
    # Also clean up when the Panel session is destroyed (e.g., browser tab closed)
    pn.state.on_session_destroy(lambda session_context=None: _app.cleanup())
except Exception:
    pass
