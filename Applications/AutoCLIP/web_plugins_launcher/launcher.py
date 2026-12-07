import os
import secrets
import sys
import signal
import socket
import subprocess
import threading
import time
import uuid
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

from contextlib import asynccontextmanager

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import HTMLResponse, FileResponse, JSONResponse, RedirectResponse
from fastapi.staticfiles import StaticFiles
from jinja2 import Environment, FileSystemLoader, select_autoescape

from port_registry import PortRegistry
from nginx_map_manager import sync_map_and_reload

ROOT = Path(__file__).resolve().parent

# ── Mode detection ──────────────────────────────────────────────────────
# local  – single-user desktop; no Nginx, direct Panel URLs, port 8700
# remote – production server behind Nginx reverse-proxy, port 9000
#
# Explicit: SBL_SERVER_MODE=local|remote   or   --mode on the CLI
# Auto:     "remote" when SBL_PUBLIC_HOST is set, "local" otherwise.
_server_mode_env = os.environ.get("SBL_SERVER_MODE", "").lower()
if _server_mode_env == "remote":
    LOCAL_MODE = False
elif _server_mode_env == "local":
    LOCAL_MODE = True
else:
    LOCAL_MODE = "SBL_PUBLIC_HOST" not in os.environ

# Optional plugin roots (":"-separated), e.g.:
# SBL_WEB_PLUGINS_DIRS="/srv/sbl/sblwebplugins:/opt/sbl/web_plugins"
PLUGIN_DIRS_ENV: str = os.environ.get("SBL_WEB_PLUGINS_DIRS", "")

# Public hostname that Nginx presents to browsers.  Panel needs this in
# ``--allow-websocket-origin`` so that WebSocket upgrade requests coming
# from the reverse-proxy are accepted.  In local mode the origin is the
# browser address itself (localhost / 127.0.0.1).
if LOCAL_MODE:
    PUBLIC_HOST: str = "localhost"
else:
    PUBLIC_HOST: str = os.environ.get("SBL_PUBLIC_HOST", "sbl.inria.fr")

# Set to "1" / "true" to append ``--dev`` to ``panel serve`` (live-reload).
_DEV_MODE: bool = os.environ.get("SBL_DEV_MODE", "").lower() in ("1", "true", "yes")

# Feedback form URL displayed in the launcher header and footer (override or set empty to hide).
DEFAULT_FEEDBACK_URL: str = (
    "https://docs.google.com/forms/d/e/"
    "1FAIpQLSeNigPiM0wVZPTPfTu8KsqyLUmVrMveBC5kPE4XnYB7-7PLxw/viewform"
    "?usp=pp_url&entry.1317867106=Web+%28sbl-web-plugins-launcher+%2F+Panel%29"
)
FEEDBACK_URL: str = os.environ.get("SBL_FEEDBACK_URL", DEFAULT_FEEDBACK_URL).strip()

# Jinja2 environment
jinja_env = Environment(
    loader=FileSystemLoader(str(ROOT / "templates")),
    autoescape=select_autoescape(["html", "xml"]),
)


@asynccontextmanager
async def lifespan(app: FastAPI):
    # Startup: reap any stale port allocations left by a previous crash
    if not LOCAL_MODE:
        PORT_REGISTRY.snapshot()  # triggers reap of dead PIDs as a side-effect
        # Write the Nginx map to reflect whatever survived the reap
        sync_map_and_reload(PORT_REGISTRY)
    try:
        yield
    finally:
        # Shutdown cleanup: terminate all running plugin processes and
        # release their ports from the registry.
        with LOCK:
            for pid, pp in list(RUNNING.items()):
                _kill_process_tree(pp.process)
                if not LOCAL_MODE:
                    PORT_REGISTRY.release(pp.port)
            RUNNING.clear()
            RUNNING_BY_PLUGIN.clear()
        if not LOCAL_MODE:
            # Write an empty map so Nginx stops routing to dead upstreams
            sync_map_and_reload(PORT_REGISTRY)


# The reverse proxy (Nginx) strips the /plugins/ prefix before forwarding.
# Setting root_path ensures url_for() generates correct public URLs.
# In local mode there is no prefix.
if LOCAL_MODE:
    ROOT_PATH: str = os.environ.get("SBL_ROOT_PATH", "")
else:
    ROOT_PATH: str = os.environ.get("SBL_ROOT_PATH", "/plugins")

app = FastAPI(title="SBL Plugins Launcher", lifespan=lifespan, root_path=ROOT_PATH)

# ── Token authentication (local mode only) ──────────────────────────────
# In local mode, a random token protects all endpoints so that other users
# on the same machine cannot access the dashboard or plugin servers.
# The token is generated at startup (see __main__) and passed via env var.
# The Jupyter Notebook project uses the same pattern.
AUTH_TOKEN: str = os.environ.get("SBL_AUTH_TOKEN", "")
_AUTH_MODULE_PATH: str = str(ROOT / "panel_auth.py")

if LOCAL_MODE and AUTH_TOKEN:
    @app.middleware("http")
    async def token_auth(request: Request, call_next):
        # Allow healthz without auth (for monitoring scripts)
        if request.url.path == "/healthz":
            return await call_next(request)

        expected = AUTH_TOKEN
        # Check query param first (initial visit), then cookie
        token = request.query_params.get("token") or request.cookies.get("sbl_token")

        if not token or not secrets.compare_digest(token, expected):
            return JSONResponse({"error": "unauthorized – pass ?token=<token>"}, status_code=403)

        response = await call_next(request)

        # If token was in query param, set a cookie so subsequent requests
        # (fetch calls, static assets) don't need the param.  The cookie is
        # SameSite=Strict and HttpOnly to limit exposure.
        if request.query_params.get("token"):
            response.set_cookie(
                "sbl_token", expected,
                httponly=True,
                samesite="strict",
                path="/",
            )
        return response

# Serve static files
app.mount("/static", StaticFiles(directory=str(ROOT / "static")), name="static")

# In local mode, serve NGL session files directly (Nginx does this in remote mode).
if LOCAL_MODE:
    _ngl_dir = Path(
        os.environ.get("SBL_VIEWER_SESSION_ROOT", str(Path.home() / ".sbl" / "web_plugins_launcher" / "ngl"))
    )
    _ngl_dir.mkdir(parents=True, exist_ok=True)
    app.mount("/ngl", StaticFiles(directory=str(_ngl_dir), follow_symlink=True), name="ngl")


# Plugin metadata: display name, description message, and display order
PLUGIN_METADATA: Dict[str, Dict[str, str]] = {
    "sbl_alphafold_dbrun": {
        "display_name": "AlphaFold analysis",
        "message": "Characterizes the fragmentation of AlphaFold predictions",
        "order": 1,
    },
    "sbl_bif_chainsW_atomic": {
        "display_name": "Interface finder",
        "message": "Analyzes interfaces and interactions within macromolecular complexes",
        "order": 2,
    },
    "sbl_intervor_ABW_atomic": {
        "display_name": "Interface modeler",
        "message": "Detects pairs of interface particles, either between partners in a complex or via mediators (e.g., interfacial water molecules)",
        "order": 3,
    },
    "sbl_misa": {
        "display_name": "Interface comparator",
        "message": "Combines MSA with interface models to yield Multiple Interface String Alignments (MISA) that encode properties of amino acids at protein–protein interfaces",
        "order": 4,
    },
    "sbl_kpax": {
        "display_name": "Kpax aligner",
        "message": "Provides a generic implementation of the Kpax algorithm, a reference structural aligner",
        "order": 5,
    },
    "sbl_spectraldom": {
        "display_name": "Spectral domain finder",
        "message": "Identifies structural domains by maximizing intra-domain and minimizing inter-domain interactions",
        "order": 6,
    },
    "sbl_vorlume_pdb": {
        "display_name": "Vorlume",
        "message": "Computes molecular surfaces, volumes, and packing properties",
        "order": 7,
    },
    "sbl_tripeptide_loop_closure": {
        "display_name": "Tripeptide loop closure",
        "message": "Generates tripeptide segments using Tripeptide Loop Closure (TLC)",
        "order": 8,
    },
    "sbl_alpha_complex_of_molecular_model": {
        "display_name": "Alpha complex",
        "message": "Calculates the alpha complex of a molecule",
        "order": 9,
    },
}


def _find_sbl_root() -> Optional[Path]:
    """Try to locate the SBL source root directory.

    Detection order:
    1. ``SBL_DIR`` environment variable (also used by CMake).
    2. Walk up from the launcher's own directory – the launcher lives at
       ``<SBL_ROOT>/Applications/AutoCLIP/web_plugins_launcher/``
       when run from the source tree.
    """
    env_root = os.environ.get("SBL_DIR")
    if env_root:
        p = Path(env_root).expanduser().resolve()
        if (p / "Applications").is_dir() and (p / "Core").is_dir():
            return p

    # Heuristic: ROOT is web_plugins_launcher/, three levels up is SBL root.
    candidate = ROOT.parent.parent.parent
    if (candidate / "Applications").is_dir() and (candidate / "Core").is_dir():
        return candidate

    return None


# Cached SBL source root (may be None when running from an installed copy
# without access to the source tree).
_SBL_ROOT: Optional[Path] = _find_sbl_root()


def _find_source_logo(plugin_name: str) -> Optional[Path]:
    """Look up the logo file for *plugin_name* from the SBL source tree.

    Logo location convention:
      <SBL_ROOT>/<source_type>/<folder>/doc/SBL/<folder>/fig/<folder>_logo.{svg,png,jpg}

    Preference order: svg > png > jpg (SVG scales best for UI icons).
    """
    if _SBL_ROOT is None:
        return None
    meta = PLUGIN_METADATA.get(plugin_name)
    if not meta:
        return None
    src_type = meta.get("source_type")
    src_folder = meta.get("source_folder")
    if not src_type or not src_folder:
        return None

    fig_dir = _SBL_ROOT / src_type / src_folder / "doc" / "SBL" / src_folder / "fig"
    if not fig_dir.is_dir():
        return None

    for ext in ("svg", "png", "jpg", "jpeg"):
        candidate = fig_dir / f"{src_folder}_logo.{ext}"
        if candidate.exists():
            return candidate
    return None


@dataclass
class PluginInfo:
    name: str  # folder name (used as key)
    display_name: str  # human-readable name shown in UI
    message: str  # description/instruction message
    path: Path
    icon: Optional[Path]
    order: int  # display order


@dataclass
class PluginProcess:
    id: str
    name: str
    port: int
    process: subprocess.Popen
    started_at: datetime
    cwd: Path


RUNNING: Dict[str, PluginProcess] = {}
RUNNING_BY_PLUGIN: Dict[str, str] = {}
LOCK = threading.Lock()

# Fixed-range port pool (default 9100-9199) backed by a JSON registry file.
# Replaces the old OS-assigned ephemeral ports so that Nginx reverse-proxy
# rules can use predictable upstream addresses.
# In local mode use a user-writable directory instead of /var/lib/...
if LOCAL_MODE:
    _registry_dir = Path(
        os.environ.get("SBL_PORT_REGISTRY_DIR", str(Path.home() / ".sbl" / "web_plugins_launcher"))
    )
else:
    _registry_dir = Path(
        os.environ.get("SBL_PORT_REGISTRY_DIR", "/var/lib/sblwebplugins")
    )
PORT_REGISTRY = PortRegistry(registry_dir=_registry_dir)


def _plugin_search_roots() -> List[Path]:
    roots: List[Path] = [ROOT]

    if PLUGIN_DIRS_ENV.strip():
        for raw in PLUGIN_DIRS_ENV.split(":"):
            candidate = raw.strip()
            if candidate:
                roots.append(Path(candidate).expanduser())
    else:
        # Default install location used by SBL_InstallWebPlugins.cmake
        roots.append(Path.home() / "sblwebplugins")

    resolved: List[Path] = []
    seen: set[str] = set()
    for root in roots:
        resolved_root = root.resolve()
        key = str(resolved_root)
        if key in seen or not resolved_root.exists() or not resolved_root.is_dir():
            continue
        seen.add(key)
        resolved.append(resolved_root)
    return resolved


def find_plugins() -> List[PluginInfo]:
    plugins_by_name: Dict[str, PluginInfo] = {}
    for root in _plugin_search_roots():
        for entry in root.iterdir():
            if not entry.is_dir():
                continue
            # Skip typical non-plugin folders
            if entry.name.startswith(".") or entry.name in {"templates", "static", "__pycache__", "nginx", "systemd"}:
                continue
            gui_file = entry / "gui.py"
            if not gui_file.exists():
                continue
            # Keep first occurrence for each plugin name
            if entry.name in plugins_by_name:
                continue
            # Look for optional icon files in the plugin folder first,
            # then fall back to the source-tree logo.
            icon = None
            for icon_name in ("icon.svg", "icon.png", "icon.jpg", "icon.jpeg"):
                candidate = entry / icon_name
                if candidate.exists():
                    icon = candidate
                    break
            if icon is None:
                # Try logo file from the SBL source tree
                icon = _find_source_logo(entry.name)
            # Get metadata from config, or use defaults
            meta = PLUGIN_METADATA.get(entry.name, {})
            display_name = meta.get("display_name", entry.name)
            message = meta.get("message", "")
            order = meta.get("order", 999)  # unlisted plugins go to end
            plugins_by_name[entry.name] = PluginInfo(
                name=entry.name,
                display_name=display_name,
                message=message,
                path=entry,
                icon=icon,
                order=order,
            )
    plugins = list(plugins_by_name.values())
    # Sort by configured order, then alphabetically by display_name
    plugins.sort(key=lambda p: (p.order, p.display_name.lower()))
    return plugins


def _find_free_port() -> int:
    """Ask the OS for a free ephemeral port on the loopback interface."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _start_panel_process(plugin: PluginInfo) -> PluginProcess:
    if LOCAL_MODE:
        # In local mode, let the OS assign a free port to avoid collisions
        # with other users on shared machines.
        port = _find_free_port()
    else:
        # In remote mode, pre-allocate from the fixed pool so that Nginx
        # reverse-proxy rules get predictable upstream addresses.
        port = PORT_REGISTRY.allocate(plugin.name, pid=0)

    cmd = [
        "panel",
        "serve",
        "gui.py",
        "--port", str(port),
        "--address", "127.0.0.1",
        "--num-procs", "1",
    ]
    if LOCAL_MODE:
        # In local mode the browser connects directly to each Panel server,
        # so accept WebSocket origins from both localhost and 127.0.0.1.
        cmd.extend(["--allow-websocket-origin", f"localhost:{port}"])
        cmd.extend(["--allow-websocket-origin", f"127.0.0.1:{port}"])
        # Token auth: use the Bokeh --auth-module hook to validate the
        # SBL_AUTH_TOKEN on the initial session request.
        if AUTH_TOKEN:
            cmd.extend(["--auth-module", _AUTH_MODULE_PATH])
    else:
        cmd.extend(["--allow-websocket-origin", PUBLIC_HOST])
        # Tell Panel about the reverse-proxy prefix so it generates correct
        # browser-side URLs (static resources, WebSocket, etc.) and scopes
        # session cookies to the plugin's own path.  Without this, every
        # plugin produces the same paths (/gui, /static/…, /gui/ws) and
        # cookies at "/", causing cross-plugin and cross-user collisions.
        cmd.extend(["--prefix", f"/plugins/app/{plugin.name}"])
    if _DEV_MODE:
        cmd.insert(3, "--dev")  # right after gui.py
    print(f"[launcher] Starting {plugin.name} on port {port}: {' '.join(cmd)}")
    preexec = os.setsid if hasattr(os, "setsid") else None

    # Build subprocess environment.  In local mode, tell each plugin where
    # the NGL session root is and what URL base the launcher serves it on.
    child_env = os.environ.copy()
    if LOCAL_MODE:
        child_env.setdefault("SBL_SERVER_MODE", "local")
        # Pass the auth token so the panel_auth.py module can validate it.
        if AUTH_TOKEN:
            child_env["SBL_AUTH_TOKEN"] = AUTH_TOKEN
        child_env.setdefault(
            "SBL_VIEWER_SESSION_ROOT",
            str(Path.home() / ".sbl" / "web_plugins_launcher" / "ngl"),
        )
        # Absolute URL so the iframe inside the Panel tab resolves to the
        # launcher's NGL static-file mount, not the Panel server itself.
        child_env.setdefault(
            "SBL_VIEWER_PUBLIC_BASE_URL",
            f"{LAUNCHER_ORIGIN}/ngl",
        )

    try:
        proc = subprocess.Popen(
            cmd,
            cwd=str(plugin.path),
            preexec_fn=preexec,
            env=child_env,
        )
    except Exception:
        # If spawn fails, release the port immediately (remote mode only)
        if not LOCAL_MODE:
            PORT_REGISTRY.release(port)
        raise

    if not LOCAL_MODE:
        # Patch the real PID into the existing allocation (atomic, no race)
        PORT_REGISTRY.update_pid(port, proc.pid)

    pp = PluginProcess(
        id=str(uuid.uuid4()),
        name=plugin.name,
        port=port,
        process=proc,
        started_at=datetime.utcnow(),
        cwd=plugin.path,
    )
    return pp


def _kill_process_tree(proc: subprocess.Popen, timeout: float = 5.0) -> None:
    if proc.poll() is not None:
        return
    try:
        # Kill the whole process group if possible
        if hasattr(os, "getpgid"):
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        else:
            proc.terminate()
    except ProcessLookupError:
        return
    # Wait a bit
    t0 = time.time()
    while proc.poll() is None and time.time() - t0 < timeout:
        time.sleep(0.1)
    if proc.poll() is None:
        try:
            if hasattr(os, "getpgid"):
                os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
            else:
                proc.kill()
        except ProcessLookupError:
            pass


@app.get("/", response_class=HTMLResponse)
async def index(request: Request):
    plugins = find_plugins()
    tmpl = jinja_env.get_template("index.html")
    return HTMLResponse(
        tmpl.render(
            request=request,
            plugins=plugins,
            running_by_plugin=RUNNING_BY_PLUGIN,
            title="SBL Plugins Launcher",
            feedback_url=FEEDBACK_URL,
        )
    )


@app.get("/plugin-icon/{name}")
async def plugin_icon(name: str):
    for p in find_plugins():
        if p.name == name and p.icon and p.icon.exists():
            return FileResponse(str(p.icon))
    # Fallback default icon
    default_icon = ROOT / "static" / "default-plugin.svg"
    if default_icon.exists():
        return FileResponse(str(default_icon))
    raise HTTPException(status_code=404, detail="Icon not found")


@app.post("/api/start")
async def api_start(name: str):
    plugins = {p.name: p for p in find_plugins()}
    if name not in plugins:
        raise HTTPException(status_code=404, detail=f"Plugin '{name}' not found")
    with LOCK:
        # Reuse if running
        if name in RUNNING_BY_PLUGIN:
            pid = RUNNING_BY_PLUGIN[name]
            pp = RUNNING.get(pid)
            if pp and pp.process.poll() is None:
                if LOCAL_MODE:
                    reuse_url = f"http://127.0.0.1:{pp.port}/gui"
                    if AUTH_TOKEN:
                        reuse_url += f"?token={AUTH_TOKEN}"
                else:
                    reuse_url = f"/plugins/app/{pp.name}/"
                return JSONResponse({
                    "id": pp.id,
                    "url": reuse_url,
                    "port": pp.port,
                    "name": pp.name,
                    "already_running": True,
                })
            # Clean stale mapping
            RUNNING_BY_PLUGIN.pop(name, None)
        # Start new process
        pp = _start_panel_process(plugins[name])
        RUNNING[pp.id] = pp
        RUNNING_BY_PLUGIN[name] = pp.id
    if not LOCAL_MODE:
        # Update Nginx map so it can route to the new upstream
        sync_map_and_reload(PORT_REGISTRY)
    # Wait briefly for server to start listening
    deadline = time.time() + 8.0
    while time.time() < deadline:
        with socket.socket() as s:
            try:
                s.settimeout(0.2)
                s.connect(("127.0.0.1", pp.port))
                break
            except OSError:
                time.sleep(0.2)
    if LOCAL_MODE:
        plugin_url = f"http://127.0.0.1:{pp.port}/gui"
        if AUTH_TOKEN:
            plugin_url += f"?token={AUTH_TOKEN}"
    else:
        plugin_url = f"/plugins/app/{pp.name}/"
    return JSONResponse({
        "id": pp.id,
        "url": plugin_url,
        "port": pp.port,
        "name": pp.name,
        "already_running": False,
    })


@app.post("/api/stop")
async def api_stop(id: Optional[str] = None, name: Optional[str] = None):
    with LOCK:
        target_id = id
        if not target_id and name:
            target_id = RUNNING_BY_PLUGIN.get(name)
        if not target_id or target_id not in RUNNING:
            return JSONResponse({"stopped": False, "reason": "not-running"})
        pp = RUNNING.pop(target_id)
        RUNNING_BY_PLUGIN.pop(pp.name, None)
    _kill_process_tree(pp.process)
    if not LOCAL_MODE:
        PORT_REGISTRY.release(pp.port)
        # Update Nginx map so it stops routing to the now-dead upstream
        sync_map_and_reload(PORT_REGISTRY)
    return JSONResponse({"stopped": True, "name": pp.name, "port_released": pp.port})


@app.get("/healthz")
async def healthz():
    return {"ok": True, "running": len(RUNNING)}


@app.get("/api/ports")
async def api_ports():
    """Return the current port-pool state (useful for debugging / monitoring)."""
    snap = PORT_REGISTRY.snapshot()
    return JSONResponse({
        "range": [PORT_REGISTRY._port_start, PORT_REGISTRY._port_end],
        "allocated": len(snap),
        "available": (PORT_REGISTRY._port_end - PORT_REGISTRY._port_start + 1) - len(snap),
        "entries": {
            port: {
                "plugin_name": alloc.plugin_name,
                "pid": alloc.pid,
                "allocated_at": alloc.allocated_at,
            }
            for port, alloc in sorted(snap.items())
        },
    })


_DEFAULT_PORT_FALLBACK = "8700" if LOCAL_MODE else "9000"
DEFAULT_PORT = int(os.environ.get("SBL_LAUNCHER_PORT", _DEFAULT_PORT_FALLBACK))

# In local mode, the absolute origin (scheme + host + port) of the launcher,
# used to build NGL viewer URLs that the browser can resolve from any Panel
# server tab.  Set via env-var by ``__main__`` after resolving the actual port.
_LAUNCHER_HOST = os.environ.get("SBL_LAUNCHER_HOST", "127.0.0.1")
LAUNCHER_ORIGIN: str = os.environ.get(
    "SBL_LAUNCHER_ORIGIN",
    f"http://{_LAUNCHER_HOST}:{DEFAULT_PORT}",
)


def _find_launcher_port(preferred: int = DEFAULT_PORT) -> int:
    """Return *preferred* if it is free, otherwise pick a random free port."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        try:
            s.bind(("127.0.0.1", preferred))
            # Port is available – return it.
            return preferred
        except OSError:
            pass
    # Preferred port is busy – let the OS choose one.
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


if __name__ == "__main__":
    import argparse

    # Allow running via `python launcher.py` for convenience
    try:
        import uvicorn  # type: ignore
    except Exception:
        print("Please install uvicorn: pip install uvicorn[standard]", file=sys.stderr)
        sys.exit(1)

    parser = argparse.ArgumentParser(description="SBL Plugins Launcher")
    parser.add_argument(
        "--port", "-p",
        type=int,
        default=DEFAULT_PORT,
        help=(
            f"Port to listen on (default: {DEFAULT_PORT}). "
            "Can also be set via SBL_LAUNCHER_PORT env var. "
            "If the chosen port is already in use, a free port is selected automatically."
        ),
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="Host/IP to bind to (default: 127.0.0.1)",
    )
    parser.add_argument(
        "--mode",
        choices=["local", "remote"],
        default=None,
        help=(
            "Operating mode. 'local' (default) for single-user desktop use "
            "(no Nginx, direct Panel URLs, port 8700). "
            "'remote' for production behind Nginx reverse-proxy (port 9000). "
            "Can also be set via the SBL_SERVER_MODE env var."
        ),
    )
    args = parser.parse_args()

    # CLI --mode overrides module-level detection (for this process only).
    if args.mode is not None and (args.mode == "local") != LOCAL_MODE:
        print(
            f"Note: --mode {args.mode} overrides auto-detected mode "
            f"({'local' if LOCAL_MODE else 'remote'}). "
            "Restart required for mode change to take full effect.",
            file=sys.stderr,
        )
        os.environ["SBL_SERVER_MODE"] = args.mode

    mode_label = "local" if LOCAL_MODE else "remote"

    port = _find_launcher_port(args.port)
    if port != args.port:
        print(
            f"Port {args.port} is already in use – launching on port {port} instead.",
            file=sys.stderr,
        )

    # Publish the actual launcher origin so that the module (re-imported by
    # uvicorn --reload) and child Panel processes can build absolute NGL URLs.
    actual_origin = f"http://{args.host}:{port}"
    os.environ["SBL_LAUNCHER_ORIGIN"] = actual_origin
    os.environ["SBL_LAUNCHER_PORT"] = str(port)
    os.environ["SBL_LAUNCHER_HOST"] = args.host

    # ── Token generation (local mode) ────────────────────────────────────
    # Generate a random token so other local users cannot access this
    # launcher or its plugin servers.  The token is passed to child Panel
    # processes via the SBL_AUTH_TOKEN env var and validated by panel_auth.py.
    if LOCAL_MODE:
        token = os.environ.get("SBL_AUTH_TOKEN") or secrets.token_hex(32)
        os.environ["SBL_AUTH_TOKEN"] = token
        # Write token to a file readable only by the current user.
        token_file = Path.home() / ".sbl" / "web_plugins_launcher" / "token"
        token_file.parent.mkdir(parents=True, exist_ok=True)
        token_file.write_text(token + "\n")
        os.chmod(str(token_file), 0o600)
        startup_url = f"http://{args.host}:{port}/?token={token}"
    else:
        startup_url = f"http://{args.host}:{port}"

    print(f"Starting SBL Plugins Launcher at {startup_url}  [mode={mode_label}]")
    uvicorn.run("launcher:app", host=args.host, port=port, reload=True, root_path=ROOT_PATH)
