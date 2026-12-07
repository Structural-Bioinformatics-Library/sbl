#!/usr/bin/env bash
###############################################################################
# Shared SBL GUI Code Generation Script
#
# Generates Tkinter, PyQt6 and/or Panel GUIs plus VMD Tcl templates and NGL
# web assets for a single plugin. Designed to be invoked from within the
# plugin's `plugins` directory (so relative paths like ./step1_design work).
#
# Parameters (all via flags):
#   --ui <file.ui>                Path to Qt Designer .ui file
#   --exe <executable|script>     CLI executable (e.g. sbl-kpax-iterative-alignment.exe)
#   --flags <flags.txt>           File containing selected flags
#   --update-flags <file>         (Optional) update area flags file
#   --post <command>              (Required) post-analysis command (must be on PATH)
#   --plugin-name <name>          (Optional) override derived plugin name
#   --plugin-title <title>        (Optional) override derived plugin title
#   --gui-output <output_dir>      (Optional) output directory for generated code (default: ./step3_generated_code)
#   --formats a,b,c               Comma list of tkinter, pyqt, panel[-ngljs|-threejs], chimerax (default: tkinter,pyqt,panel)
#   --no-vmd-templates            Skip copying VMD Tcl templates
#   --no-ngl                      Skip copying NGL viewer assets (legacy flag; see panel-ngljs/panel-threejs)
#   --no-additional-options       Drop the free-text 'Additional options' field from the input panel
#   --no-env-capture              ChimeraX plugins: do not record the local environment (shareable plugins)
#   --feedback-url <url>          (Optional) URL shown as a footer link in generated GUIs (supports {host} placeholder)
#   -h | --help                   Show help
#
# Deriving plugin name: if not provided, strips leading 'sbl-' and extension
# then replaces '-' with '_' from the executable base name.
#
# Exit codes: non-zero on any fatal error.
###############################################################################
set -euo pipefail
IFS=$'\n\t'

if [[ -t 1 ]]; then
  C_RESET='\033[0m'; C_BLUE='\033[34m'; C_GREEN='\033[32m'; C_YELLOW='\033[33m'; C_RED='\033[31m';
else
  C_RESET=''; C_BLUE=''; C_GREEN=''; C_YELLOW=''; C_RED='';
fi
log()  { echo -e "${C_BLUE}[INFO]${C_RESET} $*"; }
warn() { echo -e "${C_YELLOW}[WARN]${C_RESET} $*" >&2; }
err()  { echo -e "${C_RED}[ERR ]${C_RESET} $*" >&2; }
die()  { err "$1"; exit 1; }

usage() { grep -E '^# ' "$0" | sed 's/^# \{0,1\}//'; exit 0; }

UI_FILE=""
EXE_FILE=""
FLAGS_FILE=""
UPDATE_FLAGS_FILE=""
POST_SCRIPT=""
FORMATS="tkinter,pyqt,panel"
PLUGIN_NAME=""
PLUGIN_TITLE=""
COPY_VMD=1
COPY_NGL=1
ADDITIONAL_OPTIONS=1
ENV_CAPTURE=1
GUI_OUTPUT_DIR=""
FEEDBACK_URL=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ui) UI_FILE="$2"; shift 2;;
    --exe) EXE_FILE="$2"; shift 2;;
    --flags) FLAGS_FILE="$2"; shift 2;;
    --update-flags) UPDATE_FLAGS_FILE="$2"; shift 2;;
    --post|--post-script) POST_SCRIPT="$2"; shift 2;;
    --plugin-name) PLUGIN_NAME="$2"; shift 2;;
    --plugin-title) PLUGIN_TITLE="$2"; shift 2;;
    --gui-output) GUI_OUTPUT_DIR="$2"; shift 2;;
    --feedback-url) FEEDBACK_URL="$2"; shift 2;;
    --formats) FORMATS="$2"; shift 2;;
    --no-vmd-templates) COPY_VMD=0; shift;;
    --no-ngl) COPY_NGL=0; shift;;
    --no-additional-options) ADDITIONAL_OPTIONS=0; shift;;
    --no-env-capture) ENV_CAPTURE=0; shift;;
    -h|--help) usage;;
    *) die "Unknown argument: $1";;
  esac
done

[[ -n "$UI_FILE" ]] || die "--ui is required"
[[ -n "$EXE_FILE" ]] || die "--exe is required"
[[ -n "$FLAGS_FILE" ]] || die "--flags is required"
[[ -f "$UI_FILE" ]] || die "UI file not found: $UI_FILE"
[[ -f "$FLAGS_FILE" ]] || die "Flags file not found: $FLAGS_FILE"
if [[ -n "$UPDATE_FLAGS_FILE" && ! -f "$UPDATE_FLAGS_FILE" ]]; then
  warn "Update flags file not found (will skip): $UPDATE_FLAGS_FILE"; UPDATE_FLAGS_FILE="";
fi
[[ -n "$POST_SCRIPT" ]] || die "--post is required (post-analysis command on PATH)"
command -v "$POST_SCRIPT" >/dev/null 2>&1 || die "Post-analysis command not found on PATH: $POST_SCRIPT"
command -v sbl-autoclip.py >/dev/null 2>&1 || die "sbl-autoclip.py not found on PATH"

if [[ -z "$PLUGIN_NAME" ]]; then
  base="${EXE_FILE##*/}"; base="${base%%.*}"; base="${base#sbl-}"; PLUGIN_NAME="${base//-/_}";
fi
log "Plugin name: $PLUGIN_NAME"

OUT_DIR_STEP2="./step2_formal_spec"
OUT_DIR_STEP3="${GUI_OUTPUT_DIR:-./step3_generated_code}"
# Determine requested targets from --formats to create only needed folders
WANT_TK=0; WANT_PYQT=0; WANT_WEB=0; WANT_CX=0
case ",${FORMATS}," in
  *",tkinter,"*)     WANT_TK=1 ;;
esac
case ",${FORMATS}," in
  *",pyqt,"*)        WANT_PYQT=1 ;;
esac
case ",${FORMATS}," in
  *",panel,"*|*",panel-ngljs,"*|*",panel-threejs,"*) WANT_WEB=1 ;;
esac
case ",${FORMATS}," in
  *",chimerax,"*)    WANT_CX=1 ;;
esac

# Always create step2 and step3 roots; create vmd/pymol/web only if requested
mkdir -p "$OUT_DIR_STEP2" "$OUT_DIR_STEP3"
[[ $WANT_TK   -eq 1 ]] && mkdir -p "$OUT_DIR_STEP3/vmd"
[[ $WANT_PYQT -eq 1 ]] && mkdir -p "$OUT_DIR_STEP3/pymol"
[[ $WANT_WEB  -eq 1 ]] && mkdir -p "$OUT_DIR_STEP3/web"
[[ $WANT_CX   -eq 1 ]] && mkdir -p "$OUT_DIR_STEP3/chimerax"

# The generator saves the spec as '<PLUGIN_TITLE>_gui.json'
# (fall back to the legacy '<exe-without-sbl-prefix>_gui.json' if no title is provided).
_json_base="${EXE_FILE##*/}"    # e.g., sbl-vorlume-pdb.exe
_json_base="${_json_base%%.*}"  # -> sbl-vorlume-pdb
_json_base="${_json_base#sbl-}" # -> vorlume-pdb

if [[ -n "$PLUGIN_TITLE" ]]; then
  # Guard against path separators in titles (would turn the json name into a path)
  if [[ "$PLUGIN_TITLE" == *"/"* ]]; then
    die "--plugin-title must not contain '/': $PLUGIN_TITLE"
  fi
  JSON_EXPECTED="${PLUGIN_TITLE}_gui.json"
else
  warn "--plugin-title is empty; falling back to legacy JSON name based on --exe"
  JSON_EXPECTED="${_json_base}_gui.json"
fi

generate_for_format() {
  local fmt="$1" target_py host_param resolved_feedback_url
  local host_placeholder='{host}'
  case "$fmt" in
    tkinter)
      target_py="$OUT_DIR_STEP3/vmd"
      host_param="VMD"
      mkdir -p "$OUT_DIR_STEP3/vmd"
      ;;
    pyqt)
      target_py="$OUT_DIR_STEP3/pymol"
      host_param="PyMOL"
      mkdir -p "$OUT_DIR_STEP3/pymol"
      ;;
    panel|panel-ngljs|panel-threejs)
      target_py="$OUT_DIR_STEP3/web"
      host_param="Web+%28sbl-web-plugins-launcher+%2F+Panel%29"
      mkdir -p "$OUT_DIR_STEP3/web"
      ;;
    chimerax)
      target_py="$OUT_DIR_STEP3/chimerax"
      host_param="ChimeraX"
      mkdir -p "$OUT_DIR_STEP3/chimerax"
      ;;
    *) warn "Unknown format '$fmt' (skipping)"; return 0;;
  esac

  log "Generating $fmt -> $target_py"
  # Build command safely as an array
  local cmd=(
    sbl-autoclip.py
    --ui "$UI_FILE"
    --exe "$EXE_FILE"
    --title "$PLUGIN_TITLE"
    --flags "$FLAGS_FILE"
  )
  if [[ -n "$UPDATE_FLAGS_FILE" ]]; then
    cmd+=(--update-flags "$UPDATE_FLAGS_FILE")
  fi
  cmd+=("--post-script" "$POST_SCRIPT")
  if [[ "$ADDITIONAL_OPTIONS" -eq 0 ]]; then
    cmd+=(--no-additional-options)
  fi
  if [[ "$ENV_CAPTURE" -eq 0 ]]; then
    cmd+=(--no-env-capture)
  fi
  if [[ -n "$FEEDBACK_URL" ]]; then
    resolved_feedback_url="${FEEDBACK_URL//"$host_placeholder"/$host_param}"
    cmd+=(--feedback-url "$resolved_feedback_url")
  fi
  cmd+=("--format" "$fmt")
  cmd+=("--gui-output" "$target_py")
  # Debug print (single line)
  log "Cmd: ${cmd[*]}"
  "${cmd[@]}" || die "Generation failed for $fmt"

  if [[ -f "$JSON_EXPECTED" ]]; then
    mv "$JSON_EXPECTED" "$OUT_DIR_STEP2/" || die "Failed moving JSON spec ($fmt)"
  else
    warn "JSON spec not found after $fmt generation: $JSON_EXPECTED"
  fi
  chmod +x "$target_py" || warn "chmod +x failed on $target_py"
}

OLD_IFS="$IFS"; IFS=',' read -r -a FMT_ARR <<< "$FORMATS"; IFS="$OLD_IFS"
for f in "${FMT_ARR[@]}"; do
  f_trim="${f// /}"; [[ -n "$f_trim" ]] && generate_for_format "$f_trim"
done

inplace_sed() {
  local pattern="$1" file="$2"
  if sed --version >/dev/null 2>&1; then sed -i "$pattern" "$file"; else sed -i '' "$pattern" "$file"; fi
}

if [[ $COPY_VMD -eq 1 && $WANT_TK -eq 1 ]]; then
  VMD_TEMPLATE_SRC="../../../Applications/AutoCLIP/template_files/vmd"
  if [[ -d "$VMD_TEMPLATE_SRC" ]]; then
    log "Installing VMD Tcl templates"
    mkdir -p "$OUT_DIR_STEP3/vmd"
    rm -f "$OUT_DIR_STEP3/vmd"/*.tcl || true
    cp "$VMD_TEMPLATE_SRC"/*.tcl "$OUT_DIR_STEP3/vmd/" || warn "Partial copy of Tcl templates"
    for file in "$OUT_DIR_STEP3/vmd"/*.tcl; do
      [[ -e "$file" ]] || continue
      inplace_sed "s/pluginname/${PLUGIN_NAME}/g" "$file"
      inplace_sed "s/plugintitle/${PLUGIN_TITLE}/g" "$file"
    done
    if [[ -f "$OUT_DIR_STEP3/vmd/sbl_pluginname.tcl" ]]; then
      mv "$OUT_DIR_STEP3/vmd/sbl_pluginname.tcl" "$OUT_DIR_STEP3/vmd/sbl_${PLUGIN_NAME}.tcl"
    fi
  else
    warn "VMD template directory missing: $VMD_TEMPLATE_SRC"
  fi
else
  log "Skipping VMD templates"
fi

# Preserve the explicit wrapper-level PyMOL menu title override.
if [[ $WANT_PYQT -eq 1 && -n "$PLUGIN_TITLE" ]]; then
  PYMOL_GUI="$OUT_DIR_STEP3/pymol/gui.py"
  if [[ -f "$PYMOL_GUI" ]]; then
    log "Updating PLUGIN_TITLE in PyMOL gui.py"
    inplace_sed "s/^PLUGIN_TITLE = PyMolConfig.discover().window_title/PLUGIN_TITLE = \"${PLUGIN_TITLE}\"/" "$PYMOL_GUI"
  fi
fi

# Copy web viewer assets depending on requested formats
if [[ $COPY_NGL -eq 1 ]]; then
  # Detect requested web flavors
  WANT_NGL=0; WANT_THREEJS=0
  for f in "${FMT_ARR[@]}"; do
    f_trim="${f// /}"
    case "$f_trim" in
      panel|panel-ngljs) WANT_NGL=1 ;;
      panel-threejs)     WANT_THREEJS=1 ;;
    esac
  done

  if [[ $WANT_NGL -eq 1 ]]; then
    NGL_SRC="../../../Applications/AutoCLIP/template_files/web-ngljs/ngl_viewer"
    if [[ -d "$NGL_SRC" ]]; then
      log "Copying NGL (ngljs) viewer assets"
      mkdir -p "$OUT_DIR_STEP3/web"
      rsync -a --delete "$NGL_SRC/" "$OUT_DIR_STEP3/web/ngl_viewer/" 2>/dev/null || \
        cp -r "$NGL_SRC" "$OUT_DIR_STEP3/web/ngl_viewer" || warn "Fallback NGL copy failed"
    else
      warn "NGL viewer directory missing: $NGL_SRC"
    fi
  fi

  if [[ $WANT_THREEJS -eq 1 ]]; then
    THREE_SRC="../../../Applications/AutoCLIP/template_files/web-threejs/threejs_viewer"
    if [[ -d "$THREE_SRC" ]]; then
      log "Copying Three.js viewer assets"
      mkdir -p "$OUT_DIR_STEP3/web"
      rsync -a --delete "$THREE_SRC/" "$OUT_DIR_STEP3/web/threejs_viewer/" 2>/dev/null || \
        cp -r "$THREE_SRC" "$OUT_DIR_STEP3/web/threejs_viewer" || warn "Fallback Three.js copy failed"
    else
      warn "Three.js viewer directory missing: $THREE_SRC"
    fi
  fi
else
  log "Skipping web viewer assets as requested"
fi

log "Generation complete: plugin=$PLUGIN_NAME plugin_title=$PLUGIN_TITLE formats=$FORMATS"
echo -e "${C_GREEN}Done generating GUI code for ${PLUGIN_NAME}${C_RESET}"
