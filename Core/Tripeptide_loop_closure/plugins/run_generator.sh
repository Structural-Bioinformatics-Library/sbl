#!/usr/bin/env bash
set -euo pipefail

# Usage: ./run_generator.sh [--compress all|vmd|pymol|web|chimerax|comma,separated,list]
# Example: ./run_generator.sh --compress all
#          ./run_generator.sh --compress vmd,pymol

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GEN="../../../Applications/AutoCLIP/generate_gui.sh"

compress_targets=""
formats_override=""

usage() {
    cat <<USAGE
Usage: $0 [options]

Options:
    -c, --compress <targets>   Compress generated contents. Targets: all|vmd|pymol|web|chimerax|comma,separated
    -f, --formats  <formats>   Override GUI formats (e.g. panel-ngljs, tkinter,pyqt,panel-ngljs,chimerax)
    -h, --help                 Show this help and exit
USAGE
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -c|--compress)
            compress_targets="${2:-all}"
            shift 2
            ;;
        --compress=*)
            compress_targets="${1#*=}"
            shift 1
            ;;
        -f|--formats)
            formats_override="${2:-}"
            shift 2
            ;;
        --formats=*)
            formats_override="${1#*=}"
            shift 1
            ;;
        -h|--help)
            usage; exit 0 ;;
        *)
            echo "Unknown option: $1" >&2
            usage; exit 1 ;;
    esac
done

# Generate the plugin GUIs
bash "$GEN" \
    --ui "$BASE_DIR/step1_design/layout.ui" \
    --exe sbl-tripeptide-loop-closure.exe \
    --flags "$BASE_DIR/step1_design/selected_flags.txt" \
    --update-flags "$BASE_DIR/step1_design/update_area_flags.txt" \
    --post tripeptide_loop_closure_plugin_post_analysis.py \
    --plugin-name tripeptide_loop_closure \
    --plugin-title "Tripeptide loop closure" \
    --feedback-url "https://docs.google.com/forms/d/e/1FAIpQLSeNigPiM0wVZPTPfTu8KsqyLUmVrMveBC5kPE4XnYB7-7PLxw/viewform?usp=pp_url&entry.454400773=Tripeptide+loop+closure+%28sbl_tripeptide_loop_closure%29&entry.1317867106={host}" \
    --no-env-capture \
    --formats "${formats_override:-tkinter,pyqt,panel-ngljs,chimerax}"

# Ensure VMD launcher is executable when present
if [[ -f step3_generated_code/vmd/gui.py ]]; then
    chmod +x step3_generated_code/vmd/gui.py
fi

# Optional compression
if [[ -n "$compress_targets" ]]; then
    IFS=',' read -r -a targets <<< "$compress_targets"
    # Normalize 'all'
    for i in "${!targets[@]}"; do
        if [[ "${targets[$i]}" == "all" ]]; then
            targets=(vmd pymol web chimerax)
            break
        fi
    done

    # Helper to compress a subdir's contents as tar.gz
    compress_dir() {
        local subdir="$1"
        local outtar="step3_generated_code/${subdir}.tar.gz"
        local srcdir="step3_generated_code/${subdir}"
        if [[ -d "$srcdir" ]]; then
                echo "Compressing $srcdir -> $outtar"
                # Pack the contents of the subdir (not the parent folder name)
                if tar --exclude='__pycache__' --exclude='*/__pycache__/*' --exclude='*.pyc' -czf "$outtar" -C "$srcdir" .; then
                    echo "Removing directory: $srcdir"
                    rm -rf "$srcdir"
                fi
        else
            echo "Skip: $srcdir not found; nothing to compress" >&2
        fi
    }

    for t in "${targets[@]}"; do
        case "$t" in
            vmd|pymol|web|chimerax)
                compress_dir "$t" ;;
            *)
                echo "Unknown compress target: $t (allowed: vmd, pymol, web, chimerax, all)" >&2 ;;
        esac
    done
fi
