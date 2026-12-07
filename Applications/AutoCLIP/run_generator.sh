#!/usr/bin/env bash
# Orchestrate GUI generation for all plugins using their local run_generator.sh wrappers.
#
# Usage:
#   ./run_generator.sh                          # generate all formats, compress all
#   ./run_generator.sh --formats panel-ngljs --compress web   # web only
#   ./run_generator.sh -f panel-ngljs -c web    # same, short form
set -euo pipefail
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

compress_targets="all"
formats_override=""

while [[ $# -gt 0 ]]; do
	case "$1" in
		-c|--compress)
			compress_targets="${2:-all}"; shift 2 ;;
		--compress=*)
			compress_targets="${1#*=}"; shift 1 ;;
		-f|--formats)
			formats_override="${2:-}"; shift 2 ;;
		--formats=*)
			formats_override="${1#*=}"; shift 1 ;;
		-h|--help)
			echo "Usage: $0 [-c|--compress <targets>] [-f|--formats <formats>]"
			echo "  -c, --compress  Compress targets: all|vmd|pymol|web|comma,separated (default: all)"
			echo "  -f, --formats   Override GUI formats forwarded to each plugin (e.g. panel-ngljs)"
			exit 0 ;;
		*)
			echo "Unknown option: $1" >&2; exit 1 ;;
	esac
done

PLUGINS=( \
	"../../Applications/Alphafold_analysis/plugins" \
	"../../Applications/Space_filling_model_interface_finder/plugins" \
	"../../Applications/Space_filling_model_interface/plugins" \
	"../../Applications/Multiple_interface_string_alignment/plugins" \
	"../../Applications/Kpax/plugins" \
	"../../Applications/Spectral_domain_explorer/plugins" \
	"../../Applications/Space_filling_model_surface_volume/plugins" \
	"../../Core/Tripeptide_loop_closure/plugins" \
	"../../Core/Alpha_complex_of_molecular_model/plugins" \
	"../../Core/Motion_planning/plugins" \
)

# Build per-plugin arguments
plugin_args=( --compress "$compress_targets" )
if [[ -n "$formats_override" ]]; then
	plugin_args+=( --formats "$formats_override" )
fi

for dir in "${PLUGINS[@]}"; do
	# A package may be absent from this branch (e.g. Motion_planning): skip it.
	if [[ ! -d "${BASE_DIR}/${dir}" ]]; then
		echo "[ALL] Skipping missing ${dir}" >&2
		continue
	fi
	abs="$(cd "${BASE_DIR}/${dir}" && pwd)"
	echo "[ALL] Generating in ${abs}" >&2
	step3_dir="${abs}/step3_generated_code"
	if [[ -d "${step3_dir}" ]]; then
		echo "[ALL] Cleaning ${step3_dir}" >&2
		rm -rf "${step3_dir}"
	fi
	( cd "$abs" && bash run_generator.sh "${plugin_args[@]}" )
done

echo "All plugin GUI generations completed." 