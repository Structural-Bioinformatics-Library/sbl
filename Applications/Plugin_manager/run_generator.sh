#!/usr/bin/env bash
# Orchestrate GUI generation for all plugins using their local run_generator.sh wrappers.
set -euo pipefail
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PLUGINS=( \
	"../../Applications/Space_filling_model_surface_volume/plugins" \
	"../../Applications/Space_filling_model_interface/plugins" \
	"../../Applications/Space_filling_model_interface_finder/plugins" \
	"../../Applications/Kpax/plugins" \
	"../../Applications/Spectral_domain_explorer/plugins" \
	"../../Applications/Multiple_interface_string_alignment/plugins" \
	"../../Core/Tripeptide_loop_closure/plugins" \
	"../../Applications/PDB_utilities/plugins" \
	"../../Core/Alpha_complex_of_molecular_model/plugins" \
)

for dir in "${PLUGINS[@]}"; do
	abs="$(cd "${BASE_DIR}/${dir}" && pwd)"
	echo "[ALL] Generating in ${abs}" >&2
	( cd "$abs" && bash run_generator.sh --compress all )
done

echo "All plugin GUI generations completed." 