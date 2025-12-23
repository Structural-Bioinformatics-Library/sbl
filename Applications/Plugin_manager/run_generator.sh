#!/usr/bin/env bash
# Orchestrate GUI generation for all plugins using their local run_generator.sh wrappers.
set -euo pipefail
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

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
)

for dir in "${PLUGINS[@]}"; do
	abs="$(cd "${BASE_DIR}/${dir}" && pwd)"
	echo "[ALL] Generating in ${abs}" >&2
	step3_dir="${abs}/step3_generated_code"
	if [[ -d "${step3_dir}" ]]; then
		echo "[ALL] Cleaning ${step3_dir}" >&2
		rm -rf "${step3_dir}"
	fi
	( cd "$abs" && bash run_generator.sh --compress all )
done

echo "All plugin GUI generations completed." 