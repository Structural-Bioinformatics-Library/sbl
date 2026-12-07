/// \file sbl-conf-ensemble-kmeanspp.cpp
/// \brief Command-line driver for Kmeans++ seeding based clustering of a
/// conformational ensemble given as a multi-model PDB file.
///
/// All substantive work lives in
/// `Conformational_ensemble_kmeanspp_seeding_from_pdb.hpp`: PDB loading,
/// lRMSD/Euclidean cost evaluation, Core/Seeding selector reuse, EGD-EGD
/// reselection, k-scan output, SVG plotting, and seed PDB writing.

#include "Conformational_ensemble_kmeanspp_seeding_from_pdb.hpp"
#include <SBL/Modules/Module_based_workflow.hpp>

typedef SBL::IO::T_Conformational_ensemble_kmeanspp_seeding_from_pdb loader;

int main(int argc, char** argv)
{
  SBL::Modules::Module_based_workflow workflow("sbl-conf-ensemble-kmeanspp");
  workflow.add_helper(
      "sbl-conf-ensemble-kmeanspp selects representative conformations "
      "(seeds) from a multi-model PDB with Kmeans++ seeding (Core/Seeding); "
      "each conformation is assigned to its nearest seed.");
  workflow.add_loader<loader>("Kmeans++ seeding");
  workflow.parse_command_line(argc, argv);
  workflow.load();
  return 0;
}
