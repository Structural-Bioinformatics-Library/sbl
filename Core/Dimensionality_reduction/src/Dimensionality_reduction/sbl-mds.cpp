/// \file sbl-mds.cpp
/// \brief Thin CLI driver for `sbl-mds.exe`, built on `Module_based_workflow`.
///
/// All input-mode logic lives in the loader subclasses under `SBL::IO`
/// (see `SBL/IO/MDS_loaders.hpp`). This driver only:
///   1) builds an `SBL::Modules::Module_based_workflow`,
///   2) registers the four loaders (one per input mode),
///   3) parses argv via the workflow,
///   4) validates that exactly one input flag was supplied,
///   5) hands control to `workflow.load()` — exactly one loader does real
///      work, based on which input flag was supplied; the others early-return.
///
/// Outputs (CSV) are written into `--out-dir` (default `./mds_out`):
///   eigenvalues.csv       signed centered-Gram eigenvalues, descending order
///   singular_values.csv   one value per line, descending order
///   embedding_2d.csv      header: label,x1,x2[,is_landmark]
///   embedding_3d.csv      header: label,x1,x2,x3[,is_landmark]
///   labels.csv            list of point labels (basenames or row indices)

#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/IO/MDS_loaders.hpp>

#include <iostream>

int main(int argc, char** argv)
{
    SBL::Modules::Module_based_workflow workflow("sbl-mds");
    workflow.add_helper("sbl-mds runs classical or landmark MDS "
                        "(Multi-Dimensional Scaling) from a distance matrix, "
                        "Euclidean coordinates, or a directory of PDB files.");

    workflow.add_loader<SBL::IO::MDS_loader_from_dist_csv>       ("dist-CSV loader");
    workflow.add_loader<SBL::IO::MDS_loader_from_distsquared_csv>("distsquared-CSV loader");
    workflow.add_loader<SBL::IO::MDS_loader_from_coords_csv>     ("coords-CSV loader");
    workflow.add_loader<SBL::IO::MDS_loader_from_pdb_dir>        ("PDB-dir loader");

    workflow.parse_command_line(argc, argv);

    const int input_sources =
          int(!SBL::IO::MDS_loader_from_dist_csv::s_dist_path.empty())
        + int(!SBL::IO::MDS_loader_from_distsquared_csv::s_distsq_path.empty())
        + int(!SBL::IO::MDS_loader_from_coords_csv::s_coords_path.empty())
        + int(!SBL::IO::MDS_loader_from_pdb_dir::s_pdb_dir.empty());
    if (input_sources != 1) {
        std::cerr << "sbl-mds: provide exactly one of "
                     "--dist / --distsquared / --coords / --pdb-dir\n";
        return 1;
    }

    try {
        workflow.load();
    } catch (std::exception& e) {
        std::cerr << "sbl-mds error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
