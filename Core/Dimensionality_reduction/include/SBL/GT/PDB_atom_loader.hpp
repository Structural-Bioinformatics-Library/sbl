#ifndef SBL_GT_PDB_ATOM_LOADER_HPP_
#define SBL_GT_PDB_ATOM_LOADER_HPP_

/** \file PDB_atom_loader.hpp
 *  \brief Minimal PDB reader used by the MDS lRMSD pipeline.
 *
 *  Extracts only the atom coordinates matching a caller-provided atom-name
 *  set (typically `{"CA"}` or `{"N","CA","C","O"}`). This avoids a hard
 *  dependency on the wider cifpp pipeline for what is a small IO concern,
 *  mirroring the helpers previously inlined in `sbl-mds.cpp`.
 */

#include <Eigen/Dense>
#include <boost/filesystem.hpp>

#include <algorithm>
#include <array>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace SBL { namespace GT {

/** \brief Load the requested atom coordinates from a PDB file.
 *
 *  \param path   PDB file to read.
 *  \param wanted Set of atom names to keep (e.g. `"CA"`, `"N"`).
 *  \return Matrix of shape `N x 3`, one row per accepted atom in file order.
 *  \throws std::runtime_error if the file cannot be opened.
 */
inline Eigen::MatrixXd load_pdb_atoms(const std::string& path,
                                     const std::set<std::string>& wanted)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open PDB: " + path);
    std::vector<std::array<double, 3>> atoms;
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 54) continue;
        if (line.rfind("ATOM", 0) != 0 && line.rfind("HETATM", 0) != 0) continue;
        std::string name = line.substr(12, 4);
        size_t a = name.find_first_not_of(" \t");
        size_t b = name.find_last_not_of(" \t");
        if (a == std::string::npos) continue;
        name = name.substr(a, b - a + 1);
        if (wanted.find(name) == wanted.end()) continue;
        try {
            double x = std::stod(line.substr(30, 8));
            double y = std::stod(line.substr(38, 8));
            double z = std::stod(line.substr(46, 8));
            atoms.push_back({x, y, z});
        } catch (...) { continue; }
    }
    Eigen::MatrixXd M(atoms.size(), 3);
    for (size_t i = 0; i < atoms.size(); ++i)
        for (int j = 0; j < 3; ++j) M(i, j) = atoms[i][j];
    return M;
}

/** \brief List the `.pdb` / `.PDB` files in a directory, sorted by path. */
inline std::vector<std::string> list_pdbs(const std::string& dir)
{
    namespace fs = boost::filesystem;
    std::vector<std::string> v;
    if (!fs::is_directory(dir))
        throw std::runtime_error("Not a directory: " + dir);
    for (auto& entry : fs::directory_iterator(dir)) {
        std::string ext = entry.path().extension().string();
        if (ext == ".pdb" || ext == ".PDB") v.push_back(entry.path().string());
    }
    std::sort(v.begin(), v.end());
    return v;
}

/** \brief Return the file basename with its extension stripped. */
inline std::string basename_no_ext(const std::string& path)
{
    return boost::filesystem::path(path).stem().string();
}

/** \brief Convert the `--atom-mode` CLI string into a name set. */
inline std::set<std::string> atom_mode_to_set(const std::string& mode)
{
    if (mode == "backbone") return std::set<std::string>{"N", "CA", "C", "O"};
    return std::set<std::string>{"CA"};
}

}} // namespace SBL::GT

#endif // SBL_GT_PDB_ATOM_LOADER_HPP_
