#ifndef SBL_GT_MDS_CSV_IO_HPP_
#define SBL_GT_MDS_CSV_IO_HPP_

/** \file MDS_csv_io.hpp
 *  \brief Small CSV helpers shared by the MDS driver, loaders, and output writer.
 *
 *  These helpers were originally inlined inside `sbl-mds.cpp`. They are factored
 *  out so that loader classes under `SBL::IO` and the output writer can reuse
 *  them without pulling in the driver translation unit.
 */

#include <Eigen/Dense>

#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace SBL { namespace GT {

/** \brief Read a numeric CSV file as a vector of rows.
 *
 *  A single header line is skipped when the first non-space character of the
 *  first row is not part of a number. Both comma- and whitespace-separated
 *  fields are accepted, mirroring the original driver behavior.
 */
inline std::vector<std::vector<double>> read_csv_numeric(const std::string& path)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open CSV: " + path);
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (rows.empty()) {
            char c = 0;
            for (char ch : line) {
                if (!std::isspace(static_cast<unsigned char>(ch))) { c = ch; break; }
            }
            if (!std::isdigit(static_cast<unsigned char>(c)) && c != '-' && c != '+' && c != '.')
                continue;
        }
        std::vector<double> row;
        std::stringstream ss(line);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            std::stringstream ts(tok);
            double v;
            while (ts >> v) row.push_back(v);
        }
        if (!row.empty()) rows.push_back(std::move(row));
    }
    return rows;
}

/** \brief Convert a rectangular CSV row buffer into an Eigen matrix.
 *
 *  \throws std::runtime_error if rows have inconsistent widths.
 */
inline Eigen::MatrixXd csv_to_matrix(const std::vector<std::vector<double>>& rows)
{
    if (rows.empty()) return Eigen::MatrixXd();
    size_t ncols = rows.front().size();
    for (auto& r : rows) if (r.size() != ncols)
        throw std::runtime_error("CSV: inconsistent row widths");
    Eigen::MatrixXd M(rows.size(), ncols);
    for (size_t i = 0; i < rows.size(); ++i)
        for (size_t j = 0; j < ncols; ++j)
            M(i, j) = rows[i][j];
    return M;
}

}} // namespace SBL::GT

#endif // SBL_GT_MDS_CSV_IO_HPP_
