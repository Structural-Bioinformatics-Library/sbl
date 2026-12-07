#ifndef SBL_GT_MDS_OUTPUT_HPP_
#define SBL_GT_MDS_OUTPUT_HPP_

/** \file MDS_output.hpp
 *  \brief CSV writer for the artifacts produced by `sbl-mds.exe`.
 *
 *  Bundles the output files of the MDS pipeline into a small object
 *  responsible for layout-level concerns (headers, optional `is_landmark`
 *  column) so that callers — the CLI driver, loader classes, and Python
 *  bindings — share a single source of truth.
 */

#include <SBL/GT/Multi_dimensional_scaling.hpp>

#include <Eigen/Dense>
#include <boost/filesystem.hpp>

#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace SBL { namespace GT {

/** \brief Writes the CSV outputs of `sbl-mds.exe`. */
class MDS_output_writer
{
public:
    /** \brief Create a writer rooted at `out_dir`. */
    explicit MDS_output_writer(const std::string& out_dir)
        : m_out_dir(out_dir)
    {
        boost::filesystem::create_directories(m_out_dir);
    }

    /** \brief Write the MDS CSV outputs.
     *
     *  \param singular_values Scree-plot spectrum (column header `singular_value`).
     *  \param eigenvalues     Signed centered-Gram spectrum (column header `eigenvalue`).
     *  \param res2            2D embedding (always written).
     *  \param res3            3D embedding; skipped when empty.
     *  \param labels          Point labels matching `res2.embedding` row-by-row.
     *  \param is_landmark     Optional 0/1 vector; emits an `is_landmark` column when non-empty.
     */
    void write(const Eigen::VectorXd& singular_values,
               const Eigen::VectorXd& eigenvalues,
               const T_MDS_result<double>& res2,
               const T_MDS_result<double>& res3,
               const std::vector<std::string>& labels,
               const std::vector<int>& is_landmark,
               int spectrum_precision = 6) const
    {
        write_vector(m_out_dir + "/singular_values.csv", singular_values, "singular_value", spectrum_precision);
        write_vector(m_out_dir + "/eigenvalues.csv", eigenvalues, "eigenvalue", spectrum_precision);
        write_embedding(m_out_dir + "/embedding_2d.csv", labels, res2.embedding, is_landmark);
        if (res3.embedding.size() > 0)
            write_embedding(m_out_dir + "/embedding_3d.csv", labels, res3.embedding, is_landmark);
        write_labels(m_out_dir + "/labels.csv", labels, is_landmark);
    }

    const std::string& out_dir() const { return m_out_dir; }

    //! Full precision positive-axis coordinates; existing CSV formats are unchanged.
    void write_positive_embedding(const std::vector<std::string>& labels,
                                  const Eigen::MatrixXd& embedding) const
    {
        write_embedding(m_out_dir + "/embedding_positive.csv", labels, embedding, {},
                        std::numeric_limits<double>::max_digits10);
    }

private:
    std::string m_out_dir;

    static void write_vector(const std::string& path,
                             const Eigen::VectorXd& v,
                             const std::string& header,
                             int precision = 6)
    {
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot write: " + path);
        out << header << "\n";
        out << std::setprecision(precision);
        for (int i = 0; i < v.size(); ++i) out << v(i) << "\n";
    }

    static void write_embedding(const std::string& path,
                                const std::vector<std::string>& labels,
                                const Eigen::MatrixXd& X,
                                const std::vector<int>& is_landmark,
                                int precision = 6)
    {
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot write: " + path);
        out << std::setprecision(precision);
        int k = static_cast<int>(X.cols());
        out << "label";
        for (int j = 0; j < k; ++j) out << ",x" << (j + 1);
        if (!is_landmark.empty()) out << ",is_landmark";
        out << "\n";
        for (int i = 0; i < X.rows(); ++i) {
            out << labels[i];
            for (int j = 0; j < k; ++j) out << "," << X(i, j);
            if (!is_landmark.empty()) out << "," << is_landmark[i];
            out << "\n";
        }
    }

    static void write_labels(const std::string& path,
                             const std::vector<std::string>& labels,
                             const std::vector<int>& is_landmark)
    {
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot write: " + path);
        out << "label";
        if (!is_landmark.empty()) out << ",is_landmark";
        out << "\n";
        for (size_t i = 0; i < labels.size(); ++i) {
            out << labels[i];
            if (!is_landmark.empty()) out << "," << is_landmark[i];
            out << "\n";
        }
    }
};

}} // namespace SBL::GT

#endif // SBL_GT_MDS_OUTPUT_HPP_
