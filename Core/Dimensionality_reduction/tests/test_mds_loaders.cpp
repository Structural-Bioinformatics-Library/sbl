// Test the MDS loader subclasses (dist CSV and coords CSV variants).
//
// Each loader is exercised in isolation: write a small CSV to a temp dir,
// set the loader's static option slots directly (skipping CLI parsing),
// invoke load(), and check that the expected output files appeared.

#include <SBL/IO/MDS_loaders.hpp>

#include <boost/filesystem.hpp>

#include <Eigen/Dense>

#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

namespace fs = boost::filesystem;

namespace {

void write_csv(const std::string& path, const Eigen::MatrixXd& M)
{
    std::ofstream out(path);
    for (int i = 0; i < M.rows(); ++i) {
        for (int j = 0; j < M.cols(); ++j) {
            if (j) out << ",";
            out << M(i, j);
        }
        out << "\n";
    }
}

bool check(bool cond, const char* msg)
{
    if (!cond) std::cerr << "FAIL: " << msg << "\n";
    return cond;
}

bool outputs_exist(const std::string& dir, bool expect_3d)
{
    bool ok = fs::exists(dir + "/eigenvalues.csv")
           && fs::exists(dir + "/singular_values.csv")
           && fs::exists(dir + "/embedding_2d.csv")
           && fs::exists(dir + "/labels.csv");
    if (expect_3d) ok = ok && fs::exists(dir + "/embedding_3d.csv");
    return ok;
}

} // namespace

int main()
{
    using namespace SBL::IO;

    fs::path tmp = fs::temp_directory_path() / fs::unique_path("sbl-mds-loader-%%%%%%");
    fs::create_directories(tmp);

    // Synthetic data: 12 points in R^3 → squared-distance matrix and coords CSV.
    std::mt19937 rng(2024);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const int n = 12;
    const int d = 3;
    Eigen::MatrixXd X(n, d);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < d; ++j) X(i, j) = U(rng);

    Eigen::MatrixXd D2(n, n);
    Eigen::MatrixXd D(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double v = (X.row(i) - X.row(j)).squaredNorm();
            D2(i, j) = v;
            D(i, j)  = std::sqrt(v);
        }

    const std::string dist_csv   = (tmp / "dist.csv").string();
    const std::string coords_csv = (tmp / "coords.csv").string();
    write_csv(dist_csv,   D);
    write_csv(coords_csv, X);

    bool ok = true;

    // --- Loader 1: --dist ------------------------------------------------
    {
        const std::string out = (tmp / "out_dist").string();
        MDS_loader_base::s_out_dir         = out;
        MDS_loader_base::s_target_dim      = 3;
        MDS_loader_base::s_landmarks_path  = "";
        MDS_loader_from_dist_csv::s_dist_path = dist_csv;

        MDS_loader_from_dist_csv loader;
        std::ostringstream silent;
        ok &= check(loader.load(0, silent), "dist loader: load() returned true");
        ok &= check(outputs_exist(out, /*expect_3d=*/true), "dist loader: outputs written");

        MDS_loader_from_dist_csv::s_dist_path = "";
    }

    // --- Loader 3: --coords ----------------------------------------------
    {
        const std::string out = (tmp / "out_coords").string();
        MDS_loader_base::s_out_dir            = out;
        MDS_loader_base::s_target_dim         = 3;
        MDS_loader_base::s_landmarks_path     = "";
        MDS_loader_from_coords_csv::s_coords_path = coords_csv;

        MDS_loader_from_coords_csv loader;
        std::ostringstream silent;
        ok &= check(loader.load(0, silent), "coords loader: load() returned true");
        ok &= check(outputs_exist(out, /*expect_3d=*/true), "coords loader: outputs written");

        MDS_loader_from_coords_csv::s_coords_path = "";
    }

    // Positive export uses the same axes as the ordinary scatter output.
    {
        const std::string out = (tmp / "out_positive").string();
        MDS_loader_base::s_out_dir = out;
        MDS_loader_base::s_export_positive_embedding = true;
        MDS_loader_from_coords_csv::s_coords_path = coords_csv;
        MDS_loader_from_coords_csv loader;
        std::ostringstream silent;
        ok &= check(loader.load(0, silent), "positive export load");
        ok &= check(fs::exists(out + "/embedding_positive.csv"), "positive export written");
        std::ifstream original((tmp / "out_coords/embedding_2d.csv").string());
        std::ifstream updated(out + "/embedding_2d.csv");
        std::stringstream original_text, updated_text;
        original_text << original.rdbuf();
        updated_text << updated.rdbuf();
        ok &= check(original_text.str() == updated_text.str(), "positive export preserves scatter CSV");
        MDS_loader_base::s_export_positive_embedding = false;
        MDS_loader_from_coords_csv::s_coords_path = "";
    }

    // --- No-op behavior when input flag is unset -------------------------
    {
        MDS_loader_from_dist_csv::s_dist_path = "";
        MDS_loader_from_dist_csv loader;
        std::ostringstream silent;
        ok &= check(loader.load(0, silent), "dist loader: no-op load when path empty");
    }

    // Cleanup.
    boost::system::error_code ec;
    fs::remove_all(tmp, ec);

    return ok ? 0 : 1;
}
