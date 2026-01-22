/**
 * @file benchmark_loaders.cpp
 * @brief Benchmark comparing ESBTL vs libcifpp PDB loading performance
 * 
 * Usage: benchmark_loaders <pdb_file> [iterations]
 * 
 * This program loads the same PDB file multiple times with both parsers
 * and reports timing statistics.
 */

#include <iostream>
#include <chrono>
#include <vector>
#include <numeric>
#include <iomanip>
#include <cmath>

#include <SBL/IO/ESBTL_molecular_system_loader.hpp>
#include <SBL/IO/Molecular_system_loader.hpp>

using Clock = std::chrono::high_resolution_clock;
using Duration = std::chrono::duration<double, std::milli>;

struct BenchmarkResult {
    std::string parser_name;
    std::vector<double> times_ms;
    size_t atom_count = 0;
    size_t residue_count = 0;
    size_t chain_count = 0;
    
    double mean() const {
        if (times_ms.empty()) return 0;
        return std::accumulate(times_ms.begin(), times_ms.end(), 0.0) / times_ms.size();
    }
    
    double stddev() const {
        if (times_ms.size() < 2) return 0;
        double m = mean();
        double sq_sum = 0;
        for (double t : times_ms) {
            sq_sum += (t - m) * (t - m);
        }
        return std::sqrt(sq_sum / (times_ms.size() - 1));
    }
    
    double min() const {
        if (times_ms.empty()) return 0;
        return *std::min_element(times_ms.begin(), times_ms.end());
    }
    
    double max() const {
        if (times_ms.empty()) return 0;
        return *std::max_element(times_ms.begin(), times_ms.end());
    }
};

template<typename MolecularSystem>
void count_structure(const std::shared_ptr<MolecularSystem>& sys, BenchmarkResult& result) {
    result.atom_count = 0;
    result.residue_count = 0;
    result.chain_count = 0;
    
    for (auto model_it = sys->models_begin(); model_it != sys->models_end(); ++model_it) {
        for (auto chain_it = model_it->chains_begin(); chain_it != model_it->chains_end(); ++chain_it) {
            ++result.chain_count;
            for (auto res_it = chain_it->residues_begin(); res_it != chain_it->residues_end(); ++res_it) {
                ++result.residue_count;
                result.atom_count += res_it->number_of_atoms();
            }
        }
    }
}

BenchmarkResult benchmark_esbtl(const std::string& filename, int iterations) {
    BenchmarkResult result;
    result.parser_name = "ESBTL";
    
    std::cout << "Benchmarking ESBTL..." << std::flush;
    
    for (int i = 0; i < iterations; ++i) {
        SBL::IO::ESBTL_molecular_system_loader loader;
        loader.set_loaded_file_paths({filename});
        loader.set_loaded_hetatoms(true);
        
        auto start = Clock::now();
        loader.load(0, std::cout);
        auto end = Clock::now();
        
        Duration elapsed = end - start;
        result.times_ms.push_back(elapsed.count());
        
        // Count atoms on first iteration
        if (i == 0) {
            const auto& systems = loader.get_molecular_systems();
            if (!systems.empty() && systems[0]) {
                count_structure(systems[0], result);
            }
        }
        
        std::cout << "." << std::flush;
    }
    std::cout << " done" << std::endl;
    
    return result;
}

BenchmarkResult benchmark_cifpp(const std::string& filename, int iterations) {
    BenchmarkResult result;
    result.parser_name = "libcifpp";
    
    std::cout << "Benchmarking libcifpp..." << std::flush;
    
    for (int i = 0; i < iterations; ++i) {
        SBL::IO::T_Molecular_system_loader<> loader;
        loader.set_loaded_file_paths({filename});
        loader.set_loaded_hetatoms(true);
        
        auto start = Clock::now();
        loader.load(0, std::cout);
        auto end = Clock::now();
        
        Duration elapsed = end - start;
        result.times_ms.push_back(elapsed.count());
        
        // Count atoms on first iteration
        if (i == 0) {
            const auto& systems = loader.get_molecular_systems();
            if (!systems.empty() && systems[0]) {
                count_structure(systems[0], result);
            }
        }
        
        std::cout << "." << std::flush;
    }
    std::cout << " done" << std::endl;
    
    return result;
}

void print_results(const BenchmarkResult& esbtl, const BenchmarkResult& cifpp) {
    std::cout << "\n";
    std::cout << "═══════════════════════════════════════════════════════════════\n";
    std::cout << "                    BENCHMARK RESULTS\n";
    std::cout << "═══════════════════════════════════════════════════════════════\n\n";
    
    std::cout << "Structure loaded:\n";
    std::cout << "  Chains:   " << esbtl.chain_count << "\n";
    std::cout << "  Residues: " << esbtl.residue_count << "\n";
    std::cout << "  Atoms:    " << esbtl.atom_count << "\n\n";
    
    if (esbtl.atom_count != cifpp.atom_count) {
        std::cout << "  ⚠ Warning: Atom counts differ!\n";
        std::cout << "    ESBTL:   " << esbtl.atom_count << "\n";
        std::cout << "    libcifpp: " << cifpp.atom_count << "\n\n";
    }
    
    std::cout << std::fixed << std::setprecision(2);
    
    std::cout << "───────────────────────────────────────────────────────────────\n";
    std::cout << std::setw(12) << "Parser" 
              << std::setw(12) << "Mean (ms)"
              << std::setw(12) << "Std Dev"
              << std::setw(12) << "Min (ms)"
              << std::setw(12) << "Max (ms)" << "\n";
    std::cout << "───────────────────────────────────────────────────────────────\n";
    
    std::cout << std::setw(12) << esbtl.parser_name
              << std::setw(12) << esbtl.mean()
              << std::setw(12) << esbtl.stddev()
              << std::setw(12) << esbtl.min()
              << std::setw(12) << esbtl.max() << "\n";
    
    std::cout << std::setw(12) << cifpp.parser_name
              << std::setw(12) << cifpp.mean()
              << std::setw(12) << cifpp.stddev()
              << std::setw(12) << cifpp.min()
              << std::setw(12) << cifpp.max() << "\n";
    
    std::cout << "───────────────────────────────────────────────────────────────\n\n";
    
    double speedup = cifpp.mean() / esbtl.mean();
    std::cout << "Speedup (ESBTL vs libcifpp): " << std::setprecision(1) << speedup << "x faster\n";
    
    if (esbtl.atom_count > 0) {
        double esbtl_atoms_per_ms = esbtl.atom_count / esbtl.mean();
        double cifpp_atoms_per_ms = cifpp.atom_count / cifpp.mean();
        std::cout << "\nThroughput:\n";
        std::cout << "  ESBTL:   " << std::setprecision(0) << esbtl_atoms_per_ms * 1000 << " atoms/sec\n";
        std::cout << "  libcifpp: " << std::setprecision(0) << cifpp_atoms_per_ms * 1000 << " atoms/sec\n";
    }
    
    std::cout << "\n═══════════════════════════════════════════════════════════════\n";
}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <pdb_file> [iterations=5]\n";
        std::cerr << "\nBenchmarks ESBTL vs libcifpp PDB loading performance.\n";
        return 1;
    }
    
    std::string filename = argv[1];
    int iterations = (argc > 2) ? std::atoi(argv[2]) : 5;
    
    if (iterations < 1) iterations = 1;
    if (iterations > 100) iterations = 100;
    
    std::cout << "═══════════════════════════════════════════════════════════════\n";
    std::cout << "  PDB Loader Benchmark: ESBTL vs libcifpp\n";
    std::cout << "═══════════════════════════════════════════════════════════════\n";
    std::cout << "File:       " << filename << "\n";
    std::cout << "Iterations: " << iterations << "\n\n";
    
    // Run benchmarks
    BenchmarkResult esbtl_result = benchmark_esbtl(filename, iterations);
    BenchmarkResult cifpp_result = benchmark_cifpp(filename, iterations);
    
    // Print results
    print_results(esbtl_result, cifpp_result);
    
    return 0;
}
