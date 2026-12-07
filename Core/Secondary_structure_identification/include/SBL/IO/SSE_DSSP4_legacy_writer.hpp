#ifndef SBL_IO_SSE_DSSP4_LEGACY_WRITER_HPP
#define SBL_IO_SSE_DSSP4_LEGACY_WRITER_HPP

#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <ostream>
#include <string>
#include <vector>

#include <SBL/CSB/SSE_DSSP4.hpp>

/**
 * \file SSE_DSSP4_legacy_writer.hpp
 * \brief Writes the result of SSE_DSSP4 as a legacy DSSP file, the layout of `mkdssp --output-format dssp`.
 *
 * \details After writeDSSP() of DSSP 4.5.5 (libdssp/src/dssp-io.cpp, BSD-2-Clause, see LICENSE-DSSP.txt).
 * The built-in DSSP has no surface accessibility, no SS-bridges and no PDB header: the ACC column and
 * the accessible surface are 0, a cysteine is always C, and the HEADER, COMPND, SOURCE and AUTHOR lines
 * are empty. Everything else is what `mkdssp` writes.
 */

namespace SBL
{
namespace IO
{

namespace dssp4_legacy
{

inline std::string format(const char* pattern, ...)
{
    char buffer[512];
    va_list args;
    va_start(args, pattern);
    std::vsnprintf(buffer, sizeof buffer, pattern, args);
    va_end(args);
    return buffer;
}

//! A header line: `text` padded to 127 characters, then a dot.
inline std::string header_line(std::string text)
{
    if(text.size() < 127)
        text.append(127 - text.size(), ' ');
    return text + '.';
}

} // namespace dssp4_legacy

/** \brief Legacy DSSP file of `residues` and their `annotations`, as given by SSE_DSSP4::compute().
 *  \param date The DATE of the first line, as YYYY-MM-DD; today (UTC) if empty.
 */
inline void write_dssp_legacy(std::ostream& out, const std::vector<SBL::CSB::DSSP4_residue>& residues,
                              const std::vector<SBL::CSB::DSSP4_annotation>& annotations,
                              const SBL::CSB::DSSP4_statistics& statistics, std::string date = std::string())
{
    using dssp4_legacy::format;
    using dssp4_legacy::header_line;
    using SBL::CSB::DSSP4_annotation;
    using SBL::CSB::DSSP4_hbond;
    using SBL::CSB::DSSP4_residue;

    if(date.empty())
    {
        const std::time_t now = std::time(nullptr);
        char buffer[16];
        std::strftime(buffer, sizeof buffer, "%Y-%m-%d", std::gmtime(&now));
        date = buffer;
    }

    const auto& count = statistics.count;
    const double per_100 = count.residues == 0 ? 0.0 : 100.0 / count.residues;

    out << "==== Secondary Structure Definition by the program DSSP, NKI version 4.5.5     "
        << "                    ==== DATE=" << date << "        .\n"
        << "REFERENCE M.L. HEKKELMAN ET AL, PROTEIN SCIENCE 34.8 (2025) e70208; W. KABSCH AND C.SANDER, "
           "BIOPOLYMERS 22 (1983) 2577-2637\xc2\xa0\xc2\xa0\xc2\xa0 .\n" // three no-break spaces, as mkdssp
        << header_line("HEADER") << '\n'
        << header_line("COMPND") << '\n'
        << header_line("SOURCE") << '\n'
        << header_line("AUTHOR") << '\n';
    out << header_line(format("%5d%3d%3d%3d%3d TOTAL NUMBER OF RESIDUES, NUMBER OF CHAINS, NUMBER OF "
                              "SS-BRIDGES(TOTAL,INTRACHAIN,INTERCHAIN)",
                              count.residues, count.chains, count.SS_bridges, count.intra_chain_SS_bridges,
                              count.SS_bridges - count.intra_chain_SS_bridges))
        << '\n';
    out << header_line(format("%8.1f   ACCESSIBLE SURFACE OF PROTEIN (ANGSTROM**2)", statistics.accessible_surface)) << '\n';
    out << header_line(format("%5d%5.1f   TOTAL NUMBER OF HYDROGEN BONDS OF TYPE O(I)-->H-N(J)  , SAME NUMBER PER 100 RESIDUES",
                              count.H_bonds, count.H_bonds * per_100))
        << '\n';
    out << header_line(format("%5d%5.1f   TOTAL NUMBER OF HYDROGEN BONDS IN     PARALLEL BRIDGES, SAME NUMBER PER 100 RESIDUES",
                              count.H_bonds_in_parallel_bridges, count.H_bonds_in_parallel_bridges * per_100))
        << '\n';
    out << header_line(format("%5d%5.1f   TOTAL NUMBER OF HYDROGEN BONDS IN ANTIPARALLEL BRIDGES, SAME NUMBER PER 100 RESIDUES",
                              count.H_bonds_in_antiparallel_bridges, count.H_bonds_in_antiparallel_bridges * per_100))
        << '\n';
    for(int k = 0; k < 11; ++k)
        out << header_line(format("%5d%5.1f   TOTAL NUMBER OF HYDROGEN BONDS OF TYPE O(I)-->H-N(I%c%1d), SAME NUMBER PER 100 RESIDUES",
                                  count.H_Bonds_per_distance[k], count.H_Bonds_per_distance[k] * per_100,
                                  k < 5 ? '-' : '+', std::abs(k - 5)))
            << '\n';

    out << "  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30"
           "     *** HISTOGRAMS OF ***           .\n";
    const auto histogram = [&](const uint32_t* values, const char* title)
    {
        for(std::size_t k = 0; k < SBL::CSB::dssp4::dssp::kHistogramSize; ++k)
            out << format("%3d", values[k]);
        out << title << '\n';
    };
    histogram(statistics.histogram.residues_per_alpha_helix, "    RESIDUES PER ALPHA HELIX         .");
    histogram(statistics.histogram.parallel_bridges_per_ladder, "    PARALLEL BRIDGES PER LADDER      .");
    histogram(statistics.histogram.antiparallel_bridges_per_ladder, "    ANTIPARALLEL BRIDGES PER LADDER  .");
    histogram(statistics.histogram.ladders_per_sheet, "    LADDERS PER SHEET                .");

    out << "  #  RESIDUE AA STRUCTURE BP1 BP2  ACC     N-H-->O    O-->H-N    N-H-->O    O-->H-N    TCO  KAPPA ALPHA"
           "  PHI   PSI    X-CA   Y-CA   Z-CA\n";

    // DSSP numbers: one per residue, and one skipped at each chain break.
    std::vector<int> numbers(residues.size());
    for(std::size_t i = 0; i < residues.size(); ++i)
        numbers[i] = (i == 0 ? 0 : numbers[i - 1]) + 1 + (annotations[i].break_before ? 1 : 0);

    const auto or_360 = [](double value) { return std::isnan(value) ? 360.0 : value; };
    for(std::size_t i = 0; i < residues.size(); ++i)
    {
        const DSSP4_residue& residue = residues[i];
        const DSSP4_annotation& a = annotations[i];
        const int nr = numbers[i];

        if(a.break_before)
            out << format("%5d        !%c             0   0    0      0, 0.0     0, 0.0     0, 0.0     0, 0.0   0.000 360.0 "
                          "360.0 360.0 360.0    0.0    0.0    0.0",
                          nr - 1, residue.chain_id != residues[i - 1].chain_id ? '*' : ' ')
                << '\n';

        const auto hbond = [&](const DSSP4_hbond& h)
        {
            return h.partner < 0 ? std::string("0, 0.0") : format("%d,%3.1f", numbers[h.partner] - nr, h.energy);
        };
        int partner[2] = {0, 0};
        char bridge_label[2] = {' ', ' '};
        for(int k = 0; k < 2; ++k)
            if(a.bridge_partner[k] >= 0)
            {
                partner[k] = numbers[a.bridge_partner[k]] % 10000;
                bridge_label[k] = static_cast<char>((a.bridge_parallel[k] ? 'a' : 'A') + a.bridge_ladder[k] % 26);
            }
        const char chirality = std::isnan(a.alpha) ? ' ' : (a.alpha < 0 ? '-' : '+');
        const char sheet = a.sheet == 0 ? ' ' : static_cast<char>('A' + (a.sheet - 1) % 26);
        const char ss = a.label == '-' ? ' ' : a.label;

        // CA as DSSP holds it, in single precision.
        out << format("%5d%5d%c%c %c  %c%c%c%c%c%c%c%c%c%4d%4d%c%4.0f %11s%11s%11s%11s  %6.3f%6.1f%6.1f%6.1f%6.1f %6.1f %6.1f %6.1f",
                      nr, residue.residue_seq, residue.insertion_code, residue.chain_id, a.amino_acid,
                      ss, a.helix[3], a.helix[0], a.helix[1], a.helix[2], a.bend ? 'S' : ' ', chirality,
                      bridge_label[0], bridge_label[1], partner[0], partner[1], sheet, 0.0,
                      hbond(a.nh_o[0]).c_str(), hbond(a.o_hn[0]).c_str(), hbond(a.nh_o[1]).c_str(), hbond(a.o_hn[1]).c_str(),
                      std::isnan(a.tco) ? 0.0 : a.tco, or_360(a.kappa), or_360(a.alpha), or_360(a.phi), or_360(a.psi),
                      static_cast<float>(residue.CA[0]), static_cast<float>(residue.CA[1]), static_cast<float>(residue.CA[2]))
            << '\n';
    }
}

} // namespace IO
} // namespace SBL

#endif // SBL_IO_SSE_DSSP4_LEGACY_WRITER_HPP
