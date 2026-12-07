#ifndef SBL_CSB_SSE_DSSP4_HPP
#define SBL_CSB_SSE_DSSP4_HPP

#include <array>
#include <cstddef>
#include <exception>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include <SBL/CSB/SSE_DSSP4_upstream.hpp>

/**
 * \file SSE_DSSP4.hpp
 * \brief Secondary structure elements of a protein by DSSP 4, computed in memory from the backbone.
 *
 * \details DSSP 4: FAIR annotation of protein secondary structure, M.L. Hekkelman et al., Protein
 * Science 34(8), 2025; after W. Kabsch and C. Sander, Biopolymers 22 (1983) 2577-2637.
 *
 * The labels are those of DSSP 4:
 * - G, H, I: 3-10, alpha and pi helices;
 * - P: PPII helices;
 * - B, E: beta bridge and extended strand;
 * - S: bend;
 * - T: turn.
 *
 * The engine is DSSP 4.5.5 itself (SSE_DSSP4_upstream.hpp, BSD-2-Clause), fed with N, CA, C and O:
 * the labels and H-bonds are those `mkdssp` gives on the same coordinates, without a file, a process or
 * libcifpp.
 */

namespace SBL
{
namespace CSB
{

enum SSE_DSSP {SSE_DSSP_G, SSE_DSSP_H, SSE_DSSP_I, SSE_DSSP_P, SSE_DSSP_B, SSE_DSSP_E, SSE_DSSP_S, SSE_DSSP_T, SSE_DSSP_C};

//! DSSP letter of a label: G, H, I, P, B, E, S, T, or '-' for SSE_DSSP_C (no structure).
inline char sse_dssp_letter(SSE_DSSP label)
{
    static const char letters[] = "GHIPBESTC";
    return label == SSE_DSSP_C ? '-' : letters[label];
}

//! Label of a DSSP letter; anything but G, H, I, P, B, E, S and T is SSE_DSSP_C.
inline SSE_DSSP sse_dssp_from_letter(char letter)
{
    static const std::string letters = "GHIPBEST";
    const std::size_t i = letters.find(letter);
    return i == std::string::npos || letter == 0 ? SSE_DSSP_C : static_cast<SSE_DSSP>(i);
}

//! One residue given to DSSP: its identifiers and its backbone heavy atoms.
struct DSSP4_residue
{
    char chain_id = ' ';
    int residue_seq = 0;
    char insertion_code = ' ';
    std::string residue_name; //!< Three-letter name; a proline has no amide H.
    std::array<double, 3> N = {}, CA = {}, C = {}, O = {};
};

//! One H-bond of a residue: the index of its partner in the input (-1 for none) and its energy (kcal/mol).
struct DSSP4_hbond
{
    int partner = -1;
    double energy = 0.0;
};

//! What DSSP says about one residue.
struct DSSP4_annotation
{
    char label = '?';          //!< H, B, E, G, I, P, T or S; '-' for none; '?' if not computed.
    bool break_before = false; //!< A new chain, or a gap (C-N > 2.5 A), before this residue.
    double phi = std::numeric_limits<double>::quiet_NaN(); //!< Degrees; NaN at a chain end or break.
    double psi = std::numeric_limits<double>::quiet_NaN();
    std::array<DSSP4_hbond, 2> nh_o; //!< N-H-->O: the two best acceptors of this residue's N-H.
    std::array<DSSP4_hbond, 2> o_hn; //!< O-->H-N: the two best donors to this residue's O.
    /** 3-10, alpha, pi and PP helix flags as in a DSSP file: '>' start, '<' end, 'X' both, '3', '4',
     *  '5' or 'P' inside, ' ' none. */
    std::array<char, 4> helix = {{' ', ' ', ' ', ' '}};
    //! Beta-bridge partners (the BP columns of a DSSP file): index in the input, -1 for none.
    std::array<int, 2> bridge_partner = {{-1, -1}};
    std::array<bool, 2> bridge_parallel = {{false, false}}; //!< Whether bridge_partner[k] is a parallel bridge.
    std::array<int, 2> bridge_ladder = {{0, 0}};            //!< Ladder of bridge_partner[k] (its label in a DSSP file).
    int sheet = 0;     //!< Sheet number, from 1; 0 for none.
    bool bend = false; //!< Kappa above 70 degrees.
    char amino_acid = 'X'; //!< One-letter code of the residue, 'X' if unknown.
    double tco = std::numeric_limits<double>::quiet_NaN();   //!< Cosine of the angle between C=O(i) and C=O(i-1).
    double kappa = std::numeric_limits<double>::quiet_NaN(); //!< Bend angle CA(i-2), CA(i), CA(i+2), degrees.
    double alpha = std::numeric_limits<double>::quiet_NaN(); //!< Dihedral CA(i-1), CA(i), CA(i+1), CA(i+2), degrees.
};

//! Counts and histograms of a DSSP run: the header of a DSSP file.
typedef dssp4::statistics DSSP4_statistics;

/** \brief DSSP 4 on backbone coordinates.
 *
 *  \details Residues go in chain order, the residues of one chain consecutive. Chains are named for
 *  DSSP in the order they appear, as `mkdssp` names them when it reads a PDB file.
 */
class SSE_DSSP4
{
public:
    //! Minimal number of residues in a PPII helix: 2 or 3 (the `mkdssp` default).
    int min_pp_stretch = 3;

    /** annotations[i] describes residues[i]. Returns false, with `error`, if DSSP fails.
     *  \param statistics If not null, the counts and histograms of the run. */
    bool compute(const std::vector<DSSP4_residue>& residues, std::vector<DSSP4_annotation>& annotations,
                 std::string& error, DSSP4_statistics* statistics = nullptr) const
    {
        annotations.assign(residues.size(), DSSP4_annotation());
        if(statistics)
            *statistics = DSSP4_statistics();
        if(min_pp_stretch != 2 && min_pp_stretch != 3)
        {
            error = "DSSP: the minimal PPII stretch must be 2 or 3, not " + std::to_string(min_pp_stretch) + ".";
            return false;
        }
        if(residues.empty())
            return true;

        std::vector<dssp4::backbone_residue> input(residues.size());
        std::map<char, std::string> asym_ids;
        for(std::size_t i = 0; i < residues.size(); ++i)
        {
            const DSSP4_residue& residue = residues[i];
            const bool new_chain = i == 0 || residue.chain_id != residues[i - 1].chain_id;
            if(asym_ids.find(residue.chain_id) == asym_ids.end())
                asym_ids[residue.chain_id] = asym_id(asym_ids.size());
            dssp4::backbone_residue& r = input[i];
            r.asym_id = asym_ids[residue.chain_id];
            r.seq_id = new_chain ? 1 : input[i - 1].seq_id + 1;
            r.auth_asym_id = std::string(1, residue.chain_id);
            r.auth_seq_id = residue.residue_seq;
            r.pdb_ins_code = residue.insertion_code == ' ' ? std::string() : std::string(1, residue.insertion_code);
            r.compound_id = residue.residue_name;
            r.N = to_float(residue.N);
            r.CA = to_float(residue.CA);
            r.C = to_float(residue.C);
            r.O = to_float(residue.O);
        }

        try
        {
            const dssp4::dssp result(input, min_pp_stretch);
            // DSSP keeps every residue, since each has its four atoms: the i-th one is residues[i].
            std::map<int, int> index_of_nr;
            int i = 0;
            for(auto info : result)
                index_of_nr[info.nr()] = i++;
            if(i != static_cast<int>(residues.size()))
            {
                error = "DSSP returned " + std::to_string(i) + " residues for " + std::to_string(residues.size()) + ".";
                return false;
            }
            const auto partner = [&](const dssp4::dssp::residue_info& info) -> int
            {
                return info ? index_of_nr.at(info.nr()) : -1;
            };
            i = 0;
            for(auto info : result)
            {
                DSSP4_annotation& a = annotations[i];
                const char type = static_cast<char>(info.type());
                a.label = type == ' ' ? '-' : type;
                a.break_before = i > 0 && info.chain_break() != dssp4::dssp::chain_break_type::None;
                if(info.phi())
                    a.phi = *info.phi();
                if(info.psi())
                    a.psi = *info.psi();
                if(info.tco())
                    a.tco = *info.tco();
                if(info.kappa())
                    a.kappa = *info.kappa();
                if(info.alpha())
                    a.alpha = *info.alpha();
                a.sheet = info.sheet();
                a.bend = info.bend();
                a.amino_acid = info.compound_letter();
                for(int k = 0; k < 2; ++k)
                {
                    const auto [acceptor, acceptor_energy] = info.acceptor(k);
                    a.nh_o[k].partner = partner(acceptor);
                    a.nh_o[k].energy = acceptor_energy;
                    const auto [donor, donor_energy] = info.donor(k);
                    a.o_hn[k].partner = partner(donor);
                    a.o_hn[k].energy = donor_energy;
                }
                for(int k = 0; k < 2; ++k)
                {
                    const auto [bridge, ladder, parallel] = info.bridge_partner(k);
                    a.bridge_ladder[k] = ladder;
                    a.bridge_partner[k] = partner(bridge);
                    a.bridge_parallel[k] = a.bridge_partner[k] >= 0 && parallel;
                }
                const dssp4::dssp::helix_type types[] = {dssp4::dssp::helix_type::_3_10, dssp4::dssp::helix_type::alpha,
                                                         dssp4::dssp::helix_type::pi, dssp4::dssp::helix_type::pp};
                for(int k = 0; k < 4; ++k)
                    a.helix[k] = helix_flag(info.helix(types[k]), k == 3 ? 'P' : static_cast<char>('3' + k));
                ++i;
            }
            if(statistics)
                *statistics = result.get_statistics();
        }
        catch(const std::exception& e)
        {
            error = std::string("DSSP: ") + e.what();
            return false;
        }
        return true;
    }

    //! The labels, one letter per residue.
    static std::string labels(const std::vector<DSSP4_annotation>& annotations)
    {
        std::string result;
        result.reserve(annotations.size());
        for(const DSSP4_annotation& a : annotations)
            result += a.label;
        return result;
    }

private:
    static std::array<float, 3> to_float(const std::array<double, 3>& p)
    {
        return {{static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])}};
    }

    //! A, B, ..., Z, then Z0026, Z0027, ...: sorts in the order the chains appear.
    static std::string asym_id(std::size_t k)
    {
        if(k < 26)
            return std::string(1, static_cast<char>('A' + k));
        std::string digits = std::to_string(k);
        return "Z" + std::string(digits.size() < 4 ? 4 - digits.size() : 0, '0') + digits;
    }

    static char helix_flag(dssp4::dssp::helix_position_type flag, char middle)
    {
        switch(flag)
        {
        case dssp4::dssp::helix_position_type::Start: return '>';
        case dssp4::dssp::helix_position_type::End: return '<';
        case dssp4::dssp::helix_position_type::StartAndEnd: return 'X';
        case dssp4::dssp::helix_position_type::Middle: return middle;
        default: return ' ';
        }
    }
};

} // namespace CSB
} // namespace SBL

#endif // SBL_CSB_SSE_DSSP4_HPP
