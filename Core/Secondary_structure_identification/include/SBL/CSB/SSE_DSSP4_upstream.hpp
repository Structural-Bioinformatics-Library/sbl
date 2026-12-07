/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

/*
 * Modified for the SBL (Structural Bioinformatics Library) from DSSP 4.5.5,
 * https://github.com/PDB-REDO/dssp, tag v4.5.5 (commit 73e7cd950090e44e7853da250d2dd09853f8b9a7),
 * files libdssp/include/dssp.hpp and libdssp/src/dssp.cpp. The license above applies to this file;
 * its full text is in Core/Secondary_structure_identification/LICENSE-DSSP.txt.
 *
 * Changes:
 *  - one header, in namespace SBL::CSB::dssp4; functions defined outside their class are inline and
 *    the constants are inline constexpr;
 *  - input: dssp and DSSP_impl are built from a vector of backbone_residue (N, CA, C, O and the residue
 *    identifiers) instead of a cif::datablock or cif::mm::structure, so that libcifpp is not needed;
 *    a constructor from backbone_residue replaces residue::addAtom(cif::row_handle);
 *  - removed: the disulfide lookup in struct_conn (SS bonds only rename cysteines in the sequence
 *    column), surface accessibility, chi angles and chiral volumes (side chains are not read), the PDB
 *    header lines, the legacy and mmCIF writers, verbose logging and progress bars;
 *  - the dssp constructor releases its implementation if the calculation throws.
 * The secondary structure assignment (H-bond energies, bridges, ladders, sheets, helices, polyproline
 * helices, turns and bends) is unchanged.
 */

#ifndef SBL_CSB_SSE_DSSP4_UPSTREAM_HPP
#define SBL_CSB_SSE_DSSP4_UPSTREAM_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <iterator>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#ifdef near
# undef near
#endif

namespace SBL
{
namespace CSB
{
namespace dssp4
{

// SBL: the input of dssp, one per residue, in chain order. Residues of one chain are consecutive, and
// chains sort by asym_id in the order they appear (as libcifpp's label_asym_id do).
struct backbone_residue
{
	std::string asym_id;      // label_asym_id
	int seq_id = 0;           // label_seq_id: 1, 2, ... along the chain
	std::string auth_asym_id; // also the PDB strand id
	int auth_seq_id = 0;      // also the PDB seq num
	std::string pdb_ins_code; // empty for none
	std::string compound_id;  // three-letter residue name
	std::array<float, 3> N = {}, CA = {}, C = {}, O = {};
};

class dssp
{
  public:
	struct residue;

	enum class structure_type : char
	{
		Loop = ' ',
		Alphahelix = 'H',
		Betabridge = 'B',
		Strand = 'E',
		Helix_3 = 'G',
		Helix_5 = 'I',
		Helix_PPII = 'P',
		Turn = 'T',
		Bend = 'S'
	};

	enum class helix_type
	{
		_3_10,
		alpha,
		pi,
		pp
	};

	enum class helix_position_type
	{
		None,
		Start,
		End,
		StartAndEnd,
		Middle
	};

	static constexpr size_t kHistogramSize = 30;

	struct statistics
	{
		struct
		{
			uint32_t residues, chains, SS_bridges, intra_chain_SS_bridges, H_bonds;
			uint32_t H_bonds_in_antiparallel_bridges, H_bonds_in_parallel_bridges;
			uint32_t H_Bonds_per_distance[11];
		} count;

		double accessible_surface;

		struct
		{
			uint32_t residues_per_alpha_helix[kHistogramSize];
			uint32_t parallel_bridges_per_ladder[kHistogramSize];
			uint32_t antiparallel_bridges_per_ladder[kHistogramSize];
			uint32_t ladders_per_sheet[kHistogramSize];
		} histogram;
	};

	enum class chain_break_type
	{
		None,
		NewChain,
		Gap
	};

	// SBL: from backbone residues, in place of the cif::datablock and cif::mm::structure constructors.
	dssp(const std::vector<backbone_residue> &residues, int min_poly_proline_stretch_length);

	~dssp();

	dssp(const dssp &) = delete;
	dssp &operator=(const dssp &) = delete;

	statistics get_statistics() const;

	class iterator;
	using res_iterator = typename std::vector<residue>::iterator;

	class residue_info
	{
	  public:
		friend class iterator;

		residue_info() = default;
		residue_info(const residue_info &rhs) = default;
		residue_info &operator=(const residue_info &rhs) = default;

		explicit operator bool() const { return not empty(); }
		bool empty() const { return m_impl == nullptr; }

		std::string asym_id() const;
		int seq_id() const;
		std::string alt_id() const;
		std::string compound_id() const;
		char compound_letter() const; // Single letter for residue compound type, or 'X' in case it is not known

		std::string auth_asym_id() const;
		int auth_seq_id() const;

		std::string pdb_strand_id() const;
		int pdb_seq_num() const;
		std::string pdb_ins_code() const;

		std::optional<float> alpha() const;
		std::optional<float> kappa() const;
		std::optional<float> phi() const;
		std::optional<float> psi() const;
		std::optional<float> tco() const;
		std::optional<float> omega() const;

		bool is_pre_pro() const;
		bool is_cis() const { return std::abs(omega().value_or(360)) < 30.0f; }

		std::tuple<float, float, float> ca_location() const;

		chain_break_type chain_break() const;

		/// \brief the internal number in DSSP
		int nr() const;

		structure_type type() const;

		int ssBridgeNr() const;

		helix_position_type helix(helix_type helixType) const;

		bool is_alpha_helix_end_before_start() const;

		bool bend() const;

		/// \brief returns resinfo, ladder and parallel
		std::tuple<residue_info, int, bool> bridge_partner(int i) const;

		int sheet() const;
		int strand() const;

		/// \brief return resinfo and the energy of the bond
		std::tuple<residue_info, double> acceptor(int i) const;
		std::tuple<residue_info, double> donor(int i) const;

		/// \brief Simple compare equals
		bool operator==(const residue_info &rhs) const
		{
			return m_impl == rhs.m_impl;
		}

		/// \brief Returns \result true if there is a bond between two residues
		friend bool test_bond(residue_info const &a, residue_info const &b);

		residue_info next() const;

	  private:
		residue_info(residue *res)
			: m_impl(res)
		{
		}

		residue *m_impl = nullptr;
	};

	class iterator
	{
	  public:
		using iterator_category = std::bidirectional_iterator_tag;
		using value_type = residue_info;
		using difference_type = std::ptrdiff_t;
		using pointer = value_type *;
		using reference = value_type &;

		iterator(const iterator &i) = default;
		iterator(residue *res);
		iterator &operator=(const iterator &i) = default;

		reference operator*() { return m_current; }
		pointer operator->() { return &m_current; }

		iterator &operator++();
		iterator operator++(int)
		{
			auto tmp(*this);
			this->operator++();
			return tmp;
		}

		iterator &operator--();
		iterator operator--(int)
		{
			auto tmp(*this);
			this->operator--();
			return tmp;
		}

		bool operator==(const iterator &rhs) const { return m_current.m_impl == rhs.m_current.m_impl; }
		bool operator!=(const iterator &rhs) const { return m_current.m_impl != rhs.m_current.m_impl; }

	  private:
		residue_info m_current;
	};

	using value_type = residue_info;

	// To access residue info by key, i.e. LabelAsymID and LabelSeqID
	using key_type = std::tuple<std::string, int>;

	iterator begin() const;
	iterator end() const;

	residue_info operator[](const key_type &key) const;

	bool empty() const { return begin() == end(); }

  private:
	struct DSSP_impl *m_impl;
};

using residue = dssp::residue;
using statistics = dssp::statistics;
using structure_type = dssp::structure_type;
using helix_type = dssp::helix_type;
using helix_position_type = dssp::helix_position_type;
using chain_break_type = dssp::chain_break_type;

// --------------------------------------------------------------------

inline constexpr double
	kPI = 3.141592653589793238462643383279502884;

struct point
{
	float mX, mY, mZ;
};

inline point operator-(const point &lhs, const point &rhs)
{
	return { lhs.mX - rhs.mX, lhs.mY - rhs.mY, lhs.mZ - rhs.mZ };
}

inline point operator*(const point &lhs, float rhs)
{
	return { lhs.mX * rhs, lhs.mY * rhs, lhs.mZ * rhs };
}

inline float distance_sq(const point &a, const point &b)
{
	return (a.mX - b.mX) * (a.mX - b.mX) +
	       (a.mY - b.mY) * (a.mY - b.mY) +
	       (a.mZ - b.mZ) * (a.mZ - b.mZ);
}

inline float distance(const point &a, const point &b)
{
	return std::sqrt(distance_sq(a, b));
}

inline float dot_product(const point &a, const point &b)
{
	return a.mX * b.mX + a.mY * b.mY + a.mZ * b.mZ;
}

inline point cross_product(const point &a, const point &b)
{
	return {
		a.mY * b.mZ - b.mY * a.mZ,
		a.mZ * b.mX - b.mZ * a.mX,
		a.mX * b.mY - b.mX * a.mY
	};
}

inline float dihedral_angle(const point &p1, const point &p2, const point &p3, const point &p4)
{
	point v12 = p1 - p2; // vector from p2 to p1
	point v43 = p4 - p3; // vector from p3 to p4

	point z = p2 - p3; // vector from p3 to p2

	point p = cross_product(z, v12);
	point x = cross_product(z, v43);
	point y = cross_product(z, x);

	float u = dot_product(x, x);
	float v = dot_product(y, y);

	float result = 360;
	if (u > 0 and v > 0)
	{
		u = dot_product(p, x) / std::sqrt(u);
		v = dot_product(p, y) / std::sqrt(v);
		if (u != 0 or v != 0)
			result = std::atan2(v, u) * 180.f / static_cast<float>(kPI);
	}

	return result;
}

inline float cosinus_angle(const point &p1, const point &p2, const point &p3, const point &p4)
{
	point v12 = p1 - p2;
	point v34 = p3 - p4;

	float result = 0;

	float x = dot_product(v12, v12) * dot_product(v34, v34);
	if (x > 0)
		result = dot_product(v12, v34) / std::sqrt(x);

	return result;
}

enum residue_type : char
{
	kUnknownResidue = 'X',

	//
	kAlanine = 'A',       //	ala
	kArginine = 'R',      //	arg
	kAsparagine = 'N',    //	asn
	kAsparticAcid = 'D',  //	asp
	kCysteine = 'C',      //	cys
	kGlutamicAcid = 'E',  //	glu
	kGlutamine = 'Q',     //	gln
	kGlycine = 'G',       //	gly
	kHistidine = 'H',     //	his
	kIsoleucine = 'I',    //	ile
	kLeucine = 'L',       //	leu
	kLysine = 'K',        //	lys
	kMethionine = 'M',    //	met
	kPhenylalanine = 'F', //	phe
	kProline = 'P',       //	pro
	kSerine = 'S',        //	ser
	kThreonine = 'T',     //	thr
	kTryptophan = 'W',    //	trp
	kTyrosine = 'Y',      //	tyr
	kValine = 'V',        //	val
};

struct residue_name_entry
{
	residue_type type;
	char name[4];
};

inline constexpr residue_name_entry kResidueInfo[] = {
	{ kUnknownResidue, "UNK" },
	{ kAlanine, "ALA" },
	{ kArginine, "ARG" },
	{ kAsparagine, "ASN" },
	{ kAsparticAcid, "ASP" },
	{ kCysteine, "CYS" },
	{ kGlutamicAcid, "GLU" },
	{ kGlutamine, "GLN" },
	{ kGlycine, "GLY" },
	{ kHistidine, "HIS" },
	{ kIsoleucine, "ILE" },
	{ kLeucine, "LEU" },
	{ kLysine, "LYS" },
	{ kMethionine, "MET" },
	{ kPhenylalanine, "PHE" },
	{ kProline, "PRO" },
	{ kSerine, "SER" },
	{ kThreonine, "THR" },
	{ kTryptophan, "TRP" },
	{ kTyrosine, "TYR" },
	{ kValine, "VAL" }
};

constexpr residue_type MapResidue(std::string_view inName)
{
	residue_type result = kUnknownResidue;

	for (auto &ri : kResidueInfo)
	{
		if (inName == ri.name)
		{
			result = ri.type;
			break;
		}
	}

	return result;
}

struct HBond
{
	residue *res;
	double energy;
};

enum class bridge_type
{
	None,
	Parallel,
	AntiParallel
};

struct bridge
{
	bridge_type type;
	uint32_t sheet, ladder;
	std::set<bridge *> link;
	std::deque<uint32_t> i, j;
	std::string chainI, chainJ;

	bool operator<(const bridge &b) const { return chainI < b.chainI or (chainI == b.chainI and i.front() < b.i.front()); }
};

struct bridge_partner
{
	residue *m_residue;
	uint32_t ladder;
	bool parallel;
};

// --------------------------------------------------------------------

inline constexpr float
	// kSSBridgeDistance = 3.0f,
	kMinimalDistance = 0.5f,
	kMinimalCADistance = 9.0f,
	kMinHBondEnergy = -9.9f,
	kMaxHBondEnergy = -0.5f,
	kCouplingConstant = -27.888f, //	= -332 * 0.42 * 0.2
	kMaxPeptideBondLength = 2.5f;

inline constexpr float
	kRadiusN = 1.65f,
	kRadiusCA = 1.87f,
	kRadiusC = 1.76f,
	kRadiusO = 1.4f,
	kRadiusSideAtom = 1.8f,
	kRadiusWater = 1.4f;

struct dssp::residue
{
	residue(residue &&) = default;
	residue &operator=(residue &&) = default;

	// SBL: one residue from its backbone, in place of the constructor from the PDB strand id, seq num and
	// ins code followed by addAtom(cif::row_handle) for each of its atom_site rows.
	residue(const backbone_residue &input)
		: mPDBStrandID(input.auth_asym_id)
		, mPDBSeqNum(input.auth_seq_id)
		, mPDBInsCode(input.pdb_ins_code)
		, mChainBreak(chain_break_type::None)
	{
		mAsymID = input.asym_id;
		mCompoundID = input.compound_id;
		mSeqID = input.seq_id;

		mAuthSeqID = input.auth_seq_id;
		mAuthAsymID = input.auth_asym_id;

		mType = MapResidue(mCompoundID);

		mCAlpha = { input.CA[0], input.CA[1], input.CA[2] };
		mC = { input.C[0], input.C[1], input.C[2] };
		mH = mN = { input.N[0], input.N[1], input.N[2] };
		mO = { input.O[0], input.O[1], input.O[2] };
		m_seen = 1 bitor 2 bitor 4 bitor 8;
	}

	void finish()
	{
		const int kSeenAll = (1 bitor 2 bitor 4 bitor 8);
		mComplete = (m_seen bitand kSeenAll) == kSeenAll;
	}

	void assignHydrogen()
	{
		// assign the Hydrogen
		mH = mN;

		if (mType != kProline and mPrev != nullptr)
		{
			auto pc = mPrev->mC;
			auto po = mPrev->mO;

			float CODistance = static_cast<float>(distance(pc, po));

			mH.mX += (pc.mX - po.mX) / CODistance;
			mH.mY += (pc.mY - po.mY) / CODistance;
			mH.mZ += (pc.mZ - po.mZ) / CODistance;
		}
	}

	void SetSecondaryStructure(structure_type inSS) { mSecondaryStructure = inSS; }
	structure_type GetSecondaryStructure() const { return mSecondaryStructure; }

	void SetBetaPartner(uint32_t n, residue &inResidue, uint32_t inLadder, bool inParallel)
	{
		assert(n == 0 or n == 1);

		mBetaPartner[n].m_residue = &inResidue;
		mBetaPartner[n].ladder = inLadder;
		mBetaPartner[n].parallel = inParallel;
	}

	bridge_partner GetBetaPartner(uint32_t n) const
	{
		assert(n == 0 or n == 1);
		return mBetaPartner[n];
	}

	void SetSheet(uint32_t inSheet) { mSheet = inSheet; }
	uint32_t GetSheet() const { return mSheet; }

	void SetStrand(uint32_t inStrand) { mStrand = inStrand; }
	uint32_t GetStrand() const { return mStrand; }

	bool IsBend() const { return mBend; }
	void SetBend(bool inBend) { mBend = inBend; }

	helix_position_type GetHelixFlag(helix_type helixType) const
	{
		size_t stride = static_cast<size_t>(helixType);
		assert(stride < 4);
		return mHelixFlags[stride];
	}

	bool IsHelixStart(helix_type helixType) const
	{
		size_t stride = static_cast<size_t>(helixType);
		assert(stride < 4);
		return mHelixFlags[stride] == helix_position_type::Start or mHelixFlags[stride] == helix_position_type::StartAndEnd;
	}

	void SetHelixFlag(helix_type helixType, helix_position_type inHelixFlag)
	{
		size_t stride = static_cast<size_t>(helixType);
		assert(stride < 4);
		mHelixFlags[stride] = inHelixFlag;
	}

	void SetSSBridgeNr(uint8_t inBridgeNr)
	{
		if (mType != kCysteine)
			throw std::runtime_error("Only cysteine residues can form sulphur bridges");
		mSSBridgeNr = inBridgeNr;
	}

	uint8_t GetSSBridgeNr() const
	{
		if (mType != kCysteine)
			throw std::runtime_error("Only cysteine residues can form sulphur bridges");
		return mSSBridgeNr;
	}

	residue *mNext = nullptr;
	residue *mPrev = nullptr;

	// const Monomer &mM;

	std::string mAsymID;
	int mSeqID;
	std::string mCompoundID;
	std::string mAltID;
	int mNumber;
	bool mComplete = false;

	std::string mAuthAsymID;
	int mAuthSeqID;

	std::string mPDBStrandID;
	int mPDBSeqNum;
	std::string mPDBInsCode;

	point mCAlpha, mC, mN, mO, mH;

	// float mAlpha = 360, mKappa = 360, mPhi = 360, mPsi = 360, mTCO = 0, mOmega = 360;
	std::optional<float> mAlpha, mKappa, mPhi, mPsi, mTCO, mOmega;

	residue_type mType;
	uint8_t mSSBridgeNr = 0;
	structure_type mSecondaryStructure = structure_type::Loop;
	HBond mHBondDonor[2] = {}, mHBondAcceptor[2] = {};
	bridge_partner mBetaPartner[2] = {};
	uint32_t mSheet = 0;
	uint32_t mStrand = 0;                                                                                                                                // Added to ease the writing of mmCIF's struct_sheet and friends
	helix_position_type mHelixFlags[4] = { helix_position_type::None, helix_position_type::None, helix_position_type::None, helix_position_type::None }; //
	bool mBend = false;
	chain_break_type mChainBreak = chain_break_type::None;

	int m_seen = 0;
};

// --------------------------------------------------------------------
// TODO: use the angle to improve bond energy calculation.

inline double CalculateHBondEnergy(residue &inDonor, residue &inAcceptor)
{
	double result = 0;

	if (inDonor.mType != kProline)
	{
		double distanceHO = distance(inDonor.mH, inAcceptor.mO);
		double distanceHC = distance(inDonor.mH, inAcceptor.mC);
		double distanceNC = distance(inDonor.mN, inAcceptor.mC);
		double distanceNO = distance(inDonor.mN, inAcceptor.mO);

		if (distanceHO < kMinimalDistance or distanceHC < kMinimalDistance or distanceNC < kMinimalDistance or distanceNO < kMinimalDistance)
			result = kMinHBondEnergy;
		else
			result = kCouplingConstant / distanceHO - kCouplingConstant / distanceHC + kCouplingConstant / distanceNC - kCouplingConstant / distanceNO;

		// DSSP compatibility mode:
		result = std::round(result * 1000) / 1000;

		if (result < kMinHBondEnergy)
			result = kMinHBondEnergy;
	}

	// update donor
	if (result < inDonor.mHBondAcceptor[0].energy)
	{
		inDonor.mHBondAcceptor[1] = inDonor.mHBondAcceptor[0];
		inDonor.mHBondAcceptor[0].res = &inAcceptor;
		inDonor.mHBondAcceptor[0].energy = result;
	}
	else if (result < inDonor.mHBondAcceptor[1].energy)
	{
		inDonor.mHBondAcceptor[1].res = &inAcceptor;
		inDonor.mHBondAcceptor[1].energy = result;
	}

	// and acceptor
	if (result < inAcceptor.mHBondDonor[0].energy)
	{
		inAcceptor.mHBondDonor[1] = inAcceptor.mHBondDonor[0];
		inAcceptor.mHBondDonor[0].res = &inDonor;
		inAcceptor.mHBondDonor[0].energy = result;
	}
	else if (result < inAcceptor.mHBondDonor[1].energy)
	{
		inAcceptor.mHBondDonor[1].res = &inDonor;
		inAcceptor.mHBondDonor[1].energy = result;
	}

	return result;
}

// --------------------------------------------------------------------

inline void CalculateHBondEnergies(std::vector<residue> &inResidues, std::vector<std::tuple<uint32_t, uint32_t>> &q)
{
	for (const auto &[i, j] : q)
	{
		auto &ri = inResidues[i];
		auto &rj = inResidues[j];

		CalculateHBondEnergy(ri, rj);
		if (j != i + 1)
			CalculateHBondEnergy(rj, ri);
	}
}

// --------------------------------------------------------------------

inline bool NoChainBreak(const residue *a, const residue *b)
{
	bool result = a->mAsymID == b->mAsymID;
	for (auto r = a; result and r != b; r = r->mNext)
	{
		auto next = r->mNext;
		if (next == nullptr)
			result = false;
		else
			result = next->mNumber == r->mNumber + 1;
	}
	return result;
}

inline bool NoChainBreak(const residue &a, const residue &b)
{
	return NoChainBreak(&a, &b);
}

// --------------------------------------------------------------------

inline bool TestBond(const residue *a, const residue *b)
{
	return (a->mHBondAcceptor[0].res == b and a->mHBondAcceptor[0].energy < kMaxHBondEnergy) or
	       (a->mHBondAcceptor[1].res == b and a->mHBondAcceptor[1].energy < kMaxHBondEnergy);
}

inline bool test_bond(dssp::residue_info const &a, dssp::residue_info const &b)
{
	return a and b and TestBond(a.m_impl, b.m_impl);
}

// --------------------------------------------------------------------

inline bridge_type TestBridge(const residue &r1, const residue &r2)
{                                           // I.	a	d	II.	a	d		parallel
	auto a = r1.mPrev;                      //		  \			  /
	auto b = &r1;                           //		b	e		b	e
	auto c = r1.mNext;                      // 		  /			  \                      ..
	auto d = r2.mPrev;                      //		c	f		c	f
	auto e = &r2;                           //
	auto f = r2.mNext;                      // III.	a <- f	IV. a	  f		antiparallel
	                                        //
	bridge_type result = bridge_type::None; //		b	 e      b <-> e
	                                        //
	                                        //		c -> d		c     d

	if (a and c and NoChainBreak(a, c) and d and f and NoChainBreak(d, f))
	{
		if ((TestBond(c, e) and TestBond(e, a)) or (TestBond(f, b) and TestBond(b, d)))
			result = bridge_type::Parallel;
		else if ((TestBond(c, d) and TestBond(f, a)) or (TestBond(e, b) and TestBond(b, e)))
			result = bridge_type::AntiParallel;
	}

	return result;
}

// --------------------------------------------------------------------
// return true if any of the residues in bridge a is identical to any of the residues in bridge b
inline bool Linked(const bridge &a, const bridge &b)
{
	return find_first_of(a.i.begin(), a.i.end(), b.i.begin(), b.i.end()) != a.i.end() or
	       find_first_of(a.i.begin(), a.i.end(), b.j.begin(), b.j.end()) != a.i.end() or
	       find_first_of(a.j.begin(), a.j.end(), b.i.begin(), b.i.end()) != a.j.end() or
	       find_first_of(a.j.begin(), a.j.end(), b.j.begin(), b.j.end()) != a.j.end();
}

// --------------------------------------------------------------------

inline void CalculateBetaSheets(std::vector<residue> &inResidues, statistics &stats, std::vector<std::tuple<uint32_t, uint32_t>> &q)
{
	// Calculate Bridges
	std::vector<bridge> bridges;

	for (const auto &[i, j] : q)
	{
		auto &ri = inResidues[i];
		auto &rj = inResidues[j];

		bridge_type type = TestBridge(ri, rj);
		if (type == bridge_type::None)
			continue;

		bool found = false;
		for (bridge &bridge : bridges)
		{
			if (type != bridge.type or i != bridge.i.back() + 1)
				continue;

			if (type == bridge_type::Parallel and bridge.j.back() + 1 == j)
			{
				bridge.i.push_back(i);
				bridge.j.push_back(j);
				found = true;
				break;
			}

			if (type == bridge_type::AntiParallel and bridge.j.front() - 1 == j)
			{
				bridge.i.push_back(i);
				bridge.j.push_front(j);
				found = true;
				break;
			}
		}

		if (not found)
		{
			bridge bridge = {};

			bridge.type = type;
			bridge.i.push_back(i);
			bridge.chainI = ri.mAsymID;
			bridge.j.push_back(j);
			bridge.chainJ = rj.mAsymID;

			bridges.push_back(bridge);
		}
	}

	// extend ladders
	std::sort(bridges.begin(), bridges.end());

	for (uint32_t i = 0; i < bridges.size(); ++i)
	{
		for (uint32_t j = i + 1; j < bridges.size(); ++j)
		{
			uint32_t ibi = bridges[i].i.front();
			uint32_t iei = bridges[i].i.back();
			uint32_t jbi = bridges[i].j.front();
			uint32_t jei = bridges[i].j.back();
			uint32_t ibj = bridges[j].i.front();
			uint32_t iej = bridges[j].i.back();
			uint32_t jbj = bridges[j].j.front();
			uint32_t jej = bridges[j].j.back();

			if (bridges[i].type != bridges[j].type or
				NoChainBreak(inResidues[std::min(ibi, ibj)], inResidues[std::max(iei, iej)]) == false or
				NoChainBreak(inResidues[std::min(jbi, jbj)], inResidues[std::max(jei, jej)]) == false or
				ibj - iei >= 6 or
				(iei >= ibj and ibi <= iej))
			{
				continue;
			}

			bool bulge;
			if (bridges[i].type == bridge_type::Parallel)
				bulge = ((jbj - jei < 6 and ibj - iei < 3) or (jbj - jei < 3));
			else
				bulge = ((jbi - jej < 6 and ibj - iei < 3) or (jbi - jej < 3));

			if (bulge)
			{
				bridges[i].i.insert(bridges[i].i.end(), bridges[j].i.begin(), bridges[j].i.end());
				if (bridges[i].type == bridge_type::Parallel)
					bridges[i].j.insert(bridges[i].j.end(), bridges[j].j.begin(), bridges[j].j.end());
				else
					bridges[i].j.insert(bridges[i].j.begin(), bridges[j].j.begin(), bridges[j].j.end());
				bridges.erase(bridges.begin() + j);
				--j;
			}
		}
	}

	// Sheet
	std::set<bridge *> ladderset;
	for (bridge &bridge : bridges)
	{
		ladderset.insert(&bridge);

		size_t n = bridge.i.size();
		if (n > dssp::kHistogramSize)
			n = dssp::kHistogramSize;

		if (bridge.type == bridge_type::Parallel)
			stats.histogram.parallel_bridges_per_ladder[n - 1] += 1;
		else
			stats.histogram.antiparallel_bridges_per_ladder[n - 1] += 1;
	}

	uint32_t sheet = 1, ladder = 0;
	while (not ladderset.empty())
	{
		std::set<bridge *> sheetset;
		sheetset.insert(*ladderset.begin());
		ladderset.erase(ladderset.begin());

		bool done = false;
		while (not done)
		{
			done = true;
			for (bridge *a : sheetset)
			{
				for (bridge *b : ladderset)
				{
					if (Linked(*a, *b))
					{
						sheetset.insert(b);
						ladderset.erase(b);
						done = false;
						break;
					}
				}
				if (not done)
					break;
			}
		}

		for (bridge *bridge : sheetset)
		{
			bridge->ladder = ladder;
			bridge->sheet = sheet;
			bridge->link = sheetset;

			++ladder;
		}

		size_t nrOfLaddersPerSheet = sheetset.size();
		if (nrOfLaddersPerSheet > dssp::kHistogramSize)
			nrOfLaddersPerSheet = dssp::kHistogramSize;
		if (nrOfLaddersPerSheet == 1 and (*sheetset.begin())->i.size() > 1)
			stats.histogram.ladders_per_sheet[0] += 1;
		else if (nrOfLaddersPerSheet > 1)
			stats.histogram.ladders_per_sheet[nrOfLaddersPerSheet - 1] += 1;

		++sheet;
	}

	for (bridge &bridge : bridges)
	{
		// find out if any of the i and j set members already have
		// a bridge assigned, if so, we're assigning bridge 2

		uint32_t betai = 0, betaj = 0;

		for (uint32_t l : bridge.i)
		{
			if (inResidues[l].GetBetaPartner(0).m_residue != nullptr)
			{
				betai = 1;
				break;
			}
		}

		for (uint32_t l : bridge.j)
		{
			if (inResidues[l].GetBetaPartner(0).m_residue != nullptr)
			{
				betaj = 1;
				break;
			}
		}

		structure_type ss = structure_type::Betabridge;
		if (bridge.i.size() > 1)
			ss = structure_type::Strand;

		if (bridge.type == bridge_type::Parallel)
		{
			stats.count.H_bonds_in_parallel_bridges += bridge.i.back() - bridge.i.front() + 2;

			std::deque<uint32_t>::iterator j = bridge.j.begin();
			for (uint32_t i : bridge.i)
				inResidues[i].SetBetaPartner(betai, inResidues[*j++], bridge.ladder, true);

			j = bridge.i.begin();
			for (uint32_t i : bridge.j)
				inResidues[i].SetBetaPartner(betaj, inResidues[*j++], bridge.ladder, true);
		}
		else
		{
			stats.count.H_bonds_in_antiparallel_bridges += bridge.i.back() - bridge.i.front() + 2;

			std::deque<uint32_t>::reverse_iterator j = bridge.j.rbegin();
			for (uint32_t i : bridge.i)
				inResidues[i].SetBetaPartner(betai, inResidues[*j++], bridge.ladder, false);

			j = bridge.i.rbegin();
			for (uint32_t i : bridge.j)
				inResidues[i].SetBetaPartner(betaj, inResidues[*j++], bridge.ladder, false);
		}

		for (uint32_t i = bridge.i.front(); i <= bridge.i.back(); ++i)
		{
			if (inResidues[i].GetSecondaryStructure() != structure_type::Strand)
				inResidues[i].SetSecondaryStructure(ss);
			inResidues[i].SetSheet(bridge.sheet);
		}

		for (uint32_t i = bridge.j.front(); i <= bridge.j.back(); ++i)
		{
			if (inResidues[i].GetSecondaryStructure() != structure_type::Strand)
				inResidues[i].SetSecondaryStructure(ss);
			inResidues[i].SetSheet(bridge.sheet);
		}
	}

	// Create 'strands'. A strand is a range of residues without a gap in between
	// that belong to the same sheet.

	int strand = 0;
	for (uint32_t iSheet = 1; iSheet < sheet; ++iSheet)
	{
		int lastNr = -1;
		for (auto &res : inResidues)
		{
			if (res.mSheet != iSheet)
				continue;

			if (lastNr + 1 < res.mNumber)
				++strand;

			res.mStrand = strand;
			lastNr = res.mNumber;
		}
	}
}

// --------------------------------------------------------------------

inline void CalculateAlphaHelices(std::vector<residue> &inResidues, statistics &stats, bool inPreferPiHelices = true)
{
	// Helix and Turn
	for (helix_type helixType : { helix_type::_3_10, helix_type::alpha, helix_type::pi })
	{
		uint32_t stride = static_cast<uint32_t>(helixType) + 3;

		for (uint32_t i = 0; i + stride < inResidues.size(); ++i)
		{
			if (NoChainBreak(inResidues[i], inResidues[i + stride]) and TestBond(&inResidues[i + stride], &inResidues[i]))
			{
				inResidues[i + stride].SetHelixFlag(helixType, helix_position_type::End);
				for (uint32_t j = i + 1; j < i + stride; ++j)
				{
					if (inResidues[j].GetHelixFlag(helixType) == helix_position_type::None)
						inResidues[j].SetHelixFlag(helixType, helix_position_type::Middle);
				}

				if (inResidues[i].GetHelixFlag(helixType) == helix_position_type::End)
					inResidues[i].SetHelixFlag(helixType, helix_position_type::StartAndEnd);
				else
					inResidues[i].SetHelixFlag(helixType, helix_position_type::Start);
			}
		}
	}

	for (auto &r : inResidues)
	{
		if (r.mKappa.has_value())
			r.SetBend(*r.mKappa > 70);
	}

	for (uint32_t i = 1; i + 4 < inResidues.size(); ++i)
	{
		if (inResidues[i].IsHelixStart(helix_type::alpha) and inResidues[i - 1].IsHelixStart(helix_type::alpha))
		{
			for (uint32_t j = i; j <= i + 3; ++j)
				inResidues[j].SetSecondaryStructure(structure_type::Alphahelix);
		}
	}

	for (uint32_t i = 1; i + 3 < inResidues.size(); ++i)
	{
		if (inResidues[i].IsHelixStart(helix_type::_3_10) and inResidues[i - 1].IsHelixStart(helix_type::_3_10))
		{
			bool empty = true;
			for (uint32_t j = i; empty and j <= i + 2; ++j)
				empty = inResidues[j].GetSecondaryStructure() == structure_type::Loop or inResidues[j].GetSecondaryStructure() == structure_type::Helix_3;
			if (empty)
			{
				for (uint32_t j = i; j <= i + 2; ++j)
					inResidues[j].SetSecondaryStructure(structure_type::Helix_3);
			}
		}
	}

	for (uint32_t i = 1; i + 5 < inResidues.size(); ++i)
	{
		if (inResidues[i].IsHelixStart(helix_type::pi) and inResidues[i - 1].IsHelixStart(helix_type::pi))
		{
			bool empty = true;
			for (uint32_t j = i; empty and j <= i + 4; ++j)
				empty = inResidues[j].GetSecondaryStructure() == structure_type::Loop or inResidues[j].GetSecondaryStructure() == structure_type::Helix_5 or
				        (inPreferPiHelices and inResidues[j].GetSecondaryStructure() == structure_type::Alphahelix);
			if (empty)
			{
				for (uint32_t j = i; j <= i + 4; ++j)
					inResidues[j].SetSecondaryStructure(structure_type::Helix_5);
			}
		}
	}

	for (uint32_t i = 1; i + 1 < inResidues.size(); ++i)
	{
		if (inResidues[i].GetSecondaryStructure() == structure_type::Loop)
		{
			bool isTurn = false;
			for (helix_type helixType : { helix_type::_3_10, helix_type::alpha, helix_type::pi })
			{
				uint32_t stride = 3 + static_cast<uint32_t>(helixType);
				for (uint32_t k = 1; k < stride and not isTurn; ++k)
					isTurn = (i >= k) and inResidues[i - k].IsHelixStart(helixType);
			}

			if (isTurn)
				inResidues[i].SetSecondaryStructure(structure_type::Turn);
			else if (inResidues[i].IsBend())
				inResidues[i].SetSecondaryStructure(structure_type::Bend);
		}
	}

	std::string asym;
	size_t helixLength = 0;
	for (auto &r : inResidues)
	{
		if (r.mAsymID != asym)
		{
			helixLength = 0;
			asym = r.mAsymID;
		}

		if (r.GetSecondaryStructure() == structure_type::Alphahelix)
			++helixLength;
		else if (helixLength > 0)
		{
			if (helixLength > dssp::kHistogramSize)
				helixLength = dssp::kHistogramSize;

			stats.histogram.residues_per_alpha_helix[helixLength - 1] += 1;
			helixLength = 0;
		}
	}
}

// --------------------------------------------------------------------

inline void CalculatePPHelices(std::vector<residue> &inResidues, statistics &stats, int stretch_length)
{
	size_t N = inResidues.size();

	const float epsilon = 29;
	const float phi_min = -75 - epsilon;
	const float phi_max = -75 + epsilon;
	const float psi_min = 145 - epsilon;
	const float psi_max = 145 + epsilon;

	std::vector<float> phi(N), psi(N);

	for (uint32_t i = 1; i + 1 < inResidues.size(); ++i)
	{
		phi[i] = static_cast<float>(inResidues[i].mPhi.value_or(360));
		psi[i] = static_cast<float>(inResidues[i].mPsi.value_or(360));
	}

	for (uint32_t i = 1; i + 3 < inResidues.size(); ++i)
	{
		switch (stretch_length)
		{
			case 2:
			{
				if (phi_min > phi[i + 0] or phi[i + 0] > phi_max or
					phi_min > phi[i + 1] or phi[i + 1] > phi_max)
					continue;

				if (psi_min > psi[i + 0] or psi[i + 0] > psi_max or
					psi_min > psi[i + 1] or psi[i + 1] > psi_max)
					continue;

				// auto phi_avg = (phi[i + 0] + phi[i + 1]) / 2;
				// auto phi_sq = (phi[i + 0] - phi_avg) * (phi[i + 0] - phi_avg) +
				// 			  (phi[i + 1] - phi_avg) * (phi[i + 1] - phi_avg);

				// if (phi_sq >= 200)
				// 	continue;

				// auto psi_avg = (psi[i + 0] + psi[i + 1]) / 2;
				// auto psi_sq = (psi[i + 0] - psi_avg) * (psi[i + 0] - psi_avg) +
				// 			  (psi[i + 1] - psi_avg) * (psi[i + 1] - psi_avg);

				// if (psi_sq >= 200)
				// 	continue;

				switch (inResidues[i].GetHelixFlag(helix_type::pp))
				{
					case helix_position_type::None:
						inResidues[i].SetHelixFlag(helix_type::pp, helix_position_type::Start);
						break;

					case helix_position_type::End:
						inResidues[i].SetHelixFlag(helix_type::pp, helix_position_type::Middle);
						break;

					default:
						break;
				}

				inResidues[i + 1].SetHelixFlag(helix_type::pp, helix_position_type::End);

				if (inResidues[i].GetSecondaryStructure() == structure_type::Loop)
					inResidues[i].SetSecondaryStructure(structure_type::Helix_PPII);
				if (inResidues[i + 1].GetSecondaryStructure() == structure_type::Loop)
					inResidues[i + 1].SetSecondaryStructure(structure_type::Helix_PPII);
			}
			break;

			case 3:
			{
				if (phi_min > phi[i + 0] or phi[i + 0] > phi_max or
					phi_min > phi[i + 1] or phi[i + 1] > phi_max or
					phi_min > phi[i + 2] or phi[i + 2] > phi_max)
					continue;

				if (psi_min > psi[i + 0] or psi[i + 0] > psi_max or
					psi_min > psi[i + 1] or psi[i + 1] > psi_max or
					psi_min > psi[i + 2] or psi[i + 2] > psi_max)
					continue;

				// auto phi_avg = (phi[i + 0] + phi[i + 1] + phi[i + 2]) / 3;
				// auto phi_sq = (phi[i + 0] - phi_avg) * (phi[i + 0] - phi_avg) +
				// 			  (phi[i + 1] - phi_avg) * (phi[i + 1] - phi_avg) +
				// 			  (phi[i + 2] - phi_avg) * (phi[i + 2] - phi_avg);

				// if (phi_sq >= 300)
				// 	continue;

				// auto psi_avg = (psi[i + 0] + psi[i + 1] + psi[i + 2]) / 3;
				// auto psi_sq = (psi[i + 0] - psi_avg) * (psi[i + 0] - psi_avg) +
				// 			  (psi[i + 1] - psi_avg) * (psi[i + 1] - psi_avg) +
				// 			  (psi[i + 2] - psi_avg) * (psi[i + 2] - psi_avg);

				// if (psi_sq >= 300)
				// 	continue;

				switch (inResidues[i].GetHelixFlag(helix_type::pp))
				{
					case helix_position_type::None:
						inResidues[i].SetHelixFlag(helix_type::pp, helix_position_type::Start);
						break;

					case helix_position_type::End:
						inResidues[i].SetHelixFlag(helix_type::pp, helix_position_type::StartAndEnd);
						break;

					default:
						break;
				}

				inResidues[i + 1].SetHelixFlag(helix_type::pp, helix_position_type::Middle);
				inResidues[i + 2].SetHelixFlag(helix_type::pp, helix_position_type::End);

				if (inResidues[i + 0].GetSecondaryStructure() == structure_type::Loop)
					inResidues[i + 0].SetSecondaryStructure(structure_type::Helix_PPII);

				if (inResidues[i + 1].GetSecondaryStructure() == structure_type::Loop)
					inResidues[i + 1].SetSecondaryStructure(structure_type::Helix_PPII);

				if (inResidues[i + 2].GetSecondaryStructure() == structure_type::Loop)
					inResidues[i + 2].SetSecondaryStructure(structure_type::Helix_PPII);

				break;
			}

			default:
				throw std::runtime_error("Unsupported stretch length");
		}
	}
}

// --------------------------------------------------------------------

struct DSSP_impl
{
	// SBL: from backbone residues, in place of (const cif::datablock &db, int model_nr, ...).
	DSSP_impl(const std::vector<backbone_residue> &residues, int min_poly_proline_stretch_length);

	void calculateSecondaryStructure();

	std::vector<residue> mResidues;
	std::vector<std::pair<residue *, residue *>> mSSBonds;
	int m_min_poly_proline_stretch_length;
	statistics mStats = {};
};

// --------------------------------------------------------------------

inline DSSP_impl::DSSP_impl(const std::vector<backbone_residue> &residues, int min_poly_proline_stretch_length)
	: m_min_poly_proline_stretch_length(min_poly_proline_stretch_length)
{
	int resNumber = 0;

	// SBL: one residue per backbone residue, in place of the pdbx_poly_seq_scheme and atom_site loops.
	mResidues.reserve(residues.size());
	for (const auto &input : residues)
		mResidues.emplace_back(input);

	for (auto &residue : mResidues)
		residue.finish();

	mResidues.erase(std::remove_if(mResidues.begin(), mResidues.end(), [](const dssp::residue &r)
						{ return not r.mComplete; }),
		mResidues.end());
	mStats.count.chains = 1;

	chain_break_type brk = chain_break_type::NewChain;
	for (size_t i = 0; i < mResidues.size(); ++i)
	{
		auto &residue = mResidues[i];
		++resNumber;

		if (i > 0)
		{
			if (distance(mResidues[i - 1].mC, mResidues[i].mN) > kMaxPeptideBondLength)
			{
				++mStats.count.chains;
				if (mResidues[i - 1].mAsymID == mResidues[i].mAsymID)
					brk = chain_break_type::Gap;
				else
					brk = chain_break_type::NewChain;

				++resNumber;
			}
		}

		residue.mChainBreak = brk;
		residue.mNumber = resNumber;

		brk = chain_break_type::None;
	}

	mStats.count.residues = static_cast<uint32_t>(mResidues.size());

	for (size_t i = 0; i + 1 < mResidues.size(); ++i)
	{
		auto &cur = mResidues[i];

		auto &next = mResidues[i + 1];
		next.mPrev = &cur;
		cur.mNext = &next;
	}

	for (size_t i = 0; i < mResidues.size(); ++i)
	{
		auto &cur = mResidues[i];

		if (i >= 2 and i + 2 < mResidues.size())
		{
			auto &prevPrev = mResidues[i - 2];
			auto &nextNext = mResidues[i + 2];

			if (NoChainBreak(prevPrev, nextNext) and prevPrev.mSeqID + 4 == nextNext.mSeqID)
			{
				float ckap = cosinus_angle(
					cur.mCAlpha,
					prevPrev.mCAlpha,
					nextNext.mCAlpha,
					cur.mCAlpha);
				float skap = std::sqrt(1 - ckap * ckap);

				auto kappa = std::atan2(skap, ckap) * static_cast<float>(180 / kPI);
				if (not std::isnan(kappa))
					cur.mKappa = kappa;
			}
		}

		if (i + 1 < mResidues.size())
		{
			auto &next = mResidues[i + 1];
			next.assignHydrogen();
			if (NoChainBreak(cur, next))
			{
				cur.mPsi = dihedral_angle(cur.mN, cur.mCAlpha, cur.mC, next.mN);
				cur.mOmega = dihedral_angle(cur.mCAlpha, cur.mC, next.mN, next.mCAlpha);
			}
		}

		if (i > 0)
		{
			auto &prev = mResidues[i - 1];
			if (NoChainBreak(prev, cur))
			{
				cur.mTCO = cosinus_angle(cur.mC, cur.mO, prev.mC, prev.mO);
				cur.mPhi = dihedral_angle(prev.mC, cur.mN, cur.mCAlpha, cur.mC);
			}
		}

		if (i >= 1 and i + 2 < mResidues.size())
		{
			auto &prev = mResidues[i - 1];
			auto &next = mResidues[i + 1];
			auto &nextNext = mResidues[i + 2];

			if (NoChainBreak(prev, nextNext))
				cur.mAlpha = dihedral_angle(prev.mCAlpha, cur.mCAlpha, next.mCAlpha, nextNext.mCAlpha);
		}
	}
}

inline void DSSP_impl::calculateSecondaryStructure()
{
	// Prefetch the c-alpha positions. No, really, that might be the trick

	std::vector<point> cAlphas;
	cAlphas.reserve(mResidues.size());
	for (auto &r : mResidues)
		cAlphas.emplace_back(r.mCAlpha);

	// Calculate the HBond energies
	std::vector<std::tuple<uint32_t, uint32_t>> near;

	for (uint32_t i = 0; i + 1 < mResidues.size(); ++i)
	{
		auto cai = cAlphas[i];

		for (uint32_t j = i + 1; j < mResidues.size(); ++j)
		{
			auto caj = cAlphas[j];

			if (distance_sq(cai, caj) > (kMinimalCADistance * kMinimalCADistance))
				continue;

			near.emplace_back(i, j);
		}
	}

	CalculateHBondEnergies(mResidues, near);
	CalculateBetaSheets(mResidues, mStats, near);
	CalculateAlphaHelices(mResidues, mStats);
	CalculatePPHelices(mResidues, mStats, m_min_poly_proline_stretch_length);

	// finish statistics
	mStats.count.SS_bridges = static_cast<uint32_t>(mSSBonds.size());

	mStats.count.intra_chain_SS_bridges = 0;
	uint8_t ssBondNr = 0;
	for (const auto &[a, b] : mSSBonds)
	{
		if (a == b)
		{
			continue;
		}

		if (a->mAsymID == b->mAsymID and NoChainBreak(a, b))
			++mStats.count.intra_chain_SS_bridges;

		a->mSSBridgeNr = b->mSSBridgeNr = ++ssBondNr;
	}

	mStats.count.H_bonds = 0;
	for (auto &r : mResidues)
	{
		auto donor = r.mHBondDonor;

		for (int i = 0; i < 2; ++i)
		{
			if (donor[i].res != nullptr and donor[i].energy < kMaxHBondEnergy)
			{
				++mStats.count.H_bonds;
				auto k = donor[i].res->mNumber - r.mNumber;
				if (k >= -5 and k <= 5)
					mStats.count.H_Bonds_per_distance[k + 5] += 1;
			}
		}
	}
}

// --------------------------------------------------------------------

inline std::string dssp::residue_info::asym_id() const
{
	return m_impl->mAsymID;
}

inline std::string dssp::residue_info::compound_id() const
{
	return m_impl->mCompoundID;
}

inline char dssp::residue_info::compound_letter() const
{
	return MapResidue(compound_id());
}

inline int dssp::residue_info::seq_id() const
{
	return m_impl->mSeqID;
}

inline std::string dssp::residue_info::alt_id() const
{
	return m_impl->mAltID;
}

inline std::string dssp::residue_info::auth_asym_id() const
{
	return m_impl->mAuthAsymID;
}

inline int dssp::residue_info::auth_seq_id() const
{
	return m_impl->mAuthSeqID;
}

inline std::string dssp::residue_info::pdb_strand_id() const
{
	return m_impl->mPDBStrandID;
}

inline int dssp::residue_info::pdb_seq_num() const
{
	return m_impl->mPDBSeqNum;
}

inline std::string dssp::residue_info::pdb_ins_code() const
{
	return m_impl->mPDBInsCode;
}

inline std::optional<float> dssp::residue_info::alpha() const
{
	return m_impl->mAlpha;
}

inline std::optional<float> dssp::residue_info::kappa() const
{
	return m_impl->mKappa;
}

inline std::optional<float> dssp::residue_info::omega() const
{
	return m_impl->mOmega;
}

inline std::optional<float> dssp::residue_info::phi() const
{
	return m_impl->mPhi;
}

inline std::optional<float> dssp::residue_info::psi() const
{
	return m_impl->mPsi;
}

inline std::optional<float> dssp::residue_info::tco() const
{
	return m_impl->mTCO;
}

inline bool dssp::residue_info::is_pre_pro() const
{
	return m_impl->mType != kProline and m_impl->mNext != nullptr and m_impl->mNext->mType == kProline;
}


inline std::tuple<float, float, float> dssp::residue_info::ca_location() const
{
	return { m_impl->mCAlpha.mX, m_impl->mCAlpha.mY, m_impl->mCAlpha.mZ };
}

inline chain_break_type dssp::residue_info::chain_break() const
{
	return m_impl->mChainBreak;
}

inline int dssp::residue_info::nr() const
{
	return m_impl->mNumber;
}

inline structure_type dssp::residue_info::type() const
{
	return m_impl->mSecondaryStructure;
}

inline int dssp::residue_info::ssBridgeNr() const
{
	return m_impl->mSSBridgeNr;
}

inline helix_position_type dssp::residue_info::helix(helix_type helixType) const
{
	return m_impl->GetHelixFlag(helixType);
}

inline bool dssp::residue_info::is_alpha_helix_end_before_start() const
{
	bool result = false;

	if (m_impl->mNext != nullptr)
		result = m_impl->GetHelixFlag(helix_type::alpha) == helix_position_type::End and m_impl->mNext->GetHelixFlag(helix_type::alpha) == helix_position_type::Start;

	return result;
}

inline bool dssp::residue_info::bend() const
{
	return m_impl->IsBend();
}

inline std::tuple<dssp::residue_info, int, bool> dssp::residue_info::bridge_partner(int i) const
{
	auto bp = m_impl->GetBetaPartner(i);

	residue_info ri(bp.m_residue);

	return std::make_tuple(std::move(ri), bp.ladder, bp.parallel);
}

inline int dssp::residue_info::sheet() const
{
	return m_impl->GetSheet();
}

inline int dssp::residue_info::strand() const
{
	return m_impl->GetStrand();
}

inline std::tuple<dssp::residue_info, double> dssp::residue_info::acceptor(int i) const
{
	auto &a = m_impl->mHBondAcceptor[i];
	return { residue_info(a.res), a.energy };
}

inline std::tuple<dssp::residue_info, double> dssp::residue_info::donor(int i) const
{
	auto &d = m_impl->mHBondDonor[i];
	return { residue_info(d.res), d.energy };
}

inline dssp::residue_info dssp::residue_info::next() const
{
	return residue_info(m_impl ? m_impl->mNext : nullptr);
}

// --------------------------------------------------------------------

inline dssp::iterator::iterator(residue *res)
	: m_current(res)
{
}

inline dssp::iterator &dssp::iterator::operator++()
{
	++m_current.m_impl;
	return *this;
}

inline dssp::iterator &dssp::iterator::operator--()
{
	--m_current.m_impl;
	return *this;
}

// --------------------------------------------------------------------

inline dssp::dssp(const std::vector<backbone_residue> &residues, int min_poly_proline_stretch)
	: m_impl(nullptr)
{
	// SBL: no surface accessibility thread; the implementation is released if the calculation throws.
	std::unique_ptr<DSSP_impl> impl(new DSSP_impl(residues, min_poly_proline_stretch));
	impl->calculateSecondaryStructure();
	m_impl = impl.release();
}

inline dssp::~dssp()
{
	delete m_impl;
}

inline dssp::iterator dssp::begin() const
{
	return iterator(m_impl->mResidues.empty() ? nullptr : m_impl->mResidues.data());
}

inline dssp::iterator dssp::end() const
{
	// careful now, MSVC is picky when it comes to dereferencing iterators that are at the end.
	residue *res = nullptr;
	if (not m_impl->mResidues.empty())
	{
		res = m_impl->mResidues.data();
		res += m_impl->mResidues.size();
	}

	return iterator(res);
}

inline dssp::residue_info dssp::operator[](const key_type &key) const
{
	auto i = std::find_if(begin(), end(),
		[key](const residue_info &res)
		{ return res.asym_id() == std::get<0>(key) and res.seq_id() == std::get<1>(key); });

	if (i == end())
		throw std::out_of_range("Could not find residue with supplied key");

	return *i;
}

inline dssp::statistics dssp::get_statistics() const
{
	return m_impl->mStats;
}

} // namespace dssp4
} // namespace CSB
} // namespace SBL

#endif // SBL_CSB_SSE_DSSP4_UPSTREAM_HPP
