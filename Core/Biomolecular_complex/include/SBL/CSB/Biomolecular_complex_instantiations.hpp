// Copyright (c) 2008-2026 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed,
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability.
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt).
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Nelson Feyeux
// Contact       : sbl-contact@inria.fr
//
//
#pragma once

/** \file Biomolecular_complex_instantiations.hpp
    \brief Instantiations of the biomolecular complex and of its loader, for the four lineages of particle
    information (FIT, FIAT, HIT, HIAT) of the package Molecular_covalent_structure.
    \author Nelson Feyeux
    \details
    <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Protein_representation_instantiations.hpp>
#include <SBL/CSB/Nucleic_acid_representation_instantiations.hpp>

#include <SBL/CSB/Biomolecular_complex.hpp>
#include <SBL/IO/Biomolecular_complex_loader.hpp>

namespace SBL {
  namespace CSB {
    // FIT, FIAT: not supported by Molecular_covalent_structure (its loader requires HIT or HIAT)
    typedef T_Biomolecular_complex<Protein_representation_FIT, Nucleic_acid_representation_FIT>      Biomolecular_complex_FIT;
    typedef T_Biomolecular_complex<Protein_representation_FIAT, Nucleic_acid_representation_FIAT>    Biomolecular_complex_FIAT;
    typedef T_Biomolecular_complex<Protein_representation_HIT, Nucleic_acid_representation_HIT>      Biomolecular_complex_HIT;
    typedef T_Biomolecular_complex<Protein_representation_HIAT, Nucleic_acid_representation_HIAT>    Biomolecular_complex_HIAT;

    // FIT, FIAT: not supported by Molecular_covalent_structure (its loader requires HIT or HIAT)
    typedef SBL::IO::T_Biomolecular_complex_loader<Biomolecular_complex_FIT, MCS_loader_biomols_FIT>      Biomolecular_complex_loader_FIT;
    typedef SBL::IO::T_Biomolecular_complex_loader<Biomolecular_complex_FIAT, MCS_loader_biomols_FIAT>    Biomolecular_complex_loader_FIAT;
    typedef SBL::IO::T_Biomolecular_complex_loader<Biomolecular_complex_HIT, MCS_loader_biomols_HIT>      Biomolecular_complex_loader_HIT;
    typedef SBL::IO::T_Biomolecular_complex_loader<Biomolecular_complex_HIAT, MCS_loader_biomols_HIAT>    Biomolecular_complex_loader_HIAT;

}

}
