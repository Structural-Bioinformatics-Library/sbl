#pragma once



#include <SBL/CSB/Protein_representation_instantiations.hpp>
#include <SBL/CSB/Nucleic_acid_representation_instantiations.hpp>

#include <SBL/IO/Biomolecule_representation_loader.hpp>

namespace SBL {
  namespace CSB {


    typedef SBL::IO::T_Biomolecule_representation_loader<Protein_representation_FIT, Nucleic_acid_representation_FIT, MCS_loader_biomols_FIT>                                 Protein_loader_FIT;
    typedef SBL::IO::T_Biomolecule_representation_loader<Protein_representation_FIAT, Nucleic_acid_representation_FIAT, MCS_loader_biomols_FIAT>                               Protein_loader_FIAT;
    typedef SBL::IO::T_Biomolecule_representation_loader<Protein_representation_HIT, Nucleic_acid_representation_HIT, MCS_loader_biomols_HIT>                                 Protein_loader_HIT;
    typedef SBL::IO::T_Biomolecule_representation_loader<Protein_representation_HIAT, Nucleic_acid_representation_HIAT, MCS_loader_biomols_HIAT>                                 Protein_loader_HIAT;

}

}
