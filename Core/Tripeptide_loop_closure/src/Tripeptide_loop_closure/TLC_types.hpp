// Atom
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_proteins.hpp>
// MCS
#include <SBL/CSB/Molecular_covalent_structure.hpp>
// Builder
// #include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// Loader
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
// Protein
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>

#include "TLC_options.hpp"
#include "TLC_constraints_loader.hpp"

namespace SBL
{
  namespace CSB
  {

    // using namespace SBL::CSB;
    
    //! [typedefs]
    typedef SBL::CSB::T_Conformation_traits<std::vector<CGAL::Gmpfr> >    Conformation_traits;
    typedef Conformation_traits::Conformation                             Conformation;
    typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>                        K;
    
    typedef CGAL::Gmpfr NT;
    typedef std::vector<std::array<CGAL::Gmpfr,27>> TLC_solutions_embeddings;
    typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point_NT;

    typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;

    typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
    typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;
    typedef SBL::GT::T_Point_cloud_rigid_registration_3<double> registration;

    // Atom
    typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
    typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
    typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

    // MCS: builder and loader
    typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                   Covalent_structure;
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                         Covalent_structure_builder;
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                         MCS_builder_proteins;
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_nucleic_acids<Covalent_structure>                    MCS_builder_NA;
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<MCS_builder_proteins, MCS_builder_NA>   MCS_builder_biomols;
    typedef SBL::IO::T_Molecular_covalent_structure_loader<MCS_builder_biomols>                                       MCS_loader_biomols;

    // Protein
    typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
    typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation>                               Protein_representation;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation, MCS_loader_biomols>               Protein_representation_loader; // Protein_loader_HIT;
    // typedef SBL::IO::T_Protein_representation_loader<Protein_representation>           Protein_representation_loader;

    // TLC
    typedef SBL::CSB::T_Tripeptide_loop_closure<K>                                TLC_solver; // xfc; was: get_loop_solutions
    // typedef SBL::CSB::T_Tripeptide_loop_closure<K>                                get_polynomial;
    typedef T_TLC_options<Protein_representation>                                 TLC_options;
    typedef T_TLC_constraints_loader<Polypeptide_chain_representation, Point_NT>  TLC_constraints_loader;
    
  }// namespace CSB
}// namespace SBL
