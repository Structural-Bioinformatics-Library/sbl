#pragma once

// Algebra
#include <CGAL/config.h>
#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Gmpq.h>
#include <vector>
#include <CGAL/Gmpq.h>
#include <fstream>
#include <string>
#include <limits>
#include <CGAL/CORE/Expr.h>
#include <CGAL/Gmpfr.h>
#include <CGAL/Gmpfi.h>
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

#include <SBL/CSB/TLC_solver.hpp>
#include <SBL/CSB/TLC_options.hpp>
#include <SBL/CSB/TLC_constraints_loader.hpp>

using namespace SBL::CSB;

// FloatTypes, typically: approx (double) and multi-precision (Gmpfr)
template <class NTapprox, class NTmp = CGAL::Gmpfr>
class T_TLC_traits{
public:    
  // Geometry and algebra
    // xfc test typedef SBL::CSB::T_Conformation_traits<std::vector<CGAL::Gmpfr> >    Conformation_traits;
  typedef SBL::CSB::T_Conformation_traits<std::vector<NTapprox> >    Conformation_traits;
  typedef Conformation_traits::Conformation                          Conformation;

  // typedef CGAL::Gmpfr NT;
  // typedef std::vector<std::array<CGAL::Gmpfr,27>> TLC_solutions_embeddings;
  // typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point_NT;
  // typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector_NT;
  typedef NTmp NT;
  typedef NTmp NT_multiprecision;
  typedef std::vector<std::array<NTmp,27>> TLC_solutions_embeddings_NTmp; // was: TLC_solutions_embeddings
  typedef CGAL::Point_3<CGAL::Cartesian<NTmp>> Point_NT;
  typedef CGAL::Vector_3<CGAL::Cartesian<NTmp>> Vector_NT;
  typedef CGAL::Point_3<CGAL::Cartesian<NTmp>> Point_NTmp;
  typedef CGAL::Vector_3<CGAL::Cartesian<NTmp>> Vector_NTmp;

  // todo: Point_d is confusing (cf d-dim): use suffix _NTapprox instead
  typedef NTapprox NT_approx;
  typedef CGAL::Point_3<CGAL::Cartesian<NTapprox>> Point_d;
  typedef CGAL::Vector_3<CGAL::Cartesian<NTapprox>> Vector_d;
  typedef CGAL::Point_3<CGAL::Cartesian<NTapprox>> Point_NTapprox;
  typedef CGAL::Vector_3<CGAL::Cartesian<NTapprox>> Vector_NTapprox;
  typedef std::vector<std::array<NTapprox,27>> TLC_solutions_embeddings_NTapprox; // was: TLC_solutions_embeddings
  
  // typedef SBL::GT::T_Point_cloud_rigid_registration_3<NTapprox> registration;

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
  
  typedef T_TLC_constraints_loader<Polypeptide_chain_representation, Point_NT>  TLC_constraints_loader;
  typedef typename TLC_constraints_loader::TLC_constraints                      TLC_constraints;
  
  // TLC
  typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>                                K;
  typedef SBL::CSB::T_TLC_solver<K>                                             TLC_solver;
  typedef T_TLC_options<Protein_representation>                                 TLC_options;
};
