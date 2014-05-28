#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_


/**
\file Space_filling_model_packing_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_packing.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include <SBL/Models/Default_atom_traits.hpp>
#endif

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#include <SBL/Models/Water_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

//Classifier
 
#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

//Shelling order

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

//Volume computation

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef  _CGAL_SPHERICAL_KERNEL_3_H_
#define  _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

//Output

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class PartnerLabelsTraits>
struct T_Space_filling_model_packing_traits;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_traits
   ,
   Traits class defining the types used in the package,

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).
 }
*/
template <class PartnerLabelsTraits>
struct T_Space_filling_model_packing_traits
{

  //Types

public:

  typedef T_Space_filling_model_packing_traits<PartnerLabelsTraits>   Self;

  typedef PartnerLabelsTraits                                         Partner_labels_traits;
    
  //! \name Systems' Labels
  //! @{

public:

  //! Particles are necessary atoms
  typedef SBL::Models::Default_atom_with_epick_traits                         Particle_traits_base;

  //! Defautl construction of atoms
  typedef typename Particle_traits_base::Default_atoms_builder                ESBTL_particles_builder;

  //! Mediators are reduced to the water molecules.
  typedef SBL::Models::Water_label_traits                                     Mediator_label_traits;

  //! Traits class for particles enriched with a system's label (see \refPackage{ParticleTraits}).
  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, 
   Partner_labels_traits, Mediator_label_traits, 
   SBL::Models::Extra_label_traits>                                           Particle_traits;
    
  //! @}
  //! \name Load a PDB file
  //! @{

public:

  //! Representation of a molecular system in ESBTL.
  typedef typename Particle_traits::Molecular_system                         Molecular_system;

  //! File loader for PDB files (see \refPackage{FileLoader}).
  typedef SBL::Models::T_PDB_file_loader<Molecular_system>                   File_loader;

  struct Input_data_builder;

    
  //! @}
  //! \name Geometric Model of Molecular Model
  //! @{

public:

  //! 3D weighted alpha-complex where vertices are the particles of a molecular structure (see \refPackage{Alpha_complex_of_molecular_model}).
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                         Alpha_complex;
    
  //! @}
  //! \name Molecular Structure Classifier
  //! @{

public:

  //! alpha-complex based data structure classifying particles and contacts (see \refPackage{Molecular_model_classifier}).
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                           Molecular_model_classifier;

  //! Data structure classifying the particles and contacts w.r.t their systems' labels (see \refPackage{Molecular_structure_classifier}).
  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Molecular_model_classifier>                             Molecular_structure_classifier;

//In debug mode, the use of the exact spherical kernel is mandatory for checking all the assertions.
#ifndef NDEBUG
  typedef CGAL::Exact_spherical_kernel_3                                                            Spherical_kernel;
#else
  typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> >  ,
				   CGAL::Algebraic_kernel_for_spheres_2_3
				   <typename CGAL::Simple_cartesian<CGAL::Interval_nt<false> >::FT
				    > 
				   >                                                                Spherical_kernel;
#endif

  //! Representation of the boundary of an union of 3D balls.
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex>                                                           Union_of_balls_boundary_3;

  struct Is_in_patch;

  struct Serialized_output;
  
  typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename Alpha_complex::Particle> Output_archive;


  //! @}
  
};//end struct T_Space_filling_model_packing_traits

//Implementation

template <class PartnerLabelsTraits>
struct T_Space_filling_model_packing_traits<PartnerLabelsTraits>::
  Input_data_builder
{

public:

  typedef std::vector<typename Particle_traits::Atom> result_type;

public:

  void operator()(File_loader& file_loader, result_type& data)const
  {
    typename Particle_traits::Default_atoms_builder particles_builder;
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      particles_builder(file_loader.get_data()[i].
			get_or_create_model(file_loader.get_model_number()),
			std::back_inserter(data));
      
  }
};//end struct Input_data_builder

template <class PartnerLabelsTraits>
struct T_Space_filling_model_packing_traits<PartnerLabelsTraits>::
  Is_in_patch
{
private:

  //compare the particles rather than the handles
  struct Is_less_vertex
  {
    inline bool operator()(typename Alpha_complex::Vertex_handle u, typename Alpha_complex::Vertex_handle v)const
    {
      return *u < *v;
    }
  };
  
  typename Partner_labels_traits::Label    m_label;
  
  typename Partner_labels_traits::Label    m_label_other;
  
  std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> m_interface;

public:

  inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		     typename Partner_labels_traits::Label label = Partner_labels_traits::A_LABEL, 
		     typename Partner_labels_traits::Label label_other = Partner_labels_traits::B_LABEL)
    : m_label(label),
      m_label_other(label_other)
  {
    classifier->get_particles_at_interface(label, label_other,
					   std::inserter(this->m_interface, this->m_interface.begin()));
    classifier->get_particles_at_interface(label, label_other, SBL::Models::Water_label_traits::W_LABEL,
					   std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
  };//end struct Is_in_patch

//! Serialization of the output of the package, i.e atoms with a shelling order and a volume ratio.
template <class PartnerLabelsTraits>
struct T_Space_filling_model_packing_traits<PartnerLabelsTraits>::
Serialized_output
{

public:

  typedef Serialized_output Self;
    

  //! \name Attributes
  //! @{

private:

  // typename Alpha_complex::Particle_handle     m_particle;

  // unsigned                                    m_shelling_order;

  // typename Union_of_balls_volume_3::FT_output m_restricted_volume;

  // //! @}
  // //! \name Constructors
  // //! @{

  // public:

  // inline Serialized_output(typename Alpha_complex::Particle_handle particle,
  // 			   unsigned shelling_order,
  // 			   const typename Union_of_balls_volume_3::FT_output& restricted_volume)
  //   : m_particle(particle),
  //     m_shelling_order(shelling_order),
  //     m_restricted_volume(restricted_volume)
  // {
  // }

  // //! @}
  // //! \name Serialization
  // //! @{

  // public:

  //   //! Serialize the contact by saving the two incident particles.
  //   template<class Archive> 
  //   inline void save(Archive& ar, const unsigned version)const
  //   {
  //     ar & boost::serialization::make_nvp("particle", boost::serialization::base_object<typename Particle_traits_base::Particle_base>(*this->m_particle));
  //     ar & boost::serialization::make_nvp("shelling_order", this->m_shelling_order);
  //     double radius =  CGAL::sqrt(CGAL::to_double(this->m_particle->point().weight()));
  //     double vol = 4./3.*CGAL_PI*radius*radius*radius;
  //     ar & boost::serialization::make_nvp("volume", vol);
  //     double rvol = CGAL::to_double(this->m_restricted_volume);
  //     ar & boost::serialization::make_nvp("restricted_volume", rvol);
  //     double r = rvol / vol;
  //     ar & boost::serialization::make_nvp("volume_ratio", r);
  //   }

  //   //! Load a contact (not implemented).
  //   template<class Archive> 
  //   inline void load(Archive& ar, const unsigned version)
  //   {
  //     assert(false);
  //   }

  //   BOOST_SERIALIZATION_SPLIT_MEMBER();
    
  //! @}

};//end struct Serialized_output

#endif
