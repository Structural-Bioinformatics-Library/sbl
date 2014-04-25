#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches at the interfaces between two partners.

   \author Tom Dreyfus

 */

//Systems' Labels

#ifndef _SBL_MODELS_AB_LABEL_TRAITS_HPP_
#include <SBL/Models/AB_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#include <SBL/Models/Water_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

//Geometric model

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
 
#ifndef _SBL_CSB_MOLECULAR_INTERFACE_BUILDER_HPP_
#include <SBL/CSB/Molecular_interface_builder.hpp>
#endif

//Boundary of Union Of Balls

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_BUILDER_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>
#endif

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

//Shelling Diagram

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

//Statistics

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
#endif

//Output

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WRITER_VMD_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_writer_vmd.hpp"
#endif

#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WRITER_PYMOL_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_writer_pymol.hpp"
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
template <class ParticleTraitsBase,
	  class ESBTLParticlesBuilder> struct T_Space_filling_model_shelling_diagram_surface_encoding_traits;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits,
   Traits class defining the types for encoding the shelling diagram of the binding patches at the interfaces between two partners.,

   \details It is designed such that the particles in the molecular
   structure loaded from a PDB file may be atoms or pseudo-atoms\, as
   defined in \refPackage{ParticleTraits}. The dependency to the input
   format is reduced to two template parameters.

   \tparam ParticleTraitsBase Traits class defining the base
   representation of a particle (see
   \refPackage{ParticleTraits}). Since we enforce the system's labels
   (two partners A and B and water as mediator)\, a particle in
   ParticleTraitsBase has no attached system's label: the class
   Particle_traits specializing ParticleTraitsBase will attach a
   system's label to a particle.

   \tparam ESBTLParticlesBuilder Builder of particles. When a PDB file
   is loaded\, if one wants to use a coarse representation of a
   molecule\, this builder allows to construct the coarse model of the
   input molecule (see \refPackage{ParticleTraits}).   
 }
*/
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits
  <ParticleTraitsBase, ESBTLParticlesBuilder>                            Self;

  typedef ESBTLParticlesBuilder                                          ESBTL_particles_builder;

  //! \name Loading the PDB File
  //! @{

public:

  //! Representation of a molecular system (see \refPackage{ParticleTraits}).
  typedef typename ParticleTraitsBase::Molecular_system                  Molecular_system;

  //! Loader of PDB files (see \refPackage{FileLoader}).
  typedef SBL::Models::T_PDB_file_loader<Molecular_system>               PDB_file_loader;
    
  //! @}
  //! \name Alpha Complex
  //! @{

public:

  //! Traits class defining particles with an attached system label (see \refPackage{ParticleTraits}).
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, 
   SBL::Models::AB_label_traits, 
   SBL::Models::Water_label_traits, 
   SBL::Models::Extra_label_traits>                                 Particle_traits;

  struct Particle_traits_with_interface_tag;

  //! 3D alpha-complex of the molecular structure (see \refPackage{Alpha_complex_of_molecular_model}).
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits_with_interface_tag>                              Alpha_complex;

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Is_less_particle;
  //! \endcond
    
  //! @}
  //! \name Classifiers
  //! @{

public:

  //! Algorithm classifying the particles and contacts when the geometric model is the alpha-complex (see \refPackage{Molecular_model_classifier}).
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                   Model_classifier;

  //! Algorithm classifying the particles and contacts following their systems' labels (see \refPackage{Molecular_structure_classifier}).
  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Model_classifier>                               Structure_classifier;
    
  //! @}
  //! \name Boundary Data Structures
  //! @{

private:

  //! \cond INTERNAL_PUBLIC_METHODS
  template <class Refs>
  struct T_My_boundary_face;

  struct My_boundary_items;
  //! \endcond

  //! Base Halfedge data structure for the boundary representation.
  typedef CGAL::HalfedgeDS_vector<typename ParticleTraitsBase::Geometric_kernel,
				  My_boundary_items>                                 Halfedge_DS_for_boundary;
public:

  //! Boundary data structure of a molecule using its alpha-complex (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex, true, Halfedge_DS_for_boundary>                                    Boundary;

  //! Algorithm building the boundary of a molecular structure (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                     Boundary_builder;

  //! Union-Find data structure where the vertices specializes the halfedges of the boundary of a molecular structure (see \refPackage{Union_find}).
  typedef SBL::CADS::T_Union_find_specializes<typename Boundary::Halfedge::Base_1>   Union_find_boundary_halfedges;

  //! Union-Find data structure where the vertices specializes the faces of the boundary of a molecular structure (see \refPackage{Union_find}).
  typedef SBL::CADS::T_Union_find_specializes<typename Boundary::Face::Base_1>       Union_find_boundary_faces;

  //! @}
  //! \name Shelling Diagram Data Structures
  //! @{

private:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Particle_for_shelling;
  //! \endcond

public:

  //! Shelling forest of the faces of the atoms at the boundary of a binding patch (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<typename Boundary::Face_handle>                 Face_shelling_forest;

  //! Shelling forest of the atoms of a binding patch (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle_for_shelling>                          Atom_shelling_forest;

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Face_complex_traits;
  //! \endcond
    
  //! @}
  //! \name Output
  //! @{

public:

  //! \cond INTERNAL_PUBLIC_METHODS
  //! Writer for VMD visualization states for shelling diagrams.
  typedef T_Space_filling_model_shelling_diagram_surface_encoding_writer_vmd<Particle_traits>    VMD_writer;

  //! Writer for Pymol scripts for shelling diagrams.
  typedef T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<Particle_traits>  Pymol_writer;
  //! \endcond
    
  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits

//Implementation

//! \brief Traits class for particles with a tag indicating if a particle is at an interface.
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>::
  Particle_traits_with_interface_tag :
  public T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>::Particle_traits
{
  //! Add an interface tag to the base particle data structure.
  struct Particle_base : public Particle_traits::Particle_base
  {

  //Types

public:

    typedef Particle_base                           Self;

    typedef typename Particle_traits::Particle_base Base;

  //! \name Attributes
  //! @{

  private:

    //! Inteface tag.
    bool m_is_at_interface;

  //! @}
  //! \name Constructors
  //! @{

  public:

    //! Default constructor initializing to false the interface tag.
    inline Particle_base(void) 
      : Base(),
	m_is_at_interface(false)
    {
    }

  //! @}
  //! \name Interface tag
  //! @{

  public:

    //! Check that the particle is at an interface.
    inline bool is_at_interface(void)const
    {
      return this->m_is_at_interface;
    }

    //! Set to true the interface tag.
    inline void set_at_interface(void)
    {
      this->m_is_at_interface = true;
    }

  //! @}
    
  };//end struct Particle_base

};//end struct Particle_traits_with_interface_tag

  //! \cond INTERNAL_PUBLIC_METHODS
//! \brief Less comparator for pointers over particles.
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>::
  Is_less_particle 
{
  //! Functor checking that a particle p is less than a particle q.
  inline bool operator()(typename Structure_classifier::Particle_handle p, typename Structure_classifier::Particle_handle q)const
  {
    return *p < *q;
  }
};//end struct Is_less_particle

//! \brief Representation of a face of the boundary of a molecule.
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
template <class Refs>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>::
  T_My_boundary_face : public SBL::GT::T_Union_of_balls_boundary_3_face<Refs, Alpha_complex>
{

  //Types

public:

  typedef T_My_boundary_face<Refs>                                       Self;

  typedef SBL::GT::T_Union_of_balls_boundary_3_face<Refs, Alpha_complex> Base;

  //! \name Attributes
  //! @{

private:

  //! Tag checking that this face is at the boundary of a binding patch.
  bool m_is_at_patch_boundary;
    
  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor initializing to false all the tags.
  inline T_My_boundary_face(void) 
    : Base(),
      m_is_at_patch_boundary(false)
  {
  }
    
  //! @}
  //! \name Interface Tags
  //! @{

public:

  //! Check that the particle associated to this face is at an interface.
  inline bool is_at_interface(void)const
  {
    return Base::get_dual_simplex()->is_at_interface();
  }

  //! Set the boundary tag.
  inline void set_patch_boundary(void)
  {
    this->m_is_at_patch_boundary = true;
  }

  //! Check that this face is at the boundary of a binding patch.
  inline bool is_at_patch_boundary(void)const
  {
    return this->m_is_at_patch_boundary;
  }
    
  //! @}

};//end struct T_My_boundary_face

//! \brief Traits class defining all the items required by the boundary data structure.
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>:: 
  My_boundary_items
{

  //! \brief Wrapper for a vertex of the boundary.
  template <class Refs, class Traits>
  struct Vertex_wrapper 
  {
    typedef SBL::GT::T_Union_of_balls_boundary_3_vertex<Refs, Alpha_complex>       Vertex;
  };

  //! \brief Wrapper for a halfedge of the boundary enriched with a Union-Find data structure.
  template <class Refs, class Traits>
  struct Halfedge_wrapper 
  {
    typedef typename SBL::CADS::T_Union_find_specializes
    <SBL::GT::T_Union_of_balls_boundary_3_half_edge<Refs, Alpha_complex> >::Vertex                        Halfedge;
  };

  //! \brief Wrapper for a face of the boundary enriched with a Union-Find data structure.
  template <class Refs, class Traits>
  struct Face_wrapper 
  {
    typedef typename SBL::CADS::T_Union_find_specializes<T_My_boundary_face<Refs> >::Vertex              Face;
  };

};//end struct My_boundary_items

//! \brief Wrapper for a pointer over a particle for using directly its serialization and its less comparator.
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>:: 
  Particle_for_shelling
{ 

  //! \name Attributes
  //! @{

public:

  //! The wrapped particle's pointer.
  typename Structure_classifier::Particle_handle particle;
    
  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor: should not be used !
  inline Particle_for_shelling(void)
    : particle()
  {
  }

  //! Copy constructor
  inline Particle_for_shelling(const Particle_for_shelling& p)
    : particle(p.particle)
  {
  }

  //! Constructor for a pointer over a particle.
  inline Particle_for_shelling(typename Structure_classifier::Particle_handle p)
    : particle(p)
  {
  }
    
  //! @}
  //! \name Ordering
  //! @{

public:

  //! Less operator wrapper.
  friend inline bool operator<(const Particle_for_shelling& p, const Particle_for_shelling& q)
  {
    return *p.particle < *q.particle;
  }
    
  //! @}
  //! \name Serialization
  //! @{

public:

  //! Serialization wrapper.
  template<class Archive> 
  inline void serialize(Archive& ar, const unsigned version)
  {
    typename ParticleTraitsBase::Particle_base* p = &*particle; 
    p->serialize(ar, version);
  }
    
  //! @}

};//end struct Particle_for_shelling

//! Traits class for a cell complex made of faces of the boundary of a molecule .
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>:: 
  Face_complex_traits
{
 
  //Types
    
public:

  //! The cell complex as the same structure as the boundary.
  typedef Boundary                                             Cell_complex;

  //! A cell is a face of the boundary.
  typedef typename Boundary::Face                              Cell;

  //! Pointer over a cell, i.e a face of the boundary.
  typedef typename Boundary::Face_handle                       Cell_handle;

  //! Boundary of a cell, that is a pair of adjacent faces.
  typedef typename std::pair<Cell_handle, Cell_handle>         Cell_boundary;

  //! Predicate checking that a cell or the boundary of a cell is at an interface, i.e in a binding patch.
  struct Is_at_interface
  {
    inline bool operator()(const Cell_handle cell)const 
    {
      return cell->is_at_interface();
    } 
    inline bool operator()(const Cell_boundary& cell)const 
    {
      return cell.first->is_at_interface() && cell.second->is_at_interface();
    } 
  };//end struct Is_at_interface

  //! Functor casting a face of the boundary to a cell of the cell complex.
  struct Get_cell_from_face
  {
    typedef Cell_handle result_type;
    inline result_type operator()(typename Boundary::Face& f)const {return Boundary::face_handle(&f);} 
  };

  //! Functor casting a halfedge of the boundary to a cell's boundary of the cell complex.
  struct Get_cell_boundary_from_halfedge
  {
    typedef Cell_boundary result_type;
    inline result_type operator()(typename Boundary::Halfedge& h)const {return std::make_pair(h.face(), h.opposite()->face());} 
  };

  //! Base iterator over all the faces of the boundary cast into cells of the cell complex.
  typedef boost::transform_iterator<Get_cell_from_face,
				    typename Boundary::Face_iterator>     Cells_iterator_base;

  //! Iterator over all the cells of the cell complex.
  typedef boost::filter_iterator<Is_at_interface, 
				 Cells_iterator_base>                     Cells_iterator;

  //! Base iterator over all the halfedges of the boundary cast into cells' boundaries of the cell complex.
  typedef boost::transform_iterator<Get_cell_boundary_from_halfedge,
				    typename Boundary::Halfedge_iterator> Cell_boundaries_iterator_base;

  //! Iterator over all the cells' boundaries of the cell complex.
  typedef boost::filter_iterator<Is_at_interface, Cell_boundaries_iterator_base>  Cell_boundaries_iterator;
    
  //! \name Requirements
  //! @{
    
public:

  //! Check that a cell is at the boundary of the cell complex, i.e of the binding patch..
  static inline bool is_at_boundary(Cell_complex& complex, Cell_handle cell)
  {
    return cell->is_at_patch_boundary();
  }

  //! Starts the set of cells of the cell complex.
  static inline Cells_iterator cells_begin(Cell_complex& complex)
  {
    return Cells_iterator(Cells_iterator_base(complex.faces_begin(), Get_cell_from_face()),
			  Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
  }

  //! Ends the set of cells of the cell complex.
  static inline Cells_iterator cells_end(Cell_complex& complex)
  {
    return Cells_iterator(Cells_iterator_base(complex.faces_end(), Get_cell_from_face()),
			  Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
  }

  //! Starts the set of cells' boundaries of the cell complex.
  static inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)
  {
    return Cell_boundaries_iterator(Cell_boundaries_iterator_base(complex.halfedges_begin(), Get_cell_boundary_from_halfedge()),
				    Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
  }

  //! Ends the set of cells' boundaries of the cell complex.
  static inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)
  {
    return Cell_boundaries_iterator(Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()),
				    Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
  }

  //! @}

};//end struct Face_complex_traits
  //! \endcond

#endif
