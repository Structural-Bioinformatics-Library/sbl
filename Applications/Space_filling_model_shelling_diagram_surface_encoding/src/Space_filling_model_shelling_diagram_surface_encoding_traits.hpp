#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_shelling_diagram_surface_encoding.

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
#define USE_FIXED_ALPHA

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

//Output

#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_VMD_WRITER_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_vmd_writer.hpp"
#endif

#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_PYMOL_WRITER_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_pymol_writer.hpp"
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

   Space_filling_model_shelling_diagram_surface_encoding_traits.hpp,

   Traits class defining the types used in the package,

   \tparam ParticleTraitsBase Traits class defining base
   representation of a particle (see \refPackage{ParticleTraits}).

   \tparam ESBTLParticlesBuilder Builder of particles. When a PDB file
   is loaded\, if one wants to use a coarse representation of a
   molecule\, this builder allows to construct the coarse model of the
   input molecule (see \refPackage{ParticleTraits}).   
 }
*/
template <class ParticleTraitsBase, class ESBTLParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits
{

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, ESBTLParticlesBuilder>  Self;

  //Particles Definitions

public:

  typedef ESBTLParticlesBuilder                                      ESBTL_particles_builder;

  typedef ParticleTraitsBase                                         Particle_traits_base;

  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, 
   SBL::Models::AB_label_traits, SBL::Models::Water_label_traits, SBL::Models::Extra_label_traits>          Particle_traits;

  //ESBTL Definitions

public:
  typedef typename Particle_traits_base::Molecular_system            Molecular_system;

  typedef SBL::Models::T_PDB_file_loader<Molecular_system>                        PDB_file_loader;

  typedef typename Particle_traits_base::Geometric_kernel            Input_kernel;

  //Molecular Model definition

public:

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                 Alpha_complex;

  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  //Classifiers definitions

public:

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                   Model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Model_classifier>                               Structure_classifier;

  struct Is_lower_particle 
  {
    inline bool operator()(typename Structure_classifier::Particle_handle p, typename Structure_classifier::Particle_handle q)const
    {
      return *p < *q;
    }
  };

  //Boundary definitions

public:

  template <class Refs>
  struct T_My_boundary_face : public SBL::GT::T_Union_of_balls_boundary_3_face<Refs, Alpha_complex>
  {
  public:
    typedef T_My_boundary_face<Refs>                                  Self;
    typedef SBL::GT::T_Union_of_balls_boundary_3_face<Refs, Alpha_complex> Base;
  private:
    bool m_is_at_interface;
    bool m_is_at_patch_boundary;
  public:
    inline T_My_boundary_face(void) : Base(), m_is_at_interface(false), m_is_at_patch_boundary(false) {}
    inline void set_at_interface(void){this->m_is_at_interface = true;}
    inline bool is_at_interface(void)const{return this->m_is_at_interface;}
    inline void set_patch_boundary(void){this->m_is_at_patch_boundary = true;}
    inline bool is_at_patch_boundary(void)const{return this->m_is_at_patch_boundary;}

  };//end class T_My_boundary_face

  struct My_boundary_items
  {

    template <class Refs, class Traits>
    struct Vertex_wrapper {typedef SBL::GT::T_Union_of_balls_boundary_3_vertex<Refs, Alpha_complex>       Vertex;};

    template <class Refs, class Traits>
    struct Halfedge_wrapper 
    {typedef typename SBL::CADS::T_Union_find_specializes
    <SBL::GT::T_Union_of_balls_boundary_3_half_edge<Refs, Alpha_complex> >::Vertex                        Halfedge;};

    template <class Refs, class Traits>
    struct Face_wrapper 
    {typedef typename SBL::CADS::T_Union_find_specializes<T_My_boundary_face<Refs> >::Vertex              Face;};
  };//end class My_boundary_items

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex, true, 
   CGAL::HalfedgeDS_vector<Input_kernel, My_boundary_items> >           Boundary;

  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>             Boundary_builder;

  typedef SBL::CADS::T_Union_find_specializes<typename Boundary::Halfedge::Base_1>   Union_find_boundary_halfedges;

  typedef SBL::CADS::T_Union_find_specializes<typename Boundary::Face::Base_1>       Union_find_boundary_faces;


  //Shelling Forests definitions

public:

  typedef SBL::CADS::T_Cell_complex_shelling_diagram<typename Boundary::Face_handle>                 Face_shelling_forest;

  //In order to be serializable, we make a wrapper for the
  //particle. Note that we serialize with the base class since the
  //label information and the embedding in the alpha-complex does not
  //matter.
  struct Particle_for_shelling
  { 
    typename Structure_classifier::Particle_handle particle;
    inline Particle_for_shelling(typename Structure_classifier::Particle_handle p):particle(p){}
    inline Particle_for_shelling(const Particle_for_shelling& p):particle(p.particle){}
    inline Particle_for_shelling(void):particle(){}
    friend inline bool operator<(const Particle_for_shelling& p, const Particle_for_shelling& q)
    {return *p.particle < *q.particle;}
    template<class Archive> 
    inline void serialize(Archive& ar, const unsigned version)
    {
      typename Particle_traits_base::Particle_base* p = &*particle; 
      p->serialize(ar, version);
    }
  };

  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle_for_shelling> Atom_shelling_forest;

  struct Face_complex_traits
  {
 
    
  public:

    typedef Boundary                                             Cell_complex;

    typedef typename Boundary::Face                              Cell;

    typedef typename Boundary::Face_handle                       Cell_handle;

    typedef typename std::pair<Cell_handle, Cell_handle>         Cell_boundary;

    struct Is_at_interface
    {
      inline bool operator()(const Cell_handle cell)const {return cell->is_at_interface();} 
      inline bool operator()(const Cell_boundary& cell)const {return cell.first->is_at_interface() && cell.second->is_at_interface();} 
    };

    struct Get_cell_from_face
    {
      typedef Cell_handle result_type;
      inline result_type operator()(typename Boundary::Face& f)const {return Boundary::face_handle(&f);} 
    };

    struct Get_cell_boundary_from_halfedge
    {
      typedef Cell_boundary result_type;
      inline result_type operator()(typename Boundary::Halfedge& h)const {return std::make_pair(h.face(), h.opposite()->face());} 
    };

    typedef boost::transform_iterator<Get_cell_from_face,
				      typename Boundary::Face_iterator>     Cells_iterator_base;

    typedef boost::filter_iterator<Is_at_interface, 
				   Cells_iterator_base>                     Cells_iterator;

    typedef boost::transform_iterator<Get_cell_boundary_from_halfedge,
				      typename Boundary::Halfedge_iterator> Cell_boundaries_iterator_base;

    typedef boost::filter_iterator<Is_at_interface, Cell_boundaries_iterator_base>  Cell_boundaries_iterator;

    static inline bool is_at_boundary(Cell_complex& complex, Cell_handle cell)
    {
      return cell->is_at_patch_boundary();
    }

    static inline Cells_iterator cells_begin(Cell_complex& complex)
    {
      return Cells_iterator(Cells_iterator_base(complex.faces_begin(), Get_cell_from_face()),
			    Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
    }

    static inline Cells_iterator cells_end(Cell_complex& complex)
    {
      return Cells_iterator(Cells_iterator_base(complex.faces_end(), Get_cell_from_face()),
			    Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
    }

    static inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)
    {
      return Cell_boundaries_iterator(Cell_boundaries_iterator_base(complex.halfedges_begin(), Get_cell_boundary_from_halfedge()),
				      Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
    }

    static inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)
    {
      return Cell_boundaries_iterator(Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()),
				      Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
    }

  };

  //Output

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer<Particle_traits>  VMD_writer;

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer<Particle_traits>  Pymol_writer;
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits

#endif
