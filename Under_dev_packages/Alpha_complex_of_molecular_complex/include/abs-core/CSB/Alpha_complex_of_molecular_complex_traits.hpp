#ifndef _CSB_ALPHA_COMPLEX_OF_MOLECULAR_COMPLEX_TRAITS_HPP_
#define _CSB_ALPHA_COMPLEX_OF_MOLECULAR_COMPLEX_TRAITS_HPP_

//! \file Alpha_complex_of_molecular_complex_traits.hpp
//!
//! \brief Traits class defining all the types related to the \f$\alpha\f$-complex of a molecular system.
//!
//! \details Dependency level: 1

#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
#endif

namespace CSB{

  //List of classes
  template <class AtomRepresentation>  
  struct T_Alpha_complex_of_molecular_complex_traits;
    
  //! \brief Traits class defining all the types related to the \f$\alpha\f$-complex of a molecular system.
  //! \details It uses the \ref CSB::T_Alpha_complex_of_molecular_complex_traits::AtomRepresentation "AtomRepresentation" for determining the geometrical kernel used for the representation and computation of the \f$\alpha\f$-complex, and for attaching atom data to their corresopnding vertex.
  //! \tparam _AtomRepresentation Wrapper for using ESBTL atom in the \f$\alpha\f$-complex. 
  //! \details Two example models are CSB::T_Atom_representation_for_molecular_system for a basic representation and CSB::T_Atom_representation_for_molecular_interface for atoms in molecular interfaces.
  template < class _AtomRepresentation>  
  struct T_Alpha_complex_of_molecular_complex_traits
  {

    //! \name Public Types
    //! @{

    //! \brief _AtomRepresentation Wrapper for using ESBTL atom in the \f$\alpha\f$-complex. 
    //! \details Two example models are CSB::T_Atom_representation_for_molecular_system for a basic representation and CSB::T_Atom_representation_for_molecular_interface for atoms in molecular interfaces.
    typedef  _AtomRepresentation                            AtomRepresentation;

    //! \brief The class itself.
    typedef T_Alpha_complex_of_molecular_complex_traits
    <AtomRepresentation>                                    Self;

    //! \brief ESBTL atom.
    typedef typename AtomRepresentation::Atom               Atom;

    //! \brief Geometric kernel used for representing coordinates of ESBTL atom.
    typedef typename Atom::Point_3::R::Kernel               Geometric_kernel;

    //! \brief Number type used for representing the coordinates of the ESBTL atom.
    typedef typename Geometric_kernel::FT                   FT;

    //! \brief Traits class for the regular triangulation in 3D.
    typedef CGAL::Regular_triangulation_euclidean_traits_3
    <Geometric_kernel>                                      Triangulation_traits;

    //! \brief Base class for the representation of a vertex in the \f$\alpha\f$-complex.
    typedef CGAL::Fixed_alpha_shape_vertex_base_3
    <Triangulation_traits>                                  Vertex_base;

    //! \brief Base class for the representation of a vertex with an attached atom.
    typedef CGAL::Triangulation_vertex_base_with_info_3
    <AtomRepresentation, Triangulation_traits, Vertex_base> Vertex_base_with_atom;

    //! \brief Base class for the representation of a cell in the \f$\alpha\f$-complex.
    typedef CGAL::Fixed_alpha_shape_cell_base_3
    <Triangulation_traits>                                  Cell_base;

    //! \brief Data Structure for the triangulation of the \f$\alpha\f$-complex.
    typedef CGAL::Triangulation_data_structure_3
    <Vertex_base_with_atom, Cell_base>                      Triangulation_DS;

    //! \brief Base regular triangulation of the \f$\alpha\f$-complex.
    typedef CGAL::Regular_triangulation_3
    <Triangulation_traits, Triangulation_DS>                Regular_triangulation;

    //! \brief Data structure for an \f$\alpha\f$-complex.
    typedef CGAL::Fixed_alpha_shape_3<Regular_triangulation>Alpha_complex;

    //! @}
    //! \name Constructions
    //! @{

    //! \brief Functor constructing an \f$\alpha\f$-complex from a range of atoms or a range of molecular systems.
    struct Construct_alpha_complex_of_molecular_complex;

    //! @}

  };//end struct T_Alpha_complex_of_molecular_complex_traits

    //Implementation

  //! \brief Functor constructing an \f$\alpha\f$-complex from a range of atoms or a range of molecular systems.
  template < class AtomRepresentation>  
  struct T_Alpha_complex_of_molecular_complex_traits<AtomRepresentation>::
    Construct_alpha_complex_of_molecular_complex
  {

    //! \name Attributes
    //! @{

  private:

    //! \brief ESBTL classifier for finding the name and the radius of atoms.
    ESBTL::Generic_classifier
    <ESBTL::Name_and_radius_of_atom
     <FT, Atom> >                                  m_atom_classifier;

    //! @}
    //! \name Functors
    //! @{

  public:

    //! \brief Functor constructing the \f$\alpha\f$-complex of a range of molecular systems.
    //! \details Each molecular system in between [begin, end) has a number of models: the parameter model_selected allows to select the same model for all the molecular systems. If a molecular system has no model indexed by model_selected, no atom is inserted from this system. It is also possible to increase the radius of all atoms using added_radius. By default, added_radius=0.
    //! \pre There is at least one molecular system.
    //! \pre The index of the selected model is strictly positive.
    //! \pre The output \f$\alpha\f$-complex is empty.
    //! \pre The added radius cannot be negative.
    template <class InputIterator>
    inline void operator()(InputIterator begin, InputIterator end,
			   int model_selected,
			   Alpha_complex& Ac,
			   FT added_radius = 0)const
    {
      assert(std::distance(begin, end) > 0);
      assert(model_selected > 0);
      assert(Ac.number_of_vertices() == 0);
      assert(added_radius >= 0);

      for(InputIterator it = begin; it != end; it++)
	if((*it).has_model(model_selected))
	  this->fill_alpha_complex((*it).get_model(model_selected).atoms_begin(),
				   (*it).get_model(model_selected).atoms_end(),
				   Ac, added_radius);

    }

    //! \brief Functor constructing the \f$\alpha\f$-complex of a range of atoms.
    //! \details The radius of each atom in between [begin, end) can be increased using added_radius. By default, added_radius=0.
    //! \pre There is at least one atom.
    //! \pre The output \f$\alpha\f$-complex is empty.
    //! \pre The added radius cannot be negative.
    template <class InputIterator>
    inline void operator()(InputIterator begin, InputIterator end,
			   Alpha_complex& Ac, FT added_radius = 0.)const
    {
      assert(std::distance(begin, end) > 0);
      assert(Ac.number_of_vertices() == 0);
      assert(added_radius >= 0);

      this->fill_alpha_complex(begin, end, Ac, added_radius);
    }

    //! @}
    //! \name Building methods
    //! @{

  private:

    //! \brief Fill the \f$\alpha\f$-complex with atoms in between [begin, end).
    //! \details For each atom in between [begin, end), compute the
    //! radius of the atom using the ESBTL classifier and
    //! added_radius value, insert the atom in the
    //! \f$\alpha\f$-complex as a weighted point, and attach the
    //! atom to the outptu vertex. Note that if the vertex is hidden
    //! in the \f$\alpha\f$-complex, the atom is not attached to the
    //! vertex.
    template <class InputIterator>
    void fill_alpha_complex(InputIterator begin, InputIterator end,
			    Alpha_complex& Ac, typename Geometric_kernel::FT added_radius)const
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  typename Geometric_kernel::FT 
	    r = this->m_atom_classifier.get_properties(*it).radius + added_radius;
	  typename Alpha_complex::Geom_traits::Weighted_point wp
	    (typename Geometric_kernel::Point_3((*it).x(), (*it).y(), (*it).z()), r*r);
	  typename Alpha_complex::Vertex_handle v = Ac.insert(wp);
	  if(Ac.is_vertex(v))
	    v->info().set_atom(*it);
	}
    }

    //! @}

  };//end struct Construct_alpha_complex_of_molecular_complex

};//end namespace CSB

#endif
