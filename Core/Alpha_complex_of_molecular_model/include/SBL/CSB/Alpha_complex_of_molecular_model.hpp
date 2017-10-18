// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#define _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_

/**
   \file Alpha_complex_of_molecular_model.hpp
   \brief Class defining \f$\alpha\f$-complex types for using with molecular models.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li SBL/GT/Triangulation_extension_3.hpp

   <b>External Dependency list</b> : 

   \li CGAL
*/


#ifndef CGAL_VERSION_GEQ_4_10

#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif

#else

#ifndef _CGAL_REGULAR_TRIANGULATION_VERTEX_BASE_3_H_
#define _CGAL_REGULAR_TRIANGULATION_VERTEX_BASE_3_H_
#include <CGAL/Regular_triangulation_vertex_base_3.h>
#endif

#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif


#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _CGAL_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Alpha_shape_cell_base_3.h>
#endif

#ifndef _CGAL_ALPHA_SHAPE_3_H_
#define _CGAL_ALPHA_SHAPE_3_H_
#include <CGAL/Alpha_shape_3.h>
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

#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Triangulation_extension_3.hpp>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes

    template <class ParticleTraits, class GT, class Vb>
    class T_Particle_vertex_base;
    template <class Dt, class AlphaExactComparisonTag>
    class T_Alpha_complex_base_3;
    template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>
    class T_Alpha_complex_vertex_base_3;
    template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag>
    class T_Alpha_complex_cell_base_3;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    class T_Alpha_complex_of_molecular_model_traits;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    class T_Triangulation_of_molecular_model;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    class T_Alpha_complex_of_molecular_model;

    
    /**
       \sbl_add_package_internal_class{Alpha_complex_of_molecular_model,
       \class T_Particle_vertex_base

       \brief Specialized vertex of a 3D triangulation with an attached particle

       \details It uses the rebind method as described in the CGAL
       library for inheriting from a vertex data structure with
       attached info (CGAL::Triangulation_vertex_base_with_info_3)\,
       the info being a pointer over the particle type for avoiding
       copy of particles. The access to the particle is done through
       its reference. To check if a vertex has an attributed particle\,
       the method has_particle can be used.

       }
    */
    template <class ParticleTraits, class GT, class Vb = CGAL::Triangulation_vertex_base_3<GT> >
    #ifdef CGAL_VERSION_GEQ_4_10
    class T_Particle_vertex_base : public CGAL::Regular_triangulation_vertex_base_3<GT, CGAL::Triangulation_vertex_base_with_info_3<typename ParticleTraits::Particle_type*, GT, Vb> >
    #else
    class T_Particle_vertex_base : public CGAL::Triangulation_vertex_base_with_info_3<typename ParticleTraits::Particle_type*, GT, Vb>

    #endif
    {

      //Types      
      
    public:

      typedef T_Particle_vertex_base<ParticleTraits, GT, Vb>                                               Self;

#ifdef CGAL_VERSION_GEQ_4_10
      typedef CGAL::Triangulation_vertex_base_with_info_3<typename ParticleTraits::Particle_type*, GT, Vb> Base_base;
      typedef CGAL::Regular_triangulation_vertex_base_3<GT, Base_base>                                     Base;
#else
      typedef CGAL::Triangulation_vertex_base_with_info_3<typename ParticleTraits::Particle_type*, GT, Vb> Base;
#endif


      //! Rebind data structure for inheriting from a vertex data structure as specified in the CGAL library.
      template < class TDS2 >
      class Rebind_TDS {
      public:
	typedef typename Base::template Rebind_TDS<TDS2>::Other  Vb2;
	typedef T_Particle_vertex_base<ParticleTraits, GT, Vb2>  Other;
      };

      //! \name Attributes
      //! @{

    private:

      static unsigned s_count;

      unsigned        m_index;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor: the pointer to the particle is set to NULL.
      inline T_Particle_vertex_base(void)
	: Base(),
	  m_index(s_count++)
      {
	Base::info() = NULL;
      }

      //! @}
      //! \name Particle Managment
      //! @{

    public:
	  
      //! Sets the pointer to the particle (no copy of particle)
      inline void set_particle(typename ParticleTraits::Particle_type& p)
      {
	Base::info() = &p;
      }

      //! Checks that this vertex has a particle. Note that if the associated particle does not exist anymore, the pointer is invalidated, but this method will return true anyway.
      inline bool has_particle(void)const
      {
	return Base::info() != NULL;
      }

      //! Accesses to a reference of the particle (it has to exist).
      inline typename ParticleTraits::Particle_type& get_particle(void)
      {
	assert(this->has_particle());
	return *Base::info();
      }

      //! Accesses to a const reference of the particle (it has to exist).
      inline const typename ParticleTraits::Particle_type& get_particle(void)const
      {
	assert(this->has_particle());
	return *Base::info();
      }

      //! @}
      //! \name Ordering
      //! @{

    public:

      //! Orders the vertices from natural ordering of the particles.
      inline bool operator<(const Self& other)const
      {
	if(this->has_particle() && other.has_particle())
	  return this->get_particle() < other.get_particle();
	else
	  return this->m_index < other.m_index;
      }

      inline bool operator>(const Self& other)const
      {
	return other < *this;
      }

      inline bool operator<=(const Self& other)const
      {
	return !(other < *this); 
      }

      inline bool operator>=(const Self& other)const
      {
	return !(*this < other); 
      }

      inline bool operator==(const Self& other)const
      {
	return !(*this < other) && !(other < *this); 
      }

      inline bool operator!=(const Self& other)const
      {
	return *this < other || other < *this;
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;

      //! Serializes this vertex by serializing only its particle, if any.
      template <class Archive>
      inline void serialize(Archive& archive, const unsigned BOOST_PFTO int version)
      {
	if(this->has_particle())
	  boost::serialization::serialize(archive, this->get_particle(), version);
      }

      //! @}
      
    };//end class T_Particle_vertex_base

    template <class ParticleTraits, class GT, class Vb>
    unsigned T_Particle_vertex_base<ParticleTraits, GT, Vb>::s_count = 0;
    
    /**
       \sbl_add_package_internal_class{Alpha_complex_of_molecular_model,
     
       \class T_Alpha_complex_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Dt Representation of a Delaunay Triangulation.
       }
    */
    template <class Dt, class AlphaExactComparisonTag>  
    class T_Alpha_complex_base_3 : public CGAL::Fixed_alpha_shape_3<Dt>
    {

      //Types   

    public:

      typedef T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag> Self;

      typedef CGAL::Fixed_alpha_shape_3<Dt>                       Base;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing this alpha-complex with a default alpha value (0 if none is given).
      inline T_Alpha_complex_base_3(const typename Dt::FT& alpha = 0)
	: Base(alpha)
      {
      }

      //! Constructor initializing this alpha-complex with a given triangulation and a default alpha value (0 if none is given).
      inline T_Alpha_complex_base_3(Dt& T, const typename Dt::FT& alpha = 0)
	: Base(T, alpha)
      {
      }

      //! @}

    };//end class T_Alpha_complex_base_3
    
    /**
       \sbl_add_package_internal_class{Alpha_complex_of_molecular_model,
     
       \class T_Alpha_complex_vertex_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Traits Traits class for the alpha shape.
       }
    */
    template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>
    class T_Alpha_complex_vertex_base_3 : public CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>
    {
    };//end class T_Alpha_complex_vertex_base_3
    
    /**
       \sbl_add_package_internal_class{Alpha_complex_of_molecular_model,
     
       \class T_Alpha_complex_cell_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Traits Traits class for the alpha shape.
       }
    */
    template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag>
    class T_Alpha_complex_cell_base_3 : public CGAL::Fixed_alpha_shape_cell_base_3<Traits, Cb>
    {
    };//end class T_Alpha_complex_cell_base_3
    
    /**
       \sbl_add_package_internal_class{Alpha_complex_of_molecular_model,
     
       \class T_Alpha_complex_of_molecular_model_traits

       \brief Class defining all the types related to the \f$\alpha\f$-complex of a molecular model.

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the
       \f$\alpha\f$-complex\, and for attaching atom data to their
       corresponding vertex.

       \tparam ParticleTraits Traits classes defining geometric properties of a particle.
       }
    */
    template <class ParticleTraits,
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3>
    class T_Alpha_complex_of_molecular_model_traits
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model_traits<ParticleTraits,
							TAlphaComplexVertexBase,
							TAlphaComplexCellBase>        Self;

      typedef ParticleTraits                                                          Particle_traits;

      //! Representation of a particle of a molecular model.
      typedef typename ParticleTraits::Particle_type                                  Particle_type;

      //! Geometric kernel used for representing coordinates of the particle.
      typedef typename ParticleTraits::Geometric_kernel                               Geometric_kernel;

      //! Number type used for representing the coordinates of the particle.
      typedef typename Geometric_kernel::FT                                           FT;

      //! Functor constructing the 3D weighted point representing a particle.
      typedef typename ParticleTraits::Get_geometric_representation                   Get_geometric_representation;

#ifdef CGAL_VERSION_GEQ_4_10
      //! \brief Traits class for predicates and constructions of a 3D Regular triangulation.
      typedef Geometric_kernel        Triangulation_traits;
      
      //! \brief Instantiation of the base vertex specialized into a particle.                                                             
      typedef T_Particle_vertex_base
      <ParticleTraits, Triangulation_traits,
       CGAL::Regular_triangulation_vertex_base_3<Geometric_kernel,
						 CGAL::Triangulation_vertex_base_3<Triangulation_traits> > > Particle_vertex_base;

#else
      //! \brief Traits class for predicates and constructions of a 3D Regular triangulation.
      typedef CGAL::Regular_triangulation_euclidean_traits_3<Geometric_kernel>        Triangulation_traits;
      
      //! \brief Instantiation of the base vertex specialized into a particle.
      typedef T_Particle_vertex_base
      <ParticleTraits, Triangulation_traits, 
       CGAL::Triangulation_vertex_base_3<Triangulation_traits> >                      Particle_vertex_base;
#endif
      
      //! \brief Base class for the representation of a vertex in the \f$\alpha\f$-complex
      typedef TAlphaComplexVertexBase
      <Triangulation_traits, Particle_vertex_base, CGAL::Tag_false, CGAL::Tag_true>   Vertex_base;

      //! \brief Base class for the representation of a cell in the \f$\alpha\f$-complex.
      typedef TAlphaComplexCellBase
      <Triangulation_traits,
       CGAL::Regular_triangulation_cell_base_3<Triangulation_traits>,
       CGAL::Tag_false, CGAL::Tag_true>                                               Cell_base;

      typedef CGAL::Triangulation_data_structure_3<Vertex_base, Cell_base>            Triangulation_DS;

      //! \brief Base regular triangulation of the \f$\alpha\f$-complex.
      typedef CGAL::Regular_triangulation_3<Triangulation_traits, Triangulation_DS>   Triangulation_3_base;
    
    };//end class T_Alpha_complex_of_molecular_model_traits
        
  
    /**
       \sbl_add_package_main_class{Alpha_complex_of_molecular_model, T_Triangulation_of_molecular_model,
       Derived class from CGAL Regular triangulation for filling it with particles.,

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the regular
       triangulation\, and for attaching particle data to their corresponding vertex.

       \tparam ParticleTraits Traits class defining geometric properties of a particle.

       \tparam TAlphaComplexVertexBase Base class for representing a
       vertex in the 3D \sbl_eql{\alpha}-complex. It has
       SBL::CSB::T_Alpha_complex_vertex_base_3 as default type.

       \tparam TAlphaComplexCellBase Base class for representing a
       cell in the 3D \sbl_eql{\alpha}-complex. It has
       SBL::CSB::T_Alpha_complex_cell_base_3 as default type.
       }
    */
    template <class ParticleTraits, 
              template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> 
              class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3,
              template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag>
              class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3>  
    class T_Triangulation_of_molecular_model : 
      public T_Alpha_complex_of_molecular_model_traits<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Triangulation_3_base
    {

      //Types

    public:

      typedef T_Triangulation_of_molecular_model<ParticleTraits>      Self;

      //! \copydoc T_Alpha_complex_of_molecular_model_traits
      typedef T_Alpha_complex_of_molecular_model_traits
      <ParticleTraits, 
       TAlphaComplexVertexBase, TAlphaComplexCellBase>                Alpha_complex_of_molecular_model_traits;

      //! \copydoc T_Alpha_complex_of_molecular_model_traits::Triangulation_3_base
      typedef typename Alpha_complex_of_molecular_model_traits::
      Triangulation_3_base                                            Base;

      //! \copydoc T_Alpha_complex_of_molecular_model_traits::FT
      typedef typename Alpha_complex_of_molecular_model_traits::FT    FT;

      //! \copydoc T_Alpha_complex_of_molecular_model_traits::Get_geometric_representation
      typedef typename Alpha_complex_of_molecular_model_traits::
      Get_geometric_representation                                    Get_geometric_representation;

      //! Representation of a vertex in the 3D triangulation.
      typedef typename Base::Vertex                                   Particle_vertex;

      //! Handler of a vertex in the 3D triangulation.
      typedef typename Base::Vertex_handle                            Particle_vertex_handle;
    
      //! \name Attributes
      //! @{

    private:

      Get_geometric_representation m_get_geometric_rep;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor calling  the default constructor of the base triangulation.
      T_Triangulation_of_molecular_model(void);

      //! Constructor initializing this triangulation by inserting the input range of particles.
      template <class InputIterator>
      T_Triangulation_of_molecular_model(InputIterator begin, InputIterator end);

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! Insert a point in the triangulation. Note that the method build of the particle is not called (conflicts with the alpha-complex).
      inline Particle_vertex_handle insert(const typename Base::Point& p, 
				    typename Base::Cell_handle c = typename Base::Cell_handle());

      //! Insert a particle in the triangulation and builds the particle.
      inline Particle_vertex_handle insert(typename ParticleTraits::Particle_type& p);
    
      //! Insert a range of particles in the triangulation and builds the particles.
      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

      //! @}

    };//end class T_Triangulation_of_molecular_model
        
    /**
       \sbl_add_package_main_class{Alpha_complex_of_molecular_model, T_Alpha_complex_of_molecular_model,
       Derived class from CGAL alpha-complex for filling it with particles.,

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the
       \sbl_eql{\alpha}-complex\, and for attaching atom data to their
       corresponding vertex.

       \tparam ParticleTraits Traits class defining geometric properties of a particle.

       \tparam TAlphaComplexVertexBase Base class for representing a
       vertex in the 3D \sbl_eql{\alpha}-complex. It has
       SBL::CSB::T_Alpha_complex_vertex_base_3 as default type.

       \tparam TAlphaComplexCellBase Base class for representing a
       cell in the 3D \sbl_eql{\alpha}-complex. It has
       SBL::CSB::T_Alpha_complex_cell_base_3 as default type.

       \tparam TAlphaComplexBase Base template representation of the
       \sbl_eql{\alpha}-complex it-self without biological context. It
       allows to switch easily between the class
       CGAL::Fixed_alpha_shape_3 and the class CGAL::Alpha_shape_3. It
       has SBL::CSB::T_Alpha_complex_base_3 as default type\, that is a
       wrapper for using both CGAL data structures.  
       }
    */
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>
	      class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> 
	      class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase = T_Alpha_complex_base_3>  
    class T_Alpha_complex_of_molecular_model : 
      public 
      TAlphaComplexBase<T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>, CGAL::Tag_false>
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model<ParticleTraits,
						 TAlphaComplexVertexBase, 
						 TAlphaComplexCellBase,
						 TAlphaComplexBase>      Self;

      typedef T_Alpha_complex_of_molecular_model_traits
      <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>   Alpha_complex_of_molecular_model_traits;

      typedef T_Triangulation_of_molecular_model
      <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>   Triangulation_of_molecular_model;

      typedef TAlphaComplexBase
      <Triangulation_of_molecular_model, CGAL::Tag_false>                Base;

      typedef typename Alpha_complex_of_molecular_model_traits::FT       FT;

      typedef typename Alpha_complex_of_molecular_model_traits::
      Get_geometric_representation                                            Get_geometric_representation;

      typedef typename Base::Vertex                                      Particle_vertex;

      typedef typename Base::Vertex_handle                               Particle_vertex_handle;
    
      //! \name Attributes
      //! @{

    private:

      Get_geometric_representation m_get_geometric_rep;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Alpha_complex_of_molecular_model(const FT& alpha = 0.);

      inline T_Alpha_complex_of_molecular_model(Triangulation_of_molecular_model& T,
						const FT& alpha = 0.);

      //! @}
      //! \name Modifiers
      //! @{

    public:

      inline Particle_vertex_handle insert(const typename Base::Point& p);

      inline Particle_vertex_handle insert(typename ParticleTraits::Particle_type& p);

      //! @}

    };//end class T_Alpha_complex_of_molecular_model

    //Implementation

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    T_Triangulation_of_molecular_model(void)
      : Base()
    {
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    template <class InputIterator>
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    T_Triangulation_of_molecular_model(InputIterator begin, InputIterator end)
      : Base()
    {
      this->insert(begin, end);
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    typename T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Particle_vertex_handle
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    insert(const typename Base::Point& p, typename Base::Cell_handle c)
    {
      Particle_vertex_handle v = Base::insert(p, c);
      return v;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    typename T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Particle_vertex_handle
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    insert(typename ParticleTraits::Particle_type& p)
    {
      typename Base::Point point = this->m_get_geometric_rep(p);
      Particle_vertex_handle v = Base::insert(point);
      if(this->is_vertex(v))
	v->set_particle(p);
      return v;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    template <class InputIterator>
    void
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    insert(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->insert(*it);
    }
  
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    T_Alpha_complex_of_molecular_model(const FT& alpha)
      : Base(alpha)
    {
      //Warning Here !!!!
      //Base::set_mode(Base::GENERAL);
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    T_Alpha_complex_of_molecular_model(Triangulation_of_molecular_model& T, const FT& alpha)
      : Base(T, alpha)	
    {
      //Warning Here !!!!
      //Base::set_mode(Base::GENERAL);
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    typename T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Particle_vertex_handle
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    insert(typename ParticleTraits::Particle_type& p)
    {
      Particle_vertex_handle v = Base::insert(this->m_get_geometric_rep(p));
      if(Base::is_vertex(v))
	v->set_particle(p);
      return v;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    typename T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Particle_vertex_handle
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    insert(const typename Base::Point& p)
    {
      Particle_vertex_handle v = Base::insert(p);
      return v;
    }
  
  }//end namespace CSB

  //Specialization of Triangulation_extension_3
  namespace GT
  {
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    class T_Triangulation_extension_3<SBL::CSB::T_Triangulation_of_molecular_model
				       <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase> > : 
      public T_Triangulation_extension_3_base<SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, 
											   TAlphaComplexVertexBase,
											   TAlphaComplexCellBase> 
					      >
    {
    public:
      typedef T_Triangulation_extension_3_base<SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, 
											    TAlphaComplexVertexBase,
											    TAlphaComplexCellBase> 
					       >                                                                         Base;

      class Is_less_vertex
      {
      public:
	inline bool operator()(const typename Base::Vertex_handle& u, const typename Base::Vertex_handle& v)const
	{
	  return *u < *v;
	}
      };//end class Is_less_vertex

      typedef typename Base::template T_Vertex_handle_with_order
      <Is_less_vertex> Vertex_handle_with_order;

    };//end class T_Triangulation_extension_3 for Triangulation_of_molecular_model
    
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    class T_Triangulation_extension_3<SBL::CSB::T_Alpha_complex_of_molecular_model
				      <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase> > :
      public T_Triangulation_extension_3_base<SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, 
											   TAlphaComplexVertexBase,
											   TAlphaComplexCellBase,
											   TAlphaComplexBase>  
					      >
    {
    public:
      typedef T_Triangulation_extension_3_base<SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, 
											    TAlphaComplexVertexBase,
											    TAlphaComplexCellBase,
											    TAlphaComplexBase> 
					       >                                                                         Base;


      class Is_less_vertex
      {
      public:
	inline bool operator()(const typename Base::Vertex_handle& u, const typename Base::Vertex_handle& v)const
	{
	  return *u < *v;
	}
      };//end class Is_less_vertex
      
      typedef typename Base::template T_Vertex_handle_with_order
      <Is_less_vertex> Vertex_handle_with_order;

    };//end class T_Triangulation_extension_3 for Alpha_complex_of_molecular_model
    
  }//end namespace GT
  
}//end namespace SBL


#endif
