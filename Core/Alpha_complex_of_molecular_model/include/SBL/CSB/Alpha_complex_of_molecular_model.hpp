#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#define _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_

/**
   \file Alpha_complex_of_molecular_model.hpp
   \brief Class defining \f$\alpha\f$-complex types for using with molecular models.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 5\n
 
   <b>Dependency list</b> : 

   \li SBL/IO/Weighted_alpha_complex_3_serialized.hpp

   \li SBL/IO/Weighted_alpha_complex_3_with_VMD_output.hpp

   \li SBL/IO/Regular_triangulation_3_with_VMD_output.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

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

#ifndef _SBL_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

#ifndef _SBL_IO_WEIGHTED_ALPHA_COMPLEX_3_WITH_VMD_OUTPUT_HPP_
#include <SBL/IO/Weighted_alpha_complex_3_with_VMD_output.hpp>
#endif

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_WITH_VMD_OUTPUT_HPP_
#include <SBL/IO/Regular_triangulation_3_with_VMD_output.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class Dt, class AlphaExactComparisonTag>
    struct T_Alpha_complex_base_3;
    template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>
    struct T_Alpha_complex_vertex_base_3;
    template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag>
    struct T_Alpha_complex_cell_base_3;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    struct T_Alpha_complex_of_molecular_model_traits;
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
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Alpha_complex_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Dt Representation of a Delaunay Triangulation.
       }
    */
    template <class Dt, class AlphaExactComparisonTag>  
    struct T_Alpha_complex_base_3 : public CGAL::Fixed_alpha_shape_3<Dt>
    {
      inline T_Alpha_complex_base_3(const typename Dt::FT& alpha = 0.):CGAL::Fixed_alpha_shape_3<Dt>(alpha){}
      inline T_Alpha_complex_base_3(Dt& T, const typename Dt::FT& alpha = 0.):CGAL::Fixed_alpha_shape_3<Dt>(T, alpha){}
    };//end struct T_Alpha_complex_base_3
    
    /**
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Alpha_complex_vertex_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Traits Traits class for the alpha shape.
       }
    */
    template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>
    struct T_Alpha_complex_vertex_base_3 : public CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>
    {
    };//end struct T_Alpha_complex_vertex_base_3
    
    /**
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Alpha_complex_cell_base_3

       \brief Class allowing to have identical template parameters for Alpha_shape and Fixed_alpha_shape classes.

       \tparam Traits Traits class for the alpha shape.
       }
    */
    template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag>
    struct T_Alpha_complex_cell_base_3 : public CGAL::Fixed_alpha_shape_cell_base_3<Traits, Cb>
    {
    };//end struct T_Alpha_complex_cell_base_3
    
    /**
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Alpha_complex_of_molecular_model_traits

       \brief Class defining all the types related to the \f$\alpha\f$-complex of a molecular model.

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the
       \f$\alpha\f$-complex\, and for attaching atom data to their
       corresponding vertex.

       \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
       }
    */
    template <class ParticleTraits,
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3>
    struct T_Alpha_complex_of_molecular_model_traits
    {

      // Public Types

    public:

      typedef T_Alpha_complex_of_molecular_model_traits<ParticleTraits,
							TAlphaComplexVertexBase,
							TAlphaComplexCellBase>  Self;

    public:

      //! Alias for the template parameter.
      typedef ParticleTraits                                  Particle_traits;

      //! Representation of a particle of a molecular model.
      typedef typename ParticleTraits::Particle_base          Particle_base;

      //! Geometric kernel used for representing coordinates of the particle.
      typedef typename ParticleTraits::Geometric_kernel       Geometric_kernel;

      //! Number type used for representing the coordinates of the particle.
      typedef typename Geometric_kernel::FT                   FT;

      //! Functor constructing the 3D weighted point representing a particle.
      typedef typename ParticleTraits::
      Get_weighted_point_from_particle                        Get_weighted_point_from_particle;

    public:

      //! @}
      //! \internal
      //! \name Public Types
      //! @{

      //! \internal
      //! \brief Traits class for predicates and constructions of a 3D Regular triangulation.
      typedef CGAL::Regular_triangulation_euclidean_traits_3
      <Geometric_kernel>                                      Triangulation_traits;

      //! \internal
      //! \brief Base class for the representation of a vertex in the \f$\alpha\f$-complex
      typedef TAlphaComplexVertexBase
      <Triangulation_traits,
       CGAL::Triangulation_vertex_base_3<Triangulation_traits>,
       CGAL::Tag_false, CGAL::Tag_true>                       Vertex_base;


      //! \internal
      //! \brief Base vertex specialized into a particle.
      //! \details It requires a rebind structure as mentionned in the CGAL library.
      template < class GT, class Vb = CGAL::Triangulation_ds_vertex_base_3<> >
      class T_Particle_vertex_base : public Vb, public Particle_base
      {
      public:
	typedef T_Particle_vertex_base<GT, Vb> Self;
	template < class TDS2 >
	struct Rebind_TDS {
	  typedef typename Vb::template Rebind_TDS<TDS2>::Other  Vb2;
	  typedef T_Particle_vertex_base<GT, Vb2>                Other;
	};

	inline bool operator<(const Self& other)const
	{
	  std::cout << "poulpe" << std::endl;
	  return ((const Particle_base&)*this) < (const Particle_base&)other;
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
      };

      //! \internal
      //! \brief Instantiation of the base vertex specialized into a particle.
      typedef T_Particle_vertex_base
      <Triangulation_traits, Vertex_base>                       Particle_vertex_base;

      //! \internal
      //! \brief Base class for the representation of a cell in the \f$\alpha\f$-complex.
      typedef TAlphaComplexCellBase
      <Triangulation_traits,
       CGAL::Triangulation_cell_base_3<Triangulation_traits>,
       CGAL::Tag_false, CGAL::Tag_true>                         Cell_base;

      typedef CGAL::Triangulation_data_structure_3<Particle_vertex_base, Cell_base>   Triangulation_DS;

      //! \internal
      //! \brief Base regular triangulation of the \f$\alpha\f$-complex.
      typedef CGAL::Regular_triangulation_3
      <Triangulation_traits, Triangulation_DS>                  Regular_triangulation_3_base_base;

      //! \internal
      //! \brief Base serialized vertex of regular triangulation.
      typedef GT::T_Regular_triangulation_3_serialized_vertex
      <Regular_triangulation_3_base_base>                        Regular_triangulation_3_serialized_vertex_base;   

      //! \internal
      //! \brief Serialized vertex of regular triangulation.
      typedef GT::T_Triangulation_3_serialized_vertex_with_base
      <Regular_triangulation_3_base_base,
       Particle_base, 
       Regular_triangulation_3_serialized_vertex_base>         Regular_triangulation_3_serialized_vertex;

      //! \internal
      //! \brief Serialized regular triangulation.
      typedef GT::T_Regular_triangulation_3_serialized
      <Regular_triangulation_3_base_base, 
       Regular_triangulation_3_serialized_vertex>              Regular_triangulation_3_serialized;

      //! \internal
      //! \brief Serialized regular triangulation with VMD output.
      typedef GT::T_Regular_triangulation_3_with_VMD_output
      <Regular_triangulation_3_serialized>                     Regular_triangulation_3_base;
    
    };//end struct T_Alpha_complex_of_molecular_model_traits
        
  
    /**
       \addPackageComponent{Alpha_complex_of_molecular_model,
     
       \class T_Triangulation_of_molecular_model

       \brief Derived class from CGAL Regular triangulation for filling it with particles.

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the regular
       triangulation\, and for attaching atom data to their corresponding
       vertex.

       \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
       }
    */
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3>  
    class T_Triangulation_of_molecular_model : 
      public T_Alpha_complex_of_molecular_model_traits<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Regular_triangulation_3_base
    {

    public:

      typedef T_Triangulation_of_molecular_model<ParticleTraits> Self;

      typedef T_Alpha_complex_of_molecular_model_traits
      <ParticleTraits, 
       TAlphaComplexVertexBase, TAlphaComplexCellBase>           Alpha_complex_of_molecular_model_traits;

      typedef typename Alpha_complex_of_molecular_model_traits::
      Regular_triangulation_3_base                               Base;

      typedef typename Alpha_complex_of_molecular_model_traits::
      FT                                                         FT;

      typedef typename Alpha_complex_of_molecular_model_traits::
      Get_weighted_point_from_particle                           Get_weighted_point_from_particle;

      typedef typename Base::Vertex                              Particle;

      typedef typename Base::Vertex_handle                       Particle_handle;

    private:

      Get_weighted_point_from_particle m_get_weighted_point;

      FT                               m_added_radius;

    public:

      T_Triangulation_of_molecular_model(void);

      template <class InputIterator>
      T_Triangulation_of_molecular_model(InputIterator begin, InputIterator end, const FT& added_radius = 0.);

    public:

      inline const FT& get_added_radius(void)const;

      inline void set_added_radius(const FT& r);

      //! Insert a point in the triangulation. Note that the method build of the particle is not called (conflicts with the alpha-complex).
      inline Particle_handle insert(const typename Base::Point& p, 
				    typename Base::Cell_handle c = typename Base::Cell_handle());

      //! Insert a particle in the triangulation and builds the particle.
      template <class ParticleBase>
      inline Particle_handle insert(const ParticleBase& p);
    
      //! Insert a range of particles in the triangulation and builds the particles.
      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

    };//end class T_Triangulation_of_molecular_model
        
    /**
       \addPackageComponent{Alpha_complex_of_molecular_model,
     
       \class T_Alpha_complex_of_molecular_model

       \brief Derived class from CGAL alpha-complex for filling it with particles.

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the
       \f$\alpha\f$-complex\, and for attaching atom data to their
       corresponding vertex.

       \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
       }
    */
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base_3, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base_3,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase = T_Alpha_complex_base_3>  
    class T_Alpha_complex_of_molecular_model : 
      public 
    GT::T_Weighted_alpha_complex_3_with_VMD_output
    <GT::T_Weighted_alpha_complex_3_serialized
   
     <TAlphaComplexBase<T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>, CGAL::Tag_false>,

      GT::T_Triangulation_3_serialized_vertex_with_base
    
      <TAlphaComplexBase<T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>, CGAL::Tag_false>,
     
       typename ParticleTraits::Particle_base,

       GT::T_Weighted_alpha_complex_3_serialized_vertex
       <TAlphaComplexBase<T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>, CGAL::Tag_false> >
       >
      >
     >
    {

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
      <Triangulation_of_molecular_model, CGAL::Tag_false>                Alpha_complex_3_base_base;

      typedef GT::T_Weighted_alpha_complex_3_serialized_vertex
      <Alpha_complex_3_base_base>                                        Alpha_complex_3_serialized_vertex_base;

      typedef GT::T_Triangulation_3_serialized_vertex_with_base
      <Alpha_complex_3_base_base,
       typename ParticleTraits::Particle_base,
       Alpha_complex_3_serialized_vertex_base>                           Alpha_complex_3_serialized_vertex;

      typedef GT::T_Weighted_alpha_complex_3_serialized
      <Alpha_complex_3_base_base,
       Alpha_complex_3_serialized_vertex>                                Alpha_complex_3_serialized;

      typedef GT::T_Weighted_alpha_complex_3_with_VMD_output
      <Alpha_complex_3_serialized>                                       Base;

      typedef typename Alpha_complex_of_molecular_model_traits::FT       FT;

      typedef typename Alpha_complex_of_molecular_model_traits::
      Get_weighted_point_from_particle                                   Get_weighted_point_from_particle;

      typedef typename Base::Vertex                                      Particle;

      typedef typename Base::Vertex_handle                               Particle_handle;

    private:

      Get_weighted_point_from_particle m_get_weighted_point;

    public:

      inline T_Alpha_complex_of_molecular_model(const FT& alpha = 0.);

      inline T_Alpha_complex_of_molecular_model(Triangulation_of_molecular_model& T,
						const FT& alpha = 0.);

      //Reimplements insertion for particles

    public:

      inline Particle_handle insert(const typename Base::Point& p);

      template <class ParticleBase>
      inline Particle_handle insert(const ParticleBase& p);

    };//end class T_Alpha_complex_of_molecular_model

    //Implementation

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    T_Triangulation_of_molecular_model(void)
      : Base(),
	m_added_radius(0)
    {
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    template <class InputIterator>
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    T_Triangulation_of_molecular_model(InputIterator begin, InputIterator end, const FT& added_radius)
      : Base(),
	m_added_radius(added_radius)
    {
      this->insert(begin, end);
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    const typename T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::FT&
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    get_added_radius(void)const
    {
      return this->m_added_radius;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    void
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    set_added_radius(const FT& r)
    {
      this->m_added_radius = r;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    typename T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Particle_handle
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    insert(const typename Base::Point& p, typename Base::Cell_handle c)
    {
      Particle_handle v = Base::insert(p, c);
      if(Base::is_vertex(v))
	v->build();
      return v;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    template <class ParticleBase>
    typename T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Particle_handle
    T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::
    insert(const ParticleBase& p)
    {
      Particle_handle v = Base::insert(this->m_get_weighted_point(p, this->m_added_radius));
      if(this->is_vertex(v))
	v->build(p);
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
    template <class ParticleBase>
    typename T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Particle_handle
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    insert(const ParticleBase& p)
    {
      Particle_handle v = Base::insert(this->m_get_weighted_point(p, Base::get_added_radius()));
      if(Base::is_vertex(v))
	v->build(p);
      return v;
    }

    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    typename T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Particle_handle
    T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::
    insert(const typename Base::Point& p)
    {
      Particle_handle v = Base::insert(p);
      if(Base::is_vertex(v))
	v->build();
      return v;
    }
  
  }//end namespace CSB

  //Specialization of Triangulation_extension_3
  namespace GT
  {
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    struct T_Triangulation_extension_3<SBL::CSB::T_Triangulation_of_molecular_model
				       <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase> > : 
      public T_Triangulation_extension_3_base<SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, 
											   TAlphaComplexVertexBase,
											   TAlphaComplexCellBase> 
					      >
    {
      typedef T_Triangulation_extension_3_base<SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, 
											    TAlphaComplexVertexBase,
											    TAlphaComplexCellBase> 
					       >                                                                         Base;

      typedef typename Base::template T_Vertex_handle_with_order
      <std::less<typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, 
								       TAlphaComplexVertexBase, 
								       TAlphaComplexCellBase>::Vertex
		 >
       >                                                                                                                 Vertex_handle_with_order;

    };//end class T_Triangulation_extension_3 for Triangulation_of_molecular_model
    
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    struct T_Triangulation_extension_3<SBL::CSB::T_Alpha_complex_of_molecular_model
				      <ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase> > :
      public T_Triangulation_extension_3_base<SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, 
											   TAlphaComplexVertexBase,
											   TAlphaComplexCellBase,
											   TAlphaComplexBase>  
					      >
    {
      typedef T_Triangulation_extension_3_base<SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, 
											    TAlphaComplexVertexBase,
											    TAlphaComplexCellBase,
											    TAlphaComplexBase> 
					       >                                                                         Base;

      typedef typename Base::template T_Vertex_handle_with_order
	<std::less<typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, 
									 TAlphaComplexVertexBase, 
									 TAlphaComplexCellBase, 
									 TAlphaComplexBase>::Vertex
		   > 
	 >                                                                                                  Vertex_handle_with_order;
    };//end class T_Triangulation_extension_3 for Alpha_complex_of_molecular_model
    
  }//end namespace GT
  
}//end namespace SBL


#endif
