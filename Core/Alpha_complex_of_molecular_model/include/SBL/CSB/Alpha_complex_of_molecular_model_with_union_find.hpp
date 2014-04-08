#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_WITH_UNION_FIND_HPP_
#define __SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_WITH_UNION_FIND_HPP_

/**
   \file Alpha_complex_of_molecular_model_with_union_find.hpp
   \brief Class defining \f$\alpha\f$-complex types for using with molecular models.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 5\n
 
   <b>Dependency list</b> : 

   \li ABS-core/GT/IO/Weighted_alpha_complex_3_serialized.hpp

   \li ABS-core/GT/IO/Weighted_alpha_complex_3_with_VMD_output.hpp

   \li ABS-core/GT/IO/Regular_triangulation_3_with_VMD_output.hpp

   \li ABS-core/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include "SBL/CSB/Alpha_complex_of_molecular_model.hpp"
#endif

namespace SBL{

  namespace CSB{

    //List of classes
    template <class ParticleTraitsBase>
    struct T_Particle_traits_with_union_find;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    struct T_Alpha_complex_of_molecular_model_traits_with_union_find;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>
    class T_Triangulation_of_molecular_model_with_union_find;
    template <class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>
    class T_Alpha_complex_of_molecular_model_with_union_find;

    
    /**
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Particle_traits_with_union_find

       \brief Class defining all the types related to the \f$\alpha\f$-complex of a molecular model.

       }
    */
    template <class ParticleTraits,
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base>
    struct T_Alpha_complex_of_molecular_model_traits_with_union_find
    {

    
    };//end struct T_Particle_traits_with_union_find
        
    
    /**
       \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
       \struct T_Alpha_complex_of_molecular_model_traits_with_union_find

       \brief Class defining all the types related to the \f$\alpha\f$-complex of a molecular model.

       \details It uses ParticleTraits for determining the geometrical
       kernel used for the representation and computation of the
       \f$\alpha\f$-complex\, and for attaching atom data to their
       corresponding vertex.

       \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
       }
    */
    template <class ParticleTraits,
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase = T_Alpha_complex_vertex_base, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase = T_Alpha_complex_cell_base>
    struct T_Alpha_complex_of_molecular_model_traits_with_union_find
    {

      // Public Types

    public:

      typedef T_Alpha_complex_of_molecular_model_traits_with_unon_find<ParticleTraits,
								       TAlphaComplexVertexBase,
								       TAlphaComplexCellBase>  Self;

    public:

      //! Alias for the template parameter.
      typedef ParticleTraits                                  Particle_traits;

      typedef typename SBL::CADS::T_Union_find_specializes
      <typename ParticleTraits::Particle_base>                Union_find_for_particles;

      //! Representation of a particle of a molecular model with a union find structure.
      typedef typename Union_find_for_particles::Vertex        Particle_base;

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
	template < class TDS2 >
	struct Rebind_TDS {
	  typedef typename Vb::template Rebind_TDS<TDS2>::Other  Vb2;
	  typedef T_Particle_vertex_base<GT, Vb2>                Other;
	};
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

      //! \internal
      //! \brief Data Structure for the triangulation of the \f$\alpha\f$-complex.
      typedef CGAL::Triangulation_data_structure_3
      <Particle_vertex_base, Cell_base>                         Triangulation_DS;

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
     \addPackageInternalComponent{Alpha_complex_of_molecular_model,
     
     \struct T_Alpha_complex_of_molecular_model_with_union_find_traits

     \brief Class defining all the types related to the \f$\alpha\f$-complex of a molecular model.

     \details Each atom represented in the molecular model is also a
     vertex in a Union-Find data-structure. It uses ParticleTraits for
     determining the geometrical kernel used for the representation
     and computation of the \f$\alpha\f$-complex\, and for attaching
     atom data to their corresponding vertex.

     \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
     }
  */
  template <class ParticleTraits>  
  struct T_Alpha_complex_of_molecular_model_with_union_find_traits
  {

    // Public Types

  public:

    typedef T_Alpha_complex_of_molecular_model_with_union_find_traits<ParticleTraits>  Self;

  public:

    //! Alias for the template parameter.
    typedef ParticleTraits                                  Particle_traits;

    //! Union-Find data structure where the vertices are particles of a molecular model.
    typedef CADS::T_Union_find_specializes
    <typename ParticleTraits::Particle_base>                Union_find_for_particles;

    //! Representation of a particle of a molecular model, that is also a vertex in the Union-Find data structure.
    typedef typename Union_find_for_particles::Vertex       Particle_base;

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
    //! \brief Traits class for the regular triangulation in 3D.
    typedef CGAL::Regular_triangulation_euclidean_traits_3
    <Geometric_kernel>                                      Triangulation_traits;

    //! \internal
    //! \brief Base class for the representation of a vertex in the \f$\alpha\f$-complex.
    typedef CGAL::Fixed_alpha_shape_vertex_base_3
    <Triangulation_traits>                                  Vertex_base;

    //! \internal
    //! \brief Base vertex specialized into a particle.
    //! \details It requires a rebind structure as mentionned in the CGAL library.
    template < class GT, class Vb = Vertex_base>
    class T_Particle_vertex_base : public Vb, public Particle_base
    {
    public:
      template < class TDS2 >
      struct Rebind_TDS {
	typedef typename Vb::template Rebind_TDS<TDS2>::Other  Vb2;
	typedef T_Particle_vertex_base<GT, Vb2>                Other;
      };
    };

    //! \internal
    //! \brief Instantiation of the base vertex specialized into a particle.
    typedef T_Particle_vertex_base
    <Triangulation_traits, Vertex_base>                     Particle_vertex_base;

    //! \internal
    //! \brief Base class for the representation of a cell in the \f$\alpha\f$-complex.
    typedef CGAL::Fixed_alpha_shape_cell_base_3
    <Triangulation_traits>                                  AS_cell_base;

    //! \internal
    //! \brief Union-find data structure over the cells.
    typedef CADS::Union_find_default                        Union_find_for_contacts_order_4;

    //! \internal
    //! \brief Cell as a Union-Find vertex.
    typedef typename Union_find_for_contacts_order_4::Vertex Cell_with_UF;
    
    //! \internal
    //! \brief Base cell specialized into a union find vertex.
    //! \details It requires a rebind structure as mentionned in the CGAL library.
    template < class GT, class Cb = AS_cell_base>
    class T_Cell_base : public Cb, public Cell_with_UF
    {
    public:

      T_Cell_base(void)
	: Cb(), 
	  Cell_with_UF()
      {
      }

      T_Cell_base(typename Cb::Vertex_handle v0,
		  typename Cb::Vertex_handle v1,
		  typename Cb::Vertex_handle v2,
		  typename Cb::Vertex_handle v3)
	: Cb(v0, v1, v2, v3), 
	  Cell_with_UF()
      {
      }

      T_Cell_base(typename Cb::Vertex_handle v0,
		  typename Cb::Vertex_handle v1,
		  typename Cb::Vertex_handle v2,
		  typename Cb::Vertex_handle v3,
		  T_Cell_base<GT, Cb> n0,
		  T_Cell_base<GT, Cb> n1,
		  T_Cell_base<GT, Cb> n2,
		  T_Cell_base<GT, Cb> n3)
	: Cb(v0, v1, v2, v3, n0, n1, n2, n3), 
	  Cell_with_UF()
      {
      }

      template < class TDS2 >
      struct Rebind_TDS {
	typedef typename Cb::template Rebind_TDS<TDS2>::Other  Cb2;
	typedef T_Cell_base<GT, Cb2>                           Other;
      };
    };

    //! \internal
    //! \brief Instantiation of the base cell specialized into a Union-Find vertex.
    typedef T_Cell_base
    <Triangulation_traits, AS_cell_base>                    Cell_base;

    //! \internal
    //! \brief Data Structure for the triangulation of the \f$\alpha\f$-complex.
    typedef CGAL::Triangulation_data_structure_3
    <Particle_vertex_base, Cell_base>                       Triangulation_DS;

    //! \internal
    //! \brief Base regular triangulation of the \f$\alpha\f$-complex.
    typedef CGAL::Regular_triangulation_3
    <Triangulation_traits, Triangulation_DS>                  Regular_triangulation_3_base_base;

    //! \internal
    //! \brief Base serialized vertex of regular triangulation.
    typedef GT::T_Regular_triangulation_3_serialized_vertex
   <Regular_triangulation_3_base_base>                          Regular_triangulation_3_serialized_vertex_base;   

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


  };//end struct T_Alpha_complex_of_molecular_model_with_union_find_traits

  /**
     \addPackageComponent{Alpha_complex_of_molecular_model,
     
     \class T_Triangulation_of_molecular_model_with_union_find

     \brief Derived class from CGAL Regular triangulation for filling it with particles.

     \details It uses ParticleTraits for determining the geometrical
     kernel used for the representation and computation of the regular
     triangulation\, and for attaching atom data to their corresponding
     vertex.

     \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
     }
  */
  template <class ParticleTraits>  
  class T_Triangulation_of_molecular_model_with_union_find : 
    public T_Alpha_complex_of_molecular_model_with_union_find_traits<ParticleTraits>::Regular_triangulation_3_base
  {

  public:

    typedef T_Triangulation_of_molecular_model_with_union_find<ParticleTraits> Self;

    typedef T_Alpha_complex_of_molecular_model_with_union_find_traits
    <ParticleTraits>                                           Alpha_complex_of_molecular_model_with_union_find_traits;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Regular_triangulation_3_base                               Base;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    FT                                                         FT;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Get_weighted_point_from_particle                           Get_weighted_point_from_particle;

    typedef typename Base::Vertex_handle                       Particle;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Union_find_for_particles                                   Unioin_find_for_particles;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Union_find_for_contacts_order_4                            Unioin_find_for_contacts_order_4;

  private:

    Get_weighted_point_from_particle m_get_weighted_point;

  public:

    T_Triangulation_of_molecular_model_with_union_find(void);

    template <class InputIterator>
    T_Triangulation_of_molecular_model_with_union_find(InputIterator begin, InputIterator end,
						       const FT& added_weight = 0.);

  public:

    //! \brief Insert the point p in this triangulation.
    //! \details The optional input cell is a hint for the localization of p.
    inline Particle insert(const typename Base::Point& p, 
			   typename Base::Cell_handle c = typename Base::Cell_handle());

    //! \brief Insert the particle p in this triangulation with possibly grown radius.
    inline Particle  insert(const typename ParticleTraits::Particle_base::Particle_ESBTL& p, 
			    const FT& added_weight = 0.);
    
    //! \brief Insert all the particles in between [begin, end) in this triangulation with possibly grown radii.
    template <class InputIterator>
    inline void insert(InputIterator begin, InputIterator end,  const FT& added_weight = 0.);

  };//end class T_Triangulation_of_molecular_model_with_union_find
        
  /**
     \addPackageComponent{Alpha_complex_of_molecular_model,
     
     \class  T_Alpha_complex_of_molecular_model_with_union_find

     \brief Derived class from CGAL alpha-complex for filling it with particles.

     \details It uses ParticleTraits for determining the geometrical
     kernel used for the representation and computation of the
     \f$\alpha\f$-complex\, and for attaching atom data to their
     corresponding vertex.

     \tparam ParticleTraits Traits classes defining biophysical and geometric properties of a particle.
     }
  */
  template <class ParticleTraits>  
  class T_Alpha_complex_of_molecular_model_with_union_find : 
    public 
  GT::T_Weighted_alpha_complex_3_with_VMD_output
  <GT::T_Weighted_alpha_complex_3_serialized
   
   <CGAL::Fixed_alpha_shape_3<T_Triangulation_of_molecular_model<ParticleTraits> >,

    GT::T_Triangulation_3_serialized_vertex_with_base
    
    <CGAL::Fixed_alpha_shape_3<T_Triangulation_of_molecular_model<ParticleTraits> >,
     
     typename T_Alpha_complex_of_molecular_model_traits<ParticleTraits>::Particle_base,

     GT::T_Weighted_alpha_complex_3_serialized_vertex
     <CGAL::Fixed_alpha_shape_3<T_Triangulation_of_molecular_model<ParticleTraits> > >
     >
    >
   >
  {

  public:

    typedef T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits> Self;

    typedef T_Alpha_complex_of_molecular_model_with_union_find_traits
    <ParticleTraits>                                           Alpha_complex_of_molecular_model_with_union_find_traits;

    typedef T_Triangulation_of_molecular_model_with_union_find
    <ParticleTraits>                                           Triangulation_of_molecular_model;

    typedef CGAL::Fixed_alpha_shape_3
    <Triangulation_of_molecular_model>                         Alpha_complex_3_base_base;

    typedef GT::T_Weighted_alpha_complex_3_serialized_vertex
    <Alpha_complex_3_base_base>                                Alpha_complex_3_serialized_vertex_base;

    typedef GT::T_Triangulation_3_serialized_vertex_with_base
    <Alpha_complex_3_base_base,
     typename Alpha_complex_of_molecular_model_traits::Particle_base,
     Alpha_complex_3_serialized_vertex_base>                   Alpha_complex_3_serialized_vertex;

    typedef GT::T_Weighted_alpha_complex_3_serialized
    <Alpha_complex_3_base_base,
     Alpha_complex_3_serialized_vertex>                        Alpha_complex_3_serialized;

    typedef GT::T_Weighted_alpha_complex_3_with_VMD_output
    <Alpha_complex_3_serialized>                               Base;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    FT                                                         FT;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Get_weighted_point_from_particle                           Get_weighted_point_from_particle;

    typedef typename Base::Vertex_handle                       Particle;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Union_find_for_particles                                   Union_find_for_particles;

    typedef typename Alpha_complex_of_molecular_model_with_union_find_traits::
    Union_find_for_contacts_order_4                            Union_find_for_contacts_order_4;

  private:

    Get_weighted_point_from_particle m_get_weighted_point;

  public:

    inline T_Alpha_complex_of_molecular_model_with_union_find(void);

    inline T_Alpha_complex_of_molecular_model_with_union_find(Triangulation_of_molecular_model& T);

  public:

    //! \brief Insert the point p in this alpha-complex.
    inline Particle insert(const typename Base::Point& p);

    //! \brief Insert the particle p in this alpha-complex with possibly grown radius.
    inline Particle insert(const typename ParticleTraits::Particle_base::Particle_ESBTL& p, 
			   const FT& added_weight = 0.);

  };//end class T_Alpha_complex_of_molecular_model_with_union_find

  //Implementation

  template <class ParticleTraits>
  T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::
  T_Triangulation_of_molecular_model_with_union_find(void)
    : Base()
  {
  }

  template <class ParticleTraits>
  template <class InputIterator>
  T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::
  T_Triangulation_of_molecular_model_with_union_find(InputIterator begin, InputIterator end, const FT& added_weight)
    : Base()
  {
    this->insert(begin, end, added_weight);
  }

  template <class ParticleTraits>
  typename T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::Particle
  T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::
  insert(const typename Base::Point& p, typename Base::Cell_handle c)
  {
    Particle v = Base::insert(p, c);
    if(Base::is_vertex(v))
      v->set_particle();
    return v;
  }

  template <class ParticleTraits>
  typename T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::Particle
  T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::
  insert(const typename ParticleTraits::Particle_base::Particle_ESBTL& p, const FT& added_weight)
  {
    Particle v = Base::insert(this->m_get_weighted_point(p, added_weight));
    if(Base::is_vertex(v))
      v->set_particle(p);
    return v;
  }

  template <class ParticleTraits>
  template <class InputIterator>
  void
  T_Triangulation_of_molecular_model_with_union_find<ParticleTraits>::
  insert(InputIterator begin, InputIterator end, const FT& added_weight)
  {
    for(InputIterator it = begin; it != end; it++)
      this->insert(*it, added_weight);
  }
  
  template <class ParticleTraits>
  T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::
  T_Alpha_complex_of_molecular_model_with_union_find(void)
    : Base()
  {
  }

  template <class ParticleTraits>
  T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::
  T_Alpha_complex_of_molecular_model_with_union_find(Triangulation_of_molecular_model& T)
    : Base(T)
  {
  }

  template <class ParticleTraits>
  typename T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::Particle
  T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::insert(const typename Base::Point& p)
  {
    Particle v = Base::insert(p, c);
    if(Base::is_vertex(v))
      v->set_particle();
    return v;
  }

  template <class ParticleTraits>
  typename T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::Particle
  T_Alpha_complex_of_molecular_model_with_union_find<ParticleTraits>::
  insert(const typename ParticleTraits::Particle_base::Particle_ESBTL& p, const FT& added_weight)
  {
    Particle v = Base::insert(this->m_get_weighted_point(p, added_weight));
    if(Base::is_vertex(v))
      v->set_particle(p);
    return v;
  }
  
};//end namespace CSB

#endif
