#ifndef _ABS_MODELS_COARSE_ATOM_WITH_EPICK_TRAITS_HPP_
#define _ABS_MODELS_COARSE_ATOM_WITH_EPICK_TRAITS_HPP_

//! \file Coarse_atom_with_epick_traits.hpp
//!
//! \brief Model of ParticleTraits for defining coarse atoms.
//!
//! \details Dependency level: 0

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_COARSE_CLASSIFIER_H_
#define _ESBTL_COARSE_CLASSIFIER_H_
#include <ESBTL/coarse_classifier.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

/**
   \addPackageComponent{ParticleTraits}
   @{

   \struct Coarse_atom_with_epick_traits

   \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
   @}
   \nosubgrouping
*/
struct Coarse_atom_with_epick_traits
{

public:

  typedef CGAL::Exact_predicates_inexact_constructions_kernel Geometric_kernel;

  typedef ESBTL::Molecular_system<ESBTL::System_items_with_coarse_grain, 
				  Geometric_kernel::Point_3>   Molecular_system;

  typedef Molecular_system::Atom                               Atom;

  typedef ESBTL::Coarse_atom<Atom, Geometric_kernel::Point_3>  Coarse_atom;

  struct Particle
  {

  private:

    Coarse_atom  m_particle;

  public:

    const Coarse_atom& get_particle(void)const
    {
      return this->m_particle;
    }

  public:

    void set_particle(const Coarse_atom& particle)
    {
      this->m_particle = particle;
    }

      //! @}
      //! \name Serialization
      //! @{

    public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive>
    void save(Archive& ar, const unsigned version)const
    {
      int index = this->m_particle.index();
      ar & boost::serialization::make_nvp("index", index);
    }
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> 
    void load(Archive& ar, const unsigned version)
    {
      assert(false);
    }
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();

    //! @}

  };//end struct Particle

  struct Get_weighted_point_from_particle
  {
    
  public:
    
    typedef typename Geometric_kernel::Point_3        Point_3;
    
    typedef typename Geometric_kernel::FT             FT;
    
    typedef CGAL::Weighted_point<Point_3, FT>         Weighted_point;

  private:

    typedef ESBTL::Generic_classifier
    <ESBTL::Radius_of_coarse_atom<FT, Coarse_atom> >  Coarse_atom_classifier;

    Coarse_atom_classifier m_pseudo_atom_classifier;

  public:

    Weighted_point operator()(const Coarse_atom& P, const FT& added_weight)const
    {
      FT w = m_pseudo_atom_classifier.get_properties(P).value() + added_weight;
      w *= w;
      return Weighted_point(Point_3(P.x(), P.y(), P.z()), w);
    }

  };//end struct Get_weighted_point_from_particle

};//end struct T_Coarse_atom_with_epick_traits

#endif
