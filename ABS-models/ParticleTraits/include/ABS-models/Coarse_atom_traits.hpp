#ifndef _ABS_MODELS_COARSE_ATOM_TRAITS_HPP_
#define _ABS_MODELS_COARSE_ATOM_TRAITS_HPP_

/** \file Coarse_atom_traits.hpp
   \brief Model of ParticleTraits for defining coarse atoms.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_COARSE_CLASSIFIER_H_
#define _ESBTL_COARSE_CLASSIFIER_H_
#include <ESBTL/coarse_classifier.h>
#endif

#ifndef _ESBTL_COARSE_CREATORS_H_
#define _ESBTL_COARSE_CREATORS_H_
#include <ESBTL/coarse_creators.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#endif

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

#ifndef _ABS_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include "Default_atom_traits.hpp"
#endif


//! \cond
using namespace boost::serialization;
//! \endcond

//List of classes
template <class GeometricKernel, class SystemItems> struct T_Coarse_atom_traits;
struct Coarse_atom_with_epeck_traits;
struct Coarse_atom_with_epick_traits;

/**
   \addPackageInternalComponent{ParticleTraits,
   
   \struct T_Coarse_atom_traits

   \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
   }
*/
template <class GeometricKernel, class SystemItems>
struct T_Coarse_atom_traits
{

public:

  //! \brief Geometric primitives for representing coarse atoms with exact coordinates, from the CGAL library.
  typedef GeometricKernel                                      Geometric_kernel;

  //! \brief Representation of a molecular system using the ESBTL library.
  typedef ESBTL::Molecular_system<SystemItems, 
				  typename Geometric_kernel::Point_3>   Molecular_system;

  //! \brief Representation of an atom of a molecular system.
  typedef typename Molecular_system::Atom                               Atom;

  //! \brief Rerpesentation of a coarse atom of a molecular system.
  typedef ESBTL::Coarse_atom<Atom, typename Geometric_kernel::Point_3>  Coarse_atom;

  //! \brief Wrapper representing the coarse atom.
  //! \details In particular, the data structure is serializible.
  struct Particle_base
  {

  public:

    typedef Coarse_atom    Particle_ESBTL;

  private:

    Coarse_atom  m_particle;

    static unsigned s_count;

    unsigned        m_index;

    bool            m_is_fake;

  public:

    Particle_base(void)
      : m_index(Particle_base::s_count++),
	m_is_fake(true)
    {
    }

    Particle_base(const Particle_base& other)
      : m_particle(other.m_particle),
	m_index(other.m_index),
	m_is_fake(other.m_is_fake)
    {
    }

  public:

    inline const Coarse_atom& get_particle(void)const
    {
      return this->m_particle;
    }

    unsigned get_index(void)const
    {
      return this->m_index;
    }

  public:

    inline void set_particle(const Coarse_atom& particle)
    {
      this->m_particle = particle;
      this->m_is_fake = false;
    }

    inline void set_particle(void)
    {
      this->m_is_fake = true;
    }

  public:

    inline std::string to_pdb(void)const
    {
      std::ostringstream pdb_line;
      for(typename Molecular_system::Residue::Atoms_const_iterator
	    it = this->m_particle.residue().atoms_begin(); 
	  it != this->m_particle.residue().atoms_end(); it++)
	{
	  typename T_Default_atom_traits<Geometric_kernel, SystemItems>::Particle_base p;
	  p.set_particle(*it);
	  pdb_line << p.to_pdb() << std::endl;
	}
      return pdb_line.str();
    }


  public:

    friend inline bool operator<(const Particle_base& a, const Particle_base& b)
    {
      if(a.get_particle().residue().residue_sequence_number() < b.get_particle().residue().residue_sequence_number())
	return true;
      else if(a.get_particle().residue().residue_sequence_number() > b.get_particle().residue().residue_sequence_number())
	return false;
      else
	return a.get_particle().index() < b.get_particle().index();
    }

    friend inline bool operator==(const Particle_base& a, const Particle_base& b)
    {
      return !(a < b) && !(b < a);
    }

  public:
      
    friend class access;
      
    template<class Archive>
    void save(Archive& ar, const unsigned version)const
    {
      int index = this->get_index();
      ar & boost::serialization::make_nvp("index", index);
    }
      
    template<class Archive> 
    void load(Archive& ar, const unsigned version)
    {
      assert(false);
    }
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();

  };//end struct Particle_base

  //! \brief Functor returning a weighted point representing the coarse atom.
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

  struct Coarse_atoms_one_barycenter_builder
  {
    
    template <class OutputIterator>
    inline OutputIterator operator()(typename Molecular_system::Model& model,
				     OutputIterator out)const
    {
      ESBTL::Coarse_creator_closest_to_barycenter<typename Molecular_system::Residue, 
						  typename Geometric_kernel::FT> creator;
  
      for(typename Molecular_system::Model::Residues_iterator 
	    it = model.residues_begin();
	  it != model.residues_end(); it++)
	it->create_coarse_atoms(creator);
      out = std::copy(ESBTL::coarse_atoms_begin(model), ESBTL::coarse_atoms_end(model), out);
      return out;
    }
    
  };//end struct Coarse_atoms_one_barycenter_builder

  struct Coarse_atoms_two_barycenters_builder
  {
    
    template <class OutputIterator>
    inline OutputIterator operator()(typename Molecular_system::Model& model,
				     OutputIterator out)const
    {
      ESBTL::Coarse_creator_two_barycenters<typename Molecular_system::Residue> creator;
  
      for(typename Molecular_system::Model::Residues_iterator 
	    it = model.residues_begin();
	  it != model.residues_end(); it++)
	it->create_coarse_atoms(creator);
      out = std::copy(ESBTL::coarse_atoms_begin(model), ESBTL::coarse_atoms_end(model), out);
      return out;
    }
    
  };//end struct Coarse_atoms_two_barycenters_builder
  
};//end struct T_Coarse_atom_traits

template <class GeometricKernel, class SystemItems>
unsigned T_Coarse_atom_traits<GeometricKernel, SystemItems>::Particle_base::s_count = 0;

/**
   \addPackageComponent{ParticleTraits,

   \struct Coarse_atom_with_epeck_traits

   \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
   }
*/
struct Coarse_atom_with_epeck_traits
  : public T_Coarse_atom_traits<CGAL::Exact_predicates_exact_constructions_kernel,
				ESBTL::System_items_with_coarse_grain>
{
};

/**
   \addPackageComponent{ParticleTraits,

   \struct Coarse_atom_with_epick_traits

   \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
   }
*/
struct Coarse_atom_with_epick_traits
  : public T_Coarse_atom_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
				ESBTL::System_items_with_coarse_grain>
{
};

#endif
