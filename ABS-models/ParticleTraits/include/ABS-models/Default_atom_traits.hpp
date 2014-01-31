#ifndef _ABS_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#define _ABS_MODELS_DEFAULT_ATOM_TRAITS_HPP_

/** \file Default_atom_traits.hpp
   \brief Model of ParticleTraits for defining atoms.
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

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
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

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

//List of classes
template <class GeometricKernel, class SystemItems> struct T_Default_atom_traits;
struct Default_atom_with_epeck_traits;
struct Default_atom_with_epick_traits;

/**
   \addPackageInternalComponent{ParticleTraits,
   
   \struct T_Default_atom_traits

   \brief Traits class defining atoms traits (biophysical and geometric properties).
   }
*/
template <class GeometricKernel, class SystemItems>
struct T_Default_atom_traits
{

public:

  typedef T_Default_atom_traits<GeometricKernel, SystemItems>  Self;

  //! \brief Geometric primitives for representing atoms with exact coordinates, from the CGAL library.
  typedef GeometricKernel                                      Geometric_kernel;

  //! \brief Representation of a molecular system using the ESBTL library.
  typedef ESBTL::Molecular_system<SystemItems, 
				  typename Geometric_kernel::Point_3> Molecular_system;

  //! \brief Representation of an atom of a molecular system.
  typedef typename Molecular_system::Atom                      Atom;

  //! \brief Wrapper representing the atom.
  //! \details In particular, the data structure is serializible.
  struct Particle_base
  {

  public:

    typedef Atom    Particle_ESBTL;

  private:

    Atom             m_particle;

    bool             m_is_fake;

  public:

    const Atom& get_particle(void)const
    {
      return this->m_particle;
    }

    unsigned get_index(void)const
    {
      return this->m_particle.atom_serial_number();
    }

  public:

    void set_particle(const Atom& particle)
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
      if(this->m_particle.is_hetatm())
	pdb_line << "HETATM";
      else
	pdb_line << "ATOM  ";
      if(this->m_particle.atom_serial_number() < 10)
	pdb_line << "    " << this->m_particle.atom_serial_number();
      else if(this->m_particle.atom_serial_number() < 100)
	pdb_line << "   " << this->m_particle.atom_serial_number();
      else if(this->m_particle.atom_serial_number() < 1000)
	pdb_line << "  " << this->m_particle.atom_serial_number();
      else if(this->m_particle.atom_serial_number() < 10000)
	pdb_line << " " << this->m_particle.atom_serial_number();
      else if(this->m_particle.atom_serial_number() < 100000)
	pdb_line << this->m_particle.atom_serial_number();
      else
	assert(false);

      pdb_line << " ";

      assert(5 > this->m_particle.atom_name().size());
      for(unsigned i = 0; i < 4 - this->m_particle.atom_name().size(); i++)
	pdb_line << " ";
      pdb_line << this->m_particle.atom_name();

      pdb_line << this->m_particle.alternate_location();

      assert(4 > this->m_particle.residue_name().size());
      if(this->m_particle.residue_name().size() == 0)
	pdb_line << "   ";
      else if(this->m_particle.residue_name().size() == 1)
	pdb_line << "  " << this->m_particle.residue_name();
      else if(this->m_particle.residue_name().size() == 2)
	pdb_line << " " << this->m_particle.residue_name();
      else if(this->m_particle.residue_name().size() == 3)
	pdb_line << this->m_particle.residue_name();

      pdb_line << " " << this->m_particle.chain_identifier();

      if(this->m_particle.residue_sequence_number() < 10)
	pdb_line << "   " << this->m_particle.residue_sequence_number();
      else if(this->m_particle.residue_sequence_number() < 100)
	pdb_line << "  " << this->m_particle.residue_sequence_number();
      else if(this->m_particle.residue_sequence_number() < 1000)
	pdb_line << " " << this->m_particle.residue_sequence_number();
      else if(this->m_particle.residue_sequence_number() < 10000)
	pdb_line << this->m_particle.residue_sequence_number();
      else
	assert(false);

      pdb_line << this->m_particle.insertion_code();

      pdb_line << "   ";

      std::ostringstream x; x << std::setprecision(5) << this->m_particle.x();
      for(unsigned i = 0; i < 8 - x.str().size(); i++)
	pdb_line << " ";
      pdb_line << x.str();

      std::ostringstream y; y << std::setprecision(5) << this->m_particle.y();
      for(unsigned i = 0; i < 8 - y.str().size(); i++)
	pdb_line << " ";
      pdb_line << y.str();

      std::ostringstream z; z << std::setprecision(5) << this->m_particle.z();
      for(unsigned i = 0; i < 8 - z.str().size(); i++)
	pdb_line << " ";
      pdb_line << z.str();

      std::ostringstream occ; occ << std::setprecision(3) << this->m_particle.occupancy();
      for(unsigned i = 0; i < 6 - occ.str().size(); i++)
	pdb_line << " ";
      pdb_line << occ.str();

      std::ostringstream temp; temp << std::setprecision(4) << this->m_particle.temperature_factor();
      for(unsigned i = 0; i < 6 - temp.str().size(); i++)
	pdb_line << " ";
      pdb_line << temp.str();

      pdb_line << "          ";

      if(this->m_particle.element().size() == 1)
	pdb_line << " " << this->m_particle.element();
      else if(this->m_particle.element().size() == 2)
	pdb_line << this->m_particle.element();
      else
	assert(false);

      //pdb_line << this->m_particle.charge();
      pdb_line << "  ";

      assert(pdb_line.str().size() == 80);
      return pdb_line.str();
    }

  public:

    friend inline bool operator<(const Particle_base& a, const Particle_base& b)
    {
      return a.get_index() < b.get_index();
    }

    friend inline bool operator==(const Particle_base& a, const Particle_base& b)
    {
      return a.get_index() == b.get_index();
    }

  public:

    friend class access;
      
    template<class Archive>
    void save(Archive& ar, const unsigned version)const
    {
      std::string atom_name = this->m_particle.atom_name();
      ar & boost::serialization::make_nvp("atom_name", atom_name);
      std::string element = this->m_particle.element();
      ar & boost::serialization::make_nvp("element", element);
      int atom_serial_number = this->m_particle.atom_serial_number();
      ar & boost::serialization::make_nvp("atom_serial_number", atom_serial_number);
      std::string residue_name = this->m_particle.residue_name();
      ar & boost::serialization::make_nvp("residue_name", residue_name);
      int residue_sequence_number = this->m_particle.residue_sequence_number();
      ar & boost::serialization::make_nvp("residue_sequence_number", residue_sequence_number);
      std::ostringstream chain_identifier_oss;
      chain_identifier_oss << this->m_particle.chain_identifier();
      std::string chain_identifier = chain_identifier_oss.str();
      ar & boost::serialization::make_nvp("chain_identifier", chain_identifier);
      int system_index = this->m_particle.system_index();
      ar & boost::serialization::make_nvp("system_index", system_index);
    }
      
    template<class Archive> 
    void load(Archive& ar, const unsigned version)
    {
      assert(false);
    }
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();

  };//end struct Particle_base

private:

  static std::string s_atomic_group_radii_filename;

public:

  static inline void set_atomic_group_radii_filename(const std::string& filename)
  {
    Self::s_atomic_group_radii_filename = filename;
  }

  //! \brief Functor returning a weighted point representing the atom.
  struct Get_weighted_point_from_particle
  {

  public:

    typedef typename Geometric_kernel::Point_3          Point_3;

    typedef typename Geometric_kernel::FT               FT;

    typedef CGAL::Weighted_point<Point_3, FT>  Weighted_point;

  private:

    typedef ESBTL::Generic_classifier
    <ESBTL::Name_and_radius_of_atom<FT, Atom> >          Atom_classifier;

    Atom_classifier*   m_atom_classifier;

  public:

    inline Get_weighted_point_from_particle(void)
      : m_atom_classifier(Self::s_atomic_group_radii_filename.compare("") == 0 ? 
			  new Atom_classifier() :
			  new Atom_classifier(Self::s_atomic_group_radii_filename))
    {	
    }

    inline ~Get_weighted_point_from_particle(void)
    {	
      delete this->m_atom_classifier;
    }

  public:

    inline Weighted_point operator()(const Atom& A, const FT& added_weight)const
    {	
      FT w = this->m_atom_classifier->get_properties(A).radius + added_weight;
      w *= w;
      return Weighted_point(Point_3(A.x(), A.y(), A.z()), w);
    }

  };//end struct Get_weighted_point_from_particle

  struct Default_atoms_builder
  {
    
    template <class OutputIterator>
    inline OutputIterator operator()(typename Molecular_system::Model& model,
				     OutputIterator out)const
    {
      out = std::copy(model.atoms_begin(), model.atoms_end(), out);
      return out;      
    }

  };//end struct Default_atoms_builder

};//end struct T_Default_atom_traits

template <class GeometricKernel, class SystemItems> 
std::string
T_Default_atom_traits<GeometricKernel, SystemItems>::s_atomic_group_radii_filename = "";

/**
   \addPackageComponent{ParticleTraits,
   
   \struct Default_atom_with_epeck_traits

   \brief Traits class defining atoms traits (biophysical and geometric properties).
   }
*/
struct Default_atom_with_epeck_traits :
  public T_Default_atom_traits<CGAL::Exact_predicates_exact_constructions_kernel,
			       ESBTL::Default_system_items>
{
};

/**
   \addPackageComponent{ParticleTraits,
   
   \struct Default_atom_with_epick_traits

   \brief Traits class defining atoms traits (biophysical and geometric properties).
   }
*/
struct Default_atom_with_epick_traits :
  public T_Default_atom_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
			       ESBTL::Default_system_items>
{
};

#endif
