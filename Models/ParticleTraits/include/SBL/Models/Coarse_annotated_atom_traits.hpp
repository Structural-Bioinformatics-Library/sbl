#ifndef _SBL_MODELS_COARSE_ATOM_TRAITS_HPP_
#define _SBL_MODELS_COARSE_ATOM_TRAITS_HPP_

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

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include "Default_atom_traits.hpp"
#endif


//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace Models
  {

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

      typedef T_Coarse_atom_traits<GeometricKernel, SystemItems>   Self;

      //! \brief Geometric primitives for representing coarse atoms with exact coordinates, from the CGAL library.
      typedef GeometricKernel                                      Geometric_kernel;

      typedef typename Geometric_kernel::FT                        FT;

      //! \brief Representation of a molecular system using the ESBTL library.
      typedef ESBTL::Molecular_system<SystemItems, 
				      typename Geometric_kernel::Point_3>   Molecular_system;

      //! \brief Representation of an atom of a molecular system.
      typedef typename Molecular_system::Atom                               Atom_base;

      //! \brief Rerpesentation of a coarse atom of a molecular system.
      typedef ESBTL::Coarse_atom<Atom_base, typename Geometric_kernel::Point_3>  Atom;

    private:

      typedef ESBTL::Generic_classifier
      <ESBTL::Radius_of_coarse_atom<FT, Atom> >         Atom_classifier;

      static Atom_classifier                              s_atom_classifier;

    public:

      static inline void set_atomic_group_radii(const std::string& filename)
      {
      }

      //! \brief Wrapper representing the coarse atom.
      //! \details In particular, the data structure is serializible.
      struct Particle_base
      {

      private:

	static unsigned s_count;

	unsigned        m_instance_index;

	bool            m_is_fake;

	bool            m_is_built;

	unsigned        m_index;

	FT              m_x;

	FT              m_y;

	FT              m_z;

	FT              m_radius;

	bool            m_is_hetatm;

	std::string     m_residue_name;

	char            m_chain_identifier;

	unsigned        m_residue_sequence_number;

	char            m_insertion_code;

	int             m_system_index;

      public:

	Particle_base(void)
	  : m_instance_index(Particle_base::s_count++),
	    m_is_fake(false),
	    m_is_built(false),
	    m_x(0),
	    m_y(0),
	    m_z(0),
	    m_radius(0),
	    m_is_hetatm(false)
	{
	}

	Particle_base(const Atom& particle)
	  : m_instance_index(Particle_base::s_count++),
	    m_is_fake(false),
	    m_is_built(false),
	    m_x(0),
	    m_y(0),
	    m_z(0),
	    m_radius(0),
	    m_is_hetatm(false)
	{
	  this->build(particle);
	}

      public:

	bool is_fake(void)const
	{
	  assert(this->m_is_built);
	  return this->m_is_fake;
	}

	bool is_hetatm(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_is_hetatm;
	}

	unsigned index(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_index;
	}

	unsigned get_instance_index(void)const
	{
	  assert(this->m_is_built && this->m_is_fake);
	  return this->m_instance_index;
	}

	const std::string& residue_name(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_residue_name;
	}

	char chain_identifier(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_chain_identifier;
	}

	unsigned residue_sequence_number(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_residue_sequence_number;
	}

	char insertion_code(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_insertion_code;
	}

	int system_index(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_system_index;
	}

	const FT&  x(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_x;
	}

	const FT& y(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_y;
	}

	const FT&  z(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_z;
	}

	const FT&  radius(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_radius;
	}

      public:

	void build(const Atom& particle)
	{
	  assert(!this->m_is_built);
	  this->m_is_fake = false;
	  this->m_index = particle.index();
	  this->m_is_hetatm = particle.residue().atoms_begin()->is_hetatm();
	  this->m_residue_name = particle.residue().residue_name();
	  this->m_chain_identifier = particle.residue().chain_identifier();
	  this->m_residue_sequence_number = particle.residue().residue_sequence_number();
	  this->m_insertion_code = particle.residue().insertion_code();
	  this->m_system_index = particle.residue().chain().model().system().index();
	  this->m_x = particle.x();
	  this->m_y = particle.y();
	  this->m_z = particle.z();
	  this->m_radius = Self::s_atom_classifier.get_properties(particle).value();
	  this->m_is_built = true;
	}

	template <class ParticleBase>
	void build(const ParticleBase& particle)
	{
	  assert(!this->m_is_built);
	  this->m_is_fake = false;
	  this->m_index = particle.index();
	  this->m_is_hetatm = particle.is_hetatm();
	  this->m_residue_name = particle.residue_name();
	  this->m_chain_identifier = particle.chain_identifier();
	  this->m_residue_sequence_number = particle.residue_sequence_number();
	  this->m_insertion_code = particle.insertion_code();
	  this->m_system_index = particle.system_index();
	  this->m_x = particle.x();
	  this->m_y = particle.y();
	  this->m_z = particle.z();
	  this->m_radius = particle.radius();
	  this->m_is_built = true;
	}

	inline void build(void)
	{
	  assert(!this->m_is_built);
	  this->m_is_fake = true;
	  this->m_is_built = true;
	}

      public:

	inline std::string to_pdb(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);

	  std::ostringstream pdb_line;
	  if(this->m_is_hetatm)
	    pdb_line << "HETATM";
	  else
	    pdb_line << "ATOM  ";

	  //atom serial number
	  pdb_line << "     ";
	  pdb_line << " ";
	  //atom name
	  pdb_line << "    ";
	  //alternate location
	  pdb_line << " ";

	  assert(4 > this->m_residue_name.size());
	  if(this->m_residue_name.size() == 0)
	    pdb_line << "   ";
	  else if(this->m_residue_name.size() == 1)
	    pdb_line << "  " << this->m_residue_name;
	  else if(this->m_residue_name.size() == 2)
	    pdb_line << " " << this->m_residue_name;
	  else if(this->m_residue_name.size() == 3)
	    pdb_line << this->m_residue_name;

	  pdb_line << " " << this->m_chain_identifier;

	  if(this->m_residue_sequence_number < 10)
	    pdb_line << "   " << this->m_residue_sequence_number;
	  else if(this->m_residue_sequence_number < 100)
	    pdb_line << "  " << this->m_residue_sequence_number;
	  else if(this->m_residue_sequence_number < 1000)
	    pdb_line << " " << this->m_residue_sequence_number;
	  else if(this->m_residue_sequence_number < 10000)
	    pdb_line << this->m_residue_sequence_number;
	  else
	    assert(false);

	  pdb_line << this->m_insertion_code;

	  pdb_line << "   ";

	  std::ostringstream x; x << std::setprecision(5) << this->m_x;
	  for(unsigned i = 0; i < 8 - x.str().size(); i++)
	    pdb_line << " ";
	  pdb_line << x.str();

	  std::ostringstream y; y << std::setprecision(5) << this->m_y;
	  for(unsigned i = 0; i < 8 - y.str().size(); i++)
	    pdb_line << " ";
	  pdb_line << y.str();

	  std::ostringstream z; z << std::setprecision(5) << this->m_z;
	  for(unsigned i = 0; i < 8 - z.str().size(); i++)
	    pdb_line << " ";
	  pdb_line << z.str();

	  //occupancy
	  pdb_line << "      ";
	  //temp factor
	  pdb_line << "      ";
	  pdb_line << "          ";
	  //element
	  pdb_line << "  ";
	  //charge
	  pdb_line << "  ";

	  assert(pdb_line.str().size() == 80);
	  return pdb_line.str();
	}


      public:

	friend inline bool operator<(const Particle_base& a, const Particle_base& b)
	{
	  if(a.is_fake() == b.is_fake() && !a.is_fake())
	    {
	      if(a.chain_identifier() < b.chain_identifier())
		return true;
	      else if(a.chain_identifier() > b.chain_identifier())
		return false;
	      else
		{
		  if(a.residue_sequence_number() < b.residue_sequence_number())
		    return true;
		  else if(a.residue_sequence_number() > b.residue_sequence_number())
		    return false;
		  else
		    return a.index() < b.index();
		}
	    }
	  else if(a.is_fake() == b.is_fake() && a.is_fake())
	    return a.get_instance_index() < b.get_instance_index();
	  else 
	    return b.is_fake();
	}

	friend inline bool operator==(const Particle_base& a, const Particle_base& b)
	{
	  return !(a < b) && !(b < a);
	}

      public:
      
	friend class access;
      
	template<class Archive>
	void serialize(Archive& ar, const unsigned version)
	{
	  if(!this->m_is_fake)
	    {
	      ar & boost::serialization::make_nvp("is_hetatm", this->m_is_hetatm);
	      ar & boost::serialization::make_nvp("residue_name", this->m_residue_name);
	      ar & boost::serialization::make_nvp("chain_identifier", this->m_chain_identifier);
	      ar & boost::serialization::make_nvp("residue_sequence_number", m_residue_sequence_number);
	      ar & boost::serialization::make_nvp("insertion_code", this->m_insertion_code);
	      double x = CGAL::to_double(this->m_x); 
	      ar & boost::serialization::make_nvp("x", x);
	      if(this->m_x == 0) this->m_x = x;
	      double y = CGAL::to_double(this->m_y);
	      ar & boost::serialization::make_nvp("y", y);
	      if(this->m_y == 0) this->m_y = y;
	      double z = CGAL::to_double(this->m_z);
	      ar & boost::serialization::make_nvp("z", z);
	      if(this->m_z == 0) this->m_z = z;
	      double radius = CGAL::to_double(this->m_radius);
	      ar & boost::serialization::make_nvp("radius", radius);
	      if(this->m_radius == 0) this->m_radius = radius;
	      ar & boost::serialization::make_nvp("system_index", this->m_system_index);
	      ar & boost::serialization::make_nvp("index", this->m_index);
	    }
	  ar & boost::serialization::make_nvp("instance_index", this->m_instance_index);
	  if(this->m_instance_index > Particle_base::s_count)
	    Particle_base::s_count = this->m_instance_index;
	  if(!this->m_is_built)
	    this->m_is_built = true;
	}

      };//end struct Particle_base

      //! \brief Functor returning a weighted point representing the coarse atom.
      struct Get_weighted_point_from_particle
      {
    
      public:
    
	typedef typename Geometric_kernel::Point_3        Point_3;
    
	typedef typename Geometric_kernel::FT             FT;
    
	typedef CGAL::Weighted_point<Point_3, FT>         Weighted_point;

      public:

	Weighted_point operator()(const Particle_base& P, const FT& added_weight)const
	{
	  FT w = P.radius() + added_weight;
	  w *= w;
	  return Weighted_point(Point_3(P.x(), P.y(), P.z()), w);
	}

	Weighted_point operator()(const Atom& P, const FT& added_weight)const
	{
	  FT w = Self::s_atom_classifier.get_properties(P).value() + added_weight;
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
	    if(it->residue_name().compare("HOH") != 0)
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

    template <class GeometricKernel, class SystemItems> 
    typename T_Coarse_atom_traits<GeometricKernel, SystemItems>::Atom_classifier
    T_Coarse_atom_traits<GeometricKernel, SystemItems>::s_atom_classifier;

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

  }//end namespace Models

  namespace IO
  {

    template <class Drawer>
    struct VMD_draw<Drawer, SBL::Models::Coarse_atom_with_epick_traits::Particle_base>
    {
      inline VMD_draw(Drawer& drawer, const SBL::Models::Coarse_atom_with_epick_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.radius()) + drawer.get_added_radius() << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";
	drawer << "mol modselect $n top none\n";
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    template <class Drawer>
    struct VMD_draw<Drawer, SBL::Models::Coarse_atom_with_epeck_traits::Particle_base>
    {
      inline VMD_draw(Drawer& drawer, const SBL::Models::Coarse_atom_with_epeck_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.radius()) + drawer.get_added_radius() << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };
    

  }//end namespace IO

}//end namespace SBL

#endif
