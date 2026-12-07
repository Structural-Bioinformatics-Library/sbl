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
#ifndef _SBL_MODELS_ATOM_WITH_FLAT_INFO_TRAITS_HPP_
#define _SBL_MODELS_ATOM_WITH_FLAT_INFO_TRAITS_HPP_

/** \file Atom_with_flat_info_traits.hpp
   \brief Model of ParticleTraits for defining atoms.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li CGAL

   \li boost/serialization
*/

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/pdb.h>

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_OARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_oarchive.hpp>
#endif

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace Models
  {
    //List of classes
    template <class NT> class T_Atom_with_flat_info;
    template <class GeometricKernel, class SystemItems> class T_Atom_with_flat_info_traits;

    /**
       \sbl_add_package_internal_class{ParticleTraits,
       \class T_Atom_with_flat_info

       \brief  Wrapper representing the atom.

       \details In particular\, the data structure is serializible.
       }
    */
    template <class NT>
    class T_Atom_with_flat_info
      {

      public:

	typedef T_Atom_with_flat_info<NT>     Self;

	typedef NT                            FT;

      private:

	bool             m_is_fake;

	bool             m_is_built;

	bool             m_is_atom;

	unsigned         m_atom_serial_number;

	std::string      m_atom_name;

	char             m_alternate_location;

	std::string      m_residue_name;

	char             m_chain_identifier;

	int              m_residue_sequence_number;

	char             m_insertion_code;

	FT               m_x;

	FT               m_y;

	FT               m_z;

	FT               m_occupancy;

	FT               m_temperature_factor;

	std::string      m_element;

	int              m_charge;

	int              m_system_index;

	static unsigned  s_count;

	unsigned         m_index;

      public:

	inline T_Atom_with_flat_info(void) : 
	  m_is_fake(false),
	  m_is_built(false),
	  m_x(0),
	  m_y(0),
	  m_z(0),
	  m_occupancy(0),
	  m_temperature_factor(0),
	  m_index(Self::s_count++)
	{
	}

	template <class ParticleBase>
	inline T_Atom_with_flat_info(const ParticleBase& particle) : 
	  m_is_fake(false),
	  m_is_built(false),
	  m_x(0),
	  m_y(0),
	  m_z(0),
	  m_occupancy(0),
	  m_temperature_factor(0),
	  m_index(Self::s_count++)
	{
	  this->build(particle);
	}

      public:

	bool is_fake(void)const
	{
	  assert(this->m_is_built);
	  return this->m_is_fake;
	}

	unsigned get_index(void)const
	{
	  assert(this->m_is_built || this->m_is_fake);
	  return this->m_index;
	}

	bool is_atom(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_is_atom;
	}

	bool is_hetatm(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return !this->is_atom();
	}

	unsigned atom_serial_number(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_atom_serial_number;
	}

	//! Returns the PDB name of the atom.
	const std::string& atom_name(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_atom_name;
	}

	char alternate_location(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_alternate_location;
	}

	//! Returns the name of the residue containing this atom.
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

	int residue_sequence_number(void)const
	{
	  assert(this->m_is_built);
	  return this->m_residue_sequence_number;
	}

	char insertion_code(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_insertion_code;
	}

	const FT& x(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_x;
	}

	const FT& y(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_y;
	}

	const FT& z(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_z;
	}

	const FT& occupancy(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_occupancy;
	}

	const FT& temperature_factor(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_temperature_factor;
	}

	const std::string& element(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_element;
	}

	int charge(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_charge;
	}

	int system_index(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
	  return this->m_system_index;
	}

      public:

	template <class ParticleType>
	void build(const ParticleType& particle)
	{
	  if(this->m_is_built)
	    return;
	  this->m_is_fake = false;
	  this->m_is_atom = !particle.is_hetatm();
	  this->m_atom_serial_number = particle.atom_serial_number();
	  this->m_atom_name = particle.atom_name();
	  this->m_alternate_location = particle.alternate_location();
	  this->m_residue_name = particle.residue_name();
	  this->m_chain_identifier = particle.chain_identifier();
	  this->m_residue_sequence_number = particle.residue_sequence_number();
	  this->m_insertion_code = particle.insertion_code();
	  this->m_x = particle.x();
	  this->m_y = particle.y();
	  this->m_z = particle.z();
	  this->m_occupancy = particle.occupancy();
	  this->m_temperature_factor = particle.temperature_factor();
	  this->m_element = particle.element();
	  this->m_charge = particle.charge();
	  this->m_system_index = particle.system_index();
	  this->m_is_built = true;
	}

	void build(const Self& particle)
	{
	  //do not build this particle if it is already built or if
	  //the input particle is not even built (this last case
	  //appears when creating a vector of particles, due to
	  //reserve of space memory in vectors)
	  if(this->m_is_built || !particle.m_is_built)
	    return;
	  this->m_is_fake = false;
	  this->m_is_atom = !particle.is_hetatm();
	  this->m_atom_serial_number = particle.atom_serial_number();
	  this->m_atom_name = particle.atom_name();
	  this->m_alternate_location = particle.alternate_location();
	  this->m_residue_name = particle.residue_name();
	  this->m_chain_identifier = particle.chain_identifier();
	  this->m_residue_sequence_number = particle.residue_sequence_number();
	  this->m_insertion_code = particle.insertion_code();
	  this->m_x = particle.x();
	  this->m_y = particle.y();
	  this->m_z = particle.z();
	  this->m_occupancy = particle.occupancy();
	  this->m_temperature_factor = particle.temperature_factor();
	  this->m_element = particle.element();
	  this->m_charge = particle.charge();
	  this->m_system_index = particle.system_index();
	  this->m_is_built = true;
	}

	// template <class ParticleBase>
	// void build(const ParticleBase& particle)
	// {
	//   //do not build this particle if it is already built or if
	//   //the input particle is not even built (this last case
	//   //appears when creating a vector of particles, due to
	//   //reserve of space memory in vectors)
	//   if(this->m_is_built || !particle.m_is_built)
	//     return;
	//   this->m_is_fake = false;
	//   this->m_is_atom = !particle.is_hetatm();
	//   this->m_atom_serial_number = particle.atom_serial_number();
	//   this->m_atom_name = particle.atom_name();
	//   this->m_alternate_location = particle.alternate_location();
	//   this->m_residue_name = particle.residue_name();
	//   this->m_chain_identifier = particle.chain_identifier();
	//   this->m_residue_sequence_number = particle.residue_sequence_number();
	//   this->m_insertion_code = particle.insertion_code();
	//   this->m_x = particle.x();
	//   this->m_y = particle.y();
	//   this->m_z = particle.z();
	//   this->m_occupancy = particle.occupancy();
	//   this->m_temperature_factor = particle.temperature_factor();
	//   this->m_element = particle.element();
	//   this->m_charge = particle.charge();
	//   this->m_system_index = particle.system_index();
	//   this->m_is_built = true;
	// }

	inline void build(void)
	{
	  if(this->m_is_built)
	    return;
	  this->m_is_fake = true;
	  this->m_is_built = true;
	  this->m_residue_sequence_number = -1;
	}

      public:

	inline std::string to_pdb(void)const
	{
	  assert(this->m_is_built && !this->m_is_fake);
		//TODO : To reintroduce
    // return Models::PDB::get_atom_pdb_reduced_format(*this);
	  return "empty string";
	  // std::ostringstream pdb_line;
	  // if(!this->m_is_atom)
	  //   pdb_line << "HETATM";
	  // else
	  //   pdb_line << "ATOM  ";
	  // if(this->m_atom_serial_number < 10)
	  //   pdb_line << "    " << this->m_atom_serial_number;
	  // else if(this->m_atom_serial_number < 100)
	  //   pdb_line << "   " << this->m_atom_serial_number;
	  // else if(this->m_atom_serial_number < 1000)
	  //   pdb_line << "  " << this->m_atom_serial_number;
	  // else if(this->m_atom_serial_number < 10000)
	  //   pdb_line << " " << this->m_atom_serial_number;
	  // else if(this->m_atom_serial_number < 100000)
	  //   pdb_line << this->m_atom_serial_number;
	  // else
	  //   assert(false);

	  // pdb_line << " ";

	  // assert(5 > this->m_atom_name.size());
	  // for(unsigned i = 0; i < 4 - this->m_atom_name.size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << this->m_atom_name;

	  // pdb_line << this->m_alternate_location;

	  // assert(4 > this->m_residue_name.size());
	  // if(this->m_residue_name.size() == 0)
	  //   pdb_line << "   ";
	  // else if(this->m_residue_name.size() == 1)
	  //   pdb_line << "  " << this->m_residue_name;
	  // else if(this->m_residue_name.size() == 2)
	  //   pdb_line << " " << this->m_residue_name;
	  // else if(this->m_residue_name.size() == 3)
	  //   pdb_line << this->m_residue_name;

	  // pdb_line << " " << this->m_chain_identifier;

	  // if(this->m_residue_sequence_number < 10)
	  //   pdb_line << "   " << this->m_residue_sequence_number;
	  // else if(this->m_residue_sequence_number < 100)
	  //   pdb_line << "  " << this->m_residue_sequence_number;
	  // else if(this->m_residue_sequence_number < 1000)
	  //   pdb_line << " " << this->m_residue_sequence_number;
	  // else if(this->m_residue_sequence_number < 10000)
	  //   pdb_line << this->m_residue_sequence_number;
	  // else
	  //   assert(false);

	  // pdb_line << this->m_insertion_code;

	  // pdb_line << "   ";

	  // std::ostringstream x; x << std::setprecision(5) << this->m_x;
	  // for(unsigned i = 0; i < 8 - x.str().size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << x.str();

	  // std::ostringstream y; y << std::setprecision(5) << this->m_y;
	  // for(unsigned i = 0; i < 8 - y.str().size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << y.str();

	  // std::ostringstream z; z << std::setprecision(5) << this->m_z;
	  // for(unsigned i = 0; i < 8 - z.str().size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << z.str();

	  // std::ostringstream occ; occ << std::setprecision(3) << this->m_occupancy;
	  // for(unsigned i = 0; i < 6 - occ.str().size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << occ.str();

	  // std::ostringstream temp; temp << std::setprecision(4) << this->m_temperature_factor;
	  // for(unsigned i = 0; i < 6 - temp.str().size(); i++)
	  //   pdb_line << " ";
	  // pdb_line << temp.str();

	  // pdb_line << "          ";

	  // if(this->m_element.size() == 1)
	  //   pdb_line << " " << this->m_element;
	  // else if(this->m_element.size() == 2)
	  //   pdb_line << this->m_element;
	  // else
	  //   assert(false);

	  // // pdb_line << this->m_charge;
	  // pdb_line << "  ";

	  // assert(pdb_line.str().size() == 80);
	  // return pdb_line.str();
	}

      public:

	friend inline bool operator<(const Self& a, const Self& b)
	{
	  if(a.m_is_fake == b.m_is_fake && a.m_is_fake)
	    return a.m_index < b.m_index;
	  else if(a.m_is_fake == b.m_is_fake && !a.m_is_fake)
	    return (a.m_chain_identifier < b.m_chain_identifier) || 
	      ((a.m_chain_identifier == b.m_chain_identifier) && (a.m_atom_serial_number < b.m_atom_serial_number));
	  else
	    return b.m_is_fake;
	}

	friend inline bool operator==(const Self& a, const Self& b)
	{
	  if(a.m_is_fake == b.m_is_fake && a.m_is_fake)
	    return a.m_index == b.m_index;
	  else if(a.m_is_fake == b.m_is_fake && !a.m_is_fake)
	    return a.m_chain_identifier == b.m_chain_identifier && a.m_atom_serial_number == b.m_atom_serial_number;
	  else
	    return false;
	}

      public:

	friend class access;
      
      	template<class Archive>
      	void serialize(Archive& ar, const unsigned version)
      	{
      	  if(!this->m_is_fake)
      	    {
	      if(!SBL::IO::is_main_archive(ar))
		{
		  ar & boost::serialization::make_nvp("is_atom", this->m_is_atom);
		  ar & boost::serialization::make_nvp("atom_serial_number", this->m_atom_serial_number);
		  ar & boost::serialization::make_nvp("alternate_location", this->m_alternate_location);
		  ar & boost::serialization::make_nvp("atom_name", this->m_atom_name);
		  ar & boost::serialization::make_nvp("residue_name", this->m_residue_name);
		  std::ostringstream oss; oss << this->m_chain_identifier;
		  std::string str = oss.str();
		  ar & boost::serialization::make_nvp("chain_identifier", str);
		  this->m_chain_identifier = str[0];
		  ar & boost::serialization::make_nvp("residue_sequence_number", this->m_residue_sequence_number);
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
		  double occupancy = CGAL::to_double(this->m_occupancy);
		  ar & boost::serialization::make_nvp("occupancy", occupancy);
		  if(this->m_occupancy == 0) this->m_occupancy = occupancy;
		  double temperature_factor = CGAL::to_double(this->m_temperature_factor);
		  ar & boost::serialization::make_nvp("temperature_factor", temperature_factor);
		  if(this->m_temperature_factor == 0) this->m_temperature_factor = temperature_factor;
		  ar & boost::serialization::make_nvp("element", this->m_element);
		  ar & boost::serialization::make_nvp("charge", this->m_charge);
		  ar & boost::serialization::make_nvp("system_index", this->m_system_index);
		}
	      else
		{
		  ar & boost::serialization::make_nvp("atom_name", this->m_atom_name);
		  ar & boost::serialization::make_nvp("atom_serial_number", this->m_atom_serial_number);
		  ar & boost::serialization::make_nvp("residue_name", this->m_residue_name);
		  ar & boost::serialization::make_nvp("residue_sequence_number", this->m_residue_sequence_number);
		  ar & boost::serialization::make_nvp("insertion_code", this->m_insertion_code);
		  std::ostringstream oss; oss << this->m_chain_identifier;
		  std::string str = oss.str();
		  ar & boost::serialization::make_nvp("chain_identifier", str);
		  this->m_chain_identifier = str[0];
		}
      	    }
	  if(!SBL::IO::is_main_archive(ar))
	    {
	      ar & boost::serialization::make_nvp("index", this->m_index);
	      if(this->m_index > Self::s_count)
		Self::s_count = this->m_index;
	    }
      	  if(!this->m_is_built)
      	    this->m_is_built = true;
      	}

      };//end struct T_Atom_with_flat_info

    template <class FT> 
    unsigned
    T_Atom_with_flat_info<FT>::s_count = 0;

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Atom_with_flat_info_traits,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel,
	      class SystemItems = SBL::CSB::Default_system_items>
    class T_Atom_with_flat_info_traits
    {

    public:

      typedef T_Atom_with_flat_info_traits<GeometricKernel, SystemItems>  Self;

      //! \brief Geometric primitives for representing atoms with exact coordinates, from the CGAL library.
      typedef GeometricKernel                                      Geometric_kernel;

      typedef typename GeometricKernel::FT                         FT;

      //! \brief Representation of a molecular system using the SBL library.
      typedef SBL::CSB::Molecular_system<SystemItems,
       				      typename Geometric_kernel::Point_3> Molecular_system;

      //! \brief Representation of an atom of a molecular system.
      typedef typename Molecular_system::Atom                      Atom;

      //! \copybrief T_Atom_with_flat_info
      typedef T_Atom_with_flat_info<FT>                                   Particle_type;

    public:
      //! \brief Functor returning a weighted point representing the atom.
      class Get_geometric_representation
      {

      public:

	typedef typename GeometricKernel::Point_3          Point_3;

      public:

	template <class ParticleType>
	inline Point_3 operator()(const ParticleType& A)const
	{	
	  return Point_3(A.x(), A.y(), A.z());
	}

      };//end class Get_geometric_representation

      //! Builder for containers of Particle_type
      class Atom_with_flat_infos_builder
      {
      public:
	template <class OutputIterator>
	inline OutputIterator operator()(const typename Molecular_system::Model& model,
					 OutputIterator out)const
	{
	  out = std::copy(model.atoms_begin(), model.atoms_end(), out);
	  return out;      
	}

      };//end class Atom_with_flat_infos_builder

    };//end class T_Atom_with_flat_info_traits


  }//end namespace Models

  namespace IO
  {

    template <class Dummy, class FT>
    class Molecular_view<T_VMD_viewer<Dummy>, SBL::Models::T_Atom_with_flat_info<FT> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const SBL::Models::T_Atom_with_flat_info<FT>& p)
      {
	std::ostringstream selection;
	selection << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
	if(p.alternate_location() != ' ')
	  selection << " and altloc " << p.alternate_location();
	if(p.insertion_code() != ' ')
	  selection << " and insertion " << p.insertion_code();	
	selection << ")";
	viewer << "set sblisexisting [info exist sblatomselect]; if {$sblisexisting} then {append sblatomselect \" or " << selection.str() << "\"} else {set sblatomselect \"" << selection.str() << "\"}\n";
      }
    };

    template <class Dummy, class FT>
    class Molecular_view<T_PyMOL_viewer<Dummy>, SBL::Models::T_Atom_with_flat_info<FT> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const SBL::Models::T_Atom_with_flat_info<FT>& p)
      {
	viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	viewer << "   selection = selection + \" or (chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
	if(p.alternate_location() != ' ')
	  viewer << " and altloc " << p.alternate_location();
	if(p.insertion_code() != ' ')
	  viewer << " and insertion " << p.insertion_code();	
	viewer << ")\"\n";

	viewer << "else:\n";
	viewer << "   selection = \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
    };    

    //! Adds the atom to the ChimeraX selection.
    template <class Dummy, class FT>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, SBL::Models::T_Atom_with_flat_info<FT> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const SBL::Models::T_Atom_with_flat_info<FT>& p)
      {
        viewer.add_to_selection(p.chain_identifier(), p.residue_sequence_number(), p.insertion_code(), p.atom_name());
      }
    };

  }//end namespace IO

  namespace CSB
  {
    template <class NT>
    inline bool is_fake_particle(const SBL::Models::T_Atom_with_flat_info<NT>& p)
    {
      return p.is_fake();
    }
    template <class NT>
    inline bool is_atom_particle(const SBL::Models::T_Atom_with_flat_info<NT>& p)
    {
      return p.is_atom();
    }
  }//end namespace CSB
  
}//end namespace SBL

#endif
