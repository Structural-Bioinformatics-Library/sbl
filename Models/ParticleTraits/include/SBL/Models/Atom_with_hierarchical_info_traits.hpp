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
#ifndef _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_TRAITS_HPP_
#define _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_TRAITS_HPP_

/** \file Atom_with_hierarchical_info_traits.hpp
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

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _SBL_IO_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Molecular_draw.hpp>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_DRAWER_HPP_
#include <SBL/IO/PyMOL_drawer.hpp>
#endif

namespace std
{
  template<class SystemItems, class Point3>
  inline bool operator<(const ESBTL::Molecular_atom<SystemItems, Point3>& a, const ESBTL::Molecular_atom<SystemItems, Point3>& b)
  {
    return (a.chain_identifier() < b.chain_identifier()) || 
      ((a.chain_identifier() == b.chain_identifier()) && (a.atom_serial_number() < b.atom_serial_number()));
  }

  template<class SystemItems, class Point3>
  inline bool operator==(const ESBTL::Molecular_atom<SystemItems, Point3>& a, const ESBTL::Molecular_atom<SystemItems, Point3>& b)
  {
    return a.chain_identifier() == b.chain_identifier() && a.atom_serial_number() == b.atom_serial_number();
  }
}

namespace boost
{

  namespace serialization
  {      
    template<class Archive, class SystemItems, class Point3>
    inline void save(Archive& ar, const ESBTL::Molecular_atom<SystemItems, Point3>& a, const unsigned BOOST_PFTO int version)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	{
	  bool is_atom = !a.is_hetatm();
	  ar & boost::serialization::make_nvp("is_atom", is_atom);
	  ar & boost::serialization::make_nvp("atom_serial_number", a.atom_serial_number());
	  ar & boost::serialization::make_nvp("alternate_location", a.alternate_location());
	  ar & boost::serialization::make_nvp("atom_name", a.atom_name());
	  ar & boost::serialization::make_nvp("residue_name", a.residue_name());
	  std::ostringstream oss; oss << a.chain_identifier();
	  std::string str = oss.str();
	  ar & boost::serialization::make_nvp("chain_identifier", str);
	  int res_id = a.residue_sequence_number();
	  ar & boost::serialization::make_nvp("residue_sequence_number", res_id);
	  char icode = a.insertion_code();
	  ar & boost::serialization::make_nvp("insertion_code", icode);
	  double x = CGAL::to_double(a.x()); 
	  ar & boost::serialization::make_nvp("x", x);
	  double y = CGAL::to_double(a.y());
	  ar & boost::serialization::make_nvp("y", y);
	  double z = CGAL::to_double(a.z());
	  ar & boost::serialization::make_nvp("z", z);
	  double occupancy = CGAL::to_double(a.occupancy());
	  ar & boost::serialization::make_nvp("occupancy", occupancy);
	  double temperature_factor = CGAL::to_double(a.temperature_factor());
	  ar & boost::serialization::make_nvp("temperature_factor", temperature_factor);
	  ar & boost::serialization::make_nvp("element", a.element());
	  ar & boost::serialization::make_nvp("charge", a.charge());
	  int system_id = a.system_index();
	  ar & boost::serialization::make_nvp("system_index", system_id);
	}
      else
	{
	  ar & boost::serialization::make_nvp("atom_name", a.atom_name());
	  ar & boost::serialization::make_nvp("atom_serial_number", a.atom_serial_number());
	  ar & boost::serialization::make_nvp("residue_name", a.residue_name());
	  int res_id = a.residue_sequence_number();
	  ar & boost::serialization::make_nvp("residue_sequence_number", res_id);
	  char icode = a.insertion_code();
	  ar & boost::serialization::make_nvp("insertion_code", icode);
	  std::ostringstream oss; oss << a.chain_identifier();
	  std::string str = oss.str();
	  ar & boost::serialization::make_nvp("chain_identifier", str);
	}
    }
      
    template<class Archive, class SystemItems, class Point3>
    inline void load(Archive& ar, ESBTL::Molecular_atom<SystemItems, Point3>& a, const unsigned BOOST_PFTO int version)
    {
      //Cannot be loaded !
      assert(false);
    }
      
    template<class Archive, class SystemItems, class Point3>
    inline void serialize(Archive& ar, ESBTL::Molecular_atom<SystemItems, Point3>& a, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, a, version); 
    }
  }

}


namespace SBL
{

  namespace Models
  {
    //List of classes
    template <class GeometricKernel, class SystemItems> struct T_Atom_with_hierarchical_info_traits;
    struct Atom_with_hierarchical_info_traits_exact;
    struct Atom_with_hierarchical_info_traits_epeck;
    struct Atom_with_hierarchical_info_traits_epick;


    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Atom_with_hierarchical_info_traits

       \brief Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class GeometricKernel, class SystemItems>
    struct T_Atom_with_hierarchical_info_traits
    {

    public:

      typedef T_Atom_with_hierarchical_info_traits<GeometricKernel, SystemItems>  Self;

      //! \brief Geometric primitives for representing atoms with exact coordinates, from the CGAL library.
      typedef GeometricKernel                                      Geometric_kernel;

      typedef typename GeometricKernel::FT                         FT;

      //! \brief Representation of a molecular system using the ESBTL library.
      typedef ESBTL::Molecular_system<SystemItems, 
				      typename Geometric_kernel::Point_3> Molecular_system;

      //! \brief Representation of an atom of a molecular system.
      typedef typename Molecular_system::Atom                      Particle_type;

    public:

      //! \brief Functor returning a weighted point representing the atom.
      struct Get_geometric_representation
      {

      public:

	typedef typename GeometricKernel::Point_3          Point_3;

      public:

	template <class ParticleBase>
	inline Point_3 operator()(const ParticleBase& A)const
	{	
	  return Point_3(A.x(), A.y(), A.z());
	}

      };//end struct Get_geometric_representation

      struct Atom_with_hierarchical_infos_builder
      {
    
	template <class OutputIterator>
	inline OutputIterator operator()(typename Molecular_system::Model& model,
					 OutputIterator out)const
	{
	  out = std::copy(model.atoms_begin(), model.atoms_end(), out);
	  return out;      
	}

      };//end struct Atom_with_hierarchical_infos_builder

    };//end struct T_Atom_with_hierarchical_info_traits

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_traits_exact,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_traits_exact :
      public T_Atom_with_hierarchical_info_traits<CGAL::Cartesian<CGAL::Gmpq>,
				   ESBTL::Default_system_items>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_traits_epeck,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_traits_epeck :
      public T_Atom_with_hierarchical_info_traits<CGAL::Exact_predicates_exact_constructions_kernel,
				   ESBTL::Default_system_items>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_traits_epick,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_traits_epick :
      public T_Atom_with_hierarchical_info_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
				   ESBTL::Default_system_items>
    {
    };

  }//end namespace Models

  namespace IO
  {

    template<class Dummy, class SystemItems, class Point3>
    struct Molecular_draw<T_VMD_drawer<Dummy>, ESBTL::Molecular_atom<SystemItems, Point3> >
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const  ESBTL::Molecular_atom<SystemItems, Point3>& p)
      {
    	std::ostringstream selection;
    	selection << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
	if(p.alternate_location() != ' ')
	  selection << " and altloc " << p.alternate_location();
	if(p.insertion_code() != ' ')
	  selection << " and insertion " << p.insertion_code();	
	selection << ")";
    	drawer << "set sblisexisting [info exist sblatomselect]; if {$sblisexisting} then {append sblatomselect \" or " << selection.str() << "\"} else {set sblatomselect \"" << selection.str() << "\"}\n";
      }
    };

    template<class Dummy, class SystemItems, class Point3>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, ESBTL::Molecular_atom<SystemItems, Point3> >
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const  ESBTL::Molecular_atom<SystemItems, Point3>& p)
      {
    	drawer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
    	drawer << "   selection = selection + \" or (chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
	if(p.alternate_location() != ' ')
	  drawer << " and altloc " << p.alternate_location();
	if(p.insertion_code() != ' ')
	  drawer << " and insertion " << p.insertion_code();	
	drawer << ")\"\n";
    	drawer << "else:\n";
    	drawer << "   selection = \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
    };    

  }//end namespace IO

}//end namespace SBL

#endif
