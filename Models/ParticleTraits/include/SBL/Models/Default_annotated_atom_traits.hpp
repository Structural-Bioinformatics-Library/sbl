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
#ifndef _SBL_MODELS_DEFAULT_ANNOTATED_ATOM_TRAITS_HPP_
#define _SBL_MODELS_DEFAULT_ANNOTATED_ATOM_TRAITS_HPP_

/** \file Default_annotated_atom_traits.hpp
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

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include <SBL/Models/Default_atom_traits.hpp>
#endif

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class GeometricKernel, class SystemItems> struct T_Default_annotated_atom_traits;
    struct Default_annotated_atom_with_exact_traits;
    struct Default_annotated_atom_with_epeck_traits;
    struct Default_annotated_atom_with_epick_traits;

    /**
       \addPackageInternalComponent{ParticleTraits,
   
       \struct T_Default_annotated_atom_traits

       \brief Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class GeometricKernel, class SystemItems>
    struct T_Default_annotated_atom_traits : public T_Default_atom_traits<GeometricKernel, SystemItems>
    {

    public:

      typedef T_Default_annotated_atom_traits<GeometricKernel, SystemItems>  Self;

      typedef T_Default_atom_traits<GeometricKernel, SystemItems>            Base;


    public:

      //! \brief Wrapper representing the atom.
      //! \details In particular, the data structure is serializible.
      struct Particle_base : public Base::Particle_base
      {

      private:

	std::string       m_annotated_name;
	
	typename Base::FT m_radius;

      public:

	inline Particle_base(void) : 
	  Base::Particle_base(),
	  m_annotated_name(""),
	  m_radius(0)
	{
	}

	template <class Particle>
	inline Particle_base(const Particle& p) : 
	  Base::Particle_base(p),
	  m_annotated_name(""),
	  m_radius(0)
	{
	}

	inline Particle_base(const Particle_base& p) : 
	  Base::Particle_base(p),
	  m_annotated_name(p.get_annotated_name()),
	  m_radius(p.get_radius())
	{
	}

      public:

	//! Sets the annotated name of the atom.
	inline void set_annotated_name(const std::string& name)
	{
	  this->m_annotated_name = name;
	}

	//! Returns the annotated name of the atom.
	inline const std::string& get_annotated_name()const
	{
	  return this->m_annotated_name;
	}

	//! Sets the radius of the atom.
	inline void set_radius(const typename Base::FT& radius)
	{
	  this->m_radius = radius;
	}

	//! Returns the radius of the atom.
	inline const typename Base::FT& get_radius()const
	{
	  return this->m_radius;
	}

	inline void build(void)
	{
	  Base::Particle_base::build();
	  this->m_radius = 0;
	  this->m_annotated_name = "";
	}

	inline void build(const typename Base::Atom& particle)
	{
	  Base::Particle_base::build(particle);
	}

	template <class ParticleBase>
	inline void build(const ParticleBase& particle)
	{
	  Base::Particle_base::build(particle);
	  this->m_radius = particle.get_radius();
	  this->m_annotated_name = particle.get_annotated_name();
	}

      public:

	friend class access;
      
      	template<class Archive>
      	void serialize(Archive& ar, const unsigned BOOST_PFTO int file_version)
      	{
	  boost::serialization::serialize(ar, boost::serialization::base_object<typename Base::Particle_base>(*this), file_version);
	  double radius = CGAL::to_double(this->m_radius);
	  ar & boost::serialization::make_nvp("radius", radius);
	  if(this->m_radius == 0) this->m_radius = radius;
	  ar & boost::serialization::make_nvp("annotated_name", this->m_annotated_name);
      	}

      };//end struct Particle_base

      //! \brief Functor returning a weighted point representing the atom.
      struct Get_weighted_point_from_particle
      {

      public:

	typedef typename GeometricKernel::Point_3          Point_3;

	typedef typename GeometricKernel::FT               FT;

	typedef CGAL::Weighted_point<Point_3, FT>          Weighted_point;

      public:

	template <class ParticleBase>
	inline Weighted_point operator()(const ParticleBase& A, const FT& added_weight)const
	{	
	  FT w = A.get_radius() + added_weight;
	  w *= w;
	  return Weighted_point(Point_3(A.x(), A.y(), A.z()), w);
	}

      };//end struct Get_weighted_point_from_particle

    };//end struct T_Default_annotated_atom_traits

    /**
       \addPackageComponent{ParticleTraits, Default_annotated_atom_with_exact_traits,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Default_annotated_atom_with_exact_traits :
      public T_Default_annotated_atom_traits<CGAL::Cartesian<CGAL::Gmpq>,
					     ESBTL::Default_system_items>
    {
    };

    /**
       \addPackageComponent{ParticleTraits, Default_annotated_atom_with_epeck_traits,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Default_annotated_atom_with_epeck_traits :
      public T_Default_annotated_atom_traits<CGAL::Exact_predicates_exact_constructions_kernel,
					     ESBTL::Default_system_items>
    {
    };

    /**
       \addPackageComponent{ParticleTraits, Default_annotated_atom_with_epick_traits,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Default_annotated_atom_with_epick_traits :
      public T_Default_annotated_atom_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
					     ESBTL::Default_system_items>
    {
    };

  }//end namespace Models
  namespace IO
  {

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base& p)
      {
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));
	
        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  drawer << "set sel [atomselect top \"element " << it->first.first << " and name "  << it->first.second << "\"]\n$sel set radius " << CGAL::to_double(it->second + drawer.get_added_radius()) << "\n";

	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";

	InputIterator it = range.first;
	drawer << "mol modselect $n top  { " << (const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base&)(*it);
	it++;
	for(; it != range.second; it++)
	  drawer << " or " <<  (const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base&)(*it);
	drawer << " } \n";
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base& p)
      {
	std::cerr<< "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")" << std::endl;
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.set('sphere_scale', " << CGAL::to_double(it->second + drawer.get_added_radius()) << ",'sele')\n";
	  }
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	drawer << "selection = \"";
	Molecular_draw(drawer, *it);
	drawer << "\"\n";
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or ";
	    Molecular_draw(drawer, *it);
	    drawer << "\"\n";
	  }
	drawer << "cmd.select(selection)\n";
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epeck_traits::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::Default_annotated_atom_with_epeck_traits::Particle_base& p)
      {
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name()  << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));
	
        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  drawer << "set sel [atomselect top \"element " << it->first.first << " and name "  << it->first.second << "\"]\n$sel set radius " << CGAL::to_double(it->second + drawer.get_added_radius()) << "\n";


	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";

	InputIterator it = range.first;
	drawer << "mol modselect $n top  { " << (const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base&)(*it);
	it++;
	for(; it != range.second; it++)
	  drawer << " or " <<  (const SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base&)(*it);
	drawer << " } \n";
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epeck_traits::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::Default_annotated_atom_with_epeck_traits::Particle_base& p)
      {
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.set('sphere_scale', " << CGAL::to_double(it->second + drawer.get_added_radius()) << ",'sele')\n";
	  }
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	drawer << "selection = \"";
	Molecular_draw(drawer, *it);
	drawer << "\"\n";
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or ";
	    Molecular_draw(drawer, *it);
	    drawer << "\"\n";
	  }
	drawer << "cmd.select(selection)\n";
      }
    };
    

  }//end namespace IO

}//end namespace SBL

#endif
