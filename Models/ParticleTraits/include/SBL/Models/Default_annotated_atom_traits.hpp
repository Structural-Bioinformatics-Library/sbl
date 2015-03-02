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

#ifndef _SBL_MODELS_PARTICLE_WITH_ANNOTATIONS_TRAITS_HPP_
#include <SBL/Models/Particle_with_annotations_traits.hpp>
#endif

#ifndef _SBL_MODELS_RADIUS_ANNOTATOR_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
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
    template <class GeometricKernel, class SystemItems, class Annotations> struct T_Default_annotated_atom_traits;
    struct Default_annotated_atom_with_exact_traits;
    struct Default_annotated_atom_with_epeck_traits;
    struct Default_annotated_atom_with_epick_traits;


    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Default_annotated_atom_traits

       \brief Traits class defining atoms traits with annotations (at least name and radius).
       }
    */
    template <class GeometricKernel, class SystemItems, class Annotations = T_Name_and_radius_annotations<typename GeometricKernel::FT> >
    struct T_Default_annotated_atom_traits : public T_Particle_with_annotations_traits<T_Default_atom_traits<GeometricKernel, SystemItems>, Annotations>
    {

    public:

      typedef T_Default_annotated_atom_traits<GeometricKernel, SystemItems, Annotations>                           Self;

      typedef T_Particle_with_annotations_traits<T_Default_atom_traits<GeometricKernel, SystemItems>, Annotations> Base;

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
	  FT w = A.get_annotations().radius + added_weight;
	  w *= w;
	  return Weighted_point(Point_3(A.x(), A.y(), A.z()), w);
	}

      };//end struct Get_weighted_point_from_particle

    };//end struct T_Default_annotated_atom_traits

    /**
       \sbl_add_package_main_class{ParticleTraits, Default_annotated_atom_with_exact_traits,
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
       \sbl_add_package_main_class{ParticleTraits, Default_annotated_atom_with_epeck_traits,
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
       \sbl_add_package_main_class{ParticleTraits, Default_annotated_atom_with_epick_traits,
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

    template <class Dummy, class GeometricKernel, class SystemItems, class Annotations> 
    struct Molecular_draw<T_VMD_drawer<Dummy>, typename SBL::Models::T_Default_annotated_atom_traits<GeometricKernel, 
												     SystemItems, 
												     Annotations>::Particle_base>
    {

      typedef SBL::Models::T_Default_annotated_atom_traits<GeometricKernel, SystemItems, Annotations> Particle_traits;

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const typename Particle_traits::Particle_base& p)
      {
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));
	
        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  drawer << "set sel [atomselect top \"element " << it->first.first << " and name "  << it->first.second << "\"]\n$sel set radius " << CGAL::to_double(it->second + drawer.get_added_radius()) << "\n";

	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";

	InputIterator it = range.first;
	drawer << "mol modselect $n top  { " << (const typename Particle_traits::Particle_base&)(*it);
	it++;
	for(; it != range.second; it++)
	  drawer << " or " <<  (const typename Particle_traits::Particle_base&)(*it);
	drawer << " } \n";
      }
    };

    template <class Dummy, class GeometricKernel, class SystemItems, class Annotations>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, typename SBL::Models::T_Default_annotated_atom_traits<GeometricKernel, 
												       SystemItems, 
												       Annotations>::Particle_base>
    {
      typedef SBL::Models::T_Default_annotated_atom_traits<GeometricKernel, SystemItems, Annotations> Particle_traits;

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const typename Particle_traits::Particle_base& p)
      {
	drawer << "selection = selection + \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.alter('sele', \"vdw=" << CGAL::to_double(it->second + drawer.get_added_radius()) << "\")\n";
	  }
	drawer << "cmd.rebuild()\n";
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	Molecular_draw(drawer, *it);
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or \"\n";
	    Molecular_draw(drawer, *it);
	  }
      }
    };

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
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));
	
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
	drawer << "selection = selection + \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.alter('sele', \"vdw=" << CGAL::to_double(it->second + drawer.get_added_radius()) << "\")\n";
	  }
	drawer << "cmd.rebuild()\n";
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	Molecular_draw(drawer, *it);
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or \"\n";
	    Molecular_draw(drawer, *it);
	  }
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
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));
	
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
	drawer << "selection = selection + \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_annotations().radius)));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.alter('sele', \"vdw=" << CGAL::to_double(it->second + drawer.get_added_radius()) << "\")\n";
	  }
	drawer << "cmd.rebuild()\n";
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	Molecular_draw(drawer, *it);
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or \"\n";
	    Molecular_draw(drawer, *it);
	  }
      }
    };
    

  }//end namespace IO

}//end namespace SBL

#endif
