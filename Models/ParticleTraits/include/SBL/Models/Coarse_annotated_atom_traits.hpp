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
#ifndef _SBL_MODELS_COARSE_ANNOTATED_ATOM_TRAITS_HPP_
#define _SBL_MODELS_COARSE_ANNOTATED_ATOM_TRAITS_HPP_

/** \file Coarse_annotated_atom_traits.hpp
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

#ifndef _SBL_MODELS_PARTICLE_WITH_ANNOTATIONS_TRAITS_HPP_
#include <SBL/Models/Particle_with_annotations_traits.hpp>
#endif

#ifndef _SBL_MODELS_RADIUS_ANNOTATOR_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#endif

#ifndef _SBL_MODELS_COARSE_ATOM_TRAITS_HPP_
#include <SBL/Models/Coarse_atom_traits.hpp>
#endif

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class GeometricKernel, class SystemItems, class Annotations> struct T_Coarse_annotated_atom_traits;
    struct Coarse_annotated_atom_with_epeck_traits;
    struct Coarse_annotated_atom_with_epick_traits;

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Coarse_annotated_atom_traits

       \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    template <class GeometricKernel, class SystemItems, class Annotations = T_Name_and_radius_annotations<typename GeometricKernel::FT> >
    struct T_Coarse_annotated_atom_traits : public T_Particle_with_annotations_traits<T_Coarse_atom_traits<GeometricKernel, SystemItems>, Annotations> 
    {

    public:

      typedef T_Coarse_annotated_atom_traits<GeometricKernel, SystemItems, Annotations>   Self;

      typedef T_Particle_with_annotations_traits<T_Coarse_atom_traits<GeometricKernel, SystemItems>, Annotations> Base;

      //! \brief Functor returning a weighted point representing the coarse atom.
      struct Get_weighted_point_from_particle
      {
    
      public:
    
	typedef typename GeometricKernel::Point_3         Point_3;
    
	typedef typename GeometricKernel::FT              FT;
    
	typedef CGAL::Weighted_point<Point_3, FT>         Weighted_point;

      public:

	Weighted_point operator()(const typename Base::Particle_base& P, const FT& added_weight)const
	{
	  FT w = P.get_annotations().radius + added_weight;
	  w *= w;
	  return Weighted_point(Point_3(P.x(), P.y(), P.z()), w);
	}

      };//end struct Get_weighted_point_from_particle

    };//end class T_Coarse_annotated_atom_traits

    /**
       \sbl_add_package_main_class{ParticleTraits, Coarse_annotated_atom_with_epeck_traits,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    struct Coarse_annotated_atom_with_epeck_traits
      : public T_Coarse_annotated_atom_traits<CGAL::Exact_predicates_exact_constructions_kernel,
					      ESBTL::System_items_with_coarse_grain>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Coarse_annotated_atom_with_epick_traits,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    struct Coarse_annotated_atom_with_epick_traits
      : public T_Coarse_annotated_atom_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
					      ESBTL::System_items_with_coarse_grain>
    {
    };

  }//end namespace Models

  namespace IO
  {

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Coarse_annotated_atom_with_epick_traits::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::Coarse_annotated_atom_with_epick_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.get_annotations().radius) + drawer.get_added_radius() << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";
	drawer << "mol modselect $n top none\n";
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Coarse_annotated_atom_with_epick_traits::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::Coarse_annotated_atom_with_epick_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	double w = CGAL::to_double(p.get_annotations().radius + drawer.get_added_radius());
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>();
	for(InputIterator it = range.first; it != range.second; it++)
	  {
	    double x = CGAL::to_double((*it).x());
	    double y = CGAL::to_double((*it).y());
	    double z = CGAL::to_double((*it).z());
	    double w = CGAL::to_double((*it).get_annotations().radius + drawer.get_added_radius());
	    drawer << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w;
	  }
	drawer << "])\n";
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Coarse_annotated_atom_with_epeck_traits::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::Coarse_annotated_atom_with_epeck_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.get_annotations().radius) + drawer.get_added_radius() << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Coarse_annotated_atom_with_epeck_traits::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::Coarse_annotated_atom_with_epeck_traits::Particle_base& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	double w = CGAL::to_double(p.get_annotations().radius + drawer.get_added_radius());
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>();
	for(InputIterator it = range.first; it != range.second; it++)
	  {
	    double x = CGAL::to_double((*it).x());
	    double y = CGAL::to_double((*it).y());
	    double z = CGAL::to_double((*it).z());
	    double w = CGAL::to_double((*it).get_annotations().radius + drawer.get_added_radius());
	    drawer << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w;
	  }
	drawer << "])\n";
      }
    };    

  }//end namespace IO

}//end namespace SBL

#endif
