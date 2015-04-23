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
#ifndef _SBL_MODELS_PSEUDO_ATOM_PER_RESIDUE_SPEC_WITH_FLAT_INFO_AND_ANNOTATIONS_TRAITS_HPP_
#define _SBL_MODELS_PSEUDO_ATOM_PER_RESIDUE_SPEC_WITH_FLAT_INFO_AND_ANNOTATIONS_TRAITS_HPP_

/** \file Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits.hpp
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

#ifndef _SBL_MODELS_NAME_ANNOTATOR_FOR_PSEUDO_ATOMS_HPP_
#include <SBL/Models/Name_annotator_for_pseudo_atoms.hpp>
#endif

#ifndef _SBL_MODELS_DYNAMIC_ANNOTATOR_FOR_RESIDUES_HPP_
#include <SBL/Models/Dynamic_annotator_for_residues.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_ANNOTATOR_COLLECTOR_HPP_
#include <SBL/Models/Particle_annotator_collector.hpp>
#endif

#ifndef _SBL_MODELS_PSEUDO_ATOM_PER_RESIDUE_SPEC_WITH_FLAT_INFO_TRAITS_HPP_
#include <SBL/Models/Pseudo_atom_per_residue_spec_with_flat_info_traits.hpp>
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
    template <class GeometricKernel, class SystemItems, class Annotations> struct T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits;
    struct Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epeck;
    struct Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epick;

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits

       \brief Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    template <class GeometricKernel, class SystemItems, class Annotations = void>
    struct T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits : public T_Particle_with_annotations_traits
    <T_Pseudo_atom_per_residue_spec_with_flat_info_traits<GeometricKernel, SystemItems>, 
     T_Name_and_radius_annotations<typename GeometricKernel::FT,  
				   typename SBL::Models::T_Dynamic_annotator_for_residues<>::template T_Annotations_with_dynamic<Annotations> > >
    {

    public:

      typedef T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits
      <GeometricKernel, SystemItems, 
       T_Name_and_radius_annotations<typename GeometricKernel::FT, Annotations> >                                Self;

      typedef T_Particle_with_annotations_traits
      <T_Pseudo_atom_per_residue_spec_with_flat_info_traits<GeometricKernel, SystemItems>, 
       T_Name_and_radius_annotations<typename GeometricKernel::FT, Annotations> >                                 Base;

      typedef SBL::Models::T_Name_annotator_for_pseudo_atoms<>                                                    Name_annotator;

      typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<typename Base::FT>                Radius_annotator;

      typedef SBL::Models::T_Dynamic_annotator_for_residues<>                                                     Dynamic_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
       <Name_annotator, Radius_annotator>                                                                         Name_and_radius_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
       <Name_and_radius_annotator, Dynamic_annotator>                                                             Annotator_default;

      //! \brief Functor returning a weighted point representing the coarse atom.
      struct Get_geometric_representation
      {
    
      public:
    
	typedef typename GeometricKernel::Point_3         Point_3;
    
	typedef typename GeometricKernel::FT              FT;
    
	typedef CGAL::Weighted_point<Point_3, FT>         Weighted_point;

      public:

	Weighted_point operator()(const typename Base::Particle_type& P)const
	{
	  FT w = P.get_annotations().radius;
	  w *= w;
	  return Weighted_point(Point_3(P.x(), P.y(), P.z()), w);
	}

      };//end struct Get_geometric_representation

    };//end class T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits

    /**
       \sbl_add_package_main_class{ParticleTraits, Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epeck,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    struct Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epeck
      : public T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits<CGAL::Exact_predicates_exact_constructions_kernel,
					      ESBTL::System_items_with_coarse_grain>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epick,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    struct Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits_epick
      : public T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
					      ESBTL::System_items_with_coarse_grain>
    {
    };

  }//end namespace Models

  namespace IO
  {
    template <class Dummy, class FT, class Annotations>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations> >
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.get_annotations().radius) << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
    };

    template <class Dummy, class FT, class Annotations>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations> >
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	double w = CGAL::to_double(p.get_annotations().radius);
	drawer << "if ('cgolist' in locals() or 'cgolist' in globals()) and cgolist != None:\n";
	drawer << "   cgolist.extend([SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
	drawer << "else:\n";
	drawer << "   cgolist = [COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", SPHERE, " << x << ", " << y << ", " << z  << ", " << w << "]\n";
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
