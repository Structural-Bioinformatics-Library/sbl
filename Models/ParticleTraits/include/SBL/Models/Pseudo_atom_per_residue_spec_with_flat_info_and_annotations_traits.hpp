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

#include <CGAL/Weighted_point_3.h>

#include <SBL/CSB/coarse_grain.h>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class Annotations, class GeometricKernel, class SystemItems> class T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits;

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).,
       Traits class defining pseudo-atoms traits (biophysical and geometric properties).
       }
    */
    template <class Annotations = void, 
	      class GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel, 
	      class SystemItems = SBL::CSB::System_items_with_coarse_grain>
    class T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits : public T_Particle_with_annotations_traits
    <T_Pseudo_atom_per_residue_spec_with_flat_info_traits<GeometricKernel, SystemItems>, 
     T_Name_and_radius_annotations<typename GeometricKernel::FT,  
				   typename SBL::Models::T_Dynamic_annotator_for_residues<>::template T_Annotations_with_dynamic<Annotations> > >
    {

    public:

      typedef T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits
      <Annotations, GeometricKernel, SystemItems>                                                                 Self;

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
      class Get_geometric_representation
      {
    
      public:
    
	typedef typename GeometricKernel::Point_3         Point_3;
    
	typedef typename GeometricKernel::FT              FT;

	typedef typename GeometricKernel::Weighted_point_3          Weighted_point;

      public:

	template <class ParticleType>
	Weighted_point operator()(const ParticleType& P)const
	{
	  FT w = P.get_annotations().radius;
	  w *= w;
	  std::cout << w << std::endl;
	  return Weighted_point(Point_3(P.x(), P.y(), P.z()), w);
	}

      };//end class Get_geometric_representation

    };//end class T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits

  }//end namespace Models

  namespace IO
  {
    template <class Dummy, class FT, class Annotations>
    class Molecular_view<T_VMD_viewer<Dummy>, SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	viewer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << CGAL::to_double(p.get_annotations().radius) << " resolution " << viewer.get_vertex_resolution()
	       << "\n";
      }
    };

    template <class Dummy, class FT, class Annotations>
    class Molecular_view<T_PyMOL_viewer<Dummy>, SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	double w = CGAL::to_double(p.get_annotations().radius);
	viewer << "if ('cgolist' in locals() or 'cgolist' in globals()) and cgolist != None:\n";
	viewer << "   cgolist.extend([SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
	viewer << "else:\n";
	viewer << "   cgolist = [COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", SPHERE, " << x << ", " << y << ", " << z  << ", " << w << "]\n";
      }
    };

    //! Views a pseudo-atom in ChimeraX format (a sphere with the annotated radius).
    template <class Dummy, class FT, class Annotations>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_annotations<SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info<FT>, Annotations>& p)
      {
        viewer.add_sphere(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()), CGAL::to_double(p.get_annotations().radius));
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
