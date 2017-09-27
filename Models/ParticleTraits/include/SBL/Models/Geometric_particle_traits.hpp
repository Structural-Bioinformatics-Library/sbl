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
#ifndef _SBL_MODELS_GEOMETRIC_PARTICLE_TRAITS_HPP_
#define _SBL_MODELS_GEOMETRIC_PARTICLE_TRAITS_HPP_

/** \file Geometric_particle_traits.hpp
   \brief Model of ParticleTraits for defining atoms.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li CGAL

*/

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

#ifndef _SBL_IO_WEIGHTED_POINT_SERIALIZE_HPP_
#include <SBL/IO/Weighted_point_serialize.hpp>
#endif

#ifdef CGAL_VERSION_GEQ_4_10

#ifndef _CGAL_WEIGHTED_POINT_3_H_
#define _CGAL_WEIGHTED_POINT_3_H_
#include <CGAL/Weighted_point_3.h>
#endif

#else

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#endif

#ifndef _SBL_MODELS_NO_PARTICLE_ANNOTATOR_HPP_
#include <SBL/Models/No_particle_annotator.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class GeometricKernel, class GeometricRepresentation> class T_Geometric_particle_traits; 

    /**
       \sbl_add_package_main_class{ParticleTraits,T_Geometric_particle_traits,
       Particle represented by a simple geometric object (a 3D point\, a 3D sphere or a 3D weighted point).,

       \tparam GeometricKernel Kernel defining 3D geometric primitives

       \tparam GeometricRepresentation 3D geometric representation of the particle (default is a 3D weighted point)
       }
    */
    /**[concept-particle-traits]*/
    template <class GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel,
#ifdef CGAL_VERSION_GEQ_4_10
	      class GeometricRepresentation = typename GeometricKernel::Weighted_point_3 >
#else
	      class GeometricRepresentation = CGAL::Weighted_point<typename GeometricKernel::Point_3, typename GeometricKernel::FT> >
#endif
    class T_Geometric_particle_traits 
    {
    public:

      typedef T_Geometric_particle_traits<GeometricKernel, GeometricRepresentation>    Self;

      typedef GeometricKernel                                                          Geometric_kernel;

      typedef GeometricRepresentation                                                  Particle_type;

      //! There is no annotation with this particle type, so that the default annotator do not annotate anything.
      typedef SBL::Models::No_particle_annotator                                       Annotator_default;

      //! \brief Functor returning a weighted point representing the atom.
      class Get_geometric_representation
      {

      public:

	template <class ParticleType>
	inline const GeometricRepresentation& operator()(const ParticleType& A)const
	{	
	  return A;
	}

      };//end class Get_geometric_representation

    };//end class T_Geoemtric_particle_traits
    /**[concept-particle-traits]*/

  }//end namespace Models

}//end namespace SBL

#endif
