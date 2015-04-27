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
#ifndef _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_AND_ANNOTATIONS_TRAITS_HPP_
#define _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_AND_ANNOTATIONS_TRAITS_HPP_

/** \file Atom_with_hierarchical_info_and_annotations_traits.hpp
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

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

#ifndef _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_TRAITS_HPP_
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_ANNOTATIONS_TRAITS_HPP_
#include <SBL/Models/Particle_with_annotations_traits.hpp>
#endif

#ifndef _SBL_MODELS_RADIUS_ANNOTATOR_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#endif

#ifndef _SBL_MODELS_NAME_ANNOTATOR_FOR_ATOMS_HPP_
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#endif

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _SBL_MODELS_DYNAMIC_ANNOTATOR_FOR_ATOMS_HPP_
#include <SBL/Models/Dynamic_annotator_for_atoms.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_ANNOTATOR_COLLECTOR_HPP_
#include <SBL/Models/Particle_annotator_collector.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class SystemItemsBase, class System, class Point3, class Annotations> class T_Molecular_atom_with_annotations;
    template <class Annotations, class SystemItemsBase> class T_System_items_with_annotations;
    template <class GeometricKernel, class SystemItems, class Annotations> struct T_Atom_with_hierarchical_info_and_annotations_traits;
    struct Atom_with_hierarchical_info_and_annotations_traits_exact;
    template <class Annotations> struct T_Atom_with_hierarchical_info_and_annotations_traits_exact;
    struct Atom_with_hierarchical_info_and_annotations_traits_epeck;
    template <class Annotations> struct T_Atom_with_hierarchical_info_and_annotations_traits_epeck;
    struct Atom_with_hierarchical_info_and_annotations_traits_epick;
    template <class Annotations> struct T_Atom_with_hierarchical_info_and_annotations_traits_epick;

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \class T_Molecular_atom_with_annotations

       }
    */
    template <class SystemItemsBase, class System, class Point3, class Annotations>
    class T_Molecular_atom_with_annotations : public SystemItemsBase::template Atom_wrapper<System, Point3>::Type
    {
 
    public:

      typedef T_Molecular_atom_with_annotations<SystemItemsBase, System, Point3, Annotations> Self;

      typedef typename SystemItemsBase::template Atom_wrapper<System, Point3>::Type           Base;

    private:

      Annotations m_annotations;

    public:
  
      template <class LineFormat,class ResidueType>
      inline T_Molecular_atom_with_annotations(const LineFormat& line_format, const std::string& line, const ResidueType& res)
	: Base(line_format, line, res)
      {
      }
  
      inline T_Molecular_atom_with_annotations(void)
	: Base()
      {
      }
  
      template <class FT>
      inline T_Molecular_atom_with_annotations(const FT& x, const FT& y, const FT& z)
	: Base(x, y, z)
      {
      }

      inline T_Molecular_atom_with_annotations(const Self& other)
	: Base(other),
	  m_annotations(other.m_annotations)
      {
      }

      //! Returns the annotations of the atom.
      inline const Annotations& get_annotations()const
      {
	return this->m_annotations;
      }

      //! Returns the annotations of the atom.
      inline Annotations& get_annotations()
      {
	return this->m_annotations;
      }

      friend class access;

      template<class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
	ar & boost::serialization::make_nvp("annotations", this->m_annotations);
      }

    };//end class T_Molecular_atom_with_annotations

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \class T_System_items_with_annotations

       }
    */
    template <class Annotations,
	      class SystemItemsBase = ESBTL::Default_system_items>
    class T_System_items_with_annotations : public SystemItemsBase
    {
    public:

  
      template <class System,class Point>
      struct Atom_wrapper{
	typedef T_Molecular_atom_with_annotations<SystemItemsBase,System,Point, Annotations>  Type;
      };       
    };

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Atom_with_hierarchical_info_and_annotations_traits

       \brief Traits class defining atoms traits with annotations (at least name and radius).
       }
    */
    template <class GeometricKernel, class SystemItems,
	      class Annotations = std::list<SBL::Models::T_Dynamic_annotator_for_atoms<>::Dynamic_annotation> >
    struct T_Atom_with_hierarchical_info_and_annotations_traits : 
      public T_Atom_with_hierarchical_info_traits<GeometricKernel, 
				 T_System_items_with_annotations<T_Name_and_radius_annotations<typename GeometricKernel::FT, 
											       typename SBL::Models::T_Dynamic_annotator_for_atoms<>::template T_Annotations_with_dynamic<Annotations> >, SystemItems> >
    {

    public:

      typedef T_Atom_with_hierarchical_info_and_annotations_traits<GeometricKernel, SystemItems, Annotations>                           Self;

      typedef T_Atom_with_hierarchical_info_traits<GeometricKernel, 
				 T_System_items_with_annotations
				  <T_Name_and_radius_annotations<typename GeometricKernel::FT, Annotations>, SystemItems> > Base;

      typedef SBL::Models::T_Name_annotator_for_atoms<>                                                            Name_annotator;

      typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name <typename Base::FT>                Radius_annotator;

      typedef SBL::Models::T_Dynamic_annotator_for_atoms<>                                                         Dynamic_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
       <Name_annotator, Radius_annotator>                                                                          Name_and_radius_annotator;

      //! Default annotator for name, radius and dynamic annotations decorating the base annotations of this particle type.
      typedef SBL::Models::T_Particle_annotator_collector
       <Name_and_radius_annotator, Dynamic_annotator>                                                              Annotator_default;

      //! \brief Functor returning a weighted point representing the atom.
      struct Get_geometric_representation
      {

      public:

	typedef typename GeometricKernel::Point_3          Point_3;

	typedef typename GeometricKernel::FT               FT;

	typedef CGAL::Weighted_point<Point_3, FT>          Weighted_point;

      public:

	template <class ParticleBase>
	inline Weighted_point operator()(const ParticleBase& A)const
	{	
	  FT w = A.get_annotations().radius;
	  w *= w;
	  return Weighted_point(Point_3(A.x(), A.y(), A.z()), w);
	}

      };//end struct Get_geometric_representation

    };//end struct T_Atom_with_hierarchical_info_and_annotations_traits

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_and_annotations_traits_exact,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_and_annotations_traits_exact :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Cartesian<CGAL::Gmpq>,
					   ESBTL::Default_system_items>
    {
      typedef SBL::Models::T_Dynamic_annotator_for_atoms<>   Dynamic_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
      <Name_annotator, Radius_annotator>                     Annotator_default;
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Atom_with_hierarchical_info_and_annotations_traits_exact,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class Annotations = void>
    struct T_Atom_with_hierarchical_info_and_annotations_traits_exact :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Cartesian<CGAL::Gmpq>,
					     ESBTL::Default_system_items,
					     Annotations>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_and_annotations_traits_epeck,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_and_annotations_traits_epeck :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_exact_constructions_kernel,
					     ESBTL::Default_system_items>
    {
      typedef SBL::Models::T_Dynamic_annotator_for_atoms<>   Dynamic_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
      <Name_annotator, Radius_annotator>                     Annotator_default;
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Atom_with_hierarchical_info_and_annotations_traits_epeck,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class Annotations = void>
    struct T_Atom_with_hierarchical_info_and_annotations_traits_epeck :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_exact_constructions_kernel,
					     ESBTL::Default_system_items,
					     Annotations>
    {
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, Atom_with_hierarchical_info_and_annotations_traits_epick,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    struct Atom_with_hierarchical_info_and_annotations_traits_epick :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
					   ESBTL::Default_system_items>
    {
      typedef SBL::Models::T_Dynamic_annotator_for_atoms<>   Dynamic_annotator;

      typedef SBL::Models::T_Particle_annotator_collector
      <T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
				     ESBTL::Default_system_items>::Annotator_default,
       Dynamic_annotator>                                     Annotator_default;
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Atom_with_hierarchical_info_and_annotations_traits_epick,
       Traits class defining atoms traits (biophysical and geometric properties).,
       Traits class defining atoms traits (biophysical and geometric properties).
       }
    */
    template <class Annotations = void>
    struct T_Atom_with_hierarchical_info_and_annotations_traits_epick :
      public T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
					   ESBTL::Default_system_items,
					     Annotations>
    {
    };

  }//end namespace Models
  namespace IO
  {

    template <class Dummy, class SystemItems, class System, class Point3, class Annotations> 
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::T_Molecular_atom_with_annotations<SystemItems, System, Point3, Annotations> >
    {

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::T_Molecular_atom_with_annotations<SystemItems, System, Point3, Annotations>& p)
      {
	std::ostringstream selection;
	selection << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
	if(p.alternate_location() != ' ')
	  selection << " and altloc " << p.alternate_location()  << ")";
	if(p.insertion_code() != ' ')
	  selection << " and insertion " << p.insertion_code();	
	selection << ")";
	drawer << "set sblisexisting [info exist sblatomselect]; if {$sblisexisting} then {append sblatomselect \" or " << selection.str() << "\"} else {set sblatomselect \"" << selection.str() << "\"}\n";
	drawer << "set sel [atomselect top \" element "  << p.element() << " and name " << p.atom_name() << "\"]; $sel set radius " << p.get_annotations().radius << "\n";
      }
    };

    template <class Dummy, class SystemItems, class System, class Point3, class Annotations> 
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::T_Molecular_atom_with_annotations<SystemItems, System, Point3, Annotations> >
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::T_Molecular_atom_with_annotations<SystemItems, System, Point3, Annotations>& p)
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
	drawer << "cmd.select('sele', \"element " << p.element() << " and name " << p.atom_name() << " \")\n";
	drawer << "cmd.alter('sele', \"vdw=" << CGAL::to_double(p.get_annotations().radius) << "\")\n";
	drawer << "cmd.rebuild()\n";
	drawer << "cmd.delete('sele')\n";
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
