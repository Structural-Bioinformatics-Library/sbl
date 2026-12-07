#pragma once

/** \file Atom_with_hierarchical_info_and_annotations_traits.hpp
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

#include <boost/serialization/base_object.hpp>

#include <CGAL/Weighted_point_3.h>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Dynamic_annotator_for_atoms.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Particle_with_annotations_traits.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>

#include <SBL/CSB/Default_system_items.hpp>

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{
  namespace Models
  {
    //TODO : fix the doc
    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \class T_Molecular_atom_with_annotations

       }
    */
    template <class System, class Point, class Annotations>
    class Molecular_atom_with_annotations : public CSB::Molecular_atom<System, Point> {
    public:
      typedef Molecular_atom_with_annotations<System, Point, Annotations> Self;
      typedef CSB::Molecular_atom<System, Point>                          Molecular_atom;
      typedef typename System::Residue                                    Residue;
      typedef typename Point::FT                                          FT;

    private:
      Annotations m_annotations;

    public:
      inline Molecular_atom_with_annotations():
        Molecular_atom() {}
  
      inline Molecular_atom_with_annotations(const FT& x, const FT& y, const FT& z):
        Molecular_atom(x, y, z) {}

      inline Molecular_atom_with_annotations(const FT& x, const FT& y, const FT& z, const Residue *residue):
        Molecular_atom(x, y, z, residue) {}

      inline Molecular_atom_with_annotations(const Molecular_atom_with_annotations& other):
        Molecular_atom(other),
        m_annotations(other.m_annotations) {}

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
        boost::serialization::serialize(ar, boost::serialization::base_object<Molecular_atom>(*this), version);
        ar & boost::serialization::make_nvp("annotations", this->m_annotations);
      }

    };//end class T_Molecular_atom_with_annotations

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \class T_System_items_with_annotations

       }
    */
    template <class Annotations,
	      class SystemItemsBase = SBL::CSB::Default_system_items>
    class T_System_items_with_annotations : public SystemItemsBase
    {
    public:

  
      template <class System,class Point>
      struct Atom_wrapper{
        typedef Molecular_atom_with_annotations<System, Point, Annotations>  Type;
      };       
    };

    /**
       \sbl_add_package_main_class{ParticleTraits, T_Atom_with_hierarchical_info_and_annotations_traits,
       Traits class defining atoms traits with annotations (at least name and radius).,
       Traits class defining atoms traits with annotations (at least name and radius).
       }
    */
    template <class Annotations = void,
        class GeometricKernel = CGAL::Epick,
        class SystemItems = SBL::CSB::Default_system_items>
    class T_Atom_with_hierarchical_info_and_annotations_traits : 
      public T_Atom_with_hierarchical_info_traits<GeometricKernel, 
        T_System_items_with_annotations<T_Name_and_radius_annotations<typename GeometricKernel::FT,
                                            typename SBL::Models::T_Dynamic_annotator_for_atoms<>::template T_Annotations_with_dynamic<Annotations> >, SystemItems> >
    {

    public:

      typedef T_Atom_with_hierarchical_info_and_annotations_traits<Annotations, GeometricKernel, SystemItems>               Self;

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
      class Get_geometric_representation
      {

      public:

        typedef typename GeometricKernel::Point_3          Point_3;

        typedef typename GeometricKernel::FT               FT;

        typedef typename GeometricKernel::Weighted_point_3          Weighted_point;

      public:

        template <class ParticleType>
        inline Weighted_point operator()(const ParticleType& A)const
        {
          FT w = A.get_annotations().radius;
          w *= w;
          return Weighted_point(Point_3(A.x(), A.y(), A.z()), w);
        }

      };//end class Get_geometric_representation

    };//end class T_Atom_with_hierarchical_info_and_annotations_traits

  }//end namespace Models
  namespace IO
  {

    template <class Dummy, class System, class Point, class Annotations>
    class Molecular_view<T_VMD_viewer<Dummy>, SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations>& p)
      {
        std::ostringstream selection;
        selection << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name();
        if(p.alternate_location() != ' ')
          selection << " and altloc " << p.alternate_location()  << ")";
        if(p.insertion_code() != ' ')
          selection << " and insertion " << p.insertion_code();
        selection << ")";
        viewer << "set sblisexisting [info exist sblatomselect]; if {$sblisexisting} then {append sblatomselect \" or " << selection.str() << "\"} else {set sblatomselect \"" << selection.str() << "\"}\n";
        viewer << "set sel [atomselect top \" element "  << p.element() << " and name " << p.atom_name() << "\"]; $sel set radius " << p.get_annotations().radius << "\n";
      }
    };

    template <class Dummy, class System, class Point, class Annotations>
    class Molecular_view<T_PyMOL_viewer<Dummy>, SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations>& p)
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
        viewer << "pymol.cmd.select('sele', \"element " << p.element() << " and name " << p.atom_name() << " \")\n";
        viewer << "pymol.cmd.alter('sele', \"vdw=" << CGAL::to_double(p.get_annotations().radius) << "\")\n";
        viewer << "pymol.cmd.rebuild()\n";
        viewer << "pymol.cmd.delete('sele')\n";
      }
    };

    //! Adds the atom to the ChimeraX selection, and sets the atomic radius from the annotations.
    template <class Dummy, class System, class Point, class Annotations>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const SBL::Models::Molecular_atom_with_annotations<System, Point, Annotations>& p)
      {
        viewer.add_to_selection(p.chain_identifier(), p.residue_sequence_number(), p.insertion_code(), p.atom_name());
        std::ostringstream element;
        element << p.element();
        viewer.set_atom_radius(element.str(), p.atom_name(), CGAL::to_double(p.get_annotations().radius));
      }
    };

  }//end namespace IO

}//end namespace SBL
