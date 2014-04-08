#ifndef _SBL_CSB_MOLECULAR_INTERFACE_TRAITS_HPP_
#define _SBL_CSB_MOLECULAR_INTERFACE_TRAITS_HPP_

/**
   \file Molecular_interface_traits.hpp
   \brief Traits class defining the data structures encoding the Voronoi interfaces.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :

   \li ABS-core/CSB/Molecular_interface_data_structure_base.hpp

   \li ABS-core/CSB/Bicolor_interface_data_structure.hpp

   \li ABS-core/CSB/Mediated_interface_data_structure.hpp

   \li ABS-core/CSB/Tricolor_interface_data_structure.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/iterator

   \li boost/graph
*/

#ifndef _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURE_BASE_HPP_
#include <SBL/CSB/Molecular_interface_data_structure_base.hpp>
#endif

#ifndef _SBL_CSB_BICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Bicolor_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_MEDIATED_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Mediated_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_TRICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Tricolor_interface_data_structure.hpp>
#endif

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class ParticleWithSystemLabelTraits, class MolecularModel> 
    class T_Molecular_interface_traits;
    
    /**
       \addPackageComponent{Molecular_interface_data_structures,

       \class T_Molecular_interface_traits

       \brief Traits class defining the different kind of molecular interfaces.

       \tparam ParticleWithSystemLabelTraits Traits class defining a particle with its system's label.

       \tparam MolecularModel Geometric model of a molecular structure.
       }
    */
    template<class ParticleWithSystemLabelTraits, 
	     class MolecularModel =
	     CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits>
	     >
    class T_Molecular_interface_traits
    {
      
    public:

      typedef T_Molecular_interface_traits<ParticleWithSystemLabelTraits, 
					   MolecularModel>                Self;

      //! \internal
      //! \name Internal Public Types
      //! @{

    public:

      //! \internal
      //! \brief Wrapper for a connected component of any kind of interface.
      typedef T_Molecular_interface_connected_component_data_structure
      <ParticleWithSystemLabelTraits, MolecularModel>                  Molecular_interface_connected_component_data_structure;

      typedef T_Bicolor_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Bicolor_interface_connected_component;

      typedef T_Mediated_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Mediated_interface_connected_component;

      typedef T_Tricolor_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Tricolor_interface_connected_component;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Bicolor_interface_connected_component>                          Bicolor_interface_base;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Mediated_interface_connected_component>                         Mediated_interface_base;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Tricolor_interface_connected_component>                         Tricolor_interface_base;

      //! @}
      //! \name Public Types
      //! @{

    public:

      //! Representation of a bicolor interface.
      typedef T_Bicolor_interface_data_structure_base
      <Bicolor_interface_base>                                         Bicolor_interface;

      //! Representation of a mediated interface.
      typedef T_Mediated_interface_data_structure_base
      <Mediated_interface_base>                                        Mediated_interface;

      //! Representation of a tricolor interface.
      typedef T_Tricolor_interface_data_structure_base
      <Tricolor_interface_base>                                        Tricolor_interface;

      //! @}
            
    };// end class T_Molecular_interface_traits

  }//end namespace CSB

}//end namespace SBL

#endif
