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
#ifndef _SBL_CSB_MEDIATED_INTERFACE_DATA_STRUCTURE_HPP_
#define _SBL_CSB_MEDIATED_INTERFACE_DATA_STRUCTURE_HPP_

/**
   \file Mediated_interface_data_structure.hpp
   \brief Data structure encoding the mediated interface of two given partners and one given mediator.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n 
 
   <b>External Dependency list</b> : None\n
*/

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class MolecularInterfaceDataStructureDataStructure> 
    class T_Mediated_interface_data_structure_base;
        
    /**
       \sbl_add_package_internal_class{Molecular_interfaces,
     
       \class T_Mediated_interface_data_structure_base

       \brief Container defining what is a mediated interface between two partners and a mediator.

       \tparam MolecularInterfaceDataStructure It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface.
       }
    */
    template<class MolecularInterfaceDataStructure>
    class T_Mediated_interface_data_structure_base
      : public MolecularInterfaceDataStructure
    {
    public:

      typedef T_Mediated_interface_data_structure_base
      <MolecularInterfaceDataStructure>                         Self;

      typedef MolecularInterfaceDataStructure                   Base;

      //! \name Public Types
      //! @{

    public:

      //! Traits class providing the labels for the partners.
      typedef typename Base::Partner_labels_traits                Partner_labels_traits;
      
      //! Traits class providing the labels for the mediators
      typedef typename Base::Mediator_labels_traits               Mediator_labels_traits;
     
      //! System's label associated to a partner.
      typedef typename Base::Partner_label                      Partner_label;
     
      //! System's label associated to a mediator.
      typedef typename Base::Mediator_label                     Mediator_label; 

      //! @}
      //! \name Attributes
      //! @{

    private:
      
      //! First partner of the mediated interface
      Partner_label  m_partner_1;
      
      //! Second partner of the mediated interface.
      Partner_label  m_partner_2;
      
      //! Mediator of the mediated interface.
      Mediator_label m_mediator;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      //! Constructor for empty mediated interface.
      inline T_Mediated_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2, 
						      Mediator_label mediator);
      
      //! Constructor initialized with all mediated edges in between [begin, end).
      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Mediated_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2,
						      Mediator_label mediator,
						      InputIterator begin, InputIterator end,
						      MolecularStructureClassifier& classifier);
      
      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Accessing the first partner's label (order is arbitrary set).
      inline Partner_label get_first_partner(void)const;

      //! Accessing the second partner's label (order is arbitrary set).
      inline Partner_label get_second_partner(void)const;

      //! Accessing the mediator's label.
      inline Mediator_label get_mediator(void)const;
      
      //! @}          
            
    };// end class T_Mediated_interface_data_structure_base
					       
    
    //Implementation
    
    template <class MolecularInterfaceDataStructure>
    T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::
    T_Mediated_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2, 
					     Mediator_label mediator)
      : m_partner_1(partner_1),
	m_partner_2(partner_2), 
	m_mediator(mediator)
    {      
    }
    
    template <class MolecularInterfaceDataStructure>     
    template <class InputIterator, class MolecularStructureClassifier>
    T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>:: 
    T_Mediated_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2,
					     Mediator_label mediator,
					     InputIterator begin, InputIterator end,
					     MolecularStructureClassifier& classifier)
      : Base(partner_1, partner_2, mediator, begin, end, classifier),
	m_partner_1(partner_1), 
	m_partner_2(partner_2), 
	m_mediator(mediator)
	
    {
    }

    template <class MolecularInterfaceDataStructure>    
    typename T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::Partner_label
    T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::
    get_first_partner(void)const
    {
      return this->m_partner_1;
    }

    template <class MolecularInterfaceDataStructure>    
    typename T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::Partner_label
    T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::
    get_second_partner(void)const
    {
      return this->m_partner_2;
    }

    template <class MolecularInterfaceDataStructure>    
    typename T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::Mediator_label
    T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::
    get_mediator(void)const
    {
      return this->m_mediator;
    }
    
  }//end namespace CSB
    
}//end namespace SBL

#endif
