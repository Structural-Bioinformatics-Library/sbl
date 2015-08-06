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
#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_OSERIALIZATION_HPP_
#define _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_OSERIALIZATION_HPP_

/**
\file Molecular_interfaces_module_oserialization.hpp

   \brief Definition of the serialization of the interfaces.

   \author Tom Dreyfus

 */

#ifndef _SBL_IO_MOLECULAR_INTERFACES_OSERIALIZATION_HPP_
#include <SBL/IO/Molecular_interfaces_oserialization.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_STATISTICS_HPP_
#include <SBL/Modules/Molecular_interfaces_module_statistics.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class MolecularInterfaceBuilder> class T_Bicolor_interface_oserialization;
    template <class MolecularInterfaceBuilder> class T_Mediated_interface_oserialization;
    template <class MolecularInterfaceBuilder> class T_Tricolor_interface_oserialization;

    /**
       \sbl_add_package_internal_class{Molecular_interfaces, 

       \class T_Bicolor_interface_oserialization

       \brief Serialization of a bicolor interface.

       \tparam MolecularInterfaceBuilder Traits class defining the types used in the package.
       } 
    */
    template <class MolecularInterfaceBuilder>
    class T_Bicolor_interface_oserialization
    {

      //Types

    public:

      typedef T_Bicolor_interface_oserialization<MolecularInterfaceBuilder>      Self;

      typedef typename MolecularInterfaceBuilder::Bicolor_interface              Bicolor_interface;

      typedef typename MolecularInterfaceBuilder::Molecular_structure_classifier Molecular_structure_classifier;

      typedef typename Molecular_structure_classifier::Partner_labels_traits     Partner_labels_traits;

      typedef SBL::Modules::T_Molecular_interfaces_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      //! Serialize in a file high level information on a bicolor interface.
      typedef SBL::CSB::T_Bicolor_interface_oserialization
      <Bicolor_interface>                                                  Bicolor_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a bicolor interface.
      typedef SBL::CSB::T_Molecular_interface_oserialization
      <Bicolor_interface>                                                  Bicolor_interface_details_serialization;

      //! \name Attributes
      //! @{

    public:

      //! Bicolor interface to be serialized.
      Bicolor_interface& interface;

    private:

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&     m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initialize the bicolor interface and the alpha-complex where it is embedded.
      inline T_Bicolor_interface_oserialization(Bicolor_interface& bi, const Alpha_complex& A);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Use the base serialization of the bicolor interface in an archive and add some statistics.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Load the interface from an archive (not implemented).
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Bicolor_interface_oserialization;

    /**
       \sbl_add_package_internal_class{Molecular_interfaces, 

       \class T_Mediated_interface_oserialization

       \brief Serialization of a mediated interface.
       
       \tparam MolecularInterfaceBuilder Traits class defining the types used in the package.
       } 
    */
    template <class MolecularInterfaceBuilder>
    class T_Mediated_interface_oserialization
    {
      
      //Types
      
    public:

      typedef T_Mediated_interface_oserialization<MolecularInterfaceBuilder>     Self;

      typedef typename MolecularInterfaceBuilder::Mediated_interface             Mediated_interface;

      typedef typename MolecularInterfaceBuilder::Molecular_structure_classifier Molecular_structure_classifier;

      typedef typename Molecular_structure_classifier::Partner_labels_traits         Partner_labels_traits;

      typedef typename Molecular_structure_classifier::Mediator_labels_traits        Mediator_labels_traits;

      typedef SBL::Modules::T_Molecular_interfaces_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      //! Serialize in a file high level information on a mediated interface.
      typedef SBL::CSB::T_Mediated_interface_oserialization
      <Mediated_interface>                                                       Mediated_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a mediated interface.
      typedef SBL::CSB::T_Molecular_interface_oserialization
      <Mediated_interface>                                                       Mediated_interface_details_serialization;
      
      //! \name Attributes
      //! @{

    public:

      //! Mediated interface to be serialized.
      Mediated_interface& interface;

    private:

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&      m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:
      
      //! Initialize the mediated interface and the alpha-complex where it is embedded.
      inline T_Mediated_interface_oserialization(Mediated_interface& mi, const Alpha_complex& A);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Use the base serialization of the mediated interface in an archive and add some statistics.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Load the interface from an archive (not implemented).
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Mediated_interface_oserialization;

    /**
       \sbl_add_package_internal_class{Molecular_interfaces, 

       \class T_Tricolor_interface_oserialization

       \brief Serialization of a tricolor interface.

       \tparam MolecularInterfaceBuilder Traits class defining the types used in the package.
       } 
    */
    template <class MolecularInterfaceBuilder>
    class T_Tricolor_interface_oserialization
    {

      //Types

    public:

      typedef T_Tricolor_interface_oserialization<MolecularInterfaceBuilder>     Self;

      typedef typename MolecularInterfaceBuilder::Tricolor_interface             Tricolor_interface;

      typedef typename MolecularInterfaceBuilder::Molecular_structure_classifier Molecular_structure_classifier;

      typedef SBL::Modules::T_Molecular_interfaces_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      typedef typename Molecular_structure_classifier::Partner_labels_traits          Partner_labels_traits; 

      typedef typename Molecular_structure_classifier::Mediator_labels_traits         Mediator_labels_traits; 
      
      //! Serialize in a file high level information on a tricolor interface.
      typedef SBL::CSB::T_Tricolor_interface_oserialization
      <Tricolor_interface>                                                 Tricolor_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a tricolor interface.
      typedef SBL::CSB::T_Molecular_interface_oserialization
      <Tricolor_interface>                                                 Tricolor_interface_details_serialization;
    

      //! \name Attributes
      //! @{

    public:

      //! Tricolor interface to be serialized.
      Tricolor_interface& interface;

    private:

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&      m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initialize the mediated interface and the alpha-complex where it is embedded.
      inline T_Tricolor_interface_oserialization(Tricolor_interface& ti, const Alpha_complex& A);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Use the base serialization of the mediated interface in an archive and add some statistics.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Load the interface from an archive (not implemented).
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Tricolor_interface_oserialization;
  
    //Implementation

    template <class MolecularInterfaceBuilder>
    T_Bicolor_interface_oserialization<MolecularInterfaceBuilder>::
    T_Bicolor_interface_oserialization(Bicolor_interface& bi, const Alpha_complex& A)
      : interface(bi),
	m_A(A)
    {
    }
      
    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Bicolor_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_labels_traits::to_string(this->interface.get_first_partner()).c_str();
      std::string second_partner_str = Partner_labels_traits::to_string(this->interface.get_second_partner()).c_str();
    
      std::string interface_str = first_partner_str + second_partner_str + "_interface";
      std::string stats_str = interface_str + "_statistics";
      Bicolor_interface_statistics_serialization bis(this->interface);
      ar << boost::serialization::make_nvp(stats_str.c_str(), bis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_first_partner()), this->interface.particles_end(this->interface.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);
      
      k = this->interface.get_number_of_particles(this->interface.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);
  
      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_second_partner()), this->interface.particles_end(this->interface.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->interface, this->m_A, ar);
  
      Bicolor_interface_details_serialization bid(this->interface);
      std::string details_str = interface_str + "_details";
      ar << boost::serialization::make_nvp(details_str.c_str(), bid);

    }

    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Bicolor_interface_oserialization<MolecularInterfaceBuilder>::
    load(Archive& ar, const unsigned version)
    {
    }

    template <class MolecularInterfaceBuilder>
    T_Mediated_interface_oserialization<MolecularInterfaceBuilder>::
    T_Mediated_interface_oserialization(Mediated_interface& mi, const Alpha_complex& A)
      : interface(mi),
	m_A(A)
    {
    }

    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Mediated_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_labels_traits::to_string(this->interface.get_first_partner()).c_str();
      std::string second_partner_str = Partner_labels_traits::to_string(this->interface.get_second_partner()).c_str();
      std::string mediator_str = Mediator_labels_traits::to_string(this->interface.get_mediator()).c_str();

      std::string interface_str = 
	first_partner_str + mediator_str + "-" + second_partner_str + mediator_str  + "_interface";

      std::string stats_str = interface_str + "_statistics";
      Mediated_interface_statistics_serialization mis(this->interface);
      ar << boost::serialization::make_nvp(stats_str.c_str(), mis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_first_partner()), this->interface.particles_end(this->interface.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_second_partner()), this->interface.particles_end(this->interface.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_mediator()), this->interface.particles_end(this->interface.get_second_partner()));
      std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_mediator()) - k;
      std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->interface, this->m_A, ar);

      Mediated_interface_details_serialization mid(this->interface);
      std::string details_str = interface_str + "_details";
      ar << boost::serialization::make_nvp(details_str.c_str(), mid);

    }

    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Mediated_interface_oserialization<MolecularInterfaceBuilder>::
    load(Archive& ar, const unsigned version)
    {
    }

    template <class MolecularInterfaceBuilder>
    T_Tricolor_interface_oserialization<MolecularInterfaceBuilder>::
    T_Tricolor_interface_oserialization(Tricolor_interface& ti, const Alpha_complex& A)
      : interface(ti),
	m_A(A)
    {
    }
      
    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Tricolor_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_labels_traits::to_string(this->interface.get_first_partner()).c_str();
      std::string second_partner_str = Partner_labels_traits::to_string(this->interface.get_second_partner()).c_str();
      std::string mediator_str = Mediator_labels_traits::to_string(this->interface.get_mediator()).c_str();

      std::string interface_str = 
	first_partner_str + second_partner_str + mediator_str  + "_interface";

      std::string stats_str = interface_str + "_statistics";
      Tricolor_interface_statistics_serialization tis(this->interface);
      ar << boost::serialization::make_nvp(stats_str.c_str(), tis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_first_partner()), this->interface.particles_end(this->interface.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_second_partner()), this->interface.particles_end(this->interface.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->interface.particles_begin(this->interface.get_mediator()), this->interface.particles_end(this->interface.get_second_partner()));
      std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->interface.get_number_of_particles(this->interface.get_mediator()) - k;
      std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->interface.connected_components_begin(), this->interface.connected_components_end(), this->interface.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->interface, this->m_A, ar);

      Tricolor_interface_details_serialization tid(this->interface);
      std::string details_str = interface_str + "_details";
      ar << boost::serialization::make_nvp(details_str.c_str(), tid);

    }

    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Tricolor_interface_oserialization<MolecularInterfaceBuilder>::
    load(Archive& ar, const unsigned version)
    {
    }

  }//end namespace Modules

}//end namespace SBL

#endif
