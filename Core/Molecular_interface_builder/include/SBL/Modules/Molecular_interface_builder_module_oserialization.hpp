#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_OSERIALIZATION_HPP_
#define _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_OSERIALIZATION_HPP_

/**
\file Molecular_interface_builder_module_oserialization.hpp

   \brief Definition of the serialization of the interfaces.

   \author Tom Dreyfus

 */

#ifndef _SBL_IO_MOLECULAR_INTERFACE_DATA_STRUCTURES_SERIALIZATION_OUTPUT_HPP_
#include <SBL/IO/Molecular_interface_data_structures_serialization_output.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_STATISTICS_HPP_
#include <SBL/Modules/Molecular_interface_builder_module_statistics.hpp>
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
       \addPackageInternalComponent{Molecular_interface_builder, 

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

      typedef SBL::Modules::T_Molecular_interface_builder_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      //! Serialize in a file high level information on a bicolor interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Bicolor_interface_serialization_output
      <Bicolor_interface>                                                  Bicolor_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a bicolor interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Molecular_interface_serialization_output
      <Bicolor_interface>                                                  Bicolor_interface_details_serialization;

      //! \name Attributes
      //! @{

    private:

      //! Bicolor interface to be serialized.
      const Bicolor_interface& m_bi;

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&     m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initialize the bicolor interface and the alpha-complex where it is embedded.
      inline T_Bicolor_interface_oserialization(const Bicolor_interface& bi, const Alpha_complex& A);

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
       \addPackageInternalComponent{Space_filling_model_interface, 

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

      typedef SBL::Modules::T_Molecular_interface_builder_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      //! Serialize in a file high level information on a mediated interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Mediated_interface_serialization_output
      <Mediated_interface>                                                 Mediated_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a mediated interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Molecular_interface_serialization_output
      <Mediated_interface>                                                 Mediated_interface_details_serialization;
      
      //! \name Attributes
      //! @{

    private:

      //! Mediated interface to be serialized.
      const Mediated_interface& m_mi;

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&      m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:
      
      //! Initialize the mediated interface and the alpha-complex where it is embedded.
      inline T_Mediated_interface_oserialization(const Mediated_interface& mi, const Alpha_complex& A);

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
       \addPackageInternalComponent{Space_filling_model_interface, 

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

      typedef SBL::Modules::T_Molecular_interface_builder_module_statistics
      <Molecular_structure_classifier>                                           Interface_statistics;

      typedef typename Interface_statistics::Alpha_complex                       Alpha_complex;

      typedef typename MolecularStructureClassifier::Molecular_structure_traits  Molecular_structure_traits;

      typedef typename Molecular_structure_traits::Partner_label_traits          Partner_label_traits; 

      typedef typename Molecular_structure_traits::Mediator_label_traits         Mediator_label_traits; 
      
      //! Serialize in a file high level information on a tricolor interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Tricolor_interface_serialization_output
      <Tricolor_interface>                                                 Tricolor_interface_statistics_serialization;
      
      //! Serialize in a file the particles and contacts involved in a tricolor interface (see \refPackage{Molecular_interface_data_structures}).
      typedef SBL::CSB::T_Molecular_interface_serialization_output
      <Tricolor_interface>                                                 Tricolor_interface_details_serialization;
    

      //! \name Attributes
      //! @{

    private:

      //! Tricolor interface to be serialized.
      const Tricolor_interface& m_ti;

      //! alpha-complex of the molecular structure containing the molecular interface.
      const Alpha_complex&      m_A;

      Interface_statistics      m_statistics;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initialize the mediated interface and the alpha-complex where it is embedded.
      inline T_Tricolor_interface_oserialization(const Tricolor_interface& ti, const Alpha_complex& A);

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
    T_Bicolor_interface_oserialization(const Bicolor_interface& bi, const Alpha_complex& A)
      : m_bi(bi),
	m_A(A)
    {
    }
      
    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Bicolor_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_label_traits::to_string(this->m_bi.get_first_partner()).c_str();
      std::string second_partner_str = Partner_label_traits::to_string(this->m_bi.get_second_partner()).c_str();
    
      std::string interface_str = first_partner_str + second_partner_str + "_interface";
      std::string stats_str = interface_str + "_statistics";
      Bicolor_interface_statistics_serialization bis(this->m_bi);
      ar << boost::serialization::make_nvp(stats_str.c_str(), bis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_bi.particles_begin(this->m_bi.get_first_partner()), this->m_bi.particles_end(this->m_bi.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);
      
      k = this->m_bi.get_number_of_particles(this->m_bi.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);
  
      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_bi.particles_begin(this->m_bi.get_second_partner()), this->m_bi.particles_end(this->m_bi.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->m_bi.get_number_of_particles(this->m_bi.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->m_bi, this->m_A, ar);
  
      Bicolor_interface_details_serialization bid(this->m_bi);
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
    T_Mediated_interface_oserialization(const Mediated_interface& mi, const Alpha_complex& A)
      : m_mi(mi),
	m_A(A)
    {
    }

    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Mediated_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_label_traits::to_string(this->m_mi.get_first_partner()).c_str();
      std::string second_partner_str = Partner_label_traits::to_string(this->m_mi.get_second_partner()).c_str();
      std::string mediator_str = Mediator_label_traits::to_string(this->m_mi.get_mediator()).c_str();

      std::string interface_str = 
	first_partner_str + mediator_str + "-" + second_partner_str + mediator_str  + "_interface";

      std::string stats_str = interface_str + "_statistics";
      Mediated_interface_statistics_serialization mis(this->m_mi);
      ar << boost::serialization::make_nvp(stats_str.c_str(), mis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_mi.particles_begin(this->m_mi.get_first_partner()), this->m_mi.particles_end(this->m_mi.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

      k = this->m_mi.get_number_of_particles(this->m_mi.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_mi.particles_begin(this->m_mi.get_second_partner()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->m_mi.get_number_of_particles(this->m_mi.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_mi.particles_begin(this->m_mi.get_mediator()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
      std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->m_mi.get_number_of_particles(this->m_mi.get_mediator()) - k;
      std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->m_mi, this->m_A, ar);

      Mediated_interface_details_serialization mid(this->m_mi);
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
    T_Tricolor_interface_oserialization(const Tricolor_interface& ti, const Alpha_complex& A)
      : m_ti(ti),
	m_A(A)
    {
    }
      
    template <class MolecularInterfaceBuilder>
    template<class Archive> 
    void
    T_Tricolor_interface_oserialization<MolecularInterfaceBuilder>::
    save(Archive& ar, const unsigned version)const
    {
      std::string first_partner_str = Partner_label_traits::to_string(this->m_ti.get_first_partner()).c_str();
      std::string second_partner_str = Partner_label_traits::to_string(this->m_ti.get_second_partner()).c_str();
      std::string mediator_str = Mediator_label_traits::to_string(this->m_ti.get_mediator()).c_str();

      std::string interface_str = 
	first_partner_str + second_partner_str + mediator_str  + "_interface";

      std::string stats_str = interface_str + "_statistics";
      Tricolor_interface_statistics_serialization tis(this->m_ti);
      ar << boost::serialization::make_nvp(stats_str.c_str(), tis);
      unsigned k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_ti.particles_begin(this->m_ti.get_first_partner()), this->m_ti.particles_end(this->m_ti.get_first_partner()));
      std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

      k = this->m_ti.get_number_of_particles(this->m_ti.get_first_partner()) - k;
      std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_ti.particles_begin(this->m_ti.get_second_partner()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
      std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->m_ti.get_number_of_particles(this->m_ti.get_second_partner()) - k;
      std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      k = this->m_statistics.get_number_of_buried_particles
	(this->m_A, this->m_ti.particles_begin(this->m_ti.get_mediator()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
      std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

      k = this->m_ti.get_number_of_particles(this->m_ti.get_mediator()) - k;
      std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
      ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

      this->m_statistics.dump_perimeters
	(this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_first_partner(), ar);
      this->m_statistics.dump_areas
	(this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_second_partner(), ar);
      this->m_statistics.dump_mean_curvatures(this->m_ti, this->m_A, ar);

      Tricolor_interface_details_serialization tid(this->m_ti);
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
