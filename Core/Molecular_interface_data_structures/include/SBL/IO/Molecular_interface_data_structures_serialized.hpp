#ifndef _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURES_SERIALIZED_HPP_
#define _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURES_SERIALIZED_HPP_

/**
   \file Molecular_interface_data_structures_serialized.hpp
   \brief Serialize any kind of interface.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : 

   \li boost/serialization
*/

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

      
//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class MolecularInterface> 
    class T_Molecular_interface_connected_component_serialized;
    template <class MolecularInterface> 
    class T_Molecular_interface_serialized;
    template <class BicolorInterface> 
    class T_Bicolor_interface_serialized;
    template <class MediatedInterface> 
    class T_Mediated_interface_serialized;
    template <class TricolorInterface> 
    class T_Tricolor_interface_serialized;
    
    /**
       \addPackageInternalComponent{Molecular_interface_data_structures,
     
       \class T_Molecular_interface_connected_component_serialized

       \brief Serialization of a connected component of a molecular interface.

       \tparam MolecularInterface Model of a molecular interface.
     
       }
    */
    template<class MolecularInterface>
    class T_Molecular_interface_connected_component_serialized
      : MolecularInterface
    {

    public:

      typedef T_Molecular_interface_connected_component_serialized
      <MolecularInterface>                                               Self;

      typedef MolecularInterface                                         Base;

      //! Representation of a particle in the molecular interface.
      typedef typename Base::Particle                                    Particle;

      typedef typename Base::Particle_handle                             Particle_handle;

      typedef typename Base::Contact                                     Contact;

      typedef typename Base::Contact_order_3                             Contact_order_3;

      //! \name Private Types
      //! @{
      
    private:

      struct Contact_serialized;

      struct Contact_order_3_serialized;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
    
      //! Constructor initializing the interface to be serialized.
      inline T_Molecular_interface_connected_component_serialized
      (const MolecularInterface& interface);
    
      //! @}
      //! \name Serialization
      //! @{
      
    public:
      
      friend class access;
      
      //! Serialize in an archive this data structure.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load a serialized data structure.
      //! \details Cannot be used !
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();
      
      //! @}       
            
    };//end class T_Molecular_interface_connected_component_serialized
    
    /**
       \addPackageInternalComponent{Molecular_interface_data_structures,
     
       \class T_Molecular_interface_serialized

       \brief Serialization of a molecular interface.

       \tparam MolecularInterface Model of a molecular interface.
       }
    */
    template<class MolecularInterface>
    class T_Molecular_interface_serialized
    {
      
    public:

      typedef T_Molecular_interface_serialized<MolecularInterface> Self;

      //! \name Private Types
      //! @{

    private:

      //! Representation of the connected component of a molecular interface.
      typedef typename MolecularInterface::
      Connected_component                                Connected_component;

      //! Serialization of a the connected component of a molecular interface.
      typedef T_Molecular_interface_connected_component_serialized
      <Connected_component>                              Molecular_interface_connected_component_serialized;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the interface to be serialized.
      const MolecularInterface* m_interface;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
    
      //! Constructor initializing the interface to be serialized.
      inline T_Molecular_interface_serialized
      (const MolecularInterface& interface);
                  
      //! @}
      //! \name Serialization
      //! @{
      
    public:
      
      friend class access;
      
      //! Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load a serialized data structure.
      //! \details Cannot be used !
      template<class Archive> void load(Archive& ar, const unsigned version);
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();
      
      //! @}       
            
    };// end class T_Molecular_interface_serialized
        
    /**
       \addPackageComponent{Molecular_interface_data_structures,
     
       \class T_Bicolor_interface_serialized

       \brief Serialization of a bicolor interface.

       \tparam BicolorInterface Model of a bicolor interface.
       }
    */
    template<class BicolorInterface>
    class T_Bicolor_interface_serialized
    {

    public:

      typedef T_Bicolor_interface_serialized<BicolorInterface> Self;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the bicolor interface to be serialized.
      const BicolorInterface* m_interface;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing the bicolor interface to be serialized.
      inline T_Bicolor_interface_serialized(const BicolorInterface& interface);
                  
      //! @}
      //! \name Serialization
      //! @{
      
    public:
      
      friend class access;
      
      //! Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load a serialized data structure.
      //! \details Cannot be used !
      template<class Archive> void load(Archive& ar, const unsigned version);
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();
      
      //! @}       
            
    };// end class T_Bicolor_interface_serialized
        
    /**
       \addPackageComponent{Molecular_interface_data_structures,
     
       \class T_Mediated_interface_serialized

       \brief Serialization of a mediated interface.

       \tparam MediatedInterface Model of a mediated interface.
       }
    */        
    template<class MediatedInterface>
    class T_Mediated_interface_serialized
    {

    public:

      typedef T_Mediated_interface_serialized<MediatedInterface> Self;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the mediated interface to be serialized.
      const MediatedInterface* m_interface;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing the mediated interface to be serialized.
      inline T_Mediated_interface_serialized(const MediatedInterface& interface);
                  
      //! @}
      //! \name Serialization
      //! @{
      
    public:
      
      friend class access;
      
      //! Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load a serialized data structure.
      //! \details Cannot be used !
      template<class Archive> void load(Archive& ar, const unsigned version);
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();
      
      //! @}       
            
    };// end class T_Mediated_interface_serialized
        
    /**
       \addPackageComponent{Molecular_interface_data_structures,
     
       \class T_Tricolor_interface_serialized

       \brief Serialization of a tricolor interface.

       \tparam TricolorInterface Model of a tricolor interface.
       }
    */                
    template<class TricolorInterface>
    class T_Tricolor_interface_serialized
    {

    public:

      typedef T_Tricolor_interface_serialized<TricolorInterface> Self;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the tricolor interface to be serialized.
      const TricolorInterface* m_interface;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing the tricolor interface to be serialized.
      inline T_Tricolor_interface_serialized(const TricolorInterface& interface);
                  
      //! @}
      //! \name Serialization
      //! @{
      
    public:
      
      friend class access;
      
      //! Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load a serialized data structure.
      //! \details Cannot be used !
      template<class Archive> void load(Archive& ar, const unsigned version);
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();
      
      //! @}       
            
    };// end class T_Tricolor_interface_serialized

    //Implementation

    template <class MolecularInterface>
    struct T_Molecular_interface_connected_component_serialized<MolecularInterface>::
      Contact_serialized
    {

    private:

      const Contact& m_contact;

    public:

      Contact_serialized(const Contact& contact)
	: m_contact(contact)
      {
      }

    public:
      
      friend class access;

      template<class Archive>
      void save(Archive& ar, const unsigned version)const
      {
	ar << boost::serialization::make_nvp("particle_1", *this->m_contact.get<0>());
	ar << boost::serialization::make_nvp("particle_2", *this->m_contact.get<1>());
      }
    
      template<class Archive>
      void load(Archive& ar, const unsigned version)
      {
	ar >> boost::serialization::make_nvp("particle_1", *this->m_contact.get<0>());
	ar >> boost::serialization::make_nvp("particle_2", *this->m_contact.get<1>());
      }   
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };

    template <class MolecularInterface>
    struct T_Molecular_interface_connected_component_serialized<MolecularInterface>::
      Contact_order_3_serialized
    {

    private:

      const Contact_order_3& m_contact_order_3;

    public:

      Contact_order_3_serialized(const Contact_order_3& contact_order_3)
	: m_contact_order_3(contact_order_3)
      {
      }

    public: 
      
      friend class access;

      template<class Archive>
      void save(Archive& ar, const unsigned version)const
      {
	ar << boost::serialization::make_nvp("particle_1", *this->m_contact_order_3.get<0>());
	ar << boost::serialization::make_nvp("particle_2", *this->m_contact_order_3.get<1>());
	ar << boost::serialization::make_nvp("particle_3", *this->m_contact_order_3.get<2>());
      }
    
      template<class Archive>
      void load(Archive& ar, const unsigned version)
      {
	ar >> boost::serialization::make_nvp("particle_1", *this->m_contact_order_3.get<0>());
	ar >> boost::serialization::make_nvp("particle_2", *this->m_contact_order_3.get<1>());
	ar >> boost::serialization::make_nvp("particle_3", *this->m_contact_order_3.get<2>());
      }   
            
      //! Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };
            
    template <class MolecularInterface>
    T_Molecular_interface_connected_component_serialized<MolecularInterface>::
    T_Molecular_interface_connected_component_serialized
    (const MolecularInterface& interface)
      : Base()
    {
    }

    template <class MolecularInterface>
    template<class Archive>
    void
    T_Molecular_interface_connected_component_serialized<MolecularInterface>::
    save(Archive& ar, const unsigned version)const
    {      
      std::list<Particle_handle> particles;
      for(typename Base::Particles_iterator 
	    it = this->particles_begin(); it != this->particles_end(); it++)
	particles.push_back(**it);
      ar << boost::serialization::make_nvp("particles", particles);

      std::list<boost::tuple<const Particle_handle&, const Particle_handle&> > contacts;
      for(typename Base::Contacts_iterator 
	    it = this->contacts_begin(); it != this->contacts_end(); it++)
	contacts.push_back(boost::make_tuple(*(*it).get<0>(), *(*it).get<1>());
			   ar << boost::serialization::make_nvp("contacts", contacts);

			   std::list<boost::tuple<const Particle_handle&, const Particle_handle&, const Particle_handle&> > frontier;
			   for(typename Base::Frontier_iterator 
				 it = this->frontier_begin(); it != this->frontier_end(); it++)
			     frontier.push_back(boost::make_tuple(*(*it).get<0>(), *(*it).get<1>(), *(*it).get<2>());
						ar << boost::serialization::make_nvp("frontier", frontier);
						}
    
			   template <class MolecularInterface>
			       template<class Archive>
			       void
			       T_Molecular_interface_connected_component_serialized<MolecularInterface>::
			       load(Archive& ar, const unsigned version)
			       {
				 std::list<Particle_handle&> particles;
				 ar >> boost::serialization::make_nvp("particles", particles);

				 std::list<boost::tuple<Particle_handle&, Particle_handle&> > contacts;
				 ar >> boost::serialization::make_nvp("contacts", contacts);

				 std::list<boost::tuple<Particle_handle&, Particle_handle&, Particle_handle&> > frontier;
				 ar >> boost::serialization::make_nvp("frontier", frontier);
			       }    

			   template <class MolecularInterface>
			   T_Molecular_interface_serialized<MolecularInterface>::
			   T_Molecular_interface_serialized
			   (const MolecularInterface& interface)
			   : m_interface(&interface)
			   {
			   }
          
			   template <class MolecularInterface>
			   template<class Archive>
			   void
			   T_Molecular_interface_serialized<MolecularInterface>::
			   save(Archive& ar, const unsigned version)const
			   {	
			     unsigned n = this->m_interface->get_number_of_connected_components();
			     ar << boost::serialization::make_nvp("number_of_connected_components", n);	
			     if(!this->m_interface->is_empty())
			       {
				 for(typename MolecularInterface::Connected_components_iterator
				       it = this->m_interface->connected_components_begin(); 
				     it != this->m_interface->connected_components_end(); it++)
				   {
				     Molecular_interface_connected_component_serialized ccs(*it);
				     ar << boost::serialization::make_nvp("connected_component", ccs);	
				   }
			       }
			   }
    
			   template <class MolecularInterface>
			   template<class Archive>
			   void
			   T_Molecular_interface_serialized<MolecularInterface>::
			   load(Archive& ar, const unsigned version)
			   {
			     unsigned n;
			     std::vector<Molecular_interface_connected_component_serialized*> ccs;
			     ar >> boost::serialization::make_nvp("number_of_connected_components", n);	
			     for(unsigned i = 0; i < n; i++)
			       {
				 ccs.push_back = new Molecular_interface_connected_component_serialized(*it);
				 ar >> boost::serialization::make_nvp("connected_component", ccs);	
			       }
			     for(typename MolecularInterface::Connected_components_iterator
				   it = this->m_interface->connected_components_begin(); 
				 it != this->m_interface->connected_components_end(); it++)
			       }
  

			   template <class BicolorInterface>
			   T_Bicolor_interface_serialized<BicolorInterface>::
			   T_Bicolor_interface_serialized(const BicolorInterface& interface)
			   : m_interface(&interface)
			   {
			   }
              
			   template <class BicolorInterface>
			   template<class Archive>
			   void
			   T_Bicolor_interface_serialized<BicolorInterface>::
			   save(Archive& ar, const unsigned version)const
			   {
			     std::string str = 
			       BicolorInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner()) + 
			       BicolorInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("Interface_label", str);
      
			     unsigned n = this->m_interface->get_number_of_particles();
			     ar & boost::serialization::make_nvp("number_of_particles", n);
			     str = BicolorInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("first_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_first_partner", n);
			     str = BicolorInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("second_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_second_partner", n);
    
			     n = this->m_interface->get_number_of_contacts();
			     ar & boost::serialization::make_nvp("number_of_contacts", n);
            
			     n = this->m_interface->get_size_of_frontier();
			     ar & boost::serialization::make_nvp("size_of_frontier", n);
			   }
    
			   template <class BicolorInterface>
			   template<class Archive>
			   void
			   T_Bicolor_interface_serialized<BicolorInterface>::
			   load(Archive& ar, const unsigned version)
			   {
			     assert(false); 
			   }
    
			   template <class MediatedInterface>
			   T_Mediated_interface_serialized<MediatedInterface>::
			   T_Mediated_interface_serialized(const MediatedInterface& interface)
			   : m_interface(&interface)
			   {      
			   }
    
			   template <class MediatedInterface>
			   template<class Archive>
			   void
			   T_Mediated_interface_serialized<MediatedInterface>::
			   save(Archive& ar, const unsigned version)const
			   {
			     std::string str = 
			       MediatedInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner()) + 
			       MediatedInterface::Mediator_labels_traits::to_string(this->m_interface->get_mediator()) + "-" +
			       MediatedInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner()) + 
			       MediatedInterface::Mediator_labels_traits::to_string(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("Interface_label", str);
      
			     unsigned n = this->m_interface->get_number_of_particles();
			     ar & boost::serialization::make_nvp("number_of_particles", n);    
			     str = MediatedInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("first_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_first_partner", n);
			     str = MediatedInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("second_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_second_partner", n);
			     str = MediatedInterface::Mediator_labels_traits::to_string(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("mediator", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_particles_of_mediator", n);
            
			     n = this->m_interface->get_number_of_contacts();
			     ar & boost::serialization::make_nvp("number_of_contacts", n);
			     n = this->m_interface->get_number_of_contacts(this->m_interface->get_first_partner(),
									   this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_mediated_contacts_with_first_partner", n);
			     n = this->m_interface->get_number_of_contacts(this->m_interface->get_second_partner(),
									   this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_mediated_contacts_with_second_partner", n);
            
			     n = this->m_interface->get_size_of_frontier();
			     ar & boost::serialization::make_nvp("size_of_frontier", n);
			   }
    
			   template <class MediatedInterface>
			   template<class Archive>
			   void
			   T_Mediated_interface_serialized<MediatedInterface>::
			   load(Archive& ar, const unsigned version)
			   {
			     assert(false); 
			   }
    
			   template <class TricolorInterface>
			   T_Tricolor_interface_serialized<TricolorInterface>::
			   T_Tricolor_interface_serialized(const TricolorInterface& interface)
			   : m_interface(&interface)
			   {      
			   }
    
			   template <class TricolorInterface>
			   template<class Archive>
			   void
			   T_Tricolor_interface_serialized<TricolorInterface>::
			   save(Archive& ar, const unsigned version)const
			   {
			     std::string str = 
			       TricolorInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner()) + 
			       TricolorInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner()) + 
			       TricolorInterface::Mediator_labels_traits::to_string(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("Interface_label", str);
      
			     unsigned n = this->m_interface->get_number_of_particles();
			     ar & boost::serialization::make_nvp("number_of_particles", n);    
			     str = TricolorInterface::Partner_labels_traits::to_string(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("first_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_first_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_first_partner", n);
			     str = TricolorInterface::Partner_labels_traits::to_string(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("second_partner", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("number_of_particles_of_second_partner", n);
			     str = TricolorInterface::Mediator_labels_traits::to_string(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("mediator", str);
			     n = this->m_interface->get_number_of_particles(this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_particles_of_mediator", n);
            
			     n = this->m_interface->get_number_of_contacts();
			     ar & boost::serialization::make_nvp("number_of_contacts", n);
			     n = this->m_interface->get_number_of_contacts(this->m_interface->get_first_partner(), 
									   this->m_interface->get_second_partner());
			     ar & boost::serialization::make_nvp("number_of_bicolor_contacts", n);
			     n = this->m_interface->get_number_of_contacts(this->m_interface->get_first_partner(), 
									   this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_mediated_contacts_with_first_partner", n);
			     n = this->m_interface->get_number_of_contacts(this->m_interface->get_second_partner(),
									   this->m_interface->get_mediator());
			     ar & boost::serialization::make_nvp("number_of_mediated_contacts_with_second_partner", n);
            
			     n = this->m_interface->get_size_of_frontier();
			     ar & boost::serialization::make_nvp("size_of_frontier", n);
			   }
    
			   template <class TricolorInterface>
			   template<class Archive>
			   void
			   T_Tricolor_interface_serialized<TricolorInterface>::
			   load(Archive& ar, const unsigned version)
			   {
			     assert(false); 
			   }
    
			   };//end namespace CSB

#endif
