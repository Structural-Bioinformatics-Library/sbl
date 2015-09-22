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
#ifndef _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURE_BASE_HPP_
#define _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURE_BASE_HPP_

/**
   \file Molecular_interface_data_structure_base.hpp
   \brief  Data structures encoding the interface between different systems of a molecular structure.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> : 

   \li SBL/CSB/Hierarchical_labels_forest.hpp

   \li SBL/CADS/Container_of_containers_iterator.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/iterator

   \li boost/graph
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

#ifndef _SBL_CADS_CONTAINER_OF_CONTAINERS_ITERATOR_HPP_
#include <SBL/CADS/Container_of_containers_iterator.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#include <SBL/CSB/Molecular_structure_traits.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class ParticleWithSystemLabelTraits, class MolecularModel> 
    class T_Molecular_interface_connected_component_data_structure;
    template <class MolecularInterfaceConnectedComponent> 
    class T_Molecular_interface_data_structure_base;
    
    /**
       \sbl_add_package_internal_class{Molecular_interfaces, 
       \class T_Molecular_interface_connected_component_data_structure

       \brief Container for interfaces edges of the alpha-complex that are connected and share the same interface.

       \details It is designed as a stl vector of edges of the alpha-complex.

       \tparam ParticleWithSystemLabelTraits Traits class defining a particle with its system's label.

       \tparam MolecularModel Geometric model of a molecular structure.

       }
    */
    template<class ParticleWithSystemLabelTraits, 
	     class MolecularModel =
	     CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits>
	     >
    class T_Molecular_interface_connected_component_data_structure : 
      protected std::vector<boost::tuple<typename MolecularModel::Particle_vertex_handle,
					 typename MolecularModel::Particle_vertex_handle> >
    {
      
    public:

      typedef T_Molecular_interface_connected_component_data_structure
      <ParticleWithSystemLabelTraits, MolecularModel>                    Self;

      typedef std::vector
      <boost::tuple<typename MolecularModel::Particle_vertex_handle,
		    typename MolecularModel::Particle_vertex_handle> >          Base;

      typedef CSB::T_Molecular_structure_traits
      <ParticleWithSystemLabelTraits,  MolecularModel>                   Molecular_structure_traits;

      template <class MolecularInterfaceConnectedComponent> 
      friend class T_Molecular_interface_data_structure_base;

      //! \internal
      //! \name Internal Public Types
      //! @{
      
    public:

      //! \internal
      //! \brief Type of the value of the container (Edge).
      typedef typename Base::value_type                                      value_type;

      //! \internal
      //! \brief Iterator over the edges.
      typedef typename Base::iterator                                        iterator;

      //! \internal
      //! \brief Const iterator over the edges.
      typedef typename Base::const_iterator                                  const_iterator;

      //! @}
      //! \name Public Types
      //! @{
      
    public:

      typedef typename Molecular_structure_traits::
      Particle_vertex_handle                                                        Particle_vertex_handle;

      typedef typename Molecular_structure_traits::
      Particle_vertex_handle_with_order                                                        Particle_vertex_handle_with_order;

      typedef boost::tuple<Particle_vertex_handle, Particle_vertex_handle>                               Contact;

      typedef boost::tuple<Particle_vertex_handle_with_order, Particle_vertex_handle_with_order>         Contact_with_order;

      typedef boost::tuple<Particle_vertex_handle, Particle_vertex_handle, Particle_vertex_handle>                     Contact_order_3;

      typedef boost::tuple<Particle_vertex_handle_with_order, Particle_vertex_handle_with_order, Particle_vertex_handle_with_order>                     Contact_order_3_with_order;
      
      //! Traits class providing the labels for the partners.
      typedef typename Molecular_structure_traits::
      Partner_labels_traits                                                    Partner_labels_traits;
      
      //! Traits class providing the labels for the mediators.
      typedef typename Molecular_structure_traits::
      Mediator_labels_traits                                                   Mediator_labels_traits;
      
      //! System's label associated to a partner.
      typedef typename Partner_labels_traits::Label                            Partner_label;
      
      //! System's label associated to a mediator.
      typedef typename Mediator_labels_traits::Label                           Mediator_label;
     
    private:

      //! Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
      class Have_labels;
      
    private:

      //! Forest representing the hierarchy of partners.
      typedef typename Molecular_structure_traits::Partner_labels_forest   Partner_labels_forest;
      
      //! Forest representing the hierarchy of mediators.
      typedef typename Molecular_structure_traits::Mediator_labels_forest  Mediator_labels_forest;

      //! @}
      //! \name Containers
      //! @{

    private:

      typedef std::set<Particle_vertex_handle_with_order>                           Particle_set;

      typedef std::set<Contact_with_order>                                   Contact_set;

      typedef std::vector<Particle_vertex_handle>                                   Particle_vector;

      typedef std::vector<std::pair<Contact_order_3, unsigned> >             Contact_order_3_vector;

      typedef std::multimap<Contact_order_3_with_order, Contact_with_order>  Contact_order_3_map;

      //! @}
      //! \name Iterator Types
      //! @{

    public:
           
      //! Iterator over the interface vertices in this connected component.
      typedef boost::indirect_iterator<typename Particle_set::const_iterator,
				       const Particle_vertex_handle>                 Particles_iterator; 
      
      //! Iterator over the interface edges of this connected component.
      typedef typename Base::const_iterator                                   Contacts_iterator;

      class Get_contact_order_3
      {
      public:
	typedef const Contact_order_3& result_type;
	inline result_type operator()(const std::pair<Contact_order_3, unsigned>& p)const
	{
	  return p.first;
	}
      };

      class Is_frontier
      {
      public:
	inline bool operator()(const std::pair<Contact_order_3, unsigned>& p)const
	{
	  return p.second == 1;
	}
      };

      class Is_not_frontier
      {
      public:
	inline bool operator()(const std::pair<Contact_order_3, unsigned>& p)const
	{
	  return p.second > 1;
	}
      };

      typedef boost::filter_iterator
      <Is_frontier, typename Contact_order_3_vector::const_iterator>           Contact_order_3_frontier_iterator;

      typedef boost::transform_iterator
      <Get_contact_order_3, Contact_order_3_frontier_iterator>                  Frontier_iterator; 


      typedef boost::filter_iterator
      <Is_not_frontier, typename Contact_order_3_vector::const_iterator>        Not_frontier_iterator; 
     
      //! Iterator over interface edges of this connected component having an ancestor of or equal given pair of labels. 
      typedef boost::filter_iterator
      <Have_labels, Contacts_iterator>                                         Contacts_of_label_iterator;  
     
      //! Iterator over interface vertices of this connected component having an ancestor of or equal given label.
      typedef boost::filter_iterator
      <Have_labels, Particles_iterator>                                        Particles_of_label_iterator;   

      //! @}
      //! \name Attributes
      //! @{

    private:
      
      //! The set of interface vertices.
      Particle_set         m_particles;

      Contact_set          m_contacts_on_frontier;

      //! The set of bording facets.
      Contact_order_3_vector   m_frontier;
      
      //! Forest of partners.
      Partner_labels_forest  m_pforest;
      
      //! Forest of mediators.
      Mediator_labels_forest m_mforest;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      //! Default constructor. Do not initialize anything.
      inline T_Molecular_interface_connected_component_data_structure(void);
      
      //! \brief Constructor used for bicolor and mediated interface connected components.
      //! \details It initializes the alpha-complex, store all
      //! interface edges in between [begin, end) and construct the
      //! set of interface vertices. Note that the set of bording
      //! facets cannot be constructed since there may be an ambiguity
      //! on the labels depending they are hierarchical or
      //! primitives. This constructor is used when the user does not
      //! want to precise if the interface is bicolor or mediated.
      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_connected_component_data_structure(InputIterator begin,
								      InputIterator end,
								      MolecularStructureClassifier& classifier);

      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_connected_component_data_structure(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
								      InputIterator begin, InputIterator end,
								      MolecularStructureClassifier& classifier);

      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_connected_component_data_structure(Partner_label partner_1, Partner_label partner_2,
								      InputIterator begin, InputIterator end,
								      MolecularStructureClassifier& classifier);
      
      //! @}
      //! \name Build
      //! @{
      
      // protected:

      //   template <class InputIterator>
      //   void add_particles(InputIterator begin, InputIterator end);

      //   template <class InputIterator>
      //   void add_contacts(InputIterator begin, InputIterator end);

      //   template <class InputIterator>
      //   void add_frontier(InputIterator begin, InputIterator end);
      
    private:

      inline Contact_order_3_with_order
      make_ordered_contact_order_3(Particle_vertex_handle_with_order p, Particle_vertex_handle_with_order q, Particle_vertex_handle_with_order r)const;

      inline Contact_order_3
      make_contact_order_3_from_contact(const Contact_order_3_with_order& contact_order_3, const Contact_with_order& contact)const;

      inline Contact_order_3
      make_contact_order_3_from_contacts(const Contact_with_order& contact_1, const Contact_with_order& contact_2)const;

      template <class InputIterator>
      inline void initialize_particles(InputIterator begin,  InputIterator end);

      template <class InputIterator, class MolecularStructureClassifier>
      inline void initialize(InputIterator begin, InputIterator end, MolecularStructureClassifier& classifier);    
      
      //! @}
      //! \name Particles
      //! @{
      
      //Accessors
      
    public:

      //! Access to the number of interface vertices of the connected component.
      inline unsigned get_number_of_particles(void)const;
      
      //! Access to the number of interface vertices with a label having partner as ancestor.
      inline unsigned get_number_of_particles(Partner_label partner)const;
      
      //! Access to the number of interface vertices with a label having mediator as ancestor.
      inline unsigned get_number_of_particles(Mediator_label mediator)const;

      inline bool is_at_interface(Particle_vertex_handle p)const;
      
    public:
      
      //! Check that the connected component is empty.
      inline bool is_empty(void)const;
      

      //Traversals

    public:
      
      //! Starts the set of interface vertices of this connected component.
      inline Particles_iterator particles_begin(void)const;
      
      //! Terminates the set of interface vertices of this connected component.
      inline Particles_iterator particles_end(void)const;
      
      //! Starts the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_begin(Partner_label partner)const;
      
      //! Starts the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_begin(Mediator_label mediator)const;
      
      //! Terminates the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_end(Partner_label partner)const;
      
      //! Terminates the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_end(Mediator_label mediator)const;
      
      //! @}
      //! \name Contacts
      //! @{

      //Accessors

    public:
      
      //! Access to the number of interface edges in the connected component.
      inline unsigned get_number_of_contacts(void)const;
      
      //! Access to the number of bicolor edges with labels having the input labels as ancestors.
      inline unsigned get_number_of_contacts(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Access to the number of mediated edges with labels having the input labels as ancestors.
      inline unsigned get_number_of_contacts(Partner_label partner, Mediator_label mediator)const;
      
      inline bool is_at_frontier(Contact c)const;

      //Traversals

    public:
      
      //! Starts the set of alpha-complex edges in the connected component.
      inline Contacts_iterator begin(void)const;
      
      //! Terminates the set of alpha-complex edges in the connected component.
      inline Contacts_iterator end(void)const;
      
      //! Starts the set of alpha-complex edges in the connected component.
      inline Contacts_iterator contacts_begin(void)const;
      
      //! Terminates the set of alpha-complex edges in the connected component.
      inline Contacts_iterator contacts_end(void)const;
      
      //! Starts the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_begin(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Starts the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_begin(Partner_label partner, Mediator_label mediator)const;
      
      //! Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_end(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_end(Partner_label partner, Mediator_label mediator)const;
      
      //! @}
      //! \name Contacts Order 3 
      //! @{

      //Accessors
      
    public:
      
      //! Access to the number of bording facets in the connected component.
      inline unsigned get_size_of_frontier(void)const;

      inline unsigned get_number_of_contacts_order_3(void)const;

      inline unsigned get_number_of_contact_adjacencies(void)const;

      //Traversals
      
    public:
            
      //! Starts the set of bording facets of this connected component.
      inline Not_frontier_iterator not_frontier_begin(void)const;
      
      //! Terminates the set of bording facets of this connected component.
      inline Not_frontier_iterator not_frontier_end(void)const;
            
      //! Starts the set of bording facets of this connected component.
      inline Frontier_iterator frontier_begin(void)const;
      
      //! Terminates the set of bording facets of this connected component.
      inline Frontier_iterator frontier_end(void)const;
      
      //! @}     
            
    };

    /**
       \sbl_add_package_internal_class{Molecular_interfaces,
       \class T_Molecular_interface_data_structure_base

       \brief Container for Molecular interface connected components that share the same interface.

       \details It is designed as a stl vector of T_Molecular_interface_connected_component_data_structure.

       \tparam MolecularInterfaceConnectedComponent Model of a connected component of a molecular interface.

       }
    */
    template<class MolecularInterfaceConnectedComponent>
    class T_Molecular_interface_data_structure_base: 
      protected std::vector<MolecularInterfaceConnectedComponent>
    {

    public:

      typedef T_Molecular_interface_data_structure_base
      <MolecularInterfaceConnectedComponent>                                 Self;

      typedef std::vector<MolecularInterfaceConnectedComponent>              Base;

      //! Alias for the template parameter
      typedef MolecularInterfaceConnectedComponent                           Connected_component;

      typedef typename Connected_component::Molecular_structure_traits       Molecular_structure_traits;

      typedef typename Connected_component::Contact                          Contact;


      typedef typename Connected_component::Particle_vertex_handle                         Particle_vertex_handle;

      //! @}
      //! \name Labels Types
      //! @{
      
    public: 

      //! Traits class providing the labels for the partners.
      typedef typename MolecularInterfaceConnectedComponent::Partner_labels_traits  Partner_labels_traits;
      
      //! Traits class providing the labels for the mediators
      typedef typename MolecularInterfaceConnectedComponent::Mediator_labels_traits Mediator_labels_traits;

      //! System's label associated to a partner.
      typedef typename MolecularInterfaceConnectedComponent::Partner_label        Partner_label;
      
      //! System's label associated to a mediator.
      typedef typename MolecularInterfaceConnectedComponent::Mediator_label       Mediator_label;

    private:
     
      //! Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
      typedef typename MolecularInterfaceConnectedComponent::Have_labels          Have_labels;

      class Get_frontier;

      typedef typename MolecularInterfaceConnectedComponent::Particle_set Particle_set;
    
      typedef typename MolecularInterfaceConnectedComponent::Contact_order_3_vector Contact_order_3_vector;

      //! @}
      //! \name Iterator types
      //! @{
      
    public: 
     
      //! Iterator over the list of connected components.
      typedef typename Base::const_iterator                                  Connected_components_iterator;

      //! Iterator over the interface edges in all connected components.
      typedef CADS::T_Container_of_containers_const_iterator
      <Connected_components_iterator>                                         Contacts_iterator;
          
      // Frontier_cc_iterator iterates over a container of frontiers
      // What I need is to iterator over the begin, end of Frontiers and Not_frontiers

      //! Iterator over the interface facets bording all connected components.
      typedef boost::transform_iterator<Get_frontier,
					Connected_components_iterator>        Frontier_cc_iterator;

      //! Iterator over the border facets in all connected components.
      typedef CADS::T_Container_of_containers_const_iterator
      <Frontier_cc_iterator>                                                  Contact_order_3_iterator;

      typedef typename MolecularInterfaceConnectedComponent::Is_frontier         Is_frontier;

      typedef typename MolecularInterfaceConnectedComponent::Is_not_frontier     Is_not_frontier;

      typedef typename MolecularInterfaceConnectedComponent::Get_contact_order_3 Get_contact_order_3;

      typedef boost::filter_iterator
      <typename MolecularInterfaceConnectedComponent::Is_frontier, 
       Contact_order_3_iterator>                                               Contact_order_3_frontier_iterator;

      typedef boost::filter_iterator
      <typename MolecularInterfaceConnectedComponent::Is_not_frontier, 
       Contact_order_3_iterator>                                               Not_frontier_iterator;

      typedef boost::transform_iterator
      <typename MolecularInterfaceConnectedComponent::Get_contact_order_3, 
       Contact_order_3_frontier_iterator>                                        Frontier_iterator; 

      typedef typename MolecularInterfaceConnectedComponent::Particles_iterator Particles_iterator;
     
      //! Iterator over the vertices in all connected components with a label having as ancestor a given label.
      typedef boost::filter_iterator<Have_labels, Particles_iterator>           Particles_of_label_iterator;
     
      //! Iterator over the edges in all connected components with labels having as ancestors the given labels.
      typedef boost::filter_iterator<Have_labels, Contacts_iterator>   Contacts_of_label_iterator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Particle_set       m_particles;
          
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      //! Default constructor. Do not initialize anything.
      inline T_Molecular_interface_data_structure_base(void);
      
      //! \brief Constructor used for bicolor and mediated interface.
      //! \details It initializes the alpha-complex, store all
      //! interface edges in between [begin, end) and construct the
      //! set of interface vertices. Note that the set of bording
      //! facets cannot be constructed since there may be an ambiguity
      //! on the labels depending they are hierarchical or
      //! primitives. This constructor is used when the user does not
      //! want to precise if the interface is bicolor or mediated.
      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_data_structure_base(InputIterator begin,
						       InputIterator end,
						       MolecularStructureClassifier& classifier);

      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2,
						       InputIterator begin,
						       InputIterator end,
						       MolecularStructureClassifier& classifier);

      template <class InputIterator, class MolecularStructureClassifier>
      inline T_Molecular_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
						       InputIterator begin,
						       InputIterator end,
						       MolecularStructureClassifier& classifier);
      
      //! @}
      //! \name Build
      //! @{
      
    private:

      template <class InputIterator>
      inline void initialize_particles(InputIterator begin,  InputIterator end);
    
      template <class InputIterator, class MolecularStructureClassifier>
      inline void initialize(InputIterator begin, InputIterator end, MolecularStructureClassifier& classifier);  

      //! @}
      //! \name Connected Components
      //! @{
      
      //Accessors
      
    public:
      
      //! Access to the number of connected components.
      inline unsigned get_number_of_connected_components(void)const;

      //Traversals
      
    public:
      
      //! Starts the set of connected components of this interface.
      inline Connected_components_iterator connected_components_begin(void)const;
      
      //! Terminates the set of connected components of this interface.
      inline Connected_components_iterator connected_components_end(void)const;
      
      //! @}
      //! \name Particles
      //! @{
      
      //Accessors
      
    public:
      
      //! \brief Access to the sum of number of vertices of the connected components.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_particles .
      inline unsigned get_number_of_particles(void)const;
      
      //! \brief Access to the sum of number of vertices of the connected components with a label having partner as ancestor.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_particles .
      inline unsigned get_number_of_particles(Partner_label partner)const;
      
      //! \brief Access to the sum of number of vertices of the connected components with a label having mediator as ancestor.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_particles .
      inline unsigned get_number_of_particles(Mediator_label mediator)const;

      inline bool is_at_interface(Particle_vertex_handle p)const;
      
      //Queries
      
    public:
      
      //! Check that there is no connected component in this interface.
      inline bool is_empty(void)const;

      //Traversals
      
    public:
      
      //! Starts the set of interface vertices in this interface.
      inline Particles_iterator particles_begin(void)const;
      
      //! Terminates the set of interface vertices in this interface.
      inline Particles_iterator particles_end(void)const;
      
      //! Starts the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_begin(Partner_label partner)const;
      
      //! Starts the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_begin(Mediator_label mediator)const;
      
      //! Terminates the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_end(Partner_label partner)const;
      
      //! Terminates the set of interface vertices with label having the input label as ancestor.
      inline Particles_of_label_iterator particles_end(Mediator_label mediator)const;
      
      //! @}
      //! \name Contacts
      //! @{

      //Accessors

    public:
      
      //! \brief Access to the sum of number of edges  of the connected components.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_contacts .
      inline unsigned get_number_of_contacts(void)const;
      
      //! \brief Access to the sum of number of edges  of the connected components with labels having the input labels as ancestor.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_contacts .
      inline unsigned get_number_of_contacts(Partner_label partner_1, Partner_label partner_2)const;
      
      //! \brief Access to the sum of number of edges  of the connected components with labels having the input labels as ancestor.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_contacts .
      inline unsigned get_number_of_contacts(Partner_label partner, Mediator_label mediator)const; 
      
      inline bool is_at_frontier(Contact c)const;

      //Traversals
      
    public:
      
      //! Starts the set of alpha-complex edges in this interface.
      inline Contacts_iterator contacts_begin(void)const;
      
      //! Terminates the set of alpha-complex edges in this interface.
      inline Contacts_iterator contacts_end(void)const;
      
      //! Starts the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_begin(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Starts the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_begin(Partner_label partner, Mediator_label mediator)const;
      
      //! Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_end(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
      inline Contacts_of_label_iterator contacts_end(Partner_label partner, Mediator_label mediator)const;
      
      //! @}
      //! \name Contacts order 3
      //! @{

      //Accessors

    public:    
      
      //! \brief Access to the sum of number of bording facets of the connected components.
      //! \details See CSB::T_Molecular_interface_connected_component_data_structure::get_number_of_facets .
      inline unsigned get_size_of_frontier(void)const;

      inline unsigned get_number_of_contacts_order_3(void)const;

      inline unsigned get_number_of_contact_adjacencies(void)const;

      //Traversals
      
    public:      
      
      //! Starts the set of bording facets in this interface.
      inline Not_frontier_iterator not_frontier_begin(void)const;
      
      //! Terminates the set of bording facets in this interface.
      inline Not_frontier_iterator not_frontier_end(void)const;
      
      //! Starts the set of bording facets in this interface.
      inline Frontier_iterator frontier_begin(void)const;
      
      //! Terminates the set of bording facets in this interface.
      inline Frontier_iterator frontier_end(void)const;
            
      //! @}
      
    };//end class T_Molecular_interface_data_structure_base
    
    //Implementation
    
    //! \brief Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    class 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Have_labels
    {
      
      //! \name Attributes
      //! @{
      
    private:
      
      //! First partner of edge or partner of vertex.
      Partner_label  m_partner_1;
      
      //! Second partner of edge.
      Partner_label  m_partner_2;
      
      //! Mediator of edge or of vertex.
      Mediator_label m_mediator;
      
      //! Tag for the use of the predicate (edge or vertex).
      bool           m_is_contact;
      
      //! \brief Check that the mediator was set.
      //! \details For a vertex, it means that the vertex is in a mediator. For an edge, it means that the edge is in a mediated interface.
      bool           m_is_mediated;
      
      //! Pointer to the connected component containing the vertices or edges.
      const T_Molecular_interface_connected_component_data_structure
      <ParticleWithSystemLabelTraits, MolecularModel>* m_cc_ptr;     
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      //! Constructor for vertices in a partner.
      Have_labels(const T_Molecular_interface_connected_component_data_structure
		  <ParticleWithSystemLabelTraits, MolecularModel>& cc, 
		  Partner_label partner)
	: m_partner_1(partner), m_partner_2(), m_mediator(), m_is_contact(false), m_is_mediated(false), m_cc_ptr(&cc)
      {
      }
      
      //! Constructor for vertices in a mediator.
      Have_labels(const T_Molecular_interface_connected_component_data_structure
		  <ParticleWithSystemLabelTraits, MolecularModel>& cc, 
		  Mediator_label mediator)
	: m_partner_1(), m_partner_2(), m_mediator(mediator), m_is_contact(false), m_is_mediated(true), m_cc_ptr(&cc)
      {
      }
      
      //! Constructor for edges in a bicolor interface.
      Have_labels(const T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>& cc, 
		  Partner_label partner_1, Partner_label partner_2)
	: m_partner_1(partner_1), m_partner_2(partner_2), m_mediator(), 
	  m_is_contact(true), m_is_mediated(false), m_cc_ptr(&cc) 
      {
      }
      
      //! Constructor for edges in a mediated interface.
      Have_labels(const T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>& cc, 
		  Partner_label partner, Mediator_label mediator)
	: m_partner_1(partner), m_partner_2(), m_mediator(mediator), 
	  m_is_contact(true), m_is_mediated(true), m_cc_ptr(&cc)
      {
      }
      
      //! @}
      //! \name Functors
      //! @{
      
    public:
      
      //! \brief Check that the input vertex has a label that has as ancestor or equal the initialized label.
      //! \pre The predicate was initialized for vertices.
      bool operator()(Particle_vertex_handle p)const
      {
	assert(!this->m_is_contact);      
	if(this->m_is_mediated)
	  return p->get_particle().is_mediator() &&
	    (p->get_particle().get_mediator_label() == this->m_mediator ||
	     this->m_cc_ptr->m_mforest.is_ancestor(this->m_mediator, p->get_particle().get_mediator_label()));
	else
	  return p->get_particle().is_partner() &&
	    (p->get_particle().get_partner_label() == this->m_partner_1 ||
	     this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_1, p->get_particle().get_partner_label()));
      }
      
      //! \brief Check that the inputedge has labels that have as ancestor or equal the initialized labels.
      //! \pre The predicate was initialized for edges.
      bool operator()(const Contact& contact)const
      {
	assert(this->m_is_contact);

	Particle_vertex_handle p = boost::get<0>(contact);
	Particle_vertex_handle q = boost::get<1>(contact);

	bool is_mediated = this->m_is_mediated && (p->get_particle().is_mediator() || q->get_particle().is_mediator());
	bool is_partner  = !this->m_is_mediated && p->get_particle().is_partner() && q->get_particle().is_partner();

	if(!is_mediated && !is_partner)
	  return false;

	if(is_mediated)
	  {
	    bool p_is_mediator_descendant = 
	      p->get_particle().is_mediator() &&
	      (p->get_particle().get_mediator_label() == this->m_mediator ||
	       this->m_cc_ptr->m_mforest.is_ancestor(this->m_mediator, p->get_particle().get_mediator_label()));

	    bool q_is_partner_descendant_of_1 = 
	      q->get_particle().is_partner() &&
	      (q->get_particle().get_partner_label() == this->m_partner_1 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_1, q->get_particle().get_partner_label()));

	    bool q_is_mediator_descendant = 
	      q->get_particle().is_mediator() &&
	      (q->get_particle().get_mediator_label() == this->m_mediator ||
	       this->m_cc_ptr->m_mforest.is_ancestor(this->m_mediator, q->get_particle().get_mediator_label()));
	  
	    bool p_is_partner_descendant_of_1 = 
	      p->get_particle().is_partner() &&
	      (p->get_particle().get_partner_label() == this->m_partner_1 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_1, p->get_particle().get_partner_label()));

	    return 
	      (p_is_mediator_descendant && q_is_partner_descendant_of_1) || 
	      (q_is_mediator_descendant && p_is_partner_descendant_of_1);
	  }
	else
	  {
	  
	    bool p_is_partner_descendant_of_1 = 
	      p->get_particle().is_partner() &&
	      (p->get_particle().get_partner_label() == this->m_partner_1 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_1, p->get_particle().get_partner_label()));

	    bool p_is_partner_descendant_of_2 = 
	      p->get_particle().is_partner() &&
	      (p->get_particle().get_partner_label() == this->m_partner_2 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_2, p->get_particle().get_partner_label()));
	  
	    bool q_is_partner_descendant_of_1 = 
	      q->get_particle().is_partner() &&
	      (q->get_particle().get_partner_label() == this->m_partner_1 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_1, q->get_particle().get_partner_label()));

	    bool q_is_partner_descendant_of_2 = 
	      q->get_particle().is_partner() &&
	      (q->get_particle().get_partner_label() == this->m_partner_2 ||
	       this->m_cc_ptr->m_pforest.is_ancestor(this->m_partner_2, q->get_particle().get_partner_label()));

	    return 
	      (p_is_partner_descendant_of_1 && q_is_partner_descendant_of_2) || 
	      (p_is_partner_descendant_of_2 && q_is_partner_descendant_of_1);

	  }

      }

      //! @}
      
    };//end class T_Molecular_interface_connected_component_data_structure::Have_labels

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    T_Molecular_interface_connected_component_data_structure(void)
    {
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    T_Molecular_interface_connected_component_data_structure(InputIterator begin,
							     InputIterator end,
							     MolecularStructureClassifier& classifier)
      : Base(begin, end)
    {
      this->initialize(begin, end, classifier);
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    T_Molecular_interface_connected_component_data_structure(Partner_label partner_1, Partner_label partner_2,
							     InputIterator begin,  InputIterator end,
							     MolecularStructureClassifier& classifier)
      : Base(begin, end)
    {
      this->initialize(begin, end, classifier);
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    T_Molecular_interface_connected_component_data_structure(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
							     InputIterator begin,  InputIterator end,
							     MolecularStructureClassifier& classifier)
      : Base(begin, end)
    {
      this->initialize(begin, end, classifier);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    template <class InputIterator>
    void
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    initialize_particles(InputIterator begin,  InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  this->m_particles.insert(boost::get<0>(*it));
	  this->m_particles.insert(boost::get<1>(*it));
	}
    }

    // template <class ParticleWithSystemLabelTraits, class MolecularModel>
    // template <class InputIterator>
    // void
    // T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    // add_particles(InputIterator begin, InputIterator end)
    // {
    //   for(InputIterator it = begin; it != end; it++)
    //     this->m_particles.insert(*it);
    // }

    // template <class ParticleWithSystemLabelTraits, class MolecularModel>
    // template <class InputIterator>
    // void
    // T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    // add_contacts(InputIterator begin, InputIterator end)
    // {
    //   for(InputIterator it = begin; it != end; it++)
    //     this->m_contacts.push_back(*this->m_particles.find(boost::get<0>(*it)),
    // 				 *this->m_particles.find(boost::get<1>(*it)));
    // }

    // template <class ParticleWithSystemLabelTraits, class MolecularModel>
    // template <class InputIterator>
    // void 
    // T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    // add_frontier(InputIterator begin, InputIterator end)
    // {
    //   for(InputIterator it = begin; it != end; it++)
    //     this->insert_contact_order_3(*this->m_particles.find(boost::get<0>(*it)),
    // 				   *this->m_particles.find(boost::get<1>(*it)),
    // 				   *this->m_particles.find(boost::get<2>(*it)));
    // }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contact_order_3_with_order
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    make_ordered_contact_order_3(Particle_vertex_handle_with_order p, Particle_vertex_handle_with_order q, Particle_vertex_handle_with_order r)const
    {
      assert((p < q || q < p) && (p < r || r < p) && (q < r || r < q));
      Contact_order_3_with_order contact_order_3(p, q, r);
      if(boost::get<2>(contact_order_3) < boost::get<1>(contact_order_3))
	std::swap(boost::get<1>(contact_order_3), boost::get<2>(contact_order_3));
      if(boost::get<1>(contact_order_3) < boost::get<0>(contact_order_3))
	std::swap(boost::get<0>(contact_order_3), boost::get<1>(contact_order_3));
      if(boost::get<2>(contact_order_3) < boost::get<1>(contact_order_3))
	std::swap(boost::get<1>(contact_order_3), boost::get<2>(contact_order_3));
      assert(boost::get<0>(contact_order_3) < boost::get<1>(contact_order_3) && boost::get<1>(contact_order_3) < boost::get<2>(contact_order_3));
      return contact_order_3;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contact_order_3
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    make_contact_order_3_from_contact(const Contact_order_3_with_order& contact_order_3, const Contact_with_order& contact)const
    {
      assert(!(boost::get<0>(contact) == boost::get<1>(contact)));
      Contact_order_3 c;
      if(!(boost::get<0>(contact) == boost::get<0>(contact_order_3) || boost::get<1>(contact) == boost::get<0>(contact_order_3)))
	c = Contact_order_3(*boost::get<0>(contact), *boost::get<1>(contact), *boost::get<0>(contact_order_3));
      else if(!(boost::get<0>(contact) == boost::get<1>(contact_order_3) || boost::get<1>(contact) == boost::get<1>(contact_order_3)))
	c = Contact_order_3(*boost::get<0>(contact), *boost::get<1>(contact), *boost::get<1>(contact_order_3));
      else if(!(boost::get<0>(contact) == boost::get<2>(contact_order_3) || boost::get<1>(contact) == boost::get<2>(contact_order_3)))
	c = Contact_order_3(*boost::get<0>(contact), *boost::get<1>(contact), *boost::get<2>(contact_order_3));
      else
	assert(false);
      return c;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contact_order_3
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    make_contact_order_3_from_contacts(const Contact_with_order& contact_1, const Contact_with_order& contact_2)const
    {
      Contact_order_3 c;
      if(boost::get<0>(contact_1) == boost::get<0>(contact_2))
	{
	  assert(!(boost::get<1>(contact_1) == boost::get<0>(contact_1)) && !(boost::get<1>(contact_1) == boost::get<1>(contact_2)) && !(boost::get<0>(contact_1) == boost::get<1>(contact_2)));
	  c = Contact_order_3(*boost::get<1>(contact_1), *boost::get<0>(contact_1), *boost::get<1>(contact_2));
	}
      else if(boost::get<1>(contact_1) == boost::get<0>(contact_2))
	{
	  assert(!(boost::get<0>(contact_1) == boost::get<1>(contact_1)) && !(boost::get<0>(contact_1) == boost::get<1>(contact_2)) && !(boost::get<1>(contact_1) == boost::get<1>(contact_2)));
	  c = Contact_order_3(*boost::get<0>(contact_1), *boost::get<1>(contact_1), *boost::get<1>(contact_2));
	}
      else if(boost::get<0>(contact_1) == boost::get<1>(contact_2))
	{
	  assert(!(boost::get<1>(contact_1) == boost::get<0>(contact_1)) && !(boost::get<1>(contact_1) == boost::get<0>(contact_2)) && !(boost::get<0>(contact_1) == boost::get<0>(contact_2)));
	  c = Contact_order_3(*boost::get<1>(contact_1), *boost::get<0>(contact_1), *boost::get<0>(contact_2));
	}
      else if(boost::get<1>(contact_1) == boost::get<1>(contact_2))
	{
	  assert(!(boost::get<0>(contact_1) == boost::get<1>(contact_1)) && !(boost::get<0>(contact_1) == boost::get<0>(contact_2)) && !(boost::get<1>(contact_1) == boost::get<0>(contact_2)));
	  c = Contact_order_3(*boost::get<0>(contact_1), *boost::get<1>(contact_1), *boost::get<0>(contact_2));
	}
      else
	assert(false);
      return c;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    template <class InputIterator, class MolecularStructureClassifier>
    void
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    initialize(InputIterator begin,  InputIterator end, MolecularStructureClassifier& classifier)
    {
      this->initialize_particles(begin, end);

      Contact_order_3_map contacts_order_3;
      //1) We work with the dual for easy explanation (contact=Voronoi
      //face, contact_order_3=Voronoi edge). For each Voronoi face, take
      //all the edges bounding the Voronoi face and count them
      for(InputIterator it = begin; it != end; it++)
	{
	  assert(Particle_vertex_handle_with_order(boost::get<0>(*it)) < Particle_vertex_handle_with_order(boost::get<1>(*it)));
	  Particle_vector particles;
	  classifier.get_neighborhood(*it, std::back_inserter(particles));
	  for(unsigned i = 0; i < particles.size(); i++)
	    {
	      Contact_with_order cwo(boost::get<0>(*it), boost::get<1>(*it));
	      contacts_order_3.insert(std::make_pair(this->make_ordered_contact_order_3(boost::get<0>(*it), boost::get<1>(*it), particles[i]),
						     cwo));
	    }
	}
	
      //2) If a Voronoi edge appears only once, the corresponding
      //Voronoi face is bounding the frontier of the cc..  3) If it
      //appears twice, the Voronoi edge bounds two Voronoi faces that
      //we want to link. 4) If it appears more than twice, the Voronoi
      //edge bounds three Voronoi faces that we want to link
      for(typename Contact_order_3_map::const_iterator it = contacts_order_3.begin(); 
	  it != contacts_order_3.end(); it = contacts_order_3.upper_bound((*it).first))
	{
	  //look for the next contact around it
	  typename Contact_order_3_map::const_iterator jt = it;
	  while(jt != contacts_order_3.end() && !(it->first < jt->first) && (*it).second == (*jt).second)
	    jt++;
	  
	  //if no one, it is a frontier
	  if(jt == contacts_order_3.end() || (it->first < jt->first))
	    {
	      this->m_frontier.push_back(std::make_pair(this->make_contact_order_3_from_contact((*it).first, (*it).second),
							1));
	      this->m_contacts_on_frontier.insert((*it).second);
	      continue;
	    }
	  
	  //look for the next contact arount it and jt
	  typename Contact_order_3_map::const_iterator kt = jt;
	  while(kt != contacts_order_3.end() && !(it->first < kt->first) &&
		((*it).second == (*kt).second || (*jt).second == (*kt).second))
	    {
	      kt++;
	    }
	  
	  //if no one, there are two contacts incident 
	  if(kt == contacts_order_3.end() || (it->first < kt->first))
	    this->m_frontier.push_back(std::make_pair(this->make_contact_order_3_from_contacts((*it).second, (*jt).second),
						      2));
	  //otherwise, there are three of them
	  else
	    {
	      this->m_frontier.push_back(std::make_pair(this->make_contact_order_3_from_contacts((*it).second, (*jt).second),
							3));
	      this->m_frontier.push_back(std::make_pair(this->make_contact_order_3_from_contacts((*it).second, (*kt).second),
							3));
	      this->m_frontier.push_back(std::make_pair(this->make_contact_order_3_from_contacts((*jt).second, (*kt).second),
							3));
	    }
	}
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_particles(void)const
    {
      return this->m_particles.size(); 
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_particles(Partner_label partner)const
    {
      return std::distance(this->particles_begin(partner),
			   this->particles_end(partner)); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_particles(Mediator_label mediator)const
    {
      return std::distance(this->particles_begin(mediator),
			   this->particles_end(mediator)); 
    }
    
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    bool 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::is_at_interface(Particle_vertex_handle p)const
    {
      return this->m_particles.find(p) != this->m_particles.end(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    bool 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    is_empty(void)const
    {
      return Base::empty(); 
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    particles_begin(void)const
    {
      return Particles_iterator(this->m_particles.begin()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    particles_end(void) const
    {
      return Particles_iterator(this->m_particles.end()); 
    }    
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    particles_begin(Partner_label partner)const
    {
      return Particles_of_label_iterator(Have_labels(*this, partner), 
					 this->particles_begin(), 
					 this->particles_end());
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    particles_begin(Mediator_label mediator)const
    {
      return Particles_of_label_iterator(Have_labels(*this, mediator), 
					 this->particles_begin(), 
					 this->particles_end());      
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    particles_end(Partner_label partner)const
    {
      return Particles_of_label_iterator(Have_labels(*this, partner), 
					 this->particles_end(), 
					 this->particles_end());      
    }
         
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Particles_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>:: 
    particles_end(Mediator_label mediator)const
    {
      return Particles_of_label_iterator(Have_labels(*this, mediator),
					 this->particles_end(), 
					 this->particles_end());      
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_contacts(void)const
    {
      return this->size(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_contacts(Partner_label partner_1, Partner_label partner_2)const
    {
      return std::distance(this->contacts_begin(partner_1, partner_2),
			   this->contacts_end(partner_1, partner_2)); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_contacts(Partner_label partner, Mediator_label mediator)const
    {
      return std::distance(this->contacts_begin(partner, mediator),
			   this->contacts_end(partner, mediator)); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    bool
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    is_at_frontier(Contact c)const
    {
      Contact_with_order cwo(boost::get<0>(c), boost::get<1>(c));
      if(boost::get<1>(cwo) < boost::get<0>(cwo))
	std::swap(boost::get<0>(cwo), boost::get<1>(cwo));
      return this->m_contacts_on_frontier.find(cwo) != this->m_contacts_on_frontier.end(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    begin(void)const
    {
      return Base::begin(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    end(void)const
    {
      return Base::end(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_begin(void)const
    {
      return Base::begin(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_end(void)const
    {
      return Base::end(); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_begin(Partner_label partner_1, Partner_label partner_2)const
    {
      return Contacts_of_label_iterator(Have_labels(*this, partner_1, partner_2), this->contacts_begin(), this->contacts_end()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_begin(Partner_label partner, Mediator_label mediator)const
    {
      return Contacts_of_label_iterator(Have_labels(*this, partner, mediator), this->contacts_begin(), this->contacts_end()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_end(Partner_label partner_1, Partner_label partner_2)const
    {
      return Contacts_of_label_iterator(Have_labels(*this, partner_1, partner_2), this->contacts_end(), this->contacts_end()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Contacts_of_label_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    contacts_end(Partner_label partner, Mediator_label mediator)const
    {
      return Contacts_of_label_iterator(Have_labels(*this, partner, mediator), this->contacts_end(), this->contacts_end()); 
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_size_of_frontier(void)const
    {
      return std::distance(this->frontier_begin(), this->frontier_end()); 
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_contacts_order_3(void)const
    {
      return std::distance(this->not_frontier_begin(), this->not_frontier_end()); 
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    unsigned 
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    get_number_of_contact_adjacencies(void)const
    {
      unsigned n = 0;
      for(Not_frontier_iterator it = this->not_frontier_begin(); it != this->not_frontier_end(); it++)
	if(it->second == 2)
	  n += 1;
	else
	  n += 3;
      return n; 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Not_frontier_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    not_frontier_begin(void)const
    {
      return Not_frontier_iterator(this->m_frontier.begin(),
				   this->m_frontier.end()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Not_frontier_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    not_frontier_end(void)const
    {
      return Not_frontier_iterator(this->m_frontier.end(),
				   this->m_frontier.end()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Frontier_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    frontier_begin(void)const
    {
      return Frontier_iterator(Contact_order_3_frontier_iterator(Is_frontier(),
								 this->m_frontier.begin(),
								 this->m_frontier.end()),
			       Get_contact_order_3()); 
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModel>
    typename T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::Frontier_iterator
    T_Molecular_interface_connected_component_data_structure<ParticleWithSystemLabelTraits, MolecularModel>::
    frontier_end(void)const
    {
      return Frontier_iterator(Contact_order_3_frontier_iterator(Is_frontier(),
								 this->m_frontier.end(),
								 this->m_frontier.end()),
			       Get_contact_order_3()); 
    }

    template <class MolecularInterfaceConnectedComponent>
    class
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    Get_frontier
    {

      //Public Types

    public:

      typedef const typename MolecularInterfaceConnectedComponent::Contact_order_3_vector& result_type;

      //Functor

    public:

      result_type operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.m_frontier;
      }

    };//end class Get_frontier 
    
    template <class MolecularInterfaceConnectedComponent>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    T_Molecular_interface_data_structure_base(InputIterator begin,
					      InputIterator end,
					      MolecularStructureClassifier& classifier)
    {
      for(InputIterator it = begin; it != end; it++)
	this->push_back(MolecularInterfaceConnectedComponent
			((*it)->begin(), (*it)->end(), classifier));
      this->initialize(begin, end, classifier);
    }
    
    template <class MolecularInterfaceConnectedComponent>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    T_Molecular_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2,
					      InputIterator begin,  InputIterator end,
					      MolecularStructureClassifier& classifier)
    {
      for(InputIterator it = begin; it != end; it++)
	this->push_back(MolecularInterfaceConnectedComponent
			(partner_1, partner_2,
			 (*it)->begin(), (*it)->end(), classifier));
      this->initialize(begin, end, classifier);
    }
    
    template <class MolecularInterfaceConnectedComponent>
    template <class InputIterator, class MolecularStructureClassifier>
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    T_Molecular_interface_data_structure_base(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
					      InputIterator begin,  InputIterator end,
					      MolecularStructureClassifier& classifier)
    {

      for(InputIterator it = begin; it != end; it++)
	this->push_back(MolecularInterfaceConnectedComponent
			(partner_1, partner_2, mediator,
			 (*it)->begin(), (*it)->end(), classifier));
      this->initialize(begin, end, classifier);
    }

    template <class MolecularInterfaceConnectedComponent>
    template <class InputIterator>
    void
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    initialize_particles(InputIterator begin,  InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  this->m_particles.insert(boost::get<0>(*it));
	  this->m_particles.insert(boost::get<1>(*it));
	}
    }

    template <class MolecularInterfaceConnectedComponent>
    template <class InputIterator, class MolecularStructureClassifier>
    void
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    initialize(InputIterator begin,  InputIterator end, MolecularStructureClassifier& classifier)
    {
    
      for(InputIterator it = begin; it != end; it++)
	this->initialize_particles((*it)->begin(), (*it)->end());

    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_connected_components(void)const
    {
      return this->size(); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Connected_components_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    connected_components_begin(void)const
    {
      return this->begin(); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Connected_components_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    connected_components_end(void)const
    {
      return this->end(); 
    }

    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_particles(void)const
    {
      return this->m_particles.size();
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_particles(Partner_label partner)const
    {
      return std::distance(this->particles_begin(partner),
			   this->particles_end(partner)); 
    }
  
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_particles(Mediator_label mediator)const
    {
      return std::distance(this->particles_begin(mediator),
			   this->particles_end(mediator)); 
    }
    
    
    template <class MolecularInterfaceConnectedComponent>
    bool 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::is_at_interface(Particle_vertex_handle p)const
    {
      return this->m_particles.find(p) != this->m_particles.end(); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    bool 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    is_empty(void)const
    {
      return this->empty(); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    particles_begin(void)const
    {
      return Particles_iterator(this->m_particles.begin()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    particles_end(void) const
    {
      return Particles_iterator(this->m_particles.end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    particles_begin(Partner_label partner)const
    {
      assert(!this->empty());
      return Particles_of_label_iterator(Have_labels(*this->connected_components_begin(), partner), 
					 this->particles_begin(), 
					 this->particles_end());
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    particles_begin(Mediator_label mediator)const
    {
      assert(!this->empty());
      return Particles_of_label_iterator(Have_labels(*this->connected_components_begin(), mediator), 
					 this->particles_begin(), 
					 this->particles_end());      
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    particles_end(Partner_label partner)const
    {
      assert(!this->empty());
      return Particles_of_label_iterator(Have_labels(*this->connected_components_begin(), partner), 
					 this->particles_end(), 
					 this->particles_end());      
    }
         
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Particles_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>:: 
    particles_end(Mediator_label mediator)const
    {
      assert(!this->empty());
      return Particles_of_label_iterator(Have_labels(*this->connected_components_begin(), mediator), 
					 this->particles_end(), 
					 this->particles_end());      
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_contacts(void)const
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->size(); i++)
	n += (*this)[i].get_number_of_contacts();
      
      return n;
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_contacts(Partner_label partner_1, Partner_label partner_2)const
    {
      return std::distance(this->contacts_begin(partner_1, partner_2),
			   this->contacts_end(partner_1, partner_2)); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_contacts(Partner_label partner, Mediator_label mediator)const
    {
      return std::distance(this->contacts_begin(partner, mediator),
			   this->contacts_end(partner, mediator)); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    bool
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    is_at_frontier(Contact c)const
    {
      for(unsigned i = 0; i < this->size(); i++)
	if((*this)[i].is_at_frontier(c))
	  return true;
      return false;
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_begin(void)const
    {
      return Contacts_iterator(this->connected_components_begin(),
			       this->connected_components_end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_end(void)const
    {
      return Contacts_iterator(this->connected_components_end(),
			       this->connected_components_end());
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_begin(Partner_label partner_1, Partner_label partner_2)const
    {
      assert(!this->is_empty());
      return Contacts_of_label_iterator(Have_labels((*this)[0], partner_1, partner_2), 
					this->contacts_begin(), 
					this->contacts_end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_begin(Partner_label partner, Mediator_label mediator)const
    {
      assert(!this->empty());
      return Contacts_of_label_iterator(Have_labels((*this)[0], partner, mediator), 
					this->contacts_begin(), 
					this->contacts_end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_end(Partner_label partner_1, Partner_label partner_2)const
    {
      assert(!this->empty());
      return Contacts_of_label_iterator(Have_labels((*this)[0], partner_1, partner_2), 
					this->contacts_end(), 
					this->contacts_end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Contacts_of_label_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    contacts_end(Partner_label partner, Mediator_label mediator)const
    {
      assert(!this->empty());
      return Contacts_of_label_iterator(Have_labels((*this)[0], partner, mediator),
					this->contacts_end(), 
					this->contacts_end()); 
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_size_of_frontier(void)const
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->size(); i++)
	n += (*this)[i].get_size_of_frontier();
      return n;
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_contacts_order_3(void)const
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->size(); i++)
	n += (*this)[i].get_number_of_contacts_order_3();
      return n;
    }
    
    template <class MolecularInterfaceConnectedComponent>
    unsigned 
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    get_number_of_contact_adjacencies(void)const
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->size(); i++)
	n += (*this)[i].get_number_of_contact_adjacencies();
      return n;
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Not_frontier_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    not_frontier_begin(void)const
    {
      return Not_frontier_iterator(Contact_order_3_iterator
				   (Frontier_cc_iterator(this->connected_components_begin(),
							 Get_frontier()),
				    Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier())),
				   Contact_order_3_iterator
				   (Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier()),
				    Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier())));
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Not_frontier_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    not_frontier_end(void)const
    {
      return Not_frontier_iterator(Contact_order_3_iterator
				   (Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier()),
				    Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier())),
				   Contact_order_3_iterator
				   (Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier()),
				    Frontier_cc_iterator(this->connected_components_end(),
							 Get_frontier())));
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Frontier_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    frontier_begin(void)const
    {
      return Frontier_iterator(Contact_order_3_frontier_iterator
			       (Is_frontier(),
				Contact_order_3_iterator
				(Frontier_cc_iterator(this->connected_components_begin(),
						      Get_frontier()),
				 Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier())),
				Contact_order_3_iterator
				(Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier()),
				 Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier()))), Get_contact_order_3());
    }
    
    template <class MolecularInterfaceConnectedComponent>
    typename T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::Frontier_iterator
    T_Molecular_interface_data_structure_base<MolecularInterfaceConnectedComponent>::
    frontier_end(void)const
    {
      return Frontier_iterator(Contact_order_3_frontier_iterator
			       (Is_frontier(),
				Contact_order_3_iterator
				(Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier()),
				 Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier())),
				Contact_order_3_iterator
				(Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier()),
				 Frontier_cc_iterator(this->connected_components_end(),
						      Get_frontier()))), Get_contact_order_3());
    }
    
  }//end namespace CSB
    
}//end namespace SBL

#endif
