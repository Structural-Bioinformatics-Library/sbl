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
#ifndef _SBL_CSB_MOLECULAR_INTERFACES_BUILDER_HPP_
#define _SBL_CSB_MOLECULAR_INTERFACES_BUILDER_HPP_

/**
   \file  Molecular_interfaces_builder.hpp
   \brief Construct all the primitive interfaces related to a molecular system, and give accesses to all the primitive and hierarchical interfaces.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 4\n
 
   <b>Dependency list</b> : 

   \li SBL/CADS/Union_find.hpp

   \li SBL/CSB/Molecular_interfaces_traits.hpp
 
   <b>External Dependency list</b> : 

   \li boost/iterator

   \li boost/graph
*/

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERFACES_TRAITS_HPP_
#include <SBL/CSB/Molecular_interfaces_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
    
    //List of classes
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    class T_Molecular_interfaces_builder;   
    
    /**
       \sbl_add_package_main_class{Molecular_interfaces, T_Molecular_interfaces_builder,

       Construct all the primitive and hierarchical interfaces associated to a molecular model represented by an alpha-complex.,

       \details Initialized with the alpha-complex of a molecular
       model\, it first classify all the contacts of the primitive
       interfaces using the classifier. Then\, it computes the primitive
       interfaces. Finally\, accessors are provided for getting any kind
       of interfaces (primitive or hierarchical).

       \tparam MolecularStructureTraits Traits class defining the alpha complex and molecular interfaces.

       \tparam MolecularStructureClassifier Traits Traits class defining the alpha complex and molecular interfaces.

       }
    */
    template<class ParticleWithSystemLabelTraits,
	     class MolecularModelClassifier = 
	     T_Molecular_geometric_model_classifier_for_alpha_complex
	     <CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits> >
	     >
    class T_Molecular_interfaces_builder
    {

      typedef T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits,
					    MolecularModelClassifier> Self;
      

      //! \name Internal Public Types
      //! @{

    public:

      typedef CSB::T_Molecular_structure_traits
      <ParticleWithSystemLabelTraits,
       typename MolecularModelClassifier::Molecular_model>               Molecular_structure_traits;

      typedef CSB::T_Molecular_structure_classifier
      <ParticleWithSystemLabelTraits, MolecularModelClassifier>          Molecular_structure_classifier;

    
      //! \internal
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} partners. 
      typedef typename Molecular_structure_traits::Partner_labels_traits    Partner_labels_traits;

      //! \internal
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} mediators. 
      typedef typename Molecular_structure_traits::Mediator_labels_traits   Mediator_labels_traits;

      //! \internal
      //! \brief Traits class defining the different interfaces. 
      typedef T_Molecular_interfaces_traits
      <ParticleWithSystemLabelTraits,
       typename MolecularModelClassifier::Molecular_model>                  Molecular_interfaces_traits;

      //! \internal
      //! \brief Wrapper for connected components of a bicolor interface.
      typedef typename Molecular_interfaces_traits::
      Molecular_interface_connected_component_data_structure           Molecular_interface_connected_component;
      

      //! @}
      //! \name Public Types
      //! @{

    public:

      //! System's label associated to a partner.
      typedef typename Partner_labels_traits::Label               Partner_label;

      //! System's label associated to a mediator.
      typedef typename Mediator_labels_traits::Label              Mediator_label;
      
      //! Wrapper for a bicolor interface. It provides iterators and queries.
      typedef typename Molecular_interfaces_traits::
      Bicolor_interface                                         Bicolor_interface;
      
      //! Wrapper for a mediated interface. It provides iterators and queries.
      typedef typename Molecular_interfaces_traits::
      Mediated_interface                                        Mediated_interface;
      
      //! Wrapper for a tricolor interface. It provides iterators and queries.
      typedef typename Molecular_interfaces_traits::
      Tricolor_interface                                        Tricolor_interface;
      
      //! @}
      //! \name Private Types
      //! @{

    private:

      typedef typename Molecular_structure_traits::Particle_vertex_handle   Particle_vertex_handle;

      typedef typename Molecular_structure_traits::Contact                  Contact;

      typedef boost::tuple<Particle_vertex_handle, Particle_vertex_handle, Particle_vertex_handle>        Contact_order_3;

      typedef std::vector<Particle_vertex_handle>                             Particle_vector;

      typedef std::vector<Contact>                              Contact_vector;

      typedef std::vector<Contact_order_3>                      Contact_order_3_vector;
      
      //! Container of contacts representing a connected component of a primitive manifold interface.
      typedef std::vector<Contact>                              Primitive_interface_connected_component;
      
      //! \brief Container of connected components representing a primitive manifold interface.
      //! \details It contains pointers to these c.c. because we need
      //! to move the c.c. from a container to another one during the
      //! algorithm.
      typedef std::list
      <Primitive_interface_connected_component*>                Primitive_interface;
      
      //! Iterator over the c.c. of a primitive interface
      typedef typename Primitive_interface::iterator            Primitive_interface_iterator;
      
      //! Representation of a tricolor interface by merging all the c.c.
      typedef std::vector
      <Primitive_interface>                                     Merged_primitive_interface;

      //! Representation of the m+1 2D matrices of primitive interfaces.
      typedef std::vector
      <Merged_primitive_interface>                              Primitive_interface_matrix;

      //! Forest representing the hierarchy of partners.
      typedef typename Molecular_structure_traits::
      Partner_labels_forest                                     Partner_labels_forest;

      //! Forest representing the hierarchy of mediators.
      typedef typename Molecular_structure_traits::
      Mediator_labels_forest                                    Mediator_labels_forest;

      //! Sorted set of contacts. Used for finding visited contacts during the algorithm.
      typedef std::set<Contact>                                 Contact_set;

      //! Stack of contacts to be visited during the algorithm.
      typedef typename std::stack<Contact>                      Contact_stack;
      
      //! Union-find structure for merging the connected components.
      typedef typename CADS::T_Union_find_contains
      <Primitive_interface_iterator>                            Union_find;

      //! Representation of a vertex in the Union-Find structure.
      typedef typename Union_find::Vertex                       UF_vertex;

      //! Map a facet to the c.cs (represented as UF vertices) nearest to this facet.
      typedef std::multimap<Contact_order_3, UF_vertex*>        Contact_order_3_to_UF_vertex_map;

      //! Iterator over the facet nearest to the c.cs.
      typedef typename Contact_order_3_to_UF_vertex_map::iterator        Contact_order_3_to_UF_vertex_map_iterator;
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      //! The m+1 2D matrices representing the primitive interfaces.
      Primitive_interface_matrix              m_primitive_interfaces;
    
      Molecular_structure_classifier&         m_classifier;

      Partner_labels_forest                   m_partner_forest;

      Mediator_labels_forest                  m_mediator_forest;

      //! @}
      //! \name Constructors
      //! @{

    public:
      
      //! Default constructor, nothing is initialized.
      inline T_Molecular_interfaces_builder(void);
      
      //! Build the builder for the given alpha-complex.
      inline T_Molecular_interfaces_builder(Molecular_structure_classifier& classifier);

      //! @}
      //! \name Destructors
      //! @{

    public:
      
      //! \brief When constructed internaly, delete the alpha-complex. 
      //! \details Note that in this case, the interfaces data structures are invalidated
      inline ~T_Molecular_interfaces_builder(void);
      
      //! @}
      //! \name Accessors
      //! @{
	
    public:
      
      inline const Molecular_structure_classifier& get_structure_classifier(void)const;
      
      //! \brief Access to the bicolor interface with labels (partner_1, partner_2).
      //! \details The cost of accessing this interface is the cost of constructing its connected components.
      inline Bicolor_interface get_bicolor_interface(Partner_label partner_1, Partner_label partner_2);
      
      //! \brief Access to the mediated interface with labels (partner_1, partner_2, mediator).
      //! \details The cost of accessing this interface is the cost of constructing its connected components.
      inline Mediated_interface get_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
      //! \brief Access to the tricolor interface with labels (partner_1, partner_2, mediator).
      //! \details The cost of accessing this interface is the cost of constructing its connected components.
      inline Tricolor_interface get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);

      //! @}
      //! \name Private Accessors
      //! @{

    private:
      
      //! Return the index in the matrices associated to the given partner.
      inline unsigned get_index(Partner_label partner)const;
      
      //! Return the index in the matrices associated to the given mediator.
      inline unsigned get_index(Mediator_label mediator)const;
      
      //! Return the index in the matrices associated to the given partners.
      inline unsigned get_index(Partner_label partner_1, Partner_label partner_2)const;
      
      //! Return the index in the matrices associated to the given partners and mediator.
      inline unsigned get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const;
      
      //! Store in the map all the facets nearest to contacts in between [begin, end) that are in the connected component of union-find vertex u.
      template<class InputIterator>
      inline void get_contacts_order_3_boarding_contacts(UF_vertex* u, 
							 InputIterator begin, InputIterator end, 
							 Contact_order_3_to_UF_vertex_map& contacts_order_3_to_uf)const;
      
      //! @}
      //! \name Building
      //! @{
	
    private:
      
      //! Clear all the data structure. If an internal alpha-complex exists, it is deleted.
      inline void clear(void);
    
      //! \brief Merge the connected components in the input union find structure.
      //! \details If a contact of order 3 is associated to two different
      //! vertices in union find, we merge the connected components.
      inline void merge_interfaces(Union_find& uf)const;
    
      //! \brief Fill the connected component pointed by out with all contacts connected to the top contact of the input stack. 
      //! \details When an contact is added, it is erased from the set of unvisited contacts.
      template <class OutputIterator>
      inline OutputIterator fill_primitive_interface_connected_component(Contact_set& unvisited_contacts,
									 Contact_stack& contacts_stack,
									 OutputIterator out)const;
    
      //! \brief Create the primitive bicolor interface container corresponding  to the input partners and fill it with the connected components of contacts in between [begin, end).
      template <class InputIterator>
      inline void initialize_primitive_bicolor_interface(Partner_label partner_1, Partner_label partner_2,
							 InputIterator begin, InputIterator end);
      
      //! \brief Build all the primitive bicolor interfaces with all possible pairs of partners in between [begin, end).
      //! \details If an interface is empty, no interface is constructed.
      template <class InputIterator>
      inline void initialize_primitive_bicolor_interfaces(InputIterator begin, InputIterator end);
    
      //! Create the primitive mediated interface container corresponding to the input partners and mediator and fill it with the connected components of contacts in between [begin, end).
      template <class InputIterator>
      inline void initialize_primitive_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
							  InputIterator begin, InputIterator end);
      
      //! \brief Build all the primitive mediated interfaces with all possible pairs of partners in between [partners_begin, partners_end) and mediators in between [mediators_begin, mediators_end].
      //! \details If an interface is empty, no interface is constructed.
      template <class InputIteratorPartners, class InputIteratorMediators>
      inline void initialize_primitive_mediated_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
							   InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end);

      //! \brief Merge the connected components linked with union-find.
      //! \details From a range [begin, end) of union-find vertices in
      //! the same connected component, create one primitive interface
      //! for a bicolor and a mediated interface, and fill them with
      //! the connected components pointed by the union-find vertices.
      template <class InputIterator>
      inline void initialize_merged_interfaces(const InputIterator& begin, const InputIterator& end,
					       Merged_primitive_interface& bicolor_interface,
					       Merged_primitive_interface& mediated_interface)const;
    
      //! Build the primitive tricolor interface of input partners and mediator by merging the connected components of corresponding bicolor and mediated interfaces using Union-Find.
      inline void initialize_primitive_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
      //! Build all the primitive tricolor interfaces of all possible pairs of partners in between [partners_begin, partners_end) and mediator in between [mediators_begin, mediators_end).
      template <class InputIteratorPartners, class InputIteratorMediators>
      inline void initialize_primitive_tricolor_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
							   InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end);
      
      //! Create and build all primitive interfaces.
      inline void initialize(void);
    
      //! \brief Create and build a hierarchical bicolor interface of the input partners.
      //! \details It calls the method build_merged_interface for computing the connected components.
      template <class OutputIterator>
      inline OutputIterator build_hierarchical_bicolor_interface(Partner_label partner_1, Partner_label partner_2, OutputIterator out);
    
      //! \brief Create and build a hierarchical mediated interface of the input partners and mediator.
      //! \details It calls the method build_merged_interface for computing the connected components.
      template <class OutputIterator>
      inline OutputIterator build_hierarchical_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, OutputIterator out);
        
      //! \brief Create and build a hierarchical tricolor interface of the input partners and mediator.
      //! \details It calls the method build_merged_interface for computing the connected components.
      inline void build_hierarchical_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
							Merged_primitive_interface& bicolor_interface, 
							Merged_primitive_interface& mediated_interface);
   
      //! @}

    };//end class T_Molecular_interfaces_builder

    //Implementation

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    T_Molecular_interfaces_builder(void)
      : m_primitive_interfaces(Partner_labels_traits::get_number_of_primitive_labels() * 
			       Partner_labels_traits::get_number_of_primitive_labels() * 
			       (Mediator_labels_traits::get_number_of_primitive_labels()+1))
    {      
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    T_Molecular_interfaces_builder(Molecular_structure_classifier& classifier)
      : m_primitive_interfaces(Partner_labels_traits::get_number_of_primitive_labels() * 
			       Partner_labels_traits::get_number_of_primitive_labels() * 
			       (Mediator_labels_traits::get_number_of_primitive_labels()+1)),
	m_classifier(classifier)
	
    {   
      this->initialize();
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    ~T_Molecular_interfaces_builder(void)
    {   
      this->clear();
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    const typename T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Molecular_structure_classifier&
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_structure_classifier(void)const
    {
      return this->m_classifier;
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    typename T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Bicolor_interface
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)
    {
      Merged_primitive_interface interface;
      this->build_hierarchical_bicolor_interface(partner_1, partner_2, std::back_inserter(interface));
      return Bicolor_interface(partner_1, partner_2, 
			       interface[0].begin(), interface[0].end(), this->m_classifier);
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    typename T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Mediated_interface
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    {
      Merged_primitive_interface interface;
      this->build_hierarchical_mediated_interface(partner_1, partner_2, 
						  mediator, std::back_inserter(interface));  
      return Mediated_interface(partner_1, partner_2, mediator, 
				interface[0].begin(), interface[0].end(), this->m_classifier);    
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    typename T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Tricolor_interface
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    {
      Merged_primitive_interface bicolor_interface;
      Merged_primitive_interface mediated_interface;
      this->build_hierarchical_tricolor_interface(partner_1, partner_2, mediator, 
						  bicolor_interface, mediated_interface);  

      Merged_primitive_interface interface;
      interface.push_back(Primitive_interface());
      for(unsigned i = 0; i < bicolor_interface.size(); i++)
	{
	  Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();

	  for(typename Primitive_interface::const_iterator 
		it = bicolor_interface[i].begin(); it != bicolor_interface[i].end(); it++)
	    picc->insert(picc->end(), (*it)->begin(), (*it)->end());
	  for(typename Primitive_interface::const_iterator 
		it = mediated_interface[i].begin(); it != mediated_interface[i].end(); it++)
	    picc->insert(picc->end(), (*it)->begin(), (*it)->end());

	  interface.back().push_back(picc);
	}
      Tricolor_interface tricolor_interface(partner_1, partner_2, mediator, 
					    interface[0].begin(), interface[0].end(),
					    this->m_classifier);           
      for(typename Primitive_interface::const_iterator 
	    it = interface[0].begin(); it != interface[0].end(); it++)
	delete *it;
      interface.clear();

      return tricolor_interface;
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner)const
    {
      assert(this->m_partner_forest.is_primitive_label(partner));

      return this->m_partner_forest.get_num_of_primitive_label(partner);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Mediator_label mediator)const
    {
      assert(this->m_mediator_forest.is_primitive_label(mediator));

      return Partner_labels_traits::get_number_of_primitive_labels() +
	this->m_mediator_forest.get_num_of_primitive_label(mediator);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner_1, Partner_label partner_2)const
    {
      assert(partner_1 != partner_2);
      assert(this->m_partner_forest.is_primitive_label(partner_2));

      if(partner_1 < partner_2)
	return this->get_index(partner_1) + 
	  Partner_labels_traits::get_number_of_primitive_labels()*this->get_index(partner_2);
      else
	return this->get_index(partner_2) + 
	  Partner_labels_traits::get_number_of_primitive_labels()*this->get_index(partner_1);
	

    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
    {
      assert(this->m_mediator_forest.is_primitive_label(mediator));

      return this->get_index(partner_1, partner_2) + 
	Partner_labels_traits::get_number_of_primitive_labels()*
	Partner_labels_traits::get_number_of_primitive_labels()*
	(this->m_mediator_forest.get_num_of_primitive_label(mediator) + 1);
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template<class InputIterator>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_contacts_order_3_boarding_contacts(UF_vertex* u, 
					   InputIterator begin, InputIterator end, 
					   Contact_order_3_to_UF_vertex_map& contacts_order_3_to_uf)const
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  Contact_order_3_vector contacts_order_3;
	  Particle_vector particles;
	  this->m_classifier.get_neighborhood(*it, std::back_inserter(particles));
	  for(unsigned i = 0; i < particles.size(); i++)
	    {
	      Contact_order_3 contact_order_3(boost::get<0>(*it), boost::get<1>(*it), particles[i]);
	      // Canonicalize the unordered triple {a,b,c} so that two enumerations
	      // of the same physical Delaunay triangle from different UF vertices
	      // produce the same multimap key.
	      if(boost::get<1>(contact_order_3) > boost::get<2>(contact_order_3))
		std::swap(boost::get<1>(contact_order_3), boost::get<2>(contact_order_3));
	      if(boost::get<0>(contact_order_3) > boost::get<1>(contact_order_3))
		std::swap(boost::get<0>(contact_order_3), boost::get<1>(contact_order_3));
	      if(boost::get<1>(contact_order_3) > boost::get<2>(contact_order_3))
		std::swap(boost::get<1>(contact_order_3), boost::get<2>(contact_order_3));
	      contacts_order_3_to_uf.insert(std::make_pair(contact_order_3, u));
	    }
	}	
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    clear(void)
    {
      //todo: the delete does not work

      // for(unsigned i = 0; i < this->m_primitive_interfaces.size(); i++)
      // 	for(unsigned j = 0; j < this->m_primitive_interfaces[i].size(); j++)
      // 	  for(Primitive_interface_iterator it = this->m_primitive_interfaces[i][j].begin();
      // 	      it != this->m_primitive_interfaces[i][j].end(); it++)
      // 	    for(Primitive_interface_iterator it = this->m_primitive_interfaces[i][j].begin();
      // 		it != this->m_primitive_interfaces[i][j].end(); it++)
      // 	      if(*it != NULL)
      // 		delete *it;
      this->m_primitive_interfaces.clear();
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    merge_interfaces(Union_find& uf)const
    {      
      Contact_order_3_to_UF_vertex_map contacts_order_3_to_uf;
      for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
	this->get_contacts_order_3_boarding_contacts
	  (uf[i], (*uf[i]->data())->begin(), (*uf[i]->data())->end(), contacts_order_3_to_uf);
    
      Contact_order_3_to_UF_vertex_map_iterator begin = contacts_order_3_to_uf.begin();
      Contact_order_3_to_UF_vertex_map_iterator end;
      do
	{
	  end = contacts_order_3_to_uf.upper_bound(begin->first);
	
	  if(begin != end)
	    {
	      Contact_order_3_to_UF_vertex_map_iterator it = begin;
	      it++;

	      for(; it != end; it++)
		uf.union_sets(begin->second, it->second);
	    }
	
	  begin = end;
	}
      while(end != contacts_order_3_to_uf.end());
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    fill_primitive_interface_connected_component(Contact_set& unvisited_contacts,
						 Contact_stack& contacts_stack,
						 OutputIterator out)const
    {
      while(!contacts_stack.empty())
	{
	  Contact c = contacts_stack.top();
	  contacts_stack.pop();
	
	  *out = c;
	  out++;

	  typename Contact_set::iterator found;
	  Contact_order_3_vector contacts_order_3;
	  Particle_vector particles;
	  this->m_classifier.get_neighborhood(c, std::back_inserter(particles));
	  for(unsigned i = 0; i < particles.size(); i++)
	    {
	      Particle_vertex_handle p = particles[i];
	      if(*boost::get<0>(c) < *p)
		found = unvisited_contacts.find(Contact(boost::get<0>(c), p));
	      else
		found = unvisited_contacts.find(Contact(p, boost::get<0>(c)));
	      if(found != unvisited_contacts.end())
		{
		  contacts_stack.push(*found) ;
		  unvisited_contacts.erase(found);
		}
	      if(*boost::get<1>(c) < *p)
		found = unvisited_contacts.find(Contact(boost::get<1>(c), p));
	      else
		found = unvisited_contacts.find(Contact(p, boost::get<1>(c)));
	      if(found != unvisited_contacts.end())
		{
		  contacts_stack.push(*found) ;
		  unvisited_contacts.erase(found);
		}
	      
	    }//end for all nearest triples
	
	}//end stack is empty
      return out;
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIterator>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_bicolor_interface(Partner_label partner_1, Partner_label partner_2,
					   InputIterator begin, InputIterator end)
    {
      this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].
	push_back(Primitive_interface());
      
      Contact_set unvisited_contacts(begin, end);
      
      while(!unvisited_contacts.empty())
	{
	  Contact c = *unvisited_contacts.begin();
	  unvisited_contacts.erase(unvisited_contacts.begin());
	  Contact_stack contacts_stack;
	
	  Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	  contacts_stack.push(c);
	  this->fill_primitive_interface_connected_component(unvisited_contacts, contacts_stack,
							     std::back_inserter(*picc));
	  this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].back().
	    push_back(picc);
	}
      
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIterator>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_bicolor_interfaces(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  InputIterator jt = it; jt++;
	  for(; jt != end; jt++)
	    if(this->m_classifier.get_number_of_contacts_at_interface(*it, *jt) > 0)
	      {
		Contact_vector contacts;
		this->m_classifier.get_contacts_at_interface(*it, *jt, std::back_inserter(contacts));
		this->initialize_primitive_bicolor_interface(*it, *jt, contacts.begin(), contacts.end());
	      }
	}
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIterator>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
					    Mediator_label mediator,
					    InputIterator begin, InputIterator end)
    {      
      this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].
	push_back(Primitive_interface());
      Contact_set unvisited_contacts(begin, end);
      
      while(!unvisited_contacts.empty())
	{
	  Contact c = *unvisited_contacts.begin();
	  unvisited_contacts.erase(unvisited_contacts.begin());
	  Contact_stack contacts_stack;
	
	  Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	  contacts_stack.push(c);
	  this->fill_primitive_interface_connected_component
	    (unvisited_contacts, contacts_stack, std::back_inserter(*picc));
	  this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].back().
	    push_back(picc);
	}
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIteratorPartners, class InputIteratorMediators>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_mediated_interfaces(InputIteratorPartners partners_begin, 
					     InputIteratorPartners partners_end,
					     InputIteratorMediators mediators_begin, 
					     InputIteratorMediators mediators_end)
    {
      for(InputIteratorPartners it = partners_begin; it != partners_end; it++)
	{
	  InputIteratorPartners jt = it; jt++;
	  for(; jt != partners_end; jt++)
	    for(InputIteratorMediators kt = mediators_begin; kt != mediators_end; kt++)
	      if(this->m_classifier.get_number_of_contacts_at_interface(*it, *jt, *kt) > 0 &&
		 this->m_classifier.get_number_of_contacts_at_interface(*jt, *it, *kt) > 0)
		{
		  Contact_vector contacts;
		  this->m_classifier.get_contacts_at_interface(*it, *jt, *kt,
							       std::back_inserter(contacts));
		  this->m_classifier.get_contacts_at_interface(*jt, *it, *kt,
							       std::back_inserter(contacts));
		  this->initialize_primitive_mediated_interface(*it, *jt, *kt, contacts.begin(), contacts.end());
		}
	}
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIterator>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_merged_interfaces(const InputIterator& begin, const InputIterator& end, 
				 Merged_primitive_interface& bicolor_interface, 
				 Merged_primitive_interface& mediated_interface)const
    { 
      Primitive_interface bicolor_cc;
      Primitive_interface mediated_cc;
      
      for(InputIterator it = begin; it != end; it++)
	{
	  Contact c = (*(*it)->data())->front();

	  if(boost::get<0>(c)->get_particle().is_partner() && boost::get<1>(c)->get_particle().is_partner())
	    bicolor_cc.push_back(*(*it)->data());
	  else if(boost::get<0>(c)->get_particle().is_mediator() != boost::get<1>(c)->get_particle().is_mediator())
	    mediated_cc.push_back(*(*it)->data());
	  else
	    assert(false);
	}
    
      if(!bicolor_cc.empty() || !mediated_cc.empty())
	{
	  bicolor_interface.push_back(Primitive_interface(bicolor_cc.begin(), bicolor_cc.end()));
	  mediated_interface.push_back(Primitive_interface(mediated_cc.begin(), mediated_cc.end()));
	}
    }
            
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
					    Mediator_label mediator)
    {
      Union_find uf;
      for(unsigned i = 0; i < this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].size(); i++)
	for(Primitive_interface_iterator 
	      it = this->m_primitive_interfaces[this->get_index(partner_1, partner_2)][i].begin();
	    it != this->m_primitive_interfaces[this->get_index(partner_1, partner_2)][i].end();
	    it++)
	  uf.make_set(it);
      for(unsigned i = 0; i < this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].size(); i++)
	for(Primitive_interface_iterator 
	      it = this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)][i].begin();
	    it != this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)][i].end();
	    it++)
	  {
	    uf.make_set(it);
	  }
      
      if(uf.is_empty()) 
	return;

      this->merge_interfaces(uf);

      Merged_primitive_interface bicolor_interface;
      Merged_primitive_interface mediated_interface;
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	this->initialize_merged_interfaces
	  (uf.independent_set_begin(*it), uf.independent_set_end(*it),
	   bicolor_interface, mediated_interface);
  

      this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].clear();
      this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].clear();
      for(unsigned i = 0 ; i < bicolor_interface.size(); i++)
	{
	  this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].push_back(bicolor_interface[i]);
	  this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].push_back(mediated_interface[i]);
	}

    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIteratorPartners, class InputIteratorMediators>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_primitive_tricolor_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
					     InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end)
    {
      for(InputIteratorPartners it = partners_begin; it != partners_end; it++)
	{
	  InputIteratorPartners jt = it; jt++;
	  for(; jt != partners_end; jt++)
	    for(InputIteratorMediators kt = mediators_begin; kt != mediators_end; kt++)
	      this->initialize_primitive_tricolor_interface(*it, *jt, *kt);
	    
	}     
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize(void)
    {
      this->initialize_primitive_bicolor_interfaces
	(this->m_partner_forest.primitive_labels_begin(),
	 this->m_partner_forest.primitive_labels_end());
            
      this->initialize_primitive_mediated_interfaces
	(this->m_partner_forest.primitive_labels_begin(),
	 this->m_partner_forest.primitive_labels_end(),
	 this->m_mediator_forest.primitive_labels_begin(),
	 this->m_mediator_forest.primitive_labels_end());

      this->initialize_primitive_tricolor_interfaces
	(this->m_partner_forest.primitive_labels_begin(),
	 this->m_partner_forest.primitive_labels_end(),
	 this->m_mediator_forest.primitive_labels_begin(),
	 this->m_mediator_forest.primitive_labels_end()); 

    }
    
    
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    build_hierarchical_bicolor_interface(Partner_label partner_1, Partner_label partner_2, OutputIterator out)
    {      
      Union_find uf;
      Primitive_interface pi;
      
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p_1_it = this->m_partner_forest.primitive_labels_begin(partner_1);
	  p_1_it != this->m_partner_forest.primitive_labels_end(partner_1);
	  p_1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p_2_it = this->m_partner_forest.primitive_labels_begin(partner_2);
	    p_2_it != this->m_partner_forest.primitive_labels_end(partner_2);
	    p_2_it++)
	  for(unsigned i = 0; i < this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)].size(); i++)
	    for(Primitive_interface_iterator 
		  it = this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)][i].begin();
		it != this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)][i].end(); 
		it++)
	      uf.make_set(it);
	    
      this->merge_interfaces(uf);
      
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	  for(typename Union_find::Independent_set_iterator 
		jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it);
	      jt++)
	    for(unsigned i = 0; i < (*(*jt)->data())->size(); i++)
	      picc->push_back((**(*jt)->data())[i]);
	  pi.push_back(picc);
	}
      
      *out = pi;
      out++;
      return out;
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    build_hierarchical_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
					  Mediator_label mediator, OutputIterator out)
    {    
      Union_find uf;
      Primitive_interface pi;
      
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p_1_it = this->m_partner_forest.primitive_labels_begin(partner_1);
	  p_1_it != this->m_partner_forest.primitive_labels_end(partner_1);
	  p_1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p_2_it = this->m_partner_forest.primitive_labels_begin(partner_2);
	    p_2_it != this->m_partner_forest.primitive_labels_end(partner_2);
	    p_2_it++)
	  for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
		m_it = this->m_mediator_forest.primitive_labels_begin(mediator);
	      m_it != this->m_mediator_forest.primitive_labels_end(mediator);
	      m_it++)
	    for(unsigned i = 0; i < this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)].size(); i++)
	      for(Primitive_interface_iterator 
		    it = this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)][i].begin();
		  it != this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)][i].end(); 
		  it++)
		uf.make_set(it);
    
      this->merge_interfaces(uf);  
      
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	  for(typename Union_find::Independent_set_iterator 
		jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it);
	      jt++)
	    for(unsigned i = 0; i < (*(*jt)->data())->size(); i++)
	      picc->push_back((**(*jt)->data())[i]);
	  pi.push_back(picc);
	}
      
      *out = pi;
      out++;         
      return out;
    }
            
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_interfaces_builder<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    build_hierarchical_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
					  Mediator_label mediator, 
					  Merged_primitive_interface& bicolor_interface,
					  Merged_primitive_interface& mediated_interface)
    {      
      if(bicolor_interface.empty())
	this->build_hierarchical_bicolor_interface(partner_1, partner_2, 
						   std::back_inserter(bicolor_interface));
      if(mediated_interface.empty())
	this->build_hierarchical_mediated_interface(partner_1, partner_2, mediator, 
						    std::back_inserter(mediated_interface));      
      
      Union_find uf;
      for(unsigned i = 0; i < bicolor_interface.size(); i++)
	for(Primitive_interface_iterator it = bicolor_interface[i].begin(); it != bicolor_interface[i].end(); it++)
	  uf.make_set(it);
      for(unsigned i = 0; i < mediated_interface.size(); i++)
	for(Primitive_interface_iterator it = mediated_interface[i].begin(); 
	    it != mediated_interface[i].end(); it++)
	  uf.make_set(it);
     
      this->merge_interfaces(uf);

      Merged_primitive_interface tmp_bicolor_interface;
      Merged_primitive_interface tmp_mediated_interface;
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	this->initialize_merged_interfaces(uf.independent_set_begin(*it), uf.independent_set_end(*it),
					   tmp_bicolor_interface, tmp_mediated_interface);

      bicolor_interface.clear();
      mediated_interface.clear();
      for(unsigned i = 0 ; i < tmp_bicolor_interface.size(); i++)
	{
	  bicolor_interface.push_back(tmp_bicolor_interface[i]);
	  mediated_interface.push_back(tmp_mediated_interface[i]);
	}

    

    }

  }//end namespace CSB

}//end namespace SBL

#endif
