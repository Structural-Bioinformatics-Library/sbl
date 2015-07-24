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
#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#define _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_

/**
   \file Molecular_structure_classifier.hpp
   \brief Classify the particles of molecular systems that are at a given interface.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
    
   <b>Dependency list</b> : None

   \li SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/iterator

   \li boost/graph
*/

#ifndef _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#define _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#include <boost/tuple/tuple_comparison.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#include <SBL/CSB/Molecular_structure_traits.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>  
    class T_Molecular_structure_classifier;
    

    /**
       \sbl_add_package_main_class{Molecular_structure_classifier, T_Molecular_structure_classifier,
       Classify the particles of molecular systems that are at a given interface.,

       \details Data structure classifying the set of vertices and edges
       located at the interface between the partners. It also finalizes
       the labelling of vertices of an alpha-complex designed for a
       molecular system with several partners. In particular\, it marks
       water molecules that are at the interface between the partners
       (interface water molecules)\, and the ones that are not (bulked
       water molecules).

       \tparam ParticleWithSystemLabelTraits model of \sbl_ref_package{ParticleTraits} where particles have an attached system\'s label.

       \tparam MolecularModelClassifier Classify a molecular model\, i.e the geometric embedding of a molecular structure. 

       }
    */
    template<class ParticleWithSystemLabelTraits, 
	     class MolecularModelClassifier = 
	     T_Molecular_geometric_model_classifier_for_alpha_complex
	     <CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits> >
	     >
    class T_Molecular_structure_classifier
    {

    public:

      typedef T_Molecular_structure_classifier
      <ParticleWithSystemLabelTraits, MolecularModelClassifier>  Self;

      //! \internal
      //! \name Internal Public Types
      //! @{
      
    public:

      typedef ParticleWithSystemLabelTraits                                Particle_traits;

      //! \brief Alias for the model classifier. 
      typedef MolecularModelClassifier                                     Molecular_geometric_model_classifier;

      //! \brief Type of molecular model for the model classifier.
      typedef typename MolecularModelClassifier::Molecular_model           Molecular_model;

      typedef CSB::T_Molecular_structure_traits
      <ParticleWithSystemLabelTraits,
       typename MolecularModelClassifier::Molecular_model>                 Molecular_structure_traits;
    
      //! \internal
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} partners. 
      typedef typename Molecular_structure_traits::Partner_labels_traits     Partner_labels_traits;

      //! \internal
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} mediators. 
      typedef typename Molecular_structure_traits::Mediator_labels_traits    Mediator_labels_traits;

      //! \internal
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} extra. 
      typedef typename Molecular_structure_traits::Extra_labels_traits       Extra_labels_traits;
    
      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} partners. 
      typedef typename Partner_labels_traits::Primitive_label_classifier     Partner_label_classifier;

      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} mediators. 
      typedef typename Mediator_labels_traits::Primitive_label_classifier    Mediator_label_classifier;

      //! \brief Model of \sbl_ref_package{MolecularSystemLabelsTraits} extra. 
      typedef typename Extra_labels_traits::Primitive_label_classifier       Extra_label_classifier;

      //! \internal
      //! \brief  Forest representing the hierarchy of partners.
      typedef typename Molecular_structure_traits::Partner_labels_forest     Partner_labels_forest;

      //! \internal
      //! \brief  Forest representing the hierarchy of mediators.
      typedef typename Molecular_structure_traits::Mediator_labels_forest    Mediator_labels_forest;

      //! @}
      
    public:

      //! System's label associated to a partner.
      typedef typename Partner_labels_traits::Label                                  Partner_label;

      //! System's label associated to a mediator.
      typedef typename Mediator_labels_traits::Label                                 Mediator_label;

      typedef typename Molecular_structure_traits::Particle_vertex_handle            Particle_vertex_handle;

      typedef typename Molecular_structure_traits::Particle_vertex_handle_with_order Particle_vertex_handle_with_order;

      typedef typename Molecular_structure_traits::Contact                           Contact;

      typedef typename Molecular_structure_traits::Contact_with_order                Contact_with_order;
 
      //! \name Private Types
      //! @{
      
    private:

      typedef std::vector<Particle_vertex_handle>                      Particle_vector;

      typedef std::vector<Contact>                              Contact_vector;
    
      typedef std::set<Contact_with_order>                      Contact_set;

      typedef std::vector<Contact_set>                          Contact_set_vector;

      typedef std::map<Particle_vertex_handle_with_order, Contact_set_vector>     Particle_to_contacts_map;

      typedef std::vector<Particle_to_contacts_map>             Particle_to_contacts_map_by_labels;

      typedef std::vector<unsigned>                             Counter_map;

      //! @}
      //! \name Attributes
      //! @{

    private:

      MolecularModelClassifier*                m_model_classifier;

      bool                                     m_is_internal_model_classifier;

      Particle_to_contacts_map_by_labels       m_particles_to_contacts_map;

      Counter_map                              m_contacts_counter_map;

      //! The forest of partners.
      Partner_labels_forest*                   m_partner_labels_forest;

      //! The forest of mediators.
      Mediator_labels_forest*                  m_mediator_labels_forest;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Molecular_structure_classifier(MolecularModelClassifier& model_classifier,
					      Partner_label_classifier& partners_classifier,
					      Mediator_label_classifier& mediators_classifier,
					      Extra_label_classifier& extras_classifier);

      inline T_Molecular_structure_classifier(Molecular_model& model,
					      Partner_label_classifier& partners_classifier,
					      Mediator_label_classifier& mediators_classifier,
					      Extra_label_classifier& extras_classifier);

      inline ~T_Molecular_structure_classifier(void);

      //! @}
      //! \name Accessors
      //! @{

    private:

      //! Return the index in the different maps associated to the label of u.
      inline unsigned get_index(Particle_vertex_handle u)const;

      //! Return the index in the different maps associated to the given partner.
      inline unsigned get_index(Partner_label partner)const;

      //! Return the index in the different maps associated to the given mediator.
      inline unsigned get_index(Mediator_label mediator)const;

      //! Return the index in the different maps associated to the pair of partners.
      inline unsigned get_index(Partner_label partner_1, Partner_label partner_2)const;

      //! Return the index in the different maps associated to the triple (partner, partner, mediator).
      inline unsigned get_index(Partner_label partner_1, Partner_label partner_2, 
				Mediator_label mediator)const;

      //! @}
      //! \name Molecular Model
      //! @{

    public:

      inline MolecularModelClassifier& get_model_classifier(void);

      inline const MolecularModelClassifier& get_model_classifier(void)const;

      //! @}
      //! \name System's Labels
      //! @{

    public:


      //! Return the forest representation of the partners' labels.
      inline const Partner_labels_forest& get_partners_forest(void)const;

      //! Return the forest representation of the mediators' labels.
      inline const Mediator_labels_forest& get_mediators_forest(void)const;

      //! @}
      //! \name Particles Accessors
      //! @{

    public:

      inline unsigned get_number_of_particles(Partner_label partner)const;

      template <class OutputIterator>
      inline OutputIterator get_particles(Partner_label partner, OutputIterator out)const;

      inline unsigned get_number_of_particles(Mediator_label mediator)const;

      template <class OutputIterator>
      inline OutputIterator get_particles(Mediator_label mediator, OutputIterator out)const;

      inline unsigned get_number_of_particles_at_interface(Partner_label partner_1,
							   Partner_label partner_2)const;

      template <class OutputIterator>
      inline OutputIterator get_particles_at_interface(Partner_label partner_1, Partner_label partner_2,
						       OutputIterator out)const;

      inline unsigned get_number_of_particles_at_interface(Partner_label partner_1,
							   Partner_label partner_2,
							   Mediator_label mediator)const;

      template <class OutputIterator>
      inline OutputIterator get_particles_at_interface(Partner_label partner_1, Partner_label partner_2,
						       Mediator_label mediator,
						       OutputIterator out)const;

      inline unsigned get_number_of_particles_at_interface(Mediator_label mediator,
							   Partner_label partner_1,
							   Partner_label partner_2)const;
    
      template <class OutputIterator>
      inline OutputIterator get_particles_at_interface(Mediator_label mediator,
						       Partner_label partner_1, Partner_label partner_2,
						       OutputIterator out)const;


      //! @}
      //! \name Contacts Accessors
      //! @{

    public:

      //! \brief Get the number of contacts at the interface defined by the two partners.
      //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
      inline unsigned get_number_of_contacts_at_interface(Partner_label partner_1, 
							  Partner_label partner_2)const;

      //! \brief Get all the contacts at the interface (partner_1, partner_2).
      //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
      template <class OutputIterator>
      inline OutputIterator get_contacts_at_interface(Partner_label partner_1, 
						      Partner_label partner_2, 
						      OutputIterator out)const;
      
      //! \brief Get the number of contacts at the interface defined by the two partners and the mediator that are nearest to a vertex labelled with partner_1.
      //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
      inline unsigned 
      get_number_of_contacts_at_interface(Partner_label partner_1,  
					  Partner_label partner_2,
					  Mediator_label mediator)const;

      //! \brief Get all the contacts at the interface (partner_1, mediator) that are nearest to a contact (partner_2, mediator).
      //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
      template <class OutputIterator>
      inline OutputIterator get_contacts_at_interface(Partner_label partner_1,
						      Partner_label partner_2, 
						      Mediator_label mediator,  
						      OutputIterator out)const;

      //! nearest particles in the triangulation, not in the alpha-complex !!!!
      template <class OutputIterator>
      inline OutputIterator get_neighborhood(Particle_vertex_handle particle, OutputIterator out)const;

      //! @}
      //! \internal
      //! \name Queries
      //! @{

    private:

      //! \brief Check that u has potentially another partner than v, regardless the interface.
      //! \pre u is in a mediator.
      inline bool has_another_partner(Particle_vertex_handle u, Particle_vertex_handle v)const;

      //! \brief Check that u has potentially another partner than v, labelled with the input partner, regardless the interface.
      //! \pre u is in a mediator.
      inline bool has_another_partner(Particle_vertex_handle u, Particle_vertex_handle v, Partner_label partner)const;

    public:

      //! \internal
      //! \brief Check that u and v are both in different partners p_1 and p_2, such that p_1 is not an ancestor of p_2, and reciprocally.
      inline bool is_interface_partner_partner_contact(Particle_vertex_handle u, Particle_vertex_handle v)const;

      //! \internal
      //! \brief Check that u is in a partner and v in a mediator (or the opposite), and that the mediator has also another partner.
      inline bool is_interface_partner_mediator_contact(Particle_vertex_handle u, Particle_vertex_handle v)const;

      //! @}
      //! \name Contacts Order 3 Accessors
      //! @{

    public:

      //! nearest particles in the triangulation, not in the alpha-complex !!!!
      template <class OutputIterator>
      inline  OutputIterator get_neighborhood(const Contact& contact, 
					      OutputIterator out)const;

      //! @}
      //! \name Modifiers
      //! @{

    private:

      void add_particle(Particle_vertex_handle p);

      //! \brief Add to the map the input contact has nearest to u and v. 
      //! \details If u or v was not already in the map, it is inserted.
      //! \pre contact is nearest to u and v.
      inline void initialize_particle_map(Particle_vertex_handle p, Particle_vertex_handle q);

      //! \brief For each contact in between [begin, end), find the primitive labels of the nearest vertices and add the contact to the map if it is an interface contact. 
      template <class InputIterator>
      inline void initialize_particle_map(InputIterator begin, InputIterator end);

      //! \brief Count the number of interface contacts for each primitive interface and store it. 
      inline void initialize_contacts_counter_map(void);

      //! \brief Build the maps from interface vertices to interface contacts, and from primitive interface labels to the number of interface contacts.
      inline void initialize(Partner_label_classifier& partners_classifier,
			     Mediator_label_classifier& mediators_classifier,
			     Extra_label_classifier& extras_classifier);

      //! @}

    };//end class T_Molecular_structure_classifier

    //Implementation

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    T_Molecular_structure_classifier(MolecularModelClassifier& model_classifier,
				     Partner_label_classifier& partners_classifier,
				     Mediator_label_classifier& mediators_classifier,
				     Extra_label_classifier& extras_classifier)
      : m_model_classifier(&model_classifier),
	m_is_internal_model_classifier(false),
	m_particles_to_contacts_map(Partner_labels_traits::get_number_of_primitive_labels() + 
				    Mediator_labels_traits::get_number_of_primitive_labels()),
	m_contacts_counter_map(Partner_labels_traits::get_number_of_primitive_labels() * 
			       Partner_labels_traits::get_number_of_primitive_labels() * 
			       (Mediator_labels_traits::get_number_of_primitive_labels()+1)),
      m_partner_labels_forest(NULL),
      m_mediator_labels_forest(NULL)
    {
      this->initialize(partners_classifier, mediators_classifier, extras_classifier);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    T_Molecular_structure_classifier(Molecular_model& model,
				     Partner_label_classifier& partners_classifier,
				     Mediator_label_classifier& mediators_classifier,
				     Extra_label_classifier& extras_classifier)
      : m_model_classifier(new MolecularModelClassifier(model)),
	m_is_internal_model_classifier(true),
	m_particles_to_contacts_map(Partner_labels_traits::get_number_of_primitive_labels() + 
				    Mediator_labels_traits::get_number_of_primitive_labels()),
	m_contacts_counter_map(Partner_labels_traits::get_number_of_primitive_labels() * 
			       Partner_labels_traits::get_number_of_primitive_labels() * 
			       (Mediator_labels_traits::get_number_of_primitive_labels()+1)),
      m_partner_labels_forest(NULL),
      m_mediator_labels_forest(NULL)
    {
      this->initialize(partners_classifier, mediators_classifier, extras_classifier);
    }

 

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    ~T_Molecular_structure_classifier(void)
    {
      if(this->m_is_internal_model_classifier)
	delete this->m_model_classifier;
      if(this->m_partner_labels_forest != NULL)
	delete this->m_partner_labels_forest;
      if(this->m_mediator_labels_forest != NULL)
	delete this->m_mediator_labels_forest;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Particle_vertex_handle u)const
    {
      assert(u->get_particle().is_partner() || u->get_particle().is_mediator());
      
      if(u->get_particle().is_partner())
	return this->get_index(u->get_particle().get_partner_label());
      else 
	return this->get_index(u->get_particle().get_mediator_label());
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner)const
    {
      assert((*this->m_partner_labels_forest).is_primitive_label(partner));

      return (*this->m_partner_labels_forest).get_num_of_primitive_label(partner);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Mediator_label mediator)const
    {
      assert((*this->m_mediator_labels_forest).is_primitive_label(mediator));

      return Partner_labels_traits::get_number_of_primitive_labels() +
	(*this->m_mediator_labels_forest).get_num_of_primitive_label(mediator);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner_1, Partner_label partner_2)const
    {
      assert((*this->m_partner_labels_forest).is_primitive_label(partner_2));

      return this->get_index(partner_1) + 
	Partner_labels_traits::get_number_of_primitive_labels()*this->get_index(partner_2);

    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
    {
      assert((*this->m_mediator_labels_forest).is_primitive_label(mediator));

      return this->get_index(partner_1, partner_2) + 
	Partner_labels_traits::get_number_of_primitive_labels()*Partner_labels_traits::get_number_of_primitive_labels()*
	((*this->m_mediator_labels_forest).get_num_of_primitive_label(mediator) + 1);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_particles(Partner_label partner, OutputIterator out)const
    {
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    it = (*this->m_partner_labels_forest).primitive_labels_begin(partner);
	  it != (*this->m_partner_labels_forest).primitive_labels_end(partner);
	  it++)
	{
	  unsigned i = this->get_index(*it);
	  for(typename Particle_to_contacts_map::const_iterator
		jt = this->m_particles_to_contacts_map[i].begin();
	      jt != this->m_particles_to_contacts_map[i].end(); jt++)
	    {
	      *out = *(*jt).first;
	      out++;
	    }
	}

      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_particles(Mediator_label mediator, OutputIterator out)const
    {
      for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
	    it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	  it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	  it++)
	{
	  unsigned i = this->get_index(*it);
	  for(typename Particle_to_contacts_map::const_iterator
		jt = this->m_particles_to_contacts_map[i].begin();
	      jt != this->m_particles_to_contacts_map[i].end(); jt++)
	    {
	      *out = *(*jt).first;
	      out++;
	    }
	}

      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_particles_at_interface(Partner_label partner_1, Partner_label partner_2,
			       OutputIterator out)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));
    
      std::set<Particle_vertex_handle_with_order> particles;

      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  {
	    unsigned i_1 = this->get_index(*p1_it);
	    unsigned i_2 = this->get_index(*p2_it);
	    for(typename Particle_to_contacts_map::const_iterator
		  it = this->m_particles_to_contacts_map[i_1].begin();
		it != this->m_particles_to_contacts_map[i_1].end(); it++)
	      if(!(*it).second[i_2].empty())
		particles.insert((*it).first);
	  }

      for(typename std::set<Particle_vertex_handle_with_order>::iterator it = particles.begin(); it != particles.end(); it++)
	*out = **it;
      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_particles_at_interface(Partner_label partner_1, Partner_label partner_2, 
			       Mediator_label mediator, OutputIterator out)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      std::set<Particle_vertex_handle_with_order> particles;

      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
		m_it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	      m_it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	      m_it++)
	    {
	      unsigned i_1 = this->get_index(*p1_it);
	      unsigned i_2 = this->get_index(*p2_it);
	      unsigned i_m = this->get_index(*m_it);
	      for(typename Particle_to_contacts_map::const_iterator
		    it = this->m_particles_to_contacts_map[i_1].begin();
		  it != this->m_particles_to_contacts_map[i_1].end(); it++)
		for(typename Contact_set::const_iterator
		      jt = (*it).second[i_m].begin(); jt != (*it).second[i_m].end(); jt++)
		  {
		    Particle_vertex_handle_with_order p = boost::get<0>((*jt));
		    if(!p->get_particle().is_mediator())
		      p = boost::get<1>((*jt));
		    if(!this->m_particles_to_contacts_map[i_m].find(p)->second[i_2].empty())
		      {
			particles.insert((*it).first);
			break;
		      }
		  }
	    }

      for(typename std::set<Particle_vertex_handle_with_order>::iterator it = particles.begin(); it != particles.end(); it++)
	*out = **it;
      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_particles_at_interface(Mediator_label mediator, Partner_label partner_1, 
			       Partner_label partner_2, OutputIterator out)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      std::set<Particle_vertex_handle_with_order> particles;

      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
		m_it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	      m_it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	      m_it++)
	    {
	      unsigned i_1 = this->get_index(*p1_it);
	      unsigned i_2 = this->get_index(*p2_it);
	      unsigned i_m = this->get_index(*m_it);
	      for(typename Particle_to_contacts_map::const_iterator
		    it = this->m_particles_to_contacts_map[i_m].begin();
		  it != this->m_particles_to_contacts_map[i_m].end(); it++)
		if(!(*it).second[i_1].empty() && !(*it).second[i_2].empty())
		  particles.insert((*it).first);
	    }

      for(typename std::set<Particle_vertex_handle_with_order>::iterator it = particles.begin(); it != particles.end(); it++)
	*out = **it;
      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    MolecularModelClassifier& 
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_model_classifier(void)
    {
      return (*this->m_model_classifier);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    const MolecularModelClassifier& 
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_model_classifier(void)const
    {
      return (*this->m_model_classifier);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    const typename T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Partner_labels_forest& 
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_partners_forest(void)const
    {
      return (*this->m_partner_labels_forest);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    const typename T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::Mediator_labels_forest& 
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_mediators_forest(void)const
    {
      return (*this->m_mediator_labels_forest);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_particles(Partner_label partner)const
    {
      unsigned k = 0;
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    it = (*this->m_partner_labels_forest).primitive_labels_begin(partner);
	  it != (*this->m_partner_labels_forest).primitive_labels_end(partner);
	  it++)
	{
	  unsigned i = this->get_index(*it);
	  k += this->m_particles_to_contacts_map[i].size();
	}
    
      return k;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_particles(Mediator_label mediator)const
    {
      unsigned k = 0;
      for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
	    it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	  it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	  it++)
	{
	  unsigned i = this->get_index(*it);
	  k += this->m_particles_to_contacts_map[i].size();
	}

      return k;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_particles_at_interface(Partner_label partner_1, Partner_label partner_2)const
    {
      std::vector<Particle_vertex_handle> particles;
      this->get_particles_at_interface(partner_1, partner_2, std::back_inserter(particles));
      return particles.size();
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_particles_at_interface(Partner_label partner_1, Partner_label partner_2, 
					 Mediator_label mediator)const
    {
      std::vector<Particle_vertex_handle> particles;
      this->get_particles_at_interface(partner_1, partner_2, mediator, std::back_inserter(particles));
      return particles.size();
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_particles_at_interface(Mediator_label mediator, 
					 Partner_label partner_1, Partner_label partner_2)const
    {
      std::vector<Particle_vertex_handle> particles;
      this->get_particles_at_interface(mediator, partner_1, partner_2, std::back_inserter(particles));
      return particles.size();
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_contacts_at_interface(Partner_label partner_1, Partner_label partner_2,
			      OutputIterator out)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      std::set<Contact_with_order> contacts;

      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  {
	    unsigned i_1 = this->get_index(*p1_it);
	    unsigned i_2 = this->get_index(*p2_it);
	    for(typename Particle_to_contacts_map::const_iterator
		  it = this->m_particles_to_contacts_map[i_1].begin();
		it != this->m_particles_to_contacts_map[i_1].end(); it++)
	      contacts.insert((*it).second[i_2].begin(), (*it).second[i_2].end());
	  }

      for(typename std::set<Contact_with_order>::iterator it = contacts.begin(); it != contacts.end(); it++)
	if(boost::get<0>((*it)) < boost::get<1>((*it)))
	  *out = boost::make_tuple(*boost::get<0>((*it)), *boost::get<1>((*it)));
	else
	  *out = boost::make_tuple(*boost::get<1>((*it)), *boost::get<0>((*it)));
      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_contacts_at_interface(Partner_label partner_1, Partner_label partner_2, 
			      Mediator_label mediator, OutputIterator out)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      std::set<Contact_with_order> contacts;

      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
		m_it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	      m_it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	      m_it++)
	    {
	      unsigned i_1 = this->get_index(*p1_it);
	      unsigned i_2 = this->get_index(*p2_it);
	      unsigned i_m = this->get_index(*m_it);
	      //for each particle in the mediator, if there is at
	      //least one contact with a particle of the 2nd partner,
	      //take the contacts with the 1st partner.
	      for(typename Particle_to_contacts_map::const_iterator
		    it = this->m_particles_to_contacts_map[i_m].begin();
		  it != this->m_particles_to_contacts_map[i_m].end(); it++)
		if(!(*it).second[i_2].empty())
		  contacts.insert((*it).second[i_1].begin(), (*it).second[i_1].end());
	    }


      for(typename std::set<Contact_with_order>::iterator it = contacts.begin(); it != contacts.end(); it++)
	if(boost::get<0>((*it)) < boost::get<1>((*it)))
	  *out = boost::make_tuple(*boost::get<0>((*it)), *boost::get<1>((*it)));
	else
	  *out = boost::make_tuple(*boost::get<1>((*it)), *boost::get<0>((*it)));
      return out;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_contacts_at_interface(Partner_label partner_1, Partner_label partner_2)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      unsigned n = 0;
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  {
	    unsigned i = this->get_index(*p1_it, *p2_it);
	    n += this->m_contacts_counter_map[i];
	  }
      return n;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    unsigned
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_number_of_contacts_at_interface
    (Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
    {
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_1, partner_2));
      assert(!(*this->m_partner_labels_forest).is_ancestor(partner_2, partner_1));

      std::set<Contact_with_order> contacts;
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	    p1_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_1);
	  p1_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_1);
	  p1_it++)
	for(typename Partner_labels_forest::Descendant_primitive_labels_iterator
	      p2_it = (*this->m_partner_labels_forest).primitive_labels_begin(partner_2);
	    p2_it != (*this->m_partner_labels_forest).primitive_labels_end(partner_2);
	    p2_it++)
	  for(typename Mediator_labels_forest::Descendant_primitive_labels_iterator
		m_it = (*this->m_mediator_labels_forest).primitive_labels_begin(mediator);
	      m_it != (*this->m_mediator_labels_forest).primitive_labels_end(mediator);
	      m_it++)
	    this->get_contacts_at_interface(*p1_it, *p2_it, *m_it, std::inserter(contacts, contacts.begin()));
      
      return contacts.size();
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_neighborhood(Particle_vertex_handle particle, OutputIterator out)const
    {
      return (*this->m_model_classifier).get_neighborhood(particle, out);
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    bool
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    has_another_partner(Particle_vertex_handle p, Particle_vertex_handle q)const
    {
      assert(p->get_particle().is_partner());
      assert(q->get_particle().is_mediator());

      Particle_vector particles;
      this->get_neighborhood(q, std::back_inserter(particles));

      for(unsigned i = 0; i < particles.size(); i++)
	{
	  Particle_vertex_handle r = particles[i];

	  if(!(*this->m_model_classifier)(q, r))
	    continue;

	  if(r == p || !r->get_particle().is_partner())
	    continue;
	    
	  if(r->get_particle().get_partner_label() != p->get_particle().get_partner_label())
	    return true;
	}
    
      return false;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    bool
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    has_another_partner(Particle_vertex_handle p, Particle_vertex_handle q, Partner_label partner)const
    {
      assert(p->get_particle().is_partner());
      assert(q->get_particle().is_mediator());

      Particle_vector particles;
      this->get_neighborhood(q, std::back_inserter(particles));

      for(unsigned i = 0; i < particles.size(); i++)
	{
	  Particle_vertex_handle r = particles[i];

	  if(!(*this->m_model_classifier)(q, r))
	    continue;

	  if(r == p || !r->get_particle().is_partner())
	    continue;
	    
	  if(r->get_particle().get_partner_label() == partner)
	    return true;
	}

      return false;
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    bool
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    is_interface_partner_partner_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
    {
      if(p->get_particle().is_partner() && q->get_particle().is_partner())
	return (p->get_particle().get_partner_label() != q->get_particle().get_partner_label());
      else 
	return false;
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    bool
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    is_interface_partner_mediator_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
    {
      if(p->get_particle().is_partner() && q->get_particle().is_mediator())
	return this->has_another_partner(p, q);
      else 
	return false;
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    get_neighborhood(const Contact& contact, 
		     OutputIterator out)const
    {
      return (*this->m_model_classifier).get_neighborhood(boost::get<0>(contact), boost::get<1>(contact), out);
    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    add_particle(Particle_vertex_handle p)
    {
      if(p->get_particle().is_extra())
	return;

      unsigned i = this->get_index(p);

      assert(this->m_particles_to_contacts_map[i].find(p) ==
	     this->m_particles_to_contacts_map[i].end());

      typename Particle_to_contacts_map::iterator 
	found = this->m_particles_to_contacts_map[i].insert
	(std::make_pair(p, Contact_set_vector())).first;

      found->second.reserve(Partner_labels_traits::get_number_of_primitive_labels() + 
			    Mediator_labels_traits::get_number_of_primitive_labels());

      found->second.resize(Partner_labels_traits::get_number_of_primitive_labels() + 
			   Mediator_labels_traits::get_number_of_primitive_labels());

    }
      
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_particle_map(Particle_vertex_handle p, Particle_vertex_handle q)
    {
      assert( p->get_particle().is_partner()  ||  p->get_particle().is_mediator());
      assert( q->get_particle().is_partner()  ||  q->get_particle().is_mediator());
      assert(!p->get_particle().is_mediator() || !q->get_particle().is_mediator());
      
      unsigned i_p = this->get_index(p);

      unsigned i_q = this->get_index(q);

      typename Particle_to_contacts_map::iterator found;
    
      found = this->m_particles_to_contacts_map[i_p].find(p);
      assert(found != this->m_particles_to_contacts_map[i_p].end());

      Contact_with_order c(p, q);
      if(boost::get<1>(c) < boost::get<0>(c))
	c = Contact_with_order(q, p);

      assert(found->second[i_q].find(c) == found->second[i_q].end());
      found->second[i_q].insert(c);
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    template <class InputIterator>
    void
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_particle_map(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	if(this->is_interface_partner_partner_contact( boost::get<0>((*it)), boost::get<1>((*it)))  ||
	   this->is_interface_partner_mediator_contact(boost::get<0>((*it)), boost::get<1>((*it))) ||
	   this->is_interface_partner_mediator_contact(boost::get<1>((*it)), boost::get<0>((*it))))
	  {
	    this->initialize_particle_map(boost::get<0>((*it)), boost::get<1>((*it)));
	    this->initialize_particle_map(boost::get<1>((*it)), boost::get<0>((*it)));
	  }
    }
    
    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize_contacts_counter_map(void)
    {
      for(typename Partner_labels_forest::Primitive_labels_iterator
	    it = (*this->m_partner_labels_forest).primitive_labels_begin();
	  it != (*this->m_partner_labels_forest).primitive_labels_end();
	  it++)
	{
	  typename Partner_labels_forest::Primitive_labels_iterator jt = it;
	  jt++;
	  for(; jt != (*this->m_partner_labels_forest).primitive_labels_end(); jt++)
	    {
	      Contact_vector pp_contacts;
	      this->get_contacts_at_interface(*it, *jt, std::back_inserter(pp_contacts));
	      unsigned i = this->get_index(*it, *jt);
	      this->m_contacts_counter_map[i] = pp_contacts.size();
	      i = this->get_index(*jt, *it);
	      this->m_contacts_counter_map[i] = pp_contacts.size();

	      for(typename Mediator_labels_forest::Primitive_labels_iterator
		    kt = (*this->m_mediator_labels_forest).primitive_labels_begin();
		  kt != (*this->m_mediator_labels_forest).primitive_labels_end();
		  kt++)
		{
		  unsigned i_1 = 
		    this->get_index(*it, *jt, *kt);
		  Contact_vector ppm_contacts_1;
		  this->get_contacts_at_interface(*it, *jt, *kt,
						  std::back_inserter(ppm_contacts_1));

		  this->m_contacts_counter_map[i_1] = ppm_contacts_1.size();
		  unsigned i_2 = 
		    this->get_index(*jt, *it, *kt);
		  Contact_vector ppm_contacts_2;
		  this->get_contacts_at_interface(*jt, *it, *kt,
						  std::back_inserter(ppm_contacts_2));

		  this->m_contacts_counter_map[i_2] = ppm_contacts_2.size();
		}//end iterate over mediators
	    
	    }
	}//end iterate over pairs of partners
    }

    template <class ParticleWithSystemLabelTraits, class MolecularModelClassifier>
    void
    T_Molecular_structure_classifier<ParticleWithSystemLabelTraits, MolecularModelClassifier>::
    initialize(Partner_label_classifier& partners_classifier,
	       Mediator_label_classifier& mediators_classifier,
	       Extra_label_classifier& extras_classifier)
    {
      //initialize the set of particles sorted by labels
      Particle_vector particles;
      (*this->m_model_classifier).get_particles(std::back_inserter(particles));

      for(unsigned i = 0; i < particles.size(); i++)
	particles[i]->get_particle().set_system_label(partners_classifier, mediators_classifier, extras_classifier);
	
      this->m_partner_labels_forest = new Partner_labels_forest();
      this->m_mediator_labels_forest = new Mediator_labels_forest();
      this->m_particles_to_contacts_map.reserve(Partner_labels_traits::get_number_of_primitive_labels() + 
						Mediator_labels_traits::get_number_of_primitive_labels());
      this->m_particles_to_contacts_map.resize(Partner_labels_traits::get_number_of_primitive_labels() + 
					       Mediator_labels_traits::get_number_of_primitive_labels());
      this->m_contacts_counter_map.reserve(Partner_labels_traits::get_number_of_primitive_labels() * 
					   Partner_labels_traits::get_number_of_primitive_labels() * 
					   (Mediator_labels_traits::get_number_of_primitive_labels()+1));
      this->m_contacts_counter_map.resize(Partner_labels_traits::get_number_of_primitive_labels() * 
					  Partner_labels_traits::get_number_of_primitive_labels() * 
					  (Mediator_labels_traits::get_number_of_primitive_labels()+1));

      for(unsigned i = 0; i < particles.size(); i++)
	this->add_particle(particles[i]);
		      
      Contact_vector contacts;
      (*this->m_model_classifier).get_contacts_order_2(std::back_inserter(contacts));
    
      //Add the contacts to the map
      this->initialize_particle_map(contacts.begin(), contacts.end());

      //Initialize the counter of contacts
      this->initialize_contacts_counter_map();

    }

  }//end namespace CSB

}//end namespace SBL

#endif
