#ifndef _CSB_MOLECULAR_INTERFACE_CLASSIFIER_HPP_
#define _CSB_MOLECULAR_INTERFACE_CLASSIFIER_HPP_

//! \file Molecular_interface_classifier.hpp
//!
//! \brief Classify vertices and edges of an alpha-complex of a molecular system.
//!
//! \details Component defining a data structure finalizing the
//! labelling of vertices of an alpha-shape designed for a molecular
//! system with several partners. In particular, it marks water
//! molecules that are at the interface between the partners
//! (interface water molecules), and the ones that are not (bulked
//! water molecules). Furthermore, it facilitates the access to the
//! set of vertices and edges located at the interface between the
//! partners. Dependency level: 1

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _CSB_SYSTEM_LABEL_FOREST_HPP_
#include "CSB/System_label_forest.hpp"
#endif

#ifndef _GT_TRIANGULATION_TOOLBOX_HPP_
#include "GT/Triangulation_toolbox.hpp"
#endif

namespace CSB{

  //List of classes
  template <class AlphaComplexOfMolecularInterfaceTraits>  
  class T_Molecular_interface_classifier;
    
  //! \class T_Molecular_interface_classifier
  //! \brief Mark the Vertex_handle and the Edge of an Alpha_complex of a molecular system.
  //! \tparam _AlphaComplexOfMolecularInterfaceTraits  Traits class defining the Alpha_complex and the Partner_traits for labelling the Vertex_handle of the Alpha_complex.
  template<class _AlphaComplexOfMolecularInterfaceTraits>
  class T_Molecular_interface_classifier
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief Traits class defining the Alpha_complex and the Partner_traits for labelling the Vertex_handle of the Alpha_complex.
    typedef _AlphaComplexOfMolecularInterfaceTraits          AlphaComplexOfMolecularInterfaceTraits;

    //! \brief The class itself.
    typedef T_Molecular_interface_classifier
    <AlphaComplexOfMolecularInterfaceTraits>                 Self;

    //! \brief Forest representing the hierarchy of partners.
    typedef T_System_label_forest
    <typename AlphaComplexOfMolecularInterfaceTraits::
     AtomRepresentation::PartnerLabelTraits>                 Partner_label_forest;

    //! \brief System's label associated to a partner.
    typedef typename Partner_label_forest::System_label      Partner_label;

    //! \brief Forest representing the hierarchy of mediators.
    typedef T_System_label_forest
    <typename AlphaComplexOfMolecularInterfaceTraits::
     AtomRepresentation::MediatorLabelTraits>                Mediator_label_forest;

    //! \brief System's label associated to a mediator.
    typedef typename Mediator_label_forest::System_label     Mediator_label;

    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    Alpha_complex                                            Alpha_complex;

    //! \brief Representation of a vertex in the Alpha_complex.
    typedef typename Alpha_complex::Vertex_handle            Vertex_handle;

  private:

    //! \brief Representation of a cell in the Alpha_complex.
    typedef typename Alpha_complex::Cell_handle              Cell_handle;

    //! \brief Representation of an edge in the triangulation.
    //! \details It is a triple (Cell_handle, int, int), where the two
    //! integers are the indices of its source and target Vertex_handle
    //! in the associated Cell_handle.
    typedef typename Alpha_complex::Edge                     Edge;

    //! \brief Toolbox for utilities on the alpha-complex
    typedef GT::
    T_Triangulation_toolbox<Alpha_complex>                   Alpha_complex_toolbox;

    //! \brief Compare edges with a canonical order between the incident vertices.
    typedef typename Alpha_complex_toolbox::Is_lower_edge    Is_lower_edge;

    //! \brief Set of edges at an interface that are incident to a common vertex.
    typedef std::set<Edge, Is_lower_edge>                    Interface_edge_set;

    //! \brief Set of edges of all interfaces that are incident to a common vertex.
    typedef std::vector<Interface_edge_set>                  Interface_edge_set_vector;

    //! \brief Map all interface vertices with a common system's label to the set of interface edges incident to this vertex.
    typedef std::map<Vertex_handle, 
		     Interface_edge_set_vector>              Interface_vertex_to_edges_map;

    //! \brief Map all interface vertices to the set of interface edges incident to this vertex.
    typedef std::vector<Interface_vertex_to_edges_map>       Label_to_interface_vertex_map;

    //! \brief Count for each interface the number of interface edges in it.
    typedef std::vector<unsigned>                            Interface_counter_vector;

    //! @}
    //! \name Private Types
    //! @{

  private:

    //! @}
    //! \name Attributes
    //! @{

  private:

    //! \brief Pointer to an Alpha_complex of a molecular system.
    //! \details The Alpha_complex has to be initialized externally.
    const Alpha_complex*                    m_alpha_complex_ptr;

    //! \brief The forest of partners.
    Partner_label_forest                    m_partner_label_forest;

    //! \brief The number of primitive partners in the forest.
    unsigned                                m_number_of_primitive_partners;

    //! \brief The forest of mediators.
    Mediator_label_forest                   m_mediator_label_forest;

    //! \brief The number of primitive mediators in the forest.
    unsigned                                m_number_of_primitive_mediators;

    //! \brief Map the vertices classified by label to the set of interface edges incident to these vertices, classified by the label of the second vertex of the edge.
    Label_to_interface_vertex_map           m_iv_to_ie_map;

    //! \brief Map from the interface labels to the number of itnerface edges in this interface.
    Interface_counter_vector                m_ie_counter_map;

    //! @}
    //! \name Constructors
    //! @{

  public:

    //! \brief Default constructor. Note that you have to set the alpha-complex for using it after.
    inline T_Molecular_interface_classifier(void);

    //! \brief Initialize the data structure with an Alpha_complex and build this classifier.
    inline T_Molecular_interface_classifier(const Alpha_complex& alpha_complex);

    //! @}
    //! \name Accessors
    //! @{

  public:

    //! \brief Access to the alpha-complex of this classifier.
    //! \pre The alpha-complex was set.
    inline const Alpha_complex& get_alpha_complex(void)const;

    //! \brief Access to the forest of partners.
    inline const Partner_label_forest& get_partner_label_forest(void)const;

    //! \brief Access to the forest of mediators.
    inline const Mediator_label_forest& get_mediator_label_forest(void)const;

    //! \brief Access to the number of primitive partners.
    inline unsigned get_number_of_primitive_partners(void)const;

    //! \brief Access to the number of primitive mediators.
    inline unsigned get_number_of_primitive_mediators(void)const;

  private:

    //! \brief Return the index in the different maps associated to the label of u.
    inline unsigned get_index(Vertex_handle u)const;

    //! \brief Return the index in the different maps associated to the given partner.
    inline unsigned get_index(Partner_label partner)const;

    //! \brief Return the index in the different maps associated to the given mediator.
    inline unsigned get_index(Mediator_label mediator)const;

    //! \brief Return the index in the different maps associated to the pair of partners.
    inline unsigned get_index(Partner_label partner_1, Partner_label partner_2)const;

    //! \brief Return the index in the different maps associated to the triple (partner, partner, mediator).
    inline unsigned get_index(Partner_label partner_1, Partner_label partner_2, 
			      Mediator_label mediator)const;

    //! @}
    //! \name Interface Edges Accessors
    //! @{

  public:

    //! \brief Get all the interface edges at the bicolor interface (partner_1, partner_2).
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_bicolor_interface(Partner_label partner_1, 
							 Partner_label partner_2, 
							 OutputIterator out)const;

    //! \brief Get all the interface edges at the mediated interface (partner_1, partner_2, mediator) that are incident to partner_1.
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    template <class OutputIterator>
    inline OutputIterator get_edges_with_first_label_at_mediated_interface(Partner_label partner_1, 
									   Partner_label partner_2, 
									   Mediator_label mediator, 
									   OutputIterator out)const;

    //! \brief Get all the interface edges at the mediated interface (partner_1, partner_2, mediator).
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_mediated_interface(Partner_label partner_1, 
							  Partner_label partner_2, 
							  Mediator_label mediator, 
							  OutputIterator out)const;

    //! \brief Get all the interface edges at the tricolor interface (partner_1, partner_2, mediator).
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_tricolor_interface(Partner_label partner_1, 
							  Partner_label partner_2, 
							  Mediator_label mediator, 
							  OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the bicolor interface defined by the label of v and the input partner.
    //! \pre v is in a partner that is not equal to the input partner, nor an ancestor or a child.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_bicolor_interface(Vertex_handle v, 
							 Partner_label partner, 
							 OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the mediated interface defined by the label of v, the input partner and the input mediator.
    //! \pre v is in a partner that is not equal to the input partner, nor an ancestor or a child.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_mediated_interface(Vertex_handle v, 
							  Partner_label partner, 
							  Mediator_label mediator, 
							  OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the mediated interface defined by the label of v, and the two input partners, such that the vertices of all edges that are not v are labelled has partner_1.
    //! \pre v is in a mediator.
    template <class OutputIterator>
    inline OutputIterator get_edges_with_first_label_at_mediated_interface(Vertex_handle v, 
									   Partner_label partner_1, 
									   Partner_label partner_2,
									   OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the mediated interface defined by the label of v, and the two input partners.
    //! \pre v is in a mediator.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_mediated_interface(Vertex_handle v, 
							  Partner_label partner_1, 
							  Partner_label partner_2,
							  OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the tricolor interface defined by the label of v, the input partner and the input mediator.
    //! \pre v is in a partner that is not equal to the input partner, nor an ancestor or a child.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_tricolor_interface(Vertex_handle v, 
							  Partner_label partner, 
							  Mediator_label mediator, 
							  OutputIterator out)const;

    //! \brief Get all the interface edges incident to v at the tricolor interface defined by the label of v, and the two input partners.
    //! \pre v is in a mediator.
    template <class OutputIterator>
    inline OutputIterator get_edges_at_tricolor_interface(Vertex_handle v, 
							  Partner_label partner_1, 
							  Partner_label partner_2, 
							  OutputIterator out)const;
      
    //! @}
    //! \name Interface Edges Counting
    //! @{

  public:

    //! \brief Get the number of edges at the bicolor interface defined by the two partners.
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    inline unsigned get_number_of_edges_at_bicolor_interface(Partner_label partner_1, 
							     Partner_label partner_2)const;
      
    //! \brief Get the number of edges at the mediated interface defined by the two partners and the mediator that are incident to a vertex labelled with partner_1.
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    inline unsigned 
    get_number_of_edges_with_first_label_at_mediated_interface(Partner_label partner_1, 
							       Partner_label partner_2, 
							       Mediator_label mediator)const;

    //! \brief Get the number of edges at the mediated interface defined by the two partners and the mediator.
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    inline unsigned get_number_of_edges_at_mediated_interface(Partner_label partner_1, 
							      Partner_label partner_2, 
							      Mediator_label mediator)const;

    //! \brief Get the number of edges at the tricolor interface defined by the two partners and the mediator.
    //! \pre partner_1 is not equal to or an ancestor of partner_2, and reciprocally.
    inline unsigned get_number_of_edges_at_tricolor_interface(Partner_label partner_1, 
							      Partner_label partner_2, 
							      Mediator_label mediator)const;

    //! @}
    //! \name Queries
    //! @{

  private:

    //! \brief Check that u has potentially another partner than v, regardless the interface.
    //! \pre u is in a mediator.
    inline bool has_another_partner(Vertex_handle u, Vertex_handle v)const;

    //! \brief Check that u has potentially another partner than v, labelled with the input partner, regardless the interface.
    //! \pre u is in a mediator.
    inline bool has_another_partner(Vertex_handle u, Vertex_handle v, Partner_label partner)const;

  public:

    //! \brief Check that u and v are both in different partners p_1 and p_2, such that p_1 is not an ancestor of p_2, and reciprocally.
    inline bool is_interface_partner_partner_edge(Vertex_handle u, Vertex_handle v)const;

    //! \brief Check that u is in a partner and v in a mediator (or the opposite), and that the one in a mediator has also another partner.
    inline bool is_interface_partner_mediator_edge(Vertex_handle u, Vertex_handle v)const;

    //! @}
    //! \name Modifiers
    //! @{

  public:

    //! \brief Set the alpha-complex of the classifier and build the structure. 
    //! \details If an alpha-complex was already set, the classifier is cleaned before. 
    inline void set_alpha_complex(const Alpha_complex& alpha_complex);

    //! \brief Clean the classifier.
    inline void clear(void);

  private:

    //! \brief Clean all the maps and reserve the memory space for them.
    inline void reset(void);

    //! \brief Add the vertex in the map and reserve the memory space for its incident edges.
    inline typename Interface_vertex_to_edges_map::iterator
    initialize_vertex_in_map(Vertex_handle u, unsigned i);

    //! \brief Add to the map the input edge has incident to u and v. 
    //! \details If u or v was not already in the map, it is inserted.
    //! \pre edge is incident to u and v.
    inline void build_interface_vertex_map(const Edge& edge, Vertex_handle u, Vertex_handle v);

    //! \brief Add to the map the input edge twice: one for both incident vertices. 
    inline void build_interface_vertex_map(const Edge& edge);

    //! \brief For each edge in between [begin, end), find the primitive labels of the incident vertices and add the edge to the map if it is an interface edge. 
    template <class InputIterator>
    inline void build_interface_vertex_map(InputIterator begin, InputIterator end);

    //! \brief Count the number of interface edges for each primitive interface and store it. 
    inline void build_interface_edge_counter_map(void);

    //! \brief Build the maps from interface vertices to interface edges, and from primitive interface labels to the number of interface edges.
    inline void build(void);

    //! @}

  };//end class T_Molecular_interface_classifier

    //Implementation

  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_classifier(void)
    : m_alpha_complex_ptr(NULL)
  {
    this->m_number_of_primitive_partners = 
      std::distance(this->m_partner_label_forest.primitive_labels_begin(),
		    this->m_partner_label_forest.primitive_labels_end());
    this->m_number_of_primitive_mediators = 
      std::distance(this->m_mediator_label_forest.primitive_labels_begin(),
		    this->m_mediator_label_forest.primitive_labels_end());
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_classifier(const Alpha_complex& alpha_complex)
    : m_alpha_complex_ptr(&alpha_complex)
  {
    this->m_number_of_primitive_partners = 
      std::distance(this->m_partner_label_forest.primitive_labels_begin(),
		    this->m_partner_label_forest.primitive_labels_end());
    this->m_number_of_primitive_mediators = 
      std::distance(this->m_mediator_label_forest.primitive_labels_begin(),
		    this->m_mediator_label_forest.primitive_labels_end());
    this->build();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  const typename T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  Alpha_complex& 
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_alpha_complex(void)const
  {
    assert(this->m_alpha_complex_ptr != NULL);
    return *this->m_alpha_complex_ptr;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  const typename T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  Partner_label_forest& 
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_partner_label_forest(void)const
  {
    return this->m_partner_label_forest; 
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  const typename T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  Mediator_label_forest& 
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_mediator_label_forest(void)const
  {
    return this->m_mediator_label_forest; 
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_primitive_partners(void)const
  {
    return this->m_number_of_primitive_partners; 
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_primitive_mediators(void)const
  {
    return this->m_number_of_primitive_mediators; 
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Vertex_handle u)const
  {
    assert(u->info().is_partner() || u->info().is_mediator());
      
    if(u->info().is_partner())
      return this->get_index(u->info().get_partner_label());

    else if(u->info().is_mediator())
      return this->get_index(u->info().get_mediator_label());
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner)const
  {
    assert(this->m_partner_label_forest.is_primitive_label(partner));

    return this->m_partner_label_forest.get_num_of_primitive_label(partner);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Mediator_label mediator)const
  {
    assert(this->m_mediator_label_forest.is_primitive_label(mediator));

    return this->m_number_of_primitive_partners +
      this->m_mediator_label_forest.get_num_of_primitive_label(mediator);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner_1, Partner_label partner_2)const
  {
    assert(this->m_partner_label_forest.is_primitive_label(partner_2));

    return this->get_index(partner_1) + 
      this->m_number_of_primitive_partners*this->get_index(partner_2);

  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
  {
    assert(this->m_mediator_label_forest.is_primitive_label(mediator));

    return this->get_index(partner_1, partner_2) + 
      this->m_number_of_primitive_partners*this->m_number_of_primitive_partners*
      (this->m_mediator_label_forest.get_num_of_primitive_label(mediator) + 1);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_bicolor_interface(Partner_label partner_1, Partner_label partner_2,
				 OutputIterator out)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p1_it = this->m_partner_label_forest.primitive_labels_begin(partner_1);
	p1_it != this->m_partner_label_forest.primitive_labels_end(partner_1);
	p1_it++)
      for(typename Partner_label_forest::Out_primitive_system_label_iterator
	    p2_it = this->m_partner_label_forest.primitive_labels_begin(partner_2);
	  p2_it != this->m_partner_label_forest.primitive_labels_end(partner_2);
	  p2_it++)
	{
	  unsigned i_1 = this->get_index(*p1_it);
	  unsigned i_2 = this->get_index(*p2_it);
	  for(typename Interface_vertex_to_edges_map::const_iterator
		it = this->m_iv_to_ie_map[i_1].begin();
	      it != this->m_iv_to_ie_map[i_1].end(); it++)
	    for(typename Interface_edge_set::const_iterator
		  jt = (*it).second[i_2].begin(); jt != (*it).second[i_2].end(); jt++)
	      {
		*out = *jt;
		out++;
	      }
	}
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_with_first_label_at_mediated_interface(Partner_label partner_1, Partner_label partner_2,
						   Mediator_label mediator, OutputIterator out)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p1_it = this->m_partner_label_forest.primitive_labels_begin(partner_1);
	p1_it != this->m_partner_label_forest.primitive_labels_end(partner_1);
	p1_it++)
      for(typename Partner_label_forest::Out_primitive_system_label_iterator
	    p2_it = this->m_partner_label_forest.primitive_labels_begin(partner_2);
	  p2_it != this->m_partner_label_forest.primitive_labels_end(partner_2);
	  p2_it++)
	for(typename Mediator_label_forest::Out_primitive_system_label_iterator
	      m_it = this->m_mediator_label_forest.primitive_labels_begin(mediator);
	    m_it != this->m_mediator_label_forest.primitive_labels_end(mediator);
	    m_it++)
	  {
	    unsigned i_1 = this->get_index(*p1_it);
	    unsigned i_2 = this->get_index(*p2_it);
	    unsigned i_m = this->get_index(*m_it);
	    for(typename Interface_vertex_to_edges_map::const_iterator
		  it = this->m_iv_to_ie_map[i_m].begin();
		it != this->m_iv_to_ie_map[i_m].end(); it++)
	      if(!(*it).second[i_2].empty())
		for(typename Interface_edge_set::const_iterator
		      jt = (*it).second[i_1].begin(); jt != (*it).second[i_1].end(); jt++)
		  {
		    *out = *jt;
		    out++;
		  }
	  }
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_mediated_interface(Partner_label partner_1, Partner_label partner_2,
				  Mediator_label mediator, OutputIterator out)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    out = this->get_edges_with_first_label_at_mediated_interface(partner_1, partner_2, mediator, out);
    out = this->get_edges_with_first_label_at_mediated_interface(partner_2, partner_1, mediator, out);

    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_tricolor_interface(Partner_label partner_1, Partner_label partner_2,
				  Mediator_label mediator, OutputIterator out)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));
      
    out = this->get_edges_at_bicolor_interface(partner_1, partner_2, out);
    out = this->get_edges_at_mediated_interface(partner_1, partner_2, mediator, out);

    return out;
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_bicolor_interface(Vertex_handle v, Partner_label partner,
				 OutputIterator out)const
  {
    assert(v->info().is_partner());
    assert(!this->m_partner_label_forest.is_ancestor_of(v->info().get_partner_label(), partner));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner, v->info().get_partner_label()));

    unsigned i_v = this->get_index(v->info().get_partner_label());
    typename Interface_vertex_to_edges_map::const_iterator 
      found_v = this->m_iv_to_ie_map[i_v].find(v);

    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p_it = this->m_partner_label_forest.primitive_labels_begin(partner);
	p_it != this->m_partner_label_forest.primitive_labels_end(partner);
	p_it++)
      {
	unsigned i_p = this->get_index(*p_it);
	for(typename Interface_edge_set::const_iterator
	      jt = found_v->second[i_p].begin(); jt != found_v->second[i_p].begin(); jt++)
	  {
	    *out = *jt;
	    out++;
	  }
      }
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_mediated_interface(Vertex_handle v, Partner_label partner,
				  Mediator_label mediator, OutputIterator out)const
  {
    assert(v->info().is_partner());
    assert(!this->m_partner_label_forest.is_ancestor_of(v->info().get_partner_label(), partner));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner, v->info().get_partner_label()));

    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p_it = this->m_partner_label_forest.primitive_labels_begin(partner);
	p_it != this->m_partner_label_forest.primitive_labels_end(partner);
	p_it++)
      for(typename Mediator_label_forest::Out_primitive_system_label_iterator
	    m_it = this->m_mediator_label_forest.primitive_labels_begin(mediator);
	  m_it != this->m_mediator_label_forest.primitive_labels_end(mediator);
	  m_it++)
	{
	  unsigned i_m = this->get_index(*m_it);
	  unsigned i_v = this->get_index(v->info().get_partner_label());
	  typename Interface_vertex_to_edges_map::const_iterator 
	    found_v = this->m_iv_to_ie_map[i_v].find(v);
	  for(typename Interface_edge_set::const_iterator
		it = found_v->second[i_m].begin(); it != found_v->second[i_m].begin(); it++)
	    {
	      if((*it).first->vertex((*it).second)->info().is_mediator())
		if(this->has_another_partner((*it).first->vertex((*it).second),
					     (*it).first->vertex((*it).third), 
					     *p_it))
		  {
		    *out = *it;
		    out++;
		  }
	      if((*it).first->vertex((*it).third)->info().is_mediator())
		if(this->has_another_partner((*it).first->vertex((*it).third),
					     (*it).first->vertex((*it).second), 
					     *p_it))
		  {
		    *out = *it;
		    out++;
		  }
	    }
	}
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_with_first_label_at_mediated_interface(Vertex_handle v, 
						   Partner_label partner_1,
						   Partner_label partner_2,
						   OutputIterator out)const
  {
    assert(v->info().is_mediator());
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    unsigned i_v = this->get_index(v->info().get_mediator_label());
    typename Interface_vertex_to_edges_map::const_iterator 
      found_v = this->m_iv_to_ie_map[i_v].find(v);

    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p1_it = this->m_partner_label_forest.primitive_labels_begin(partner_1);
	p1_it != this->m_partner_label_forest.primitive_labels_end(partner_1);
	p1_it++)
      for(typename Partner_label_forest::Out_primitive_system_label_iterator
	    p2_it = this->m_partner_label_forest.primitive_labels_begin(partner_2);
	  p2_it != this->m_partner_label_forest.primitive_labels_end(partner_2);
	  p2_it++)
	{
	  unsigned i_p1 = this->get_index(*p1_it);
	  unsigned i_p2 = this->get_index(*p2_it);
	  if(!found_v->second[i_p2].empty())
	    for(typename Interface_edge_set::const_iterator
		  it = found_v->second[i_p1].begin(); it != found_v->second[i_p1].begin(); it++)
	      {
		*out = *it;
		out++;
	      }
	}

    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_mediated_interface(Vertex_handle v, 
				  Partner_label partner_1,
				  Partner_label partner_2,
				  OutputIterator out)const
  {
    out = this->get_edges_with_first_label_at_mediated_interface(v, partner_1, partner_2, out);
    out = this->get_edges_with_first_label_at_mediated_interface(v, partner_2, partner_1, out);
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_tricolor_interface(Vertex_handle v, 
				  Partner_label partner,
				  Mediator_label mediator,
				  OutputIterator out)const
  {
    out = this->get_edges_at_bicolor_interface(v, partner, out);
    out = this->get_edges_at_mediated_interface(v, partner, mediator, out);
    return out;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_edges_at_tricolor_interface(Vertex_handle v, 
				  Partner_label partner_1,
				  Partner_label partner_2,
				  OutputIterator out)const
  {
    return this->get_edges_at_mediated_interface(v, partner_1, partner_2, out);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges_at_bicolor_interface(Partner_label partner_1, Partner_label partner_2)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    unsigned n = 0;
    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p1_it = this->m_partner_label_forest.primitive_labels_begin(partner_1);
	p1_it != this->m_partner_label_forest.primitive_labels_end(partner_1);
	p1_it++)
      for(typename Partner_label_forest::Out_primitive_system_label_iterator
	    p2_it = this->m_partner_label_forest.primitive_labels_begin(partner_2);
	  p2_it != this->m_partner_label_forest.primitive_labels_end(partner_2);
	  p2_it++)
	{
	  unsigned i = this->get_index(*p1_it, *p2_it);
	  n += this->m_ie_counter_map[i];
	}
    return n;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges_with_first_label_at_mediated_interface
  (Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
  {
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_1, partner_2));
    assert(!this->m_partner_label_forest.is_ancestor_of(partner_2, partner_1));

    unsigned n = 0;
    for(typename Partner_label_forest::Out_primitive_system_label_iterator
	  p1_it = this->m_partner_label_forest.primitive_labels_begin(partner_1);
	p1_it != this->m_partner_label_forest.primitive_labels_end(partner_1);
	p1_it++)
      for(typename Partner_label_forest::Out_primitive_system_label_iterator
	    p2_it = this->m_partner_label_forest.primitive_labels_begin(partner_2);
	  p2_it != this->m_partner_label_forest.primitive_labels_end(partner_2);
	  p2_it++)
	for(typename Mediator_label_forest::Out_primitive_system_label_iterator
	      m_it = this->m_mediator_label_forest.primitive_labels_begin(mediator);
	    m_it != this->m_mediator_label_forest.primitive_labels_end(mediator);
	    m_it++)
	  {
	    unsigned i = this->get_index(*p1_it, *p2_it, *m_it);
	    n += this->m_ie_counter_map[i];
	  }
    return n;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges_at_mediated_interface
  (Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
  {
    return 
      this->get_number_of_edges_with_first_label_at_mediated_interface
      (partner_1, partner_2, mediator) + 
      this->get_number_of_edges_with_first_label_at_mediated_interface
      (partner_2, partner_1, mediator);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges_at_tricolor_interface
  (Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
  {
    return 
      this->get_number_of_edges_at_bicolor_interface
      (partner_1, partner_2) + 
      this->get_number_of_edges_at_mediated_interface
      (partner_1, partner_2, mediator);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  has_another_partner(Vertex_handle u, Vertex_handle v)const
  {
    assert(u->info().is_mediator());
    assert(v->info().is_partner());

    std::vector<Edge> edges;
    this->m_alpha_complex_ptr->finite_incident_edges(u, std::back_inserter(edges));

    for(unsigned i = 0; i < edges.size(); i++)
      if(this->m_alpha_complex_ptr->classify(edges[i]) != Alpha_complex::EXTERIOR)
	{
	  Vertex_handle w = edges[i].first->vertex(edges[i].second);
	  if(w == u || w == v)
	    w = edges[i].first->vertex(edges[i].third);

	  if(w == u || w == v)
	    continue;
	  if(!w->info().is_partner())
	    continue;
	    
	  if(w->info().get_partner_label() != v->info().get_partner_label())
	    return true;
	}

    return false;
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  has_another_partner(Vertex_handle u, Vertex_handle v, Partner_label partner)const
  {
    assert(u->info().is_mediator());
    assert(v->info().is_partner());

    std::vector<Edge> edges;
    this->m_alpha_complex_ptr->finite_incident_edges(u, std::back_inserter(edges));

    for(unsigned i = 0; i < edges.size(); i++)
      if(this->m_alpha_complex_ptr->classify(edges[i]) != Alpha_complex::EXTERIOR)
	{
	  Vertex_handle w = edges[i].first->vertex(edges[i].second);
	  if(w == u || w == v)
	    w = edges[i].first->vertex(edges[i].third);

	  if(w == u || w == v)
	    continue;
	  if(!w->info().is_partner())
	    continue;
	    
	  if(w->info().get_partner_label() == partner)
	    return true;
	}
      
    return false;
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_partner_partner_edge(Vertex_handle u, Vertex_handle v)const
  {
    assert(u->info().is_partner());
    assert(v->info().is_partner());
    return (u->info().get_partner_label() != v->info().get_partner_label());
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_partner_mediator_edge(Vertex_handle u, Vertex_handle v)const
  {
    assert(u->info().is_partner());
    assert(v->info().is_mediator());
    return this->has_another_partner(v, u);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  set_alpha_complex(const Alpha_complex& alpha_complex)
  {
    this->clear();
    this->m_alpha_complex_ptr = &alpha_complex;
    this->build();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  clear(void)
  {
    this->m_alpha_complex_ptr = NULL;
    this->m_iv_to_ie_map.clear();
    this->m_ie_counter_map.clear();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  reset(void)
  {
    unsigned p = this->m_number_of_primitive_partners;
    unsigned m = this->m_number_of_primitive_mediators;

    this->m_iv_to_ie_map.clear();
    this->m_iv_to_ie_map.reserve(p + m);    
    this->m_iv_to_ie_map.resize(p + m);      

    this->m_ie_counter_map.clear();
    this->m_ie_counter_map.reserve(p*p*(m+1));
    this->m_ie_counter_map.resize(p*p*(m+1));
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  Interface_vertex_to_edges_map::iterator
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  initialize_vertex_in_map(Vertex_handle u, unsigned i)
  {
    assert(this->get_index(u) == i);
    assert(this->m_iv_to_ie_map[i].find(u) == this->m_iv_to_ie_map[i].end());

    typename Interface_vertex_to_edges_map::iterator 
      found = this->m_iv_to_ie_map[i].insert
      (std::make_pair(u, Interface_edge_set_vector())).first;

    found->second.reserve(this->m_number_of_primitive_partners + 
			  this->m_number_of_primitive_mediators);

    found->second.resize(this->m_number_of_primitive_partners + 
			 this->m_number_of_primitive_mediators);

    return found;
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  build_interface_vertex_map(const Edge& edge, Vertex_handle u, Vertex_handle v)
  {
    assert( u->info().is_partner()  ||  u->info().is_mediator());
    assert( v->info().is_partner()  ||  v->info().is_mediator());
    assert(!u->info().is_mediator() || !v->info().is_mediator());

    unsigned i_u = this->get_index(u);

    unsigned i_v = this->get_index(v);

    typename Interface_vertex_to_edges_map::iterator found;
    
    found = this->m_iv_to_ie_map[i_u].find(u);
    if(found == this->m_iv_to_ie_map[i_u].end())
      found = this->initialize_vertex_in_map(u, i_u);

    assert(found->second[i_v].find(edge) == found->second[i_v].end());
    found->second[i_v].insert(edge);
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  build_interface_vertex_map(const Edge& edge)
  {
    Vertex_handle u = edge.first->vertex(edge.second);
    Vertex_handle v = edge.first->vertex(edge.third);

    this->build_interface_vertex_map(edge, u, v);
    this->build_interface_vertex_map(edge, v, u);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  build_interface_vertex_map(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if(this->m_alpha_complex_ptr->classify(*it) != Alpha_complex::EXTERIOR)
	{
	  Vertex_handle u = (*it).first->vertex((*it).second);
	  Vertex_handle v = (*it).first->vertex((*it).third);
	  bool is_interface_edge = false;
	  if(u->info().is_partner() && v->info().is_partner())
	    is_interface_edge = this->is_interface_partner_partner_edge(u, v);
	  else if(u->info().is_partner() && v->info().is_mediator())
	    is_interface_edge = this->is_interface_partner_mediator_edge(u, v);
	  else if(u->info().is_mediator() && v->info().is_partner())
	    is_interface_edge = this->is_interface_partner_mediator_edge(v, u);
    

	  if(is_interface_edge)
	    this->build_interface_vertex_map(*it);
	}

  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  build_interface_edge_counter_map(void)
  {
    for(typename Partner_label_forest::Primitive_system_label_iterator
	  it = this->m_partner_label_forest.primitive_labels_begin();
	it != this->m_partner_label_forest.primitive_labels_end();
	it++)
      {
	typename Partner_label_forest::Primitive_system_label_iterator jt = it;
	jt++;
	for(; jt != this->m_partner_label_forest.primitive_labels_end(); jt++)
	  {
	    std::vector<Edge> pp_edges;
	    this->get_edges_at_bicolor_interface(*it, *jt, std::back_inserter(pp_edges));
	    unsigned i = this->get_index(*it, *jt);
	    this->m_ie_counter_map[i] = pp_edges.size();
	    i = this->get_index(*jt, *it);
	    this->m_ie_counter_map[i] = pp_edges.size();
	    for(typename Mediator_label_forest::Primitive_system_label_iterator
		  kt = this->m_mediator_label_forest.primitive_labels_begin();
		kt != this->m_mediator_label_forest.primitive_labels_end();
		kt++)
	      {
		unsigned i_1 = 
		  this->get_index(*it, *jt, *kt);
		std::vector<Edge> ppm_edges_1;
		this->get_edges_with_first_label_at_mediated_interface(*it, *jt, *kt,
								       std::back_inserter(ppm_edges_1));
		this->m_ie_counter_map[i_1] = ppm_edges_1.size();
		unsigned i_2 = 
		  this->get_index(*jt, *it, *kt);
		std::vector<Edge> ppm_edges_2;
		this->get_edges_with_first_label_at_mediated_interface(*jt, *it, *kt,
								       std::back_inserter(ppm_edges_2));
		this->m_ie_counter_map[i_2] = ppm_edges_2.size();
	      }//end iterate over mediators
	    
	  }
      }//end iterate over pairs of partners
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_classifier<AlphaComplexOfMolecularInterfaceTraits>::
  build(void)
  {
    assert(this->m_alpha_complex_ptr != NULL);
    this->reset();
      
    this->build_interface_vertex_map(this->m_alpha_complex_ptr->finite_edges_begin(),
				     this->m_alpha_complex_ptr->finite_edges_end());

    this->build_interface_edge_counter_map();

  }

};//end namespace CSB

#endif
