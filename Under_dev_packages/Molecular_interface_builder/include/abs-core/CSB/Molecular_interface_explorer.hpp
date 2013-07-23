#ifndef _CSB_MOLECULAR_INTERFACE_EXPLORER_HPP_
#define _CSB_MOLECULAR_INTERFACE_EXPLORER_HPP_

//! \file Molecular_interface_explorer.hpp
//!
//! \brief Construct all the primitive interfaces related to a molecular system, and give accesses to all the existing interfaces.
//!
//! \details Dependency level: 1

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_STACK_
#define _STL_STACK_
#include <stack>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CADS_UNION_FIND_ENGINE_HPP_
#include "CADS/Union_find_engine.hpp"
#endif

#ifndef _CSB_MOLECULAR_INTERFACE_CLASSIFIER_HPP_
#include "CSB/Molecular_interface_classifier.hpp"
#endif

#ifndef _CSB_MOLECULAR_INTERFACE_DATA_STRUCTURES_HPP_
#include "CSB/Molecular_interface_data_structures.hpp"
#endif

namespace CSB{
    
  //List of classes
  template <class AlphaComplexOfMolecularInterfaceTraits>
  class T_Molecular_interface_explorer;

    
  //! \class T_Molecular_interface_explorer
  //! \brief Construct all the primitive interfaces associated to a molecular complex represented by an alpha-complex.
  //! \tparam _AlphaComplexOfMolecularInterfaceTraits Traits class defining the alpha complex and molecular interfaces.
  template<class _AlphaComplexOfMolecularInterfaceTraits>
  class T_Molecular_interface_explorer
  {
      
    //! @}
    //! \name Public Types
    //! @{

  public:

    //! \brief Traits class defining the Alpha_complex and the Partner_traits for labelling the Vertex_handle of the Alpha_complex.
    typedef _AlphaComplexOfMolecularInterfaceTraits           AlphaComplexOfMolecularInterfaceTraits;

    //! \brief The class itself.
    typedef T_Molecular_interface_explorer
    <AlphaComplexOfMolecularInterfaceTraits>                  Self;

    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    Alpha_complex                                             Alpha_complex;

    //! \brief Number type used for representing atom coordinates.
    typedef typename Alpha_complex::Geom_traits::FT           FT;

    //! \brief System's label associated to a partner.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    AtomRepresentation::PartnerLabelTraits::System_label     Partner_label;

    //! \brief System's label associated to a partner.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    AtomRepresentation::MediatorLabelTraits::System_label    Mediator_label;

  private:
      
    //! \brief Construction of the alpha-complex.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    Construct_alpha_complex_of_molecular_complex               Construct_alpha_complex_of_molecular_complex;
      
    //! \brief Representation of an edge in the alpha-complex.
    typedef typename Alpha_complex::Edge                      Edge;
      
    //! \brief Representation of a facet in the alpha-complex.
    typedef typename Alpha_complex::Facet                     Facet;
      
    //! \brief Iterator over adjacent facets around an edge in the alpha-complex.
    typedef typename Alpha_complex::Facet_circulator          Facet_circulator;
      
    //! \brief Container of edges representing a connected component of a primitive manifold interface.
    typedef std::vector<Edge>                                 Primitive_interface_connected_component;
      
    //! \brief Container of connected components representing a primitive manifold interface.
    //! \details It contains pointers to these c.c. because we need
    //! to move the c.c. from a container to another one during the
    //! algorithm.
    typedef std::list
    <Primitive_interface_connected_component*>                Primitive_interface;
      
    //! \brief Iterator over the c.c. of a primitive interface
    typedef typename Primitive_interface::iterator            Primitive_interface_iterator;
      
    //! \brief Representation of a tricolor interface by merging all the c.c.
    typedef std::vector
    <Primitive_interface>                                     Merged_primitive_interface;
      
    //! \brief Representation of the m+1 2D matrices of primitive interfaces.
    typedef std::vector
    <Merged_primitive_interface>                              Primitive_interface_matrix;
      
    //! \brief Classifier used as cache for contructing the primitive interfaces.
    typedef T_Molecular_interface_classifier 
    <AlphaComplexOfMolecularInterfaceTraits>                  Molecular_interface_classifier;
      
    //! \brief Predicates and constructions related to the alpha-complex.
    typedef GT::
    T_Triangulation_toolbox<Alpha_complex>                    Alpha_complex_toolbox;

    //! \brief Compare edges with a canonical order between the incident vertices.
    typedef typename Alpha_complex_toolbox::Is_lower_edge     Is_lower_edge;

    //! \brief Sorted set of edges. Used for finding visited edges during the algorithm.
    typedef std::set<Edge, Is_lower_edge>                     Interface_edge_set;

    //! \brief Stack of edges to be visited during the algorithm.
    typedef typename std::stack<Edge>                         Interface_edge_stack;
      
    //! \brief Given a facet and an incident edge, returns the two other edges.
    typedef typename Alpha_complex_toolbox::
    Get_other_two_edges                                       Get_other_two_edges;
      
    //! \brief Compare edges with a canonical order between the incident cells.
    typedef typename Alpha_complex_toolbox::
    Is_lower_facet                                            Is_lower_facet;
      
    //! \brief Union-find structure for merging the connected components.
    typedef typename CADS::T_Union_find_engine
    <Primitive_interface_iterator>                            Union_find_engine;
      
  public:

    //! \brief Wrapper for connected components of an interface.
    typedef T_Molecular_interface_connected_component
    <AlphaComplexOfMolecularInterfaceTraits>                  Molecular_interface_connected_component;
      
    //! \brief Wrapper for connected components of a bicolor interface.
    typedef T_Bicolor_interface
    <Molecular_interface_connected_component>                 Bicolor_interface_connected_component;
      
    //! \brief Base wrapper for a bicolor interface.
    typedef T_Molecular_interface
    <Bicolor_interface_connected_component>                   Bicolor_interface_base;
      
    //! \brief Wrapper for a bicolor interface. It provides iterators, queries and serializors.
    typedef T_Bicolor_interface
    <Bicolor_interface_base>                                  Bicolor_interface;
      
    //! \brief Wrapper for connected components of a mediated interface.
    typedef T_Mediated_interface
    <Molecular_interface_connected_component>                 Mediated_interface_connected_component;
      
    //! \brief Base wrapper for a mediated interface.
    typedef T_Molecular_interface
    <Mediated_interface_connected_component>                  Mediated_interface_base;
      
    //! \brief Wrapper for a mediated interface. It provides iterators, queries and serializors.
    typedef T_Mediated_interface
    <Mediated_interface_base>                                 Mediated_interface;
      
    //! \brief Wrapper for connected components of a tricolor interface.
    typedef T_Tricolor_interface
    <Molecular_interface_connected_component>                 Tricolor_interface_connected_component;
      
    //! \brief Base wrapper for a tricolor interface.
    typedef T_Molecular_interface
    <Tricolor_interface_connected_component>                  Tricolor_interface_base;
      
    //! \brief Wrapper for a tricolor interface. It provides iterators, queries and serializors.
    typedef T_Tricolor_interface
    <Tricolor_interface_base>                                 Tricolor_interface;
      

    //! \name Attributes
    //! @{

  private:

    //! \brief The m+1 2D matrices representing the primitive interfaces.
    Primitive_interface_matrix     m_primitive_interfaces;
      
    //! \brief Pointer to the alpha-complex, that can be constructed internaly or not.
    Alpha_complex*                 m_Ac_ptr;
      
    //! \brief Tag allowing to know if the alpha-complex was constructed internaly.
    bool                           m_is_external;
      
    //! \brief Classifier of interface vertices and edges.
    Molecular_interface_classifier m_classifier;
     
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Default constructor, nothing is initialized.
    inline T_Molecular_interface_explorer(void);
      
    //! \brief Build the explorer for the given alpha-complex.
    inline T_Molecular_interface_explorer(Alpha_complex& Ac);
      
    //! \brief Construct the alpha-complex of the atoms in between [begin ,end) and build the explorer of the resulting alpha-complex.
    //! \param radius It is the added radius to the radius of atoms. By default, it is 0.
    //! \param begin Starts the set of atoms.
    //! \param end Terminates the set of atoms.
    template <class InputIterator>
    inline T_Molecular_interface_explorer(InputIterator begin, InputIterator end, const FT& radius = 0);
      
    //! \brief Construct the alpha-complex of the molecular systems in between [begin ,end) and build the explorer of the resulting alpha-complex.
    //! \param model_selected Number of the model of interest of molecular systems.
    //! \param radius It is the added radius to the radius of atoms. By default, it is 0.
    //! \param begin Starts the set of molecular systems.
    //! \param end Terminates the set of molecular systems
    template <class InputIterator>
    inline T_Molecular_interface_explorer(InputIterator begin, InputIterator end, int model_selected, const FT& radius = 0);

    //! @}
    //! \name Destructors
    //! @{

  public:
      
    //! \brief When constructed internaly, delete the alpha-complex.
    inline ~T_Molecular_interface_explorer(void);
      
    //! @}
    //! \name Accessors
    //! @{
	
  public:
      
    //! \brief Access to the alpha-complex associated to this explorer.
    inline const Alpha_complex& get_alpha_complex(void)const;
      
    //! \brief Access to the bicolor interface with labels (partner_1, partner_2).
    //! \details The cost of accessing this interface is the cost of constructing its connected components.
    inline Bicolor_interface get_bicolor_interface(Partner_label partner_1, Partner_label partner_2);
      
    //! \brief Access to the mediated interface with labels (partner_1, partner_2, mediator).
    //! \details The cost of accessing this interface is the cost of constructing its connected components.
    inline Mediated_interface get_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
    //! \brief Access to the tricolor interface with labels (partner_1, partner_2, mediator).
    //! \details The cost of accessing this interface is the cost of constructing its connected components.
    inline Tricolor_interface get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);

  private:
      
    //! \brief Return the index in the matrices associated to the given partner.
    inline unsigned get_index(Partner_label partner)const;
      
    //! \brief Return the index in the matrices associated to the given mediator.
    inline unsigned get_index(Mediator_label mediator)const;
      
    //! \brief Return the index in the matrices associated to the given partners.
    inline unsigned get_index(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Return the index in the matrices associated to the given partners and mediator.
    inline unsigned get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const;
      
    //! \brief Store in the map all the facets incident to edges in between [begin, end) that are in the connected component of union-find vertex u.
    template<class InputIterator, class UFVertexHandle, class FacetToUFMap>
    inline void get_facets_boarding_interface_edges(UFVertexHandle u, InputIterator begin, InputIterator end, FacetToUFMap& facets)const;
      
    //! @}
    //! \name Modifiers
    //! @{
	
  public:
      
    //! \brief Set an external alpha-complex as this alpha-complex and build this explorer. 
    //! \details If an internal alpha-complex exists, it is deleted.
    inline void set_alpha_complex(Alpha_complex& Ac);
      
    //! \brief Construct the alpha-complex of the atoms in between [begin ,end) and build the explorer of the resulting alpha-complex.
    //! \details If an internal alpha-complex exists, it is deleted.
    //! \param radius It is the added radius to the radius of atoms. By default, it is 0.
    //! \param begin Starts the set of atoms.
    //! \param end Terminates the set of atoms.
    template <class InputIterator>
    inline void set_molecular_complex(InputIterator begin, InputIterator end, const FT& radius = 0);
      
    //! \brief Construct the alpha-complex of the molecular systems in between [begin ,end) and build the explorer of the resulting alpha-complex.
    //! \brief  If an internal alpha-complex exists, it is deleted.
    //! \param model_selected Number of the model of interest of molecular systems.
    //! \param radius It is the added radius to the radius of atoms. By default, it is 0.
    //! \param begin Starts the set of molecular systems.
    //! \param end Terminates the set of molecular systems
    template <class InputIterator>
    inline void set_molecular_complex(InputIterator begin, InputIterator end, int model_selected, const FT& radius = 0);

    //! @}
    //! \name Building
    //! @{
	
  private:
      
    //! \brief Clear all the data structure. If an internal alpha-complex exists, it is deleted.
    inline void clear(void);
      
    //! \brief Clear the matrices of primitive interfaces.
    inline void reset(void);
    
    //! \brief Merge the connected components in the input union find structure.
    template <class UnionFindEngine>
    inline void merge_interfaces(UnionFindEngine& uf)const;
    
    //! \brief Fill the connected component pointed by out with all edges connected to the top edge of the input stack. 
    //! \details When an edge is added, it is erased from the set of unvisited edges.
    template <class OutputIterator>
    inline OutputIterator fill_primitive_interface_connected_component(Interface_edge_set& unvisited_edges,
								       Interface_edge_stack& edge_stack, OutputIterator out)const;
    
    //! \brief Create the primitive bicolor interface container corresponding  to the input partners and fill it with the connected components of edges in between [begin, end).
    template <class InputIterator>
    inline void build_primitive_bicolor_interface(Partner_label partner_1, Partner_label partner_2,
						  InputIterator begin, InputIterator end);
      
    //! \brief Build all the primitive bicolor interfaces with all possible pairs of partners in between [begin, end).
    //! \details If an interface is empty, no interface is constructed.
    template <class InputIterator>
    inline void build_primitive_bicolor_interfaces(InputIterator begin, InputIterator end);
    
    //! \brief Create the primitive mediated interface container corresponding to the input partners and mediator and fill it with the connected components of edges in between [begin, end).
    template <class InputIterator>
    inline void build_primitive_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
						   InputIterator begin, InputIterator end);
      
    //! \brief Build all the primitive mediated interfaces with all possible pairs of partners in between [partners_begin, partners_end) and mediators in between [mediators_begin, mediators_end].
    //! \details If an interface is empty, no interface is constructed.
    template <class InputIteratorPartners, class InputIteratorMediators>
    inline void build_primitive_mediated_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
						    InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end);

    //! \brief Merge the connected components linked with union-find.
    //! \details From a range [begin, end) of union-find vertices in
    //! the same connected component, create one primitive interface
    //! for a bicolor and a mediated interface, and fill them with
    //! the connected components pointed by the union-find vertices.
    template <class InputIterator>
    inline void build_merged_interfaces(InputIterator begin, InputIterator end,
					Merged_primitive_interface& bicolor_interface,
					Merged_primitive_interface& mediated_interface)const;
    
    //! \brief Build the primitive tricolor interface of input partners and mediator by merging the connected components of corresponding bicolor and mediated interfaces using Union-Find.
    inline void build_primitive_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
    //! \brief Build all the primitive tricolor interfaces of all possible pairs of partners in between [partners_begin, partners_end) and mediator in between [mediators_begin, mediators_end).
    template <class InputIteratorPartners, class InputIteratorMediators>
    inline void build_primitive_tricolor_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
						    InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end);
      
    //! \brief Create and build all primitive interfaces.
    inline void build(void);
    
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

  };//end class T_Molecular_interface_explorer

    //Implementation
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_explorer(void)
    : m_Ac_ptr(NULL), m_is_external(false)
  {      
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_explorer(Alpha_complex& Ac)
    : m_Ac_ptr(&Ac), m_is_external(true)
  {   
    this->build();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_explorer(InputIterator begin, InputIterator end, const FT& radius)
    : m_Ac_ptr(new Alpha_complex()), m_is_external(false)
  {   
    Construct_alpha_complex_of_molecular_complex()(begin, end, *this->m_Ac_ptr, radius);
    this->build();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_explorer(InputIterator begin, InputIterator end, int model_selected, const FT& radius)
    : m_Ac_ptr(new Alpha_complex()), m_is_external(false)
  {   
    Construct_alpha_complex_of_molecular_complex()(begin, end, model_selected, *this->m_Ac_ptr, radius);
    this->build();
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  ~T_Molecular_interface_explorer(void)
  {   
    this->clear();
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  const typename T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  Alpha_complex&
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_alpha_complex(void)const
  {
    return *this->m_Ac_ptr;
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::Bicolor_interface
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)
  {
    Merged_primitive_interface interface;
    this->build_hierarchical_bicolor_interface(partner_1, partner_2, std::back_inserter(interface));
    return Bicolor_interface(*this->m_Ac_ptr, partner_1, partner_2, interface[0].begin(), interface[0].end());
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::Mediated_interface
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
  {
    Merged_primitive_interface interface;
    this->build_hierarchical_mediated_interface(partner_1, partner_2, mediator, std::back_inserter(interface));  
    return Mediated_interface(*this->m_Ac_ptr, partner_1, partner_2, mediator, interface[0].begin(), interface[0].end());    
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::Tricolor_interface
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
  {
    Merged_primitive_interface bicolor_interface;
    Merged_primitive_interface mediated_interface;
    this->build_hierarchical_tricolor_interface(partner_1, partner_2, mediator, bicolor_interface, mediated_interface);  
    return Tricolor_interface(*this->m_Ac_ptr, partner_1, partner_2, mediator, 
			      bicolor_interface.begin(), bicolor_interface.end(), 
			      mediated_interface.begin(), mediated_interface.end());           
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner)const
  {
    assert(this->m_classifier.get_partner_label_forest().is_primitive_label(partner));

    return this->m_classifier.get_partner_label_forest().get_num_of_primitive_label(partner);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Mediator_label mediator)const
  {
    assert(this->m_classifier.get_mediator_label_forest().is_primitive_label(mediator));

    return this->m_classifier.get_number_of_primitive_partners() +
      this->m_classifier.get_mediator_label_forest().get_num_of_primitive_label(mediator);
  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner_1, Partner_label partner_2)const
  {
    assert(partner_1 != partner_2);
    assert(this->m_classifier.get_partner_label_forest().is_primitive_label(partner_2));

    if(partner_1 < partner_2)
      return this->get_index(partner_1) + 
	this->m_classifier.get_number_of_primitive_partners()*this->get_index(partner_2);
    else
      return this->get_index(partner_2) + 
	this->m_classifier.get_number_of_primitive_partners()*this->get_index(partner_1);
	

  }

  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_index(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
  {
    assert(this->m_classifier.get_mediator_label_forest().is_primitive_label(mediator));

    return this->get_index(partner_1, partner_2) + 
      this->m_classifier.get_number_of_primitive_partners()*
      this->m_classifier.get_number_of_primitive_partners()*
      (this->m_classifier.get_mediator_label_forest().get_num_of_primitive_label(mediator) + 1);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template<class InputIterator, class UFVertexHandle, class FacetToUFMap>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  get_facets_boarding_interface_edges(UFVertexHandle u, InputIterator begin, InputIterator end, FacetToUFMap& facets)const
  {
    for(InputIterator it = begin; it != end; it++)
      {
	Facet_circulator f_it = this->m_Ac_ptr->incident_facets(*it);
	Facet_circulator f_end= f_it;
	do
	  {
	    facets.insert(std::make_pair(*f_it, u));
	    f_it++;
	  }
	while(f_it != f_end);
      }
	
  }

      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  set_alpha_complex(Alpha_complex& Ac)
  {
    this->clear();
    this->m_Ac_ptr = &Ac;
    this->build();
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  set_molecular_complex(InputIterator begin, InputIterator end, const FT& radius)
  {
    this->clear();
    this->m_Ac_ptr = new Alpha_complex();
    Construct_alpha_complex_of_molecular_complex(begin, end, *this->m_Ac_ptr, radius);
    this->build();
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  set_molecular_complex(InputIterator begin, InputIterator end, int model_selected, const FT& radius)
  {
    this->clear();
    this->m_Ac_ptr = new Alpha_complex();
    Construct_alpha_complex_of_molecular_complex(begin, end, model_selected, *this->m_Ac_ptr, radius);
    this->build();
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  clear(void)
  {
    this->m_classifier.clear();
      
    if(!this->m_is_external && this->m_Ac_ptr != NULL)
      delete this->m_Ac_ptr;
          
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
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  reset(void)
  {
    this->m_classifier.set_alpha_complex(*this->m_Ac_ptr);
      
    unsigned p = this->m_classifier.get_number_of_primitive_partners();
    unsigned m = this->m_classifier.get_number_of_primitive_mediators();
      
    this->m_primitive_interfaces.clear();
    this->m_primitive_interfaces.reserve(p*p*(m+1));
    this->m_primitive_interfaces.resize(p*p*(m+1));
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class UnionFindEngine>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  merge_interfaces(UnionFindEngine& uf)const
  {      
    std::multimap<Facet, typename UnionFindEngine::Vertex_handle, Is_lower_facet> facets(*this->m_Ac_ptr);
    for(unsigned i = 0; i < uf.size(); i++)
      this->get_facets_boarding_interface_edges(uf[i], (*uf[i].get_data())->begin(), (*uf[i].get_data())->end(), facets);
      
    typename std::multimap<Facet, typename UnionFindEngine::Vertex_handle, Is_lower_facet>::iterator begin = facets.begin();
    typename std::multimap<Facet, typename UnionFindEngine::Vertex_handle, Is_lower_facet>::iterator end;
    do
      {
	end = facets.upper_bound(begin->first);
	
	if(std::distance(begin, end) == 0) 
	  continue;
	 
	for(typename std::multimap<Facet, typename UnionFindEngine::Vertex_handle, Is_lower_facet>::iterator it = begin; it != end; it++)
	  uf.union_sets(begin->second, it->second);
	
	begin = end;
      }
    while(end != facets.end());
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>\
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  fill_primitive_interface_connected_component(Interface_edge_set& unvisited_edges,
					       Interface_edge_stack& edge_stack, OutputIterator out)const
  {
    while(!edge_stack.empty())
      {
	Edge e = edge_stack.top();
	edge_stack.pop();
	
	*out = e;
	out++;
	
	Facet_circulator it = this->m_Ac_ptr->incident_facets(e);
	Facet_circulator end = it;
	do
	  {
	    Edge e_1, e_2;
	    Get_other_two_edges()(*it, e, e_1, e_2);
	    
	    typename Interface_edge_set::iterator found_e_1 = unvisited_edges.find(e_1);
	    if(found_e_1 != unvisited_edges.end())
	      {
		edge_stack.push(*found_e_1) ;
		unvisited_edges.erase(found_e_1);
	      }
	    
	    typename Interface_edge_set::iterator found_e_2 = unvisited_edges.find(e_2);
	    if(found_e_2 != unvisited_edges.end())
	      {
		edge_stack.push(*found_e_2) ;
		unvisited_edges.erase(found_e_2);
	      }
	    it++;
	  }
	while(it != end);
	  
      }
    return out;
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_bicolor_interface(Partner_label partner_1, Partner_label partner_2,
				    InputIterator begin, InputIterator end)
  {
    this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].push_back(Primitive_interface());
      
    Interface_edge_set unvisited_edges(begin, end);
      
    while(!unvisited_edges.empty())
      {
	Edge e = *unvisited_edges.begin();
	unvisited_edges.erase(unvisited_edges.begin());
	Interface_edge_stack edge_stack;
	
	Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	edge_stack.push(e);
	this->fill_primitive_interface_connected_component(unvisited_edges, edge_stack, std::back_inserter(*picc));
	this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].back().push_back(picc);
      }
      
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_bicolor_interfaces(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	InputIterator jt = it; jt++;
	for(; jt != end; jt++)
	  if(this->m_classifier.get_number_of_edges_at_bicolor_interface(*it, *jt) > 0)
	    {
	      std::vector<Edge> edges;
	      this->m_classifier.get_edges_at_bicolor_interface(*it, *jt, std::back_inserter(edges));
	      this->build_primitive_bicolor_interface(*it, *jt, edges.begin(), edges.end());
	    }
      }
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
				     InputIterator begin, InputIterator end)
  {      
    this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].push_back(Primitive_interface());
      
    Interface_edge_set unvisited_edges(begin, end);
      
    while(!unvisited_edges.empty())
      {
	Edge e = *unvisited_edges.begin();
	unvisited_edges.erase(unvisited_edges.begin());
	Interface_edge_stack edge_stack;
	
	Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	edge_stack.push(e);
	this->fill_primitive_interface_connected_component(unvisited_edges, edge_stack, std::back_inserter(*picc));
	this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].back().push_back(picc);
      }
      
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIteratorPartners, class InputIteratorMediators>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_mediated_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
				      InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end)
  {
    for(InputIteratorPartners it = partners_begin; it != partners_end; it++)
      {
	InputIteratorPartners jt = it; jt++;
	for(; jt != partners_end; jt++)
	  for(InputIteratorMediators kt = mediators_begin; kt != mediators_end; kt++)
	    if(this->m_classifier.get_number_of_edges_at_mediated_interface(*it, *jt, *kt) > 0)
	      {
		std::vector<Edge> edges;
		this->m_classifier.get_edges_at_mediated_interface(*it, *jt, *kt,
								   std::back_inserter(edges));
		this->build_primitive_mediated_interface(*it, *jt, *kt, edges.begin(), edges.end());
	      }
      }
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_merged_interfaces(InputIterator begin, InputIterator end, 
			  Merged_primitive_interface& bicolor_interface, 
			  Merged_primitive_interface& mediated_interface)const
  {
    if(!bicolor_interface.empty())
      bicolor_interface.push_back(Primitive_interface());
    if(!mediated_interface.empty())
      mediated_interface.push_back(Primitive_interface());
      
    for(InputIterator it = begin; it != end; it++)
      {
	Edge e = (*(*it).get_data())->front();
	if(this->m_classifier.is_interface_partner_partner_edge
	   (e.first->vertex(e.second), e.first->vertex(e.third)))
	  {
	    bicolor_interface.back().push_back(*(*it).get_data());
	    //todo: Here erase does not work, why ?
	    bicolor_interface.front().remove(*(*it).get_data());
	  }
	else
	  {
	    mediated_interface.back().push_back(*(*it).get_data());
	    //todo:  Here erase does not work, why ?
	    mediated_interface.front().remove(*(*it).get_data()); 
	  }
      }
      
  }
            
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
  {
    Union_find_engine uf;
    if(!this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].empty())
      for(Primitive_interface_iterator it = this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].back().begin();
	  it != this->m_primitive_interfaces[this->get_index(partner_1, partner_2)].back().end();
	  it++)
	uf.push_back(it);
    if(!this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].empty())
      for(Primitive_interface_iterator it = this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].back().begin();
	  it != this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)].back().end();
	  it++)
	uf.push_back(it);
      
    if(uf.empty()) 
      return;

    this->merge_interfaces(uf);
      
    typename Union_find_engine::Leader_const_iterator it = uf.leaders_begin();
    it++;
    for(; it != uf.leaders_end(); it++)
      this->build_merged_interfaces(uf.connected_component_begin(*it), uf.connected_component_end(*it),
				    this->m_primitive_interfaces[this->get_index(partner_1, partner_2)],
				    this->m_primitive_interfaces[this->get_index(partner_1, partner_2, mediator)]);
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIteratorPartners, class InputIteratorMediators>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_primitive_tricolor_interfaces(InputIteratorPartners partners_begin, InputIteratorPartners partners_end,
				      InputIteratorMediators mediators_begin, InputIteratorMediators mediators_end)
  {
    for(InputIteratorPartners it = partners_begin; it != partners_end; it++)
      {
	InputIteratorPartners jt = it; jt++;
	for(; jt != partners_end; jt++)
	  for(InputIteratorMediators kt = mediators_begin; kt != mediators_end; kt++)
	    this->build_primitive_tricolor_interface(*it, *jt, *kt);
	    
      }     
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build(void)
  {
    this->reset();
    this->build_primitive_bicolor_interfaces(this->m_classifier.get_partner_label_forest().primitive_labels_begin(),
					     this->m_classifier.get_partner_label_forest().primitive_labels_end());
            
    this->build_primitive_mediated_interfaces(this->m_classifier.get_partner_label_forest().primitive_labels_begin(),
					      this->m_classifier.get_partner_label_forest().primitive_labels_end(),
					      this->m_classifier.get_mediator_label_forest().primitive_labels_begin(),
					      this->m_classifier.get_mediator_label_forest().primitive_labels_end());
      
    this->build_primitive_tricolor_interfaces(this->m_classifier.get_partner_label_forest().primitive_labels_begin(),
					      this->m_classifier.get_partner_label_forest().primitive_labels_end(),
					      this->m_classifier.get_mediator_label_forest().primitive_labels_begin(),
					      this->m_classifier.get_mediator_label_forest().primitive_labels_end()); 
  }
    
    
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_hierarchical_bicolor_interface(Partner_label partner_1, Partner_label partner_2, OutputIterator out)
  {      
    Union_find_engine uf;
    Primitive_interface pi;
      
    for(typename Molecular_interface_classifier::Partner_label_forest::Out_primitive_system_label_iterator
	  p_1_it = this->m_classifier.get_partner_label_forest().primitive_labels_begin(partner_1);
	p_1_it != this->m_classifier.get_partner_label_forest().primitive_labels_end(partner_1);
	p_1_it++)
      for(typename Molecular_interface_classifier::Partner_label_forest::Out_primitive_system_label_iterator
	    p_2_it = this->m_classifier.get_partner_label_forest().primitive_labels_begin(partner_2);
	  p_2_it != this->m_classifier.get_partner_label_forest().primitive_labels_end(partner_2);
	  p_2_it++)
	for(unsigned i = 0; i < this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)].size(); i++)
	  for(Primitive_interface_iterator 
		it = this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)][i].begin();
	      it != this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it)][i].end(); 
	      it++)
	    uf.push_back(it);
	    
    this->merge_interfaces(uf);
      
    for(typename Union_find_engine::Leader_const_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
      {
	Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	for(typename Union_find_engine::Connected_component_const_iterator 
	      jt = uf.connected_component_begin(*it); 
	    jt != uf.connected_component_end(*it);
	    jt++)
	  for(unsigned i = 0; i < (*(*jt).get_data())->size(); i++)
	    picc->push_back((**(*jt).get_data())[i]);
	pi.push_back(picc);
      }
      
    *out = pi;
    out++;
    return out;
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_hierarchical_mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, OutputIterator out)
  {    
    Union_find_engine uf;
    Primitive_interface pi;
      
    for(typename Molecular_interface_classifier::Partner_label_forest::Out_primitive_system_label_iterator
	  p_1_it = this->m_classifier.get_partner_label_forest().primitive_labels_begin(partner_1);
	p_1_it != this->m_classifier.get_partner_label_forest().primitive_labels_end(partner_1);
	p_1_it++)
      for(typename Molecular_interface_classifier::Partner_label_forest::Out_primitive_system_label_iterator
	    p_2_it = this->m_classifier.get_partner_label_forest().primitive_labels_begin(partner_2);
	  p_2_it != this->m_classifier.get_partner_label_forest().primitive_labels_end(partner_2);
	  p_2_it++)
	for(typename Molecular_interface_classifier::Mediator_label_forest::Out_primitive_system_label_iterator
	      m_it = this->m_classifier.get_mediator_label_forest().primitive_labels_begin(mediator);
	    m_it != this->m_classifier.get_mediator_label_forest().primitive_labels_end(mediator);
	    m_it++)
	  for(unsigned i = 0; 
	      i < this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)].size(); 
	      i++)
	    for(Primitive_interface_iterator 
		  it = this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)][i].begin();
		it != this->m_primitive_interfaces[this->get_index(*p_1_it, *p_2_it, *m_it)][i].end(); 
		it++)
	      uf.push_back(it);
	    
    this->merge_interfaces(uf);  
      
    for(typename Union_find_engine::Leader_const_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
      {
	Primitive_interface_connected_component* picc = new Primitive_interface_connected_component();
	for(typename Union_find_engine::Connected_component_const_iterator 
	      jt = uf.connected_component_begin(*it); 
	    jt != uf.connected_component_end(*it);
	    jt++)
	  for(unsigned i = 0; i < (*(*jt).get_data())->size(); i++)
	    picc->push_back((**(*jt).get_data())[i]);
	pi.push_back(picc);
      }
      
    *out = pi;
    out++;         
    return out;
  }
            
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_explorer<AlphaComplexOfMolecularInterfaceTraits>::
  build_hierarchical_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, 
					Merged_primitive_interface& bicolor_interface,
					Merged_primitive_interface& mediated_interface)
  {      
    if(bicolor_interface.empty())
      this->build_hierarchical_bicolor_interface(partner_1, partner_2, std::back_inserter(bicolor_interface));
    if(mediated_interface.empty())
      this->build_hierarchical_mediated_interface(partner_1, partner_2, mediator, std::back_inserter(mediated_interface));
      
    Union_find_engine uf;
    for(unsigned i = 0; i < bicolor_interface.size(); i++)
      for(Primitive_interface_iterator it = bicolor_interface[i].begin(); it != bicolor_interface[i].end(); it++)
	uf.push_back(it);
    for(unsigned i = 0; i < mediated_interface.size(); i++)
      for(Primitive_interface_iterator it = mediated_interface[i].begin(); it != mediated_interface[i].end(); it++)
	uf.push_back(it);
      
    this->merge_interfaces(uf);
      
    typename Union_find_engine::Leader_const_iterator it = uf.leaders_begin();
    it++;
    for(; it != uf.leaders_end(); it++)
      this->build_merged_interfaces(uf.connected_component_begin(*it), uf.connected_component_end(*it),
				    bicolor_interface, mediated_interface);
      
  }

};//end namespace CSB

#endif
