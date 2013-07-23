#ifndef _CSB_MOLECULAR_INTERFACE_DATA_STRUCTURES_HPP_
#define _CSB_MOLECULAR_INTERFACE_DATA_STRUCTURES_HPP_

//! \file Molecular_interface_data_structures.hpp
//!
//! \brief Data structures encoding the interface between different systems of a molecular complex.
//!
//! \details Dependency level: 2

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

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

#ifndef _UTILS_CONTAINER_OF_CONTAINER_ITERATOR_HPP_
#include "Utils/Container_of_container_iterator.hpp" 
#endif

#ifndef _GT_TRIANGULATION_TOOLBOX_HPP_
#include "GT/Triangulation_toolbox.hpp"
#endif

#ifndef _GT_SERIALIZED_REGULAR_TRIANGULATION_TOOLBOX_HPP_
#include "GT/Serialized_regular_triangulation_toolbox.hpp"
#endif

#ifndef _CSB_SYSTEM_LABEL_FOREST_HPP_
#include "CSB/System_label_forest.hpp"
#endif

namespace CSB{


  //List of classes
  template <class AlphaComplexOfMolecularInterfaceTraits> 
  class T_Molecular_interface_connected_component;
  template <class MolecularInterfaceConnectedComponent> class T_Molecular_interface;
  template <class MolecularInterface> class T_Bicolor_interface;
  template <class MolecularInterface> class T_Mediated_interface;
  template <class MolecularInterface> class T_Tricolor_interface;
    
  //! \brief Container for interfaces Edge of the Alpha_complex that are connected and share the same interface.
  //! \details It is designed as a stl vector of Edge of the Alpha_complex.
  //! \tparam _AlphaComplexOfMolecularInterfaceTraits Traits class defining the Alpha_complex and the Partner_label_traits.
  template<class _AlphaComplexOfMolecularInterfaceTraits>
  class T_Molecular_interface_connected_component : 
    protected std::vector<typename _AlphaComplexOfMolecularInterfaceTraits::Alpha_complex::Edge>
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief Traits class defining the Alpha_complex and the Partner_traits for labelling the Vertex_handle of the Alpha_complex.
    typedef _AlphaComplexOfMolecularInterfaceTraits                         AlphaComplexOfMolecularInterfaceTraits;

    //! \brief The class itself.
    typedef T_Molecular_interface_connected_component
    <AlphaComplexOfMolecularInterfaceTraits>                                Self;

    //! \brief Base of this class, that is a stl vector of Edge.
    typedef std::vector
    <typename AlphaComplexOfMolecularInterfaceTraits::Alpha_complex::Edge>  Base;

    //! \brief Rerpesentation of an edge in the alpha-complex.
    //! \details It is represented as a triple (cell, i, j), where
    //! cell is a bounding cell the edge, and i and j are the
    //! indices of the vertices bounding the edge in the cell.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    Alpha_complex::Edge                                                     Edge;
      
    //! \brief Traits class providing the labels for the partners.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    AtomRepresentation::PartnerLabelTraits                                  PartnerLabelTraits;

    //! \brief Forest representing the hierarchy of partners.
    typedef T_System_label_forest<PartnerLabelTraits>                       Partner_label_forest;
      
    //! \brief System's label associated to a partner.
    typedef typename PartnerLabelTraits::System_label                       Partner_label;
      
    //! \brief Traits class providing the labels for the mediators.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::
    AtomRepresentation::MediatorLabelTraits                                 MediatorLabelTraits;
      
    //! \brief Forest representing the hierarchy of mediators.
    typedef T_System_label_forest<MediatorLabelTraits>                      Mediator_label_forest;
      
    //! \brief System's label associated to a mediator.
    typedef typename MediatorLabelTraits::System_label                      Mediator_label;
      
    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename AlphaComplexOfMolecularInterfaceTraits::Alpha_complex  Alpha_complex;
     
    //! \brief Number type used for representing atom coordinates.
    typedef typename Alpha_complex::Geom_traits::FT                         FT;

  private:
      
    //! \brief Representation of a vertex in the alpha-complex.
    typedef typename Alpha_complex::Vertex_handle                           Vertex_handle;
      
    //! \brief Representation of a cell in the alpha-complex.
    typedef typename Alpha_complex::Cell_handle                             Cell_handle;
     
    //! \brief Representation of a facet in the alpha-complex.
    typedef typename Alpha_complex::Facet                                   Facet;
     
    //! \brief Iterator over adjacent facets around an edge in the alpha-complex.
    typedef typename Alpha_complex::Facet_circulator                        Facet_circulator;
      
  public:
     
    //! \brief Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
    struct Have_labels;
      
    //! \brief Predicates and constructions related to the alpha-complex.
    typedef GT::T_Triangulation_toolbox<Alpha_complex>                      Alpha_complex_toolbox;
     
    //! \brief Return the dual of an edge in the alpha-complex, that is a Voronoi face.
    typedef typename Alpha_complex_toolbox::Get_dual_of_edge                Get_dual_of_edge;
          
    //! \brief Compare edges with a canonical order between the incident cells.
    typedef typename Alpha_complex_toolbox::Is_lower_facet                  Is_lower_facet;
     
    //! \brief Return the dual of a facet in the alpha-complex, that is a Voronoi edge.
    typedef typename Alpha_complex_toolbox::Get_dual_of_facet               Get_dual_of_facet;
      
    //! \brief Iterator over the interface edges of this connected component.
    typedef typename Base::const_iterator                                   Interface_edge_iterator;
     
    //! \brief Iterator over the Voronoi faces of the connected component.
    typedef boost::transform_iterator
    <Get_dual_of_edge, Interface_edge_iterator>                             Voronoi_face_iterator;
     
    //! \brief List of alpha-complex facets bording this connected component.
    typedef typename std::list<Facet>                                       Facet_list;
      
    //! \brief Iterator over the bording facets of this connected component.
    typedef typename Facet_list::const_iterator                             Border_facet_iterator;
     
    //! \brief Iterator over the bording Voronoi edges of this connected component.
    typedef boost::transform_iterator
    <Get_dual_of_facet, Border_facet_iterator>                              Voronoi_border_edge_iterator;
     
    //! \brief The set of interface vertices in this connected component.
    typedef typename std::set<Vertex_handle>                                Vertex_set;
      
    //! \brief Iterator over the interface vertices in this connected component.
    typedef typename Vertex_set::const_iterator                             Vertex_iterator;  
     
    //! \brief Iterator over interface edges of this connected component having an ancestor of or equal given pair of labels. 
    typedef boost::filter_iterator
    <Have_labels, Interface_edge_iterator>                                  Interface_label_edge_iterator;  
     
    //! \brief Iterator over interface vertices of this connected component having an ancestor of or equal given label.
    typedef boost::filter_iterator
    <Have_labels, Vertex_iterator>                                          Interface_label_vertex_iterator;   
     
  private:

    //! \brief Given a facet and an incident edge, returns the two other edges.
    typedef typename Alpha_complex_toolbox::Get_other_two_edges             Get_other_two_edges;

    //! \brief Return the exact area of the dual of an alpha-complex edge.
    typedef typename Alpha_complex_toolbox::Get_area_of_dual_of_edge        Get_area_of_dual_of_edge;
     
    //! \brief Return the squared length of the dual of an alpha-complex facet.
    //! \details The dual of the facet has to be finite.
    typedef typename Alpha_complex_toolbox::
    Get_squared_length_of_dual_of_facet                                     Get_squared_length_of_dual_of_facet;
     
    //! \brief Toolbox for serializing alpha complex objects.
    typedef GT::
    T_Serialized_regular_triangulation_toolbox<Alpha_complex>               Serialized_alpha_complex_toolbox;
     
    //! \brief Serialized vertex of the alpha-complex, with its serialized attached info.
    typedef typename Serialized_alpha_complex_toolbox::
    Serialized_vertex_with_info                                             Serialized_vertex_with_info;
     
    //! \brief Serialized Voronoi face, with the serialized info attached the alpha-complex vertices bounding the dual of the face.
    typedef typename Serialized_alpha_complex_toolbox::
    template Serialized_Voronoi_face<Serialized_vertex_with_info>           Serialized_Voronoi_face;
     
    //! \brief Serialized Voronoi edge, with the serialized info attached the alpha-complex vertices bounding the dual of the edge.
    typedef typename Serialized_alpha_complex_toolbox::
    template Serialized_Voronoi_edge<Serialized_vertex_with_info>           Serialized_Voronoi_edge;
     
    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief Pointer to the alpha-complex.
    const Alpha_complex*  m_Ac_ptr;
      
    //! \brief The set of bording facets.
    Facet_list            m_facets;
      
    //! \brief The set of interface vertices.
    Vertex_set            m_vertices;
      
    //! \brief Forest of partners.
    Partner_label_forest  m_pforest;
      
    //! \brief Forest of mediators.
    Mediator_label_forest m_mforest;

    //! \brief Cache for the total area of this connected component.
    FT                    m_area;

    //! \brief Cache for the total perimeter (as double) of this connected component.
    double                m_approx_perimeter;
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Default constructor. Do not initialize anything.
    inline T_Molecular_interface_connected_component(void);
      
    //! \brief Constructor used for bicolor and mediated interface connected components.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end) and construct the
    //! set of interface vertices. Note that the set of bording
    //! facets cannot be constructed since there may be an ambiguity
    //! on the labels depending they are hierarchical or
    //! primitives. This constructor is used when the user does not
    //! want to precise if the interface is bicolor or mediated.
    template <class InputIterator>
    inline T_Molecular_interface_connected_component(const Alpha_complex& Ac,
						     InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for bicolor interface connected components.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end), ensure that the two
    //! input partners are ancestors of labels of interface edges,
    //! and construct the set of bording facets and interface vertices.
    template <class InputIterator>
    inline T_Molecular_interface_connected_component(const Alpha_complex& Ac,
						     Partner_label partner_1, Partner_label partner_2,
						     InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for mediated interface connected components.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end), ensure that the two
    //! input partners and the mediator are ancestors of labels of interface edges,
    //! and construct the set of bording facets and interface vertices.
    template <class InputIterator>
    inline T_Molecular_interface_connected_component(const Alpha_complex& Ac,
						     Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
						     InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for tricolor interface connected components.
    //! \details It initializes the alpha-complex, store all bicolor
    //! interface edges in between [begin_1, end_1) and all mediated
    //! interface edges in between [begin_2, end_2), and construct
    //! the set of interface vertices. Note that the set of bording
    //! facets cannot be constructed since there may be an ambiguity
    //! on the labels depending they are hierarchical or
    //! primitives. This constructor is used when the user does not
    //! want to precise that this is a tricolor interface.
    template <class InputIterator1, class InputIterator2>
    inline T_Molecular_interface_connected_component(const Alpha_complex& Ac,
						     InputIterator1 begin_1, InputIterator1 end_1, 
						     InputIterator2 begin_2, InputIterator2 end_2);

    //! \brief Constructor used for tricolor interface connected components.
    //! \details It initializes the alpha-complex, store all bicolor
    //! interface edges in between [begin_1, end_1) and all mediated
    //! interface edges in between [begin_2, end_2), ensure that the
    //! two input partners are ancestors of labels of interface
    //! edges, and construct the set of bording facets and interface
    //! vertices.
    template <class InputIterator1, class InputIterator2>
    inline T_Molecular_interface_connected_component(const Alpha_complex& Ac,
						     Partner_label partner_1, 
						     Partner_label partner_2,
						     Mediator_label mediator,
						     InputIterator1 begin_1, InputIterator1 end_1, 
						     InputIterator2 begin_2, InputIterator2 end_2);
      
    //! @}
    //! \name Accessors
    //! @{
      
  private:
      
    //! \brief Construct the set of facets incident to bicolor edges in between [begin, end) with labels having ancestors as partner_1 and partner_2.
    template <class InputIterator>
    inline void get_interface_facets(Partner_label partner_1,
				     Partner_label partner_2, 
				     InputIterator begin, InputIterator end, 
				     Facet_list& facets);
      
    //! \brief Construct the set of facets incident to mediated edges in between [begin, end) with labels having ancestors as mediator and (partner_1 or partner_2).
    template <class InputIterator>
    inline void get_interface_facets(Mediator_label mediator, 
				     Partner_label partner_1,
				     Partner_label partner_2,
				     InputIterator begin, InputIterator end, 
				     Facet_list& facets);
      
    //! \brief Construct the set of facets incident to interface edges in between [begin, end) with labels having ancestors as two of the three input labels.
    template <class InputIterator>
    inline void get_interface_facets(Partner_label partner_1,
				     Partner_label partner_2,
				     Mediator_label mediator, 
				     InputIterator begin, InputIterator end, 
				     Facet_list& facets);
      
  public:
      
    //! \brief Access to the number of interface vertices of the connected component.
    inline unsigned get_number_of_vertices(void)const;
      
    //! \brief Access to the number of interface vertices with a label having partner as ancestor.
    inline unsigned get_number_of_vertices(Partner_label partner)const;
      
    //! \brief Access to the number of interface vertices with a label having mediator as ancestor.
    inline unsigned get_number_of_vertices(Mediator_label mediator)const;
      
    //! \brief Access to the number of interface edges in the connected component.
    inline unsigned get_number_of_edges(void)const;
      
    //! \brief Access to the number of bicolor edges with labels having the input labels as ancestors.
    inline unsigned get_number_of_edges(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Access to the number of mediated edges with labels having the input labels as ancestors.
    inline unsigned get_number_of_edges(Partner_label partner, Mediator_label mediator)const;
      
    //! \brief Access to the number of bording facets in the connected component.
    inline unsigned get_number_of_facets(void)const;
      
    //! \brief Access to the total area of the connected component.
    inline FT get_area(void)const;
      
    //! \brief Access to the total perimeter of the connected component.
    //! \details Since the perimeter is computed from the squared
    //! length of the bounding Voronoi edges, it is returned as an
    //! approximation.
    inline double get_approximated_perimeter(void)const;
      
    //! \brief Access to the exact perimeter of the connected component.
    //! \details It computes the exact length of each Voronoi edge
    //! bounding the connected component: the cost of computing this
    //! perimeter is the cost of computing each length.
    template <class NT> inline NT get_perimeter(void)const;
      
    //! @}
    //! \name Queries
    //! @{
      
  private:
      
    //! \brief Check that a vertex v has a partner with an child of the input label.
    inline bool has_partner(Vertex_handle v, Partner_label partner)const;
      
    //! \brief Check that the input label is an ancestor or equal to the label of v.
    inline bool is_ancestor_or_equal_label(Partner_label partner, Vertex_handle v)const;
      
    //! \brief Check that the input label is an ancestor or equal to the label of v.
    inline bool is_ancestor_or_equal_label(Mediator_label mediator, Vertex_handle v)const;
      
    //! \brief Check that the input edge has labels that are children of the input labels.
    inline bool is_interface_edge(const Edge& edge, 
				  Partner_label partner_1,
				  Partner_label partner_2)const;
      
    //! \brief Check that the input edge has labels that are children of the first input partner and the input mediator, such that the edge is in the mediated interface described by the three labels.
    inline bool is_interface_edge(const Edge& edge, 
				  Partner_label partner_1,
				  Mediator_label mediator,
				  Partner_label partner_2)const;
      
    //! \brief Check that the input edge has labels that are children of on of the input partners and the input mediator, such that the edge is in the mediated interface described by the three labels.
    inline bool is_interface_edge(const Edge& edge, 
				  Mediator_label mediator,
				  Partner_label partner_1,
				  Partner_label partner_2)const;
      
    //! \brief Check that the input edge has labels that are children of on of the input partners and the input mediator, such that the edge is in the tricolor interface described by the three labels.
    inline bool is_interface_edge(const Edge& edge, 
				  Partner_label partner_1,
				  Partner_label partner_2,
				  Mediator_label mediator)const;
      
  public:
      
    //! \brief Check that the connected component is empty of interface edges.
    inline bool is_empty(void)const;
      
    //! @}
    //! \name Traversal
    //! @{
      
  public:
      
    //! \brief Starts the set of alpha-complex edges in the connected component.
    inline Interface_edge_iterator interface_edges_begin(void)const;
      
    //! \brief Terminates the set of alpha-complex edges in the connected component.
    inline Interface_edge_iterator interface_edges_end(void)const;
      
    //! \brief Starts the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_begin(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Starts the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_begin(Partner_label partner, Mediator_label mediator)const;
      
    //! \brief Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_end(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_end(Partner_label partner, Mediator_label mediator)const;
            
    //! \brief Starts the set of Voronoi faces of this connected component.
    inline Voronoi_face_iterator Voronoi_faces_begin(void)const;
      
    //! \brief Terminates the set of Voronoi faces of this connected component.
    inline Voronoi_face_iterator Voronoi_faces_end(void)const;
      
    //! \brief Starts the set of bording facets of this connected component.
    inline Border_facet_iterator border_facets_begin(void)const;
      
    //! \brief Terminates the set of bording facets of this connected component.
    inline Border_facet_iterator border_facets_end(void)const;
      
    //! \brief Starts the set of bording Voronoi edges of this connected component.
    inline Voronoi_border_edge_iterator Voronoi_border_edges_begin(void)const;
      
    //! \brief Terminates the set of bording Voronoi edges of this connected component.
    inline Voronoi_border_edge_iterator Voronoi_border_edges_end(void)const;
      
    //! \brief Starts the set of interface vertices of this connected component.
    inline Vertex_iterator interface_vertices_begin(void)const;
      
    //! \brief Terminates the set of interface vertices of this connected component.
    inline Vertex_iterator interface_vertices_end(void)const;
      
    //! \brief Starts the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_begin(Partner_label partner)const;
      
    //! \brief Starts the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_begin(Mediator_label mediator)const;
      
    //! \brief Terminates the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_end(Partner_label partner)const;
      
    //! \brief Terminates the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_end(Mediator_label mediator)const;
      
    //! @}
    //! \name Modifiers
    //! @{
      
  private:
                  
    //! \brief Simply push the interface edges in between [begin, end).
    template <class InputIterator>
    inline void push_back(InputIterator begin, InputIterator end);
      
    //! \brief Compute the set of bording facets of this interface considering the input labels, and store them.
    inline void set_interface_facets(Partner_label partner_1,
				     Partner_label partner_2);
      
    //! \brief Compute the set of bording facets of this interface considering the input labels, and store them.
    inline void set_interface_facets(Mediator_label mediator,
				     Partner_label  partner_1,
				     Partner_label partner_2);
      
    //! \brief Compute the set of bording facets of this interface considering the input labels, and store them.
    inline void set_interface_facets(Partner_label  partner_1,
				     Partner_label  partner_2,
				     Mediator_label mediator);
      
    //! \brief Compute the set of interface vertices and store them.
    inline void set_interface_vertices(void);
      
    //! @}
    //! \name Serialization
    //! @{
      
  public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();
      
    //! @}       
            
  };

  //! \class T_Molecular_interface
  //! \brief Container for Molecular interface connected components that share the same interface.
  //! \details It is designed as a stl vector of T_Molecular_interface_connected_component.
  //! \tparam _MolecularInterfaceConnectedComponent ...
  template<class _MolecularInterfaceConnectedComponent>
  class T_Molecular_interface: 
    protected std::vector<_MolecularInterfaceConnectedComponent>
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief Representation of a connected component of this interface.
    typedef _MolecularInterfaceConnectedComponent                          MolecularInterfaceConnectedComponent;

    //! \brief The class itself.
    typedef T_Molecular_interface
    <MolecularInterfaceConnectedComponent>                                 Self;

    //! \brief Base class of this interface, that a stl vector of connected components.
    typedef std::vector<MolecularInterfaceConnectedComponent>              Base;

    //! \brief Traits class providing the labels for the partners.
    typedef typename MolecularInterfaceConnectedComponent::
    PartnerLabelTraits                                                     PartnerLabelTraits;

    //! \brief System's label associated to a partner.
    typedef typename MolecularInterfaceConnectedComponent::Partner_label   Partner_label;

    //! \brief Traits class providing the labels for the mediators.
    typedef typename MolecularInterfaceConnectedComponent::
    MediatorLabelTraits                                                    MediatorLabelTraits;
      
    //! \brief System's label associated to a mediator.
    typedef typename MolecularInterfaceConnectedComponent::Mediator_label  Mediator_label;
     
    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename MolecularInterfaceConnectedComponent::Alpha_complex   Alpha_complex;
     
    //! \brief Number type used for representing atom coordinates.
    typedef typename MolecularInterfaceConnectedComponent::FT              FT;
     
    //! \brief Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
    typedef typename MolecularInterfaceConnectedComponent::Have_labels     Have_labels;
          
    //! \brief Return the dual of an edge in the alpha-complex, that is a Voronoi face.
    typedef typename MolecularInterfaceConnectedComponent::
    Get_dual_of_edge                                                       Get_dual_of_edge;
     
    //! \brief Return the dual of a facet in the alpha-complex, that is a Voronoi edge.
    typedef typename MolecularInterfaceConnectedComponent::
    Get_dual_of_facet                                                      Get_dual_of_facet;
     
    //! \brief Iterator over the list of connected components.
    typedef typename Base::const_iterator                                  Connected_component_iterator;
     
    //! \brief Iterator starting the interface edges in a connected component.
    struct Interface_edges_begin_iterator
    {
      typename MolecularInterfaceConnectedComponent::Interface_edge_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.interface_edges_begin();
      }
    };
     
    //! \brief Iterator terminating the interface edges in a connected component.
    struct Interface_edges_end_iterator
    {
      typename MolecularInterfaceConnectedComponent::Interface_edge_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.interface_edges_end();
      }
    };

    //! \brief Iterator over the interface edges in all connected components.
    typedef Utils::T_Container_of_container_iterator
    <Connected_component_iterator,
     typename MolecularInterfaceConnectedComponent::Interface_edge_iterator,
     Interface_edges_begin_iterator, Interface_edges_end_iterator>        Interface_edge_iterator;
          
    //! \brief Iterator starting the border facets in a connected component.
    struct Border_facets_begin_iterator
    {
      typename MolecularInterfaceConnectedComponent::Border_facet_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.border_facets_begin();
      }
    };
     
    //! \brief Iterator terminating the border facets in a connected component.
    struct Border_facets_end_iterator
    {
      typename MolecularInterfaceConnectedComponent::Border_facet_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.border_facets_end();
      }
    };

    //! \brief Iterator over the border facets in all connected components.
    typedef Utils::T_Container_of_container_iterator
    <Connected_component_iterator,
     typename MolecularInterfaceConnectedComponent::Border_facet_iterator,
     Border_facets_begin_iterator, Border_facets_end_iterator>            Border_facet_iterator;
               
    //! \brief Iterator starting the interface vertices in a connected component.
    struct Vertices_begin_iterator
    {
      typename MolecularInterfaceConnectedComponent::Vertex_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.interface_vertices_begin();
      }
    };
     
    //! \brief Iterator terminating the interface vertices in a connected component.
    struct Vertices_end_iterator
    {
      typename MolecularInterfaceConnectedComponent::Vertex_iterator
      operator()(const MolecularInterfaceConnectedComponent& cc)const
      {
	return cc.interface_vertices_end();
      }
    };

    //! \brief Iterator over the vertices in all connected components.
    typedef Utils::T_Container_of_container_iterator
    <Connected_component_iterator,
     typename MolecularInterfaceConnectedComponent::Vertex_iterator,
     Vertices_begin_iterator, Vertices_end_iterator>                      Vertex_iterator;
     
    //! \brief Iterator over the Voronoi faces in all connected components.
    typedef boost::transform_iterator
    <Get_dual_of_edge, Interface_edge_iterator>                            Voronoi_face_iterator;
     
    //! \brief Iterator over the Voronoi edges in all connected components.
    typedef boost::transform_iterator
    <Get_dual_of_facet, Border_facet_iterator>                             Voronoi_border_edge_iterator;
     
    //! \brief Iterator over the vertices in all connected components with a label having as ancestor a given label.
    typedef boost::filter_iterator<Have_labels, Vertex_iterator>           Interface_label_vertex_iterator;
     
    //! \brief Iterator over the edges in all connected components with labels having as ancestors the given labels.
    typedef boost::filter_iterator<Have_labels, Interface_edge_iterator>   Interface_label_edge_iterator;

    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief Pointer to the alpha-complex.
    const Alpha_complex* m_Ac_ptr;
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Default constructor. Do not initialize anything.
    inline T_Molecular_interface(void);
      
    //! \brief Constructor used for bicolor and mediated interface.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end) and construct the
    //! set of interface vertices. Note that the set of bording
    //! facets cannot be constructed since there may be an ambiguity
    //! on the labels depending they are hierarchical or
    //! primitives. This constructor is used when the user does not
    //! want to precise if the interface is bicolor or mediated.
    template <class InputIterator>
    inline T_Molecular_interface(const Alpha_complex& Ac,
				 InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for bicolor interface.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end), ensure that the two
    //! input partners are ancestors of labels of interface edges,
    //! and construct the set of bording facets and interface vertices.
    template <class InputIterator>
    inline T_Molecular_interface(const Alpha_complex& Ac,
				 Partner_label partner_1, Partner_label partner_2,
				 InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for mediated interface.
    //! \details It initializes the alpha-complex, store all
    //! interface edges in between [begin, end), ensure that the two
    //! input partners and the mediator are ancestors of labels of interface edges,
    //! and construct the set of bording facets and interface vertices.
    template <class InputIterator>
    inline T_Molecular_interface(const Alpha_complex& Ac,
				 Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
				 InputIterator begin, InputIterator end);
      
    //! \brief Constructor used for tricolor interface.
    //! \details It initializes the alpha-complex, store all bicolor
    //! interface edges in between [begin_1, end_1) and all mediated
    //! interface edges in between [begin_2, end_2), and construct
    //! the set of interface vertices. Note that the set of bording
    //! facets cannot be constructed since there may be an ambiguity
    //! on the labels depending they are hierarchical or
    //! primitives. This constructor is used when the user does not
    //! want to precise that this is a tricolor interface.   
    template <class InputIterator1, class InputIterator2>
    inline T_Molecular_interface(const Alpha_complex& Ac,
				 InputIterator1 begin_1, InputIterator1 end_1, 
				 InputIterator2 begin_2, InputIterator2 end_2);
      
    //! \brief Constructor used for tricolor interface.
    //! \details It initializes the alpha-complex, store all bicolor
    //! interface edges in between [begin_1, end_1) and all mediated
    //! interface edges in between [begin_2, end_2), ensure that the
    //! two input partners are ancestors of labels of interface
    //! edges, and construct the set of bording facets and interface
    //! vertices.     
    template <class InputIterator1, class InputIterator2>
    inline T_Molecular_interface(const Alpha_complex& Ac,
				 Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
				 InputIterator1 begin_1, InputIterator1 end_1, 
				 InputIterator2 begin_2, InputIterator2 end_2);
            
    //! @}
    //! \name Accessors
    //! @{
      
  public:
      
    //! \brief Access to the number of connected components.
    inline unsigned get_number_of_connected_components(void)const;
      
    //! \brief Access to the sum of number of vertices of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_vertices .
    inline unsigned get_number_of_vertices(void)const;
      
    //! \brief Access to the sum of number of vertices of the connected components with a label having partner as ancestor.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_vertices .
    inline unsigned get_number_of_vertices(Partner_label partner)const;
      
    //! \brief Access to the sum of number of vertices of the connected components with a label having mediator as ancestor.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_vertices .
    inline unsigned get_number_of_vertices(Mediator_label mediator)const;
      
    //! \brief Access to the sum of number of edges  of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_edges .
    inline unsigned get_number_of_edges(void)const;
      
    //! \brief Access to the sum of number of edges  of the connected components with labels having the input labels as ancestor.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_edges .
    inline unsigned get_number_of_edges(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Access to the sum of number of edges  of the connected components with labels having the input labels as ancestor.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_edges .
    inline unsigned get_number_of_edges(Partner_label partner, Mediator_label mediator)const;      
      
    //! \brief Access to the sum of number of bording facets of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_number_of_facets .
    inline unsigned get_number_of_facets(void)const;
      
    //! \brief Access to the sum of areas of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_area .
    inline FT get_area(void)const;
      
    //! \brief Access to the sum of approximated perimeters of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_approximated_perimeter .
    inline double get_approximated_perimeter(void)const;

    //! \brief Access to the sum of exact perimeters of the connected components.
    //! \details See CSB::T_Molecular_interface_connected_component::get_perimeter .
    template <class NT> inline NT get_perimeter(void)const;
      
    //! @}
    //! \name Queries
    //! @{
      
  public:
      
    //! \brief Check that there is no connected component in this interface.
    inline bool is_empty(void)const;
      
    //! @}
    //! \name Traversal
    //! @{
      
  public:
      
    //! \brief Starts the set of connected components of this interface.
    inline Connected_component_iterator connected_components_begin(void)const;
      
    //! \brief Terminates the set of connected components of this interface.
    inline Connected_component_iterator connected_components_end(void)const;
      
    //! \brief Starts the set of alpha-complex edges in this interface.
    inline Interface_edge_iterator interface_edges_begin(void)const;
      
    //! \brief Terminates the set of alpha-complex edges in this interface.
    inline Interface_edge_iterator interface_edges_end(void)const;
      
    //! \brief Starts the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_begin(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Starts the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_begin(Partner_label partner, Mediator_label mediator)const;
      
    //! \brief Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_end(Partner_label partner_1, Partner_label partner_2)const;
      
    //! \brief Terminates the set of alpha-complex edges with labels having the input labels as ancestors.
    inline Interface_label_edge_iterator interface_edges_end(Partner_label partner, Mediator_label mediator)const;
            
    //! \brief Starts the set of Voronoi faces in this interface.
    inline Voronoi_face_iterator Voronoi_faces_begin(void)const;
      
    //! \brief Terminates the set of Voronoi faces in this interface.
    inline Voronoi_face_iterator Voronoi_faces_end(void)const; 
      
    //! \brief Starts the set of bording facets in this interface.
    inline Border_facet_iterator border_facets_begin(void)const;
      
    //! \brief Terminates the set of bording facets in this interface.
    inline Border_facet_iterator border_facets_end(void)const;
      
    //! \brief Starts the set of bording Voronoi edges in this interface.
    inline Voronoi_border_edge_iterator Voronoi_border_edges_begin(void)const;
      
    //! \brief Terminates the set of bording Voronoi edges in this interface.
    inline Voronoi_border_edge_iterator Voronoi_border_edges_end(void)const;  
      
    //! \brief Starts the set of interface vertices in this interface.
    inline Vertex_iterator interface_vertices_begin(void)const;
      
    //! \brief Terminates the set of interface vertices in this interface.
    inline Vertex_iterator interface_vertices_end(void)const;
      
    //! \brief Starts the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_begin(Partner_label partner)const;
      
    //! \brief Starts the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_begin(Mediator_label mediator)const;
      
    //! \brief Terminates the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_end(Partner_label partner)const;
      
    //! \brief Terminates the set of interface vertices with label having the input label as ancestor.
    inline Interface_label_vertex_iterator interface_vertices_end(Mediator_label mediator)const;
            
    //! @}
    //! \name Serialization
    //! @{
      
  public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();
            
    //! @}
      
  };//end class T_Molecular_interface

    //! \class T_Bicolor_interface
    //! \brief Container defining what is a bicolor interface between two partners.
    //! \tparam _MolecularInterface It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
  template<class _MolecularInterface>
  class T_Bicolor_interface
    : public _MolecularInterface
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
    typedef _MolecularInterface                                            MolecularInterface;

    //! \brief The class itself.
    typedef T_Bicolor_interface<MolecularInterface>                        Self;

    //! \brief Base of this class, that is either a Molecular itnerface or a Molecular interface connected component.
    typedef MolecularInterface                                              Base;

    //! \brief System's label associated to a partner.
    typedef typename Base::Partner_label                                    Partner_label;
     
    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename Base::Alpha_complex                                    Alpha_complex;
     
    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief First partner of the bicolor interface
    Partner_label  m_partner_1;
      
    //! \brief Second partner of the bicolor interface.
    Partner_label  m_partner_2;
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Constructor for empty bicolor interface.
    inline T_Bicolor_interface(Partner_label partner_1, Partner_label partner_2);
      
    //! \brief Constructor initialized with all bicolor edges in between [begin, end).
    template <class InputIterator>
    inline T_Bicolor_interface(const Alpha_complex& Ac,
			       Partner_label partner_1, Partner_label partner_2, 
			       InputIterator begin, InputIterator end);
      
    //! @}
    //! \name Serialization
    //! @{
      
  public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();
      
            
  };// end class T_Bicolor_interface

    //! \class T_Mediated_interface
    //! \brief Container defining what is a mediated interface between two partners and a mediator.
    //! \tparam _MolecularInterface It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
  template<class _MolecularInterface>
  class T_Mediated_interface
    : public _MolecularInterface
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
    typedef _MolecularInterface                                            MolecularInterface;

    //! \brief The class itself.
    typedef T_Mediated_interface<MolecularInterface>                       Self;

    //! \brief Base of this class, that is either a Molecular itnerface or a Molecular interface connected component.
    typedef MolecularInterface                                              Base;
     
    //! \brief System's label associated to a partner.
    typedef typename Base::Partner_label                                    Partner_label;
     
    //! \brief System's label associated to a mediator.
    typedef typename Base::Mediator_label                                   Mediator_label;  
     
    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename Base::Alpha_complex                                    Alpha_complex;  

    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief First partner of the mediated interface
    Partner_label  m_partner_1;
      
    //! \brief Second partner of the mediated interface.
    Partner_label  m_partner_2;
      
    //! \brief Mediator of the mediated interface.
    Mediator_label m_mediator;
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Constructor for empty mediated interface.
    inline T_Mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
    //! \brief Constructor initialized with all mediated edges in between [begin, end).
    template <class InputIterator>
    inline T_Mediated_interface(const Alpha_complex& Ac,
				Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
				InputIterator begin, InputIterator end);
      
    //! @}
    //! \name Serialization
    //! @{
      
  public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();
          
            
  };// end class T_Mediated_interface

    //! \class T_Tricolor_interface
    //! \brief Container defining what is a tricolor interface between two partners and a mediator.
    //! \tparam _MolecularInterface It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
  template<class _MolecularInterface>
  class T_Tricolor_interface
    : public _MolecularInterface
  {

    //! \name Public Types
    //! @{
      
  public:

    //! \brief It can be either a model of CSB::T_Molecular_interface_connected_component or CSB::T_Molecular_interface .
    typedef _MolecularInterface                                            MolecularInterface;

    //! \brief The class itself.
    typedef T_Tricolor_interface<MolecularInterface>                       Self;

    //! \brief Base of this class, that is either a Molecular interface or a Molecular interface connected component.
    typedef MolecularInterface                                              Base;
     
    //! \brief System's label associated to a partner.
    typedef typename Base::Partner_label                                    Partner_label;
     
    //! \brief System's label associated to a mediator.
    typedef typename Base::Mediator_label                                   Mediator_label; 
     
    //! \brief Model of the AlphaShape3 or FixedAlphaShape3 concept of the CGAL library.
    typedef typename Base::Alpha_complex                                    Alpha_complex;   

    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief First partner of the tricolor interface
    Partner_label  m_partner_1;
      
    //! \brief Second partner of the tricolor interface.
    Partner_label  m_partner_2;
      
    //! \brief Mediator of the tricolor interface.
    Mediator_label m_mediator;
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Constructor for empty tricolor interface.
    inline T_Tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator);
      
    //! \brief Constructor initialized with all bicolor edges in between [begin_1, end_1) and all mediated edges in between [begin_2, end_2).
    template <class InputIterator1, class InputIterator2>
    inline T_Tricolor_interface(const Alpha_complex& Ac,
				Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
				InputIterator1 begin_1, InputIterator1 end_1,
				InputIterator2 begin_2, InputIterator2 end_2);
      
    //! @}
    //! \name Serialization
    //! @{
      
  public:
      
    //! \brief Requirement for boost serialization.
    friend class boost::serialization::access;
      
    //! \brief Requirement for boost serialization: allow to serialize in an archive this data structure.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief Requirement for boost serialization: allow to load a serialized data structure.
    //! \details Cannot be used !
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    //! \brief Allow to save a data structure without requirement for loading it.
    BOOST_SERIALIZATION_SPLIT_MEMBER();
         
            
  };//end class T_Tricolor_interface
    
    //Implementation
    
  //! \brief Predicate initialized with one or two labels, that checks that a vertex has an ancestor of or equal given label, or an edge has ancestors of or equal given pair of labels.
  template <class AlphaComplexOfMolecularInterfaceTraits>
  struct 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Have_labels
  {
      
    //! \name Attributes
    //! @{
      
  private:
      
    //! \brief First partner of edge or partner of vertex.
    Partner_label  m_partner_1;
      
    //! \brief Second partner of edge.
    Partner_label  m_partner_2;
      
    //! \brief Mediator of edge or of vertex.
    Mediator_label m_mediator;
      
    //! \brief Check that the mediator was set.
    //! \details For a vertex, it means that the vertex is in a mediator. For an edge, it means that the edge is in a mediated interface.
    bool           m_is_mediated;
      
    //! \brief Tag for the use of the predicate (edge or vertex).
    bool           m_is_edge;
      
    //! \brief Pointer to the connected component containing the vertices or edges.
    const T_Molecular_interface_connected_component
    <AlphaComplexOfMolecularInterfaceTraits>* m_cc_ptr;     
      
    //! @}
    //! \name Constructors
    //! @{

  public:
      
    //! \brief Constructor for vertices in a partner.
    Have_labels(const T_Molecular_interface_connected_component
		<AlphaComplexOfMolecularInterfaceTraits>& cc, 
		Partner_label partner)
      : m_cc_ptr(&cc), m_partner_1(partner), m_is_edge(false), m_is_mediated(false)
    {
    }
      
    //! \brief Constructor for vertices in a mediator.
    Have_labels(const T_Molecular_interface_connected_component
		<AlphaComplexOfMolecularInterfaceTraits>& cc, 
		Mediator_label mediator)
      : m_cc_ptr(&cc), m_mediator(mediator), m_is_edge(false), m_is_mediated(true)
    {
    }
      
    //! \brief Constructor for edges in a bicolor interface.
    Have_labels(const T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>& cc, 
		Partner_label partner_1, Partner_label partner_2)
      : m_cc_ptr(&cc), m_partner_1(partner_1), m_partner_2(partner_2), 
	m_is_edge(true), m_is_mediated(false)
    {
    }
      
    //! \brief Constructor for edges in a mediated interface.
    Have_labels(const T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>& cc, 
		Partner_label partner, Mediator_label mediator)
      : m_cc_ptr(&cc), m_partner_1(partner), m_mediator(mediator), 
	m_is_edge(true), m_is_mediated(true)
    {
    }
      
    //! @}
    //! \name Functors
    //! @{
      
  public:
      
    //! \brief Check that the input vertex has a label that has as ancestor or equal the initialized label.
    //! \pre The predicate was initialized for vertices.
    bool operator()(Vertex_handle vertex)const
    {
      assert(!this->m_is_edge);
      if(this->m_is_mediated)
	return this->m_cc_ptr->is_ancestor_or_equal_label(this->m_mediator, vertex);
      else
	return this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_1, vertex);
    }
      
    //! \brief Check that the inputedge has labels that have as ancestor or equal the initialized labels.
    //! \pre The predicate was initialized for edges.
    bool operator()(const Edge& edge)const
    {
      assert(this->m_is_edge);
      if(this->m_is_mediated)
	return 
	  (this->m_cc_ptr->is_ancestor_or_equal_label(this->m_mediator, edge.first->vertex(edge.second)) &&
	   this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_1, edge.first->vertex(edge.third))) ||
	  (this->m_cc_ptr->is_ancestor_or_equal_label(this->m_mediator, edge.first->vertex(edge.third)) &&
	   this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_1, edge.first->vertex(edge.second)));
      else 
	return 
	  (this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_2, edge.first->vertex(edge.second)) &&
	   this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_1, edge.first->vertex(edge.third))) ||
	  (this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_2, edge.first->vertex(edge.third)) &&
	   this->m_cc_ptr->is_ancestor_or_equal_label(this->m_partner_1, edge.first->vertex(edge.second)));
    }

    //! @}
      
  };//end class T_Molecular_interface_connected_component::Have_labels
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(void)
    : m_area(0), m_approx_perimeter(0)
  {
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(const Alpha_complex& Ac,
					    InputIterator begin, InputIterator end)
    : Base(begin, end), m_Ac_ptr(&Ac), m_area(0), m_approx_perimeter(0)
  {
    this->set_interface_vertices();
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(const Alpha_complex& Ac,
					    Partner_label partner_1, Partner_label partner_2,
					    InputIterator begin, InputIterator end)
    : Base(begin, end), m_Ac_ptr(&Ac), m_area(0), m_approx_perimeter(0)
  {
    this->set_interface_vertices();
    this->set_interface_facets(partner_1, partner_2);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(const Alpha_complex& Ac,
					    Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
					    InputIterator begin, InputIterator end)
    : Base(begin, end), m_Ac_ptr(&Ac), m_area(0), m_approx_perimeter(0)
  {
    this->set_interface_vertices();
    this->set_interface_facets(mediator, partner_1, partner_2);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator1, class InputIterator2>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(const Alpha_complex& Ac,
					    InputIterator1 begin_1, InputIterator1 end_1, 
					    InputIterator2 begin_2, InputIterator2 end_2)
    : m_Ac_ptr(&Ac), m_area(0), m_approx_perimeter(0)
  {
    for(InputIterator1 it = begin_1; it != end_1; it++)
      this->push_back((*it)->begin(), (*it)->end());
    for(InputIterator2 it = begin_2; it != end_2; it++)
      this->push_back((*it)->begin(), (*it)->end());
    this->set_interface_vertices();
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator1, class InputIterator2>
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  T_Molecular_interface_connected_component(const Alpha_complex& Ac,
					    Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
					    InputIterator1 begin_1, InputIterator1 end_1, 
					    InputIterator2 begin_2, InputIterator2 end_2)
    : m_Ac_ptr(&Ac), m_area(0), m_approx_perimeter(0)
  {
    for(InputIterator1 it = begin_1; it != end_1; it++)
      this->push_back((*it)->begin(), (*it)->end());
    for(InputIterator2 it = begin_2; it != end_2; it++)
      this->push_back((*it)->begin(), (*it)->end());
    this->set_interface_vertices();
    this->set_interface_facets(partner_1, partner_2, mediator);
  }

  template<class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_interface_facets(Partner_label partner_1, 
		       Partner_label partner_2,
		       InputIterator begin, InputIterator end,
		       Facet_list& facets)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	Facet_circulator f_begin = this->m_Ac_ptr->incident_facets(*it);
	Facet_circulator f_end = f_begin;
	do
	  {
	    Edge e_1, e_2;
	    Get_other_two_edges()(*f_begin, *it, e_1, e_2);
	    if(!this->is_interface_edge(e_1, partner_1, partner_2) &&
	       !this->is_interface_edge(e_2, partner_1, partner_2))
	      {
		facets.push_back(*f_begin); 
		double squared_length;
		Get_squared_length_of_dual_of_facet(*this->m_Ac_ptr)(*f_begin, squared_length);
		this->m_approx_perimeter += CGAL::sqrt(squared_length);
	      }
	    f_begin++;
	  }
	while(f_begin != f_end);
      }
  }

  template<class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_interface_facets(Mediator_label mediator,
		       Partner_label partner_1, 
		       Partner_label partner_2,
		       InputIterator begin, InputIterator end,
		       Facet_list& facets)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	Facet_circulator f_begin = this->m_Ac_ptr->incident_facets(*it);
	Facet_circulator f_end = f_begin;
	do
	  {
	    Edge e_1, e_2;
	    Get_other_two_edges()(*f_begin, *it, e_1, e_2);
	    if(!this->is_interface_edge(e_1, mediator, partner_1, partner_2) &&
	       !this->is_interface_edge(e_2, mediator, partner_1, partner_2))
	      {
		facets.push_back(*f_begin); 
		double squared_length;
		Get_squared_length_of_dual_of_facet(*this->m_Ac_ptr)(*f_begin, squared_length);
		this->m_approx_perimeter += CGAL::sqrt(squared_length);
	      }
	    f_begin++;
	  }
	while(f_begin != f_end);
      }
  }

  template<class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_interface_facets(Partner_label partner_1, 
		       Partner_label partner_2, 
		       Mediator_label mediator,
		       InputIterator begin, InputIterator end,
		       Facet_list& facets)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	Facet_circulator f_begin = this->m_Ac_ptr->incident_facets(*it);
	Facet_circulator f_end = f_begin;
	do
	  {
	    Edge e_1, e_2;
	    Get_other_two_edges()(*f_begin, *it, e_1, e_2);
	    if(!this->is_interface_edge(e_1, partner_1, partner_2, mediator) &&
	       !this->is_interface_edge(e_2, partner_1, partner_2, mediator))
	      {
		facets.push_back(*f_begin); 
		double squared_length;
		Get_squared_length_of_dual_of_facet(*this->m_Ac_ptr)(*f_begin, squared_length);
		this->m_approx_perimeter += CGAL::sqrt(squared_length);
	      }
	    f_begin++;
	  }
	while(f_begin != f_end);
      }
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_vertices(void)const
  {
    return this->m_vertices.size(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_vertices(Partner_label partner)const
  {
    return std::distance(this->interface_vertices_begin(partner),
			 this->interface_vertices_end(partner)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_vertices(Mediator_label mediator)const
  {
    return std::distance(this->interface_vertices_begin(mediator),
			 this->interface_vertices_end(mediator)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges(void)const
  {
    return this->size(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges(Partner_label partner_1, Partner_label partner_2)const
  {
    return std::distance(this->interface_edges_begin(partner_1, partner_2),
			 this->interface_edges_end(partner_1, partner_2)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_edges(Partner_label partner, Mediator_label mediator)const
  {
    return std::distance(this->interface_edges_begin(partner, mediator),
			 this->interface_edges_end(partner, mediator)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  unsigned 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_number_of_facets(void)const
  {
    return this->m_facets.size(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::FT
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_area(void)const
  {
    return this->m_area; 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  double
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_approximated_perimeter(void)const
  {
    return this->m_approx_perimeter;
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class NT>
  NT
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  get_perimeter(void)const
  {
    NT perimeter = 0;
    for(Border_facet_iterator it = this->border_facets_begin(); it != this->border_facets_end(); it++)
      {
	NT squared_length;
	Get_squared_length_of_dual_of_facet(*this->m_Ac_ptr)(*it, squared_length);
	perimeter += CGAL::sqrt(squared_length);
      }
    return perimeter; 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  has_partner(Vertex_handle v, Partner_label partner)const
  {
    std::vector<Edge> edges;
    this->m_Ac_ptr->finite_incident_edges(v, std::back_inserter(edges));

    for(unsigned i = 0; i < edges.size(); i++)
      if(this->m_Ac_ptr->classify(edges[i]) != Alpha_complex::EXTERIOR)
	{
	  Vertex_handle u = edges[i].first->vertex(edges[i].second);
	  if(u == v)
	    u = edges[i].first->vertex(edges[i].third);
	    
	  if(this->is_ancestor_or_equal_label(partner, u))
	    return true;
	}

    return false;
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_ancestor_or_equal_label(Partner_label partner, Vertex_handle v)const
  {
    if(v->info().is_partner())
      return partner == v->info().get_partner_label() ||
	this->m_pforest.is_ancestor_of(partner, v->info().get_partner_label());
    else
      return false;
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_ancestor_or_equal_label(Mediator_label mediator, Vertex_handle v)const
  {
    if(v->info().is_mediator())
      return mediator == v->info().get_mediator_label() ||
	this->m_mforest.is_ancestor_of(mediator, v->info().get_mediator_label());
    else
      return false;      
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_edge(const Edge& edge, Partner_label partner_1, Partner_label partner_2)const
  {
    if(this->m_Ac_ptr->classify(edge) == Alpha_complex::EXTERIOR)
      return false;

    Cell_handle ch = edge.first;
    Vertex_handle v_1 = ch->vertex(edge.second);
    Vertex_handle v_2 = ch->vertex(edge.third);

    bool is_v_1_partner_1 = this->is_ancestor_or_equal_label(partner_1, v_1);
    bool is_v_1_partner_2 = this->is_ancestor_or_equal_label(partner_2, v_1);
    bool is_v_2_partner_1 = this->is_ancestor_or_equal_label(partner_1, v_2);
    bool is_v_2_partner_2 = this->is_ancestor_or_equal_label(partner_2, v_2);
      
    return 
      (is_v_1_partner_1 && is_v_2_partner_2) || 
      (is_v_1_partner_2 && is_v_2_partner_1);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_edge(const Edge& edge,  Partner_label partner_1, Mediator_label mediator,
		    Partner_label partner_2)const
  {
    Cell_handle ch = edge.first;
    Vertex_handle v_1 = ch->vertex(edge.second);
    Vertex_handle v_2 = ch->vertex(edge.third);

    bool is_v_1_partner = this->is_ancestor_or_equal_label(partner_1, v_1);
    bool is_v_1_mediator= this->is_ancestor_or_equal_label(mediator, v_1) &&
      this->has_partner(v_1, partner_2);
    bool is_v_2_partner = this->is_ancestor_or_equal_label(partner_1, v_2);
    bool is_v_2_mediator= this->is_ancestor_or_equal_label(mediator, v_2) &&
      this->has_partner(v_2, partner_2);

    return 
      (is_v_1_mediator && is_v_2_partner) || 
      (is_v_1_partner  && is_v_2_mediator);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_edge(const Edge& edge, Mediator_label mediator, Partner_label partner_1, 
		    Partner_label partner_2)const
  {
    if(this->m_Ac_ptr->classify(edge) == Alpha_complex::EXTERIOR)
      return false;

    return this->is_interface_edge(edge, partner_1, mediator, partner_2) ||
      this->is_interface_edge(edge, partner_2, mediator, partner_1);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_interface_edge(const Edge& edge, Partner_label partner_1, Partner_label partner_2, 
		    Mediator_label mediator)const
  {
    return 
      this->is_interface_edge(edge, partner_1, partner_2) ||
      this->is_interface_edge(edge, mediator, partner_1, partner_2);
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  bool 
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  is_empty(void)const
  {
    return this->empty(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_begin(void)const
  {
    return this->begin(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_end(void)const
  {
    return this->end(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_begin(Partner_label partner_1, Partner_label partner_2)const
  {
    return Interface_label_edge_iterator(Have_labels(*this, partner_1, partner_2), this->interface_edges_begin(), this->interface_edges_end()); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_begin(Partner_label partner, Mediator_label mediator)const
  {
    return Interface_label_edge_iterator(Have_labels(*this, partner, mediator), this->interface_edges_begin(), this->interface_edges_end()); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_end(Partner_label partner_1, Partner_label partner_2)const
  {
    return Interface_label_edge_iterator(Have_labels(*this, partner_1, partner_2), this->interface_edges_end(), this->interface_edges_end()); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_edges_end(Partner_label partner, Mediator_label mediator)const
  {
    return Interface_label_edge_iterator(Have_labels(*this, partner, mediator), this->interface_edges_end(), this->interface_edges_end()); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Voronoi_face_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  Voronoi_faces_begin(void)const
  {
    return Voronoi_face_iterator(this->interface_edges_begin(), Get_dual_of_edge(*this->m_Ac_ptr)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Voronoi_face_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  Voronoi_faces_end(void)const
  {
    return Voronoi_face_iterator(this->interface_edges_end(), Get_dual_of_edge(*this->m_Ac_ptr)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Border_facet_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  border_facets_begin(void)const
  {
    return this->m_facets.begin(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Border_facet_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  border_facets_end(void)const
  {
    return this->m_facets.end(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Voronoi_border_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  Voronoi_border_edges_begin(void)const
  {
    return Voronoi_border_edge_iterator(this->border_facets_begin(), Get_dual_of_facet(*this->m_Ac_ptr)); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Voronoi_border_edge_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  Voronoi_border_edges_end(void)const
  {
    return Voronoi_face_iterator(this->border_facets_end(), Get_dual_of_facet(*this->m_Ac_ptr)); 
  }
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_vertices_begin(void)const
  {
    return this->m_vertices.begin(); 
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_vertices_end(void) const
  {
    return this->m_vertices.end(); 
  }    
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_vertices_begin(Partner_label partner)const
  {
    return Interface_label_vertex_iterator(Have_labels(*this, partner), this->interface_vertices_begin(), this->interface_vertices_end());
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_vertices_begin(Mediator_label mediator)const
  {
    return Interface_label_vertex_iterator(Have_labels(*this, mediator), this->interface_vertices_begin(), this->interface_vertices_end());      
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  interface_vertices_end(Partner_label partner)const
  {
    return Interface_label_vertex_iterator(Have_labels(*this, partner), this->interface_vertices_end(), this->interface_vertices_end());      
  }
         
  template <class AlphaComplexOfMolecularInterfaceTraits>
  typename T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::Interface_label_vertex_iterator
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>:: 
  interface_vertices_end(Mediator_label mediator)const
  {
    return Interface_label_vertex_iterator(Have_labels(*this, mediator), this->interface_vertices_end(), this->interface_vertices_end());      
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template <class InputIterator>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  push_back(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	Base::push_back(*it); 
	this->m_area += Get_area_of_dual_of_edge(*this->m_Ac_ptr)(*it);
      }
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  set_interface_facets(Partner_label partner_1, Partner_label partner_2)
  {
    assert(this->get_number_of_edges(partner_1, partner_2) > 0);
    this->m_facets.clear();
    this->get_interface_facets(partner_1, partner_2, this->interface_edges_begin(), this->interface_edges_end(), this->m_facets);
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  set_interface_facets( Mediator_label mediator, Partner_label partner_1, Partner_label partner_2)
  {
    assert(this->get_number_of_edges(partner_1, mediator) + 
	   this->get_number_of_edges(partner_2, mediator) > 0);
    this->m_facets.clear();
    this->get_interface_facets(mediator, partner_1, partner_2, this->interface_edges_begin(), this->interface_edges_end(), this->m_facets);
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  set_interface_facets(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
  {
    assert(this->get_number_of_edges(partner_1, partner_2) + 
	   this->get_number_of_edges(partner_1, mediator) + 
	   this->get_number_of_edges(partner_2, mediator) > 0);
    this->m_facets.clear();
    this->get_interface_facets(partner_1, partner_2, mediator, this->interface_edges_begin(), this->interface_edges_end(), this->m_facets);
  }
      
  template <class AlphaComplexOfMolecularInterfaceTraits>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  set_interface_vertices(void)
  {
    this->m_vertices.clear();
    for(unsigned i = 0; i < this->size(); i++)
      {
	this->m_vertices.insert((*this)[i].first->vertex((*this)[i].second));
	this->m_vertices.insert((*this)[i].first->vertex((*this)[i].third));
      }
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template<class Archive>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  save(Archive& ar, const unsigned version)const
  {
     
    double d = CGAL::to_double(this->get_area());
    ar & boost::serialization::make_nvp("area", d);
    d = this->get_approximated_perimeter();
    ar & boost::serialization::make_nvp("perimeter", d);
      
    if(!this->empty())
      {
	std::list<Serialized_Voronoi_face> facets;
	for(unsigned i = 0; i < this->size(); i++)
	  facets.push_back(Serialized_Voronoi_face((*this)[i], *this->m_Ac_ptr));
	ar & boost::serialization::make_nvp("Voronoi_facets", facets);
      }
      
    if(!this->m_facets.empty())
      {
	std::list<Serialized_Voronoi_edge> border_edges;
	for(Border_facet_iterator it = this->m_facets.begin(); it != this->m_facets.end(); it++)
	  border_edges.push_back(Serialized_Voronoi_edge(*it, *this->m_Ac_ptr));
	ar & boost::serialization::make_nvp("Voronoi_border_edges", border_edges);
      }

    if(!this->m_vertices.empty())
      {
	std::list<Serialized_vertex_with_info> vertices;
	for(Vertex_iterator it = this->m_vertices.begin(); it != this->m_vertices.end(); it++)
	  vertices.push_back(Serialized_vertex_with_info(*it));
	ar & boost::serialization::make_nvp("Vertices", vertices);
      }
  }
    
  template <class AlphaComplexOfMolecularInterfaceTraits>
  template<class Archive>
  void
  T_Molecular_interface_connected_component<AlphaComplexOfMolecularInterfaceTraits>::
  load(Archive& ar, const unsigned version)
  {
    //no load
    assert(false); 
  }
      
  template <class MolecularInterfaceConnectedComponent>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(void)
  {
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template <class InputIterator>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(const Alpha_complex& Ac, InputIterator begin, InputIterator end)
    : m_Ac_ptr(&Ac)
  {
    for(InputIterator it = begin; it != end; it++)
      this->push_back(MolecularInterfaceConnectedComponent(Ac, (*it)->begin(), (*it)->end()));
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template <class InputIterator>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(const Alpha_complex& Ac, 
			Partner_label partner_1, Partner_label partner_2, 
			InputIterator begin, InputIterator end)
    : m_Ac_ptr(&Ac)
  {
    for(InputIterator it = begin; it != end; it++)
      this->push_back(MolecularInterfaceConnectedComponent(Ac, partner_1, partner_2, (*it)->begin(), (*it)->end()));
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template <class InputIterator>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(const Alpha_complex& Ac, 
			Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
			InputIterator begin, InputIterator end)
    : m_Ac_ptr(&Ac)
  {
    for(InputIterator it = begin; it != end; it++)
      this->push_back(MolecularInterfaceConnectedComponent(Ac, partner_1, partner_2, mediator, (*it)->begin(), (*it)->end()));
  }
   
    
  template <class MolecularInterfaceConnectedComponent>
  template <class InputIterator1, class InputIterator2>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(const Alpha_complex& Ac,
			InputIterator1 begin_1, InputIterator1 end_1, 
			InputIterator2 begin_2, InputIterator2 end_2)
    : m_Ac_ptr(&Ac)
  {
    InputIterator1 it_1 = begin_1;
    for(InputIterator2 it_2 = begin_2; it_1 != end_1 && it_2 != end_2; it_1++)
      {
	this->push_back(MolecularInterfaceConnectedComponent(Ac, (*it_1).begin(), (*it_1).end(), (*it_2).begin(), (*it_2).end()));
	it_2++;
      }
  }
  template <class MolecularInterfaceConnectedComponent>
  template <class InputIterator1, class InputIterator2>
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  T_Molecular_interface(const Alpha_complex& Ac,
			Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
			InputIterator1 begin_1, InputIterator1 end_1, 
			InputIterator2 begin_2, InputIterator2 end_2)
    : m_Ac_ptr(&Ac)
  {
    InputIterator1 it_1 = begin_1;
    for(InputIterator2 it_2 = begin_2; it_1 != end_1 && it_2 != end_2; it_1++)
      {
	this->push_back(MolecularInterfaceConnectedComponent(Ac, partner_1, partner_2, mediator, (*it_1).begin(), (*it_1).end(), (*it_2).begin(), (*it_2).end()));
	it_2++;
      }
  }
    
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_connected_components(void)const
  {
    return this->size(); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_vertices(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < this->size(); i++)
      n += (*this)[i].get_number_of_vertices();
    return n;
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_vertices(Partner_label partner)const
  {
    return std::distance(this->interface_vertices_begin(partner),
			 this->interface_vertices_end(partner)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_vertices(Mediator_label mediator)const
  {
    return std::distance(this->interface_vertices_begin(mediator),
			 this->interface_vertices_end(mediator)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_edges(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < this->size(); i++)
      n += (*this)[i].get_number_of_edges();
    return n;
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_edges(Partner_label partner_1, Partner_label partner_2)const
  {
    return std::distance(this->interface_edges_begin(partner_1, partner_2),
			 this->interface_edges_end(partner_1, partner_2)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_edges(Partner_label partner, Mediator_label mediator)const
  {
    return std::distance(this->interface_edges_begin(partner, mediator),
			 this->interface_edges_end(partner, mediator)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  unsigned 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_number_of_facets(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < this->size(); i++)
      n += (*this)[i].get_number_of_facets();
    return n;
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::FT
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_area(void)const
  {
    FT area = 0;
    for(unsigned i = 0; i < this->size(); i++)
      area += (*this)[i].get_area();
    return area; 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  double
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_approximated_perimeter(void)const
  {
    double perimeter = 0;
    for(unsigned i = 0; i < this->size(); i++)
      perimeter += (*this)[i].get_approximated_perimeter();
    return perimeter; 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template <class NT>
  NT
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  get_perimeter(void)const
  {
    NT perimeter = 0;
    for(unsigned i = 0; i < this->size(); i++)
      perimeter += (*this)[i].template get_perimeter<NT>();
    return perimeter; 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  bool 
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  is_empty(void)const
  {
    return this->empty(); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Connected_component_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  connected_components_begin(void)const
  {
    return this->begin(); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Connected_component_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  connected_components_end(void)const
  {
    return this->end(); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_begin(void)const
  {
    return Interface_edge_iterator(this->connected_components_begin(),
				   this->connected_components_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_end(void)const
  {
    return Interface_edge_iterator(this->connected_components_end(),
				   this->connected_components_end());
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_begin(Partner_label partner_1, Partner_label partner_2)const
  {
    assert(!this->empty());
    return Interface_label_edge_iterator(Have_labels((*this)[0], partner_1, partner_2), 
					 this->interface_edges_begin(), 
					 this->interface_edges_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_begin(Partner_label partner, Mediator_label mediator)const
  {
    assert(!this->empty());
    return Interface_label_edge_iterator(Have_labels((*this)[0], partner, mediator), 
					 this->interface_edges_begin(), 
					 this->interface_edges_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_end(Partner_label partner_1, Partner_label partner_2)const
  {
    assert(!this->empty());
    return Interface_label_edge_iterator(Have_labels((*this)[0], partner_1, partner_2), 
					 this->interface_edges_end(), 
					 this->interface_edges_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_edges_end(Partner_label partner, Mediator_label mediator)const
  {
    assert(!this->empty());
    return Interface_label_edge_iterator(Have_labels((*this)[0], partner, mediator),
					 this->interface_edges_end(), 
					 this->interface_edges_end()); 
  }
        
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Voronoi_face_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  Voronoi_faces_begin(void)const
  {
    return Voronoi_face_iterator(this->interface_edges_begin(), Get_dual_of_edge(*this->m_Ac_ptr)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Voronoi_face_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  Voronoi_faces_end(void)const
  {
    return Voronoi_face_iterator(this->interface_edges_end(), Get_dual_of_edge(*this->m_Ac_ptr)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Border_facet_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  border_facets_begin(void)const
  {
    return Border_facet_iterator(this->connected_components_begin(),
				 this->connected_components_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Border_facet_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  border_facets_end(void)const
  {
    return Border_facet_iterator(this->connected_components_end(),
				 this->connected_components_end());
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Voronoi_border_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  Voronoi_border_edges_begin(void)const
  {
    return Voronoi_border_edge_iterator(this->border_facets_begin(),
					Get_dual_of_facet(*this->m_Ac_ptr)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Voronoi_border_edge_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  Voronoi_border_edges_end(void)const
  {
    return Voronoi_border_edges_end(this->border_facets_end(), 
				    Get_dual_of_facet(*this->m_Ac_ptr)); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_vertices_begin(void)const
  {
    return Vertex_iterator(this->connected_components_begin(),
			   this->connected_components_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_vertices_end(void) const
  {
    return Vertex_iterator(this->connected_components_end(),
			   this->connected_components_end()); 
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_vertices_begin(Partner_label partner)const
  {
    assert(!this->empty());
    return Interface_label_vertex_iterator(Have_labels(*this->connected_components_begin(), partner), 
					   this->interface_vertices_begin(), this->interface_vertices_end());
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_vertices_begin(Mediator_label mediator)const
  {
    assert(!this->empty());
    return Interface_label_vertex_iterator(Have_labels(*this->connected_components_begin(), mediator), 
					   this->interface_vertices_begin(), this->interface_vertices_end());      
  }
    
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  interface_vertices_end(Partner_label partner)const
  {
    assert(!this->empty());
    return Interface_label_vertex_iterator(Have_labels(*this->connected_components_begin(), partner), 
					   this->interface_vertices_end(), this->interface_vertices_end());      
  }
         
  template <class MolecularInterfaceConnectedComponent>
  typename T_Molecular_interface<MolecularInterfaceConnectedComponent>::Interface_label_vertex_iterator
  T_Molecular_interface<MolecularInterfaceConnectedComponent>:: 
  interface_vertices_end(Mediator_label mediator)const
  {
    assert(!this->empty());
    return Interface_label_vertex_iterator(Have_labels(*this->connected_components_begin(), mediator), 
					   this->interface_vertices_end(), this->interface_vertices_end());      
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template<class Archive>
  void
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  save(Archive& ar, const unsigned version)const
  {	
    double d = CGAL::to_double(this->get_area());
    ar & boost::serialization::make_nvp("area", d);
    d = this->get_approximated_perimeter();
    ar & boost::serialization::make_nvp("perimeter", d);
    unsigned n = this->get_number_of_connected_components();
    ar & boost::serialization::make_nvp("number_of_connected_components", n);	
    if(!this->empty())
      {
	for(unsigned i = 0; i < this->size(); i++)
	  ar & boost::serialization::make_nvp("connected_component", (*this)[i]);	
      }
      
  }
    
  template <class MolecularInterfaceConnectedComponent>
  template<class Archive>
  void
  T_Molecular_interface<MolecularInterfaceConnectedComponent>::
  load(Archive& ar, const unsigned version)
  {
    //no load
    assert(false); 
  }
          
  template <class MolecularInterface>
  T_Bicolor_interface<MolecularInterface>::
  T_Bicolor_interface(Partner_label partner_1, Partner_label partner_2)
    : m_partner_1(partner_1), m_partner_2(partner_2)
  {      
  }
    
  template <class MolecularInterface>     
  template <class InputIterator>
  T_Bicolor_interface<MolecularInterface>:: 
  T_Bicolor_interface(const Alpha_complex& Ac,
		      Partner_label partner_1, Partner_label partner_2, 
		      InputIterator begin, InputIterator end)
    : m_partner_1(partner_1), m_partner_2(partner_2), Base(Ac, partner_1, partner_2, begin, end)
  {
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Bicolor_interface<MolecularInterface>::
  save(Archive& ar, const unsigned version)const
  {
    std::string str = 
      Base::PartnerLabelTraits::to_string(this->m_partner_1) + 
      Base::PartnerLabelTraits::to_string(this->m_partner_2);
    ar & boost::serialization::make_nvp("Interface_label", str);
      
    unsigned n = this->get_number_of_vertices();
    ar & boost::serialization::make_nvp("number_of_vertices", n);      
    n = this->get_number_of_vertices(this->m_partner_1);
    ar & boost::serialization::make_nvp("number_of_vertices_of_first_partner", n);
    n = this->get_number_of_vertices(this->m_partner_2);
    ar & boost::serialization::make_nvp("number_of_vertices_of_second_partner", n);
            
    n = this->get_number_of_edges();
    ar & boost::serialization::make_nvp("number_of_interface_edges", n);
            
    n = this->get_number_of_facets();
    ar & boost::serialization::make_nvp("number_of_border_facets", n);
      
    Base::save(ar, version);
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Bicolor_interface<MolecularInterface>::
  load(Archive& ar, const unsigned version)
  {
    assert(false); 
  }
    
  template <class MolecularInterface>
  T_Mediated_interface<MolecularInterface>::
  T_Mediated_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    : m_partner_1(partner_1), m_partner_2(partner_2), m_mediator(mediator)
  {      
  }
    
  template <class MolecularInterface>     
  template <class InputIterator>
  T_Mediated_interface<MolecularInterface>:: 
  T_Mediated_interface(const Alpha_complex& Ac,
		       Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
		       InputIterator begin, InputIterator end)
    : m_partner_1(partner_1), m_partner_2(partner_2), m_mediator(mediator), Base(Ac, partner_1, partner_2, mediator, begin, end)
  {
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Mediated_interface<MolecularInterface>::
  save(Archive& ar, const unsigned version)const
  {
    std::string str = 
      Base::PartnerLabelTraits::to_string(this->m_partner_1) + 
      Base::MediatorLabelTraits::to_string(this->m_mediator) + "-" +
      Base::PartnerLabelTraits::to_string(this->m_partner_2) + 
      Base::MediatorLabelTraits::to_string(this->m_mediator);
    ar & boost::serialization::make_nvp("Interface_label", str);
      
    unsigned n = this->get_number_of_vertices();
    ar & boost::serialization::make_nvp("number_of_vertices", n);      
    n = this->get_number_of_vertices(this->m_partner_1);
    ar & boost::serialization::make_nvp("number_of_vertices_of_first_partner", n);
    n = this->get_number_of_vertices(this->m_partner_2);
    ar & boost::serialization::make_nvp("number_of_vertices_of_second_partner", n);
    n = this->get_number_of_vertices(this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_vertices_of_mediator", n);
            
    n = this->get_number_of_edges();
    ar & boost::serialization::make_nvp("number_of_interface_edges", n);
    n = this->get_number_of_edges(this->m_partner_1, this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_mediated_interface_edges_with_first_partner", n);
    n = this->get_number_of_edges(this->m_partner_2, this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_mediated_interface_edges_with_second_partner", n);
            
    n = this->get_number_of_facets();
    ar & boost::serialization::make_nvp("number_of_border_facets", n);
      
    Base::save(ar, version);
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Mediated_interface<MolecularInterface>::
  load(Archive& ar, const unsigned version)
  {
    assert(false); 
  }
    
  template <class MolecularInterface>
  T_Tricolor_interface<MolecularInterface>::
  T_Tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    : m_partner_1(partner_1), m_partner_2(partner_2), m_mediator(mediator)
  {      
  }
    
  template <class MolecularInterface>     
  template <class InputIterator1, class InputIterator2>
  T_Tricolor_interface<MolecularInterface>:: 
  T_Tricolor_interface(const Alpha_complex& Ac,
		       Partner_label partner_1, Partner_label partner_2, Mediator_label mediator,
		       InputIterator1 begin_1, InputIterator1 end_1, InputIterator2 begin_2, InputIterator2 end_2)
    : m_partner_1(partner_1), m_partner_2(partner_2), m_mediator(mediator), Base(Ac, partner_1, partner_2, mediator, begin_1, end_1, begin_2, end_2)
  {
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Tricolor_interface<MolecularInterface>::
  save(Archive& ar, const unsigned version)const
  {
    std::string str = 
      Base::PartnerLabelTraits::to_string(this->m_partner_1) + 
      Base::PartnerLabelTraits::to_string(this->m_partner_2) + 
      Base::MediatorLabelTraits::to_string(this->m_mediator);
    ar & boost::serialization::make_nvp("Interface_label", str);
      
    unsigned n = this->get_number_of_vertices();
    ar & boost::serialization::make_nvp("number_of_vertices", n);      
    n = this->get_number_of_vertices(this->m_partner_1);
    ar & boost::serialization::make_nvp("number_of_vertices_of_first_partner", n);
    n = this->get_number_of_vertices(this->m_partner_2);
    ar & boost::serialization::make_nvp("number_of_vertices_of_second_partner", n);
    n = this->get_number_of_vertices(this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_vertices_of_mediator", n);
            
    n = this->get_number_of_edges();
    ar & boost::serialization::make_nvp("number_of_interface_edges", n);
    n = this->get_number_of_edges(this->m_partner_1, this->m_partner_2);
    ar & boost::serialization::make_nvp("number_of_bicolor_interface_edges", n);
    n = this->get_number_of_edges(this->m_partner_1, this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_mediated_interface_edges_with_first_partner", n);
    n = this->get_number_of_edges(this->m_partner_2, this->m_mediator);
    ar & boost::serialization::make_nvp("number_of_mediated_interface_edges_with_second_partner", n);
            
    n = this->get_number_of_facets();
    ar & boost::serialization::make_nvp("number_of_border_facets", n);
            
    Base::save(ar, version);
  }
    
  template <class MolecularInterface>
  template<class Archive>
  void
  T_Tricolor_interface<MolecularInterface>::
  load(Archive& ar, const unsigned version)
  {
    assert(false); 
  }
    
};//end namespace CSB

#endif
