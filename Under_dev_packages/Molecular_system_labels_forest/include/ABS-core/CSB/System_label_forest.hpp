#ifndef _CSB_SYSTEM_LABEL_FOREST_HPP_
#define _CSB_SYSTEM_LABEL_FOREST_HPP_

//! \file System_label_forest.hpp
//!
//! \brief Data structure encoding the hierarchy of systems' labels provided by a traits class.
//!
//! \details Dependency level: 1

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _CADS_HASSE_DIAGRAM_HPP_
#include "CADS/Hasse_diagram.hpp"
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

namespace CSB{

  //List of classes
  template <class SystemLabelTraits> class  T_System_label_forest;

  //! \brief Provides a forest structure associated to the labels defined in \ref system-label-traits .
  template<typename _SystemLabelTraits> 
  class T_System_label_forest
  {

    //! \name Public Structures
    //! @{

  public:

    //! \brief Representation of a label in the forest.
    struct System_label_property;

    //! \brief Predicate functor checking that an input label is a child of a specified label in the forest.
    struct Is_child_of_system_label;

    //! \brief Predicate functor checking that an input label is the same or a child of a specified label in the forest.
    struct Is_child_or_equal_system_label;

    //! \brief Predicate functor checking that an input label is not a primitive label.
    struct Is_hierarchical_system_label;

    //! \brief Simple functor returning the label associated to a vertex of the forest.
    struct Get_system_label_of_vertex;

    //! @}
    //! \name Public Types
    //! @{

  public:

    //! \brief See \ref system-label-traits "SystemLabelTraits".
    typedef _SystemLabelTraits                     SystemLabelTraits;

    //! \brief The class itself.
    typedef T_System_label_forest
    <SystemLabelTraits>                            Self;

    //! \brief System's label that can be either a partner or a mediator.
    typedef typename SystemLabelTraits::
    System_label                                   System_label;

  public:
      
    //! \brief Representation of the labels' forest.
    typedef CADS::T_Hasse_diagram
    <System_label_property>                        Hasse_diagram;

    //! \brief Iterator over the vertices of the forest.
    typedef typename Hasse_diagram::
    Vertex_iterator                                Vertex_iterator;

    //! \brief Iterator over the labels of the forest.
    typedef boost::transform_iterator
    <Get_system_label_of_vertex, Vertex_iterator>  System_label_iterator;

    //! \brief Iterator over the leaves of the forest.
    typedef typename Hasse_diagram::
    Leaf_iterator                                  Leaf_iterator;

    //! \brief Iterator over the primitive labels of the forest.
    typedef boost::transform_iterator
    <Get_system_label_of_vertex, Leaf_iterator>    Primitive_system_label_iterator;

    //! \brief Iterator over the leaves of a given vertex, even if the vertex is a leaf. 
    typedef boost::filter_iterator
    <Is_child_or_equal_system_label, 
     Leaf_iterator>                                Out_leaf_iterator;

    //! \brief Iterator over all primitive labels having has equal or ancestor a given label.
    typedef boost::transform_iterator
    <Get_system_label_of_vertex, 
     Out_leaf_iterator>                            Out_primitive_system_label_iterator;

    //! \brief Iterator over all vertices that are not a leaf.
    typedef boost::filter_iterator
    <Is_hierarchical_system_label,
     Vertex_iterator>                              Hierarchical_vertex_iterator;

    //! \brief Iterator over all hierarchical labels.
    typedef boost::transform_iterator
    <Get_system_label_of_vertex, 
     Hierarchical_vertex_iterator>                 Hierarchical_system_label_iterator;

    //! @}
    //! \name Attributes
    //! @{

  private:

    //! \brief The forest of labels.
    Hasse_diagram m_diagram;

    //! @}
    //! \name Constructors
    //! @{

  public:

    //! \brief It constructs automatically the forest from the labels defined in \ref system-label-traits "SystemLabelTraits"
    inline T_System_label_forest(void);

    //! @}
    //! \name Accessors
    //! @{

  public:

    //! \brief Get the number of a primitive label among all primitive labels.
    //! \pre label is primitive.
    inline unsigned get_num_of_primitive_label(System_label label)const;

    //! \brief Get the nth primitive label among all primitive labels.
    //! \pre n is less than the number of primitive labels.
    inline System_label get_primitive_label_from_num(unsigned n)const;

    //! @}
    //! \name Queries
    //! @{

  public:

    //! \brief Check that a label is primitive.
    inline bool is_primitive_label(System_label label)const;

    //! \brief Check that label_1 is an ancestor of label_2.
    inline bool is_ancestor_of(System_label label_1, System_label label_2)const;

    //! @}
    //! \name Traversals
    //! @{

  public:

    //! \brief Starts the set of labels.
    inline System_label_iterator labels_begin(void)const;

    //! \brief Terminates the set of labels.
    inline System_label_iterator labels_end(void)const;

    //! \brief Starts the set of primitive labels.
    inline Primitive_system_label_iterator primitive_labels_begin(void)const;

    //! \brief Terminates the set of primitive labels.
    inline Primitive_system_label_iterator primitive_labels_end(void)const;

    //! \brief Starts the set of primitive labels equal or having as parent the input label.
    inline Out_primitive_system_label_iterator primitive_labels_begin(System_label label)const;

    //! \brief Terminates the set of primitive labels equal or having as parent the input label.
    inline Out_primitive_system_label_iterator primitive_labels_end(System_label label)const;

    //! \brief Starts the set of hierarchical labels.
    inline Hierarchical_system_label_iterator hierarchical_labels_begin(void)const;

    //! \brief Terminates the set of hierarchical labels.
    inline Hierarchical_system_label_iterator hierarchical_labels_end(void)const;

    //! @}
    //! \name I/O
    //! @{

  public:

    //! \brief Dump the forest into the stream out with dot format.
    template <class OutputStream>
    friend inline OutputStream& operator<<(OutputStream& out, const Self& F)
    {
      out << F.m_diagram;
      return out;
    }

    //! @}

  };//end class T_System_label_forest

    //Implementation

    //! \brief Representation of a label in the forest.
  template<typename SystemLabelTraits> 
  struct T_System_label_forest<SystemLabelTraits>::System_label_property
  {

  private:

    //! \brief label of the property.
    System_label   m_label;

    //! \brief maximal number of layers in the forest.
    unsigned       m_maximal_size;

  public:

    //! \brief Set only the maximal size of the forest.
    inline System_label_property(void)
      : m_maximal_size(this->get_maximal_size())
    {
    }

    //! \brief Set the label of the property and the maximal size of the forest.
    inline System_label_property(System_label label)
      :  m_maximal_size(this->get_maximal_size()),
	 m_label(label)
    {
    }

  public:

    //! \brief Access to the label of the property.
    inline System_label get_label(void)const
    {
      return this->m_label;
    }

    //! \brief Layer of the property, the name function being used for partial order set representation.
    //! \details It computes the size from the depth of children of the label. 
    inline unsigned size(void)const
    {
      unsigned i = 0;
      System_label label = this->m_label;
      while(SystemLabelTraits::get_parent_of(label) != label)
	{
	  i++;
	  label = SystemLabelTraits::get_parent_of(label);
	}
      return this->m_maximal_size - i + 1;
    }

  public:

    //! \brief Dump the label in the stream out for a dot format file.
    template <class OutputStream>
    friend inline OutputStream& operator<<(OutputStream& out, const System_label_property& p)
    {
      out << "label = " << SystemLabelTraits::to_string(p.m_label);
      return out;
    }

  private:

    //! \brief Compute the number of layers in the forest by searching the label having the deepest child.
    inline unsigned get_maximal_size(void)const
    {
      unsigned max = 0;
      for(unsigned i = 0; i < SystemLabelTraits::get_number_of_systems_labels(); i++)
	{
	  unsigned n = 0;
	  System_label label = (System_label)i;
	  while(SystemLabelTraits::get_parent_of(label) != label)
	    {
	      n++;
	      label = SystemLabelTraits::get_parent_of(label);
	    }
	  if(n > max) 
	    max = n;
	}
      return max;
    }

  };//end struct System_label_forest::System_label_property

  //! \brief Predicate functor checking that an input label is a child of a specified label in the forest.
  template<typename SystemLabelTraits> 
  struct T_System_label_forest<SystemLabelTraits>::Is_child_of_system_label
  {

    //! \brief Check that label of p_1 is an ancestor of label of p_1.
    inline bool operator()(const System_label_property& p_1,
			   const System_label_property& p_2)const
    {
      return p_2.get_label() == SystemLabelTraits::get_parent_of(p_1.get_label());
    }
  };//end struct T_System_label_forest::Is_child_of_system_label

  //! \brief Predicate functor checking that an input label is the same or a child of a specified label in the forest.
  template<typename SystemLabelTraits> 
  struct T_System_label_forest<SystemLabelTraits>::Is_child_or_equal_system_label
  {

  private:

    //! \brief Reference to the forest.
    const Hasse_diagram& m_diagram;

    //! \brief Reference label.
    System_label         m_label;

  public:

    //! \brief Initialize the reference to the forest and the reference label.
    inline Is_child_or_equal_system_label(const Hasse_diagram& diagram, System_label label)
      : m_diagram(diagram), m_label(label)
    {
    }

  public:

    //! \brief Check that a vertex has a label equal to the reference label, or that is a child of the reference label.
    template <class Vertex>
    inline bool operator()(Vertex label)const
    {
      return (System_label)label == this->m_label || 
	this->m_diagram.is_ancestor_of(this->m_label, label);
    }      

  };//end struct T_System_label_forest::Is_child_or_equal_system_label

  //! \brief Predicate functor checking that an input label is not a primitive label.
  template<typename SystemLabelTraits> 
  struct T_System_label_forest<SystemLabelTraits>::Is_hierarchical_system_label
  {
  private:

    //! \brief Reference to the forest.
    const Hasse_diagram& m_diagram;

  public:

    //! \brief Initialize the reference to the forest.
    inline Is_hierarchical_system_label(const Hasse_diagram& diagram)
      : m_diagram(diagram)
    {
    }

  public:

    //! \brief Check that the label associated to a given vertex is hierarchical. 
    template <class Vertex>
    inline bool operator()(Vertex label)const
    {
      return this->m_diagram.get_number_of_children(label) > 0;
    }      
  };//end struct T_System_label_forest::Is_hierarchical_system_label

  //! \brief Simple functor returning the label associated to a vertex of the forest.
  template<typename SystemLabelTraits> 
  struct T_System_label_forest<SystemLabelTraits>::Get_system_label_of_vertex
  {

    //! \brief Type for boost iterator requirements.
    typedef System_label result_type;

    //! Return the label associated to a vertex.
    template <class Vertex>
    inline System_label operator()(Vertex label)const
    {
      return (System_label)label;
    }

  };//end struct T_System_label_forest::Get_system_label_of_vertex


  template<typename SystemLabelTraits> 
  T_System_label_forest<SystemLabelTraits>::
  T_System_label_forest(void)
  {
    std::vector<System_label> systems_labels;
    for(unsigned i = 0; i < SystemLabelTraits::get_number_of_systems_labels(); i++)
      systems_labels.push_back((System_label)i);
    this->m_diagram.build_from_partial_order_set(systems_labels.begin(), 
						 systems_labels.end(),
						 Is_child_of_system_label());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::System_label
  T_System_label_forest<SystemLabelTraits>::
  get_primitive_label_from_num(unsigned n)const
  {
    assert(n < std::distance(this->primitive_labels_begin(),
			     this->primitive_labels_end()));

    Primitive_system_label_iterator it = this->primitive_labels_begin();
    for(unsigned i = 0; i < n; i++)
      it++;

    return (System_label)(*it);
  }

  template<typename SystemLabelTraits> 
  unsigned
  T_System_label_forest<SystemLabelTraits>::
  get_num_of_primitive_label(System_label label)const
  {
    assert(this->is_primitive_label(label));

    unsigned i = 0;
    Primitive_system_label_iterator it = this->primitive_labels_begin();
    while(it != this->primitive_labels_end() &&
	  (System_label)(*it) != label)
      {
	i++;
	it++;
      }

    assert(it != this->primitive_labels_end());
    return i;
  }

  template<typename SystemLabelTraits> 
  bool
  T_System_label_forest<SystemLabelTraits>::
  is_primitive_label(System_label label)const
  {
    return (this->m_diagram.get_number_of_children(label) == 0);
  }

  template<typename SystemLabelTraits> 
  bool
  T_System_label_forest<SystemLabelTraits>::
  is_ancestor_of(System_label label_1, System_label label_2)const
  {
    this->m_diagram.is_ancestor_of(label_1, label_2);
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::System_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  labels_begin(void)const
  {
    return System_label_iterator(this->m_diagram.vertices_begin(), 
				 Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::System_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  labels_end(void)const
  {
    return System_label_iterator(this->m_diagram.vertices_end(), 
				 Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Primitive_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  primitive_labels_begin(void)const
  {
    return Primitive_system_label_iterator(this->m_diagram.leafs_begin(),
					   Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Primitive_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  primitive_labels_end(void)const
  {
    return Primitive_system_label_iterator(this->m_diagram.leafs_end(),
					   Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Out_primitive_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  primitive_labels_begin(System_label label)const
  {
    return Out_primitive_system_label_iterator
      (Out_leaf_iterator(Is_child_or_equal_system_label(this->m_diagram, label),
			 this->m_diagram.leafs_begin(),
			 this->m_diagram.leafs_end()),
       Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Out_primitive_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  primitive_labels_end(System_label label)const
  {
    return Out_primitive_system_label_iterator
      (Out_leaf_iterator(Is_child_or_equal_system_label(this->m_diagram, label),
			 this->m_diagram.leafs_end(),
			 this->m_diagram.leafs_end()),
       Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Hierarchical_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  hierarchical_labels_begin(void)const
  {
    return Hierarchical_system_label_iterator
      (Hierarchical_vertex_iterator(Is_hierarchical_system_label(this->m_diagram), 
				    this->m_diagram.vertices_begin(), 
				    this->m_diagram.vertices_end()),
       Get_system_label_of_vertex());
  }

  template<typename SystemLabelTraits> 
  typename T_System_label_forest<SystemLabelTraits>::Hierarchical_system_label_iterator
  T_System_label_forest<SystemLabelTraits>::
  hierarchical_labels_end(void)const
  {
    return Hierarchical_system_label_iterator
      (Hierarchical_vertex_iterator(Is_hierarchical_system_label(this->m_diagram), 
				    this->m_diagram.vertices_end(), 
				    this->m_diagram.vertices_end()),
       Get_system_label_of_vertex());
  }


};//end namespace CSB

#endif
