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
#ifndef _SBL_CSB_HIERARCHICAL_LABELS_FOREST_HPP_
#define _SBL_CSB_HIERARCHICAL_LABELS_FOREST_HPP_

/**
   \file  Hierarchical_labels_forest.hpp
   \brief Data structure encoding the hierarchy of systems' labels provided by a traits class.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li SBL/CADS/Directed_acyclic_graph.hpp
 
   <b>External Dependency list</b> : 

   \li boost/iterator

   \li boost/graph
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#include <SBL/CADS/Directed_acyclic_graph.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class MolecularSystemLabelsTraits> class  T_Hierarchical_labels_forest;

    /**
       \sbl_add_package_main_class{Molecular_structure_classifier, T_Hierarchical_labels_forest,
       Provides a forest structure associated to the labels defined in MolecularSystemLabelsTraits .,

       \tparam MolecularSystemLabelsTraits Definition of types related to
       labels\, as the \sbl_ref_package{MolecularSystemLabelsTraits} concept.  

       }
    */
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest
    {

    public:

      typedef T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>  Self;   

      //! System's label that can be either a partner, a mediator or a extra label.
      typedef typename MolecularSystemLabelsTraits::Label               Label;

      //! @}
      //! \internal
      //! \name Public Structures
      //! @{

    public:

      //! \internal
      //! \brief Representation of a label in the forest.
      class Label_property;

      //! \internal
      //! \brief Predicate functor checking that an input label is a child of a specified label in the forest.
      class Is_child_of_label;

      //! \internal
      //! \brief Predicate functor checking that an input label is the same or a child of a specified label in the forest.
      class Is_child_or_equal_label;

      //! \internal
      //! \brief Predicate functor checking that an input label is not a primitive label.
      class Is_hierarchical_label;

      //! \internal
      //! \brief Simple functor returning the label associated to a vertex of the forest.
      class Get_label_of_vertex;

      //! @}
      //! \internal
      //! \name Internal Public Types
      //! @{

    public:
      
      //! \internal
      //! \brief Representation of the labels' forest with a DAG.
      typedef CADS::T_Directed_acyclic_graph<Label_property>         Directed_acyclic_graph;

      //! \internal
      //! \brief Representation of a label as a vertex of the DAG.
      typedef typename Directed_acyclic_graph::Vertex                Vertex;

      //! \internal
      //! \brief Iterator over the vertices of the forest.
      typedef typename Directed_acyclic_graph::Vertices_iterator     Vertices_iterator;

      //! \internal
      //! \brief Iterator over the leaves of the forest.
      typedef typename Directed_acyclic_graph::
      Minimal_elements_iterator                                      Minimal_elements_iterator;

      //! \internal
      //! \brief Iterator over the leaves of the forest.
      typedef typename Directed_acyclic_graph::
      Maximal_elements_iterator                                      Maximal_elements_iterator;

      //! \internal
      //! \brief Iterator over the leaves of a given vertex, even if the vertex is a leaf. 
      typedef boost::filter_iterator
      <Is_child_or_equal_label, Minimal_elements_iterator>           Descendant_minimal_elements_iterator;

      //! \internal
      //! \brief Iterator over all vertices that are not a leaf.
      typedef boost::filter_iterator
      <Is_hierarchical_label, Vertices_iterator>                     Hierarchical_vertices_iterator;

      //! @}

    public:

      //! Iterator over the labels of the forest.
      typedef boost::transform_iterator
      <Get_label_of_vertex, Vertices_iterator>                       Labels_iterator;

      //! Iterator over the primitive labels of the forest.
      typedef boost::transform_iterator
      <Get_label_of_vertex, Minimal_elements_iterator>               Primitive_labels_iterator;

      //! Iterator over the primitive labels of the forest.
      typedef boost::transform_iterator
      <Get_label_of_vertex, Maximal_elements_iterator>               Root_labels_iterator;

      //! Iterator over all primitive labels descendant of a given label.
      typedef boost::transform_iterator
      <Get_label_of_vertex, Descendant_minimal_elements_iterator>    Descendant_primitive_labels_iterator;

      //! Iterator over all hierarchical labels.
      typedef boost::transform_iterator
      <Get_label_of_vertex, Hierarchical_vertices_iterator>          Hierarchical_labels_iterator;

      //! \name Attributes
      //! @{

    private:

      //! The forest of labels.
      Directed_acyclic_graph m_dag;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! It constructs automatically the forest from the labels defined in MolecularSystemLabelsTraits
      inline T_Hierarchical_labels_forest(void);

      //! @}
      //! \name Accessors
      //! @{

    public:

      /** Access to the DAG representing the forest.*/
      inline const Directed_acyclic_graph& get_directed_acyclic_graph(void)const;

      /** \brief Get the number of a primitive label among all primitive labels.
	  \details This is used to map the primitive labels to consecutive indices from 0.
	  \pre label is primitive.*/
      inline unsigned get_num_of_primitive_label(Label label)const;

      /** \brief Get the nth primitive label among all primitive labels.
	  \details This is used to map consecutive indices from 0 to primitive labels.
	  \pre n is less than the number of primitive labels.*/
      inline Label get_primitive_label_from_num(unsigned n)const;

      inline unsigned get_number_of_roots(void)const;

      //! @}
      //! \name Queries
      //! @{

    public:

      //! Check that a label is primitive.
      inline bool is_primitive_label(Label label)const;

      //! Check that label_1 is an ancestor of label_2.
      inline bool is_ancestor(Label label_1, Label label_2)const;

      //! @}
      //! \name Traversals
      //! @{

    public:

      //! Starts the set of labels.
      inline Labels_iterator labels_begin(void)const;

      //! Terminates the set of labels.
      inline Labels_iterator labels_end(void)const;

      //! Starts the set of primitive labels.
      inline Primitive_labels_iterator primitive_labels_begin(void)const;

      //! Terminates the set of primitive labels.
      inline Primitive_labels_iterator primitive_labels_end(void)const;

      //! Starts the set of primitive labels equal or having as parent the input label.
      inline Descendant_primitive_labels_iterator primitive_labels_begin(Label label)const;

      //! Terminates the set of primitive labels equal or having as parent the input label.
      inline Descendant_primitive_labels_iterator primitive_labels_end(Label label)const;

      //! Starts the set of hierarchical labels.
      inline Hierarchical_labels_iterator hierarchical_labels_begin(void)const;

      //! Terminates the set of hierarchical labels.
      inline Hierarchical_labels_iterator hierarchical_labels_end(void)const;

      //! Starts the set of hierarchical labels.
      inline Root_labels_iterator root_labels_begin(void)const;

      //! Terminates the set of hierarchical labels.
      inline Root_labels_iterator root_labels_end(void)const;

      //! @}
      //! \name I/O
      //! @{

    public:

      template <class OutputStream>
      inline void print_in_dot_format(OutputStream& out)const;

      inline void print_in_dot_format(void)const;

      //! @}

    };//end class T_Hierarchical_labels_forest

    //Implementation

    //! \internal
    //! \brief Representation of a label in the forest.
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Label_property
    {

    private:

      //! Label of the property.
      Label   m_label;

    public:

      //! Default constructor.
      inline Label_property(void)
      {
      }

      //! Set the label of the property.
      inline Label_property(Label label)
	:  m_label(label)
      {
      }

    public:

      //! Access to the label of the property.
      inline Label get_label(void)const
      {
	return this->m_label;
      }

    public:

      //! Dump the label in the output stream.
      template <class OutputStream>
      friend inline OutputStream& operator<<(OutputStream& out, const Label_property& p)
      {
	out << MolecularSystemLabelsTraits::to_string(p.m_label);
	return out;
      }

    };//end class T_Hierarchical_labels_forest::Label_property

    //! \internal
    //! Predicate functor checking that an input label is a child of a specified label in the forest.
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Is_child_of_label
    {
    public:
      //! Check that label of p_1 is an ancestor of label of p_1.
      inline bool operator()(const Label_property& p_1,
			     const Label_property& p_2)const
      {
	return p_2.get_label() == MolecularSystemLabelsTraits::get_parent_of(p_1.get_label());
      }
    };//end class T_Hierarchical_labels_forest::Is_child_of_label

    //! \internal
    //! Predicate functor checking that an input label is the same or a child of a specified label in the forest.
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Is_child_or_equal_label
    {

    private:

      //!  Reference to the forest.
      const Directed_acyclic_graph& m_dag;

      //! Reference label.
      Label         m_label;

    public:

      //! Initialize the reference to the forest and the reference label.
      inline Is_child_or_equal_label(const Directed_acyclic_graph& diagram, Label label)
	: m_dag(diagram), m_label(label)
      {
      }

    public:

      //! Check that a vertex has a label equal to the reference label, or that is a child of the reference label.
      inline bool operator()(Vertex v)const
      {
	Label parent = this->m_dag[v].get_label();
      
	while(MolecularSystemLabelsTraits::get_parent_of(parent) != parent && parent != this->m_label)
	  parent = MolecularSystemLabelsTraits::get_parent_of(parent);
	
	return this->m_label == parent;
      }      

    };//end class T_Hierarchical_labels_forest::Is_child_or_equal_label

    //! \internal
    //! Predicate functor checking that an input label is not a primitive label.
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Is_hierarchical_label
    {
    private:

      //! Reference to the forest.
      const Directed_acyclic_graph& m_dag;

    public:

      //! Initialize the reference to the forest.
      inline Is_hierarchical_label(const Directed_acyclic_graph& diagram)
	: m_dag(diagram)
      {
      }

    public:

      //! Check that the label associated to a given vertex is hierarchical. 
      template <class Vertex>
      inline bool operator()(Vertex label)const
      {
	return !this->m_dag.is_minimal_element(label);
      }      
    };//end class T_Hierarchical_labels_forest::Is_hierarchical_label

    //! \internal
    //! Simple functor returning the label associated to a vertex of the forest.
    template<class MolecularSystemLabelsTraits> 
    class T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Get_label_of_vertex
    {

    public:

      //! Type for boost iterator requirements.
      typedef Label result_type;

    private:

      const Directed_acyclic_graph* m_dag;

    public:

      inline Get_label_of_vertex(void)
	: m_dag(NULL)
      {
      }

      inline Get_label_of_vertex(const Directed_acyclic_graph& dag)
	: m_dag(&dag)
      {
      }

    public:

      //! Return the label associated to a vertex.
      inline Label operator()(Vertex v)const
      {
	assert(this->m_dag != NULL);
	return (*this->m_dag)[v].get_label();
      }

    };//end class T_Hierarchical_labels_forest::Get_label_of_vertex


    template<class MolecularSystemLabelsTraits> 
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    T_Hierarchical_labels_forest(void)
    {
      std::vector<Label_property> labels;
      for(unsigned i = 1; i <= MolecularSystemLabelsTraits::get_number_of_labels(); i++)
	{
	  labels.push_back(Label_property((Label)i));
	}
      this->m_dag.build_from_partially_ordered_set(labels.begin(), 
						   labels.end(),
						   Is_child_of_label());
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Label
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    get_primitive_label_from_num(unsigned n)const
    {
      assert(n < std::distance(this->primitive_labels_begin(),
			       this->primitive_labels_end()));

      Primitive_labels_iterator it = this->primitive_labels_begin();
      for(unsigned i = 0; i < n; i++)
	it++;

      return (Label)(*it);
    }

    template<class MolecularSystemLabelsTraits> 
    unsigned
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    get_number_of_roots(void)const
    {
      return std::distance(this->root_labels_begin(), this->root_labels_end());
    }

    template<class MolecularSystemLabelsTraits> 
    const typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Directed_acyclic_graph& 
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    get_directed_acyclic_graph(void)const
    {
      return this->m_dag;
    }

    template<class MolecularSystemLabelsTraits> 
    unsigned
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    get_num_of_primitive_label(Label label)const
    {
      assert(this->is_primitive_label(label));

      unsigned i = 0;
      Primitive_labels_iterator it = this->primitive_labels_begin();
      while(it != this->primitive_labels_end() &&
	    (Label)(*it) != label)
	{
	  i++;
	  it++;
	}

      assert(it != this->primitive_labels_end());
      return i;
    }

    template<class MolecularSystemLabelsTraits> 
    bool
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    is_primitive_label(Label label)const
    {
      std::size_t num = label;
      return (num <= MolecularSystemLabelsTraits::get_number_of_primitive_labels());
    }

    template<class MolecularSystemLabelsTraits> 
    bool
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    is_ancestor(Label label_1, Label label_2)const
    {
      if(label_1 == label_2)
	return false;

      Label parent = label_2;
      
      while(MolecularSystemLabelsTraits::get_parent_of(parent) != parent && parent != label_1)
	parent = MolecularSystemLabelsTraits::get_parent_of(parent);
	
      return parent == label_1;
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    labels_begin(void)const
    {
      return Labels_iterator(this->m_dag.vertices_begin(), 
			     Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    labels_end(void)const
    {
      return Labels_iterator(this->m_dag.vertices_end(), 
			     Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Primitive_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    primitive_labels_begin(void)const
    {
      return Primitive_labels_iterator(this->m_dag.minimal_elements_begin(),
				       Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Primitive_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    primitive_labels_end(void)const
    {
      return Primitive_labels_iterator(this->m_dag.minimal_elements_end(),
				       Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    Descendant_primitive_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    primitive_labels_begin(Label label)const
    {
      return Descendant_primitive_labels_iterator
	(Descendant_minimal_elements_iterator(Is_child_or_equal_label(this->m_dag, label),
					      this->m_dag.minimal_elements_begin(),
					      this->m_dag.minimal_elements_end()),
	 Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    Descendant_primitive_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    primitive_labels_end(Label label)const
    {
      return Descendant_primitive_labels_iterator
	(Descendant_minimal_elements_iterator(Is_child_or_equal_label(this->m_dag, label),
					      this->m_dag.minimal_elements_end(),
					      this->m_dag.minimal_elements_end()),
	 Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Hierarchical_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    hierarchical_labels_begin(void)const
    {
      return Hierarchical_labels_iterator
	(Hierarchical_vertices_iterator(Is_hierarchical_label(this->m_dag), 
					this->m_dag.vertices_begin(), 
					this->m_dag.vertices_end()),
	 Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Hierarchical_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    hierarchical_labels_end(void)const
    {
      return Hierarchical_labels_iterator
	(Hierarchical_vertices_iterator(Is_hierarchical_label(this->m_dag), 
					this->m_dag.vertices_end(), 
					this->m_dag.vertices_end()),
	 Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Root_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    root_labels_begin(void)const
    {
      return Root_labels_iterator(this->m_dag.maximal_elements_begin(),
				  Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    typename T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::Root_labels_iterator
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    root_labels_end(void)const
    {
      return Root_labels_iterator(this->m_dag.maximal_elements_end(),
				  Get_label_of_vertex(this->m_dag));
    }

    template<class MolecularSystemLabelsTraits> 
    template<class OutputStream> 
    void
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    print_in_dot_format(OutputStream& out)const
    {
      this->m_dag.print_in_dot_format(out);
    }

    template<class MolecularSystemLabelsTraits> 
    void
    T_Hierarchical_labels_forest<MolecularSystemLabelsTraits>::
    print_in_dot_format(void)const
    {
      this->print_in_dot_format<std::ostream>(std::cout);
    }

  }//end namespace CSB

}//end namespace SBL

#endif
