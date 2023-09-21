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
#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#define _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_

/**
   \file Directed_acyclic_graph_with_layers.hpp
   \brief Generic representation of a directed acyclic graph with layers.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/CADS/Directed_acyclic_graph.hpp
     
   <b>External Dependency list</b> : 
*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#include <SBL/CADS/Directed_acyclic_graph.hpp>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template <class VertexProperty, class EdgeProperty> class T_Directed_acyclic_graph_with_layers;
 
    /**
       \sbl_add_package_main_class{Directed_acyclic_graph, T_Directed_acyclic_graph_with_layers,
       Generic representation of a directed acyclic graph with layers.,

       \details

       It inherits from the T_Directed_acyclic_graph class\, and add a layer representation to the data structure. The T_Directed_acyclic_graph_with_layers class provides:

       \li manipulators for the layers\,

       \li overloaded methods from the base class.

       \tparam VertexProperty Information attached to the vertices (default is Directed_acyclic_graph_default_property).

       \tparam EdgeProperty Information attached to the edges (default is Directed_acyclic_graph_default_property).
       }
     
    */
    template <class VertexProperty = Directed_acyclic_graph_default_property,
	      class EdgeProperty = Directed_acyclic_graph_default_property>
    class T_Directed_acyclic_graph_with_layers
      : public T_Directed_acyclic_graph<VertexProperty, EdgeProperty> 
    {

      //This class is serializable
      friend class boost::serialization::access;

      //Types

    public:

      typedef T_Directed_acyclic_graph_with_layers<VertexProperty, 
						   EdgeProperty>     Self;

      typedef T_Directed_acyclic_graph<VertexProperty, EdgeProperty> Base;

    public:

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Orientation_type
      typedef typename Base::Orientation_type                        Orientation_type;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Vertex
      typedef typename Base::Vertex                                  Vertex;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Edge
      typedef typename Base::Edge                                    Edge;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Vertices_iterator
      typedef typename Base::Vertices_iterator                       Vertices_iterator;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Edges_iterator
      typedef typename Base::Edges_iterator                          Edges_iterator;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Children_iterator
      typedef typename Base::Children_iterator                       Children_iterator;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::Parents_iterator
      typedef typename Base::Parents_iterator                        Parents_iterator;

      //! Representation of a layer of the graph.
      typedef std::set<Vertex>                                        Layer;

    private:

      //! Representation of all the layers of the graph.
      typedef std::vector<Layer>                                     Layer_vector;

    public:

      //! Iterator over all the vertices of a given layer.
      typedef typename Layer::const_iterator                         Layer_iterator;

    private:

      //! Map the vertices to their height.
      typedef std::map<Vertex, unsigned>                              Vertex_to_height_map;

      //! \name Attributes
      //! @{

    private:

      //! Container of the layers of the graph.
      Layer_vector           m_layers;
    
      //! Map the vertices to their height.
      Vertex_to_height_map   m_heights;

      //! Dot graph vertex label
      std::string m_dot_graph_vertex_label;
      
      //! @}
      //! \name Constructors 
      //! @{


    public:

      //! \brief Default constructor creating an empty directed acyclic graph with no layer.
      //! \param orientation defines the orientation of the edges.
      inline T_Directed_acyclic_graph_with_layers(Orientation_type orientation = Base::MAXIMAL_ROOT_ORIENTATION);
    
      //! @}
      //! \name Graph
      //! @{

    public:

      inline void clear(void);

      //! @}
      //! \name Layers
      //! @{

      //Accessors

    public:

      //! Access to the number of layers in the graph.
      inline unsigned get_number_of_layers(void)const;

      //! Access to the number of vertices with the input height.
      inline unsigned get_number_of_vertices(unsigned height)const;

      //! Access to the height of a vertex.
      //! \pre The vertex has a height.
      inline unsigned get_height(Vertex v)const;

      //! Return true if v is an associated height
      inline bool has_height(Vertex v)const;

      //Modifiers

    public:
      //! Dot graph vertex label
      void set_dot_graph_vertex_label(std::string vlabel){m_dot_graph_vertex_label = vlabel;}
      
      //! \brief Increment the maximal height by adding k layers.
      //! \pre k > 0.
      inline unsigned increment_maximal_height(unsigned k = 1);

      inline void set_height(Vertex v, unsigned);

      //Traversals

    public:
    
      //! Starts the set of vertices (possibly empty) with the input height.
      inline Layer_iterator layer_begin(unsigned height)const;

      //! Ends the set of vertices (possibly empty) with the input height.
      inline Layer_iterator layer_end(unsigned height)const;
    
      //! @}
      //! \name Vertices
      //! @{

    private:

      //! Forbids the creation of a vertex without height.
      inline Vertex add_vertex(void);

      //! Forbids the creation of a vertex without height.
      inline Vertex add_vertex(const VertexProperty& p);

    public:

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_number_of_vertices
      inline unsigned get_number_of_vertices(void)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::operator[](Vertex v)
      inline VertexProperty& operator[](Vertex v);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::operator[](Vertex v)const
      inline const VertexProperty& operator[](Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::is_empty
      inline bool is_empty(void)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::find_vertices_compared_to_data
      template<class Comparator, class DataType, class OutputIterator>
      inline OutputIterator find_vertices_compared_to_data(const DataType& data, OutputIterator out,
							   const Comparator& compare = Comparator())const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::find_first_vertex_compared_to_data
      template<class Comparator, class DataType>
      inline bool find_first_vertex_compared_to_data(const DataType& data, Vertex& v,
						     const Comparator& compare = Comparator())const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::vertices_begin
      inline Vertices_iterator vertices_begin(void)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::vertices_end
      inline Vertices_iterator vertices_end(void)const;

      //! \brief Add a vertex with no property in the graph, at a height h.
      //! \pre 0 < get_number_of_layers().
      //! \pre height < get_number_of_layers().
      inline Vertex add_vertex(unsigned height);

      //! \brief Add a vertex with a property p in the graph, at a height h.
      //! \pre 0 < get_number_of_layers().
      //! \pre height < get_number_of_layers().
      inline Vertex add_vertex(const VertexProperty& p, unsigned height);

      //! \copybrief SBL::CADS::T_Directed_acyclic_graph::remove_vertex
      //! \details It also removes v from its layer.
      inline void remove_vertex(Vertex v);

      //! @}
      //! \name Edges
      //! @{

    public:

      //! \copybrief SBL::CADS::T_Directed_acyclic_graph::add_edge(Vertex u, Vertex v)
      //! \pre get_height(u) != get_height(v).
      //! \pre get_height(u) > get_height(v) iff the graph is maximal root oriented.
      inline Edge add_edge(Vertex u, Vertex v);

      //! \copybrief SBL::CADS::T_Directed_acyclic_graph::add_edge(Vertex u, Vertex v, const EdgeProperty& p)
      //! \pre get_height(u) != get_height(v).
      //! \pre get_height(u) > get_height(v) iff the graph is maximal root oriented.
      inline Edge add_edge(Vertex u, Vertex v, const EdgeProperty& p);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_number_of_edges
      inline unsigned get_number_of_edges(void)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_edge
      inline Edge get_edge(Vertex u, Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::operator[](Edge e)
      inline EdgeProperty& operator[](Edge e);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::operator[](Edge e)const
      inline const EdgeProperty& operator[](Edge e)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::clear_vertex(Vertex v)
      inline void clear_vertex(Vertex v);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::remove_edge(Vertex u, Vertex v)
      inline void remove_edge(Vertex u, Vertex v);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::remove_edge(Edge e)
      inline void remove_edge(Edge e);
  
      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::edges_begin
      inline Edges_iterator edges_begin()const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::edges_end
      inline Edges_iterator edges_end()const;

      //! @}
      //! \name Parent / Child
      //! @{

    public:

      //! \copybrief SBL::CADS::T_Directed_acyclic_graph::is_ancestor
      //! \details In particular, if the height of u is lower or equal
      //! to the height of v, it returns false.
      inline bool is_ancestor(Vertex u, Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_number_of_parents
      inline unsigned get_number_of_parents(Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_number_of_children
      inline unsigned get_number_of_children(Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_parent
      inline Vertex get_parent(Edge e)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_child
      inline Vertex get_child(Edge e)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::is_parent
      inline bool is_parent(Vertex u, Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::clear_children
      inline void clear_children(Vertex v);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::clear_parents
      inline void clear_parents(Vertex v);

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::children_begin
      inline Children_iterator children_begin(Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::children_end
      inline Children_iterator children_end(Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::parents_begin
      inline Parents_iterator parents_begin(Vertex v)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::parents_end
      inline Parents_iterator parents_end(Vertex v)const;


      //! @}
      //! \name Partial Order Set Builder
      //! @{

    public:


      //! \copybrief SBL::CADS::T_Directed_acyclic_graph::build_from_partially_ordered_set
      //! \details The range [begin, end) defines a set of pairs
      //! (height, element) allowing to associate an height to each
      //! element of the partially ordered set. Note that each element has to be unique (i.e multiplicity is not allowed).
      //! \pre get_height(u) != get_height(v).
      //! \pre get_height(u) > get_height(v) iff the graph is maximal root oriented.
      template <class PartialOrderPredicate, class InputIterator>
      inline void build_from_partially_ordered_set(InputIterator begin, InputIterator end, 
						   const PartialOrderPredicate& order);

      //! @}
      //! \name Subgraph Manipulators
      //! @{

    public:

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_induced_subgraph
      template <class InputIterator, class OutputIterator>
      inline OutputIterator get_induced_subgraph(InputIterator begin, InputIterator end,
						 OutputIterator out)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_descendant_ancestor_subgraph
      template <class OutputIterator>
      inline OutputIterator get_descendant_ancestor_subgraph(Vertex u, Vertex v,
							     OutputIterator out)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_subgraph
      template <class VertexIterator, class EdgeIterator>
      inline void get_subgraph(VertexIterator v_begin, VertexIterator v_end,
			       EdgeIterator e_begin, EdgeIterator e_end,
			       Self& subgraph)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::get_edge_subgraph
      template <class InputIterator>
      inline void get_edge_subgraph(InputIterator begin, InputIterator end, Self& subgraph)const;

      //! @}
      //! \name I/O
      //! @{

    public:

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::print_in_dot_format(OutputStream& out)const
      template <class OutputStream>
      inline void print_in_dot_format(OutputStream& out, bool enforced_rank = true)const;

      //! \copydoc SBL::CADS::T_Directed_acyclic_graph::print_in_dot_format(void)const
      inline void print_in_dot_format(bool enforced_rank = true)const;

    };//end class T_Directed_acyclic_graph_with_layers

    //Implementation

    template <class VertexProperty, class EdgeProperty>
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    T_Directed_acyclic_graph_with_layers(Orientation_type orientation)
      : Base(orientation)
    {
      m_dot_graph_vertex_label = "rank";
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    clear(void)
    {
      Base::clear();
      this->m_layers.clear();
      this->m_heights.clear();
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_layers(void)const
    {
      return this->m_layers.size();
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_vertices(unsigned height)const
    {
      if(height >= this->get_number_of_layers())
	return 0;
      else
	return this->m_layers[height].size();
    }


    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_height(Vertex v)const
    {
      assert(this->m_heights.find(v) != this->m_heights.end());
      return this->m_heights.find(v)->second;
    }
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    has_height(Vertex v)const
    {
      return this->m_heights.find(v) != this->m_heights.end();
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    increment_maximal_height(unsigned k)
    {
      assert(k > 0);

      for(unsigned i = 0; i < k; i++)
	this->m_layers.push_back(Layer());

      return this->get_number_of_layers();
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    set_height(Vertex v, unsigned h)
    {
      assert(!this->has_height(v));
      if(h >= this->get_number_of_layers())
	this->increment_maximal_height(h - this->get_number_of_layers() + 1);
      this->m_heights.insert(std::make_pair(v, h));
      this->m_layers[h].insert(v);
    }
    
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Layer_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    layer_begin(unsigned height)const
    {
      if(height >= this->get_number_of_layers())
	return Layer_iterator();
      else
	return this->m_layers[height].begin();
    }
    
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Layer_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    layer_end(unsigned height)const
    {
      if(height >= this->get_number_of_layers())
	return Layer_iterator();
      else
	return this->m_layers[height].end();
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_vertices(void)const
    {
      return Base::get_number_of_vertices();
    }

    template <class VertexProperty, class EdgeProperty>
    VertexProperty& 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    operator[](Vertex v)
    {
      return Base::operator[](v);
    }

    template <class VertexProperty, class EdgeProperty>
    const VertexProperty& 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    operator[](Vertex v)const
    {
      return Base::operator[](v);
    }

    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    is_empty(void)const
    {
      return Base::is_empty();
    }

    template <class VertexProperty, class EdgeProperty>
    template<class Comparator, class DataType, class OutputIterator>
    OutputIterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    find_vertices_compared_to_data(const DataType& data, OutputIterator out,
				   const Comparator& compare)const
    {
      return Base::find_vertices_compared_to_data(data, out, compare);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertices_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    vertices_begin(void)const
    {
      return Base::vertices_begin();
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertices_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    vertices_end(void)const
    {
      return Base::vertices_end();
    }


    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    add_vertex(unsigned height)
    {
      assert(this->get_number_of_layers() > 0);
      assert(height < this->get_number_of_layers());

      Vertex v = Base::add_vertex();
      this->m_layers[height].insert(v);
      this->m_heights.insert(std::make_pair(v, height));
      return v;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    add_vertex(const VertexProperty& p, unsigned height)
    {
      assert(this->get_number_of_layers() > 0);
      assert(height < this->get_number_of_layers());

      Vertex v = Base::add_vertex(p); // add vertex and attach property
      this->m_layers[height].insert(v);
      this->m_heights.insert(std::make_pair(v, height));
      return v;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    remove_vertex(Vertex v)
    {
      this->m_layers[this->get_height(v)].erase(v);
      this->m_heights.erase(v);
      Base::remove_vertex(v);
    }
      
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    add_edge(Vertex u, Vertex v)
    {
      assert(this->get_height(u) != this->get_height(v));
      assert(Base::is_maximal_root_oriented() == (this->get_height(u) > this->get_height(v)));
      return Base::add_edge(u, v);
    }
    
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    add_edge(Vertex u, Vertex v, const EdgeProperty& p)
    {
      assert(this->get_height(u) != this->get_height(v));
      assert(Base::is_maximal_root_oriented() == (this->get_height(u) > this->get_height(v)));
      return Base::add_edge(u, v, p);
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned 
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_edges(void)const
    {
      return Base::get_number_of_edges();
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_edge(Vertex u, Vertex v)const
    {
      return Base::get_edge(u, v);
    }

    template <class VertexProperty, class EdgeProperty>
    EdgeProperty&
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    operator[](Edge e)
    {
      return Base::operator[](e);
    }

    template <class VertexProperty, class EdgeProperty>
    const EdgeProperty&
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    operator[](Edge e)const
    {
      return Base::operator[](e);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    clear_vertex(Vertex v)
    {
      Base::clear_vertex(v);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    remove_edge(Vertex u, Vertex v)
    {
      Base::remove_edge(u, v);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    remove_edge(Edge e)
    {
      Base::remove_edge(e);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edges_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    edges_begin(void)const
    {
      return Base::edges_begin();
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edges_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    edges_end(void)const
    {
      return Base::edges_end();
    }
    
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    is_ancestor(Vertex u, Vertex v)const
    {
      // return Base::is_ancestor(u, v);
      if(this->is_maximal_root_oriented())
	if(this->get_height(u) <= this->get_height(v))
	  return false;
      if(!this->is_maximal_root_oriented())
	if(this->get_height(u) >= this->get_height(v))
	  return false;

      if(this->is_parent(u, v))
	return true;
      else      
	for(Children_iterator it = this->children_begin(u); it != this->children_end(u); it++)
	  if(this->is_ancestor(*it, v))
	    return true;

      return false;
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_parents(Vertex v)const
    {
      return Base::get_number_of_parents(v);
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_number_of_children(Vertex v)const
    {
      return Base::get_number_of_children(v);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_parent(Edge e)const
    {
      return Base::get_parent(e);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_child(Edge e)const
    {
      return Base::get_child(e);
    }

    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    is_parent(Vertex u, Vertex v)const
    {
      return Base::is_parent(u, v);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    clear_children(Vertex v)
    {
      Base::clear_children(v);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    clear_parents(Vertex v)
    {
      Base::clear_parents(v);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Children_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    children_begin(Vertex v)const
    {
      return Base::children_begin(v);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Children_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    children_end(Vertex v)const
    {
      return Base::children_end(v);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Parents_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    parents_begin(Vertex v)const
    {
      return Base::parents_begin(v);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Parents_iterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    parents_end(Vertex v)const
    {
      return Base::parents_end(v);
    }

    // Recall that we iterate on pairs (height, element)
    // Example:  for structural motifs, iterator on
    // list<std::pair<unsigned, Residue_set> > motifs_one, motifs_two;
    template <class VertexProperty, class EdgeProperty>
    template <class PartialOrderPredicate, class InputIterator>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    build_from_partially_ordered_set(InputIterator begin, InputIterator end, 
				     const PartialOrderPredicate& order)
    {
      assert(Base::is_empty());

      //First, insert the vertices
      for(InputIterator it = begin; it != end; it++)
	{
	  // make sure the largest height matches that of the vertex to be added
	  while(this->get_number_of_layers() <= it->first)
	    this->increment_maximal_height();
	  // now, add the vertex
	  // Exple for structural motifs:  (it->first : motif size, it->second: residue_set)
	  this->add_vertex(it->second, it->first); 
	}

      //Second, link all the parent-child vertices.
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++)
	{
	  Vertices_iterator jt = it;
	  jt++;
	  for(; jt != this->vertices_end(); jt++)
	    {
	      const typename InputIterator::value_type::second_type& v_1 = (*this)[*it];
	      const typename InputIterator::value_type::second_type& v_2 = (*this)[*jt];
	      bool is_parent_child = true;
	      bool is_v_1_smaller;
	      if(order(v_1, v_2))
		is_v_1_smaller = true;
	      else if(order(v_2, v_1))
		is_v_1_smaller = false;
	      else
		continue;
		
	      for(Vertices_iterator kt = this->vertices_begin(); 
		  kt != this->vertices_end() && is_parent_child; kt++)
		if(kt == it || kt == jt)
		  continue;
		else if( is_v_1_smaller && order(v_1, (*this)[*kt]) && order((*this)[*kt], v_2))
		  is_parent_child = false;
		else if(!is_v_1_smaller && order(v_2, (*this)[*kt]) && order((*this)[*kt], v_1))
		  is_parent_child = false;

	      if(is_parent_child)
		{
		  if(is_v_1_smaller == Base::is_maximal_root_oriented())
		    this->add_edge(*jt, *it);
		  else 
		    this->add_edge(*it, *jt);
		}
	    }
	}//end iterating over pairs of vertices
    
    }

    template <class VertexProperty, class EdgeProperty>
    template <class VertexIterator, class EdgeIterator>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_subgraph(VertexIterator v_begin, VertexIterator v_end,
		 EdgeIterator e_begin, EdgeIterator e_end, Self& subgraph)const
    {
      std::map<Vertex, Vertex> global_to_local;
      for(VertexIterator it = v_begin; it != v_end; it++)
	{
	  unsigned height = this->get_height(*it);
	  if(height >= subgraph.get_number_of_layers())
	    subgraph.increment_maximal_height(height - subgraph.get_number_of_layers() + 1);

	  if(global_to_local.find(*it) == global_to_local.end())
	    {
	      Vertex u = subgraph.add_vertex((*this)[*it], height);
	      global_to_local.insert(std::make_pair(*it, u));
	    }
	}

      for(EdgeIterator it = e_begin; it != e_end; it++)
	subgraph.add_edge(global_to_local[this->get_parent(*it)],
			  global_to_local[this->get_child(*it)],
			  (*this)[*it]);
      
    }

    template <class VertexProperty, class EdgeProperty>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_induced_subgraph(InputIterator begin, InputIterator end, OutputIterator out)const
    {
      return Base::get_induced_subgraph(begin, end, out);
    }

    template <class VertexProperty, class EdgeProperty>
    template <class OutputIterator>
    OutputIterator
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_descendant_ancestor_subgraph(Vertex u, Vertex v, OutputIterator out)const
    {
      return Base::get_descendant_ancestor_subgraph(u, v, out);
    }

    template <class VertexProperty, class EdgeProperty>
    template <class InputIterator>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    get_edge_subgraph(InputIterator begin, InputIterator end, Self& subgraph)const
    {
      std::map<Vertex, Vertex> global_to_local;
      for(InputIterator it = begin; it != end; it++)
	{
	  Vertex u, v;

	  unsigned height = this->get_height(this->get_parent(*it));
	  if(subgraph.get_number_of_layers() <= height)
	    subgraph.increment_maximal_height(height - subgraph.get_number_of_layers() + 1);

	  typename std::map<Vertex, Vertex>::const_iterator find;
	  find = global_to_local.find(this->get_parent(*it));
	  if(find == global_to_local.end())
	    {
	      u = subgraph.add_vertex((*this)[this->get_parent(*it)], 
				      this->get_height(this->get_parent(*it)));
	      global_to_local.insert(std::make_pair(this->get_parent(*it), u));
	    }
	  else
	    u = find->second;

	  find = global_to_local.find(this->get_child(*it));
	  if(find == global_to_local.end())
	    {
	      v = subgraph.add_vertex((*this)[this->get_child(*it)], 
				      this->get_height(this->get_child(*it)));
	      global_to_local.insert(std::make_pair(this->get_child(*it), v));
	    }
	  else
	    v = find->second;
	
	  //avoid redundancy
	  if(!subgraph.is_parent(u, v))
	    subgraph.add_edge(u, v, (*this)[*it]);
	}
    
    }
  
    template <class VertexProperty, class EdgeProperty>
    template <class OutputStream>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    print_in_dot_format(OutputStream& out, bool enforce_rank)const
    {
      out << "digraph H{" << std::endl;
      out << "splines=false" << std::endl;

      out << "rankdir=TB" << std::endl;
   
      std::map<Vertex, unsigned> vertex_indices;
      unsigned i = 0;
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++,i++)
	{
	  // record vertex index
	  vertex_indices.insert(std::make_pair(*it, i));

	  /* old: label: output of the vertex property operator<<
	  out << "V" << i << "[" << m_dot_graph_vertex_label << "=" << this->get_height(*it);
	  out << ",label=\"";
	  std::ostringstream oss;
	  oss << (*this)[*it]; // call operator << of the vertex property
	  out << oss.str() << "\"];" << std::endl;
	  */
	  // the label incorporates the height and the output of the vertex property operator<<
	  out << "V" << i << "["; // << m_dot_graph_vertex_label << "=" << this->get_height(*it);
	  out << "label=\"" << this->get_height(*it) << ";";
	  std::ostringstream oss;
	  oss << (*this)[*it]; // call operator << of the vertex property
	  out << oss.str() << "\"];" << std::endl;
	}    
   
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++)
	for(Children_iterator jt = this->children_begin(*it); jt != this->children_end(*it); jt++)
	  {
	    Vertex v = *it;
	    Vertex u = *jt;
	    out << "V" << vertex_indices[v] 
		<< " -> V" << vertex_indices[u]
		<< "[label=\"";
	    std::ostringstream oss;
	    oss << (*this)[this->get_edge(v, u)];
	    out << oss.str() << "\"];" << std::endl;
	  }    

      if(enforce_rank)
	{
	  for(unsigned i = 0; i < this->get_number_of_layers(); i++)
	    for(Layer_iterator it = this->layer_begin(i); it != this->layer_end(i); it++)
	      for(unsigned j = i + 1; j < this->get_number_of_layers(); j++)
		for(Layer_iterator jt = this->layer_begin(j); jt != this->layer_end(j); jt++)
		  {
		    Vertex u = *it;
		    Vertex v = *jt;
		    if(!this->is_maximal_root_oriented())
		      std::swap(u, v);
		    if(!this->is_parent(v, u))
		      out << "V" << vertex_indices[v] << " -> V" << vertex_indices[u]
			  << "[style=invis];" << std::endl;
		  }
	}
		
      out << "}" << std::endl;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::
    print_in_dot_format(bool enforced_rank)const
    {
      this->print_in_dot_format<std::ostream>(std::cout, enforced_rank);
    }

  }//end namespace CADS

}//end namespace SBL

#endif
