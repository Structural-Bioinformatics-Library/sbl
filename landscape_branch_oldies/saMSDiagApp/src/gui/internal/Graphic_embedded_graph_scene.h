#ifndef _GRAPHIC_EMBEDDED_GRAPH_SCENE_H_
#define _GRAPHIC_EMBEDDED_GRAPH_SCENE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_embedded_graph_scene.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <vector>

#include <boost/graph/graph_traits.hpp>

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_embedded_graph_scene
//!
//! \brief A generic graphic scene
//!
//!
///////////////////////////////////////////////////////////////////////
template <class GraphicSceneBase,
	  class Graph,
	  class GetEmbedding>
class T_Graphic_embedded_graph_scene : public GraphicSceneBase{

  //Types

public:

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Graphic item
  typedef GraphicSceneBase                               Base;


  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_embedded_graph_scene<Base, 
					 Graph,
					 GetEmbedding>   Self;

  //Containers

public:

  typedef boost::graph_traits<Graph>                     Graph_traits;

  typedef typename  Graph_traits::vertex_descriptor      Vertex;

  typedef typename  Graph_traits::vertex_iterator        Vertex_iterator;

  typedef typename  Graph_traits::edge_descriptor        Edge;

  typedef typename  Graph_traits::edge_iterator          Edge_iterator;

  typedef typename Base::Graphic_item_vector_iterator    Graphic_item_vector_iterator;

  //Attributes

protected:

  const Graph* m_graph;


  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  T_Graphic_embedded_graph_scene(const Graph& graph, bool is_item_colored = true)
    : Base(is_item_colored),
      m_graph(&graph)
  {
    Base* graph_items_scene = this->add_sub_scene();
    Base* subgraphs_scene = this->add_sub_scene();
    Base* vertices_scene = graph_items_scene->add_sub_scene();
    for(Vertex_iterator it = boost::vertices(graph).first; it != boost::vertices(graph).second; it++)
      vertices_scene->add_point_with_info(GetEmbedding()(*it, graph), *it);
    Base* edges_scene = graph_items_scene->add_sub_scene();
    for(Edge_iterator it = boost::edges(graph).first; it != boost::edges(graph).second; it++)
      vertices_scene->add_segment_with_info(GetEmbedding()(*it, graph), *it);
  }

    T_Graphic_embedded_graph_scene(const Graph& graph, 
				   GraphicItem* scene, bool is_item_colored = true)
    : Base(scene, is_item_colored),
      m_graph(&graph)
  {
    Base* graph_items_scene = this->add_sub_scene();
    Base* subgraphs_scene = this->add_sub_scene();
    Base* vertices_scene = graph_items_scene->add_sub_scene();
    for(Vertex_iterator it = boost::vertices(graph).first; it != boost::vertices(graph).second; it++)
      vertices_scene->add_point_with_info(GetEmbedding()(*it, graph), *it);
    Base* edges_scene = graph_items_scene->add_sub_scene();
    for(Edge_iterator it = boost::edges(graph).first; it != boost::edges(graph).second; it++)
      vertices_scene->add_segment_with_info(GetEmbedding()(*it, graph), *it);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public:

  Base* get_graph_items_scene(void)
  {
    return this->get_ith_item(0);
  }

  Base* get_vertices_scene(void)
  {
    return this->get_graph_items_scene()->get_ith_item(0);
  }

  Base* get_edges_scene(void)
  {
    return this->get_graph_items_scene()->get_ith_item(1);
  }

  Base* get_subgraphs_scene(void)
  {
    return this->get_ith_item(1);
  }

  unsigned number_of_vertices()
  {
    return this->get_vertices_scene()->get_number_of_items();
  }

  GraphicItem* get_ith_vertex(unsigned i)
  {
    assert(i < this->get_vertices_scene()->get_number_of_items());
    return this->get_vertices_scene()->get_ith_item(i);
  }

  Graphic_item_vector_iterator vertices_begin()
  {
    return this->get_vertices_scene()->get_items().begin();
  }

  Graphic_item_vector_iterator vertices_end()
  {
    return this->get_vertices_scene()->get_items().end();
  }

  unsigned number_of_edges()
  {
    return this->get_edges_scene()->get_number_of_items();
  }

  GraphicItem* get_ith_edge(unsigned i)
  {
    assert(i < this->get_edges_scene()->get_number_of_items());
    return this->get_edges_scene()->get_ith_item(i);
  }

  Graphic_item_vector_iterator edges_begin()
  {
    return this->get_edges_scene()->get_items().begin();
  }

  Graphic_item_vector_iterator edges_end()
  {
    return this->get_edges_scene()->get_items().end();
  }

  unsigned number_of_subgraphs()
  {
    return this->get_subgraphs_scene()->get_number_of_items();
  }

  Base* get_ith_subgraph(unsigned i)
  {
    assert(i < this->get_subgraphs_scene()->get_number_of_items());
    return this->get_subgraphs_scene()->get_ith_item(i);
  }
  
  Graphic_item_vector_iterator subgraphs_begin()
  {
    return this->get_subgraphs_scene()->get_items().begin();
  }

  Graphic_item_vector_iterator subgraphs_end()
  {
    return this->get_subgraphs_scene()->get_items().end();
  }

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public:

  template <class SubGraph, class GetSubGraphEmbedding>
  Self* add_subgraph_scene(const SubGraph& graph, bool is_colored = true)
  {
    T_Graphic_embedded_graph_scene<Base, SubGraph, GetSubGraphEmbedding>* 
      item = new
      T_Graphic_embedded_graph_scene<Base, SubGraph, GetSubGraphEmbedding>(graph, is_colored);
    return this->get_subgraphs_scene()->add_item(item);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
