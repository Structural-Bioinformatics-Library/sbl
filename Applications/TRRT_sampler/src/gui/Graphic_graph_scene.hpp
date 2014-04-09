#ifndef _GRAPHIC_GRAPH_SCENE_HPP_
#define _GRAPHIC_GRAPH_SCENE_HPP_

#include <boost/graph/graph_traits.hpp>
#include <CGAL/Cartesian.h>

template <class _Graph, class _GraphicSceneBase, class _GetCoordinates, 
	  class _IsLowerVertex>
class T_Graphic_graph_scene : public _GraphicSceneBase{
  //Types

public:

  typedef _Graph                                      Graph;

  typedef _GetCoordinates                             GetCoordinates;

  typedef _GraphicSceneBase                           GraphicSceneBase;

  typedef _IsLowerVertex                            IsLowerVertex;

  typedef T_Graphic_graph_scene<Graph,
				GraphicSceneBase,
				GetCoordinates,
				IsLowerVertex>      Self;
  
  typedef GraphicSceneBase                            Base;  
  
  typedef typename Base::Graphic_item                 Graphic_item;  

  typedef boost::graph_traits<Graph>                  Graph_traits;  

  typedef typename  Graph_traits::vertex_descriptor   Vertex;

  typedef typename  Graph_traits::edge_descriptor     Edge;

  typedef typename CGAL::Cartesian<double>::Point_3   Point_3;

  typedef typename CGAL::Cartesian<double>::Segment_3 Segment_3;

  typedef T_Graphic_item_with_info<Graphic_item, 
				   Vertex>            Graphic_item_with_vertex;

  typedef T_Graphic_point<Point_3, 
			  Graphic_item_with_vertex>   Graphic_vertex;

  typedef T_Graphic_item_with_info<Graphic_item, 
				   Edge>              Graphic_item_with_edge;

  typedef T_Graphic_point<Segment_3, 
			  Graphic_item_with_edge>     Graphic_edge;

  typedef std::map<Vertex, Graphic_vertex*>           Vertex_to_graphic_map;

  struct Is_lower_edge
  {
  private:

    const Graph* m_graph;

  public:

    Is_lower_edge(void)
      : m_graph(NULL)
    {
    }

    Is_lower_edge(const Graph& graph)
      : m_graph(&graph)
    {
    }

  public:

    void set_graph(const Graph& graph)
    {
      this->m_graph = &graph;
    }

    bool operator()(Edge e_1, Edge e_2)const
    {
      assert(this->m_graph != NULL);
      Vertex min_1 = boost::source(e_1, *this->m_graph) < boost::target(e_1, *this->m_graph)?
	boost::source(e_1, *this->m_graph) : boost::target(e_1, *this->m_graph);
      Vertex max_1 = boost::source(e_1, *this->m_graph) < boost::target(e_1, *this->m_graph)?
	boost::target(e_1, *this->m_graph) : boost::source(e_1, *this->m_graph);

      Vertex min_2 = boost::source(e_2, *this->m_graph) < boost::target(e_2, *this->m_graph)?
	boost::source(e_2, *this->m_graph) : boost::target(e_2, *this->m_graph);
      Vertex max_2 = boost::source(e_2, *this->m_graph) < boost::target(e_2, *this->m_graph)?
	boost::target(e_2, *this->m_graph) : boost::source(e_2, *this->m_graph);

      return min_1 < min_2 || (min_1 == min_2 && max_1 < max_2);
    }
  };

  typedef std::map<Edge, Graphic_edge*,
		   Is_lower_edge>                     Edge_to_graphic_map;

  struct Is_lower_vertex
  {
  private:

    const IsLowerVertex& m_is_lower_vertex;

  public:

    Is_lower_vertex(const IsLowerVertex& is_lower)
      : m_is_lower_vertex(is_lower)
    {
    }

    bool operator()(const Graphic_vertex* u, const Graphic_vertex* v)const
    {
      return (this->m_is_lower_vertex)(u->get_info(), v->get_info());
    }
    bool operator()(Vertex u, Vertex v)const
    {
      return (this->m_is_lower_vertex)(u, v);
    }
  };

  typedef std::vector<Graphic_vertex*>                Vertex_vector;

  //Attributes

private:

  const Graph*                 m_graph;

  GetCoordinates*              m_get_coordinates;

  static Vertex_to_graphic_map s_vertices_map;

  static Edge_to_graphic_map   s_edges_map;

  Vertex_vector                m_visible_vertices;

  Vertex_vector                m_hidden_vertices;

  const IsLowerVertex*         m_is_lower_vertex;

  //Constructors

public:

  T_Graphic_graph_scene(GetCoordinates* get_coordinates = NULL):
    Base(), m_graph(NULL), m_get_coordinates(get_coordinates), m_is_lower_vertex(NULL)
  {
  }

  T_Graphic_graph_scene(Base* scene,
			GetCoordinates* get_coordinates = NULL):
    Base(scene), m_graph(NULL), m_get_coordinates(get_coordinates), m_is_lower_vertex(NULL)
  {
  }

  T_Graphic_graph_scene(Graph& graph,
			GetCoordinates* get_coordinates = NULL):
    Base(), m_graph(&graph), m_get_coordinates(get_coordinates), m_is_lower_vertex(new IsLowerVertex(graph))
  { 
    if(s_edges_map.empty())
      s_edges_map = Edge_to_graphic_map(Is_lower_edge(graph));
    this->build_scene(graph);
  }

  T_Graphic_graph_scene(Base* scene, const Graph& graph,
			GetCoordinates* get_coordinates = NULL):
    Base(scene), m_graph(&graph), m_get_coordinates(get_coordinates), m_is_lower_vertex(new IsLowerVertex(graph))
  {
    if(s_edges_map.empty())
      s_edges_map = Edge_to_graphic_map(Is_lower_edge(graph));
    this->build_scene(graph);
  }

  T_Graphic_graph_scene(Self* graph_scene, const Graph& graph,
			GetCoordinates* get_coordinates = NULL):
    Base(), m_graph(&graph), m_get_coordinates(get_coordinates), m_is_lower_vertex(new IsLowerVertex(graph))
  {
    this->build_scene_as_subgraph(graph, graph_scene);
  }

  T_Graphic_graph_scene(Base* scene, Self* graph_scene, const Graph& graph,
			GetCoordinates* get_coordinates = NULL):
    Base(scene), m_graph(&graph), m_get_coordinates(get_coordinates), m_is_lower_vertex(NULL)
  {
    this->build_scene_as_subgraph(graph, graph_scene);
  }

  ~T_Graphic_graph_scene()
  {
    if(this->m_get_coordinates != NULL)
      delete this->m_get_coordinates;
    if(this->m_is_lower_vertex != NULL)
      delete this->m_is_lower_vertex;
  }

  //Accessors

public:

  const GetCoordinates& get_coordinates(void)const
  {
    return *this->m_get_coordinates;
  }

  GetCoordinates& get_coordinates(void)
  {
    return *this->m_get_coordinates;
  }

  void set_get_coordinates(const Graph& graph)
  {
    if(this->m_get_coordinates != NULL)
      delete this->m_get_coordinates;
    this->m_get_coordinates = new GetCoordinates(graph);
  }

  const Graph& get_graph(void)const
  {
    assert(this->m_graph != NULL);
    return *this->m_graph;
  }

  Base* get_vertices_scene(void)
  {
    assert(this->get_number_of_items() > 0);
    return (Base*)this->get_ith_item(0);
  }

  const Base* get_vertices_scene(void)const
  {
    assert(this->get_number_of_items() > 0);
    return (Base*)this->get_ith_item(0);
  }

  unsigned get_number_of_vertices(void)const
  {
    return this->get_vertices_scene()->get_number_of_items();
  }

  Graphic_vertex* get_ith_vertex(unsigned i)
  {
    assert(this->get_number_of_vertices() > i);
    return (Graphic_vertex*)this->get_vertices_scene()->get_ith_item(i);
  }

  const Graphic_vertex* get_ith_vertex(unsigned i)const
  {
    assert(this->get_number_of_vertices() > i);
    return (Graphic_vertex*)this->get_vertices_scene()->get_ith_item(i);
  }

  Base* get_edges_scene(void)
  {
    assert(this->get_number_of_items() > 1);
    return (Base*)this->get_ith_item(1);
  }

  const Base* get_edges_scene(void)const
  {
    assert(this->get_number_of_items() > 1);
    return (Base*)this->get_ith_item(1);
  }

  unsigned get_number_of_edges(void)const
  {
    return this->get_edges_scene()->get_number_of_items();
  }

  Graphic_edge* get_ith_edge(unsigned i)
  {
    assert(this->get_number_of_edges() > i);
    return (Graphic_edge*)this->get_edges_scene()->get_ith_item(i);
  }

  const Graphic_edge* get_ith_edge(unsigned i)const
  {
    assert(this->get_number_of_edges() > i);
    return (Graphic_edge*)this->get_edges_scene()->get_ith_item(i);
  }

  bool is_graphic_vertex(Vertex vertex)const
  {
    return Self::s_vertices_map.find(vertex) != Self::s_vertices_map.end();
  }

  bool is_graphic_vertex(Self* graphic_graph, Vertex vertex)const
  {
    return graphic_graph->is_graphic_vertex(this->get_graph().local_to_global(vertex));
  }

  const Graphic_vertex* get_graphic_vertex(Vertex vertex)const
  {
    assert(this->is_graphic_vertex(vertex));
    return Self::s_vertices_map.find(vertex)->second;
  }

  Graphic_vertex* get_graphic_vertex(Vertex vertex)
  {
    assert(this->is_graphic_vertex(vertex));
    return Self::s_vertices_map.find(vertex)->second;
  }

  const Graphic_vertex* get_graphic_vertex(Self* graphic_graph, Vertex vertex)const
  {
    return graphic_graph->get_graphic_vertex(this->get_graph().local_to_global(vertex));
  }

  Graphic_vertex* get_graphic_vertex(Self* graphic_graph, Vertex vertex)
  {
    return graphic_graph->get_graphic_vertex(this->get_graph().local_to_global(vertex));
  }


  bool is_graphic_edge(Edge edge)const
  {
    return Self::s_edges_map.find(edge) != Self::s_edges_map.end();
  }

  bool is_graphic_edge(Self* graphic_graph, Edge edge)const
  {
    Vertex s = boost::source(edge, this->get_graph());
    Vertex t = boost::target(edge, this->get_graph());

    assert(boost::edge(this->get_graph().local_to_global(s),
		       this->get_graph().local_to_global(t),
		       graphic_graph->get_graph()).second);

    Edge e_global = boost::edge(this->get_graph().local_to_global(s),
				this->get_graph().local_to_global(t),
				graphic_graph->get_graph()).first;
    return graphic_graph->is_graphic_edge(e_global);
  }

  const Graphic_edge* get_graphic_edge(Edge edge)const
  {
    assert(this->is_graphic_edge(edge));
    return Self::s_edges_map.find(edge)->second;
  }

  Graphic_edge* get_graphic_edge(Edge edge)
  {
    assert(this->is_graphic_edge(edge));
    return Self::s_edges_map.find(edge)->second;
  }

  const Graphic_edge* get_graphic_edge(Self* graphic_graph, Edge edge)const
  {
    Vertex s = boost::source(edge, this->get_graph());
    Vertex t = boost::target(edge, this->get_graph());
    assert(boost::edge(this->get_graph().local_to_global(s),
		       this->get_graph().local_to_global(t),
		       graphic_graph->get_graph()).second);

    Edge e_global = boost::edge(this->get_graph().local_to_global(s),
				this->get_graph().local_to_global(t),
				graphic_graph->get_graph()).first;
    return graphic_graph->get_graphic_edge(e_global);
  }

  Graphic_edge* get_graphic_edge(Self* graphic_graph, Edge edge)
  {
    Vertex s = boost::source(edge, this->get_graph());
    Vertex t = boost::target(edge, this->get_graph());

    assert(boost::edge(this->get_graph().local_to_global(s),
		       this->get_graph().local_to_global(t),
		       graphic_graph->get_graph()).second);

    Edge e_global = boost::edge(this->get_graph().local_to_global(s),
				this->get_graph().local_to_global(t),
				graphic_graph->get_graph()).first;
    return graphic_graph->get_graphic_edge(e_global);
  }

  unsigned get_number_of_visible_vertices(void)const
  {
    return this->m_visible_vertices.size();
  }

  //Modifiers

public:

  Graphic_vertex* add_new_vertex(Vertex vertex)
  {
    Point_3 p((*this->m_get_coordinates)(vertex, 0), 
	      (*this->m_get_coordinates)(vertex, 1), 
	      (*this->m_get_coordinates)(vertex, 2));
    Graphic_vertex* item = this->get_vertices_scene()->add_point_with_info(p, vertex);
    Self::s_vertices_map.insert(std::make_pair(vertex, item));
    this->m_visible_vertices.push_back(item);
    return item;
  }

  Graphic_vertex* add_vertex(Self* graphic_graph, Vertex vertex)
  {
    assert(this->is_graphic_vertex(graphic_graph, vertex));
    Graphic_vertex* item = this->get_graphic_vertex(graphic_graph, vertex);
    this->get_vertices_scene()->add_item(item);
    this->m_visible_vertices.push_back(item);
    return item;
  }

  Graphic_edge* add_new_edge(Edge edge)
  {
    Point_3 p((*this->m_get_coordinates)(edge, 0, true), 
	      (*this->m_get_coordinates)(edge, 1, true), 
	      (*this->m_get_coordinates)(edge, 2, true));
    Point_3 q((*this->m_get_coordinates)(edge, 0, false), 
	      (*this->m_get_coordinates)(edge, 1, false), 
	      (*this->m_get_coordinates)(edge, 2, false));
    Graphic_edge* item = (Graphic_edge*)this->get_edges_scene()->add_segment_with_info(Segment_3(p, q), edge);
    Self::s_edges_map.insert(std::make_pair(edge, item));
    return item;
  }

  Graphic_edge* add_edge(Self* graphic_graph, Edge edge)
  {
    assert(this->is_graphic_edge(graphic_graph, edge));
    Graphic_edge* item = this->get_graphic_edge(graphic_graph, edge);
    this->get_edges_scene()->add_item(item);
    return item;
  }

  template <class InputIterator>
  void show_incident_edges(Vertex v, InputIterator begin, InputIterator end, bool is_visible)
  {
   for(InputIterator it = begin; it != end; it++)
     {
       Vertex u = (boost::target(*it, this->get_graph()) != v) ? 
	 boost::target(*it, this->get_graph()) : 
	 boost::source(*it, this->get_graph());
       if(Is_lower_vertex(*this->m_is_lower_vertex)(v, u))
	 this->get_graphic_edge(*it)->set_visible(is_visible);
     }
  }

  void show_incident_edges(Graphic_vertex* item, bool is_visible)
  {
    Vertex v = item->get_info();
    show_incident_edges(v,
			boost::out_edges(v, this->get_graph()).first,
			boost::out_edges(v, this->get_graph()).second,
			is_visible);
  }

  void show_last_visible_vertex(bool is_visible)
  {
    assert(is_visible == false || this->get_number_of_visible_vertices() < this->get_vertices_scene()->get_number_of_items());
    assert(is_visible == true || this->get_number_of_visible_vertices() > 0);

    Graphic_vertex* item; 
    if(is_visible)
      {
	item = this->m_hidden_vertices.back();
	this->m_hidden_vertices.pop_back();
	item->set_visible(is_visible);
	this->m_visible_vertices.push_back(item);
      }
    else
      {
	item = this->m_visible_vertices.back();
	this->m_visible_vertices.pop_back();
	item->set_visible(is_visible);
	this->m_hidden_vertices.push_back(item);
      }
	
    this->show_incident_edges(item, is_visible);
  }

  void set_level_set(int n)
  {
    assert(n >= 0);
    while(this->get_number_of_visible_vertices() > (unsigned)n)
      this->show_last_visible_vertex(false);
    while(this->get_number_of_visible_vertices() < (unsigned)n)
      this->show_last_visible_vertex(true);
  }

  //Building the scene

private:

  template <class InputIterator>
  void build_vertices_scene(InputIterator begin, InputIterator end)
  {
    assert(this->get_number_of_items() == 0);
    GraphicSceneBase* subscene = (GraphicSceneBase*)this->add_sub_scene();
    subscene->set_visible(true);
    for(InputIterator it = begin; it != end; it++)
      this->add_new_vertex(*it);

    std::sort(this->m_visible_vertices.begin(), this->m_visible_vertices.end(), 
	      Is_lower_vertex(*this->m_is_lower_vertex));
  }

  template <class InputIterator>
  void build_vertices_scene_as_subgraph(Self* graph_scene,
					InputIterator begin, InputIterator end)
  {
    assert(this->get_number_of_items() == 0);
    GraphicSceneBase* subscene = (GraphicSceneBase*)this->add_sub_scene();
    subscene->set_visible(true);
    for(InputIterator it = begin; it != end; it++)
      this->add_vertex(graph_scene, *it);
  }

  template <class InputIterator>
  void build_edges_scene(InputIterator begin, InputIterator end)
  {
    assert(this->get_number_of_items() == 1);
    GraphicSceneBase* subscene = (GraphicSceneBase*)this->add_sub_scene();
    subscene->set_visible(true);
    for(InputIterator it = begin; it != end; it++)
      this->add_new_edge(*it);
  }

  template <class InputIterator>
  void build_edges_scene_as_subgraph(Self* graph_scene,
				     InputIterator begin, InputIterator end)
  {
    assert(this->get_number_of_items() == 1);
    GraphicSceneBase* subscene = (GraphicSceneBase*)this->add_sub_scene();
    subscene->set_visible(true);
    for(InputIterator it = begin; it != end; it++)
      this->add_edge(graph_scene, *it);
  }

  void build_scene(void)
  {
    this->build_vertices_scene(boost::vertices(*this->m_graph).first,
			       boost::vertices(*this->m_graph).second);
    this->build_edges_scene(boost::edges(*this->m_graph).first,
			    boost::edges(*this->m_graph).second);
  }

  void build_scene_as_subgraph(Self* graph_scene)
  {
    this->build_vertices_scene_as_subgraph(graph_scene,
					   boost::vertices(*this->m_graph).first,
					   boost::vertices(*this->m_graph).second);
    this->build_edges_scene_as_subgraph(graph_scene,
					boost::edges(*this->m_graph).first,
					boost::edges(*this->m_graph).second);
  }

public:

  void build_scene(const Graph& graph)
  {
    this->clear();
    s_vertices_map.clear();
    s_edges_map.clear();
    this->m_visible_vertices.clear();
    this->m_hidden_vertices.clear();
    this->m_graph = &graph;
    if(this->m_is_lower_vertex != NULL)
      delete this->m_is_lower_vertex;
    this->m_is_lower_vertex = new IsLowerVertex(graph);
    if(s_edges_map.empty())
      s_edges_map = Edge_to_graphic_map(Is_lower_edge(graph));
    this->set_get_coordinates(graph);
    this->build_scene();
  }

  void build_scene_as_subgraph(const Graph& graph, Self* graph_scene)
  {
    assert(this->m_graph == NULL);
    this->m_graph = &graph;
    this->m_is_lower_vertex = new IsLowerVertex(graph);
    this->build_scene_as_subgraph(graph_scene);
  }

  template <class VertexIterator, class EdgeIterator>
  void build_scene_as_subgraph(Self* graph_scene,
			       VertexIterator v_begin, VertexIterator v_end,
			       EdgeIterator e_begin, EdgeIterator e_end)
  {
    assert(this->m_graph == NULL);
    this->m_graph = &graph_scene->get_graph();
    this->m_is_lower_vertex = new IsLowerVertex(&this->m_graph);
    this->build_vertices_scene_as_subgraph(graph_scene, v_begin, v_end);
    this->build_edges_scene_as_subgraph(graph_scene, e_begin, e_end);
  }

};

template <class Graph, class GraphicSceneBase, class GetCoordinates, class IsLowerVertex>
typename T_Graphic_graph_scene<Graph, GraphicSceneBase, GetCoordinates, IsLowerVertex>::Vertex_to_graphic_map
T_Graphic_graph_scene<Graph, GraphicSceneBase, GetCoordinates, IsLowerVertex>::s_vertices_map;

template <class Graph, class GraphicSceneBase, class GetCoordinates, class IsLowerVertex>
typename T_Graphic_graph_scene<Graph, GraphicSceneBase, GetCoordinates, IsLowerVertex>::Edge_to_graphic_map
T_Graphic_graph_scene<Graph, GraphicSceneBase, GetCoordinates, IsLowerVertex>::s_edges_map;

#endif
