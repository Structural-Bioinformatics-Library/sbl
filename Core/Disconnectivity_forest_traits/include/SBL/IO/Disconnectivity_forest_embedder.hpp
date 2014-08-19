#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#define _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_

namespace SBL
{

  namespace IO
  {

    template <class DisconnectivityForestTraits>
    class T_Disconnectivity_forest_to_boost_graph
    {

    public:

      typedef typename DisconnectivityForestTraits::Graph              Forest;

      typedef typename DisconnectivityForestTraits::Vertex             Vertex;

      typedef typename DisconnectivityForestTraits::Union_find         Union_find;

      void operator()(const Forest& F, Forest& G, double delta)
      {
	boost::get_property(G, boost::graph_name).is_increasing_order = boost::get_property(F, boost::graph_name).is_increasing_order;
	
	Union_find union_find;

	//initialize the union find engine
	for(typename boost::graph_traits<Forest>::vertex_iterator it = boost::vertices(F).first; it != boost::vertices(F).second; it++)
	  union_find.make_set();

	if(delta > 0)
	  {
	    std::multimap<double, Vertex> height_to_vertex;
	    for(typename DisconnectivityForestTraits::Internal_vertices_iterator 
		  it = DisconnectivityForestTraits::internal_vertices(F).first; it != DisconnectivityForestTraits::internal_vertices(F).second; it++)
	      height_to_vertex.insert(std::make_pair(F[*it].date, *it));

	    
	    double threshold = height_to_vertex.begin()->first + delta;
	    typename std::multimap<double, Vertex>::const_iterator it = height_to_vertex.begin(); 
	    do
	      {
		typename std::multimap<double, Vertex>::const_iterator begin = it;
	    	typename std::multimap<double, Vertex>::const_iterator end = height_to_vertex.upper_bound(threshold);
		for(; it != end; it++)
		  union_find.union_sets(union_find[(*begin).second], union_find[(*it).second]);
		threshold += delta;
	      }
	    while(it != height_to_vertex.end());
	  }

	std::stack<Vertex> vertices;
	std::map<Vertex, Vertex> map;

	//1) add the roots
	for(typename DisconnectivityForestTraits::Roots_iterator
	      it = DisconnectivityForestTraits::roots(F).first; it != DisconnectivityForestTraits::roots(F).second; it++)
	  {
	    Vertex u = *it;
	    // while(boost::out_degree(u, F) == 1)
	    //   u = *boost::adjacent_vertices(u, F).first;
	    vertices.push(u);
	    Vertex u_G = boost::add_vertex(G);
	    G[u_G].date = F[u].date;
	    map.insert(std::make_pair(u, u_G));
	  }
	
	//2) visit recursevely the children, do not record the saddles
	//that are in the same set as thecurrent saddle, but add his
	//children to the children of the current saddle.
	while(!vertices.empty())
	  {
	    Vertex v = vertices.top();
	    vertices.pop();
	    Vertex v_G = map[v];
	    std::list<Vertex> children;
	    DisconnectivityForestTraits::incident_vertices(v, F, std::back_inserter(children));
	    typename Union_find::Vertex* uf_v = union_find.find_set(union_find[v]);
	    typename std::list<Vertex>::iterator jt = children.begin();
	    while(jt != children.end())
	      if(*union_find.find_set(union_find[*jt]) == *uf_v)
		{
		  DisconnectivityForestTraits::incident_vertices(*jt, F, std::back_inserter(children));
		  jt++;
		}
	      else
		{
		  vertices.push(*jt);
		  Vertex child = boost::add_vertex(G);
		  G[child].date = F[*jt].date;
		  map.insert(std::make_pair(*jt, child));
		  boost::add_edge(v_G, child, G).second;
		  jt++; 
		}
	  }

      }


    };//end class Disconnectivity_forest_to_boost_graph


    template <class DisconnectivityForestTraits>
    class T_Disconnectivity_forest_embedder
    {

    public:

      typedef T_Disconnectivity_forest_embedder<DisconnectivityForestTraits> Self;
      
      typedef T_Disconnectivity_forest_to_boost_graph<DisconnectivityForestTraits> Converter;
      
      typedef typename DisconnectivityForestTraits::Graph              Forest;

      typedef typename DisconnectivityForestTraits::Vertex             Vertex;

      typedef std::map<Vertex, std::pair<double, double> >             Coordinates_map;

      struct Is_less_subtree
      {

      private:

	const  Forest* m_forest;

	bool   m_is_by_weight_ordering;

      public:

	inline Is_less_subtree(const Forest& forest, bool is_by_weight_ordering = true)
	  : m_forest(&forest),
	    m_is_by_weight_ordering(is_by_weight_ordering)
	{
	}

	inline bool operator()(Vertex u, Vertex v)const
	{
	  if(this->m_is_by_weight_ordering)
	    return this->order_by_weight(u, v);
	  else
	    return this->order_by_most_leaves(u, v);
	}

      private:

	inline bool order_by_weight(Vertex u, Vertex v)const
	{
	  return ((*this->m_forest)[u].date < (*this->m_forest)[v].date) == boost::get_property(*this->m_forest, boost::graph_name).is_increasing_order;
	}

	inline bool order_by_most_leaves(Vertex u, Vertex v)const
	{
	  return Self::number_of_leaves_in_subtree(*this->m_forest, u) < Self::number_of_leaves_in_subtree(*this->m_forest, v);
	}
	
      };

    private:
      
      Coordinates_map m_coordinates;

      bool            m_is_by_weight_ordering;

      double          m_xmin;

      double          m_dx_per_min;

      double          m_x_shift;

      double          m_y_shift;

      double          m_x_dilatation;

      double          m_y_dilatation;

      double          m_delta_energy_grouping;

    public:
      
      inline T_Disconnectivity_forest_embedder(const Forest& F, double delta_energy_grouping = -1, bool is_by_weight_ordering = true)
	: m_is_by_weight_ordering(is_by_weight_ordering),
	  m_xmin(0),
	  m_dx_per_min(1),
	  m_x_shift(0),
	  m_y_shift(0),
	  m_x_dilatation(1),
	  m_y_dilatation(1),
	  m_delta_energy_grouping(delta_energy_grouping)
      {	  

	std::set<Vertex> not_roots;
	for(typename boost::graph_traits<Forest>::edge_iterator it = boost::edges(F).first; it != boost::edges(F).second; it++)
	  not_roots.insert(boost::target(*it, F));

	for(typename boost::graph_traits<Forest>::vertex_iterator it = boost::vertices(F).first; it != boost::vertices(F).second; it++)
	  if(not_roots.find(*it) == not_roots.end())
	    {
	      this->layout_x_axis(F, *it);
	    
	      for(typename Coordinates_map::const_iterator jt = this->m_coordinates.begin(); jt != this->m_coordinates.end(); jt++)
		if((*jt).second.first > this->m_xmin)
		  this->m_xmin = (*jt).second.first; 
	      this->m_xmin += this->m_dx_per_min;
	    }
      }
     
    public:

      inline std::pair<double, double> operator()(Vertex u)const
      {
	assert(this->m_coordinates.find(u) != this->m_coordinates.end());
	return std::make_pair(this->m_x_dilatation*this->m_coordinates.find(u)->second.first + this->m_x_shift,
			      this->m_y_dilatation*this->m_coordinates.find(u)->second.second + this->m_y_shift);
      }

      inline typename Coordinates_map::const_iterator coordinates_begin(void)const
      {
	return this->m_coordinates.begin();
      }

      inline typename Coordinates_map::const_iterator coordinates_end(void)const
      {
	return this->m_coordinates.end();
      }

      inline double get_x_dilatation(void)const
      {
	return this->m_x_dilatation;
      }

      inline double get_x_shift(void)const
      {
	return this->m_x_shift;
      }

      inline double get_y_dilatation(void)const
      {
	return this->m_y_dilatation;
      }

      inline double get_y_shift(void)const
      {
	return this->m_y_shift;
      }

      inline void set_x_dilatation(double x_dilatation)
      {
	this->m_x_dilatation = x_dilatation;
      }

      inline void set_x_shift(double x_shift)
      {
	this->m_x_shift = x_shift;
      }

      inline void set_y_dilatation(double y_dilatation)
      {
	this->m_y_dilatation = y_dilatation;
      }

      inline void set_y_shift(double y_shift)
      {
	this->m_y_shift = y_shift;
      }

    private:

      inline unsigned number_of_vertices_in_subtree(const Forest& forest, Vertex root)
      {
	std::list<Vertex> vertices;
	
	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(vertices));
	unsigned n = 0;
	if(!vertices.empty())
	  for(typename std::list<Vertex>::const_iterator it = vertices.begin(); it != vertices.end(); it++)
	    n += this->number_of_vertices_in_subtree(forest, *it);
	    
	return n + 1;
      };

      static inline unsigned number_of_leaves_in_subtree(const Forest& forest, Vertex root)
      {
	std::vector<Vertex> vertices;
	
	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(vertices));
	unsigned n = 0;
	if(vertices.empty())
	  n = 1;
	else
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += Self::number_of_leaves_in_subtree(forest, vertices[i]);
	    
	return n;
      };

      template <class InputIterator>
      inline Vertex get_global_minimum(const Forest& forest, InputIterator begin, InputIterator end)const
      {
	assert(begin != end);

	Vertex min;
	for(InputIterator it = begin; it != end; it++)
	  {
	    std::vector<Vertex> vertices;
	    std::copy(boost::adjacent_vertices(*it, forest).first, boost::adjacent_vertices(*it, forest).second, std::back_inserter(vertices));
	    Vertex u;
	    if(vertices.empty())
	      u = *it;
	    else
	      u = this->get_global_minimum(forest, vertices.begin(), vertices.end());
	    if(it == begin || (forest[u].date < forest[min].date) == boost::get_property(forest, boost::graph_name).is_increasing_order)
	      min = u;
	  }

	return min;
      }

      template <class InputIterator, class VertexContainer>
      inline void reorder_subtrees(const Forest& forest, InputIterator begin, InputIterator end, VertexContainer& subtrees)const
      {
	//je regarde si le noeud courant est dans la meme composante que le noeud parent

	//-- si ce n'est pas le cas, on ne fait rien de particulier

	//-- si c'est le cas alors je le met en premier. a la meme coordonee x que le parent (c'est le premier), 

	//j'ai un noeud et ses enfants. Je peux calculer le poid d'un
	//noeud par rapport a son nombre d'enfant, apres reunion des
	//saddles

	assert(begin != end);
	unsigned i = 0;
	for(InputIterator it = begin; it != end; it++, i++)
	  // if(*it != u)
	    if(i % 2 == 0)
	      subtrees.push_back(*it);
	    else
	      subtrees.push_front(*it);
      }

      template <class OutputIterator>
      inline OutputIterator recursive_layout_x_axis(const Forest& forest, Vertex root, double xmin, double dx_per_min, OutputIterator out)
      {
	unsigned nminima = this->number_of_vertices_in_subtree(forest, root);
	assert(this->m_coordinates.find(root) == this->m_coordinates.end());
	out = std::make_pair(root, std::make_pair(xmin + dx_per_min * nminima / 2, forest[root].date));

	std::vector<Vertex> ordered_subtrees; 
	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(ordered_subtrees));
	
	if(ordered_subtrees.empty())
	  return out;
	
	std::sort(ordered_subtrees.begin(), ordered_subtrees.end(), Is_less_subtree(forest, this->m_is_by_weight_ordering));
	std::list<Vertex> sorted_subtrees;
	this->reorder_subtrees(forest, ordered_subtrees.begin(), ordered_subtrees.end(), sorted_subtrees);
	assert(ordered_subtrees.size() == sorted_subtrees.size());

	double x = xmin;
	unsigned total_vertices = 1;
	for(typename std::list<Vertex>::const_iterator it = sorted_subtrees.begin(); it != sorted_subtrees.end(); it++)
	  {
	    out = this->recursive_layout_x_axis(forest, *it, x, dx_per_min, out);
	    unsigned nminima_sub = this->number_of_vertices_in_subtree(forest, *it);
	    total_vertices +=  nminima_sub;
	    x += dx_per_min * nminima_sub;
	  }
	assert(nminima == total_vertices);

	return out;
      }

      inline void layout_x_axis(const Forest& forest, Vertex root)
      {
	this->recursive_layout_x_axis(forest, root, this->m_xmin, this->m_dx_per_min, std::inserter(this->m_coordinates, this->m_coordinates.begin()));
	
      }

    };

  }

}

#endif
