#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#define _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_

namespace SBL
{

  namespace IO
  {

    template <class DisconnectivityForestTraits>
    class T_Disconnectivity_forest_embedder
    {

    public:

      typedef T_Disconnectivity_forest_embedder<DisconnectivityForestTraits> Self;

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

      typedef typename DisconnectivityForestTraits::Union_find  Union_find;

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

      Union_find      m_union_find;

    public:
      
      inline T_Disconnectivity_forest_embedder(const Forest& forest, double delta_energy_grouping = -1, bool is_by_weight_ordering = true)
	: m_is_by_weight_ordering(is_by_weight_ordering),
	  m_xmin(0),
	  m_dx_per_min(1),
	  m_x_shift(0),
	  m_y_shift(0),
	  m_x_dilatation(1),
	  m_y_dilatation(1),
	  m_delta_energy_grouping(delta_energy_grouping)
      {	  

	//initialize the union find engine
	for(typename DisconnectivityForestTraits::Leaves_iterator it = DisconnectivityForestTraits::leaves(forest).first; it != DisconnectivityForestTraits::leaves(forest).second; it++)
	  this->m_union_find.make_set();
	for(typename DisconnectivityForestTraits::Internal_vertices_iterator it = DisconnectivityForestTraits::internal_vertices(forest).first; it != DisconnectivityForestTraits::internal_vertices(forest).second; it++)
	  this->m_union_find.make_set();

	//union the internal leaves by delta energies
	if(this->m_delta_energy_grouping > 0)
	  {
	    std::multimap<double, Vertex> height_to_vertex;
	    for(typename DisconnectivityForestTraits::Internal_vertices_iterator it = DisconnectivityForestTraits::internal_vertices(forest).first; it != DisconnectivityForestTraits::internal_vertices(forest).second; it++)
	      height_to_vertex.insert(std::make_pair(forest[*it].date, *it));

	    
	    double threshold = height_to_vertex.begin()->first + this->m_delta_energy_grouping;
	    typename std::multimap<double, Vertex>::const_iterator it = height_to_vertex.begin(); 
	    do
	      {
		typename std::multimap<double, Vertex>::const_iterator begin = it;
		typename std::multimap<double, Vertex>::const_iterator end = height_to_vertex.upper_bound(threshold);
		for(; it != end; it++)
		  this->m_union_find.union_sets(this->m_union_find[(*begin).second], this->m_union_find[(*it).second]);
		threshold += this->m_delta_energy_grouping;
	      }
	    while(it != height_to_vertex.end());
	  }
	



	for(typename DisconnectivityForestTraits::Roots_iterator it = DisconnectivityForestTraits::roots(forest).first; it != DisconnectivityForestTraits::roots(forest).second; it++)
	  {
	    this->layout_x_axis(forest, *it);
	    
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

      static inline unsigned number_of_vertices_in_subtree(const Forest& forest, Vertex root)
      {
	std::vector<Vertex> vertices;
	
	DisconnectivityForestTraits::incident_vertices(root, forest, std::back_inserter(vertices));
	unsigned n = 0;
	if(!vertices.empty())
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += Self::number_of_vertices_in_subtree(forest, vertices[i]);
	    
	return n + 1;
      };

      static inline unsigned number_of_leaves_in_subtree(const Forest& forest, Vertex root)
      {
	std::vector<Vertex> vertices;
	
	DisconnectivityForestTraits::incident_vertices(root, forest, std::back_inserter(vertices));
	unsigned n = 0;
	if(vertices.empty())
	  n = 1;
	else
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += Self::number_of_leaves_in_subtree(forest, vertices[i]);
	    
	return n;
      };

      template <class InputIterator>
      inline Vertex get_highest_vertex_in_connected_component(const Forest& forest, Vertex u)const
      {

	typename Union_find::Vertex* uf_u = this->m_union_find.const_find_set(this->m_union_find[u]);
	double max = forest[uf_u->get_union_find_index()].date;
	Vertex u_max = uf_u->get_union_find_index();
	for(typename Union_find::Independent_set_iterator it = this->m_union_find.independent_set_begin(*uf_u);  
	    it != this->m_union_find.independent_set_end(*uf_u); it++)
	  if(forest[(*it)->get_union_find_index()].date > max)
	    {
	      max = forest[(*it)->get_union_find_index()].date;
	      u_max = (*it)->get_union_find_index();
	    }
	return u_max;
      }

      template <class InputIterator>
      inline Vertex get_global_minimum(const Forest& forest, InputIterator begin, InputIterator end)const
      {
	assert(begin != end);

	Vertex min;
	for(InputIterator it = begin; it != end; it++)
	  {
	    std::vector<Vertex> vertices;
	    DisconnectivityForestTraits::incident_vertices(*it, forest, std::back_inserter(vertices));
	    Vertex u;
	    if(vertices.empty())
	      u = *it;
	    else
	      u = this->get_global_minimum(forest, vertices.begin(), vertices.end());
	    if(it == begin || (forest[u].date < forest[min].date) == boost::get_property(*this->m_forest, boost::graph_name).is_increasing_order)
	      min = u;
	  }

	return min;
      }

      template <class InputIterator, class VertexContainer>
      inline void reorder_subtrees(const Forest& forest, InputIterator begin, InputIterator end, VertexContainer& subtrees)const
      {
	assert(begin != end);
	// Vertex u = this->get_global_minimum(forest, begin, end);
	
	// subtrees.push_back(u);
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
	unsigned nminima = Self::number_of_vertices_in_subtree(forest, root);
	assert(this->m_coordinates.find(root) == this->m_coordinates.end());
	out = std::make_pair(root, std::make_pair(xmin + dx_per_min * nminima / 2, forest[root].date));

	std::list<Vertex> subtrees; 
	DisconnectivityForestTraits::incident_vertices(root, forest, std::back_inserter(subtrees));
	
	if(subtrees.empty())
	  return out;

	// //use the union find engine for finding the subtrees to replace by their own subtrees
	// typename Union_find::Vertex* uf_root = this->m_union_find.find_set(this->m_union_find[root]);
	// typename std::list<Vertex>::iterator jt = subtrees.begin();
	// while(jt != subtrees.end())
	//   if(*this->m_union_find.const_find_set(this->m_union_find[*jt]) == *uf_root)
	//     {
	//       typename std::list<Vertex>::iterator next = jt; next++;
	//       DisconnectivityForestTraits::incident_vertices(*jt, forest, std::back_inserter(subtrees));
	//       out = std::make_pair(*jt, std::make_pair(xmin + dx_per_min * nminima / 2, forest[root].date));
	//       subtrees.erase(jt);
	//       jt = next;
	//     }
	//   else
	//     {
	//       jt++;
	//     }
	  
	
	std::vector<Vertex> ordered_subtrees(subtrees.begin(), subtrees.end());
	std::sort(ordered_subtrees.begin(), ordered_subtrees.end(), Is_less_subtree(forest, this->m_is_by_weight_ordering));
	std::list<Vertex> sorted_subtrees;
	this->reorder_subtrees(forest, ordered_subtrees.begin(), ordered_subtrees.end(), sorted_subtrees);
	assert(subtrees.size() == sorted_subtrees.size());

	double x = xmin;
	unsigned total_vertices = 1;
	for(typename std::list<Vertex>::const_iterator it = sorted_subtrees.begin(); it != sorted_subtrees.end(); it++)
	  {
	    out = this->recursive_layout_x_axis(forest, *it, x, dx_per_min, out);
	    unsigned nminima_sub = Self::number_of_vertices_in_subtree(forest, *it);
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
