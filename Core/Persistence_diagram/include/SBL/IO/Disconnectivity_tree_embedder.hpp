#ifndef _SBL_IO_DISCONNECTIVITY_TREE_EMBEDDER_HPP_
#define _SBL_IO_DISCONNECTIVITY_TREE_EMBEDDER_HPP_

//TODO:

//-- Tomato is already set for persistence diagrams in fact. to do that, see the following:

//if the input is a set of weighted vertices and edges, we just have
// to create the corresponding graph and the Morse function that
// returns the weights over vertices and edges. Then, the tomato
// engine can be used in this purpose. We can add also an option in
// tomato returning the DT, that is a simplification of the
// Morse_coalescence_tree.

namespace SBL
{

  namespace IO
  {

    template <class Tree, bool IsIncreasingOrder = true>
    class T_Disconnectivity_tree_embedder
    {

    public:

      typedef T_Disconnectivity_tree_embedder<Tree, IsIncreasingOrder> Self;

      typedef boost::graph_traits<Tree>                                Tree_traits;

      typedef typename Tree_traits::vertex_descriptor                  Vertex;

      typedef std::map<Vertex, std::pair<double, double> >                                 Coordinates_map;

      struct Is_less_subtree
      {

      private:

	const Tree* m_tree;

	bool m_is_by_weight_ordering;

      public:

	inline Is_less_subtree(const Tree& tree, bool is_by_weight_ordering = true)
	  : m_tree(&tree),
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
	  return ((*this->m_tree)[u] < (*this->m_tree)[v]) == IsIncreasingOrder;
	}

	inline bool order_by_most_leaves(Vertex u, Vertex v)const
	{
	  return Self::number_of_leaves_in_subtree(*this->m_tree, u) < Self::number_of_leaves_in_subtree(*this->m_tree, v);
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

    public:
      
      inline T_Disconnectivity_tree_embedder(const Tree& tree, bool is_by_weight_ordering = true)
	: m_is_by_weight_ordering(is_by_weight_ordering),
	  m_xmin(0),
	  m_dx_per_min(1),
	  m_x_shift(0),
	  m_y_shift(0),
	  m_x_dilatation(1),
	  m_y_dilatation(1)
      {
      // std::set<Vertex> not_roots;
      // for(typename Tree_traits::vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
      // 	{
      // 	  std::copy(boost::adjacent_vertices(*it, tree).first, boost::adjacent_vertices(*it, tree).second, std::inserter(not_roots, not_roots.begin()));
      // 	}

      std::vector<Vertex> roots;
      for(typename Tree_traits::vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
	if(boost::in_degree(*it, tree) == 0)
	  roots.push_back(*it);
	  
      for(unsigned i = 0; i < roots.size(); i++)
	{
	  this->layout_x_axis(tree, roots[i]);
	  if(roots.size() > 1)
	    {
	      for(typename Coordinates_map::const_iterator it = this->m_coordinates.begin(); it != this->m_coordinates.end(); it++)
		if((*it).second.first > this->m_xmin)
		  this->m_xmin = (*it).second.first; 
	      this->m_xmin + this->m_dx_per_min;
	    }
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

      static inline unsigned number_of_vertices_in_subtree(const Tree& tree, Vertex root)
      {
	std::vector<Vertex> vertices;
	
	std::copy(boost::adjacent_vertices(root, tree).first, 
		  boost::adjacent_vertices(root, tree).second, 
		  std::back_inserter(vertices));
	unsigned n = 0;
	if(!vertices.empty())
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += Self::number_of_vertices_in_subtree(tree, vertices[i]);
	    
	return n + 1;
      };

      static inline unsigned number_of_leaves_in_subtree(const Tree& tree, Vertex root)
      {
	std::vector<Vertex> vertices;
	
	std::copy(boost::adjacent_vertices(root, tree).first, 
		  boost::adjacent_vertices(root, tree).second, 
		  std::back_inserter(vertices));
	unsigned n = 0;
	if(vertices.empty())
	  n = 1;
	else
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += Self::number_of_leaves_in_subtree(tree, vertices[i]);
	    
	return n;
      };

      template <class InputIterator>
      inline Vertex get_global_minimum(const Tree& tree, InputIterator begin, InputIterator end)const
      {
	assert(begin != end);

	Vertex min;
	for(InputIterator it = begin; it != end; it++)
	  {
	    std::vector<Vertex> vertices;
	    std::copy(boost::adjacent_vertices(*it, tree).first, 
		      boost::adjacent_vertices(*it, tree).second, 
		      std::back_inserter(vertices));
	    Vertex u;
	    if(vertices.empty())
	      u = *it;
	    else
	      u = this->get_global_minimum(tree, vertices.begin(), vertices.end());
	    if(it == begin || (tree[u] < tree[min]) == IsIncreasingOrder)
	      min = u;
	  }

	return min;
      }

      template <class InputIterator, class VertexContainer>
      inline void reorder_subtrees(const Tree& tree, InputIterator begin, InputIterator end, VertexContainer& subtrees)const
      {
	assert(begin != end);
	// Vertex u = this->get_global_minimum(tree, begin, end);
	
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
      inline OutputIterator recursive_layout_x_axis(const Tree& tree, Vertex root, double xmin, double dx_per_min, OutputIterator out)const
      {
	unsigned nminima = Self::number_of_vertices_in_subtree(tree, root);
	assert(this->m_coordinates.find(root) == this->m_coordinates.end());
	*out = std::make_pair(root, std::make_pair(xmin + dx_per_min * nminima / 2, tree[root]));

	std::multiset<Vertex, Is_less_subtree> subtrees(Is_less_subtree(tree, this->m_is_by_weight_ordering)); 
	std::copy(boost::adjacent_vertices(root, tree).first, 
		  boost::adjacent_vertices(root, tree).second, 
		  std::inserter(subtrees, subtrees.begin()));
	if(subtrees.empty())
	  return out;

	std::list<Vertex> sorted_subtrees;
	this->reorder_subtrees(tree, subtrees.begin(), subtrees.end(), sorted_subtrees);
	assert(subtrees.size() == sorted_subtrees.size());

	double x = xmin;
	unsigned total_vertices = 1;
	for(typename std::list<Vertex>::const_iterator it = sorted_subtrees.begin(); it != sorted_subtrees.end(); it++)
	  {
	    out = this->recursive_layout_x_axis(tree, *it, x, dx_per_min, out);
	    unsigned nminima_sub = Self::number_of_vertices_in_subtree(tree, *it);
	    total_vertices +=  nminima_sub;
	    x += dx_per_min * nminima_sub;
	  }
	assert(nminima == total_vertices);

	return out;
      }

      inline void layout_x_axis(const Tree& tree, Vertex root)
      {
	this->recursive_layout_x_axis(tree, root, this->m_xmin, this->m_dx_per_min, std::inserter(this->m_coordinates, this->m_coordinates.begin()));
	
      }

    };

  }

}

#endif
