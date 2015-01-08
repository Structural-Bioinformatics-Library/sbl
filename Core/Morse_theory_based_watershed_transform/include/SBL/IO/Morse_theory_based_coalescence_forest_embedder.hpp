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
#ifndef _SBL_IO_MORSE_THEORY_BASED_COALESCENCE_FOREST_EMBEDDER_HPP_
#define _SBL_IO_MORSE_THEORY_BASED_COALESCENCE_FOREST_EMBEDDER_HPP_

namespace SBL
{

  namespace IO
  {


    template <class Forest, class HeightFunction>
    class T_Morse_theory_based_coalescence_forest_embedder
    {

    public:

      typedef T_Morse_theory_based_coalescence_forest_embedder<Forest, HeightFunction>  Self;

      typedef boost::graph_traits<Forest>                                               Forest_traits;
      
      typedef typename Forest_traits::vertex_descriptor                                 Vertex;

      typedef std::vector<std::pair<double, double> >                                   Coordinates_map;

      struct Is_less_subtree
      {

      private:

	Self&          m_self;

	const  Forest* m_forest;

	bool           m_is_by_weight_ordering;

	bool           m_is_increasing_weights;

      public:

	inline Is_less_subtree(Self* self, const Forest& forest, bool is_increasing_weights, bool is_by_weight_ordering)
	  : m_self(*self),
	    m_forest(&forest),
	    m_is_by_weight_ordering(is_by_weight_ordering),
	    m_is_increasing_weights(is_increasing_weights)
	{
	}

	inline bool operator()(Vertex u, Vertex v)
	{
	  if(this->m_is_by_weight_ordering)
	    return this->order_by_weight(u, v);
	  else
	    return this->order_by_most_leaves(u, v);
	}

      private:

	inline bool order_by_weight(Vertex u, Vertex v)
	{
	  return ((*this->m_forest)[u] < (*this->m_forest)[v]) == this->m_is_increasing_weights;
	}

	inline bool order_by_most_leaves(Vertex u, Vertex v)
	{
	  return this->m_self.number_of_leaves_in_subtree(*this->m_forest, u) < this->m_self.number_of_leaves_in_subtree(*this->m_forest, v);
	}
	
      };

    private:

      bool            m_is_by_weight_ordering;

      double          m_xmin;

      double          m_dx_per_min;

      double          m_x_shift;

      double          m_y_shift;

      double          m_x_dilatation;

      double          m_y_dilatation;
      
      Coordinates_map m_coordinates;

      std::vector<unsigned> m_number_of_vertices_map;

      std::vector<unsigned> m_number_of_leaves_map;

      bool            m_is_increasing_weights;

      bool            m_is_internal_height_function;

      HeightFunction* m_get_height;

    public:
      
      inline T_Morse_theory_based_coalescence_forest_embedder(const Forest& forest, HeightFunction* get_height = NULL, bool is_by_weight_ordering = false)
	: m_is_by_weight_ordering(is_by_weight_ordering),
	  m_xmin(0),
	  m_dx_per_min(1),
	  m_x_shift(0),
	  m_y_shift(0),
	  m_x_dilatation(1),
	  m_y_dilatation(1),
	  m_coordinates(boost::num_vertices(forest)),
	  m_number_of_vertices_map(boost::num_vertices(forest), 0),
	  m_number_of_leaves_map(boost::num_vertices(forest), 0),
	  m_is_internal_height_function(get_height == NULL),
	  m_get_height(get_height == NULL ? new HeightFunction() : get_height)
      {	  
	bool is_decided = false;
	typename Forest_traits::edge_iterator it = boost::edges(forest).first;
	while(!is_decided && it !=  boost::edges(forest).second)
	  {
	    if(forest[boost::source(*it, forest)] > forest[boost::target(*it, forest)])
	      {
		is_decided = true;
		this->m_is_increasing_weights = true;
	      }
	    if(forest[boost::source(*it, forest)] < forest[boost::target(*it, forest)])
	      {
		is_decided = true;
		this->m_is_increasing_weights = false;
	      }
	    it++;
	  }

	//if it is not decided, we do not care since this means that we can draw in any sense, the forest is flat...

	std::set<Vertex> not_roots;
	for(typename boost::graph_traits<Forest>::edge_iterator it = boost::edges(forest).first; it != boost::edges(forest).second; it++)
	  not_roots.insert(boost::target(*it, forest));
	  
	for(typename boost::graph_traits<Forest>::vertex_iterator it = boost::vertices(forest).first; it != boost::vertices(forest).second; it++)
	  if(not_roots.find(*it) == not_roots.end())
	    {
	      this->layout_x_axis(forest, *it);
	      this->m_xmin += this->m_dx_per_min;
	    }
      }
     
    public:

      inline std::pair<double, double> operator()(Vertex u)const
      {
	return std::make_pair(this->m_x_dilatation*this->m_coordinates[u].first + this->m_x_shift,
			      this->m_y_dilatation*this->m_coordinates[u].second + this->m_y_shift);
      }


      //return the bounding box of the subtree rooted at u
      inline boost::tuple<double, double, double, double> get_bounding_box_of_subtree_rooted_at(Vertex u, const Forest& forest)const
      {
	boost::tuple<double, double, double, double> bbox = boost::make_tuple((*this)(u).first, (*this)(u).second, (*this)(u).first, (*this)(u).second);
	
	std::stack<Vertex> vertices;
	vertices.push(u);
	while(!vertices.empty())
	  {
	    Vertex v = vertices.top();
	    vertices.pop();
	    
	    if(bbox.get<0>() > (*this)(v).first)
	      bbox.get<0>() = (*this)(v).first;
	    if(bbox.get<2>() < (*this)(v).first)
	      bbox.get<2>() = (*this)(v).first;
	    if(bbox.get<1>() > (*this)(v).second)
	      bbox.get<1>() = (*this)(v).second;
	    if(bbox.get<3>() > (*this)(v).secondirst)
	      bbox.get<3>() = (*this)(v).second;

	    for(typename boost::graph_traits<Forest>::out_edge_iterator it = boost::out_edges(v, forest).first; it != boost::out_edges(v, forest).second; it++)
	      vertices.push(boost::target(*it, forest));
	  }
	
	return bbox;
      }

      inline typename Coordinates_map::const_iterator coordinates_begin(void)const
      {
	return this->m_coordinates.begin();
      }

      inline typename Coordinates_map::const_iterator coordinates_end(void)const
      {
	return this->m_coordinates.end();
      }

      inline double get_delta_x(void)const
      {
	return this->m_x_dilatation*this->m_dx_per_min;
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
	if(this->m_number_of_vertices_map[root] > 0)
	  return this->m_number_of_vertices_map[root];
	std::list<Vertex> vertices;
	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(vertices));
	unsigned n = 0;
	if(!vertices.empty())
	  for(typename std::list<Vertex>::const_iterator it = vertices.begin(); it != vertices.end(); it++)
	    n += this->number_of_vertices_in_subtree(forest, *it);
	    
	this->m_number_of_vertices_map[root] = n + 1;
	return n + 1;
      };

      inline unsigned number_of_leaves_in_subtree(const Forest& forest, Vertex root)
      {
	if(this->m_number_of_leaves_map[root] > 0)
	  return this->m_number_of_leaves_map[root];

	std::vector<Vertex> vertices;
	
	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(vertices));
	unsigned n = 0;
	if(vertices.empty())
	  n = 1;
	else
	  for(unsigned i = 0; i < vertices.size(); i++)
	    n += this->number_of_leaves_in_subtree(forest, vertices[i]);
	    
	this->m_number_of_leaves_map[root] = n;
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
	    if(it == begin || (forest[u] < forest[min]) == this->m_is_increasing_weights)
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

      //This version use to much recursion, exploding the recursion stack !!!!
      // inline void recursive_layout_x_axis(const Forest& forest, Vertex root, double xmin, double dx_per_min, unsigned level)
      // {
      // 	unsigned nminima = this->number_of_vertices_in_subtree(forest, root);
      // 	this->m_coordinates[root] = std::make_pair(xmin + dx_per_min * nminima / 2, forest[root]);
      // 	if(this->m_coordinates[root].first > this->m_xmin)
      // 	  this->m_xmin = this->m_coordinates[root].first;

      // 	std::vector<Vertex> subtrees; 
      // 	std::copy(boost::adjacent_vertices(root, forest).first, boost::adjacent_vertices(root, forest).second, std::back_inserter(subtrees));
	
      // 	if(subtrees.empty())
      // 	  return;	  
	
      // 	std::sort(subtrees.begin(), subtrees.end(), Is_less_subtree(this, forest, this->m_is_increasing_weights, this->m_is_by_weight_ordering));
      // 	std::list<Vertex> sorted_subtrees;
      // 	this->reorder_subtrees(forest, subtrees.begin(), subtrees.end(), sorted_subtrees);
      // 	assert(subtrees.size() == sorted_subtrees.size());

      // 	double x = xmin;
      // 	unsigned total_vertices = 1;
      // 	for(typename std::list<Vertex>::const_iterator it = sorted_subtrees.begin(); it != sorted_subtrees.end(); it++)
      // 	  {
      // 	    this->recursive_layout_x_axis(forest, *it, x, dx_per_min, level + 1);
      // 	    unsigned nminima_sub = this->number_of_vertices_in_subtree(forest, *it);
      // 	    total_vertices +=  nminima_sub;
      // 	    x += dx_per_min * nminima_sub;
      // 	  }
      // 	assert(nminima == total_vertices);
      // }


      inline void recursive_layout_x_axis(const Forest& forest, Vertex root)
      {
      	std::stack<std::pair<Vertex, double> > vertices;
      	vertices.push(std::make_pair(root, this->m_xmin));

      	while(!vertices.empty())
      	  {
      	    Vertex u = vertices.top().first;
      	    double x = vertices.top().second;
      	    vertices.pop();

      	    unsigned nminima = this->number_of_vertices_in_subtree(forest, u);
      	    this->m_coordinates[u] = std::make_pair(x + this->m_dx_per_min * nminima / 2, (*this->m_get_height)(forest[u]));
      	    if(this->m_coordinates[u].first > this->m_xmin)
      	      this->m_xmin = this->m_coordinates[u].first;
      	    std::vector<Vertex> subtrees; 
      	    std::copy(boost::adjacent_vertices(u, forest).first, boost::adjacent_vertices(u, forest).second, std::back_inserter(subtrees));
	
      	    if(subtrees.empty())
      	      continue;	  
	
      	    std::sort(subtrees.begin(), subtrees.end(), Is_less_subtree(this, forest, this->m_is_increasing_weights, this->m_is_by_weight_ordering));
      	    std::list<Vertex> sorted_subtrees;
      	    this->reorder_subtrees(forest, subtrees.begin(), subtrees.end(), sorted_subtrees);
      	    assert(subtrees.size() == sorted_subtrees.size());

      	    unsigned total_vertices = 1;
      	    for(typename std::list<Vertex>::const_iterator it = sorted_subtrees.begin(); it != sorted_subtrees.end(); it++)
      	      {
      		vertices.push(std::make_pair(*it, x));
      		unsigned nminima_sub = this->number_of_vertices_in_subtree(forest, *it);
      		total_vertices +=  nminima_sub;
      		x += this->m_dx_per_min * nminima_sub;
      	      }
      	    assert(nminima == total_vertices);
      	  }
      }

      inline void layout_x_axis(const Forest& forest, Vertex root)
      {
	//	this->recursive_layout_x_axis(forest, root, this->m_xmin, this->m_dx_per_min, 1);
	this->recursive_layout_x_axis(forest, root);
	
      }

    };

  }

}

#endif
