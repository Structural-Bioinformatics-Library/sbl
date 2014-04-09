#ifndef _FOREST_WITH_ROOTS_EMBEDDER_HPP_
#define _FOREST_WITH_ROOTS_EMBEDDER_HPP_


#include<map>


//Draw a forest with the following rule:
// -- The terminal leaves of the forest are equally spaced 
// -- All other vertices have a x coordinate that is the mean of all its children
// -- The y coordinate is deduced from an input functor 


//Requirements:
//-- ChildrenRange: take two arguments in his functor: a vertex and the forest, and return a pair of iterators over the children.
//-- YCoordinateOfVertex has one functor: parameter is a vertex, and it should return a double
//-- Diplayer has two functors: one with two doubles for drwing vertices, one with four doubles for drwing edges

template <class ForestWithRoots, class Vertex, class ChildrenRange>
class T_Forest_with_roots_embedder
{

  //Types

private:

  typedef std::pair<double, double>     Coordinates;

  typedef std::map<Vertex, Coordinates> Coordinates_map;

public:

  typedef typename Coordinates_map::const_iterator Coordinates_iterator;

  //Attributes

private:

  const ForestWithRoots& m_forest;

  Coordinates_map        m_coordinates_map;

  double                 m_last_terminal_leaf_x_coordinate;

  ChildrenRange          m_children_range;

  double                 m_x_dilatation;

  double                 m_x_shift;

  double                 m_y_dilatation;

  double                 m_y_shift;

  //Constructors

public:

  template<class InputIterator, class GetYCoordinateOfVertex>
  inline T_Forest_with_roots_embedder(const ForestWithRoots& forest,
				      InputIterator begin, InputIterator end,
				      const GetYCoordinateOfVertex& get_y_coordinate)
    : m_forest(forest),
      m_last_terminal_leaf_x_coordinate(0),
      m_x_dilatation(1),
      m_x_shift(0),
      m_y_dilatation(1),
      m_y_shift(0)
  {
    this->compute_coordinates_from_roots(forest, begin, end, get_y_coordinate);
  }

  //Settings

public:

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

  inline void set_x_dilatation(double d)
  { 
    assert(d > 0);
    this->m_x_dilatation = d;
  }

  inline void set_x_shift(double d)
  { 
    this->m_x_shift = d;
  }

  inline void set_y_dilatation(double d)
  { 
    assert(d > 0);
    this->m_y_dilatation = d;
  }

  inline void set_y_shift(double d)
  { 
    this->m_y_shift = d;
  }

  inline Coordinates_iterator coordinates_begin(void)const
  { 
    return this->m_coordinates_map.begin();
  }

  inline Coordinates_iterator coordinates_end(void)const
  { 
    return this->m_coordinates_map.end();
  }

  //Functors

public:

  inline Coordinates operator()(Vertex v)const
  {
    assert(this->m_coordinates_map.find(v) != this->m_coordinates_map.end());
    const Coordinates& coords = this->m_coordinates_map.find(v)->second;
    return std::make_pair(coords.first*this->get_x_dilatation() + this->get_x_shift(),
			  coords.second*this->get_y_dilatation() + this->get_y_shift());
  }

  //Recursive call for drawing the forest

private:    
  
  template <class InputIterator, class GetYCoordinateOfVertex>
  inline double compute_coordinates_from_vertices(const ForestWithRoots& forest, 
						  Vertex v,
						  InputIterator begin, InputIterator end,
						  const GetYCoordinateOfVertex& get_y_coordinate)
  {
    double x_coordinate = 0;
    for(InputIterator it = begin; it != end; it++)
      {
	double it_x_coordinate = 
	  this->compute_coordinates_from_vertices(forest, *it,
						  this->m_children_range(*it, forest).first,
						  this->m_children_range(*it, forest).second,
						  get_y_coordinate);
	x_coordinate += it_x_coordinate;
      }

    unsigned n = std::distance(begin, end);
    if(n == 0)
      {
	x_coordinate = this->m_last_terminal_leaf_x_coordinate; 
	this->m_last_terminal_leaf_x_coordinate += 1;
      }
    else
      x_coordinate /= n;
    this->m_coordinates_map.insert(std::make_pair
			       (v, std::make_pair(x_coordinate, get_y_coordinate(v))));

    return x_coordinate;
  }
  
  template <class InputIterator, class GetYCoordinateOfVertex>
  inline double compute_coordinates_from_roots(const ForestWithRoots& forest, 
					       InputIterator begin, InputIterator end,
					       const GetYCoordinateOfVertex& get_y_coordinate)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	this->compute_coordinates_from_vertices(forest, *it,
						this->m_children_range(*it, forest).first,
						this->m_children_range(*it, forest).second,
						get_y_coordinate);
      }
  }

};

#endif

