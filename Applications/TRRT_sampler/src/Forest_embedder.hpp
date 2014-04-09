#ifndef _FOREST_WITH_ROOTS_EMBEDDER_HPP_
#define _FOREST_WITH_ROOTS_EMBEDDER_HPP_


#include<map>


//Draw a forest with the following rule:
// -- The terminal leaves of the forest are equally spaced 
// -- All other vertices have a x coordinate that is the mean of all its children
// -- The y coordinate is deduced from an input functor 


//Requirements:
//-- YCoordinateOfVertex has one functor: parameter is a vertex, and it should return a double
//-- Diplayer has two functors: one with two doubles for drwing vertices, one with four doubles for drwing edges

template <class ForestWithRoots, class Vertex>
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

  double                 m_x_dilatation;

  double                 m_x_shift;

  double                 m_y_dilatation;

  double                 m_y_shift;

  //Constructors

public:

  template<class InputIterator>
  inline T_Forest_with_roots_embedder(const ForestWithRoots& forest, InputIterator begin, InputIterator end)
    : m_forest(forest),
      m_x_dilatation(1),
      m_x_shift(0),
      m_y_dilatation(1),
      m_y_shift(0)
  {
    this->build_map(forest, begin, end);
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
  
  template <class InputIterator>
  inline void build_map(const ForestWithRoots& forest, 
			InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      this->m_coordinates_map.insert(std::make_pair(*it,std::make_pair(forest[*it].sample->get_point()[0],
								       forest[*it].sample->get_point()[1])));
  }

};

#endif

