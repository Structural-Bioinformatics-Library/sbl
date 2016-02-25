#ifndef _GRAPHIC_CRITICAL_POINTS_SCENE_HPP_
#define _GRAPHIC_CRITICAL_POINTS_SCENE_HPP_

#include "internal/Colors.hpp"
#include <CGAL/Cartesian.h>

#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#include "Get_energy_lanscape_sample_coordinates.hpp"
#endif

template <class MorseSample, class EnergyLandscapeGraph, class GraphicSceneBase>
class T_Graphic_critical_points_scene: public GraphicSceneBase
{

  //Types

public:

  typedef T_Graphic_critical_points_scene
  <MorseSample, EnergyLandscapeGraph, 
   GraphicSceneBase>                                  Self;

  typedef GraphicSceneBase                            Base;    

  typedef typename Base::Graphic_item                 Graphic_item;

  typedef typename CGAL::Cartesian<double>::Point_3  Point_3;

  typedef T_Graphic_item_with_info<Graphic_item, 
				   MorseSample*>      Graphic_item_with_sample;

  typedef T_Graphic_point<Point_3, 
			  Graphic_item_with_sample>  Graphic_sample;

  typedef T_Get_energy_landscape_sample_coordinates
  <MorseSample, typename EnergyLandscapeGraph::NN_graph_traits>   Get_coordinates;

  //Attributes

 private:

  Get_coordinates*                m_get_coordinates;

  //Constructors

public:

  T_Graphic_critical_points_scene(void):
    Base(), m_get_coordinates(NULL)
  {
  }

  template <class InputIterator>
  T_Graphic_critical_points_scene(InputIterator begin, InputIterator end):
    Base(), m_get_coordinates(NULL)
  {
    this->build_scene(begin, end);
  }

  T_Graphic_critical_points_scene(GraphicSceneBase* scene):
    Base(scene), m_get_coordinates(NULL)
  {
  }

  template <class InputIterator>
  T_Graphic_critical_points_scene(GraphicSceneBase* scene,
				  InputIterator begin, InputIterator end):
  Base(scene), m_get_coordinates(NULL)
  {
    this->build_scene(begin, end);
  }

  ~T_Graphic_critical_points_scene(void)
  {
    if(this->m_get_coordinates != NULL)
      delete this->m_get_coordinates;
  }

  //Accessors

public:

  Base* get_critical_point_of_index_i_scene(unsigned i)
  {
    assert(this->get_number_of_items() > i);
    return (Base*)this->get_ith_item(i);
  }

  const Base* get_critical_point_of_index_i_scene(unsigned i)const
  {
    assert(this->get_number_of_items() > i);
    return (const Base*)this->get_ith_item(i);
  }

  Graphic_sample* get_ith_critical_point_of_index_j(unsigned i, unsigned j)
  {
    return (Graphic_sample*)get_critical_point_of_index_i_scene(j)->get_ith_item(i);
  }

  const Graphic_sample* get_ith_critical_point_of_index_j(unsigned i, unsigned j)const
  {
    return (const Graphic_sample*)get_critical_point_of_index_i_scene(j)->get_ith_item(i);
  }

  //Modifiers

public:

  template <class InputIterator>
    void add_critical_points(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	if((*it)->get_morse_index() >= this->get_number_of_items())
	  {
	    std::cout << "Warning: bad morse index" << std::endl;
	    continue;
	  }

	Point_3 p((*this->m_get_coordinates)(*it, 0), 
		  (*this->m_get_coordinates)(*it, 1), 
		  (*this->m_get_coordinates)(*it, 2));
	this->get_critical_point_of_index_i_scene((*it)->get_morse_index())->
	  add_point_with_info(p, *it);
      }
  }

  //Building the scene

 private:

  template <class InputIterator>
  void build_scene(InputIterator begin, InputIterator end)
  {
    for(unsigned i = 0; i <= 3; i++)
      {
	Base* scene = (Base*) this->add_sub_scene();
	scene->set_visible(false);
	scene->set_item_colored(true);
	switch(i)
	  {
	  case 0: scene->set_color(Color_type::get_light_slate_blue__purple()); break;
	  case 1: scene->set_color(Color_type::get_blue()); break;
	    //case 2: scene->set_color(Color_type::get_lawn_green()); break;
	  case 2: scene->set_color(Color_type::get_orange()); break;
	  case 3: scene->set_color(Color_type::get_red()); break;
	  }
	scene->set_points_size(6);
      }
      
    this->add_critical_points(begin, end);
  }

public:

  template <class InputIterator>
  void build_scene(InputIterator begin, InputIterator end, const EnergyLandscapeGraph& el_graph)
  {
    Base::clear();
    if(this->m_get_coordinates != NULL)
      delete this->m_get_coordinates;
    this->m_get_coordinates = new Get_coordinates(el_graph.get_nn_graph());
    this->build_scene(begin, end);
  }

  
};

#endif
