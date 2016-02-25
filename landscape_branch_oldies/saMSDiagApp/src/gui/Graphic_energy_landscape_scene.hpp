#ifndef _GRAPHIC_ENERGY_LANDSCAPE_SCENE_H_
#define _GRAPHIC_ENERGY_LANDSCAPE_SCENE_H_

#include "internal/Colors.hpp"

#ifndef _GRAPHIC_GRAPH_SCENE_HPP_
#include "Graphic_graph_scene.hpp"
#endif


#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#include "Get_energy_landscape_sample_coordinates.hpp"
#endif

template <class EnergyLandscapeGraph, class GraphicSceneBase>
class T_Graphic_energy_landscape_scene : 
  public T_Graphic_graph_scene
<typename EnergyLandscapeGraph::NN_graph,
 GraphicSceneBase,
 T_Get_energy_landscape_sample_coordinates<typename EnergyLandscapeGraph::EL_sample,
					   typename EnergyLandscapeGraph::NN_graph_traits>,
 typename EnergyLandscapeGraph::Is_lower_energy>
{

  //Types

public:

  typedef T_Graphic_energy_landscape_scene
  <EnergyLandscapeGraph, GraphicSceneBase>            Self;

  typedef typename EnergyLandscapeGraph::NN_graph     Graph;

  typedef typename EnergyLandscapeGraph::
  Is_lower_energy                                     Is_lower_energy;


  typedef T_Get_energy_landscape_sample_coordinates
  <typename EnergyLandscapeGraph::EL_sample, 
   typename EnergyLandscapeGraph::NN_graph_traits>   Get_vertex_coordinates;

  typedef T_Graphic_graph_scene<Graph,
				GraphicSceneBase, 
				Get_vertex_coordinates,
				Is_lower_energy>      Base;


  //Attributes

private:

  const EnergyLandscapeGraph* m_el_graph;

  //Constructors

public:

  T_Graphic_energy_landscape_scene
  (const Get_vertex_coordinates* get_coordinates = NULL):
    Base(get_coordinates),
    m_el_graph(NULL)
  {
  }

  T_Graphic_energy_landscape_scene
  (GraphicSceneBase* scene,
   const Get_vertex_coordinates* get_coordinates = NULL):
    Base(scene,
	 get_coordinates), 
    m_el_graph(NULL)
  {
  }

  T_Graphic_energy_landscape_scene
  (const EnergyLandscapeGraph& el_graph,
   const Get_vertex_coordinates* get_coordinates = NULL):
    Base(el_graph.get_nn_graph(), 
	 get_coordinates),
    m_el_graph(&el_graph)
  {
  }

  T_Graphic_energy_landscape_scene
  (GraphicSceneBase* scene,
   const EnergyLandscapeGraph& el_graph,
   const Get_vertex_coordinates* get_coordinates = NULL):
    Base(scene,
	 el_graph.get_nn_graph(), 
	 get_coordinates),
    m_el_graph(&el_graph)
  {
  }


public:

   const EnergyLandscapeGraph& get_energy_landscape_graph(void)const
  {
    return *this->m_el_graph;
  }

  //Building the scene

public:

  void build_scene(const EnergyLandscapeGraph& el_graph)
  {
    this->clear();
    this->m_el_graph = &el_graph;
    Base::build_scene(el_graph.get_nn_graph());
    Base::get_vertices_scene()->set_item_colored(true);
    Base::get_vertices_scene()->set_color(Color_type::get_blue());
    Base::get_edges_scene()->set_item_colored(true);
    Base::get_edges_scene()->set_color(Color_type::get_blue());
  }

};

#endif
