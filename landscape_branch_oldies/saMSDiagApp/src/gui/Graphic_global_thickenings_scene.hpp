#ifndef _GRAPHIC_GLOBAL_THICKENINGS_SCENE_H_
#define _GRAPHIC_GLOBAL_THICKENINGS_SCENE_H_


#ifndef _GRAPHIC_GRAPH_SCENE_HPP_
#include "Graphic_graph_scene.hpp"
#endif


#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#include "Get_energy_landscape_sample_coordinates.hpp"
#endif

template <class EnergyLandscapeGraph, class GraphicSceneBase>
class T_Graphic_global_thickenings_scene : public GraphicSceneBase{

  //Types

public:

  typedef T_Graphic_global_thickenings_scene
  <EnergyLandscapeGraph, GraphicSceneBase>            Self;

  typedef GraphicSceneBase                            Base; 

  typedef typename EnergyLandscapeGraph::
  Is_lower_energy                                     Is_lower_energy;

  typedef typename EnergyLandscapeGraph::
  NN_graph                                            NN_graph;

  typedef T_Get_energy_landscape_sample_coordinates
  <typename EnergyLandscapeGraph::EL_sample ,
   typename EnergyLandscapeGraph::NN_graph_traits>                              Get_vertex_coordinates;

  typedef T_Graphic_graph_scene
  <NN_graph, Base, Get_vertex_coordinates,
   Is_lower_energy>                                   Graphic_global_thickening_scene;

  typedef typename Graphic_global_thickening_scene::Graph Graph;

  //Constructors

public:

  T_Graphic_global_thickenings_scene(void):
    Base()
  {
  }

  T_Graphic_global_thickenings_scene(GraphicSceneBase* scene):
    Base(scene)
  {
  }

  template <class MorseDecompositionDataStructure>
  T_Graphic_global_thickenings_scene(GraphicSceneBase* scene, 
				     Graphic_global_thickening_scene* graph_scene,
				     const MorseDecompositionDataStructure& md):
  Base(scene)
  {
    this->build_scene(graph_scene, md);
  }

  //Accessors

public:

  Graphic_global_thickening_scene* get_global_thickening_of_index_i_scene(unsigned i)
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (Graphic_global_thickening_scene*)this->get_ith_item(i - 1);
  }

  const Graphic_global_thickening_scene* get_global_thickening_of_index_i_scene(unsigned i)const
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (const Graphic_global_thickening_scene*)this->get_ith_item(i - 1);
  }

  //Modifiers

public:

  void add_global_thickening(Graphic_global_thickening_scene* graph_scene, const Graph& G)
  {
    Graphic_global_thickening_scene* scene = 
      new Graphic_global_thickening_scene(this, 
					  graph_scene, G,
					  &graph_scene->get_coordinates());
    this->add_sub_scene(scene);
    scene->set_item_colored(true);
  }

  //Building the scene

public:

  template <class MorseDecompositionDataStructure>
  void build_scene(Graphic_global_thickening_scene* graph_scene,
		   MorseDecompositionDataStructure& md)
  {
    assert(this->has_scene());
    for(unsigned index = 1; index <= md.get_maximal_index(); index++)
      {
	NN_graph& G = md.get_energy_landscape_graph().create_nng_subgraph();
	md.get_global_thickening(index, G, false);
	this->add_global_thickening(graph_scene, G);
	Color_type::RGB_triple color;
	switch(index)
	  {
	  case 1: color = Color_type::get_yellow(); break;
	  case 2: color = Color_type::get_red(); break;
	  case 3: color = Color_type::get_dark_blue(); break;
	  }
	this->get_global_thickening_of_index_i_scene(index)->set_color(color);
      }
  }

};

#endif
