#ifndef _GRAPHIC_STABLE_MANIFOLDS_SCENE_H_
#define _GRAPHIC_STABLE_MANIFOLDS_SCENE_H_

#ifndef _GRAPHIC_GRAPH_SCENE_HPP_
#include "Graphic_graph_scene.hpp"
#endif

#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#include "Get_energy_landscape_sample_coordinates.hpp"
#endif

template <class EnergyLandscapeGraph, class GraphicSceneBase>
class T_Graphic_stable_manifolds_scene : public _GraphicSceneBase{

  //Types

public:

  typedef T_Graphic_stable_manifolds_scene
  <EnergyLandscapeGraph, GraphicSceneBase>     Self;

  typedef GraphicSceneBase                     Base;  
  
  typedef typename EnergyLandscapeGraph::NN_graph  NN_graph;

  typedef typename EnergyLandscapeGraph::
  Is_lower_energy                                     Is_lower_energy;

  typedef T_Get_energy_landscape_sample_coordinates
  <typename EnergyLandscapeGraph::EL_sample,
   typename EnergyLandscapeGraph::NN_graph_traits>   Get_vertex_coordinates;  

  typedef T_Graphic_graph_scene
  <NN_graph, Base, Get_vertex_coordinates,
   Is_lower_energy>                                   Graphic_stable_manifold_scene;

  typedef typename Graphic_stable_manifold_scene::Graph Graph;

  //Attributes

private:

  int          m_stable_manifold_1_index;

  int          m_stable_manifold_2_index;

  int          m_stable_manifold_3_index;

  //Constructors

public:

  T_Graphic_stable_manifolds_scene(void):
    Base(),
    m_stable_manifold_1_index(-1),
    m_stable_manifold_2_index(-1),
    m_stable_manifold_3_index(-1)
  {
  }

  T_Graphic_stable_manifolds_scene(GraphicSceneBase* scene):
    Base(scene),
    m_stable_manifold_1_index(-1),
    m_stable_manifold_2_index(-1),
    m_stable_manifold_3_index(-1)
  {
  }

  //Accessors

public:

  Self* get_stable_manifolds_of_index_i_scene(unsigned i)
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (Self*)this->get_ith_item(i - 1);
  }

  const Self* get_stable_manifolds_of_index_i_scene(unsigned i)const
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (const Self*)this->get_ith_item(i - 1);
  }

  Graphic_stable_manifold_scene* get_ith_stable_manifold_of_index_j_scene(unsigned i, unsigned j)
  {
    assert(this->get_stable_manifolds_of_index_i_scene(j)->get_number_of_items() > i);
    return (Graphic_stable_manifold_scene*)this->get_stable_manifolds_of_index_i_scene(j)->get_ith_item(i);
  }

  const Graphic_stable_manifold_scene* get_ith_stable_manifold_of_index_j_scene(unsigned i, unsigned j)const
  {
    assert(this->get_stable_manifolds_of_index_i_scene(j)->get_number_of_items() > i);
    return (const Graphic_stable_manifold_scene*)this->get_stable_manifolds_of_index_i_scene(j)->get_ith_item(i);
  }

  int get_stable_manifold_1_index(void)const
  {
    return this->m_stable_manifold_1_index;
  }

  int get_stable_manifold_2_index(void)const
  {
    return this->m_stable_manifold_2_index;
  }

  int get_stable_manifold_3_index(void)const
  {
    return this->m_stable_manifold_3_index;
  }

  //Modifiers

public:

  template <class VertexIterator, class EdgeIterator>
  void add_stable_manifold(Graphic_stable_manifold_scene* graph_scene,
			   unsigned index, 
			   VertexIterator v_begin, VertexIterator v_end, 
			   EdgeIterator e_begin, EdgeIterator e_end)
  {
    assert(0 < index && index <= this->get_number_of_items());
    Graphic_stable_manifold_scene* scene = 
      new Graphic_stable_manifold_scene(this->get_stable_manifolds_of_index_i_scene(index),
					graph_scene->get_coordinates(),
					&graph_scene->is_lower_vertex().get_base_functor());
    scene->build_scene_as_subgraph(graph_scene, v_begin, v_end, e_begin, e_end);
    this->get_stable_manifolds_of_index_i_scene(index)->add_sub_scene(scene);
    scene->set_item_colored(true);
    scene->set_color(Color_type::next_random_color()); 
  }

  void set_next_stable_manifold_index(int index, int& index_index)
  {
    index_index++;
    if(index_index >= 
       this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items())
      index_index = -1;

    if(index_index < 0)
      for(unsigned i = 0; i < this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_stable_manifold_of_index_j_scene(i, index)->set_visible(true);
    else if(index_index == 0)
      for(unsigned i = 1; i < this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_stable_manifold_of_index_j_scene(i, index)->set_visible(false);
    else
      {
	this->get_ith_stable_manifold_of_index_j_scene(index_index - 1, index)->set_visible(false);
	this->get_ith_stable_manifold_of_index_j_scene(index_index, index)->set_visible(true);
      }
  }

  void set_previous_stable_manifold_index(int index, int& index_index)
  {
    index_index--;
    if(index_index < -1)
      index_index = this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items() - 1;

    if(index_index >= this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items())
      for(unsigned i = 0; i < this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_stable_manifold_of_index_j_scene(i, index)->set_visible(true);
    else if(index_index == this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items() - 1)
      for(unsigned i = 0; i < this->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items() - 1; i++)
	this->get_ith_stable_manifold_of_index_j_scene(i, index)->set_visible(false);
    else
      {
	this->get_ith_stable_manifold_of_index_j_scene(index_index + 1, index)->set_visible(false);
	this->get_ith_stable_manifold_of_index_j_scene(index_index, index)->set_visible(true);
      }
  }

  void set_next_stable_manifold_1_index(void)
  {
    this->set_next_stable_manifold_index(1, this->m_stable_manifold_1_index);
  }

  void set_next_stable_manifold_2_index(void)
  {
    this->set_next_stable_manifold_index(2, this->m_stable_manifold_2_index);
  }

  void set_next_stable_manifold_3_index(void)
  {
    this->set_next_stable_manifold_index(3, this->m_stable_manifold_3_index);
  }

  void set_previous_stable_manifold_1_index(void)
  {
    this->set_previous_stable_manifold_index(1, this->m_stable_manifold_1_index);
  }

  void set_previous_stable_manifold_2_index(void)
  {
    this->set_previous_stable_manifold_index(2, this->m_stable_manifold_2_index);
  }

  void set_previous_stable_manifold_3_index(void)
  {
    this->set_previous_stable_manifold_index(3, this->m_stable_manifold_3_index);
  }

  //Building the scene

private:

  template <class MorseComplex, class InputIterator>
  void build_stable_manifolds_scenes(const MorseComplex& mc,
				     Graphic_stable_manifold_scene* graph_scene,
				     unsigned index, 
				     InputIterator begin, InputIterator end)
  {
    this->add_sub_scene();
    for (InputIterator it = begin ; it != end ; it++)
      {
	this->add_stable_manifold(graph_scene, index, 
				  mc.get_morse_vector_field().stable_manifold_vertices_begin
				  (mc.get_data_of_HD_cp_node(*it)->get_ii()),
				  mc.get_morse_vector_field().stable_manifold_vertices_end
				  (mc.get_data_of_HD_cp_node(*it)->get_ii()),
				  mc.get_morse_vector_field().stable_manifold_edges_begin
				  (mc.get_data_of_HD_cp_node(*it)->get_ii()),
				  mc.get_morse_vector_field().stable_manifold_edges_end
				  (mc.get_data_of_HD_cp_node(*it)->get_ii())); 
      }
  }

public:

  template <class MorseComplex>
  void build_scene(const MorseComplex& mc,
		   Graphic_stable_manifold_scene* graph_scene)
  {
    assert(this->has_scene());
    Color_type::reset_random_color(2);
    for(unsigned index = 1; index <= mc.get_number_of_layers(); index++)
      build_stable_manifolds_scenes(mc,
				    graph_scene, index, 
				    mc.HD_cp_layer_iterator_begin(index - 1),
				    mc.HD_cp_layer_iterator_end(index - 1));
  }

};

#endif
