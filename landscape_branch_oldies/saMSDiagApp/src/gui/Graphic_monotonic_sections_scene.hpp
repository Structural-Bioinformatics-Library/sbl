#ifndef _GRAPHIC_MONOTONIC_SECTIONS_SCENE_H_
#define _GRAPHIC_MONOTONIC_SECTIONS_SCENE_H_

#ifndef _GRAPHIC_GRAPH_SCENE_HPP_
#include "Graphic_graph_scene.hpp"
#endif

#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#include "Get_energy_landscape_sample_coordinates.hpp"
#endif

template <class MonotonicSection, class GraphicSceneBase>
class T_Graphic_monotonic_sections_scene : public GraphicSceneBase{

  //Types

public:


  typedef T_Graphic_monotonic_sections_scene
  <MonotonicSection, GraphicSceneBase>                Self;

  typedef GraphicSceneBase                            Base;  
  
  typedef typename MonotonicSection::Energy_landscape_graph Energy_landscape_graph;

  typedef typename Energy_landscape_graph::
  Is_lower_energy                                     Is_lower_energy;

  typedef typename Energy_landscape_graph::
  NN_graph                                            NN_graph;

  typedef T_Get_energy_landscape_sample_coordinates
  <typename Energy_landscape_graph::EL_sample,
   typename Energy_landscape_graph::NN_graph_traits>                            Get_vertex_coordinates;

  typedef T_Graphic_graph_scene
  <NN_graph, Base, Get_vertex_coordinates,
   Is_lower_energy>                                   Graphic_monotonic_section_scene;

  typedef typename Graphic_monotonic_section_scene::Graph Graph;

  //Attributes

private:

  int          m_monotonic_section_1_index;

  int          m_monotonic_section_2_index;

  int          m_monotonic_section_3_index;

  //Constructors

public:

  T_Graphic_monotonic_sections_scene(void):
    Base(),
    m_monotonic_section_1_index(-1),
    m_monotonic_section_2_index(-1),
    m_monotonic_section_3_index(-1)
  {
  }

  T_Graphic_monotonic_sections_scene(GraphicSceneBase* scene):
    Base(scene),
    m_monotonic_section_1_index(-1),
    m_monotonic_section_2_index(-1),
    m_monotonic_section_3_index(-1)
  {
  }

  template <class MorseDecompositionDataStructure>
  T_Graphic_monotonic_sections_scene
  (GraphicSceneBase* scene,
   Graphic_monotonic_section_scene* graph_scene,
   const MorseDecompositionDataStructure& md):
  Base(scene),
  m_monotonic_section_1_index(-1),
  m_monotonic_section_2_index(-1),
  m_monotonic_section_3_index(-1)
  {
    this->build_scene(graph_scene, md);
  }

  //Accessors

public:

  Self* get_monotonic_sections_of_index_i_scene(unsigned i)
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (Self*)this->get_ith_item(i - 1);
  }

  const Self* get_monotonic_sections_of_index_i_scene(unsigned i)const
  {
    assert(this->get_number_of_items() >= i & i > 0);
    return (const Self*)this->get_ith_item(i - 1);
  }

  Graphic_monotonic_section_scene* get_ith_monotonic_section_of_index_j_scene(unsigned i, unsigned j)
  {
    assert(this->get_monotonic_sections_of_index_i_scene(j)->get_number_of_items() > i);
    return (Graphic_monotonic_section_scene*)this->get_monotonic_sections_of_index_i_scene(j)->get_ith_item(i);
  }

  const Graphic_monotonic_section_scene* get_ith_monotonic_section_of_index_j_scene(unsigned i, unsigned j)const
  {
    assert(this->get_monotonic_sections_of_index_i_scene(j)->get_number_of_items() > i);
    return (const Graphic_monotonic_section_scene*)this->get_monotonic_sections_of_index_i_scene(j)->get_ith_item(i);
  }

  int get_monotonic_section_1_index(void)const
  {
    return this->m_monotonic_section_1_index;
  }

  int get_monotonic_section_2_index(void)const
  {
    return this->m_monotonic_section_2_index;
  }

  int get_monotonic_section_3_index(void)const
  {
    return this->m_monotonic_section_3_index;
  }

  //Modifiers

public:

  void add_monotonic_section(Graphic_monotonic_section_scene* graph_scene,
			     const Graph& G, unsigned index)
  {
    assert(0 < index && index <= this->get_number_of_items());
    Graphic_monotonic_section_scene* scene = 
      new Graphic_monotonic_section_scene
      (this->get_monotonic_sections_of_index_i_scene(index), 
       graph_scene,
       G,
       &graph_scene->get_coordinates());
    this->get_monotonic_sections_of_index_i_scene(index)->add_sub_scene(scene);
    std::cout << "monotonic section: number of vertices: " <<  scene->get_vertices_scene()->get_number_of_items() << std::endl;
    std::cout << "monotonic section: number of edges: " << scene->get_edges_scene()->get_number_of_items() << std::endl;
    scene->set_item_colored(true);
    scene->set_color(Color_type::next_random_color()); 
  }

  void set_next_monotonic_section_index(int index, int& index_index)
  {
  
    index_index++;
    if(index_index >= 
       this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items())
      index_index = -1;

    if(index_index < 0)
      for(unsigned i = 0; i < this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_monotonic_section_of_index_j_scene(i, index)->set_visible(true);
    else if(index_index == 0)
      for(unsigned i = 1; i < this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_monotonic_section_of_index_j_scene(i, index)->set_visible(false);
    else
      {  
	this->get_ith_monotonic_section_of_index_j_scene(index_index - 1, index)->set_visible(false);
	this->get_ith_monotonic_section_of_index_j_scene(index_index, index)->set_visible(true);
      }
  }

  void set_previous_monotonic_section_index(int index, int& index_index)
  {
    index_index--;
    if(index_index < -1)
      index_index = this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items() - 1;

    if(index_index >= this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items())
      for(unsigned i = 0; i < this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items(); i++)
	this->get_ith_monotonic_section_of_index_j_scene(i, index)->set_visible(true);
    else if(index_index == this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items() - 1)
      for(unsigned i = 0; i < this->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items() - 1; i++)
	this->get_ith_monotonic_section_of_index_j_scene(i, index)->set_visible(false);
    else
      {
	this->get_ith_monotonic_section_of_index_j_scene(index_index + 1, index)->set_visible(false);
	this->get_ith_monotonic_section_of_index_j_scene(index_index, index)->set_visible(true);
      }
  }

  void set_next_monotonic_section_1_index(void)
  {
    this->set_next_monotonic_section_index(1, this->m_monotonic_section_1_index);
  }

  void set_next_monotonic_section_2_index(void)
  {
    this->set_next_monotonic_section_index(2, this->m_monotonic_section_2_index);
  }

  void set_next_monotonic_section_3_index(void)
  {
    this->set_next_monotonic_section_index(3, this->m_monotonic_section_3_index);
  }

  void set_previous_monotonic_section_1_index(void)
  {
    this->set_previous_monotonic_section_index(1, this->m_monotonic_section_1_index);
  }

  void set_previous_monotonic_section_2_index(void)
  {
    this->set_previous_monotonic_section_index(2, this->m_monotonic_section_2_index);
  }

  void set_previous_monotonic_section_3_index(void)
  {
    this->set_previous_monotonic_section_index(3, this->m_monotonic_section_3_index);
  }

  //Building the scene

private:

  template <class InputIterator>
  void build_monotonic_sections_scenes
  (Graphic_monotonic_section_scene* graph_scene,
   unsigned index, InputIterator begin, InputIterator end)
  {
    this->add_sub_scene(new Base(this));
    for (InputIterator it = begin ; it != end ; it++)
      {
	this->add_monotonic_section(graph_scene, (*it).get_graph(), index); 
      }
         
  }

public:

  template <class MorseDecompositionDataStructure>
  void build_scene(Graphic_monotonic_section_scene* graph_scene,
		   const MorseDecompositionDataStructure& md)
  {
    assert(this->has_scene());
    Color_type::reset_random_color(1);
    for(unsigned index = 1; index <= md.get_maximal_index(); index++)
      build_monotonic_sections_scenes(graph_scene, index, 
				      md.monsec_IG_k_begin(index), 
				      md.monsec_IG_k_end(index));
  }

};

#endif
