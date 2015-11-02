#ifndef _GRAPHIC_NN_GRAPH_SCENE_H_
#define _GRAPHIC_NN_GRAPH_SCENE_H_

#include <CGAL/number_utils.h>
#include <map>
#include "Get_nng_coordinates.hpp"
#include "Is_smaller_nng_vertex.hpp"
#include "Graphic_stable_manifolds_scene.hpp"
#include "Graphic_global_thickenings_scene.hpp"
#include "Graphic_monotonic_sections_scene.hpp"

template <class _PSGDS, class _GraphicSceneBase>
class T_Graphic_nn_graph_scene : public _GraphicSceneBase{

  //Types

public:

  typedef _PSGDS                                      PSGDS;

  typedef _GraphicSceneBase                           GraphicSceneBase;

  typedef T_Graphic_nn_graph_scene<PSGDS,
                                   GraphicSceneBase>  Self;

  typedef GraphicSceneBase                            Base;

  typedef typename PSGDS::NN_graph                    NN_graph;

  typedef T_Get_nng_coordinates<PSGDS>                Get_nng_coordinates;

  typedef T_Is_smaller_nng_vertex<PSGDS>              Is_smaller_nng_vertex;

  typedef T_Graphic_graph_scene
  <NN_graph, Base, Get_nng_coordinates,
   Is_smaller_nng_vertex>                             Graphic_graph_scene;

  typedef T_Graphic_graph_scene
  <NN_graph, Base, Get_nng_coordinates,
   Is_smaller_nng_vertex>                             Graphic_ps_graph_scene;

  typedef T_Graphic_monotonic_sections_scene<PSGDS, 
					     Base>    Graphic_monotonic_sections_scene;

  typedef T_Graphic_global_thickenings_scene<PSGDS, 
					     Base>    Graphic_global_thickenings_scene;

  typedef T_Graphic_stable_manifolds_scene<PSGDS, 
					   Base>      Graphic_stable_manifolds_scene;

  //Attributes

private:

  const PSGDS* m_psg_ds;

  //Constructors

public:

  T_Graphic_nn_graph_scene(void):
    Base(), m_psg_ds(NULL)
  {
  }

  T_Graphic_nn_graph_scene(GraphicSceneBase* scene):
    Base(scene), m_psg_ds(NULL)
  {
  }

  T_Graphic_nn_graph_scene(const PSGDS& psg_ds):
  Base(), m_psg_ds(&psg_ds)
  {
    this->build_scene();
  }

  T_Graphic_nn_graph_scene(GraphicSceneBase* scene, const PSGDS& psg_ds):
    Base(scene), m_psg_ds(&psg_ds)
  {
    this->build_scene();
  }

  //Accessors

public:

  const PSG_DS& get_psg_ds(void)const
  {
    assert(this->m_psg_ds != NULL);
    return *this->m_psg_ds;
  }

  Graphic_graph_scene* get_graph_scene(void)
  {
    assert(this->get_number_of_items() > 0);
    return (Graphic_graph_scene*)this->get_ith_item(0);
  }

  const Graphic_graph_scene* get_graph_scene(void)const
  {
    assert(this->get_number_of_items() > 0);
    return (const Graphic_graph_scene*)this->get_ith_item(0);
  }

  Graphic_ps_graph_scene* get_ps_graph_scene(void)
  {
    assert(this->get_number_of_items() > 1);
    return (Graphic_ps_graph_scene*)this->get_ith_item(1);
  }

  const Graphic_ps_graph_scene* get_ps_graph_scene(void)const
  {
    assert(this->get_number_of_items() > 1);
    return (const Graphic_ps_graph_scene*)this->get_ith_item(1);
  }

  const Graphic_monotonic_sections_scene* get_monotonic_sections_scene(void)const
  {
    assert(this->get_number_of_items() > 2);
    return (const Graphic_monotonic_sections_scene*)this->get_ith_item(2);
  }

  Graphic_monotonic_sections_scene* get_monotonic_sections_scene(void)
  {
    assert(this->get_number_of_items() > 2);
    return (Graphic_monotonic_sections_scene*)this->get_ith_item(2);
  }

  Graphic_global_thickenings_scene* get_global_thickenings_scene(void)
  {
    assert(this->get_number_of_items() > 3);
    return (Graphic_global_thickenings_scene*)this->get_ith_item(3);
  }

  const Graphic_global_thickenings_scene* get_global_thickenings_scene(void)const
  {
    assert(this->get_number_of_items() > 3);
    return (const Graphic_global_thickenings_scene*)this->get_ith_item(3);
  }

  Graphic_stable_manifolds_scene* get_stable_manifolds_scene(void)
  {
    assert(this->get_number_of_items() > 4);
    return (Graphic_stable_manifolds_scene*)this->get_ith_item(4);
  }

  const Graphic_stable_manifolds_scene* get_stable_manifolds_scene(void)const
  {
    assert(this->get_number_of_items() > 4);
    return (const Graphic_stable_manifolds_scene*)this->get_ith_item(4);
  }

  //Building the scene

private:

  void build_scene(void)
  {
    Graphic_graph_scene* graph = new Graphic_graph_scene((Base*)this,
							 this->m_psg_ds->get_nn_graph(), 
							 Get_nng_coordinates(*this->m_psg_ds),
							 Is_smaller_nng_vertex(*this->m_psg_ds));
    this->add_sub_scene(graph);
    graph->set_item_colored(true);
    graph->set_color(Color_type::get_dark_green());

    Graphic_ps_graph_scene* ps_graph = new Graphic_ps_graph_scene(this);
    ps_graph->build_scene_as_subgraph(graph,
				      this->m_psg_ds->vertices_of_nng_begin(),
				      this->m_psg_ds->vertices_of_nng_end(),
				      this->m_psg_ds->nng_edges_in_psg_begin(),
				      this->m_psg_ds->nng_edges_in_psg_end());
    this->add_sub_scene(ps_graph);
    ps_graph->set_item_colored(true);
    ps_graph->set_color(Color_type::get_blue());

    Graphic_monotonic_sections_scene* monsecs = new Graphic_monotonic_sections_scene(this);   
    this->add_sub_scene(monsecs);
    Graphic_global_thickenings_scene* thicks = new Graphic_global_thickenings_scene(this);   
    this->add_sub_scene(thicks);
    Graphic_stable_manifolds_scene* manifolds = new Graphic_stable_manifolds_scene(this);   
    this->add_sub_scene(manifolds);
  }

public:

  void build_scene(const PSGDS& psg_ds)
  {
    assert(this->m_psg_ds == NULL);
    this->m_psg_ds = &psg_ds;
    this->build_scene();
  }


};

#endif
