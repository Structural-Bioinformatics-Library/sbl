#ifndef _ENERGY_LANDSCAPE_VIEWER_HPP_
#define _ENERGY_LANDSCAPE_VIEWER_HPP_


//Knowledge of all blind type definitions
#include "Instantiations_opt_visu.hpp"

//Instantiation of the scene
#include "internal/Painter_3D.h"
#include "internal/Graphic_item.h"
#include "internal/Graphic_scene.h"
#include "internal/Graphic_3D_viewer_base.h"
#include "Graphic_priority_scene.hpp"
#include "Graphic_energy_landscape_scene.hpp"
#include "Graphic_critical_points_scene.hpp"
#include "Graphic_monotonic_sections_scene.hpp"
#include "Graphic_global_thickenings_scene.hpp"

typedef T_Graphic_item<Painter_3D>                             Graphic_item;
typedef T_Graphic_scene<Graphic_item>                          Graphic_scene;
typedef T_Graphic_priority_scene<Graphic_scene>                Graphic_priority_scene;

typedef T_Graphic_3D_viewer_base<Graphic_priority_scene>       Graphic_3D_viewer_base;

////////////////////////////////////////////////////////////////////////////////////

class Energy_landscape_viewer : public Graphic_3D_viewer_base{

  Q_OBJECT

  //////////////
  //Public Types
  //////////////

public:

  typedef saMSDiag_traits::Energy_landscape_graph     Energy_landscape_graph;

  typedef saMSDiag_traits::Morse_complex              Morse_complex;

  typedef saMSDiag_traits::Morse_decomposition_algo::MD_DS   Morse_decomposition_data_structure;

  typedef std::vector<saMSDiag_traits::Morse_sample*> Morse_sample_ptr_vector;

  typedef T_Graphic_energy_landscape_scene
  <saMSDiag_traits::Energy_landscape_graph,
   Graphic_priority_scene>                                         Graphic_energy_landscape_scene;

  typedef T_Graphic_critical_points_scene
  <saMSDiag_traits::Morse_sample,
   Energy_landscape_graph,
   Graphic_priority_scene>                                         Graphic_critical_points_scene;
  
  typedef T_Graphic_monotonic_sections_scene
  <saMSDiag_traits::Morse_decomposition_algo::MD_DS::Monotonic_section,
   Graphic_priority_scene>                                         Graphic_monotonic_sections_scene;

  typedef Graphic_monotonic_sections_scene::Graphic_monotonic_section_scene Graphic_monotonic_section_scene;
  
  typedef T_Graphic_global_thickenings_scene
  <Energy_landscape_graph,
   Graphic_priority_scene>                                         Graphic_global_thickenings_scene;

  typedef Graphic_global_thickenings_scene::Graphic_global_thickening_scene Graphic_global_thickening_scene;

  // typedef Graphic_nn_graph_scene::Graphic_stable_manifolds_scene Graphic_stable_manifolds_scene;

  // typedef Graphic_stable_manifolds_scene::Graphic_stable_manifold_scene Graphic_stable_manifold_scene;

  //////////////
  //Constructors
  //////////////

public:

  Energy_landscape_viewer(QWidget* parent):
    Graphic_3D_viewer_base(parent)
  {
    this->get_scene().add_sub_scene(new Graphic_energy_landscape_scene(&this->get_scene()));
    this->get_scene().add_sub_scene(new Graphic_critical_points_scene(&this->get_scene()));
    this->get_scene().add_sub_scene(new Graphic_critical_points_scene(&this->get_scene()));
    this->get_scene().add_sub_scene(new Graphic_monotonic_sections_scene(&this->get_scene()));
    this->get_scene().add_sub_scene(new Graphic_global_thickenings_scene(&this->get_scene()));
  }

  //overloaded method for initializing QGLViewer data
  void init(){
    //QGLViewer::init();
    startScreenCoordinatesSystem();

    //the radius of the scene is 1 by default. Out of the scene,
    //objects are not drawn. Note, the lengh of an edge of the cube in
    //the sphere is 100/sqrt(3). We scale the landscape so as to be in
    //the cube

    setSceneRadius(20);

    //position of the camera
    camera()->setOrientation(0., -3.14159/2.);
    camera()->showEntireScene();  

    //background color
    glClearColor(1., 1., 1., 0.);
    //disable light effects
    glDisable(GL_LIGHTING);

    //Set the mouse for selection
    setMouseBinding(Qt::LeftButton, QGLViewer::SELECT, true);

    this->get_scene().set_visible(true);
  }

  Graphic_energy_landscape_scene* get_energy_landscape_scene(void)
  {
    return (Graphic_energy_landscape_scene*)this->get_scene().get_ith_item(0);
  }

  const Graphic_energy_landscape_scene* get_energy_landscape_scene(void)const
  {
    return (const Graphic_energy_landscape_scene*)this->get_scene().get_ith_item(0);
  }

  Graphic_critical_points_scene* get_real_critical_points_scene(void)
  {
    return (Graphic_critical_points_scene*)this->get_scene().get_ith_item(1);
  }

  const Graphic_critical_points_scene* get_real_critical_points_scene(void)const
  {
    return (const Graphic_critical_points_scene*)this->get_scene().get_ith_item(1);
  }

  Graphic_critical_points_scene* get_computed_critical_points_scene(void)
  {
    return (Graphic_critical_points_scene*)this->get_scene().get_ith_item(2);
  }

  const Graphic_critical_points_scene* get_computed_critical_points_scene(void)const
  {
    return (const Graphic_critical_points_scene*)this->get_scene().get_ith_item(2);
  }

  Graphic_monotonic_sections_scene* get_monotonic_sections_scene(void)
  {
    return (Graphic_monotonic_sections_scene*)this->get_scene().get_ith_item(3);
  }

  const Graphic_monotonic_sections_scene* get_monotonic_sections_scene(void)const
  {
    return (const Graphic_monotonic_sections_scene*)this->get_scene().get_ith_item(3);
  }

  Graphic_global_thickenings_scene* get_global_thickenings_scene(void)
  {
    return (Graphic_global_thickenings_scene*)this->get_scene().get_ith_item(4);
  }

  const Graphic_global_thickenings_scene* get_global_thickenings_scene(void)const
  {
    return (const Graphic_global_thickenings_scene*)this->get_scene().get_ith_item(4);
  }

public slots:

  void receiveEnergyLandscapeGraph(const Energy_landscape_graph& el_graph)
  {
    this->get_energy_landscape_scene()->build_scene(el_graph);
    updateGL();
  }

  void receiveRealCP(const Morse_sample_ptr_vector& cps)
  {
    this->get_real_critical_points_scene()->build_scene(cps.begin(), cps.end(),
  							this->get_energy_landscape_scene()->
  							get_energy_landscape_graph());
    updateGL();
  }

  void receiveComputedCP(const Morse_complex& mc)
  {
    std::vector<saMSDiag_traits::Morse_sample*> cps;
    mc.build_critical_points_container(std::back_inserter(cps));
    this->get_computed_critical_points_scene()->build_scene(cps.begin(), cps.end(),
							    this->get_energy_landscape_scene()->
							    get_energy_landscape_graph());
    updateGL();
  }

  void receiveMDDS(Morse_decomposition_data_structure* md)
  {
    this->get_monotonic_sections_scene()->
      build_scene(this->get_energy_landscape_scene(), *md);
    this->get_global_thickenings_scene()->
      build_scene(this->get_energy_landscape_scene(), *md);
    updateGL();
  }

  // void receiveMorseRobbins()
  // {
  //   this->get_scene().get_morse_robbins_scene()->build_scene(filename,
  // 									this->get_scene().get_nn_graph_scene()->get_graph_scene()->get_coordinates());
    
  // }

  void setVisibleSamples(bool b)
  {
    this->get_energy_landscape_scene()->get_vertices_scene()->set_visible(b);
    updateGL();
  }

  void setVisibleNNGEdges(bool b)
  {
    this->get_energy_landscape_scene()->get_edges_scene()->set_visible(b);
    updateGL();
  }

  void setVisibleGlobalThickening(bool b, unsigned index)
  {
    assert(index > 0);
    Graphic_global_thickenings_scene* thicks = this->get_global_thickenings_scene();
    
    if(thicks->get_number_of_items() >= index)
      {
  	Graphic_global_thickening_scene* 
  	  thick = thicks->get_global_thickening_of_index_i_scene(index);
  	thick->get_vertices_scene()->set_visible(b);
  	thick->get_edges_scene()->set_visible(b);
  	updateGL();
      }
  }

  void setVisibleGlobalThickening1(bool b)
  {
    this->setVisibleGlobalThickening(b, 1);
  }

  void setVisibleGlobalThickening2(bool b)
  {
    this->setVisibleGlobalThickening(b, 2);
  }

  void setVisibleGlobalThickening3(bool b)
  {
    this->setVisibleGlobalThickening(b, 3);
  }

  void setVisibleMonotonicSectionsEdges(bool b, unsigned index)
  {
    assert(index > 0);
    Graphic_monotonic_sections_scene* monsecs = this->get_monotonic_sections_scene();
    
    if(monsecs->get_number_of_items() >= index)
      for(unsigned i = 0; 
  	  i < monsecs->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items(); 
  	  i++)
  	{
  	  Graphic_monotonic_section_scene* 
  	    monsec = monsecs->get_ith_monotonic_section_of_index_j_scene(i, index);
  	  monsec->get_edges_scene()->set_visible(b);
  	}
    updateGL();
  }

  void setVisibleMonotonicSectionsEdges1(bool b)
  {
    this->setVisibleMonotonicSectionsEdges(b, 1);
  }

  void setVisibleMonotonicSectionsEdges2(bool b)
  {
    this->setVisibleMonotonicSectionsEdges(b, 2);
  }

  void setVisibleMonotonicSectionsEdges3(bool b)
  {
    this->setVisibleMonotonicSectionsEdges(b, 3);
  }

  void setVisibleMonotonicSectionsVertices(bool b, unsigned index)
  {
    assert(index > 0);
    Graphic_monotonic_sections_scene* monsecs = this->get_monotonic_sections_scene();
    
    if(monsecs->get_number_of_items() >= index)
      for(unsigned i = 0; 
  	  i < monsecs->get_monotonic_sections_of_index_i_scene(index)->get_number_of_items(); 
  	  i++)
  	{
  	  Graphic_monotonic_section_scene* 
  	    monsec = monsecs->get_ith_monotonic_section_of_index_j_scene(i, index);
  	  monsec->get_vertices_scene()->set_visible(b);
  	}
    updateGL();
  }

  void setVisibleMonotonicSectionsVertices1(bool b)
  {
    this->setVisibleMonotonicSectionsVertices(b, 1);
  }

  void setVisibleMonotonicSectionsVertices2(bool b)
  {
    this->setVisibleMonotonicSectionsVertices(b, 2);
  }

  void setVisibleMonotonicSectionsVertices3(bool b)
  {
    this->setVisibleMonotonicSectionsVertices(b, 3);
  }

  void setNextMonotonicSection1(void)
  {
    this->get_monotonic_sections_scene()->set_next_monotonic_section_1_index();
    updateGL();
  }

  void setNextMonotonicSection2(void)
  {
    this->get_monotonic_sections_scene()->set_next_monotonic_section_2_index();
    updateGL();
  }

  void setNextMonotonicSection3(void)
  {
    this->get_monotonic_sections_scene()->set_next_monotonic_section_3_index();
    updateGL();
  }

  void setPrevMonotonicSection1(void)
  {
    this->get_monotonic_sections_scene()->set_previous_monotonic_section_1_index();
    updateGL();
  }

  void setPrevMonotonicSection2(void)
  {
    this->get_monotonic_sections_scene()->set_previous_monotonic_section_2_index();
    updateGL();
  }

  void setPrevMonotonicSection3(void)
  {
    this->get_monotonic_sections_scene()->set_previous_monotonic_section_3_index();
    updateGL();
  }

  // void setVisibleStableManifoldsEdges(bool b, unsigned index)
  // {
  //   assert(index > 0);
  //   Graphic_stable_manifolds_scene* manis = this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene();
    
  //   if(manis->get_number_of_items() >= index)
  //     for(unsigned i = 0; 
  // 	  i < manis->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items(); 
  // 	  i++)
  // 	{
  // 	  Graphic_stable_manifold_scene* 
  // 	    mani = manis->get_ith_stable_manifold_of_index_j_scene(i, index);
  // 	  mani->get_edges_scene()->set_visible(b);
  // 	}
  //   updateGL();
  // }

  // void setVisibleStableManifoldsEdges1(bool b)
  // {
  //   this->setVisibleStableManifoldsEdges(b, 1);
  // }

  // void setVisibleStableManifoldsEdges2(bool b)
  // {
  //   this->setVisibleStableManifoldsEdges(b, 2);
  // }

  // void setVisibleStableManifoldsEdges3(bool b)
  // {
  //   this->setVisibleStableManifoldsEdges(b, 3);
  // }

  // void setVisibleStableManifoldsVertices(bool b, unsigned index)
  // {
  //   assert(index > 0);
  //   Graphic_stable_manifolds_scene* manis = this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene();
    
  //   if(manis->get_number_of_items() >= index)
  //     for(unsigned i = 0; 
  // 	  i < manis->get_stable_manifolds_of_index_i_scene(index)->get_number_of_items(); 
  // 	  i++)
  // 	{
  // 	  Graphic_stable_manifold_scene* 
  // 	    mani = manis->get_ith_stable_manifold_of_index_j_scene(i, index);
  // 	  mani->get_vertices_scene()->set_visible(b);
  // 	}
  //   updateGL();
  // }

  // void setVisibleStableManifoldsVertices1(bool b)
  // {
  //   this->setVisibleStableManifoldsVertices(b, 1);
  // }

  // void setVisibleStableManifoldsVertices2(bool b)
  // {
  //   this->setVisibleStableManifoldsVertices(b, 2);
  // }

  // void setVisibleStableManifoldsVertices3(bool b)
  // {
  //   this->setVisibleStableManifoldsVertices(b, 3);
  // }

  // void setNextStableManifold1(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_next_stable_manifold_1_index();
  //   updateGL();
  // }

  // void setNextStableManifold2(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_next_stable_manifold_2_index();
  //   updateGL();
  // }

  // void setNextStableManifold3(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_next_stable_manifold_3_index();
  //   updateGL();
  // }

  // void setPrevStableManifold1(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_previous_stable_manifold_1_index();
  //   updateGL();
  // }

  // void setPrevStableManifold2(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_previous_stable_manifold_2_index();
  //   updateGL();
  // }

  // void setPrevStableManifold3(void)
  // {
  //   this->get_scene().get_nn_graph_scene()->get_stable_manifolds_scene()->set_previous_stable_manifold_3_index();
  //   updateGL();
  // }

  void setLevelSet(int n)
  {
    this->get_energy_landscape_scene()->set_level_set(n);
    updateGL();
  }
  
  void setVisibleComputedCriticalPoints0(bool b)
  {
    this->get_computed_critical_points_scene()->
      get_critical_point_of_index_i_scene(0)->set_visible(b);
    updateGL();
  }
  
  void setVisibleComputedCriticalPoints1(bool b)
  {
    this->get_computed_critical_points_scene()->
      get_critical_point_of_index_i_scene(1)->set_visible(b);
    updateGL();
  }
  
  void setVisibleComputedCriticalPoints2(bool b)
  {
    this->get_computed_critical_points_scene()->
      get_critical_point_of_index_i_scene(2)->set_visible(b);
    updateGL();
  }
  
  void setVisibleComputedCriticalPoints3(bool b)
  {
    this->get_computed_critical_points_scene()->
      get_critical_point_of_index_i_scene(3)->set_visible(b);
    updateGL();
  }
  
  void setVisibleRealCriticalPoints0(bool b)
  {
    this->get_real_critical_points_scene()->
      get_critical_point_of_index_i_scene(0)->set_visible(b);
    updateGL();
  }
  
  void setVisibleRealCriticalPoints1(bool b)
  {
    this->get_real_critical_points_scene()->
      get_critical_point_of_index_i_scene(1)->set_visible(b);
    updateGL();
  }
  
  void setVisibleRealCriticalPoints2(bool b)
  {
    this->get_real_critical_points_scene()->
      get_critical_point_of_index_i_scene(2)->set_visible(b);
    updateGL();
  }
  
  void setVisibleRealCriticalPoints3(bool b)
  {
    this->get_real_critical_points_scene()->
      get_critical_point_of_index_i_scene(3)->set_visible(b);
    updateGL();
  }

};


#endif
