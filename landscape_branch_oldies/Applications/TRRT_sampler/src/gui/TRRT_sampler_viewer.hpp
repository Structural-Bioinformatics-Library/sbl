#ifndef _TRRT_SAMPLER_VIEWER_HPP_
#define _TRRT_SAMPLER_VIEWER_HPP_
#include <QtGui>


//Knowledge of all blind type definitions
#include "Instantiations.hpp"

//Instantiation of the scene
#include "internal/Painter_3D.h"
#include "internal/Graphic_item.h"
#include "internal/Graphic_scene.h"
#include "internal/Graphic_3D_viewer_base.h"
#include "Graphic_priority_scene.hpp" 
#include "TRRT_sampler_scene.hpp"

typedef T_Graphic_item<Painter_3D>                             Graphic_item;
typedef T_Graphic_scene<Graphic_item>                          Graphic_scene_base;
typedef T_TRRT_sampler_scene<TRRT_sampler_traits_himmelblau, 
			      Graphic_scene_base, 
			      Get_embedding_himmelblau,
			      Is_lower_vertex_himmelblau>                 TRRT_sampler_scene_himmelblau;

typedef T_TRRT_sampler_scene<TRRT_sampler_traits_gaussian_6, 
			     Graphic_scene_base, 
			     Get_embedding_gaussian_6,
			     Is_lower_vertex_gaussian_6>                  TRRT_sampler_scene_gaussian_6;
typedef T_TRRT_sampler_scene<TRRT_sampler_traits_constant, 
			     Graphic_scene_base, 
			     Get_embedding_constant,
			     Is_lower_vertex_constant>                    TRRT_sampler_scene_constant;


typedef T_Graphic_3D_viewer_base<Graphic_scene_base>       Graphic_3D_viewer_base;

class TRRT_sampler_viewer;

enum Evaluator_type {HIMMELBLAU, CONSTANT, GAUSSIAN_6};

////////////////////////////////////////////////////////////////////////////////////

class TRRT_sampler_viewer : public Graphic_3D_viewer_base
{

  Q_OBJECT

  //Attributes

private:

  Evaluator_type  m_evaluator_type;

  //////////////
  //Constructors
  //////////////

public:

  TRRT_sampler_viewer(QWidget* parent):
    Graphic_3D_viewer_base(parent),
    m_evaluator_type(HIMMELBLAU)
  {

    Graphic_scene_base* landscape = new Graphic_scene_base(&this->get_scene());
    this->get_scene().add_sub_scene(landscape);
    this->get_landscape_scene()->set_item_colored(true);
    this->get_landscape_scene()->set_color(0, 1, 0);

    TRRT_sampler_scene_himmelblau* graph = new TRRT_sampler_scene_himmelblau(&this->get_scene());
    this->get_scene().add_sub_scene(graph);
    graph->set_item_colored(true);
    graph->set_points_size(3.);
    
    this->initializeSampler();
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

  virtual void animate()
  {
    Graphic_3D_viewer_base::animate();
    if(this->get_sampler_scene()->get_number_of_generated_samples() >= this->get_sampler_scene()->get_number_of_samples_to_generate())
      {
	stopAnimation();
	return;
      }

    if(this->get_sampler_scene()->generate_sample())
      {
	std::ostringstream oss;
	oss << "Generated samples: "
	    << this->get_sampler_scene()->get_number_of_samples() 
	    << " / Temperature: " 
	    <<  this->get_sampler_scene()->get_current_T();
	emit(message(oss.str().c_str()));
      }
  }

  TRRT_sampler_scene_base* get_sampler_scene(void)
  {
    switch(this->m_evaluator_type)
      {
      case HIMMELBLAU : return (TRRT_sampler_scene_himmelblau*)this->get_scene().get_ith_item(1);
      case CONSTANT : return (TRRT_sampler_scene_constant*)this->get_scene().get_ith_item(1);
      case GAUSSIAN_6 : return (TRRT_sampler_scene_gaussian_6*)this->get_scene().get_ith_item(1);
      }
  }

  const TRRT_sampler_scene_base* get_sampler_scene(void)const
  {
    switch(this->m_evaluator_type)
      {
      case HIMMELBLAU : return (const TRRT_sampler_scene_himmelblau*)this->get_scene().get_ith_item(1);
      case CONSTANT : return (const TRRT_sampler_scene_constant*)this->get_scene().get_ith_item(1);
      case GAUSSIAN_6 : return (const TRRT_sampler_scene_gaussian_6*)this->get_scene().get_ith_item(1);
      }
  }

  Graphic_scene_base* get_landscape_scene(void)
  {
    return (Graphic_scene_base*)this->get_scene().get_ith_item(0);
  }

  const Graphic_scene_base* get_landscape_scene(void)const
  {
    return (Graphic_scene_base*)this->get_scene().get_ith_item(0);
  }

signals:

  void updateRGas(double);
  void updateNumberOfSamples(int);
  void updateNumberOfFails(int);
  void updateLambdaTmf(double);
  void updateDelta(double);
  void updateTempInit(double);
  void updateInitPointX(double);
  void updateInitPointY(double);
  void adjustXMin(double);
  void adjustXMax(double);
  void adjustYMin(double);
  void adjustYMax(double);
  void message(QString);

public slots:

  void setXInit(double x)
  {
    this->get_sampler_scene()->set_init_point_x(x);
  }

  void setYInit(double y)
  {
    this->get_sampler_scene()->set_init_point_y(y);
  }

  void setXMin(double x)
  {
    if(!this->get_sampler_scene()->set_x_min(x))
      emit(adjustXMin(this->get_sampler_scene()->get_x_max() - 1));
    
  }

  void setYMin(double y)
  {
    if(!this->get_sampler_scene()->set_y_min(y))
      emit(adjustYMin(this->get_sampler_scene()->get_y_max() - 1));
    
  }

  void setXMax(double x)
  {
    if(!this->get_sampler_scene()->set_x_max(x))
      emit(adjustXMax(this->get_sampler_scene()->get_x_min() + 1));
    
  }

  void setYMax(double y)
  {
    if(!this->get_sampler_scene()->set_y_max(y))
      emit(adjustYMax(this->get_sampler_scene()->get_y_min() + 1));
    
  }

  void initializeSampler(void)
  {
    if(animationIsStarted())
      stopAnimation();

    std::ostringstream oss;
    oss << "Generated samples: 1 / Temperature: " << this->get_sampler_scene()->get_temp_init();
    emit(message(oss.str().c_str()));
    setSceneCenter(qglviewer::Vec(this->get_sampler_scene()->get_x_init(),
				  this->get_sampler_scene()->get_y_init(),
				  0));
    this->get_sampler_scene()->initialize();
    updateGL();
  }

  void switchHimmelblau(bool b)
  {
    if(b)
      {
	this->get_scene().remove_last_item();
	this->m_evaluator_type = HIMMELBLAU;
	TRRT_sampler_scene_himmelblau* graph = new TRRT_sampler_scene_himmelblau(&this->get_scene());
	this->get_scene().add_sub_scene(graph);
	graph->set_item_colored(true);
	graph->set_points_size(3.);
	this->initializeSampler();
      }
  }

  void switchGaussian6(bool b)
  {
    if(b)
      {
	this->get_scene().remove_last_item();
	this->m_evaluator_type = GAUSSIAN_6;
	TRRT_sampler_scene_gaussian_6* graph = new TRRT_sampler_scene_gaussian_6(&this->get_scene());
	this->get_scene().add_sub_scene(graph);
	graph->set_item_colored(true);
	graph->set_points_size(3.);
	this->initializeSampler();
      }

  }

  void switchConstant(bool b)
  {
    if(b)
      {
	this->get_scene().remove_last_item();
	this->m_evaluator_type = CONSTANT;
	TRRT_sampler_scene_constant* graph = new TRRT_sampler_scene_constant(&this->get_scene());
	this->get_scene().add_sub_scene(graph);
	graph->set_item_colored(true);
	graph->set_points_size(3.);
	this->initializeSampler();
      }
  }

  void setNumberOfSamplesToGenerate(int n)
  {
    this->get_sampler_scene()->set_number_of_samples_to_generate(n);
  }

  void setVisiblePoints(bool b)
  {
    this->get_landscape_scene()->set_visible(b);
    updateGL();
  }

  void setVisibleSamples(bool b)
  {
    this->get_sampler_scene()->set_visible_vertices(b);
    updateGL();
  }

  void setVisibleEdges(bool b)
  {
    this->get_sampler_scene()->set_visible_edges(b);
    updateGL();
  }

  void setNormalizeFactor(double d)
  {
    this->get_sampler_scene()->set_normalize_factor(d);
  }

  void setNbFails(int i)
  {
    this->get_sampler_scene()->set_number_of_fails(i);
  }

  void setTempInit(double d)
  {
    this->get_sampler_scene()->set_temp_init(d);
  }

  void setLambdaTmf(double d)
  {
    this->get_sampler_scene()->set_lambda_tmf(d);
  }

  void setDelta(double d)
  {
    this->get_sampler_scene()->set_delta(d);
  }

  void setRGas(double d)
  {
    this->get_sampler_scene()->set_R_gas(d);
  }

  void generateSamples()
  {
    if(animationIsStarted())
      stopAnimation();
          
    this->get_sampler_scene()->init_sample_generation();
    startAnimation();
  }

  void setLevelSet(int i)
  {
    this->get_sampler_scene()->set_level_set(i);
    updateGL();
  }

  void loadNewSampler(const QString& filename)
  {
    if(animationIsStarted())
      stopAnimation();

    std::ifstream in(filename.toStdString().c_str());
    boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
    this->initializeSampler();
    // this->m_sampler = new TRRT_sampler();
    // *xml >> *this->m_sampler;
    delete xml;
    in.close();
    updateGL();
  }

  void loadPoints(const QString& filename)
  {
    this->get_landscape_scene()->clear();
    std::ifstream in(filename.toStdString().c_str());
    while(!in.eof())
      {
	double x, y, z;
	in >> x >> y >> z;
	this->get_landscape_scene()->add_point(CGAL::Cartesian<double>::Point_3(x, y, z / this->get_sampler_scene()->get_normalize_factor()));
      }
    in.close();
    updateGL();
  }

  void loadConfiguration(const QString& filename)
  {
    std::cout <<  this->get_sampler_scene()->get_x_min() << std::endl;
    std::cout <<  this->get_sampler_scene()->get_y_min() << std::endl;
    std::cout <<  this->get_sampler_scene()->get_x_max() << std::endl;
    std::cout <<  this->get_sampler_scene()->get_y_max() << std::endl;
    std::cout <<  this->get_sampler_scene()->get_number_of_samples_to_generate() << std::endl;
    this->get_landscape_scene()->clear();
    this->get_sampler_scene()->clear();
    std::ifstream in(filename.toStdString().c_str());
    while(!in.eof())
      {
	double d;
	int n;
	std::string var;
	in >> var;
	if(var.compare("nb_samples") == 0)
	  {
	    in >> n;
	    emit(updateNumberOfSamples(n));
	  }
	else if(var.compare("prefix") == 0)
	  {
	    std::string prefix;
	    in >> prefix;
	  }
	else if(var.compare("R_gas") == 0)
	  {
	    in >> d;
	    emit(updateRGas(d));
	  }
	else if(var.compare("FailsMin") == 0)
	  {
	    in >> n;
	    emit(updateNumberOfFails(n));
	  }
	else if(var.compare("FailsTrans") == 0)
	  {
	    in >> n;
	  }
	else if(var.compare("LambdaTmf") == 0)
	  {
	    in >> d;
	    emit(updateLambdaTmf(d));
	  }
	else if(var.compare("Delta") == 0)
	  {
	    in >> d;
	    emit(updateDelta(d));
	  }
	else if(var.compare("TempInit") == 0)
	  {
	    in >> d;
	    emit(updateTempInit(d));
	  }
	else if(var.compare("FirstSampleCoords") == 0)
	  {
	    double x, y;
	    in >> x >> y;
	    emit(updateInitPointX(x));
	    emit(updateInitPointY(y));
	  }
	else if(var.compare("BoundingBox") == 0)
	  {
	    double x_min, x_max, y_min, y_max;
	    in >> x_min >> x_max >> y_min >> y_max;
	    this->get_sampler_scene()->set_x_min(x_min);
	    this->get_sampler_scene()->set_y_min(y_min);
	    this->get_sampler_scene()->set_x_max(x_max);
	    this->get_sampler_scene()->set_y_max(y_max);
	    emit(adjustXMin(x_min));
	    emit(adjustXMax(x_max));
	    emit(adjustYMin(y_min));
	    emit(adjustYMax(y_max));
	  }
      }
    in.close();

    this->initializeSampler();
  }

};


#endif
