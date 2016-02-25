#ifndef _GRAPHIC_3D_VIEWER_BASE_H_
#define _GRAPHIC_3D_VIEWER_BASE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_3D_viewer_base.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

//QGLViewer inheritance
#include <QGLViewer/qglviewer.h>

template<class GraphicScene>
class T_Graphic_3D_viewer_base : public QGLViewer{

  //Types

public:

  typedef GraphicScene Graphic_scene;

  typedef T_Graphic_3D_viewer_base<GraphicScene>    Self;


  typedef typename Graphic_scene::Painter_type      Painter_type;

  //Attributes

  protected:

  GraphicScene _scene;

  Painter_type _painter;

  //Constructors

public:

  //Default constructor initializing all default values
  T_Graphic_3D_viewer_base<GraphicScene>(QWidget* parent):
  QGLViewer(parent){}

  //Default constructor initializing all default values
  T_Graphic_3D_viewer_base<GraphicScene>():
  QGLViewer(){}


  //accessors

public:
  
  GraphicScene& get_scene(){
    return _scene;
  }

  const GraphicScene& get_scene()const{
    return _scene;
  }

  Painter_type& get_painter(){
    return _painter;
  }
  
  const Painter_type& get_painter()const{
    return _painter;
  }




  //main function for drawing objects
  void draw(){
    _scene.draw(_painter);
  }
  //main function for drawing objects
  void drawWithNames(){
    _scene.draw(_painter);
  }

  //main function initializing the window
  void init(){

    startScreenCoordinatesSystem();
    setSceneRadius(100);
    camera()->setPosition(qglviewer::Vec(0,
					 0,
					 50));
    
    glClearColor(1.0f, 1.0f, 1.0f, 0.0f);
  }
 

};

#endif
