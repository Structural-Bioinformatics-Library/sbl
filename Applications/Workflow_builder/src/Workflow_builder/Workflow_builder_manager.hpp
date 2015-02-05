#ifndef _WORKFLOW_BUILDER_MANAGER_HPP_
#define _WORKFLOW_BUILDER_MANAGER_HPP_

#include <QWidget>
#include <QString>
#include <fstream>
#include <iostream>
#include <sstream>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include "Graphics_workflow_view.hpp"

class Workflow_builder_manager : public QWidget
{
  Q_OBJECT

  //Types

public:

  //Attribute

private:

  Graphics_workflow_view*  m_graphics_view;

  

  //Constructor / Destructor

public:

  inline Workflow_builder_manager(QWidget* parent)
    : QWidget(parent),
      m_graphics_view(NULL)
  {
  }

public:

  template <class Viewer>
  inline void initialize_widgets(Viewer& viewer)
  {
    viewer.dockWidget_Modules->initialize_widgets(viewer);
    viewer.dockWidget_Loaders->initialize_widgets(viewer);
    this->m_graphics_view = viewer.graphicsView_Workflow;
    this->m_graphics_view->setScene(new QGraphicsScene());
  }
  

signals:

public slots:

  void save_as(const QString& filename)
  {
    
  }

};//end Workflow_builder_manager

#endif
