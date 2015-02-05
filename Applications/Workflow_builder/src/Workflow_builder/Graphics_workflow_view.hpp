#ifndef _GRAPHICS_WORKFLOW_VIEW_HPP_
#define _GRAPHICS_WORKFLOW_VIEW_HPP_

#include <QWidget>
#include <QString>
#include <QGraphicsView>
#include <QMouseEvent>
#include <iostream>
#include "Graphics_module_item.hpp"
#include "Graphics_loader_item.hpp"
#include <QGraphicsLineItem>


class Graphics_workflow_view : public QGraphicsView
{
  Q_OBJECT
  
public:
  
  typedef Graphics_workflow_view Self;

  typedef QGraphicsView          Base; 

  enum Graphics_mode
    {
      NONE_GRAPHICS_MODE,
      ADD_EDGE_SELECT_GRAPHICS_MODE,
      REMOVE_EDGE_SELECT_GRAPHICS_MODE
    };

  //Attribute

private:

  Graphics_mode   m_mode;

  QGraphicsItem*  m_selected_edge_source;

  QGraphicsItem*  m_selected_edge_target;

  
public:

  Graphics_workflow_view(QWidget* parent = NULL)
    : Base(parent),
      m_mode(NONE_GRAPHICS_MODE),
      m_selected_edge_source(NULL),
      m_selected_edge_target(NULL)
  {
  }


  void mousePressEvent(QMouseEvent * event)
  {
    if(this->m_mode == ADD_EDGE_SELECT_GRAPHICS_MODE || this->m_mode == REMOVE_EDGE_SELECT_GRAPHICS_MODE)
      { 
	QGraphicsItem* item = Base::scene()->itemAt(Base::mapToScene(event->pos()));
	if(item != NULL)
	  {
	    QGraphicsTextItem label;
	    if(item->type() == label.type())
	      item = item->parentItem();
	    this->m_selected_edge_source = item;
	    Graphics_module_item module;
	    if(this->m_selected_edge_source->type() == module.type())
	      ((Graphics_module_item*)this->m_selected_edge_source)->set_selected(true);
	    Graphics_loader_item loader;
	    if(this->m_selected_edge_source->type() == loader.type())
	      ((Graphics_loader_item*)this->m_selected_edge_source)->set_selected(true);
	  }
	return;
      }
    Base::mousePressEvent(event);
  }

  void mouseReleaseEvent(QMouseEvent * event)
  {
    if((this->m_mode == ADD_EDGE_SELECT_GRAPHICS_MODE || this->m_mode == REMOVE_EDGE_SELECT_GRAPHICS_MODE) && 
       this->m_selected_edge_source != NULL)
      {
	    
	Graphics_module_item module;
	Graphics_loader_item loader;

	QGraphicsItem* item =  Base::scene()->itemAt(Base::mapToScene(event->pos()));
	if(item != NULL)
	  {
	    QGraphicsTextItem label;
	    if(item->type() == label.type())
	      item = item->parentItem();
	    this->m_selected_edge_target = item;
	    
	    if(this->m_selected_edge_source->type() == module.type() &&
	       this->m_selected_edge_target->type() == module.type())
	      {
		Graphics_module_item* source = (Graphics_module_item*)this->m_selected_edge_source;
		Graphics_module_item* target = (Graphics_module_item*)this->m_selected_edge_target;
		QGraphicsLineItem* line = new QGraphicsLineItem(source->x() + source->rect().width(),
								source->y() + source->rect().height()/2,
								target->x(),
								target->y() + target->rect().height()/2);
		source->add_out_edge(line);
		target->add_in_edge(line);
		Base::scene()->addItem(line);
	      }

	    if(this->m_selected_edge_source->type() == loader.type() &&
	       this->m_selected_edge_target->type() == module.type())
	      {
		Graphics_loader_item* source = (Graphics_loader_item*)this->m_selected_edge_source;
		Graphics_module_item* target = (Graphics_module_item*)this->m_selected_edge_target;
		QGraphicsLineItem* line = new QGraphicsLineItem(source->x() + source->rect().width(),
								source->y() + source->rect().height()/2,
								target->x(),
								target->y() + target->rect().height()/2);
		source->add_out_edge(line);
		target->add_in_edge(line);
		Base::scene()->addItem(line);
	      }
	    
	  }
	

	if(this->m_selected_edge_source->type() == module.type())
	  ((Graphics_loader_item*)this->m_selected_edge_source)->set_selected(false);
	if(this->m_selected_edge_source->type() == loader.type())
	  ((Graphics_loader_item*)this->m_selected_edge_source)->set_selected(false);

	this->m_selected_edge_source = NULL;
	this->m_selected_edge_target = NULL;
	return;
      }
    else if(this->m_mode == NONE_GRAPHICS_MODE)
      {
	QGraphicsItem* item = Base::scene()->mouseGrabberItem();
	if(item != NULL)
	  {
	    QGraphicsTextItem label;
	    if(item->type() == label.type())
	      item = item->parentItem();
	    
	    Graphics_module_item module;
	    Graphics_loader_item loader;
	    if(item->type() == module.type())
	      {
		Graphics_module_item* module_item = (Graphics_module_item*)item;
		module_item->update_incident_edges();
	      }
	    else if(item->type() == loader.type())
	      {
		Graphics_loader_item* loader_item = (Graphics_loader_item*)item;
		loader_item->update_incident_edges();
	      }
	      
	  }
      }

    

    Base::mouseReleaseEvent(event);  
  }

public slots:

  void add_module_item(QListWidgetItem* module_item)
  {
    Graphics_module_item* item = new Graphics_module_item(module_item->text());
    Base::scene()->addItem(item);
    item->setFlag(QGraphicsItem::ItemIsMovable, true);
  }

  void add_loader_item(QListWidgetItem* loader_item)
  {
    Graphics_loader_item* item = new Graphics_loader_item(loader_item->text());
    Base::scene()->addItem(item);
    item->setFlag(QGraphicsItem::ItemIsMovable, true);
  }

  void add_edge_select_mode(bool b)
  {
    if(b)
      this->m_mode = ADD_EDGE_SELECT_GRAPHICS_MODE;
    else
      this->m_mode = NONE_GRAPHICS_MODE;
  }

  void remove_edge_select_mode(bool b)
  {
    if(b)
      this->m_mode = REMOVE_EDGE_SELECT_GRAPHICS_MODE;
    else
      this->m_mode = NONE_GRAPHICS_MODE;
  }

};//end class Graphics_workflow_view


#endif
