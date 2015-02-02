#ifndef _GRAPHICS_LOADER_ITEM_HPP_
#define _GRAPHICS_LOADER_ITEM_HPP_

#include <QWidget>
#include <QString>
#include <QGraphicsRectItem>
#include<vector>


class Graphics_loader_item : public QGraphicsRectItem
{
  
public:
  
  typedef Graphics_loader_item Self;

  typedef QGraphicsRectItem Base; 
  
public:

  QGraphicsTextItem*            m_name;

  std::vector<QGraphicsLineItem*> m_in_edges;

  std::vector<QGraphicsLineItem*> m_out_edges;

public:

  Graphics_loader_item(QGraphicsItem* parent = NULL)
    : Base(parent),
      m_name(new QGraphicsTextItem(this))
  {
  }
  
  Graphics_loader_item(const QString& name, QGraphicsItem* parent = NULL)
    : Base(0, 0, 1, 1, parent),
      m_name(new QGraphicsTextItem(name, this))
  {
    Base::setRect(Base::x(), Base::y(), 2*this->m_name->boundingRect().width(), 2*this->m_name->boundingRect().height());
    this->m_name->setX(this->m_name->boundingRect().width()/2);
    this->m_name->setY(this->m_name->boundingRect().height()/2);
  }

public:

  void set_selected(bool b)
  {
    QPen pen;
    if(b)
      pen.setWidth(10);
    Base::setPen(pen);
  }

  void add_in_edge(QGraphicsLineItem* line)
  {
    this->m_in_edges.push_back(line);
  }

  void add_out_edge(QGraphicsLineItem* line)
  {
    this->m_out_edges.push_back(line);
  }

  void update_incident_edges()
  {
    for(unsigned i = 0; i < this->m_in_edges.size(); i++)
      this->m_in_edges[i]->setLine(this->m_in_edges[i]->line().x1(), 
				   this->m_in_edges[i]->line().y1(),
				   this->mapToItem(this->m_in_edges[i], Base::rect().x(), Base::rect().y() + Base::rect().height()/2).x(),
				   this->mapToItem(this->m_in_edges[i], Base::rect().x(), Base::rect().y() + Base::rect().height()/2).y());
    for(unsigned i = 0; i < this->m_out_edges.size(); i++)
      this->m_out_edges[i]->setLine(this->mapToItem(this->m_out_edges[i], Base::rect().x() + Base::rect().width(), Base::rect().y() + Base::rect().height()/2).x(),
				    this->mapToItem(this->m_out_edges[i], Base::rect().x() + Base::rect().width(), Base::rect().y() + Base::rect().height()/2).y(),
				    this->m_out_edges[i]->line().x2(), 
				    this->m_out_edges[i]->line().y2());
  }


};//end class Graphics_loader_item


#endif
