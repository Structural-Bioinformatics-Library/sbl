#ifndef _MY_VERTICAL_SCROLL_BAR_HPP_
#define _MY_VERTICAL_SCROLL_BAR_HPP_

#include <QScrollBar>

class MyVerticalScrollBar : public QScrollBar{

  Q_OBJECT

  public:

  MyVerticalScrollBar(QWidget* parent):QScrollBar(Qt::Vertical, parent){}

public slots:

  void setMaximumValue(int n){
    this->setMaximum(n);
    this->setValue(n);
  }

};


#endif
