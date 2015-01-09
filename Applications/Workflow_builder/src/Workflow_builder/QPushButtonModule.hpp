#ifndef _QPUSHBUTTONMODULE_HPP_
#define _QPUSHBUTTONMODULE_HPP_

#include <QPushButton>

class QPushButtonModule : public QPushButton
{
  Q_OBJECT

private:

  unsigned m_index;

  //Constructor / Destructor

public:

  inline QPushButtonModule(unsigned index, const QString& name, QWidget* parent = NULL)
    : QPushButton(name, parent),
      m_index(index)
  {
    connect(this, SIGNAL(clicked()), this, SLOT(clickButton()));
  }

public:

  inline unsigned index(void)const
  {
    return this->m_index;
  }

signals:

  void clicked(unsigned i);

public slots:

  void clickButton(void)
  {
    emit(clicked(this->m_index));
  }


};//end QPushButtonModule

#endif
