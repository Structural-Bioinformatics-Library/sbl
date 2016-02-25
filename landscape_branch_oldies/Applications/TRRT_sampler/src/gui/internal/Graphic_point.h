#ifndef _GRAPHIC_POINT_H_
#define _GRAPHIC_POINT_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_point.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_point
//!
//! \brief A virtual generic Graphic point to be drawn
//!
//! \tparam PointType Model for a point
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class PointType,
	  class GraphicItem>
class T_Graphic_point: public GraphicItem, public PointType{
  
  //Types
  
public:

  //! \typedef Point_type
  //!
  //! \brief Model for a point
  typedef PointType                                   Point_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_point<PointType, GraphicItem> Self;

  typedef typename GraphicItem::Painter_type      Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_point<PointType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_point<PointType, GraphicItem>():
  PointType(), GraphicItem(){}

  //! \fn T_Graphic_point<PointType, GraphicItem>(const PointType& p)
  //!
  //! \brief Constructor initializing with a point
  //!
  //! \param p A point
  T_Graphic_point<PointType, GraphicItem>(const PointType& p):
  PointType(p), GraphicItem(){}


  //! \fn T_Graphic_point<PointType, GraphicItem>(const PointType& p)
  //!
  //! \brief Constructor initializing with a point
  //!
  //! \param p A point
  T_Graphic_point<PointType, GraphicItem>(GraphicItem* scene,
					  const PointType& p):
  PointType(p), GraphicItem(scene){}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////


  ///////////////////////////////////////
  //! \name Overloaded methods
  //! @{
  ///////////////////////////////////////

public:

  //! \fn  void draw(PainterType& painter)
  //!
  //! \brief draw the point
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible()){
      painter.draw_point(*this);
    }
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
