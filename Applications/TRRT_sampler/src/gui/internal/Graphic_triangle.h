#ifndef _GRAPHIC_TRIANGLE_H_
#define _GRAPHIC_TRIANGLE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_triangle.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_triangle
//!
//! \brief A virtual generic Graphic triangle to be drawn
//!
//! \tparam TriangleType Model for a triangle
//!
//! \tparam TGraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class TriangleType,
	  class GraphicItem>
class T_Graphic_triangle: public GraphicItem, public TriangleType{
  
  //Types
  
public:

  //! \typedef Triangle_type
  //!
  //! \brief Model for a point
  typedef TriangleType                                   Triangle_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_triangle<TriangleType, GraphicItem> Self;

  typedef typename GraphicItem::Painter_type      Painter_type;


  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_triangle<TriangleType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_triangle<TriangleType, GraphicItem>():
  TriangleType(), GraphicItem(){}

  //! \fn T_Graphic_triangle<TriangleType, GraphicItem>(const TriangleType& p)
  //!
  //! \brief Constructor initializing with a triangle
  //!
  //! \param S A triangle
  T_Graphic_triangle<TriangleType, GraphicItem>(const TriangleType& T):
  TriangleType(T), GraphicItem(){}

  //! \fn T_Graphic_triangle<TriangleType, GraphicItem>(const TriangleType& p)
  //!
  //! \brief Constructor initializing with a triangle
  //!
  //! \param S A triangle
  template <class PointType>
  T_Graphic_triangle<TriangleType, GraphicItem>(const PointType& p, 
						const PointType& q,
						const PointType& r):
  TriangleType(p,q,r), GraphicItem(){}



  //! \fn T_Graphic_triangle<TriangleType, GraphicItem>(const TriangleType& p)
  //!
  //! \brief Constructor initializing with a triangle
  //!
  //! \param p A triangle
  T_Graphic_triangle<TriangleType, GraphicItem>(GraphicItem* scene,
					      const TriangleType& T):
  TriangleType(T), GraphicItem(scene){}

  //! \fn T_Graphic_triangle<TriangleType, GraphicItem>(const TriangleType& p)
  //!
  //! \brief Constructor initializing with a triangle
  //!
  //! \param S A triangle
  template <class PointType>
  T_Graphic_triangle<TriangleType, GraphicItem>(GraphicItem* scene,
						const PointType& p, 
						const PointType& q, 
						const PointType& r):
  TriangleType(p,q,r), GraphicItem(scene){}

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
  //! \brief draw the triangle
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_triangle(*this);
    
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
