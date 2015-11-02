#ifndef _GRAPHIC_ELLIPSOID_H_
#define _GRAPHIC_ELLIPSOID_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_ellipsoid.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_ellipsoid
//!
//! \brief A virtual generic Graphic ellipsoid to be drawn
//!
//! \tparam EllipsoidType Model for a ellipsoid
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class EllipsoidType,
	  class GraphicItem>
class T_Graphic_ellipsoid: public GraphicItem, public EllipsoidType{
  
  //Types
  
public:

  //! \typedef Ellipsoid_type
  //!
  //! \brief Model for a ellipsoid
  typedef EllipsoidType                                   Ellipsoid_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_ellipsoid<EllipsoidType, GraphicItem> Self;

  typedef typename GraphicItem::Painter_type      Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_ellipsoid<EllipsoidType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_ellipsoid<EllipsoidType, GraphicItem>():
  GraphicItem(),EllipsoidType(){}

  //! \fn T_Graphic_ellipsoid<EllipsoidType, GraphicItem>(const EllipsoidType& p)
  //!
  //! \brief Constructor initializing with a ellipsoid
  //!
  //! \param p A ellipsoid
  T_Graphic_ellipsoid<EllipsoidType, GraphicItem>(const EllipsoidType& E):
  GraphicItem(), EllipsoidType(E){}

  //! \fn T_Graphic_ellipsoid<EllipsoidType, GraphicItem>(const EllipsoidType& p)
  //!
  //! \brief Constructor initializing with a ellipsoid
  //!
  //! \param p A ellipsoid
  T_Graphic_ellipsoid<EllipsoidType, GraphicItem>(Self* scene, const EllipsoidType& E):
  GraphicItem(scene), EllipsoidType(E){}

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
  //! \brief draw the ellipsoid
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_ellipsoid(this->center(), this->a(), this->b(), this->c());
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
