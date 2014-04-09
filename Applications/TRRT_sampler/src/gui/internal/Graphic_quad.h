#ifndef _GRAPHIC_QUAD_H_
#define _GRAPHIC_QUAD_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_quad.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_quad
//!
//! \brief A virtual generic Graphic quad to be drawn
//!
//! \tparam QuadType Model for a quad
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Graphic item
//!
///////////////////////////////////////////////////////////////////////
template <class QuadType,
	  class GraphicItem>
class T_Graphic_quad: public GraphicItem, public QuadType{
  
  //Types
  
public:

  //! \typedef Quad_type
  //!
  //! \brief Model for a sphere
  typedef QuadType                                 Quad_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_quad<QuadType, GraphicItem>    Self;

  typedef typename GraphicItem::Painter_type       Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_quad<SphereType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_quad<QuadType, GraphicItem>():
  QuadType(), GraphicItem(){}

  //! \fn T_Graphic_quad<QuadType, GraphicItem>(const QuadType& p)
  //!
  //! \brief Constructor initializing with a sphere
  //!
  //! \param p A quad
  T_Graphic_quad<QuadType, GraphicItem>(const QuadType& p):
  QuadType(p), GraphicItem(){}


  //! \fn T_Graphic_sphere<SphereType, GraphicItem>(const QuadType& p)
  //!
  //! \brief Constructor initializing with a quad
  //!
  //! \param p A quad
  T_Graphic_quad<QuadType, GraphicItem>(GraphicItem* scene,
					  const QuadType& p):
  QuadType(p), GraphicItem(scene){}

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
  //! \brief draw the quad
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_quad(this->vertex(0),
			this->vertex(1),
			this->vertex(2),
			this->vertex(3));
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};


#endif
