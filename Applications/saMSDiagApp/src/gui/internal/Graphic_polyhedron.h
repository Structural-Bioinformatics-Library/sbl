#ifndef _GRAPHIC_POLYHEDRON_H_
#define _GRAPHIC_POLYHEDRON_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_polyhedron.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_polyhedron
//!
//! \brief A virtual generic Graphic polyhedron to be drawn
//!
//! \tparam PolyhedronType Model for a polyhedron
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Graphic item
//!
///////////////////////////////////////////////////////////////////////
template <class PolyhedronType,
	  class GraphicItem>
class T_Graphic_polyhedron: public GraphicItem, public PolyhedronType{
  
  //Types
  
public:

  //! \typedef Polyhedron_type
  //!
  //! \brief Model for a polyhedron
  typedef PolyhedronType                                 Polyhedron_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_polyhedron<PolyhedronType, GraphicItem>    Self;

  typedef typename GraphicItem::Painter_type       Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_polyhedron<PolyhedronType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_polyhedron<PolyhedronType, GraphicItem>():
  PolyhedronType(), GraphicItem(){}

  //! \fn T_Graphic_polyhedron<PolyhedronType, GraphicItem>(const PolyhedronType& p)
  //!
  //! \brief Constructor initializing with a polyhedron
  //!
  //! \param p A polyhedron
  T_Graphic_polyhedron<PolyhedronType, GraphicItem>(const PolyhedronType& p):
  PolyhedronType(p), GraphicItem(){}


  //! \fn T_Graphic_polyhedron<PolyhedronType, GraphicItem>(const PolyhedronType& p)
  //!
  //! \brief Constructor initializing with a polyhedron
  //!
  //! \param p A polyhedron
  T_Graphic_polyhedron<PolyhedronType, GraphicItem>(GraphicItem* scene,
					  const PolyhedronType& p):
  PolyhedronType(p), GraphicItem(scene){}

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
  //! \brief draw the polyhedron
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_polyhedron(*this);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};


#endif
