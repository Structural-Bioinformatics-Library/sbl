#ifndef _GRAPHIC_CUBE_H_
#define _GRAPHIC_CUBE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_cube.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_cube
//!
//! \brief A virtual generic Graphic cube to be drawn
//!
//! \tparam CubeType Model for a cube
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Graphic item
//!
///////////////////////////////////////////////////////////////////////
template <class CubeType,
	  class GraphicItem>
class T_Graphic_cube: public GraphicItem, public CubeType{
  
  //Types
  
public:

  //! \typedef Cube_type
  //!
  //! \brief Model for a sphere
  typedef CubeType                                 Cube_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_cube<CubeType, GraphicItem>    Self;

  typedef typename GraphicItem::Painter_type       Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_cube<SphereType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_cube<CubeType, GraphicItem>():
  CubeType(), GraphicItem(){}

  //! \fn T_Graphic_cube<CubeType, GraphicItem>(const CubeType& p)
  //!
  //! \brief Constructor initializing with a sphere
  //!
  //! \param p A cube
  T_Graphic_cube<CubeType, GraphicItem>(const CubeType& p):
  CubeType(p), GraphicItem(){}


  //! \fn T_Graphic_sphere<SphereType, GraphicItem>(const CubeType& p)
  //!
  //! \brief Constructor initializing with a cube
  //!
  //! \param p A cube
  T_Graphic_cube<CubeType, GraphicItem>(GraphicItem* scene,
					  const CubeType& p):
  CubeType(p), GraphicItem(scene){}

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
  //! \brief draw the cube
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_six_face_polyhedron(this->vertex(0),
				       this->vertex(1),
				       this->vertex(2),
				       this->vertex(3),
				       this->vertex(4),
				       this->vertex(5),
				       this->vertex(6),
				       this->vertex(7));
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};


#endif
