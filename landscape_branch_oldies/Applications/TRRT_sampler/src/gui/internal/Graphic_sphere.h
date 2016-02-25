#ifndef _GRAPHIC_SPHERE_H_
#define _GRAPHIC_SPHERE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_sphere.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_sphere
//!
//! \brief A virtual generic Graphic sphere to be drawn
//!
//! \tparam SphereType Model for a sphere
//!
//! \tparam PainterType Painter for primitive drawings
//!
//! \tparam TGraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class SphereType,
	  class GraphicItem>
class T_Graphic_sphere: public GraphicItem, public SphereType{
  
  //Types
  
public:

  //! \typedef Sphere_type
  //!
  //! \brief Model for a sphere
  typedef SphereType                                   Sphere_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_sphere<SphereType, GraphicItem> Self;

  typedef typename GraphicItem::Painter_type      Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_sphere<SphereType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_sphere<SphereType, GraphicItem>():
  SphereType(), GraphicItem(){}

  //! \fn T_Graphic_sphere<SphereType, GraphicItem>(const SphereType& p)
  //!
  //! \brief Constructor initializing with a sphere
  //!
  //! \param p A sphere
  T_Graphic_sphere<SphereType, GraphicItem>(const SphereType& p):
  SphereType(p), GraphicItem(){}


  //! \fn T_Graphic_sphere<SphereType, GraphicItem>(const SphereType& p)
  //!
  //! \brief Constructor initializing with a sphere
  //!
  //! \param p A sphere
  T_Graphic_sphere<SphereType, GraphicItem>(GraphicItem* scene,
					  const SphereType& p):
  SphereType(p), GraphicItem(scene){}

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
  //! \brief draw the sphere
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_sphere(SphereType(this->center(),
				     this->squared_radius() + 
				     this->get_supplemental_radius()*
				     this->get_supplemental_radius() +
				     2*CGAL::sqrt(this->squared_radius())*
				     this->get_supplemental_radius()));
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};


#endif
