#ifndef _GRAPHIC_SEGMENT_H_
#define _GRAPHIC_SEGMENT_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_segment.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_segment
//!
//! \brief A virtual generic Graphic segment to be drawn
//!
//! \tparam SegmentType Model for a segment
//!
//! \tparam TGraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class SegmentType,
	  class GraphicItem>
class T_Graphic_segment: public GraphicItem, public SegmentType{
  
  //Types
  
public:

  //! \typedef Segment_type
  //!
  //! \brief Model for a point
  typedef SegmentType                                   Segment_type;

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Grpahic item
  typedef GraphicItem                              Graphic_item;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_segment<SegmentType, GraphicItem> Self;

  typedef typename GraphicItem::Painter_type      Painter_type;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_segment<SegmentType, GraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_segment<SegmentType, GraphicItem>():
  SegmentType(), GraphicItem(){}

  //! \fn T_Graphic_segment<SegmentType, GraphicItem>(const SegmentType& p)
  //!
  //! \brief Constructor initializing with a segment
  //!
  //! \param S A segment
  T_Graphic_segment<SegmentType, GraphicItem>(const SegmentType& S):
  SegmentType(S), GraphicItem(){}

  //! \fn T_Graphic_segment<SegmentType, GraphicItem>(const SegmentType& p)
  //!
  //! \brief Constructor initializing with a segment
  //!
  //! \param S A segment
  template <class PointType>
  T_Graphic_segment<SegmentType, GraphicItem>(const PointType& p, 
					      const PointType& q):
  SegmentType(p,q), GraphicItem(){}



  //! \fn T_Graphic_segment<SegmentType, GraphicItem>(const SegmentType& p)
  //!
  //! \brief Constructor initializing with a segment
  //!
  //! \param p A segment
  T_Graphic_segment<SegmentType, GraphicItem>(GraphicItem* scene,
					      const SegmentType& S):
  SegmentType(S), GraphicItem(scene){}

  //! \fn T_Graphic_segment<SegmentType, GraphicItem>(const SegmentType& p)
  //!
  //! \brief Constructor initializing with a segment
  //!
  //! \param S A segment
  template <class PointType>
  T_Graphic_segment<SegmentType, GraphicItem>(GraphicItem* scene,
					      const PointType& p, 
					      const PointType& q):
  SegmentType(p,q), GraphicItem(scene){}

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
  //! \brief draw the segment
  //!
  //! \param painter The painter
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter);
    if(this->is_visible())
      painter.draw_segment(*this);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
