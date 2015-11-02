#ifndef _GRAPHIC_ITEM_WITH_INFO_H_
#define _GRAPHIC_ITEM_WITH_INFO_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_item_with_info.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <vector>

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_item_with_info
//!
//! \brief A virtual generic Graphic item to be drawn with attached info
//!
//! \tparam GraphicItem Base class for the item
//!
//! \tparam InfoType Data structure for the info
///////////////////////////////////////////////////////////////////////
template <class GraphicItem, class InfoType>
class T_Graphic_item_with_info: public GraphicItem{
  
  //Types

public:

  
  typedef GraphicItem                          Base;

  typedef InfoType                             Info;

  typedef T_Graphic_item_with_info<Base, Info> Self;

  typedef typename Base::Painter_type          Painter_type;

  typedef typename Base::Index_type            Index_type;

  typedef typename Base::Color_type            Color_type;

  typedef typename Base::Scene_vector          Scene_vector;

  typedef typename Base::Scene_vector_iterator Scene_vector_iterator;

  typedef typename Base::Scene_index           Scene_index;

  //Attributes

protected:

  Info   _info;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_item_with_info<Base, Info>()
  //!
  //! \brief Default constructor
  T_Graphic_item_with_info<Base, Info>(bool b = false):Base(b){}

  //! \fn T_Graphic_item_with_info<Base, Info>(Self* scene, bool b = false)
  //!
  //! \brief Default constructor
  T_Graphic_item_with_info<Base, Info>(Self* scene, bool b = false):
  Base(scene, b){}

  // //! \fn T_Graphic_item_with_info<Base, Info>(const Info& info, bool b = false)
  // //!
  // //! \brief Default constructor
  // T_Graphic_item_with_info<Base, Info>(const Info& info, bool b = false):
  // Base(b), _info(info){}

  // //! \fn T_Graphic_item_with_info<Base, Info>(Self* scene, const Info& info, bool b = false)
  // //!
  // //! \brief Default constructor
  // T_Graphic_item_with_info<Base, Info>(Self* scene, const Info& info, bool b = false):
  // Base(scene, b), _info(info){}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn const Info& get_info()const
  //!
  //! \brief Access to the info (const)
  const Info& get_info()const {return _info;}

  //! \fn Info& get_info()
  //!
  //! \brief Access to the info
  Info& get_info(){return _info;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public :

  //! \fn void set_info(const Info& info)
  //!
  //! \brief Access to the info
  void set_info(const Info& info){_info = info;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
