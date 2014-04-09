#ifndef _GRAPHIC_ITEM_WITH_NAME_H_
#define _GRAPHIC_ITEM_WITH_NAME_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_item_with_name.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <vector>

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_item_with_name
//!
//! \brief A virtual generic Graphic item to be drawn with attached name
//!
//! \tparam GraphicItem Base class for the item
//!
//! \tparam NameType Data structure for the name
///////////////////////////////////////////////////////////////////////
template <class GraphicItem, class NameType>
class T_Graphic_item_with_name: public GraphicItem{
  
  //Types

public:

  
  typedef GraphicItem                          Base;

  typedef NameType                             Name;

  typedef T_Graphic_item_with_name<Base, Name> Self;

  typedef typename Base::Painter_type          Painter_type;

  typedef typename Base::Index_type            Index_type;

  typedef typename Base::Color_type            Color_type;

  typedef typename Base::Scene_vector          Scene_vector;

  typedef typename Base::Scene_vector_iterator Scene_vector_iterator;

  typedef typename Base::Scene_index           Scene_index;

  //Attributes

protected:

  Name   _name;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_item_with_name<Base, Name>()
  //!
  //! \brief Default constructor
  T_Graphic_item_with_name<Base, Name>(bool b = false):Base(b){}

  //! \fn T_Graphic_item_with_name<Base, Name>(Self* scene, bool b = false)
  //!
  //! \brief Default constructor
  T_Graphic_item_with_name<Base, Name>(Self* scene, bool b = false):
  Base(scene, b){}

  // //! \fn T_Graphic_item_with_name<Base, Name>(const Name& name, bool b = false)
  // //!
  // //! \brief Default constructor
  // T_Graphic_item_with_name<Base, Name>(const Name& name, bool b = false):
  // Base(b), _name(name){}

  // //! \fn T_Graphic_item_with_name<Base, Name>(Self* scene, const Name& name, bool b = false)
  // //!
  // //! \brief Default constructor
  // T_Graphic_item_with_name<Base, Name>(Self* scene, const Name& name, bool b = false):
  // Base(scene, b), _name(name){}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn const Name& get_name()const
  //!
  //! \brief Access to the name (const)
  GLuint get_name()const {return (GLuint)_name;}

  //! \fn bool has_name()
  //!
  //! \brief Return true
  bool has_name()const{return true;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public :

  //! \fn void set_name(const Name& name)
  //!
  //! \brief Access to the name
  void set_name(const Name& name){_name = name;}
  
  void push_name()const{
    glPushName(get_name());
  }
  void pop_name()const{
    glPopName();
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
