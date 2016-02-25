#ifndef _GRAPHIC_ITEM_H_
#define _GRAPHIC_ITEM_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_item.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <vector>

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_item
//!
//! \brief A virtual generic Graphic item to be drawn
///////////////////////////////////////////////////////////////////////
template <class PainterType>
class T_Graphic_item{
  
  //Types

public:

  //! \typedef Painter_type
  //!
  //! \brief 
  typedef PainterType        Painter_type;

  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_item<Painter_type>   Self;

  //! \typedef Index_type
  //!
  //! \brief Index of the item
  typedef int                            Index_type;

  //! \typedef Color_type
  //!
  //! \brief Color in RGB convention
  typedef std::vector<double>               Color_type;

  //! \typedef Scene_vector
  //!
  //! \brief
  typedef std::vector<Self*>                Scene_vector;

  //! \typedef Scene_vector_iterator
  //!
  //! \brief
  typedef typename Scene_vector::iterator   Scene_vector_iterator;

  //! \typedef Scene_index
  //!
  //! \brief
  typedef int                               Scene_index;

  //Attributes

protected:

  //the item is visible or not ?
  bool    _is_visible;

  //the item is colored by the current scene or by himself ?
  bool    _is_item_colored;

  //the item is a scene ?
  bool    _is_scene;

  //Color of the item in RGB
  Color_type _color;
  
  //The current scene of the item
  Self*     _current_scene;
  
  //list of scenes attached to the item
  Scene_vector _scenes;
  
  //index of the current scene. -1 if there is no attached scene
  Scene_index*  _scene_index;
  
  //total number of items
  static Index_type _count;
  
  //index of the item
  Index_type _index;
  
  //supplemental radius: usefull for growing spheres 
  double _supp_radius;
  
  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////
  
public :
  
  //! \fn T_Graphic_item()
  //!
  //! \brief Default constructor
  T_Graphic_item<PainterType>(bool b = false):
    _is_visible(true), _is_scene(false), _color(4, 0.), _index(++_count), _scene_index(NULL), _current_scene(NULL), _is_item_colored(b), _supp_radius(0){}
  
  //! \fn T_Graphic_item()
  //!
  //! \brief Default constructor
  T_Graphic_item<PainterType>(Self* scene, bool b = false):
    _is_visible(true), _is_scene(false), 
    _color(4, 0.), _index(++_count), 
    _scene_index(NULL), _is_item_colored(b),_current_scene(scene), _supp_radius(0){
    _scenes.push_back(scene);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn bool is_visible()const
  //!
  //! \brief Return true iff the item is visible in its scene
  bool is_visible()const{

    if(!_is_visible || !has_scene())
      return _is_visible;

    const Self* current_scene =  get_current_scene();

    return current_scene != NULL && current_scene->is_visible();
  }


  //! \fn bool is_item_colored()const
  //!
  //! \brief 
  bool is_item_colored()const{return _is_item_colored;}

  //! \fn bool is_scene()const
  //!
  //! \brief Return true iff the item is a scene
  bool is_scene()const{return _is_scene;}



  //! \fn bool has_scene()const
  //!
  //! \brief return true iff the i tem is attached to a scene
  bool has_scene()const{return _scenes.size() > 0;}

  //! \fn const Color_type& get_color()const
  //!
  //! \brief Return the color of the item
  const Color_type& get_color()const{
    if(is_item_colored())
      return _color;
    else
      return get_current_scene()->get_color();
  }

  //! \fn const double& get_red()const
  //!
  //! \brief Return the red component of the item
  const double& get_red()const{
    return get_color()[0];
  }

  //! \fn const double& get_green()const
  //!
  //! \brief Return the green component of the item
  const double& get_green()const{
    return get_color()[1];
  }

  //! \fn const double& get_blue()const
  //!
  //! \brief Return the blue component of the item
  const double& get_blue()const{
    return get_color()[2];
  }

  //! \fn const double& get_alpha()const
  //!
  //! \brief Return the transparency parameter of the item
  const double& get_alpha()const{
    return get_color()[3];
  }

  //! \fn Index_type get_index()const
  //!
  //! \brief Return the item index
  Index_type get_index()const{
    return _index;
  }
  //! \fn const Self* get_current_scene()const
  //!
  //! \brief Access to the current scene
  unsigned get_number_of_scenes()const{
    return _scenes.size();
  }

  //! \fn const Self* get_current_scene()const
  //!
  //! \brief Access to the current scene
  const Self* get_current_scene()const{
    return _current_scene;
  }

  //! \fn Self* get_current_scene()
  //!
  //! \brief Access to the current scene
  Self* get_current_scene(){
    return _current_scene;
  }

  //! \fn const int get_priority_scene()const
  //!
  //! \brief Access to the number of the priority scene
  //!
  //! Assuming that attached scenes are sorted by ascending order of
  //! priority, this returns the number of the top visible scene. If there is no
  //! visible scene, return -1. Be carefull !! The
  //! priority scene is not the current scene !!
  int get_priority_scene()const{
    int i = get_number_of_scenes() - 1;
    while(i >= 0)
      if(_scenes[i]->is_visible())
	return i;
      else
	i--;

    return i;
  }
  //! \fn const Self* get_ith_scene(unsigned i)const
  //!
  //! \brief Access to the scene number i (const)
  const Self* get_ith_scene(unsigned i)const{
    return _scenes[i];
  }
  //! \fn Self* get_ith_scene(unsigned i)
  //!
  //! \brief Access to the scene number i
  Self* get_ith_scene(unsigned i){
    return _scenes[i];
  }
  //! \fn int get_num_scene(const Self* S)const
  //!
  //! \brief Access to the number of S for the item. If the item is not attached to S, return -1
  int get_num_scene(const Self* S)const{
    int i = get_number_of_scenes() - 1;
    while(i >= 0)
      if(_scenes[i]->get_index() == S->get_index())
	return i;
      else
	i--;
    
    return i;
  }

  //! \fn double get_supplemental_radius()
  //!
  //! \brief Access to the supplemental radius
  double get_supplemental_radius()const{
    return _supp_radius;
  }
  
  virtual GLuint get_name()const{return -1;}
  virtual void push_name()const{}
  virtual void pop_name()const{}
  virtual bool has_name()const{return false;}
  

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public :


  //! \fn void set_supplemental_radius(double d)
  //!
  //! \brief set a supplemental radius for all items
  void set_supplemental_radius(double d){
    _supp_radius = d;
  }

  //! \fn void set_visible(bool b)
  //!
  //! \brief Set the visibility of the item in the scene
  void set_visible(bool b){_is_visible = b;}


  //! \fn void set_item_colored(bool b)
  //!
  //! \brief 
  void set_item_colored(bool b){_is_item_colored = b;}

  //! \fn void set_color(const Color_type& color)
  //!
  //! \brief Set the color of the item
  //!
  //! \param color
  void set_color(const Color_type& color){
    _color[0] = color[0];
    _color[1] = color[1];
    _color[2] = color[2];
    _color[3] = color[3];
  }

  //! \fn void set_color(const double& r, const double& g, const double& b)
  //!
  //! \brief Set the color of the item
  //!
  //! \param r 
  //!
  //! \param g
  //!
  //! \param b 
  void set_color(const double& r, 
		 const double& g,
		 const double& b,
		 const double& alpha = 1.){
    _color[0] = r;
    _color[1] = g;
    _color[2] = b;
    _color[3] = alpha;
  }


  //! \fn Self* set_current_scene(unsigned i)
  //!
  //! \brief set the current scene of the item
  Self* set_current_scene(Self* scene){
    assert(scene != NULL);
    _current_scene = scene;
    return get_current_scene();
  }

  //! \fn Self* set_priority_scene_as_current_scene()
  //!
  //! \brief set the current scene of the item to the priority scene. If there is no one, do nothing.
  Self* set_priority_scene_as_current_scene(){
    int i = get_priority_scene();
    if(i < 0) return NULL;
    Self* S = get_ith_scene(i);
    return set_current_scene(S);
  }

  //! \fn int add_scene(Self* scene)
  //!
  //! \brief Attach the scene to the item
  int add_scene(Self* scene){
    _scenes.push_back(scene);
    return (_scenes.size() - 1);
  }
  //! \fn int add_scene(Self* scene)
  //!
  //! \brief Attach the scene to the item
  int add_scene_with_no_priority(Self* scene){
    _scenes.insert(_scenes.begin(), scene);
    return (_scenes.size() - 1);
  }

  //! \fn void remove_scene(int i)
  //!
  //! \brief Remove the ith scene of the item
  void remove_scene(int i){
    Scene_vector_iterator it = _scenes.begin();
    it += i;
    if(_scenes[i]->get_index() == _current_scene->get_index())
      _current_scene = NULL;
    _scenes.erase(it);
    
  }

  //! \fn void remove_scene(Self* scene)
  //!
  //! \brief Remove the scene of the item
  void remove_scene(Self* scene){

    if(_current_scene != NULL &&
       scene->get_index() == _current_scene->get_index())
      _current_scene = NULL;

    Scene_vector_iterator it = _scenes.begin();
    while(it != _scenes.end())
      if((*it)->get_index() == scene->get_index()){
	_scenes.erase(it);
	return;
      }
      else{
	it++;
      }

  }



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
  //! \brief To be overloaded: use a painter to draw the item
  //!
  //! \param painter The painter
  virtual void draw(PainterType& painter)const{
    if(is_visible())
      painter.set_color(get_red(),
			get_green(),
			get_blue(),
			get_alpha());
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

//   ///////////////////////////////////////
//   //! \name Order on items
//   //! @{
//   ///////////////////////////////////////

// public:

//   friend bool operator<(const Self& i_1, const Self& i_2){
//     return i_1.get_index() < i_2.get_index();
//   }
//   friend bool operator>=(const Self& i_1, const Self& i_2){
//     return !(i_1.get_index() < i_2.get_index());
//   }
//   friend bool operator>(const Self& i_1, const Self& i_2){
//     return i_2.get_index() < i_1.get_index();
//   }
//   friend bool operator<=(const Self& i_1, const Self& i_2){
//     return !(i_2.get_index() < i_1.get_index());
//   }
//   friend bool operator==(const Self& i_1, const Self& i_2){
//     return !(i_1.get_index() < i_2.get_index()) &&
//       !(i_2.get_index() < i_1.get_index());
//   }
//   friend bool operator!=(const Self& i_1, const Self& i_2){
//     return (i_1.get_index() < i_2.get_index()) ||
//       (i_2.get_index() < i_1.get_index());
//   }

//   ////////////////////////////////////////
//   //! @}
//   ////////////////////////////////////////

};

template <class PainterType>
typename T_Graphic_item<PainterType>::Index_type
T_Graphic_item<PainterType>::_count = 0;


#endif
