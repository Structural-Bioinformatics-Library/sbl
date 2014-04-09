#ifndef _GRAPHIC_PRIORITY_SCENE_HPP_
#define _GRAPHIC_PRIORITY_SCENE_HPP_


template <class _GraphicSceneBase>
class T_Graphic_priority_scene : public _GraphicSceneBase{

  //Types

public:

  typedef _GraphicSceneBase                           GraphicSceneBase;

  typedef T_Graphic_priority_scene<GraphicSceneBase>  Self;
  
  typedef GraphicSceneBase                            Base;  

  //Constructors

public:

  T_Graphic_priority_scene(bool is_item_colored = true):
    Base(is_item_colored)
  {
  }

  T_Graphic_priority_scene(Base* scene, bool is_item_colored = true):
    Base(scene, is_item_colored)
  {
  }

  //Modifiers

public:

  void set_priority(void)
  {
    for(unsigned i = 0; i < this->get_number_of_items(); i++)
      {
	assert(!this->is_visible() || this->get_ith_item(i)->get_priority_scene() >= 0);
	this->get_ith_item(i)->set_priority_scene_as_current_scene();
	if(this->get_ith_item(i)->is_scene())
	  ((Self*)this->get_ith_item(i))->set_priority();
      }
  }

  void set_visible(bool b)
  {
    Base::set_visible(b);
    this->set_priority();    
  }

};

#endif
