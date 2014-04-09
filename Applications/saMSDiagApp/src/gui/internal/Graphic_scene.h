#ifndef _GRAPHIC_SCENE_H_
#define _GRAPHIC_SCENE_H_

///////////////////////////////////////////////////////////////////////
//! \file Graphic_scene.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <vector>

#include "Graphic_item_with_info.h"
#include "Graphic_item_with_name.h"

#include "Graphic_point.h"
#include "Graphic_segment.h"
#include "Graphic_triangle.h"
#include "Graphic_sphere.h"
#include "Graphic_ellipsoid.h"
#include "Graphic_quad.h"
#include "Graphic_cube.h"
#include "Graphic_polyhedron.h"

///////////////////////////////////////////////////////////////////////
//! \class T_Graphic_scene
//!
//! \brief A generic graphic scene
//!
//! \tparam GraphicItem Model for a Grpahic item
//!
///////////////////////////////////////////////////////////////////////
template <class GraphicItem>
class T_Graphic_scene : public GraphicItem{

  //Types

public:

  //! \typedef GraphicItem
  //!
  //! \brief Model for a Graphic item
  typedef GraphicItem                        Graphic_item;


  //! \typedef Self
  //!
  //! \brief The class itself
  typedef T_Graphic_scene<GraphicItem>  Self;

  typedef typename GraphicItem::Painter_type Painter_type;

  //Containers

public:

  typedef typename std::vector<GraphicItem*>      Graphic_item_vector;

  typedef typename Graphic_item_vector::iterator  Graphic_item_vector_iterator;


  //Attributes

protected:

  //The set of items of the scene
  Graphic_item_vector                 _items;

  double                              _points_size;

  double                              _lines_width;


  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn T_Graphic_scene<PainterType, TGraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_scene<GraphicItem>(bool is_item_colored = true): GraphicItem(is_item_colored), _points_size(1.), _lines_width(1.){this->_is_scene = true;}

  //! \fn T_Graphic_scene<PainterType, TGraphicItem>()
  //!
  //! \brief Default constructor
  T_Graphic_scene<GraphicItem>(GraphicItem* scene, bool is_item_colored = false):
  GraphicItem(scene, is_item_colored), _points_size(1.), _lines_width(1.){this->_is_scene = true;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public:

  const Graphic_item_vector& get_items()const{
    return _items;
  }

  Graphic_item_vector& get_items(){
    return _items;
  }

  unsigned get_number_of_items()const{
    return _items.size();
  }

  Graphic_item* get_ith_item(unsigned i){
    assert(i < _items.size());
    return _items[i];
  }

  const Graphic_item* get_ith_item(unsigned i)const{
    assert(i < _items.size());
    return _items[i];
  }

  Graphic_item* get_last_item(){
    assert(!_items.empty());
    return _items.back();
  }

  Graphic_item_vector_iterator
  find_item(GraphicItem* item){
    Graphic_item_vector_iterator it = _items.begin();
    while(it != _items.end())
      if(item == *it) return it;
      else it++;

    return _items.end();
  }

  double get_points_size()const{
    return _points_size;
  }
  double get_lines_width()const{
    return _lines_width;
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public:


  void set_points_size(double size){
    _points_size = size;
  }
  void set_lines_width(double w){
    _lines_width = w;
  }

  //! \fn  GraphicItem* add_item(GraphicObject* item)
  //!
  //! \brief add an object to the set of items
  //!
  //! \param item Object inherited from GraphicItem
  //!
  //! \tparam Object inherited from GraphicItem
  template <class GraphicObject>
  GraphicItem* add_item(GraphicObject* item){
    item->add_scene(this);
    _items.push_back(item);
    return _items.back();
  }


  //! \fn  GraphicItem* add_item(GraphicObject* item)
  //!
  //! \brief add an object to the set of items
  //!
  //! \param item Object inherited from GraphicItem
  //!
  //! \tparam Object inherited from GraphicItem
  template <class GraphicObject>
  GraphicItem* add_item_with_no_priority(GraphicObject* item){
    item->add_scene_with_no_priority(this);
    _items.push_back(item);
    return _items.back();
  }

  //! \fn  void remove_item(InputIterator it)
  //!
  //! \brief remove an item from the scene. If the item has no other scene, the item is deleted
  //!
  //! \param it iterator over the items
  //!
  //! \tparam InputIterator iterator over a set of items
  template <class InputIterator>
  void remove_item(InputIterator it){
    
    if(it == _items.end()) return;

    (*it)->remove_scene(this);

    Graphic_item* item = *it;
    _items.erase(it);

    if(!item->has_scene())
      delete *it;
    else
      item->set_priority_scene_as_current_scene();
       
    
  }
  //! \fn  void remove_last_item()
  //!
  //! \brief remove an item from the scene. If the item has no other scene, the item is deleted
  //!
  void remove_last_item(){
    
    if(_items.empty()) return;

    Graphic_item* item = _items.back();
    item->remove_scene(this);
    _items.pop_back();

    if(!item->has_scene())
      delete item;
    else{
      item->set_priority_scene_as_current_scene();
    }
  }

  //! \fn  void remove_items()
  //!
  //! \brief remove all items in the scene
  void remove_items(){
    while(!_items.empty())
      remove_item(_items.begin());
  }


  //! \fn  void clear()
  //!
  //! \brief clear the scene
  void clear(){
    remove_items();
  }

  //! \fn T_Graphic_point<PointType, PainterType>* add_point(const PointType& p)
  //!
  //! \brief add a point to the set of items
  //!
  //! \param p a point
  //!
  //! \tparam PointType A model of a point
  template <class PointType>
  T_Graphic_point<PointType, GraphicItem>* 
  add_point(const PointType& p){

    T_Graphic_point<PointType, GraphicItem>* 
      item = new T_Graphic_point<PointType, GraphicItem>(this, p);
    _items.push_back(item);
    return item;

  }

  //! \fn T_Graphic_point<PointType, T_Graphic_item_with_info<GraphicItem, Info> >* add_point(const PointType& p, const Info& info)
  //!
  //! \brief add a point to the set of items with an attached info
  //!
  //! \param p a point
  //!
  //! \param info The info
  //!
  //! \tparam PointType A model of a point
  //!
  //! \tparam Info A model of information
  template <class PointType, class Info>
  T_Graphic_point<PointType, T_Graphic_item_with_info<GraphicItem, Info> >* 
  add_point_with_info(const PointType& p, const Info& info){

    T_Graphic_point<PointType, T_Graphic_item_with_info<GraphicItem, Info> >* 
      item = new T_Graphic_point<PointType, T_Graphic_item_with_info<GraphicItem, Info> >((T_Graphic_item_with_info<GraphicItem, Info>*)this, p);
    item->set_info(info);
    _items.push_back(item);
    return item;

  }

  //! \fn T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* add_point(const PointType& p, const Info& info, const Name& name)
  //!
  //! \brief Same as previous but with an additional name
  //!
  //! \param name The name
  //!
  //! \tparam Name A model of name
  template <class PointType, class Info, class Name>
  T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
  add_point_with_info(const PointType& p, const Info& info, const Name& name){

    T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
      item = new  T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >((T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*)this, p);
    item->set_info(info);
    item->set_name(name);
    _items.push_back(item);
    return item;

  }

  //! \fn T_Graphic_segment<SegmentType, PainterType>* add_segment(const SegmentType& p)
  //!
  //! \brief add a segment to the set of items
  //!
  //! \param S a segment
  //!
  //! \tparam SegmentType A model of a segment
  template <class SegmentType>
  T_Graphic_segment<SegmentType, GraphicItem>* 
  add_segment(const SegmentType& S, const double& width = 1.){

    T_Graphic_segment<SegmentType, GraphicItem>* 
      item = new T_Graphic_segment<SegmentType, GraphicItem>(this, S);
    _items.push_back(item);
    return item;

  }

  //! \fn T_Graphic_segment<SegmentType, PainterType>* add_segment(const SegmentType& p)
  //!
  //! \brief add a segment to the set of items
  //!
  //! \param S a segment
  //!
  //! \tparam SegmentType A model of a segment
  template <class SegmentType, class Name>
  T_Graphic_segment<SegmentType, T_Graphic_item_with_name<GraphicItem, Name> >*
  add_segment_with_name(const SegmentType& S, const Name& name, 
			const double& width = 1.){

    T_Graphic_segment<SegmentType, T_Graphic_item_with_name<GraphicItem, Name> >* 
      item = new T_Graphic_segment<SegmentType, T_Graphic_item_with_name<GraphicItem, Name> >((T_Graphic_segment<SegmentType, T_Graphic_item_with_name<GraphicItem, Name> >*)this, S);

    item->set_name(name);
    _items.push_back(item);
    return item;

  }
  //! \fn T_Graphic_segment<SegmentType, PainterType>* add_segment(const SegmentType& p)
  //!
  //! \brief add a segment to the set of items
  //!
  //! \param p a segment
  //!
  //! \tparam SegmentType A model of a segment
  template <class SegmentType, class PointType>
  T_Graphic_segment<SegmentType, GraphicItem>* 
  add_segment(const PointType& p,
	      const PointType& q,
	      const double& width = 1.){

    T_Graphic_segment<SegmentType, GraphicItem>* 
      item = new T_Graphic_segment<SegmentType, GraphicItem>(this, p, q);
    _items.push_back(item);
    return item;

  }

  template <class SegmentType, class Info>
  T_Graphic_segment<SegmentType,T_Graphic_item_with_info<GraphicItem, Info> >* 
  add_segment_with_info(const SegmentType& S, const Info& info){

    T_Graphic_segment<SegmentType, T_Graphic_item_with_info<GraphicItem, Info> >* 
      item = new T_Graphic_segment<SegmentType, T_Graphic_item_with_info<GraphicItem, Info> >((T_Graphic_item_with_info<GraphicItem, Info>*)this, S);
    item->set_info(info);
    _items.push_back(item);
    return item;

  }


  //! \fn T_Graphic_triangle<TriangleType, PainterType>* add_triangle(const TriangleType& p)
  //!
  //! \brief add a triangle to the set of items
  //!
  //! \param S a triangle
  //!
  //! \tparam TriangleType A model of a triangle
  template <class TriangleType>
  T_Graphic_triangle<TriangleType, GraphicItem>* 
  add_triangle(const TriangleType& T){

    T_Graphic_triangle<TriangleType, GraphicItem>* 
      item = new T_Graphic_triangle<TriangleType, GraphicItem>(this, T);
    _items.push_back(item);
    return item;

  }
  template <class TriangleType, class Name>
  T_Graphic_triangle<TriangleType, T_Graphic_item_with_name<GraphicItem, Name> >* 
  add_triangle_with_name(const TriangleType& T, const Name& name){

    T_Graphic_triangle<TriangleType, T_Graphic_item_with_name<GraphicItem, Name> >* 
      item = new T_Graphic_triangle<TriangleType, T_Graphic_item_with_name<GraphicItem, Name> >((T_Graphic_triangle<TriangleType, T_Graphic_item_with_name<GraphicItem, Name> >*)this, T);

    item->set_name(name);
    _items.push_back(item);
    return item;

  }
  
  //! \fn T_Graphic_triangle<TriangleType, PainterType>* add_triangle(const TriangleType& p)
  //!
  //! \brief add a triangle to the set of items
  //!
  //! \param p a triangle
  //!
  //! \tparam TriangleType A model of a triangle
  template <class TriangleType, class PointType>
  T_Graphic_triangle<TriangleType, GraphicItem>* 
  add_triangle(const PointType& p,
	       const PointType& q,
	       const PointType& r){

    T_Graphic_triangle<TriangleType, GraphicItem>* 
      item = new T_Graphic_triangle<TriangleType, GraphicItem>(this, p, q, r);
    _items.push_back(item);
    return item;

  }

  //! \fn T_Graphic_sphere<SphereType, GraphicItem>* add_sphere(const SphereType& S)
  //!
  //! \brief add a sphere to the set of items
  //!
  //! \param S a sphere
  //!
  //! \tparam SphereType A model of a sphere
  template <class SphereType>
  T_Graphic_sphere<SphereType, GraphicItem>* 
  add_sphere(const SphereType& S){

    T_Graphic_sphere<SphereType, GraphicItem>* 
      item = new T_Graphic_sphere<SphereType, GraphicItem>(this, S);
    _items.push_back(item);
    return item;
  }

  //! \fn T_Graphic_sphere<SphereType, T_Graphic_item_with_info<GraphicItem, Info> >* add_sphere_with_info(const SphereType& S, const Info& info)
  //!
  //! \brief add a sphere to the set of items
  //!
  //! \param S a sphere
  //!
  //! \tparam SphereType A model of a sphere
  template <class SphereType, class Info>
  T_Graphic_sphere<SphereType, T_Graphic_item_with_info<GraphicItem, Info> >* 
  add_sphere_with_info(const SphereType& S, const Info& info){

    T_Graphic_sphere<SphereType, T_Graphic_item_with_info<GraphicItem, Info> >* 
      item = new T_Graphic_sphere<SphereType, T_Graphic_item_with_info<GraphicItem, Info> >((T_Graphic_item_with_info<GraphicItem, Info>*)this, S);
    item->set_info(info);
    _items.push_back(item);
    return item;
  }
  //! \fn T_Graphic_point<PointType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* add_point(const PointType& p, const Info& info, const Name& name)
  //!
  //! \brief Same as previous but with an additional name
  //!
  //! \param name The name
  //!
  //! \tparam Name A model of name
  template <class SphereType, class Info, class Name>
  T_Graphic_sphere<SphereType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
  add_sphere_with_info(const SphereType& p, const Info& info, const Name& name){

    T_Graphic_sphere<SphereType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
      item = new  T_Graphic_sphere<SphereType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >((T_Graphic_sphere<SphereType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*)this, p);
    item->set_info(info);
    item->set_name(name);
    _items.push_back(item);
    return item;

  }

  template <class EllipsoidType>
  T_Graphic_ellipsoid<EllipsoidType, GraphicItem>* 
  add_ellipsoid(const EllipsoidType& E){

    T_Graphic_ellipsoid<EllipsoidType, GraphicItem>* 
      item = new T_Graphic_ellipsoid<EllipsoidType, GraphicItem>(this, E);
    _items.push_back(item);
    return item;
  }

  template <class QuadType>
  T_Graphic_quad<QuadType, GraphicItem>* 
  add_quad(const QuadType& S){

    T_Graphic_quad<QuadType, GraphicItem>* 
      item = new T_Graphic_quad<QuadType, GraphicItem>(this, S);
    _items.push_back(item);
    return item;
  }

  template <class QuadType, class Info, class Name>
  T_Graphic_quad<QuadType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
  add_quad_with_info(const QuadType& p, const Info& info, const Name& name){

    T_Graphic_quad<QuadType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
      item = new  T_Graphic_quad<QuadType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >((T_Graphic_quad<QuadType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*)this, p);
    item->set_info(info);
    item->set_name(name);
    _items.push_back(item);
    return item;

  }


  template <class CubeType>
  T_Graphic_cube<CubeType, GraphicItem>* 
  add_cube(const CubeType& S){

    T_Graphic_cube<CubeType, GraphicItem>* 
      item = new T_Graphic_cube<CubeType, GraphicItem>(this, S);
    _items.push_back(item);
    return item;
  }

  template <class CubeType, class Info, class Name>
  T_Graphic_cube<CubeType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
  add_cube_with_info(const CubeType& p, const Info& info, const Name& name){

    T_Graphic_cube<CubeType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
      item = new  T_Graphic_cube<CubeType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >((T_Graphic_cube<CubeType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*)this, p);
    item->set_info(info);
    item->set_name(name);
    _items.push_back(item);
    return item;

  }


  template <class PolyhedronType>
  T_Graphic_polyhedron<PolyhedronType, GraphicItem>* 
  add_polyhedron(const PolyhedronType& S){

    T_Graphic_polyhedron<PolyhedronType, GraphicItem>* 
      item = new T_Graphic_polyhedron<PolyhedronType, GraphicItem>(this, S);
    _items.push_back(item);
    return item;
  }

  template <class PolyhedronType, class Info, class Name>
  T_Graphic_polyhedron<PolyhedronType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*
  add_polyhedron_with_info(const PolyhedronType& p, const Info& info, const Name& name){

    T_Graphic_polyhedron<PolyhedronType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >* 
      item = new  T_Graphic_polyhedron<PolyhedronType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >((T_Graphic_polyhedron<PolyhedronType, T_Graphic_item_with_info<T_Graphic_item_with_name<GraphicItem, Name>, Info> >*)this, p);
    item->set_info(info);
    item->set_name(name);
    _items.push_back(item);
    return item;

  }


  //! \fn  GraphicScene* add_sub_scene(bool is_colored)
  //!
  //! \brief add an empty sub-scene
  Self* add_sub_scene(bool is_colored = false){
    Self* item = new Self(this, is_colored);
    _items.push_back(item);
    return item;
  }

  //! \fn  void add_sub_scene(GraphicSubScene& scene)
  //!
  //! \brief add an sub-scene to the current scene
  //!
  //! \param scene The sub-scene
  //!
  //! \tparam GraphicSubScene A model of a GraphicScene
  template <class GraphicSubScene>
  void add_sub_scene(GraphicSubScene& scene){
    _items.push_back(&scene);
  }

  template <class GraphicSubScene>
    void add_sub_scene(GraphicSubScene* scene){
    _items.push_back(scene);
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////


  ///////////////////////////////////////
  //! \name Overloaded methods
  //! @{
  ///////////////////////////////////////

public:

  //! \fn void draw()
  //!
  //! \brief draw the scene
  void draw(Painter_type& painter)const{
    GraphicItem::draw(painter); 
    if(this->is_visible()){
      painter.set_point_size(get_points_size());
      painter.set_line_width(get_lines_width());
      draw_items(_items.begin(), _items.end(), painter);
      painter.set_point_size(get_points_size());
      painter.set_line_width(get_lines_width());
    }
  } 
  
  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Methods
  //! @{
  ///////////////////////////////////////

public:

  //! \fn void draw_item(const GraphicItem& item, PainterType& painter)const
  //!
  //! \brief draw the item iff the scene is the current scene of the item and the item is visible
  //!
  //! \param item
  template <class Item>
  void draw_item(const Item* item,
		 Painter_type& painter)const{
    if(item->get_current_scene() != NULL)
      if(item->get_current_scene()->get_index() == this->get_index()){
	item->push_name();
	item->draw(painter);
	item->pop_name();
      }
        
  }

  //! \fn void draw_items(InputIterator begin, InputIterator end, PainterType& painter)const
  //!
  //! \brief draw all items in the range [begin, end)
  //!
  //! \param begin
  //!
  //! \param end
  //!
  //! \tparam InputIterator
  template <class InputIterator>
  void draw_items(InputIterator begin, InputIterator end,
		  Painter_type& painter)const{
    for(InputIterator it = begin; it != end; it++)
      if(*it != NULL){
	draw_item(*it, painter);
      }
      
      

  }
  
  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};

#endif
