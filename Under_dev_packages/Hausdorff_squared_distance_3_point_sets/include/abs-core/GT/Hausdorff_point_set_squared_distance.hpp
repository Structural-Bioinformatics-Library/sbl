#ifndef _GT_HAUSDORFF_POINT_SET_SQUARED_DISTANCE_HPP_
#define _GT_HAUSDORFF_POINT_SET_SQUARED_DISTANCE_HPP_

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

namespace GT
{

  //List of classes
  template <class DelaunayTriangulation> struct T_Signed_Hausdorff_point_set_squared_distance;
  template <class DelaunayTriangulation> struct T_Hausdorff_point_set_squared_distance;

  
  template <class _DelaunayTriangulation> 
  struct T_Signed_Hausdorff_point_set_squared_distance
  {

    //Public types

  public:

    typedef _DelaunayTriangulation                          DelaunayTriangulation;

    typedef T_Signed_Hausdorff_point_set_squared_distance
    <DelaunayTriangulation>                                 Self;

    typedef typename DelaunayTriangulation::
    Geom_traits                                             Geom_traits;

    typedef typename Geom_traits::FT                        FT;

    typedef typename DelaunayTriangulation::
    Vertex_handle                                           Vertex_handle;

    //Functors

  public:

    template <class Point>
    FT operator()(const Point& p, const Point& q)const;

    template <class Point>
    FT operator()(const Point& p, const DelaunayTriangulation& T,
		  Point& q)const;

    template <class Point, class InputIterator>
    FT operator()(const Point& p, 
		  InputIterator begin, InputIterator end, 
		  Point& q)const;

    template <class InputIterator, class Point>
    FT operator()(InputIterator begin, InputIterator end, 
		  const DelaunayTriangulation& T,
		  Point& p, Point& q)const;

    template <class InputIterator1, class InputIterator2, class Point>
    FT operator()(InputIterator1 begin_1, InputIterator1 end_1, 
		  InputIterator2 begin_2, InputIterator2 end_2,
		  Point& p, Point& q)const;

    template <class Point>
    FT operator()(const Point& p, const DelaunayTriangulation& T)const;

    template <class Point, class InputIterator>
    FT operator()(const Point& p, 
		  InputIterator begin, InputIterator end)const;

    template <class InputIterator>
    FT operator()(InputIterator begin, InputIterator end, 
		  const DelaunayTriangulation& T)const;

    template <class InputIterator1, class InputIterator2>
    FT operator()(InputIterator1 begin_1, InputIterator1 end_1, 
		  InputIterator2 begin_2, InputIterator2 end_2)const;

  };//end struct T_Signed_Hausdorff_point_set_squared_distance

  template <class _DelaunayTriangulation> 
  struct T_Hausdorff_point_set_squared_distance
  {

    //Public types

  public:

    typedef _DelaunayTriangulation                          DelaunayTriangulation;

    typedef T_Hausdorff_point_set_squared_distance
    <DelaunayTriangulation>                                 Self;

    typedef T_Signed_Hausdorff_point_set_squared_distance
    <DelaunayTriangulation>                                 Signed_Hausdorff_point_set_squared_distance;

    typedef typename DelaunayTriangulation::Geom_traits     Geom_traits;

    typedef typename Geom_traits::FT                        FT;

    //Functors

  public:

    template <class InputIterator1, class InputIterator2, class Point>
    FT operator()(InputIterator1 begin_1, InputIterator1 end_1, 
		  InputIterator2 begin_2, InputIterator2 end_2,
		  Point& p, Point& q)const;

    template <class InputIterator1, class InputIterator2>
    FT operator()(InputIterator1 begin_1, InputIterator1 end_1, 
		  InputIterator2 begin_2, InputIterator2 end_2)const;

  };//end struct T_Hausdorff_point_set_squared_distance

  //Implementation

  template <class DelaunayTriangulation> 
  template <class Point> 
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(const Point& p, const Point& q)const
  {
    assert(p.dimension() == q.dimension());
    return (p - q).squared_length();
  }

  template <class DelaunayTriangulation> 
  template <class Point> 
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(const Point& p, const DelaunayTriangulation& T,
	     Point& q)const
  {
    assert(T.number_of_vertices() > 0);
    Vertex_handle vh = T.nearest_vertex(p);
  
    q = vh->point();
    return (*this)(p, vh->point());
  }

  template <class DelaunayTriangulation> 
  template <class Point, class InputIterator>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(const Point& p, 
	     InputIterator begin, InputIterator end,
	     Point& q)const
  {
    DelaunayTriangulation T(begin, end);
    return (*this)(p, T, q);
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator, class Point>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator begin, InputIterator end, 
	     const DelaunayTriangulation& T,
	     Point& p, Point& q)const
  {
    FT max = 0;
    InputIterator res = begin;
    for(InputIterator it = begin; it != end; it++)
      {
	FT val = (*this)(*it, T, q);
	if(val > max)
	  {
	    max = val;
	    res = it;
	  }
      }

    p = *res;
    return max;
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator1, class InputIterator2, class Point>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator1 begin_1, InputIterator1 end_1, 
	     InputIterator2 begin_2, InputIterator2 end_2,
	     Point& p, Point& q)const
  {
    DelaunayTriangulation T(begin_2, end_2);
    return (*this)(begin_1, end_1, T, p, q);
  }


  template <class DelaunayTriangulation> 
  template <class Point> 
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(const Point& p, const DelaunayTriangulation& T)const
  {
    assert(T.number_of_vertices() > 0);
    Vertex_handle vh = T.nearest_vertex(p);
    return (*this)(p, vh->point());
  }

  template <class DelaunayTriangulation> 
  template <class Point, class InputIterator>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(const Point& p, 
	     InputIterator begin, InputIterator end)const
  {
    DelaunayTriangulation T(begin, end);
    return (*this)(p, T);
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator begin, InputIterator end, 
	     const DelaunayTriangulation& T)const
  {
    FT max = 0;
    for(InputIterator it = begin; it != end; it++)
      {
	FT val = (*this)(*it, T);
	if(val > max)
	  max = val;
      }
    return max;
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator1, class InputIterator2>
  typename T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Signed_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator1 begin_1, InputIterator1 end_1, 
	     InputIterator2 begin_2, InputIterator2 end_2)const
  {
    assert(std::distance(begin_2, end_2) > 1);
    DelaunayTriangulation T(begin_2, end_2);
    return (*this)(begin_1, end_1, T);
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator1, class InputIterator2, class Point>
  typename T_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator1 begin_1, InputIterator1 end_1, 
	     InputIterator2 begin_2, InputIterator2 end_2,
	     Point& p, Point& q)const
  {
    Point p_1, q_1, p_2, q_2;
    FT d_1 = Signed_Hausdorff_point_set_squared_distance()(begin_1, end_1, begin_2, end_2, p_1, q_1);
    FT d_2 = Signed_Hausdorff_point_set_squared_distance()(begin_2, end_2, begin_1, end_1, p_2, q_2);
    if(d_1 > d_2)
      {
	p = p_1;
	q = q_1;
	return d_1;
      }
    else
      {
	p = p_2;
	q = q_2;
	return d_2;
      }
  }

  template <class DelaunayTriangulation> 
  template <class InputIterator1, class InputIterator2>
  typename T_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::FT 
  T_Hausdorff_point_set_squared_distance<DelaunayTriangulation>::
  operator()(InputIterator1 begin_1, InputIterator1 end_1, 
	     InputIterator2 begin_2, InputIterator2 end_2)const
  {
    return std::max(Signed_Hausdorff_point_set_squared_distance()(begin_1, end_1, begin_2, end_2),
		    Signed_Hausdorff_point_set_squared_distance()(begin_2, end_2, begin_1, end_1));
  }

}//end namespace GT

#endif
