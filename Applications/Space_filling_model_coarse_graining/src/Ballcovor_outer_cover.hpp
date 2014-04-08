#ifndef _BALLCOVOR_OUTER_COVER_HPP_
#define _BALLCOVOR_OUTER_COVER_HPP_

//! \file Ballcovor_outer_cover.hpp
//!

#define CGAL_MESH_3_VERBOSE

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_QUEUE_
#define _STL_QUEUE_
#include <queue>
#endif

#ifndef _CGAL_SQUARED_DISTANCE_3_H_
#define _CGAL_SQUARED_DISTANCE_3_H_
#include <CGAL/squared_distance_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_DATA_STRUCTURE_3_H_
#define _CGAL_TRIANGULATION_DATA_STRUCTURE_3_H_
#include <CGAL/Triangulation_data_structure_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

#ifndef _CGAL_DELAUNAY_TRIANGULATION_3_H_
#define _CGAL_DELAUNAY_TRIANGULATION_3_H_
#include <CGAL/Delaunay_triangulation_3.h>
#endif   

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif   

//List of classes
template <class AlphaComplex3>    class T_Ballcovor_outer_cover;   

  /**
   */
  template<class _AlphaComplex3>
  class T_Ballcovor_outer_cover
  {

    //! \name Public Types
    //! @{
      
  public:

    typedef _AlphaComplex3                                  AlphaComplex3;

    typedef typename AlphaComplex3::Geom_traits::Kernel     GeometricKernel;

    //! \brief The class itself.
    typedef T_Ballcovor_outer_cover<GeometricKernel>        Self;

    typedef typename GeometricKernel::FT                    FT;

    typedef typename GeometricKernel::Sphere_3              Sphere_3;

    typedef typename GeometricKernel::Point_3               Point_3;

    typedef typename CGAL::Weighted_point<Point_3, FT>      Weighted_point;

    struct Larger_distance_priority
    {
      const Sphere_3* m_S;

      Larger_distance_priority(const Sphere_3* S):m_S(S){}

      bool operator()(Point_3& p, Point_3& q)const
      {
	return
	  CGAL::squared_distance(p, this->m_S->center()) <
	CGAL::squared_distance(q, this->m_S->center());
      }
    };

    typedef typename std::priority_queue<Point_3, std::vector<Point_3>,
					 Larger_distance_priority> Point_priority_queue;
    struct Info
    {
      Sphere_3             m_S;
      Point_priority_queue* m_pq;
      FT                   m_volume;
      FT                   m_original_radius;

      Info(void):m_pq(NULL), m_volume(0){}
      ~Info(void)
      {
	if(this->m_pq != NULL)
	  delete this->m_pq;
      }

      const Sphere_3& get_sphere(void)const{return this->m_S;}
      void set_sphere(const Sphere_3& S)
      {
	this->m_S = S; 
	if(this->m_pq != NULL)
	  delete this->m_pq;
	this->m_pq = new Point_priority_queue(&this->m_S);
        this->m_original_radius = S.squared_radius();
      }
      void push_point(const Point_3& p){this->m_pq->push(p);}
      const Point_3& top_point(void)const{return this->m_pq->top();}
      void pop_point(void){this->m_pq->pop();}
      bool has_no_point(void)const{return this->m_pq->empty();}
      void expand_sphere(void)
      {
	if(!this->has_no_point())
	  this->m_S = Sphere_3(this->m_S.center(),
			       CGAL::squared_distance(this->m_S.center(),
						      this->top_point()));
        else
          this->m_S = Sphere_3(this->m_S.center(), this->m_original_radius);
      }
      const FT& get_volume(void)const{return this->m_volume;}
      void set_volume(const FT& volume){this->m_volume = volume;}
    };
    
    typedef CGAL::Triangulation_vertex_base_with_info_3
    <Info, GeometricKernel>                                 Vb;
  
    typedef CGAL::Triangulation_data_structure_3<Vb>        Tds;
  
    typedef CGAL::Delaunay_triangulation_3<GeometricKernel, 
					   Tds>             Triangulation;

    //typedef typename Triangulation::Vertex_handle           Vertex_handle;
    typedef Info*                                           Vertex_handle;

    typedef typename Triangulation::Finite_vertices_iterator Finite_vertices_iterator;

    typedef typename std::vector<Vertex_handle>::iterator    Vertex_iterator;
    struct Lower_increment_priority
    {

      bool operator()(Vertex_handle u, Vertex_handle v)const
      {
	return v->get_volume() < u->get_volume();
      }
    };
    struct Larger_increment_priority
    {

      bool operator()(Vertex_handle u, Vertex_handle v)const
      {
        return v->get_volume() > u->get_volume();
      }
    };

    typedef std::priority_queue<Vertex_handle, std::vector<Vertex_handle>,
				Lower_increment_priority>       Volume_priority_queue;

    typedef std::priority_queue<Vertex_handle, std::vector<Vertex_handle>,
                                Larger_increment_priority>       Inverse_volume_priority_queue;

    typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> > AK;

    typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> > , AK> SK;

    typedef SBL::GT::T_Union_of_balls_volume_3<AlphaComplex3, SK>     Volume_of_restricted_balls;

    //! @}
    //! \name Constructors
    //! @{

  public:

    inline T_Ballcovor_outer_cover(void);

    //! @}
    //! \name Functor
    //! @{

  public:

    template <class SphereIterator, class PointIterator, class OutputIterator>
    inline  OutputIterator operator()(SphereIterator begin_spheres, SphereIterator end_spheres, 
				      PointIterator begin_points, PointIterator end_points, 
				      OutputIterator out)const;

  private:

    FT get_distance(const Point_3& p, Vertex_handle u)const;

    FT get_additive_distance(const Point_3& p, Vertex_handle u)const;

    template <class InputIterator>
    FT get_volume(InputIterator begin, InputIterator end)const;

    template <class PriorityQueue>
    FT sort_vertices_with_volume_increment(std::vector<Vertex_handle>& vertices,
					   PriorityQueue& pq)const;

    template <class InputIterator>
    bool is_top_already_covered(Vertex_handle v, InputIterator begin, InputIterator end)const;

    template <class InputIterator>
    Vertex_handle get_nearest_vertex(const Point_3& p, InputIterator begin, InputIterator end)const;

    template <class InputIterator, class VertexContainer>
    void attribute_points(InputIterator begin, InputIterator end, VertexContainer& vertices)const;

    template <class PointIterator, class VertexIterator>
    bool attribute_point(PointIterator begin_points, PointIterator end_points, 
			 VertexIterator begin_vertices, VertexIterator end_vertices, 
			 Vertex_handle& u, Point_3& p)const;

    //! @}

  };//end class T_Ballcovor_outer_cover

    //Implementation

  template<class GeometricKernel>
  T_Ballcovor_outer_cover<GeometricKernel>::
  T_Ballcovor_outer_cover(void)
  {
  }

  template<class GeometricKernel>
  template <class SphereIterator, class PointIterator, class OutputIterator>
  OutputIterator
  T_Ballcovor_outer_cover<GeometricKernel>::operator()
    (SphereIterator begin_spheres, SphereIterator end_spheres, 
     PointIterator begin_points, PointIterator end_points,
     OutputIterator out)const
  {

    //0) Initializing the Voronoi diagram of centers of input spheres.
    std::vector<Vertex_handle> vertices;
    for(SphereIterator it = begin_spheres; it != end_spheres; it++)
      {
        vertices.push_back(new Info());
        vertices.back()->set_sphere(*it);
      }

    //1) Store in a priority queue all the points in all the Voronoi
    //cells.
    this->attribute_points(begin_points, end_points, vertices);

    //2) Reduce the balls that have already covered points
    Inverse_volume_priority_queue ipq;
    this->sort_vertices_with_volume_increment(vertices, ipq);
    
      while(!ipq.empty())
      {
        Vertex_handle v = ipq.top();
        ipq.pop();
        while(!v->has_no_point() && this->is_top_already_covered(v, vertices.begin(), vertices.end()))
        {
          v->pop_point();
          v->expand_sphere();
        }
      }

    // //3) Store in a priority queue all the vertices by increasing volume increment
    // bool better_volume = true;
    // std::cout << "End prepare phase" << std::endl;

    // while(better_volume)
    //   {
    // 	better_volume = false;

    // 	Volume_priority_queue pq;
    // 	FT volume = this->sort_vertices_with_volume_increment
    // 	  (vertices.begin(), vertices.end(), pq);
	
    // 	std::cout << "volume computed: " << volume << std::endl;

    // 	while(!better_volume && !pq.empty())
    // 	  {

    // 	    //4) Search the vertex with the closest top point to the top of
    // 	    //priority queue, then push the new top of the first ball and grow it.
    // 	    Vertex_handle v = pq.top();
    // 	    pq.pop();
    // 	    if(v->has_no_point())
    // 	      continue;

    // 	    Vertex_iterator it = vertices.begin();
    // 	    while(it != vertices.end() && 
    // 		  (*it == v || 
    // 		  (*it)->has_no_point()))
    // 	      it++;
    // 	    if(it == vertices.end())
    // 	      continue;
    // 	    Vertex_handle u = *it;
    // 	    FT d = CGAL::squared_distance((*it)->top_point(), v->get_sphere().center());
    // 	    it++;
    // 	    for(; it != vertices.end(); it++)
    // 	      if(*it != v)
    // 		if(!(*it)->has_no_point() &&
    // 		   CGAL::squared_distance((*it)->top_point(), v->get_sphere().center()) < d)
    // 		  {
    // 		    d = CGAL::squared_distance((*it)->top_point(), v->get_sphere().center());
    // 		    u = *it;
    // 		  }
    // 	    v->push_point(u->top_point());
    // 	    v->expand_sphere();
	
    // 	    //5) While the top of u is already covered by another ball, pop it
    // 	    std::list<Point_3> points;
    // 	    do
    // 	      {
    // 		points.push_front(u->top_point());
    // 		u->pop_point();
    // 	      }
    // 	    while(!u->has_no_point() &&
    // 		  this->is_top_already_covered(u, vertices.begin(), vertices.end()));
    // 	    u->expand_sphere();
	
    // 	    //6) Compute the new volume: if it is smaller, we restart
    // 	    //from step 3. If not, we put the original settings and
    // 	    //restart from step 4 until the priority queue is empty.
    // 	    if(this->get_volume(vertices.begin(), vertices.end()) < volume)
    // 	      better_volume = true;
    // 	    else
    // 	      {
    // 		for(typename std::list<Point_3>::const_iterator it = points.begin(); it != points.end(); it++)
    // 		  u->push_point(*it);
    // 		u->expand_sphere();
    // 		v->pop_point();
    // 		v->expand_sphere();
    // 	      }

    // 	  }//end priority queue 

    //   }//end algorithm, no better volume found

    //7) store the outer cover.
    for(Vertex_iterator it = vertices.begin(); it != vertices.end(); it++)
      {
	*out = (*it)->get_sphere();
	out++;
      }

    //clean data structures
    for(Vertex_iterator it = vertices.begin(); it != vertices.end(); it++)
      delete *it;
    return out;
  }

template<class GeometricKernel>
typename T_Ballcovor_outer_cover<GeometricKernel>::FT
T_Ballcovor_outer_cover<GeometricKernel>::get_distance(const Point_3& p, Vertex_handle u)const
{
  return 
    CGAL::sqrt(CGAL::squared_distance(p, u->get_sphere().center()));
}

template<class GeometricKernel>
typename T_Ballcovor_outer_cover<GeometricKernel>::FT
T_Ballcovor_outer_cover<GeometricKernel>::get_additive_distance(const Point_3& p, Vertex_handle u)const
{
  return 
    CGAL::sqrt(CGAL::squared_distance(p, u->get_sphere().center())) - 
    CGAL::sqrt(u->get_sphere().squared_radius());
}

template<class GeometricKernel>
template <class InputIterator>
typename T_Ballcovor_outer_cover<GeometricKernel>::FT
T_Ballcovor_outer_cover<GeometricKernel>::get_volume(InputIterator begin, InputIterator end)const
{
  std::vector<typename GeometricKernel::Sphere_3> spheres;
  for(InputIterator it = begin; it != end; it++)
    spheres.push_back((*it)->get_sphere());
  Volume_of_restricted_balls volume(spheres.begin(), spheres.end());
  return CGAL::to_double(volume.volume());
}

template<class GeometricKernel>
template <class PriorityQueue>
typename T_Ballcovor_outer_cover<GeometricKernel>::FT
T_Ballcovor_outer_cover<GeometricKernel>::
sort_vertices_with_volume_increment(std::vector<Vertex_handle>& vertices,
				    PriorityQueue& pq)const
{
  std::vector<typename GeometricKernel::Sphere_3> spheres;
  for(unsigned i = 0; i < vertices.size(); i++)
    spheres.push_back(vertices[i]->get_sphere());
  Volume_of_restricted_balls volume(spheres.begin(), spheres.end());
  FT total = 0;
  for(unsigned i = 0; i < vertices.size(); i++)
    {
      total += CGAL::to_double(volume.volume(i));
      vertices[i]->set_volume(CGAL::to_double(volume.volume(i)));
    }
  for(unsigned i = 0; i < vertices.size(); i++)
    pq.push(vertices[i]);

  return total;
}

template<class GeometricKernel>
template <class InputIterator>
bool
T_Ballcovor_outer_cover<GeometricKernel>::
is_top_already_covered(Vertex_handle v, InputIterator begin, InputIterator end)const
{
  for(InputIterator it = begin; it != end; it++)
    if(v != *it)
      if(CGAL::squared_distance(v->top_point(), (*it)->get_sphere().center()) < 
	 (*it)->get_sphere().squared_radius())
	return true;

  return false;
}

template<class GeometricKernel>
template <class InputIterator>
typename T_Ballcovor_outer_cover<GeometricKernel>::Vertex_handle
T_Ballcovor_outer_cover<GeometricKernel>::
get_nearest_vertex(const Point_3& p, InputIterator begin, InputIterator end)const
{
  InputIterator it = begin;
  Vertex_handle min_v = *begin;
  FT min_d = this->get_additive_distance(p, *begin);
  it++;
  for(; it != end; it++)
    {
      FT d = this->get_additive_distance(p, *it);
      if(min_d > d)
	{
	  min_d = d;
	  min_v = *it;
	}
    }

  return min_v;
}

template<class GeometricKernel>
template <class InputIterator, class VertexContainer>
void
T_Ballcovor_outer_cover<GeometricKernel>::
attribute_points(InputIterator begin, InputIterator end, VertexContainer& vertices)const
{
  std::list<Point_3> points(begin, end);
  bool is_done = true;
  do
    {
      Point_3 p;
      Vertex_handle u;
      is_done = this->attribute_point(points.begin(), points.end(), 
				      vertices.begin(), vertices.end(), u, p);
      if(!is_done)
	{
	  typename std::list<Point_3>::iterator it = points.begin();
	  while(it != points.end())
	    if(this->get_distance(*it, u) <= this->get_distance(p, u))
	      {
		u->push_point(*it);
		it = points.erase(it);
	      }
	    else
	      it++;

	}
    }
  while(!is_done && !points.empty());

  for(unsigned i = 0; i < vertices.size(); i++)
    vertices[i]->expand_sphere();
}

template<class GeometricKernel>
template <class PointIterator, class VertexIterator>
bool
T_Ballcovor_outer_cover<GeometricKernel>::
attribute_point(PointIterator begin_points, PointIterator end_points, 
		VertexIterator begin_vertices, VertexIterator end_vertices, 
		Vertex_handle& u, Point_3& p)const
{
  std::map<Vertex_handle, Point_3> nearest_points;
  bool is_not_yet_covered = false;
  for(PointIterator it = begin_points; it != end_points; it++)
    {
      Vertex_handle v = this->get_nearest_vertex(*it, begin_vertices, end_vertices);
      if(nearest_points.find(v) == nearest_points.end())
	{
	  is_not_yet_covered = true;
	  nearest_points.insert(std::make_pair(v, *it));
	}
      else if(this->get_additive_distance(nearest_points.find(v)->second, v) < 
	      this->get_additive_distance(*it, v))
	{
	  is_not_yet_covered = true;
	  nearest_points[v] = *it;
	}
    }

    if(is_not_yet_covered)
      {
	//
	typename std::map<Vertex_handle, Point_3>::const_iterator it = nearest_points.begin();
	u = it->first;
	p = it->second;
	for(; it != nearest_points.end(); it++)
	  if(this->get_additive_distance(it->second, it->first) < 
	     this->get_additive_distance(p, u))
	    {
	      u = it->first;
	      p = it->second;
	    }
	return false;
      }
    else
      return true;
}

#endif
