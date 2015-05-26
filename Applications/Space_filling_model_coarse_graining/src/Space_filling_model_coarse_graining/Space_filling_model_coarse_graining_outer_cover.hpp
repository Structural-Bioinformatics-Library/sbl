// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_OUTER_COVER_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_OUTER_COVER_HPP_

/**
   \file Space_filling_model_coarse_graining_outer_cover.hpp

   \brief Engine computing the outer cover of a set of balls from its inner cover.

   \author Tom Dreyfus

*/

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

#ifndef _SBL_GT_UNION_OF_BALLS_SURFACE_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_surface_volume_3.hpp>
#endif   

/**
   \sbl_add_package_internal_class{Space_filling_model_coarse_graining, 

   \class T_Space_filling_model_coarse_graining_outer_cover

   \brief Engine computing the outer cover of a set of balls from its inner cover.

   \details Let \sbl_eql{\calO} be an input family of 3D balls\,
   \sbl_eql{\domainO} the domain of their union\, and
   \sbl_eql{\domainOB} the boundary of the domain. We make the
   following assumptions:

   \li \sbl_eql{\domainOB} has been meshed -- see package
   \sbl_ref_package{Union_of_balls_mesh_3}\, resulting on a point cloud
   \sbl_eql{\domainOP}\,

   \li an inner approximation \sbl_eql{\calS} of \sbl_eql{\domainO}
   has been computed -- see section \ref sec-ballcovor-algos-inner of
   user's manual of
   \sbl_ref_package{Space_filling_model_coarse_graining}\,

   \li for some \sbl_eql{\eps_M > 0}\, the one-sided Hausdorff
distance between the boundary and the samples satisfies
\sbl_eql{\HDist{\domainOB}{\domainOP} \leq \eps_M}.

To solve the outer problem\, we enlarge the balls from the set
\sbl_eql{\calS}\, so as to cover the portion of \sbl_eql{\domainOB} <em>
sticking out</em> from \sbl_eql{\domainS}. 

Let \sbl_eql{C_p\subset \domainOP} be a point set initially consisting of the
points from the sampled boundary not covered by \sbl_eql{\domainS}.
\sbl_comment{%%}
Let \sbl_eql{C_B} be the set of balls to be expanded\, initialized as the
subset of balls from the selection contributing to \sbl_eql{\domainSB}.
\sbl_comment{%%}
For a given ball \sbl_eql{B_i\in C_B}\, we proceed in two stages. First\, the
point in \sbl_eql{C_p \cap \vorCellApo{B_i}} maximizing \sbl_eql{\delta_i(p)} is
computed. 
\sbl_comment{%%}
To account for the discretization\, the corresponding additive distance
is increased by \sbl_eql{\eps_M}.
\sbl_comment{%%}
Second\, the ball \sbl_eql{B_i} is removed from \sbl_eql{C_B}\, and all points
in \sbl_eql{C_p\cap \vorCellApo{B_i}} are removed from \sbl_eql{C_p}. The process is
iterated until exhaustion of \sbl_eql{C_p}.

Note that the previous algorithm does not require computing
\sbl_eql{\vorCellApo{B_i}}\, since the assignment of a point to its Apollonius
Voronoi cell only requires computing its additive distances to all
balls in \sbl_eql{C_B}.

   \tparam AlphaComplex3 Model of an alpha-complex used for computing the volume of the different covers.
   }
*/
template <class AlphaComplex3>    class T_Space_filling_model_coarse_graining_outer_cover;   

/**
 */
template<class AlphaComplex3>
class T_Space_filling_model_coarse_graining_outer_cover
{

  //Types
      
public:

  typedef T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>              Self;

  //! 3D geometric kernel defining the objects used in the alpha-complex.
  typedef typename AlphaComplex3::Geom_traits::Kernel                                   K;
  
  //! Number type used for representing the objects in the alpha-complex.
  typedef typename K::FT                                                                FT;

  //! Center of a sphere in the inner approximation.
  typedef typename K::Point_3                                                           Point_3;

  //! Representation of a sphere in the inner approximation.
  typedef typename K::Sphere_3                                                          Sphere_3;

private:

  struct Larger_distance_priority;

  //! Priority queue sorting the points in an Apollonius cell by their distance to the center of the corresponding sphere.
  typedef typename std::priority_queue<Point_3, std::vector<Point_3>,
				       Larger_distance_priority>                        Point_priority_queue;

  struct Apollonius_cell;

  //! Iterator over a set of Apollonius cells.
  typedef typename std::vector<Apollonius_cell*>::iterator                                 Apollonius_cells_iterator;

  struct Larger_increment_priority;

  //! Priority queue sorting the Apollonius cells by decreasing volume contribution of their corresponding spheres.
  typedef std::priority_queue<Apollonius_cell*, std::vector<Apollonius_cell*>,
			      Larger_increment_priority>                                   Volume_priority_queue;

  //! Algebraic kernel defining types for computations over a 3D sphere.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> >                AK;

  //! 3D geometric kernel defining objects related to computations over a sphere.
  typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> > , AK> SK;

  //! Computation of surface area and volume of a set of 3D balls.
  typedef SBL::GT::T_Union_of_balls_surface_volume_3<AlphaComplex3, SK>                            Union_of_balls_surface_volume_3;

  //! \name Constructors
  //! @{

public:

  //! Default constructor.
  inline T_Space_filling_model_coarse_graining_outer_cover(void);

  //! @}
  //! \name Functor
  //! @{

public:

  //! Create an outer cover of the input points whose balls are centered on the input spheres, using the Apollonius diagram.
  template <class SphereIterator, class PointIterator, class OutputIterator>
  inline  OutputIterator operator()(SphereIterator begin_spheres, SphereIterator end_spheres, 
				    PointIterator begin_points, PointIterator end_points, 
				    OutputIterator out)const;
  //! @}
  //! \name Methods
  //! @{

private:

  //! Euclidean distance between two points, one of them being represented by a apollonius_cell.
  FT get_distance(const Point_3& p, Apollonius_cell* u)const;

  //! Additive distance between a point and a sphere, the sphere being represented by a apollonius_cell.
  FT get_additive_distance(const Point_3& p, Apollonius_cell* u)const;

  //! Sort in a priority queue the input apollonius_cells by the volume of their contribution to the whole volume.
  template <class PriorityQueue>
  FT sort_apollonius_cells_with_volume_increment(std::vector<Apollonius_cell*>& apollonius_cells,
					 PriorityQueue& pq)const;

  //! Check that the candidate point to be covered by v is already covered by one of the balls in between begin and end.
  template <class InputIterator>
  bool is_top_already_covered(Apollonius_cell* v, InputIterator begin, InputIterator end)const;

  //! Get the nearest ball in between begin and end to the input point p, in terms of additive distance.
  template <class InputIterator>
  Apollonius_cell* get_nearest_apollonius_cell(const Point_3& p, InputIterator begin, InputIterator end)const;

  //!  \brief Attribute the input points to the Apollonius cells represented by the input apollonius_cells.
  //! \details It looks for the Apollonius cell having the
  //! smallest additive distance to one of the input points it
  //! contains, and attribute to the corresponding apollonius_cell all the
  //! points the cell contains. It repeats this algorithm until
  //! there is no more point to attribute.
  template <class InputIterator, class ApolloniusCellContainer>
  void attribute_points(InputIterator begin, InputIterator end, ApolloniusCellContainer& apollonius_cells)const;

  //! \brief Look for the smallest additive distance between the input points and the ball of the Apollonius cells containing the points.
  //! \details The returned bool checks that at least one point is
  //! in the range. In addition, if there is at least one point in
  //! the range, the pair (point, apollonius_cell) having the smallest
  //! additive distance is returned.
  template <class PointIterator, class ApolloniusCellIterator>
  bool search_smallest_additive_distance(PointIterator begin_points, PointIterator end_points, 
					 ApolloniusCellIterator begin_apollonius_cells, ApolloniusCellIterator end_apollonius_cells, 
					 Apollonius_cell*& u, Point_3& p)const;

  //! @}

};//end class T_Space_filling_model_coarse_graining_outer_cover

    //Implementation

  //! Functor comparing the distance of two points to the center of an input sphere.
template<class AlphaComplex3>
struct T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
  Larger_distance_priority
{
  const Sphere_3* m_S;

  Larger_distance_priority(const Sphere_3* S):m_S(S){}

  bool operator()(Point_3& p, Point_3& q)const
  {
    return
      CGAL::squared_distance(p, this->m_S->center()) <
	CGAL::squared_distance(q, this->m_S->center());
  }
};//end struct Larger_distance_priority

//! Representation of a cell in the Apollonius diagram.
template<class AlphaComplex3>
struct T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
  Apollonius_cell
{
  Sphere_3             m_S;
  Point_priority_queue* m_pq;
  FT                   m_volume;
  FT                   m_original_radius;

  Apollonius_cell(void):m_pq(NULL), m_volume(0){}
  ~Apollonius_cell(void)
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
};//end struct Apollonius_cell

  //! Sort the Apollonius cells by decreasing volume constribution of their associated sphere.
template<class AlphaComplex3>
struct T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
  Larger_increment_priority
{
  bool operator()(Apollonius_cell* u, Apollonius_cell* v)const
  {
    return v->get_volume() > u->get_volume();
  }
};//end struct Larger_increment_priority

template<class AlphaComplex3>
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
T_Space_filling_model_coarse_graining_outer_cover(void)
{
}

template<class AlphaComplex3>
template <class SphereIterator, class PointIterator, class OutputIterator>
OutputIterator
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::operator()
  (SphereIterator begin_spheres, SphereIterator end_spheres, 
   PointIterator begin_points, PointIterator end_points,
   OutputIterator out)const
{

  //0) Initializing the Voronoi diagram of centers of input spheres.
  std::vector<Apollonius_cell*> apollonius_cells;
  for(SphereIterator it = begin_spheres; it != end_spheres; it++)
    {
      apollonius_cells.push_back(new Apollonius_cell());
      apollonius_cells.back()->set_sphere(*it);
    }

  //1) Store in a priority queue all the points in all the Voronoi
  //cells.
  this->attribute_points(begin_points, end_points, apollonius_cells);

  //2) Reduce the balls that have already covered points
  Volume_priority_queue ipq;
  this->sort_apollonius_cells_with_volume_increment(apollonius_cells, ipq);
    
  while(!ipq.empty())
    {
      Apollonius_cell* v = ipq.top();
      ipq.pop();
      while(!v->has_no_point() && this->is_top_already_covered(v, apollonius_cells.begin(), apollonius_cells.end()))
        {
          v->pop_point();
          v->expand_sphere();
        }
    }

  //3) store the outer cover.
  for(Apollonius_cells_iterator it = apollonius_cells.begin(); it != apollonius_cells.end(); it++)
    {
      *out = (*it)->get_sphere();
      out++;
    }

  //clean data structures
  for(Apollonius_cells_iterator it = apollonius_cells.begin(); it != apollonius_cells.end(); it++)
    delete *it;
  return out;
}

template<class AlphaComplex3>
typename T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::FT
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::get_distance(const Point_3& p, Apollonius_cell* u)const
{
  return 
    CGAL::sqrt(CGAL::squared_distance(p, u->get_sphere().center()));
}

template<class AlphaComplex3>
typename T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::FT
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::get_additive_distance(const Point_3& p, Apollonius_cell* u)const
{
  return 
    CGAL::sqrt(CGAL::squared_distance(p, u->get_sphere().center())) - 
    CGAL::sqrt(u->get_sphere().squared_radius());
}

template<class AlphaComplex3>
template <class PriorityQueue>
typename T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::FT
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
sort_apollonius_cells_with_volume_increment(std::vector<Apollonius_cell*>& apollonius_cells,
				    PriorityQueue& pq)const
{
  std::vector<Sphere_3> spheres;
  for(unsigned i = 0; i < apollonius_cells.size(); i++)
    spheres.push_back(apollonius_cells[i]->get_sphere());
  Union_of_balls_surface_volume_3 volume(spheres.begin(), spheres.end());
  FT total = 0;
  for(unsigned i = 0; i < apollonius_cells.size(); i++)
    {
      total += CGAL::to_double(volume.volume(i));
      apollonius_cells[i]->set_volume(CGAL::to_double(volume.volume(i)));
    }
  for(unsigned i = 0; i < apollonius_cells.size(); i++)
    pq.push(apollonius_cells[i]);

  return total;
}

template<class AlphaComplex3>
template <class InputIterator>
bool
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
is_top_already_covered(Apollonius_cell* v, InputIterator begin, InputIterator end)const
{
  for(InputIterator it = begin; it != end; it++)
    if(v != *it)
      if(CGAL::squared_distance(v->top_point(), (*it)->get_sphere().center()) < 
	 (*it)->get_sphere().squared_radius())
	return true;

  return false;
}

template<class AlphaComplex3>
template <class InputIterator>
typename T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::Apollonius_cell*
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
get_nearest_apollonius_cell(const Point_3& p, InputIterator begin, InputIterator end)const
{
  InputIterator it = begin;
  Apollonius_cell* min_v = *begin;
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

template<class AlphaComplex3>
template <class InputIterator, class ApolloniusCellContainer>
void
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
attribute_points(InputIterator begin, InputIterator end, ApolloniusCellContainer& apollonius_cells)const
{
  std::list<Point_3> points(begin, end);
  bool is_done = true;
  do
    {
      Point_3 p;
      Apollonius_cell* u;
      is_done = this->search_smallest_additive_distance(points.begin(), points.end(), 
							apollonius_cells.begin(), apollonius_cells.end(), u, p);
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

  for(unsigned i = 0; i < apollonius_cells.size(); i++)
    apollonius_cells[i]->expand_sphere();
}

template<class AlphaComplex3>
template <class PointIterator, class ApolloniusCellIterator>
bool
T_Space_filling_model_coarse_graining_outer_cover<AlphaComplex3>::
search_smallest_additive_distance(PointIterator begin_points, PointIterator end_points, 
				  ApolloniusCellIterator begin_apollonius_cells, ApolloniusCellIterator end_apollonius_cells, 
				  Apollonius_cell*& u, Point_3& p)const
{
  std::map<Apollonius_cell*, Point_3> nearest_points;
  bool is_not_yet_covered = false;
  for(PointIterator it = begin_points; it != end_points; it++)
    {
      Apollonius_cell* v = this->get_nearest_apollonius_cell(*it, begin_apollonius_cells, end_apollonius_cells);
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
      typename std::map<Apollonius_cell*, Point_3>::const_iterator it = nearest_points.begin();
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
