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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_SPHERICAL_TRAITS_3_HPP_
#define _SBL_GT_DELAUNAY_TRIANGULATION_SPHERICAL_TRAITS_3_HPP_

/**
   \file Delaunay_triangulation_spherical_traits_3.hpp
   \brief Kernel used for computations involving exact number types for coordinates of boundary points.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> :

   \li CGAL
*/

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

namespace SBL
{

  namespace GT 
  {

    //List of classes
    template <class K, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base;
    template <class FT, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3;

    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
       \class T_Delaunay_triangulation_spherical_traits_3_base
     
       \brief Model for the base of a geometric kernel for T_Delaunay_triangulation_spherical_traits_3. 
  
       \details It has to inherits from a base construction of geometric
       kernels in order to be compliant with the CGAL library kernels
       and constructions.

       \tparam K
       \brief Model of a geometric kernel used for T_Delaunay_triangulation_spherical_traits_3.
  
       \tparam BasicKernel
       \brief Model of a geometric kernel that is a base for K.
  
       \tparam SphereRep 
       \brief Model of a sphere.
       }
    */
    template < class Kernel, class BasicKernel, class SphereRep>
    class T_Delaunay_triangulation_spherical_traits_3_base
      : public BasicKernel::template Base<Kernel>::Type{
    
      //Public Types
    
    public:

      typedef SphereRep                                          Sphere;

      typedef typename BasicKernel::template Base<Kernel>::Type  BaseK;

      typedef T_Delaunay_triangulation_spherical_traits_3_base
      <Kernel, BasicKernel, SphereRep>                           Self;

      //! Model for a ring number type.
      typedef typename BasicKernel::RT                           RT;
 
      //! Model for a field number type.
      typedef typename BasicKernel::FT                           FT;

      //! Model for an iterator over coordinates of a 3D point.
      typedef const RT*                                          Cartesian_const_iterator_3;

      //! Model for a 3D point in the Kernel.
      class Point_3;

      //! Model of a functor constructing a 3D point.
      class Construct_point_3;

      //! Model of a functor constructing the bounding box a 3D point.
      class Construct_bbox_3;

      //! Model for constructing an iterator over coordinates of a 3D point.
      class Construct_cartesian_const_iterator_3;

      //! Model for finding the side of a 3D oriented sphere containing a 3D point.
      class Side_of_oriented_sphere_3;

      //! Model for finding the orientation of a 3D circle w.r.t a 3D point.
      class Orientation_3;
  
      //! Model for finding the side of a 3D circle w.r.t containing a 3D point.
      class Coplanar_side_of_bounded_circle_3;

      //! Base for the kernel.
      template < class Kernel2 > class Base;

      //! \name Attributes
      //! @{

    private:

      //! The old kernel replaced by this kernel.
      BaseK m_old_kernel;

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Access to the kernel base of this kernel.
      inline const BaseK& old_kernel(void)const;

      //! Access to the functor with the corresponding name.
      inline Construct_point_3 construct_point_3_object(void)const;

      //! Access to the functor with the corresponding name.
      inline Construct_bbox_3 construct_bbox_3_object(void)const;

      //! Access to the functor with the corresponding name.
      inline Construct_cartesian_const_iterator_3
      construct_cartesian_const_iterator_3_object(void)const;

      //! Access to the functor with the corresponding name.
      inline Side_of_oriented_sphere_3
      side_of_oriented_sphere_3_object(void)const;

      //! Access to the functor with the corresponding name.
      inline Orientation_3 orientation_3_object(void)const;

      //! Access to the functor with the corresponding name.
      inline Coplanar_side_of_bounded_circle_3 
      coplanar_side_of_bounded_circle_3_object(void)const;
    
      //! @}

    };

    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
       \class T_Delaunay_triangulation_spherical_traits_3
     
       \brief Kernel used for computations involving exact number types for coordinates of boundary points.

       }
    */
    template < class FT,class SphereRep>
    class T_Delaunay_triangulation_spherical_traits_3
      : public CGAL::Type_equality_wrapper<
      T_Delaunay_triangulation_spherical_traits_3_base<T_Delaunay_triangulation_spherical_traits_3<FT, SphereRep>, 
						       CGAL::Cartesian<FT>,
						       SphereRep>,
      T_Delaunay_triangulation_spherical_traits_3<FT, SphereRep> >
    {
    };//end class T_Delaunay_triangulation_spherical_traits_3

    //Implementation

    template <class K, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
      Point_3
    {

    private:

      //! Set of spheres intersecting at this point.
      typedef std::set<SphereRep>                    Sphere_set;

      //! Const iterator over a set of spheres.
      typedef typename Sphere_set::const_iterator Sphere_set_const_iterator;

      //! List of spheres used for getting the intersection of sphere sets.
      typedef std::list<SphereRep>                   Sphere_list;

      //! \name Attributes
      //! @{
    
    private:


      //! Coordinates of this point.
      RT         m_coordinates[3];

      //! Set of spheres intersecting at this point.
      Sphere_set m_spheres;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor, create the point (0,0,0).
      inline Point_3(void)
      {
	this->m_coordinates[0] = 0;
	this->m_coordinates[1] = 0;
	this->m_coordinates[2] = 0;
      }
  
      //! Constructor initializing each coordinate independently.
      inline Point_3(const RT& x, const RT& y, const RT& z)
      {
	this->m_coordinates[0] = x;
	this->m_coordinates[1] = y;
	this->m_coordinates[2] = z;
      }
      
      //! Copy a point of this type.
      inline Point_3(const Point_3& p)
	: m_spheres(p.m_spheres.begin(), p.m_spheres.end())
      {
	this->set_coordinates(p.x(), p.y(), p.z());
      }
      
      //! Constructor copying a point of any type to this type.
      template <class Point3>
      inline Point_3(const Point3& p)
      {
	this->set_coordinates(p.x(), p.y(), p.z());
      }

      //! @}
      //! \name Coordinates
      //! @{
    
    public:
  
      //! Access to the x coordinate of this point.
      inline const RT& x(void)const
      { 
	return this->m_coordinates[0];
      }

      //! Access to the y coordinate of this point.
      inline const RT& y(void)const
      { 
	return this->m_coordinates[1];
      }

      //! Access to the z coordinate of this point.
      inline const RT& z(void)const
      {
	return this->m_coordinates[2];
      }

    private:
  
      //! Return a reference to the x coordinate.
      inline RT& x(void)
      {
	return this->m_coordinates[0];
      }

      //! Return a reference to the y coordinate.
      inline RT& y(void)
      {
	return this->m_coordinates[1];
      }

      //! Return a reference to the z coordinate.
      inline RT& z(void)
      {
	return this->m_coordinates[2];
      }

      //! Set the coordinates of this point with Root_of_2 coordinates.
      template<class T1, class T2, class T3, class T4>
      inline void set_coordinates(const CGAL::Sqrt_extension<T1, T2, T3, T4>& x,
				  const CGAL::Sqrt_extension<T1, T2, T3, T4>& y, 
				  const CGAL::Sqrt_extension<T1, T2, T3, T4>& z)
      {
	this->m_coordinates[0] = RT(x.a0()) + RT(x.a1())*CGAL::sqrt(RT(x.root()));
	this->m_coordinates[1] = RT(y.a0()) + RT(y.a1())*CGAL::sqrt(RT(y.root()));
	this->m_coordinates[2] = RT(z.a0()) + RT(z.a1())*CGAL::sqrt(RT(z.root()));
      }

      //! Set the coordinates of this point with (possibly) different number types.
      template<class T1, class T2, class T3>
      inline void set_coordinates(const T1& x, const T2& y, const T3& z)
      {
	this->m_coordinates[0] = CGAL::NT_converter<T1, RT>()(x);
	this->m_coordinates[1] = CGAL::NT_converter<T2, RT>()(y);
	this->m_coordinates[2] = CGAL::NT_converter<T3, RT>()(z); 
      }

      //! @}
      //! \name Intersecting Spheres
      //! @{

    private:  

      //! Access to a const iterator beginning the set of spheres intersecting at this point.
      inline Sphere_set_const_iterator spheres_begin(void)const
      {
	return this->m_spheres.begin();
      }

      //! Access to a const iterator ending the set of spheres intersecting at this point.
      inline Sphere_set_const_iterator spheres_end(void)const
      {
	return this->m_spheres.end();
      }

    public:

      //! Return the set of spheres intersecting at this point.
      template <class OutputIterator>
      inline OutputIterator get_spheres(OutputIterator out)const
      {
	return std::copy(this->spheres_begin(), this->spheres_end(), out);
      }

      //!Add a sphere to the set of spheres intersecting at this point.
      inline void add_sphere(const SphereRep& S)
      {
	this->m_spheres.insert(S);
      }

      //! @}
      //! \name Queries
      //! @{

    public:  
  
      //! Equality test of points.
      inline bool operator==(const Point_3& p)const
      {
	return x() == p.x() && y() == p.y() && z() == p.z();
      }
  
      //! Inequality test of points.
      inline bool operator!=(const Point_3& p) const
      {
	return !(*this == p);
      }

      //! Intersect the set of spheres of two points to know the number of common spheres.
      inline static int number_of_common_spheres(const Point_3& p, const Point_3& q)
      {
	Sphere_list set1; 
	std::set_intersection(p.spheres_begin(),p.spheres_end(),
			      q.spheres_begin(),q.spheres_end(),
			      std::back_inserter(set1));
	return set1.size();
      }

      //! Intersect the set of spheres of three points to know the number of common spheres.
      inline static int number_of_common_spheres(const Point_3& p, const Point_3& q, const Point_3& r)
      {

	Sphere_list set1;
	Sphere_list set2; 
	std::set_intersection(p.spheres_begin(),p.spheres_end(),
			      q.spheres_begin(),q.spheres_end(),
			      std::back_inserter(set1));
	std::set_intersection(set1.begin(), set1.end(),
			      r.spheres_begin(),r.spheres_end(),
			      std::back_inserter(set2));
    
	return set2.size();
      }

      //!Intersect the set of spheres of four points to know the number of common spheres.
      inline static int number_of_common_spheres(const Point_3& p, const Point_3& q, 
						 const Point_3& r, const Point_3& s)
      {
      
	Sphere_list set1;
	Sphere_list set2;
	Sphere_list set3; 
	std::set_intersection(p.spheres_begin(),p.spheres_end(),
			      q.spheres_begin(),q.spheres_end(),
			      std::back_inserter(set1));
	std::set_intersection(set1.begin(), set1.end(),
			      r.spheres_begin(),r.spheres_end(),
			      std::back_inserter(set2));
	std::set_intersection(set2.begin(), set2.end(),
			      s.spheres_begin(),s.spheres_end(),
			      std::back_inserter(set3));
    
	return set3.size();
      }

      //! Intersect the set of spheres of five points to know the number of common spheres.
      inline static int number_of_common_spheres(const Point_3& p, const Point_3& q, 
						 const Point_3& r, const Point_3& s,
						 const Point_3& t)
      {
  
	Sphere_list set1; 
	Sphere_list set2; 
	Sphere_list set3; 
	Sphere_list set4; 
	std::set_intersection(p.spheres_begin(),p.spheres_end(),
			      q.spheres_begin(),q.spheres_end(),
			      std::back_inserter(set1));
	std::set_intersection(set1.begin(), set1.end(),
			      r.spheres_begin(),r.spheres_end(),
			      std::back_inserter(set2));
	std::set_intersection(set2.begin(), set2.end(),
			      s.spheres_begin(),s.spheres_end(),
			      std::back_inserter(set3));
	std::set_intersection(set3.begin(), set3.end(),
			      t.spheres_begin(),t.spheres_end(),
			      std::back_inserter(set4));
    
	return set4.size();
      }    

      //! @}

    };//end class Point_3

    template <class K, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
      Construct_point_3
    {

    public:

      //! Model of number type from the Kernel.
      typedef typename K::RT                              RT;

      //! Representation of the origin point in the space.
      typedef CGAL::Origin                                Origin;

      //! Result of the functor.
      typedef typename  K::Point_3                        result_type;

      //! Representation of a 3D point in the Kernel.
      typedef typename K::Point_3::Rep                    Rep;

      //! A necessary tag for constructing 3D points based on CGAL library functors.
      typedef CGAL::Return_base_tag                       Return_base_tag;

      //! Model of a 3D line in the Kernel.
      typedef typename K::Line_3                          Line_3;
    
      //! Constructs the origin point.
      inline result_type operator()(Return_base_tag, const Origin& o)const
      { 
	return Rep(o); 
      }
      
      //! Constructs a 3D point.
      template <class Point3>
      inline result_type operator()(const Point3& p)const
      { 
	return Rep(p.x(), p.y(), p.z()); 
      }
      

      //! Constructs a 2D point.
      inline result_type operator()(Return_base_tag, const RT& x, const RT& y)const
      { 
	return Rep(x, y); 
      }

      //! Constructs a 2D point with a homogeneous coordinate.
      inline result_type operator()(Return_base_tag, const RT& x, const RT& y, const RT& w)const
      { 
	return Rep(x, y, w); 
      }

      //! Constructs the origin point.
      inline result_type operator()(const Origin& o)const
      { 
	return Point_3(0, 0, 0); 
      }

      //! Constructs a 3D point.
      inline result_type operator()(const RT& x, const RT& y, const RT& z)const
      {
	return Point_3(x, y, z);
      }

      //! Constructs a 3D point with homogeneous coordinates.
      inline result_type operator()(const RT& x, const RT& y, const RT& z, const RT& w)const
      {
	if(w != 1)
	  return Point_3(x/w, y/w, z/w);
	else 
	  return Point_3(x,y,z);
      }  

      //! Constructs a 3D point.
      template<class T1, class T2, class T3>
      inline result_type operator()(const T1& x, const T2& y, const T3& z)const
      { 
	return Point_3(x, y, z); 
      }

      //! Constructs a 3D point.
      template<class NT>
      inline result_type operator()(const NT& x, const NT& y, const NT& z)const
      { 
	return Point_3(x, y, z); 
      }

      //! Constructs a 3D point from a 3D line.
      inline result_type operator()(const Line_3& l)const
      {
	typename BaseK::Construct_point_3 base_operator;
	Point_3 p = base_operator(l);
	return p;
      }

      //! Constructs the ith 3D point from a 3D line.
      inline result_type operator()(const Line_3& l, int i)const
      {
	typename BaseK::Construct_point_3 base_operator;
	return base_operator(l, i);
      }

    };//end class Constuct_point_3

    template <class Kernel, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base<Kernel, BasicKernel, SphereRep>::
      Construct_bbox_3 : public BaseK::Construct_bbox_3
    {

    public:

      //! Model of bounding box in 3D.
      typedef CGAL::Bbox_3             Bbox_3;

      //! Functor constructing the bounding box of a 3D point with real coordinates in DTV.
      inline Bbox_3 operator()(const Point_3& p)const 
      {
	typedef typename CGAL::Real_embeddable_traits<RT>::To_interval::result_type   Interval;

	Interval X = CGAL::to_interval(p.x());
	Interval Y = CGAL::to_interval(p.y());
	Interval Z = CGAL::to_interval(p.z());
	return Bbox_3(X.first, Y.first, Z.first, 
		      X.second, Y.second, Z.second);
      }
    
    };//end class Constuct_bbox_3

    template <class K, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
      Construct_cartesian_const_iterator_3
    {

    public:

      //! Constructs an iterator pointing to the x coordinate.
      inline const RT* operator()(const Point_3& p)const
      {
	return &p.x();
      }

      //! Constructs an iterator pointing to one coordinate of p.
      inline const RT* operator()(const Point_3& p, int)const
      {
	const RT* pyptr = &p.y();
	pyptr++;
	return pyptr;
      }
    
    };//end class Construct_cartesian_const_iterator_3

    template <class Kernel, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base<Kernel, BasicKernel, SphereRep>::
      Side_of_oriented_sphere_3
    {

    public:

      //! Result type of the base functor.
      typedef CGAL::Oriented_side                              result_type;

    private:

      //! Reference to the base of the dtv kernel
      const Self& m_K; 

    public:

      //! Force the construction of the functor by initializing with the base of the base kernel. 
      inline Side_of_oriented_sphere_3(const Self& K)
	: m_K(K)
      {
      }

    public:
  
      //! \brief Find the side of the 3D oriented sphere defined by p, q, r that contains t.
      //! \details If three of the points on the sphere and the query
      //! point the intersection of at least 2 common spheres, there are
      //! coplanar. If not, a functor from the CGAL library allows to
      //! find the side.
      inline result_type operator()(const Point_3& p, const Point_3& q,
				    const Point_3& r, const Point_3& s, const Point_3& t)const
      {
	// This is a bit harder than expected .-) 
	// if 4 points (not the first 4) are co-spherical then the 5th point does not matter either 
    
	// the first points are not allowed to lie on the same circle 
	CGAL_precondition(Point_3::number_of_common_spheres(p,q,r,s) <= 2);
	if( Point_3::number_of_common_spheres(p,q,r,t) >= 2 ) return CGAL::ZERO; 
	if( Point_3::number_of_common_spheres(p,q,t,s) >= 2 ) return CGAL::ZERO; 
	if( Point_3::number_of_common_spheres(p,t,r,s) >= 2 ) return CGAL::ZERO; 
	if( Point_3::number_of_common_spheres(t,q,r,s) >= 2 ) return CGAL::ZERO; 

	result_type result;
	if(Point_3::number_of_common_spheres(p,q,r,s,t) >=1 )
	  result = CGAL::ZERO ; 
	else
	  result = 
	    this->m_K.old_kernel().side_of_oriented_sphere_3_object()(p,q,r,s,t);
      
	return result; 
      }
    
    };//end class Side_of_oriented_sphere_3

    template <class Kernel, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base<Kernel, BasicKernel, SphereRep>::
      Orientation_3
    {

    public:

      //! Result type of the base functor.
      typedef typename BasicKernel::Orientation_3::result_type result_type;

    private:

      //! Reference to the base of the dtv kernel
      const Self& m_K; 

    public:

      //! Force the construction of the functor by initializing with the base of the base kernel. 
      inline Orientation_3(const Self& K)
	: m_K(K)
      {
      }

    public:
  
      //! \brief  Find the orientation of a circle in 3D defined by p, q, r w.r.t s.
      //! \details If the four points are the intersection of at least 2 common
      //! spheres, there are coplanar. If not, a functor from the CGAL library
      //! allows to find the orientation.
      inline result_type operator()(const Point_3& p, const Point_3& q,
				    const Point_3& r, const Point_3& s)const 
      {

	result_type result;
	// the points are in the same plane if the set of common spheres is >= 2 
	if (Point_3::number_of_common_spheres(p,q,r,s) >= 2 )
	  result = CGAL::ZERO; 
	else
	  result = this->m_K.old_kernel().orientation_3_object()(p,q,r,s);
	
	return result; 
      }
    
    };//end class Orientation_3

    template <class Kernel, class BasicKernel, class SphereRep>  
    class T_Delaunay_triangulation_spherical_traits_3_base<Kernel, BasicKernel, SphereRep>::
      Coplanar_side_of_bounded_circle_3
    {

    public:

      //! Result type of the base functor.
      typedef typename BasicKernel::Coplanar_side_of_bounded_circle_3::result_type result_type;

    private:

      //! Reference to the base of the dtv kernel
      const Self& m_K; 

    public:

      //! Force the construction of the functor by initializing with the base of the base kernel. 
      inline Coplanar_side_of_bounded_circle_3(const Self& K)
	: m_K(K)
      {
      }

    public:
  
      //! \brief Find the bounded side of the 3D circle defined by p, q, r which s lies. 
      //! \details If the four points are the intersection of at least 2 common
      //! spheres, there are coplanar. If not, a functor from the CGAL library
      //! allows to compute the bounded side.
      inline result_type operator()(const Point_3& p, const Point_3& q,
				    const Point_3& r, const Point_3& s)const 
      { 
	result_type result;
	// the points are in the same plane if the set of common spheres is >= 2 
	if (Point_3::number_of_common_spheres(p,q,r,s) >= 2 ){
	  result = CGAL::ON_BOUNDARY; 
	}else{
	  result = this->m_K.old_kernel().coplanar_side_of_bounded_circle_3_object()(p,q,r,s);
	}

	return result; 
      }
    
    };//end class Coplanar_side_of_bounded_circle_3

    template <class K, class BasicKernel, class SphereRep>  
    template < class Kernel2 >
    class T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
      Base
    {

    public:

      typedef T_Delaunay_triangulation_spherical_traits_3_base<Kernel2, BasicKernel,SphereRep>  Type;     

    };//end class Base

    template <class K, class BasicKernel, class SphereRep>  
    const typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::BaseK&
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    old_kernel(void)const
    {
      return this->m_old_kernel;
    }

    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::Construct_point_3
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    construct_point_3_object(void)const
    {
      return Construct_point_3();
    }

    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::Construct_bbox_3
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    construct_bbox_3_object(void)const
    {
      return Construct_bbox_3(); 
    }
  
    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>:: 
    Construct_cartesian_const_iterator_3
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    construct_cartesian_const_iterator_3_object(void)const
    { 
      return Construct_cartesian_const_iterator_3(); 
    }

    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>:: 
    Side_of_oriented_sphere_3
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    side_of_oriented_sphere_3_object(void)const
    { 
      return Side_of_oriented_sphere_3(*this); 
    }
  
    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::Orientation_3
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    orientation_3_object(void)const
    {
      return Orientation_3(*this); 
    }

    template <class K, class BasicKernel, class SphereRep>  
    typename T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    Coplanar_side_of_bounded_circle_3 
    T_Delaunay_triangulation_spherical_traits_3_base< K, BasicKernel, SphereRep>::
    coplanar_side_of_bounded_circle_3_object(void)const
    { 
      return Coplanar_side_of_bounded_circle_3(*this); 
    }
  
  }//end namespace GT
  
}//end namespace SBL

#endif
