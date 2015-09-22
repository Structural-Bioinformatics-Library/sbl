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
#ifndef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#define _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_

/** \file Spherical_kernel_extension_3.hpp
   \brief Traits class extending the 3D Spherical kernel of CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _CGAL_ENUM_H_
#define _CGAL_ENUM_H_
#include <CGAL/enum.h>
#endif

#ifndef _CGAL_OBJECT_H_
#define _CGAL_OBJECT_H_
#include <CGAL/Object.h>
#endif

#ifndef _CGAL_NT_CONVERTER_H_
#define _CGAL_NT_CONVERTER_H_
#include <CGAL/NT_converter.h>
#endif

#ifndef _CGAL_SQRT_EXTENSION_H_
#define _CGAL_SQRT_EXTENSION_H_
#include <CGAL/Sqrt_extension.h>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class SphericalKernel> class T_Spherical_kernel_extension_3;

    /**
       \sbl_add_package_main_class{Spherical_kernel_extension_3, T_Spherical_kernel_extension_3,
       Extension completing the 3D Spherical kernel of CGAL. ,

       \details In particular\, it defines the objects and constructions
       for testing orientation of circular arcs on a sphere.

       \tparam SphericalKernel Representation of a 3D Geometric kernel with computation on a sphere.
       }
    */
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3
    {
      
    public:

      typedef T_Spherical_kernel_extension_3<SphericalKernel> Self;

      //! @}
      //! \name Constant Size Objects
      //! @{
      
    public:

      //! Representation of a point in the 3D Spherical kernel.
      typedef typename SphericalKernel::Point_3                   Point_3;

      //! Representation of a sphere in the 3D Spherical kernel.
      typedef typename SphericalKernel::Sphere_3                  Sphere_3;

      //! @}
      //! \internal
      //! \name Constant Size Objects
      //! @{
      
    public:

      //! \internal
      //! \brief Representation of a point, intersection of 3 spheres, with degree 2 algebraic coordinates. 
      typedef typename SphericalKernel::
      Circular_arc_point_3                                        Circular_arc_point_3;

      //! \internal
      //! \brief Representation of a circular arc bounding a circle in 3D.
      typedef typename SphericalKernel::
      Circular_arc_3                                              Circular_arc_3;

      //! \internal
      //! \brief A vector whose coordinates are degree 2 algebraic numbers.
      typedef std::vector<typename SphericalKernel::Root_of_2>    Circular_arc_vector_3;

      //! \internal
      //! \brief A plane whose coordinates are degree 2 algebraic numbers.
      typedef std::vector<typename SphericalKernel::Root_of_2>    Circular_arc_plane_3;

      //! @}
      //! \name Constructions
      //! @{

    public:

      //! Construct the vector between two 3D points with degree two algebraic coordinates.
      class Construct_circular_arc_vector_3;

      //! Construct the cross product of two vectors with degree two algebraic coordinates.
      class Construct_cross_product_3;

      //! Construct a tangent vector to the circle intersection of two spheres, at a point on the circle, oriented w.r.t the first sphere.
      class Construct_tangent_vector_3;

      //! Construct the tangent plane to a sphere at a point on its boundary.
      class Construct_tangent_plane_3;

      //! Construct the intersection point of three spheres
      //! that does not belong to the same side of the plane of the
      //! centers than a given point.
      class Construct_circular_arc_point_3;

      template <class InexactFT = double>
      class T_Construct_circular_arc_oriented_angle_3;

      template <class InexactFT = double>
      class T_Construct_circular_arc_squared_length_3;

      //! @}
      //! \name Predicates
      //! @{

    public:

      //! Check that an oriented edge and a point on the circular arc represented by this edge defines a counter clockwise orientation.
      class Is_counter_clockwise_oriented;

      //! Return the orientation of a point or a vector w.r.t a plane.
      class Side_of_plane_3;

      //! Orientation predicate allowing input numbers as Root_of_2.
      class Orientation_with_roots_3;

      //! Returns a sign that is negative if the input circular arc is the largest one, positive if its opposite, and 0 if its angle is PI.
      class Is_largest_circular_arc_3;

      //! @}

    };//en class T_Spherical_kernel_extension_3;

    //Implementation

    //! \internal
    //! \brief Construct the vector from the center of a sphere to the center of a second sphere.
    template<class Sphericalkernel>
    class T_Spherical_kernel_extension_3<Sphericalkernel>::Construct_circular_arc_vector_3
    {

      //! \name Public Types
      //! @{
      
    public:

      //! Output type of the functor, a vector in the 3D Spherical kernel.
      typedef Circular_arc_vector_3        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! Construct the vector from the center p of a sphere to the center q of a second sphere.
      template <class PointType1, class PointType2>
      result_type operator()(const PointType1& p, const PointType2& q)const
      {
	result_type V;
	V.reserve(3);
	V.resize(3);
	V[0] = (q.x() - p.x());
	V[1] = (q.y() - p.y());
	V[2] = (q.z() - p.z());
	return V;
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Construct_circular_arc_vector_3

    //! \internal
    //! \brief Construct the mixed product of two vectors with degree two algebraic coordinates.
    template<class Sphericalkernel>
    class T_Spherical_kernel_extension_3<Sphericalkernel>::Construct_cross_product_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef Circular_arc_vector_3        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct the mixed product of two vectors with degree two algebraic coordinates.
      //! \pre Extensions of coordinates of vectors are the same.
      result_type operator()(const Circular_arc_vector_3& U, const Circular_arc_vector_3& V)const
      {
	result_type W;
	W.reserve(3);
	W.resize(3);
	W[0] = U[1]*V[2] - U[2]*V[1];
	W[1] = U[2]*V[0] - U[0]*V[2];
	W[2] = U[0]*V[1] - U[1]*V[0];
	return W;
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Construct_cross_product_3

    //! \internal
    //! \brief Construct a tangent vector to the circle intersection of two spheres, at a point on the circle, oriented w.r.t the first sphere.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Construct_tangent_vector_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef Circular_arc_vector_3        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct a tangent vector to the circle intersection of two spheres, at a point on the circle, oriented w.r.t the first sphere on the left.
      //! \pre S_ref and S intersect on a circle.
      //! \pre p belongs to the circle intersection of S_ref and S.
      result_type operator()(const Sphere_3& S_1, const Sphere_3& S_2, 
			     const Circular_arc_point_3& p)const
      {
	//the vector from the center of C to p.
	Circular_arc_vector_3 V_1 = Construct_circular_arc_vector_3()
	  (typename SphericalKernel::Circle_3(S_1, S_2).center(), p);

	//the vector of centers from S_1 to S_2.
	Circular_arc_vector_3 V_2 = Construct_circular_arc_vector_3()(S_1.center(), S_2.center());

	return Construct_cross_product_3()(V_1, V_2);
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Construct_tangent_vector_3

    //! \internal
    //! \brief Construct the plane orthogonal to a sphere S at a point p.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Construct_tangent_plane_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef Circular_arc_plane_3        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct the plane orthogonal to a sphere S at a point p.
      result_type operator()(const Sphere_3& S, const Circular_arc_point_3& p)const
      {
	result_type P;
	P.reserve(4);
	P.resize(4);
	Circular_arc_vector_3 V = Construct_circular_arc_vector_3()(S.center(), p);
	P[0] = V[0];
	P[1] = V[1];
	P[2] = V[2];
	P[3] = -(V[0]*p.x() + V[1]*p.y() + V[2]*p.z());
	return P;
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Construct_tangent_plane_3   

    //! \internal
    //! \brief Construct the intersection point of three spheres that does not belong to the same side of the plane of the centers than a given a point.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Construct_circular_arc_point_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef Circular_arc_point_3        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct the intersection point of S_1, S_2 and S_3 that does not belong to the same side of the plane of the centers than p_ref.
      //! \pre S_1, S_2 and S_3 intersect at one or two points.
      template <class Point>
      result_type operator()(const Sphere_3& S_1, 
			     const Sphere_3& S_2, 
			     const Sphere_3& S_3,
			     const Point& p_ref)const
      {
	std::vector<CGAL::Object> intersecs;
	typename SphericalKernel::Intersect_3()(S_1, S_2, S_3, std::back_inserter(intersecs));
	assert(!intersecs.empty());
	assert(intersecs.size() <= 2);
	typename SphericalKernel::Plane_3 P(S_1.center(), S_2.center(), S_3.center());
	for(unsigned i = 0; i < intersecs.size(); i++)
	  {
	    Circular_arc_point_3 q = CGAL::object_cast
	      <std::pair<Circular_arc_point_3, unsigned> >(intersecs[i]).first;
	    typename SphericalKernel:: Root_of_2 
	      side_q = q.x()*P.a() + q.y()*P.b() + q.z()*P.c() + P.d();
	    typename SphericalKernel::FT
	      side_p_ref = p_ref.x()*P.a() + p_ref.y()*P.b() + p_ref.z()*P.c() + P.d();

	    if((side_p_ref == 0 && side_q == 0) || side_p_ref*side_q > 0)
	      return q;
	  }

	assert(false);
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Construct_circular_arc_point_3

    //! \internal
    //! \brief Construct the oriented angle of an oriented circular arc.
    template<class SphericalKernel>
    template <class InexactFT>
    class T_Spherical_kernel_extension_3<SphericalKernel>::T_Construct_circular_arc_oriented_angle_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef InexactFT  result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct the oriented angle of an oriented circular arc C.
      result_type operator()(const typename SphericalKernel::Circular_arc_3& C)const
      {
	Trigonometric_interval_kernel::Get_arc_cosinus acos;
	Trigonometric_interval_kernel::Multiply_by_pi by_pi;

        if(C.is_full())
	  return by_pi(2);
	
	// typename CGAL::NT_converter<typename SphericalKernel::Root_of_2 , InexactFT > converter;
	// InexactFT x1 = converter(C.source().x());
	// InexactFT y1 = converter(C.source().y());
	// InexactFT z1 = converter(C.source().z());
	// InexactFT x2 = converter(C.target().x());
	// InexactFT y2 = converter(C.target().y());
	// InexactFT z2 = converter(C.target().z());
	// InexactFT dx = x2-x1;
	// InexactFT dy = y2-y1;
	// InexactFT dz = z2-z1;
	// InexactFT d_sq = dx*dx + dy*dy + dz*dz;
	// InexactFT r_sq = converter(C.squared_radius());

	// InexactFT ac_ang = acos(0.5 * CGAL::sqrt(d_sq / r_sq));
	// InexactFT as_ang = (by_pi(0.5) - ac_ang);
	// InexactFT ap_ang = 2 * as_ang;

      	// //Patch considering the orientation of the supporting circle
      	// typename SphericalKernel::Plane_3 P = C.supporting_plane();
      	// CGAL::Sign sign;
      	// if(P.a() > 0 || (P.a() == 0 && P.b() > 0) || (P.a() == 0 && P.b() == 0 && P.c() > 0))
      	//   sign = CGAL::POSITIVE;
      	// else
      	//   sign = CGAL::NEGATIVE;

        // if(C.sign_cross_product() == CGAL::NEGATIVE)
	//   return sign*(by_pi(2) - ap_ang);
        // else
	//   return sign*ap_ang;
	
	typename CGAL::NT_converter<typename SphericalKernel::Root_of_2 , InexactFT > converter;
	InexactFT xp = converter(C.source().x());
	InexactFT yp = converter(C.source().y());
	InexactFT zp = converter(C.source().z());
	InexactFT xq = converter(C.target().x());
	InexactFT yq = converter(C.target().y());
	InexactFT zq = converter(C.target().z());
	InexactFT xo = converter(C.supporting_circle().center().x());
	InexactFT yo = converter(C.supporting_circle().center().y());
	InexactFT zo = converter(C.supporting_circle().center().z());
	InexactFT opx = xp-xo;
	InexactFT opy = yp-yo;
	InexactFT opz = zp-zo;
	InexactFT oqx = xq-xo;
	InexactFT oqy = yq-yo;
	InexactFT oqz = zq-zo;
	InexactFT d_sq = opx*oqx + opy*oqy + opz*oqz;
	InexactFT r_sq = converter(C.squared_radius());

	InexactFT angle = acos(d_sq / r_sq);

      	//Patch considering the orientation of the supporting circle
      	typename SphericalKernel::Plane_3 P = C.supporting_plane();
      	CGAL::Sign sign;
      	if(P.a() > 0 || (P.a() == 0 && P.b() > 0) || (P.a() == 0 && P.b() == 0 && P.c() > 0))
      	  sign = CGAL::POSITIVE;
      	else
      	  sign = CGAL::NEGATIVE;

        if(C.sign_cross_product() == CGAL::NEGATIVE)
	  return sign*(by_pi(2) - angle);
        else
	  return sign*angle;

      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::T_Construct_circular_arc_oriented_angle_3

    //! \internal
    //! \brief Construct the squared length of an oriented circular arc.
    template<class SphericalKernel>
    template <class InexactFT>
    class T_Spherical_kernel_extension_3<SphericalKernel>::T_Construct_circular_arc_squared_length_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef InexactFT  result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Construct the oriented angle of an oriented circular arc C.
      result_type operator()(const typename SphericalKernel::Circular_arc_3& C)const
      {
	typename CGAL::NT_converter<typename SphericalKernel::Root_of_2 , InexactFT > converter;
	Trigonometric_interval_kernel::Multiply_by_pi by_pi;
	InexactFT angle = T_Construct_circular_arc_oriented_angle_3<InexactFT>()(C);
	if(angle < 0)
	  angle = by_pi(2) + angle;
	return angle * angle * converter(C.squared_radius());
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::T_Construct_circular_arc_squared_length_3

    //! \internal
    //! \brief Return the orientation of a point or a vector w.r.t a plane.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Side_of_plane_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef CGAL::Oriented_side        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      //! \brief Predicate for a vector.
      //! \pre Coordinates have the same extension.
      result_type operator()(const Circular_arc_plane_3& P, const Circular_arc_vector_3& V)const
      {
	typename SphericalKernel::Root_of_2 value = P[0]*V[0] + P[1]*V[1] + P[2]*V[2];
	if(value < 0)
	  return CGAL::ON_NEGATIVE_SIDE;
	else if(0 < value)
	  return CGAL::ON_POSITIVE_SIDE;
	else
	  return CGAL::ON_ORIENTED_BOUNDARY;
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Side_of_plane_3  

    //! \brief Check that an oriented edge and a point on the circular arc represented by this edge defines a counter clockwise orientation.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Is_counter_clockwise_oriented
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef bool        result_type;

      //! @}
      //! \name Functors
      //! @{
      
    public:

      //! \brief Check that a circular arc is counter-clockwise oriented.
      //! \details The circular arc is defined by the intersection
      //! circle of S_1 and S_2, and its source point at the
      //! intersection of S_1, S_2 and S_3 that is on the same side of
      //! the plane of the centers of the spheres than p_ref.
      //! \pre S_1 and S_2 intersection on a circle.
      //! \pre S_1, S_2 and S_3 intersect on one or two points.
      //! \pre if there are two intersection points, p_ref is not on the plane of the centers of S_1, S_2 and S_3.
      template <class Point>
      result_type operator()(const Sphere_3& S_1, 
			     const Sphere_3& S_2,
			     const Sphere_3& S_3,
			     const Point& p_ref)const
      {
	Circular_arc_point_3 p = Construct_circular_arc_point_3()(S_1, S_2, S_3, p_ref);

	Circular_arc_plane_3 P = Construct_tangent_plane_3()(S_3, p);

	Circular_arc_vector_3 V = Construct_circular_arc_vector_3()(p, S_3.center());

	Circular_arc_vector_3 T = Construct_tangent_vector_3()(S_1, S_2, p);

	return Side_of_plane_3()(P, V) != Side_of_plane_3()(P, T);
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Is_counter_clockwise_oriented  
    
      //! Orientation predicate allowing input numbers as Root_of_2.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Orientation_with_roots_3
    {

    public:
    
      template <class Point3>
      inline CGAL::Sign operator()(const Point3& p, const Point3& q, const Point3& r, const Point3& s)const
      {
	return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		       q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		       q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
      }
    
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, const CircularArcPoint3& q, const Point3& r, const Point3& s)const
      {
	return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		       q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		       q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
      }
      
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, const Point3& q, const CircularArcPoint3& r, const Point3& s)const
      {
	return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		       q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		       q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
      }

    
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, const CircularArcPoint3& q, const CircularArcPoint3& r, const Point3& s)const
      {
	return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		       q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		       q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
      }

      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, const FT1& a01, const FT2& a02,
				   const FT1& a10, const FT1& a11, const FT2& a12,
				   const FT1& a20, const FT1& a21, const FT2& a22)const
      {
	return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
      }

      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, const FT2& a01, const FT2& a02,
				   const FT1& a10, const FT2& a11, const FT2& a12,
				   const FT1& a20, const FT2& a21, const FT2& a22)const
      {
	return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
      }
      
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT2& a00, const FT1& a01, const FT2& a02,
				   const FT2& a10, const FT1& a11, const FT2& a12,
				   const FT2& a20, const FT1& a21, const FT2& a22)const
      {
	return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
      }

      template <class FT>
      inline CGAL::Sign operator()(const FT& a00, const FT& a01, const FT& a02,
				   const FT& a10, const FT& a11, const FT& a12,
				   const FT& a20, const FT& a21, const FT& a22)const
      {
	return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
      }

      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01, const FT1& a02,
				   const FT1& a10, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11, const FT1& a12,
				   const FT1& a20, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21, const FT1& a22)const
      {
	return (*this)(CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a00), a01, a02,
		       CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a10), a11, a12,
		       CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a20), a21, a22);
      }

      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
				   const FT1& a01, const FT1& a02,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
				   const FT1& a11, const FT1& a12,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
				   const FT1& a21, const FT1& a22)const
      {
	return (*this)(a00, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a01), a02,
		       a10, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a11), a12,
		       a20, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a21), a22);
      }

      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01,
				   const FT1& a02,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11,
				   const FT1& a12,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21,
				   const FT1& a22)const
      {
	typedef CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> > Sqrt_extension;
	assert((a00.root() == a10.root() || !a00.is_extended() || !a10.is_extended()) &&
	       (a00.root() == a20.root() || !a00.is_extended() || !a20.is_extended()) &&
	       (a10.root() == a20.root() || !a10.is_extended() || !a20.is_extended()));
	assert((a01.root() == a11.root() || !a01.is_extended() || !a11.is_extended()) &&
	       (a01.root() == a21.root() || !a01.is_extended() || !a21.is_extended()) &&
	       (a11.root() == a21.root() || !a11.is_extended() || !a21.is_extended()));
    
	Sqrt_extension m0 = a11*a22 - a21*a12;
	Sqrt_extension m1 = a01*a22 - a02*a21;
	Sqrt_extension m2 = a01*a12 - a02*a11;

	boost::tuple<FT2,FT2,FT2,FT2> t0 = this->template multiply_sqrt_extensions<FT2>(a00, m0);
	boost::tuple<FT2,FT2,FT2,FT2> t1 = this->template multiply_sqrt_extensions<FT2>(a10, m1);
	boost::tuple<FT2,FT2,FT2,FT2> t2 = this->template multiply_sqrt_extensions<FT2>(a20, m2);
    
	FT2 a = t0.template get<0>() - t1.template get<0>() + t2.template get<0>();
	FT2 b = t0.template get<1>() - t1.template get<1>() + t2.template get<1>();
	FT2 c = t0.template get<2>() - t1.template get<2>() + t2.template get<2>();
	FT2 d = t0.template get<3>() - t1.template get<3>() + t2.template get<3>();

	Sqrt_extension pr1(FT2(0), b, a00.root());
	Sqrt_extension pr2(FT2(0), c, m0.root());
	Sqrt_extension pr12(FT2(0), d, a00.root()*m0.root());
  
	CGAL::Sign sign_of_a = CGAL::sign(a);
	CGAL::Sign sign_of_b = CGAL::sign(b);
	CGAL::Sign sign_of_c = CGAL::sign(c);
	CGAL::Sign sign_of_d = CGAL::sign(d);
  
	unsigned nb_plus=
	  (sign_of_a == CGAL::POSITIVE ? 1 : 0) +
	  (sign_of_b == CGAL::POSITIVE ? 1 : 0) +
	  (sign_of_c == CGAL::POSITIVE ? 1 : 0) +
	  (sign_of_d == CGAL::POSITIVE ? 1 : 0);  
    
	unsigned nb_zero=
	  (sign_of_a == CGAL::ZERO ? 1 : 0) +
	  (sign_of_b == CGAL::ZERO ? 1 : 0) +
	  (sign_of_c == CGAL::ZERO ? 1 : 0) +
	  (sign_of_d == CGAL::ZERO ? 1 : 0);
    
	switch(nb_zero)
	  {
	  case 4:
	    return CGAL::ZERO;
	  case 3:
	    return nb_plus == 0 ? CGAL::NEGATIVE : CGAL::POSITIVE;
	  case 2:
	    switch(nb_plus)
	      {
	      case 0:
		return CGAL::NEGATIVE;
	      case 1:
		{
		  CGAL::Sign current_sign = CGAL::POSITIVE;
		  if (sign_of_a == CGAL::ZERO) {sign_of_a=current_sign; current_sign=CGAL::NEGATIVE;}
		  if (sign_of_b == CGAL::ZERO) {sign_of_b=current_sign; current_sign=CGAL::NEGATIVE;}
		  if (sign_of_c == CGAL::ZERO) {sign_of_c=current_sign; current_sign=CGAL::NEGATIVE;}
		  if (sign_of_d == CGAL::ZERO) {sign_of_d=current_sign; assert(current_sign==CGAL::NEGATIVE);}
		  nb_plus=2;
		}
		break;
	      case 2:
		return CGAL::POSITIVE;
	      default: assert(false);
	      }
	    break;
	  case 1:
	    switch(nb_plus){
	    case 0:
	      return CGAL::NEGATIVE;
	    case 1:
	      nb_plus=2;
	      if (sign_of_a==CGAL::ZERO) {sign_of_a=CGAL::POSITIVE; break;}
	      if (sign_of_b==CGAL::ZERO) {sign_of_b=CGAL::POSITIVE; break;}
	      if (sign_of_c==CGAL::ZERO) {sign_of_c=CGAL::POSITIVE; break;}
	      CGAL_precondition(sign_of_d==CGAL::ZERO);
	      sign_of_d=CGAL::POSITIVE; 
	      break;
	    case 2:
	      if (sign_of_a==CGAL::ZERO) {sign_of_a=CGAL::NEGATIVE; break;}
	      if (sign_of_b==CGAL::ZERO) {sign_of_b=CGAL::NEGATIVE; break;}
	      if (sign_of_c==CGAL::ZERO) {sign_of_c=CGAL::NEGATIVE; break;}
	      CGAL_precondition(sign_of_d==CGAL::ZERO);
	      sign_of_d=CGAL::NEGATIVE; 
	      break;
	    default:
	      CGAL_precondition(nb_plus==3);
	      return CGAL::POSITIVE;
	    }
	    break;
	  default:
	    CGAL_precondition(nb_zero==0);
	  }

	if (nb_plus == 4 || nb_plus == 0)
	  return nb_plus == 0 ? CGAL::NEGATIVE : CGAL::POSITIVE;
    
	if (nb_plus == 2)
	  {
	    if(sign_of_a == sign_of_b)
	      return sign_of_a *
		CGAL::compare(Sqrt_extension(a*a+b*b*a00.root(),2*a*b,a00.root()), 
			      Sqrt_extension(c*c*m0.root()+d*d*a00.root()*m0.root(),2*c*d*m0.root(),a00.root())
			      );
	    if ( sign_of_a==sign_of_c )
	      return sign_of_a *
		CGAL::compare(Sqrt_extension(a*a+c*c*m0.root(),2*a*c-2*b*d*a00.root(),m0.root()), 
			      Sqrt_extension(b*b*a00.root(),d*d,a00.root()*m0.root())
			      );
	    CGAL_precondition( sign_of_a==sign_of_d );
	    return sign_of_a*
	      CGAL::compare(Sqrt_extension(a*a+d*d+a00.root()*m0.root(),2*a*d,a00.root()*m0.root()),
			    Sqrt_extension(b*b*a00.root()+c*c*m0.root(),2*b*c,a00.root()*m0.root())
			    );
	  }
    
	CGAL_precondition(nb_plus==3 || nb_plus==1);
	CGAL_precondition(nb_zero==0);
    
	if (sign_of_a==sign_of_b && sign_of_a==sign_of_c){
	  Sqrt_extension exp1(d*d*a00.root()*m0.root()-a*a-b*b*a00.root()-c*c*m0.root(),
			      -2*b*c,
			      a00.root()*m0.root());
	  Sqrt_extension exp21(FT2(0),2*a*b,a00.root());
	  Sqrt_extension exp22(FT2(0),-2*a*c,m0.root());
      
	  CGAL::Sign sign_of_exp1 = CGAL::sign(exp1);
	  CGAL::Sign sign_of_exp21_22 = CGAL::compare(exp21,exp22);
	  if(sign_of_exp1 != sign_of_exp21_22)
	    return sign_of_d*sign_of_exp1;
	  Sqrt_extension sq_exp2=a_minus_b_squared(exp21,exp22);
	  CGAL::Sign sign_of_sexp1_sexp2 = CGAL::compare(CGAL::square(exp1),sq_exp2);
	  return sign_of_d*sign_of_exp1*sign_of_sexp1_sexp2;
	}
	if (sign_of_a==sign_of_b && sign_of_a==sign_of_d){
	  Sqrt_extension exp1(c*c*m0.root()-a*a-b*b*a00.root()-d*d*a00.root()*m0.root(),
			      -2*a*d,
			      a00.root()*m0.root());
	  Sqrt_extension exp21(FT2(0),2*a*b,a00.root());
	  Sqrt_extension exp22(FT2(0),-2*b*d*a00.root(),m0.root());
      
	  return this->determine_sign(exp1, exp21, exp22, sign_of_c);   
	}
	if (sign_of_a==sign_of_c && sign_of_a==sign_of_d){
	  Sqrt_extension exp1(b*b*a00.root()-a*a-c*c*m0.root()-d*d*a00.root()*m0.root(),
			      -2*a*d,
			      a00.root()*m0.root());
	  Sqrt_extension exp21(FT2(0),2*a*c,m0.root());
	  Sqrt_extension exp22(FT2(0),-2*c*d*m0.root(),a00.root());
      
	  return this->determine_sign(exp1, exp21, exp22, sign_of_b);   
	}
	assert(sign_of_b==sign_of_c && sign_of_b==sign_of_d);
    
	Sqrt_extension exp1(a*a-b*b*a00.root()-c*c*m0.root()-d*d*a00.root()*m0.root(),
			    -2*b*c,
			    a00.root()*m0.root());
	Sqrt_extension exp21(FT2(0), 2*b*d*a00.root(), m0.root());
	Sqrt_extension exp22(FT2(0), -2*c*d*m0.root(), a00.root());
    
	return this->determine_sign(exp1, exp21, exp22, sign_of_a);   
      }

    private:

      template <class FT, class SqrtExtension>
      inline boost::tuple<FT, FT, FT, FT> multiply_sqrt_extensions(const SqrtExtension& x, const SqrtExtension& y)const
      {
	return boost::make_tuple(x.a0()*y.a0(),
				 x.a1()*y.a0(),
				 x.a0()*y.a1(),
				 x.a1()*y.a1());
      }

      template <class SqrtExtension>
      inline SqrtExtension a_minus_b_squared(const SqrtExtension& x, const SqrtExtension& y)const
      {
	assert(x.a0()==0 && y.a0()==0);
	
	return SqrtExtension(x.a1()*x.a1()*x.root()+y.a1()*y.a1()*y.root(),
			     -2*x.a1()*y.a1(),
			     x.root()*y.root());
      }

      template <class SqrtExtension>
      inline CGAL::Sign determine_sign(const SqrtExtension& x, const SqrtExtension& y, const SqrtExtension& z,
				       const CGAL::Sign& sign)const
      {
	CGAL::Sign sign_of_x = CGAL::sign(x);
	CGAL::Sign sign_of_yz = CGAL::compare(y, z);
	if(sign_of_x != sign_of_yz)
	  return sign*sign_of_x;
	SqrtExtension sq_yz = a_minus_b_squared(y, z);
	CGAL::Sign sign_of_syz = CGAL::compare(CGAL::square(x), sq_yz);
	return sign * sign_of_x * sign_of_syz; 
      }

    };//end  class T_Spherical_kernel_extension_3::Orientation_with_roots_3

      //! Returns a sign that is negative if the input circular arc is the largest one, positive if its opposite, and 0 if its angle is PI.
    template<class SphericalKernel>
    class T_Spherical_kernel_extension_3<SphericalKernel>::Is_largest_circular_arc_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef CGAL::Sign        result_type;

      //! @}
      //! \name Functors
      //! @{
      
    public:

      //! \brief Check that a circular arc represents the largest part of its supporting circle
      //! \details The 2 input spheres orientate the circular arc.
      result_type operator()(const Circular_arc_3& C, const Sphere_3& S_1, const Sphere_3& S_2)const
      {
	typename SphericalKernel::Root_of_2 xs = C.source().x() - C.center().x();
	typename SphericalKernel::Root_of_2 ys = C.source().y() - C.center().y();
	typename SphericalKernel::Root_of_2 zs = C.source().z() - C.center().z();
	typename SphericalKernel::Root_of_2 xt = C.target().x() - C.center().x();
	typename SphericalKernel::Root_of_2 yt = C.target().y() - C.center().y();
	typename SphericalKernel::Root_of_2 zt = C.target().z() - C.center().z();
	typename SphericalKernel::FT xa = S_2.center().x() - S_1.center().x();
	typename SphericalKernel::FT ya = S_2.center().y() - S_1.center().y();
	typename SphericalKernel::FT za = S_2.center().z() - S_1.center().z();

	return Orientation_with_roots_3()(xs, xt, xa, 
					  ys, yt, ya,
					  zs, zt, za);
      }

      //! @}

    };//end  class T_Spherical_kernel_extension_3::Is_largest_circular_arc_3

  }//end namespace GT

}//end namespace SBL

#endif
