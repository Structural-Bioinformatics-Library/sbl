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

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <typename SphericalKernel> class T_Spherical_kernel_extension_3;

    /**
       \addPackageComponent{Spherical_kernel_extension_3,
    
       \class T_Spherical_kernel_extension_3
     
       \brief Extension completing the 3D Spherical kernel of CGAL. 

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
      struct Construct_circular_arc_vector_3;

      //! Construct the cross product of two vectors with degree two algebraic coordinates.
      struct Construct_cross_product_3;

      //! Construct a tangent vector to the circle intersection of two spheres, at a point on the circle, oriented w.r.t the first sphere.
      struct Construct_tangent_vector_3;

      //! Construct the tangent plane to a sphere at a point on its boundary.
      struct Construct_tangent_plane_3;

      //! Construct the intersection point of three spheres
      //! that does not belong to the same side of the plane of the
      //! centers than a given point.
      struct Construct_circular_arc_point_3;

      template <class InexactFT = double>
      struct T_Construct_circular_arc_oriented_angle_3;

      template <class InexactFT = double>
      struct T_Construct_circular_arc_squared_length_3;

      //! @}
      //! \name Predicates
      //! @{

    public:

      //! Check that an oriented edge and a point on the circular arc represented by this edge defines a counter clockwise orientation.
      struct Is_counter_clockwise_oriented;

      //! Return the orientation of a point or a vector w.r.t a plane.
      struct Side_of_plane_3;

      //! @}

    };//en class T_Spherical_kernel_extension_3;

    //Implementation

    //! \internal
    //! \brief Construct the vector from the center of a sphere to the center of a second sphere.
    template<class Sphericalkernel>
    struct T_Spherical_kernel_extension_3<Sphericalkernel>::Construct_circular_arc_vector_3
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

    };//end  struct T_Spherical_kernel_extension_3::Construct_circular_arc_vector_3

    //! \internal
    //! \brief Construct the mixed product of two vectors with degree two algebraic coordinates.
    template<class Sphericalkernel>
    struct T_Spherical_kernel_extension_3<Sphericalkernel>::Construct_cross_product_3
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

    };//end  struct T_Spherical_kernel_extension_3::Construct_cross_product_3

    //! \internal
    //! \brief Construct a tangent vector to the circle intersection of two spheres, at a point on the circle, oriented w.r.t the first sphere.
    template<class SphericalKernel>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::Construct_tangent_vector_3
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

    };//end  struct T_Spherical_kernel_extension_3::Construct_tangent_vector_3

    //! \internal
    //! \brief Construct the plane orthogonal to a sphere S at a point p.
    template<class SphericalKernel>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::Construct_tangent_plane_3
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

    };//end  struct T_Spherical_kernel_extension_3::Construct_tangent_plane_3   

    //! \internal
    //! \brief Construct the intersection point of three spheres that does not belong to the same side of the plane of the centers than a given a point.
    template<class SphericalKernel>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::Construct_circular_arc_point_3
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

    };//end  struct T_Spherical_kernel_extension_3::Construct_circular_arc_point_3

    //! \internal
    //! \brief Construct the oriented angle of an oriented circular arc.
    template<class SphericalKernel>
    template <class InexactFT>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::T_Construct_circular_arc_oriented_angle_3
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
	typename CGAL::NT_converter<typename SphericalKernel::Root_of_2 , InexactFT > converter;
	InexactFT x1 = converter(C.source().x());
	InexactFT y1 = converter(C.source().y());
	InexactFT z1 = converter(C.source().z());
	InexactFT x2 = converter(C.target().x());
	InexactFT y2 = converter(C.target().y());
	InexactFT z2 = converter(C.target().z());
	InexactFT dx = x2-x1;
	InexactFT dy = y2-y1;
	InexactFT dz = z2-z1;
	InexactFT d_sq = dx*dx + dy*dy + dz*dz;
	InexactFT r_sq = converter(C.squared_radius());

	InexactFT ac_ang = acos(0.5 * CGAL::sqrt(d_sq / r_sq));
	InexactFT as_ang = (by_pi(0.5) - ac_ang);
	InexactFT ap_ang = 2 * as_ang;

      	//Patch considering the orientation of the supporting circle
      	typename SphericalKernel::Plane_3 P = C.supporting_plane();
      	CGAL::Sign sign;
      	if(P.a() > 0 || (P.a() == 0 && P.b() > 0) || (P.a() == 0 && P.b() == 0 && P.c() > 0))
      	  sign = CGAL::POSITIVE;
      	else
      	  sign = CGAL::NEGATIVE;

        if(C.sign_cross_product() == CGAL::NEGATIVE)
	  return sign*(by_pi(2) - ap_ang);
        else
	  return sign*ap_ang;

      }

      //! @}

    };//end  struct T_Spherical_kernel_extension_3::T_Construct_circular_arc_oriented_angle_3

    //! \internal
    //! \brief Construct the squared length of an oriented circular arc.
    template<class SphericalKernel>
    template <class InexactFT>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::T_Construct_circular_arc_squared_length_3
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

    };//end  struct T_Spherical_kernel_extension_3::T_Construct_circular_arc_squared_length_3

    //! \internal
    //! \brief Return the orientation of a point or a vector w.r.t a plane.
    template<class SphericalKernel>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::Side_of_plane_3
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

    };//end  struct T_Spherical_kernel_extension_3::Side_of_plane_3  

    //! \brief Check that an oriented edge and a point on the circular arc represented by this edge defines a counter clockwise orientation.
    template<class SphericalKernel>
    struct T_Spherical_kernel_extension_3<SphericalKernel>::Is_counter_clockwise_oriented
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

    };//end  struct T_Spherical_kernel_extension_3::Is_counter_clockwise_oriented  

  }//end namespace GT

}//end namespace SBL

#endif
