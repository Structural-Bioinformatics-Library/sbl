#ifndef _SBL_GT_CONVERTER_GEOMETRIC_OBJECTS_3_TO_INTERVAL_HPP_
#define _SBL_GT_CONVERTER_GEOMETRIC_OBJECTS_3_TO_INTERVAL_HPP_

//todo: rename to Geometric_converter_across_kernels
//todo: suffix with input or output for types

namespace SBL
{

  namespace GT
  {

    template <class GeometricIntervalKernel3>
    class T_Converter_geometric_objects_3_to_interval
    {

      //Types

    public:

      typedef T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3> Self;

      typedef typename GeometricIntervalKernel3::FT                                 FT;

      struct FT_converter;

      typedef typename GeometricIntervalKernel3::Vector_3                           Vector_3;

      struct Vector_3_converter;

      typedef typename GeometricIntervalKernel3::Point_3                            Point_3;

      struct Point_3_converter;

      typedef typename GeometricIntervalKernel3::Sphere_3                           Sphere_3;

      struct Sphere_3_converter;

      typedef typename GeometricIntervalKernel3::Plane_3                            Plane_3;

      struct Plane_3_converter;

      typedef typename GeometricIntervalKernel3::Circle_3                           Circle_3;

      struct Circle_3_converter;


    };//end class Converter_geometric_objects_3_to_interval

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      FT_converter
    {

      template <class NT>
      inline FT operator()(const NT& value)const
      {
	return CGAL::to_interval(value);
      }

      inline const FT& operator()(const FT& value)const
      {
	return value;
      }

    };//end struct FT_converter

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      Point_3_converter
    {

    private:

      FT_converter m_ft_converter;

    public:

      template <class Point3>
      inline Point_3 operator()(const Point3& p)const
      {
	return Point_3(this->m_ft_converter(p.x()), 
		       this->m_ft_converter(p.y()), 
		       this->m_ft_converter(p.z()));
      }

      inline const Point_3& operator()(const Point_3& p)const
      {
	return p;
      }

    };//end struct Point_3_converter

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      Vector_3_converter
    {

    private:

      FT_converter m_ft_converter;

    public:

      template <class Vector3>
      inline Vector_3 operator()(const Vector3& v)const
      {
	return Vector_3(this->m_ft_converter(v[0]), 
			this->m_ft_converter(v[1]), 
			this->m_ft_converter(v[2]));
      }

      inline const Vector_3& operator()(const Vector_3& v)const
      {
	return v;
      }

    };//end struct Vector_3_converter

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      Sphere_3_converter
    {

    private:

      FT_converter m_ft_converter;

      Point_3_converter m_point_3_converter;

    public:

      template <class Sphere3>
      inline Sphere_3 operator()(const Sphere3& s)const
      {
	return Sphere_3(this->m_point_3_converter(s.center()),
			this->m_ft_converter(s.squared_radius()));
      }

      inline const Sphere_3& operator()(const Sphere_3& s)const
      {
	return s;
      }

    };//end struct Sphere_3_converter

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      Plane_3_converter
    {

    private:

      FT_converter m_ft_converter;

    public:

      template <class Plane3>
      inline Plane_3 operator()(const Plane3& p)const
      {
	return Plane_3(this->m_ft_converter(p.a()),
		       this->m_ft_converter(p.b()),
		       this->m_ft_converter(p.c()),
		       this->m_ft_converter(p.d()));
      }

      inline const Plane_3& operator()(const Plane_3& p)const
      {
	return p;
      }

    };//end struct Plane_3_converter

    template <class GeometricIntervalKernel3>
    struct T_Converter_geometric_objects_3_to_interval<GeometricIntervalKernel3>::
      Circle_3_converter
    {

    private:

      FT_converter      m_ft_converter;

      Point_3_converter m_point_3_converter;

      Plane_3_converter m_plane_3_converter;

    public:

      template <class Circle3>
      inline Circle_3 operator()(const Circle3& c)const
      {
	return Circle_3(this->m_point_3_converter(c.center()),
			this->m_ft_converter(c.squared_radius()),
			this->m_plane_3_converter(c.supporting_plane()));
      }

      inline const Circle_3& operator()(const Circle_3& c)const
      {
	return c;
      }

    };//end struct Circle_3_converter

  }//end namespace GT

}//end namespace SBL

#endif
