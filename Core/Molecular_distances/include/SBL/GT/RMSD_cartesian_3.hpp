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
#ifndef _SBL_GT_RMSD_CARTESIAN_3_HPP_
#define _SBL_GT_RMSD_CARTESIAN_3_HPP_

/** \file RMSD_cartesian_3.hpp
   \brief Models of distances between two point clouds in 3D
   \author T. Dreyfus and F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes 
    template <class GeometricKernel>
    class T_Squared_RMSD_cartesian_3;
    template <class GeometricKernel>
    class T_RMSD_cartesian_3;
    template <class GeometricKernel>
    class T_Squared_Least_RMSD_cartesian_3;
    template <class GeometricKernel>
    class T_Least_RMSD_cartesian_3;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Squared_RMSD_cartesian_3,
       Squared RMSD distance between two 3D point clouds,

       \details
      
       \tparam GeometricKernel Geometric Kernel defining 3d points

       }
    */
    template <class GeometricKernel>
    class T_Squared_RMSD_cartesian_3
    {

    public:
    
      typedef T_Squared_RMSD_cartesian_3<GeometricKernel> Self;

      typedef typename GeometricKernel::Point_3           Point;

      typedef typename GeometricKernel::FT                FT;

    public: 

      template <class InputIterator1, class InputIterator2>
      inline FT operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2)const;
    public: 

      template <class Point3Container>
      inline FT operator()(const Point3Container& points1, const Point3Container& points2)const;
  
    };//end class T_Squared_RMSD_cartesian_3

    /**
       \sbl_add_package_main_class{Molecular_distances, T_RMSD_cartesian_3,
       RMSD distance between two 3D point clouds,

       \details
      
       \tparam GeometricKernel Geometric Kernel defining 3d points
       }
    */
    template <class GeometricKernel>
    class T_RMSD_cartesian_3
    {

    public:
    
      typedef T_RMSD_cartesian_3<GeometricKernel> Self;

      typedef typename GeometricKernel::Point_3           Point;

      typedef typename GeometricKernel::FT                FT;

    private:

      typedef T_Squared_RMSD_cartesian_3<GeometricKernel> Squared_RMSD_cartesian_3;

    private:

      Squared_RMSD_cartesian_3 m_squared_distance;

    public: 

      template <class InputIterator1, class InputIterator2>
      inline FT operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2)const;
    public: 

      template <class Point3Container>
      inline FT operator()(const Point3Container& points1, const Point3Container& points2)const;
  
    };//end class T_RMSD_cartesian_3

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Squared_Least_RMSD_cartesian_3,
       Perform a 3D rigid registration between two 3D point clouds\, then computes the squared RMSD distance between the two aligned clouds ,

       \details
      
       \tparam GeometricKernel Geometric Kernel defining 3d points
       }
    */
    template <class GeometricKernel>
    class T_Squared_Least_RMSD_cartesian_3
    {

    public:
    
      typedef T_Squared_Least_RMSD_cartesian_3<GeometricKernel> Self;

      typedef typename GeometricKernel::Point_3           Point;

      typedef typename GeometricKernel::FT                FT;

    private:

      typedef T_Point_cloud_rigid_registration_3<FT>      Point_cloud_rigid_registration_3;

      typedef T_Squared_RMSD_cartesian_3<GeometricKernel> Squared_RMSD_cartesian_3;


    private:

      Squared_RMSD_cartesian_3         m_squared_distance;
      
    public: 

      template <class InputIterator1, class InputIterator2>
      inline FT operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2)const;
    public: 

      template <class Point3Container>
      inline FT operator()(const Point3Container& points1, const Point3Container& points2)const;
  
    };//end class T_Squared_Least_RMSD_cartesian_3

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Least_RMSD_cartesian_3,
       Perform a 3D rigid registration between two 3D point clouds\, then computes the RMSD distance between the two aligned clouds ,

       \details
      
       \tparam GeometricKernel Geometric Kernel defining 3d points
       }
    */
    template <class GeometricKernel>
    class T_Least_RMSD_cartesian_3
    {

    public:
    
      typedef T_Least_RMSD_cartesian_3<GeometricKernel>         Self;

      typedef typename GeometricKernel::Point_3                 Point;

      typedef typename GeometricKernel::FT                      FT;

    private:

      typedef T_Squared_Least_RMSD_cartesian_3<GeometricKernel> Squared_Least_RMSD_cartesian_3;


    private:

      Squared_Least_RMSD_cartesian_3  m_squared_distance;
      
    public: 

      template <class InputIterator1, class InputIterator2>
      inline FT operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2)const;
    public: 

      template <class Point3Container>
      inline FT operator()(const Point3Container& points1, const Point3Container& points2)const;
  
    };//end class T_Least_RMSD_cartesian_3

    //Implementation
  
    template <class GeometricKernel>
    template <class InputIterator1, class InputIterator2>
    typename T_Squared_RMSD_cartesian_3<GeometricKernel>::FT
    T_Squared_RMSD_cartesian_3<GeometricKernel>::operator()(InputIterator1 begin1, InputIterator1 end1,
							    InputIterator2 begin2, InputIterator2 end2)const
    {
      std::size_t n = std::distance(begin1, end1);
      assert(n == std::distance(begin2, end2));

      FT d = 0;
      for(; begin1 != end1 && begin2 != end2; ++begin1, ++begin2)
      	{
	  FT x = (*begin1).x() - (*begin2).x();
	  FT y = (*begin1).y() - (*begin2).y();
	  FT z = (*begin1).z() - (*begin2).z();
	  d += x*x + y*y + z*z;
      	}
      
      return d/n;	
    }
  
    template <class GeometricKernel>
    template <class Point3Container>
    typename T_Squared_RMSD_cartesian_3<GeometricKernel>::FT
    T_Squared_RMSD_cartesian_3<GeometricKernel>::operator()(const Point3Container& points1, const Point3Container& points2)const
    {
      return Self::operator()(points1.begin(), points1.end(), points2.begin(), points2.end());	
    }
  
    template <class GeometricKernel>
    template <class InputIterator1, class InputIterator2>
    typename T_RMSD_cartesian_3<GeometricKernel>::FT
    T_RMSD_cartesian_3<GeometricKernel>::operator()(InputIterator1 begin1, InputIterator1 end1,
						    InputIterator2 begin2, InputIterator2 end2)const
    {      
      return CGAL::sqrt(this->m_squared_distance(begin1, end1, begin2, end2));	
    }
  
    template <class GeometricKernel>
    template <class Point3Container>
    typename T_RMSD_cartesian_3<GeometricKernel>::FT
    T_RMSD_cartesian_3<GeometricKernel>::operator()(const Point3Container& points1, const Point3Container& points2)const
    {
      return CGAL::sqrt(this->m_squared_distance(points1, points2));		
    }
  
    template <class GeometricKernel>
    template <class InputIterator1, class InputIterator2>
    typename T_Squared_Least_RMSD_cartesian_3<GeometricKernel>::FT
    T_Squared_Least_RMSD_cartesian_3<GeometricKernel>::operator()(InputIterator1 begin1, InputIterator1 end1,
								  InputIterator2 begin2, InputIterator2 end2)const
    {

      Point_cloud_rigid_registration_3 registration;
      std::list<Point> points;
      registration(begin1, end1, begin2, end2, std::back_inserter(points));
      return this->m_squared_distance(begin1, end1, points.begin(), points.end());
    }
  
    template <class GeometricKernel>
    template <class Point3Container>
    typename T_Squared_Least_RMSD_cartesian_3<GeometricKernel>::FT
    T_Squared_Least_RMSD_cartesian_3<GeometricKernel>::operator()(const Point3Container& points1, const Point3Container& points2)const
    {
      return Self::operator()(points1.begin(), points1.end(), points2.begin(), points2.end());
    }
  
    template <class GeometricKernel>
    template <class InputIterator1, class InputIterator2>
    typename T_Least_RMSD_cartesian_3<GeometricKernel>::FT
    T_Least_RMSD_cartesian_3<GeometricKernel>::operator()(InputIterator1 begin1, InputIterator1 end1,
								  InputIterator2 begin2, InputIterator2 end2)const
    {
      return CGAL::sqrt(this->m_squared_distance(begin1, end1, begin2, end2));
    }
  
    template <class GeometricKernel>
    template <class Point3Container>
    typename T_Least_RMSD_cartesian_3<GeometricKernel>::FT
    T_Least_RMSD_cartesian_3<GeometricKernel>::operator()(const Point3Container& points1, const Point3Container& points2)const
    {
      return CGAL::sqrt(this->m_squared_distance(points1, points2));
    }
    
    
  }//end namespace GT
  
}//end namespace SBL



#endif
