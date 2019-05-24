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
// Author(s)     : Timothée O'Donnell and Fréderic Cazals
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _ANGULAR_DISTANCE_H_
#define _ANGULAR_DISTANCE_H_
#ifndef _MATH_H_
#define _MATH_H_
#include <math.h>
#endif
#ifndef _VECTOR_
#define _VECTOR_
#include <vector>
#endif
namespace SBL
{

  namespace CSB
  {
template<class Pointiterator, class K>   class T_angular_to_euclidian_converter;
    /**
     \sbl_add_package_main_class{Molecular_coordinates, T_angular_distance_metric,
     Computes Euclidian cloud point from angular one.,

     \details Computes Euclidian cloud point from angular one.

     \tparam Point_cloud coordinates.
     }
    */
  template<class Pointiterator, class K>
  class T_angular_to_euclidian_converter
  {
  public:
      typedef typename K::Point_d Point;
      typedef typename K::FT FT;
      typedef Pointiterator Point_iterator;
      typedef typename std::vector<Point> Point_cloud;
      Point_cloud  operator()(Point_iterator point_i, const Point_iterator& end)const;
  };
  template<class Pointiterator, class K>
  typename T_angular_to_euclidian_converter<Pointiterator,K>::Point_cloud
  T_angular_to_euclidian_converter<Pointiterator,K>::operator()(Point_iterator point_i, const Point_iterator& end)const
  {
    std::vector<Point> Euclidian_point_cloud;
    std::vector<FT> Euclidian_point;
    for(point_i;point_i!=end;point_i++)
    {
        for(unsigned coord=0;coord<(*point_i).dimension();coord++)
        {
            Euclidian_point.push_back(cos((*point_i)[coord]));
            Euclidian_point.push_back(sin((*point_i)[coord]));
        }
        Point p((*point_i).dimension(),Euclidian_point[0],Euclidian_point[(*point_i).dimension()]);
        Euclidian_point_cloud.push_back(p);
        Euclidian_point.clear();
    }
    return Euclidian_point_cloud;
  }
  }
}
#endif
