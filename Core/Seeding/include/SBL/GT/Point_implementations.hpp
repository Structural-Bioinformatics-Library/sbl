// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//
#ifndef _SBL_GT_POINT_IMPLEMENTATIONS_HPP_
#define _SBL_GT_POINT_IMPLEMENTATIONS_HPP_


#ifndef _CGAL_ORIGIN_H_
#define _CGAL_ORIGIN_H_
#include <CGAL/Origin.h>
#endif
#include <CGAL/Cartesian_d.h>



#include <eigen3/Eigen/Core>


namespace SBL
{

  namespace GT
  {
    //! Implements euclidian distance for eigen vectors
    struct Euclidian_distance{
      double operator()(Eigen::VectorXd d1, Eigen::VectorXd d2){
        if (d1.size() != d2.size()){
          throw std::runtime_error("Datapoints do not have the same number of dimensions");
        }
        return (d1 - d2).norm();
      }
    }; 

    template <class PointType> 
    struct Point_filler{
      PointType operator()(std::string string);
    };

    template<>
    CGAL::Cartesian_d<double>::Point_d Point_filler<CGAL::Cartesian_d<double>::Point_d>::operator()(std::string string){
  	  CGAL::Cartesian_d<double>::Point_d p;
      std::istringstream iss(string);
		  iss >> p;
      return p;
    }

    template<>
    Eigen::VectorXd Point_filler<Eigen::VectorXd>::operator()(std::string string){
  	  std::vector<double> values;
      
      std::istringstream iss(string);

      double v;
      iss >> v;
      while (iss >> v) {
        values.push_back(v);
      }

      int d = values.size();
      Eigen::VectorXd point(d);
      
      for (int i = 0; i < d; i++){
        point(i) = values[i];
      }
      return point;
    }



    template <class PointType> int get_dimension(PointType p);

    template<>
    int get_dimension(CGAL::Cartesian_d<double>::Point_d p){return p.dimension();}

    template<>
    int get_dimension(Eigen::VectorXd p){return p.size();}


   }//end namespace GT
}//end namespace SBL

#endif
