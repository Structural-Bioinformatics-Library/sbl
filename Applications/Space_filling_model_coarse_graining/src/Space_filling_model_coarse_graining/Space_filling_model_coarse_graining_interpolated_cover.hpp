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
#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_

/**
\file Space_filling_model_coarse_graining_interpolated_cover.hpp

   \brief Engine computing the interpolated cover between given inner and outer covers.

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

#ifdef CGAL_VERSION_GEQ_4_10

#ifndef _CGAL_WEIGHTED_POINT_3_H_
#define _CGAL_WEIGHTED_POINT_3_H_
#include <CGAL/Weighted_point_3.h>
#endif

#else

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#endif

//List of classes
template <class AlphaComplex3>  class T_Space_filling_model_coarse_graining_interpolated_cover; 

/**
   \sbl_add_package_internal_class{Space_filling_model_coarse_graining, 

   \class T_Space_filling_model_coarse_graining_interpolated_cover

   \brief Engine computing the interpolated cover between given inner and outer covers.

   \tparam AlphaComplex3 Model of an alpha-complex used for computing the volume of the inteprolated covers.
   }
*/
template<class AlphaComplex3>
class T_Space_filling_model_coarse_graining_interpolated_cover
{

  //Types
      
public:

  typedef T_Space_filling_model_coarse_graining_interpolated_cover<AlphaComplex3> Self;
            
  //! 3D geometric kernel defining the objects used in the alpha-complex.
  typedef typename AlphaComplex3::Geom_traits::Kernel                             K;

  //! Number type used for representing the objects in the alpha-complex.
  typedef typename K::FT                                                          FT;

  //! Representation of a sphere in the interpolated approximation.
  typedef typename K::Sphere_3                                                    Sphere_3;

  //! Center of a sphere in the interpolated approximation.
  typedef typename K::Point_3                                                     Point_3;

private:

#ifdef CGAL_VERSION_GEQ_4_10
  //! Representation of a 3D weighted point in the alpha-complex.
      typedef typename K::Weighted_point_3          Weighted_point;
#else
  //! Representation of a 3D weighted point in the alpha-complex.
      typedef CGAL::Weighted_point<Point_3, FT>                                       Weighted_point;
#endif

  //! List of weighted points.
  typedef typename std::vector<Weighted_point>                                    Weighted_point_vector;

  //! Algebraic kernel defining types for computations over a 3D sphere.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> >       AK;

  //! 3D geometric kernel defining objects related to computations over a sphere.
  typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> > , AK> SK;

  //! Computation of surface area and volume of a set of 3D balls.
  typedef SBL::GT::T_Union_of_balls_surface_volume_3<AlphaComplex3, SK>                   Union_of_balls_surface_volume_3;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor.
  inline T_Space_filling_model_coarse_graining_interpolated_cover(void);

  //! @}
  //! \name Functor
  //! @{

public:

  //! \brief Make a linear interpolation from the balls defining an inner cover (begin_inner, end_inner) to the ones defining an outer cover (begin_outer, end_outer).
  //! \details The input volume is the target volume to obtain with
  //! the linear interpolation. The algorithm stops when the target
  //! volume is obtained with an error of epsilon. The interpolated
  //! balls are stored in the output iterator.
  template <class InputIterator, class OutputIterator>
  inline  OutputIterator operator()(InputIterator begin_inner, InputIterator end_inner, 
				    InputIterator begin_outer, InputIterator end_outer, 
				    const FT& volume,
				    const FT& epsilon,
				    OutputIterator out)const;

  //! @}

};//end class T_Space_filling_model_coarse_graining_interpolated_cover

//Implementation

template<class AlphaComplex3>
T_Space_filling_model_coarse_graining_interpolated_cover<AlphaComplex3>::
T_Space_filling_model_coarse_graining_interpolated_cover(void)
{
}

template<class AlphaComplex3>
template <class InputIterator, class OutputIterator>
OutputIterator
T_Space_filling_model_coarse_graining_interpolated_cover<AlphaComplex3>::
operator()
  (InputIterator begin_inner, InputIterator end_inner, 
   InputIterator begin_outer, InputIterator end_outer, 
   const FT& volume,
   const FT& epsilon,
   OutputIterator out)const
{
  std::vector<Sphere_3> spheres_lower(begin_inner, end_inner);
  std::vector<Sphere_3> spheres_upper(begin_outer, end_outer);
  Union_of_balls_surface_volume_3 volume_inner(begin_inner, end_inner);
  Union_of_balls_surface_volume_3 volume_outer(begin_outer, end_outer);

  FT lower_volume = CGAL::to_double(volume_inner.volume());
  FT upper_volume = CGAL::to_double(volume_outer.volume());

  assert(lower_volume <= volume && volume <= upper_volume);

  bool radii_not_evolving_anymore = false;
  while(!radii_not_evolving_anymore && (volume >= epsilon + lower_volume || upper_volume >= epsilon + volume))
    {
      radii_not_evolving_anymore = true;
      std::vector<Sphere_3> spheres_interpolated;
      for(unsigned i = 0; i < spheres_lower.size(); i++)
	{
	  assert(spheres_lower[i].squared_radius() <= spheres_upper[i].squared_radius());
	  if(spheres_upper[i].squared_radius() >= spheres_lower[i].squared_radius() + epsilon*epsilon*epsilon)
	    radii_not_evolving_anymore = false;

	  spheres_interpolated.push_back(Sphere_3(spheres_lower[i].center(),
						  (spheres_upper[i].squared_radius() + 
						   spheres_lower[i].squared_radius())/2));
	}
      if(radii_not_evolving_anymore)
	continue;

      Union_of_balls_surface_volume_3 volume_interpolated(spheres_interpolated.begin(), 
							  spheres_interpolated.end());
      FT interpolated_volume = CGAL::to_double(volume_interpolated.volume());

      if(interpolated_volume < volume)
	for(unsigned i = 0; i < spheres_interpolated.size(); i++)
	  {
	    lower_volume = interpolated_volume;
	    spheres_lower[i] = spheres_interpolated[i];
	  }
      else
	for(unsigned i = 0; i < spheres_interpolated.size(); i++)
	  {
	    upper_volume = interpolated_volume;
	    spheres_upper[i] = spheres_interpolated[i];
	  }
    }

  if(radii_not_evolving_anymore)
    std::cerr << "Warning: target volume impossible to reach !!!" << std::endl;

  for(unsigned i = 0; i < spheres_lower.size(); i++)
    {
      *out = Sphere_3(spheres_lower[i].center(), (spheres_upper[i].squared_radius() +
						  spheres_lower[i].squared_radius())/2);
      out++;
    }

  return out;
}


#endif
