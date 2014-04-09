#ifndef _BALLCOVOR_INTERPOLATED_COVER_HPP_
#define _BALLCOVOR_INTERPOLATED_COVER_HPP_

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

//List of classes
template <class AlphaComplex3>  class T_Ballcovor_interpolated_cover; 

  /**
   */
  template<class _AlphaComplex3>
  class T_Ballcovor_interpolated_cover
  {

    //! \name Public Types
    //! @{
      
  public:
            
    typedef _AlphaComplex3                                  AlphaComplex3;
            
    typedef typename _AlphaComplex3::Geom_traits::Kernel    GeometricKernel;

    //! \brief The class itself.
    typedef T_Ballcovor_interpolated_cover<AlphaComplex3>       Self;

    typedef typename GeometricKernel::FT                    FT;

    typedef typename GeometricKernel::Point_3               Point_3;

    typedef typename GeometricKernel::Sphere_3              Sphere_3;

    typedef typename CGAL::Weighted_point<Point_3, FT>      Weighted_point;

    typedef typename std::vector<Weighted_point>            Weighted_point_vector;

    typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> > AK;

    typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> > , AK> SK;

    typedef SBL::GT::T_Union_of_balls_volume_3<AlphaComplex3, SK>     Volume_of_restricted_balls;

    //! @}
    //! \name Constructors
    //! @{

  public:

    inline T_Ballcovor_interpolated_cover(void);

    //! @}
    //! \name Functor
    //! @{

  public:

    template <class InputIterator, class OutputIterator>
    inline  OutputIterator operator()(InputIterator begin_inner, InputIterator end_inner, 
				      InputIterator begin_outer, InputIterator end_outer, 
				      const FT& volume,
				      const FT& epsilon,
				      OutputIterator out)const;

    //! @}

  };//end class T_Ballcovor_interpolated_cover

    //Implementation

  template<class AlphaComplex3>
  T_Ballcovor_interpolated_cover<AlphaComplex3>::
  T_Ballcovor_interpolated_cover(void)
  {
  }

template<class AlphaComplex3>
template <class InputIterator, class OutputIterator>
OutputIterator
T_Ballcovor_interpolated_cover<AlphaComplex3>::operator()
  (InputIterator begin_inner, InputIterator end_inner, 
   InputIterator begin_outer, InputIterator end_outer, 
   const FT& volume,
   const FT& epsilon,
   OutputIterator out)const
{
  std::vector<Sphere_3> spheres_lower(begin_inner, end_inner);
  std::vector<Sphere_3> spheres_upper(begin_outer, end_outer);
  Volume_of_restricted_balls volume_inner(begin_inner, end_inner);
  Volume_of_restricted_balls volume_outer(begin_outer, end_outer);

  FT lower_volume = CGAL::to_double(volume_inner.volume());
  FT upper_volume = CGAL::to_double(volume_outer.volume());

  assert(lower_volume <= volume && volume <= upper_volume);

  while(volume - lower_volume >= epsilon ||
	upper_volume - volume >= epsilon)
    {
      std::vector<Sphere_3> spheres_interpolated;
      for(unsigned i = 0; i < spheres_lower.size(); i++)
	{
	  assert(spheres_lower[i].squared_radius() <= spheres_upper[i].squared_radius());
	  spheres_interpolated.push_back(Sphere_3(spheres_lower[i].center(),
						  (spheres_upper[i].squared_radius() + 
						   spheres_lower[i].squared_radius())/2));
	}

      Volume_of_restricted_balls volume_interpolated(spheres_interpolated.begin(), 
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

  for(unsigned i = 0; i < spheres_lower.size(); i++)
    {
      *out = Sphere_3(spheres_lower[i].center(), (spheres_upper[i].squared_radius() +
						  spheres_lower[i].squared_radius())/2);
      out++;
    }

  return out;
}


#endif
