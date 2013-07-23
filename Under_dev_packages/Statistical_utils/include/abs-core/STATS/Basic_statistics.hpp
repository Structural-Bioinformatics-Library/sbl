#ifndef _UTILS_BASIC_STATISTICS_HPP_
#define _UTILS_BASIC_STATISTICS_HPP_

//! \file Basic_statistics.hpp
//! \brief Definition of static methods for basic statistics.
//!
//! 
//! \details Dependency level: 0.
//!

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>
#endif

#ifndef _STL_NUMERIC_
#define _STL_NUMERIC_
#include <numeric>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_CMATH_
#define _STL_CMATH_
#include <cmath>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

namespace Utils{

  //List of classes
  class Basic_statistics;

  //! \class Basic_statistics
  //! \brief Definition of static methods for basic statistics.
  class Basic_statistics{

  public:

    //! \brief Check that all values in between [begin, end) are in between [0, 1].
    //! \tparam InputIterator An iterator over a container of comparable values with integers.
    //! \param begin Starts the container of probabilities.
    //! \param end   Terminates the container of probabilities.
    template <typename InputIterator> 
    static inline bool
    is_probability(InputIterator begin, InputIterator end);

    //! \brief Add values in containers [begin_1, end_1) and [begin_2, end_2) and push them in the container pointed by out.
    //!
    //! \tparam InputIterator An iterator over a container of values for which the operator + is defined.
    //! \tparam OutputIterator An iterator over an output container of values.
    //! \pre The two input containers have the same number of values.
    template <typename InputIterator, typename OutputIterator>
    static inline OutputIterator add_containers(InputIterator begin_1, InputIterator end_1,
						InputIterator begin_2, InputIterator end_2,
						OutputIterator out);

    //! \brief Compute the average value of values in between [begin, end).
    //!
    //! If a container of probabilities is given in between
    //! [begin_p, end_p), the non uniform average is instead
    //! conputed.
    //! \tparam InputIterator Iterator over a container of values.
    //! \pre There is at least one value in between [begin, end).
    //! \pre There is no probability or as much as values in between [begn, end).
    //! \pre Probabilities in between [begin_p, end_p) are in between [0, 1].
    template <typename InputIterator> 
    static inline typename InputIterator::value_type
    get_discrete_average(InputIterator begin,   InputIterator end,
			 InputIterator begin_p = InputIterator(), 
			 InputIterator end_p = InputIterator());

    //! \brief Compute the squared standard deviation of values in between [begin, end)
    //!
    //! If a container of probabilities is given in between
    //! [begin_p, end_p), the non uniform squared standard deviation is instead
    //! conputed.
    //! \tparam InputIterator Iterator over a container of values.
    template <typename InputIterator> 
    static inline typename InputIterator::value_type
    get_discrete_squared_standard_deviation(InputIterator begin,   InputIterator end,
					    InputIterator begin_p = InputIterator(), 
					    InputIterator end_p = InputIterator());


    //! \brief Compute the entropy of values in between [begin, end) with nb_bins clusters.
    //! \tparam InputIterator Iterator over a container of values.
    template <typename InputIterator> 
    static inline typename InputIterator::value_type
    get_discrete_entropy(InputIterator begin, InputIterator end, unsigned nb_bins);

  };//end class Basic_statistics

    //Implementation

  template <typename InputIterator> 
  bool
  Basic_statistics::is_probability(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if((*it) < 0 || 1 < (*it))
	return false;
		     
    return std::accumulate(begin, end, 0.) == 1.;
  }

  template <typename InputIterator, typename OutputIterator>
  OutputIterator
  Basic_statistics::add_containers(InputIterator begin_1, InputIterator end_1,
				   InputIterator begin_2, InputIterator end_2,
				   OutputIterator out)
  {
    assert(std::distance(begin_1, end_1) == std::distance(begin_2, end_2));
    for(InputIterator it_1 = begin_1, it_2 = begin_2; 
	it_1 != end_1 && it_2 != end_2; 
	it_1++, it_2++)
      {
	*out = (*it_1 + *it_2);
	out++;
      }
    return out;
  }

  template <typename InputIterator> 
  typename InputIterator::value_type
  Basic_statistics::get_discrete_average(InputIterator begin, InputIterator end,
					 InputIterator begin_p, 
					 InputIterator end_p)
  {
    assert(std::distance(begin, end) > 0);
    assert((begin_p == end_p) || std::distance(begin_p, end_p) == std::distance(begin, end));
    assert((begin_p == end_p) || Basic_statistics::is_probability(begin_p, end_p));

    typename InputIterator::value_type average = 0.;
    unsigned size = std::distance(begin, end);
    if(begin_p == end_p)
      average = std::accumulate(begin, end, 
				(typename InputIterator::value_type) 0) /
	(typename InputIterator::value_type)size;
    else
      for(InputIterator it = begin, it_p = begin_p;
	  it != end && it_p != end_p;
	  it++, it_p++)
	average += (*it)*(*it_p);
    return average;
  }

  template <typename InputIterator> 
  typename InputIterator::value_type
  Basic_statistics::get_discrete_squared_standard_deviation(InputIterator begin, InputIterator end,
							    InputIterator begin_p, 
							    InputIterator end_p)
  {
    typename InputIterator::value_type average = Basic_statistics::get_discrete_average(begin, end, begin_p, end_p);

    std::vector<typename InputIterator::value_type> squared_deviations;
    for(InputIterator it = begin; it != end; it++)
      squared_deviations.push_back((*it - average)*(*it - average));

    return Basic_statistics::get_discrete_average(squared_deviations.begin(), 
						  squared_deviations.end(), 
						  begin_p, end_p);
  }

  template <typename InputIterator> 
  typename InputIterator::value_type
  Basic_statistics::get_discrete_entropy(InputIterator begin, InputIterator end, unsigned nb_bins)
  {
    assert(std::distance(begin, end) >= nb_bins);
      
    unsigned N = std::distance(begin, end);

    //length of bins
    typename InputIterator::value_type min = *std::min_element(begin, end);
    typename InputIterator::value_type max = *std::max_element(begin, end);
    typename InputIterator::value_type d = (max - min) / (typename InputIterator::value_type)nb_bins;
 
    //to store the count
    std::vector<typename InputIterator::value_type> bins; 
    bins.resize(nb_bins, 0.);

    for(InputIterator it = begin; it!=end; it++){
      int idx = int(std::floor(CGAL::to_double((*it - min) / d))); 
      if(idx < 0) 
	idx = 0; //num. errors?
      if(idx > nb_bins - 1)
	idx = nb_bins - 1;//at least for max
      bins[idx] += 1.;
    }
    //frequences
    for(unsigned i = 0; i < nb_bins; i++) 
      bins[i] = bins[i] / (typename InputIterator::value_type)N;
 
    //entropy
    typename InputIterator::value_type S = 0.;
    for(unsigned i = 0; i < nb_bins; i++) 
      S += (bins[i] == 0.) ? 0. : (-bins[i]*std::log(CGAL::to_double(bins[i])));

    return S;
  }

};//end namespace Utils





#endif
