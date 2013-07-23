#include <iostream>

//Utilities
#include "CGAL/Exact_predicates_exact_constructions_kernel.h"
#include "Utils/Basic_statistics.hpp"
using namespace Utils;

typedef CGAL::Exact_predicates_exact_constructions_kernel::FT FT;
typedef Basic_statistics BS;

int main(int argc, char *argv[])
{
  //! Create the data set.
  unsigned nb_data = 1000;
  unsigned nb_bins = 10;
  std::vector<FT> data;
  for(unsigned i = 0; i < nb_data; i++)
    data.push_back(i);
  std::vector<FT> probas;
  probas.resize(nb_data, 1./nb_data);

  //! Show the stats
  std::cout << "Average: " 
	    << CGAL::to_double(BS::get_discrete_average(data.begin(), data.end(),
							probas.begin(), probas.end()))
	    << std::endl;
  std::cout << "Standard Deviation: " 
	    << CGAL::sqrt(CGAL::to_double
			  (BS::get_discrete_squared_standard_deviation(data.begin(), data.end(), 
								       probas.begin(), probas.end()))) 
	    << std::endl;
  std::cout << "Entropy with " << nb_bins << " bins: " 
	    << CGAL::to_double(BS::get_discrete_entropy(data.begin(), data.end(), nb_bins))
	    << std::endl;

  return 0;
}
