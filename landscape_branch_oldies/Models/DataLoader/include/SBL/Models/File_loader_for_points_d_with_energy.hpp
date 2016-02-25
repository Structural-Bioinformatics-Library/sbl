#ifndef _ABS_MODELS_FILE_LOADER_FOR_POINTS_D_WITH_ENERGY_HPP_
#define _ABS_MODELS_FILE_LOADER_FOR_POINTS_D_WITH_ENERGY_HPP_

#include <iostream>

template <class Point_d>
struct T_File_loader_for_points_d
{

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in, OutputIterator out)
  {
  
    std::vector<double> coords;
    unsigned nb, dim;

    in >> nb >> dim;


    // std::cout << "Ready to load "<< nb << " "  << dim << "-points" << std::endl;

    coords.reserve(dim);
    coords.resize(dim);// we do not push_back but store with operator[] 
    
  
    for(unsigned i = 0; i < nb; i++)
      {    
	for(unsigned j = 0; j < dim; j++)
	  in >> coords[j];
  
    
        Point_d p(coords.size(), coords.begin(), coords.end());
	*out = p;
	out++; 
      }

    return out;
  }

};

template <class Point_d>
struct T_File_loader_for_points_d_with_energy
{

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in, OutputIterator out)
  {
  
    std::vector<double> coords;
    unsigned nb, dim;
    double energy;

    in >> nb >> dim;


    // std::cout << "Ready to load "<< nb << " "  << dim << "-points" << std::endl;

    coords.reserve(dim);
    coords.resize(dim);// we do not push_back but store with operator[] 
    
  
    for(unsigned i = 0; i < nb; i++)
      {    
	for(unsigned j = 0; j < dim; j++)
	  in >> coords[j];
	in >> energy;
  
    
        Point_d p(coords.size(), coords.begin(), coords.end());
	typename OutputIterator::container_type::value_type V(p, energy);

	*out = V;
	out++; 
      }

    return out;
  }

};

#endif
