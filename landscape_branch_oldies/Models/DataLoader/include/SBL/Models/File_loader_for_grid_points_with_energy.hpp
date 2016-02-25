#ifndef _ABS_MODELS_FILE_LOADER_FOR_GRID_POINTS_WITH_ENERGY_HPP_
#define _ABS_MODELS_FILE_LOADER_FOR_GRID_POINTS_WITH_ENERGY_HPP_

#include <iostream>

template <class GridPoint>
struct T_File_loader_for_grid_points_with_energy
{

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in, OutputIterator out)
  {
  
    std::vector<int> grid_pos;
    std::vector<double> coords;
    unsigned nb, dim;
    double energy;

    in >> nb >> dim;


    // std::cout << "Ready to load "<< nb << " "  << dim << "-points" << std::endl;

    coords.reserve(dim);
    coords.resize(dim);// we do not push_back but store with operator[] 
    
    grid_pos.assign(dim,0);
    grid_pos.resize(dim);
    
    double dim_inv = 1./dim;

    double grid_size = std::pow(nb,dim_inv);

    for(unsigned i = 0; i < nb; i++)
      {
	int pos = dim-1;
    
	//set the increment on the position on the grid
	while(pos >= 0)
	  {
	    if(grid_pos[pos] < grid_size-1 && i>0)
	      { 
		grid_pos[pos]++; break;
	      }
	    grid_pos[pos] = 0;
	    pos--;
	  }
	
	for(unsigned j = 0; j < dim; j++)
	  in >> coords[j];
	in >> energy;
  
    
	typename GridPoint::Base p(coords.size(), coords.begin(), coords.end());
	typename OutputIterator::container_type::value_type V(GridPoint(p, grid_pos), energy);

	*out = V;
	out++; 
      }

    return out;
  }

};

#endif
