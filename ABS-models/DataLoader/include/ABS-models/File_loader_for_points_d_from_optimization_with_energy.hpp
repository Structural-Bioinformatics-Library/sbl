#ifndef _ABS_MODELS_FILE_LOADER_FOR_POINTS_D_FROM_OPTIMIZATION_WITH_ENERGY_HPP_
#define _ABS_MODELS_FILE_LOADER_FOR_POINTS_D_FROM_OPTIMIZATION_WITH_ENERGY_HPP_

#include <iostream>

template <class Point_d>
struct T_File_loader_for_points_d_from_optimization_with_energy
{

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, std::istream& in_f_val, unsigned f_number, OutputIterator out)
  {
  
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples,in_f_val, f_number, out, eof);
    
    return out;
  }
  template<class OutputIterator>
  OutputIterator load_next_sample(std::istream& in_samples,std::istream& in_f_val, unsigned f_number, OutputIterator out, bool& eof)
  { 
    std::string line_sample, line_f_val;
    std::vector<double> coords, f_vals;

    while(!eof)
      {
	eof = std::getline(in_samples,line_sample).eof();
	bool eof_f =  std::getline(in_f_val,line_f_val).eof();

	assert(eof == eof_f);
	if(eof) continue;

	std::istringstream in_sample(line_sample);
	std::istringstream in_f_val(line_f_val);

	
	while(!in_sample.eof())
	  {
	    double value;
	    in_sample >> value;
	    coords.push_back(value);
	  }
	
	while(!in_f_val.eof())
	  {
	    double value;
	    in_f_val >> value;
	    f_vals.push_back(value);
	  }

    
	Point_d p(coords.size(), coords.begin(), coords.end());
	typename OutputIterator::container_type::value_type V(p, f_vals[f_number]);

	*out = V;
	out++; 
	coords.clear();f_vals.clear();

      }
  }
};

#endif
