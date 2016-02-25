#ifndef _ABS_MODELS_FILE_LOADER_FOR_BLN_CONFORMATIONS_WITH_ENERGY_HPP_
#define _ABS_MODELS_FILE_LOADER_FOR_BLN_CONFORMATIONS_WITH_ENERGY_HPP_

#include <iostream>
#include <sstream>
#include <vector>
template <class BLN_conformation>
struct T_File_loader_for_BLN_conformations
{

 template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, OutputIterator out)
  {       
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    return out;
  }

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, std::istream& in_minima, OutputIterator out)
  {       
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_minima, out, BLN_conformation::MIN, eof);

    return out;
  }

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, std::istream& in_minima, 
			    std::istream& in_transitions, OutputIterator out)
  {
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_minima, out, BLN_conformation::MIN, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_transitions, out, BLN_conformation::SADDLE, eof);

    return out;
  }

public:

  template<class OutputIterator>
  OutputIterator load_next_sample(std::istream& in_file, OutputIterator out, typename BLN_conformation::CPT_tag tag, bool& eof)
  {
    std::string line;
    std::vector<double> coords;
    int ii_wales, ii_min_one, ii_min_two;
    while(!eof)
      {
	eof = std::getline(in_file,line).eof();

	if(eof) continue;

	std::size_t pos_sharp = line.find_first_of("#");
	if(pos_sharp != std::string::npos){
	  continue;
	}

	
	std::size_t pos_bracket_one = line.find_first_of("[");
	if(pos_bracket_one != std::string::npos)
	  {
	    line.replace(pos_bracket_one, 1, " ");
	  }
	
	std::size_t pos_bracket_two = line.find_first_of("]");
	if(pos_bracket_two != std::string::npos)
	  {	  
	    line.replace(pos_bracket_two, 1, " ");
	  }
	

	std::istringstream in(line);
 
	if(pos_bracket_one != std::string::npos)
	  {
	    in >> ii_wales;
	    if(tag == BLN_conformation::SADDLE)
	      in >> ii_min_one >> ii_min_two;
	  }

	while(!in.eof())
	  {
	    double value;
	    in >> value;
	    coords.push_back(value);
	  }

	if(pos_bracket_two != std::string::npos)
	  {
	    if(tag == BLN_conformation::SADDLE)
	      {
		BLN_conformation p(typename BLN_conformation::Point_d(coords.size(), coords.begin(), coords.end()), 
				   ii_wales, std::make_pair(ii_min_one, ii_min_two));
		p.set_cpt_tag_wales(tag);
		*out = p;
	      }
	    else
	      {
		BLN_conformation p(typename BLN_conformation::Point_d(coords.size(), coords.begin(), coords.end()),
				   ii_wales);
		p.set_cpt_tag_wales(tag);
		*out = p;
	      }
	    out++; 	
	    coords.clear();
	    return out;
	  }

      }

    return out;
  }

};

template <class BLN_conformation>
struct T_File_loader_for_BLN_conformations_with_energy
{

 template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, OutputIterator out)
  {       
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    return out;
  }

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, std::istream& in_minima, OutputIterator out)
  {       
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_minima, out, BLN_conformation::MIN, eof);

    return out;
  }

  template<class OutputIterator>
  OutputIterator operator()(std::istream& in_samples, std::istream& in_minima, 
			    std::istream& in_transitions, OutputIterator out)
  {
   
    bool eof = false;
    while(!eof)
      out = load_next_sample(in_samples, out, BLN_conformation::REGULAR, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_minima, out, BLN_conformation::MIN, eof);
    eof = false;
    while(!eof)
      out = load_next_sample(in_transitions, out, BLN_conformation::SADDLE, eof);

    return out;
  }

public:

  template<class OutputIterator>
  OutputIterator load_next_sample(std::istream& in_file, OutputIterator out, typename BLN_conformation::CPT_tag tag, bool& eof)
  {
    std::string line;
    std::vector<double> coords;
    int ii_wales, ii_min_one, ii_min_two;
    while(!eof)
      {
	eof = std::getline(in_file,line).eof();

	if(eof) continue;

	std::size_t pos_sharp = line.find_first_of("#");
	if(pos_sharp != std::string::npos){
	  continue;
	}

	
	std::size_t pos_bracket_one = line.find_first_of("[");
	if(pos_bracket_one != std::string::npos)
	  {
	    line.replace(pos_bracket_one, 1, " ");
	  }
	
	std::size_t pos_bracket_two = line.find_first_of("]");
	if(pos_bracket_two != std::string::npos)
	  {	  
	    line.replace(pos_bracket_two, 1, " ");
	  }
	

	std::istringstream in(line);
 
	if(pos_bracket_one != std::string::npos)
	  {
	    in >> ii_wales;
	    if(tag == BLN_conformation::SADDLE)
	      in >> ii_min_one >> ii_min_two;
	  }

	while(!in.eof())
	  {
	    double value;
	    in >> value;
	    coords.push_back(value);
	  }

	if(pos_bracket_two != std::string::npos)
	  {
	    double energy = coords.back();
	    coords.pop_back();

	    if(tag == BLN_conformation::SADDLE)
	      {
		BLN_conformation p(typename BLN_conformation::Point_d(coords.size(), coords.begin(), coords.end()), 
				   ii_wales, std::make_pair(ii_min_one, ii_min_two));
		p.set_cpt_tag_wales(tag);
		typename OutputIterator::container_type::value_type V(p, energy);
		*out = V;
	      }
	    else
	      {
		BLN_conformation p(typename BLN_conformation::Point_d(coords.size(), coords.begin(), coords.end()),
				   ii_wales);
		p.set_cpt_tag_wales(tag);
		typename OutputIterator::container_type::value_type V(p, energy);
		*out = V;
	      }
	    out++; 	
	    coords.clear();
	    return out;
	  }

      }

    return out;
  }

};

#endif
