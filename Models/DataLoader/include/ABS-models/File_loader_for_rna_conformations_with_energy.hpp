#ifndef _ABS_MODELS_FILE_LOADER_FOR_RNA_CONFORMATIONS_WITH_ENERGY_HPP_
#define _ABS_MODELS_FILE_LOADER_FOR_RNA_CONFORMATIONS_WITH_ENERGY_HPP_

#include <iostream>
#include <fstream>

#define MAX_LINE_LENGTH  5000
template <class RNAConformation>
struct T_File_loader_for_rna_conformations_with_energy
{

  template<class OutputIterator>

  OutputIterator operator()(std::ifstream& in, OutputIterator out)
  {

    //the dot bracket form of an RNA conformation
    std::string dot_bracket_conf;
    //its associated energy
    double energy;

    char line_str[MAX_LINE_LENGTH];
    std::string line;
    in.getline(line_str, MAX_LINE_LENGTH);
    //first line in a file is the sequence
    line = std::string(line_str);
    RNAConformation::set_sequence(line);

    while (std::getline(in, line)){
      
      std::stringstream   linestream(line);
      linestream >> dot_bracket_conf >> energy;
    
      typename OutputIterator::container_type::value_type V(RNAConformation(dot_bracket_conf), energy);
      
      *out = V;
      out++; 
  
    }

    line ="";
    dot_bracket_conf="";
  }
  
    
};
   

#endif
