#ifndef _SAMSDIAG_OPTIONS_MANAGER_FOR_FILES_OPTIMIZATION_FORMAT_HPP_
#define _SAMSDIAG_OPTIONS_MANAGER_FOR_FILES_OPTIMIZATION_FORMAT_HPP_

/**
   \file tomato_options_manager_for_files_optimization_format.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>
#include "ABS-models/File_loader_for_points_d_from_optimization_with_energy.hpp"
#include "saMSDiag_options_manager_for_one_input_file.hpp"

template<class ApplicationOptionsManagerBase, class FileLoader, class PointD>
struct T_saMSDiag_options_manager_for_files_optimization_format :
  public T_saMSDiag_options_manager_for_one_input_file<ApplicationOptionsManagerBase, FileLoader>
{

  typedef T_saMSDiag_options_manager_for_one_input_file
  <ApplicationOptionsManagerBase, FileLoader >           Base;

  //! \name Functor
  //! @{

private:

  std::string m_input_file_samples; 

  std::string m_input_file_f_values; 

  unsigned m_f_number;

public:

  T_saMSDiag_options_manager_for_files_optimization_format(const std::string& application_name)
    : Base(application_name),
      m_input_file_samples(""),
      m_input_file_f_values(""),
      m_f_number(0)

  {
  }


public:

  bool is_input_file_samples(void)const
  {
    return this->get_variables_map().count("samples-filename");
  }

  const std::string& input_file_samples(void)const
  {
    return this->m_input_file_samples;
  }

  bool is_input_file_f_values(void)const
  {
    return this->get_variables_map().count("f-values-filename");
  }

  const std::string& input_file_f_values(void)const
  {
    return this->m_input_file_f_values;
  }
  bool is_f_number(void)const
  {
    return this->get_variables_map().count("f-number");
  }
 
  unsigned f_number(void)const
  {
    return this->m_f_number;
  }

public:

  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = Base::get_options_description();

    typename boost::program_options::options_description description("Optimization Input Files");
    description.add_options()
      ("samples-filename,s", boost::program_options::value<std::string>(), "Input file name for samples")
      ("f-values-filename,F", boost::program_options::value<std::string>(), "Input file name for function values")
      ("f-number,N", boost::program_options::value<unsigned>(), "The number of the function to study");
        
    base_description.add(description);
    return base_description;
  }

  void set_options(void)
  {  
    Base::set_options();
    if(this->get_variables_map().count("samples-filename"))
      this->m_input_file_samples = this->get_variables_map()["samples-filename"].template as<std::string>();
    if(this->get_variables_map().count("f-values-filename"))
      this->m_input_file_f_values = this->get_variables_map()["f-values-filename"].template as<std::string>();
    if(this->get_variables_map().count("f-number"))
      this->m_f_number = this->get_variables_map()["f-number"].template as<unsigned>();

  }

  std::string get_output_prefix(void)const
  {
    std::string output_prefix = Base::get_output_prefix();
    if(!this->is_implicit_output_prefix())
      return output_prefix;

    if(this->is_input_file_samples())
      {
	int i = this->m_input_file_samples.find_last_of('/');
	int j = this->m_input_file_samples.find_last_of('.');
	if(i == std::string::npos)
	  i = 0;
	else
	  i+=1;
	if(j == std::string::npos)
	  j = this->m_input_file_samples.size();
	std::string sub_file_name = this->m_input_file_samples.substr(i, j - i);
	output_prefix += "_s_" + sub_file_name;
      }

    if(this->is_input_file_f_values())
      {
	int i = this->m_input_file_f_values.find_last_of('/');
	int j = this->m_input_file_f_values.find_last_of('.');
	if(i == std::string::npos)
	  i = 0;
	else
	  i+=1;
	if(j == std::string::npos)
	  j = this->m_input_file_f_values.size();
	std::string sub_file_name = this->m_input_file_f_values.substr(i, j - i);
	output_prefix += "_f_" + sub_file_name;
      }
    if(this->is_f_number()){

      std::stringstream s;
      s<< this->f_number();
      std::string string_f_number;

      s>>string_f_number;
      output_prefix += "_F_" + string_f_number;
      }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    if(!Base::is_valid(message))
      return false;
     
    if(this->is_input_file_samples())
      {
	std::ifstream in(this->input_file_samples().c_str());
	if(!in.is_open())
	  {
	    message = "Please provide a valid input file name for samples";
	    return false;
	  }
	else
	  in.close();
      }
    if(this->is_input_file_f_values())
      {
	std::ifstream in(this->input_file_f_values().c_str());
	if(!in.is_open())
	  {
	    message = "Please provide a valid input file name for function values";
	    return false;
	  }
	else
	  in.close();
      }

    if(!this->is_f_number())
      {
	message = "Please select a function number (0,19) with option -s";
	return false;
      }
    if(!this->is_input_file_samples())
      {
	message = "Please provide an input file name for the function values with option -s";
	return false;
      }
    if(!this->is_input_file_f_values())
      {
	message = "Please provide an input file name for the function values with option -F";
	return false;
      }
    

  }
    
  template<class OutputIterator>
  OutputIterator load_samples(OutputIterator out)const
  {
    out = Base::load_samples(out);
    T_File_loader_for_points_d_from_optimization_with_energy<PointD> optimization_loader;
  
	std::ifstream in_samples(this->input_file_samples().c_str());
	std::ifstream in_f_values(this->input_file_f_values().c_str());
	out = optimization_loader(in_samples, in_f_values, this->f_number(), out);
	in_samples.close();
	in_f_values.close();
      

    return out;
  }

};//end struct saMSDiag_options_manager_for_files_wales_format


#endif
