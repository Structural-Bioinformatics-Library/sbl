#ifndef _TOMATO_OPTIONS_MANAGER_FOR_FILES_WALES_FORMAT_HPP_
#define _TOMATO_OPTIONS_MANAGER_FOR_FILES_WALES_FORMAT_HPP_

/**
\file tomato_options_manager_for_files_wales_format.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>
#include "ABS-models/File_loader_for_BLN_conformations_with_energy.hpp"
#include "tomato_options_manager_for_one_input_file.hpp"

template<class ApplicationOptionsManagerBase, class FileLoader, class PointD>
struct T_Tomato_options_manager_for_files_wales_format : 
  public T_Tomato_options_manager_for_one_input_file<ApplicationOptionsManagerBase, FileLoader>
{

  typedef T_Tomato_options_manager_for_one_input_file
  <ApplicationOptionsManagerBase, FileLoader>           Base;

  //! \name Functor
  //! @{

private:

  std::string m_input_file_samples; 

  std::string m_input_file_minima; 

  std::string m_input_file_transitions;

  bool m_wales_pd;

public:

  T_Tomato_options_manager_for_files_wales_format(const std::string& application_name)
    : Base(application_name),
      m_input_file_samples(""),
      m_input_file_minima(""),
      m_input_file_transitions(""),
      m_wales_pd(false)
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

  bool is_input_file_minima(void)const
  {
    return this->get_variables_map().count("minima-filename");
  }

  const std::string& input_file_minima(void)const
  {
    return this->m_input_file_minima;
  }

  bool is_input_file_transitions(void)const
  {
    return this->get_variables_map().count("transitions-filename");
  }

  const std::string& input_file_transitions(void)const
  {
    return this->m_input_file_transitions;
  }

public:

  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = Base::get_options_description();

    typename boost::program_options::options_description description("Wales Input Files");
    description.add_options()
      ("samples-filename,s", boost::program_options::value<std::string>(), "Input file name for samples")
      ("minima-filename,m", boost::program_options::value<std::string>(), "Input file name for minima")
      ("transitions-filename,t", boost::program_options::value<std::string>(), "Input file name for transitions")
      ("wales-pd,w", "Writes the persistence diagram from Wales' algo to file");

    base_description.add(description);
    return base_description;
  }

  void set_options(void)
  {  
    Base::set_options();
    if(this->get_variables_map().count("samples-filename"))
      this->m_input_file_samples = this->get_variables_map()["samples-filename"].template as<std::string>();
    if(this->get_variables_map().count("minima-filename"))
      this->m_input_file_minima = this->get_variables_map()["minima-filename"].template as<std::string>();
    if(this->get_variables_map().count("transitions-filename"))
      this->m_input_file_transitions = this->get_variables_map()["transitions-filename"].template as<std::string>();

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

    if(this->is_input_file_minima())
      {
	int i = this->m_input_file_minima.find_last_of('/');
	int j = this->m_input_file_minima.find_last_of('.');
	if(i == std::string::npos)
	  i = 0;
	else
	  i+=1;
	if(j == std::string::npos)
	  j = this->m_input_file_minima.size();
	std::string sub_file_name = this->m_input_file_minima.substr(i, j - i);
	output_prefix += "_m_" + sub_file_name;
      }

    if(this->is_input_file_transitions())
      {
	int i = this->m_input_file_transitions.find_last_of('/');
	int j = this->m_input_file_transitions.find_last_of('.');
	if(i == std::string::npos)
	  i = 0;
	else
	  i+=1;
	if(j == std::string::npos)
	  j = this->m_input_file_transitions.size();
	std::string sub_file_name = this->m_input_file_transitions.substr(i, j - i);
	output_prefix += "_m_" + sub_file_name;
      }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    if(!Base::is_valid(message))
      return false;
    
    if(this->is_input_file_samples() && Base::is_input_file_name())
      {
	message = "You have to specify only one input file for samples (options -s and -f are exclusives)";
	return false;
      }
    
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

    // if(!this->is_input_file_minima() && this->is_input_file_samples())
    //   {
    // 	message = "Please provide an input file name for minima with option -m";
    // 	return false;
    //   }

    if(this->is_input_file_minima() && !this->is_input_file_samples())
      {
	message = "Please provide an input file name for samples with option -s";
	return false;
      }

    if(this->is_input_file_minima())
      {
	std::ifstream in(this->input_file_minima().c_str());
	if(!in.is_open())
	  {
	    message = "Please provide a valid input file name for minima";
	    return false;
	  }
	else
	  in.close();
      }

    if(this->is_input_file_transitions() && !this->is_input_file_samples())
      {
	message = "Please provide an input file name for minima with option -s";
	return false;
      }

    if(this->is_input_file_transitions() && !this->is_input_file_minima())
      {
	message = "Please provide an input file name for minima with option -m";
	return false;
      }

    if(this->is_input_file_transitions() && !this->is_input_file_samples() && !this->is_input_file_minima())
      {
	message = "Please provide an input file name for samples with option -s and for minima with option -m";
	return false;
      }

    if(this->is_input_file_transitions())
      {
	std::ifstream in(this->input_file_transitions().c_str());
	if(!in.is_open())
	  {
	    message = "Please provide a valid input file name for transitions";
	    return false;
	  }
	else
	  in.close();
      }
  }
    
  template<class OutputIterator>
  OutputIterator load_samples(OutputIterator out)const
  {
    out = Base::load_samples(out);
    T_File_loader_for_BLN_conformations_with_energy<PointD> wales_loader;
    if(this->is_input_file_samples() && !this->is_input_file_minima()&&
       !this->is_input_file_transitions())
      {
	std::ifstream in_samples(this->input_file_samples().c_str());
	out = wales_loader(in_samples, out);
	in_samples.close();
      }
    if(this->is_input_file_samples() && this->is_input_file_minima()&&
       !this->is_input_file_transitions())
      {
	std::ifstream in_samples(this->input_file_samples().c_str());
	std::ifstream in_minima(this->input_file_minima().c_str());
	out = wales_loader(in_samples, in_minima, out);
	in_samples.close();
	in_minima.close();
      }

    if(this->is_input_file_samples() && this->is_input_file_minima() &&
       this->is_input_file_transitions())
      {
	std::ifstream in_samples(this->input_file_samples().c_str());
	std::ifstream in_minima(this->input_file_minima().c_str());
	std::ifstream in_transitions(this->input_file_transitions().c_str());
	out = wales_loader(in_samples, in_minima, in_transitions, out);
	in_samples.close();
	in_minima.close();
	in_transitions.close();
      }
    return out;
  }

};//end struct Tomato_options_manager_for_files_wales_format


#endif
