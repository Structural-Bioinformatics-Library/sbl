#ifndef _TOMATO_OPTIONS_MANAGER_FOR_ONE_INPUT_FILE_HPP_
#define _TOMATO_OPTIONS_MANAGER_FOR_ONE_INPUT_FILE_HPP_

/**
\file saMSDiag_options_manager_for_one_input_file.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>


template<class ApplicationOptionsManagerBase, class FileLoader>
struct T_Tomato_options_manager_for_one_input_file : public ApplicationOptionsManagerBase
{

  //! \name Functor
  //! @{

private:

  std::string m_input_file_name; 


public:

  T_Tomato_options_manager_for_one_input_file(const std::string& application_name)
    : ApplicationOptionsManagerBase(application_name),
      m_input_file_name("")
  {
  }


public:

  bool is_input_file_name(void)const
  {
    return this->get_variables_map().count("filename");
  }

  const std::string& input_file_name(void)const
  {
    return this->m_input_file_name;
  }


public:

  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = ApplicationOptionsManagerBase::get_options_description();

    typename boost::program_options::options_description description("Input File");
    description.add_options()
      ("filename,f", boost::program_options::value<std::string>(), "Input file name for samples");
    
    base_description.add(description);
    return base_description;
  }

  void set_options(void)
  {  
    ApplicationOptionsManagerBase::set_options();
    if(this->get_variables_map().count("filename"))
      this->m_input_file_name = this->get_variables_map()["filename"].template as<std::string>();
  }

  std::string get_output_prefix(void)const
  {
    std::string output_prefix = ApplicationOptionsManagerBase::get_output_prefix();
    if(!this->is_implicit_output_prefix())
      return output_prefix;

    if(this->is_input_file_name())
      {
	int i = this->m_input_file_name.find_last_of('/');
	int j = this->m_input_file_name.find_last_of('.');
	if(i == std::string::npos)
	  i = 0;
	else
	  i+=1;
	if(j == std::string::npos)
	  j = this->m_input_file_name.size();
	std::string sub_file_name = this->m_input_file_name.substr(i, j - i);
	output_prefix += "_f_" + sub_file_name;
      }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    if(!ApplicationOptionsManagerBase::is_valid(message))
      return false;

    if(this->is_input_file_name())
      {
	std::ifstream in(this->input_file_name().c_str(), std::ios::in);
	if(!in.is_open())
	  {
	    message = "Please provide a valid input file name";
	    return false;
	  }
	else
	  in.close();
      }
 
    return true;
  }
    
  template<class OutputIterator>
  OutputIterator load_samples(OutputIterator out)const
  {
    FileLoader loader;
    if(this->is_input_file_name())
      {
	
	std::ifstream in(this->input_file_name().c_str());
	out = loader(in, out);
	in.close();
      }
    return out;
  }

};//end struct Tomato_options_manager_for_one_input_file


#endif
