#ifndef _SAMSDIAG_OPTIONS_MANAGER_FOR_ONE_INPUT_FILE_HPP_
#define _SAMSDIAG_OPTIONS_MANAGER_FOR_ONE_INPUT_FILE_HPP_

/**
\file saMSDiag_options_manager_for_one_input_file.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>

template<class ApplicationOptionsManagerBase, class FileLoader>
struct T_saMSDiag_options_manager_for_one_input_file : public ApplicationOptionsManagerBase
{

  //! \name Functor
  //! @{

private:

  std::string m_input_file_name; 

  char        m_gradient;  

public:

  T_saMSDiag_options_manager_for_one_input_file(const std::string& application_name)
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

  bool is_gradient(void)const
  {
    return this->get_variables_map().count("gradient");
  }

  char gradient(void)const
  {
    return this->m_gradient;
  }


public:

  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = ApplicationOptionsManagerBase::get_options_description();

    typename boost::program_options::options_description description("Input File");
    description.add_options()
      ("filename,f", boost::program_options::value<std::string>(), "Input file name")
      ("gradient,g", boost::program_options::value<char>(), "Gradient option: s: pseudo-gradient ;n: normalized pseudo-gradient ; g: gradient (must provide file containing also gradient info) ");
    
    base_description.add(description);
    return base_description;
  }

  virtual void set_options(void)
  {  
    ApplicationOptionsManagerBase::set_options();
    if(this->get_variables_map().count("filename"))
      this->m_input_file_name = this->get_variables_map()["filename"].template as<std::string>();
    if(this->get_variables_map().count("gradient"))
      this->m_gradient = this->get_variables_map()["gradient"].template as<char>();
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
    if(this->is_gradient()){
      std::stringstream ss;
      std::string s;
      ss << this->m_gradient;
      ss >> s;

      output_prefix += "_g_" + s;
    }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    if(!this->is_input_file_name())
      {
	message = "Please provide an input file name with option -f";
	return false;
      }
    std::ifstream in(this->input_file_name().c_str());
    if(!in.is_open())
      {
	message = "Please provide a valid input file name";
	return false;
      }
    else
      in.close();
    if(!this->is_gradient())
      {
	message = "Please provide a gradient with option -g (s, n or g)";
	return false;
      }
    if(this->m_gradient != 's' &&
       this->m_gradient != 'n' &&
       this->m_gradient != 'g')
      {
	message = "Please provide a valid gradient (s, n or g)";
	return false;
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

};//end struct saMSDiag_options_manager_for_one_input_file


#endif
