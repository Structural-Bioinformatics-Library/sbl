#ifndef _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_RANGE_HPP_
#define _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_RANGE_HPP_

/**
\file saMSDiag_options_manager_for_nng_query_with_LAESA_by_range.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>


template<class NNGQueryWithLAESAByRange, class ApplicationOptionsManagerBase>
struct T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_range : public ApplicationOptionsManagerBase
{

private:

  NNGQueryWithLAESAByRange* m_nng_query;

  bool                      m_use_nng_query;

  double                    m_range;

public:

  T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_range(const std::string& application_name)
    : ApplicationOptionsManagerBase(application_name),
      m_nng_query(NULL),
      m_range(-1),
      m_use_nng_query(true)
  {
  }

  ~T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_range(void)
  {
    if(this->m_nng_query != NULL)
      delete this->m_nng_query;
  }


public:

  double range(void)const
  {
    return this->m_range;
  }

  void set_use_nng_query(bool b)
  {
    this->m_use_nng_query = b;
  }


  bool use_nng_query(void)const
  {
    return this->m_use_nng_query;
  }

  const NNGQueryWithLAESAByRange& nng_query(void)const
  {
    assert(this->m_nng_query != NULL);
    return *this->m_nng_query;
  }

  NNGQueryWithLAESAByRange& nng_query(void)
  {
    assert(this->m_nng_query != NULL);
    return *this->m_nng_query;
  }


  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = ApplicationOptionsManagerBase::get_options_description();

    typename boost::program_options::options_description description("LAESA by Range");
    description.add_options()
      ("range,r", boost::program_options::value<double>(), "Range for nearest neighbors (> 0)");
    
    base_description.add(description);
    return base_description;
  }

  virtual void set_options(void)
  {  
    ApplicationOptionsManagerBase::set_options();
    if(this->get_variables_map().count("range"))
      {
	this->m_range = this->get_variables_map()["range"].template as<double>();
	this->m_nng_query = new NNGQueryWithLAESAByRange(this->m_range);
      }
    else
      this->m_use_nng_query = false;
  }

  std::string get_output_prefix(void)const
  {
    std::string output_prefix = ApplicationOptionsManagerBase::get_output_prefix();
    if(!this->is_implicit_output_prefix())
      return output_prefix;

    if(this->range() > 0)
      {
	std::stringstream oss_range;
	oss_range << this->range();
	std::string range_str = "";
	for(unsigned pos = 0; pos < oss_range.str().size(); pos++)
	  if(oss_range.str()[pos] != '.')
	    range_str += oss_range.str()[pos];
	  else
	    range_str += "_dot_";

	output_prefix += "_r_" + range_str;
      }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    // if(this->range() <= 0)
    //   {
    // 	message = "Please provide a positive range with option -r";
    // 	return false;
    //   }
    return true;
  }


};//end struct T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k


#endif
