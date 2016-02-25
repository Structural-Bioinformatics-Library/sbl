#ifndef _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_K_HPP_
#define _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_K_HPP_

/**
\file saMSDiag_options_manager_for_nng_query_with_LAESA_by_k.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>


template<class NNGQueryWithLAESAByK, class ApplicationOptionsManagerBase>
struct T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k : public ApplicationOptionsManagerBase
{

private:

  NNGQueryWithLAESAByK* m_nng_query;

  bool                  m_use_nng_query;

  unsigned           m_k_nearest_neighbours;

public:

  T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k(const std::string& application_name)
    : ApplicationOptionsManagerBase(application_name),
      m_nng_query(NULL),
      m_k_nearest_neighbours(0),
      m_use_nng_query(true)
  {
  }

  ~T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k(void)
  {
    if(this->m_nng_query != NULL)
      delete this->m_nng_query;
  }


public:

  unsigned k_nearest_neighbours(void)const
  {
    return this->m_k_nearest_neighbours;
  }

  void set_use_nng_query(bool b)
  {
    this->m_use_nng_query = b;
  }


  bool use_nng_query(void)const
  {
    return this->m_use_nng_query;
  }

  const NNGQueryWithLAESAByK& nng_query(void)const
  {
    assert(this->m_nng_query != NULL);
    return *this->m_nng_query;
  }

  NNGQueryWithLAESAByK& nng_query(void)
  {
    assert(this->m_nng_query != NULL);
    return *this->m_nng_query;
  }


  //! Create the options for the command line parser
  boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description 
      base_description = ApplicationOptionsManagerBase::get_options_description();

    typename boost::program_options::options_description description("LAESA by K");
    description.add_options()
      ("k-nearest-neighbours,k", boost::program_options::value<unsigned>(), "Number of nearest neighbors (> 0)");
    
    base_description.add(description);
    return base_description;
  }

  virtual void set_options(void)
  {  
    ApplicationOptionsManagerBase::set_options();
    if(this->get_variables_map().count("k-nearest-neighbours"))
      {
	this->m_k_nearest_neighbours = this->get_variables_map()["k-nearest-neighbours"].template as<unsigned>();
	this->m_nng_query = new NNGQueryWithLAESAByK(this->m_k_nearest_neighbours);
      }
    else
      this->m_use_nng_query = false;
  }

  std::string get_output_prefix(void)const
  {
    std::string output_prefix = ApplicationOptionsManagerBase::get_output_prefix();
    if(!this->is_implicit_output_prefix())
      return output_prefix;

    if(this->k_nearest_neighbours() > 0)
      {
	std::ostringstream oss_out;
	oss_out << "_k_" << this->m_k_nearest_neighbours;
	output_prefix += oss_out.str();
      }

    return output_prefix;
  }

  bool is_valid(std::string& message)const
  {
    // if(this->k_nearest_neighbours() == 0)
    //   {
    // 	message = "Please provide a positive number of nearest neighbors with option -k";
    // 	return false;
    //   }
    return true;
  }


};//end struct T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k


#endif
