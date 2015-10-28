#ifndef _TOMATO_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_K_HPP_
#define _TOMATO_OPTIONS_MANAGER_FOR_NNG_QUERY_WITH_LAESA_BY_K_HPP_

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
struct T_Tomato_options_manager_for_nng_query_with_LAESA_by_k : public ApplicationOptionsManagerBase
{

private:

  NNGQueryWithLAESAByK* m_nng_query;

  unsigned              m_k_nearest_neighbours;

  bool                  m_wales_pd;

public:

  T_Tomato_options_manager_for_nng_query_with_LAESA_by_k(const std::string& application_name)
    : ApplicationOptionsManagerBase(application_name),
      m_nng_query(NULL),
      m_k_nearest_neighbours(0),
      m_wales_pd(false)


  {
  }

  ~T_Tomato_options_manager_for_nng_query_with_LAESA_by_k(void)
  {
    if(this->m_nng_query != NULL)
      delete this->m_nng_query;
  }


public:

  unsigned k_nearest_neighbours(void)const
  {
    return this->m_k_nearest_neighbours;
  }

  bool wales_pd(void)const
  {
    return this->m_wales_pd;
  }
 
  void set_use_nng_query(bool b)
  {
  }
  
  bool use_nng_query(void)const
  {
    return this->m_nng_query != NULL;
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
      ("k-nearest-neighbours,k", boost::program_options::value<unsigned>(), "Number of nearest neighbors (> 0)")
      ("wales-pd,w", "Writes the persistence diagram from Wales' algo to file");
      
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
	this->m_wales_pd = this->get_variables_map().count("wales-pd");

      }
  }

  std::string get_output_prefix(void)const
  {
    std::ostringstream output_prefix;
    output_prefix << ApplicationOptionsManagerBase::get_output_prefix();
    if(!this->is_implicit_output_prefix())
      return output_prefix.str();

    if(this->k_nearest_neighbours() > 0)
      output_prefix << "_k_" << this->m_k_nearest_neighbours;

    if(this->wales_pd())
      output_prefix << "_w";

    return output_prefix.str();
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


};//end struct T_Tomato_options_manager_for_nng_query_with_LAESA_by_k


#endif
