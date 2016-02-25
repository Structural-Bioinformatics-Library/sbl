#ifndef _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_ON_GRID_HPP_
#define _SAMSDIAG_OPTIONS_MANAGER_FOR_NNG_QUERY_ON_GRID_HPP_

/**
\file saMSDiag_options_manager_for_nng_query_on_grid.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <string>
#include <iostream>
#include <fstream>


template<class NNGQueryOnGrid, class ApplicationOptionsManagerBase>
struct T_saMSDiag_options_manager_for_nng_query_on_grid : public ApplicationOptionsManagerBase
{

private:

  NNGQueryOnGrid m_nng_query;

  bool           m_use_nng_query;

public:

  T_saMSDiag_options_manager_for_nng_query_on_grid(const std::string& application_name)
    : ApplicationOptionsManagerBase(application_name), m_use_nng_query(true)
  {
  }


public:

  void set_use_nng_query(bool b)
  {
    this->m_use_nng_query = b;
  }

  bool use_nng_query(void)const
  {
    return this->m_use_nng_query;
  }

  const NNGQueryOnGrid& nng_query(void)const
  {
    return this->m_nng_query;
  }

  NNGQueryOnGrid& nng_query(void)
  {
    return this->m_nng_query;
  }


};//end struct T_saMSDiag_options_manager_for_nng_query_on_grid


#endif
