#ifndef _LANDSCAPE_EXPLORER_HPP_
#define _LANDSCAPE_EXPLORER_HPP_

#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>

#include "Energy_landscape_sample.hpp"


template <class LandscapeExplorerTraits>
class T_Landscape_explorer{

public:
  typedef typename LandscapeExplorerTraits::EL_sample                  EL_sample;

  typedef typename LandscapeExplorerTraits::Landscape_rep            Landscape_rep;
  typedef typename Landscape_rep::FT                                       FT;
  typedef typename LandscapeExplorerTraits::Sample_selector                Sample_selector;
  typedef typename LandscapeExplorerTraits::Sample_extender                Sample_extender;
  typedef typename LandscapeExplorerTraits::Acceptance_test                Acceptance_test;
  typedef typename LandscapeExplorerTraits::Stop_criterion                 Stop_criterion;

  

protected:
  
  // main instances

  //select the next processed point (e.g. BH: last, TRRT: p_near, etc)
  Sample_selector& m_select;

  //the extender provides :  moveset and quench operations
  Sample_extender&  m_extend;

  //the acceptance test provides a record of the accepts/rejects as well
  Acceptance_test&  m_accept;
  //the stop criterion
  Stop_criterion&   m_stop;

  //DS containing the output: this has to be serializable
  Landscape_rep&   m_landscape;

  bool             m_verbose;

  std::ostream*    m_log;
  
public:
  
  inline T_Landscape_explorer(Sample_selector& select, Sample_extender& extend,
			      Acceptance_test& accept, Stop_criterion& stop,
			      Landscape_rep& landscape):
    m_select(select), m_extend(extend), m_accept(accept), m_stop(stop), m_landscape(landscape)
    
  {}
  inline ~T_Landscape_explorer(void)
  {}

  inline void set_log(bool verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline bool is_stopping(void)const
  {
    return this->m_stop();
  }
  
  inline bool explore_landscape_unit(void){


      //select the point to be processed at this iteration



      EL_sample p_new = m_select();
      m_landscape.set_energy(p_new);       


      // if(CGAL::Uncertain<bool>(ELSampleConcept::get_sample(p_new).get_energy() < -100).is_certain() &&
      // 	 ELSampleConcept::get_sample(p_new).get_energy() < -100)
      //      (*this->m_log)<<"point of energy : "<<ELSampleConcept::get_sample(p_new).get_energy()<<std::endl;

      //p_ext : extension of p_new 

      m_extend.set_last_generated_sample(m_select.get_last_generated_sample());

      EL_sample p_ext = m_extend(p_new);


      m_landscape.set_energy(p_ext);
      // if(CGAL::Uncertain<bool>(ELSampleConcept::get_sample(p_ext).get_energy() < -100).is_certain() &&
      // 	 ELSampleConcept::get_sample(p_ext).get_energy() < -100)
      //      (*this->m_log)<<"extended to energy: "<<ELSampleConcept::get_sample(p_ext).get_energy()<<std::endl;
      //if the extended point is accepted than record it into the ds
    if(m_accept(p_new, p_ext))
      {  
	return
	  m_landscape.record_samples_and_update_params(p_new, p_ext, 
						       m_select,
						       m_accept,
						       m_extend, 
						       m_stop);
      }
    else
      {   

	//(*this->m_log)<<"rejected"<<std::endl;
	ELSampleConcept::delete_sample(p_ext);
	// else m_landscape.update_params(m_select, m_extend, m_accept, m_stop);
	return false;
      }
  }
  
  inline void explore_landscape(void){

    while(!this->is_stopping()){
      this->explore_landscape_unit();
    }//end while

  }

};
  

#endif
