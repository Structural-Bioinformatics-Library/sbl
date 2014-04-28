#ifndef _LANDSCAPE_EXPLORER_HPP_
#define _LANDSCAPE_EXPLORER_HPP_

#include <boost/progress.hpp>
#include <boost/format.hpp>


template <class LandscapeExplorerTraits>
class T_Landscape_explorer{

public:
  typedef typename LandscapeExplorerTraits::SampleRep                      Sample_rep;
  typedef typename LandscapeExplorerTraits::SampledLandscapeRep            Landscape_rep;
  typedef typename LandscapeExplorerTraits::Sample_selector                Sample_selector;
  typedef typename LandscapeExplorerTraits::Sample_extender                Sample_extender;
  typedef typename LandscapeExplorerTraits::Acceptance_test                Acceptance_test;
  typedef typename LandscapeExplorerTraits::Stop_criterion                 Stop_criterion;

  

protected:
  
  // main instances

  //select the next processed point (e.g. BH: last, TRRT: p_near, etc)
  Sample_selector* m_select;

  //the extender provides :  moveset and quench operations
  Sample_extender*  m_extend;

  //the acceptance test provides a record of the accepts/rejects as well
  Acceptance_test*  m_accept;

  //the stop criterion
  Stop_criterion*   m_stop;

  //DS containing the output: this has to be serializable
  Landscape_rep*    m_landscape;
  

public:
  
  inline T_Landscape_explorer(Sample_generator& generate, Sample_extender& extend,
			      Acceptance_test& accept, Stop_criterion& m_stop,
			      Landscape_rep& m_landscape):
    
  {
  }
  inline ~T_Landscape_explorer(void)
  {
  }

  inline void explore_landscape(void){
    while(!(*m_stop)()){

      //select the point to be processed at this iteration
      Sample_rep p_new = (*m_select)();

      assert(p_curr != NULL);

      //p_ext : extension of p_new 
      Sample_rep p_ext = (*m_extend)(p_new);

      assert(p_ext != NULL);

      //if the extended point is accepted than record it into the ds
      if ((*accept)(p_new, p_ext)){

	// return the newly added point in the landscape
	Sample_rep& p = m_landscape->record_new_samples_and_update_selector(p_new, p_ext, *m_select);

	// record the extension
	m_landscape->record_new_samples_and_update_selector(p_new, p_ext);
	
	// update the pool of the samples from which the selector will choose
	m_landscape->update_selector(*m_select);
      }//endif accept

    }//end while

  }

};
  
#endif
