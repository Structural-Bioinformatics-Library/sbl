#ifndef _LANDSCAPE_EXPLORER_HPP_
#define _LANDSCAPE_EXPLORER_HPP_

#include <boost/progress.hpp>
#include <boost/format.hpp>



template <class LandscapeExplorerTraits>
class T_Landscape_explorer{

public:
  typedef typename LandscapeExplorerTraits::EL_sample                  EL_sample;
  typedef typename EL_sample::NT                                       NT;

  typedef typename LandscapeExplorerTraits::Landscape_rep            Landscape_rep;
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
  
public:
  
  inline T_Landscape_explorer(Sample_selector& select, Sample_extender& extend,
			      Acceptance_test& accept, Stop_criterion& stop,
			      Landscape_rep& landscape):
    m_select(select), m_extend(extend), m_accept(accept), m_stop(stop), m_landscape(landscape)
    
  {}
  inline ~T_Landscape_explorer(void)
  {}
  
  inline void explore_landscape(void){
    while(!m_stop()){

      //select the point to be processed at this iteration
      // std::cout<<"1. Selecting point "<<std::endl;
      EL_sample p_new = m_select();
      if (!p_new.has_energy()){
	NT energy = m_landscape.get_energy(p_new);
	p_new.set_energy(energy);
      }
      
      //  std::cout<<"2. Extending point "<<std::endl;

      //p_ext : extension of p_new 
      EL_sample p_ext = m_extend(p_new);
      //  std::cout<<"3. Accepting point ";

      //get the energy and set it on the sample 
      NT energy = m_landscape.get_energy(p_ext);
      p_ext.set_energy(energy);
      //   std::cout << m_accept.get_params_string()<<std::endl;
      //if the extended point is accepted than record it into the ds
      if (m_accept(p_new, p_ext)){
	//	std::cout<<"yes"<<std::endl;
	// record the extension
	//	std::cout<<"4 . Recording point"<<std::endl;

	m_landscape.record_samples_and_update_params(p_new, p_ext, m_select, m_extend, m_stop);

	//   // update the pool of the samples from which the selector will choose, the parameters of the extender and the stop criterion
	// m_landscape.update_params(m_select, m_extend, m_stop, is_ok);



      }//endif accept

    }//end while

  }

};
  
#endif
