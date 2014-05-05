#ifndef _ACCEPTANCE_TESTS_HPP_
#define _ACCEPTANCE_TESTS_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>

class Metropolis_test_with_temperature_tuning{

public:
  typedef double                                                       NT;
  
public:
  
  // Boltzmann constant
  NT m_Boltz_K;

  //Parameters for temperature manipulation scheme//

  // number of consecutive failures
  NT m_T;
  long int m_nb_fails;    
  // num of consecutive failures to increase T
  long int m_nb_fails_max; 
  // temp. multiplicative factor
  NT m_lambda_Tmf;    
  
  // counters
  long int Tmf_multiplications, Tmf_divisions;

  // nb of rejected points during a run
  long int m_nb_rejected;

  long m_decrease_energy;
    
protected:
  template<class Sample_rep>
  inline bool operator()(Sample_rep& p, Sample_rep&  q){
    
    bool res = false; // result

    double h_p = p.second;
    NT h_q = q.second;
  
  if (h_q > h_p){
    //NT expo = (h_new - h_near) / (m_Boltz_K*m_T);

    NT delta_h = h_q - h_p;
    NT expo = delta_h / (m_Boltz_K*m_T);
    NT metro = exp ( -expo );

    assert(metro >= 0 && metro <= 1);

    NT random = ((NT)rand()/(NT)RAND_MAX);
    
    bool accept_metro = metro > random;

    // energy increases, but moderate climb accepted
    if (accept_metro){
      // decrease temp
      m_T  /= m_lambda_Tmf; 
      // reset failure counter
      m_nb_fails = 0;              
      Tmf_divisions += 1;
      res = true;
    }
    // climb faile: increase the temperature
    else{
      // increment the failure counter and the overall rejection counter
      m_nb_rejected++;
      m_nb_fails++;           
      if(m_nb_fails >= m_nb_fails_max){
	  m_T *= m_lambda_Tmf; // increase temp	  
	  Tmf_multiplications += 1;
	  m_nb_fails = 0;
	}
    }
  }
  // energy decreases: always accept
  else 
    {
      res = true;
      m_decrease_energy++;
    }

  return res;

  }
};


#endif
