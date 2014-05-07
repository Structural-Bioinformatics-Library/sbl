#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <BLN_sample_generator.hpp>



template <class SamplerTraits>
class BLN_sample_selector_for_RRT{

  typedef typename SamplerTraits::NNQuery                   NN_query;
  typedef typename SamplerTraits::SampleRep                 Sample_rep; 
             

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  //the query for nearest neighbour
  NN_query&  nn_query;

public:

  
  ~BLN_sample_generator()
  {
    if(init_point != NULL)
      delete init_point;
    //std::cout << "Warning deleting generator" << std::endl;
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
  }

  inline Sample_rep  set_init_point(const Sample_rep& p){ if(init_point != NULL) delete init_point; init_point = new Sample_rep(p);}


  //converts the internal coords myga_ic(input) into cartesian coords q(ouput)
  
  //returns a new random sample
  Sample_rep_with_energy get_next_sample(){

    if (generated_points.size() == 0 && init_point != NULL)
      {
	generated_points.push_back(new Sample_rep(*init_point));
	return generated_points.back();
      }
  const int n = NATOMS;

  // Set up the molecule and forcefield
  double ljrep_bln[n][n], ljatt_bln[n][n];
  double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  char beadletter[n+1], blnsstruct[n+1];

  strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);
