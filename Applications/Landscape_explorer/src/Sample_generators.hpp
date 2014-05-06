#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"

template <class SampleRep, class HeightEvaluator>

class BLN_sample_with_energy_generator{
public:
  typedef SampleRep          Sample_rep;  
  typedef std::pair<Sample_rep, double> Sample_rep_with_energy;
  typedef HeightEvaluator    Height_evaluator;

  bool m_initialize;
  const static int n = NATOMS;

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  
  Height_evaluator eval_h;


public:

  BLN_sample_with_energy_generator(){
  }
  ~BLN_sample_with_energy_generator()
  {
  }
  

  //returns a new random sample and its energy
  Sample_rep_with_energy get_next_sample(){


  // cartesian coords
  double q[3*n];

  // internal coords
  double myga_ic[3*n];
  
  m_bln_toolbox.get_randombln(myga_ic, q);

  std::vector<double> coords;

  for(unsigned i = 0; i < 3*n; i++ ) { 
    coords.push_back(q[i]);
  }
  
  Sample_rep p(3*n, coords.begin(), coords.end());
  Sample_rep_with_energy p_with_energy= std::make_pair(p, eval_h(p));

  
  return p_with_energy;
  }

  
  std::pair<bool, Sample_rep_with_energy> get_quenched_sample(Sample_rep* q)
  {
  
    unsigned nb_atoms = q->get_point().dimension()/3 ;
    double q_arr[3*nb_atoms];
    double* qsol_arr;

    std::vector<double> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < q->dimension();i++ ) {
      q_arr[i] = q->cartesian(i); 
    }
        
    //Unconstrained_optimization_algo quench;
    
    //qsol_arr = quench(q_arr);
    Sample_rep_with_energy  q_quenched;

    if (qsol_arr != NULL) {

      //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
      q_quenched.first = Sample_rep(3*nb_atoms, coords.begin(), coords.end());
      q_quenched.second = eval_h(q_quenched) ;

      // std::cout << "Size of generated pts vector: "<<generated_points.size()<<" "<<generated_points.capacity()<<std::endl;


      return std::make_pair(true, q_quenched);
    }

    else 
      {
      
      q_quenched.first = q;
      q_quenched.second = eval_h(q);
      return std::make_pair(false, q_quenched)   ;
      }
  }

};

template <class Sample_rep>
class T_BLN_energy_evaluator{

  static BLN_toolbox bln_toolbox;
  
  // Chain conformation variables
  const static int n = NATOMS;
     
  double q[3*n]; 
  double radii[n][n];
  double dist_prev[n];
  double x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  // Calculate energy
  static const double rk_r = 231.2;
  static const double rk_theta = 20.0;

  
  double operator()(const Sample_rep& p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = p.cartesian(i);

    //get the internal coordinates
    bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    double energy;
    //retrieve the energy: internal coords needed
    bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    // std::cout << "Energy is " << energy << "\n";
    return energy;
  }
};
template <class Sample_rep> 
BLN_toolbox T_BLN_energy_evaluator<Sample_rep>::bln_toolbox;
