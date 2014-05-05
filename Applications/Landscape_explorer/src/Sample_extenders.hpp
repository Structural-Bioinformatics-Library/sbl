#include "BLN_cfortran/MC_toolbox.hpp"

template <class SampleRep, class Distance>
class T_BLN_sample_extender{

  typedef  SampleRep         Sample_rep;                                   
  typedef double                                       NT;

  const static int n = NATOMS;

protected: 

  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox& m_mc_toolbox;
  // extend mode "a"-- atomic moveset, "g" --global moveset, "i" --interpolation, "o" quench on the sphere
  std::string m_extend_mode;
  //to do initialize

  NT m_displace_delta;

  Distance* dist;


public:           

  T_BLN_sample_extender(){
    dist = new Distance();
    m_extend_mode = "g";
  }
  ~T_BLN_sample_extender()
  {
  }

  void set_extend_mode(std::string& extend_mode){
    m_extend_mode = extend_mode;
  }
  inline void update(NT delta){
    m_displace_delta = delta;
  }

  inline Sample_rep operator()(Sample_rep& p){
    Sample_rep p_ext;
    switch (m_extend_mode)
      {
	//  case "i":
	//	{ p_ext = get_next_sample_moveset_i(p, m_sample_gen.get_last_sample(), m_displace_delta); break;}
      case "g":
	{ p_ext = get_next_sample_moveset_g(p, m_displace_delta); break;}
      case "a":
	{ p_ext = get_next_sample_moveset_a(p, m_displace_delta);}
     
      } 

  }

    inline Sample_rep get_next_sample_moveset_i(Sample_rep& qnear, Sample_rep&  qrand, double delta){
  //   assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  //   double distance = dist(qnear, qrand);
  //   assert(distance > 0);
  // typename CGAL::Cartesian_d<double>::Vector_d v = (qrand->get_point()- qnear->get_point())/ (distance / delta);
  // typename CGAL::Cartesian_d<double>::Point_d point_new = qnear->get_point() + v;

  // generated_points.push_back(new Sample_rep(point_new.dimension(), point_new.cartesian_begin(), point_new.cartesian_end()));

  // //std::cout<<"Distance : "<<dist(generated_points.back(), qnear)<<" "<<dist(generated_points.back(), qrand)<<" "<<dist(qrand,qnear)<<std::endl;

    }
  
  // returns the extended sample of qnear: qext; 
    inline Sample_rep get_next_sample_moveset_a(Sample_rep& p, double delta)
    {

  
    unsigned nb_atoms = p.get_point().dimension()/3 ;
    double p_arr[3*nb_atoms];

    //the sample and its coordinates
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < p.dimension();i++ ) p_arr[i] = p.cartesian(i);
    m_mc_toolbox.uniform_displace(delta, p_arr, nb_atoms);

    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ) coords.push_back(p_arr[i]) ;
    
    //create the sample
    Sample_rep p_ext(3*nb_atoms, coords.begin(), coords.end());

    return p_ext;
    }

    inline  Sample_rep get_next_sample_moveset_g(Sample_rep& p, double delta)
  {
  
    unsigned nb_atoms = p.get_point().dimension()/3 ;
    double p_arr[3*nb_atoms];

    //the  coordinates of the p_ext
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < p.dimension();i++ ) p_arr[i] = p.cartesian(i); 

    m_mc_toolbox.uniform_displace_on_sphere(delta, p_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(p_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    Sample_rep p_ext(3*nb_atoms, coords.begin(), coords.end());

    return p_ext;
  }
  // Sample_rep* get_next_sample_moveset_ipopt(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  // {

  //   assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
  //   unsigned nb_atoms = qrand->get_point().dimension()/3 ;
  //   double qnear_arr[3*nb_atoms];
  //   double qext_arr[3*nb_atoms];
  //   double* qsol_arr;

  //   //the sample and its coordinates
  //   Sample_rep* qext ;
  //   std::vector<double> coords;
    
  //   //transform coords in appropriate format in order to perform uniform displace
  //   for ( unsigned i = 0; i < qnear->dimension();i++ ) {
  //     qnear_arr[i] = qnear->cartesian(i); 
  //     //initialization of q ext
  //     qext_arr[i]= qnear->cartesian(i); 
  //   }
    
  //   m_mc_toolbox.uniform_displace_on_sphere(delta, qext_arr, nb_atoms);
    
  //   Spherical_optimization_algo spherical_optimize;
    
  //   qsol_arr = spherical_optimize(delta, qnear_arr, qext_arr);

  //   if (qsol_arr != NULL) 

  //   //reconvert to match constructor of point_d
  //     for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
  //   else {
  //     for ( unsigned i = 0; i < 3*nb_atoms;i++ ) {
  // 	coords.push_back(qext_arr[i]);
  // 	nb_failed_optimizations++;
  //     }
  //   }
  //   //create the sample
  //   qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
  //   generated_points.push_back(qext);

  //   // std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
  //   return generated_points.back();
  // }

// Sample_rep* get_quenched_sample(Sample_rep* q)
//   {
  
//     unsigned nb_atoms = q->get_point().dimension()/3 ;
//     double q_arr[3*nb_atoms];
//     double* qsol_arr;

//     //the sample and its coordinates
//     Sample_rep* q_quenched ;
//     std::vector<double> coords;
    
//     //transform coords in appropriate format in order to perform uniform displace
//     for ( unsigned i = 0; i < q->dimension();i++ ) {
//       q_arr[i] = q->cartesian(i); 
//     }
        
//     Unconstrained_optimization_algo quench;
    
//     qsol_arr = quench(q_arr);
    

//     if (qsol_arr != NULL) {

//     //reconvert to match constructor of point_d
//       for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
//     q_quenched = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
//     // std::cout << "Size of generated pts vector: "<<generated_points.size()<<" "<<generated_points.capacity()<<std::endl;
//     generated_points.push_back(q_quenched);

//     return generated_points.back();
    
//     }

//     else return NULL;    
//   }

};


