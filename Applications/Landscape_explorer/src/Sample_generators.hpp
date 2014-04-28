

template <class ExplorerTraits>
class BLN_sample_generator{

  typedef typenam ExplorerTraits::Sample_rep          Sample_rep;                                   

  Sample_rep*                m_init_point;
  bool m_initialize;
  const static int n = NATOMS;

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;


  Euclidean_distance dist;


public:

  BLN_sample_generator(){
    nb_failed_optimizations = 0;
    m_initialize = true;
  }
  ~BLN_sample_generator()
  {
  }
  void set_init_point(Sample_rep* p){
    if (p == NULL) init_point = ;
    
  }

  //returns a new random sample
  Sample_rep* get_next_sample(){


    if (initialize)
      {
	generated_points.push_back(new Sample_rep(*init_point));
	return generated_points.back();
      }

  // cartesian coords
  double q[3*n];

  // internal coords
  double myga_ic[3*n];
  
  m_bln_toolbox.get_randombln(myga_ic, q);

  std::vector<double> coords;

  for(unsigned i = 0; i < 3*n; i++ ) { 
    coords.push_back(q[i]);
  }
  
  Sample_rep* p = new Sample_rep(3*n, coords.begin(),coords.end());

  if (generated_points.size() == 0 && init_point == NULL) {
   Sample_rep* q = get_quenched_sample(p);

  }

  else  generated_points.push_back(p);
  return generated_points.back();
  }

  Sample_rep* get_next_sample_moveset_i(Sample_rep* qnear, Sample_rep*  qrand, double delta){
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
    double distance = dist(qnear, qrand);
    assert(distance > 0);
  typename CGAL::Cartesian_d<double>::Vector_d v = (qrand->get_point()- qnear->get_point())/ (distance / delta);
  typename CGAL::Cartesian_d<double>::Point_d point_new = qnear->get_point() + v;

  generated_points.push_back(new Sample_rep(point_new.dimension(), point_new.cartesian_begin(), point_new.cartesian_end()));

  //std::cout<<"Distance : "<<dist(generated_points.back(), qnear)<<" "<<dist(generated_points.back(), qrand)<<" "<<dist(qrand,qnear)<<std::endl;

  return generated_points.back();
  }
  
  // returns the extended sample of qnear: qext; 
  Sample_rep* get_next_sample_moveset_a(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    // double dist_prev[NATOMS];
    // double bond_angle[NATOMS];
    // double tor_angle[NATOMS];
    // double radii[NATOMS][NATOMS];
    // double costor[NATOMS];
    // m_bln_toolbox.get_int_coords(qnear_arr, dist_prev, bond_angle, tor_angle, radii, costor);

    // //  m_bln_toolbox.print_vec(dist_prev,"INITIAL");
    // //       double qtest[3*NATOMS];
    //  for ( unsigned i = 0; i < qnear->dimension();i++ ) qtest[i] = qnear->cartesian(i);
    m_mc_toolbox.uniform_displace(delta, qnear_arr, nb_atoms);

    //  m_bln_toolbox.get_int_coords(qnear_arr, dist_prev, bond_angle, tor_angle, radii, costor);
    
    // m_bln_toolbox.print_vec(dist_prev,"DISPLACED");

    // m_mc_toolbox.uniform_displace(delta, qtest, nb_atoms);

    //m_bln_toolbox.get_int_coords(qtest, dist_prev, bond_angle, tor_angle, radii, costor);

    // m_bln_toolbox.print_vec(dist_prev,"DISPLACED 2");


    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    //    std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    return generated_points.back();
  }
   Sample_rep* get_next_sample_moveset_g(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    m_mc_toolbox.uniform_displace_on_sphere(delta, qnear_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    //    std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
    return generated_points.back();
  }
  Sample_rep* get_next_sample_moveset_ipopt(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];
    double qext_arr[3*nb_atoms];
    double* qsol_arr;

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) {
      qnear_arr[i] = qnear->cartesian(i); 
      //initialization of q ext
      qext_arr[i]= qnear->cartesian(i); 
    }
    
    m_mc_toolbox.uniform_displace_on_sphere(delta, qext_arr, nb_atoms);
    
    Spherical_optimization_algo spherical_optimize;
    
    qsol_arr = spherical_optimize(delta, qnear_arr, qext_arr);

    if (qsol_arr != NULL) 

    //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
    else {
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ) {
	coords.push_back(qext_arr[i]);
	nb_failed_optimizations++;
      }
    }
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);

    // std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
    return generated_points.back();
  }

Sample_rep* get_quenched_sample(Sample_rep* q)
  {
  
    unsigned nb_atoms = q->get_point().dimension()/3 ;
    double q_arr[3*nb_atoms];
    double* qsol_arr;

    //the sample and its coordinates
    Sample_rep* q_quenched ;
    std::vector<double> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < q->dimension();i++ ) {
      q_arr[i] = q->cartesian(i); 
    }
        
    Unconstrained_optimization_algo quench;
    
    qsol_arr = quench(q_arr);
    

    if (qsol_arr != NULL) {

    //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
    q_quenched = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    // std::cout << "Size of generated pts vector: "<<generated_points.size()<<" "<<generated_points.capacity()<<std::endl;
    generated_points.push_back(q_quenched);

    return generated_points.back();
    
    }

    else return NULL;    
  }

};


struct BLN_energy_evaluator{

  static BLN_toolbox bln_toolbox;
  
  // Chain conformation variables
  const static int n = NATOMS;
  // static double q[3*n]; 
  // static double radii[n][n];
  // static double dist_prev[n];
  // static double x_prod[n], bond_angle[n], tor_angle[n];
  // static double costor[n], sinbond[n];
     
  double q[3*n]; 
  double radii[n][n];
  double dist_prev[n];
  double x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  // Calculate energy
  static const double rk_r = 231.2;
  static const double rk_theta = 20.0;

  
  double operator()(Sample_rep* p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = p->cartesian(i);

    //get the internal coordinates
    bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    // std::cout<<std::setprecision(20);
    //bln_toolbox.print_vec2(radii, "radii", n);
    //bln_toolbox.print_int_coords(dist_prev, bond_angle, tor_angle);
    //bln_toolbox.print_coords(q);

    double energy;
    //retrieve the energy: internal coords needed
    bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    // std::cout << "Energy is " << energy << "\n";
    return energy;
  }
};
BLN_toolbox BLN_energy_evaluator::bln_toolbox;
