#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
#include "BLN_cfortran/MC_toolbox.hpp"
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/list.hpp>
#include <SBL/CADS/ANN_in_metric_space_LAESA.hpp>
#include <boost/program_options.hpp>
//#include <boost/program_options/variables_map.hpp>

using namespace SBL;
using namespace Models;

typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef std::pair<Sample_rep*, double>    Sample_rep_with_energy;
typedef Kernel_d::Squared_distance_d      Squared_distance;   

struct Euclidean_distance
{

  typedef Squared_distance::FT FT;
  typedef Sample_rep*          Point;
private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(Sample_rep& p, Sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(Sample_rep* p, Sample_rep* q)const
  {
    return (*this)(*p, *q);
  }
  inline double operator()(const Sample_rep& p,const Sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(const Sample_rep* p, const Sample_rep* q)const
  {
    return (*this)(*p, *q);
  }
};                          
      
typedef CADS::T_ANN_in_metric_space_LAESA<Euclidean_distance, true>   NNG_query;

struct BLN_sample_generator{

  typedef T_BLN_conformation<Kernel_d>      Sample_rep;                                   

  std::vector<Sample_rep*> generated_points;
  Sample_rep*              init_point;
  const static int n = NATOMS;

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  Euclidean_distance dist;


public:


  //ar temporary! dummy constructor and set init point for compatibility with the 2d
  template<class InputIterator>
  BLN_sample_generator(InputIterator begin, InputIterator end):init_point(NULL){}

  BLN_sample_generator():init_point(NULL) {
    //initialize the random generator

  }
  ~BLN_sample_generator()
  {
    //std::cout << "Warning deleting generator" << std::endl;
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
    if(init_point != NULL)
      delete init_point;
  }
  void set_init_point(const Sample_rep& p){
    if(init_point != NULL)
      delete init_point;
    init_point = new Sample_rep(p);
  }

  void remove_last_sample(){
    delete generated_points.back();
    generated_points.pop_back();
  }
  //returns a new random sample
  Sample_rep* get_next_sample(){


    if (generated_points.size() == 0 && init_point != NULL)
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

  generated_points.push_back(p);
  return generated_points.back();
  }

  Sample_rep* get_next_sample_interp(const Sample_rep* qnear, const Sample_rep*  qrand, double delta){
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
  Sample_rep* get_next_sample_moveset(const Sample_rep* qnear, const Sample_rep*  qrand, double delta)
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

    m_mc_toolbox.uniform_displace(delta, qnear_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    // std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    return generated_points.back();
  }
 Sample_rep* get_next_sample_moveset(const Sample_rep* qnear, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qnear->get_point().dimension() );
  
    unsigned nb_atoms = qnear->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    m_mc_toolbox.uniform_displace(delta, qnear_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    // std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    return generated_points.back();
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

  
  double operator()(const Sample_rep* p){

    return (*this)(*p);

  }
  double operator()(const Sample_rep& p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = p.cartesian(i);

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


typedef BLN_sample_generator::Sample_rep       Sample_rep;
typedef BLN_sample_generator::Sample_rep       BLN_conformation;

struct Options
{
  std::string filename_save_pivots;
  double      emax;
  unsigned    nb_pivots;
  unsigned    nb_samples;

};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("output-pivots-filename,o", boost::program_options::value<std::string>(&options.filename_save_pivots)->default_value("output-pivots.xml"), "Output xml file of pivots")
    ("nb-pivots,p", boost::program_options::value<unsigned>(&options.nb_pivots)->default_value(0), "Generate a number of pivots")
    ("nb-samples,n", boost::program_options::value<unsigned>(&options.nb_samples)->default_value(0), "Generate a number of samples from which the pivots will be chosen by LAESA")

    ("energy-max,e", boost::program_options::value<double>(&options.emax)->default_value(-1), "Treshold for energy")
;

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

 

} 

template<class OutputIterator>
OutputIterator generate_pivots_with_energy_constraint(const Options& options, BLN_sample_generator& s_gen, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  unsigned nb_samples_generated = 0;
  while(nb_samples_generated < options.nb_samples)
    {
      BLN_conformation* s = s_gen.get_next_sample();
      double energy = e_eval(s);
      if (energy <=  options.emax)
	{
	  *out = Sample_rep_with_energy(s, energy);
	  out++;
	  nb_samples_generated++;
	}
    }

  return out;

}

template<class OutputIterator>
OutputIterator generate_samples(const Options& options, BLN_sample_generator& s_gen, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  unsigned nb_samples_generated = 0;
  while(nb_samples_generated < options.nb_samples)
    {
      BLN_conformation* s = s_gen.get_next_sample();
	  *out = s;
	  out++;
	  nb_samples_generated++;
    }

  return out;

}
template<class InputIterator>
void save_pivots(const Options& options, InputIterator begin, InputIterator end)

{
  std::ofstream out(options.filename_save_pivots.c_str());
  if(!out.is_open())
    {
      std::cerr << "Cannot open saved pivots file !" << std::endl;
      exit(EXIT_FAILURE);
      
    }

  std::list<Sample_rep*> samples;
  std::copy(begin, end, std::back_inserter(samples));
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("samples", samples);
  delete xml;
  out.close();

}



int main(int argc, char *argv[])
{

  BLN_sample_generator s_gen;
  Options options;

  std::list<BLN_conformation*> samples;
  parse_command_line(argc, argv, options);

  NNG_query laesa_query(options.nb_pivots);
  if(options.nb_samples > 0)
    {
      //generate samples
      generate_samples(options, s_gen, std::back_inserter(samples));
      laesa_query.insert(samples.begin(), samples.end());
      laesa_query.reset();//keep the database but rebuild the pivots
      std::cout<<"Generated samples:"<<samples.size()<<std::endl;
      
      assert(samples.size() == options.nb_samples);
      save_pivots(options, laesa_query.pivots_begin(), laesa_query.pivots_end());
    }
    
  


  
  return 0;
}
