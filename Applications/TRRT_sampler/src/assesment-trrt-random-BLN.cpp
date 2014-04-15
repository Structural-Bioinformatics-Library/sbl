#include "TRRT_sampler_traits.hpp"
#include "TRRT_sampler_manager.hpp"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include "lrmsd.h"
#include "BLN_cfortran/MC_toolbox.hpp"
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
// #include <boost/serialization/list.hpp>
#include <boost/graph/adjacency_iterator.hpp>

using namespace SBL;
using namespace Models;


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef std::pair<Sample_rep*, double>    Sample_rep_with_energy;
typedef Kernel_d::Squared_distance_d      Squared_distance;                           
struct Euclidean_distance
{

  typedef Squared_distance::FT    FT;
  typedef Sample_rep_with_energy  Point;

private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(const Sample_rep& p, const Sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(const Sample_rep* p, const Sample_rep* q)const
  {
    return (*this)(*p, *q);
  }
  inline double operator()(const Sample_rep_with_energy& p, const Sample_rep_with_energy& q)const
  {
    return (*this)(p.first, q.first);
  }
};                  

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;
  typedef Sample_rep_with_energy                                   Point;
  
  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  FT operator()(const Sample_rep& p1, const Sample_rep& p2)const{

    Point_3_list struct_3n1, struct_3n2;
    for( unsigned int i=0; i < p1.dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1.cartesian(i),p1.cartesian(i+1),p1.cartesian(i+2)));

    for( unsigned int i=0; i < p2.dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2.cartesian(i),p2.cartesian(i+1),p2.cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }
  FT operator()(const Sample_rep* p1, const Sample_rep* p2)const{
    return (*this)(*p1, *p2);
  }
  FT operator()(const Sample_rep_with_energy& p1, const Sample_rep_with_energy& p2)const{
    return (*this)(p1.first, p2.first);
  }
};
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


  //converts the internal coords myga_ic(input) into cartesian coords q(ouput)
  // void convert_int_to_cartesian(double myga_ic[], double q[]){
    
  // const int n = NATOMS;

  // // set up the molecule and forcefield
  // double ljrep_bln[n][n], ljatt_bln[n][n];
  // double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  // char beadletter[n+1], blnsstruct[n+1];

  // strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  // strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  // m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

  // m_bln_toolbox.get_cart_from_ic(myga_ic, q, n);

  // }

  // //converts the cartesian coords q(input) to internal coords myga_ic(output) 

  // void convert_cartesian_to_int(double myga_ic[], double q[]){
    

  // const int n = NATOMS;

  // // Set up the molecule and forcefield
  // double ljrep_bln[n][n], ljatt_bln[n][n];
  // double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  // char beadletter[n+1], blnsstruct[n+1];
  // double dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  // double x[n], y[n], z[n];
  // double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  // double dist_prev[n], x_prod[n], bond_angle[n], tor_angle[n];
  // double costor[n], sinbond[n];
  // double dfac[n];
  // strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  // strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  // m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);
  // // std::cout<<"Cartesian" ;
  // // for (unsigned i =0; i< 3*n; i++) std::cout<<q[i]<<" " ;
  // // std::cout<<std::endl;
  // m_bln_toolbox.get_int_coords(q, a_bln, b_bln, c_bln, d_bln, dfac, x, y, z, xr, yr, zr, dot_prod, x_prod, dist_prev, bond_angle, tor_angle, radii, costor, sinbond);
  
  // m_bln_toolbox.combine_ic_arrays(dist_prev, bond_angle, tor_angle, myga_ic,n);
  // }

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
    std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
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


// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Lrmsd_distance>   NNG_query;
// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Euclidean_distance>   NNG_query;
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>                      ANN;
typedef SBL::CADS::T_ANN_meta<ANN>                                   NNG_query;
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Lrmsd_distance>                      ANN_lrmsd;
typedef SBL::CADS::T_ANN_meta<ANN_lrmsd>                                   NNG_query_lrmsd;

struct Sampler_traits
{
public:
  typedef Sample_rep            SampleRep;
  typedef BLN_sample_generator  Sample_generator;
  typedef BLN_energy_evaluator  Height_evaluator;
  typedef NNG_query             NearestNeighborQueryEngine;
};

typedef T_RRT_sampler<Sampler_traits> TRRT_sampler;

//typedef T_File_loader_for_points_d<BLN_conformation>                         File_loader;
typedef T_Points_d_file_loader<Kernel_d::Point_d>                             File_loader; 

struct Options
{
  std::string filename_random;
  std::string filename_save_probes;
  std::string filename_trrt;
  std::string filename_sample;
  std::string wales_filename_sample;
  double      emax;
  unsigned    generate;
  double      delta_displace;
  unsigned    nb_neighbours;
  std::string extend_mode;
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("output-probe-filename,o", boost::program_options::value<std::string>(&options.filename_save_probes)->default_value("output-probes.txt"), "Output file of probes")
    ("probe-filename,p", boost::program_options::value<std::string>(&options.filename_random)->default_value(""), "File containing a list of probes")
    ("trrt-filename,t", boost::program_options::value<std::string>(&options.filename_trrt)->default_value(""), "Tree xml file")
    ("sample-filename,s", boost::program_options::value<std::string>(&options.filename_sample)->default_value(""), "Sample txt file")
    ("wales-sample-filename,w", boost::program_options::value<std::string>(&options.wales_filename_sample)->default_value(""), "Wales minima file")
    ("generate-probes,g", boost::program_options::value<unsigned>(&options.generate)->default_value(0), "Generate a number of probes")
    ("energy-max,e", boost::program_options::value<double>(&options.emax)->default_value(-1), "Treshold for energy")
    ("delta-displace,d", boost::program_options::value<double>(&options.delta_displace)->default_value(-1), "Delta distance for generating energetic profile ")
    ("histograms-of-energies,h", boost::program_options::value<unsigned>(&options.nb_neighbours)->default_value(0), "Plots the histograms of energies around the samples; Precise the number of random points around a sample")
    ("extend-mode,m", boost::program_options::value<std::string>(&options.extend_mode)->default_value("a"), "Plots the histograms of energies around the samples; Precise the number of random points around a sample");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(!vm.count("probe-filename") && !vm.count("generate-probes"))
    {
      std::cerr << "You should either load a file of probes or generate them (conflict -p -g)" << std::endl;
      exit(EXIT_FAILURE);
    }

  if(options.filename_trrt != "" && options.filename_sample != "")
    {
      std::cerr << "You should either load a samples txt file or a tree xml file (conflict -t -s)" << std::endl;
      exit(EXIT_FAILURE);
    }
  if(options.emax < 0 && options.generate != 0 )
    {
      std::cerr << "You should provide a maximum energy (option -e)" << std::endl;
      exit(EXIT_FAILURE);
    }

  if((options.delta_displace != -1 && options.nb_neighbours == 0) || (options.delta_displace == -1  && options.nb_neighbours != 0))
    {
      std::cerr << "You should provide both a delta displace and a nb of samples to generate around a probe or a trrt-sample (-d and -h)" << std::endl;
      exit(EXIT_FAILURE);
    }

} 

template<class InputIterator>
void dump_energies_of_neighbor_points(const Options& options, BLN_sample_generator& s_gen, InputIterator begin, InputIterator end, std::ostream& out){
  BLN_energy_evaluator e_eval;
  BLN_conformation* s ;
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  std::list<std::list<double> > energies_list;
  for(InputIterator it = begin; it != end; it++){
    unsigned k =0;
    std::list<double> energies;
    double e =  e_eval(it->first);
    while(k < options.nb_neighbours){

      if (options.extend_mode == "a")
	s = s_gen.get_next_sample_moveset_a(it->first,it->first,options.delta_displace);
      else if (options.extend_mode == "g")
      	s = s_gen.get_next_sample_moveset_g(it->first,it->first,options.delta_displace);
      else {
	std::cerr << "Local energy profiles work for atomic and global moveset only" << std::endl;
	exit(0);
      }
      energies.push_back(e_eval(s) - e); 
      k++;
    }
    energies_list.push_back(energies);
  }
  *xml  << boost::serialization::make_nvp("all_energies", energies_list);
  delete xml;
}
// template<class InputIterator>
// void dump_energies_of_neighbor_points(const Options& options, BLN_conformation& s, InputIterator begin, InputIterator end, std::ostream& out){
//   BLN_energy_evaluator e_eval;
//   BLN_conformation* s ;
//   boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
//   std::list<std::list<double> > energies_list;
//   for(InputIterator it = begin; it != end; it++){
//     unsigned k =0;
//     std::list<double> energies;
//     double e =  e_eval(it->first);
//     while(k < options.nb_neighbours){
//       s = s_gen.get_next_sample_moveset(it->first,it->first,options.delta_displace);
//       energies.push_back(e_eval(s) - e); 
//       k++;
//     }
//     energies_list.push_back(energies);
//   }
//   *xml  << boost::serialization::make_nvp("all_energies", energies_list);
//   delete xml;
// }

void dump_incident_edges_statistics(std::ostream&out, TRRT_sampler::Tree& tree)
{
  for(typename TRRT_sampler::Vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++){

    std::pair<typename TRRT_sampler::Adjacency_iterator, typename TRRT_sampler::Adjacency_iterator> p =  boost::adjacent_vertices(*it, tree);
    out << std::distance(p.first,p.second)<<" ";}
 
  }
template<class OutputIterator>
OutputIterator generate_probes(const Options& options, BLN_sample_generator& s_gen, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  unsigned nb_samples_generated = 0;
  while(nb_samples_generated < options.generate)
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
template<class InputIterator>
void save_probes(const Options& options, InputIterator begin, InputIterator end)

{
  std::ofstream out(options.filename_save_probes.c_str());
  if(!out.is_open())
    {
      std::cerr << "Cannot open saved probes file !" << std::endl;
      exit(EXIT_FAILURE);
      
    }

  out<<std::distance(begin,end)<<" "<<(begin->first)->dimension()<<std::endl;

  for(InputIterator it = begin; it != end; it++)
    {
      BLN_conformation* p = it->first;
      unsigned dim = p->dimension();
      for (unsigned i = 0; i< dim; i++) out<< p->cartesian(i) <<" ";
      out<<std::endl;
    }

  out.close();


}

template<class OutputIterator>
OutputIterator load_probes(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  std::ifstream in(options.filename_random.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open probes file !" << std::endl;
      exit(EXIT_FAILURE);

    }

  std::vector<BLN_conformation> samples;
  std::cout<<"Samples : "<<samples.size()<<std::endl;
  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);
      *out = Sample_rep_with_energy(new BLN_conformation(samples[i]), energy);
      out++;
    }

  in.close();

  return out;

}

template<class OutputIterator>
OutputIterator load_from_trrt(const Options& options, 
			      NNG_query& query, 
			      BLN_sample_generator& s_gen,
			      OutputIterator out)
{
  std::ifstream in(options.filename_trrt.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open trrt file !" << std::endl;
      exit(EXIT_FAILURE);

    }

  TRRT_sampler sampler(query, s_gen);
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);

  std::string bin_filename;
  *xml >> boost::serialization::make_nvp("samples_file_name", bin_filename);

  std::ifstream in_bin(bin_filename.c_str(), std::ios::binary);
  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
  std::list<Sample_rep*> samples;
  *bin >> boost::serialization::make_nvp("samples",  samples);
  delete bin;
  in_bin.close();

  *xml >> boost::serialization::make_nvp("tree_sampler", sampler);
  delete xml;

  for(typename TRRT_sampler::Vertex_iterator it = boost::vertices(sampler.get_tree()).first; it != boost::vertices(sampler.get_tree()).second; it++)
    {
      *out = Sample_rep_with_energy(sampler.get_tree()[*it].sample, sampler.get_tree()[*it].energy);
      out++;
    }


  in.close();
  return out;
}
void load_tree_trrt(const Options& options,TRRT_sampler& sampler)
{
  std::ifstream in(options.filename_trrt.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open trrt file !" << std::endl;
      exit(EXIT_FAILURE);

    }
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  std::string bin_filename;
  *xml >> boost::serialization::make_nvp("samples_file_name", bin_filename);

  std::ifstream in_bin(bin_filename.c_str(), std::ios::binary);
  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
  std::list<Sample_rep*> samples;
  *bin >> boost::serialization::make_nvp("samples",  samples);
  delete bin;
  in_bin.close();
  *xml >> boost::serialization::make_nvp("tree_sampler", sampler);
  delete xml;


}

template<class OutputIterator>
OutputIterator load_from_bin(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  std::ifstream in(options.filename_sample.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open trrt file !" << std::endl;
      exit(EXIT_FAILURE);

    }
  // std::string bin_filename;
  //  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  // *xml >> boost::serialization::make_nvp("samples_file_name", bin_filename);
 std::ifstream in_bin(options.filename_sample.c_str(), std::ios::binary);

  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
  std::cout<<"Opened"<<std::endl;
  std::list<Sample_rep*> samples;
  *bin >> samples;
  delete bin;
  in_bin.close();
  // delete xml;

  for(typename std::list<Sample_rep*>::const_iterator 
	it = samples.begin(); it != samples.end(); it++)
    {
      double energy = e_eval(**it);

      if (energy <=  options.emax){
	*out = Sample_rep_with_energy(new BLN_conformation(**it), energy);
	out++;}
    }
  return out;
}

template<class OutputIterator>
OutputIterator load_from_samples(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;



  // std::string wales_100 ="wales_threshold_m100.txt";
  // std::ofstream out_wales_100(wales_100.c_str());

  File_loader file_loader;
  file_loader.m_file_names.push_back(options.wales_filename_sample.c_str());
  file_loader.build();

  std::vector<BLN_conformation> samples;
  
  for(unsigned i = 0; i < file_loader.get_data().size(); i++)
    samples.push_back(BLN_conformation(file_loader.get_data()[i]));

  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);

      //   std::cout<<"Wales energy"<<energy<< "of point"<<samples[i].get_point()<< std::endl;

      if (energy <=  options.emax)
	{
	  // out_wales_100 << samples[i].get_point()<<std::endl;
	  *out = Sample_rep_with_energy(new BLN_conformation(samples[i]), energy);
	  //std::cout<<"Wales energy under 100"<<energy<<std::endl;
	  out++;
	}
    }
  
  //  out_wales_100.close();
  return out;
}
template<class InputIterator, class OutputIterator>
OutputIterator select_samples (unsigned nb_profiles, InputIterator begin, InputIterator end, OutputIterator out){	
  std::set<unsigned> rand_pos;					  
  while(rand_pos.size() < nb_profiles)
    rand_pos.insert(rand() % std::distance(begin,end) + 1);
  unsigned cont = 0;
  for(InputIterator it = begin; it != end; it++){
    if (rand_pos.find(cont) != rand_pos.end()){
      out = *it;
      out++; }
    cont++;}
  return out;
}
int main(int argc, char *argv[])
{

  BLN_sample_generator s_gen;
  Options options;

  std::map<BLN_conformation*, double> sample2energy_map_probes;
  std::map<BLN_conformation*, double> sample2energy_map_samples;
  parse_command_line(argc, argv, options);
  


  if(options.wales_filename_sample.compare("") != 0){

    Lrmsd_distance dist;

    unsigned pos = options.filename_sample.find(".bin"); 
    unsigned pos2 = options.wales_filename_sample.find("/"); 
    std::string wales_fn = options.wales_filename_sample;
    std::cout<<"pos2"<<pos2<<std::endl;
    wales_fn.replace(wales_fn.begin(),wales_fn.begin()+ pos2+1, "");

    std::string  comp_fn = options.filename_sample ;
    comp_fn.resize(pos);
    comp_fn =  comp_fn +"_vs_"+ wales_fn;
    std::ofstream out_comp(comp_fn.c_str());

    std::cout<<"Comparison to wales minima in file: "<<comp_fn<<" "<<options.wales_filename_sample<<std::endl;

    load_from_samples(options, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
    std::cout<<"Loaded the wales minima under threshold: "<<options.emax<<" "<< 
      sample2energy_map_probes.size()<<std::endl;

    load_from_bin(options, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));
    std::cout<<"Loaded the quenched minima"<<std::endl;

    //construct the database
    //NNG_query_lrmsd nng(dist);
    NNG_query_lrmsd nng(dist, 5);
    boost::progress_display show_progress_database(sample2energy_map_probes.size());
    for(typename std::map<BLN_conformation*, double>::iterator 
	  it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
      {
	++show_progress_database;
	nng.insert(*it);
      }

    //queries
    boost::progress_display show_progress(sample2energy_map_samples.size());
    unsigned cont_common = 0;
    for(typename std::map<BLN_conformation*, double>::iterator 
	it = sample2energy_map_samples.begin(); it != sample2energy_map_samples.end(); it++)
      {
	++show_progress;
	Sample_rep_with_energy p = nng(*it);
	// out_comp << dist(*it, p) << " " << it->second << " " << p.second <<std::endl;
	out_comp << nng.get_distance(*it, p) << " " << it->second << " " << p.second <<std::endl;
	if (nng.get_distance(*it, p) <= 1e-5) cont_common++;
      }
    out_comp << cont_common<<" "<<  sample2energy_map_samples.size() - cont_common << " " << sample2energy_map_probes.size() - cont_common ;

      return 0; 
  }

    

  //probes work
  if(options.generate > 0)
    {
      generate_probes(options, s_gen, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
      std::cout<<"Generated samples:"<<sample2energy_map_probes.size()<<std::endl;
      assert(sample2energy_map_probes.size() == options.generate);
      save_probes(options, sample2energy_map_probes.begin(), sample2energy_map_probes.end());
    }
  else if(options.filename_random.compare("") != 0)
    load_probes(options, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
    
  NNG_query query;

  //samples to compare work
  if(options.filename_trrt.compare("") != 0){
    load_from_trrt(options, query, s_gen, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));

    TRRT_sampler sampler(query, s_gen);

    load_tree_trrt(options, sampler);

    std::string samples_string = "trrt_samples_incident_edges.hist";
    std::ofstream out_edges_stat(samples_string.c_str());
    dump_incident_edges_statistics(out_edges_stat, sampler.get_tree());
  }
  else if(options.filename_sample.compare("") != 0)
    load_from_samples(options, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));

  else return 0;   
  //samples to compare work
  Euclidean_distance dist;
  NNG_query knn;
  unsigned nb_pivots = 10;
  std::cout << "number of samples: " << sample2energy_map_samples.size() << std::endl;
  std::cout << "number of probes: " << sample2energy_map_probes.size() << std::endl;
  if (options.delta_displace != -1){

    std::string samples_string1 = "trrt_samples_energy_profile_atomic.xml";

    std::string samples_string2 = "trrt_samples_energy_profile_global.xml";

    std::ofstream fp_hist_s1(samples_string1.c_str());
    std::ofstream fp_hist_s2(samples_string2.c_str());

    srand (time(NULL));
    unsigned nb_profiles = 100;

    std::map<BLN_conformation*, double> selected_samples;
    select_samples(nb_profiles, sample2energy_map_samples.begin(), sample2energy_map_samples.end(), std::inserter(selected_samples, selected_samples.begin()));
    assert(selected_samples.size() == nb_profiles);

    options.extend_mode = "a";
    options.delta_displace = .01;
    dump_energies_of_neighbor_points(options, s_gen, selected_samples.begin(), selected_samples.end(), fp_hist_s1);
    options.delta_displace = .083;

    options.extend_mode = "g";
    
    dump_energies_of_neighbor_points(options, s_gen, selected_samples.begin(), selected_samples.end(), fp_hist_s2);
    fp_hist_s1.close(); fp_hist_s2.close();
    
    //ar just dump the xml with histograms temp!
    return 0;

    std::string  samples_string = "random_samples_energy_profile.xml";
    std::ofstream fp_hist_p(samples_string.c_str());
    dump_energies_of_neighbor_points(options, s_gen, sample2energy_map_probes.begin(), sample2energy_map_probes.end(),fp_hist_p);
    fp_hist_p.close();
  }
  
  // knn.build(sample2energy_map_samples.begin(), sample2energy_map_samples.end(), nb_pivots);
  knn.insert(sample2energy_map_samples.begin(), sample2energy_map_samples.end());

  double average = 0;
  std::cout<<"Distances :"<<std::endl;

  for(typename std::map<BLN_conformation*, double>::iterator 
	it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
    {
      const Sample_rep_with_energy& p = knn(*it);
      average += dist(it->first, p.first);
      std::cout<<"Distance :"<<dist(it->first, p.first)<<std::endl;
    }
  average /= sample2energy_map_probes.size();
  std::cout << "Average shortest distance: " << average << std::endl;
   



  
  return 0;
}
