#ifndef _SAMPLE_GENERATORS_HPP_
#define _SAMPLE_GENERATORS_HPP_

#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include "optimization/Unconstrained_optimization_algo.hpp"
#include "Energy_landscape_sample.hpp"
#include <CGAL/Box_intersection_d/Box_d.h>

#include "boost/date_time/posix_time/posix_time.hpp" //include all types plus i/o
template <class ELSample, class NumberType = double>
class T_BLN_sample_with_energy_generator{
public:
  typedef ELSample          EL_sample;  
  typedef NumberType        FT;
  bool m_initialize;
  const static int n = NATOMS;
  typedef CGAL::Box_intersection_d::Box_d<FT, BLN_DIMENSION> Bounding_box_d;
  typedef boost::mt19937 RNGType;

             

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;

  Bounding_box_d m_bbox;

  boost::posix_time::time_duration m_diff;
  RNGType                          m_rng;
  boost::uniform_real<>            m_distribution;
  boost::variate_generator< RNGType, boost::uniform_real<> > m_dice;

  bool m_verbose;
  std::ostream* m_log;  

public:

  T_BLN_sample_with_energy_generator():
    m_diff(boost::posix_time::microsec_clock::local_time().time_of_day()),
    m_rng(m_diff.total_microseconds()),
    m_distribution(0, 1),
    m_dice(this->m_rng, this->m_distribution){
  }
  ~T_BLN_sample_with_energy_generator()
  {
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = &log;}

  inline void set_options(boost::program_options::options_description& options)
  {
  }
 
  template <class InputIterator>
  void update(InputIterator begin, InputIterator end)
  {
  }
  //returns a new random sample and its energy
  EL_sample operator()(){

    
    // cartesian coords
    double q[3*n];
    
    // internal coords
    double myga_ic[3*n];
  
    m_bln_toolbox.get_randombln(myga_ic, q);

    std::vector<FT> coords;

    for(unsigned i = 0; i < 3*n; i++ ) { 
      coords.push_back(q[i]);
    }
  
    EL_sample p;
    ELSampleConcept::default_sample(p);
    ELSampleConcept::make_sample(3*n, coords.begin(), coords.end(), p);
    return p;
  }

};
template <class ELSample, class NumberType = double>
class T_BLN_sample_with_energy_generator_bbox{
public:
  typedef ELSample          EL_sample;  
  typedef NumberType        FT;
  bool m_initialize;
  const static int n = NATOMS;
  typedef CGAL::Box_intersection_d::Box_d<FT, BLN_DIMENSION> Bounding_box_d;
  typedef boost::mt19937 RNGType;

             

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;

  Bounding_box_d m_bbox;
  unsigned       m_is_init_bbox;

  boost::posix_time::time_duration m_diff;
  RNGType                          m_rng;
  boost::uniform_real<>            m_distribution;
  boost::variate_generator< RNGType, boost::uniform_real<> > m_dice;
  
  bool m_verbose;
  std::ostream* m_log;

public:

  T_BLN_sample_with_energy_generator_bbox():
    m_bbox(false),
    m_is_init_bbox(0),
    m_diff(boost::posix_time::microsec_clock::local_time().time_of_day()),
    m_rng(m_diff.total_microseconds()),
    m_distribution(0, 1),
    m_dice(this->m_rng, this->m_distribution){
  }
  ~T_BLN_sample_with_energy_generator_bbox()
  {
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = &log;}

  inline void set_options(boost::program_options::options_description& options)
  {
  }
  
  template <class InputIterator>
  void update(InputIterator begin, InputIterator end)
  {
    FT coords[BLN_DIMENSION];
    unsigned i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
      coords[i] = *it;
    this->m_bbox.extend(coords);
    this->m_is_init_bbox++;
  }
  
  inline EL_sample get_random_sample_in_bbox(void)
  {
    std::vector<FT> coords;
    for(unsigned i = 0; i < 3*n; i++)
      {
	FT radius = (this->m_bbox.max_coord(i) - this->m_bbox.min_coord(i))/2;
	FT a = this->m_bbox.min_coord(i) - radius;
	FT b = this->m_bbox.max_coord(i) + radius;
	FT x = m_dice();
	coords.push_back((b - a + 1)*x + a);  
      }
    EL_sample p;
    ELSampleConcept::default_sample(p);
    ELSampleConcept::make_sample(3*n, coords.begin(), coords.end(), p);

    //  (*this->m_log)<<"First coord of sample"<<*coords.begin()<<std::endl;
    return p;
  }

  //returns a new random sample and its energy
  EL_sample operator()(){

    if(this->m_is_init_bbox > 1)
      return this->get_random_sample_in_bbox();
    
    
    // cartesian coords
    double q[3*n];
    
    // internal coords
    double myga_ic[3*n];
  
    m_bln_toolbox.get_randombln(myga_ic, q);

    std::vector<FT> coords;

    for(unsigned i = 0; i < 3*n; i++ ) { 
      coords.push_back(q[i]);
    }
  
    EL_sample p;
    ELSampleConcept::default_sample(p);
    ELSampleConcept::make_sample(3*n, coords.begin(), coords.end(), p);
    return p;
  }

};
template <class PointD, class ELSample, class NumberType = double>
class T_BLN_sample_with_energy_generator_from_file{

public:
  typedef ELSample          EL_sample;  
  typedef NumberType        FT;
  const static int n = NATOMS;

private:
  typedef SBL::Models::T_Points_d_file_loader<PointD>  File_loader; 
             

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)

  bool      m_is_initialized;
  std::string                   m_random_points_file_name;
  unsigned                      m_current_random_point;

   std::set<ELSample>    m_random_points;
  bool m_verbose;
  std::ostream* m_log;

public:

  T_BLN_sample_with_energy_generator_from_file():
    m_is_initialized(false), m_current_random_point(0){
  }
  ~T_BLN_sample_with_energy_generator_from_file()
  {
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = &log;}

  inline void set_options(boost::program_options::options_description& options)
  {
    options.add_options()
      ("random-points-file,r", boost::program_options::value<std::string>(&this->m_random_points_file_name), 
       "Precomputed sequence of random points from a file");
  }
  inline std::string get_name(void)const
  {
    return "Generator random points by reading from file";
  }

  template <class InputIterator>
  void update(InputIterator begin, InputIterator end)
  {
  }
  inline void load_random_points(void)
  {
    File_loader file_loader;
    file_loader.get_file_names().push_back(m_random_points_file_name.c_str());
    file_loader.load();
  
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      {
	ELSample p;
	ELSampleConcept::default_sample(p);
	ELSampleConcept::make_sample(file_loader.get_data()[i], p);

	this->m_random_points.insert(p);
      }
    (*this->m_log)<<"Loaded random points: "<<this->m_random_points.size()<<std::endl;

    this->m_is_initialized = true;

  }

  //returns a new random sample and its energy
  EL_sample operator()(){
    
    if(!this->m_is_initialized)
      load_random_points();
    m_current_random_point++;
    typename std::set<EL_sample>::iterator it = this->m_random_points.begin();
    //   (*this->m_log)<<"nb of points generated: "<<m_current_random_point<<" "<<this->m_random_points.size()<<std::endl;

    if (m_current_random_point == this->m_random_points.size()) m_current_random_point = 1;
    std::advance(it,m_current_random_point-1);
  return (*it);
    
  }

};
template <class EL_sample, class NumberType = double>

  class T_BLN_quencher{

    typedef NumberType FT;

  public:
   inline std::pair<bool, EL_sample> operator()(const EL_sample& p)
  {
    double p_arr[ELSampleConcept::get_sample(p).get_point().dimension()];

    std::vector<FT> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < ELSampleConcept::get_sample(p).get_point().dimension();i++ ) {
      p_arr[i] = CGAL::to_double(ELSampleConcept::get_sample(p).get_point().cartesian(i)); 
    }
        
    Unconstrained_optimization_algo quench;
    double* psol_arr = quench(p_arr);
    EL_sample p_quenched;
    ELSampleConcept::default_sample(p_quenched);
    if (psol_arr != NULL) {

      //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < ELSampleConcept::get_sample(p).get_point().dimension();i++ ){ coords.push_back(psol_arr[i]); }
      ELSampleConcept::make_sample(ELSampleConcept::get_sample(p).get_point().dimension(), coords.begin(), coords.end(), p_quenched);
      return std::make_pair(true, p_quenched);
    }
    else 
      {
	return std::make_pair(false, p_quenched);
      }
  }

};

template <class ELSample, class NumberType = double>
class T_BLN_energy_evaluator{

public:
  typedef NumberType FT;
private:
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

public:
  FT operator()(const ELSample& p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = CGAL::to_double(ELSampleConcept::get_sample(p).cartesian(i));

    //get the internal coordinates
    bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    double energy;
    //retrieve the energy: internal coords needed
    bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    //    std::cout << "Energy is " << energy << "\n";
    return FT(energy);
  }
};
template <class ELSample, class NumberType> 
BLN_toolbox T_BLN_energy_evaluator<ELSample, NumberType>::bln_toolbox;

#endif
