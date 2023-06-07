#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>
#include <random>

#include <cassert>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>

#include <boost/format.hpp>

#include <CGAL/Simple_cartesian.h>
#include <CGAL/point_generators_2.h>
#include <CGAL/algorithm.h>
#include <CGAL/random_selection.h>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <boost/serialization/list.hpp>
#include <boost/serialization/utility.hpp>


namespace boost_po = boost::program_options;

using namespace CGAL;
using namespace std;

//i===============================================================================
// Geometric types to generate the data
//i===============================================================================

/*
typedef Simple_cartesian<double> R;
typedef R::Point_2 Point;
typedef Creator_uniform_2<double,Point> Creator;
typedef std::vector<Point> Vector;
*/

// Triangulation
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_2.h>
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::FT                                               FT;
typedef Vector_2<K>                                         Vector_2d;
typedef Point_2<K>                                          Point_2d;

typedef CGAL::Delaunay_triangulation_2<K> Triangulation;
typedef Triangulation::Vertex_handle Vertex_handle;
typedef Triangulation::Vertex_circulator Vertex_circulator;
//typedef Triangulation::Point Point;

// Random generation
//http://doc.cgal.org/latest/Generator/classCGAL_1_1Random.html
#include <CGAL/Random.h>

#include "boost/date_time/posix_time/posix_time.hpp" //include all types plus i/o

//http://doc.cgal.org/latest/Generator/classCGAL_1_1Random__points__in__square__2.html
typedef Creator_uniform_2<FT,Point_2d> Creator;

// Translation
#include <CGAL/Aff_transformation_2.h>
typedef Aff_transformation_2<K> Transformation; 

//i===============================================================================
// Graph types for the source/demand graphs
//i===============================================================================

/*
// The graph representation
#include "Earth_mover_distance_with_connectivity_constraints.hpp"

typedef boost::graph_traits < Graph_type >::vertex_iterator    Graph_vertex_iterator;
typedef boost::graph_traits < Graph_type >::vertex_descriptor  Graph_vertex;
typedef boost::graph_traits < Graph_type >::adjacency_iterator Graph_adjacent_vertices_iterator;
*/

typedef boost::property<boost::vertex_name_t, std::pair<bool, FT>,  Point_2d>    Vertex_property;
typedef boost::property<boost::edge_name_t, bool,  Point_2d>                     Edge_property;

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Vertex_property, Edge_property> Transition_graph;

typedef boost::graph_traits < Transition_graph >::vertex_iterator    Transition_graph_vertex_iterator;
typedef boost::graph_traits < Transition_graph >::vertex_descriptor  Transition_graph_vertex;
typedef boost::graph_traits < Transition_graph >::adjacency_iterator Graph_adjacent_vertices_iterator;

// stolen from EMD_CC_manager.hpp
// NB: use namespaces instead of prefixing by namespaces, such as
//    void boost::serialization::
namespace boost{
  namespace serialization{
    template <class Archive> 

void  serialize(Archive& ar, Point_2d& p, boost::serialization::version_type flags){

      std::list<FT> coords;
      coords.push_back(p.x()); coords.push_back(p.y());
      ar & boost::serialization::make_nvp("coords", coords);
      //p = Point_dD(coords.size(), coords.begin(), coords.end());
      
      std::list<FT>::iterator itb = coords.begin();
      // std::list<FT>::iterator ite = coords.end();
      p = Point_2d( *itb++, *itb);
    }
  }
}


// stolen from Earth_mover_distance_with_connectivity_constraints.hpp
template<class Graph_type>
void dump_graph_archive(Graph_type& g, std::string ofname)
{
  std::ofstream out(ofname.c_str());
  boost::archive::xml_oarchive* xml_out = new boost::archive::xml_oarchive(out);

  *xml_out << boost::serialization::make_nvp("graph", g);
  delete xml_out;
  out.close();
}


//i===============================================================================
// Main class
//i===============================================================================
class Data_gen{
protected:
  //typedef std::map<Vertex_handle, unsigned> Counts_map_type;
  typedef std::map<Vertex_handle, unsigned>    Counts_map_type;// ints
  typedef std::map<Vertex_handle, FT>      Mass_map_type;  // FTs

  int nb_samples_S, nb_samples_s, nb_probes;
  FT half_a5, half_a1;
  
  std::vector<Point_2d> all_samples;
  Triangulation t;
  Counts_map_type counts;
  Mass_map_type   masses;

  // used to store the ipe template
  std::vector<std::string> ipe_template;

  // to dump the xml graph
  Transition_graph g_source;
  
std::string of_prefix; // ouput_files prefix
boost::posix_time::ptime ref_time;// for random generation

public:
  Data_gen() : nb_samples_S(100), nb_samples_s(10), nb_probes(10000){
    half_a5 = 5.;// half side of containing square
    half_a1 = 1.;// half side of containted square
    of_prefix = "samples-test";
    
    ref_time = boost::posix_time::second_clock::local_time();
  }
  
  void set_nb_samples_S(int n) {nb_samples_S = n;}
  void set_nb_samples_s(int n) {nb_samples_s = n;}
  void set_nb_probes(int n) {nb_probes = n;}
  void set_of_prefix(std::string prefix) {of_prefix = prefix;}

  void voronoi_cells_size_estimate(Triangulation& t, std::vector<Point_2d>& probes, Counts_map_type& counts, unsigned nb_probes);
  void translate_points(Vector_2d trsl, std::vector<Point_2d>& points, std::vector<Point_2d>& translated);
  void sample_in_square(unsigned ns, Point_2d& left_corner, FT half_side, std::vector<Point_2d>& samples);

  void dump_samples_into_text_file(std::vector<Point_2d>& points, std::string fname);

  void load_ipe_template();
  void dump_xml_file_for_ipe(std::string ofname);
  
  void dump_xml_archive(std::string ofname);
  
  void run();
};


// Monte Carlo evaluation of the size of the Voronoi cells
//i===============================================================================
void Data_gen::
voronoi_cells_size_estimate(Triangulation& t, std::vector<Point_2d>& probes, Counts_map_type& counts, unsigned nb_probes){

  // initialize the counts
  Triangulation::Vertex_iterator vib = t.vertices_begin(), vie = t.vertices_end();
  for(; vib != vie; vib++) counts[ vib ] = 0;

  // find the NN of each probe
  std::vector<Point_2d>::iterator pib = probes.begin(), pie = probes.end();
 for(; pib != pie; pib++){
   //std::cout << "probing " << *pib << "\n";
   Triangulation::Vertex_handle nearest = t.nearest_vertex( *pib );
   counts[ nearest ]++;
 }

 // unsigned tot_count = 0;
 // FT tot_percent = 0.;
 std::map<Vertex_handle, unsigned>::iterator mib = counts.begin(), mie = counts.end();

 //std::cout << "\nPercentage of the total mass per sample\n";
 for(; mib != mie; mib++){
   unsigned n = (*mib).second;
   // tot_count += n;
   // tot_percent += FT(n)/nb_probes;
   masses[(*mib).first] = FT(n)/nb_probes; 
   //std::cout <<   FT(n)/nb_probes << " ";
 } 
 // std::cout << "\nTotals for probes and mass are  " << tot_count << " " << tot_percent << "\n";
}

// Translate the points
//i===============================================================================
void Data_gen::
translate_points(Vector_2d trsl, std::vector<Point_2d>& points, std::vector<Point_2d>& translated){
  
  Transformation translate(TRANSLATION, trsl); 
  std::vector<Point_2d>::iterator pib = points.begin(), pie = points.end();
 
  for(; pib != pie; pib++)
    translated.push_back( translate( *pib ) );
}

//http://www.boost.org/doc/libs/1_39_0/libs/random/random-generators.html
void Data_gen::
sample_in_square(unsigned ns, Point_2d& left_corner, FT half_side, std::vector<Point_2d>& samples)
{
  boost::posix_time::time_duration diff = boost::posix_time::microsec_clock::local_time().time_of_day();
  //Random toto_rand( unsigned(diff.total_milliseconds()) );
  Random toto_rand( unsigned(diff.total_microseconds()) );
  
//  Random toto_rand( (static_cast<boost::mt19937::result_type>(diff.total_milliseconds()) ) );

    /*  
  gen.seed(static_cast<boost::mt19937::result_type>(diff.total_milliseconds()));
    // unlike other distributions, uniform_01 makes its own copy of the generator it was instantiated with, so:
    zero_to_one_gen.base().seed(static_cast<boost::mt19937::result_type>(diff.total_milliseconds()));

    boost::posix_time::ptime cur_time = boost::posix_time::second_clock::local_time();
    boost::posix_time::time_duration diff = cur_time -ref_time;
    unsigned int toto = diff.total_milliseconds();
    */

    // Input iterator for points in a square [-half_side, half_side] x [-half_side, half_side]
    Random_points_in_square_2<Point_2d,Creator> square(half_side, toto_rand);

  // get the points
    std::vector<Point_2d> tmp;
  tmp.reserve(ns);
  CGAL::cpp11::copy_n(square, ns, std::back_inserter(tmp));
  
  Vector_2d trsl(left_corner.x()+half_side, left_corner.y()+half_side);
  translate_points(trsl, tmp, samples);
}


// IO operations
//i===============================================================================
void Data_gen::
dump_samples_into_text_file(std::vector<Point_2d>& points, std::string fname){
  std::ofstream ofs(fname.c_str());
  //ofs.open("one.txt");//fname);
  std::vector<Point_2d>::iterator pib = points.begin(), pie = points.end();
 
  for(; pib != pie; pib++)
    ofs << *pib << "\n";
  ofs.close();
}


void Data_gen::load_ipe_template(){
  
  std::string line, all;

  //the variable of type ifstream:
  ifstream myfile ("ipe-template.xml");
  //ofstream ofs("copy.xml");//just checking
 
  //check to see if the file is opened:
  if (myfile.is_open()){
    while (! myfile.eof() ){
      getline (myfile,line);
      //cout << line << endl;
      ipe_template.push_back(line);
      all += line + "\n";
    }
    myfile.close();
  }
  
  //ofs  << all;
  //ofs.close();
}

void Data_gen::dump_xml_file_for_ipe(std::string ofname)
 {
   std::string str, all;
   load_ipe_template();// fills ipe_template
   
   // template: 236 = 234 (header) + 2 (end)

   // 1. the header
   for(int i = 0; i <234; i++) all += ipe_template[i] + "\n";

   // 2. the coordinates
   //NB: we add the four corners to ease the graphical processing
   std::vector<Point_2d> ipe_samples = all_samples;
   ipe_samples.push_back( Point_2d(0,0) );
   ipe_samples.push_back( Point_2d(2*half_a5, 0) );
   ipe_samples.push_back( Point_2d(0,2*half_a5) );
   ipe_samples.push_back( Point_2d(2*half_a5, 2*half_a5) );

   std::vector<Point_2d>::iterator itb= ipe_samples.begin(), ite = ipe_samples.end();
   for(; itb != ite; itb++){
     Point_2d p = *itb;
     str = boost::str(boost::format("<use layer=\"alpha\" name=\"mark/disk(sx)\" pos=\"%.3f %.3f\" size=\"normal\" stroke=\"black\"/>\n") % p.x() % p.y());
     all += str;
   }

   // 3. end of file
   for(int i = 234; i <236; i++) all += ipe_template[i] + "\n";
   
   ofstream ofs(ofname.c_str());
   ofs << all;
   ofs.close();
 }


void Data_gen::dump_xml_archive(std::string ofname){

 unsigned nv = t.number_of_vertices(),  nf = t.number_of_faces();
 std::cout << boost::format("V and F=%d %d\n\n") % nv % nf;

 Triangulation::Finite_vertices_iterator vib = t.finite_vertices_begin(), vie = t.finite_vertices_end();
 Triangulation::Finite_edges_iterator eib = t.finite_edges_begin(), eie = t.finite_edges_end();
 // Triangulation::Finite_faces_iterator fib = t.finite_faces_begin();
 // Triangulation::Finite_faces_iterator fie = t.finite_faces_end();

 // vertices
 std::vector<FT> coords;
 // std::map<Vertex_handle, FT>::iterator mib = masses.begin();
 // std::map<Vertex_handle, FT>::iterator mie = masses.end();
 std::map<Vertex_handle,  Transition_graph_vertex> delaunay_vertex_to_bgl_vertex;

 // new
 coords.resize(2); // x and y
 std::vector<Transition_graph_vertex> source_vertices; source_vertices.resize(nv);
 
 for(unsigned nb=0; vib != vie; vib++, nb++){
   Point_2d p = vib->point();
   FT m = masses[ vib];

   /*   
   Transition_graph_vertex u_0 = boost::add_vertex(g_source);
   delaunay_vertex_to_bgl_vertex.insert( std::make_pair(vib, u_0) );
   
   g_source[u_0].set_index_and_pos_and_mass(nb++, -1, m);
   g_source[u_0].set_mass_static(g_source[u_0].get_mass());
   
   coords[0] = p.x(); coords[1] = p.y();
   g_source[u_0].set_point_d(2, coords.begin(), coords.end());
   */
   
   // new
   source_vertices[nb] = boost::add_vertex(g_source);
   g_source[source_vertices[nb]] = p;
   boost::put(boost::vertex_name, g_source, source_vertices[nb], std::make_pair(true, m));
   delaunay_vertex_to_bgl_vertex.insert( std::make_pair(vib, source_vertices[nb] ) );
 }

 // edges: triangle + opposite vertex
 Point_2d fake;
 int count = 0;
 for(; eib != eie; eib++){
   count++;
   unsigned opp =  (*eib).second;
   Vertex_handle u = (*eib).first->vertex( (opp+1)%3 );
   Vertex_handle v = (*eib).first->vertex( (opp+2)%3 );
   
   //FT m_u = masses[u], m_v = masses[v];
   //cout << "checking masses " << m_u << " " << m_v << "\n";
   
   //add_edge( delaunay_vertex_to_bgl_vertex[u],  delaunay_vertex_to_bgl_vertex[v], g_source);
   boost::add_edge(delaunay_vertex_to_bgl_vertex[u],  delaunay_vertex_to_bgl_vertex[v], false, g_source);
 }// edges entered
 std::cout << "Num edges: " << count << "\n";
 
 // let us dump the xml file
 dump_graph_archive(g_source, ofname);
}





void Data_gen::run()
 {
   std::vector<Point_2d> samples_S, samples_s, probes;
   Point_2d origin(0., 0.), five(5., 5.);
  
  // nb_samples samples in [0,10] x [0, 10] 
  sample_in_square(nb_samples_S, origin, half_a5, samples_S);
  sample_in_square(nb_samples_s, five, half_a1, samples_s);

  // store all samples into all_samples
  all_samples.reserve( samples_S.size() + samples_s.size() );
  all_samples.insert( all_samples.end(), samples_S.begin(), samples_S.end() );
  all_samples.insert( all_samples.end(), samples_s.begin(), samples_s.end() );

  // nb_probes probes in [0,10] x [0, 10]
  sample_in_square(nb_probes, origin, half_a5, probes);

  // insert into associated Delaunay triangulation
  std::cout << boost::format("Inserting %d+%s samples\n\n") % samples_S.size() % samples_s.size();
  t.insert(samples_S.begin(), samples_S.end());
  t.insert(samples_s.begin(), samples_s.end());

  // estimate the size of the Voronoi cells
  voronoi_cells_size_estimate(t, probes, counts, nb_probes);
  
  // filenames
  //std::string prefix = boost::str(boost::format("samples-S%s-s%s") % samples_S.size() % samples_s.size());
  boost::format fm("%s-%d-%d"); fm % of_prefix % nb_samples_S %  nb_samples_s;
  // std::string ofname_txt = of_prefix + ".txt";
  // std::string ofname_ipe = of_prefix + "-ipe.xml";
  // std::string ofname_xml = of_prefix + ".xml";
  std::string ofname_txt = fm.str() + ".txt";
  std::string ofname_ipe = fm.str() + "-ipe.xml";
  std::string ofname_xml = fm.str() + ".xml";

  
  //dump_samples_into_text_file(all_samples, ofname_txt);// text file

#pragma message("Dump of xml file for ipe is commented. Uncomment it if needed and be sure that the file ipe-template.xml is in the same directory than the program")
  // dump_xml_file_for_ipe(ofname_ipe);     // ipe file

  // dump the xml graph to be loaded by greedy.exe
  dump_xml_archive(ofname_xml);
}


 // Main
//i===============================================================================

int main(int argc, char *argv[])
{
  Data_gen engine;
  
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("samples-S,S", boost_po::value<int>(), "Nb of samples, big square")
      ("samples-s,s", boost_po::value<int>(), "Nb of samples, small square")
      ("output-prefix,o", boost_po::value<std::string>(), "File prefix")
      ;
    
    //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    

     //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    
    if (vm.count("samples-S"))  engine.set_nb_samples_S( vm["samples-S"].as<int>() );
    if (vm.count("samples-s"))  engine.set_nb_samples_s( vm["samples-s"].as<int>() );
    if (vm.count("output-file-prefix"))  engine.set_of_prefix( vm["output-file-prefix"].as<std::string>() );
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }


  engine.run();
  return 0;
}


 // todo: finalize


/*
// the samples
 int ns = 20;
 std:vector<Point_2d> samples, samplesT;
 samples.reserve(ns);
 // get the points
 CGAL::cpp11::copy_n(square, ns, std::back_inserter(samples));
 // translate them
 Vector_2d trsl(5., 5.);
 translate_points(trsl, samples, samplesT);

// the probes 
// Create 10,0000 probes
 int np = 100;
 std::vector<Point_2d> probes;
probes.reserve(np);
CGAL::cpp11::copy_n( square, np, std::back_inserter(probes));

*/

/*
// Select 100 points randomly and append them at the end of
// the current vector of points.
random_selection( points.begin(), points.end(), 100,
std::back_inserter(points));
// Create 100 points that are collinear to two randomly chosen
// points and append them to the current vector of points.
random_collinear_points_2( points.begin(), points.end(), 100,
std::back_inserter( points));
// Check that we have really created 1000 points.
assert( points.size() == 1000);
// Use a random permutation to hide the creation history
// of the point set.
std::shuffle( points.begin(), points.end(), std::mt19937(std::random_device()()));
// Check range of values.
for ( Vector::iterator i = points.begin(); i != points.end(); i++){
assert( i->x() <= 251);
assert( i->x() >= -251);
assert( i->y() <= 251);
assert( i->y() >= -251);
}
*/
