
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>
#include <fstream>
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                    Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>              Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                             Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits,
                             CGAL::Alpha_shape_vertex_base_3,
                             CGAL::Alpha_shape_cell_base_3,
                             CGAL::Alpha_shape_3>              Alpha_complex;
typedef Alpha_complex::Triangulation                                                   Triangulation;
typedef std::vector<double>                                                            Position;

#include <boost/regex.hpp>
#include <boost/format.hpp>

#include <boost/program_options.hpp>
namespace boost_po = boost::program_options;


// From Alpha_shape_2.h: enum Classification_type {EXTERIOR, SINGULAR, REGULAR, INTERIOR};
const char *classification_names[] = {"EXTERIOR", "SINGULAR", "REGULAR", "INTERIOR"};

int main(int argc, char *argv[]){


  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file must have .pdb suffix.")
      ("alpha,a", boost_po::value<float>()->default_value(1.4),  "Alpha value for alpha complex.")
      ("edges,e", boost_po::bool_switch()->default_value(false),  "Dump edges")
      ("triangles,t", boost_po::bool_switch()->default_value(false),  "Dump triangles")
      ("cells,c", boost_po::bool_switch()->default_value(false),  "Dump cells ie tets")
      ("vertex classification,l", boost_po::bool_switch()->default_value(false),  "Dump atomid with alpha shape classification status (ext, singular, regular, interior")
      ;
  
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 

    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    
    if ( vm.count("filename")==0  && vm.count("alpha") ==0 ){
	  std::cerr << "Provide PDB file and alpha value" << desc << std::endl; exit(EXIT_FAILURE);}

    // options passed from the command line
    std::string ifname = vm["filename"].as<std::string>();
    double alpha = vm["alpha"].as<float>();
  
  // Input PDB file and loader
  //i===============================================================================
  const boost::regex re_dot_pdb(".pdb");
  if (! boost::regex_search(ifname, re_dot_pdb))
     {std::cerr << "Provide a PDB file"; exit(EXIT_FAILURE);}

  Molecular_geometry_loader loader;
  loader.add_input_file_name( ifname );
  loader.load(true, std::cout);
  
  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(loader.get_geometric_model().atoms_begin(),
                            loader.get_geometric_model().atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms (GENERAL mode is set
  //to include all simplices, as opposed to the default REGULARIZED
  //mode)
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);
  A.set_mode(Alpha_complex::GENERAL);
  A.set_alpha(alpha);

  // Dump edges
  //i===============================================================================
  if ( vm["edges"].as<bool>()){
    std::string ofname_edges = boost::regex_replace(ifname, re_dot_pdb, "-alpha-complex-edges.txt");
    std::cout << boost::format("Dumping edges for file %s and alpha value=%.2f into output file %s\n") % ifname % alpha % ofname_edges;
    std::cout << std::flush;
    
    std::ofstream edges_file;
    edges_file.open( ofname_edges );  //"Alpha_complex_edges_pdb_"+pdb_code+".txt");
  
    for(Alpha_complex::Finite_edges_iterator  it = A.finite_edges_begin() ; it != A.finite_edges_end()   ; it++)
      if(A.classify(*it) != Alpha_complex::EXTERIOR) {

	// an edge is a triple: (cell, vertex_index, vertex_index)

	typename Alpha_complex::Vertex_handle v1 = (*it).first->vertex ( (*it).second );
	typename Alpha_complex::Vertex_handle v2 = (*it).first->vertex ( (*it).third );
	if (v1->has_particle() && v2->has_particle()){
          typename Particle_traits::Particle_type w1 = v1->get_particle();
          typename Particle_traits::Particle_type w2 = v2->get_particle();
	  int a = w1.atom_serial_number(), b  = w2.atom_serial_number();
          edges_file << std::min(a,b) << " " << std::max(a,b) << std::endl;
	}
      }
    edges_file.close();
  }//edges
  // Dump Atom id and classification
  //i===============================================================================
  if ( vm["classification"].as<bool>()){
      std::string ofname_classification = boost::regex_replace(ifname, re_dot_pdb, "-alpha-complex-atom-classification.txt");
      std::cout << boost::format("Dumping atomid with alpha shape classification for file %s and alpha value=%.2f into output file %s\n") % ifname % alpha % ofname_classification;
      std::cout << std::flush;

      std::ofstream classification_file;
      classification_file.open( ofname_classification );  //"Alpha_complex_atom_classification_pdb_"+pdb_code+".txt");

      for(Alpha_complex::Finite_vertices_iterator  it = A.finite_vertices_begin() ; it != A.finite_vertices_end()   ; it++) {

          typename Alpha_complex::Vertex_handle v1 = it;
          if (v1->has_particle()){
                typename Particle_traits::Particle_type w1 = v1->get_particle();
              if(A.classify(v1)==Alpha_complex::EXTERIOR){
                  classification_file << w1.atom_serial_number() << " " << "exterior" << std::endl;
              }
              else {
                  if(A.classify(v1)==Alpha_complex::INTERIOR){
                      classification_file << w1.atom_serial_number() << " " << "interior" << std::endl;
                  }
                  else {
                      if(A.classify(v1)==Alpha_complex::SINGULAR){
                          classification_file << w1.atom_serial_number() << " " << "singular" << std::endl;
                      }
                      else{
                          if(A.classify(v1)==Alpha_complex::REGULAR){
                              classification_file << w1.atom_serial_number() << " " << "regular" << std::endl;
                          }
                      }
                  }
              }

          }
      }
      classification_file.close();
  }//classification

  // Dump Atom id and classification
  //i===============================================================================
  if ( vm["classification"].as<bool>()){
      std::string ofname_classification = boost::regex_replace(ifname, re_dot_pdb, "-alpha-complex-atom-classification.txt");
      std::cout << boost::format("Dumping atomid with alpha shape classification for file %s and alpha value=%.2f into output file %s\n") % ifname % alpha % ofname_classification;
      std::cout << std::flush;

      std::ofstream classification_file;
      classification_file.open( ofname_classification );  //"Alpha_complex_atom_classification_pdb_"+pdb_code+".txt");

      for(Alpha_complex::Finite_vertices_iterator  it = A.finite_vertices_begin() ; it != A.finite_vertices_end()   ; it++) {
          typename Alpha_complex::Vertex_handle v1 = it;
          if (v1->has_particle()){
                typename Particle_traits::Particle_type w1 = v1->get_particle();
		boost::format fm("%d %s"); fm %  w1.atom_serial_number() % classification_names[A.classify(v1)] ;
		classification_file << fm;
	  }
      }
      classification_file.close();
  }

  
  if ( vm["edges"].as<bool>() ||  vm["edges"].as<bool>()){
     {std::cerr << "Not implemented yet"; exit(EXIT_FAILURE);}
  }
  
  return 0;
}
