
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/IO/Unified_molecular_system_loader.hpp>
#include <iostream>
#include <fstream>
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>              Particle_traits;
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>              Particle_traits;

typedef Particle_traits::Annotator_default                                          Particle_annotator;
typedef Particle_traits::Annotator_default                                          Particle_annotator;

typedef SBL::IO::T_Unified_molecular_system_loader<Particle_traits::Molecular_system>    Molecular_geometry_loader;
typedef SBL::IO::T_Unified_molecular_system_loader<Particle_traits::Molecular_system>    Molecular_system_loader;

// from surface_voluem traits
//typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>             Alpha_complex;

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

  unsigned nv = 0;
  unsigned ne = 0;
  unsigned nt = 0;
  unsigned nc = 0;
  

  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file (.pdb or .cif format).")
      ("alpha,a", boost_po::value<float>()->default_value(0),  "Alpha value for alpha complex.")
      ("directory-output,d", boost_po::value<std::string>()->default_value("."), "Output directory containing the output files (default is current).")

      ("vertices,v", boost_po::bool_switch()->default_value(false),  "Dump atomid with alpha shape classification status (ext, singular, regular, interior")
      ("edges,e", boost_po::bool_switch()->default_value(false),  "Dump edges")
      ("triangles,t", boost_po::bool_switch()->default_value(false),  "Dump triangles")
      ("cells,c", boost_po::bool_switch()->default_value(false),  "Dump cells ie tets")
      ;
  
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 

    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    
    if ( vm.count("filename")==0  && vm.count("alpha") ==0 ){
	  std::cerr << "Provide input file (PDB or CIF) and alpha value" << desc << std::endl; exit(EXIT_FAILURE);}

    // options passed from the command line
    std::string ifname = vm["filename"].as<std::string>();
    double alpha = vm["alpha"].as<float>();
    std::string output_dir = vm["directory-output"].as<std::string>();

    // Extract base filename (without path) for output file naming
    std::string base_ifname = ifname;
    size_t last_slash = ifname.find_last_of("/\\");
    if (last_slash != std::string::npos) {
      base_ifname = ifname.substr(last_slash + 1);
    }
    // Ensure output_dir ends with a separator
    if (!output_dir.empty() && output_dir.back() != '/' && output_dir.back() != '\\') {
      output_dir += "/";
    }
  
  // Input PDB/CIF file and loader
  //i===============================================================================
  const boost::regex re_dot_pdb("\\.(pdb|cif)$", boost::regex::icase);
  if (! boost::regex_search(ifname, re_dot_pdb))
     {std::cerr << "Provide a PDB or CIF file"; exit(EXIT_FAILURE);}

  Molecular_geometry_loader loader;
  loader.set_loaded_file_paths({ifname});
  loader.load(true, std::cout);
  
  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(loader.get_molecular_systems()[0]->get_model(1).atoms_begin(),
                            loader.get_molecular_systems()[0]->get_model(1).atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms (GENERAL mode is set
  //to include all simplices, as opposed to the default REGULARIZED
  //mode)
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);
  A.set_mode(Alpha_complex::GENERAL);
  A.set_alpha(alpha);

  // Dump Atom id and classification
  //i===============================================================================
  if ( vm["vertices"].as<bool>()){

      std::string ofname = output_dir + boost::regex_replace(base_ifname, re_dot_pdb, "-alpha-complex-vertex-classification.txt");
      std::string ofname_xyz = output_dir + boost::regex_replace(base_ifname, re_dot_pdb, "-xyz.txt");
      
      std::cout << boost::format("Dumping alpha shape vertex classification for file %s and alpha value=%.2f into output file %s\n") % ifname % alpha % ofname;
      std::cout << boost::format("Dumping xyz coords into output file %s\n") % ofname_xyz;
      std::cout << std::flush;
      
      std::ofstream ofile;     ofile.open( ofname );
      std::ofstream ofile_xyz; ofile_xyz.open( ofname_xyz );
      
      for(Alpha_complex::Finite_vertices_iterator  it = A.finite_vertices_begin() ; it != A.finite_vertices_end()   ; it++) {
          typename Alpha_complex::Vertex_handle v1 = it;
          if (v1->has_particle()){
                typename Particle_traits::Particle_type w1 = v1->get_particle();
		unsigned tmp = w1.atom_serial_number();
		boost::format fm("%d %s\n"); fm %  w1.atom_serial_number() % classification_names[A.classify(v1)] ;
		ofile << fm; nv++;
		
		boost::format fm2("%d %.6f %.6f %.6f\n"); fm2 % w1.atom_serial_number() % w1.x() % w1.y() % w1.z();
		ofile_xyz << fm2;
	  }
      }//for
      ofile.close();
      ofile_xyz.close();
      std::cout << " -- " << nv << " of them\n";
  }

  // Dump edges
  //i===============================================================================
  if ( vm["edges"].as<bool>()){

    std::string ofname = output_dir + boost::regex_replace(base_ifname, re_dot_pdb, "-alpha-complex-edges.txt");
    std::cout << boost::format("Dumping alpha shape edge classification for file %s and alpha value=%.2f into output file %s") % ifname % alpha % ofname;
    std::cout << std::flush;
    
    std::ofstream ofile;
    ofile.open( ofname );  //"Alpha_complex_edges_pdb_"+pdb_code+".txt");
  
    for(Alpha_complex::Finite_edges_iterator  it = A.finite_edges_begin() ; it != A.finite_edges_end()   ; it++){
      if (A.classify(*it) == Alpha_complex::EXTERIOR) continue;
    
      // an edge is a triple: (cell, vertex_index, vertex_index)
      typename Alpha_complex::Vertex_handle v1 = (*it).first->vertex ( (*it).second );
      typename Alpha_complex::Vertex_handle v2 = (*it).first->vertex ( (*it).third );
      if (v1->has_particle() && v2->has_particle()){
	typename Particle_traits::Particle_type w1 = v1->get_particle();
	typename Particle_traits::Particle_type w2 = v2->get_particle();
	int a = w1.atom_serial_number(), b  = w2.atom_serial_number();
	ofile << std::min(a,b) << " " << std::max(a,b) << " " << classification_names[A.classify(*it)] << std::endl; ne++;
      }
    }//for
    ofile.close();
    std::cout << " -- " << ne << " of them\n";
  }//edges

  // Dump triangles
  //i===============================================================================
  if ( vm["triangles"].as<bool>()){

    std::string ofname = output_dir + boost::regex_replace(base_ifname, re_dot_pdb, "-alpha-complex-triangles.txt");
    std::cout << boost::format("Dumping alpha shape triangle classification for file %s and alpha value=%.2f into output file %s") % ifname % alpha % ofname;
    std::cout << std::flush;
    
    std::ofstream ofile;
    ofile.open( ofname );  //"Alpha_complex_edges_pdb_"+pdb_code+".txt");
  
    for(auto  fit = A.finite_facets_begin() ; fit != A.finite_facets_end()   ; fit++){
      if(A.classify(*fit) == Alpha_complex::EXTERIOR) continue;

      // a Facet is represented by a cell and the opposite vertex
      auto cell = (*fit).first;
      auto opposite = (*fit).second;

      std::array<int, 3> indices = {1,2,3};
      if (opposite == 1)  indices = {0,2,3};
      if (opposite == 2)  indices = {0,1,3};
      if (opposite == 3)  indices = {0,1,2};

      for (int i : indices){ 
	typename Alpha_complex::Vertex_handle v = cell->vertex(i);  
	if (!v->has_particle()) continue;
	typename Particle_traits::Particle_type w = v->get_particle();
	ofile << w.atom_serial_number() << " ";
      }
      ofile <<   classification_names[A.classify(*fit)] << std::endl; nt++;
    }//for 
    ofile.close();
    std::cout << " -- " << nt << " of them\n";
  }

  // Dump cells
  //i===============================================================================
  if ( vm["cells"].as<bool>()){

    std::string ofname = output_dir + boost::regex_replace(base_ifname, re_dot_pdb, "-alpha-complex-cells.txt");
    std::cout << boost::format("Dumping alpha shape cell classification for file %s and alpha value=%.2f into output file %s") % ifname % alpha % ofname;
    std::cout << std::flush;
    
    std::ofstream ofile;
    ofile.open( ofname );  //"Alpha_complex_edges_pdb_"+pdb_code+".txt");
  

    for (auto cit = A.finite_cells_begin(); cit != A.finite_cells_end(); ++cit) {
      if(A.classify(cit) == Alpha_complex::EXTERIOR) continue;

      typename Alpha_complex::Vertex_handle v0 = cit->vertex(0); 
      typename Alpha_complex::Vertex_handle v1 = cit->vertex(1); 
      typename Alpha_complex::Vertex_handle v2 = cit->vertex(2); 
      typename Alpha_complex::Vertex_handle v3 = cit->vertex(3); 

      if (v0->has_particle() && v1->has_particle() && v2->has_particle() && v3->has_particle()){
	typename Particle_traits::Particle_type w0 = v0->get_particle();
	typename Particle_traits::Particle_type w1 = v1->get_particle();
	typename Particle_traits::Particle_type w2 = v2->get_particle();
	typename Particle_traits::Particle_type w3 = v3->get_particle();
	
	ofile <<  w0.atom_serial_number() << ' ' <<  w1.atom_serial_number() << ' ' <<  w2.atom_serial_number() << ' ' <<  w3.atom_serial_number() << " " << classification_names[A.classify(cit)] <<  std::endl; nc++;
      }
    }//for
    ofile.close();
    std::cout << " -- " << nc << " of them\n";
  }
  
  std::cout << "Euler characteristic / alternated num nv-ne+nt-nc is " << nv-ne+nt-nc << "\n";
  return 0;
}
