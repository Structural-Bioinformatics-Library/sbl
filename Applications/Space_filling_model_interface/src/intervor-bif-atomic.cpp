#include <SBL/Models/Default_application.hpp>
#include "Binary_interfaces_finder.hpp"
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/ABS-models/PDB_file_loader.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <boost/archive/xml_oarchive.hpp>


typedef T_Binary_interfaces_finder
<SBL::Models::Default_atom_with_epick_traits, Water_label_traits>   Binary_interfaces_finder; 
typedef Binary_interfaces_finder::Interfaces_graph     Interfaces_graph;

typedef T_PDB_file_loader
<SBL::Models::Default_atom_with_epick_traits::Molecular_system>     PDB_file_loader;

void check_options(boost::program_options::parsed_options& parsed,
		   Default_application& app,
		   PDB_file_loader& file_loader,
		   boost::program_options::variables_map& vm)
{
  if(app.is_help()) 
    {
      std::cout << "This is an application for finding all binary interfaces of a given structure in a PDB file" << std::endl;
      std::cout << app.get_options_description() << std::endl;
      exit(EXIT_SUCCESS);
    }


  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
  if(!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
  std::string message;
  if(!app.is_valid_options(message)) 
    {
      std::cerr << message << std::endl;
      exit(EXIT_FAILURE);
    }
    
  if(!file_loader.is_valid_options(message)) 
    {
      std::cerr << message << std::endl;
      exit(EXIT_FAILURE);
    }
    
  if(vm["hydrogens"].as<bool>()) 
    {
      std::cerr << "Warning: hydrogens will be discarded anyway" << std::endl;
    }
    
  if(vm["xatms"].as<bool>()) 
    {
      std::cerr << "Warning: no extra atom can be recorded anyway" << std::endl;
    }
    
}


int main(int argc, char *argv[])
{
  Default_application app("intervor-bif");

  //options for loading a PDB file
  PDB_file_loader file_loader;
  boost::program_options::command_line_parser parser(argc,argv);
  parser.allow_unregistered().options(app.get_options_description().add(file_loader.get_options_description()));
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::variables_map vm;    
  boost::program_options::store(parsed, vm);
  boost::program_options::notify(vm); // recognized options

  //check validity of options
  check_options(parsed, app, file_loader, vm);

  if(app.is_log())
    app.open_log();
    
  if(file_loader.get_atomic_group_radii_filename().compare("") != 0)
    Default_atom_with_epick_traits::set_atomic_group_radii(file_loader.get_atomic_group_radii_filename());

  //load the PDB file
  file_loader.build();
  if(app.verbose())
    file_loader.statistics(app.log());

  //construct the binary interfaces graph
  Interfaces_graph G;
  Binary_interfaces_finder finder;
  finder(file_loader.get_data()[0].get_or_create_model(file_loader.get_model_number()).atoms_begin(),
	 file_loader.get_data()[0].get_or_create_model(file_loader.get_model_number()).atoms_end(),
	 file_loader.get_radius_of_water_probe(), 
	 G);
    
  if(boost::num_vertices(G) == 0)
    {
      app.log() << "No chain found."<< std::endl;
      return 0;
    }

  //dump the graph in dot and xml formats
  int n = boost::num_vertices(G)*(boost::num_vertices(G) - 1)/2 ;
  app.log() << "Found " << boost::num_edges(G) << " non empty bicolor interfaces over " << n << " pairs of chains."<< std::endl;

  if(boost::num_vertices(G) == 1)
    return 0;

  if(app.verbose())
    for(boost::graph_traits<Interfaces_graph>::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
      app.log() << boost::get(boost::edge_name, G, *it) << ": " << boost::get(boost::edge_weight, G, *it) << " atoms found."<< std::endl;

  std::string prefix = app.get_output_prefix();
  if(app.is_implicit_output_prefix())
    prefix += file_loader.get_output_prefix();
  std::string f_name_dot = prefix + "-big.dot";
  std::ofstream out_dot(f_name_dot.c_str());
  finder.print(G, out_dot);
  out_dot.close();

  if(app.verbose())
    app.log() << "See the graph with:  dot -Tpdf " <<  f_name_dot  << " -o " << prefix << "-big.pdf" << std::endl;

  std::string f_name_xml = prefix + "-big.xml";
  std::ofstream out_xml(f_name_xml.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml << boost::serialization::make_nvp("Binary_interfaces_graph", G);
  delete xml;
  out_xml.close();

  if(app.is_log())
    app.close_log();

  return 0;
}

