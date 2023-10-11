//! \sbl_add_program_to_Applications{sbl-salt-bridges.exe, List all salt bridges in the given pdb file}
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include <CGAL/squared_distance_3.h> //for 3D functions
#include <CGAL/centroid.h>
#include <boost/program_options/options_description.hpp>
#include <SBL/CSB/Salt_bridges_finder.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<> Particle_traits;

typedef typename Particle_traits::Molecular_system                          Molecular_system;

typedef SBL::IO::T_Molecular_system_loader<Molecular_system>                    File_loader;

typedef typename Particle_traits::Annotator_default                         Annotations_loader;

typedef SBL::CSB::T_Salt_bridges_finder<Particle_traits>                    Salt_bridges_finder;

typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>                 Disulfide_bonds_finder;

void parse_command_line(int argc, char *argv[], boost::program_options::options_description& options)
{   
  boost::program_options::command_line_parser parser(argc,argv);
  parser.allow_unregistered().options(options);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::variables_map vm;
  boost::program_options::store(parsed, vm);
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
      
  if (!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
  if(argc < 2)
    { 
      std::cout << options << std::endl;
      exit(EXIT_SUCCESS);
    }
       
}


int main(int argc, char *argv[])
{
  File_loader pdb_file_loader;
  Annotations_loader annotator;
  Salt_bridges_finder finder;
  Disulfide_bonds_finder ss_finder;
  std::ofstream out("sbl-pointwise-interactions.xml");
  {//to make sur the archive closes

    boost::archive::xml_oarchive ar(out);


    boost::program_options::options_description options;
    options.add(finder.add_options());
    options.add(pdb_file_loader.add_options());
    options.add(annotator.add_options());
    
    parse_command_line(argc, argv, options);
    
    pdb_file_loader.load(0, std::cout);
    annotator.load(0, std::cout);
    
    finder.add_residues(pdb_file_loader.get_molecular_systems()[0]->get_model(1).residues_begin(),
                        pdb_file_loader.get_molecular_systems()[0]->get_model(1).residues_end());
    
    ss_finder.add_residues(pdb_file_loader.get_molecular_systems()[0]->get_model(1).residues_begin(),
                        pdb_file_loader.get_molecular_systems()[0]->get_model(1).residues_end());

    finder.find_salt_bridges();
    ss_finder.find_disulfide_bonds();

    ar & boost::serialization::make_nvp("Salt_bridges_finder", finder);
    ar & boost::serialization::make_nvp("Disulfide_bonds_finder", ss_finder);
  }// to make sure the archive closes
  out.close();
  return 0;
}
