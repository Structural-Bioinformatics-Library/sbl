//! \sbl_add_executable_to_Core{sbl-internal-distance-calphas.exe, Compute the internal distances between all pairs of C-alpha atoms in each chain or in their union (input is a PDB file), Molecular_distances}

#include <SBL/IO/Molecular_system_loader.h>
#include <map>
#include <list>
#include <fstream>
#include <iostream>
#include <sstream>
#include <boost/program_options.hpp>

typedef double                                           FT;
typedef SBL::IO::T_Molecular_system_loader<>                 PDB_loader;

class Euclidean_distance
{
public:
  typedef ESBTL::CGAL::EPIC_kernel_with_atom::Point_3 Point;
  FT operator()(const Point& p, const Point& q)
  {
    FT x = p.x() - q.x();
    FT y = p.y() - q.y();
    FT z = p.z() - q.z();
    return CGAL::sqrt(x*x + y*y + z*z);
  }
};

void parse_command_line(int argc, char*argv[], std::string& filename, std::string& mode)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("pdb,p", 
	 boost::program_options::value<std::string>(&filename),
	 "PDB input file")
	("mode,m", 
	 boost::program_options::value<std::string>(&mode)->default_value("chain"),
	 "Distance computation mode : chain (per chain) or union (all chains)");

      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the internal distances between all pairs of C-alpha atoms in each chain or in their union." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

void make_distances_per_chain(const PDB_loader::Molecular_geometric_model& model)
{
  std::multimap<char, const typename PDB_loader::Molecular_geometric_model::System::Atom*> calphas;
  for(PDB_loader::Molecular_geometric_model::Atoms_const_iterator
	it = model.atoms_begin(); it != model.atoms_end(); it++)
    if(it->atom_name().compare("CA") == 0)
      calphas.insert(std::make_pair(it->residue().chain().chain_identifier(), &*it));

  Euclidean_distance distance;
  std::multimap<char, const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator it = calphas.begin();
  std::multimap<char, const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator end = calphas.upper_bound(it->first);
  while(it != calphas.end())
    {
      std::ostringstream oss;
      oss << "internal_distances_" << it->first << ".txt";
      std::ofstream out(oss.str().c_str());

      for(std::multimap<char, const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator jt = it; jt != end; jt++)
	for(std::multimap<char, const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator kt = jt; kt != end; kt++)
	  if(jt != kt)
	    out << jt->second->residue().chain().chain_identifier() << jt->second->residue().residue_sequence_number()
		<< " "
		<< kt->second->residue().chain().chain_identifier() << kt->second->residue().residue_sequence_number()
		<< " "
		<< distance(*jt->second, *kt->second) << std::endl;
      out.close();
	
      it = end;
      if(it != calphas.end())
	end = calphas.upper_bound(it->first);
    }        
}

void make_all_distances(const PDB_loader::Molecular_geometric_model& model)
{
  std::list<const PDB_loader::Molecular_geometric_model::System::Atom*> calphas;
  for(PDB_loader::Molecular_geometric_model::Atoms_const_iterator
	it = model.atoms_begin(); it != model.atoms_end(); it++)
    if(it->atom_name().compare("CA") == 0)
      calphas.push_back(&*it);
  
  Euclidean_distance distance;
  std::ofstream out("internal_distances_all.txt");
  for(std::list<const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator it = calphas.begin(); it != calphas.end(); it++)
    for(std::list<const PDB_loader::Molecular_geometric_model::System::Atom*>::const_iterator jt = it; jt != calphas.end(); jt++)
      if(it != jt)
	out << (*it)->residue().chain().chain_identifier() << (*it)->residue().residue_sequence_number()
	    << " "
	    << (*jt)->residue().chain().chain_identifier() << (*jt)->residue().residue_sequence_number()
	    << " "
	    << distance(**it, **jt) << std::endl;
				       out.close();
}

int main(int argc, char *argv[])
{
  std::string filename;
  std::string mode;
  parse_command_line(argc, argv, filename, mode);
  
  PDB_loader loader;
  loader.add_input_file_name(filename);
  std::string message;
  if(!loader.check_options(message))
    {
      std::cerr << message << std::endl;
      return 1;
    }
  if(mode.compare("chain") != 0 && mode.compare("union") != 0)
    {
      std::cerr << "Error : mode has to be either 'chain' or 'union'." << std::endl;
      return 1;
    }
  
  bool reading_ok = loader.load(true, std::cout);
  if(!reading_ok)
    return 1;

  if(mode.compare("chain") == 0)
    make_distances_per_chain(loader.get_molecular_systems()[0]->get_model(1));
  else
    make_all_distances(loader.get_molecular_systems()[0]->get_model(1));
  
  return 0;
}
