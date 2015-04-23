//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>
typedef ESBTL::Molecular_system<ESBTL::Default_system_items, 
				ESBTL::CGAL::EPIC_kernel_with_atom::Point_3> ESBTL_molecular_system;
typedef SBL::Models::T_PDB_file_loader<ESBTL_molecular_system>               Molecular_geometric_model_loader;


//In ESBTL, the order of atoms is not the one reading from the PDB
//File, but the one stored with the maps. For example, if the chains
//are not in an alphabetical order in the PDB File, the order will not
//be preserved. To take care of that, we sort the atoms by their
//atomic serial number.
typedef ESBTL_molecular_system::Atom                                         Atom;
struct Is_less_atom
{
  bool operator()(const Atom* a1, const Atom* a2)const
  {
    return a1->atom_serial_number() < a2->atom_serial_number();
  }
};
typedef std::set<const Atom*, Is_less_atom> Atoms_container;
typedef Atoms_container::const_iterator     Atoms_iterator;

template <class InputIterator, class OutputIterator>
OutputIterator copy_coordinates(InputIterator begin, InputIterator end, OutputIterator out)
{
  Atoms_container atoms;
  for(InputIterator it = begin; it != end; it++)
    atoms.insert(&*it);

  for(Atoms_iterator it = atoms.begin(); it != atoms.end(); it++)
    {
      *out = (*it)->x();
      *out = (*it)->y();
      *out = (*it)->z();
    }
  return out;
}

int main(int argc, char *argv[])
{

  Molecular_geometric_model_loader loader;
  bool list_values;
  parse_command_line(argc, argv, loader, list_values);
  bool reading_ok = loader.load();
  if(!reading_ok)
    return 1;
  std::vector<Conformation> conformations;
  for(unsigned i = 0; i < loader.get_number_of_data(); i++)
    {
      std::vector<double> coordinates;
      copy_coordinates(loader.get_data(i).get_or_create_model(loader.get_model_number()).atoms_begin(),
		       loader.get_data(i).get_or_create_model(loader.get_model_number()).atoms_end(),
		       std::back_inserter(coordinates));
      conformations.push_back(Conformation(coordinates.size(), coordinates.begin(), coordinates.end()));
    }

  run_first_against_others(conformations.begin(), conformations.end(), list_values);

  return 0;
}
