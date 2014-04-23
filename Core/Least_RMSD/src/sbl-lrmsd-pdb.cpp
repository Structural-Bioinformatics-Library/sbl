//! \addExecutableToCore{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Least_RMSD}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::T_PDB_file_loader<>                   File_loader;

template <class InputIterator, class OutputIterator>
OutputIterator copy_coordinates(InputIterator begin, InputIterator end, OutputIterator out)
{
  for(InputIterator it = begin; it != end; it++)
    {
      *out = it->x();
      out++;
      *out = it->y();
      out++;
      *out = it->z();
      out++;
    }
  return out;
}

int main(int argc, char *argv[])
{

  File_loader loader;
  parse_command_line(argc, argv, loader);
  bool reading_ok = loader.build();
  if(!reading_ok)
    return 1;
  std::vector<Conformation> conformations;
  for(unsigned i = 0; i < loader.get_all_data().size(); i++)
    {
      std::vector<double> coordinates;
      for(unsigned j = 0; j < loader.get_all_data()[i].size(); j++)
	copy_coordinates(loader.get_all_data()[i][j].get_or_create_model(loader.get_model_number()).atoms_begin(),
			 loader.get_all_data()[i][j].get_or_create_model(loader.get_model_number()).atoms_end(),
			 std::back_inserter(coordinates));
      conformations.push_back(Conformation(coordinates.size(), coordinates.begin(), coordinates.end()));
    }

  loader.statistics(std::cout);
  run_first_against_others(conformations.begin(), conformations.end());

  return 0;
}
