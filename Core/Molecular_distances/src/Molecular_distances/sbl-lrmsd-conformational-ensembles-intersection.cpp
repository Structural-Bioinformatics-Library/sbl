//! \sbl_add_program_to_Core{sbl-lrmsd-conformational-ensembles-intersection.exe, Compute the symmetric difference of two sets of conformations using the l-RMSD distance between the conformations, Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{

  Molecular_geometry_loader loader;
  FT threshold;
  parse_command_line(argc, argv, loader, threshold);
  loader.load();
  assert(loader.get_number_of_loaded_geometric_model_ensembles() == 2);

  std::set<std::pair<unsigned, unsigned> >  matches;
  collect_common_conformations(loader.get_geometric_model_ensemble(0).begin(), loader.get_geometric_model_ensemble(0).end(),
			       loader.get_geometric_model_ensemble(1).begin(), loader.get_geometric_model_ensemble(1).end(), 
			       threshold, std::inserter(matches, matches.begin()));

  std::set<unsigned> first_indices;
  for(std::set<std::pair<unsigned, unsigned> >::const_iterator it = matches.begin(); it != matches.end(); it++)
    first_indices.insert(it->first);
  std::set<unsigned> second_indices;
  for(std::set<std::pair<unsigned, unsigned> >::const_iterator it = matches.begin(); it != matches.end(); it++)
    second_indices.insert(it->second);

  std::cout << matches.size() << " common conformations."<< std::endl;
  std::cout << (loader.get_geometric_model_ensemble(0).size() - first_indices.size()) << " conformations in first set not in second set."<< std::endl;
  std::cout << (loader.get_geometric_model_ensemble(1).size() - second_indices.size()) << " conformations in second set not in first set."<< std::endl;

  std::ofstream out("conformational_ensembles_intersection.txt");
  for(std::set<std::pair<unsigned, unsigned> >::const_iterator it = matches.begin(); it != matches.end(); it++)
    out << it->first << " " << it->second << std::endl;
  out.close();
  return 0;
}
