//! \sbl_add_program_to_Core{sbl-lrmsd-all-pairs.exe, Compute the l-RMSD distance between the first conformation and all other ones (input is one plain txt file), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{

  Molecular_geometry_loader loader;
  bool list_values = true;
  parse_command_line(argc, argv, loader, list_values);
  loader.load();
  loader.statistics(std::cout);
  std::ofstream out("all_distances.txt");
  std::vector<std::vector<double> > lrmsds;
<<<<<<< HEAD:Core/Molecular_distances/src/Molecular_distances/sbl-lrmsd-all-distances.cpp
  run_all_against_all(loader.get_data().begin(), loader.get_data().end(), std::back_inserter(lrmsds));

  out << std::setprecision(5) << std::fixed;
  // lrmsd of (i,j), i and j starting at 0, is given by:
  // 0                if i = j
  // lrmsds[i][j-i]     if i < j
  // lrmsds[j][i-j]     if j < i
=======
  run_all_against_all(loader.get_geometric_model().begin(), loader.get_geometric_model().end(), std::back_inserter(lrmsds));
     
>>>>>>> origin/develop:Core/Molecular_distances/src/Molecular_distances/sbl-lrmsd-all-pairs.cpp
  for(unsigned i = 0; i < lrmsds.size(); i++)
    {
      for(unsigned j = 0; j < lrmsds.size(); j++)
	{
	  if(i == j)
	    out << "   0    ";
	  else if(i < j)
	    {
	      out << lrmsds[i][j-i-1] << " ";
	    }
	  else
	    out << lrmsds[j][i-j-1] << " ";
	}
      out << std::endl;
    }
  

  out.close();
  return 0;
}
