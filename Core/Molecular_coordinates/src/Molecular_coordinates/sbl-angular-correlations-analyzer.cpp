//! \sbl_add_program_to_Applications{sbl-coordinates-file-converter.exe, Convert molecular geometry files such as PDB or XTC files into point-D file format, Molecular_coordinates}

#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/Angular_distance.hpp>
#include <SBL/Dimension_detection.hpp>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

// typedef std::vector<double>                                    Conformation;
// typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
// typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_3 Point_3;
typedef std::vector<Point_3> Points_3_container;

typedef T_Point_cloud_dimensionality_analysis<Points_3_container::const_iterator, K> PC_pca;



int main(int argv, char** argc){

  SBL::Modules::Module_based_workflow workflow("sbl-coordinates-file-converter");
  workflow.add_helper("sbl-coordinates-file-converter is an application to convert molecular geometry files such as PDB or XTC files into point-D file format.");
  workflow.add_loader<Conformations_loader>("Conformations loader");
  workflow.parse_command_line(argv, argc);
  workflow.load();
    
  return 0;
}
