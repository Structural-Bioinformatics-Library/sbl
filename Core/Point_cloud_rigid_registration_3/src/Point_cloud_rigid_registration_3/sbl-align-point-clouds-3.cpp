//! \sbl_add_program_to_Core{sbl-lrmsd-all-against-one.exe, Compute the rigid registration of all conformations in the second set against the first conformation in the first set, Point_cloud_rigid_registration_3}

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <boost/progress.hpp>

typedef double                                             FT;
typedef CGAL::Cartesian_d<FT>                              K;
typedef CGAL::Cartesian<FT>                                K3;
typedef SBL::Models::T_Conformations_file_loader<K::Point_d>    Points_d_loader;
typedef SBL::GT::T_Point_cloud_rigid_registration_3<FT>    Registration_3;

void parse_command_line(int argc, char*argv[], Points_d_loader& loader)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.");

      desc.add(loader.add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the rigid registration of all conformations in the second set against the first conformation in the first set." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
      std::string message;
      if(!loader.check_options(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}  
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

int main(int argc, char *argv[])
{

  Points_d_loader loader;
  parse_command_line(argc, argv, loader);
  loader.load(true, std::cout);
    
  if(loader.get_number_of_loaded_geometric_model_ensembles() != 2)
    {
      std::cerr << "Error: two input files are required !" << std::endl;
      return -1;
    }

  std::vector<K3::Point_3> reference_cloud;
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble(0)[0].dimension()/3; i++)
    reference_cloud.push_back(K3::Point_3(loader.get_geometric_model_ensemble(0)[0][i*3],
					  loader.get_geometric_model_ensemble(0)[0][i*3 + 1],
					  loader.get_geometric_model_ensemble(0)[0][i*3 + 2]));
     
  Registration_3 registration;
  std::ofstream out("aligned_point_clouds.txt");
  boost::progress_display show_progress(loader.get_geometric_model_ensemble(1).size());
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble(1).size(); i++)
    {
      std::vector<K3::Point_3> cloud;
      for(unsigned j = 0; j < loader.get_geometric_model_ensemble(1)[i].dimension()/3; j++)
	cloud.push_back(K3::Point_3(loader.get_geometric_model_ensemble(0)[i][j*3],
				    loader.get_geometric_model_ensemble(0)[i][j*3 + 1],
				    loader.get_geometric_model_ensemble(0)[i][j*3 + 2]));

      std::vector<K::FT> registered_cloud;
      registration(reference_cloud, cloud, std::back_inserter(registered_cloud));

      out << registered_cloud.size();
      for(unsigned j = 0; j < registered_cloud.size(); j++)
	out << " " << registered_cloud[j];
      out << std::endl;
      ++show_progress;
    }

  out.close();
  return 0;
}
