//! \sbl_add_program_to_Core{sbl-align-point-clouds-3.exe, Rigid registration of a point cloud onto a reference point cloud (lRMSD or bounding box alignment); with --all-against-one: registration of all conformations of the second set onto the first conformation of the first set, Point_cloud_rigid_registration_3}

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <SBL/GT/Point_cloud_rigid_registration_general_3.hpp>
#include <SBL/IO/Ply_IO.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include <boost/program_options.hpp>
#include <boost/timer/progress_display.hpp>

#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

// Two kernels
typedef double                                             FT;
typedef CGAL::Cartesian_d<FT>                              Kd;
typedef CGAL::Cartesian<FT>                                K3;

typedef SBL::Models::T_Points_d_file_loader<Kd::Point_d>   Points_d_loader;
typedef SBL::GT::T_Point_cloud_rigid_registration_3<FT>    Registration_3;
typedef SBL::GT::T_Point_cloud_rigid_registration_with_bbox_3<K3, double> Registration_bb_3;

typedef std::vector<K3::Point_3>                           Cloud;

class Pts_aligner_options{
public:
  std::string align_mode = "bbox";
  bool all_against_one = false;
};

Pts_aligner_options opts;

void parse_command_line(int argc, char*argv[], Points_d_loader& loader)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("mode", boost::program_options::value<std::string>(&opts.align_mode)->default_value("bbox"),
	 "Alignment mode: lRMSD or bbox. NB: lRMSD requires the same number of points in both clouds.")
	("all-against-one", boost::program_options::bool_switch(&opts.all_against_one),
	 "Each line of the second file is a conformation, registered onto the first conformation of the first file; "
	 "output in aligned_point_clouds.txt (one conformation per line).")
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
	  std::cerr << "Rigid registration of the second point cloud onto the first one (the reference)." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}
      if (opts.align_mode != "lRMSD" && opts.align_mode != "bbox"){
	std::cerr << "Supported modes are lRMSD and bbox; exiting" << std::endl;
	exit(EXIT_FAILURE);
      }

      std::string message;
      if(!loader.check_options(message)){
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

// The 3D points of one D-dimensional point (D multiple of 3)
template <class PointD>
void append_points_3(const PointD& p, Cloud& cloud)
{
  for(int j = 0; j < p.dimension()/3; j++)
    cloud.push_back(K3::Point_3(p[j*3], p[j*3 + 1], p[j*3 + 2]));
}

// Register y onto x with the selected mode; returns false if the mode cannot be applied
bool register_cloud(const Cloud& x, const Cloud& y, Cloud& aligned, bool verbose)
{
  if (opts.align_mode == "lRMSD"){
    if (x.size() != y.size()){
      std::cerr << "Error: the lRMSD mode requires two clouds of the same size ("
		<< x.size() << " vs " << y.size() << ")" << std::endl;
      return false;
    }
    Registration_3 registration;
    registration(x, y, std::back_inserter(aligned));
    if (verbose){
      std::cout << "Rotation matrix \n" << registration.get_rotation() << std::endl;
      std::cout << "Translation vector \n" << registration.get_translation() << std::endl;
    }
  }
  else // bbox
    Registration_bb_3 registration_bb(x, y, std::back_inserter(aligned));
  return true;
}

// Each line of the second file is registered onto the first line of the first file
int run_all_against_one(const Points_d_loader& loader)
{
  Cloud reference;
  append_points_3(loader.get_data(0)[0], reference);

  std::ofstream out("aligned_point_clouds.txt");
  const auto& conformations = loader.get_data(1);
  boost::timer::progress_display show_progress(conformations.size());
  for (const auto& conformation : conformations){
    Cloud cloud, aligned;
    append_points_3(conformation, cloud);
    if (!register_cloud(reference, cloud, aligned, false))
      return EXIT_FAILURE;

    out << aligned.size()*3;
    for (const auto& p : aligned)
      out << " " << p.x() << " " << p.y() << " " << p.z();
    out << std::endl;
    ++show_progress;
  }
  out.close();
  std::cout << "-- Dumped aligned_point_clouds.txt\n";
  return EXIT_SUCCESS;
}

// Each file is one point cloud (all its points); output: a ply file with the three clouds
int run_one_against_one(const Points_d_loader& loader)
{
  Cloud cloud1, cloud2, cloud_aligned;
  for (const auto& p : loader.get_data(0)) append_points_3(p, cloud1);
  for (const auto& p : loader.get_data(1)) append_points_3(p, cloud2);

  // cloud2 is registered onto cloud1 (the reference)
  if (!register_cloud(cloud1, cloud2, cloud_aligned, true))
    return EXIT_FAILURE;

  typedef T_Ply_IO<Cloud> Ply_utils;
  std::string ofname = "registered-cloud2-onto-cloud1-" + opts.align_mode + ".ply";
  std::ofstream out(ofname);
  Ply_utils::ply_header(out, cloud1.size() + cloud2.size() + cloud_aligned.size(), true);
  Ply_utils::ply_add_pc(out, cloud1, 0, 0, 255); // reference: blue
  Ply_utils::ply_add_pc(out, cloud2, 0, 255, 0); // cloud to be registered: green
  if (opts.align_mode == "lRMSD")
    Ply_utils::ply_add_pc(out, cloud_aligned, 255, 0, 0);   // registered with lRMSD: red
  else
    Ply_utils::ply_add_pc(out, cloud_aligned, 255, 127, 0); // registered with bbox: orange
  out.close();
  std::cout << "-- Dumped " << ofname << "\n";
  return EXIT_SUCCESS;
}

int main(int argc, char *argv[])
{
  Points_d_loader loader;
  parse_command_line(argc, argv, loader);
  loader.load(true, std::cout);

  if(loader.get_number_of_loaded_data() != 2){
    std::cerr << "Error: two input files are required !" << std::endl;
    return EXIT_FAILURE;
  }
  if(loader.get_data(0).empty() || loader.get_data(1).empty()){
    std::cerr << "Error: empty input file !" << std::endl;
    return EXIT_FAILURE;
  }

  return opts.all_against_one ? run_all_against_one(loader) : run_one_against_one(loader);
}
