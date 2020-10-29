#include<iostream>
#include <fstream>
#include<math.h>
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <boost/program_options.hpp>
namespace boost_po = boost::program_options;

// todo later: use a module in a workflow ... to enjoy all classical options
// In the sequel, we define the specific options

// todo urgent:
// * define the default value for k: n^p (0.66) with p<1
// * load: add err msg if files not found
// * if it runs ok: 2  sentence "starting blaba .... done"
// * documentation: add_package_main_class


// Four steps:
// 1. Load DB (points+heights)
// 2. Load the query points
// 3. Compute the estimates
// 4. Dump the output

template<class Point_type,class Distance>
void T_knn_regressor( int argc, char **argv ){
    // command line
    //i===============================================================================
      boost_po::options_description desc("Allowed options");
      desc.add_options()
        ("help,h", "Produce this help message")
        ("points file,p", boost_po::value<std::string>(), "Database points, coordinates in Point_d format.")
        ("response values,r", boost_po::value<std::string>(), "Database points, response values.")
        ("k value,k", boost_po::value<unsigned>(),  "Number of nearest neighbours used for knn regressor.")
        ("Query points file,q", boost_po::value<std::string>(), "Query points, Point_d format.")
        ("self as neighbour,s", boost_po::bool_switch()->default_value(false),"Identify self as neighbours for query points.")
        ("output folder,o", boost_po::value<std::string>(),  "Output directory name.")
        ;

      boost_po::variables_map vm;
      boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
      boost_po::notify(vm);

      typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance> ANN_proximity_tree;
      typedef SBL::GT::T_ANN_meta<ANN_proximity_tree>              ANN;
  ANN query;
  std::ifstream Pointfile(vm["points file"].as<std::string>());
  std::ifstream heights_file(vm["response values"].as<std::string>());
  std::string line_point,line_height;
  std::vector<Point_type> Points;
  std::vector<Point_type> Points_search;
  std::map<Point_type,double> get_label;
  Point_type bufferpoint;
  unsigned bufferlabel;
  double bufferheight;
  unsigned j=0;
  std::vector<double> coords;

  // Step: read DB (points+labels) from which the knn regressor is defined
  while (std::getline(Pointfile, line_point) && std::getline(heights_file, line_height))
  {
      std::istringstream isspoint(line_point);
      std::istringstream isslabel(line_height);
      while (!(isspoint >> bufferpoint))
      { printf("ERROR\n\n\n\nERROR");break; }
      if (!(isslabel >> bufferlabel))
      { printf("ERROR\n\n\n\nERROR");break; }
      get_label[bufferpoint]=bufferlabel;
      Points.push_back(bufferpoint);
  }
  query.insert(Points.begin(), Points.end());
  std::vector<Point_type> neighbours;
  neighbours.reserve(vm["k value"].as<unsigned>());
  std::vector<double> heigths;
  heigths.resize(Points.size());
  query.set_query_type(ANN::ANN_BY_K);
  query.set_number_of_neighbors(vm["k value"].as<unsigned>());


  // 2. Load query points if they are different from the DB points
  if(vm["Query points file"].as<std::string>()!=vm["points file"].as<std::string>()){
      std::ifstream query_pointfile(vm["Query points file"].as<std::string>());
      while (std::getline(query_pointfile, line_point))
      {
          std::istringstream iss(line_point);
          if (!(iss >> bufferpoint))
          { printf("ERROR\n\n\n\nERROR");break; }
          Points_search.push_back(bufferpoint);
      }
      // estimate the height of each query point
      // todo urgent: create a function
      for(unsigned j=0; j<Points.size(); j++)
      {
          query(Points[j], vm["self as neighbour"].as<bool>(), std::back_inserter(neighbours));
          bufferheight=0;
          for(unsigned i=0;i<neighbours.size();i++)
              bufferheight+=get_label[neighbours[i]];
          heigths[j]=bufferheight/neighbours.size();
          neighbours.clear();
      }
  }
  // Here: query points are the DB points themselves
  // estimate the height of each query point
  else {
    // todo:  add condition to check that the calculatio makes sense at the DB points themselves
    // assert(k>1);
      for(unsigned j=0; j<Points.size(); j++)
      {
          query(Points[j], vm["self as neighbour"].as<bool>(), std::back_inserter(neighbours));
          bufferheight=0;
          for(unsigned i=0;i<neighbours.size();i++)
              bufferheight+=get_label[neighbours[i]];
          heigths[j]=bufferheight/neighbours.size();
          neighbours.clear();
      }
  }

  // 4. Write the outputfile containing the estimates: one line per query point
  std::string heightsfilename=vm["points file"].as<std::string>();
  heightsfilename=(heightsfilename.substr(heightsfilename.find_last_of("/\\")+1));
  heightsfilename=heightsfilename.substr(0,heightsfilename.find("."));
  std::string outputfolder=vm["output folder"].as<std::string>();
  if(outputfolder.find_last_of("/")<outputfolder.size()-1)
      outputfolder+="/";
  heightsfilename=outputfolder+heightsfilename;
  heightsfilename+=".proba";
  std::ofstream Heigthsfile(heightsfilename);
  for(unsigned i=0;i<heigths.size();i++)
    Heigthsfile << heigths[i] << std::endl;
};
