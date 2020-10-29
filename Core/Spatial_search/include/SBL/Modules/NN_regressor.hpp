#include<iostream>
#include <fstream>
#include<math.h>
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <boost/program_options.hpp>
namespace boost_po = boost::program_options;


template<class Point_type,class Distance>
void Regressor( int argc, char **argv ){
    // command line
    //i===============================================================================
      boost_po::options_description desc("Allowed options");
      desc.add_options()
        ("help,h", "Produce this help message")
        ("points file,p", boost_po::value<std::string>(), "Input file with angular point cloud coordinates.")
        ("labels file,l", boost_po::value<std::string>(), "Input file with angular point labels.")
        ("k value,k", boost_po::value<unsigned>(),  "Number of nearest neighbours to find for each point.")
        ("Query points file,q", boost_po::value<std::string>(), "Input file with angular query points coordinates.")
        ("self as neighbour,s", boost_po::bool_switch()->default_value(false),"Identify self as neighbours for query points")
        ("output folder,o", boost_po::value<std::string>(),  "output folder location.")
        ;

      boost_po::variables_map vm;
      boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
      boost_po::notify(vm);

      typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance> ANN_proximity_tree;
      typedef SBL::GT::T_ANN_meta<ANN_proximity_tree>              ANN;
  ANN query;
  std::ifstream Pointfile(vm["points file"].as<std::string>());
  std::ifstream labelfile(vm["labels file"].as<std::string>());
  std::string line_point,line_label;
  std::vector<Point_type> Points;
  std::vector<Point_type> Points_search;
  std::map<Point_type,double> get_label;
  Point_type bufferpoint;
  unsigned bufferlabel;
  double bufferheight;
  unsigned j=0;
  std::vector<double> coords;
  while (std::getline(Pointfile, line_point) && std::getline(labelfile, line_label))
  {
      std::istringstream isspoint(line_point);
      std::istringstream isslabel(line_label);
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
  if(vm["Query points file"].as<std::string>()!=vm["points file"].as<std::string>()){

      std::ifstream query_pointfile(vm["Query points file"].as<std::string>());
      while (std::getline(query_pointfile, line_point))
      {
          std::istringstream iss(line_point);
          if (!(iss >> bufferpoint))
          { printf("ERROR\n\n\n\nERROR");break; }
          Points_search.push_back(bufferpoint);
      }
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
  else {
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
  std::string heightsfilename=vm["points file"].as<std::string>();
  heightsfilename=(heightsfilename.substr(heightsfilename.find_last_of("/\\")+1));
  heightsfilename=heightsfilename.substr(0,heightsfilename.find("."));
  std::string outputfolder=vm["output folder"].as<std::string>();
  if(outputfolder.find_last_of("/")<outputfolder.size())
      outputfolder+="/";
  heightsfilename=outputfolder+heightsfilename;
  heightsfilename+=".proba";
  std::ofstream Heigthsfile(heightsfilename);
  for(unsigned i=0;i<heigths.size();i++)
    Heigthsfile << heigths[j] << std::endl;
};
