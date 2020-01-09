//! \sbl_add_program_to_Applications{sbl-coordinates-file-converter.exe, Convert molecular geometry files such as PDB or XTC files into point-D file format, Molecular_coordinates}

#include <SBL/GT/Angular_distance.hpp>
#include <SBL/GT/Local_dimensionality_analysis.hpp>
#include <CGAL/Cartesian_d.h>
#include <iostream>
#include <fstream>
#include <string>
#include <boost/regex.hpp>
#include <boost/format.hpp>
#include <boost/program_options.hpp>
#include <regex>
#include <iterator>
namespace boost_po = boost::program_options;
typedef double                     FT;
typedef Eigen::MatrixXd         Matrix;
typedef SBL::GT::T_Point_cloud_dimensionality_analysis<Matrix> Point_cloud_analyser;
typedef SBL::GT::T_angular_to_euclidian_converter<Matrix> Euclidian_converter;



int main(int argc, char *argv[]){


  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file whit point cloud angular coordinates.")
      ("radius,r", boost_po::value<float>(),  "Radius to builds point cloud subsets around each point.")
      ("threshold,t", boost_po::value<float>()->default_value(0),  "eigen threshold value.")
      ("output folder,f", boost_po::value<float>()->default_value(0),  "output folder location.")
      ;
    Matrix test(1,5);
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);

    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("filename")==0){
          std::cerr << "Provide Point cloud file" << desc << std::endl; exit(EXIT_FAILURE);}
    std::string filename=vm["filename"].as<std::string>();
    std::string outputfolder;
    if ( vm.count("output folder")==0){
          outputfolder="";}
    else
    {
        outputfolder=vm["outputfolder"].as<std::string>();
    }
    if (vm.count("radius") ==0 ){
          std::cerr << "Provide radius value" << desc << std::endl; exit(EXIT_FAILURE);}
    std::vector<std::vector<double>> Point_cloud_container;
    Euclidian_converter EC;
    std::ifstream PC (filename);
    std::regex real_number{"(-|+)?[0-9]*(\.[0-9]*)?(?![0-9])"};
    std::string line;
    std::vector<double> Pointcontainer;

    //load data into vector of unkown size
    unsigned i=0;
    std::vector<std::string> splitline;
    if (PC.is_open())
    {
      while (std::getline(PC,line))
      {
            std::sregex_iterator next(line.begin(), line.end(), real_number);
            std::sregex_iterator end;
            while (next != end) {
              std::smatch match = *next;
              Pointcontainer.push_back(std::stod(match.str()));
              next++;
             }
            Point_cloud_container.push_back(Pointcontainer);
            Pointcontainer.clear();
      }
      PC.close();
    }
    // Populate matrix with numbers.
    else std::cerr << "Unable to open point cloud file "<< vm["filename"].as<char>() << desc << std::endl; exit(EXIT_FAILURE);
    Matrix Point_cloud(Point_cloud_container.size(),Point_cloud_container[0].size());
    for(unsigned i=0;i<Point_cloud_container.size();i++)
        for(unsigned j=0;i<Point_cloud_container[j].size();j++)
            Point_cloud(i,j)=Point_cloud_container[i][j];

    // launch dimentionality analysis
    std::string::size_type p=filename.rfind('.',filename.length());
    if (p != std::string::npos) {
       filename.replace(p+1, 3, "xml");
    }
    else {
        //todo: handle no extention
    }
    std::string::size_type j=filename.rfind('.',filename.length());
    if (j != std::string::npos) {
       filename.replace(0, j, outputfolder);
    }
    if(vm.count("threshold")==0){
       Point_cloud_analyser    pca(vm["radius"].as<float>(),Point_cloud,EC);
       /*std::ofstream ofs(filename);
       {
           boost::archive::xml_oarchive oa(ofs);
           oa << pca;
       }
    }
    else
    {
        Point_cloud_analyser pca(vm["radius"].as<float>(),Point_cloud,EC,vm["threshold"].as<float>());
        /*std::ofstream ofs(filename);
        {
            boost::archive::xml_oarchive oa(ofs);
            oa << pca;
        }*/
    }
  return 0;
}
