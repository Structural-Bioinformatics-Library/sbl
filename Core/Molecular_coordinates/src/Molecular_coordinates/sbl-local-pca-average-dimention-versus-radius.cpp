//! \sbl_add_program_to_Applications{sbl-coordinates-file-converter.exe, Convert molecular geometry files such as PDB or XTC files into point-D file format, Molecular_coordinates}

#include <SBL/CSB/Dimension_detection.hpp>
#include <SBL/CSB/Angular_distance.hpp>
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
typedef SBL::CSB::T_Point_cloud_dimensionality_analysis<Matrix> Point_cloud_analyser;
typedef SBL::CSB::T_angular_to_euclidian_converter<Matrix> Euclidian_converter;



int main(int argc, char *argv[]){


  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file whit point cloud angular coordinates.")
      ("max radius,m", boost_po::value<double>(),  "Maximum radius.")
      ("radius step,s", boost_po::value<double>(),  "step size for radius incrementation.")
      ("threshold,t", boost_po::value<double>()->default_value(0),  "eigen threshold value.")
      ("output folder,o", boost_po::value<std::string>(),  "output folder location.")
      ;

    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);

    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("filename")==0){
          std::cerr << "Provide Point cloud file -f" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("radius step")==0){
          std::cerr << "Provide step size for radius incrementation -s" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("threshold")==0){
          std::cerr << "Provide eigen threshold value -t" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("max radius")==0){
          std::cerr << "Provide Maximum radius for local pca -m" << desc << std::endl; exit(EXIT_FAILURE);}
    std::string filename=vm["filename"].as<std::string>();
    std::string outputfolder;
    if ( vm.count("output folder")==0){
          outputfolder="";}
    else
    {
        outputfolder=vm["outputfolder"].as<std::string>();
    }
    std::vector<std::vector<double>> Point_cloud_container;
    Euclidian_converter EC;
    std::ifstream PC (filename);
    std::regex real_number("[-+]?[0-9]+\.[0-9]+");
    std::string line;
    std::vector<double> Pointcontainer;

    //load data into vector of unkown size
    std::vector<std::string> splitline;
    std::smatch match;
    std::string buffer;
    if (PC.is_open())
    {
      while (std::getline(PC,line))
      {
            std::sregex_iterator next(line.begin(), line.end(), real_number);
            std::sregex_iterator end;
            while (next != end) {
              match = *next;
              buffer=match.str();
              //std::cout << buffer <<std::endl;
              Pointcontainer.push_back(std::stod(buffer));
              next++;
             }
            Point_cloud_container.push_back(Pointcontainer);
            Pointcontainer.clear();
      }
      PC.close();
    }
    // Populate matrix with numbers.
    else {std::cerr << "Unable to open point cloud file "<< vm["filename"].as<std::string>() << " " << desc << std::endl; exit(EXIT_FAILURE);}
    Matrix Point_cloud(Point_cloud_container.size(),Point_cloud_container[0].size());
    for(unsigned i=0;i<Point_cloud_container.size();i++)
        for(unsigned j=0;j<Point_cloud_container[j].size();j++)
            Point_cloud(i,j)=Point_cloud_container[i][j];

    // launch dimentionality analysis
    std::string::size_type p=filename.rfind('.',filename.length());
    if (p != std::string::npos) {
       filename.replace(p+1, 3, "xvg");
    }
    else {
        //todo: handle no extention
    }
    std::string::size_type j=filename.rfind('.',filename.length());
    if (j != std::string::npos) {
       filename.replace(0, j, outputfolder);
    }
    Point_cloud_analyser    pca(Point_cloud,EC,vm["radius step"].as<double>(),vm["threshold"].as<double>(),vm["max radius"].as<double>());
    std::ofstream oa(filename);
    for(unsigned i;i<pca.get_distance_dimention_pairs().size();i++)
        oa << pca.get_distance_dimention_pairs()[i].first << " " << pca.get_distance_dimention_pairs()[i].second <<std::endl;
    oa.close();
  return 0;
}
