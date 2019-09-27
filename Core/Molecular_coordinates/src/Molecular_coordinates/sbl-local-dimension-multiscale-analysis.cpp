//! \sbl_add_program_to_Applications{sbl-local-dimension-multiscale-analysis.exe, Get the average dimension of all local point clouds in general point cloud defined by iterative radius}

#include <SBL/GT/Local_dimensionality_analysis.hpp>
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
typedef SBL::GT::T_Principal_components_analysis<Matrix>         PCA;
typedef SBL::GT::T_Point_cloud_iterative_dimensionality_analysis<Matrix,PCA> Point_cloud_analyser;
typedef SBL::GT::T_angular_to_euclidian_converter<Matrix> Euclidian_converter;



int main(int argc, char *argv[]){


  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file whit point cloud coordinates.")
      ("angular,a", boost_po::bool_switch()->default_value(false), "Angular coordinates.")
      ("max radius,m", boost_po::value<double>(),  "Maximum radius.")
      ("number of steps,s", boost_po::value<double>(),  "number of steps for radius incrementation.")
      ("threshold,t", boost_po::value<double>()->default_value(0),  "eigen threshold value.")
      ("eigenmax,x", boost_po::value<double>()->default_value(0),  "eigen threshold max value.")
      ("eigenmin,i", boost_po::value<double>()->default_value(0),  "eigen threshold min value.")
      ("number of steps eigen,p", boost_po::value<double>()->default_value(0),  "eigen threshold number of steps value.")
      ("min radius,n", boost_po::value<double>(),  "Minimum radius.");
      ("output folder,o", boost_po::value<std::string>(),  "output folder location.")
      ;

    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);

    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("filename")==0){
          std::cerr << "Provide Point cloud file -f" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("number of steps")==0){
          std::cerr << "Provide step size for radius incrementation -s" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("threshold")==0){
          std::cerr << "Provide eigen threshold value -t" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("max radius")==0){
          std::cerr << "Provide Maximum radius for local pca -m" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("min radius")==0){
          std::cerr << "Provide Minimum radius for local pca -m" << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("number of steps")==0){
          std::cerr << "Provide number of steps for local pca -m" << desc << std::endl; exit(EXIT_FAILURE);}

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
          if(line.front()!='#')
          {
              std::sregex_iterator next(line.begin(), line.end(), real_number);
              std::sregex_iterator end;
              while (next != end)
              {
                  match = *next;
                  buffer=match.str();
                  Pointcontainer.push_back(std::stod(buffer));
                  next++;
              }
              Point_cloud_container.push_back(Pointcontainer);
              Pointcontainer.clear();
          }
      }
      PC.close();
    }
    // Populate matrix with numbers.
    else {std::cerr << "Unable to open point cloud file "<< vm["filename"].as<std::string>() << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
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
    std::string::size_type j=filename.rfind('/',filename.length());
    if (j != std::string::npos) {
       filename.replace(0, j+1, outputfolder);
    }
    std::ofstream oa(filename);
    std::cout << filename<<std::endl;
    //Create and write outputfile
    Point_cloud_analyser    pca(Point_cloud,
            vm["min radius"].as<double>(),
            vm["number of steps"].as<double>(),
            vm["max radius"].as<double>(),
            vm["eigenmin"].as<double>(),
            vm["number of steps eigen"].as<double>(),
            vm["eigenmax"].as<double>(),oa);
    /*
    for(unsigned i=0;i<vm["number of steps"].as<double>();i++){
        for(unsigned j=0;j<vm["number of steps eigen"].as<double>();j++){
            oa << pca.get_distance_dimention_pairs()[i+j*vm["number of steps"].as<double>()].first << " "
               << pca.get_distance_dimention_pairs()[i+j*vm["number of steps"].as<double>()].second << " "
               <<(vm["eigenmax"].as<double>()-vm["eigenmin"].as<double>())/vm["number of steps eigen"].as<double>()*(j+1)+vm["eigenmin"].as<double>()<<std::endl;
        }
    }
    */
    oa.close();
    /*
    if(!vm["angular"].as<bool>()){
        Point_cloud_analyser    pca(Point_cloud,vm["threshold"].as<double>(),vm["min radius"].as<double>(),vm["number of steps"].as<double>(),vm["max radius"].as<double>());
        std::ofstream oa(filename);
        for(unsigned i;i<pca.get_distance_dimention_pairs().size();i++){
            oa << pca.get_distance_dimention_pairs()[i].first << " " << pca.get_distance_dimention_pairs()[i].second <<std::endl;
        }
        oa.close();
    }
    else {
        Point_cloud_analyser    pca(Point_cloud,EC,vm["threshold"].as<double>(),vm["min radius"].as<double>(),vm["number of steps"].as<double>(),vm["max radius"].as<double>());
        std::ofstream oa(filename);
        for(unsigned i;i<pca.get_distance_dimention_pairs().size();i++){
            oa << pca.get_distance_dimention_pairs()[i].first << " " << pca.get_distance_dimention_pairs()[i].second <<std::endl;
        }
        oa.close();
    }
    */



  return 0;
}
