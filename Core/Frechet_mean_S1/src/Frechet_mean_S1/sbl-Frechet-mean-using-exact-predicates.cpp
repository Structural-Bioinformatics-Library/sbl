//! \sbl_add_program_to_Applications{sbl-Frechet-mean-using-interval-NT.exe, Compute p mean of set of 1D angular values, Frechet_mean_S1}
#include <iostream>
#include <fstream>
#include <string>
#include <boost/regex.hpp>
#include <boost/format.hpp>
#include <boost/program_options.hpp>
#include <regex>
#include <vector>
#include <fstream>
#include <SBL/GT/Frechet_mean_S1.hpp>
#include <iterator>
#include<SBL/GT/Lazy_exact_predicates_kernel_for_frechet_mean.hpp>

typedef SBL::GT::Lazy_exact_predicates_kernel_for_frechet_mean kernel;
//typedef std::vector<Interval>::iterator Angular_iterator;
typedef SBL::GT::T_Frechet_mean_S1<kernel>         Frechet;
namespace boost_po = boost::program_options;
//typedef CGAL::Gmpfr                 FT;
typedef double                 FT;
typedef kernel::FT                 Interval;

int main(int argc, char *argv[]){
    if(argc < 2)
      return -1;

  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input file with angular coordinates.")
      ("weights,w", boost_po::value<std::string>(), "Input file with weights.")
      ("Radii angles,r", boost_po::bool_switch()->default_value(false),  "Specify input angles in radii(otherwise default is degrees)")
      ("All minmimas,a", boost_po::bool_switch()->default_value(false),  "Dump All local minimas in ouptud instead of just the global minimum")
      ("p exponent,p", boost_po::value<int>()->default_value(2),  "p exponenet value(Default=2 for square distance)")
      ("output folder,o", boost_po::value<std::string>(),  "output folder location.")
      ;

    //Assigning arguments
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    if (vm.count("help")) {std::cerr << argv[0] << " [options] -f filename\n\n"<< desc << std::endl; exit(EXIT_FAILURE);}
    boost_po::notify(vm);

    if ( vm.count("filename")==0){
          std::cerr << "Provide input file with angular coordinates" << desc << std::endl; exit(EXIT_FAILURE);}
    std::string filename=vm["filename"].as<std::string>();
    std::string outputfolder;
    if ( vm.count("output folder")==0){
          outputfolder="";}
    else
    {
        outputfolder=vm["output folder"].as<std::string>();
        std::string slash="/";
        if(outputfolder.back()!='/')
            outputfolder.append(slash);
    }
    if (vm.count("p exponent") ==0 ){
          std::cerr << "Provide p exponent value" << desc << std::endl; exit(EXIT_FAILURE);}

    // Loading the angular data
    std::ifstream is_angles(filename);
    std::istream_iterator<FT> start_angles(is_angles), end_angles;
    std::vector<Interval> angles;

    if(vm["Radii angles"].as<bool>()){
        for(unsigned i=0;start_angles!=end_angles;start_angles++,i++){
            angles.push_back(CGAL::to_interval(*start_angles));
        }
    }
    else{
        for(unsigned i=0;start_angles!=end_angles;start_angles++,i++){
            angles.push_back(CGAL::to_interval((*start_angles)/180*M_PI));
        }
    }
    // Loading weights
    std::vector<Interval> weights;
    if ( vm.count("weights")==0){
        weights.resize(angles.size());
        for(unsigned i=0;i<weights.size();i++){
            weights[i]=1;
        }
    }
    else{
        std::ifstream is_weights(vm["weights"].as<std::string>());
        std::istream_iterator<FT> start_weights(is_weights), end_weights;
        for(unsigned i=0;start_weights!=end_weights;start_weights++,i++){
            weights.push_back(CGAL::to_interval(*start_weights));
        }
    }
    // Computing the frechet mean
    Frechet F1(angles.begin(),angles.end(),weights.begin(),weights.end(),vm["p exponent"].as<int>());



    // Creating and writing in output file
    std::string::size_type p=filename.rfind('.',filename.length());
    if(vm["All minmimas"].as<bool>()){
        if (p != std::string::npos) {
           filename.replace(p, filename.length()-p, "_local_minima.txt");
        }
        else {
            filename=filename+"_local_minima.txt";
        }
    }
    else {
        if (p != std::string::npos) {
           filename.replace(p, filename.length()-p, "_Global_minima.txt");
        }
        else {
            filename=filename+"_Global_minima.txt";
        }

    }
    std::string::size_type j=filename.rfind('/',filename.length());
    if (j != std::string::npos) {
       filename.replace(0, j, outputfolder);
    }
    else {
        filename.insert(0,outputfolder);
    }
    std::ofstream outpufile(filename);
    if(vm["All minmimas"].as<bool>()){
        outpufile << "#(1)Angle(radii) (2)Function value" <<std::endl;
        for(unsigned i=0;i < F1.Get_roots().size();i++){
            //std::cout << F1.Get_roots()[i].inf()<< " " << F1.Get_roots()[i].sup()<<std::endl;
            outpufile << CGAL::to_double(F1.Get_roots()[i]) << " " << CGAL::to_double(F1.Get_local_minimas()[i]) <<std::endl;
        }
    }
    else{
        outpufile << "#(1)Angle(radii) (2)Function value" << std::endl <<
                     CGAL::to_double(F1.Get_p_mean()) << " " << CGAL::to_double(F1.Get_global_minimum());
    }
  return 0;
}

