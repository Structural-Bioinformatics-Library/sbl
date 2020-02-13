//! \sbl_add_program_to_Applications{sbl-coordinates-file-converter.exe, Convert molecular geometry files such as PDB or XTC files into point-D file format, Molecular_coordinates}
#define EXPERIMENTS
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
#ifndef EXPERIMENTS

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
    boost_po::notify(vm);

    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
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
    for(unsigned i=0;start_angles!=end_angles;start_angles++,i++){
        angles.push_back(CGAL::to_interval(*start_angles));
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

#else

#include <chrono>
#include <random>
#include <boost/progress.hpp>
int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  // command line
  //i===============================================================================
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("output folder,o", boost_po::value<std::string>(),  "output folder location.")
      ("variance,v", boost_po::bool_switch()->default_value(false),  "Perform test on Variance using comuted center vs resultant for p=2 n=30")
      ("interval types,i", boost_po::bool_switch()->default_value(false),  "Perform test on Interval types containing minimas for p=2 n=30")
      ("refinements,r", boost_po::bool_switch()->default_value(false),  "Perform test on use of refinement use and variance depending on n and p")
      ("time complexity,c", boost_po::bool_switch()->default_value(false),  "Perform test on computation time as fuction of n and p")
      ;

    //Assigning arguments
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);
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


  //Create output files

  auto start = std::chrono::system_clock::now();
  auto end = std::chrono::system_clock::now();
  std::vector<kernel::FT> points;
  std::vector<Interval> weights;
  double average_ref_num;
  unsigned n;
  int p;
  p=2;
  n=30;
  std::vector<int> P{ 2, 5, 10,15 };
  std::mt19937 rng( std::random_device{}() ) ;
  double dist;
  if(vm["variance"].as<bool>()){
      points.resize(n);
      weights.resize(n);
      double theta_bar;
      double cossum;
      double sinsum;
      double theta_star;
      double Var_star;
      double Var_bar;
      boost::progress_display show_progress_var(1000);
      std::ofstream var_star_bar(outputfolder+"vars-star-vs-bar.txt");
      for(unsigned k=0;k<1000;k++){
          cossum=0;
          sinsum=0;
          for(unsigned j=0;j<n;j++){
              points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
              cossum+=std::cos(CGAL::to_double(points[j]));
              sinsum+=std::sin(CGAL::to_double(points[j]));
              weights[j]=CGAL::to_interval(1);
          }
          Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
          theta_star=CGAL::to_double(F1.Get_p_mean());
          Var_star=0;
          for(unsigned j=0;j<points.size();j++){
              dist=std::abs(theta_star-CGAL::to_double(points[j]));
              if(dist>M_PI){
                dist=2*M_PI-dist;
              }
              Var_star+=dist*dist;
          }
          Var_star/=points.size();
          Var_bar=0;
          theta_bar=std::atan2(sinsum/points.size(),cossum/points.size());
          if(theta_bar<0)
              theta_bar+=2*M_PI;
          for(unsigned j=0;j<points.size();j++){
              dist=std::abs(theta_bar-CGAL::to_double(points[j]));
              if(dist>M_PI){
                dist=2*M_PI-dist;
              }
              Var_bar+=dist*dist;
          }
          Var_bar/=points.size();
          var_star_bar << Var_star << " " << Var_bar <<std::endl;
          ++show_progress_var;
      }
      var_star_bar.close();
  }
  if(vm["interval types"].as<bool>()){
      points.resize(n);
      weights.resize(n);
      boost::progress_display show_progress_interval(1000000);
      std::ofstream root_interval_types(outputfolder+"local-root-interval-types.txt");
      std::ofstream global_root_interval_types(outputfolder+"global-root-interval-types.txt");
      for(unsigned k=0;k<1000000;k++){
          for(unsigned j=0;j<n;j++){
              points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
          }
          weights.resize(points.size());
          for(unsigned i=0;i<weights.size();i++){
              weights[i]=1;
          }
          Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
          for(unsigned i=0;i<F1.Get_root_interval_types().size();i++)
                root_interval_types << std::get<0>(F1.Get_root_interval_types()[i]) << " " << std::get<1>(F1.Get_root_interval_types()[i]) << std::endl;
          global_root_interval_types<< std::get<0>(F1.Get_global_minima_interval_type()) << " " << std::get<1>(F1.Get_global_minima_interval_type())<< std::endl;
          ++show_progress_interval;
      }
      root_interval_types.close();
      global_root_interval_types.close();
  }
  if(vm["refinements"].as<bool>()){
      boost::progress_display show_progress_ref(4*100);
      std::ofstream refinement_necessary(outputfolder+"number-refinments-trigerred.txt");
      std::ofstream refinement_num(outputfolder+"average-refinments-necessary.txt");
      std::ofstream n_roots(outputfolder+"number-of-roots-p2.txt");
      for(int r=0;r<P.size();r++){
          p=P[r];
      for(unsigned t=1;t<101;t++){
          n=t*10;
          points.resize(n);
          for(unsigned k=0;k<9;k++){
              for(unsigned j=0;j<n;j++){
                  points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
              }
              weights.resize(points.size());
              for(unsigned i=0;i<weights.size();i++){
                  weights[i]=1;
              }
              Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
              average_ref_num=0;
              if(F1.Get_n_ref()>0){
                  for(unsigned i=0;i<F1.Get_ref_num().size();i++)
                      average_ref_num+=F1.Get_ref_num()[i];
                  average_ref_num/=F1.Get_ref_num().size();
                  refinement_num << average_ref_num <<" ";
              }
              refinement_necessary << F1.Get_n_ref() <<" ";
              n_roots << F1.Get_local_minimas().size() << " ";
          }
          for(unsigned j=0;j<n;j++){
              points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
          }
          Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
          if(F1.Get_n_ref()>0){
              for(unsigned i=0;i<F1.Get_ref_num().size();i++)
                  average_ref_num+=F1.Get_ref_num()[i];
              average_ref_num/=F1.Get_ref_num().size();
              refinement_num << average_ref_num;
          }
          refinement_num <<std::endl;
          refinement_necessary << F1.Get_n_ref() <<std::endl;
          n_roots << F1.Get_local_minimas().size() << std::endl;
          ++show_progress_ref;
      }
      }
      refinement_necessary.close();
      refinement_num.close();
      n_roots.close();
}
  if(vm["time complexity"].as<bool>()){
      boost::progress_display show_progress_time(4*50);
      std::ofstream time(outputfolder+"time-p.txt");
      for(int r=0;r<P.size();r++){
          p=P[r];
      for(unsigned t=1;t<51;t++){
          n=t*2000;
          points.resize(n);
          for(unsigned k=0;k<4;k++){
              for(unsigned j=0;j<n;j++){
                  points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
              }
              weights.resize(points.size());
              for(unsigned i=0;i<weights.size();i++){
                  weights[i]=1;
              }
              start = std::chrono::system_clock::now();
              Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
              end = std::chrono::system_clock::now();
              std::chrono::duration<double> elapsed_seconds = end-start;
              time << elapsed_seconds.count() <<" ";
          }
          for(unsigned j=0;j<n;j++){
              points[j]=CGAL::to_interval(std::generate_canonical< double, 128 >(rng)*2*M_PI);
          }
          start = std::chrono::system_clock::now();
          Frechet F1(points.begin(),points.end(),weights.begin(),weights.end(),p);
          end = std::chrono::system_clock::now();
          std::chrono::duration<double> elapsed_seconds = end-start;
          time << elapsed_seconds.count() <<std::endl;
          ++show_progress_time;
      }
      }
      time.close();
  }
  return 0;
}


#endif
