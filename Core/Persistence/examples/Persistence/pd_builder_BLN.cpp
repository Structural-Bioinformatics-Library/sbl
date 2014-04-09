#include <vector>
#include <assert.h>

#include "ABS-models/File_loader_for_BLN_conformations_with_energy.hpp"
#include "ABS-models/BLN_conformation.hpp"
#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "lrmsd.h"
#include <CGAL/Cartesian_d.h>
#include "ABS-core/CADS/Persistence_toolbox.hpp"
#include "ABS-core/CADS/Persistence_diagram_builder.hpp"


using namespace CADS;

typedef CGAL::Cartesian_d<double>                                                   Kernel_d; 
  
typedef T_BLN_conformation<Kernel_d>                                          BLN_conformation; 
 
typedef T_File_loader_for_BLN_conformations_with_energy
<BLN_conformation>                                                                File_loader;

typedef T_ELSample<BLN_conformation>                                              EL_sample;

typedef std::vector<EL_sample>                                                           EL_samples_container;

typedef std::vector<EL_sample*>                                                           EL_samples_ptr_container;

typedef std::map<int,EL_sample*>                                                          Index_to_samples_map;

typedef T_Persistance_diagram_builder<EL_sample*>                                       Persistence_diagram_builder; 



struct Double_functor {double operator()(EL_sample* sample)const {return sample->get_energy();}};

EL_sample* get_sample_from_index(const Index_to_samples_map& index2minima,unsigned index){
  assert(index2minima.find(index) != index2minima.end());
  return index2minima.find(index)->second;
}


int main(int argc, char *argv[]){

  //read parameters from command line
  if(argc != 3)
    return 0;

  File_loader file_loader;

  std::string minima_filename = argv[1];
  std::string saddles_filename = argv[2];

  std::ifstream in_minima(minima_filename.c_str());
  std::ifstream in_saddles(saddles_filename.c_str());

  Index_to_samples_map index2minima;

  EL_samples_ptr_container minima_container;
  //load the minima from the file
  bool eof = false;
  while(!eof){

    EL_samples_container one_minimum_container;
    file_loader.load_next_sample(in_minima, std::back_inserter(one_minimum_container), BLN_conformation::MIN, eof);
    if(eof) continue;
    minima_container.push_back(new EL_sample(one_minimum_container[0]));
    index2minima.insert(std::make_pair(minima_container.back()->get_ii_wales(), minima_container.back()));
  }
  std::cout<<"Minima loaded: "<<minima_container.size();

  EL_samples_ptr_container saddles_container;

  eof = false;
  while(!eof){
 
    EL_samples_container one_saddle_container;
    file_loader.load_next_sample(in_saddles,std::back_inserter(one_saddle_container) , BLN_conformation::SADDLE, eof);
    if(eof) continue;
    saddles_container.push_back(new EL_sample(one_saddle_container[0]));
  }
  std::cout<<"Saddles loaded: "<<saddles_container.size();

  typename Persistence_diagram_DS::Intervals intervals;

  Persistence_diagram_builder  builder;

  boost::tuple<EL_sample*, EL_sample*, EL_sample*> triple;
  srand(std::time(NULL));

  for (unsigned i =0 ; i< saddles_container.size();i++){
    std::pair<int,int> min_pair = saddles_container[i]->get_ii_wales_of_minima();

    EL_sample* min1 = get_sample_from_index(index2minima, min_pair.first);
    EL_sample* min2 = get_sample_from_index(index2minima, min_pair.second);

    //   double z = 1+ (double(rand()) / double(RAND_MAX))*pow(10,-2);
    boost::get<0>(triple) = min1;
    boost::get<1>(triple) = saddles_container[i];
    boost::get<2>(triple) = min2;
    std::cout<<"Triple: "<<boost::get<0>(triple)->get_energy()<<" "<<min1->get_ii_wales()<<" "<<boost::get<1>(triple)->get_energy()<<" "<<saddles_container[i]->get_ii_wales()<<" "<<boost::get<2>(triple)->get_energy()<<" "<<min2->get_ii_wales()<<std::endl;

    builder(triple,std::back_inserter(intervals), Double_functor());
  }
  Persistence_diagram_DS pers_diagram(intervals);
  pers_diagram.compute_persistence_diagram(saddles_filename);
  

  for(unsigned i = 0; i < saddles_container.size(); i++)
    delete saddles_container[i];
  saddles_container.clear();
  for(unsigned i = 0; i < minima_container.size(); i++)
    delete minima_container[i];
  minima_container.clear();

  return 0;

}
  
