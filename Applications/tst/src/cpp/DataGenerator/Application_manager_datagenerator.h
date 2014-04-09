#ifndef _APPLI_MANAGER_BLIND_H_
#define _APPLI_MANAGER_BLIND_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include <list>
#include <vector>
#include <string>


class Application_manager_datagenerator{

protected:
  std::string of_name;// output file name
  unsigned int dim; // this is for generating a sinusoid embedded in a space of dimension d 
  bool Dd ; // indicates if sinusoid in dimension d should be generated or a mix of objects in 3d
  double sigma_noise;//stdev for spherical normal distribution 
  bool gaussian; //true for 1D gaussian data generation, otherwise uniform
  double mu;
  double sigma;
  double shift; // shift for the sinusoid
  double sin_coeff;//coefficient for 1D data embedding
  unsigned long int n_of_samples; //number of samples to generate for each object
  unsigned int rand_seed;
public:
  
  Application_manager_datagenerator(): Dd(false),n_of_samples(10),sigma_noise(0.0) {}

  ~Application_manager_datagenerator() {}

 //read command line
  void parse_command_line(int argc, char*argv[]);
  
  //run the application
  void run_application();
  

};

#endif
