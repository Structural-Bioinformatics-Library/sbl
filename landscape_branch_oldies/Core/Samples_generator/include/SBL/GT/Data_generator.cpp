
#include <fstream>
#include <iostream>
#include <ctime>
#include <cstdlib>

#include <boost/format.hpp>
#include <math.h>

#include "Data_generator.h"
#define pi 3.14159
using namespace std;

int Data_generator::option = 0;

void Data_generator::generate_data()
{
  switch ( Data_generator::option ){
  case 1: terrain_over_2d_grid(); break;
  case 2: random_terrain_3d(); break;
  case 3: rosenbrock();break;
  case 4: muller_brown();break;
  case 5: rastigrin();break;
  }
}


void Data_generator::rosenbrock(){
  std::vector<double> x;
  double xmin =-2,xmax=2;
  unsigned int dim =0;
  cout << "Dimension:"; cin >> dim;
  int nb_of_samples=dim*1000;

  if (dim < 2){
    
    std::cerr<<"Dimension must be greater one"<<std::endl;
    assert(0);
  } 
  boost::format fm("results/rosenbrock_%sdim_%ssamples.enl");
  fm % dim % nb_of_samples;
  std::ofstream fp(fm.str().c_str(), ios::out);
  fp << nb_of_samples << " " << dim << "\n";

   for(int i=0; i<nb_of_samples;++i){
     std::vector<double> x;
     double h=0;
     for(int j=0; j<dim-1 ;++j){ 
       double rand_nb= (xmax-xmin)*rand()/double(RAND_MAX) + xmin; 

	x.push_back(rand_nb); 

	cerr<< rand_nb<<" ";
	fp<<x[j]<<" ";
     }
	
     for (int k=0;k<dim-2;++k){
       h =h+ 100*pow((x[k+1]-pow(x[k],2)),2)-pow(x[k]+1,2);
	 }
     fp<<h<<std::endl;
     cerr<<"Height"<<h<<std::endl;

   }
   fp.close();
   
  }

void Data_generator::muller_brown(){
  double x, y, maxh, h;
  //lower bound & upper bound
  double xmin =-1.5,xmax=1,ymin=-0.5,ymax=2.5;
  unsigned int dim =2;
  //A
  double A[] = {-200,-100,-175,15};
  //a
  double a[] = {-1,-1,-6.5,0.7};
  //b
  double b[] = {0,0,11,0.6};
  //c
  double c[] = {-10,-10,-6.5,0.7};
  //x0
  double x0[] = {1,0,-0.5,-1};
  //y0
  double y0[] = {0,0.5,1.5,1};
  int nb_of_samples=dim*1000;
  //out file
  boost::format fm("results/muller_brown_%sdim_h_%ssamples.enl");
  fm % dim % nb_of_samples;
  std::ofstream fp(fm.str().c_str(), ios::out);
  fp << nb_of_samples << " " << dim-1 << "\n";

  for (unsigned i =0;i<nb_of_samples;++i){
    double rand_x=(xmax-xmin)* rand()/double(RAND_MAX)+ xmin; 
    double rand_y=(ymax-ymin)* rand()/double(RAND_MAX) + ymin; 
    cerr<< rand_x<<" "<<rand_y<<" ";

    double h = 0;
    for (unsigned j=0; j<4; ++j){
      h=h+A[j] * exp( a[j]*pow(rand_x-x0[j],2) + b[j]*(rand_x-x0[j])*(rand_y-y0[j]) + c[j]*pow(rand_y-y0[j],2));
      cerr<<"Interm_"<<j<<":"<<h<<std::endl;
    }
    cerr<<h<<std::endl;

    boost::format fmc("%.3f %.3f %.3f \n");
    fmc % rand_x % rand_y % h;
    fp << fmc.str();
  }//end iterate over samples
  fp.close();

}
 
void Data_generator::rastigrin(){
  std::vector<double> x;
  double xmin=-5.12,xmax=5.12;
  unsigned int dim =0;
  double amp=10;
  cout << "Dimension:"; cin >> dim;
  int nb_of_samples=dim*(1000);

  if (dim < 2){
    
    std::cerr<<"Dimension must be greater one"<<std::endl;
    assert(0);
  } 
  boost::format fm("results/rastrigin_%sdim_h_%ssamples.enl");
  fm % dim % nb_of_samples;
  std::ofstream fp(fm.str().c_str(), ios::out);
  nb_of_samples=dim*(1000);
  fp << nb_of_samples << " " << dim-1 << "\n";

   for(int i=0; i<nb_of_samples;++i){
     std::vector<double> x;
     double h= amp * dim ;
     for(int j=0; j<dim-1 ;++j){ 
       
       double r =rand()/double(RAND_MAX);
       double rand_nb= (xmax-xmin)*r + xmin; 

	x.push_back(rand_nb); 

	cerr<< rand_nb<<" ";
	fp<<x[j]<<" ";
     }
	
     for (int k=0;k<dim-2;++k){
       h =h+pow(x[k],2)-amp *cos(2*pi*x[k]);
	 }
     fp<<h<<std::endl;
     cerr<<"Height"<<h<<std::endl;

   }
   fp.close();
   
  }




void Data_generator::terrain_over_2d_grid()
{
  double x, y, maxh, h;
  double xmin,xmax,ymin,ymax;
  unsigned int gsize, i, j;
  
  cout << "Max h:"; cin >> maxh;
  cout << "Grid size:"; cin >> gsize;

  boost::format fm("results/terrain_grid_%sx%s_h%s.enl");
  fm % gsize % gsize % maxh;
  std::ofstream fp(fm.str().c_str(), ios::out);
  
  fp << gsize*gsize << " " << 2 << "\n";

  std::string coords = "";
  for(i=0; i<gsize; i++){
    x = i*(1 + 0.01*rand()/RAND_MAX);

    if (i==0) {xmin = xmax = x;}
    else{if(x<xmin) xmin=x; if(x>xmax) xmax=x;}
    
    for(j=0; j<gsize; j++){
      y = j*(1 + 0.01*rand()/RAND_MAX);
      
      if (i==0 && j==0){ymin = ymax = y;}
      else {if(y<ymin) ymin=y; if(y>ymax) ymax=y;}
	

      h = maxh*rand()/RAND_MAX;
      boost::format fm("%.3f %.3f %.3f\n");
      fm % x % y % h;
      coords += fm.str();
      //fp << x << " " << y << " " << h << "\n";
    }
  }

  // the bbox
  boost::format fmc("%.3f %.3f %.3f %.3f\n");
  fmc % xmin % ymin % xmax % ymax;
  fp << fmc.str();
  
  //and the coords
  fp << coords;
  
  fp.close();
}

void Data_generator::random_terrain_3d()
{


}
