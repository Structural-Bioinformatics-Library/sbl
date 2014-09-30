#ifndef _BLN_TOOLBOX_HPP_
#define _BLN_TOOLBOX_HPP_

// CH Robert Jan 2014
// Various routines to adapt the Fortran BLN model from GMIN to C++
// A bit naive perhaps but it's my first C++/C program!

//#define DEBUG
#define TESTING

#include <iostream>
#include <fstream>
#include <cmath>
#ifdef TESTING
  #include <assert.h>
#endif
#include "cfortran.h"
#include "BLN.h"

#ifdef TESTING

#ifndef NATOMS
#define NATOMS 69
#endif

#ifndef TEST_ENERGY
#define TEST_ENERGY 26014804.993100908
#endif

#ifndef TEST_CRITERION
#define TEST_CRITERION 5.0e-10
#endif

#ifndef TEST_ENERGY2
#define TEST_ENERGY2 -105.1596201
#endif

#ifndef TEST_CRITERION2
#define TEST_CRITERION2 5.0e-2
#endif

#endif//end TESTING
//#include <CGAL/FPU.h>

#include "boost/random.hpp"
#include "boost/generator_iterator.hpp"
template <class Dummy = void>
class T_BLN_toolbox{

typedef boost::mt19937 RNGType;

protected:
  //force field parameters

  double a_bln[NATOMS], b_bln[NATOMS], c_bln[NATOMS], d_bln[NATOMS];
  double ljrep_bln[NATOMS][NATOMS];
  double ljatt_bln[NATOMS][NATOMS];
  char beadletter[NATOMS+1];
  char blnsstruct[NATOMS+1];

  double dfac[NATOMS];
  double x[NATOMS],  y[NATOMS],  z[NATOMS];
  double xr[NATOMS][NATOMS],  yr[NATOMS][NATOMS],  zr[NATOMS][NATOMS];
  // Note: storage order is reversed from Fortran dot_prod(N,3) to C dot_prod[3][N]
  double sinbond[NATOMS];

  double dot_prod[3][NATOMS];
  double x_prod[NATOMS];

  double rk_r;
  double rk_theta;
    
public:

  T_BLN_toolbox(){
    //for BLN 46
    //strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
    //strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTE", n+1);
    //for BLN 69
    strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", NATOMS+1);
    strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", NATOMS+1);
    get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);
    //initialize seed
    RNGType rng(time(NULL));  // rng = new RNGType(time(NULL));

    boost::uniform_int<> distribution(1,9999);
    boost::variate_generator< RNGType, boost::uniform_int<> >   dice(rng,distribution );

    int rand_seed = dice();
    sdprnd(rand_seed);

    rk_r = 231.2, rk_theta = 20.0;
  }


void test_equal(double v, double v2, char* label = "", double criteria = TEST_CRITERION)
{
  std::printf("Testing %s with criteria %5.3e\n", label, criteria);
  double dv = v - v2;
  std::printf("   v %8.3f v2 %8.3f diff %8.3f\n", v, v2, dv);
  assert ( std::abs(v - v2) < criteria );
}

void test_equalv(double v[], double v2[], char* label = "", int n = 3*NATOMS, int n0 = 0, double criteria = TEST_CRITERION)
{
  std::printf("Testing %s with criteria %5.3e\n", label, criteria);
  for ( int i = n0; i < n; i++ ) {
    //std::printf(" %4s  v %8.3f v2 %8.3f diff %8.3f\n", i, v[i], v2[i], v2[i] - v[i]);
    std::printf("%4d v %8.3f v2 %8.3f diff %8.3f\n", i, v[i], v2[i], v2[i] - v[i]);
    assert ( std::abs(v[i] - v2[i]) < criteria );
  }
}

void show_equalv(double v[], double v2[], char* label = "", int n = 3*NATOMS, int n0 = 0)
{
  std::cout << "\n" << "Testing: " << label << "\n";
  for ( int i = n0; i < n; i++ ) {
    std::cout << v[i] << " " << v2[i] << " True/False :" << (v[i] == v2[i]) << "\n";
  }
}

void print_vec(double v[], char* label = "vec", int n = NATOMS)
{
  std::cout << "\n" << label << "\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << v[i] << "\n";
  }
}

void print_vec2(double v[][NATOMS], char* label = "vec2", int n = NATOMS)
{
  std::cout << "\n" << label << "\n";
  for ( int i = 0; i < n; i++ ) {
    for ( int j = 0; j < n; j++ ) {
      std::cout << v[i][j] << " ";
	}
    std::cout << "\n";
  }
}

void print_pdb(double q[], int n=NATOMS, char* atomtypes = "")
{
  char* format = "ATOM  %5i %-4s %3s  %4i   %8.3f%8.3f%8.3f%6.2f%6.2f      %4s\n";
  char* resname="ALA";
  char* atomname="C";
  char* atomtype="C";
  for ( int i = 0; i < n; i++ ) {
    printf(format, i+1, atomname, resname, i+1, q[3*i], q[3*i+1], q[3*i+2], 1.0, 0.0, atomtype);
  }
  printf("END\n");
}
 
void print_coords(double q[], int n = NATOMS)
{
  std::cout << "\n" << "Cartesian coords\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << q[3*i+0] << " " << q[3*i+1] << " " << q[3*i+2] << "\n";
  }
}   

void print_int_coords(double dist_prev[], double bond_angle[], double tor_angle[], int n = NATOMS)
{
  std::cout << "\n" << "Internal coords : dist_prev, bond_angle, tor_angle\n";
  for ( int i = 0; i < n; i++ )
  {
    std::cout << i << " : " << dist_prev[i] << " " << bond_angle[i] << " " << tor_angle[i] << "\n";
  }
}

void print_param_arrays(char beadletter[], double a_bln[], double b_bln[], double c_bln[], double d_bln[], int n = NATOMS)
{
  std::cout << "\n" << " a_bln b_bln c_bln d_bln\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << i << " " << beadletter[i] << " : ";
    std::cout << a_bln[i] << " " << b_bln[i] << " " << c_bln[i] << " " << d_bln[i] << "\n";
  }
}

void get_straightbln(int n, double myga_ic[3*NATOMS], double q[3*NATOMS])
{
  // Fills q with coords for a straight BLN chain along direction (1,1,1)
  std::cout << "--> Getting straight chain coords\n";
  const double dl = 0.5773503;
  for ( int i = 0; i < n; i++ ) {
    q[3*i] = dl * i; 
    q[3*i+1] = dl * i;
    q[3*i+2] = dl * i; 
  }
  for ( int i = 1; i < n; i++ ) {
    myga_ic[3*i] = 1.0;
    myga_ic[3*i+1] = 0.0;
    myga_ic[3*i+2] = 0.0;
  }
}

void get_randombln(
  // Get BLN chain with fixed bond angles and lengths, random torsions.
  // Should, but doesn't, accept the two former parameters as arguments
  // Input
  // Output - internal coord representation of the molecule
  double myga_ic[3*NATOMS],
  double qo[3*NATOMS])
{
  //std::cout << "--> Getting random BLN chain\n";
  // Call BLN.f90 routine - ignore bad 1xN arrays that will be removed
  double dist_prev[NATOMS], bond_angle[NATOMS], tor_angle[NATOMS];
  myga_bln_random(NATOMS, myga_ic, dist_prev, bond_angle, tor_angle, qo);

  // std::cout<<get_energy_c(qo)<<std::endl;
}

void read_coords(char* filename, double q[])
{
  // For max simplicity file contains only the correct number of doubles separated by whitespace
  std::fstream myfile(filename, std::ios_base::in);
  std::cout << "--> Reading coords from " << filename << "\n";
  double a;
  int k = 0;
  while (myfile >> a)
  {
    #ifdef DEBUG
    printf("%f ", a);
    #endif
  	q[k] = a;
  	k++;
  }
}

void get_param_arrays(
  // Returns force-field params in convenient forms for energy calc
  // Input molecule definition
  char beadletter[NATOMS+1], char blnsstruct[NATOMS+1],
  // Output parameter arrays for use in energy calculations
  double ljrep_bln[NATOMS][NATOMS], double ljatt_bln[NATOMS][NATOMS],
  double a_bln[NATOMS], double b_bln[NATOMS], double c_bln[NATOMS], double d_bln[NATOMS])
{
  //  std::cout << "--> Getting parameter arrays\n";

  // Force-field params
  double ff[18] = {
    //double ljrepbb, ljattbb,  ljrepll, ljattll,  ljrepnn, ljattnn;
    //double habln, hbbln, hcbln, hdbln;
    //double eabln, ebbln, ecbln, edbln;
    //double tabln, tbbln, tcbln, tdbln;
    1.0, -1.0,   2.0/3.0, 2.0/3.0,   1.0, 0.0,
    1.2, 0.0, 1.2, 0.0,
    1.2, 0.0, 1.2, 0.0,
    0.0, 0.0, 0.2, 0.0
  };
	 
  // Call BLN.f90 routine
  PARAM_ARRAYBLN(ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln,
	beadletter, blnsstruct, ff[0], ff[1], ff[2], ff[3], ff[4], ff[5], ff[6],
	ff[7], ff[8], ff[9], ff[10],
	ff[11], ff[12], ff[13], ff[14],
	ff[15], ff[16], ff[17], NATOMS);
}

void get_int_coords(
  // Returns arrays containing ICs from coords q. Does NOT return the 3*N array myga_ic.
  // Input : cartesian coords
  // a_bln, b_bln, ... are used here only for calculating dfac, used (only) in the gradient calc 
  double q[3*NATOMS],
  double dist_prev[NATOMS], double bond_angle[NATOMS], double tor_angle[NATOMS],
  double radii[NATOMS][NATOMS], double costor[NATOMS])
{
  //std::cout << "--> Getting internal coords from cartesian coords\n";
  // Call BLN.f90 routine
  double bond_angle0[NATOMS], tor_angle0[NATOMS];
  calc_int_coordsbln(q, NATOMS, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, costor, sinbond, a_bln, b_bln, c_bln, d_bln, dfac);
  // Calc dist_prev merely to provide all three IC arrays dist_prev, bond_angle, tor_angle.
  // Adjust bond_ and tor_angle to start at i=2 and 3 (C numbering: 3rd and 4th atoms)
  // This allows inverting the cartesian-to-ic function to get back the original coords.
  // Also, 0 < tor_angle0 < 2 Pi in calc_int_coordsbln, while  -Pi < tor_angle < Pi in the rest.
  int i;

  for ( i = 1; i < NATOMS; i++ ) { dist_prev[i] = radii[i][i-1]; }
  for ( i = 2; i < NATOMS; i++ ) { bond_angle[i] = bond_angle0[i-1]; }
  for ( i = 3; i < NATOMS; i++ ) {
    if (tor_angle0[i-2] < M_PI)
	  {tor_angle[i] = tor_angle0[i-2];}
	else
	  {tor_angle[i] = - (2.0 * M_PI - tor_angle0[i-2]);}
  }
}
void get_int_coords(
  // Returns arrays containing ICs from coords q. Does NOT return the 3*N array myga_ic.
  // Input : cartesian coords
  double q[3*NATOMS],
  //ouput
  double int_coords[3*NATOMS])
{
  
  double dist_prev[NATOMS];
  double bond_angle[NATOMS];
  double tor_angle[NATOMS];
  double radii[NATOMS][NATOMS]; 
  double costor[NATOMS];

  get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);
 
  combine_ic_arrays(dist_prev,bond_angle,tor_angle,int_coords);
  
} 

void combine_ic_arrays(
  // Convert the three arrays dist_prev, bond_angle and tor_angle
  // to the single array myga_ic using GMIN/my_ga.f90 convention
  // Input - internal coordinates in 3 separate length N arrays
	double dist_prev[NATOMS],
	double bond_angle[NATOMS],
	double tor_angle[NATOMS],
  // Output - internal coordinates in single 3*N myga_ic array
	double myga_ic[3*NATOMS],
	int n=NATOMS)
{
  // Invert the assignments from subroutine ic2cart
  int i;
  for ( i = 1; i < n; i++ ) { myga_ic[3*i] = dist_prev[i]; }
  for ( i = 2; i < n; i++ ) { myga_ic[3*i+1] = bond_angle[i]; }
  for ( i = 3; i < n; i++ ) { myga_ic[3*i+2] = tor_angle[i]; }
}

void split_ic_array(
  // Convert the single array myga_ic to the three arrays
  // dist_prev, bond_angle and tor_angle using GMIN/my_ga.f90 convention
  // Input - internal coordinates in single 3*N myga_ic array
     const  double myga_ic[3*NATOMS],
  // Output - internal coordinates in 3 separate length N arrays
	double dist_prev[NATOMS],
	double bond_angle[NATOMS],
	double tor_angle[NATOMS],
	int n=NATOMS)
{
  // Assignments as in subroutine ic2cart
  int i;
  for ( i = 1; i < n; i++ ) { dist_prev[i] = myga_ic[3*i];  }
  for ( i = 2; i < n; i++ ) { bond_angle[i] = myga_ic[3*i+1]; }
  for ( i = 3; i < n; i++ ) { tor_angle[i]  = myga_ic[3*i+2];}
}

void get_cart_from_ic(
  // Calculate cartesian coordinates q from single array myga_ic
  // Input - internal coordinates in myga_ic array
  double myga_ic[3*NATOMS],
  // Output - cartesian coordinates in qo
  double qo[3*NATOMS],
  int n=NATOMS)
{
  ic2cart(n, myga_ic, qo);
}

void get_energy(
  // Input - internal coord representation of the molecule
  double bond_angle[NATOMS], double tor_angle[NATOMS],
  double radii[NATOMS][NATOMS], double costor[NATOMS],
  // Input - Energy parameter arrays
  double rk_r, double rk_theta,
  // Output 
  double& energy)
{
  
  // switch(CGAL::FPU_get_cw()) 
  //   {
  //   case CGAL_FE_TONEAREST  :  std::cout << "to nearest" << std::endl; break;
  //   case CGAL_FE_TOWARDZERO :  std::cout << "toward zero" << std::endl; break;
  //   case CGAL_FE_UPWARD     :  std::cout << "upward" << std::endl; break; 
  //   case CGAL_FE_DOWNWARD   :  std::cout << "downward" << std::endl; break;
  //   }

  //std::cout << "--> Getting energy\n";
  // These parameters are just cruft in the Fortran subroutine
  int n = NATOMS;
  double qo[3*n];
  // Adjust bond_ and tor_angle arrays to start at 1 (fortran 2) for BLN energy routine
  double bond_angle0[n], tor_angle0[n];
  int i;
  for ( i = 2; i < NATOMS; i++ ) { bond_angle0[i-1] = bond_angle[i]; }
  for ( i = 3; i < NATOMS; i++ ) { tor_angle0[i-2] = tor_angle[i]; }
  // Call BLN.f90 routine

  calc_energybln(qo, energy, NATOMS, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, rk_r, rk_theta, costor);
}
 double get_energy_i( double int_coords[3*NATOMS]){

    double qo[3*NATOMS];
    double costor[NATOMS];
    double bond_angle0[NATOMS], tor_angle0[NATOMS], dist_prev[NATOMS];

    double radii[NATOMS][NATOMS];
    double x[NATOMS], y[NATOMS], z[NATOMS];
    double energy;
    
    get_cart_from_ic(int_coords, qo, NATOMS);
   
    for ( unsigned i = 1; i <= NATOMS; i++ ){ 
      x[i] = qo[(i-1)*3+1];
      y[i] = qo[(i-1)*3+2];
      z[i] = qo[(i-1)*3+3];

    }
    for ( unsigned i = 1; i <= NATOMS -1; i++ ) 
      for (unsigned j = i+1; j <= NATOMS; j++ ){
	    radii[i][j]= std::sqrt( std::pow(x[j] -x[i], 2) + std::pow(y[j] -y[i], 2) + std::pow(z[j] -z[i], 2) );
	    radii[j][i]= radii[i][j];
      }

    for (unsigned i =1; i < NATOMS-3 ;i++){
      costor[i] = std::cos(int_coords[3*i -1]);
    }
    split_ic_array(int_coords, dist_prev, bond_angle0, tor_angle0, NATOMS);

  // Call BLN.f90 routine

  calc_energybln(qo, energy, NATOMS, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, rk_r, rk_theta, costor);

  return energy;
}

 double get_energy_c( double cart_coords[3*NATOMS]){
   std::ofstream out("test_coords.txt");
  
    double costor[NATOMS];
    double bond_angle[NATOMS], tor_angle[NATOMS], dist_prev[NATOMS];

    double radii[NATOMS][NATOMS];
    double x[NATOMS], y[NATOMS], z[NATOMS];
    double energy;
    for (unsigned i = 0; i< 3*NATOMS;i++) out << cart_coords[i] <<" ";
    out.close();
    get_int_coords(cart_coords, dist_prev, bond_angle, tor_angle, radii, costor);
    double qo[3*NATOMS];
    double bond_angle0[NATOMS], tor_angle0[NATOMS];
    int i;
    for ( i = 2; i < NATOMS; i++ ) { bond_angle0[i-1] = bond_angle[i]; }
    for ( i = 3; i < NATOMS; i++ ) { tor_angle0[i-2] = tor_angle[i]; }
    
  // Call BLN.f90 routine
    
    calc_energybln(qo, energy, NATOMS, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, rk_r, rk_theta, costor);

  return energy;
}

void get_gradient(
  // Input - internal coord representation of the molecule
  double bond_angle[NATOMS], double tor_angle[NATOMS],
  double radii[NATOMS][NATOMS], double costor[NATOMS],
  double xr[NATOMS][NATOMS], double yr[NATOMS][NATOMS], double zr[NATOMS][NATOMS],
  double x_prod[NATOMS],
  double dot_prod[3][NATOMS],
  double dfac[NATOMS], double sinbond[NATOMS],
  // Input - Energy parameter arrays
  double ljrep_bln[NATOMS][NATOMS], double ljatt_bln[NATOMS][NATOMS],
  double a_bln[NATOMS], double b_bln[NATOMS], double c_bln[NATOMS], double d_bln[NATOMS],
  double rk_r, double rk_theta,
  // Output 
  double fq[3*NATOMS])
{
  //std::cout << "--> Getting energy gradient\n";
  // These parameters are just cruft in the Fortran subroutine
  const int n = NATOMS;
  double qo[3*n];
  double x[n], y[n], z[n];
  // Adjust bond_ and tor_angle arrays to start at 1 (fortran 2) for BLN energy routine
  double bond_angle0[n], tor_angle0[n];
  int i;
  for ( i = 2; i < NATOMS; i++ ) { bond_angle0[i-1] = bond_angle[i]; }
  for ( i = 3; i < NATOMS; i++ ) { tor_angle0[i-2] = tor_angle[i]; }
  // Call BLN.f90 routine
  calc_gradientbln(qo, fq, n, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, rk_r, rk_theta, costor, dfac, sinbond);

  //print_vec(fq,"grad", NATOMS);
}


  void get_gradient_c(double q[3*NATOMS],
		      double fq[3*NATOMS])
{
  //std::cout << "--> Getting energy gradient\n";
  // These parameters are just cruft in the Fortran subroutine

  
  double costor[NATOMS];
  double bond_angle[NATOMS], tor_angle[NATOMS], dist_prev[NATOMS];
    
  double radii[NATOMS][NATOMS];
  double x[NATOMS], y[NATOMS], z[NATOMS];
  double qo[3*NATOMS];

  get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

  double bond_angle0[NATOMS], tor_angle0[NATOMS];
  int i;
  for ( i = 2; i < NATOMS; i++ ) { bond_angle0[i-1] = bond_angle[i]; }
  for ( i = 3; i < NATOMS; i++ ) { tor_angle0[i-2] = tor_angle[i]; }

  // Call BLN.f90 routine
  calc_gradientbln(qo, fq, NATOMS, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle0, tor_angle0, radii, NATOMS, rk_r, rk_theta, costor, dfac, sinbond);

//  print_vec(fq,"grad",NATOMS);
}
 

int main()
{

  const int n = NATOMS;

 #ifdef DEBUG
  print_param_arrays(beadletter, a_bln, b_bln, c_bln, d_bln);
  print_vec2(ljrep_bln, "ljrep_bln", n);
  print_vec2(ljatt_bln, "ljatt_bln", n);
  #endif

  // Chain conformation variables
  double q[3*n], dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  double x[n], y[n], z[n];
  double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  double x_prod[n];
  double dist_prev[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  double dfac[n];

  // Assign straight chain coordinates
  double myga_ic[3*n];
  get_straightbln(n, myga_ic, q);
  split_ic_array(myga_ic, dist_prev, bond_angle, tor_angle, n);
  print_int_coords(dist_prev, bond_angle, tor_angle, 5);
  print_vec(myga_ic, "myga_ic", 15);
  //print_coords(q, 3*n);

  // Assign random chain coordinates-- ic and cartesian
  //get_randombln(n, myga_ic, dist_prev, bond_angle, tor_angle, q);
  get_randombln(n, myga_ic, q);

  // Convert myga_ic to separate arrays for each int coord type
  split_ic_array(myga_ic, dist_prev, bond_angle, tor_angle, n);
  #ifdef TESTING
    // Visually verify that split was done correctly
    for ( int i=0; i<n; i++ ){
      printf( "%4d %8.5f %8.5f %8.5f : %8.5f %8.5f %8.5f\n",
        myga_ic[3*i+0], myga_ic[3*i+1], myga_ic[3*i+2], dist_prev[i], bond_angle[i], tor_angle[i]);
    }
    //return(0); //OK on 04 Feb 2014
  #endif
  print_coords(q, 3*n);

  // Write a pdb file
  print_pdb(q); // PDB test0

  #ifdef TESTING
  // Cartesian and ic should be recovered after cycling from existing q, myga_ic
  // Convert q to new ic
  std::cout << "\nget_int_coords\n";
  get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);
  print_int_coords(dist_prev, bond_angle, tor_angle);

  // Combine new ic to single array
  double myga_ic_test[3*n];
  combine_ic_arrays(dist_prev, bond_angle, tor_angle, myga_ic_test, n);
  print_int_coords(dist_prev, bond_angle, tor_angle, 5);
  print_vec(myga_ic_test, "myga_ic_test");
  //return(0);

  // Do the new ic match the old?
  //show_equalv(myga_ic_test, myga_ic, "myga_ic", 15);
  ////test_equalv(myga_ic_test, myga_ic, "myga_ic", 15);
  test_equalv(myga_ic_test, myga_ic, "myga_ic");
  std::cout << "Internal coords recovered after conversion\n";

  // Do the new cartesians match the old?
  double qtest[3*n];
  get_cart_from_ic(myga_ic_test, qtest, n);
  //show_equalv(qtest, q, "q", 15);
  ////test_equalv(qtest, q, "q", 15);
  test_equalv(qtest, q, "q");
  std::cout << "Cartesian coords recovered after conversion\n";
  return(0);

  // (Write a pdb file to verify visually)
  print_pdb(qtest); // PDB test1
  #endif

  double rk_r = 231.2, rk_theta = 20.0;
  double energy;
  double relative_diff;

  #ifdef TESTING
    // TEST 1 - A NON-MINIMUM-ENERGY CONFIGURATION
    // Assign chain coordinates from file
    read_coords("testdata/BLN69_start_coords_compare.xyz_only", q);

    // Convert cartesian to internal coords; input var is q; others are output vars
    get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);
    
    #ifdef DEBUG
    print_vec2(radii, "radii", n);
    print_int_coords(dist_prev, bond_angle, tor_angle);
    print_coords(q);
    #endif
    
    // Calculate energy
    // note the distance between consecutive particles (dist_pres) are found in radii
    get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    std::cout << "Energy is " << energy << "\n";

    relative_diff = (energy - TEST_ENERGY) / TEST_ENERGY;
    test_equal(relative_diff, 0.0, "Test 1 relative difference", TEST_CRITERION);
    std::cout << "Passes with relative difference < " << TEST_CRITERION << "\n";
  #endif

  #ifdef TESTING
    // TEST 2 - A MINIMUM CONFIGURATION WITH COORDS TRUNCATED AT LOWER PRECISION
    // Assign chain coordinates from file
    read_coords("testdata/BLN69_gmin_lowest.xyz_only", q);

    // Convert cartesian to internal coords
    get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    #ifdef DEBUG
    print_vec2(radii, "radii", n);
    print_int_coords(dist_prev, bond_angle, tor_angle);
    print_coords(q);
    #endif

    // Calculate energy
    get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    std::cout << "Energy is " << energy << "\n";

    relative_diff = (energy - TEST_ENERGY2) / TEST_ENERGY2;
    test_equal(relative_diff, 0.0, "Test 2 relative difference", TEST_CRITERION2);
    std::cout << "Passes with relative difference < " << TEST_CRITERION2 << "\n";
  #endif

}
};

typedef T_BLN_toolbox<> BLN_toolbox;

#endif
