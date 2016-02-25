// CH Robert Jan 2014
// Various routines to adapt the Fortran BLN model from GMIN to C++
// A bit naive perhaps but it's my first C++/C program!

//#define DEBUG
#define TESTING

#include <iostream>
#include <fstream>
#ifdef TESTING
  #include <assert.h>
#endif
#include "cfortran.h"
#include "BLN.h"

#ifdef TESTING
const int NATOMS = 69;
const double TEST_ENERGY = 26014804.993100908;
const double TEST_ENERGY_CRITERIA = 1.0e-10;
#else
const int NATOMS = 46;
#endif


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
 
void print_coords(double q[], int n = NATOMS)
{
  std::cout << "\n" << "Cartesian coords\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << q[3*i+0] << " " << q[3*i+1] << " " << q[3*i+2] << "\n";
  }
}   

void print_int_coords(double bond_angle[], double tor_angle[], double dot_prod[][NATOMS], int n = NATOMS)
{
  std::cout << "\n" << "Internal coords bond_angle, tor_angle, dot_prod\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << i << " : " << bond_angle[i] << " " << tor_angle[i] << " : ";
    std::cout << " : " << dot_prod[0][i] << " ";
    std::cout << " : " << dot_prod[1][i] << " ";
    std::cout << " : " << dot_prod[2][i] << "\n";
  }
}

void print_int_coords_norev(double bond_angle[], double tor_angle[], double dot_prod[][3], int n = NATOMS)
{
  std::cout << "\n" << "Internal coords bond_angle, tor_angle, dot_prod [rev]\n";
  for ( int i = 0; i < n; i++ ) {
    std::cout << i << " : " << bond_angle[i] << " " << tor_angle[i] << " : ";
    std::cout << " : " << dot_prod[i][0] << " ";
    std::cout << " : " << dot_prod[i][1] << " ";
    std::cout << " : " << dot_prod[i][2] << "\n";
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

void get_coords_extended(double q[], int n = NATOMS)
{
  // Fills q with coords for the BLN chain extended in direction (1,1,1)
  std::cout << "--> Getting extended chain coords\n";
  const double dl = 0.5773503;
  for ( int i = 0; i < n; i++ ) {
    q[3*i+0] = dl * i; 
    q[3*i+1] = dl * i;
    q[3*i+2] = dl * i; 
  }
}

void get_randombln(
  // Input
  // Output - internal coord representation of the molecule
  int n,
  double myga_ic[3*NATOMS], double dist_prev[3*NATOMS],
  double bond_angle[NATOMS], double tor_angle[NATOMS],
  double qo[3*NATOMS])
{
  std::cout << "--> Getting random BLN chain\n";
  // Call BLN.f90 routine
  myga_bln_random(n, myga_ic, dist_prev, bond_angle, tor_angle, qo);
}

void read_coords(char* filename, double q[])
{
  // For max simplicity the file contains only the correct number of doubles separated by white space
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
  // Input molecule definition
  char beadletter[NATOMS+1], char blnsstruct[NATOMS+1],
  // Output parameter arrays for use in energy calculations
  double ljrep_bln[NATOMS][NATOMS], double ljatt_bln[NATOMS][NATOMS],
  double a_bln[NATOMS], double b_bln[NATOMS], double c_bln[NATOMS], double d_bln[NATOMS])
{
  std::cout << "--> Getting parameter arrays\n";

  // Force-field params
  double ff[18] {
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
  // Input : cartesian coords
  // a_bln, b_bln, ... are used here only for calculating dfac, used (only) in the gradient calc 
  double q[3*NATOMS],
  double a_bln[NATOMS], double b_bln[NATOMS], double c_bln[NATOMS], double d_bln[NATOMS],
  // Output internal coordinate arrays
  // Note: I assume storage order is reversed from Fortran dot_prod(N,3) to C dot_prod[3][N] but can test
  double dfac[NATOMS],
  double x[NATOMS], double y[NATOMS], double z[NATOMS],
  double xr[NATOMS][NATOMS], double yr[NATOMS][NATOMS], double zr[NATOMS][NATOMS],
  //double dot_prod[NATOMS][3],
  double dot_prod[3][NATOMS],
  double x_prod[NATOMS],
  double bond_angle[NATOMS], double tor_angle[NATOMS],
  double radii[NATOMS][NATOMS], double costor[NATOMS], double sinbond[NATOMS])
{
  std::cout << "--> Getting internal coords from cartesian coords\n";
  // Call BLN.f90 routine
  calc_int_coordsbln(q, NATOMS, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, NATOMS, costor, sinbond, a_bln, b_bln, c_bln, d_bln, dfac);
}

void get_energy(
  // Input - internal coord representation of the molecule
  double bond_angle[NATOMS], double tor_angle[NATOMS],
  double radii[NATOMS][NATOMS], double costor[NATOMS],
  // Input - Energy parameter arrays
  double ljrep_bln[NATOMS][NATOMS], double ljatt_bln[NATOMS][NATOMS],
  double a_bln[NATOMS], double b_bln[NATOMS], double c_bln[NATOMS], double d_bln[NATOMS],
  double rk_r, double rk_theta,
  // Output 
  double& energy)
{
  std::cout << "--> Getting energy\n";
  // These parameters are just cruft in the Fortran subroutine
  const int n = NATOMS;
  double qo[3*n], dot_prod[3][n];
  double x[n], y[n], z[n];
  double xr[n][n], yr[n][n], zr[n][n];
  double x_prod[n];
  // Call BLN.f90 routine
  calc_energybln(qo, energy, NATOMS, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, NATOMS, rk_r, rk_theta, costor);
}


int main()
{

  const int n = NATOMS;

  // Set up the molecule and forcefield
  double ljrep_bln[n][n], ljatt_bln[n][n];
  double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  char beadletter[n+1], blnsstruct[n+1];

  //strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  //strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTE", n+1);
  strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);
  get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

  #ifdef DEBUG
  print_param_arrays(beadletter, a_bln, b_bln, c_bln, d_bln);
  print_vec2(ljrep_bln, "ljrep_bln", n);
  print_vec2(ljatt_bln, "ljatt_bln", n);
  #endif

  // Chain conformation variables
  double q[3*n], dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  double x[n], y[n], z[n];
  double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  double x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  double dfac[n];

  // Assign extended chain coordinates
  get_coords_extended(q);

  // Assign random chain coordinates
  double myga_ic[3*n], dist_prev[n];
  get_randombln(n, myga_ic, dist_prev, bond_angle, tor_angle, q);
  //print_vec(bond_angle, "bond_angle");
  //print_vec(tor_angle, "tor_angle");
  //print_vec(dist_prev, "dist_prev");
  //print_vec(myga_ic, "myga_ic", 3*n);

  #ifdef TESTING
  // Assign chain coordinates from file
  read_coords("testdata/BLN69_start_coords_compare.xyz_only", q);
  #endif

  // Convert cartesian to internal coords
  get_int_coords(q, a_bln, b_bln, c_bln, d_bln, dfac, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, costor, sinbond);

  #ifdef DEBUG
  print_vec2(radii, "radii", n);
  print_int_coords(bond_angle, tor_angle, dot_prod);
  print_coords(q);
  #endif


  // Calculate energy
  double rk_r = 231.2, rk_theta = 20.0;
  double energy;

  get_energy(bond_angle, tor_angle, radii, costor, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, rk_r, rk_theta, energy);
  std::cout << "Energy is " << energy << "\n";

  #ifdef TESTING
  double relative_diff = (energy - TEST_ENERGY) / TEST_ENERGY;
  std::cout << "Relative difference is " << relative_diff << "\n";
  assert (relative_diff < TEST_ENERGY_CRITERIA);
  std::cout << "Energy test passes with relative difference < " << TEST_ENERGY_CRITERIA << "\n";
  #endif

}
