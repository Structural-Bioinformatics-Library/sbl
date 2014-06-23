// CH Robert Jan 2014
// CFortran prototypes and defines for GMIN BLN.F routines (after processing to BLN0.f90)


//subroutine param_arraybln(ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,beadletter,blnsstruct,   &
//    ljrepbb, ljattbb, ljrepll, ljattll, ljrepnn, ljattnn,   &
//    habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln, n)
//  ! {{{
//  ! Declarations {{{
//  !      USE COMMONS, ONLY : GOTYPE,GOFACTOR
//  implicit none
//  integer n
//  integer ntype(n), j1, i, j, icount
//  double precision ljrep_bln(n,n), ljatt_bln(n,n), a_bln(n), b_bln(n), c_bln(n), d_bln(n),   &
//    ljrepbb, ljattbb, ljrepll, ljattll, ljrepnn, ljattnn,   &
//    habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln
//  character*1 beadletter(n), blnsstruct(n)

PROTOCCALLSFSUB27(PARAM_ARRAYBLN,param_arraybln, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, STRING, STRING, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, INT)

#define PARAM_ARRAYBLN(ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, beadletter, blnsstruct, ljrepbb, ljattbb, ljrepll, ljattll,  ljrepnn, ljattnn, habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln, n)   CCALLSFSUB27(PARAM_ARRAYBLN, param_arraybln, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, STRING, STRING, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, INT, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, beadletter, blnsstruct, ljrepbb, ljattbb, ljrepll, ljattll,  ljrepnn, ljattnn, habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln, n)


//subroutine calc_int_coordsbln(qo, n, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms,   &
//    costor, sinbond, a_bln, b_bln, c_bln, d_bln, dfac)
//  ! {{{
//  ! Declarations {{{
//  implicit none
//  integer i, n, j, natoms
//  double precision cos_phi, cos_theta, dummy, dummy2
//  double precision qo(3*natoms)
//  double precision :: twopi
//  parameter(twopi=6.283185307179586477d0)
//  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms), dfac(natoms),   &
//    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3), costor(natoms), d_bln(natoms),   &
//    a_bln(natoms), b_bln(natoms), x_prod(natoms), bond_angle(natoms), tor_angle(natoms),   &
//    radii(natoms,natoms), sinbond(natoms), c_bln(natoms)

PROTOCCALLSFSUB21(CALC_INT_COORDSBLN, calc_int_coordsbln, DOUBLEV, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV)

#define calc_int_coordsbln(qo, n, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, costor, sinbond, a_bln, b_bln, c_bln, d_bln, dfac) CCALLSFSUB21(CALC_INT_COORDSBLN, calc_int_coordsbln, DOUBLEV, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, qo, n, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, costor, sinbond, a_bln, b_bln, c_bln, d_bln, dfac)


//subroutine calc_energybln(qo,energy,n,ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,x,y,z,xr,yr,zr,dot_prod,x_prod,   &
//    bond_angle,tor_angle,radii,natoms,rk_r,rk_theta,costor)
//  ! {{{
//  implicit none
//  integer natoms, n, i, j
//  double precision :: theta_0, pi4
//  parameter(theta_0 = 1.8326d0, pi4=0.7853981633974483096d0)   ! 1.8326 radians is 105 degrees
//  double precision qo(3*natoms), energy
//  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms),   &
//    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3), costor(natoms),   &
//    x_prod(natoms), bond_angle(natoms), tor_angle(natoms), radii(natoms,natoms)
//  double precision rk_r, rk_theta, e_nbond, e_bond, e_bangle, e_tangle, rad6
//  double precision ljrep_bln(natoms,natoms),ljatt_bln(natoms,natoms),c_bln(natoms),a_bln(natoms),b_bln(natoms),d_bln(natoms)

PROTOCCALLSFSUB24(CALC_ENERGYBLN, calc_energybln, DOUBLEV, PDOUBLE, INT, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLE, DOUBLE, DOUBLEV)

#define calc_energybln(qo, energy, n, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, rk_r, rk_theta, costor) CCALLSFSUB24(CALC_ENERGYBLN, calc_energybln, DOUBLEV, PDOUBLE, INT, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLE, DOUBLE, DOUBLEV, qo, energy, n, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, rk_r, rk_theta, costor)

//subroutine calc_gradientbln(qo,fq,n,ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,   &
//    x,y,z,xr,yr,zr,dot_prod,x_prod,   &
//    bond_angle,tor_angle,radii,natoms,rk_r,rk_theta,costor,dfac,sinbond)
//  ! {{{
//  ! Declarations {{{
//  !      USE COMMONS,ONLY : MYUNIT
//  implicit none
//  integer natoms, n, i, j
//  double precision :: theta_0
//  parameter(theta_0 = 1.8326d0)
//  double precision qo(3*natoms),fq(3*natoms),fx(natoms),fy(natoms), fz(natoms), dfac(natoms), sinbond(natoms)
//  double precision fnb_x(natoms),fnb_y(natoms),fnb_z(natoms), fb_x(natoms),fb_y(natoms)
//  double precision fb_z(natoms),fba_x(natoms),fba_y(natoms),fba_z(natoms), costor(natoms)
//  double precision fta_x(natoms),fta_y(natoms),fta_z(natoms), a3, coef, coef1, coef2, coef3, a4
//  double precision rk_r, rk_theta, rad7, rad14, df, fxx, fzz, fyy, rvar, den, rnum, den1, a1, a2, den2
//  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms),   &
//    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3),   &
//    x_prod(natoms), bond_angle(natoms), tor_angle(natoms), radii(natoms,natoms)
//  double precision ljrep_bln(natoms,natoms), ljatt_bln(natoms,natoms),c_bln(natoms),a_bln(natoms),b_bln(natoms),d_bln(natoms)

PROTOCCALLSFSUB26(CALC_GRADIENTBLN, calc_gradientbln, DOUBLEV, DOUBLEV, INT, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLE, DOUBLE, DOUBLEV, DOUBLEV, DOUBLEV)

#define calc_gradientbln(qo, fq, n, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, rk_r, rk_theta, costor, dfac, sinbond) CCALLSFSUB26(CALC_GRADIENTBLN, calc_gradientbln, DOUBLEV, DOUBLEV, INT, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEVV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEVV, INT, DOUBLE, DOUBLE, DOUBLEV, DOUBLEV, DOUBLEV, qo, fq, n, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, x, y, z, xr, yr, zr, dot_prod, x_prod, bond_angle, tor_angle, radii, natoms, rk_r, rk_theta, costor, dfac, sinbond)
 
// Seed the fortran random number generator used in GMIN, in dprand.f
// SUBROUTINE SDPRND (ISEED)
// INTEGER ISEED

//PROTOCCALLSFSUB1(SDPRND, seed_dprand, INT)
//#define seed_dprand(iseed) CCALLSFSUB1(SDPRND, seed_dprand, INT, iseed)
PROTOCCALLSFSUB1(SDPRND, sdprnd, INT)
#define sdprnd(iseed) CCALLSFSUB1(SDPRND, sdprnd, INT, iseed)

//! Generate a random BLN protein structure
//SUBROUTINE MYGA_BLN_RANDOM(natoms, myga_ic, dist_prev, bond_angle, tor_angle, qo)
//   IMPLICIT NONE
//
//   INTEGER, INTENT(IN) :: natoms
//   DOUBLE PRECISION, INTENT(OUT) :: myga_ic(3*natoms)
//   DOUBLE PRECISION, INTENT(OUT) :: dist_prev(natoms), bond_angle(natoms)
//   DOUBLE PRECISION, INTENT(OUT) :: tor_angle(natoms)
//   DOUBLE PRECISION, INTENT(OUT) :: qo(3*natoms)

PROTOCCALLSFSUB6(MYGA_BLN_RANDOM, myga_bln_random, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV)

#define myga_bln_random(natoms, myga_ic, dist_prev, bond_angle, tor_angle, qo) CCALLSFSUB6(MYGA_BLN_RANDOM, myga_bln_random, INT, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, DOUBLEV, natoms, myga_ic, dist_prev, bond_angle, tor_angle, qo)


//!Convert from internal coordinates to cartesian coordinates
//!
//SUBROUTINE IC2CART(natoms, myga_ic, qo)
//   !USE MYGA_PARAMS
//   !USE MYGA_POPULATION
//   IMPLICIT NONE
//
//   INTEGER, INTENT(IN) :: natoms
//   DOUBLE PRECISION, INTENT(IN) :: myga_ic(3*natoms)
//   DOUBLE PRECISION, INTENT(OUT) :: qo(3*natoms)

PROTOCCALLSFSUB3(IC2CART, ic2cart, INT, DOUBLEV, DOUBLEV)

#define ic2cart(natoms, myga_ic, qo) CCALLSFSUB3(IC2CART, ic2cart, INT, DOUBLEV, DOUBLEV, natoms, myga_ic, qo)


//!Cross product
//!a=bXc
//!
//SUBROUTINE CROSSPROD3(A,B,C)
//   IMPLICIT NONE
//   DOUBLE PRECISION, INTENT(OUT):: A(3)
//   DOUBLE PRECISION, INTENT(IN)::B(3),C(3)
//   A(1)=B(2)*C(3)-B(3)*C(2)
//   A(2)=B(3)*C(1)-B(1)*C(3)
//   A(3)=B(1)*C(2)-B(2)*C(1)
//   RETURN
//END

PROTOCCALLSFSUB3(CROSSPROD3, crossprod3, PDOUBLE, DOUBLE, DOUBLE)

#define crossprod3(a, b, c) CCALLSFSUB3(CROSSPROD3, crossprod3, PDOUBLE, DOUBLE, DOUBLE, a, b, c)

