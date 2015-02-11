!f90
!   GPL License Info {{{
!   GMIN: A program for finding global minima
!   Copyright (C) 1999-2006 David J. Wales
!   This file is part of GMIN.
!
!   GMIN is free software; you can redistribute it and/or modify
!   it under the terms of the GNU General Public License as published by
!   the Free Software Foundation; either version 2 of the License, or
!   (at your option) any later version.
!
!   GMIN is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!   GNU General Public License for more details.
!
!   You should have received a copy of the GNU General Public License
!   along with this program; if not, write to the Free Software
!   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
!
! }}}
!> Calculate the energy and gradient
!> for a given configuration of a BLN polymer chain.
!      SUBROUTINE BLN(QO,GRAD,ENERGY,GRADT)
!C{{{
!      USE COMMONS
!      IMPLICIT NONE
!      DOUBLE PRECISION QO(3*NATOMS), GRAD(3*NATOMS)
!      LOGICAL GRADT
!      INTEGER N
!      DOUBLE PRECISION X(NATOMS), Y(NATOMS), Z(NATOMS), XR(NATOMS,NATOMS), YR(NATOMS,NATOMS),
!     &                 ZR(NATOMS,NATOMS), DOT_PROD(NATOMS,3),
!     &                 X_PROD(NATOMS), BOND_ANGLE(NATOMS), TOR_ANGLE(NATOMS), RADII(NATOMS,NATOMS),
!     &                 ENERGY, COSTOR(NATOMS), DFAC(NATOMS), SINBOND(NATOMS)
!
!      N=NATOMS
!!
!! Without these initialisations the NAG compiler fills in random numbers for
!! unassigned elements with optimisation turned on.
!!
!      BOND_ANGLE(1:NATOMS)=0.0D0
!      TOR_ANGLE(1:NATOMS)=0.0D0
!      COSTOR(1:NATOMS)=0.0D0
!      DFAC(1:NATOMS)=0.0D0
!      SINBOND(1:NATOMS)=0.0D0
!      DOT_PROD(1:NATOMS,1:3)=0.0D0
!      X_PROD(1:NATOMS)=0.0D0
!      RADII(1:NATOMS,1:NATOMS)=0.0D0
!      XR(1:NATOMS,1:NATOMS)=0.0D0
!      YR(1:NATOMS,1:NATOMS)=0.0D0
!      ZR(1:NATOMS,1:NATOMS)=0.0D0
!
!      CALL CALC_INT_COORDSBLN(QO,N,X,Y,Z,XR,YR,ZR,DOT_PROD,X_PROD,BOND_ANGLE,TOR_ANGLE,RADII,NATOMS,COSTOR,
!     &                        SINBOND,A_BLN,B_BLN,C_BLN,D_BLN,DFAC)
!      CALL CALC_ENERGYBLN(QO,ENERGY,N,LJREP_BLN,LJATT_BLN,A_BLN,B_BLN,C_BLN,D_BLN,X,Y,Z,XR,YR,ZR,DOT_PROD,
!     &                    X_PROD,BOND_ANGLE,TOR_ANGLE,RADII,NATOMS,RK_R,RK_THETA,COSTOR)
!      IF (.NOT.GRADT) RETURN
!
!      CALL CALC_GRADIENTBLN(QO,GRAD,N,LJREP_BLN,LJATT_BLN,A_BLN,B_BLN,C_BLN,D_BLN,X,Y,Z,XR,YR,ZR,DOT_PROD,
!     &                      X_PROD,BOND_ANGLE,TOR_ANGLE,RADII,NATOMS,RK_R,RK_THETA,COSTOR,DFAC,SINBOND)
!
!      RETURN
!      END
!C }}}
!
!> Calculate the internal coordinates
!
subroutine calc_int_coordsbln(qo,n,x,y,z,xr,yr,zr,dot_prod,x_prod,bond_angle,tor_angle,radii,natoms,   &
    costor,sinbond,a_bln,b_bln,c_bln,d_bln,dfac)
  ! {{{
  ! Declarations {{{
  implicit none
  integer i, n, j, natoms
  double precision cos_phi, cos_theta, dummy, dummy2
  double precision qo(3*natoms)
  double precision :: twopi
  parameter(twopi=6.283185307179586477d0)
  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms), dfac(natoms),   &
    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3), costor(natoms), d_bln(natoms),   &
    a_bln(natoms), b_bln(natoms), x_prod(natoms), bond_angle(natoms), tor_angle(natoms),   &
    radii(natoms,natoms), sinbond(natoms), c_bln(natoms)
  ! }}}
  do i = 1, n
    j = (i-1)*3
    x(i) = qo((i-1)*3+1)
    y(i) = qo((i-1)*3+2)
    z(i) = qo((i-1)*3+3)
  enddo
  !
  ! Inter-particle distances {{{
  !
  do i = 1, n-1
    do j = i+1, n
      !        do j = 1, n
      xr(i,j) = x(j) - x(i)
      yr(i,j) = y(j) - y(i)
      zr(i,j) = z(j) - z(i)
      radii(i,j) = sqrt(xr(i,j)*xr(i,j) + yr(i,j)*yr(i,j) + zr(i,j)*zr(i,j))
      radii(j,i) = radii(i,j)
    enddo
  enddo
  ! }}}
  !
  ! Dot products between bond vectors {{{
  !
  do i = 1, n-3
    dot_prod(i,1) = xr(i,i+1)*xr(i,i+1) + yr(i,i+1)*yr(i,i+1) + zr(i,i+1)*zr(i,i+1)
    dot_prod(i,2) = xr(i,i+1)*xr(i+1,i+2)+yr(i,i+1)*yr(i+1,i+2)+ zr(i,i+1)*zr(i+1,i+2)
    dot_prod(i,3) = xr(i,i+1)*xr(i+2,i+3)+yr(i,i+1)*yr(i+2,i+3)+ zr(i,i+1)*zr(i+2,i+3)
  enddo
  !     i = n-2
  dot_prod(n-2,1) = xr(n-2,n-2+1)*xr(n-2,n-2+1) + yr(n-2,n-2+1)*yr(n-2,n-2+1) + zr(n-2,n-2+1)*zr(n-2,n-2+1)
  dot_prod(n-2,2) = xr(n-2,n-2+1)*xr(n-2+1,n-2+2)+yr(n-2,n-2+1)*yr(n-2+1,n-2+2)+ zr(n-2,n-2+1)*zr(n-2+1,n-2+2)
  !     i = n-1
  dot_prod(n-1,1) = xr(n-1,n-1+1)*xr(n-1,n-1+1) + yr(n-1,n-1+1)*yr(n-1,n-1+1) + zr(n-1,n-1+1)*zr(n-1,n-1+1)
  ! }}}
  ! Cross-products between adjacent bond vectors {{{
  do i = 1, n-2
    x_prod(i) = dot_prod(i,1)*dot_prod(i+1,1) - dot_prod(i,2)*dot_prod(i,2)
  enddo
  ! }}}
  ! Bond angles {{{
  do i = 1, n-2
    cos_theta=-dot_prod(i,2)/(sqrt(dot_prod(i,1)*dot_prod(i+1,1)))
    bond_angle(i+1) = dacos(cos_theta)
    sinbond(i+1)=sin(bond_angle(i+1))*sqrt(dot_prod(i,1)*dot_prod(i+1,1))
  enddo
  ! }}}
  ! Torsional angles {{{
  do i = 1, n-3
    cos_phi = (dot_prod(i,2)*dot_prod(i+1,2) - dot_prod(i,3)*dot_prod(i+1,1))/sqrt(x_prod(i)*x_prod(i+1))
    if (abs(cos_phi).gt.1.0d0) cos_phi=sign(1.0d0,cos_phi)
    tor_angle(i+1) = dacos(cos_phi)
    ! }}}
    !
    ! tor_angle is returned in the range 0 to Pi.
    ! dummy should take the opposite sign from the dihedral angle. Negative
    ! values of the dihedral should be subtracted from 2*pi.
    ! This is only necessary when the potential contains cos(phi+pi/4) terms because
    ! the gradient is discontinuous when phi goes through pi for such terms if phi
    ! is restricted to 0 < phi < pi.
    ! {{{
    !        dummy=xr(i+2,i+3)*(yr(i+1,i)*zr(i+1,i+2)-yr(i+1,i+2)*zr(i+1,i))+
    !    &         yr(i+2,i+3)*(xr(i+1,i+2)*zr(i+1,i)-xr(i+1,i)*zr(i+1,i+2))+
    !    &         zr(i+2,i+3)*(xr(i+1,i)*yr(i+1,i+2)-xr(i+1,i+2)*yr(i+1,i))
    dummy=xr(i+2,i+3)*(-yr(i,i+1)*zr(i+1,i+2)+yr(i+1,i+2)*zr(i,i+1))+   &
      yr(i+2,i+3)*(-xr(i+1,i+2)*zr(i,i+1)+xr(i,i+1)*zr(i+1,i+2))+   &
      zr(i+2,i+3)*(-xr(i,i+1)*yr(i+1,i+2)+xr(i+1,i+2)*yr(i,i+1))
    if (dummy.gt.0.0d0) tor_angle(i+1)=twopi-tor_angle(i+1)
    costor(i+1)=cos(tor_angle(i+1))
    ! }}}
    !  This is an ugly hack to prevent division by zero. There will be a loss of precision
    !  if a dihedral is 0, PI, 2*PI, if D_BLN is non-zero.
    ! {{{
    if (tan(tor_angle(i+1)).eq.0.0d0) then
!      print '(A,I8,A,G20.10)','WARNING in BLN, dihedral angle ',i+1,' is ',tor_angle(i+1)
      tor_angle(i+1)=tor_angle(i+1)+1.0d-10
!      print '(A,G20.10)','WARNING in BLN, TAN perturbed angle=',tor_angle(i+1)
    endif
    dummy2=tan(tor_angle(i+1))
    dfac(i+1)=(a_bln(i+1)+d_bln(i+1)*( 1.0d0+1.0d0/dummy2 )   &
      *0.7071067811865475244d0-b_bln(i+1)+c_bln(i+1)*(12.0   &
      *costor(i+1)**2-3.0))/sqrt(x_prod(i+1)*x_prod(i))
  ! }}}
  enddo
  return
end
! }}}
!> Calculate the energy
subroutine calc_energybln(qo,energy,n,ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,x,y,z,xr,yr,zr,dot_prod,x_prod,   &
    bond_angle,tor_angle,radii,natoms,rk_r,rk_theta,costor)
  ! {{{
  implicit none
  integer natoms, n, i, j
  double precision :: theta_0, pi4
  parameter(theta_0 = 1.8326d0, pi4=0.7853981633974483096d0)   ! 1.8326 radians is 105 degrees
  double precision qo(3*natoms), energy
  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms),   &
    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3), costor(natoms),   &
    x_prod(natoms), bond_angle(natoms), tor_angle(natoms), radii(natoms,natoms)
  double precision rk_r, rk_theta, e_nbond, e_bond, e_bangle, e_tangle, rad6
  double precision ljrep_bln(natoms,natoms),ljatt_bln(natoms,natoms),c_bln(natoms),a_bln(natoms),b_bln(natoms),d_bln(natoms)
  e_nbond=0.0d0
  e_bond=0.0d0
  e_bangle=0.0d0
  e_tangle=0.0d0
  do i = 1, n-2
    do j = i+2, n
      rad6 = radii(i,j)**6
      e_nbond = e_nbond + (ljrep_bln(i,j)/rad6 + ljatt_bln(i,j))/rad6
    enddo
  enddo
  e_nbond=e_nbond*4.0d0
  do i = 1, n-1
    e_bond = e_bond + (radii(i,i+1)-1.0d0)**2
  enddo
  e_bond=e_bond*rk_r/2.0d0
  do i = 2, n-1
    e_bangle = e_bangle + (bond_angle(i)-theta_0)**2
  enddo
  e_bangle=e_bangle*rk_theta/2.0d0
  do i = 2, n-2
    e_tangle = e_tangle + a_bln(i)*(1.0d0 + costor(i)) + c_bln(i)*(1.0 + cos(3.0*tor_angle(i)))   &
      + b_bln(i)*(1.0d0 - costor(i)) + d_bln(i)*(1.0 + cos(tor_angle(i)+pi4))
  enddo
  energy = e_nbond + e_bond + e_bangle + e_tangle
  !     write(*,'(A,4F20.10)') 'nbond,bond,bangle,tangle=',e_nbond,e_bond,e_bangle,e_tangle
  return
end
! }}}
!
!> Calculate the gradients
!
subroutine calc_gradientbln(qo,fq,n,ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,   &
    x,y,z,xr,yr,zr,dot_prod,x_prod,   &
    bond_angle,tor_angle,radii,natoms,rk_r,rk_theta,costor,dfac,sinbond)
  ! {{{
  ! Declarations {{{
  !      USE COMMONS,ONLY : MYUNIT
  implicit none
  integer natoms, n, i, j
  double precision :: theta_0
  parameter(theta_0 = 1.8326d0)
  double precision qo(3*natoms),fq(3*natoms),fx(natoms),fy(natoms), fz(natoms), dfac(natoms), sinbond(natoms)
  double precision fnb_x(natoms),fnb_y(natoms),fnb_z(natoms), fb_x(natoms),fb_y(natoms)
  double precision fb_z(natoms),fba_x(natoms),fba_y(natoms),fba_z(natoms), costor(natoms)
  double precision fta_x(natoms),fta_y(natoms),fta_z(natoms), a3, coef, coef1, coef2, coef3, a4
  double precision rk_r, rk_theta, rad7, rad14, df, fxx, fzz, fyy, rvar, den, rnum, den1, a1, a2, den2
  double precision x(natoms), y(natoms), z(natoms), xr(natoms,natoms),   &
    yr(natoms,natoms), zr(natoms,natoms), dot_prod(natoms,3),   &
    x_prod(natoms), bond_angle(natoms), tor_angle(natoms), radii(natoms,natoms)
  double precision ljrep_bln(natoms,natoms), ljatt_bln(natoms,natoms),c_bln(natoms),a_bln(natoms),b_bln(natoms),d_bln(natoms)
  ! }}}
  !
  ! Gradients of potential
  ! {{{
  do i = 1,n
    fnb_x(i) = 0.0
    fnb_y(i) = 0.0
    fnb_z(i) = 0.0
    fb_x(i)  = 0.0
    fb_y(i)  = 0.0
    fb_z(i)  = 0.0
    fba_x(i) = 0.0
    fba_y(i) = 0.0
    fba_z(i) = 0.0
    fta_x(i) = 0.0
    fta_y(i) = 0.0
    fta_z(i) = 0.0
    fx(i)= 0.0
    fy(i)= 0.0
    fz(i)= 0.0
  enddo
  ! }}}
  ! ..... Non-bonded interaction forces .....
  ! {{{
  do i = 1, n-2
    do j = i+2, n
      rad7 = radii(i,j)*radii(i,j)*radii(i,j)*radii(i,j)*radii(i,j)*radii(i,j)*radii(i,j)
      rad14 = rad7*rad7
      df = -24.0*((2.0*ljrep_bln(i,j)/rad14) + (ljatt_bln(i,j)/(rad7*radii(i,j))))
      fxx = df*xr(i,j)
      fyy = df*yr(i,j)
      fzz = df*zr(i,j)
      fnb_x(i) = fxx + fnb_x(i)
      fnb_y(i) = fyy + fnb_y(i)
      fnb_z(i) = fzz + fnb_z(i)
      fnb_x(j) = -fxx + fnb_x(j)
      fnb_y(j) = -fyy + fnb_y(j)
      fnb_z(j) = -fzz + fnb_z(j)
    enddo
  enddo
  ! }}}
  ! ... Bond interaction forces ...
  ! {{{
  do i = 1, n-1
    rvar = 1.0d0/radii(i,i+1)
    df = rk_r*(1.0 - rvar)
    fxx = df*xr(i,i+1)
    fyy = df*yr(i,i+1)
    fzz = df*zr(i,i+1)
    fb_x(i) = fxx + fb_x(i)
    fb_y(i) = fyy + fb_y(i)
    fb_z(i) = fzz + fb_z(i)
    fb_x(i+1) = -fxx + fb_x(i+1)
    fb_y(i+1) = -fyy + fb_y(i+1)
    fb_z(i+1) = -fzz + fb_z(i+1)
  enddo
  ! }}}
  ! bond angle forces  particle 1
  ! particles 1,2,n-1, and n done outside of the loop
  ! {{{
  !     i = 1
  den = sinbond(1+1)
  rnum = rk_theta*(bond_angle(1+1) - theta_0)
  fba_x(1) = -rnum*((dot_prod(1,2)/dot_prod(1,1))*xr(1,1+1) - xr(1+1,1+2))/den
  fba_y(1) = -rnum*((dot_prod(1,2)/dot_prod(1,1))*yr(1,1+1) - yr(1+1,1+2))/den
  fba_z(1) = -rnum*((dot_prod(1,2)/dot_prod(1,1))*zr(1,1+1) - zr(1+1,1+2))/den
  ! }}}
  ! particle 2
  ! {{{
  !     i = 2
  den = sinbond(2)
  den1 = sinbond(3)
  a1 = -rk_theta*(bond_angle(2) - theta_0)*( (dot_prod(2-1,2)/   &
    dot_prod(2,1))*xr(2,2+1) - (dot_prod(2-1,2)/dot_prod(2-1,1))   &
    *xr(2-1,2) + xr(2,2+1) - xr(2-1,2))/den
  a2 = -rk_theta*(bond_angle(2+1) - theta_0)*((dot_prod(2,2)/dot_prod(2,1))*xr(2,2+1) - xr(2+1,2+2))/den1
  fba_x(2) = a1 + a2
  a1 = -rk_theta*(bond_angle(2) - theta_0)*( (dot_prod(2-1,2)/   &
    dot_prod(2,1))*yr(2,2+1) - (dot_prod(2-1,2)/dot_prod(2-1,1))   &
    *yr(2-1,2) + yr(2,2+1) - yr(2-1,2))/den
  a2 = -rk_theta*(bond_angle(2+1) - theta_0)*((dot_prod(2,2)/dot_prod(2,1))*yr(2,2+1) - yr(2+1,2+2))/den1
  fba_y(2) = a1 + a2
  a1 = -rk_theta*(bond_angle(2) - theta_0)*( (dot_prod(2-1,2)/   &
    dot_prod(2,1))*zr(2,2+1) - (dot_prod(2-1,2)/dot_prod(2-1,1))   &
    *zr(2-1,2) + zr(2,2+1) - zr(2-1,2))/den
  a2 = -rk_theta*(bond_angle(2+1) - theta_0)*((dot_prod(2,2)/dot_prod(2,1))*zr(2,2+1) - zr(2+1,2+2))/den1
  fba_z(2) = a1 + a2
  ! }}}
  ! particles 3 thru n-2
  ! {{{
  do i = 3, n-2
    den = sinbond(i)
    den1 = sinbond(i+1)
    den2 = sinbond(i-1)
    a1 = -rk_theta*(bond_angle(i) - theta_0)*( (dot_prod(i-1,2)/   &
      dot_prod(i,1))*xr(i,i+1) - (dot_prod(i-1,2)/dot_prod(i-1,1))   &
      *xr(i-1,i) + xr(i,i+1) - xr(i-1,i))/den
    a2 = -rk_theta*(bond_angle(i+1) - theta_0)*((dot_prod(i,2)/dot_prod(i,1))*xr(i,i+1) - xr(i+1,i+2))/den1
    a3 = rk_theta*(bond_angle(i-1) - theta_0)*((dot_prod(i-2,2)/dot_prod(i-1,1))*xr(i-1,i) - xr(i-2,i-1))/den2
    fba_x(i) = a1 + a2 + a3
    a1 = -rk_theta*(bond_angle(i) - theta_0)*( (dot_prod(i-1,2)/   &
      dot_prod(i,1))*yr(i,i+1) - (dot_prod(i-1,2)/dot_prod(i-1,1))   &
      *yr(i-1,i) + yr(i,i+1) - yr(i-1,i))/den
    a2 = -rk_theta*(bond_angle(i+1) - theta_0)*((dot_prod(i,2)/   &
      dot_prod(i,1))*yr(i,i+1) - yr(i+1,i+2))/den1
    a3 = rk_theta*(bond_angle(i-1) - theta_0)*((dot_prod(i-2,2)/   &
      dot_prod(i-1,1))*yr(i-1,i) - yr(i-2,i-1))/den2
    fba_y(i) = a1 + a2 + a3
    a1 = -rk_theta*(bond_angle(i) - theta_0)*( (dot_prod(i-1,2)/   &
      dot_prod(i,1))*zr(i,i+1) - (dot_prod(i-1,2)/dot_prod(i-1,1))   &
      *zr(i-1,i) + zr(i,i+1) - zr(i-1,i))/den
    a2 = -rk_theta*(bond_angle(i+1) - theta_0)*((dot_prod(i,2)/   &
      dot_prod(i,1))*zr(i,i+1) - zr(i+1,i+2))/den1
    a3 = rk_theta*(bond_angle(i-1) - theta_0)*((dot_prod(i-2,2)/   &
      dot_prod(i-1,1))*zr(i-1,i) - zr(i-2,i-1))/den2
    fba_z(i) = a1 + a2 + a3
  enddo
  ! }}}
  ! particle n-1
  ! {{{
  !     i = n-1
  den = sinbond(n-1)
  den1 = sinbond(n-1-1)
  a1 = -rk_theta*(bond_angle(n-1) - theta_0)*( (dot_prod(n-1-1,2)/   &
    dot_prod(n-1,1))*xr(n-1,n-1+1) - (dot_prod(n-1-1,2)/dot_prod(n-1-1,1))   &
    *xr(n-1-1,n-1) + xr(n-1,n-1+1) - xr(n-1-1,n-1))/den
  a2 = rk_theta*(bond_angle(n-1-1) - theta_0)*((dot_prod(n-1-2,2)/   &
    dot_prod(n-1-1,1))*xr(n-1-1,n-1) - xr(n-1-2,n-1-1))/den1
  fba_x(n-1) = a1 + a2
  a1 = -rk_theta*(bond_angle(n-1) - theta_0)*( (dot_prod(n-1-1,2)/   &
    dot_prod(n-1,1))*yr(n-1,n-1+1) - (dot_prod(n-1-1,2)/dot_prod(n-1-1,1))   &
    *yr(n-1-1,n-1) + yr(n-1,n-1+1) - yr(n-1-1,n-1))/den
  a2 = rk_theta*(bond_angle(n-1-1) - theta_0)*((dot_prod(n-1-2,2)/   &
    dot_prod(n-1-1,1))*yr(n-1-1,n-1) - yr(n-1-2,n-1-1))/den1
  fba_y(n-1) = a1 + a2
  a1 = -rk_theta*(bond_angle(n-1) - theta_0)*( (dot_prod(n-1-1,2)/   &
    dot_prod(n-1,1))*zr(n-1,n-1+1) - (dot_prod(n-1-1,2)/dot_prod(n-1-1,1))   &
    *zr(n-1-1,n-1) + zr(n-1,n-1+1) - zr(n-1-1,n-1))/den
  a2 = rk_theta*(bond_angle(n-1-1) - theta_0)*((dot_prod(n-1-2,2)/   &
    dot_prod(n-1-1,1))*zr(n-1-1,n-1) - zr(n-1-2,n-1-1))/den1
  fba_z(n-1) = a1 + a2
  ! }}}
  ! particle n
  ! {{{
  !     i = n
  den = sinbond(n-1)
  fba_x(n) = rk_theta*(bond_angle(n-1) - theta_0)*   &
    ((dot_prod(n-2,2)/dot_prod(n-1,1))*xr(n-1,n)   &
    - xr(n-2,n-1))/den
  fba_y(n) = rk_theta*(bond_angle(n-1) - theta_0)*   &
    ((dot_prod(n-2,2)/dot_prod(n-1,1))*yr(n-1,n)   &
    - yr(n-2,n-1))/den
  fba_z(n) = rk_theta*(bond_angle(n-1) - theta_0)*   &
    ((dot_prod(n-2,2)/dot_prod(n-1,1))*zr(n-1,n)   &
    - zr(n-2,n-1))/den
  ! }}}
  ! Torsional angle forces
  ! particles 1, 2, 3, n-2, n-1, and n are done outside of the loop
  ! particle 1
  ! {{{
  !     i = 1
  coef =dfac(1+1)
  fta_x(1) = -coef*(-dot_prod(1+1,2)*xr(1+1,1+2) +   &
    dot_prod(1+1,1)*xr(1+2,1+3) -   &
    (1.0/x_prod(1))*(dot_prod(1+1,2)*dot_prod(1,2) -   &
    dot_prod(1,3)*dot_prod(1+1,1))*(-dot_prod(1+1,1)*xr(1,1+1) +   &
    dot_prod(1,2)*xr(1+1,1+2)))
  fta_y(1) = -coef*(-dot_prod(1+1,2)*yr(1+1,1+2) +   &
    dot_prod(1+1,1)*yr(1+2,1+3) -   &
    (1.0/x_prod(1))*(dot_prod(1+1,2)*dot_prod(1,2) -   &
    dot_prod(1,3)*dot_prod(1+1,1))*(-dot_prod(1+1,1)*yr(1,1+1) +   &
    dot_prod(1,2)*yr(1+1,1+2)))
  fta_z(1) = -coef*(-dot_prod(1+1,2)*zr(1+1,1+2) +   &
    dot_prod(1+1,1)*zr(1+2,1+3) -   &
    (1.0/x_prod(1))*(dot_prod(1+1,2)*dot_prod(1,2) -   &
    dot_prod(1,3)*dot_prod(1+1,1))*(-dot_prod(1+1,1)*zr(1,1+1) +   &
    dot_prod(1,2)*zr(1+1,1+2)))
  ! }}}
  ! particle 2
  ! {{{
  !     i = 2
  coef =dfac(2+1)
  coef1 = dfac(2)
  a1 =  -coef*(-dot_prod(2+1,2)*xr(2+1,2+2) +   &
    dot_prod(2+1,1)*xr(2+2,2+3) -   &
    (1.0/x_prod(2))*(dot_prod(2+1,2)*dot_prod(2,2) -   &
    dot_prod(2,3)*dot_prod(2+1,1))*(-dot_prod(2+1,1)*xr(2,2+1) +   &
    dot_prod(2,2)*xr(2+1,2+2)))
  a2 = -coef1*(-dot_prod(2-1,2)*xr(2+1,2+2) +   &
    dot_prod(2,2)*xr(2,2+1) - dot_prod(2,2)*xr(2-1,2) -   &
    dot_prod(2,1)*xr(2+1,2+2) + 2.0*dot_prod(2-1,3)*xr(2,2+1) -   &
    (1.0/x_prod(2-1))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(dot_prod(2,1)*xr(2-1,2) -   &
    dot_prod(2-1,1)*xr(2,2+1) - dot_prod(2-1,2)*xr(2,2+1) +   &
    dot_prod(2-1,2)*xr(2-1,2)) -   &
    (1.0/x_prod(2))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(-dot_prod(2+1,1)*xr(2,2+1) +   &
    dot_prod(2,2)*xr(2+1,2+2)))
  fta_x(2) = a1 + a2
  a1 = -dot_prod(3,2)*yr(3,4) + dot_prod(3,1)*yr(4,5)
  a1=a1-(dot_prod(3,2)*dot_prod(2,2) - dot_prod(2,3)*dot_prod(3,1))*   &
    (-dot_prod(3,1)*yr(2,3) + dot_prod(2,2)*yr(3,4))/x_prod(2)
  a1=-coef*a1
  a2 = -coef1*(-dot_prod(2-1,2)*yr(2+1,2+2) +   &
    dot_prod(2,2)*yr(2,2+1) - dot_prod(2,2)*yr(2-1,2) -   &
    dot_prod(2,1)*yr(2+1,2+2) + 2.0*dot_prod(2-1,3)*yr(2,2+1) -   &
    (1.0/x_prod(2-1))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(dot_prod(2,1)*yr(2-1,2) -   &
    dot_prod(2-1,1)*yr(2,2+1) - dot_prod(2-1,2)*yr(2,2+1) +   &
    dot_prod(2-1,2)*yr(2-1,2)) -   &
    (1.0/x_prod(2))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(-dot_prod(2+1,1)*yr(2,2+1) +   &
    dot_prod(2,2)*yr(2+1,2+2)))
  fta_y(2) = a1 + a2
  !     WRITE(MYUNIT,'(A,I6,5G15.5)') 'y i,a1,a2,coef,coef1,fta_y=',2,a1,a2,coef,coef1,fta_y(2)
  a1 = -coef*(-dot_prod(3,2)*zr(3,4) +   &
    dot_prod(3,1)*zr(4,5) -   &
    (1.0/x_prod(2))*(dot_prod(3,2)*dot_prod(2,2) -   &
    dot_prod(2,3)*dot_prod(3,1))*(-dot_prod(3,1)*zr(2,3) +   &
    dot_prod(2,2)*zr(3,4)))
  a2 = -coef1*(-dot_prod(2-1,2)*zr(2+1,2+2) +   &
    dot_prod(2,2)*zr(2,2+1) - dot_prod(2,2)*zr(2-1,2) -   &
    dot_prod(2,1)*zr(2+1,2+2) + 2.0*dot_prod(2-1,3)*zr(2,2+1) -   &
    (1.0/x_prod(2-1))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(dot_prod(2,1)*zr(2-1,2) -   &
    dot_prod(2-1,1)*zr(2,2+1) - dot_prod(2-1,2)*zr(2,2+1) +   &
    dot_prod(2-1,2)*zr(2-1,2)) -   &
    (1.0/x_prod(2))*(dot_prod(2,2)*dot_prod(2-1,2) -   &
    dot_prod(2-1,3)*dot_prod(2,1))*(-dot_prod(2+1,1)*zr(2,2+1) +   &
    dot_prod(2,2)*zr(2+1,2+2)))
  fta_z(2) = a1 + a2
  !     WRITE(MYUNIT,'(A,I6,4G15.5)') 'z i,a1,a2,coef,coef1=',2,a1,a2,coef,coef1
  ! }}}
  ! particle 3
  ! {{{
  !     i = 3
  coef=dfac(3+1)
  coef1=dfac(3)
  coef2=dfac(3-1)
  a1 = -coef*(-dot_prod(3+1,2)*xr(3+1,3+2) +   &
    dot_prod(3+1,1)*xr(3+2,3+3) -   &
    (1.0/x_prod(3))*(dot_prod(3+1,2)*dot_prod(3,2) -   &
    dot_prod(3,3)*dot_prod(3+1,1))*(-dot_prod(3+1,1)*xr(3,3+1) +   &
    dot_prod(3,2)*xr(3+1,3+2)))
  a2 = -coef1*(-dot_prod(3-1,2)*xr(3+1,3+2) +   &
    dot_prod(3,2)*xr(3,3+1) - dot_prod(3,2)*xr(3-1,3) -   &
    dot_prod(3,1)*xr(3+1,3+2) + 2.0*dot_prod(3-1,3)*xr(3,3+1) -   &
    (1.0/x_prod(3-1))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(dot_prod(3,1)*xr(3-1,3) -   &
    dot_prod(3-1,1)*xr(3,3+1) - dot_prod(3-1,2)*xr(3,3+1) +   &
    dot_prod(3-1,2)*xr(3-1,3)) -   &
    (1.0/x_prod(3))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(-dot_prod(3+1,1)*xr(3,3+1) +   &
    dot_prod(3,2)*xr(3+1,3+2)))
  a3 = -coef2*(dot_prod(3-2,2)*xr(3,3+1) -   &
    dot_prod(3-2,2)*xr(3-1,3) + dot_prod(3-1,2)*xr(3-2,3-1) +   &
    dot_prod(3-1,1)*xr(3-2,3-1) - 2.0*dot_prod(3-2,3)*xr(3-1,3) -   &
    (1.0/x_prod(3-2))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3-2,1)*xr(3-1,3) -   &
    dot_prod(3-2,2)*xr(3-2,3-1)) -   &
    (1.0/x_prod(3-1))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3,1)*xr(3-1,3) -   &
    dot_prod(3-1,1)*xr(3,3+1) - dot_prod(3-1,2)*xr(3,3+1) +   &
    dot_prod(3-1,2)*xr(3-1,3)))
  fta_x(3) = a1 + a2 + a3
  a1 = -coef*(-dot_prod(3+1,2)*yr(3+1,3+2) +   &
    dot_prod(3+1,1)*yr(3+2,3+3) -   &
    (1.0/x_prod(3))*(dot_prod(3+1,2)*dot_prod(3,2) -   &
    dot_prod(3,3)*dot_prod(3+1,1))*(-dot_prod(3+1,1)*yr(3,3+1) +   &
    dot_prod(3,2)*yr(3+1,3+2)))
  a2 = -coef1*(-dot_prod(3-1,2)*yr(3+1,3+2) +   &
    dot_prod(3,2)*yr(3,3+1) - dot_prod(3,2)*yr(3-1,3) -   &
    dot_prod(3,1)*yr(3+1,3+2) + 2.0*dot_prod(3-1,3)*yr(3,3+1) -   &
    (1.0/x_prod(3-1))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(dot_prod(3,1)*yr(3-1,3) -   &
    dot_prod(3-1,1)*yr(3,3+1) - dot_prod(3-1,2)*yr(3,3+1) +   &
    dot_prod(3-1,2)*yr(3-1,3)) -   &
    (1.0/x_prod(3))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(-dot_prod(3+1,1)*yr(3,3+1) +   &
    dot_prod(3,2)*yr(3+1,3+2)))
  a3 = -coef2*(dot_prod(3-2,2)*yr(3,3+1) -   &
    dot_prod(3-2,2)*yr(3-1,3) + dot_prod(3-1,2)*yr(3-2,3-1) +   &
    dot_prod(3-1,1)*yr(3-2,3-1) - 2.0*dot_prod(3-2,3)*yr(3-1,3) -   &
    (1.0/x_prod(3-2))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3-2,1)*yr(3-1,3) -   &
    dot_prod(3-2,2)*yr(3-2,3-1)) -   &
    (1.0/x_prod(3-1))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3,1)*yr(3-1,3) -   &
    dot_prod(3-1,1)*yr(3,3+1) - dot_prod(3-1,2)*yr(3,3+1) +   &
    dot_prod(3-1,2)*yr(3-1,3)))
  fta_y(3) = a1 + a2 + a3
  a1 = -coef*(-dot_prod(3+1,2)*zr(3+1,3+2) +   &
    dot_prod(3+1,1)*zr(3+2,3+3) -   &
    (1.0/x_prod(3))*(dot_prod(3+1,2)*dot_prod(3,2) -   &
    dot_prod(3,3)*dot_prod(3+1,1))*(-dot_prod(3+1,1)*zr(3,3+1) +   &
    dot_prod(3,2)*zr(3+1,3+2)))
  a2 =  -coef1*(-dot_prod(3-1,2)*zr(3+1,3+2) +   &
    dot_prod(3,2)*zr(3,3+1) - dot_prod(3,2)*zr(3-1,3) -   &
    dot_prod(3,1)*zr(3+1,3+2) + 2.0*dot_prod(3-1,3)*zr(3,3+1) -   &
    (1.0/x_prod(3-1))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(dot_prod(3,1)*zr(3-1,3) -   &
    dot_prod(3-1,1)*zr(3,3+1) - dot_prod(3-1,2)*zr(3,3+1) +   &
    dot_prod(3-1,2)*zr(3-1,3)) -   &
    (1.0/x_prod(3))*(dot_prod(3,2)*dot_prod(3-1,2) -   &
    dot_prod(3-1,3)*dot_prod(3,1))*(-dot_prod(3+1,1)*zr(3,3+1) +   &
    dot_prod(3,2)*zr(3+1,3+2)))
  a3 = -coef2*(dot_prod(3-2,2)*zr(3,3+1) -   &
    dot_prod(3-2,2)*zr(3-1,3) + dot_prod(3-1,2)*zr(3-2,3-1) +   &
    dot_prod(3-1,1)*zr(3-2,3-1) - 2.0*dot_prod(3-2,3)*zr(3-1,3) -   &
    (1.0/x_prod(3-2))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3-2,1)*zr(3-1,3) -   &
    dot_prod(3-2,2)*zr(3-2,3-1)) -   &
    (1.0/x_prod(3-1))*(dot_prod(3-1,2)*dot_prod(3-2,2) -   &
    dot_prod(3-2,3)*dot_prod(3-1,1))*(dot_prod(3,1)*zr(3-1,3) -   &
    dot_prod(3-1,1)*zr(3,3+1) - dot_prod(3-1,2)*zr(3,3+1) +   &
    dot_prod(3-1,2)*zr(3-1,3)))
  fta_z(3) = a1 + a2 + a3
  ! }}}
  ! particles 4 to n-3
  ! {{{
  do i = 4, n-3
    coef=dfac(i+1)
    coef1=dfac(i)
    coef2=dfac(i-1)
    coef3=dfac(i-2)
    a1 = -coef*(-dot_prod(i+1,2)*xr(i+1,i+2) +   &
      dot_prod(i+1,1)*xr(i+2,i+3) -   &
      (1.0/x_prod(i))*(dot_prod(i+1,2)*dot_prod(i,2) -   &
      dot_prod(i,3)*dot_prod(i+1,1))*(-dot_prod(i+1,1)*xr(i,i+1) +   &
      dot_prod(i,2)*xr(i+1,i+2)))
    a2 = -coef1*(-dot_prod(i-1,2)*xr(i+1,i+2) +   &
      dot_prod(i,2)*xr(i,i+1) - dot_prod(i,2)*xr(i-1,i) -   &
      dot_prod(i,1)*xr(i+1,i+2) + 2.0*dot_prod(i-1,3)*xr(i,i+1) -   &
      (1.0/x_prod(i-1))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(dot_prod(i,1)*xr(i-1,i) -   &
      dot_prod(i-1,1)*xr(i,i+1) - dot_prod(i-1,2)*xr(i,i+1) +   &
      dot_prod(i-1,2)*xr(i-1,i)) -   &
      (1.0/x_prod(i))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(-dot_prod(i+1,1)*xr(i,i+1) +   &
      dot_prod(i,2)*xr(i+1,i+2)))
    a3 = -coef2*(dot_prod(i-2,2)*xr(i,i+1) -   &
      dot_prod(i-2,2)*xr(i-1,i) + dot_prod(i-1,2)*xr(i-2,i-1) +   &
      dot_prod(i-1,1)*xr(i-2,i-1) - 2.0*dot_prod(i-2,3)*xr(i-1,i) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i-2,1)*xr(i-1,i) -   &
      dot_prod(i-2,2)*xr(i-2,i-1)) -   &
      (1.0/x_prod(i-1))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i,1)*xr(i-1,i) -   &
      dot_prod(i-1,1)*xr(i,i+1) - dot_prod(i-1,2)*xr(i,i+1) +   &
      dot_prod(i-1,2)*xr(i-1,i)))
    a4 = -coef3*(dot_prod(i-3,2)*xr(i-2,i-1) -   &
      dot_prod(i-2,1)*xr(i-3,i-2) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-2,2)*dot_prod(i-3,2) -   &
      dot_prod(i-3,3)*dot_prod(i-2,1))*(dot_prod(i-2,1)*xr(i-1,i) -   &
      dot_prod(i-2,2)*xr(i-2,i-1)))
    fta_x(i) = a1 + a2 + a3 + a4
    a1 = -coef*(-dot_prod(i+1,2)*yr(i+1,i+2) +   &
      dot_prod(i+1,1)*yr(i+2,i+3) -   &
      (1.0/x_prod(i))*(dot_prod(i+1,2)*dot_prod(i,2) -   &
      dot_prod(i,3)*dot_prod(i+1,1))*(-dot_prod(i+1,1)*yr(i,i+1) +   &
      dot_prod(i,2)*yr(i+1,i+2)))
    a2 = -coef1*(-dot_prod(i-1,2)*yr(i+1,i+2) +   &
      dot_prod(i,2)*yr(i,i+1) - dot_prod(i,2)*yr(i-1,i) -   &
      dot_prod(i,1)*yr(i+1,i+2) + 2.0*dot_prod(i-1,3)*yr(i,i+1) -   &
      (1.0/x_prod(i-1))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(dot_prod(i,1)*yr(i-1,i) -   &
      dot_prod(i-1,1)*yr(i,i+1) - dot_prod(i-1,2)*yr(i,i+1) +   &
      dot_prod(i-1,2)*yr(i-1,i)) -   &
      (1.0/x_prod(i))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(-dot_prod(i+1,1)*yr(i,i+1) +   &
      dot_prod(i,2)*yr(i+1,i+2)))
    a3 = -coef2*(dot_prod(i-2,2)*yr(i,i+1) -   &
      dot_prod(i-2,2)*yr(i-1,i) + dot_prod(i-1,2)*yr(i-2,i-1) +   &
      dot_prod(i-1,1)*yr(i-2,i-1) - 2.0*dot_prod(i-2,3)*yr(i-1,i) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i-2,1)*yr(i-1,i) -   &
      dot_prod(i-2,2)*yr(i-2,i-1)) -   &
      (1.0/x_prod(i-1))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i,1)*yr(i-1,i) -   &
      dot_prod(i-1,1)*yr(i,i+1) - dot_prod(i-1,2)*yr(i,i+1) +   &
      dot_prod(i-1,2)*yr(i-1,i)))
    a4 = -coef3*(dot_prod(i-3,2)*yr(i-2,i-1) -   &
      dot_prod(i-2,1)*yr(i-3,i-2) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-2,2)*dot_prod(i-3,2) -   &
      dot_prod(i-3,3)*dot_prod(i-2,1))*(dot_prod(i-2,1)*yr(i-1,i) -   &
      dot_prod(i-2,2)*yr(i-2,i-1)))
    fta_y(i) = a1 + a2 + a3 + a4
    a1 = -coef*(-dot_prod(i+1,2)*zr(i+1,i+2) +   &
      dot_prod(i+1,1)*zr(i+2,i+3) -   &
      (1.0/x_prod(i))*(dot_prod(i+1,2)*dot_prod(i,2) -   &
      dot_prod(i,3)*dot_prod(i+1,1))*(-dot_prod(i+1,1)*zr(i,i+1) +   &
      dot_prod(i,2)*zr(i+1,i+2)))
    a2 = -coef1*(-dot_prod(i-1,2)*zr(i+1,i+2) +   &
      dot_prod(i,2)*zr(i,i+1) - dot_prod(i,2)*zr(i-1,i) -   &
      dot_prod(i,1)*zr(i+1,i+2) + 2.0*dot_prod(i-1,3)*zr(i,i+1) -   &
      (1.0/x_prod(i-1))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(dot_prod(i,1)*zr(i-1,i) -   &
      dot_prod(i-1,1)*zr(i,i+1) - dot_prod(i-1,2)*zr(i,i+1) +   &
      dot_prod(i-1,2)*zr(i-1,i)) -   &
      (1.0/x_prod(i))*(dot_prod(i,2)*dot_prod(i-1,2) -   &
      dot_prod(i-1,3)*dot_prod(i,1))*(-dot_prod(i+1,1)*zr(i,i+1) +   &
      dot_prod(i,2)*zr(i+1,i+2)))
    a3 = -coef2*(dot_prod(i-2,2)*zr(i,i+1) -   &
      dot_prod(i-2,2)*zr(i-1,i) + dot_prod(i-1,2)*zr(i-2,i-1) +   &
      dot_prod(i-1,1)*zr(i-2,i-1) - 2.0*dot_prod(i-2,3)*zr(i-1,i) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i-2,1)*zr(i-1,i) -   &
      dot_prod(i-2,2)*zr(i-2,i-1)) -   &
      (1.0/x_prod(i-1))*(dot_prod(i-1,2)*dot_prod(i-2,2) -   &
      dot_prod(i-2,3)*dot_prod(i-1,1))*(dot_prod(i,1)*zr(i-1,i) -   &
      dot_prod(i-1,1)*zr(i,i+1) - dot_prod(i-1,2)*zr(i,i+1) +   &
      dot_prod(i-1,2)*zr(i-1,i)))
    a4 = -coef3*(dot_prod(i-3,2)*zr(i-2,i-1) -   &
      dot_prod(i-2,1)*zr(i-3,i-2) -   &
      (1.0/x_prod(i-2))*(dot_prod(i-2,2)*dot_prod(i-3,2) -   &
      dot_prod(i-3,3)*dot_prod(i-2,1))*(dot_prod(i-2,1)*zr(i-1,i) -   &
      dot_prod(i-2,2)*zr(i-2,i-1)))
    fta_z(i) = a1 + a2 + a3 + a4
  enddo
  ! }}}
  ! particle n-2
  ! {{{
  !     i = n-2
  coef1=dfac(n-2)
  coef2=dfac(n-2-1)
  coef3=dfac(n-2-2)
  a1 = -coef1*(-dot_prod(n-2-1,2)*xr(n-2+1,n-2+2) +   &
    dot_prod(n-2,2)*xr(n-2,n-2+1) - dot_prod(n-2,2)*xr(n-2-1,n-2) -   &
    dot_prod(n-2,1)*xr(n-2+1,n-2+2) + 2.0*dot_prod(n-2-1,3)*xr(n-2,n-2+1) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*xr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*xr(n-2,n-2+1) - dot_prod(n-2-1,2)*xr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*xr(n-2-1,n-2)) -   &
    (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(-dot_prod(n-2+1,1)*xr(n-2,n-2+1) +   &
    dot_prod(n-2,2)*xr(n-2+1,n-2+2)))
  a2 = -coef2*(dot_prod(n-2-2,2)*xr(n-2,n-2+1) -   &
    dot_prod(n-2-2,2)*xr(n-2-1,n-2) + dot_prod(n-2-1,2)*xr(n-2-2,n-2-1) +   &
    dot_prod(n-2-1,1)*xr(n-2-2,n-2-1) - 2.0*dot_prod(n-2-2,3)*xr(n-2-1,n-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2-2,1)*xr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*xr(n-2-2,n-2-1)) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2,1)*xr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*xr(n-2,n-2+1) - dot_prod(n-2-1,2)*xr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*xr(n-2-1,n-2)))
  a3 = -coef3*(dot_prod(n-2-3,2)*xr(n-2-2,n-2-1) -   &
    dot_prod(n-2-2,1)*xr(n-2-3,n-2-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-2,2)*dot_prod(n-2-3,2) -   &
    dot_prod(n-2-3,3)*dot_prod(n-2-2,1))*(dot_prod(n-2-2,1)*xr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*xr(n-2-2,n-2-1)))
  fta_x(n-2) = a1 + a2 + a3
  a1 =  -coef1*(-dot_prod(n-2-1,2)*yr(n-2+1,n-2+2) +   &
    dot_prod(n-2,2)*yr(n-2,n-2+1) - dot_prod(n-2,2)*yr(n-2-1,n-2) -   &
    dot_prod(n-2,1)*yr(n-2+1,n-2+2) + 2.0*dot_prod(n-2-1,3)*yr(n-2,n-2+1) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*yr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*yr(n-2,n-2+1) - dot_prod(n-2-1,2)*yr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*yr(n-2-1,n-2)) -   &
    (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(-dot_prod(n-2+1,1)*yr(n-2,n-2+1) +   &
    dot_prod(n-2,2)*yr(n-2+1,n-2+2)))
  a2 =  -coef2*(dot_prod(n-2-2,2)*yr(n-2,n-2+1) -   &
    dot_prod(n-2-2,2)*yr(n-2-1,n-2) + dot_prod(n-2-1,2)*yr(n-2-2,n-2-1) +   &
    dot_prod(n-2-1,1)*yr(n-2-2,n-2-1) - 2.0*dot_prod(n-2-2,3)*yr(n-2-1,n-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2-2,1)*yr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*yr(n-2-2,n-2-1)) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2,1)*yr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*yr(n-2,n-2+1) - dot_prod(n-2-1,2)*yr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*yr(n-2-1,n-2)))
  a3 = -coef3*(dot_prod(n-2-3,2)*yr(n-2-2,n-2-1) -   &
    dot_prod(n-2-2,1)*yr(n-2-3,n-2-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-2,2)*dot_prod(n-2-3,2) -   &
    dot_prod(n-2-3,3)*dot_prod(n-2-2,1))*(dot_prod(n-2-2,1)*yr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*yr(n-2-2,n-2-1)))
  fta_y(n-2) = a1 + a2 + a3
  a1 = -coef1*(-dot_prod(n-2-1,2)*zr(n-2+1,n-2+2) +   &
    dot_prod(n-2,2)*zr(n-2,n-2+1) - dot_prod(n-2,2)*zr(n-2-1,n-2) -   &
    dot_prod(n-2,1)*zr(n-2+1,n-2+2) + 2.0*dot_prod(n-2-1,3)*zr(n-2,n-2+1) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*zr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*zr(n-2,n-2+1) - dot_prod(n-2-1,2)*zr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*zr(n-2-1,n-2)) -   &
    (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-2-1,2) -   &
    dot_prod(n-2-1,3)*dot_prod(n-2,1))*(-dot_prod(n-2+1,1)*zr(n-2,n-2+1) +   &
    dot_prod(n-2,2)*zr(n-2+1,n-2+2)))
  a2 = -coef2*(dot_prod(n-2-2,2)*zr(n-2,n-2+1) -   &
    dot_prod(n-2-2,2)*zr(n-2-1,n-2) + dot_prod(n-2-1,2)*zr(n-2-2,n-2-1) +   &
    dot_prod(n-2-1,1)*zr(n-2-2,n-2-1) - 2.0*dot_prod(n-2-2,3)*zr(n-2-1,n-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2-2,1)*zr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*zr(n-2-2,n-2-1)) -   &
    (1.0/x_prod(n-2-1))*(dot_prod(n-2-1,2)*dot_prod(n-2-2,2) -   &
    dot_prod(n-2-2,3)*dot_prod(n-2-1,1))*(dot_prod(n-2,1)*zr(n-2-1,n-2) -   &
    dot_prod(n-2-1,1)*zr(n-2,n-2+1) - dot_prod(n-2-1,2)*zr(n-2,n-2+1) +   &
    dot_prod(n-2-1,2)*zr(n-2-1,n-2)))
  a3 = -coef3*(dot_prod(n-2-3,2)*zr(n-2-2,n-2-1) -   &
    dot_prod(n-2-2,1)*zr(n-2-3,n-2-2) -   &
    (1.0/x_prod(n-2-2))*(dot_prod(n-2-2,2)*dot_prod(n-2-3,2) -   &
    dot_prod(n-2-3,3)*dot_prod(n-2-2,1))*(dot_prod(n-2-2,1)*zr(n-2-1,n-2) -   &
    dot_prod(n-2-2,2)*zr(n-2-2,n-2-1)))
  fta_z(n-2) = a1 + a2 + a3
  ! }}}
  ! particle n-1
  ! {{{
  !     i = n-1
  coef2=dfac(n-1-1)
  coef3=dfac(n-1-2)
  a1 = -coef2*(dot_prod(n-1-2,2)*xr(n-1,n-1+1) -   &
    dot_prod(n-1-2,2)*xr(n-1-1,n-1) +   &
    dot_prod(n-1-1,2)*xr(n-1-2,n-1-1) +  dot_prod(n-1-1,1)*xr(n-1-2,n-1-1) -   &
    2.0*dot_prod(n-1-2,3)*xr(n-1-1,n-1) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1-2,1)*xr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*xr(n-1-2,n-1-1)) -   &
    (1.0/x_prod(n-1-1))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1,1)*xr(n-1-1,n-1) -   &
    dot_prod(n-1-1,1)*xr(n-1,n-1+1) - dot_prod(n-1-1,2)*xr(n-1,n-1+1) +   &
    dot_prod(n-1-1,2)*xr(n-1-1,n-1)))
  a2 = -coef3*(dot_prod(n-1-3,2)*xr(n-1-2,n-1-1) -   &
    dot_prod(n-1-2,1)*xr(n-1-3,n-1-2) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-2,2)*dot_prod(n-1-3,2) -   &
    dot_prod(n-1-3,3)*dot_prod(n-1-2,1))*(dot_prod(n-1-2,1)*xr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*xr(n-1-2,n-1-1)))
  fta_x(n-1) = a1 + a2
  a1 = -coef2*(dot_prod(n-1-2,2)*yr(n-1,n-1+1) -   &
    dot_prod(n-1-2,2)*yr(n-1-1,n-1) +   &
    dot_prod(n-1-1,2)*yr(n-1-2,n-1-1) +  dot_prod(n-1-1,1)*yr(n-1-2,n-1-1) -   &
    2.0*dot_prod(n-1-2,3)*yr(n-1-1,n-1) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1-2,1)*yr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*yr(n-1-2,n-1-1)) -   &
    (1.0/x_prod(n-1-1))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1,1)*yr(n-1-1,n-1) -   &
    dot_prod(n-1-1,1)*yr(n-1,n-1+1) - dot_prod(n-1-1,2)*yr(n-1,n-1+1) +   &
    dot_prod(n-1-1,2)*yr(n-1-1,n-1)))
  a2 = -coef3*(dot_prod(n-1-3,2)*yr(n-1-2,n-1-1) -   &
    dot_prod(n-1-2,1)*yr(n-1-3,n-1-2) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-2,2)*dot_prod(n-1-3,2) -   &
    dot_prod(n-1-3,3)*dot_prod(n-1-2,1))*(dot_prod(n-1-2,1)*yr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*yr(n-1-2,n-1-1)))
  fta_y(n-1) = a1 + a2
  a1 = -coef2*(dot_prod(n-1-2,2)*zr(n-1,n-1+1) -   &
    dot_prod(n-1-2,2)*zr(n-1-1,n-1) +   &
    dot_prod(n-1-1,2)*zr(n-1-2,n-1-1) +  dot_prod(n-1-1,1)*zr(n-1-2,n-1-1) -   &
    2.0*dot_prod(n-1-2,3)*zr(n-1-1,n-1) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1-2,1)*zr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*zr(n-1-2,n-1-1)) -   &
    (1.0/x_prod(n-1-1))*(dot_prod(n-1-1,2)*dot_prod(n-1-2,2) -   &
    dot_prod(n-1-2,3)*dot_prod(n-1-1,1))*(dot_prod(n-1,1)*zr(n-1-1,n-1) -   &
    dot_prod(n-1-1,1)*zr(n-1,n-1+1) - dot_prod(n-1-1,2)*zr(n-1,n-1+1) +   &
    dot_prod(n-1-1,2)*zr(n-1-1,n-1)))
  a2 = -coef3*(dot_prod(n-1-3,2)*zr(n-1-2,n-1-1) -   &
    dot_prod(n-1-2,1)*zr(n-1-3,n-1-2) -   &
    (1.0/x_prod(n-1-2))*(dot_prod(n-1-2,2)*dot_prod(n-1-3,2) -   &
    dot_prod(n-1-3,3)*dot_prod(n-1-2,1))*(dot_prod(n-1-2,1)*zr(n-1-1,n-1) -   &
    dot_prod(n-1-2,2)*zr(n-1-2,n-1-1)))
  fta_z(n-1) = a1 + a2
  ! }}}
  ! particle n
  ! {{{
  !     i = n
  coef3=dfac(n-2)
  fta_x(n) = -coef3*(dot_prod(n-3,2)*xr(n-2,n-1)   &
    - dot_prod(n-2,1)*xr(n-3,n-2) -   &
    (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-3,2) -   &
    dot_prod(n-3,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*xr(n-1,n) -   &
    dot_prod(n-2,2)*xr(n-2,n-1)))
  fta_y(n) = -coef3*(dot_prod(n-3,2)*yr(n-2,n-1) -   &
    dot_prod(n-2,1)*yr(n-3,n-2)   &
    - (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-3,2)   &
    - dot_prod(n-3,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*yr(n-1,n) -   &
    dot_prod(n-2,2)*yr(n-2,n-1)))
  fta_z(n) = -coef3*(dot_prod(n-3,2)*zr(n-2,n-1) -   &
    dot_prod(n-2,1)*zr(n-3,n-2) -   &
    (1.0/x_prod(n-2))*(dot_prod(n-2,2)*dot_prod(n-3,2) -   &
    dot_prod(n-3,3)*dot_prod(n-2,1))*(dot_prod(n-2,1)*zr(n-1,n) -   &
    dot_prod(n-2,2)*zr(n-2,n-1)))
  ! }}}
  ! Total up the gradients
  ! {{{
  do i = 1, n
    !        IF (I.EQ.2) THEN
    !           WRITE(MYUNIT,'(A,I6,4F15.5)') 'i,fnbx,fbx,fbax,ftax=',i,fnb_x(i),fb_x(i),fba_x(i),fta_x(i)
    !           WRITE(MYUNIT,'(A,I6,4F15.5)') 'i,fnby,fby,fbay,ftay=',i,fnb_y(i),fb_y(i),fba_y(i),fta_y(i)
    !           WRITE(MYUNIT,'(A,I6,4F15.5)') 'i,fnbz,fbz,fbaz,ftaz=',i,fnb_z(i),fb_z(i),fba_z(i),fta_z(i)
    !        ENDIF
    fx(i) = fnb_x(i) + fb_x(i) + fba_x(i) + fta_x(i)
    fy(i) = fnb_y(i) + fb_y(i) + fba_y(i) + fta_y(i)
    fz(i) = fnb_z(i) + fb_z(i) + fba_z(i) + fta_z(i)
  enddo
  do i = 1, n
    j = (i-1)*3
    fq(j+1) = -fx(i)
    fq(j+2) = -fy(i)
    fq(j+3) = -fz(i)
  enddo
  ! }}}
  return
end
! }}}
!
!>  Fill the parameter arrays
!
subroutine param_arraybln(ljrep_bln,ljatt_bln,a_bln,b_bln,c_bln,d_bln,beadletter,blnsstruct,   &
    ljrepbb, ljattbb, ljrepll, ljattll, ljrepnn, ljattnn,   &
    habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln, n)
  ! {{{
  ! Declarations {{{
  !      USE COMMONS, ONLY : GOTYPE,GOFACTOR
  implicit none
  integer n
  integer ntype(n), j1, i, j, icount
  double precision ljrep_bln(n,n), ljatt_bln(n,n), a_bln(n), b_bln(n), c_bln(n), d_bln(n),   &
    ljrepbb, ljattbb, ljrepll, ljattll, ljrepnn, ljattnn,   &
    habln, hbbln, hcbln, hdbln, eabln, ebbln, ecbln, edbln, tabln, tbbln, tcbln, tdbln
  character*1 beadletter(n), blnsstruct(n)
  logical contactmap(n,n)
  ! Add gotype and gofactor
  logical :: gotype=.false.
  double precision :: gofactor=0d0
  ! End of addition
  ! }}}
  ! Amino Acid types {{{
  ! B=1 L=2 N=3
  !
  do j1=1,n
    if (beadletter(j1).eq.'B') then
      ntype(j1)=1
    elseif (beadletter(j1).eq.'L') then
      ntype(j1)=2
    elseif (beadletter(j1).eq.'N') then
      ntype(j1)=3
    else
      print '(A,A1)','ERROR in param_arrayBLN, unrecognised bead type: ',beadletter(j1)
      stop
    endif
  enddo
  ! }}}
  ! Parameters for the dihedral angle potential
  ! The end bonds have no dihedral term, so the total number of terms
  ! is N-3 (e.g. 4 atoms, 1 dihedral). Non-zero terms for
  ! 2 to 3, 3 to 4, 4 to 5, ... , N-3 to N-2, N-2 to N-1. The
  ! H, E and T parameters are defined for the first bead of each edge,
  ! i.e. for 2, 3, 4, ..., N-2.
  ! {{{
  a_bln(1:n)=0.0d0
  b_bln(1:n)=0.0d0
  c_bln(1:n)=0.0d0
  d_bln(1:n)=0.0d0
  do i=1,n-3
    if (blnsstruct(i).eq.'H') then
      a_bln(i+1)=habln
      b_bln(i+1)=hbbln
      c_bln(i+1)=hcbln
      d_bln(i+1)=hdbln
      else if (blnsstruct(i).eq.'E') then
      a_bln(i+1)=eabln
      b_bln(i+1)=ebbln
      c_bln(i+1)=ecbln
      d_bln(i+1)=edbln
      else if (blnsstruct(i).eq.'T') then
      a_bln(i+1)=tabln
      b_bln(i+1)=tbbln
      c_bln(i+1)=tcbln
      d_bln(i+1)=tdbln
    else
      print '(A,A1)','ERROR in param_arrayBLN, unrecognised SS type: ',blnsstruct(j1)
      stop
    endif
  !        PRINT '(A,I6,A,A1,A,4F12.4)','I+1=',I+1,' symbol=',BLNSSTRUCT(I),' A,B,C,D=',A_BLN(I+1),B_BLN(I+1),C_BLN(I+1),D_BLN(I+1)
  enddo
  ! }}}
  ! Read in contact map if we're using a Go potential
  contactmap=.false.
  if (gotype) then
    501     open (50,file="contactmap")
    read(50,*,end=500)i,j
    contactmap(i,j)=.true.
    contactmap(j,i)=.true.
    goto 501
    500     continue
  endif
  close(50)
  !  Parameters for the L-J interaction between non-bonded particles {{{
  do i = 1, n-1
    do j = i+1, n
      if (ntype(i) .eq. 3 .or. ntype(j) .eq. 3) then
        ljrep_bln(i,j) = ljrepnn
        ljrep_bln(j,i) = ljrepnn
        ljatt_bln(i,j) = ljattnn
        ljatt_bln(j,i) = ljattnn
        else if (ntype(i) .eq. 1 .and. ntype(j) .eq. 1) then
        ljrep_bln(i,j) = ljrepbb
        ljrep_bln(j,i) = ljrepbb
        !Normal BLN potential or native interactions in Go
        if ((gotype.eqv..false.).or.(contactmap(i,j))) then
          ljatt_bln(i,j) = ljattbb
          ljatt_bln(j,i) = ljattbb
        else                   !Non-native interactions in Go
          ljatt_bln(i,j) = ljattbb*gofactor
          ljatt_bln(j,i) = ljattbb*gofactor
        endif
      else
        ljrep_bln(i,j) = ljrepll
        ljrep_bln(j,i) = ljrepll
        ljatt_bln(i,j) = ljattll
        ljatt_bln(j,i) = ljattll
      endif
    enddo
  enddo
  ! }}}
  return
end
! }}}
