! --------------------
! Adapted from Gmin/ga_bln.f90
! mo361
! "Genetic algorithm routines for BLN model proteins"
! --------------------
!
! Generate a random BLN protein structure
SUBROUTINE MYGA_BLN_RANDOM(natoms, myga_ic, dist_prev, bond_angle, tor_angle, qo)
   IMPLICIT NONE

   INTEGER, INTENT(IN) :: natoms
   DOUBLE PRECISION, INTENT(OUT) :: myga_ic(3*natoms)
   DOUBLE PRECISION, INTENT(OUT) :: dist_prev(natoms), bond_angle(natoms)
   DOUBLE PRECISION, INTENT(OUT) :: tor_angle(natoms)
   DOUBLE PRECISION, INTENT(OUT) :: qo(3*natoms)

   DOUBLE PRECISION :: PI
   PARAMETER(PI = 3.141592654D0)
   real sprand
   DOUBLE PRECISION DPRAND
   INTEGER I, J
! Set up bond distances
   DO J=2,NATOMS
      myga_ic(3*J-2)=1D0
   ENDDO
! Set up bond angles
   DO J=3,NATOMS
      myga_ic(3*J-1)=1.8326D0
   ENDDO
! Set up torsion angles
   DO J=4,NATOMS
      ! CHR expediently uses call to intrinsic function -- not investigated further
      !!call random_number(sprand)
      !!DPRAND = dble(sprand)
      !!myga_ic(3*J)=(DPRAND()-0.5D0)*2.0D0*PI
      !!Now use the original GMIN DPRAND function
      myga_ic(3*J)=(DPRAND()-0.5D0)*2.0D0*PI
   ENDDO
   call IC2CART(natoms, myga_ic, qo)
   ! correspondences from CART2IC
   ! Copy back distances
   DO I=2,NATOMS
      dist_prev(i)=myga_ic(3*I-2)
   ENDDO
   ! Copy back angles
   DO I=3,NATOMS
      bond_angle(i-1)=myga_ic(3*I-1)
   ENDDO
   ! Copy back torsions
   DO I=4,NATOMS
      tor_angle(i-2)=myga_ic(3*I)
   ENDDO
   RETURN
END
!
!Convert from internal coordinates to cartesian coordinates
!
SUBROUTINE IC2CART(natoms, myga_ic, qo)
   !USE MYGA_PARAMS
   !USE MYGA_POPULATION
   IMPLICIT NONE

   INTEGER, INTENT(IN) :: natoms
   DOUBLE PRECISION, INTENT(IN) :: myga_ic(3*natoms)
   DOUBLE PRECISION, INTENT(OUT) :: qo(3*natoms)

   INTEGER I
   DOUBLE PRECISION M(3,3),D2(3),D(3),N(3),AB(3),BC(3),Y(3)
   DOUBLE PRECISION R,THETA,PSI
   !PLACE 1ST ATOM
   qo(1)=0D0
   qo(2)=0D0
   qo(3)=0D0
   !PLACE 2ND ATOM
   qo(4)=0D0
   qo(5)=0D0
   qo(6)=myga_ic(4)
   ! PLACE 3RD ATOM
   qo(7)=0D0
   qo(8)=DSIN(myga_ic(8))*myga_ic(7)
   qo(9)=qo(6)-DCOS(myga_ic(8))*myga_ic(7)
   !PLACE OTHER ATOMS WITH NERF METHOD
   DO I=4,NATOMS
      R=myga_ic(3*I-2)
      THETA=myga_ic(3*I-1)
      PSI=myga_ic(3*I)
      D2(1)=-R*DCOS(THETA)
      D2(2)=R*DSIN(THETA)*DCOS(PSI)
      D2(3)=R*DSIN(THETA)*DSIN(PSI)
      AB(1)=(qo(3*I-8)-qo(3*I-11))/myga_ic(3*I-8)
      AB(2)=(qo(3*I-7)-qo(3*I-10))/myga_ic(3*I-8)
      AB(3)= (qo(3*I-6)-qo(3*I-9))/myga_ic(3*I-8)
      BC(1)= (qo(3*I-5)-qo(3*I-8))/myga_ic(3*I-5)
      BC(2)= (qo(3*I-4)-qo(3*I-7))/myga_ic(3*I-5)
      BC(3)= (qo(3*I-3)-qo(3*I-6))/myga_ic(3*I-5)
      CALL CROSSPROD3(N,AB,BC) ! GET NORMAL
      N=N/DSQRT(N(1)**2+N(2)**2+N(3)**2) !NORMALISE N
      CALL CROSSPROD3(Y,N,BC)
      ! GET M
      M(1,1)=BC(1)
      M(2,1)=BC(2)
      M(3,1)=BC(3)
      M(1,2)=Y(1)
      M(2,2)=Y(2)
      M(3,2)=Y(3)
      M(1,3)=N(1)
      M(2,3)=N(2)
      M(3,3)=N(3)
      D(1)=M(1,1)*D2(1)+M(1,2)*D2(2)+M(1,3)*D2(3)
      D(2)=M(2,1)*D2(1)+M(2,2)*D2(2)+M(2,3)*D2(3)
      D(3)=M(3,1)*D2(1)+M(3,2)*D2(2)+M(3,3)*D2(3)
      !WRITE(*,*)(AB(1)**2+AB(2)**2+AB(3)**2),(BC(1)**2+BC(2)**2+BC(3)**2),(N(1)**2+N(2)**2+N(3)**2)
      qo(3*I-2)=qo(3*I-5)+D(1)
      qo(3*I-1)=qo(3*I-4)+D(2)
      qo(3*I  )=qo(3*I-3)+D(3)
   ENDDO
   RETURN
END
!
!Cross product
!a=bXc
!
SUBROUTINE CROSSPROD3(A,B,C)
   IMPLICIT NONE
   DOUBLE PRECISION, INTENT(OUT):: A(3)
   DOUBLE PRECISION, INTENT(IN)::B(3),C(3)
   A(1)=B(2)*C(3)-B(3)*C(2)
   A(2)=B(3)*C(1)-B(1)*C(3)
   A(3)=B(1)*C(2)-B(2)*C(1)
   RETURN
END
