! *****************************************************************************************************
! The SPHJ, SPHY, MSTA1, MSTA2 routines below are taken from SciPy's specfun.f.
! The calculation of the derivatives (arrays DJ and DY) has been removed.
! *****************************************************************************************************
! Authors: Shanjie Zhang and Jianming Jin
! Copyrighted but permission granted to use code in programs.
!        SUBROUTINE SPHJ(N,X,NM,SJ,DJ)
        SUBROUTINE SPHJ(N,X,NM,SJ)
!       =======================================================
!       Purpose: Compute spherical Bessel functions jn(x) and
!                their derivatives
!       Input :  x --- Argument of jn(x)
!                n --- Order of jn(x)  ( n = 0,1,… )
!       Output:  SJ(n) --- jn(x)
!                DJ(n) --- jn'(x)
!                NM --- Highest order computed
!       Routines called:
!                MSTA1 and MSTA2 for computing the starting
!                point for backward recurrence
!       =======================================================
!
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        IMPLICIT integer (I-N)
!        DIMENSION SJ(0:N),DJ(0:N)
        DIMENSION SJ(0:*)
        NM=N
        IF (DABS(X).LT.1.0D-100) THEN
           DO 10 K=0,N
10            SJ(K)=0.0D0
!10            DJ(K)=0.0D0
           SJ(0)=1.0D0
 !          IF (N.GT.0) THEN
 !             DJ(1)=.3333333333333333D0
 !          ENDIF
           RETURN
        ENDIF
        SJ(0)=DSIN(X)/X
!        DJ(0)=(DCOS(X)-DSIN(X)/X)/X
        IF (N.LT.1) THEN
           RETURN
        ENDIF
        SJ(1)=(SJ(0)-DCOS(X))/X
        IF (N.GE.2) THEN
           SA=SJ(0)
           SB=SJ(1)
           M=MSTA1(X,200)
           IF (M.LT.N) THEN
              NM=M
           ELSE
              M=MSTA2(X,N,15)
           ENDIF
           F=0.0D0
           F0=0.0D0
!          F1=1.0D0-100 ! The zero after "D" in the original code is assumed to be a typo.
           F1=2d0**dble(MINEXPONENT(1d0)+27)
           DO 15 K=M,0,-1
              F=(2.0D0*K+3.0D0)*F1/X-F0
              IF (K.LE.NM) SJ(K)=F
              F0=F1
15            F1=F
           CS=0.0D0
           IF (DABS(SA).GT.DABS(SB)) CS=SA/F
           IF (DABS(SA).LE.DABS(SB)) CS=SB/F0
           DO 20 K=0,NM
20            SJ(K)=CS*SJ(K)
        ENDIF
!        DO 25 K=1,NM
!25         DJ(K)=SJ(K-1)-(K+1.0D0)*SJ(K)/X
!        RETURN
        END

!        SUBROUTINE SPHJ_QP(N,X,NM,SJ,DJ)
        SUBROUTINE SPHJ_QP(N,X,NM,SJ)
! *****************************************************************************************************
! The only change in comparison with the original code is usage of quadruple precision during backward
! recursion. Specifically, the variables F, F0 and F1 have been declared as quadruple precision.
! In addition, the zero after "D" in the line "F1=1.0D0-100" is assumed to be a typo.
! *****************************************************************************************************
!       =======================================================
!       Purpose: Compute spherical Bessel functions jn(x) and
!                their derivatives
!       Input :  x --- Argument of jn(x)
!                n --- Order of jn(x)  ( n = 0,1,… )
!       Output:  SJ(n) --- jn(x)
!                DJ(n) --- jn'(x)
!                NM --- Highest order computed
!       Routines called:
!                MSTA1 and MSTA2 for computing the starting
!                point for backward recurrence
!       =======================================================
!
        use quadruple_precision
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        IMPLICIT integer (I-N)
		type (quad) X_inv_QP,F,F0,F1,zero,two,three
!        DIMENSION SJ(0:N),DJ(0:N)
        DIMENSION SJ(0:*)
        NM=N
        IF (DABS(X).LT.1.0D-100) THEN
           DO 10 K=0,N
10            SJ(K)=0.0D0
!10            DJ(K)=0.0D0
           SJ(0)=1.0D0
!           IF (N.GT.0) THEN
!              DJ(1)=.3333333333333333D0
!           ENDIF
           RETURN
        ENDIF
        zero=quad(0d0,0d0)
        two=quad(2d0,0d0)
        three=quad(3d0,0d0)
		X_inv_QP=quad(1d0,0d0)/quad(X,0d0)
        SJ(0)=DSIN(X)/X
!        DJ(0)=(DCOS(X)-DSIN(X)/X)/X
        IF (N.LT.1) THEN
           RETURN
        ENDIF
        SJ(1)=(SJ(0)-DCOS(X))/X
        IF (N.GE.2) THEN
           SA=SJ(0)
           SB=SJ(1)
           M=MSTA1(X,200)
           IF (M.LT.N) THEN
              NM=M
           ELSE
              M=MSTA2(X,N,15)
           ENDIF
           F=zero
           F0=zero
!           F1=quad(1d-100,0d0)
           F1=quad(2d0**dble(MINEXPONENT(1d0)+27),0d0)
          DO 15 K=M,0,-1
              F=(two*K+three)*F1*X_inv_QP-F0
              IF (K.LE.NM) SJ(K)=F%hi
              F0=F1
15            F1=F
           CS=0.0D0
           IF (DABS(SA).GT.DABS(SB)) CS=SA/F%hi
           IF (DABS(SA).LE.DABS(SB)) CS=SB/F0%hi
           DO 20 K=0,NM
20            SJ(K)=CS*SJ(K)
        ENDIF
!        DO 25 K=1,NM
!25         DJ(K)=SJ(K-1)-(K+1.0D0)*SJ(K)/X
!        RETURN
        END

!        SUBROUTINE SPHY(N,X,NM,SY,DY)
        SUBROUTINE SPHY(N,X,NM,SY)
!       ======================================================
!       Purpose: Compute spherical Bessel functions yn(x) and
!                their derivatives
!       Input :  x --- Argument of yn(x) ( x ≥ 0 )
!                n --- Order of yn(x) ( n = 0,1,… )
!       Output:  SY(n) --- yn(x)
!                DY(n) --- yn'(x)
!                NM --- Highest order computed
!       ======================================================
!
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        IMPLICIT integer (I-N)
!        DIMENSION SY(0:N),DY(0:N)
        DIMENSION SY(0:*)
        NM=N
        IF (X.LT.1.0D-60) THEN
           DO 10 K=0,N
10            SY(K)=-1.0D+300
!10            DY(K)=1.0D+300
           RETURN
        ENDIF
        SY(0)=-DCOS(X)/X
        F0=SY(0)
!        DY(0)=(DSIN(X)+DCOS(X)/X)/X
        IF (N.LT.1) THEN
           RETURN
        ENDIF
        SY(1)=(SY(0)-DSIN(X))/X
        F1=SY(1)
        DO 15 K=2,N
           F=(2.0D0*K-1.0D0)*F1/X-F0
           SY(K)=F
           IF (DABS(F).GE.1.0D+300) GO TO 20
           F0=F1
15         F1=F
20      NM=K-1
!        DO 25 K=1,NM
!25         DY(K)=SY(K-1)-(K+1.0D0)*SY(K)/X
!        RETURN
        END

SUBROUTINE SPHY_QP(N,X,NM,SY)
use quadruple_precision
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
IMPLICIT integer (I-N)
type (quad) X_QP,X_inv_QP,F,F0,F1,one,two
DIMENSION SY(0:*)
NM=N
one=quad(1d0,0d0)
two=quad(2d0,0d0)
X_QP=quad(X,0d0)
X_inv_QP=one/X_QP
F0=-COS(X_QP)*X_inv_QP
SY(0)=F0%hi
IF (N.LT.1) RETURN
F1=(F0-SIN(X_QP))*X_inv_QP
SY(1)=F1%hi
DO 15 K=2,N
	F=(two*K-one)*F1*X_inv_QP-F0
	IF (DABS(F%hi).GE.1.0D+300) GO TO 20
	SY(K)=F%hi
	F0=F1
15	F1=F
20	NM=K-1
RETURN
END

SUBROUTINE SPHJ2(N,X,NM,SJ)
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
IMPLICIT integer (I-N)
DIMENSION SJ(0:*)
NM=N
SJ(0)=SIN(X)/X
F0=SJ(0)
IF (N.LT.1) RETURN
SJ(1)=(SJ(0)-DCOS(X))/X
F1=SJ(1)
DO 15 K=2,N
	F=(2.0D0*K-1.0D0)*F1/X-F0
	SJ(K)=F
	IF (DABS(F).GE.1.0D+300) GO TO 20
	F0=F1
15	F1=F
20	NM=K-1
RETURN
END

SUBROUTINE SPHJ2_QP(N,X,NM,SJ)
use quadruple_precision
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
IMPLICIT integer (I-N)
type (quad) X_QP,X_inv_QP,F,F0,F1,one,two
DIMENSION SJ(0:*)
NM=N
one=quad(1d0,0d0)
two=quad(2d0,0d0)
X_QP=quad(X,0d0)
X_inv_QP=one/X_QP
F0=SIN(X_QP)*X_inv_QP
SJ(0)=F0%hi
IF (N.LT.1) RETURN
F1=(F0-COS(X_QP))*X_inv_QP
SJ(1)=F1%hi
DO 15 K=2,N
	F=(two*K-one)*F1*X_inv_QP-F0
	IF (DABS(F%hi).GE.1.0D+300) GO TO 20
	SJ(K)=F%hi
	F0=F1
15	F1=F
20	NM=K-1
RETURN
END

        INTEGER FUNCTION MSTA1(X,MP)
!       ===================================================
!       Purpose: Determine the starting point for backward
!                recurrence such that the magnitude of
!                Jn(x) at that point is about 10^(-MP)
!       Input :  x     --- Argument of Jn(x)
!                MP    --- Value of magnitude
!       Output:  MSTA1 --- Starting point
!       ===================================================
!
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        IMPLICIT integer (I-N)
        A0=DABS(X)
        N0=INT(1.1D0*A0)+1
        F0=ENVJ(N0,A0)-MP
        N1=N0+5
        F1=ENVJ(N1,A0)-MP
        DO 10 IT=1,20
           NN=int(N1-(N1-N0)/(1.0D0-F0/F1))
           F=ENVJ(NN,A0)-MP
           IF(ABS(NN-N1).LT.1) GO TO 20
           N0=N1
           F0=F1
           N1=NN
 10        F1=F
 20     MSTA1=NN
        RETURN
        END

        INTEGER FUNCTION MSTA2(X,N,MP)
!       ===================================================
!       Purpose: Determine the starting point for backward
!                recurrence such that all Jn(x) has MP
!                significant digits
!       Input :  x  --- Argument of Jn(x)
!                n  --- Order of Jn(x)
!                MP --- Significant digit
!       Output:  MSTA2 --- Starting point
!       ===================================================
!
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        IMPLICIT integer (I-N)
        A0=DABS(X)
        HMP=0.5D0*MP
        EJN=ENVJ(N,A0)
        IF (EJN.LE.HMP) THEN
           OBJ=MP
           N0=INT(1.1D0*A0)+1
        ELSE
           OBJ=HMP+EJN
           N0=N
        ENDIF
        F0=ENVJ(N0,A0)-OBJ
        N1=N0+5
        F1=ENVJ(N1,A0)-OBJ
        DO 10 IT=1,20
           NN=int(N1-(N1-N0)/(1.0D0-F0/F1))
           F=ENVJ(NN,A0)-OBJ
           IF (ABS(NN-N1).LT.1) GO TO 20
           N0=N1
           F0=F1
           N1=NN
10         F1=F
20      MSTA2=NN+10
        RETURN
        END

!        function envj(n, x) result(r)
function envj(n, x)
use types, only: dp
real(dp) envj
        integer, intent(in) :: n
        real(dp), intent(in) :: x
!        r = log10(6.28_dp*n)/2 - n*log10(1.36_dp*x/n)
envj = log10(6.28_dp*n)/2 - n*log10(1.36_dp*x/n)
        end function
