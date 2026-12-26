      SUBROUTINE QGELS(R,A,M,N,EPS,IER,AUX)
	use quadruple_precision
	implicit none
!
!
	type (quad) R(1),A(1),AUX(1),PIV,TB,TOL,PIVI,zero,half,one
	integer M,N,IER,I,J,K,L,LST,NM,LEND,LT,LL,LR,II,LLST,LLD
	double precision EPS
	zero=quad(0d0,0d0)
	half=quad(0.5d0,0d0)
	one=quad(1d0,0d0)
      IF(M)24,24,1
!
!     SEARCH FOR GREATEST MAIN DIAGONAL ELEMENT
    1 IER=0
      PIV=zero
      L=0
      DO 3 K=1,M
      L=L+K
      TB=ABS(A(L))
      IF(TB-PIV.le.zero)goto 3
    2 PIV=TB
      I=L
      J=K
    3 CONTINUE
      TOL=EPS*PIV
!     MAIN DIAGONAL ELEMENT A(I)=A(J,J) IS FIRST PIVOT ELEMENT.
!     PIV CONTAINS THE ABSOLUTE VALUE OF A(I).
!
!
!     START ELIMINATION LOOP
      LST=0
      NM=N*M
      LEND=M-1
      DO 18 K=1,M
!
!     TEST ON USEFULNESS OF SYMMETRIC ALGORITHM
      IF(PIV.le.zero)goto 24
    4 IF(IER)7,5,7
    5 IF(PIV-TOL.gt.zero)goto 7
    6 IER=K-1
    7 LT=J-K
      LST=LST+K
!
!     PIVOT ROW REDUCTION AND ROW INTERCHANGE IN RIGHT HAND SIDE R
      PIVI=one/A(I)
      DO 8 L=K,NM,M
      LL=L+LT
      TB=PIVI*R(LL)
      R(LL)=R(L)
    8 R(L)=TB
!
!     IS ELIMINATION TERMINATED
      IF(K-M)9,19,19
!
!     ROW AND COLUMN INTERCHANGE AND PIVOT ROW REDUCTION IN MATRIX A.
!     ELEMENTS OF PIVOT COLUMN ARE SAVED IN AUXILIARY VECTOR AUX.
    9 LR=LST+(LT*(K+J-1))/2
      LL=LR
      L=LST
      DO 14 II=K,LEND
      L=L+II
      LL=LL+1
      IF(L-LR)12,10,11
   10 A(LL)=A(LST)
      TB=A(L)
      GO TO 13
   11 LL=L+LT
   12 TB=A(LL)
      A(LL)=A(L)
   13 AUX(II)=TB
   14 A(L)=PIVI*TB
!
!     SAVE COLUMN INTERCHANGE INFORMATION
      A(LST)=LT
!
!     ELEMENT REDUCTION AND SEARCH FOR NEXT PIVOT
      PIV=zero
      LLST=LST
      LT=0
      DO 18 II=K,LEND
      PIVI=-AUX(II)
      LL=LLST
      LT=LT+1
      DO 15 LLD=II,LEND
      LL=LL+LLD
      L=LL+LT
   15 A(L)=A(L)+PIVI*A(LL)
      LLST=LLST+II
      LR=LLST+LT
      TB=ABS(A(LR))
      IF(TB-PIV.le.zero)goto 17
   16 PIV=TB
      I=LR
      J=II+1
   17 DO 18 LR=K,NM,M
      LL=LR+LT
   18 R(LL)=R(LL)+PIVI*R(LR)
!     END OF ELIMINATION LOOP
!
!
!     BACK SUBSTITUTION AND BACK INTERCHANGE
   19 IF(LEND)24,23,20
   20 II=M
      DO 22 I=2,M
      LST=LST-II
      II=II-1
      L=A(LST)+half
      DO 22 J=II,NM,M
      TB=R(J)
      LL=J
      K=LST
      DO 21 LT=II,LEND
      LL=LL+1
      K=K+LT
   21 TB=TB-A(K)*R(LL)
      K=J+L
      R(J)=R(K)
   22 R(K)=TB
   23 RETURN
!
!
!     ERROR RETURN
   24 IER=-1
      RETURN
      END
