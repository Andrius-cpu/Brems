C This program is a multiple-precision version of the subroutine F3J from the
C NBS Technical Note "Fortran Programs for the Calculation Of Wigner 3j, 6j,
C and 9j Coefficients For Angular Momenta <= 80" (1966) by R. S. Caswell and
C L. C. Maximon.
	 FUNCTION F3J_QP_MP(JD1,JD2,JD3,MD1,MD2,MD3,FL,sz,ndp)
	 use quadruple_precision
	 use mpmodule
C	 F3J VERSION II FORTRAN IV
	 implicit none
	 COMMON/NCL/ NCALL
	 integer sz,MTRI(9),ndp,d_ndp,ndp_max
	 DOUBLE PRECISION FL(4*sz+2)
	 integer NCALL,N,J1,JD1,J2,JD2,J3,JD3,M1,MD1,M2,MD2,M3,MD3,I,I1
	 integer KMIN,KMAX,MINI,MIN2,MIN3,MIN4,MIN5,K,NUM,MAX1,MAX2,cur,next(2)
	 integer d_ndp_min
	 data ndp_max/300/,d_ndp_min/30/,next/2,1/
	 type (quad) UK,S ! 1 - sum of positive terms, 2 - sum of negative terms
	 type (mp_real) UK_MP,S_MP,S_err_MP,zero,one
	 double precision FN,DELOG,ULOG,PLOG,P,F3J_QP_MP
	 double precision S_err_init,S_err,err_fact,err_fact2,UK_abs
	 J1=JD1
	 J2=JD2
	 J3=JD3
	 M1=MD1
	 M2=MD2
	 M3=MD3
	 if (M1.eq.0.and.M2.eq.0.and.M3.eq.0.and.mod((J1+J2+J3)/2,2).ne.0) then
		 F3J_QP_MP=0d0
		 ndp=0
		 return
	 end if
C	 DETERMINE WHETHER TO CALCULATE FL(N) S
	 IF(NCALL+1867)5,15,5
5	 NCALL=-1867
	 FL(1)=0.D0
	 FL(2)=0.D0
	 DO 50 N=3,4*sz+2
	 FN=N-1
50	 FL(N)=FL(N-1)+DLOG(FN)
15	 I=J1+J2-J3
	 I1=I/2
	 IF(I-2*I1) 1000,1010,1000
1010	 MTRI(1)=I1
	 I=J1-J2+J3
	 I1=I/2
	 IF(I-2*I1) 1000,1020,1000
1020	 MTRI(2)=I1
	 I=-J1+J2+J3
	 I1=I/2
	 IF(I-2*I1) 1000,1030,1000
1030	 MTRI(3)=I1
	 IF(M1+M2+M3) 1000,1040,1000
1040	 I=J1+M1
	 I1=I/2
	 IF(I-2*I1) 1000,1050,1000
1050	 MTRI(4)=I1
	 MTRI(5)=(J1-M1)/2
	 I=J2+M2
	 I1=I/2
	 IF(I-2*I1) 1000,1060,1000
1060	 MTRI(6)=I1
	 MTRI(7)=(J2-M2)/2
	 I=J3+M3
	 I1=I/2
	 IF(I-2*I1) 1000,1070,1000
1070	 MTRI(8)=I1
	 MTRI(9)=(J3-M3)/2
	 DO 30 N=1,9
	 IF(MTRI(N)) 1000,30,30
30	 CONTINUE
	 IF (J3-J2+M1) 40,45,45
40	 KMIN=-J3+J2-M1
	 GO TO 60
45	 KMIN=0
60	 IF(-J3+J1+M2-KMIN) 80,80,70
70	 KMIN=-J3+J1+M2
80	 KMIN=KMIN/2
	 IF(J2-J3+M1) 90,100,100
90	 KMAX=J1+J2-J3
	 GO TO 110
100	 KMAX=J1-M1
110	 IF(J2+M2-KMAX) 120,130,130
120	 KMAX=J2+M2
130	 KMAX=KMAX/2
	 MINI=MTRI(1)-KMIN+1
	 MIN2=MTRI(5)-KMIN+1
	 MIN3=MTRI(6)-KMIN+1
	 MIN4=(J3-J2+M1)/2+KMIN
	 MIN5=(J3-J1-M2)/2+KMIN
	 KMAX=KMAX-KMIN
	 MAX1=MAX(IABS(MINI-1),IABS(MIN2-1),IABS(MIN3-1))
	 MAX1=MAX(MAX1,IABS(MINI-KMAX),IABS(MIN2-KMAX),IABS(MIN3-KMAX))
	 MAX2=MAX(IABS(KMIN+1),IABS(MIN4+1),IABS(MIN5+1))
	 MAX2=MAX(MAX2,IABS(KMIN+KMAX),IABS(MIN4+KMAX),IABS(MIN5+KMAX))
	 IF (MAX1.le.1290.and.MAX2.le.1290) then
		err_fact2=3d0
	 ELSE IF (MAX1.le.1290.and.MAX2.gt.1290.
	1	  or.MAX1.gt.1290.and.MAX2.le.1290) then
		err_fact2=4d0
	 ELSE
		err_fact2=5d0
	 END IF
	 ndp=30
	 S=quad(1d0,0d0)
	 S_err=0d0
	 IF(KMAX) 165,165,155
155	 err_fact=1d-30
C	 SUM SERIES IN QUADRUPLE PRECISION
	 cur=1
	 UK=quad(1D0,0D0)
	 DO 160 K=1,KMAX
	 cur=next(cur)
	 UK=-UK*((MINI-K)*(MIN2-K))*(MIN3-K)/((KMIN+K)*(MIN4+K))/(MIN5+K)
	 UK_abs=dabs(UK%hi)
	 if (UK_abs.gt.1d170) exit
	 S_err=S_err+(err_fact*UK%hi)**2*K
160	 S=S+UK
	 zero=MPREAL('0.d0')
	 one=MPREAL('1.d0')
	 if (K.gt.KMAX) then ! no floating-point overflow using QP
		 S_err_init=dsqrt(5d0*S_err)
		 if (S%hi.ne.0d0.and.S_err_init.gt.dabs(1d-17*S%hi)) then
			S_err=dsqrt(err_fact2*S_err)
			d_ndp=max0(d_ndp_min,idnint(dlog10(S_err/dabs(1d-17*S%hi))))
!			if (ndp+d_ndp.gt.ndp_max) d_ndp=ndp_max-ndp
		 else
			S_err=S_err_init
			d_ndp=0
		 end if
		 S_err_MP=MPREALD(S_err)
	 else ! floating-point overflow using QP
		 S_err_MP=zero
		 d_ndp=d_ndp_min-1
	 end if
	 do while (d_ndp.gt.0) ! recalculate using multiple precision
		 ndp=ndp+d_ndp
		 err_fact=err_fact*1d1**(-d_ndp)
		 if (d_ndp.ge.d_ndp_min) S_err_MP=S_err_MP*MPREALD(1d1**(-d_ndp))
		 call mpsetprec(ndp)
		 cur=1
		 UK_MP=one
		 S_MP=one
		 IF (MAX1.le.1290.and.MAX2.le.1290) then
		 DO 161 K=1,KMAX
		 cur=next(cur)
		 UK_MP=-UK_MP*
	1		((MINI-K)*(MIN2-K)*(MIN3-K))/((KMIN+K)*(MIN4+K)*(MIN5+K))
		 if (d_ndp.lt.d_ndp_min) S_err_MP=S_err_MP+UK_MP**2*K
161		 S_MP=S_MP+UK_MP
		 ELSE IF (MAX1.le.1290.and.MAX2.gt.1290) then
		 DO 162 K=1,KMAX
		 cur=next(cur)
		 UK_MP=-UK_MP*
	1		((MINI-K)*(MIN2-K)*(MIN3-K))/((KMIN+K)*(MIN4+K))/(MIN5+K)
		 if (d_ndp.lt.d_ndp_min) S_err_MP=S_err_MP+UK_MP**2*K
162		 S_MP=S_MP+UK_MP
		 ELSE IF (MAX1.gt.1290.and.MAX2.le.1290) then
		 DO 163 K=1,KMAX
		 cur=next(cur)
		 UK_MP=-UK_MP*
	1		((MINI-K)*(MIN2-K))*(MIN3-K)/((KMIN+K)*(MIN4+K)*(MIN5+K))
		 if (d_ndp.lt.d_ndp_min) S_err_MP=S_err_MP+UK_MP**2*K
163		 S_MP=S_MP+UK_MP
		 ELSE
		 DO 164 K=1,KMAX
		 cur=next(cur)
		 UK_MP=-UK_MP*
	1		((MINI-K)*(MIN2-K))*(MIN3-K)/((KMIN+K)*(MIN4+K))/(MIN5+K)
		 if (d_ndp.lt.d_ndp_min) S_err_MP=S_err_MP+UK_MP**2*K
164		 S_MP=S_MP+UK_MP
		 END IF
		 if (d_ndp.lt.d_ndp_min) then
			 S_err_MP=sqrt(S_err_MP*MPREALD(err_fact2))*MPREALD(err_fact)
		 end if
		 d_ndp=0
		 if (S_MP.ne.zero.and.S_err_MP.gt.abs(MPREALD(1d-17)*S_MP)) then
				d_ndp=max0(d_ndp_min,
	1						idnint(dlog10(dble(S_err_MP/abs(MPREALD(1d-17)*S_MP)))))
				if (ndp+d_ndp.gt.ndp_max) d_ndp=ndp_max-ndp
		 end if
	 end do
	 if (ndp.le.30.and.S_err.gt.dabs(S%hi)) then
		 F3J_QP_MP=0d0
		 return
	 else if (ndp.gt.30) then
		 if (S_err_MP.gt.abs(S_MP)) then
			F3J_QP_MP=0d0
			return
		 end if
	 end if
C	 CALCULATE DELTA FUNCTIONS
165	 DELOG=0.D0
	 DO 170 N=1,9
	 NUM=MTRI(N)
170	 DELOG=DELOG+FL(NUM+1)
	 NUM=(J1+J2+J3)/2+2
	 DELOG=0.5D0*(DELOG-FL(NUM))
	 ULOG=-FL(KMIN+1)-FL(MINI)-FL(MIN2)-FL(MIN3)-FL(MIN4+1)-FL(MIN5+1)
	 PLOG=DELOG+ULOG
	 P=DEXP(PLOG)
	 if (ndp.le.30) then
		 F3J_QP_MP=P*S%hi
	 else
		 F3J_QP_MP=MPREALD(P)*S_MP
	 end if
	 NUM=KMIN+(J1-J2-M3)/2
	 IF(MOD(NUM,2)) 180,190,180
180	 F3J_QP_MP=-F3J_QP_MP
190	 CONTINUE
	 GO TO 2000
1000	 ndp=1
	 F3J_QP_MP=0.D0
2000	 RETURN
	 END
