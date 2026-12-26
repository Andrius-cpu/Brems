!****************************************************************************
!
! Copyright (C) 2020 - 2023 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!****************************************************************************
!
subroutine FitExp(Z,ion_V,R_atom_max,nexp_min,nexp_max,rmax_R_atom_ratio_min,rmax_R_atom_ratio_max,nTries_rmax,V_max_large_r_max_ratio,nTaylorCoefs_max,dirV,dirV_aux,fn_V,r_spline,file_r_spline,file_Taylor)
use quadruple_precision
implicit none
external dummy_subroutine_QP
double precision R_atom_max,R_atom_max0,r_spline,r_spline_bak
integer Z,IV,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nTaylorCoefs_max,nexp,i
character(256) dirV,dirV_aux,fn_V,file_r_spline,file_Taylor
complex*16 a_, b_, normFact1_, normFact2_
logical Q_factor_calculated
double precision ion_V,ds1(0:200),ds2(0:200),ds3(0:200),Va(0:3,4999)
double precision bp(0:5000),Q_fact_terms(0:5001),bp_incr
integer nr,nbp,ibp,ibp0,i_spline
double precision pi_, e_log10, alpha, E_,E1_,ZA,y_,gam_
double precision ion,factor(200),factor_lo(200),expn(200),expn_lo(200),err_factor(200),Q_factor,R_a,tol_V,r_tol_V
integer nterms_max_,k
common/CONST0/ pi_, e_log10, alpha, nterms_max_
COMMON/CONST00/ E_,E1_,k, IV, ZA, a_,b_, y_,gam_, normFact1_,normFact2_, R_a
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
double precision wt_hi(0:5000),wt_lo(0:5000),V_array(0:5000),y_err(0:5000),v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt
type (quad) wt
common/const3/ ibp,nbp,bp,V_array,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs2/ ds1,ds2,ds3,Va

integer n,nexp_min,nexp_max,n_opt,m,m_opt,nFit,n_fitted
double precision rmin,rmax,rmax_R_atom_ratio,rmax_R_atom_ratio_min,rmax_R_atom_ratio_max,rmax_R_atom_ratio_incr
integer :: ier,size,ftell,i_abs,i_abs0,i_abs_diff,i_rel,i_rel0,i_rel_diff,j,nTries_rmax
double precision r_char(200),r,V_max_large_r,V_test,TaylorCoefs(0:200),V_ref,V_appr(0:5000),V_appr_err(0:5000),SSE_wt,SSE
double precision sum_fact,sum_fact_norm,factor_opt(200),factor_opt_lo(200),factor_opt_norm(200),dev,rmsDev,maxAbsDev,maxRelDev,maxRelDev_opt
double precision maxAbsDev0,maxRelDev0,rmsDev0,V_max_large_r0,V_max_large_r_max_ratio,sum_fact0
double precision maxAbsDev_diff,maxRelDev_diff,rmsDev_diff,V_max_large_r_diff
logical init_LinReg,init_wt
logical signChange
character(256) factor_str,exp_str
character(7) fn
double precision elapsed,elapsed_CPU,timeOfCall

if (R_atom_max<=0d0) then
	print '(A)', 'Input error: illegal value of parameter "R_atom_max".'
	print *
	stop
end if
if (nexp_min<2.or.nexp_min>200) then
	print '(A)', 'Input error: illegal value of the minimum number of exponential terms "nexp_min".'
	print *
	stop
end if
if (nexp_max<nexp_min.or.nexp_max<2.or.nexp_max>200) then
	print '(A)', 'Input error: illegal value of the maximum number of exponential terms "nexp_max".'
	print *
	stop
end if
if (rmax_R_atom_ratio_min<=0d0.or.rmax_R_atom_ratio_min>=1d0) then
	print '(A)', 'Input error: illegal value of parameter "rmax_R_atom_ratio_min".'
	print *
	stop
end if
if (rmax_R_atom_ratio_max<rmax_R_atom_ratio_min.or.rmax_R_atom_ratio_max<=0d0.or.rmax_R_atom_ratio_max>=1d0) then
	print '(A)', 'Input error: illegal value of parameter "rmax_R_atom_ratio_max".'
	print *
	stop
end if
if (nTries_rmax<1) then
	print '(A)', 'Input error: illegal value of parameter "nTries_rmax".'
	print *
	stop
end if
if (rmax_R_atom_ratio_max==rmax_R_atom_ratio_min) nTries_rmax=1
if (V_max_large_r_max_ratio<1d0) then
	print '(A)', 'Input error: illegal value of parameter "V_max_large_r_max_ratio".'
	print *
	stop
end if
if (nTaylorCoefs_max>200) then
	print '(A)', 'Input error: illegal value of parameter "nTaylorCoefs_max".'
	print *
	stop
end if

pi_=3.1415926535897932384626433832795d0
alpha=1d0/137.0359991d0
ZA=Z*alpha

IV=3
Taylor=0
tol_V=1d0
V_scr_0=1
call INITIALIZE(dirV,dirV_aux,fn_V,Z,ion_V,r_spline,file_r_spline,file_Taylor,rmin,rmax,nr,tol_V,r_tol_V)
r_spline_bak=r_spline
r_spline=0d0
call INITIALIZE(dirV,dirV_aux,fn_V,Z,ion_V,r_spline,file_r_spline,file_Taylor,rmin,rmax,nr,tol_V,r_tol_V)
r_spline=r_spline_bak
do i=1,nbp
	if (r_spline/bp(i)-1d0<1d-14) exit
end do
if (r_spline/bp(i)-1d0<-1d-14) then
	print '(A)', 'Error: the value of parameter "r_spline" is not equal to any of the radial breakpoints specified in the table of V values.'
	print *
	stop
end if
i_spline=i
do i=nbp+1,nbp+10
	V_array(i)=f_opt*dexp(slope_opt*bp(i))
end do

R_atom_max0=R_atom_max
if (R_atom_max<1d0) then
	do i=1,nbp+10
		if (V_array(i)<R_atom_max) exit
	end do
	if (i>1.and.i<=nbp+10) then
		R_atom_max=bp(i-1)+(bp(i)-bp(i-1))*dlog(R_atom_max/V_array(i-1))/dlog(V_array(i)/V_array(i-1))
	else
		R_atom_max=bp(min(i,nbp+10))
	end if
end if

do ibp=1,nbp+10
	if (bp(ibp)>R_atom_max*(1d0+1d-12)) exit
end do
ibp=min(ibp,nbp+10)

R_atom_max=bp(ibp)
if (R_atom_max0<1d0.and.V_array(ibp)>R_atom_max0) then
	R_atom_max0=dlog(R_atom_max0/f_opt)/slope_opt
	if (R_atom_max0<0d0) stop 'Error: the extrapolated value of R_atom_max is negative.'
	if (R_atom_max0<1d0) stop 'Error: the extrapolated value of R_atom_max is too small.'
end if
if (R_atom_max0>=1d0.and.R_atom_max<0.99d0*R_atom_max0) then ! possible only when ibp=nbp+10
	ibp0=ibp
	ibp=ibp0+idnint((R_atom_max0/R_atom_max-1d0)*ibp0)
	if (ibp<ibp0) stop 'Error: the number of radial breakpoints is too large.'
	if (ibp>5000) ibp=5000
	if (ibp>ibp0) then
		if (ibp>ibp0+100) ibp=ibp0+100
		bp_incr=(R_atom_max0-R_atom_max)/(ibp-ibp0)
		do i=ibp0+1,ibp
			bp(i)=bp(ibp0)+(i-ibp0)*bp_incr
			V_array(i)=f_opt*dexp(slope_opt*bp(i))
		end do
		R_atom_max=bp(ibp)
	end if
end if

do i=0,ibp
	wt=quad(1d0,0d0)/quad(V_array(i),0d0)**2
	wt_hi(i)=wt%hi
	wt_lo(i)=wt%lo
end do

rmax_R_atom_ratio_incr=0d0
if (nTries_rmax>1) rmax_R_atom_ratio_incr=(rmax_R_atom_ratio_max-rmax_R_atom_ratio_min)/(nTries_rmax-1)

call SaveCurTime()
print '(''Number of parameter sets ='',F13.0)', dble(nTries_rmax)*(nexp_max-nexp_min+1)
print *
call AdjustStartTime()
k=0

call SetStartTime(1)
timeOfCall=0d0

nFit=0
do m=1,nTries_rmax
	rmax_R_atom_ratio=rmax_R_atom_ratio_min+(m-1)*rmax_R_atom_ratio_incr
	rmax=rmax_R_atom_ratio*R_atom_max
	do n=nexp_min,nexp_max
		rmin=rmax/n
		do i=1,n
			r_char(i)=i*rmin
			expn(i)=1d0/r_char(i)
		end do
		k=k+1
		call GetElapsedTime(1,elapsed,elapsed_CPU)
		if (elapsed_CPU-timeOfCall>=5d0) then
			call SaveCurTime()
			print '(F10.1,'' s:'',I10,''  ('',F5.1,'' % done)'')', elapsed,k,1d2*(k-1)/nTries_rmax/(nexp_max-nexp_min+1)
			call AdjustStartTime()
			timeOfCall=elapsed_CPU
		end if
		init_LinReg=.true.
		call LinReg_QP(bp,V_array,wt_hi,wt_lo,.false.,y_err,ibp+1,1,ibp+1,n,2,dummy_subroutine_QP,n,expn,.true.,sum_fact0,factor_opt,factor_opt_lo,err_factor,&
			V_appr,V_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev0,i_abs0,maxRelDev0,i_rel0,.false.,.false.,.false.,init_LinReg,init_wt,ier)
		if (ier/=0) cycle
		call PostProcessing(bp,ibp+1,factor_opt,factor_opt_lo,n,expn,R_atom_max,nTaylorCoefs_max,V_max_large_r0,signChange,TaylorCoefs,r_spline,V_ref)
		if (V_max_large_r0>V_max_large_r_max_ratio*V_array(ibp).or.signChange) cycle
		i_abs0=i_abs0-1
		i_rel0=i_rel0-1
		sum_fact=0d0
		do i=1,n
			sum_fact=sum_fact+factor_opt(i)
		end do
		do i=1,n
			factor_opt_norm(i)=factor_opt(i)/sum_fact
		end do
		maxRelDev=0d0
		do i=0,ibp
			dev=0d0
			do j=1,n
				dev=dev+factor_opt_norm(j)*dexp(-expn(j)*bp(i))
			end do
			dev=dev/V_array(i)-1d0
			if (dabs(dev)>dabs(maxRelDev)) maxRelDev=dev
		end do
		nFit=nFit+1
!		if (nFit==1.or.dmax1(dabs(maxRelDev0),dabs(maxRelDev))<maxRelDev_opt) then
!			maxRelDev_opt=dmax1(dabs(maxRelDev0),dabs(maxRelDev))
		if (nFit==1.or.dabs(maxRelDev0)<maxRelDev_opt) then
			maxRelDev_opt=dabs(maxRelDev0)
			m_opt=m
			n_opt=n
		end if
	end do
end do
call SaveCurTime()
if (timeOfCall>0d0) print *
call AdjustStartTime()
if (nFit==0) stop 'Fitting error.'

m=m_opt
n=n_opt
call SaveCurTime()
print '(''Number of successful fits:'',i9,'' (out of'',i9,'').'')',nFit,nTries_rmax*(nexp_max-nexp_min+1)
call AdjustStartTime()
if (nFit>1) then
	rmax_R_atom_ratio=rmax_R_atom_ratio_min+(m-1)*rmax_R_atom_ratio_incr
	rmax=rmax_R_atom_ratio*R_atom_max
	rmin=rmax/n
	do i=1,n
		r_char(i)=i*rmin
		expn(i)=1d0/r_char(i)
	end do
	init_LinReg=.true.
	call LinReg_QP(bp,V_array,wt_hi,wt_lo,.false.,y_err,ibp+1,1,ibp+1,n,2,dummy_subroutine_QP,n,expn,.true.,sum_fact0,factor_opt,factor_opt_lo,err_factor,&
		V_appr,V_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev0,i_abs0,maxRelDev0,i_rel0,.false.,.false.,.false.,init_LinReg,init_wt,ier)
	if (ier/=0) stop 'Fitting error.'
	call PostProcessing(bp,ibp+1,factor_opt,factor_opt_lo,n,expn,R_atom_max,nTaylorCoefs_max,V_max_large_r0,signChange,TaylorCoefs,r_spline,V_ref)
	if (V_max_large_r0>V_max_large_r_max_ratio*V_array(ibp).or.signChange) stop 'Fitting error.'
	i_abs0=i_abs0-1
	i_rel0=i_rel0-1
	sum_fact=0d0
	do i=1,n
		sum_fact=sum_fact+factor_opt(i)
	end do
	do i=1,n
		factor_opt_norm(i)=factor_opt(i)/sum_fact
	end do
end if
sum_fact_norm=0d0
do i=1,n
	sum_fact_norm=sum_fact_norm+factor_opt_norm(i)
end do
rmsDev0=dsqrt(SSE_wt/(ibp+1))
call SaveCurTime()
print '(''N ='',i3,'', r_char_max/R_atom_max ='',1pE25.17,'', R_atom_max ='',1pE25.17)', n,rmax_R_atom_ratio,R_atom_max
print '(''Sum of factors: initial ='',1pE25.17,'', final ='',1pE25.17,'', final normalized ='',1pE25.17)',sum_fact0,sum_fact,sum_fact_norm
call AdjustStartTime()
open(11,file='FittingResults.txt')
write(11,'(i3)')n
do i=1,n
	write(11,'(i3,3X,1pE25.17,1X,E25.17)') i,factor_opt_norm(i),r_char(i)
end do
close(11)

maxAbsDev=0d0
maxRelDev=0d0
i_abs=0
i_rel=0
SSE=0d0
do i=0,ibp
	dev=0d0
	do j=1,n
		dev=dev+factor_opt_norm(j)*dexp(-expn(j)*bp(i))
	end do
	dev=dev-V_array(i)
	if (dabs(dev)>dabs(maxAbsDev)) then
		maxAbsDev=dev
		i_abs=i
	end if
	dev=dev/V_array(i)
	if (dabs(dev)>dabs(maxRelDev)) then
		maxRelDev=dev
		i_rel=i
	end if
	SSE=SSE+dev*dev
end do
rmsDev=dsqrt(SSE/(ibp+1))
V_max_large_r=0d0
do i=1,1000
	r=R_atom_max+(9d0*R_atom_max/999)*(i-1)
	V_test=0d0
	do j=1,n
		V_test=V_test+factor_opt_norm(j)*dexp(-expn(j)*r)
	end do
	if (dabs(V_test)>V_max_large_r) V_max_large_r=dabs(V_test)
end do

maxAbsDev_diff=maxAbsDev-maxAbsDev0
i_abs_diff=i_abs-i_abs0
maxRelDev_diff=maxRelDev-maxRelDev0
i_rel_diff=i_rel-i_rel0
rmsDev_diff=rmsDev-rmsDev0
V_max_large_r_diff=V_max_large_r-V_max_large_r0

open(12,file='FitData_all.txt',position='APPEND')
size=ftell(12)
if (size==0) then
	write(12,'(A3,5X,A3,2X,A25,5X,A25,  5X,A15,1X,A15,2X,A15,2X,A15,2X,A9,  5X,A15,1X,A15,5X,A25,1X,A25,1X,A25,  2(5X,A15,1X,A15,2X,A15,2X,A15,2X,A9,1X,A6),5X)',ADVANCE='NO')&
		'Z','N','r_char_max/R_atom_max','R_atom_max',  'rmsDev_QP','rmsDev_diff','V_last','r_last','nPnt',&
		'V_max_large_r','V_max_l_r_diff','sum_fact_QP','sum_fact','sum_fact_norm',&
		'MaxRelDev_QP','MaxRelDev_diff','V[maxRelDev]','r[maxRelDev]','n[maxRel]','n_diff',&
		'MaxAbsDev_QP','MaxAbsDev_diff','V[maxAbsDev]','r[maxAbsDev]','n[maxAbs]','n_diff'
	do i=1,nexp_max
		if (i<10) then
			write(factor_str,'(''factor'',I1)')i
			write(exp_str,'(''exp'',I1)')i
		else if (i<100) then
			write(factor_str,'(''factor'',I2)')i
			write(exp_str,'(''exp'',I2)')i
		else
			write(factor_str,'(''factor'',I3)')i
			write(exp_str,'(''exp'',I3)')i
		end if
		write(12,'(3X,A25,1X,A25)',ADVANCE='NO')trim(factor_str),trim(exp_str)
	end do
	write(12,*)
end if
open(13,file='FitData.txt',position='APPEND')
size=ftell(13)
if (size==0) then
	write(13,'(A3,5X,A3,2X)',ADVANCE='NO') 'Z','N'
	do i=1,nexp_max
		if (i<10) then
			write(factor_str,'(''factor'',I1)')i
			write(exp_str,'(''exp'',I1)')i
		else if (i<100) then
			write(factor_str,'(''factor'',I2)')i
			write(exp_str,'(''exp'',I2)')i
		else
			write(factor_str,'(''factor'',I3)')i
			write(exp_str,'(''exp'',I3)')i
		end if
		write(13,'(3X,A25,1X,A25)',ADVANCE='NO')trim(factor_str),trim(exp_str)
	end do
	write(13,*)
end if
open(14,file='FitData_lo.txt',position='APPEND')
size=ftell(14)
if (size==0) then
	write(14,'(A3,5X,A3,2X)',ADVANCE='NO') 'Z','N'
	do i=1,nexp_max
		if (i<10) then
			write(factor_str,'(''factor'',I1)')i
			write(exp_str,'(''exp'',I1)')i
		else if (i<100) then
			write(factor_str,'(''factor'',I2)')i
			write(exp_str,'(''exp'',I2)')i
		else
			write(factor_str,'(''factor'',I3)')i
			write(exp_str,'(''exp'',I3)')i
		end if
		write(14,'(3X,A25,1X,A25)',ADVANCE='NO')trim(factor_str),trim(exp_str)
	end do
	write(14,*)
end if
write(12,'(I3,5X,I3,2X,1pE25.17,5X,E25.17,  5X,E15.7,1X,E15.7,2X,E15.7,2X,E15.7,2X,I9,  5X,E15.7,1X,E15.7,5X,E25.17,1X,E25.17,1X,E25.17,  2(5X,E15.7,1X,E15.7,2X,E15.7,2X,E15.7,2X,I9,1X,I6),5X)',ADVANCE='NO')&
	Z,n,rmax_R_atom_ratio,R_atom_max,  rmsDev,rmsDev_diff,V_array(ibp),bp(ibp),ibp,&
	V_max_large_r,V_max_large_r_diff,sum_fact0,sum_fact,sum_fact_norm,&
	maxRelDev0,maxRelDev_diff,V_array(i_rel),bp(i_rel),i_rel,i_rel_diff,&
	maxAbsDev0,maxRelDev_diff,V_array(i_abs),bp(i_abs),i_abs,i_abs_diff
write(13,'(I3,5X,I3,2X)',ADVANCE='NO') Z,n
write(14,'(I3,5X,I3,2X)',ADVANCE='NO') Z,n
do i=1,n
	write(12,'(3X,1pE25.17,1X,E25.17)',ADVANCE='NO') factor_opt_norm(i),expn(i)
	write(13,'(3X,1pE25.17,1X,E25.17)',ADVANCE='NO') factor_opt(i),expn(i)
	write(14,'(3X,1pE25.17,1X,E25.17)',ADVANCE='NO') factor_opt_lo(i),0d0
end do
write(12,*)
write(13,*)
write(14,*)
close(12)
close(13)
close(14)
call SaveCurTime()
print '(''maxRelDev0 ='',1pE15.7,'', maxRelDev ='',E15.7,'', maxRelDev_diff ='',E15.7)', maxRelDev0,maxRelDev,maxRelDev_diff
call AdjustStartTime()

if (Z<10) then
	write(fn,'(i1,''.txt'')') Z
else if (Z<100) then
	write(fn,'(i2,''.txt'')') Z
else
	write(fn,'(i3,''.txt'')') Z
end if
open(15,file=fn)
write(15,'(''            r                  -Z*alpha*V/r                   V'')') 
do i=1,ibp
	write(15,'(1pE24.17,1X,E24.17,1X,E24.17)') bp(i),-ZA/bp(i)*V_appr(i),V_appr(i)
end do
close(15)

if (nTaylorCoefs_max<0) stop

open(16,file='TaylorCoefs.txt',position='APPEND')
size=ftell(16)
if (size==0) then
	write(16,'(A3,5X,A25,2X,A25,5X,A6,2X)',ADVANCE='NO') 'Z','r_ref','V_ref','nterms'
	do i=0,nTaylorCoefs_max
		if (i<10) then
			write(factor_str,'(''coef'',I1)')i
		else if (i<100) then
			write(factor_str,'(''coef'',I2)')i
		else
			write(factor_str,'(''coef'',I3)')i
		end if
		write(16,'(3X,A25)',ADVANCE='NO')trim(factor_str)
	end do
	write(16,*)
end if
write(16,'(I3,5X,1pE25.17,2X,E25.17,5X,I6,2X)',ADVANCE='NO') Z,r_spline,V_appr(i_spline),nTaylorCoefs_max
do i=0,nTaylorCoefs_max
	write(16,'(3X,1pE25.17)',ADVANCE='NO') TaylorCoefs(i)
end do
write(16,*)
close(16)

return
end

subroutine PostProcessing(x_DP,n,r_hi,r_lo,m,parms_DP,x_test_min,nTaylorCoefs,y_max_large_x,signChange,TaylorCoefs,x_ref_DP,y_ref)
use quadruple_precision
implicit none
integer n,m,nTaylorCoefs,i,j
double precision x_DP(*),r_hi(*),r_lo(*),parms_DP(m),TaylorCoefs(0:200),x_ref_DP,y_ref
type (quad) x(n),r(m),parms(m),zero,one

type (quad) y_test,x_test,y_test_prev,x_ref
double precision x_test_min,y_max_large_x

type(quad) factorial_inv,power(200),coef0,coef

logical signChange

zero=quad(0d0,0d0)
one=quad(1d0,0d0)
do i=1,n
	x(i)=quad(x_DP(i),0d0)
end do
do i=1,m
	parms(i)=quad(parms_DP(i),0d0)
	r(i)=quad(r_hi(i),r_lo(i))
end do
x_ref=quad(x_ref_DP,0d0)

y_max_large_x=0d0
signChange=.false.
do i=1,1000
	x_test=quad(x_test_min+(9d0*x_test_min/999)*(i-1),0d0)
	y_test=zero
	do j=1,m
		y_test=y_test+r(j)*exp(-parms(j)*x_test)
	end do
	if (dabs(y_test%hi)>y_max_large_x) y_max_large_x=dabs(y_test%hi)
	if (i>1.and.y_test%hi*y_test_prev%hi<=0d0) signChange=.true.
	y_test_prev=y_test
end do

if (nTaylorCoefs<0) return
coef=zero
do j=1,m
	coef=coef+r(j)
end do
TaylorCoefs(0)=coef%hi
factorial_inv=quad(1d100,0d0)
power=one
do i=1,nTaylorCoefs
	factorial_inv=factorial_inv/i
	coef0=zero
	do j=1,m
		power(j)=-power(j)*parms(j)
		coef0=coef0+r(j)*power(j)
	end do
	coef=coef0*factorial_inv*quad(1d-100,0d0)
	TaylorCoefs(i)=coef%hi
end do
y_test=zero
do j=1,m
	y_test=y_test+r(j)*exp(-parms(j)*x_ref)
end do
y_ref=y_test%hi

return
end
