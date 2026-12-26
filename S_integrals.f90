!****************************************************************************
!
! Copyright (C) 2017 - 2025 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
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
FUNCTION PHASE_CORRECTION(r,p)
use quadruple_precision
IMPLICIT NONE
double precision r,p,pr,Q,E_,E1,ZA,y,gam,de1,de_1,PHASE_CORRECTION
double precision ion, factor(200), expn(200), factor_lo(200), expn_lo(200), Q_factor, R_a
type (quad) factor_QP(200),expn_QP(200),value_QP,value2_QP
double precision V(5000),v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt
complex*16 a(1), b(1), normFact1, normFact2
integer V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,k,IV,i,j,nTaylorCoefs,nexp
logical Q_factor_calculated
COMMON/CONST00/ E_,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
common/V_parms_QP/ factor_QP, expn_QP
integer ibp,nbp
double precision bp(0:5000),Q_fact_terms(0:5001),x,ds(0:200)
common/const3/ ibp,nbp,bp,V,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs1/ ds
pr=p*r
if (IV==1.and.appr==1) then
	Q=y*dlog(2d0*pr)
else if (IV==2.and.appr==1) then ! exact interaction potential
	if (.not.Q_factor_calculated) then
		value_QP=quad(0d0,0d0)
		do j=1,nexp
			value2_QP=expn_QP(j)*r
			if (factor(j)/=0d0) value_QP=value_QP+factor_QP(j)*de1(value2_QP%hi)
		end do
		Q_factor=value_QP%hi
		Q_factor_calculated=.true.
	end if
	Q=-y*Q_factor
else
	if (.not.Q_factor_calculated) then
		if (ibp==1) then
			if (V_scr_0==0) then ! linear interpolation near r = 0
				Q_factor=-ds(0)*dlog(r)-ds(1)*r
			else if (IV==2) then ! appr = 2, 3, or 4
				value_QP=quad(0d0,0d0)
				do j=1,nexp
					value2_QP=expn_QP(j)*r
					if (factor(j)/=0d0) value_QP=value_QP+factor_QP(j)*de1(value2_QP%hi)
				end do
				Q_factor=value_QP%hi
			else if (expInterp==1) then ! exponential interpolation near r = 0
				if (expn(1)>0d0) then
					Q_factor=de1(expn(1)*r)
				else
					Q_factor=-dlog(r)
				end if
			else ! linear interpolation near r = 0
				Q_factor=-ds(0)*dlog(r)-ds(1)*r
			end if
		else if (ibp<=nbp) then ! cubic spline interpolation range
			i=ibp-1
			x=r-bp(i)
			Q_factor=-v0(i)*dlog(r)-v1(i)*x-v2(i)*x*x-v3(i)*x**3
		else if (IV==1) then
			Q_factor=-dlog(r)
		else if (IV==2.and.expExtrap==0) then ! appr = 2, 3, or 4
			value_QP=quad(0d0,0d0)
			do j=1,nexp
				value2_QP=expn_QP(j)*r
				if (factor(j)/=0d0) value_QP=value_QP+factor_QP(j)*de1(value2_QP%hi)
			end do
			Q_factor=value_QP%hi
		else if (slope_opt<0d0) then! exponential extrapolation to large r
			Q_factor=de_1(-slope_opt*r)
		else ! slope_opt=0
			Q_factor=-f_opt*dlog(r)
		end if
		Q_factor=Q_factor+Q_fact_terms(ibp)
		Q_factor_calculated=.true.
	end if
	Q=-y*Q_factor
end if
if (IV/=1.and.ion/=0d0) Q=ion*y*dlog(2d0*pr)+Q*(1d0-ion)
PHASE_CORRECTION=Q
return
END

! Subroutine FCT is called by DHPCG and UT
SUBROUTINE FCT(T,Y,YDOT)
IMPLICIT NONE
DOUBLE PRECISION T, Y(2),YDOT(2), E, E1, ZA, y_, gam, V, SCREENING_FUNCTION, R_a
INTEGER k, IV, nCalls, nCalls_FUNC
complex*16 a(1), b(1), normFact1, normFact2
COMMON/CONST00/ E,E1,k, IV, ZA, a,b, y_,gam, normFact1,normFact2, R_a
COMMON/COUNT/ nCalls, nCalls_FUNC
V=-ZA/T*SCREENING_FUNCTION(T)
YDOT(1)=-k*Y(1)/T+(E+1d0-V)*Y(2)
YDOT(2)=-(E1-V)*Y(1)+k*Y(2)/T
RETURN
END

! Subroutine OUTP is called by DHPCG
SUBROUTINE OUTP(T,Y,YDOT,IHLF,NDIM,PRMT)
IMPLICIT NONE
DOUBLE PRECISION T,Y(2),YDOT(2),PRMT(5)
INTEGER IHLF,NDIM
RETURN
END

function y_r_gam(y,r_gam_log,iexp_Y0,iexp)
IMPLICIT NONE
double precision y, r_gam_log, pi, e_log10, alpha, exp0, y_r_gam
integer nterms_max
integer(2) iexp_Y0,iexp
common/CONST0/ pi, e_log10, alpha, nterms_max
if (y>0d0) then
	exp0=e_log10*(dlog(y)+r_gam_log)+iexp_Y0
	iexp=idnint(exp0)
	y_r_gam=1d1**(exp0-iexp)
else
	exp0=e_log10*(dlog(-y)+r_gam_log)+iexp_Y0
	iexp=idnint(exp0)
	y_r_gam=-1d1**(exp0-iexp)
end if
return
end

function y_r_gam0(y,r_gam_log,iexp_Y0,iexp)
IMPLICIT NONE
double precision y, r_gam_log, pi, e_log10, alpha, exp0, y_r_gam0
integer nterms_max
integer(2) iexp_Y0,iexp
common/CONST0/ pi, e_log10, alpha, nterms_max
if (y>0d0) then
	exp0=e_log10*(dlog(y)+r_gam_log)+iexp_Y0
	iexp=idnint(exp0)
	y_r_gam0=1d1**exp0
else
	exp0=e_log10*(dlog(-y)+r_gam_log)+iexp_Y0
	iexp=idnint(exp0)
	y_r_gam0=-1d1**exp0
end if
return
end

subroutine adjust_delta(delta)
! Adjust delta so that it is between -pi and pi
implicit none
double precision delta, pi, e_log10, alpha
integer nterms_max
common/CONST0/ pi, e_log10, alpha, nterms_max
delta=DMOD(delta,2d0*pi)
if (delta>pi) then
	delta=delta-2d0*pi
else if (delta<-pi) then
	delta=delta+2d0*pi
end if
return
end

subroutine A_delta(u1,u2,A_norm,delta,BesselJ,BesselY,Q,ier)
use ieee_arithmetic
implicit none
integer ier
double precision u1,u2,A_norm,delta
double precision BesselJ(0:*),BesselY(0:*), E_,E1, ZA, y, gam, Q, R_a
double precision Bj_k,Bj_k1,By_k,By_k1, u1_adj,u2_adj, p,pr,factor_E,factor_E1,factor_E2,asymptFact2, r
double precision factor,A_plus,A_minus,pi_,e_log10,alpha
complex*16 a(1), b(1), normFact1, normFact2
integer k, IV, i_fact, nterms_max
common/CONST0/ pi_, e_log10, alpha, nterms_max
COMMON/CONST00/ E_,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
common/CONST_A_DELTA/ p,pr,factor_E,factor_E1,factor_E2,asymptFact2
r=pr/p
ier=0
if (k>0) then
	Bj_k=BesselJ(k)
	Bj_k1=BesselJ(k-1)
	By_k=BesselY(k)
	By_k1=BesselY(k-1)
else
	if (mod(k,2)==0) then
		i_fact=1
	else
		i_fact=-1
	end if
	Bj_k=i_fact*BesselY(-k-1)
	Bj_k1=-i_fact*BesselY(-k)
	By_k=-i_fact*BesselJ(-k-1)
	By_k1=i_fact*BesselJ(-k)
end if
u1_adj=u1/(r*factor_E1)
u2_adj=u2/(r*factor_E2)
factor=1d0/(By_k1*Bj_k-By_k*Bj_k1)
A_plus=factor*(u1_adj*By_k1-u2_adj*By_k)
A_minus=factor*(u1_adj*Bj_k1-u2_adj*Bj_k)
A_norm=dsqrt(A_plus*A_plus+A_minus*A_minus)
if (k>0) then
	delta=datan2(A_minus,A_plus)
else
	delta=datan2(-A_plus,A_minus)
end if
if (ieee_is_nan(delta).or.ieee_is_nan(A_norm)) then
	ier=1
	return
end if
delta=delta-Q ! decrement delta by the phase correction integral (which is negative)
call adjust_delta(delta)
return
end

subroutine S_integrals(sz,Z,T,Ep0,IV,Z_V,ion_V,rmin,rmax,nr,nterms_max,nterms_max_J,nmult_ratio,nterms3_max0,pr_transition,iExact,step,pr_incr,r_incr_max,nPoints,method,&
	i_data,pr_Bessel,Kmin,Kmax,isAbs0_K,k2_breakpoint_init,k2_step0_init,k2_step_last_init,lmin,lmax,lmax_MP,lmax_MP_ratio,l_interp1,l_step_incr,l_step_max,l_k2_thr,tol_A,tol_delta,&
	pr_transition2,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max,j_QP,j_file,Q_last,ndp,tol_test_a,iTestRun,iSkip,prefix,suffix,Ep00,r_fileName,prefix0,suffix0,dirV,dirV_aux,fn_V,r_spline,file_r_spline,file_Taylor,start_suffix,&
	Jtest_interval,Jtest_period,update_n,prefix_suffix_n,split_n,split_a,splitInfo,piece_n,piece_a,del_S_n,Ep00_specified,prefix0_specified,suffix0_specified,tm_n,tm_a,totalTime,S_file_version,program_version,program_timestamp)

use mpmodule
use quadruple_precision
implicit none
integer sz
EXTERNAL FCT, OUTP

interface
complex*16 FUNCTION CLOGAM (x)
complex*16 x			   
end FUNCTION CLOGAM
end interface

interface
double precision FUNCTION DLOGAM (x)
double precision x
end FUNCTION DLOGAM
end interface

interface
function nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
					iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
implicit none
integer nNonInterp,nS12(2),sz,Kmin(2),Kmax(2),Kmax_0(2),kmin1,kmin1_0,kmin2,kmin2_0
logical k2_used(-sz:sz)
integer iS1_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS1_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer iS2_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS2_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer l_interp1,l_step_incr,l_step_max,l_k2_thr
integer(2) nla1(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),nla2(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer(2), allocatable :: la1(:),la2(:)
logical isAbs_K(2)
end FUNCTION nNonInterp
end interface

interface
subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
end subroutine WriteErrorMessage
end interface

double precision R_atom,R_atom_prev,R_atom_delta,R_atom_delta_min,R_atom_delta_prev,R_a,r_tol_V,r,exp0,r_incr_max,r_incr_max2,pr_incr,V_0,V_1,r_log,r0_final,r2,dlog_r,A_range_max,delta_range_max
double precision delta,fcos,fsin,pr_incr_init,y1,y2,tol_delta,d_range(2),delta_test,Ep0,pr_Bessel,tol_A,r0_Kmax_p_min,tol_V,delta_V_max
double precision Q_last,r_fileName,r_spline,tm_n,tm_a,tm_t,totalTime,Z,ion_V,step_init,r_incr_max_init,pr_bessel_init,tol_A_init
double precision pr_transition2,tol_delta_init,pr_transition2_init,R_atom_init,delta_V_max_init,Q_last_init,Ep
double precision startTime(4),startTime_CPU(4),elapsed,elapsed_CPU,r_original,r0_min,asymptFact1_Rose,asymptFact2_Rose,fact,gam1_log,eta,gy_arg,delta00
common/start_time/ startTime,startTime_CPU
double precision Jtest_startTime,Jtest_startTime2,Jtest_duration(2),Jtest_duration_cur,Jtest_duration_tot(2)
double precision f,r_incr_max2_bak,factor_NC,prec_loss_thr,y1t_0_Escale,y2t_0_Escale,asymptFact1,asymptFact2
double precision exp0_fact,exp_fact(3,-sz:2*sz),y1t_0_Pratt,y2t_0_Pratt,delta_V_series_max,SCREENING_FUNCTION,r_incr,r_incr_NC,d_pr_test1,d_pr_test2
double precision r_last,r0_last,r_prev,PHASE_CORRECTION,timeOfCall,pr_test,pr_offset,pr_bak,Bj_k,Bj_k1,By_k,By_k1
double precision r_gam_log_prev,V,y1_0,y2_0,delta_r,y_r_gam,y_r_gam0,period,stepSize,r_now,corrFact,A_norm,avg_delta,avg_delta0
double precision diff_abs,diff_rel,diff,percent_done,r_incr_bak,r_incr2,r_bak,S_max,S_min,S_abs,diff2
double precision S1_num_maxdiff_abs,S1_num_maxdiff_rel,S2_num_maxdiff_abs,S2_num_maxdiff_rel,S1_maxdiff_abs,S1_maxdiff_rel,S2_maxdiff_abs,S2_maxdiff_rel
double precision err_test,rmin,rmax,tol_test_a,maxRelErr_a
integer iexp0,iRun,IV,V_scr_0,V_parms,appr,i_r_log,iZ,Z_V,nterms_max,nterms_max_J,nterms3_max0,nterms3_max,nterms3_max_prev,nterms3_max_cur,iExact,nPoints,method,j_QP,j_file,lmin,lmin_MP,lmax,lmax_MP,lmin_file,iTestRun,iSkip,start_suffix,&
	Jtest_interval,Jtest_period,update_n,split_n,split_a,offset,piece_n,i,j,m,n,iPass,Jtest_start,iJtest
integer(8) piece_a,pos_j,pos_j_0
integer kmin1,kmin1_0,kmin2,kmin2_0,kmin1_init,kmin2_init,Kmax1_init,Kmax2_init,kmin1_all,kmax1_all,lmin_1,lmax_1,lmin_2,lmax_2,nS1,nS2,nIntegrals,pos0,pos,pos_1,pos_2,pos_1_tmp,pos_2_tmp,nS1_tmp,nS2_tmp,nCalc,lmin_undefined,lmax_undefined
integer lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,nS1_MP,nS2_MP,nIntegrals_MP,k1_S1,k2_S1,l_S1,la_S1,k1_S2,k2_S2,l_S2,la_S2,pos_S1,pos_S2,pos_tmp_S1,pos_tmp_S2,la,la_2,la_2_max,na,l0,nk1k2
integer nFiles,ik2_bp,n1_max,n2_max,n3_max
integer nUsedIndexSets,nUsedIndexSets_nonInterp,nUsedIndexSets_MP,nUsedIndexSets_MP_nonInterp,&
		nS_integrals,nS_integrals_nonInterp,nS_integrals_MP,nS_integrals_MP_nonInterp,nEq
integer k_start,k_end,i_fact,nP,n_words0,nPoints_bak,ipoint_NC,i_offset,n_words,n_words_max
integer ibp_bak,ncycles,nsteps,IHLF,iexp_corr,ier_A_delta,Kabs,n_digits,icalc,lmax_MP_bak,n_words_S,iSet_n,nSets_n,ier_n
character(256) buffer,fileName0,fileName00,fileName1,fileName,fileName_n,fileName_j,suffix,suffix2,prefix,buffer2,dirV,dirV_aux,fn_V,file_r_spline,file_Taylor,splitInfo,FileNameRoot,FileNameRoot_a,prefix_suffix_n,prefix_n(1000),suffix_n(1000)
complex*16 a(2,-sz:sz),b(2,-sz:sz),normFact1(2,-sz:sz),normFact2(2,-sz:sz),normFact1_0(2,-sz:sz),normFact2_0(2,-sz:sz),gy
complex*16 a_,b_,normFact1_,normFact2_
complex*16 exp_ieta,gy_log,normFact,aux
logical series(3,-sz:2*sz),series_all,conv,prec_loss,retry,transition,Q_factor_calculated,round_up_r0,done,even,update_n_warning,default_R_atom_delta
double precision gam(3,-sz:2*sz),gam1,Y0(2,3,-sz:2*sz),Y0_tmp(2,0:2*sz),exp_fact_tmp(0:2*sz),S1_out,S2_out,g_(0:200),f_(0:200),x(0:2*sz),s
double precision, allocatable :: g3(:),S1_tmp_part(:),S2_tmp_part(:),f1_part(:),f2_part(:)
integer nterms,nterms3(0:2*sz),ncycles3,BesselJ_conv
common/coefs_power_series2/ g_,f_,nterms,ncycles3
double precision BesselJ(0:2*sz),BesselY(0:2*sz),u1(-sz:sz,2),u2(-sz:sz,2),arg1,arg2
logical SBesJY_MP_calculated(0:2*sz),BesselJ_nonZero
double precision u1_max(2,-sz:sz),u2_max(2,-sz:sz)
double precision r_gam_log(3,-sz:2*sz),y1_prev(3,-sz:2*sz),y2_prev(3,-sz:2*sz),r_gam_log1(2*sz)
integer Kabs_min(2),Kabs_max(2),Kabs_Bes_min(2),Kabs_Bes_max(2),nAsympt_remaining(2),nAsympt_remaining_bak(2)
double precision T(2),E__(2),E1(2),p(3),y(2),Q(2),Q_max(2),Q_bak(2),Q_cur,step(2),pr(3),ratio(3),ystart(2),thres(2),work(64),ymax(2)
integer i_data,Kmin(2),Kmax(2),Kmax_0(2),k1abs_max,k2abs_max
type (mp_real) p_MP(3)
double precision YDOT(2),PRMT(5),AUX3(16,2)
double precision ds_term(200,0:200),ds2(0:200),Va(0:3,4999),pr_tr(2,-sz:sz)
double precision nmult_ratio,pr_transition,r_transition,bp(0:5000),Q_fact_terms(0:5001)
integer nr,nbp,ibp,ibp_prev,nseries,nHalfPi0,nHalfPi
double precision product,product1,product2,lmax_MP_ratio,nP_dbl
double precision pi_,e_log10,alpha,E_,E1_,ZA,y_,gam_,ion,factor(200),expn(200),factor_lo(200),expn_lo(200)
double precision q_factor,p_,pr_,factor_e,factor_e1_,factor_e2_,series_err,series_err_abs(0:2*sz),prec_loss_thr_init,prchange_cycle
double precision d_pr_test0,msg_interval,pr_final(2)
integer nterms_max_,k,IV_,nCalls,nCalls_FUNC,ntest,Taylor,expInterp,expExtrap,nTaylorCoefs,nexp
common/CONST0/ pi_,e_log10,alpha,nterms_max_
COMMON/CONST00/ E_,E1_,k,IV_,ZA,a_,b_,y_,gam_,normFact1_,normFact2_,R_a
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
double precision V_array(5000),v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt
common/const3/ ibp,nbp,bp,V_array,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs2/ ds_term,ds2,Va
common/CONST_A_DELTA/ p_,pr_,factor_E,factor_E1_,factor_E2_,asymptFact2
COMMON/COUNT/ nCalls,nCalls_FUNC
integer k1,k2,l,kmax1_file,kmax2_file,lmax_file,S1_S2,isAbs0_K(2),UFLAG,nIntegrals_missing
data series_err/1d-18/prec_loss_thr_init/1d-1/prChange_cycle/1d-1/ntest/10/d_pr_test0/50d0/
data msg_interval/5d0/
double precision,allocatable :: f1(:),f2(:),S1(:),S2(:),S1_test(:),S2_test(:),S1_bak(:),S2_bak(:),S1_tmp(:),S2_tmp(:),S1_err(:),S2_err(:)
integer,allocatable :: iS1_lmin(:,:),iS2_lmin(:,:),iS1_lmax(:,:),iS2_lmax(:,:),pos1(:,:),pos2(:,:),pos1_tmp(:,:),pos2_tmp(:,:),pos_k(:,:)
integer,allocatable :: iS1_lmin_MP(:,:),iS2_lmin_MP(:,:),iS1_lmax_MP(:,:),iS2_lmax_MP(:,:),pos1_MP(:,:),pos2_MP(:,:)
integer(2),allocatable :: l_S1_tmp(:),l_S2_tmp(:),la1(:),la2(:),nla1(:,:),nla2(:,:),nla1_(:,:),nla2_(:,:)
integer nS12(2)
integer(1),allocatable :: defined(:,:)
integer(1) defined_l(0:2*sz,2)

integer :: l_interp1,l_step_incr,l_step_max,l_k2_thr,nIntegrals_nonInterp,ibp_l,nbp_l,laa(sz+1)
logical is_bp(0:sz)
integer nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear

logical isAbs_K(2),update_A_delta,recheck_A,recheck_delta
integer(1),allocatable :: used(:,:,:),used_MP(:,:,:)
integer n1_S(2),n2_S(2),l_start0(2),l_start(2),l_end(2),pos_init(2)
integer, allocatable :: kmax3(:,:),kmax3_MP(:,:)
integer(8) nterms_tot,nterms_tot_nonInterp,nterms_tot_MP,nterms_tot_MP_nonInterp
double precision,allocatable :: test_A(:,:,:),test_delta(:,:,:)
double precision pr_asymp(2,-sz:sz),pr_asymp_prev
integer it(2,-sz:sz),nt(2,-sz:sz)
double precision delta0(2,-sz:sz),delta_avg(2,-sz:sz),delta_max(2,-sz:sz),delta_min(2,-sz:sz),delta_range(2,-sz:sz)
double precision delta_avg_bak(2,-sz:sz),delta_max_bak(2,-sz:sz),delta_min_bak(2,-sz:sz),delta_range_bak(2,-sz:sz)
double precision A_avg(2,-sz:sz),A_max(2,-sz:sz),A_min(2,-sz:sz),A_range(2,-sz:sz)
double precision A_avg_bak(2,-sz:sz),A_max_bak(2,-sz:sz),A_min_bak(2,-sz:sz),A_range_bak(2,-sz:sz)
double precision delta_avg_test(2,-sz:sz),A_avg_test(2,-sz:sz)
double precision sum_A(2,-sz:sz),sum_A2(2,-sz:sz)
integer iA_min(2,-sz:sz),iA_max(2,-sz:sz)
double precision sum_delta(2,-sz:sz),sum_delta2(2,-sz:sz)
integer id_min(2,-sz:sz),id_max(2,-sz:sz)
double precision factor_E1(2),factor_E2(2),r_file

integer index_min_max(2,2,3) ! first index - S1 or S2, second index - min or max, third index - k1, k2 or l
double precision S_min_max(2,2) ! the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
double precision error_min_max(2,2) ! errors of the minimum and maximum integrals (first index - S1 or S2, second index - min or max)

integer(2) maxExp
double precision maxNumber
double precision, allocatable :: exponent(:)
integer(2) iexp(3,-sz:2*sz),iexp_tmp(0:2*sz),iexp_0(3,-sz:2*sz),iexp_Y0(3,-sz:2*sz)
character(10) exponent_string
character(1) sgn
logical Ep00_specified,prefix0_specified,suffix0_specified,del_S_n

integer(2) :: S_file_version,version_out,ver=-1,version_a
data version_a/7/
integer nFormats,nEntriesMin,err_IV,err_nucl
double precision err_Z,err_E,err_Ep,err_R,err_ion,err_Rn

! These variables are used only when Ep = 0:
logical calculatePhaseShifts,used0(2,-sz:sz)
double precision Ep00,delta1(3),delta2(3),factor0(0:2*sz),factor01,factor02(3),S_,err
character(256) prefix0,suffix0
	
logical exists,exists_n,exists_update_n,exists_tmp,optimizePrec,opt,skipIfExists,overwrite,readNumerical,readAnalytical,analyticalOnly,testRun,testRun_file,asymp,numericalIntegralsOnly,errorsAvailable,twoSets,tabular_potential

integer ndp,nmin(3),nmin_MP(3),nmax(3),nmax_MP(3),kmax1(0:2*sz,3),kmax1_MP(0:2*sz,3),nmin0(3),nmax0(3),ier,n_max
integer n1,n2,n3,npoints_NC
type (mp_real) coef11(-sz:sz),coef12(-sz:sz),coef21(-sz:sz),coef22(-sz:sz)
double precision, allocatable :: S1a(:), S2a(:), S1b(:), S2b(:)
double precision, allocatable :: S11_DP(:,:,:), S12_DP(:,:,:), S21_DP(:,:,:), S22_DP(:,:,:)
double precision, allocatable :: diff_S1(:), diff_S2(:)
integer ftell,unlink,fsize,fsize_n,size(4),size_n(4)
integer, allocatable :: n3min(:,:),n3max(:,:),n3min_MP(:,:),n3max_MP(:,:)
parameter(npoints_NC=11)
double precision factor_S(2),err_max(2),coef_NC0(npoints_NC),coef_NC(npoints_NC),emc2,diff_S
! Coefficients of the tenth-order (eleven-point) Newton-Cotes formula:
data coef_NC0/16067d0,106300d0,-48525d0,272400d0,-260550d0,427368d0,-260550d0,272400d0,-48525d0,106300d0,16067d0/
! Electron rest energy (MeV):
data emc2/0.5109989461d0/

integer nk2_bp,k2_breakpoint(sz),k2_step_first,k2_step_last,k2_breakpoint_init(sz),k2_step0_init,k2_step_last_init
double precision k2_step,k2_step_incr,k2_breakpoint_cur
logical k2_used(-sz:sz)

integer :: IV_file=0,nterms_max_file=0,nterms_max_J_file=0,Jtest_interval_file=0,Jtest_period_file=0,nterms3_max_file=0,iExact_file=0,ndp_file=0,n_digits_file=0,nPoints_file=0,method_file=0,j_QP_file=0,iTestRun_file=0
double precision Z_file,T_file(2),Ep_file,ion_file,nmult_ratio_file,pr_transition_file,step_file,pr_incr_file,r_incr_max_file,pr_Bessel_file,&
	tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,Q_last_file,tol_test_a_file,&
	factor_file(200),exp_file(200),rmin_file,rmax_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file
data Z_file,T_file(1:2),Ep_file,ion_file,nmult_ratio_file,pr_transition_file,step_file,pr_incr_file,r_incr_max_file,pr_Bessel_file,&
	tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,Q_last_file,tol_test_a_file,&
	factor_file,exp_file,rmin_file,rmax_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file/22*0d0,200*0d0,200*0d0,7*0d0/
integer :: Kmin_file(2),Kmax_file(2),k2_breakpoint_file(sz),nk2_bp_file,nexp_file,lmin_1_file=0,lmax_1_file=0,lmin_2_file=0,lmax_2_file=0,&
	l_interp1_file=0,l_step_incr_file=0,l_step_max_file=0,l_k2_thr_file=0,V_parms_file=0,appr_file=0,nbp_file=0,V_scr_0_file=0,nuclear_model_file=0,Rn_grid_file=0
logical isAbs_K_file(2)
integer(2) :: version_file=0
character(100) word

double precision mass,Rn,lred_Rn_thr,Rn_max,Rc,R_1,R_2,factor_Fn
integer nuclear_model,Rn_grid
common /nuclear_parms/ mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model

double precision z_prev
logical A_delta_range_tol_achieved
common/SBesJY_MP_init/z_prev

integer nComputers,nThreads(1000),nThreads_tot,Kmin_n(2,0:999),Kmax_n(2,0:999),Kmin_a(2,0:999),Kmax_a(2,0:999),Kmax_alt(2)
integer nComp,nThr(1000),nThr_tot,nThr_remaining
integer nIntegrals1_cur,nIntegrals1_cur_alt,nIntegrals1_opt,nIntegrals_cur,nIntegrals_prev,Kmax1_opt,left,right,width,step_k1
integer(8) nterms1_cur,nterms1_cur_alt,nterms1_opt,nterms_cur,nterms_prev
double precision weight_n(1000),weight_a(1000),nThreads_tot_wt_n,nThreads_tot_wt_a,nIntegrals1_dbl,nIntegrals2_dbl,nIntegrals_cur_dbl,nterms1_dbl,nterms2_dbl,nterms_cur_dbl
double precision wt_n(1000),wt_a(1000),nThr_tot_wt_n,nThr_tot_wt_a

integer :: program_version,program_version_n,program_version_a,program_version_n_file=0,program_version_a_file=0
integer(8) :: program_timestamp,program_timestamp_n,program_timestamp_a,program_timestamp_n_file=0,program_timestamp_a_file=0,S_int_timestamp

allocate(kmax3(-sz:sz,-sz:sz),kmax3_MP(-sz:sz,-sz:sz))
allocate(n3min(0:sz,0:sz),n3max(0:sz,0:sz))
allocate(n3min_MP(0:sz,0:sz),n3max_MP(0:sz,0:sz))

call SetStartTime(2)

Kmin_file=0
Kmax_file=0
isAbs_K_file=.false.

A_avg_test=0d0
delta_avg_test=0d0

err=1d-18
z_prev=0d0
n_words_max=8
factor_NC=5d0/299376d0

R_a=0d0

if (Z<=0d0) then
	print '(A)', 'Error in S_INTEGRALS: Z must be positive.'
	print *
	stop
end if
iZ=idnint(Z)

! T(1) is the initial kinetic energy of the electron in MeV.
if (T(1)<=0d0) then
	print '(A)', 'Error in S_INTEGRALS: initial kinetic energy of the electron T(1) is zero or negative.'
	print *
	stop
end if

! T(2) is the final kinetic energy of the electron in MeV.
if (T(2)<=0d0.or.T(2)>T(1)) then
	print '(A)', 'Error in S_INTEGRALS: the final kinetic energy of the electron T(2) must be positive and not greater than T(1).'
	print *
	stop
end if
if (T(2)<0.999999999d-7) then
	print '(A)', 'Error in S_INTEGRALS: the final kinetic energy of the electron cannot be less than 0.1 eV.'
	print *
	stop
end if

! Ep0 is the energy of the bremsstrahlung photon in MeV.
if (Ep0<0d0.or.Ep0>=T(1)) then
	print '(A)', 'Error in S_INTEGRALS: the photon energy must be non-negative and less than T(1).'
	print *
	stop
end if

! IV specifies the type of the central potential:
!	IV = 1 corresponds to the point-Coulomb (unscreened) potential,
!	IV = 2 corresponds to the screening function equal to a sum of three decaying exponentials (in a special case - Thomas-Fermi-Csavinszky potential).
!	IV = 3 corresponds to an interaction potential defined in tabular format (the folder with the V(r) data tables
!          is specified by the parameter "dirV",  which is "V/Kohn-Sham/" by default).
!	In the case IV=2 or IV=3, it is possible to model an ionic target. This is achieved by linearly transforming
!	the original screening function as follows: the screening function is set equal to the function obtained by
!	multiplying the original function by (1 - ion) and adding the term "ion", which has the meaning of the unscreened
!	fraction of the nuclear charge. The value of "ion" is calculated as the ratio of parameters Zi and Z.
if (IV<1.or.IV>3) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of IV.'
	print *
	stop
end if
IV_=IV

! V_parms specifies the method of entering or calculating the parameters of the analytical interaction potential (IV=2)
if (V_parms<1.or.V_parms>3) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of V_parms.'
	print *
	stop
end if

! Parameter "Taylor" in the case of the tabular interaction potential (IV=3 or appr>1) indicates if the value
! of the screening function at r less than the first radial breakpoint should be calculated using the Taylor series
! expansion of the screening function. Otherwise (when Taylor = 0), the mentioned values are calculated either using
! exponential interpolation (when IV=3) or the exact expression of the screening function (when IV=2).
! In the latter case, the quadruple precision will be used.
if (Taylor<0.or.Taylor>1) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of parameter "Taylor" (it must be equal to 0 or 1).'
	print *
	stop
end if

! Parameter "file_Taylor" indicates the name of the file with the values of the coefficients of the Taylor series
! expansion to be used in the case "IV=3 Taylor=1".

! Parameter "expInterp" indicates if the values of the point-nucleus screening function at radial coordinates less than
! the first radial breakpoint must be calculated by exponential or linear interpolation (1 or 0, respectively), when the
! Taylor series expansion is not used (see the description of parameter "Taylor") and the point-nucleus screening function
! is defined in tabular format, i.e., in the cases "IV=2 appr>1" or "IV=3".
if (expInterp<0.or.expInterp>1) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of expInterp (it must be equal to 0 or 1).'
	print *
	stop
end if

! Parameter "expExtrap" in the case "IV=2.and.appr>1" indicates if the value of the screening
! function at large values of r should be calculated in the same way as in the case "IV=3" (i.e.,
! modification of the number of breakpoints (nbp) by selecting the optimal exponential fit from
! 11 tries, and then using the exponent and preexponential factor returned by the fitting routine).
if (expExtrap<0.or.expExtrap>1) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of expExtrap (it must be equal to 0 or 1).'
	print *
	stop
end if

! appr specifies the method of approximating the analytical screening function during the solution of the coupled
! radial Dirac equations when IV=2:
!   appr = 1 indicates that the exact analytical expression of the screening function should be used.
!   appr = 2 or 3 or 4 indicates that the analytical interaction potential should be transformed into a tabular one.
!       The value of appr indicates the set of radial breakpoints to be used:
!         appr = 2 indicates that the radial breakpoints should be calculated using parameters rmin, rmax and nr.
!         appr = 3 indicates that the radial breakpoints should be read from the first column in the file located
!                  in the folder specified by parameter "dirV", or from the file specified by parameter "fn_V".
!         appr = 4 differs from "appr=3" by up to 100 additional radial breakpoints, which "fill" the "gap" from
!				   the last breakpoint to r = rmax. The start of the mentioned "gap" is the last breakpoint in the
!				   "optimal" set of 10 breakpoints, which corresponds to the best exponential fit (exactly as in
!				   the case "IV=3"). If 0.99*rmax does not exceed the mentioned breakpoint, then "appr=4" is
!				   identical to "appr=3".
! When IV=3, appr is ignored.
!      Note: When IV = 1 or 2, appr may be less than 1, which indicates that the differential cross sections
! should be calculated using the Born or Sommerfeld-Maue approximation. However, the case appr<1 does not involve
! calling S_INTEGRALS, and it is handled by another subroutine (BORN_SM_APPR).
if ((IV==1.or.IV==2).and.(appr<1.or.appr>4)) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of parameter "appr" (in the case IV=1 orIV=2, it must be equal to 1, 2, 3, or 4).'
	print *
	stop
end if

! rmin and rmax are the starting and ending points of the range of the radial coordinate where the breakpoints
! must be generated in the case IV = 1 or IV = 2, if the analytical interaction potential V(r) is required to be converted
! to the tabular format (i.e., when appr=2).
if (rmin<=0d0.or.rmax<=0d0.or.rmin>=rmax) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of rmin or rmax.'
	print *
	stop
end if

! nr is the number of radial breakpoints in the V(r) table created by converting the analytical interaction
! potential (IV = 2) to the tabular format.
if (nr<=20.or.nr>5000) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of nr.'
	print *
	stop
end if

! "nuclear_model" indicates the analytical approximation of the radial dependence of the proton density to be used when
! calculating the finite-nucleus correction of the screening function. Four values from 0 to 3 are allowed,
! 0 – the point-nucleus approximation,
! 1 – the uniform charge distribution,
! 2 – Helm's uniform-uniform distribution,
! 3 – the Fermi distribution.
! If the value of parameter "nuclear_model" is specified with the minus sign, then the program will first check if the
! ratio of the reduced wavelength of the incident electron to the mean nuclear radius (specified by parameter "Rn") is
! less that the value of parameter "lred_Rn_thr". If not, then nuclear_model will be reset to zero (i.e., the point-nucleus
! approximation will be used).

! "Rn" is the mean nuclear radius (in fm). If this parameter is zero, then its value will be calculated according to
! the expression Rn = 1.07*A^(1/3) fm, where A is the mass number (which can be either specified explicitly using
! parameter "A", or replaced by the standard atomic weight of the given chemical element).

! "A" is the mass number to be used when calculating the mean nuclear radius (see the description of parameter "Rn").
! If this parameter is zero, then it will be set equal to the standard atomic weight of the given chemical element (in g/mol)).

! "lred_Rn_thr" is the threshold value of the ratio lred1 / Rn, where "lred1" is the reduced wavelength of the incident
! electron (equal to 1/p(1) in relativistic units), which must be exceeded in order to reset parameter "nuclear_model" to 0
! when nuclear_model is initially negative (see the description of parameter "nuclear_model"). If lred1 / Rn <= lred_Rn_thr,
! then nuclear_model will be automatically replaced with |nuclear_model|. Parameter "lred_Rn_thr" is automatically reset to
! zero if it is not used (i.e., if nuclear_model is initially zero or positive).

! "Rn_max" is the radial endpoint of the "nuclear grid" (in fm), i.e., the last breakpoint in the set of equidistant
! breakpoints including the entire nuclear radius and possibly extending to some distance beyond the nucleus. The uniform
! charge distribution and Helm's Uu distribution have a "natural" cutoff radius Rc, which is uniquely defined by parameters of
! the distribution. The value of parameter "Rn_max" cannot be less than the mentioned "natural" cutoff radius. The Fermi
! distribution does not have a "natural" cutoff radius, because the corresponding proton density approaches zero asymptotically.
! In the case of the Fermi distribution, the cutoff radius Rc of the nuclear charge distribution is set equal to the value of
! parameter "Rn_max".

! "Rn_grid" is the number of equidistant radial breakpoints in the "nuclear grid" (see also the description of parameter
! "Rn_max"), not counting the initial breakpoint at r = 0. Consequently, the interval between adjacent breakpoints of the
! nuclear grid is equal to Rn_max / Rn_grid.

! "V_scr_0" is the value of the screening function at r = 0. This parameter may be specified by the user only in the case "IV=3",
! and only when parameter "nuclear_model" is zero. In such a case, the program will use the value of V_scr_0 to determine if
! the input screening function data correspond to the point-nucleus screening function, or to the overall screening function
! (including the finite-nucleus correction). In the former case, V_scr_0 = 1, whereas in the latter case V_scr_0 = 0. Those two
! values are the only allowed values of parameter "V_scr_0". If the finite-nucleus correction of the screening function is applied
! (i.e., if parameter "nuclear_model" is non-zero), then this parameter is automatically reset to 0.
! Note: In the case "V_scr_0=0 nuclear_model=0", parameter "IV" must be equal to 3, parameters "Zi", "Z_V", "Taylor", "expInterp"
! must be equal to zero, and parameter "r_spline" cannot be negative. If any of these parameters is not specified by the user and
! its default value does not conform to the mentioned requirement, then it will be automatically reset to the required value (for
! example, parameter "r_spline" will be reset to zero, which means that cubic spline interpolation of the screening function will
! be applied starting from the first available radial breakpoint).

! nterms_max is the maximum number of terms in the power-series expansion of the wave function, excluding the term
! of the order 0.
if (nterms_max<2.or.nterms_max>200) then
	print '(A)', 'Error in S_INTEGRALS: nterms_max cannot be less than 2 or greater than 200.'
	print *
	stop
end if
nterms_max_=nterms_max

! nterms_max_J is the maximum number of terms in the power-series expansion of the spherical Bessel function j_l(Ep*r),
! excluding the term of the order 0.
if (nterms_max_J<2.or.nterms_max_J>200) then
	print '(A)', 'Error in S_INTEGRALS: nterms_max_J cannot be less than 2 or greater than 200.'
	print *
	stop
end if

! When positive, pr_transition gives the value of p(n)*r (n = 1, 2) where the transition from the power series
! solution to the algorithm defined by parameter "method" occurs. This transition occurs independently
! for both n. When negative, this parameter is opposite to the value of r where the transition occurs. An
! additional factor that can cause the transition earlier is a failure for the power series to converge.
! If IV = 3 or appr > 1 (potential function defined in tabular format) and pr_transition = 0, then the
! transition point (r_transition) is set equal to the initial breakpoint of the V(r) data table (this is the
! recommended option for the case IV = 2 and appr > 1 or IV = 3).
if (IV<3.and.appr==1.and.pr_transition==0d0) then
	print '(A)', 'Error in S_INTEGRALS: pr_transition can be zero only when IV > 2 or appr > 1.'
	print *
	stop
end if

! If iExact is non-zero, then the exact wave function will be used at pr < pr_transition in the case IV = 1.
! In addition, if iExact = 2 and IV = 1, then the exact phase shifts will be used in the asymptotic expressions
! of the wave functions, and the exact phase shift will be treated as an additional "test" point for determining
! if the asymptotic form has been attained. This parameter is ignored when IV > 1.
if (iExact<0.or.iExact>2) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of iExact.'
	print *
	stop
end if
if (IV>1.or.nuclear_model>0) iExact=0

! step(1) is the increment of p(1)*r for solution of the differential equations using the Hamming's modified
! predictor-corrector algorithm
if (step(1)<=0d0) then
	print '(A)', 'Error in S_INTEGRALS: step(1) is zero or negative.'
	print *
	stop
end if
step_init=step(1)

if (pr_incr==0d0) then
	print '(A)', 'Error in S_INTEGRALS: pr_incr is zero.'
	print *
	stop
end if
pr_incr_init=pr_incr
if (pr_incr>0d0) then
	round_up_r0=.false.
else
	round_up_r0=.true.
	pr_incr=-pr_incr
end if
if (pr_incr/step(1)<2d0-1d-15) then
	print '(A)', 'Error in S_INTEGRALS: pr_incr/step(1) must be at least 2.'
	print *
	stop
end if

! r_incr_max is the maximum allowed initial increment of r for numerical quadrature. r_incr_max must be chosen so that
! the relative change of the interaction potential over this distance is much less than 1 (otherwise the numerical
! quadrature may be insufficiently accurate). An additional requirement is that r_incr_max cannot be greater than
! 0.05*r_transition, where "r_transition" is the point of transition from the power series solution to the algorithm
! defined by parameter "method". If r_incr_max does not conform to this requirement, then it is decreased to
! 0.05*r_transition, and pr_incr is decreased proportionally (if pr_incr becomes less than 2*step(1), then step(1)
! is set equal to 0.5 * pr_incr). The actual increment of r is subsequently set equal to r_incr = min(pr_incr/p(1), r_incr_max).
! If r_incr is decreased in comparison with pr_incr/p(1) (i.e., if r_incr_max is less than pr_incr/p(1)), then both
! pr_incr and step(1) are decreased proportionally.
!
! If this parameter is negative, then it is interpreted as the maximum absolute change of the screening function near r = 0,
! which is used to optimize r_incr_max by iterative doubling or halving (the initial value of r_incr_max is
! min(0.05*r_transition*iRun,pr_incr/p(1)), where iRun = 1 or 2).
if (r_incr_max==0d0.or.r_incr_max<-2.0000000000001d-2) then
	print '(A)', 'Error in S_INTEGRALS: r_incr_max is zero or less than -0.02.'
	print *
	stop
end if
r_incr_max_init=r_incr_max

if (nPoints<2) then
	print '(A)', 'Error in S_INTEGRALS: nPoints is less than 2.'
	print *
	stop
end if

! "method" defines the method of numerical solution of the coupled radial Dirac equations:
!	method = 1: modified Hamming's predictor-corrector method,
!	method = 2: Runge-Kutta formula pair (7,8),
!	method = 3: power series method.
if (method<1.or.method>3) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of "method" (it must be equal to 1, 2, or 3).'
	print *
	stop
end if

! pr_Bessel is the value of p(2)*r that must be exceeded in order to check if the asymptotic form has been
! attained. If p(2)*r < pr_Bessel, then the numerical solution of the differential equations will continue
! without calculating the values of the normalization factor A and phase shift delta. If pr_Bessel < 0, then
! it is interpreted as the opposite of the value of r that must be exceeded in order to start calculating
! A and delta.
pr_Bessel_init=pr_Bessel

if (isAbs0_K(1)<0.or.isAbs0_K(1)>1) then
	print '(A)', 'Error in S_INTEGRALS: isAbs_K(1) must be equal to 0 or 1.'
	print *
	stop
end if
isAbs_K(1)=(isAbs0_K(1)/=0)

if (isAbs0_K(2)<0.or.isAbs0_K(2)>1) then
	print '(A)', 'Error in S_INTEGRALS: isAbs_K(2) must be equal to 0 or 1.'
	print *
	stop
end if
isAbs_K(2)=(isAbs0_K(2)/=0)

if (Ep0==0d0.and.isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.Kmax(2)/=Kmax(1)) then
	print '(A)', 'Error in S_INTEGRALS: when the photon energy is zero and isAbs_K(1)=isAbs_K(2)=1 and Kmin(1)=Kmin(2)=1, Kmax(2) must be equal to Kmax(1).'
	print *
	stop
end if

! l_interp1 is the starting point of the interpolation range of l. If the parity of l_interp1 is
! different from the parity of l needed for a particular pair of k1 and k2, then the starting point
! of the interpolation range corresponding to those k1 and k2 will be increased by 1.
! If l_interp1 = -1 or l_interp1 >= lmax, then the S integrals will not be interpolated with respect to l.
if (Ep0==0d0.and.l_interp1>-1.and.l_interp1<lmax) then
	print '(A)', 'Error in S_INTEGRALS: in the case of zero photon energy, parameter l_interp1 must be either -1 or not less than lmax.'
	print *
	stop
end if

! l_step_incr is the increment of the interval between the interpolation breakpoints of l inside the
! interpolation range.
if (l_step_incr<2.or.mod(l_step_incr,2)/=0) then
	print '(A)', 'Error in S_INTEGRALS: l_step_incr must be a positive even integer.'
	print *
	stop
end if

! l_step_max is the maximum interval between the interpolation breakpoints of l inside the
! interpolation range.
if (l_step_max<4.or.mod(l_step_max,2)/=0) then
	print '(A)', 'Error in S_INTEGRALS: l_step_max must be a positive even integer greater than 3.'
	print *
	stop
end if

! l_k2_thr is the threshold value of |k2| that must be exceeded in order to apply the interpolation with respect to l.
if (l_k2_thr<0) then
	print '(A)', 'Error in S_INTEGRALS: l_k2_thr cannot be negative.'
	print *
	stop
end if

if (lmax_MP_ratio<0d0.or.lmax_MP_ratio>1d0) then
	print '(A)', 'Error in S_INTEGRALS: lmax_MP_ratio must be in the interval [0, 1].'
	print *
	stop
end if
if (lmax_MP_ratio>0d0) lmax_MP=idnint(lmin+(lmax-lmin)*lmax_MP_ratio)
if (lmax<lmax_MP) then
	print '(A)', 'Error in S_INTEGRALS: the specified value of lmax is less than lmax_MP.'
	print *
	stop
end if
! lmax_MP and lmax are the maximum values of l corresponding to the multiple-precision and double-precision modes, respectively.
if (lmin<0.or.Kmin(1)<-sz.or.Kmax(1)>sz.or.Kmin(2)<-sz.or.Kmax(2)>sz) then
	print '(A)', 'Error in S_INTEGRALS: at least one of the three subscripts (k1, k2 or l) is out of range.'
	print *
	stop
end if
if (lmin>lmax_MP.or.Kmin(1)>Kmax(1).or.Kmin(2)>Kmax(2)) then
	print '(A)', 'Error in S_INTEGRALS: the specified minimum value of at least one subscript (k1, k2 or l) is greater than the maximum value.'
	print *
	stop
end if
if (Kmin(1)==0.or.Kmax(1)==0.or.Kmin(2)==0.or.Kmax(2)==0) then
	print '(A)', 'Error in S_INTEGRALS: Kmin and Kmax cannot be zero.'
	print *
	stop
end if
if (isAbs_K(1).and.Kmin(1)<0.or.isAbs_K(2).and.Kmin(2)<0) then
	print '(A)', 'Error in S_INTEGRALS: when isAbs_K=.true., Kmin must be positive.'
	print *
	stop
end if
nk2_bp=-1
k2_breakpoint=k2_breakpoint_init
k2_step_first=k2_step0_init
k2_step_last=k2_step_last_init
if (isAbs_K(2).and.Kmax(2)>1) then
	if (k2_breakpoint(1)<1.or.k2_breakpoint(1)>=Kmax(2)) then
		nk2_bp=0
		if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
			call SaveCurTime()
			print '(A)', 'Warning: values of k2 will not be skipped and interpolation with respect to k2 will not be performed.'
			print *
			call AdjustStartTime()
		end if
		k2_breakpoint(1)=0
		k2_step_first=0
		k2_step_last=0
	else if (k2_breakpoint(1)<=3) then
		print '(A)', 'Error in S_INTEGRALS: the first breakpoint of k2 must be greater than 3.'
		print *
		stop
	end if
	if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)<Kmax(2)) then
		if (k2_step_first>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error in S_INTEGRALS: the first increment of k2 is too large.'
			print *
			stop
		else if (k2_step_first<1) then
			print '(A)', 'Error in S_INTEGRALS: the first increment of k2 must be greater than 1.'
			print *
			stop
		else if (k2_step_last>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error in S_INTEGRALS: the last increment of k2 is too large.'
			print *
			stop
		else if (k2_step_last<k2_step_first) then
			print '(A)', 'Error in S_INTEGRALS: the last increment of k2 cannot be less than the first increment.'
			print *
			stop
		end if
	end if
else
	nk2_bp=0
	if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
		call SaveCurTime()
		print '(A)', 'Warning: values of k2 will not be skipped and interpolation with respect to k2 will not be performed.'
		print *
		call AdjustStartTime()
	end if
	k2_breakpoint(1)=0
	k2_step_first=0
	k2_step_last=0
end if

! tol_A is the maximum allowed relative range of the last "ntest" calculated values of the normalization factor
! needed to switch from the numerical solution to the approximate phase-shifted free-space solution.
if (tol_A<0d0) then
	print '(A)', 'Error in S_INTEGRALS: a negative value of tol_A has been specified.'
	print *
	stop
end if
tol_A_init=tol_A

! If tol_delta > 0, then it is interpreted as the maximum allowed relative range of the last "ntest" calculated values
! of the phase shift ("delta") needed to switch from the numerical solution to the approximate phase-shifted free-space
! solution. If tol_delta <= 0, then it is opposite to the maximum allowed absolute range of the last "ntest" values of delta.
if (tol_delta>1d0) then
	print '(A)', 'Error in S_INTEGRALS: tol_delta cannot be greater than 1.'
	print *
	stop
end if
tol_delta_init=tol_delta

! If pr_transition2 > 0, then it is interpreted as the minimum value of p(2)*r corresponding to transition to analytical
! integration. Otherwise, it is interpreted as the opposite of the minimum value of r where the transition occurs (r0_min). After
! all wave functions attained their asymptotic form and (for IV > 1 or R_atom > 0) the absolute values of both phase correction
! integrals decreased below the user-specified tolerance, the program will end the numerical integration if the current value of
! p(2)*r is greater than or equal to pr_transition2. Otherwise, the numerical integration will continue up to r = r0_min =
! = pr_transition2/p(2).
if (pr_transition2>0d0.and.pr_transition2<1d0) then
	print '(A)', 'Error in S_INTEGRALS: when pr_transition2 is positive, it cannot be less than 1.'
	print *
	stop
end if
pr_transition2_init=pr_transition2

! R_atom is the atomic radius, i.e., V(r) = 0 for r > R_atom. If R_atom = 0, then it will not be used. If this parameter
! is negative, then it is interpreted as the opposite of the factor that must be used for multiplying the inverse minimum
! momentum transfer in order to calculate the value of R_atom. In the latter case, the parameter r0_min doubles up as
! the minimum allowed value of R_atom (i.e., if the calculated value of R_atom is less than r0_min, then R_atom is set to r0_min).
if (R_atom/=0d0) then
	if (dabs(R_atom)<1d0) then
		print '(A)', 'Error in S_INTEGRALS: when R_atom is non-zero, |R_atom| cannot be less than 1.'
		print *
		stop
	end if
	if (iExact==2) then
		print '(A)', 'Error in S_INTEGRALS: when R_atom is non-zero, iExact cannot be equal to 2.'
		print *
		stop
	end if
else if (tol_A==0d0) then
	print '(A)', 'Error in S_INTEGRALS: when R_atom = 0, tol_A cannot be zero.'
	print *
	stop
else if (tol_delta==0d0) then
	print '(A)', 'Error in S_INTEGRALS: when R_atom = 0, tol_delta cannot be zero.'
	print *
	stop
end if
R_atom_init=R_atom

! R_atom_delta is the "extended" atomic radius, where the phase shifts are determined. This extension may be needed because
! phase shifts are determined by matching the exact expression of the free-field wave function, which is a superposition of
! two spherical Bessel functions, with the solution of the coupled radial Dirac equations, and because the spherical Bessel
! functions are calculated by forward recursion, which is numerically unstable at small values of the argument. 
! If R_atom_delta > R_atom, then the process of numerical solution of the coupled radial Dirac equations will not be
! terminated at r = R_atom. Instead, it will be continued up to r = R_atom_delta, using zero interaction potential. Consequently,
! the spherical Bessel functions inside the radial interval R_atom < r < R_atom_delta will be calculated by solving the mentioned
! equations rather than by forward recursion. If R_atom_delta = 0, then it will be automatically set equal to
! r0_Kmax_p_min * max(Kmax1/p1,Kmax2/p2). If R_atom_delta < 0, then it will be also replaced with the mentioned default value,
! but only if the latter is greater than |R_atom_delta|. Otherwise, R_atom_delta will be replaced with |R_atom_delta|.
default_R_atom_delta=(R_atom_delta<=0d0)
R_atom_delta_min=dabs(R_atom_delta)

! r0_Kmax_p_min is the minimum allowed value of the ratio R_atom / max(Kmax1/p1,Kmax2/p2). If R_atom is not specified
! explicitly, but is calculated from other parameters, and if the calculated value of R_atom is less than
! R_atom_min = r0_Kmax_p_min * max(Kmax1/p1,Kmax2/p2), then the calculated value of R_atom will be replaced with R_atom_min.
if (r0_Kmax_p_min<0d0) then
	print '(A)', 'Error in S_INTEGRALS: parameter r0_Kmax_p_min cannot be negative.'
	print *
	stop
end if

! tol_V is the maximum allowed value of the screening function at the cutoff radius.
if (tol_V<=0d0.or.tol_V>1d0) then
	print '(A)', 'Error in S_INTEGRALS: parameter tol_V must be between 0 and 1.'
	print *
	stop
end if

! delta_V_max is the absolute value of the maximum allowed relative change of the interaction potential V(r) over one integration
! step outside of the interval of the power-series solution. If the actual change over two integration steps is less than that,
! the size of the step will be doubled. If delta_V_max is zero, it will be ignored (i.e., the integration step will be fixed
! outside of the interval of the power-series solution).
if (delta_V_max<0d0.or.delta_V_max>2.0000000000001d-2) then
	print '(A)', 'Error in S_INTEGRALS: delta_V_max cannot be negative or greater than 0.02.'
	print *
	stop
end if
delta_V_max_init=delta_V_max

! j_QP is an integer number 0, 1, or 2, which defines the way the quadruple-precision arithmetic must be used for
! calculating the spherical Bessel function of the first kind j[l](Ep*r), which is used as a factor in the integrands
! of the S integrals during the numerical quadrature. If j_QP = 0, then QP will not be used. If j_QP = 1, then QP will
! be used for calculating j[l] at Ep*r<=max(l) (where j is calculated by backward recursion), but not at Ep*r>max(l)
! (where j is calculated by forward recursion). If j_QP = 2, then QP will always be used. This parameter has no effect
! when the default method of calculating j[l](Ep*r) (based on the incremental solution of the radial Helmholtz equation)
! is applied.
if (j_QP<0.or.j_QP>2) then
	print '(A)', 'Error in S_INTEGRALS: parameter j_QP must be equal to 0, 1, or 2.'
	print *
	stop
end if

! Parameter "j_file" controls an option to create or use the "j file" with the values of the spherical Bessel function of the
! first kind j[l](Ep*r), which is used as one of the factors in the integrand of the S integrals. Allowed values:
! 0 – do not use the "j file", 1 – only create the j file, 2 – load values from the j file created previously.
! The name of the j file is constructed as the name of the "_n" file, with the only difference in the last character
! ("j" instead of "n") and absence of the additional numerical suffix.
if (j_file<0.or.j_file>2) then
	print '(A)', 'Error in S_INTEGRALS: parameter j_file must be equal to 0, 1, or 2.'
	print *
	stop
end if

! Q_last is the value of the phase correction integrals Q(1) and Q(2) that must be exceeded for the transition to analytical
! integration to occur. In the case of screened or "truncated" potentials (IV > 1 or R_atom/=0), Q is negative and approaches
! zero when r is increased. In the case of the Coulomb potential (IV = 1 and R_atom = 0, or an ionic target with R_atom = 0),
! the values of Q(1) and Q(2) are ignored when determining the point of transition to analytical integration (regardless of
! the value of Q_last), because in this case Q does not have a limiting value. In order to similarly ignore the values of
! Q(1) and Q(2) in the case of a neutral atom or R_atom /= 0, Q_last should be set to zero.
if (Q_last>0d0) then
	print '(A)', 'Error in S_INTEGRALS: a positive value of Q_last has been specified.'
	print *
	stop
end if
Q_last_init=Q_last

! iTestRun indicates if the numerical integration should be repeated with different parameters in order to estimate the
! uncertainty of the numerical integrals. These "test" numerical integrals are calculated with all tolerances and step sizes
! greater by a factor of 2 in comparison with the original values.
if (Ep0==0d0.and.(iTestRun<0.or.iTestRun>1)) then
	print '(A)', 'Error in S_INTEGRALS: when Ep = 0, iTestRun must be equal to 0 or 1.'
	print *
	stop
end if
if (iTestRun<-2.or.iTestRun>2) then
	print '(A)', 'Error in S_INTEGRALS: iTestRun must be equal to 0, +/-1, or +/-2.'
	print *
	stop
end if
testRun=(iTestRun>0)
analyticalOnly=(iTestRun==-2)
readAnalytical=(iTestRun==2.or.iTestRun==-1)
if (analyticalOnly.and.ndp==0) then
	print '(A)', 'Analytical integrals (from r0 to infinity) will not be calculated, because ndp = 0.'
	print *
	stop
end if

! ndp is the approximate number of significant digits used for calculation of the analytical integrals (the "precision level").
! Double precision corresponds to ndp = 15 - 21, quadruple precision corresponds to ndp = 22 - 36, and multiple precision
! corresponds to ndp > 36. When ndp < 0, it is the opposite of the initial number of digits, and the program will attempt to reduce
! the precision level while keeping the relative error of the final values of the analytical integrals below the tolerance defined
! by parameter "tol_test_a". In addition, if lmax_MP < lmax, then the value of lmax will be optimized, too, i.e., it will be decreased
! in steps of max(0.1*lmax,5) until double precision becomes sufficient, or until a user-specified minimum value of lmax (i.e.,
! lmax_MP) is reached (the previously mentioned optimization of the precision level will be performed for each value of lmax).
! If ndp = 0, then the analytical integration will not be performed, and only the file with the numerical integrals (file name
! suffix "_n") will be created. In order to extract the numerical integral data from an existing complete file and to create the
! corresponding "_n" file, the options ndp = 0 and iSkip = -2 must be used.
if (ndp>0.and.ndp<15.or.ndp>1000) then
	print '(A)', 'Error in S_INTEGRALS: when ndp is positive, it cannot be less than 15 or greater than 1000.'
	print *
	stop
else if (-22<ndp.and.ndp<0.or.ndp<-1000) then
	print '(A)', 'Error in S_INTEGRALS: when ndp is negative, it cannot be greater than -22 or less than -1000.'
	print *
	stop
end if

! tol_test_a is the relative error tolerance for the analytical integration (from the cutoff radius to infinity) when optimization of the
! precision level is performed (i.e., when ndp < 0).
if (tol_test_a<1d-300.or.tol_test_a>0.1d0) then
	print '(A)', 'Error in S_INTEGRALS: parameter tol_test_a cannot be less than 1e-300 or greater than 0.1.'
	print *
	stop
end if

! iSkip defines the actions that must be taken when a data file with the current name already exists. If this parameter is equal
! to 0 and a file with the current name already exists, then the output file name will be modified by appending a suffix "_1",
! or "_2", ..., or "_999". A value of 1 indicates that processing should be skipped after determining that a data file with the
! original name already exists (this applies both to the complete file and to the file with the numerical integrals, i.e., the
! "_n" file). A value of 1 may be used after resuming an interrupted batch run. A value of -1 indicates that the data file must be
! overwritten if it exists. A value of 2 indicates that the numerical integral data must be loaded from the existing "_n" files
! if there are no existing complete files (otherwise it is equivalent to 1, i.e., no processing). A value of -2 is equivalent to
! +2 if there is no existing complete file, otherwise it indicates that the complete file must be overwritten after extracting
! the numerical integrals from the existing "_n" file or from the complete file if there is no "_n" file. In order to extract
! the numerical integral data from an existing complete file and to create the corresponding "_n" file, the options ndp = 0 and
! iSkip = -2 should be used. The option "iSkip=-3" differs from "iSkip=-2" in that an existing complete file is not overwritten.
! Instead, a new file with an additional suffix "_1", "_2", etc is created (as in the case "iSkip=0").
if (Ep0/=0d0) then
	if (iSkip<-3.or.iSkip>2) then
		print '(A)', 'Error in S_INTEGRALS: in the case of non-zero photon energy, iSkip must be equal to 0, +/-1, +/-2, or -3.'
		print *
		stop
	end if
else if (iSkip<-1.or.iSkip>1) then
	print '(A)', 'Error in S_INTEGRALS: in the case of zero photon energy, iSkip must be equal to -1, 0, or 1.'
	print *
	stop
end if
if (analyticalOnly.and.(iSkip<-1.or.iSkip>1)) then
	print '(A)', 'Error in S_INTEGRALS: when only the calculation of the analytical integrals is required, iSkip must be equal to -1, 0, or 1.'
	print *
	stop
end if
overwrite=(iSkip<0.and.iSkip/=-3)
skipIfExists=(iSkip==1)
readNumerical=(iabs(iSkip)==2.or.iSkip==-3)
call SaveCurTime()
if (analyticalOnly.or.Ep0==0d0.or.split_n/=0.or.split_a/=0) then
	readNumerical=.false.
	if (j_file/=0) print '(A)', 'Warning: parameter "j_file" will be reset to 0.'
	j_file=0
end if
if (readNumerical.and.j_file/=0) then
	print '(A)', 'Warning: parameter "j_file" will be reset to 0.'
	j_file=0
end if
call AdjustStartTime()

! r_spline defines the point of transition from exponential interpolation (in the case "IV=3 Taylor=0") or from exact evaluation
! (in the case "IV=2 appr>2") to the cubic spline interpolation of tabular data. In the case "IV=3 Taylor=1", this parameter is
! ignored, because in this case the point of transition from the Taylor-series expansion of the screening function to the cubic
! spline interpolation is read from the second column of the file defined by parameter "file_Taylor". During the calculation of
! the numerical parts of the S integrals, the first of the breakpoints greater than or equal to r_spline is treated as the initial
! radial breakpoint. I.e., all previous radial breakpoints are ignored. If r_spline<0, this parameter is ignored, and the value
! of r_spline is read from the file defined by parameter "file_r_spline" or "file_Taylor".

! file_r_spline defines the name of the file with the values of r_spline for each Z. This file should have at least two columns:
! values of Z and the corresponding values of r_spline. The header line is optional. If it is present, the first word in it must be "Z".
! If file_r_spline is an empty string, then the file defined by file_Taylor will be used instead.

! start_suffix defines the number in the starting file name suffix of the type '_<number>' (0 means no file name suffix)
if (start_suffix<0.or.start_suffix>999) then
	print '(A)', 'Error in S_INTEGRALS: parameter start_suffix must be non-negative and less than 1000.'
	print *
	stop
end if

! Jtest_interval and Jtest_period are used to specify the interval (in integration steps) of measuring the speed of calculation of
! the set of spherical Bessel functions used as a factor in the integrands of the S integrals, and the period of this test (in units of
! Jtest_interval integration steps). This test is performed for the purpose of choosing one of the two possible calculation algorithms:
! either the method of recursion or the incremental solution of the radial Helmholtz equation by the power-series method. If Jtest_interval
! is positive, then the method corresponding to the smallest time of Jtest_interval consecutive integration steps will be chosen, and this
! comparison will be repeated after Jtest_period*Jtest_interval integration steps. If Jtest_interval=0, then only the recursion algorithm
! will be used. If Jtest_interval is equal to -1 or to a very large positive number, then only the power-series method will be used.
! In any case, the power-series method will be applied only after the initial part of the solution of the coupled radial Dirac equations
! (i.e., after termination of the special case of the power-series algorithm applied to the electron wave functions at small values of the
! radial coordinate), and only after the estimates of all required spherical Bessel functions calculated by the method of recursion
! become non-zero.
if (Jtest_interval<-1) then
	print '(A)', 'Error in S_INTEGRALS: parameter Jtest_interval cannot be less than -1.'
	print *
	stop
end if
if (Jtest_period<1) then
	print '(A)', 'Error in S_INTEGRALS: parameter Jtest_period must be positive.'
	print *
	stop
end if

! If the switch "update_n" is non-zero and there is no request to read the numerical integral data from pre-existing "_n" or complete
! files (i.e., if parameter "iSkip" is not equal to +/-2 or -3), or if there are no "_n" or complete files at the indicated location,
! then the program will attempt to load the numerical integrals from the data files with the names defined by prefix-suffix pairs
! listed in the file whose name is given by parameter "prefix_suffix_n". The mentioned data files may be either "_n" files or complete
! files. If some of the required numerical integrals are missing, then only those integrals will be calculated, and the final "_n"
! and complete files will contain both the loaded numerical integrals and the calculated numerical integrals. If there are no missing
! numerical integrals, then the numerical integration will not be performed (only the coupled radial Dirac equations will be solved),
! and the final "_n" and complete files will contain the same numerical integrals that were loaded at the start of the current run.
! If update_n < 0, then the original files will be deleted after a successful update.
if (update_n<-2.or.update_n>2) then
	print '(A)', 'Error in S_INTEGRALS: parameter "update_n" must be equal to 0, +/-1, or +/-2.'
	print *
	stop
end if
if (update_n/=0.and.trim(prefix_suffix_n)=='') then
	print '(A)', 'Error in S_INTEGRALS: when parameter "update_n" is non-zero, parameter "prefix_suffix_n" must indicate the name of the file with suffix-prefix pairs.'
	print *
	stop
end if

! "split_n" is a "switch" specifying if the program should "split" the set of numerical S integrals
! into a user-specified number of subsets of approximately equal size differing by the values of
! Kmin1 and Kmax1, and then write those values to the file "k1minmax_n.txt" (when split_n>0) or
! to the files "k1minmax_n_<thread_number>.txt" (when split_n<0). The former file is overwritten,
! whereas the latter files are not (the additional lines are appended to them instead). The thread
! number is zero-based. The number of the initial thread (i.e., the offset) is equal to -split_n-1.
! When split_n<>0 or split_a<>0, the processing is terminated after creating the mentioned files.
if (split_n>1) then
	print '(A)', 'Error in S_INTEGRALS: parameter "split_n" cannot be greater than 1.'
	print *
	stop
end if

! "split_a" is a "switch" specifying if the program should "split" the set of terms of the analytical
! integral series into a user-specified number of subsets of approximately equal size differing by the
! values of Kmin1 and Kmax1, and then write those values to the file "k1minmax_a.txt" (when split_a>0)
! or to the files "k1minmax_a_<thread_number>.txt" (when split_a<0). The former file is overwritten,
! whereas the latter files are not (the additional lines are appended to them instead). The thread
! number is zero-based. The number of the initial thread (i.e., the offset) is equal to -split_a-1.
! When split_n<>0 or split_a<>0, the processing is terminated after creating the mentioned files.
if (split_a>1) then
	print '(A)', 'Error in S_INTEGRALS: parameter "split_a" cannot be greater than 1.'
	print *
	stop
end if
if (Ep0==0d0.and.(split_n/=0.or.split_a/=0)) then
	print '(A)', 'Error in S_INTEGRALS: when Ep=0, parameters "split_n" and "split_a" must be zero.'
	print *
	stop
end if

! "splitInfo" is the name of the file with the numbers of subsets corresponding to the user-specified "weights".
! Each of those weights typically corresponds to a particular computer that would run the specified number of
! instances of BREMS simultaneously, and the weights are proportional to the computer speed. This file
! is used only when split_n=1 or split_a=1. An example:
!  2
! 10  1.10  1.00
!  7  1.00  1.70
! The first line contains the number of sets (computers), i.e., the number of subsequent lines to read.
! Each subsequent line contains the number of threads, followed by two weights, corresponding to the
! numerical and analytical integrals, respectively. In the above example, 10 instances of BREMS are assumed
! to run on computer No. 1, and 7 instances of BREMS are assumed to run on computer No. 2. The values of the
! weights given in the above example would be optimal if one thread running on computer No. 1 was faster than
! one thread running on computer No. 2 by a factor of 1.1 when calculating the numerical integrals, whereas
! one thread running on computer No. 2 was faster than one thread running on computer No. 1 by a factor of 1.7
! when calculating the analytical integrals.

! "piece_n" and "piece_a" control an alternative splitting method: split the total number of integrals or terms
! into roughly equal pieces of a given size. If piece_n(a) is zero, then the default method (using the "split info"
! file specified by parameter "splitInfo") will be used. If piece_n(a) is greater than or equal to the total
! number of integrals (terms), then the output data will correspond to a single "piece" (i.e., no splitting).
if (piece_n/=0.and.piece_n<1000) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of parameter "piece_n" (it must be either zero or greater than 999).'
	print *
	stop
end if
if (piece_a/=0.and.piece_a<10000000) then
	print '(A)', 'Error in S_INTEGRALS: invalid value of parameter "piece_a" (it must be either zero or greater than 9999999).'
	print *
	stop
end if

fileName0=' '
if (trim(prefix)=='.') then
	if (trim(suffix)=='') then
		prefix=''
	else ! If "prefix" is '.', then parameter "suffix" must be the full name of the output file (without the extension ".dat")
		fileName0=suffix
		if (len_trim(fileName0)==0) then
			print '(A)', 'Error in S_INTEGRALS: the specified output file name is empty.'
			print *
			stop
		end if
	end if
end if
if (Ep0==0d0) lmax_MP=lmax
calculatePhaseShifts=.false.
if (Ep0==0d0.and.(.not.Ep00_specified)) calculatePhaseShifts=.true.
if (Ep0==0d0.and.Ep00_specified.or.readAnalytical) then
	calculatePhaseShifts=.false.
	if (Ep0==0d0) then
		if (Ep00<=-1d0.or.Ep00>=T(1)) then
			print '(A)', 'Error in S_INTEGRALS: the photon energy (or the opposite of its ratio to T(1)) must be between -1 and T(1).'
			print *
			stop
		end if
		if (Ep00<0d0) Ep00=-Ep00*T(1)
	else if (r_fileName<0d0) then
		print '(A)', 'Error in S_INTEGRALS: the radial coordinate corresponding to transition to analytical integration cannot be negative.'
		print *
		stop
	end if
	if (.not.prefix0_specified) prefix0=prefix
	if (suffix0_specified) then
		if (trim(prefix0)=='.') then
			fileName00=suffix0
			if (len_trim(fileName00)==0) then
				if (Ep0==0d0) then
					print '(A)', 'Error in S_INTEGRALS: the specified name of the phase shift data file is empty.'
				else
					print '(A)', 'Error in S_INTEGRALS: the specified name of the analytical integral data file is empty.'
				end if
				print *
				stop
			end if
		end if
	else if (trim(prefix0)/='.') then
		suffix0=suffix
	else if (trim(suffix)=='') then
		if (Ep0==0d0) then
			print '(A)', 'Error in S_INTEGRALS: the name of the phase shift data file is missing.'
		else
			print '(A)', 'Error in S_INTEGRALS: the name of the analytical integral data file is missing.'
		end if
		print *
		stop
	else if (readAnalytical) then
		if (i_data==1) then
			suffix0=trim(suffix)//'_a'
		else
			suffix0=trim(suffix)//'+_a'
		end if
	else if (i_data==1) then
		suffix0=suffix
	else
		suffix0=trim(suffix)//'+'
	end if
end if

used0=.false.

k2_used=.false.
if (nk2_bp/=0) then
	do k=Kmin(2),k2_breakpoint(1)
		k2_used(k)=.true.
		k2_used(-k)=.true.
	end do
	if (k2_step_first==k2_step_last) then
		nk2_bp=(Kmax(2)-k2_breakpoint(1))/k2_step_first+1
		do i=2,nk2_bp
			k2_breakpoint(i)=k2_breakpoint(1)+(i-1)*k2_step_first
			if (k2_breakpoint(i)<Kmin(2)) cycle
			k2_used(k2_breakpoint(i))=.true.
			k2_used(-k2_breakpoint(i))=.true.
		end do
		if (k2_breakpoint(nk2_bp)<Kmax(2)) then
			nk2_bp=nk2_bp+1
			k2_breakpoint(nk2_bp)=Kmax(2)
			k2_used(k2_breakpoint(nk2_bp))=.true.
			k2_used(-k2_breakpoint(nk2_bp))=.true.
		end if
	else
		nk2_bp=idnint(2d0*(Kmax(2)-k2_breakpoint(1))/(k2_step_first+k2_step_last))+1
		k2_step_incr=dble(k2_step_last-k2_step_first)/(nk2_bp-2)
		k2_breakpoint_cur=k2_breakpoint(1)+(nk2_bp-1)*k2_step_first+0.5d0*(nk2_bp-2)*(nk2_bp-1)*k2_step_incr
		k2_step_incr=k2_step_incr*(Kmax(2)-k2_breakpoint(1))/(k2_breakpoint_cur-k2_breakpoint(1))
		k2_step=k2_step_first
		k2_step=k2_step*(Kmax(2)-k2_breakpoint(1))/(k2_breakpoint_cur-k2_breakpoint(1))
		k2_breakpoint_cur=k2_breakpoint(1)
		do i=2,nk2_bp
			k2_breakpoint_cur=k2_breakpoint_cur+k2_step
			k2_breakpoint(i)=idnint(k2_breakpoint_cur)
			if (k2_breakpoint(i)<Kmin(2)) cycle
			k2_used(k2_breakpoint(i))=.true.
			k2_used(-k2_breakpoint(i))=.true.
			k2_step=k2_step+k2_step_incr
		end do
		k2_step_first=k2_breakpoint(2)-k2_breakpoint(1)
		k2_step_last=Kmax(2)-k2_breakpoint(nk2_bp-1)
	end if
else if (isAbs_K(2)) then
	do k=Kmin(2),Kmax(2)
		k2_used(k)=.true.
		k2_used(-k)=.true.
	end do
else
	do k=Kmin(2),Kmax(2)
		if (k/=0) k2_used(k)=.true.
	end do
end if

! Convert the energies to relativistic units (m = c = h/(2*pi) = 1), calculate the momenta:
Ep=Ep0/emc2
do n=1,2
	E1(n)=T(n)/emc2
	E__(n)=1d0+E1(n)
	p(n)=dsqrt((E__(n)+1d0)*E1(n))
	p_MP(n)=sqrt(MPREALD(T(n))/MPREALD(emc2)*(MPREAL('2.d0')+MPREALD(T(n))/MPREALD(emc2)))
end do

optimizePrec=(ndp<0)
if (ndp/=0) call mpsetprec(iabs(ndp))

r_tol_V=0d0
if ((.not.readNumerical).and.((.not.analyticalOnly).or.tol_V<1d0.and.IV/=1.and.ion==0d0)) then
	call INITIALIZE(dirV,dirV_aux,fn_V,Z_V,ion_V,r_spline,file_r_spline,file_Taylor,rmin,rmax,nr,tol_V,r_tol_V)
end if

k1abs_max=max0(iabs(Kmin(1)),iabs(Kmax(1)))
k2abs_max=max0(iabs(Kmin(2)),iabs(Kmax(2)))
if (analyticalOnly) then
	call Ra(R_atom,r,r0_Kmax_p_min,r_tol_V,k1abs_max,k2abs_max,pr_transition2,T(1),p(1),p(2),Ep)
	if (r==0d0) then
		print '(A)', 'Error in S_INTEGRALS: when only the calculation of the analytical integrals is required, either R_atom or pr_transition2 must be non-zero.'
		print *
		stop
	end if
	if (default_R_atom_delta) R_atom_delta=dmax1(r0_Kmax_p_min*k1abs_max/p(1),r0_Kmax_p_min*k2abs_max/p(2),R_atom_delta_min)
	r=dmax1(r,R_atom_delta)
	if (round_up_r0) then
		r_log=dlog10(r)
		i_r_log=int(r_log)
		if (r_log-i_r_log<=-1d-12) i_r_log=i_r_log-1
		r2=r/1d1**i_r_log
		if (dabs(r2-1d0)<1d-12) goto 1
		if (r2-2d0<=-1d-12) then
			r=2d0*1d1**i_r_log
		else if (r2-2d0<1d-12) then
			goto 1
		else if (r2-5d0<=-1d-12) then
			r=5d0*1d1**i_r_log
		else if (r2-5d0<1d-12) then
			goto 1
		else if (r2-10d0<=-1d-12) then
			r=10d0*1d1**i_r_log
		end if
	end if
1 continue
end if

if (len_trim(fileName0)==0) then
	if (analyticalOnly) then
		fileName1=FileNameRoot_a(T(1),Ep0,r)
	else
		fileName1=FileNameRoot(iZ,T(1),Ep0)
	end if
	fileName='S_integrals_'//trim(fileName1)//trim(suffix)
	if (i_data==2) fileName=trim(fileName)//'+'
	if (analyticalOnly) then
		fileName0=trim(prefix)//trim(fileName)//'_a'
	else
		fileName0=trim(prefix)//trim(fileName)
	end if
else
	fileName1=fileName0(max(index(fileName0,'/',.true.),index(fileName0,'\',.true.))+1:len_trim(fileName0))
end if
if (i_data==2) fileName1=trim(fileName1)//'+'
if (.not.analyticalOnly) fileName_j=trim(fileName0)//'_j.dat'
if (start_suffix==0) then
	fileName=trim(fileName0)//'.dat'
	if (.not.analyticalOnly) fileName_n=trim(fileName0)//'_n.dat'
else 
	if (start_suffix<10) then
		write(suffix2,'(''_'',I1)') start_suffix
	else if (start_suffix<100) then
		write(suffix2,'(''_'',I2)') start_suffix
	else
		write(suffix2,'(''_'',I3)') start_suffix
	end if
	fileName=trim(fileName0)//trim(suffix2)//'.dat'
	if (.not.analyticalOnly) fileName_n=trim(fileName0)//'_n'//trim(suffix2)//'.dat'
end if
j=1
i=start_suffix

if (split_n==0.and.split_a==0) then

2 continue
suffix2=''
if ((.not.overwrite).and.(Ep0==0d0.or.ndp/=0).or.overwrite.and.readNumerical) then
	inquire(FILE=fileName, EXIST=exists)
	do while(exists)
		open(15,file=fileName,form='UNFORMATTED',access='STREAM')
		call fseek(15,0,2,ier)
		ier=ftell(15) ! the size of the file
		close(15)
		if (ier==0) ier=unlink(fileName) ! if the file is empty, attempt to delete the file
		if (ier==0) then ! the empty file was deleted successfully
			exists=.false.
			exit
		end if
		if (iSkip/=-3) then
			if (skipIfExists.or.readNumerical.and.(.not.overwrite)) then
				call SaveCurTime()
				print '(A)', 'The output file already exists and it will not be overwritten. Use option "iSkip=-1" or "overwrite=1" to overwrite an existing file with S integral data.'
				print *
				call AdjustStartTime()
				return
			end if
			if (readNumerical.and.overwrite) exit ! in this case, the numerical integrals will be extracted from the existing complete file, unless the "_n" file is also available
		end if
		if (i==999) then
			call SaveCurTime()
			print '(A)', 'Error in S_INTEGRALS: The data files already exist. Use option "iSkip=-1" or "overwrite=1" to overwrite an existing file with S integral data.'
			print *
			call AdjustStartTime()
			return
		end if
		i=i+1 ! try a different file name suffix ('_1' to '_999')
		if (i<10) then
			write(suffix2,'(''_'',I1)') i
		else if (i<100) then
			write(suffix2,'(''_'',I2)') i
		else
			write(suffix2,'(''_'',I3)') i
		end if
		fileName=trim(fileName0)//trim(suffix2)//'.dat'
		inquire(FILE=fileName, EXIST=exists)
	end do
end if
if ((.not.analyticalOnly).and.iSkip/=-3.and.(skipIfExists.or.readNumerical.and.(.not.overwrite)).and.(Ep0==0d0.or.ndp/=0).and.(.not.exists)) then
	if (j==1) then ! Check if there is a smaller version of the data file containing only the total integrals (the "_t" file):
		fileName=trim(fileName0)//'_t.dat'
		j=2
		i=0
		goto 2
	else ! Restore the name of the complete data file
		if (start_suffix==0) then
			suffix2=''
		else if (start_suffix<10) then
			write(suffix2,'(''_'',I1)') start_suffix
		else if (start_suffix<100) then
			write(suffix2,'(''_'',I2)') start_suffix
		else
			write(suffix2,'(''_'',I3)') start_suffix
		end if
		fileName=trim(fileName0)//trim(suffix2)//'.dat'
	end if
end if
if ((.not.analyticalOnly).and.Ep0/=0d0.and.((.not.overwrite).or.readNumerical)) then
	i=start_suffix
	inquire(FILE=fileName_n, EXIST=exists_n)
	do while(exists_n)
		open(16,file=fileName_n,form='UNFORMATTED',access='STREAM')
		call fseek(16,0,2,ier)
		ier=ftell(16) ! the size of the file
		close(16)
		if (ier==0) ier=unlink(fileName_n) ! if the file is empty, attempt to delete the file
		if (ier==0) then ! the empty file was deleted successfully
			exists_n=.false.
			exit
		end if
		if (skipIfExists) then
			call SaveCurTime()
			print '(A)', 'The output file already exists and it will not be overwritten. Use option "iSkip=-1" or "overwrite=1" to overwrite an existing file with S integral data.'
			print *
			call AdjustStartTime()
			return
		end if
		if (readNumerical) exit ! If the file is not empty, or the attempt to delete it failed, then read the numerical integrals
		if (i==999) then
			call SaveCurTime()
			print '(A)', 'Error in S_INTEGRALS: The data files already exist. Use option "iSkip=-1" or "overwrite=1" to overwrite an existing file with S integral data.'
			print *
			call AdjustStartTime()
			return
		end if
		i=i+1 ! try a different file name suffix ('_1' to '_999')
		if (i<10) then
			write(suffix2,'(''_'',I1)') i
		else if (i<100) then
			write(suffix2,'(''_'',I2)') i
		else
			write(suffix2,'(''_'',I3)') i
		end if
		fileName_n=trim(fileName0)//'_n'//trim(suffix2)//'.dat'
		inquire(FILE=fileName_n, EXIST=exists_n)
	end do
	if ((.not.exists_n).and.((.not.exists).and.(iSkip/=-3.or.suffix2=='').or.iSkip/=-3.and.(.not.overwrite)).and.readNumerical) then
		readNumerical=.false.
		call INITIALIZE(dirV,dirV_aux,fn_V,Z_V,ion_V,r_spline,file_r_spline,file_Taylor,rmin,rmax,nr,tol_V,r_tol_V)
	end if
end if
if (Ep0/=0d0) then
	if (ndp/=0.and.((.not.overwrite).or.(.not.readNumerical).or.exists_n)) then
		do n=1,20 ! Up to 20 open attempts
			inquire(FILE=fileName,EXIST=exists_tmp)
			open(15,file=fileName,form='UNFORMATTED',access='STREAM',iostat=ier)
			if (ier==0.or.exists_tmp) exit
			call WriteErrorMessage(fileName,n,20,.true.)
		end do
		if (ier/=0) stop 'Failure to open a file.'
		call fseek(15,0,2,ier)
		fsize=ftell(15)
		rewind(15)
	end if
	if ((.not.analyticalOnly).and.(.not.readNumerical)) then
		if (j_file/=1) then
			do n=1,20 ! Up to 20 open attempts
				inquire(FILE=fileName_n,EXIST=exists_tmp)
				open(16,file=fileName_n,form='UNFORMATTED',access='STREAM',iostat=ier)
				if (ier==0.or.exists_tmp) exit
				call WriteErrorMessage(fileName_n,n,20,.true.)
			end do
			if (ier/=0) stop 'Failure to open a file.'
		end if
		if (j_file/=0) then
			do n=1,20 ! Up to 20 open attempts
				inquire(FILE=fileName_j, EXIST=exists_tmp)
				open(17,file=fileName_j,form='UNFORMATTED',access='STREAM',iostat=ier)
				if (ier==0.or.exists_tmp) exit
				call WriteErrorMessage(fileName_j,n,20,.true.)
			end do
			if (ier/=0) stop 'Failure to open a file.'
		end if
	end if
end if

call SaveCurTime()
if (.not.readNumerical) then
	if (R_atom_delta>0d0.and.R_atom_delta>R_atom) then
		print '(''r0 will be extended to '',1pE16.8,''.'')', R_atom_delta
		print *
	end if
	if (round_up_r0) then
		print '(A)', 'pr_incr has been specified with the minus sign. r0 will be rounded up to 10^n, 2*10^n or 5*10^n.'
		print *
	end if
end if
if (analyticalOnly) then
	print *, 'r0 =',r
	print *
end if
call AdjustStartTime()

maxNumber=2d0**(MAXEXPONENT(1d0)-1)
maxExp=int(dlog10(maxNumber))
allocate(exponent(-maxExp-1:maxExp+1))
exponent(-maxExp-1)=0d0
do i=-maxExp,maxExp
	if (i<0) then
		sgn='-'
	else
		sgn='+'
	end if
	if (iabs(i)>=1000) then
		write(exponent_string,'(''1D'',A1,I4)') sgn,iabs(i)
	else if (iabs(i)>=100) then
		write(exponent_string,'(''1D'',A1,I3)') sgn,iabs(i)
	else if (iabs(i)>=10) then
		write(exponent_string,'(''1D'',A1,I2)') sgn,iabs(i)
	else
		write(exponent_string,'(''1D'',A1,I1)') sgn,iabs(i)
	end if
	read (exponent_string,*) exponent(i)
end do
exponent(maxExp+1)=maxNumber

end if

kmin1_init=Kmin(1)
if (isAbs_K(1)) kmin1_init=-Kmax(1)
Kmax1_init=Kmax(1)
kmin2_init=Kmin(2)
if (isAbs_K(2)) kmin2_init=-Kmax(2)
Kmax2_init=Kmax(2)
if (Ep/=0d0) then
	kmin1_all=kmin1_init
	kmax1_all=Kmax1_init
else
	kmin1_all=min(kmin1_init,kmin2_init)
	kmax1_all=max(Kmax1_init,Kmax2_init)
end if

if (split_n/=0.and.piece_n==0.or.split_a/=0.and.piece_a==0) then
	inquire(FILE=splitInfo, EXIST=exists)
	if (.not.exists) then
		print '(''Error in S_INTEGRALS: file "'',A,''" not found.'')', trim(splitInfo)
		print *
		stop
	end if
	open(73,file=splitInfo)
	read(73,*) nComputers
	nThreads_tot=0
	nThreads_tot_wt_n=0d0
	nThreads_tot_wt_a=0d0
	do i=1,nComputers
		read(73,*) nThreads(i),weight_n(i),weight_a(i)
		if (nThreads(i)<1) then
			print '(A)', 'Error in S_INTEGRALS: invalid number of threads (it must be a positive integer).'
			print *
			stop
		end if
		if (weight_n(i)<=0d0) then
			print '(A)', 'Error in S_INTEGRALS: invalid number of thread weight for integration from 0 to r0 (it must be positive).'
			print *
			stop
		end if
		if (weight_a(i)<=0d0) then
			print '(A)', 'Error in S_INTEGRALS: invalid number of thread weight for integration from r0 to infinity (it must be positive).'
			print *
			stop
		end if
		nThreads_tot=nThreads_tot+nThreads(i)
		if (nThreads_tot>1000) then
			print '(A)', 'Error in S_INTEGRALS: the total number of threads is too large (it cannot exceed 1000).'
			print *
			stop
		end if
		nThreads_tot_wt_n=nThreads_tot_wt_n+nThreads(i)*weight_n(i)
		nThreads_tot_wt_a=nThreads_tot_wt_a+nThreads(i)*weight_a(i)
	end do
	close(73)
	do i=1,nComputers
		weight_n(i)=weight_n(i)/nThreads_tot_wt_n*nThreads_tot
		weight_a(i)=weight_a(i)/nThreads_tot_wt_a*nThreads_tot
	end do
	nThreads_tot_wt_n=nThreads_tot
	nThreads_tot_wt_a=nThreads_tot
end if

tabular_potential=(IV>=3.or.appr>1)

3 continue
kmin1=Kmin(1)
if (isAbs_K(1)) kmin1=-Kmax(1)
kmin2=Kmin(2)
if (isAbs_K(2)) kmin2=-Kmax(2)
Kmax_0=Kmax
kmin1_0=kmin1
kmin2_0=kmin2
allocate(iS1_lmin(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS1_lmin")'
allocate(iS2_lmin(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS2_lmin")'
allocate(iS1_lmax(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS1_lmax")'
allocate(iS2_lmax(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS2_lmax")'
allocate(pos1(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos1")'
allocate(pos2(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos2")'
allocate(pos_k(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos_k")'
allocate(nla1(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "nla1")'
allocate(nla2(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "nla2")'
allocate(nla1_(kmin2:Kmax(2),kmin1:Kmax(1)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "nla1_")'
allocate(nla2_(kmin2:Kmax(2),kmin1:Kmax(1)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "nla2_")'
call S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
		 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals,ier,.true.)
if (ier/=0) stop
if (split_n/=0.or.split_a/=0.or.j_file==1) lmax_MP=lmax
twoSets=Ep/=0d0.and.lmax_MP/=lmax
lmin=min(lmin_1,lmin_2)
lmax=max(lmax_1,lmax_2)

call SaveCurTime()
print '(''Number of S integrals          ='',I10)', nIntegrals

if (twoSets) then
	allocate(iS1_lmin_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS1_lmin_MP")'
	allocate(iS2_lmin_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS2_lmin_MP")'
	allocate(iS1_lmax_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS1_lmax_MP")'
	allocate(iS2_lmax_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "iS2_lmax_MP")'
	allocate(pos1_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos1_MP")'
	allocate(pos2_MP(kmin1:Kmax(1),kmin2:Kmax(2)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos2_MP")'
	call S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,&
			 iS1_lmin_MP,iS1_lmax_MP,pos1_MP,iS2_lmin_MP,iS2_lmax_MP,pos2_MP,nS1_MP,nS2_MP,nIntegrals_MP,ier,.true.)
	if (ier/=0) stop
	lmin_MP=min(lmin_1_MP,lmin_2_MP)
	lmax_MP=max(lmax_1_MP,lmax_2_MP)
	print '(''Number of S integrals using MP ='',I10)', nIntegrals_MP
else
	nIntegrals_MP=nIntegrals
	lmin_1_MP=lmin_1
	lmax_1_MP=lmax_1
	lmin_2_MP=lmin_2
	lmax_2_MP=lmax_2
	lmin_MP=lmin
	lmax_MP=lmax
end if
twoSets=Ep/=0d0.and.lmax_MP/=lmax

if (l_interp1>=lmax) l_interp1=-1
nIntegrals_nonInterp=nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
								iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
if (l_interp1>-1) print '(''Number of non-interpolated int.='',I10)', nIntegrals_nonInterp
if (split_n==0.and.split_a==0) then
	allocate(la1(nS12(1)))
	allocate(la2(nS12(2)))
	nIntegrals_nonInterp=nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
									iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
end if
print *
call AdjustStartTime()

if (split_n/=0) then
	if (piece_n==0) then
		nComp=nComputers
		nThr(1:nComp)=nThreads(1:nComp)
		nThr_tot=nThreads_tot
		wt_n(1:nComp)=weight_n(1:nComp)
		nThr_tot_wt_n=nThreads_tot_wt_n
	else
		nComp=1
		nThr(1)=idnint(dble(nIntegrals_nonInterp)/piece_n)
		if (nThr(1)==0) nThr(1)=1
		if (nThr(1)>1000) then
			print '(A)', 'Warning: the number of threads is too large (it cannot exceed 1000).'
			piece_n=nIntegrals_nonInterp/1000
			if (mod(nIntegrals_nonInterp,1000)/=0) piece_n=piece_n+1
			nThr(1)=idnint(dble(nIntegrals_nonInterp)/piece_n)
			print '(''Parameter "piece_n" has been increased to'',i10,'' in order to reduce the number of threads.'')', piece_n
			print *
		end if
		nThr_tot=nThr(1)
		wt_n(1)=1d0
		nThr_tot_wt_n=nThr(1)
	end if
	nIntegrals1_dbl=dble(nIntegrals_nonInterp)/nThr_tot_wt_n
	print '(''Normalized average number of non-interpolated S integrals per one thread ='',F13.2)',nIntegrals1_dbl
	print *
	if (split_n>0) then
		open(73,file='k1minmax_n_'//trim(fileName1)//'.txt')
	else
		offset=-split_n-1
	end if
	nIntegrals_cur=0
	nIntegrals_cur_dbl=0d0
	Kmin_n(1,0)=Kmin(1)
	Kmax_n(1,nThr_tot-1)=Kmax(1)
	i=0
	Kmax1_opt=0
	print '(a4,2X,a8,2X,a8,2X,a10,2X,a10)','No.','Kmin1','Kmax1','nIntegrals','nInt_sum'
	Kmax_alt(2)=Kmax(2)
	do j=1,nComp
		k=1
		do while (piece_n==0.and.k<=nThr(j).or.piece_n>0.and.Kmax1_opt<Kmax(1))
			Kmin_n(2,i)=Kmin(2)
			Kmax_n(2,i)=Kmax(2)
			nIntegrals_prev=nIntegrals_cur
			if (i>0) Kmin_n(1,i)=Kmax_n(1,i-1)+1
			if (Kmin_n(1,i)>Kmax(1)) then ! possible only when piece_n=0
				print '(A)', 'Error in S_INTEGRALS: the specified number of threads is too large, or the difference Kmax1-Kmin1 is too small.'
				print *
				stop
			end if
			if (piece_n>0.or.i<nThr_tot-1) then
				if (piece_n==0) then
					nIntegrals_cur_dbl=nIntegrals_cur_dbl+nIntegrals1_dbl*wt_n(j)
					nIntegrals2_dbl=nIntegrals_cur_dbl-nIntegrals_prev
				else
					nThr_remaining=idnint(dble(nIntegrals_nonInterp-nIntegrals_prev)/piece_n)
					if (nThr_remaining==0) nThr_remaining=1
					nIntegrals2_dbl=dble(nIntegrals_nonInterp-nIntegrals_prev)/nThr_remaining
				end if
				left=Kmin_n(1,i)
				right=Kmax(1)
				Kmax_n(1,i)=left
				Kmax1_opt=Kmax(1)
				nIntegrals1_opt=nIntegrals_nonInterp
				width=right-left
				do while(.true.)
					if (width>1.or.width<-1) then
						step_k1=width/2
						Kmax_n(1,i)=Kmax_n(1,i)+step_k1
					end if
					kmin1=Kmin_n(1,i)
					if (isAbs_K(1)) kmin1=-Kmax_n(1,i)
					call S_l(sz,Kmin_n(1,i),Kmax_n(1,i),Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
							 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur,ier,.false.)
					if (l_interp1>-1.and.l_interp1<lmax) then
						nIntegrals1_cur=nNonInterp(sz,Kmin_n(1,i),Kmax_n(1,i),Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
												   iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
					end if
					if (mod(width,2)/=0) then ! Test the alternative value of step_k1
						if (width>0) then
							Kmax_alt(1)=Kmax_n(1,i)+1
						else
							Kmax_alt(1)=Kmax_n(1,i)-1
						end if
						if (isAbs_K(1)) kmin1=-Kmax_alt(1)
						call S_l(sz,Kmin_n(1,i),Kmax_alt,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
								 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur_alt,ier,.false.)
						if (l_interp1>-1.and.l_interp1<lmax) then
							nIntegrals1_cur_alt=nNonInterp(sz,Kmin_n(1,i),Kmax_alt,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
														   iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
						end if
						if (dabs(nIntegrals1_cur_alt-nIntegrals2_dbl)<dabs(nIntegrals1_cur-nIntegrals2_dbl)) then
							Kmax_n(1,i)=Kmax_alt(1)
							nIntegrals1_cur=nIntegrals1_cur_alt
						end if
					end if
					if (dabs(nIntegrals1_cur-nIntegrals2_dbl)<dabs(nIntegrals1_opt-nIntegrals2_dbl)) then
						Kmax1_opt=Kmax_n(1,i)
						nIntegrals1_opt=nIntegrals1_cur
					end if
					if (width<2.and.width>-2) exit
					if (nIntegrals1_cur>nIntegrals2_dbl) then
						if (step_k1>0) right=Kmax_n(1,i)
						width=left-Kmax_n(1,i)
					else
						if (step_k1<0) left=Kmax_n(1,i)
						width=right-Kmax_n(1,i)
					end if
				end do
				Kmax_n(1,i)=Kmax1_opt
			else
				nIntegrals1_opt=nIntegrals_nonInterp-nIntegrals_prev
			end if
			nIntegrals_cur=nIntegrals_cur+nIntegrals1_opt
			print '(i4,2X,i8,2X,i8,2X,i10,2X,i10)',i,Kmin_n(1,i),Kmax_n(1,i),nIntegrals1_opt,nIntegrals_cur
			if (split_n>0) then
				write(73, *)Kmin_n(1,i),Kmax_n(1,i)
			else
				if (i_data==1) then
					if (i+offset<10) then
						write(fileName,'(''k1minmax_n_'',I1,''.txt'')') i+offset
					else if (i<100) then
						write(fileName,'(''k1minmax_n_'',I2,''.txt'')') i+offset
					else
						write(fileName,'(''k1minmax_n_'',I3,''.txt'')') i+offset
					end if
				else if (i+offset<10) then
					write(fileName,'(''k1minmax+_n_'',I1,''.txt'')') i+offset
				else if (i<100) then
					write(fileName,'(''k1minmax+_n_'',I2,''.txt'')') i+offset
				else
					write(fileName,'(''k1minmax+_n_'',I3,''.txt'')') i+offset
				end if
				open(73,file=fileName,position='APPEND')
				if (ftell(73)==0) write(73,'(A10,2X,A25,2X,A25,2X,A5,1X,A5,1X,A5,1X,A5,1X,A5)') 'Z','T1(MeV)','Ep(MeV)','l_int','lmax','Kmax2','Kmin1','Kmax1'
				write(73,'(F10.6,2X,1pE25.17,2X,1pE25.17,2X,I5,1X,I5,1X,I5,1X,I5,1X,I5)') Z,T(1),Ep0,l_interp1,lmax,Kmax(2),Kmin_n(1,i),Kmax_n(1,i)
				close(73)
			end if
			i=i+1
			k=k+1
		end do
	end do
	print *
	if (split_n>0) close(73)
	kmin1=Kmin(1)
	if (isAbs_K(1)) kmin1=-Kmax(1)
	call S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
			 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals,ier,.true.)
	if (ier/=0) stop
	if (split_a==0) return
end if

tm_n=0d0
tm_a=0d0

program_version_n=program_version
program_timestamp_n=program_timestamp
program_version_a=program_version
program_timestamp_a=program_timestamp
if (.not.analyticalOnly) then
	! Determine the indices of the integrals to display
	l_S1=-1
	l_S2=-1
	do k1=Kmax(1),kmin1,-1
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=Kmax(2),kmin2,-1
			if (.not.k2_used(k2)) cycle
			if (l_S1<0.and.iS1_lmax(k1,k2)>=iS1_lmin(k1,k2).and.&
			    (k1/=k2.or.k1==kmin1.and.k2==kmin2)) then ! k1 and k2 are required to be different so that S1/=0 when Ep=0
				k1_S1=k1
				k2_S1=k2
				l_S1=iS1_lmax(k1,k2)
			end if
			if (l_S2<0.and.iS2_lmax(k1,k2)>=iS2_lmin(k1,k2).and.&
			    (k1/=k2.or.k1==kmin1.and.k2==kmin2)) then ! k1 and k2 are required to be different so that S2/=0 when Ep=0
				k1_S2=k1
				k2_S2=k2
				l_S2=iS2_lmax(k1,k2)
			end if
			if (l_S1>=0.and.l_S2>=0) exit
		end do
		if (l_S1>=0.and.l_S2>=0) exit
	end do
	if (l_S1>=0) then
		la_S1=(l_S1-iS1_lmin(k1_S1,k2_S1))/2
	else
		k1_S1=Kmax(1)
		k2_S1=Kmax(2)
		l_S1=0
		la_S1=0
	end if
	if (l_S2>=0) then
		la_S2=(l_S2-iS2_lmin(k1_S2,k2_S2))/2
	else
		k2_S2=Kmax(2)
		k1_S2=Kmax(1)
		l_S2=0
		la_S2=0
    end if
    pos_S1=pos1(k1_S1,k2_S1)+la_S1
    pos_S2=pos2(k1_S2,k2_S2)+la_S2

	if (Ep/=0d0.and.j_file/=1) then
		allocate(S1(nS1), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1")'
		allocate(S2(nS2), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2")'
		allocate(defined(max0(nS1,nS2),2), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "defined")'
		defined=0
	end if

	delta_avg=0d0
	delta_range=0d0
	A_avg=0d0
	A_range=0d0

	if (.not.readNumerical) then
		if (Ep/=0d0.or.calculatePhaseShifts) then
			if (Ep==0d0.and.nk2_bp>0) then
				nk2_bp=0
				k2_breakpoint(1)=0
				k2_step_first=0
				k2_step_last=0
				do k=Kmin(2),Kmax(2)
					k2_used(k)=.true.
					k2_used(-k)=.true.
				end do
			end if
			if (Ep/=0d0.or.iExact/=2) then
				allocate(test_A(1:ntest,1:2,min0(kmin1,kmin2):max0(Kmax(1),Kmax(2))), stat=ier)
				if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "test_A")'
				allocate(test_delta(1:ntest,1:2,min0(kmin1,kmin2):max0(Kmax(1),Kmax(2))), stat=ier)
				if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "test_delta")'
			end if
		else ! Read the phase shift values from existing files
			allocate(S1(nS1), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1")'
			allocate(S2(nS2), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2")'
			allocate(S1_test(nS1), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_test")'
			allocate(S2_test(nS2), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_test")'
			allocate(S1_err(nS1), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_err")'
			allocate(S2_err(nS2), stat=ier)
			if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_err")'
			delta_avg=1d300
			version_file=S_file_version
			nIntegrals_missing=0
			R_atom_prev=-1d0
			R_atom_delta_prev=-1d0
			call Read_S_int(program_version_n_file,program_timestamp_n_file,program_version_a_file,program_timestamp_a_file,S_int_timestamp,Z,T,Ep00,IV,ion,nuclear_model,Rn,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,&
				delta_avg,delta_avg_test,delta_range,A_avg,A_avg_test,A_range,r_original,r,Q,S1,S2,defined(1:nS1,1),defined(1:nS2,2),nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix0,suffix0,0,&
				0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,0,index_min_max,S_min_max,error_min_max,1,sz,&
				nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
				Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
				tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
				version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
				l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
				V_parms_file,appr_file,nexp_file,factor_file,exp_file,nbp_file,rmin_file,rmax_file,V_scr_0_file,nuclear_model_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file,Rn_grid_file)
			if (ver/=0) tol_delta=tol_delta_file
			deallocate(S1)
			deallocate(S2)
			deallocate(S1_test)
			deallocate(S2_test)
			deallocate(S1_err)
			deallocate(S2_err)
			if (ier==0) then
			! Since nIntegrals=0 in the argument list of Read_S_int, the missing data are not flagged as an error.
				do k=kmin1,Kmax(1)
					if (k==0.or.isAbs_K(1).and.iabs(k)<Kmin(1)) cycle
					if (delta_avg(1,k)==1d300) exit
				end do
				call SaveCurTime()
				if (k<=Kmax(1)) then
					print '(A)', 'Error in S_INTEGRALS: some phase shift values are missing.'
					print *
					ier=7
				end if
				if (ier==0) then
					do k=kmin2,Kmax(2)
						if (.not.k2_used(k)) cycle
						if (delta_avg(2,k)==1d300) exit
					end do
					if (k<=Kmax(2)) then
						print '(A)', 'Error in S_INTEGRALS: some phase shift values are missing.'
						print *
						ier=7
					end if
				end if
				call AdjustStartTime()
			end if
			if (ier==7.and.isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.min(kmax1_file,kmax2_file)>=1.and.&
			    (kmax1_file<Kmax(1).or.kmax2_file<Kmax(2).or.lmax_file<lmax.and.lmax_file>=lmin)) then
				call SaveCurTime()
				if(kmax1_file<Kmax(1)) then
					Kmax(1)=kmax1_file
					print *, 'Kmax1 reduced to', kmax1_file
				end if
				if(kmax2_file<Kmax(2).or.Kmax(1)<Kmax(2)) then
					Kmax(2)=min(kmax2_file,Kmax(1))
					if (nk2_bp>0) then
						do ik2_bp=nk2_bp,2,-1
							if (k2_breakpoint(ik2_bp)<=Kmax(2)) exit
							k2_used(k2_breakpoint(ik2_bp))=.false.
							k2_used(-k2_breakpoint(ik2_bp))=.false.
						end do
						if (Kmax(2)>=k2_breakpoint(2)) then
							nk2_bp=ik2_bp
							Kmax(2)=k2_breakpoint(nk2_bp)
						else
							nk2_bp=0
							if (Kmax(2)>k2_breakpoint(1)) then
								Kmax(2)=k2_breakpoint(1)
							else
								do k2=k2_breakpoint(1),Kmax(2)+1,-1
									k2_used(k2)=.false.
									k2_used(-k2)=.false.
								end do
							end if
							k2_breakpoint(1)=0
						end if
					end if
					print *, 'Kmax2 reduced to', Kmax(2)
				end if
				if(lmax_file<lmax.or.Kmax(1)+Kmax(2)+1<lmax) then
					lmax=min(lmax_file,Kmax(1)+Kmax(2)+1)
					print *, 'lmax reduced to ', lmax_file
				end if
				print *
				call AdjustStartTime()
				deallocate(iS1_lmin)
				deallocate(iS2_lmin)
				deallocate(iS1_lmax)
				deallocate(iS2_lmax)
				deallocate(pos1)
				deallocate(pos2)
				deallocate(pos_k)
				deallocate(nla1)
				deallocate(nla2)
				deallocate(nla1_)
				deallocate(nla2_)
				if (allocated(la1)) deallocate(la1)
				if (allocated(la2)) deallocate(la2)
				goto 3
			end if
			if (ier==7.and.ver<25.and.l_interp1>=0.and.l_k2_thr>0.and.&
				min(kmax1_file,kmax2_file)>=1.and.kmax1_file>=Kmax(1).and.kmax2_file>=Kmax(2).and.lmax_file>=lmax.and.&
				l_interp1_file==l_interp1.and.l_step_incr_file==l_step_incr.and.l_step_max_file==l_step_max) then
				print '(A)', 'Note: the input data file was created with an older version of BREMS, which always used "l_k2_thr=0".'
				print *
			end if
			if (ier/=0) then
				if (ier==5) then
					print '(A)', 'Error in S_INTEGRALS: the data files do not exist.'
					print *
				else if (ier/=8) then
					print *, 'Kmax1_file =',kmax1_file
					print *, 'Kmax2_file =',kmax2_file
					print *, 'lmax_file  =',lmax_file
					print *
				end if
				stop
			end if
			if (err_Z>=0d0.or.err_E>=0d0.or.err_IV>=0) then
				print '(A)', 'Error in S_INTEGRALS: values of the physical parameters in the data file are different from the required values.'
				print *
				stop
			end if
			if (.not.asymp) then
				print '(A)', 'Error in S_INTEGRALS: not all wave functions have attained the asymptotic form. This means that the available phase shift values are not reliable.'
				print *
				stop
			end if
		end if
		if (Ep==0d0.and.split_n==0.and.split_a==0) then
			do n=1,20 ! Up to 20 open attempts
				inquire(FILE=fileName, EXIST=exists_tmp)
				open(15,file=fileName,form='UNFORMATTED',access='STREAM',iostat=ier)
				if (ier==0.or.exists_tmp) exit
				call WriteErrorMessage(fileName,n,20,.true.)
			end do
			if (ier/=0) stop 'Failure to open a file.'
			call fseek(15,0,2,ier)
			fsize=ftell(15)
			rewind(15)
		end if
	else
		allocate(S1_test(nS1), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_test")'
		allocate(S2_test(nS2), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_test")'
		allocate(S1_err(nS1), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_err")'
		allocate(S2_err(nS2), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_err")'
		version_file=S_file_version
		nIntegrals_missing=nIntegrals_nonInterp
		R_atom_prev=-1d0
		R_atom_delta_prev=-1d0
		if (.not.exists_n) then ! this is possible only with exists.and.(overwrite.or.iSkip==-3)
			if (i_data==1) then
				suffix2=suffix
			else
				suffix2=trim(suffix)//'+'
			end if
			call Read_S_int(program_version_n_file,program_timestamp_n_file,program_version_a_file,program_timestamp_a_file,S_int_timestamp,Z,T,Ep0,IV,ion,nuclear_model,Rn,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,&
				delta_avg,delta_avg_test,delta_range,A_avg,A_avg_test,A_range,r_original,r,Q,S1,S2,defined(1:nS1,1),defined(1:nS2,2),nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix,suffix2,0,&
				0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,1,sz,&
				nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
				Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
				tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
				version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
				l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
				V_parms_file,appr_file,nexp_file,factor_file,exp_file,nbp_file,rmin_file,rmax_file,V_scr_0_file,nuclear_model_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file,Rn_grid_file)
		else
			if (i_data==1) then
				suffix2=trim(suffix)//'_n'
			else
				suffix2=trim(suffix)//'+_n'
			end if
			call Read_S_int(program_version_n_file,program_timestamp_n_file,program_version_a_file,program_timestamp_a_file,S_int_timestamp,Z,T,Ep0,IV,ion,nuclear_model,Rn,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,&
				delta_avg,delta_avg_test,delta_range,A_avg,A_avg_test,A_range,r_original,r,Q,S1,S2,defined(1:nS1,1),defined(1:nS2,2),nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix,suffix2,0,&
				0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,1,sz,&
				nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
				Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
				tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
				version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
				l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
				V_parms_file,appr_file,nexp_file,factor_file,exp_file,nbp_file,rmin_file,rmax_file,V_scr_0_file,nuclear_model_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file,Rn_grid_file)
		end if
		if (ver/=0) tol_delta=tol_delta_file
		deallocate(S1_err)
		deallocate(S2_err)
		call SaveCurTime()
		if (ier==7) then
			print '(''Values of '',I10,'' numerical S integrals are missing.'')', nIntegrals_missing
			print *
		end if
		if (ier==7.and.isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.min(kmax1_file,kmax2_file)>=1.and.&
		    (kmax1_file<Kmax(1).or.kmax2_file<Kmax(2).or.lmax_file<lmax.and.lmax_file>=lmin)) then
			if(kmax1_file<Kmax(1)) then
				Kmax(1)=kmax1_file
				print *, 'Kmax1 reduced to', kmax1_file
			end if
			if(kmax2_file<Kmax(2)) then
				Kmax(2)=kmax2_file
				if (nk2_bp>0) then
					do ik2_bp=nk2_bp,2,-1
						if (k2_breakpoint(ik2_bp)<=Kmax(2)) exit
						k2_used(k2_breakpoint(ik2_bp))=.false.
						k2_used(-k2_breakpoint(ik2_bp))=.false.
					end do
					if (Kmax(2)>=k2_breakpoint(2)) then
						nk2_bp=ik2_bp
						Kmax(2)=k2_breakpoint(nk2_bp)
					else
						nk2_bp=0
						if (Kmax(2)>k2_breakpoint(1)) then
							Kmax(2)=k2_breakpoint(1)
						else
							do k2=k2_breakpoint(1),Kmax(2)+1,-1
								k2_used(k2)=.false.
								k2_used(-k2)=.false.
							end do
						end if
						k2_breakpoint(1)=0
					end if
				end if
				print *, 'Kmax2 reduced to', Kmax(2)
			end if
			if(lmax_file<lmax) then
				lmax=lmax_file
				print *, 'lmax reduced to ', lmax_file
				if (lmax_MP>lmax) lmax_MP=lmax
			end if
			print *
			call AdjustStartTime()
			deallocate(iS1_lmin)
			deallocate(iS2_lmin)
			deallocate(iS1_lmax)
			deallocate(iS2_lmax)
			deallocate(pos1)
			deallocate(pos2)
			deallocate(pos_k)
			deallocate(nla1)
			deallocate(nla2)
			deallocate(nla1_)
			deallocate(nla2_)
			if (allocated(la1)) deallocate(la1)
			if (allocated(la2)) deallocate(la2)
			if (twoSets) then
				deallocate(iS1_lmin_MP)
				deallocate(iS2_lmin_MP)
				deallocate(iS1_lmax_MP)
				deallocate(iS2_lmax_MP)
				deallocate(pos1_MP)
				deallocate(pos2_MP)
			end if
			deallocate(S1)
			deallocate(S2)
			deallocate(S1_test)
			deallocate(S2_test)
			deallocate(defined)
			goto 3
		end if
		call AdjustStartTime()
		if (ier/=0) then
			if (ier==5) then
				print '(A)', 'Error in S_INTEGRALS: the data files do not exist.'
				print *
			else if (ier/=8) then
				print *, 'Kmax1_file =',kmax1_file
				print *, 'Kmax2_file =',kmax2_file
				print *, 'lmax_file  =',lmax_file
				print *
			end if
			stop
		end if
		if (.not.exists_n) then ! this is possible only with exists.and.overwrite=.true.
			ver=S_file_version
			if (ndp/=0) then
				open(15,file=fileName,form='UNFORMATTED',access='STREAM')
				call fseek(15,0,2,ier)
				fsize=ftell(15)
				rewind(15)
			end if
		else
			if (.not.asymp) then
				print '(A)', 'Error in S_INTEGRALS: some of the available S integrals were calculated using unnormalized wave functions.'
				print *
				stop
			end if
		end if
		if (err_Z>=0d0.or.err_E>=0d0.or.err_Ep>=0d0.or.err_IV>=0.or.err_R>=0d0.or.err_ion>=0d0.or.err_nucl>=0.or.nuclear_model>0.and.err_Rn>=0d0) then
			print '(A)', 'Error in S_INTEGRALS: values of the physical parameters in the data file are different from the required values.'
			print *
			stop
		end if
		do n=1,20 ! Up to 20 open attempts
			inquire(FILE=fileName_n, EXIST=exists_tmp)
			open(16,file=fileName_n,form='UNFORMATTED',access='STREAM',iostat=ier) ! To prevent deletion or modification of the "_n" file during the computation
			if (ier==0.or.exists_tmp) exit
			call WriteErrorMessage(fileName_n,n,20,.true.)
		end do
		if (ier/=0) stop 'Failure to open a file.'
		program_version_n=program_version_n_file
		program_timestamp_n=program_timestamp_n_file
	end if
end if

call limits(lmin,lmax,nmin,nmax,Kmin,Kmax,sz,n3min,n3max,kmax1)
nmin0=nmin
nmax0=nmax
allocate(used(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)), stat=ier)
if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "used")'
call nUsed(sz,kmax1,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin,Kmax,Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
		used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
		l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
if (twoSets) then
	call limits(lmin_MP,lmax_MP,nmin_MP,nmax_MP,Kmin,Kmax,sz,n3min_MP,n3max_MP,kmax1_MP)
	allocate(used_MP(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "used_MP")'
	call nUsed(sz,kmax1_MP,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmin1,kmin1_0,kmin2,kmin2_0,Kmin,Kmax,Kmax_0,isAbs_K,k2_used,iS1_lmin_MP,iS1_lmax_MP,iS2_lmin_MP,iS2_lmax_MP,&
			used_MP,nmin0,nmax0,kmax3_MP,n1_max,n2_max,n3_max,nterms_tot_MP,nUsedIndexSets_MP,nS_integrals_MP,&
			l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_MP_nonInterp,nUsedIndexSets_MP_nonInterp,nS_integrals_MP_nonInterp)
	deallocate(used_MP)
else
	nmin_MP=nmin
	nmax_MP=nmax
	n3min_MP=n3min
	n3max_MP=n3max
	kmax1_MP=kmax1
	kmax3_MP=kmax3
	nterms_tot_MP=nterms_tot_nonInterp
	nUsedIndexSets_MP=nUsedIndexSets_nonInterp
	nS_integrals_MP=nS_integrals_nonInterp
	nIntegrals_MP=nS_integrals_nonInterp
end if
if (nS_integrals/=nIntegrals.or.nS_integrals_MP/=nIntegrals_MP) then
	print '(A)', 'Error in S_INTEGRALS when calculating the number of integrals.'
	print *
	stop
end if
if (Ep/=0d0.and.j_file/=1) then
	call SaveCurTime()
	print *, 'Number of integrals of r^2*(j or y)_n1*(j or y)_n2*j_n3          =', 4*nUsedIndexSets
	if (l_interp1>-1.and.l_interp1<lmax) print *, 'Number of non-interpolated integrals of r^2*j_n1*j_n2*j_n3       =', 4*nUsedIndexSets_nonInterp
	if (twoSets) print *, 'Number of integrals of r^2*(j or y)_n1*(j or y)_n2*j_n3 using MP =', 4*nUsedIndexSets_MP
	print *
	if (l_interp1>-1.and.l_interp1<lmax) then
		print *, 'nterms_tot           =', nterms_tot
		print *, 'nterms_tot_nonInterp =', nterms_tot_nonInterp
	else
		print *, 'nterms_tot    =', nterms_tot
	end if
	if (twoSets) print *, 'nterms_tot_MP =', nterms_tot_MP
	print *
	call AdjustStartTime()
end if

if (split_a/=0) then
	if (piece_a==0) then
		nComp=nComputers
		nThr(1:nComp)=nThreads(1:nComp)
		nThr_tot=nThreads_tot
		wt_a(1:nComp)=weight_a(1:nComp)
		nThr_tot_wt_a=nThreads_tot_wt_a
	else
		nComp=1
		wt_a(1)=1d0
	end if
	if (split_a>0) then
		open(73,file='k1minmax_a_'//trim(fileName1)//'.txt')
	else
		offset=-split_a-1
	end if
	Kmax_alt(2)=Kmax(2)
	do iPass=1,2
		if (piece_a>0) then
			nThr(1)=idnint(dble(nterms_tot_nonInterp)/piece_a)
			if (nThr(1)==0) nThr(1)=1
			nThr_tot=nThr(1)
			nThr_tot_wt_a=nThr(1)
		end if
		if (iPass==1.and.nThr_tot>1) print '(A)', 'Pass 1:'
		if (iPass==2) print '(A)', 'Pass 2:'
		if (piece_a>0.and.nThr(1)>1000.or.nThr(1)<0) then
			print '(A)', 'Warning: the number of threads is too large (it cannot exceed 1000).'
			piece_a=nterms_tot_nonInterp/1000+1
			nThr(1)=idnint(dble(nterms_tot_nonInterp)/piece_a)
			nThr_tot=nThr(1)
			nThr_tot_wt_a=nThr(1)
			print '(''Parameter "piece_a" has been increased to'',i16,'' in order to reduce the number of threads.'')', piece_a
			print *
		end if
		nterms1_dbl=dble(nterms_tot_nonInterp)/nThr_tot_wt_a
		print *
		print '(''Normalized average number of terms of the integral series per one thread ='',F19.2)',nterms1_dbl
		print *
		nterms_cur=0
		nterms_cur_dbl=0d0
		Kmin_a(1,0)=Kmin(1)
		Kmax_a(1,nThr_tot-1)=Kmax(1)
		i=0
		Kmax1_opt=0
		print '(a4,2X,a8,2X,a8,2X,a16,2X,a16)','No.','Kmin1','Kmax1','nTerms','nTerms_sum'
		do j=1,nComp
			k=1
			do while (piece_a==0.and.k<=nThr(j).or.piece_a>0.and.Kmax1_opt<Kmax(1))
				Kmin_a(2,i)=Kmin(2)
				Kmax_a(2,i)=Kmax(2)
				nterms_prev=nterms_cur
				if (i>0) Kmin_a(1,i)=Kmax_a(1,i-1)+1
				if (Kmin_a(1,i)>Kmax(1)) then ! possible only when piece_a=0
					print '(A)', 'Error in S_INTEGRALS: the specified number of threads is too large, or the difference Kmax1-Kmin1 is too small.'
					print *
					stop
				end if
				Kmax1_opt=Kmax(1)
				if (piece_a>0.or.i<nThr_tot-1) then
					if (piece_a==0) then
						nterms_cur_dbl=nterms_cur_dbl+nterms1_dbl*wt_a(j)
						nterms2_dbl=nterms_cur_dbl-nterms_prev
					else if (nterms_prev<nterms_tot_nonInterp) then
						nThr_remaining=idnint(dble(nterms_tot_nonInterp-nterms_prev)/piece_a)
						if (nThr_remaining<1) nThr_remaining=1
						nterms2_dbl=dble(nterms_tot_nonInterp-nterms_prev)/nThr_remaining
					else
						Kmax_a(1,i)=Kmax(1)
						kmin1=Kmin_a(1,i)
						if (isAbs_K(1)) kmin1=-Kmax_a(1,i)
						call S_l(sz,Kmin_a(1,i),Kmax_a(1,i),Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
								 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur,ier,.true.)
						if (ier==0) then
							call limits(lmin,lmax,nmin,nmax,Kmin_a(1,i),Kmax_a(1,i),sz,n3min,n3max,kmax1)
							call nUsed(sz,kmax1,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_a(1,i),Kmax_a(1,i),Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
									used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
									l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms1_opt,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
							goto 4
						else
							stop
						end if
					end if
					left=Kmin_a(1,i)
					right=Kmax(1)
					Kmax_a(1,i)=left
					nterms1_opt=nterms_tot_nonInterp
					width=right-left
					do while(.true.)
						if (width>1.or.width<-1) then
							step_k1=width/2
							Kmax_a(1,i)=Kmax_a(1,i)+step_k1
						end if
						kmin1=Kmin_a(1,i)
						if (isAbs_K(1)) kmin1=-Kmax_a(1,i)
						call S_l(sz,Kmin_a(1,i),Kmax_a(1,i),Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
								 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur,ier,(piece_a>0))
						if (ier==0) then
							call limits(lmin,lmax,nmin,nmax,Kmin_a(1,i),Kmax_a(1,i),sz,n3min,n3max,kmax1)
							call nUsed(sz,kmax1,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_a(1,i),Kmax_a(1,i),Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
									used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
									l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms1_cur,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
						else if (piece_a==0) then
							nterms1_cur=0
						else
							stop
						end if
						if (mod(width,2)/=0) then ! Test the alternative value of step_k1
							if (width>0) then
								Kmax_alt(1)=Kmax_a(1,i)+1
							else
								Kmax_alt(1)=Kmax_a(1,i)-1
							end if
							if (isAbs_K(1)) kmin1=-Kmax_alt(1)
							call S_l(sz,Kmin_a(1,i),Kmax_alt,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
									 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur_alt,ier,(piece_a>0))
							if (ier==0) then
								call limits(lmin,lmax,nmin,nmax,Kmin_a(1,i),Kmax_alt,sz,n3min,n3max,kmax1)
								call nUsed(sz,kmax1,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_a(1,i),Kmax_alt,Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
										used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
										l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms1_cur_alt,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
							else if (piece_a==0) then
								nterms1_cur_alt=0
							else
								stop
							end if
							if (dabs(nterms1_cur_alt-nterms2_dbl)<dabs(nterms1_cur-nIntegrals2_dbl)) then
								Kmax_a(1,i)=Kmax_alt(1)
								nterms1_cur=nterms1_cur_alt
							end if
						end if
						if (dabs(nterms1_cur-nterms2_dbl)<dabs(nterms1_opt-nterms2_dbl)) then
							Kmax1_opt=Kmax_a(1,i)
							nterms1_opt=nterms1_cur
						end if
						if (width<2.and.width>-2) exit
						if (nterms1_cur>nterms2_dbl) then
							if (step_k1>0) right=Kmax_a(1,i)
							width=left-Kmax_a(1,i)
						else
							if (step_k1<0) left=Kmax_a(1,i)
							width=right-Kmax_a(1,i)
						end if
					end do
					Kmax_a(1,i)=Kmax1_opt
				else
					call S_l(sz,Kmin_a(1,i),Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
							 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals1_cur,ier,.false.)
					if (ier==0) then
						call limits(lmin,lmax,nmin,nmax,Kmin_a(1,i),Kmax,sz,n3min,n3max,kmax1)
						call nUsed(sz,kmax1,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_a(1,i),Kmax,Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
								used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
								l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms1_opt,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
					else
						nterms1_opt=0
					end if
				end if
				4 continue				
				nterms_cur=nterms_cur+nterms1_opt
				print '(i4,2X,i8,2X,i8,2X,i16,2X,i16)',i,Kmin_a(1,i),Kmax_a(1,i),nterms1_opt,nterms_cur
				if (iPass==2.or.nThr_tot==1) then
					if (split_a>0) then
						write(73, *)Kmin_a(1,i),Kmax_a(1,i)
					else
						if (i_data==1) then
							if (i+offset<10) then
								write(fileName,'(''k1minmax_a_'',I1,''.txt'')') i+offset
							else if (i<100) then
								write(fileName,'(''k1minmax_a_'',I2,''.txt'')') i+offset
							else
								write(fileName,'(''k1minmax_a_'',I3,''.txt'')') i+offset
							end if
						else if (i+offset<10) then
							write(fileName,'(''k1minmax+_a_'',I1,''.txt'')') i+offset
						else if (i<100) then
							write(fileName,'(''k1minmax+_a_'',I2,''.txt'')') i+offset
						else
							write(fileName,'(''k1minmax+_a_'',I3,''.txt'')') i+offset
						end if
						open(73,file=fileName,position='APPEND')
						if (ftell(73)==0) write(73,'(A10,2X,A25,2X,A25,2X,A5,1X,A5,1X,A5,1X,A5,1X,A5)') 'Z','T1(MeV)','Ep(MeV)','l_int','lmax','Kmax2','Kmin1','Kmax1'
						write(73,'(F10.6,2X,1pE25.17,2X,1pE25.17,2X,I5,1X,I5,1X,I5,1X,I5,1X,I5)') Z,T(1),Ep0,l_interp1,lmax,Kmax(2),Kmin_a(1,i),Kmax_a(1,i)
						close(73)
					end if
				end if
				i=i+1
				k=k+1
			end do
		end do
		if (nThr_tot==1) exit
		if (iPass==1) then
			nterms_tot_nonInterp=nterms_cur
			print *
		end if
	end do
	if (split_a>0) close(73)
	return
end if

NEQ=2
ZA=Z*alpha

e_log10=dlog10(2.7182818284590452353602874713527d0)
do n=1,2
	y(n)=ZA*E__(n)/p(n)
	asymptFact1_Rose=dsqrt((E__(n)+1d0)/(pi_*p(n)))
	asymptFact2_Rose=dsqrt(E1(n)/(pi_*p(n)))
! Ratio of the amplitudes of the asymptotic wave function corresponding
! to the normalizations by Pratt et al (1964) and by M.E.Rose (1961):
	fact=dsqrt(pi_/(2d0*E__(n)*p(n)))
	asymptFact1=asymptFact1_Rose*fact
	asymptFact2=asymptFact2_Rose*fact
! Pre-factors in the spherical-Bessel-function expressions of u1 and u2:
	factor_E1(n)=dsqrt((E__(n)+1d0)/(2d0*E__(n)))
	factor_E2(n)=dsqrt(E1(n)/(2d0*E__(n)))
	if (n==1) then
		k_start=kmin1
	else
		k_start=kmin2
	end if
	do k=k_start,Kmax(n)
		if (k==0.or.isAbs_K(n).and.iabs(k)<Kmin(n)) cycle
		used0(n,k)=.true.
		gam(n,k)=dsqrt(k*k-ZA*ZA)
		gam1=2d0*gam(n,k)+1d0
		gy=dcmplx(gam(n,k),y(n))
		a(n,k)=gy+1d0
		b(n,k)=dcmplx(gam1,0d0)
		gam1_log=dlogam(gam1)
		gy_log=CLOGAM(gy)
		aux=-dcmplx(k,-y(n)/E__(n))/gy
		exp_ieta=cdsqrt(aux)
		eta=datan2(dimag(exp_ieta),dreal(exp_ieta))
! Calculation of the energy-scale normalization factors [M. E. Rose (1961),p.194]:
		normFact=exp_ieta*gy
		exp0=e_log10*(dlog(2d0)*gam(n,k)+0.5d0*pi_*y(n)+DREAL(gy_log)-gam1_log)
		if (iExact==0) then
			iexp0=idnint(exp0)
			normFact=normFact*1d1**(exp0-iexp0)
		else
			normFact=normFact*1d1**exp0
		end if
		if (k>0) then ! u2/r**gam must be positive when r=0
			if (dimag(normFact)>0d0) then
				eta=eta+pi_
				exp_ieta=-exp_ieta
				normFact=-normFact
			end if
		else ! (-1)**k * u1/r**gam must be negative when r=0
			if (mod(k,2)==0) then
				i_fact=1
			else
				i_fact=-1
			end if
			if (dreal(normFact)*i_fact<0d0) then
				eta=eta+pi_
				exp_ieta=-exp_ieta
				normFact=-normFact
			end if
		end if
		normFact1_0(n,k)=normFact*asymptFact1_Rose
		normFact2_0(n,k)=-normFact*asymptFact2_Rose
		if (IV==1) then
			! The phase shift for the exact point-Coulomb wave functions (defined as
			! in [M. E. Rose (1961),p.194]), excluding the logarithmic term depending
			! on r (the phase correction integral):
			gy_arg=dimag(gy_log)
			delta00=-gy_arg+eta-0.5d0*pi_*gam(n,k)
			! Modify delta according to Tseng and Pratt (1971), i.e., add (k + 1) * pi/2:
			delta0(n,k) = delta00 + (k + 1) * 0.5d0 * pi_
			call adjust_delta(delta0(n,k))
			if (iExact==2) then
				delta_avg(n,k) = delta0(n,k)
				if (k<0) then
					delta_avg(n,k) = delta0(n,k) - 0.5d0 * pi_
					call adjust_delta(delta_avg(n,k))
				end if
				A_avg(n,k) = 1d0
			end if
		end if
		if (iExact==0) iexp_0(n,k)=iexp0
	end do
end do

p(3)=Ep
ratio(1)=1d0
ratio(2)=p(2)/p(1)
ratio(3)=Ep/p(1)
call mpgetprecwords(n_words)
call mpsetprec(3000)
p_MP(3)=(MPREALD(T(1))-MPREALD(T(2)))/MPREALD(emc2)
call mpsetprecwords(n_words)

if (readNumerical) then
	call SaveCurTime()
	print '(A)', 'The numerical integrals loaded from the existing file.'
	if (testRun) then
		print '(A)', 'The test numerical integration data are available.'
	else
		print '(A)', 'The test numerical integration data are not available.'
	end if
	print *
	if (R_atom_file/=R_atom.and.Ep==0d0.and.(IV==1.or.ion/=0d0).and.isAbs0_K(1)/=0.and.isAbs0_K(2)/=0.and.Kmin(1)==1.and.Kmin(2)==1.and.Kmax(1)<=idnint(p(1)*R_atom_file)) then
		print '(''WARNING: soft-photon cross sections for an ion may be inaccurate if Kmax < p*R_atom ='',1pE8.1,'' (current value of Kmax is equal to'',I5,'').'')', p(1)*R_atom_file,Kmax(1)
		print *
	end if
	call AdjustStartTime()
	R_atom=R_atom_file
	R_atom_delta=R_atom_delta_file
	if (R_atom==0d0) then
		if (tol_A==0d0) then
			print '(A)', 'Error in S_INTEGRALS: when R_atom = 0, tol_A cannot be zero.'
			print *
			stop
		else if (tol_delta==0d0) then
			print '(A)', 'Error in S_INTEGRALS: when R_atom = 0, tol_delta cannot be zero.'
			print *
			stop
		end if
	end if
	pr_transition2=pr_transition2_file
	call Ra(R_atom,r0_min,r0_Kmax_p_min,r_tol_V,k1abs_max,k2abs_max,pr_transition2,T(1),p(1),p(2),Ep)
	if (R_atom_file>=0d0.and.(R_atom_init<0d0.or.R_atom_init_file<0d0)) then
		call SaveCurTime()
		print *, 'Cutoff radius of the potential function =',R_atom
		print *
		call AdjustStartTime()
	end if
	R_atom_init=R_atom_init_file
end if

if (pr_Bessel<0d0) pr_Bessel=-pr_Bessel*p(2)

if (pr_transition>0d0) then
	r_transition=pr_transition/p(2)
else if (pr_transition<0d0) then
	r_transition=-pr_transition
else ! pr_transition = 0 (possible only in the case of a tabular potential, i.e., when IV >= 3, or when appr > 1)
	r_transition=bp(1)
end if
if (tabular_potential.and.pr_transition/=0d0.and.r_transition>(1d0+1d-14)*bp(1).and.(.not.analyticalOnly).and.(.not.readNumerical)) then
	print '(A)', 'Error in S_INTEGRALS: r_transition is greater than the radial coordinate of the initial breakpoint of the V(r) data table.'
	print *
	stop
end if

if ((.not.readNumerical).and.(.not.analyticalOnly)) then
	if (Ep/=0d0.or.calculatePhaseShifts) then
		call Ra(R_atom,r0_min,r0_Kmax_p_min,r_tol_V,k1abs_max,k2abs_max,pr_transition2,T(1),p(1),p(2),Ep)
		call SaveCurTime()
		if (Ep==0d0) then
			print '(''Minimum cutoff radius of the potential function ='',1pE15.8)', r0_min
			print *
		end if
		if (default_R_atom_delta) then
			R_atom_delta=dmax1(r0_Kmax_p_min*k1abs_max/p(1),r0_Kmax_p_min*k2abs_max/p(2),R_atom_delta_min)
			if (R_atom_delta>r0_min) then
				print '(''r0 will be extended to '',1pE16.8,''.'')', R_atom_delta
				print *
			end if
		else if (r0_min>R_atom_delta.and.r0_min>0d0.and.r0_min<dmax1(k1abs_max/p(1),k2abs_max/p(2))) then
			print '('' Warning: the minimum cutoff radius of the potential function ('',1pE14.7,'') is less than max(|kappa_1|/p1,|kappa_2|/p2) ='',E14.7,''.'')', r0_min, dmax1(k1abs_max/p(1),k2abs_max/p(2))
			print '(A)', ' Calculation of the spherical Bessel functions at the minimum cutoff radius by forward recursion may be subject to numerical instabilities.'
			print *
		end if
		if (R_atom_delta>0d0.and.(default_R_atom_delta.or.R_atom_delta>=r0_min).and.R_atom_delta<dmax1(k1abs_max/p(1),k2abs_max/p(2)).and.R_atom_delta>r0_min) then
			print '('' Warning: the value of the maximum radius for numerical solution of the coupled radial Dirac equations (R_atom_delta ='',1pE14.7,'') is less than max(|kappa_1|/p1,|kappa_2|/p2) ='',E14.7,''.'')', R_atom_delta, dmax1(k1abs_max/p(1),k2abs_max/p(2))
			print '(A)', ' Calculation of the spherical Bessel functions at r = R_atom_delta by forward recursion may be subject to numerical instabilities.'
			print *
		end if
		call AdjustStartTime()
	end if
	nIntegrals_missing=nIntegrals_nonInterp
	defined_l=0
	lmin_undefined=lmin
	lmax_undefined=lmax
end if

nSets_n=0
if ((.not.readNumerical).and.(.not.analyticalOnly).and.update_n/=0.and.Ep/=0d0.and.j_file/=1) then
	inquire(file=prefix_suffix_n,exist=exists_update_n)
	if (exists_update_n) then
		open(10,file=prefix_suffix_n,position='APPEND',iostat=ier)
		if (ier==0) then
			if (ftell(10)/=0) then
				rewind(10)
				read(10,*,iostat=ier_n) nSets_n
				if (ier_n/=0) then
					write(6, '(''Error in S_INTEGRALS while reading the number of prefix-suffix pairs from the first non-empty line of file "'',A,''".'')') trim(prefix_suffix_n)
					print *
					stop
				end if
				if (nSets_n<1) then
					write(6, '(''Error in S_INTEGRALS: the number of prefix-suffix pairs specified in the first non-empty line of file "'',A,''" is less than 1.'')') trim(prefix_suffix_n)
					print *
					stop
				end if
				if (nSets_n>1000) then
					write(6, '(''Error in S_INTEGRALS: the number of prefix-suffix pairs specified in the first non-empty line of file "'',A,''" is greater than 1000.'')') trim(prefix_suffix_n)
					print *
					stop
				end if
			else
				close(10)
				exists_update_n=.false.
				write(6, '(''Error in S_INTEGRALS: the file "'',A,''" is empty.'')') trim(prefix_suffix_n)
			end if
		else
			exists_update_n=.false.
			write(6, '(''Error in S_INTEGRALS: the file "'',A,''" could not be opened.'')') trim(prefix_suffix_n)
		end if
	else
		write(6, '(''Error in S_INTEGRALS: the file "'',A,''" does not exist.'')') trim(prefix_suffix_n)
	end if
	if (.not.exists_update_n) then
		print *
		stop
	end if
	allocate(S1_test(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_test")'
	allocate(S2_test(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_test")'
	allocate(S1_err(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_err")'
	allocate(S2_err(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_err")'
	ier_n=0
	R_atom_prev=-1d0
	R_atom_delta_prev=-1d0
	update_n_warning=.false.
	do iSet_n=1,nSets_n
		read(10,*,iostat=ier_n) prefix_n(iSet_n)
		if (ier_n/=0) exit
		read(10,*,iostat=ier_n) suffix_n(iSet_n)
		if (ier_n/=0) exit
		version_file=S_file_version
		call Read_S_int(program_version_n_file,program_timestamp_n_file,program_version_a_file,program_timestamp_a_file,S_int_timestamp,Z,T,Ep0,IV,ion,nuclear_model,Rn,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,delta_avg,delta_avg_test,delta_range,&
			A_avg,A_avg_test,A_range,r_original,r,Q,S1,S2,defined(1:nS1,1),defined(1:nS2,2),nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun_file,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix_n(iSet_n),suffix_n(iSet_n),0,&
			0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,1,sz,&
			nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,(iSet_n==1),&
			Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
			tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom_file,R_atom_delta_file,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
			version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
			l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
			V_parms_file,appr_file,nexp_file,factor_file,exp_file,nbp_file,rmin_file,rmax_file,V_scr_0_file,nuclear_model_file,mass_file,Rn_file,lred_Rn_thr_file,Rn_max_file,Rn_cutoff_file,Rn_grid_file)
		if (ier/=0.and.ier/=7) then
			if (ier==5) then
				if (iabs(update_n)==2) then
					if (.not.update_n_warning) then
						call SaveCurTime()
						print '(A)', 'Warning: some of the required files with S integral data do not exist.'
						print *
						call AdjustStartTime()
						update_n_warning=.true.
					end if
					cycle
				end if
				print '(A)', 'Error in S_INTEGRALS: the data files do not exist.'
				print *
			end if
			stop
		end if
		if (err_Z>=0d0.or.err_E>=0d0.or.err_Ep>=0d0.or.err_IV>=0.or.err_R>=0d0.or.err_ion>=0d0.or.err_nucl>=0.or.nuclear_model>0.and.err_Rn>=0d0) then
			print '(A)', 'Error in S_INTEGRALS: values of the physical parameters in the data file are different from the required values.'
			print *
			stop
		end if
		if (.not.asymp) then
			print '(A)', 'Error in S_INTEGRALS: some of the available S integrals were calculated using unnormalized wave functions.'
			print *
			stop
		end if
		if (nIntegrals_missing==0) exit
	end do
	close(10)
	if (ier_n/=0) then
		write(6, '(''Error in S_INTEGRALS while reading the prefix-suffix pairs from the file "'',A,''".'')') trim(prefix_suffix_n)
		print *
		stop
	end if
	call SaveCurTime()
	if (R_atom_prev>=0d0.and.dabs(R_atom_file-R_atom)>1d-14*dmax1(R_atom_file,R_atom).or.&
		R_atom_delta_prev>=0d0.and.dabs(R_atom_delta_file-R_atom_delta)>1d-14*dmax1(R_atom_delta_file,R_atom_delta).and.(R_atom_delta>(1d0+1d-12)*R_atom.or.R_atom_delta_file>(1d0+1d-12)*R_atom_file)) then
		print '(A)', 'Warning: values of the cutoff radius (R_atom) or of the point of transition to analytical integration (R_atom_delta) in the data file are different from the required values. The available data will not be used.'
		print *
		defined=0
		nIntegrals_missing=nIntegrals_nonInterp
	else
		if (R_atom_delta_prev>=0d0.and.dabs(R_atom_delta_file-R_atom_delta)>1d-14*dmax1(R_atom_delta_file,R_atom_delta)) then
			print '(''Warning: value of R_atom_delta will be changed to the value stored in the data files ('',1pE23.16,'').'')', R_atom_delta_file
			print *
			R_atom_delta=R_atom_delta_file
		end if
		if (nIntegrals_missing>0) then
			print '(''Values of '',I10,'' numerical S integrals are missing. Only the missing integrals will be calculated.'')', nIntegrals_missing
			print *
		else if (testRun_file.or.(.not.testRun)) then
			print '(A)', 'Values of all required numerical S integrals are available in the indicated data files.'
			print *
			program_version_n=program_version_n_file
			program_timestamp_n=program_timestamp_n_file
		end if
	end if
	call AdjustStartTime()
	if (.not.testRun) then
		deallocate(S1_test)
		deallocate(S2_test)
	end if
	deallocate(S1_err)
	deallocate(S2_err)
	defined_l=1
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			pos_init(1)=pos1(k1,k2)
			pos_init(2)=pos2(k1,k2)
			l_start(1)=iS1_lmin(k1,k2)
			l_end(1)=iS1_lmax(k1,k2)
			l_start(2)=iS2_lmin(k1,k2)
			l_end(2)=iS2_lmax(k1,k2)
			do m=1,2
				if (l_start(m)>l_end(m)) cycle
				call DefineBreakpoints(sz,l_start(m),l_end(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				pos0=pos_init(m)
				do ibp_l=1,nbp_l
					pos=pos0+laa(ibp_l)
					if (defined(pos,m)==0) defined_l(l_start(m)+2*laa(ibp_l),m)=0
				end do
			end do
		end do
	end do
	do l=lmin,lmax
		if (defined_l(l,1)==0.or.defined_l(l,2)==0) exit
	end do
	lmin_undefined=l
	do l=lmax,lmin,-1
		if (defined_l(l,1)==0.or.defined_l(l,2)==0) exit
	end do
	lmax_undefined=l
end if

if (analyticalOnly) then
	ncalc=1
	delta_avg=0d0
	startTime(1)=startTime(2)
	startTime_CPU(1)=startTime_CPU(2)
	goto 16
end if

if (Ep==0d0) then
	if (.not.calculatePhaseShifts) then
		call SaveCurTime()
		print '(A)', 'The phase shift values loaded from the existing file.'
		print *
		call AdjustStartTime()
		goto 30
	else if (iExact==2) then
		goto 30
	end if
end if

if (readNumerical) goto 20

if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	allocate(pos1_tmp(kmin2:Kmax(2),kmin1:Kmax(1)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos1_tmp")'
	allocate(pos2_tmp(kmin2:Kmax(2),kmin1:Kmax(1)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "pos2_tmp")'
	allocate(l_S1_tmp(nIntegrals_missing), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "l_S1_tmp")'
	allocate(l_S2_tmp(nIntegrals_missing), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "l_S2_tmp")'
end if

if (testRun.and.Ep/=0d0.and.j_file/=1) then
	if (.not.allocated(S1_test)) then
		allocate(S1_test(nS1), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_test")'
	end if
	if (.not.allocated(S2_test)) then
		allocate(S2_test(nS2), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_test")'
	end if
	allocate(S1_bak(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_bak")'
	allocate(S2_bak(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_bak")'
end if
call SaveCurTime()
if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	print '(A)', 'Calculating the continuum wave functions and the numerical integrals...'
else
	print '(A)', 'Calculating the continuum wave functions...'
end if
r_incr_max2=5d-2*r_transition
if (r_incr_max>r_incr_max2) then
	f=r_incr_max2/r_incr_max
	print '(''pr_incr and r_incr_max reduced by a factor of '',F9.7)', f
	print *
	pr_incr=f*pr_incr
	pr_incr_init=pr_incr
	if (round_up_r0) pr_incr_init=-pr_incr
	r_incr_max=r_incr_max2
	r_incr_max_init=r_incr_max
	if (step(1)>0.5d0*pr_incr) then
		step(1)=0.5d0*pr_incr
		step_init=step(1)
		if (method==1) then
			print '(A)', 'step(1) set equal to 0.5 * pr_incr'
			print *
		end if
	end if
end if
call AdjustStartTime()
r_incr_max2_bak=r_incr_max2
prec_loss_thr=prec_loss_thr_init
if (j_file==1) pos_j=0

pr_final(1:2)=0d0
r0_final=0d0

nterms3_max=0
nterms3_max_prev=0

iRun=1
call mpgetprecwords(n_words0)

5 continue

pos_tmp_S1=0
pos_tmp_S2=0
nS1_tmp=0
nS2_tmp=0
if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	pos_1=1
	pos_2=1
	pos_1_tmp=0
	pos_2_tmp=0
	nk1k2=0
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			nk1k2=nk1k2+1
			pos_k(k1,k2)=nk1k2
			pos1_tmp(k2,k1)=pos_1_tmp
			offset=0
			pos0=pos1(k1,k2)
			l0=iS1_lmin(k1,k2)
			la_2_max=nla1(k1,k2)
			do la_2=1,la_2_max
				la=la1(pos_1)
				pos=pos0+la
				if (defined(pos,1)==0) then
                    pos_1_tmp=pos_1_tmp+1
					l_S1_tmp(pos_1_tmp)=l0+2*la
					offset=offset+1
					if (pos==pos_S1) pos_tmp_S1=pos_1_tmp
				end if
				pos_1=pos_1+1
			end do
			nla1_(k2,k1)=offset
			pos2_tmp(k2,k1)=pos_2_tmp
			offset=0
			pos0=pos2(k1,k2)
			l0=iS2_lmin(k1,k2)
			la_2_max=nla2(k1,k2)
			do la_2=1,la_2_max
				la=la2(pos_2)
				pos=pos0+la
				if (defined(pos,2)==0) then
                    pos_2_tmp=pos_2_tmp+1
					l_S2_tmp(pos_2_tmp)=l0+2*la
					offset=offset+1
					if (pos==pos_S2) pos_tmp_S2=pos_2_tmp
				end if
				pos_2=pos_2+1
			end do
			nla2_(k2,k1)=offset
		end do
    end do
	nS1_tmp=pos_1_tmp
	nS2_tmp=pos_2_tmp
	if (allocated(S1_tmp)) deallocate(S1_tmp,S2_tmp,f1,f2)
	allocate(S1_tmp(nS1_tmp), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_tmp")'
	allocate(S2_tmp(nS2_tmp), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_tmp")'
	allocate(f1(nS1_tmp), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "f1")'
	allocate(f2(nS2_tmp), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "f2")'
end if

call SetStartTime(1)

if (iRun==1) then
	nP=2*(npoints_NC-1)
else ! iRun=2
	nP=npoints_NC-1
end if
BesselJ_conv=0
if (nterms3_max0/=0.and.nmult_ratio>0d0.and.Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	! The total number of multiplications in the case "nterms3_max=0" is nP*(nS1_tmp+nS2_tmp).
	! The factor that must be multiplied by nterms3+1 to obtain nmult is 2*nP*nk1k2+nS1_tmp+nS2_tmp.
	nterms3_max=max0(idnint(nP*(nS1_tmp+nS2_tmp)*nmult_ratio/(2*nP*nk1k2+nS1_tmp+nS2_tmp))-1,0)
	if (nterms3_max0>=0.and.nterms3_max>nterms3_max0) nterms3_max=nterms3_max0
	if (nterms3_max/=nterms3_max_prev) then
		print '(''nterms3_max =       '',i5)', nterms3_max
		nterms3_max_prev=nterms3_max
	end if
	if (allocated(g3)) deallocate(g3,S1_tmp_part,S2_tmp_part,f1_part,f2_part)
	if (nterms3_max>0) then
		allocate(g3(0:(nterms3_max+1)*(max0(1,lmax_undefined)+1)-1), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "g3")'
		allocate(S1_tmp_part(nk1k2*(nterms3_max+1)), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1_tmp_part")'
		allocate(S2_tmp_part(nk1k2*(nterms3_max+1)), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2_tmp_part")'
		allocate(f1_part(nk1k2*(nterms3_max+1)), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "f1_part")'
		allocate(f2_part(nk1k2*(nterms3_max+1)), stat=ier)
		if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "f2_part")'
	end if
end if
if (r_incr_max>r_incr_max2*iRun) then
	f=r_incr_max2*iRun/r_incr_max
	pr_incr=f*pr_incr
	r_incr_max=r_incr_max2
	if (step(1)>0.5d0*pr_incr) step(1)=0.5d0*pr_incr
end if
pr_tr=0d0
u1=0d0
u2=0d0
u1_max=0d0
u2_max=0d0
y1_prev=0d0
y2_prev=0d0
r_gam_log=0d0
r_gam_log1=0d0
nt=0
sum_A=0d0
sum_A2=0d0
sum_delta=0d0
sum_delta2=0d0
pr_asymp=0d0
pr_asymp(1,0)=1d0
pr_asymp(2,0)=1d0
A_delta_range_tol_achieved=.false.
Kabs_Bes_min=0
Kabs_Bes_max=-1
series=.TRUE.
series_all=.TRUE.
iexp=0
do n=1,2
	fact=dsqrt(pi_/(2d0*E__(n)*p(n)))
	if (n==1) then
		k_start=kmin1
	else
		k_start=kmin2
	end if
	do k=k_start,Kmax(n)
		if (k==0.or.isAbs_K(n).and.iabs(k)<Kmin(n)) cycle
! The energy-scale normalized initial values of y1,2=u1,2/r**gam
! in the case of unscreened point charge [M. E. Rose (1961), p.194]:
		y1t_0_Escale=dreal(normFact1_0(n,k))
		y2t_0_Escale=dimag(normFact2_0(n,k))
		exp0=dlog10(p(n))*gam(n,k)
		if (iExact==0) then
			iexp0=idnint(exp0)
			exp0_fact=1d1**(exp0-iexp0)
			y1t_0_Escale=y1t_0_Escale*exp0_fact
			y2t_0_Escale=y2t_0_Escale*exp0_fact
			iexp(n,k)=iexp_0(n,k)+iexp0
		else
			exp0_fact=1d1**exp0
			y1t_0_Escale=y1t_0_Escale*exp0_fact
			y2t_0_Escale=y2t_0_Escale*exp0_fact
		end if
! The initial values of y1 and y2 in the case of the point
! charge using the normalization factor by Pratt et al (1964):
		y1t_0_Pratt=y1t_0_Escale*fact
		y2t_0_Pratt=y2t_0_Escale*fact
! Calculation of the normalization factors defined by Pratt et al (1964). This is done in order to ensure that subroutine u1_u2
! returns the same results as those obtained by the series solution of the Dirac equation (without this change, it would return
! the energy-scale normalized wave function as defined in the textbook by M. E. Rose (1961), p.194):
		normFact1(n,k)=normFact1_0(n,k)*fact
		normFact2(n,k)=normFact2_0(n,k)*fact
! The initial values for the series solution of the Dirac equation:
		if (k>0) then
			Y0(2,n,k)=y2t_0_Pratt
			if (ZA/=0d0.and.V_scr_0==1) then
				Y0(1,n,k)=Y0(2,n,k)*(k-gam(n,k))/ZA
			else
				Y0(1,n,k)=0d0
			end if
		else
			Y0(1,n,k)=y1t_0_Pratt
			if (ZA/=0d0.and.V_scr_0==1) then
				Y0(2,n,k)=Y0(1,n,k)*ZA/(k-gam(n,k))
			else
				Y0(2,n,k)=0d0
			end if
		end if
	end do
end do

if (V_scr_0==0) then
	do n=1,2
		if (n==1) then
			k_start=kmin1
		else
			k_start=kmin2
		end if
		do k=k_start,Kmax(n)
			if (k==0.or.isAbs_K(n).and.iabs(k)<Kmin(n)) cycle
			gam(n,k)=iabs(k)
		end do
	end do
end if

do n=1,2
	if (n==1) then
		k_start=kmin1
		k_end=Kmax(n)
	else
		k_start=kmin2
		k_end=Kmax(n)
	end if
	do k=k_start,k_end
		exp_fact(n,k)=1d1**iexp(n,k)
	end do
end do

n_max=2

if (Ep/=0d0) then
	k_start=max0(1,lmin_undefined)
	k_end=max0(1,lmax_undefined)
	do k=k_start,k_end
		gam(3,k)=k
	end do
	if (n_max==3) then
		fact=0d0
		do k=k_start,k_end
			fact=fact-dlog10(2d0*k-1d0)
			exp0=dlog10(Ep)*(k-1)+fact
			iexp(3,k)=idnint(exp0)
			exp_fact(3,k)=1d1**iexp(n,k)
			Y0(1,3,k)=0d0
			Y0(2,3,k)=1d1**(exp0-iexp(3,k))
		end do
	else
		do k=k_start,k_end
			series(3,k)=.FALSE.
			iexp(3,k)=0
			exp_fact(3,k)=1d0
			Y0(1,3,k)=0d0
			Y0(2,3,k)=1d0
		end do
	end if
end if

Jtest_start=0
iJtest=0
BesselJ_nonZero=.false.

nCalls=0
iexp_Y0=iexp

nAsympt_remaining(1)=Kmax(1)-Kmin(1)+1
if (isAbs_K(1)) then
	nAsympt_remaining(1)=nAsympt_remaining(1)*2
else if (Kmax(1)*Kmin(1)<=0) then
	nAsympt_remaining(1)=nAsympt_remaining(1)-1
end if
if (nk2_bp==0) then
	nAsympt_remaining(2)=Kmax(2)-Kmin(2)+1
	if (isAbs_K(2)) then
		nAsympt_remaining(2)=nAsympt_remaining(2)*2
	else if (Kmax(2)*Kmin(2)<=0) then
		nAsympt_remaining(2)=nAsympt_remaining(2)-1
	end if
else
	nAsympt_remaining(2)=0
	do k=kmin2,Kmax(2)
		if (k2_used(k)) nAsympt_remaining(2)=nAsympt_remaining(2)+1
	end do
end if
if (Ep==0d0) then
	do k=kmin2,Kmax(2)
		if (.not.k2_used(k)) cycle
		if (used0(1,k)) nAsympt_remaining(2)=nAsympt_remaining(2)-1
	end do
end if
nseries=nAsympt_remaining(1)+nAsympt_remaining(2)

r=0d0
r_prev=0d0
if (iRun==1) then
	call Ra(R_atom,r0_min,r0_Kmax_p_min,r_tol_V,k1abs_max,k2abs_max,pr_transition2,T(1),p(1),p(2),Ep)
	if (default_R_atom_delta) R_atom_delta=dmax1(r0_Kmax_p_min*k1abs_max/p(1),r0_Kmax_p_min*k2abs_max/p(2),R_atom_delta_min)
	if (R_atom>0d0) then
		ibp=1
		if (tabular_potential) then
			do while(bp(ibp)<=(1d0-1d-14)*R_atom)
				ibp=ibp+1
				if (ibp>nbp) exit
			end do
		end if
		Q_factor_calculated=.false.
		y_=y(1)
		Q_max(1)=PHASE_CORRECTION(R_atom,p(1))
		y_=y(2)
		Q_max(2)=PHASE_CORRECTION(R_atom,p(2))
		if (j_file==2) then
			read(17,iostat=ier) R_atom_delta_file,Ep_file,lmin_file,lmax_file
			if (ier/=0) then
				print '(''An error occurred in S_INTEGRALS when attempting to read the values of parameters R_atom, Ep, lmin, lmax from file "'',A,''".'')', trim(fileName_j)
				print *
				stop
			end if
			if (R_atom_delta_file/=R_atom_delta) then
				print '(''Error in S_INTEGRALS: the value of R_atom_delta loaded from the file "'',A,''" ('',1pE23.16,'') is not equal to the required value ('',E23.16,'').'')', trim(fileName_j), R_atom_delta_file, R_atom_delta
				print *
				stop
			end if
			if (Ep_file/=Ep) then
				print '(''Error in S_INTEGRALS: the value of Ep loaded from the file "'',A,''" ('',1pE23.16,'') is not equal to the required value ('',E23.16,'').'')', trim(fileName_j), Ep_file, Ep
				print *
				stop
			end if
			if (lmin_file>lmin) then
				print '(''Error in S_INTEGRALS: the value of lmin loaded from the file "'',A,''" ('',I4,'') is greater than the required value ('',I4,'').'')', trim(fileName_j), lmin_file, lmin
				print *
				stop
			end if
			if (lmax_file<lmax) then
				print '(''Error in S_INTEGRALS: the value of lmax loaded from the file "'',A,''" ('',I4,'') is less than the required value ('',I4,'').'')', trim(fileName_j), lmax_file, lmax
				print *
				stop
			end if
		else if (j_file==1.and.pos_j==0) then
			write(17,iostat=ier) R_atom,Ep,lmin,lmax
			if (ier/=0) then
				print '(''An error occurred in S_INTEGRALS when attempting to write the values of parameters R_atom, Ep, lmin, lmax to file "'',A,''".'')', trim(fileName_j)
				print *
				stop
			end if
			pos_j=2*8+2*4
			pos_j_0=pos_j
		end if
	else
		if (j_file/=0) then
			print '(A)', 'Error in S_INTEGRALS: when j_file is non-zero, R_atom cannot be determined dynamically (it must be known beforehand).'
			print *
			stop
		end if
		Q_max=0d0
	end if
	r0_final=r0_min
	if (r0_final>0d0) r0_final=dmax1(r0_final,R_atom_delta)
	if (round_up_r0.and.r0_final>0d0) then
		r_log=dlog10(r0_final)
		i_r_log=int(r_log)
		if (r_log-i_r_log<=-1d-12) i_r_log=i_r_log-1
		r2=r0_final/1d1**i_r_log
		if (dabs(r2-1d0)<1d-12) goto 6
		if (r2-2d0<=-1d-12) then
			r0_final=2d0*1d1**i_r_log
		else if (r2-2d0<1d-12) then
			goto 6
		else if (r2-5d0<=-1d-12) then
			r0_final=5d0*1d1**i_r_log
		else if (r2-5d0<1d-12) then
			goto 6
		else if (r2-10d0<=-1d-12) then
			r0_final=10d0*1d1**i_r_log
		end if
	end if
6 continue
end if

R_a=R_atom

if (j_file==2) then
	read(17,iostat=ier) pr_incr,r_incr_max
	if (ier/=0) then
		print '(''An error occurred in S_INTEGRALS when attempting to read the initial value of p(1)*r and the maximum increment of r from file "'',A,''".'')', trim(fileName_j)
		print *
		stop
	end if
else
	delta_V_series_max=0d0
	if (r_incr_max<0d0) then
		delta_V_series_max=-r_incr_max
		ibp=1
		r_incr_max=dmin1(r_incr_max2*iRun,pr_incr/p(1))
		if (tabular_potential.and.ibp<=nbp) then
			do while(bp(ibp)<=r_incr_max*(1d0-1d-14))
				ibp=ibp+1
				if (ibp>nbp) exit
			end do
		end if
		f=1d0
		V_1=SCREENING_FUNCTION(r_incr_max)
		do while(dabs(V_1-V_scr_0)>delta_V_series_max)
			f=f*0.5d0
			r_incr_max=r_incr_max*0.5d0
			if (tabular_potential) then
				if (ibp>nbp) ibp=nbp
				do while(bp(ibp)>r_incr_max*(1d0-1d-14))
					ibp=ibp-1
				end do
				if (ibp==0) ibp=1
			end if
			V_1=SCREENING_FUNCTION(r_incr_max)
		end do
		if (f/=1d0) then
			pr_incr=f*pr_incr
			step(1)=step(1)*f
			if (iRun==1) then
				pr_incr_init=pr_incr
				if (round_up_r0) pr_incr_init=-pr_incr
				step_init=step(1)
			end if
		end if
	end if
	if (j_file==1) then
		write(17,iostat=ier) pr_incr,r_incr_max
		if (ier/=0) then
			print '(''An error occurred in S_INTEGRALS when attempting to write the initial value of p(1)*r and the maximum increment of r to file "'',A,''".'')', trim(fileName_j)
			print *
			stop
		end if
		pos_j=pos_j+2*8
	end if
end if

r_incr=pr_incr/p(1)
if (r_incr>r_incr_max) then
	f=r_incr_max/r_incr
	r_incr=r_incr_max
	step(1)=f*step(1)
	pr_incr=f*pr_incr
end if
step(2)=ratio(2)*step(1)
	
d_pr_test1=(idnint(d_pr_test0/pi_)+0.5d0)*pi_
d_pr_test2=(idnint(d_pr_test0/(pi_/ratio(2)))+0.5d0)*pi_/ratio(2)

r_incr_NC=factor_NC*r_incr
do i=1,npoints_NC
	coef_NC(i)=coef_NC0(i)*r_incr_NC
end do
r0_last=-1d0

if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	S1_tmp=0d0
	S2_tmp=0d0
	f1=0d0
	f2=0d0
end if

BesselJ(0)=1d0
do l=lmin,lmax
	if (l>0) BesselJ(l)=0d0
end do

timeOfCall=0d0
Q(1)=0d0
Q(2)=0d0
nPoints_bak=nPoints
nPoints=nPoints/20*20
if (nPoints<nPoints_bak) nPoints=nPoints+20
ipoint_NC=2
pr_test=0d0
A_range=-1d0
A_range_max=-1d0
delta_range=-1d0
delta_range_max=-1d0
ibp=1
even=.true.
i_offset=0
pr_offset=0d0
recheck_A=.false.
recheck_delta=.false.

do n=1,2
	Kabs_max(n)=max(iabs(Kmin(n)),iabs(Kmax(n)))
	if (Kmin(n)*Kmax(n)>0) then
		Kabs_min(n)=min(iabs(Kmin(n)),iabs(Kmax(n)))
	else
		Kabs_min(n)=1
	end if
	if (Kabs_Bes_min(n)>Kabs_max(n)) then
		Kabs_Bes_min(n)=0
		Kabs_Bes_max(n)=-1
	end if
end do
if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	if (nterms3_max>0) then
		g3=0d0
		S1_tmp_part=0d0
		S2_tmp_part=0d0
		f1_part=0d0
		f2_part=0d0
		nterms3_max_cur=0
		series_err_abs(0:lmax_undefined)=0d0
		BesselJ_conv=-1
	else
		BesselJ_conv=0
	end if
end if
do i=1,nPoints/iRun
	pr(1)=pr_offset+(i-i_offset)*pr_incr
	pr(2)=ratio(2)*pr(1)
	pr(3)=ratio(3)*pr(1)
	r_prev=r
	r=pr(1)/p(1)
	dlog_r=dlog(r)
	pr_bak=pr(1)
	ibp_prev=ibp
	if (tabular_potential.and.ibp<=nbp) then
		do while(bp(ibp)<=r*(1d0-1d-14))
			ibp=ibp+1
			if (ibp>nbp) exit
		end do
	end if
	update_A_delta=R_atom>0d0.and.r>=(1d0-1d-14)*R_atom.and.r0_final>0d0.and.r>=(1d0-1d-14)*r0_final.or.&
		pr(2)>pr_Bessel.and.(i==1.or.i==nPoints.or.(R_atom>0d0.or.mod(i,nP)/=0).and.&
		(.not.even).and.pr(1)-pr_test>=(1d0-1d-14)*d_pr_test1.or.even.and.pr(1)-pr_test>=(1d0-1d-14)*d_pr_test2)
	if (update_A_delta.and.nAsympt_remaining(1)+nAsympt_remaining(2)>0.and.(R_atom==0d0.or.r<(1d0-1d-14)*R_atom.or.r0_final==0d0.or.r<(1d0-1d-14)*r0_final)) then
		A_range_max=-1d0
		delta_range_max=-1d0
	end if
	Q_factor_calculated=.false.
	if (Ep/=0d0.and.(j_file==1.or.nIntegrals_missing>0).and.nseries==0.and.Jtest_interval/=0.and.BesselJ_nonZero) then
		if (Jtest_start==0) Jtest_start=i
		if (i==Jtest_start) then
			if (n_max==2) then
				n_max=3
			else
				n_max=2
			end if
			Jtest_duration_tot(1:2)=0d0
			if (Jtest_interval>0) then
				iJtest=1
				call CPU_TIME(Jtest_startTime)
			end if
		else if (i==Jtest_start+Jtest_interval) then
			call CPU_TIME(Jtest_duration(1))
			Jtest_duration(1)=Jtest_duration(1)-Jtest_startTime
			if (n_max==3) then
				n_max=2
			else
				n_max=3
			end if
			iJtest=2
			call CPU_TIME(Jtest_startTime)
		else if (i==Jtest_start+2*Jtest_interval) then
			call CPU_TIME(Jtest_duration(2))
			Jtest_duration(2)=Jtest_duration(2)-Jtest_startTime
			if (Jtest_duration_tot(2)/Jtest_duration(2)>5d-2.and.&
				Jtest_duration_tot(2)/Jtest_duration(2)>Jtest_duration_tot(1)/Jtest_duration(1)) then
				if (n_max==2) then
					n_max=3
				else
					n_max=2
				end if
			end if
			Jtest_start=i+Jtest_period*Jtest_interval
			iJtest=0
		end if
	end if
	do n=1,n_max
		if (n<3) then
			E_=E__(n)
			E1_=E1(n)
			y_=y(n)
			p_=p(n)
			pr_=pr(n)
			factor_E1_=factor_E1(n)
			factor_E2_=factor_E2(n)
			if (update_A_delta.or.Kabs_Bes_min(n)>0) then
				if (update_A_delta) then
					call SBESJ2(pr(n),Kabs_max(n),BesselJ,BesselY,3,2)
				else
					call SBESJ2(pr(n),Kabs_Bes_max(n),BesselJ,BesselY,3,2)
				end if
				if (R_atom<=0d0) then
					Q(n)=PHASE_CORRECTION(r,p(n))
				else if (r<(1d0-1d-14)*R_atom) then
					Q(n)=PHASE_CORRECTION(r,p(n))
					Q(n)=Q(n)-Q_max(n)
				else
					Q(n)=0d0
				end if
			end if
			if ((n==1.or.Ep/=0d0).and.update_A_delta.and.R_atom>0d0.and.r>=(1d0-1d-14)*R_atom.and.r0_final>0d0.and.r>=(1d0-1d-14)*r0_final.and.dabs(pr(n)-pr_final(n))>1d-14*dmax1(pr(n),pr_final(n))) then
				SBesJY_MP_calculated(0:2*sz)=.false.
				pr_final(n)=pr(n)
			end if
		else
			E_=Ep
			E1_=Ep
			x(0)=1d0
			x(1)=mod(i,nP)*r_incr
			if (x(1)==0d0) x(1)=nP*r_incr
			do j=2,nterms3_max
				x(j)=x(j-1)*x(1)
			end do
		end if
		if (n==1) then
			k_start=kmin1
			k_end=Kmax(n)
		else if (n==2) then
			k_start=kmin2
			k_end=Kmax(n)
		else
			k_start=max0(1,lmin_undefined)
			k_end=max0(1,lmax_undefined)
		end if
		if (n==3.and.iJtest>0) call CPU_TIME(Jtest_startTime2)
		do k=k_start,k_end
			gam_=gam(n,k)
			if (n<3) then
				if (n==1) then
					if (k==0.or.isAbs_K(1).and.iabs(k)<Kmin(1)) cycle
				else if (.not.k2_used(k)) then
					cycle
				end if
				if (Ep==0d0.and.n==2.and.used0(1,k)) cycle
				if (pr_asymp(n,k)>0d0) then
					if (k>0) then
						Bj_k=BesselJ(k)
						Bj_k1=BesselJ(k-1)
						By_k=BesselY(k)
						By_k1=BesselY(k-1)
					else
						if (mod(k,2)==0) then
							i_fact=1
						else
							i_fact=-1
						end if
						Bj_k=i_fact*BesselY(-k-1)
						Bj_k1=-i_fact*BesselY(-k)
						By_k=-i_fact*BesselJ(-k-1)
						By_k1=i_fact*BesselJ(-k)
					end if
					delta=delta_avg(n,k)+Q(n)
					fcos=dcos(delta)
					fsin=dsin(delta)
					if (k>0) then
						u1(k,n)=r*factor_E1(n)*(fcos*Bj_k-fsin*By_k)
						u2(k,n)=r*factor_E2(n)*(fcos*Bj_k1-fsin*By_k1)
					else
						u1(k,n)=r*factor_E1(n)*(-fsin*Bj_k-fcos*By_k)
						u2(k,n)=r*factor_E2(n)*(-fsin*Bj_k1-fcos*By_k1)
					end if
					cycle
				end if
				a_=a(n,k)
				b_=b(n,k)
				normFact1_=normFact1(n,k)
				normFact2_=normFact2(n,k)
			else
				if (defined_l(k,1)/=0.and.defined_l(k,2)/=0.and.(k>1.or.lmin_undefined>0)) cycle
				r_gam_log1(k)=(gam_-1d0)*dlog_r
			end if
			r_gam_log_prev=r_gam_log(n,k)
			r_gam_log(n,k)=gam_*dlog_r
			if (series(n,k)) then
				retry=.FALSE.
				if (n<3) then
					if (i==1) then
						if (pr_transition>0d0) then
							if (pr(n)>(1d0-1d-14)*pr_transition) then
								pr(n)=0.99d0*pr_transition
								r=pr(n)/p(n)
								retry=.TRUE.
							end if
						else if (r>(1d0-1d-14)*r_transition) then
							r=0.99d0*r_transition
							pr(n)=r*p(n)
							retry=.TRUE.
						end if
					end if
				else if (nterms3_max>0) then
					BesselJ_conv=0
				end if
10				if (n<3.and.iExact/=0) then
					call u1_u2(pr(n),y1,y2,ier)
					if (ier/=0) stop
					conv=.TRUE.
				else
! When iExact = 0, the power series expansion is applied to
! y1=u1(r)*r**(-gam) and y2=u2(r)*r**(-gam), which are finite at r=0
					if (n<3) then
						V=-ZA/r*SCREENING_FUNCTION(r)
					else
						nterms_max_=nterms_max_J
					end if
					if (R_a>0d0.and.r>=(1d0-1d-14)*R_a) then
						print '(A)', 'Error in the power-series solution in the vicinity of r = 0: the cutoff radius has been exceeded.'
						print *
						stop
					end if
					call power_series(Y0(1:2,n,k),y1,y2,r,V,kmin1_all,kmax1_all,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,.false.,ion)
					y1_0=y1
					y2_0=y2
					call power_series_QP(Y0(1:2,n,k),y1,y2,r,V,kmin1_all,kmax1_all,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,.false.,ion)
					n_words=2
					do while(y1/=y1_0.or.y2/=y2_0)
						n_words=n_words*2
						if (n_words>32) then
							print '(A)', 'Error in the power-series solution in the vicinity of r = 0: the accumulated rounding error is too large.'
							print *
							stop
						end if
						call mpsetprecwords(n_words)
						y1_0=y1
						y2_0=y2
						n1=n
						if (Ep==0d0) n1=1
						if (n_words<=n_words_max) then
							call power_series_MP(Y0(1:2,n,k),y1,y2,r,V,n1,kmin1_all,kmax1_all,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,0,ion)
						else
							call power_series_MP(Y0(1:2,n,k),y1,y2,r,V,n1,kmin1_all,kmax1_all,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,1,ion)
							n_words_max=n_words
						end if
					end do
					if (n==3) nterms_max_=nterms_max
				end if
				if (n<3) then
					if (pr_transition>0d0) then
						transition=(.not.conv).or.pr(n)>(1d0-1d-14)*pr_transition
					else
						transition=(.not.conv).or.r>(1d0-1d-14)*r_transition
					end if
					if (transition.and.i==1) then
						retry=.TRUE.
						pr(n)=pr(n)*0.5d0
						r=pr(n)/p(n)
						goto 10
					end if
					if (series_all.and.(retry.or.transition)) then
						if (delta_V_max>0d0.and.j_file/=2) then
							! Change of the criterion for the automatic increase of r_incr.
							! Consequently, a reduction of r_incr and a restart of the integration may be needed.
							f=1d0
							ibp_bak=ibp
							if (transition) r=r_prev
							V_0=-ZA/r*SCREENING_FUNCTION(r)
							delta_r=r_incr
							r_last=r+delta_r
							if (tabular_potential.and.ibp<=nbp) then
								do while(bp(ibp)<=r_last*(1d0-1d-14))
									ibp=ibp+1
									if (ibp>nbp) exit
								end do
							end if
							V_1=-ZA/r_last*SCREENING_FUNCTION(r_last)
							do while(dabs(V_1/V_0-1d0)>delta_V_max)
								f=f*0.5d0
								delta_r=delta_r*0.5d0
								r_last=r+delta_r
								if (tabular_potential.and.ibp>1) then
									do while(bp(ibp-1)>r_last*(1d0-1d-14))
										ibp=ibp-1
										if (ibp==1) exit
									end do
								end if
								V_1=-ZA/r_last*SCREENING_FUNCTION(r_last)
							end do
							ibp=ibp_bak
							if (f/=1d0) then ! r_incr has to be reduced
								r_incr_max2=r_incr*f/iRun ! Make sure that r_incr does not become too large during the second pass
								pr_incr=iRun*dabs(pr_incr_init)
								r_incr_max=iRun*r_incr_max_init
								step(1)=iRun*step_init
								if (j_file==1) then
									call fseek(17,pos_j_0-pos_j,1,ier)
									pos_j=pos_j_0
								end if
								call mpsetprecwords(n_words0)
								call SaveCurTime()
								if (Ep==0d0.or.j_file==1) then
									print '(A)', 'The radial step became too large. Restarting the numerical solution...'
								else
									print '(A)', 'The integration step became too large. Restarting the numerical integration...'
								end if
								call AdjustStartTime()
								goto 5 ! Restart the calculation of the numerical integrals
							end if
						end if
						series_all=.false.
					end if
				end if
				if (n==3) then
					if (nseries==0) then
						r=r_prev
						r_gam_log(n,k)=r_gam_log_prev
						Y0(1,n,k)=y_r_gam(y1_prev(n,k),r_gam_log_prev,iexp_Y0(n,k),iexp(n,k))
						Y0(2,n,k)=(y2_prev(n,k)/y1_prev(n,k))*Y0(1,n,k)
						exp_fact(n,k)=1d1**iexp(n,k)
						series(n,k)=.FALSE.
					else
						BesselJ(k)=y_r_gam0(y1,r_gam_log1(k),iexp_Y0(n,k),iexp(n,k))
						if (k==1) BesselJ(0)=(y2/y1)*BesselJ(1)
						y1_prev(n,k)=y1
						y2_prev(n,k)=y2
					end if
				else if (retry) then
					! Transition at the current (temporary) value of r
					r_gam_log(n,k)=gam(n,k)*dlog(r)
					if (iExact/=0) then
						Y0(1,n,k)=y1
						Y0(2,n,k)=y2
					else if (y1/=0d0.and.y2/=0d0) then
						Y0(1,n,k)=y_r_gam(y1,r_gam_log(n,k),iexp_Y0(n,k),iexp(n,k))
						Y0(2,n,k)=(y2/y1)*Y0(1,n,k)
						u1_max(n,k)=(u1_max(n,k)/y1)*Y0(1,n,k)
						u2_max(n,k)=(u2_max(n,k)/y1)*Y0(1,n,k)
					else
						Y0(1:2,n,k)=0d0
					end if
					series(n,k)=.FALSE.
					nseries=nseries-1
				else if (transition) then
					! Transition at the previous point
					r=r_prev
					r_gam_log(n,k)=r_gam_log_prev
					if (iExact/=0) then
						Y0(1,n,k)=y1_prev(n,k)
						Y0(2,n,k)=y2_prev(n,k)
					else if (y1_prev(n,k)/=0d0.and.y2_prev(n,k)/=0d0) then
						Y0(1,n,k)=y_r_gam(y1_prev(n,k),r_gam_log_prev,iexp_Y0(n,k),iexp(n,k))
						Y0(2,n,k)=(y2_prev(n,k)/y1_prev(n,k))*Y0(1,n,k)
						u1_max(n,k)=(u1_max(n,k)/y1_prev(n,k))*Y0(1,n,k)
						u2_max(n,k)=(u2_max(n,k)/y1_prev(n,k))*Y0(1,n,k)
					else
						Y0(1:2,n,k)=0d0
					end if
					series(n,k)=.FALSE.
					nseries=nseries-1
				else
					if (iExact/=0) then
						u1(k,n)=y1
						u2(k,n)=y2
					else if (y1/=0d0.and.y2/=0d0) then
						u1(k,n)=y_r_gam(y1,r_gam_log(n,k),iexp_Y0(n,k),iexp(n,k))
						u2(k,n)=(y2/y1)*u1(k,n)
					else
						u1(k,n)=0d0
						u2(k,n)=0d0
					end if
					if (dabs(y1)>u1_max(n,k)) u1_max(n,k)=dabs(y1)
					if (dabs(y2)>u2_max(n,k)) u2_max(n,k)=dabs(y2)
					y1_prev(n,k)=y1
					y2_prev(n,k)=y2
				end if
				if (n<3.and.(.not.series(n,k)).or.n==3.and.nseries==0) then
					if (n<3.and.iExact/=0) then
						iexp(n,k)=idnint(dlog10(dabs(Y0(1,n,k))))
						Y0(1:2,n,k)=Y0(1:2,n,k)*1d1**(-iexp(n,k))
						u1_max(n,k)=u1_max(n,k)*1d1**(-iexp(n,k))
						u2_max(n,k)=u2_max(n,k)*1d1**(-iexp(n,k))
					end if
					if (n<3) then
						if (dabs(Y0(1,n,k))>u1_max(n,k)) u1_max(n,k)=dabs(Y0(1,n,k))
						if (dabs(Y0(2,n,k))>u2_max(n,k)) u2_max(n,k)=dabs(Y0(2,n,k))
					end if
					r_prev=r
					pr(n)=pr_bak*ratio(n)
					r=pr(n)/p(n)
					if (n<3) then
						r_gam_log(n,k)=gam(n,k)*dlog(r)
					else
						r_gam_log(n,k)=(k-1)*dlog(r)
					end if
					if (nseries==0.and.(n_max==2.or.n==3.and.k==k_end)) then
						call power_series(Y0(1:2,n,k),y1,y2,r,V,kmin1_init,Kmax1_init,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,.true.,ion)
						call power_series_QP(Y0(1:2,n,k),y1,y2,r,V,kmin1_init,Kmax1_init,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,.true.,ion)
						call power_series_MP(Y0(1:2,n,k),y1,y2,r,V,n,kmin1_init,Kmax1_init,kmin2_init,Kmax2_init,lmin,lmax,V_scr_0,expInterp,series_err,conv,-1,ion)
					end if
				end if
			end if
			if (.not.series(n,k)) then
				if (method==3.or.n==3) then
					ncycles=1
				else
					ncycles=idnint(p(n)*(r-r_prev)/prChange_cycle)
					if (ncycles==0) ncycles=1
					period=(r-r_prev)/ncycles
					nsteps=idnint(p(n)*period/step(n))
					if (nsteps<2) nsteps=2
					stepSize=period/nsteps
					PRMT(2)=r_prev
				end if
				do m=1,ncycles
					if (n<3) then
						if (u1_max(n,k)<=0d0.or.u2_max(n,k)<=0d0) then
							print '(A)', 'Error in S_INTEGRALS: u1_max(n,k) or u2_max(n,k) is zero.'
							print *
							stop
						end if
						if (method/=3) then
							PRMT(1)=PRMT(2)
							PRMT(2)=r_prev+m*period
							if (PRMT(2)>r) PRMT(2)=r
						end if
					end if
					if (method==3.or.n==3) then
						if (n==3.and.j_file/=1.and.nIntegrals_missing>0) then
							if (BesselJ_conv/=0.and.mod(i,nP)==1) then
								series_err_abs(k)=dmax1(series_err_abs(k),dabs(Y0(1,n,k))*1d-17)
								if (series_err_abs(k)*exp_fact(n,k)>1.00000000000001d-18) series_err_abs(k)=1d-18/exp_fact(n,k)
								if (series_err_abs(k)>0d0) then
									Y0_tmp(1:2,k)=Y0(1:2,n,k)
									exp_fact_tmp(k)=exp_fact(n,k)
									iexp_tmp(k)=iexp(n,k)
									nterms_max_=nterms3_max
									call power_series2(Y0_tmp(1,k),(pr_offset+(i-1+nP-i_offset)*pr_incr)/p(1),r_prev,ibp,series_err_abs(k),.false.,1,0d0,conv,prec_loss)
									nterms_max_=nterms_max
									if (conv.and.Y0_tmp(1,k)/=0d0.and.(k>1.or.Y0_tmp(2,k)/=0d0)) then
										g3(k*(nterms3_max+1):k*(nterms3_max+1)+nterms)=g_(0:nterms)*exp_fact(n,k)
										nterms3(k)=nterms
										if (nterms>nterms3_max_cur) nterms3_max_cur=nterms
										if (k==1) then
											g3(0:nterms)=f_(0:nterms)*exp_fact(n,k)
											nterms3(0)=nterms
										end if
										BesselJ_conv=1
										s=g_(0)
										do j=1,nterms
											s=s+g_(j)*x(j)
										end do
										Y0(1,n,k)=s
										s=f_(0)
										do j=1,nterms
											s=s+f_(j)*x(j)
										end do
										Y0(2,n,k)=s
									else
										BesselJ_conv=0
									end if
								else
									BesselJ_conv=0
								end if
							end if
						end if
						if (n<3) then
							call power_series2(Y0(1,n,k),r,r_prev,ibp_prev,series_err,.true.,0,prec_loss_thr,conv,prec_loss)
						else if (BesselJ_conv<=0.or.mod(i,nP)<=1) then
							if (BesselJ_conv<=0) then
								nterms_max_=nterms_max_J
								call power_series2(Y0(1,n,k),r,r_prev,ibp,series_err,.true.,0,prec_loss_thr,conv,prec_loss)
								nterms_max_=nterms_max
							else if (mod(i,nP)==0) then
								Y0(1:2,n,k)=Y0_tmp(1:2,k)
								exp_fact(n,k)=exp_fact_tmp(k)
								iexp(n,k)=iexp_tmp(k)
							end if
							BesselJ(k)=Y0(1,n,k)*exp_fact(n,k)/r
							if (k==1) BesselJ(0)=Y0(2,n,k)*exp_fact(n,k)/r
						end if
					else if (method==1) then
						PRMT(3)=stepSize
						PRMT(4)=1d-12*dmin1(u1_max(n,k),u2_max(n,k))
						YDOT(1:2)=0.5d0
						CALL DHPCG(PRMT,Y0(1,n,k),YDOT,NEQ,IHLF,FCT,OUTP,AUX3)
					else if (method==2) then
						ystart=Y0(1:2,n,k)
						THRES(1:2)=1d-100
						CALL SETUP(2,PRMT(1),ystart,PRMT(2),1d-13,thres,3,'UT',.FALSE.,0d0,work,64,.FALSE.)
						ymax=0d0
						CALL UT(FCT,PRMT(2),r_now,Y0(1,n,k),YDOT,ymax,work,UFLAG)
					end if
					if (n==3.and.(.not.conv)) then
						print '(A)', 'Convergence of the power-series expansions of the spherical Bessel functions j_l(Ep*r) has not been achieved. Try reducing lmax.'
						print *
						stop
					else if (method==1.and.IHLF>10.or.method==2.and.(r_now<PRMT(2).or.UFLAG>4).or.method==3.and.(.not.conv)) then
						print '(A)', 'Error in S_INTEGRALS during numerical solution of the radial Dirac equation.'
						print *
						if (method==1.and.IHLF>11.or.method==2.and.UFLAG>4) stop
						if (.not.(isAbs_K(n).and.Kmin(n)==1)) stop
						if (iabs(k)==1) stop
						Kmax(n)=iabs(k)-1
						if (n==1) then
							if (method==3) then
								print '(''Convergence of the power-series expansion of the wave function has not been achieved. Try reducing Kmax1 to'',i5,'' or less.'')', Kmax(1)
							else
								print '(''Kmax1 has to be reduced to'',i5,'' or less.'')', Kmax(1)
							end if
						end if
						if (n==2.or.Ep==0d0.and.isAbs_K(2).and.Kmin(2)==1.and.Kmax(1)<Kmax(2)) then
							if (n==1) Kmax(2)=Kmax(1)
							if (nk2_bp>0) then
								do ik2_bp=nk2_bp,2,-1
									if (k2_breakpoint(ik2_bp)<=Kmax(2)) exit
									k2_used(k2_breakpoint(ik2_bp))=.false.
									k2_used(-k2_breakpoint(ik2_bp))=.false.
								end do
								if (Kmax(2)>=k2_breakpoint(2)) then
									nk2_bp=ik2_bp
									Kmax(2)=k2_breakpoint(nk2_bp)
								else
									nk2_bp=0
									if (Kmax(2)>k2_breakpoint(1)) then
										Kmax(2)=k2_breakpoint(1)
									else
										do k2=k2_breakpoint(1),Kmax(2)+1,-1
											k2_used(k2)=.false.
											k2_used(-k2)=.false.
										end do
									end if
									k2_breakpoint(1)=0
								end if
							end if
							if (method==3) then
								print '(''Convergence of the power-series expansion of the wave function has not been achieved. Try reducing Kmax2 to'',i5,'' or less.'')', Kmax(2)
							else
								print '(''Kmax2 has to be reduced to'',i5,'' or less.'')', Kmax(2)
							end if
						end if
						print *
						stop
					end if
					if (n<3) then
						if (dabs(Y0(1,n,k))>u1_max(n,k)) u1_max(n,k)=dabs(Y0(1,n,k))
						if (dabs(Y0(2,n,k))>u2_max(n,k)) u2_max(n,k)=dabs(Y0(2,n,k))
					end if
				end do
				if (dabs(Y0(1,n,k))>1d1.or.dabs(Y0(1,n,k))<1d-1) then
					iexp_corr=idnint(dlog10(dabs(Y0(1,n,k))))
					iexp(n,k)=iexp(n,k)+iexp_corr
					exp_fact(n,k)=1d1**iexp(n,k)
					corrFact=1d1**(-iexp_corr)
					Y0(1:2,n,k)=Y0(1:2,n,k)*corrFact
					if (n<3) then
						u1_max(n,k)=u1_max(n,k)*corrFact
						u2_max(n,k)=u2_max(n,k)*corrFact
					end if
				end if
				if (n<3) then
					u1(k,n)=Y0(1,n,k)
					u2(k,n)=Y0(2,n,k)
				end if
			end if
			if (n==3) cycle
			if (dabs(u1(k,n))>u1_max(n,k)) u1_max(n,k)=dabs(u1(k,n))
			if (dabs(u2(k,n))>u2_max(n,k)) u2_max(n,k)=dabs(u2(k,n))
 			if (pr_asymp(n,k)<=0d0.and.update_A_delta) then
				! Calculation of the normalization factor and the phase shift
				pr_asymp_prev=pr_asymp(n,k)
				if (R_atom>0d0.and.r>=(1d0-1d-14)*R_atom.and.r0_final>0d0.and.r>=(1d0-1d-14)*r0_final) then
					Q_cur=0d0
					call GetElapsedTime(1,elapsed,elapsed_CPU)
					if (elapsed_CPU-timeOfCall>=msg_interval) then
						call SaveCurTime()
						print '(F10.1,'' s:  Calculating phase shift for k'',I1,'' ='',I6,''...'')', elapsed, n, k
						call AdjustStartTime()
						timeOfCall=elapsed_CPU
					end if
					call mpgetprecwords(n_words)
					call mpsetprec(5000)
					if (k>0) then
						if (.not.SBesJY_MP_calculated(k-1)) call SBesJY_MP(k-1,pr(n),BesselJ,BesselY,SBesJY_MP_calculated,timeOfCall,msg_interval)
						if (.not.SBesJY_MP_calculated(k)) call SBesJY_MP(k,pr(n),BesselJ,BesselY,SBesJY_MP_calculated,timeOfCall,msg_interval)
					else
						if (.not.SBesJY_MP_calculated(-k-1)) call SBesJY_MP(-k-1,pr(n),BesselJ,BesselY,SBesJY_MP_calculated,timeOfCall,msg_interval)
						if (.not.SBesJY_MP_calculated(-k)) call SBesJY_MP(-k,pr(n),BesselJ,BesselY,SBesJY_MP_calculated,timeOfCall,msg_interval)
					end if
					call mpsetprecwords(n_words)
					if (iexp(n,k)>maxExp) then
						arg1=u1(k,n)*exponent(maxExp+1)
						arg2=u2(k,n)*exponent(maxExp+1)
					else if (iexp(n,k)>=-maxExp) then
						arg1=u1(k,n)*exponent(iexp(n,k))
						arg2=u2(k,n)*exponent(iexp(n,k))
					else
						arg1=0d0
						arg2=0d0
					end if
					call A_delta(arg1,arg2,A_norm,delta,BesselJ,BesselY,Q_cur,ier_A_delta)
					if (ier_A_delta/=0) then
						print '(''An error occurred in S_INTEGRALS while calculating the phase shift for k'',I1,'' ='',I6,''.'')', n, k
						print *
						stop
					end if
					delta_avg(n,k)=delta
					delta_max(n,k)=delta
					delta_min(n,k)=delta
					delta_range(n,k)=0d0
					if (delta_range_max<0d0) delta_range_max=0d0
					A_avg(n,k)=A_norm
					A_max(n,k)=A_norm
					A_min(n,k)=A_norm
					A_range(n,k)=0d0
					if (A_range_max<0d0) A_range_max=0d0
					pr_asymp(n,k)=pr(n)
					if (nAsympt_remaining(n)>0) nAsympt_remaining(n)=nAsympt_remaining(n)-1
				else
					if (iexp(n,k)>maxExp) then
						arg1=u1(k,n)*exponent(maxExp+1)
						arg2=u2(k,n)*exponent(maxExp+1)
					else if (iexp(n,k)>=-maxExp) then
						arg1=u1(k,n)*exponent(iexp(n,k))
						arg2=u2(k,n)*exponent(iexp(n,k))
					else
						arg1=0d0
						arg2=0d0
					end if
					call A_delta(arg1,arg2,A_norm,delta,BesselJ,BesselY,Q(n),ier_A_delta)
					if (ier_A_delta/=0) cycle
					if (nt(n,k)==0) then
						avg_delta=0d0
					else
						avg_delta=sum_delta(n,k)/nt(n,k)
					end if
					if (delta-avg_delta>pi_) then
						delta=delta-(floor((delta-avg_delta-pi_)/(2d0*pi_))+1)*2d0*pi_
					else if (delta-avg_delta<-pi_) then
						delta=delta+(floor((avg_delta-delta-pi_)/(2d0*pi_))+1)*2d0*pi_
					end if
					if (nt(n,k)<ntest) then
						it(n,k)=nt(n,k)+1
						nt(n,k)=it(n,k)
						if (nt(n,k)==ntest) then
							recheck_A=.TRUE.	
							recheck_delta=.TRUE.	
						end if
					else
						it(n,k)=it(n,k)+1
						if (it(n,k)>ntest) it(n,k)=1
						if (A_norm>=A_max(n,k).and.it(n,k)/=iA_min(n,k)) then
							A_max(n,k)=A_norm
							iA_max(n,k)=it(n,k)
							recheck_A=.FALSE.
						else if (A_norm<=A_min(n,k).and.it(n,k)/=iA_max(n,k)) then
							A_min(n,k)=A_norm
							iA_min(n,k)=it(n,k)
							recheck_A=.FALSE.
						else
							recheck_A=(it(n,k)==iA_max(n,k).or.it(n,k)==iA_min(n,k))
						end if
						if (delta>=delta_max(n,k).and.it(n,k)/=id_min(n,k)) then
							delta_max(n,k)=delta
							id_max(n,k)=it(n,k)
							recheck_delta=.FALSE.
						else if (delta<=delta_min(n,k).and.it(n,k)/=id_max(n,k)) then
							delta_min(n,k)=delta
							id_min(n,k)=it(n,k)
							recheck_delta=.FALSE.
						else
							recheck_delta=(it(n,k)==id_max(n,k).or.it(n,k)==id_min(n,k))
						end if
						sum_A(n,k)=sum_A(n,k)-test_A(it(n,k),n,k)
						sum_A2(n,k)=sum_A2(n,k)-test_A(it(n,k),n,k)*test_A(it(n,k),n,k)
						sum_delta(n,k)=sum_delta(n,k)-test_delta(it(n,k),n,k)
						sum_delta2(n,k)=sum_delta2(n,k)-test_delta(it(n,k),n,k)*test_delta(it(n,k),n,k)
					end if
					test_A(it(n,k),n,k)=A_norm
					test_delta(it(n,k),n,k)=delta
					if (recheck_A) then
						sum_A(n,k)=test_A(1,n,k)
						sum_A2(n,k)=test_A(1,n,k)*test_A(1,n,k)
						A_max(n,k)=test_A(1,n,k)
						iA_max(n,k)=1
						A_min(n,k)=test_A(1,n,k)
						iA_min(n,k)=1
						do j=2,ntest
							sum_A(n,k)=sum_A(n,k)+test_A(j,n,k)
							sum_A2(n,k)=sum_A2(n,k)+test_A(j,n,k)*test_A(j,n,k)
							if (test_A(j,n,k)>A_max(n,k)) then
								A_max(n,k)=test_A(j,n,k)
								iA_max(n,k)=j
							else if (test_A(j,n,k)<A_min(n,k)) then
								A_min(n,k)=test_A(j,n,k)
								iA_min(n,k)=j
							end if
						end do
					else
						sum_A(n,k)=sum_A(n,k)+A_norm
						sum_A2(n,k)=sum_A2(n,k)+A_norm*A_norm
					end if
					if (recheck_delta) then
						sum_delta(n,k)=test_delta(1,n,k)
						sum_delta2(n,k)=test_delta(1,n,k)*test_delta(1,n,k)
						delta_max(n,k)=test_delta(1,n,k)
						id_max(n,k)=1
						delta_min(n,k)=test_delta(1,n,k)
						id_min(n,k)=1
						do j=2,ntest
							avg_delta=sum_delta(n,k)/(j-1)
							if (test_delta(j,n,k)-avg_delta>pi_) then
								test_delta(j,n,k)=test_delta(j,n,k)-(floor((test_delta(j,n,k)-avg_delta-pi_)/(2d0*pi_))+1)*2d0*pi_
							else if (test_delta(j,n,k)-avg_delta<-pi_) then
								test_delta(j,n,k)=test_delta(j,n,k)+(floor((avg_delta-test_delta(j,n,k)-pi_)/(2d0*pi_))+1)*2d0*pi_
							end if
							sum_delta(n,k)=sum_delta(n,k)+test_delta(j,n,k)
							sum_delta2(n,k)=sum_delta2(n,k)+test_delta(j,n,k)*test_delta(j,n,k)
							if (test_delta(j,n,k)>delta_max(n,k)) then
								delta_max(n,k)=test_delta(j,n,k)
								id_max(n,k)=j
							else if (test_delta(j,n,k)<delta_min(n,k)) then
								delta_min(n,k)=test_delta(j,n,k)
								id_min(n,k)=j
							end if
						end do
					else
						sum_delta(n,k)=sum_delta(n,k)+delta
						sum_delta2(n,k)=sum_delta2(n,k)+delta*delta
					end if
					if (nt(n,k)==ntest) then
						A_avg(n,k)=sum_A(n,k)/ntest
						A_range(n,k)=(A_max(n,k)-A_min(n,k))/A_avg(n,k)
						if (A_range(n,k)>A_range_max) A_range_max=A_range(n,k)
						delta_range(n,k)=delta_max(n,k)-delta_min(n,k)
						avg_delta=sum_delta(n,k)/ntest
						if (avg_delta>pi_.or.avg_delta<-pi_) then
							avg_delta0=avg_delta
							call adjust_delta(avg_delta)
							diff=avg_delta-avg_delta0
							test_delta(1:ntest,n,k)=test_delta(1:ntest,n,k)+diff
							delta_max(n,k)=delta_max(n,k)+diff
							delta_min(n,k)=delta_min(n,k)+diff
							sum_delta(n,k)=sum_delta(n,k)+ntest*diff
							sum_delta2(n,k)=test_delta(1,n,k)
							do j=2,ntest
								sum_delta2(n,k)=sum_delta2(n,k)+test_delta(j,n,k)*test_delta(j,n,k)
							end do
						end if
						if (iExact/=2) then
							delta_avg(n,k)=avg_delta
							delta_test=avg_delta
						else
							delta_test=delta_avg(n,k)
							if (delta_test-avg_delta>pi_) then
								delta_test=delta_test-(floor((delta_test-avg_delta-pi_)/(2d0*pi_))+1)*2d0*pi_
							else if (delta_test-avg_delta<-pi_) then
								delta_test=delta_test+(floor((avg_delta-delta_test-pi_)/(2d0*pi_))+1)*2d0*pi_
							end if
							if (delta_test<delta_min(n,k)) then
								delta_range(n,k)=delta_max(n,k)-delta_test
							else if (delta_test>delta_max(n,k)) then
								delta_range(n,k)=delta_test-delta_min(n,k)
							end if
						end if
						d_range(n)=delta_range(n,k)
						if (tol_delta>0d0) d_range(n)=dabs(d_range(n)/delta_test)
						if (d_range(n)>delta_range_max) delta_range_max=d_range(n)
						if (pr_asymp(n,k)==0d0.and.(n==1.and.(.not.even).or.n==2.and.even).and.&
							A_range(n,k)<tol_A.and.d_range(n)<dabs(tol_delta)) then
							if (Q_last/=0d0.or.R_atom>0d0) then
								nAsympt_remaining(n)=nAsympt_remaining(n)-1
								pr_asymp(n,k)=pr(n)
							else if (r+(i/nP*nP+nP-i)*r_incr>(1d0-1d-14)*r0_min) then
								nAsympt_remaining(n)=nAsympt_remaining(n)-1
								pr_asymp(n,k)=-pr(n)
								if (nAsympt_remaining(1)+nAsympt_remaining(2)==0) A_delta_range_tol_achieved=.true.
							end if
						end if
					end if
				end if
				if (pr_asymp(n,k)/=0d0.and.pr_asymp_prev==0d0) then
					if (nAsympt_remaining(1)+nAsympt_remaining(2)==0) then
						call SaveCurTime()
						if (method==1) then
							print '(''The Hamming''''s modified predictor-corrector algorithm terminated at r = '',1pE12.6,'', p(1)*r = '',E12.6,'', p(2)*r = '',E12.6)',&
								r, pr(1), pr(2)
						else if (method==2) then
							print '(''The Runge-Kutta algorithm terminated at r = '',1pE12.6,'', p(1)*r = '',E12.6,'', p(2)*r = '',E12.6)',&
								r, pr(1), pr(2)
						else if (method==3) then
							print '(''The power-series solution algorithm terminated at r = '',1pE12.6,'', p(1)*r = '',E12.6,'', p(2)*r = '',E12.6)',&
								r, pr(1), pr(2)
						end if
						call AdjustStartTime()
						if (A_delta_range_tol_achieved) then
							R_atom=r+(i/nP*nP+nP-i)*r_incr ! Set the cutoff radius equal to the endpoint of the integration step
							ibp_bak=ibp
							if (tabular_potential) then
								do while(bp(ibp)<=(1d0-1d-14)*R_atom)
									ibp=ibp+1
									if (ibp>nbp) exit
								end do
							end if
							Q_factor_calculated=.false.
							Q_max(1)=PHASE_CORRECTION(R_atom,p(1))
							Q_max(2)=Q_max(1)
							Q_factor_calculated=.false.
							ibp=ibp_bak
							tol_A=0d0 ! Make sure that during the test run the numerical solution algorithm is terminated at r=R_atom
							tol_delta=0d0
						end if
					else if (nAsympt_remaining(n)==0) then
						call SaveCurTime()
						print '(''Wave functions corresponding to energy No.'',I1,'' attained asymptotic form at r <= '',1pE12.6,'', p(1)*r <= '',E12.6,'', p(2)*r <= '',E12.6)',&
							n, r, pr(1), pr(2)
						call AdjustStartTime()
					end if
				end if
				if (pr_asymp(n,k)>0d0) then
					corrFact=1d0/A_avg(n,k)
					if (iexp(n,k)>maxExp) then
						u1(k,n)=u1(k,n)*exponent(maxExp+1)*corrFact
						u2(k,n)=u2(k,n)*exponent(maxExp+1)*corrFact
					else if (iexp(n,k)>=-maxExp) then
						u1(k,n)=u1(k,n)*exponent(iexp(n,k))*corrFact
						u2(k,n)=u2(k,n)*exponent(iexp(n,k))*corrFact
					else
						u1(k,n)=0d0
						u2(k,n)=0d0
					end if
					iexp(n,k)=0
					if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
						if (n==1) then
							do k2=kmin2,Kmax(2)
								if (.not.k2_used(k2)) cycle
								pos0=pos1(k,k2)
								pos_1_tmp=pos1_tmp(k2,k)
								call DefineBreakpoints(sz,iS1_lmin(k,k2),iS1_lmax(k,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
								do ibp_l=1,nbp_l
									pos=pos0+laa(ibp_l)
									if (defined(pos,1)==0) then
										pos_1_tmp=pos_1_tmp+1
										S1_tmp(pos_1_tmp)=corrFact*S1_tmp(pos_1_tmp)
										f1(pos_1_tmp)=corrFact*f1(pos_1_tmp)
									end if
								end do
								pos0=pos2(k,k2)
								pos_2_tmp=pos2_tmp(k2,k)
								call DefineBreakpoints(sz,iS2_lmin(k,k2),iS2_lmax(k,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
								do ibp_l=1,nbp_l
									pos=pos0+laa(ibp_l)
									if (defined(pos,2)==0) then
										pos_2_tmp=pos_2_tmp+1
										S2_tmp(pos_2_tmp)=corrFact*S2_tmp(pos_2_tmp)
										f2(pos_2_tmp)=corrFact*f2(pos_2_tmp)
									end if
								end do
								if (nterms3_max>0) then
									j=(pos_k(k,k2)-1)*(nterms3_max+1)
									do j=j+1,j+nterms3_max+1
										S1_tmp_part(j)=corrFact*S1_tmp_part(j)
										S2_tmp_part(j)=corrFact*S2_tmp_part(j)
										f1_part(j)=corrFact*f1_part(j)
										f2_part(j)=corrFact*f2_part(j)
									end do
								end if
							end do
						else
							do k1=kmin1,Kmax(1)
								if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
								pos0=pos1(k1,k)
								pos_1_tmp=pos1_tmp(k,k1)
								call DefineBreakpoints(sz,iS1_lmin(k1,k),iS1_lmax(k1,k),l_interp1,l_step_incr,l_step_max,l_k2_thr,k,nbp_l,laa,is_bp)
								do ibp_l=1,nbp_l
									pos=pos0+laa(ibp_l)
									if (defined(pos,1)==0) then
										pos_1_tmp=pos_1_tmp+1
										S1_tmp(pos_1_tmp)=corrFact*S1_tmp(pos_1_tmp)
										f1(pos_1_tmp)=corrFact*f1(pos_1_tmp)
									end if
								end do
								pos0=pos2(k1,k)
								pos_2_tmp=pos2_tmp(k,k1)
								call DefineBreakpoints(sz,iS2_lmin(k1,k),iS2_lmax(k1,k),l_interp1,l_step_incr,l_step_max,l_k2_thr,k,nbp_l,laa,is_bp)
								do ibp_l=1,nbp_l
									pos=pos0+laa(ibp_l)
									if (defined(pos,2)==0) then
										pos_2_tmp=pos_2_tmp+1
										S2_tmp(pos_2_tmp)=corrFact*S2_tmp(pos_2_tmp)
										f2(pos_2_tmp)=corrFact*f2(pos_2_tmp)
									end if
								end do
								if (nterms3_max>0) then
									j=(pos_k(k1,k)-1)*(nterms3_max+1)
									do j=j+1,j+nterms3_max+1
										S1_tmp_part(j)=corrFact*S1_tmp_part(j)
										S2_tmp_part(j)=corrFact*S2_tmp_part(j)
										f1_part(j)=corrFact*f1_part(j)
										f2_part(j)=corrFact*f2_part(j)
									end do
								end if
							end do
						end if
					end if
					Kabs=iabs(k)
					if (Kabs_Bes_min(n)==0) then
						Kabs_Bes_min(n)=Kabs
						Kabs_Bes_max(n)=Kabs
					else if (Kabs<Kabs_Bes_min(n)) then
						Kabs_Bes_min(n)=Kabs
					else if (Kabs>Kabs_Bes_max(n)) then
						Kabs_Bes_max(n)=Kabs
					end if
				end if
			end if
		end do
		if (n==3.and.iJtest>0) then
			call CPU_TIME(Jtest_duration_cur)
			Jtest_duration_tot(iJtest)=Jtest_duration_tot(iJtest)+(Jtest_duration_cur-Jtest_startTime2)
		end if
	end do
	if (update_A_delta) then
		pr_test=pr(1)
		even=.not.even
	end if
	if (Ep/=0d0.and.(j_file==1.or.nIntegrals_missing>0).and.n_max==2) then
		if (iJtest>0) call CPU_TIME(Jtest_startTime2)
		call SBESJ2(pr(3),max0(1,lmax_undefined),BesselJ,BesselY,1,j_QP)
		if (Jtest_start==0) BesselJ_nonZero=.true.
		do k=max0(1,lmin_undefined),max0(1,lmax_undefined)
			Y0(1,3,k)=BesselJ(k)/exp_fact(3,k)*r
			Y0(2,3,k)=BesselJ(k-1)/exp_fact(3,k)*r
			if (Jtest_start==0) then
				if (Y0(1,3,k)==0d0.or.Y0(2,3,k)==0d0) BesselJ_nonZero=.false.
			end if
		end do
		if (iJtest>0) then
			call CPU_TIME(Jtest_duration_cur)
			Jtest_duration_tot(iJtest)=Jtest_duration_tot(iJtest)+(Jtest_duration_cur-Jtest_startTime2)
		end if
	end if
	if (j_file==1) then
		write(17,iostat=ier) r,(BesselJ(l),l=lmin,lmax)
		if (ier/=0) then
			print '(''An error occurred in S_INTEGRALS when attempting to write the values of the radial coordinate (r ='',1pE23.17,'') and the spherical Bessel functions j[l](Ep*r) to file "'',A,''".'')', r,trim(fileName_j)
			print *
			stop
		end if
		pos_j=pos_j+8+(lmax-lmin+1)*8
	else if (j_file==2) then
		read(17,iostat=ier) r_file,(BesselJ(l),l=lmin_file,lmax_file)
		if (ier/=0) then
			print '(''An error occurred in S_INTEGRALS when attempting to read the values of the radial coordinate and the spherical Bessel functions j[l](Ep*r) from file "'',A,''" (r ='',1pE23.17,'').'')', trim(fileName_j),r
			print *
			stop
		end if
		if (r_file/=r) then
			print '(''Error in S_INTEGRALS: the value of the radial coordinate loaded from the file "'',A,''" ('',1pE23.16,'') is not equal to the required value ('',E23.16,'').'')', trim(fileName_j), r_file, r
			print *
			stop
		end if
	end if
	do k2=kmin2,Kmax(2)
		if (.not.k2_used(k2)) cycle
		if (pr_asymp(2,k2)>0d0) cycle
		if (iexp(2,k2)>maxExp) then
			u1(k2,2)=u1(k2,2)*exponent(maxExp+1)
			u2(k2,2)=u2(k2,2)*exponent(maxExp+1)
		else if (iexp(2,k2)>=-maxExp) then
			u1(k2,2)=u1(k2,2)*exponent(iexp(2,k2))
			u2(k2,2)=u2(k2,2)*exponent(iexp(2,k2))
		else
			u1(k2,2)=0d0
			u2(k2,2)=0d0
		end if
	end do
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		if (pr_asymp(1,k1)<=0d0) then
			if (iexp(1,k1)>maxExp) then
				u1(k1,1)=u1(k1,1)*exponent(maxExp+1)
				u2(k1,1)=u2(k1,1)*exponent(maxExp+1)
			else if (iexp(1,k1)>=-maxExp) then
				u1(k1,1)=u1(k1,1)*exponent(iexp(1,k1))
				u2(k1,1)=u2(k1,1)*exponent(iexp(1,k1))
			else
				u1(k1,1)=0d0
				u2(k1,1)=0d0
			end if
		end if
	end do
	if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
		if (BesselJ_conv<=0) then
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				if (ipoint_NC==2) then
					product=u1(k1,1)*coef_NC(ipoint_NC)
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u2(k2,2)
						do la=1,nla1_(k2,k1)
							S1_tmp(pos)=S1_tmp(pos)+f1(pos)*coef_NC(1)+BesselJ(l_S1_tmp(pos))*product1
							pos=pos+1
						end do
					end do
				else if (ipoint_NC<npoints_NC) then
					product=u1(k1,1)*coef_NC(ipoint_NC)
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u2(k2,2)
						do la=1,nla1_(k2,k1)
							S1_tmp(pos)=S1_tmp(pos)+BesselJ(l_S1_tmp(pos))*product1
							pos=pos+1
						end do
					end do
				else
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=u1(k1,1)*u2(k2,2)
						product2=product1*coef_NC(npoints_NC)
						do la=1,nla1_(k2,k1)
							f1(pos)=BesselJ(l_S1_tmp(pos))*product1
							S1_tmp(pos)=S1_tmp(pos)+BesselJ(l_S1_tmp(pos))*product2
							pos=pos+1
						end do
					end do
				end if
			end do
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				if (ipoint_NC==2) then
					product=u2(k1,1)*coef_NC(ipoint_NC)
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u1(k2,2)
						do la=1,nla2_(k2,k1)
							S2_tmp(pos)=S2_tmp(pos)+f2(pos)*coef_NC(1)+BesselJ(l_S2_tmp(pos))*product1
							pos=pos+1
						end do
					end do
				else if (ipoint_NC<npoints_NC) then
					product=u2(k1,1)*coef_NC(ipoint_NC)
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u1(k2,2)
						do la=1,nla2_(k2,k1)
							S2_tmp(pos)=S2_tmp(pos)+BesselJ(l_S2_tmp(pos))*product1
							pos=pos+1
						end do
					end do
				else
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=u2(k1,1)*u1(k2,2)
						product2=product1*coef_NC(npoints_NC)
						do la=1,nla2_(k2,k1)
							f2(pos)=BesselJ(l_S2_tmp(pos))*product1
							S2_tmp(pos)=S2_tmp(pos)+BesselJ(l_S2_tmp(pos))*product2
							pos=pos+1
						end do
					end do
				end if
			end do
		else
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				if (ipoint_NC==2) then
					product=u1(k1,1)*coef_NC(ipoint_NC)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u2(k2,2)
						do n=0,nterms3_max_cur
							S1_tmp_part(pos)=S1_tmp_part(pos)+f1_part(pos)*coef_NC(1)+x(n)*product1
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				else if (ipoint_NC<npoints_NC) then
					product=u1(k1,1)*coef_NC(ipoint_NC)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u2(k2,2)
						do n=0,nterms3_max_cur
							S1_tmp_part(pos)=S1_tmp_part(pos)+x(n)*product1
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				else
					product=u1(k1,1)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u2(k2,2)
						product2=product1*coef_NC(npoints_NC)
						do n=0,nterms3_max_cur
							f1_part(pos)=x(n)*product1
							S1_tmp_part(pos)=S1_tmp_part(pos)+x(n)*product2
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				end if
			end do
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				if (ipoint_NC==2) then
					product=u2(k1,1)*coef_NC(ipoint_NC)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u1(k2,2)
						do n=0,nterms3_max_cur
							S2_tmp_part(pos)=S2_tmp_part(pos)+f2_part(pos)*coef_NC(1)+x(n)*product1
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				else if (ipoint_NC<npoints_NC) then
					product=u2(k1,1)*coef_NC(ipoint_NC)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u1(k2,2)
						do n=0,nterms3_max_cur
							S2_tmp_part(pos)=S2_tmp_part(pos)+x(n)*product1
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				else
					product=u2(k1,1)/r
					do k2=kmin2,Kmax(2)
						if (.not.k2_used(k2)) cycle
						product1=product*u1(k2,2)
						product2=product1*coef_NC(npoints_NC)
						do n=0,nterms3_max_cur
							f2_part(pos)=x(n)*product1
							S2_tmp_part(pos)=S2_tmp_part(pos)+x(n)*product2
							pos=pos+1
						end do
						pos=pos+(nterms3_max-nterms3_max_cur)
					end do
				end if
			end do
		end if
	end if
	do n=1,2
		if (n==1) then
			k_start=kmin1
		else
			k_start=kmin2
		end if
		do k=k_start,Kmax(n)
			if (n==1.and.(k==0.or.isAbs_K(1).and.iabs(k)<Kmin(1)).or.(.not.k2_used(k))) cycle
			if (Ep==0d0.and.n==2.and.used0(1,k)) then
				u1(k,2)=u1(k,1)
				u2(k,2)=u2(k,1)
				iexp(2,k)=iexp(1,k)
				delta_avg(2,k)=delta_avg(1,k)
				delta_range(2,k)=delta_range(1,k)
				A_avg(2,k)=A_avg(1,k)
				A_range(2,k)=A_range(1,k)
				series(2,k)=series(1,k)
			end if
		end do
	end do
	ipoint_NC=ipoint_NC+1
	if (ipoint_NC>npoints_NC) ipoint_NC=2
	if (mod(i,nP)/=0) cycle
	if (r0_final>0d0) then
		percent_done=idint(r/r0_final*1d3)*0.1d0
	else
		percent_done=-1d0
	end if
	if (j_file/=2) then
		f=1d0
		if (pr_incr<dabs(pr_incr_init)*iRun.and.&
			((.not.series_all).and.delta_V_max>0d0.or.series_all.and.delta_V_series_max>0d0.and.r_incr<r_incr_max2*iRun).and.r_incr<=0.1d0*r) then
			ibp_bak=ibp
			V_0=-ZA/r*SCREENING_FUNCTION(r)
			if (series_all) V_0=V_0*r
			delta_r=2d0*r_incr ! integration step increased, but "f" will be updated later
			r_last=r+delta_r
			do while(f*pr_incr<dabs(pr_incr_init)*iRun.and.((.not.series_all).or.f*r_incr<r_incr_max2*iRun))
				if (tabular_potential.and.ibp<=nbp) then
					do while(bp(ibp)<=r_last*(1d0-1d-14))
						ibp=ibp+1
						if (ibp>nbp) exit
					end do
				end if
				V_1=-ZA/r_last*SCREENING_FUNCTION(r_last)
				if (V_0/=0d0) then
					if (.not.series_all) then
						if (dabs(V_1/V_0-1d0)>delta_V_max) exit
					else if (dabs(V_1*r_last/V_0-1d0)>delta_V_series_max) then
						exit
					end if
				end if
				f=f*2d0
				delta_r=delta_r*2d0 ! integration step increased, but "factor" will be updated later
				r_last=r+delta_r
				if (delta_r>0.1d0*r) exit
			end do
			ibp=ibp_bak
		end if
	end if
	if (j_file==1) then
		write(17,iostat=ier) f
		if (ier/=0) then
			print '(''An error occurred in S_INTEGRALS when attempting to write the value of the radial step correction factor to file "'',A,''".'')', trim(fileName_j)
			print *
			stop
		end if
		pos_j=pos_j+8
	else if (j_file==2) then
		read(17,iostat=ier) f
		if (ier/=0) then
			print '(''An error occurred in S_INTEGRALS when attempting to read the value of the radial step correction factor to file "'',A,''".'')', trim(fileName_j)
			print *
			stop
		end if
	end if
	if (f/=1d0) then
		r_incr=r_incr*f
		pr_incr=p(1)*r_incr
		if (j_file/=2) then
			if (pr_incr>dabs(pr_incr_init)*iRun.and.(.not.series_all)) then
				f=f*(dabs(pr_incr_init)*iRun)/pr_incr
				pr_incr=dabs(pr_incr_init)*iRun
				r_incr=pr_incr/p(1)
			else if (r_incr>r_incr_max2*iRun.and.series_all) then
				f=f*(r_incr_max2*iRun)/r_incr
				r_incr=r_incr_max2*iRun
				pr_incr=p(1)*r_incr
			end if
		end if
		r_incr_NC=factor_NC*r_incr
		do n=1,npoints_NC
			coef_NC(n)=coef_NC0(n)*r_incr_NC
		end do
		i_offset=i
		pr_offset=pr(1)
		if (nAsympt_remaining(1)+nAsympt_remaining(2)/=0) then
			step(1)=step(1)*f
			step(2)=step(2)*f
		end if
	end if
	if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
		if (BesselJ_conv>0) then
			pos0=1
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					do la=1,nla1_(k2,k1)
						l=l_S1_tmp(pos)
						pos_1=l*(nterms3_max+1)
						pos_2=pos0
						s=0d0
						do pos_1=pos_1,pos_1+nterms3(l)
							s=s+g3(pos_1)*S1_tmp_part(pos_2)
							pos_2=pos_2+1
						end do
						S1_tmp(pos)=S1_tmp(pos)+s
						pos=pos+1
					end do
					pos0=pos0+nterms3_max+1
				end do
			end do
			pos0=1
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					do la=1,nla2_(k2,k1)
						l=l_S2_tmp(pos)
						pos_1=l*(nterms3_max+1)
						pos_2=pos0
						s=0d0
						do pos_1=pos_1,pos_1+nterms3(l)
							s=s+g3(pos_1)*S2_tmp_part(pos_2)
							pos_2=pos_2+1
						end do
						S2_tmp(pos)=S2_tmp(pos)+s
						pos=pos+1
					end do
					pos0=pos0+nterms3_max+1
				end do
			end do
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					product1=u1(k1,1)*u2(k2,2)
					do la=1,nla1_(k2,k1)
						f1(pos)=BesselJ(l_S1_tmp(pos))*product1
						pos=pos+1
					end do
				end do
			end do
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					product1=u2(k1,1)*u1(k2,2)
					do la=1,nla2_(k2,k1)
						f2(pos)=BesselJ(l_S2_tmp(pos))*product1
						pos=pos+1
					end do
				end do
			end do
			g3=0d0
			S1_tmp_part=0d0
			S2_tmp_part=0d0
			f1_part=0d0
			f2_part=0d0
			nterms3_max_cur=0
		end if
		if (nterms3_max>0) then
			BesselJ_conv=-1
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				product=u1(k1,1)/r
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					f1_part(pos)=product*u2(k2,2)
					pos=pos+nterms3_max+1
				end do
			end do
			pos=1
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				product=u2(k1,1)/r
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					f2_part(pos)=product*u1(k2,2)
					pos=pos+nterms3_max+1
				end do
			end do
		end if
	end if

	call GetElapsedTime(1,elapsed,elapsed_CPU)
	if (elapsed_CPU-timeOfCall>=msg_interval) then
		call SaveCurTime()
		write (6,'(F10.1,'' s:  i ='',I9,'', r ='',1pE13.6)',advance='NO') elapsed, i, r
		if (percent_done>=0d0.and.percent_done<1d2) write (6,'('' ('',f4.1,''%)'')',advance='NO') percent_done
		if (Ep==0d0) then
			write (6,'('', p(1)*r ='',1pE13.6,'', Nasymp='',I4)',advance='NO') pr(1), nAsympt_remaining(1)+nAsympt_remaining(2)
		else if (j_file==1.or.pos_tmp_S1==0.or.pos_tmp_S2==0) then
			write (6,'('', p(1)*r ='',1pE13.6,'', p(2)*r ='',E13.6,'', Nasymp='',I4)',advance='NO') pr(1), pr(2), nAsympt_remaining(1)+nAsympt_remaining(2)
        else
			S1_out=S1_tmp(pos_tmp_S1)
			S2_out=S2_tmp(pos_tmp_S2)
			write (6,'('', p(1)*r='',1pE13.6,'', p(2)*r='',E13.6,'', Nasymp='',I4,'',  S1('',I5,'','',I4,'','',i4,'')='',E13.6,'',  S2('',I5,'','',I4,'','',i4,'')='',E13.6)',advance='NO')&
				pr(1), pr(2), nAsympt_remaining(1)+nAsympt_remaining(2),&
				k1_S1,k2_S1,l_S1, S1_out, k1_S2,k2_S2,l_S2, S2_out
		end if
		if (nAsympt_remaining(1)+nAsympt_remaining(2)>0) then
			if (A_range_max>=0d0.or.delta_range_max>=0d0) then
				print '(''.  A_range='',1pE13.6,'', delta_range='',E13.6,''.'')', A_range_max, delta_range_max
			else
				print '(A)', '.'
			end if
		else
			write (6,'(''.  Q(1)='',1pE10.3)',advance='NO') Q(1)
			if (Ep/=0d0) write (6,'('', Q(2)='',1pE10.3)',advance='NO') Q(2)
			print '(a)', '.'
		end if
		call AdjustStartTime()
		timeOfCall=elapsed_CPU
	end if
	if (r<(1d0-1d-14)*r0_min) then
		r0_last=r0_min
		r_incr_bak=r_incr
	else if (r0_last==r0_min) then
		if (iRun==1.and.(round_up_r0.or.R_atom_delta>0d0)) r_original=r0_min
		f=r_incr_bak/r_incr
		r_incr=r_incr_bak
		pr_incr=p(1)*r_incr
		r_incr_NC=factor_NC*r_incr
		do n=1,npoints_NC
			coef_NC(n)=coef_NC0(n)*r_incr_NC
		end do
		i_offset=i
		pr_offset=pr(1)
		if (nAsympt_remaining(1)+nAsympt_remaining(2)/=0) then
			step(1)=step(1)*f
			step(2)=step(2)*f
		end if
		if (r0_final>r0_last) then
			r0_last=r0_final
		else
			r0_last=-1d0
		end if
	end if
	done=nAsympt_remaining(1)+nAsympt_remaining(2)==0.and.(Q_last==0d0.or.(IV==1.or.ion/=0d0).and.R_atom<=0d0.or.Q(1)>=Q_last.and.Q(2)>=Q_last)
	if ((done.or.iRun==2).and.r>=(1d0-1d-14)*r0_final) then
		if ((.not.round_up_r0).and.R_atom_delta<=0d0) exit
		if (r0_final>0d0) r0_final=dmax1(r0_final,R_atom_delta)
		if (round_up_r0.and.r0_final>0d0) then
			r_log=dlog10(r0_final)
			i_r_log=int(r_log)
			if (r_log-i_r_log<=-1d-12) i_r_log=i_r_log-1
			r2=r0_final/1d1**i_r_log
			if (dabs(r2-1d0)<1d-12) then
				r0_final=1d1**i_r_log
			else if (r2-2d0<=1d-12) then
				r0_final=2d0*1d1**i_r_log
			else if (r2-5d0<=1d-12) then
				r0_final=5d0*1d1**i_r_log
			else ! 5 < r2 <= 10
				r0_final=10d0*1d1**i_r_log
			end if
		end if
		if (r0_final>0d0.and.r/r0_final-1d0>-1.1d-11) exit
		r0_last=r0_final
	end if
	nP_dbl=(r0_last-r)/r_incr
	if (nP_dbl>0d0.and.nP_dbl<nP+1d-8) then
		r_incr2=(r0_last-r)/nP
		if (dabs(r_incr2/r_incr-1d0)>1d-14) then
			f=r_incr2/r_incr
			r_incr=r_incr2
			pr_incr=p(1)*r_incr
			r_incr_NC=factor_NC*r_incr
			do n=1,npoints_NC
				coef_NC(n)=coef_NC0(n)*r_incr_NC
			end do
			i_offset=i
			pr_offset=pr(1)
			if (nAsympt_remaining(1)+nAsympt_remaining(2)/=0) then
				step(1)=step(1)*f
				step(2)=step(2)*f
			end if
		end if
	end if
end do
call mpsetprecwords(n_words0)
call GetElapsedTime(1,elapsed,elapsed_CPU)
if (Ep==0d0.or.j_file==1) then
	word='solution'
else
	word='integration'
end if
call SaveCurTime()
if (.not.testRun) then
	print '(''Time of the numerical '',A,'' ='',F10.1,'' s'')', trim(word),elapsed
else if (iRun==1) then
	print '(''Time of the initial numerical '',A,'' ='',F10.1,'' s'')', trim(word),elapsed
else
	print '(''Time of the test numerical '',A,'' ='',F10.1,'' s'')', trim(word),elapsed
end if
print *
if ((.not.testRun).or.iRun==2) then
	call GetElapsedTime(2,tm_n,elapsed_CPU)
	print '(''Total time ='',F10.1,'' s'')', tm_n
	print *
end if
call AdjustStartTime()

if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
	pos_1=1
	pos_2=1
	pos_1_tmp=0
	pos_2_tmp=0
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			pos0=pos1(k1,k2)
			l0=iS1_lmin(k1,k2)
			la_2_max=nla1(k1,k2)
			do la_2=1,la_2_max
				la=la1(pos_1)
				pos=pos0+la
				if (defined(pos,1)==0) then
                    pos_1_tmp=pos_1_tmp+1
					S1(pos)=S1_tmp(pos_1_tmp)
				end if
				pos_1=pos_1+1
			end do
			pos0=pos2(k1,k2)
			l0=iS2_lmin(k1,k2)
			la_2_max=nla2(k1,k2)
			do la_2=1,la_2_max
				la=la2(pos_2)
				pos=pos0+la
				if (defined(pos,2)==0) then
                    pos_2_tmp=pos_2_tmp+1
					S2(pos)=S2_tmp(pos_2_tmp)
				end if
				pos_2=pos_2+1
			end do
		end do
    end do
end if

20 continue
if (Ep/=0d0.and.j_file/=1) then
	S_max=-1d0
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			pos0=pos1(k1,k2)
			call DefineBreakpoints(sz,iS1_lmin(k1,k2),iS1_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
			do ibp_l=1,nbp_l
				S_abs=dabs(S1(pos0+laa(ibp_l)))
				if (S_abs>S_max) then
					if (S_max<0d0) S_min=S_abs
					S_max=S_abs
				else if (S_abs<S_min) then
					S_min=S_abs
				end if
			end do
			pos0=pos2(k1,k2)
			call DefineBreakpoints(sz,iS2_lmin(k1,k2),iS2_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
			do ibp_l=1,nbp_l
				S_abs=dabs(S2(pos0+laa(ibp_l)))
				if (S_abs>S_max) then
					S_max=S_abs
				else if (S_abs<S_min) then
					S_min=S_abs
				end if
			end do
		end do
	end do
end if
call SaveCurTime()
if (Ep==0d0) then
	print '(''r0 = '',1pE25.17,'', p(1)*r0 = '',E13.6,'', Nasymp ='',I4,''.  A_range ='',E13.6,'', delta_range ='',E13.6,''.'')',&
		r, pr(1), nAsympt_remaining(1)+nAsympt_remaining(2), A_range_max, delta_range_max
else if (j_file==1) then
	print '(''r0 = '',1pE25.17,'', p(1)*r0 = '',E13.6,'', p(2)*r0 = '',E13.6,'', Nasymp ='',I4,''.  A_range ='',E13.6,'', delta_range ='',E13.6,''.'')',&
		r, pr(1), pr(2), nAsympt_remaining(1)+nAsympt_remaining(2), A_range_max, delta_range_max
else if (.not.readNumerical) then
	print '(''r0 = '',1pE25.17,'', p(1)*r0 = '',E13.6,'', p(2)*r0 = '',E13.6,'', Nasymp ='',I4,''.  A_range ='',E13.6,'', delta_range ='',E13.6,''.  Max|S1,2| ='',E13.6,'', Min|S1,2| ='',E13.6,''.'')',&
		r, pr(1), pr(2), nAsympt_remaining(1)+nAsympt_remaining(2), A_range_max, delta_range_max, S_max, S_min
else
	print '(''r0 = '',1pE25.17,'', p(1)*r0 = '',E13.6,'', p(2)*r0 = '',E13.6,''.  Max|S1,2| ='',E13.6,'', Min|S1,2| ='',E13.6,''.'')',&
		r, p(1)*r, p(2)*r, S_max, S_min
end if
print *
call AdjustStartTime()
if (testRun) then
	if ((.not.readNumerical).and.(Ep/=0d0.or.calculatePhaseShifts)) then
		if (iRun==1) then
			if (Ep/=0d0.and.j_file/=1) then
				S1_bak=S1
				S2_bak=S2
				if (testRun_file) then
					S1=S1_test
					S2=S2_test
				else
					defined=0
					nIntegrals_missing=nIntegrals_nonInterp
					defined_l=0
					lmin_undefined=lmin
					lmax_undefined=lmax
				end if
			end if
			delta_avg_bak=delta_avg
			delta_max_bak=delta_max
			delta_min_bak=delta_min
			delta_range_bak=delta_range
			A_avg_bak=A_avg
			A_max_bak=A_max
			A_min_bak=A_min
			A_range_bak=A_range
			Q_bak=Q
			r_bak=r
			nAsympt_remaining_bak=nAsympt_remaining
			pr_incr=2d0*dabs(pr_incr_init)
			r_incr_max=2d0*r_incr_max_init
			step(1)=2d0*step_init
			delta_V_max=2d0*delta_V_max_init
			tol_A=2d0*tol_A
			tol_delta=2d0*tol_delta
			Q_last=2d0*Q_last
			r0_final=r
			if (r0_min<=0d0) r0_min=r0_final
			call SaveCurTime()
			if (Ep/=0d0.and.j_file/=1.and.nIntegrals_missing>0) then
				print '(A)', 'Recalculating the continuum wave functions and the numerical integrals with the computational tolerances and step sizes greater by a factor of 2...'
			else
				print '(A)', 'Recalculating the continuum wave functions with the computational tolerances and step sizes greater by a factor of 2...'
			end if
			call AdjustStartTime()
			r_incr_max2=r_incr_max2_bak
			prec_loss_thr=prec_loss_thr*prec_loss_thr
			iRun=2
			if (j_file==1) pos_j_0=pos_j
			goto 5
		end if
		if (Ep/=0d0.and.j_file/=1) then
			S1_test=S1
			S2_test=S2
			S1=S1_bak
			S2=S2_bak
			deallocate(S1_bak)
			deallocate(S2_bak)
		end if
	end if
	if (Ep/=0d0.and.j_file/=1) then
		S1_num_maxDiff_abs=0d0
		S1_num_maxDiff_rel=0d0
		S2_num_maxDiff_abs=0d0
		S2_num_maxDiff_rel=0d0
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				pos0=pos1(k1,k2)
				call DefineBreakpoints(sz,iS1_lmin(k1,k2),iS1_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				do ibp_l=1,nbp_l
					pos=pos0+laa(ibp_l)
					diff_abs=dabs(S1(pos)-S1_test(pos))
					if (diff_abs>S1_num_maxDiff_abs) S1_num_maxDiff_abs=diff_abs
					if (S1(pos)/=0d0) then
						diff_rel=diff_abs/dabs(S1(pos))
					else
						diff_rel=0d0
					end if
					if (diff_rel>S1_num_maxDiff_rel) S1_num_maxDiff_rel=diff_rel
				end do
				pos0=pos2(k1,k2)
				call DefineBreakpoints(sz,iS2_lmin(k1,k2),iS2_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				do ibp_l=1,nbp_l
					pos=pos0+laa(ibp_l)
					diff_abs=dabs(S2(pos)-S2_test(pos))
					if (diff_abs>S2_num_maxDiff_abs) S2_num_maxDiff_abs=diff_abs
					if (S2(pos)/=0d0) then
						diff_rel=diff_abs/dabs(S2(pos))
					else
						diff_rel=0d0
					end if
					if (diff_rel>S2_num_maxDiff_rel) S2_num_maxDiff_rel=diff_rel
				end do
			end do
		end do
		call SaveCurTime()
		print '(A)', 'The maximum change of the S1 integrals after increasing the computational tolerances and step sizes by a factor of 2:'
		print '(''S1_num_maxDiff_abs = '',1pE23.16,'', S1_num_maxDiff_rel = '',E23.16)', S1_num_maxDiff_abs, S1_num_maxDiff_rel
		print *
		print '(A)', 'The maximum change of the S2 integrals after increasing the computational tolerances and step sizes by a factor of 2:'
		print '(''S2_num_maxDiff_abs = '',1pE23.16,'', S2_num_maxDiff_rel = '',E23.16)', S2_num_maxDiff_abs, S2_num_maxDiff_rel
		print *
		call AdjustStartTime()
	end if
end if
if (.not.readNumerical) then
	deallocate(test_A)
	deallocate(test_delta)
	if (Ep==0d0.or.j_file==1) goto 30
	if (nIntegrals_missing>0) then
		deallocate(pos1_tmp)
		deallocate(pos2_tmp)
		deallocate(l_S1_tmp)
		deallocate(l_S2_tmp)
		deallocate(S1_tmp)
		deallocate(S2_tmp)
		deallocate(f1)
		deallocate(f2)
	end if
end if

k1=k1_S1
k2=k2_S1
l=l_S1
pos=pos1(k1,k2)+la_S1
call SaveCurTime()
print '(''S1('',I5,'','',I4,'','',I4,''):'')', k1,k2,l
print *, '     Numerical integral = ', S1(pos)
if (testRun) then
	print *, '     Test integral =      ', S1_test(pos)
	diff=S1(pos)-S1_test(pos)
	print *, '     Difference =         ', diff
	if (S1(pos)/=0d0) then
		diff_rel=diff/S1(pos)
	else
		diff_rel=0d0
	end if
	print *, '     Relative difference =', diff_rel
end if
print *
k2=k2_S2
k1=k1_S2
l=l_S2
pos=pos2(k1,k2)+la_S2
print '(''S2('',I5,'','',I4,'','',I4,''):'')', k1,k2,l
print *, '     Numerical integral  =', S2(pos)
if (testRun) then
	print *, '     Test integral =      ', S2_test(pos)
	diff=S2(pos)-S2_test(pos)
	print *, '     Difference =         ', diff
	if (S2(pos)/=0d0) then
		diff_rel=diff/S2(pos)
	else
		diff_rel=0d0
	end if
	print *, '     Relative difference =', diff_rel
end if
print *
call AdjustStartTime()
30 continue
if (testRun.and.(.not.readNumerical)) then
	do m=1,2
		if (m==1) then
			k_start=kmin1
		else
			k_start=kmin2
		end if
		do k=k_start,Kmax(m)
			if (m==1) then
				if (k==0.or.isAbs_K(m).and.iabs(k)<Kmin(m)) cycle
			else if (.not.k2_used(k)) then
				cycle
			end if
			if (delta_range_bak(m,k)>=0d0.and.delta_range(m,k)>=0d0) then
				delta_max(m,k)=dmax1(delta_max_bak(m,k),delta_max(m,k))
				delta_min(m,k)=dmin1(delta_min_bak(m,k),delta_min(m,k))
				delta_range(m,k)=delta_max(m,k)-delta_min(m,k)
			else if (delta_range_bak(m,k)>=0d0) then
				delta_range(m,k)=delta_range_bak(m,k)
			end if
			if (iExact==2.and.delta_range(m,k)>=0d0) then
				if (delta_avg(m,k)<delta_min(m,k)) then
					delta_range(m,k)=delta_max(m,k)-delta_avg(m,k)
				else if (delta_avg(m,k)>delta_max(m,k)) then
					delta_range(m,k)=delta_avg(m,k)-delta_min(m,k)
				end if
			end if
			if (A_range_bak(m,k)>=0d0.and.A_range(m,k)>=0d0) then
				A_max(m,k)=dmax1(A_max_bak(m,k),A_max(m,k))
				A_min(m,k)=dmin1(A_min_bak(m,k),A_min(m,k))
				A_range(m,k)=A_max(m,k)-A_min(m,k)
			else if (A_range_bak(m,k)>=0d0) then
				A_range(m,k)=A_range_bak(m,k)
			end if
		end do
	end do
	delta_avg_test=delta_avg
	A_avg_test=A_avg
	delta_avg=delta_avg_bak
	A_avg=A_avg_bak
	Q=Q_bak
	r=r_bak
	nAsympt_remaining=nAsympt_remaining_bak
end if

k1=k1_S1
k2=k2_S1
if (IV==1.and.iExact/=2) then
	delta=delta_avg(1,k1)
	if (k1<0) delta=delta+0.5d0*pi_
	diff=delta-delta0(1,k1)
	call adjust_delta(diff)
	if (R_atom>0d0) then
		diff2=delta-delta0(1,k1)-y(1)*dlog(2d0*p(1)*R_atom)
		call adjust_delta(diff2)
		write(buffer, '(''  (exact delta ='',1pE21.14,'', difference ='',E21.14,'', difference2 ='',E21.14,'')'')') delta0(1,k1), diff, diff2
	else
		write(buffer, '(''  (exact delta ='',1pE21.14,'', difference ='',E21.14,'')'')') delta0(1,k1), diff
	end if
	if (Ep/=0d0.or.k2/=k1) then
		delta=delta_avg(2,k2)
		if (k2<0) delta=delta+0.5d0*pi_
		diff=delta-delta0(2,k2)
		call adjust_delta(diff)
		if (R_atom>0d0) then
			diff2=delta-delta0(2,k2)-y(2)*dlog(2d0*p(2)*R_atom)
			call adjust_delta(diff2)
			write(buffer2, '(''  (exact delta ='',1pE21.14,'', difference ='',E21.14,'', difference2 ='',E21.14,'')'')') delta0(2,k2), diff, diff2
		else
			write(buffer2, '(''  (exact delta ='',1pE21.14,'', difference ='',E21.14,'')'')') delta0(2,k2), diff
		end if
	end if
else
	buffer=''
	buffer2=''
end if
call SaveCurTime()
if (Ep/=0d0) then
	delta=delta_avg(1,k1)
	if (k1<0) then
		delta=delta+0.5d0*pi
		call adjust_delta(delta)
	end if
	if (k1<0.or.k2<0) then
		print '(''Energy No. 1: A('',I5,'') ='',1pE21.14,'', delta''''('',I5,'') ='',E21.14,'', delta('',I5,'') ='',E21.14, A)', k1, A_avg(1,k1), k1, delta_avg(1,k1), k1, delta, trim(buffer)
	else
		print '(''Energy No. 1: A('',I5,'') ='',1pE21.14,'', delta('',I5,'') ='',E21.14, A)', k1, A_avg(1,k1), k1, delta, trim(buffer)
	end if
	delta=delta_avg(2,k2)
	if (k2<0) then
		delta=delta+0.5d0*pi
		call adjust_delta(delta)
	end if
	if (k1<0.or.k2<0) then
		print '(''Energy No. 2: A('',I5,'') ='',1pE21.14,'', delta''''('',I5,'') ='',E21.14,'', delta('',I5,'') ='',E21.14, A)', k2, A_avg(2,k2), k2, delta_avg(2,k2), k2, delta, trim(buffer2)
	else
		print '(''Energy No. 2: A('',I5,'') ='',1pE21.14,'', delta('',I5,'') ='',E21.14, A)', k2, A_avg(2,k2), k2, delta, trim(buffer2)
	end if
else
	delta=delta_avg(1,k1)
	if (k1<0) then
		delta=delta+0.5d0*pi_
		call adjust_delta(delta)
	end if
	if (k1<0.or.k2<0) then
		print '(''delta''''('',I5,'') ='',1pE21.14,'', delta('',I5,'') ='',1pE21.14, A)', k1, delta_avg(1,k1), k1, delta, trim(buffer)
	else
		print '(''delta('',I5,'') ='',1pE21.14, A)', k1, delta, trim(buffer)
	end if
	if (k2/=k1) then
		delta=delta_avg(2,k2)
		if (k2<0) then
			delta=delta+0.5d0*pi_
			call adjust_delta(delta)
		end if
		if (k1<0.or.k2<0) then
			print '(''delta''''('',I5,'') ='',1pE21.14,'', delta('',I5,'') ='',1pE21.14, A)', k2, delta_avg(2,k2), k2, delta, trim(buffer2)
		else
			print '(''delta('',I5,'') ='',1pE21.14, A)', k2, delta, trim(buffer2)
		end if
	end if
end if
call AdjustStartTime()
if (.not.readNumerical) then
	if (IV>=2.or.appr>=2) Q_factor_calculated=.false.
	if (tabular_potential.and.ibp<=nbp) then
		do while(bp(ibp)<=r*(1d0-1d-14))
			ibp=ibp+1
			if (ibp>nbp) exit
		end do
	end if
	if (Ep/=0d0.or.iExact/=2) then
		do m=1,2
			y_=y(m)
			if (R_atom<=0d0) then
				Q(m)=PHASE_CORRECTION(r,p(m))
			else if (r<(1d0-1d-14)*R_atom) then
				Q(m)=PHASE_CORRECTION(r,p(m))
				Q(m)=Q(m)-Q_max(m)
			else
				Q(m)=0d0
			end if
		end do
	end if
end if
call SaveCurTime()
print *
if (Ep/=0d0.or.iExact/=2) then
	if (Ep/=0d0) then
		if (Q(1)/=0d0.or.Q(2)/=0d0) then
			print '(A)', 'The final values of the phase correction integrals:'
			print *, 'Q(1) =', Q(1)
			print *, 'Q(2) =', Q(2)
			print *
		end if
	else if (Q(1)/=0d0) then
		print '(A)', 'The final value of the phase correction integral:'
		print *, 'Q =', Q(1)
		print *
	end if
end if
call AdjustStartTime()

if (j_file/=0) close(17)
if (j_file==1) stop

if (Ep/=0d0.and.((.not.readNumerical).or.(.not.exists_n))) then
	if ((.not.readNumerical).or.ver>=5) then
		version_out=S_file_version
	else
		version_out=4
	end if
	call fseek(16,0,2,ier)
	if (ftell(16)>0) then
		close(16)
		open(16,file=fileName_n,form='UNFORMATTED',access='STREAM',status='REPLACE')
	end if
	write(16,iostat=ier) -version_out,program_version_n,program_timestamp_n,Z,T(1),T(2),Ep0,IV,ion,nterms_max,nterms_max_J,Jtest_interval,Jtest_period,&
		nmult_ratio,nterms3_max0,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints,method,pr_Bessel_init,&
		tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,j_QP,Q_last_init,iTestRun
	if (ier/=0) then
		call SaveCurTime()
		print '(''An error occurred in S_INTEGRALS when attempting to write the initial (numerical) parts of the S integrals to file "'',A,''".'')',trim(fileName_n)
		print *
		call AdjustStartTime()
		goto 15
	end if
	if (IV==2) then
		write(16) V_parms,appr,nexp,(factor(i),expn(i),i=1,3)
		if (nexp>3) write(16) (factor(i),expn(i),i=4,nexp)
	else
		if(IV>=3) appr=3
		write(16) 0,appr,0,(0d0,i=1,6)
	end if
	if (tabular_potential) then
		write(16) nbp,bp(1),bp(nbp)
	else
		write(16) 0,0d0,0d0
	end if
	write(16) V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
	write(16) tm_n
	write(16) Kmin(1),Kmax(1),isAbs_K(1),Kmin(2),Kmax(2),isAbs_K(2)
	write(16) nk2_bp
	write(16) (k2_breakpoint(ik2_bp),ik2_bp=1,nk2_bp)
	write(16) lmin_1,lmax_1,lmin_2,lmax_2
	write(16) l_interp1,l_step_incr,l_step_max,l_k2_thr
	if ((.not.readNumerical).or.ver>=5) then
		do m=1,2
			if (isAbs_K(m)) then
				if (m==1.or.nk2_bp==0) then
					write(16) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=-Kmax(m),-Kmin(m))
					write(16) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),Kmax(m))
				else
					do k=kmin2,Kmax(2)
						if (k2_used(k)) write(16) delta_avg(2,k),delta_range(2,k),A_avg(2,k),A_range(2,k)
					end do
				end if
			else if (Kmin(m)*Kmax(m)>0) then
				write(16) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),Kmax(m))
			else
				write(16) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),-1)
				write(16) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=1,Kmax(m))
			end if
		end do
		do m=1,2
			if (isAbs_K(m)) then
				if (m==1.or.nk2_bp==0) then
					write(16) (delta_avg_test(m,k),A_avg_test(m,k),k=-Kmax(m),-Kmin(m))
					write(16) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),Kmax(m))
				else
					do k=kmin2,Kmax(2)
						if (k2_used(k)) write(16) delta_avg_test(2,k),A_avg_test(2,k)
					end do
				end if
			else if (Kmin(m)*Kmax(m)>0) then
				write(16) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),Kmax(m))
			else
				write(16) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),-1)
				write(16) (delta_avg_test(m,k),A_avg_test(m,k),k=1,Kmax(m))
			end if
		end do
	else
		do m=1,2
			if (isAbs_K(m)) then
				if (m==1.or.nk2_bp==0) then
					write(16) (delta_avg(m,k),k=-Kmax(m),-Kmin(m))
					write(16) (delta_avg(m,k),k=Kmin(m),Kmax(m))
				else
					do k=kmin2,Kmax(2)
						if (k2_used(k)) write(16) delta_avg(2,k)
					end do
				end if
			else if (Kmin(m)*Kmax(m)>0) then
				write(16) (delta_avg(m,k),k=Kmin(m),Kmax(m))
			else
				write(16) (delta_avg(m,k),k=Kmin(m),-1)
				write(16) (delta_avg(m,k),k=1,Kmax(m))
			end if
		end do
	end if
	if ((.not.readNumerical).or.ver>=5) then
		if ((.not.readNumerical).and.(.not.round_up_r0).and.R_atom_delta<=0d0) then
			write(16) r
		else
			write(16) r_original
		end if
	end if
	write(16) r, Q(1), Q(2), nAsympt_remaining(1)+nAsympt_remaining(2)
	if (Ep/=0d0) then
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				l_start(1)=iS1_lmin(k1,k2)
				l_end(1)=iS1_lmax(k1,k2)
				l_start(2)=iS2_lmin(k1,k2)
				l_end(2)=iS2_lmax(k1,k2)
				pos_init(1)=pos1(k1,k2)
				pos_init(2)=pos2(k1,k2)
				do m=1,2
					pos0=pos_init(m)
					call DefineBreakpoints(sz,l_start(m),l_end(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
					do ibp_l=1,nbp_l
						pos=pos0+laa(ibp_l)
						if (m==1) then
							write(16) S1(pos)
							if (testRun) write(16) S1_test(pos)
						else
							write(16) S2(pos)
							if (testRun) write(16) S2_test(pos)
						end if
					end do
				end do
			end do
		end do
	end if
	call flush(16)
end if

15 continue
if ((.not.readNumerical).and.nAsympt_remaining(1)+nAsympt_remaining(2)>0) then
	print '(A)', 'Not all wave functions have attained their asymptotic form. This means that some of them have not been normalized.'
	if (Ep==0d0.or.ndp/=0) print '(A)', 'Analytical integration to infinity will not be performed.'
	print *
	stop
end if
if (Ep/=0d0.and.ndp==0) return

call SetStartTime(1)
call SaveCurTime()
print '(A)', 'Performing analytical integration to infinity:'
print *
call AdjustStartTime()

if (Ep/=0d0) then
	allocate(diff_S1(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "diff_S1")'
	allocate(diff_S2(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "diff_S2")'
	diff_S1=0d0
	diff_S2=0d0
end if

n_digits=0

S1_maxDiff_abs=0d0
S1_maxDiff_rel=0d0
S2_maxDiff_abs=0d0
S2_maxDiff_rel=0d0

if (Ep/=0d0) then
	allocate(S1a(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1a")'
	allocate(S2a(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2a")'
	allocate(S1b(nS1), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S1b")'
	allocate(S2b(nS2), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S2b")'
	ncalc=3
end if
16 continue
if (Ep/=0d0) then
	allocate(S11_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S11_DP")'
	allocate(S12_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S12_DP")'
	allocate(S21_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S21_DP")'
	allocate(S22_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)), stat=ier)
	if (ier/=0) stop 'Memory allocation error in S_INTEGRALS (array "S22_DP")'

	factor_S(1)=factor_E1(1)*factor_E2(2)
	factor_S(2)=factor_E1(2)*factor_E2(1)

	do icalc=1,ncalc
		do m=1,2
			if (m==1) then
				k_start=kmin1
			else
				k_start=kmin2
			end if
			do k=k_start,Kmax(m)
				if (m==1) then
					if (k==0.or.isAbs_K(m).and.iabs(k)<Kmin(m)) cycle
				else if (.not.k2_used(k)) then
					cycle
				end if
				delta=delta_avg(m,k)
				if (icalc==2.and.m==1.or.icalc==3.and.m==2) then
					! modify delta to see how sensitive are the S integrals to small variations of delta
					if ((.not.readNumerical).or.ver>=5) then
						d_range(m)=delta_range(m,k)
					else if (tol_delta>0d0) then
						d_range(m)=tol_delta*delta
					else
						d_range(m)=-tol_delta
					end if
					delta=delta+d_range(m)
				end if
				fcos=dcos(delta)
				fsin=dsin(delta)
				call mpgetprecwords(n_words)
				if (n_words<4) call mpsetprecwords(4)
				if (k>0) then
					if (m==1) then
						coef11(k)=MPREALD(fcos)
						coef12(k)=MPREALD(fsin)
					else
						coef21(k)=MPREALD(fcos)
						coef22(k)=MPREALD(fsin)
					end if
				else if (m==1) then
					coef11(k)=MPREALD(-fsin)
					coef12(k)=MPREALD(fcos)
				else
					coef21(k)=MPREALD(-fsin)
					coef22(k)=MPREALD(fcos)
				end if
				if (n_words<4) call mpsetprecwords(n_words)
			end do
		end do
		if (icalc==1) then ! calculate the S integrals using the original phase shift and zero phase correction integrals:
			if (.not.readAnalytical) then
				if (.not.analyticalOnly) then
					S1_S2=0
				else
					S1_S2=-1
				end if
				ier=0
				opt=optimizePrec
			else
				lmax_MP_bak=lmax_MP
				call Read_S_int_a(program_version_a,program_timestamp_a,T(1),Ep0,r,r_fileName,sz,ndp,n_digits,tol_test_a,maxRelErr_a,&
					nmin,nmax,n3min,n3max,lmax_MP,k2_used,prefix0,suffix0,S11_DP,S12_DP,S21_DP,S22_DP,used,nmin0,nmax0,tm_a,version_a,i_data,ier)
				if (ier==0) then
					call SaveCurTime()
					print '(A)', 'The analytical integrals loaded from the existing file.'
					print *
					call AdjustStartTime()
				end if
				if (ier==0.and.lmax_MP/=lmax_MP_bak) then
					call S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,&
							 iS1_lmin_MP,iS1_lmax_MP,pos1_MP,iS2_lmin_MP,iS2_lmax_MP,pos2_MP,nS1_MP,nS2_MP,nIntegrals_MP,ier,.true.)
					if (ier==0) then
						lmin_MP=min(lmin_1_MP,lmin_2_MP)
						lmax_MP=max(lmax_1_MP,lmax_2_MP)
						call limits(lmin_MP,lmax_MP,nmin_MP,nmax_MP,Kmin,Kmax,sz,n3min_MP,n3max_MP,kmax1_MP)
						call nUsed(sz,kmax1_MP,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmin1,kmin1_0,kmin2,kmin2_0,Kmin,Kmax,Kmax_0,isAbs_K,k2_used,iS1_lmin_MP,iS1_lmax_MP,iS2_lmin_MP,iS2_lmax_MP,&
								used,nmin0,nmax0,kmax3_MP,n1_max,n2_max,n3_max,nterms_tot_MP,nUsedIndexSets_MP,nS_integrals_MP,&
								l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_MP_nonInterp,nUsedIndexSets_MP_nonInterp,nS_integrals_MP_nonInterp)
					end if
				end if
				if (ier==0) then
					call mpgetprecwords(n_words)
					call mpsetprec(n_digits)
					call mpgetprecwords(n_words_S)
					call mpsetprecwords(n_words)
					S1_S2=1
					opt=.false.
				end if
			end if
			if (ier==0) then
				call S_int(r,p_MP,nmin,nmin_MP,nmax,nmax_MP,n3min,n3min_MP,n3max,n3max_MP,kmax1,kmax1_MP,kmin1,kmin2,Kmin,Kmax,isAbs_K,k2_used,&
						 nterms_tot_MP,nS_integrals_MP,nUsedIndexSets_MP,iS1_lmin,iS1_lmin_MP,iS1_lmax,iS1_lmax_MP,iS2_lmin,iS2_lmin_MP,iS2_lmax,iS2_lmax_MP,&
						 pos1,pos1_MP,pos2,pos2_MP,lmin,lmin_MP,lmax,lmax_MP,&
						 lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,kmax3,kmax3_MP,S1a,S2a,S11_DP,S12_DP,S21_DP,S22_DP,used,nmin0,nmax0,&
						 l_interp1,l_step_incr,l_step_max,l_k2_thr,S1_S2,opt,n_words_S,n_digits,tol_test_a,maxRelErr_a,coef11,coef12,coef21,coef22,sz,ier)
			end if
			if (ier/=0) then
				close(15)
				if (fsize==0) ier=unlink(fileName) ! attempt to delete the file
				stop
			end if
		else ! recalculate the S integrals after modifying the phase shift corresponding to m=1 or m=2:
			call S_int(r,p_MP,nmin,nmin_MP,nmax,nmax_MP,n3min,n3min_MP,n3max,n3max_MP,kmax1,kmax1_MP,kmin1,kmin2,Kmin,Kmax,isAbs_K,k2_used,&
					 nterms_tot_MP,nS_integrals_MP,nUsedIndexSets_MP,iS1_lmin,iS1_lmin_MP,iS1_lmax,iS1_lmax_MP,iS2_lmin,iS2_lmin_MP,iS2_lmax,iS2_lmax_MP,&
					 pos1,pos1_MP,pos2,pos2_MP,lmin,lmin_MP,lmax,lmax_MP,&
					 lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,kmax3,kmax3_MP,S1b,S2b,S11_DP,S12_DP,S21_DP,S22_DP,used,nmin0,nmax0,&
					 l_interp1,l_step_incr,l_step_max,l_k2_thr,1,.false.,n_words_S,n_digits,tol_test_a,maxRelErr_a,coef11,coef12,coef21,coef22,sz,ier)
			do k1=kmin1,Kmax(1)
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				do k2=kmin2,Kmax(2)
					if (.not.k2_used(k2)) cycle
					l_start0(1)=iS1_lmin(k1,k2)
					l_start0(2)=iS2_lmin(k1,k2)
					pos_init(1)=pos1(k1,k2)
					pos_init(2)=pos2(k1,k2)
					if (lmax_MP==lmax.or.(.not.optimizePrec).and.n_words_S<=2) then
						l_start(1)=iS1_lmin(k1,k2)
						l_end(1)=iS1_lmax(k1,k2)
						l_start(2)=iS2_lmin(k1,k2)
						l_end(2)=iS2_lmax(k1,k2)
					else
						l_start(1)=iS1_lmin_MP(k1,k2)
						l_end(1)=iS1_lmax_MP(k1,k2)
						l_start(2)=iS2_lmin_MP(k1,k2)
						l_end(2)=iS2_lmax_MP(k1,k2)
					end if
					pos0=pos_init(1)
					call DefineBreakpoints(sz,l_start0(1),l_end(1),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
					do ibp_l=(l_start(1)-l_start0(1))/2+1,nbp_l
						pos=pos0+laa(ibp_l)
						diff_abs=dabs(S1a(pos)-S1b(pos))
						if (diff_abs>diff_S1(pos)) diff_S1(pos)=diff_abs
						if (diff_abs>S1_maxDiff_abs) S1_maxDiff_abs=diff_abs
						diff_rel=factor_S(1)*diff_abs/dabs(S1(pos)+factor_S(1)*S1a(pos))
						if (diff_rel>S1_maxDiff_rel) S1_maxDiff_rel=diff_rel
					end do
					pos0=pos_init(2)
					call DefineBreakpoints(sz,l_start0(2),l_end(2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
					do ibp_l=(l_start(2)-l_start0(2))/2+1,nbp_l
						pos=pos0+laa(ibp_l)
						diff_abs=dabs(S2a(pos)-S2b(pos))
						if (diff_abs>diff_S2(pos)) diff_S2(pos)=diff_abs
						if (diff_abs>S2_maxDiff_abs) S2_maxDiff_abs=diff_abs
						diff_rel=factor_S(2)*diff_abs/dabs(S2(pos)+factor_S(2)*S2a(pos))
						if (diff_rel>S2_maxDiff_rel) S2_maxDiff_rel=diff_rel
					end do
				end do
			end do
		end if
	end do

	if (.not.analyticalOnly) then
		S1_maxDiff_abs=factor_S(1)*S1_maxDiff_abs
		S2_maxDiff_abs=factor_S(2)*S2_maxDiff_abs
	end if
else
	do k=kmin2,Kmax(2)
		if (.not.k2_used(k)) cycle
		if (.not.used0(1,k)) cycle
		delta_avg(2,k)=delta_avg(1,k)
		delta_max(2,k)=delta_max(1,k)
		delta_min(2,k)=delta_min(1,k)
		delta_range(2,k)=delta_range(1,k)
		A_avg(2,k)=A_avg(1,k)
		A_max(2,k)=A_max(1,k)
		A_min(2,k)=A_min(1,k)
		A_range(2,k)=A_range(1,k)
	end do

	call SoftPhotonFactors(factor0,lmin,lmax,p(1),E__(1),E1(1))
	if (iExact/=2) then
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			if (calculatePhaseShifts.or.ver>=5) then
				d_range(1)=delta_range(1,k1)
			else if (tol_delta>0d0) then
				d_range(1)=tol_delta*(delta_avg(1,k1)-k1*0.5d0*pi_)
			else
				d_range(1)=-tol_delta
			end if
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				if (calculatePhaseShifts.or.ver>=5) then
					d_range(2)=delta_range(2,k2)
				else if (tol_delta>0d0) then
					d_range(2)=tol_delta*(delta_avg(2,k2)-k2*0.5d0*pi_)
				else
					d_range(2)=-tol_delta
				end if
				delta1(1)=delta_avg(1,k1)
				delta2(1)=delta_avg(2,k2)
				delta1(2)=delta1(1)+d_range(1)
				delta2(2)=delta2(1)
				delta1(3)=delta1(1)
				delta2(3)=delta2(1)-d_range(2)
				nHalfPi0=k2-k1
				if (k1<0) nHalfPi0=nHalfPi0+1
				if (k2<0) nHalfPi0=nHalfPi0-1
				nHalfPi=mod(nHalfPi0+iS1_lmin(k1,k2),4)
				if (nHalfPi<0) nHalfPi=nHalfPi+4
				if (nHalfPi==0) then
					do icalc=1,3
						factor02(icalc)=dcos(delta1(icalc)-delta2(icalc))
					end do
				else if (nHalfPi==1) then
					do icalc=1,3
						factor02(icalc)=-dsin(delta1(icalc)-delta2(icalc))
					end do
				else if (nHalfPi==2) then
					do icalc=1,3
						factor02(icalc)=-dcos(delta1(icalc)-delta2(icalc))
					end do
				else
					do icalc=1,3
						factor02(icalc)=dsin(delta1(icalc)-delta2(icalc))
					end do
				end if
				na=(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2
				do la=0,na
					factor01=factor0(2*la+iS1_lmin(k1,k2))
					S_=factor01*factor02(1)
					do icalc=2,3
						diff_abs=dabs(factor01*factor02(icalc)-S_)
						if (diff_abs>S1_maxDiff_abs) S1_maxDiff_abs=diff_abs
						if (S_/=0d0) then
							diff_rel=diff_abs/dabs(S_)
							if (diff_rel>S1_maxDiff_rel) S1_maxDiff_rel=diff_rel
						end if
					end do
					factor02=-factor02
				end do
				nHalfPi=mod(nHalfPi0+iS2_lmin(k1,k2),4)
				if (nHalfPi<0) nHalfPi=nHalfPi+4
				if (nHalfPi==0) then
					do icalc=1,3
						factor02(icalc)=dcos(delta1(icalc)-delta2(icalc))
					end do
				else if (nHalfPi==1) then
					do icalc=1,3
						factor02(icalc)=-dsin(delta1(icalc)-delta2(icalc))
					end do
				else if (nHalfPi==2) then
					do icalc=1,3
						factor02(icalc)=-dcos(delta1(icalc)-delta2(icalc))
					end do
				else
					do icalc=1,3
						factor02(icalc)=dsin(delta1(icalc)-delta2(icalc))
					end do
				end if
				na=(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2
				do la=0,na
					factor01=-factor0(2*la+iS2_lmin(k1,k2))
					S_=factor01*factor02(1)
					do icalc=1,3
						diff_abs=dabs(factor01*factor02(icalc)-S_)
						if (diff_abs>S2_maxDiff_abs) S2_maxDiff_abs=diff_abs
						if (S_/=0d0) then
							diff_rel=diff_abs/dabs(S_)
							if (diff_rel>S2_maxDiff_rel) S2_maxDiff_rel=diff_rel
						end if
					end do
					factor02=-factor02
				end do
			end do
		end do
	end if
end if

if ((.not.analyticalOnly).and.(Ep/=0d0.or.iExact/=2)) then
	call SaveCurTime()
	print '(A)', 'The maximum change of S1 integrals after changing the phase shift:'
	print '(''S1_maxDiff_abs = '',1pE23.16,'', S1_maxDiff_rel = '',E23.16)', S1_maxDiff_abs, S1_maxDiff_rel
	print *
	print '(A)', 'The maximum change of S2 integrals after changing the phase shift:'
	print '(''S2_maxDiff_abs = '',1pE23.16,'', S2_maxDiff_rel = '',E23.16)', S2_maxDiff_abs, S2_maxDiff_rel
	print *
	call AdjustStartTime()
end if
if (.not.readAnalytical) then
	call GetElapsedTime(1,tm_a,elapsed_CPU)
	call SaveCurTime()
	print '(''Analytical integrals calculated in'',F10.1,'' s'')', tm_a
	print *
	call AdjustStartTime()
end if

call fseek(15,0,2,ier)
if (ftell(15)>0) then
	close(15)
	open(15,file=fileName,form='UNFORMATTED',access='STREAM',status='REPLACE')
end if
if (.not.analyticalOnly) then
	if ((.not.readNumerical).or.ver>=5) then
		version_out=S_file_version
	else
		version_out=4
	end if
	write(15,iostat=ier) version_out,program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,Z,T(1),T(2),Ep0,IV,ion,nterms_max,nterms_max_J,Jtest_interval,Jtest_period,&
		nmult_ratio,nterms3_max0,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints,method,pr_Bessel_init,&
		tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,j_QP,Q_last_init,iTestRun
	if (ier==0) then
		if (IV==2) then
			write(15) V_parms,appr,nexp,(factor(i),expn(i),i=1,3)
			if (nexp>3) write(15) (factor(i),expn(i),i=4,nexp)
		else
			if(IV>=3) appr=3
			write(15) 0,appr,0,(0d0,i=1,6)
		end if
		if (tabular_potential) then
			write(15) nbp,bp(1),bp(nbp)
		else
			write(15) 0,0d0,0d0
		end if
		write(15) V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
		call GetElapsedTime(2,elapsed,elapsed_CPU)
		write(15) tm_n,tm_a,totalTime+elapsed,ndp,n_digits,tol_test_a,maxRelErr_a
	end if
else
	write(15,iostat=ier) version_a,program_version_a,program_timestamp_a,T(1),Ep0,r,ndp,n_digits,tol_test_a,maxRelErr_a,tm_a
end if
if (ier/=0) then
	print '(''An error occurred in S_INTEGRALS when attempting to write the S integral data to file "'',A,''".'')',trim(fileName)
	print *
	stop
end if
write(15) Kmin(1),Kmax(1),isAbs_K(1),Kmin(2),Kmax(2),isAbs_K(2)
write(15) nk2_bp
if (nk2_bp>0) write(15) (k2_breakpoint(ik2_bp),ik2_bp=1,nk2_bp)
if (lmax_MP==lmax.or.(.not.optimizePrec).and.n_words_S<=2) then
	write(15) lmin_1,lmax_1,lmin_2,lmax_2
else
	write(15) lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP
end if
write(15) l_interp1,l_step_incr,l_step_max,l_k2_thr
if (analyticalOnly) then
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		if (k1>0) then
			n1_S(1)=k1 ! Subscript of the spherical Bessel functions in g[k1] in S1
			n1_S(2)=k1-1 ! Subscript of the spherical Bessel functions in f[k1] in S2
		else
			n1_S(1)=-k1-1 ! Subscript of the spherical Bessel functions in g[k1] in S1
			n1_S(2)=-k1 ! Subscript of the spherical Bessel functions in f[k1] in S2
		end if
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			if (k2>0) then
				n2_S(2)=k2 ! Subscript of the spherical Bessel functions in g[k2] in S2
				n2_S(1)=k2-1 ! Subscript of the spherical Bessel functions in f[k2] in S1
			else
				n2_S(2)=-k2-1 ! Subscript of the spherical Bessel functions in g[k2] in S2
				n2_S(1)=-k2 ! Subscript of the spherical Bessel functions in f[k2] in S1
			end if
			l_start0(1)=iS1_lmin(k1,k2)
			l_start0(2)=iS2_lmin(k1,k2)
			if (lmax_MP==lmax.or.(.not.optimizePrec).and.n_words_S<=2) then
				l_start(1)=iS1_lmin(k1,k2)
				l_end(1)=iS1_lmax(k1,k2)
				l_start(2)=iS2_lmin(k1,k2)
				l_end(2)=iS2_lmax(k1,k2)
			else
				l_start(1)=iS1_lmin_MP(k1,k2)
				l_end(1)=iS1_lmax_MP(k1,k2)
				l_start(2)=iS2_lmin_MP(k1,k2)
				l_end(2)=iS2_lmax_MP(k1,k2)
			end if
			do m=1,2
				if (l_start(m)>l_end(m)) cycle
				call DefineBreakpoints(sz,l_start(m),l_end(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				n1=n1_S(m)
				n2=n2_S(m)
				do ibp=1,nbp_l
					n3=l_start(m)+2*laa(ibp)
					write(15) S11_DP(n1,n2,n3),S12_DP(n1,n2,n3),S21_DP(n1,n2,n3),S22_DP(n1,n2,n3)
				end do
			end do
		end do
	end do
	return
end if

if ((.not.readNumerical).or.ver>=5) then
	do m=1,2
		if (isAbs_K(m)) then
			if (m==1.or.nk2_bp==0) then
				write(15) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=-Kmax(m),-Kmin(m))
				write(15) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),Kmax(m))
			else
				do k=kmin2,Kmax(2)
					if (k2_used(k)) write(15) delta_avg(2,k),delta_range(2,k),A_avg(2,k),A_range(2,k)
				end do
			end if
		else if (Kmin(m)*Kmax(m)>0) then
			write(15) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),Kmax(m))
		else
			write(15) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=Kmin(m),-1)
			write(15) (delta_avg(m,k),delta_range(m,k),A_avg(m,k),A_range(m,k),k=1,Kmax(m))
		end if
	end do
	do m=1,2
		if (isAbs_K(m)) then
			if (m==1.or.nk2_bp==0) then
				write(15) (delta_avg_test(m,k),A_avg_test(m,k),k=-Kmax(m),-Kmin(m))
				write(15) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),Kmax(m))
			else
				do k=kmin2,Kmax(2)
					if (k2_used(k)) write(15) delta_avg_test(2,k),A_avg_test(2,k)
				end do
			end if
		else if (Kmin(m)*Kmax(m)>0) then
			write(15) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),Kmax(m))
		else
			write(15) (delta_avg_test(m,k),A_avg_test(m,k),k=Kmin(m),-1)
			write(15) (delta_avg_test(m,k),A_avg_test(m,k),k=1,Kmax(m))
		end if
	end do
else
	do m=1,2
		if (isAbs_K(m)) then
			if (m==1.or.nk2_bp==0) then
				write(15) (delta_avg(m,k),k=-Kmax(m),-Kmin(m))
				write(15) (delta_avg(m,k),k=Kmin(m),Kmax(m))
			else
				do k=kmin2,Kmax(2)
					if (k2_used(k)) write(15) delta_avg(2,k)
				end do
			end if
		else if (Kmin(m)*Kmax(m)>0) then
			write(15) (delta_avg(m,k),k=Kmin(m),Kmax(m))
		else
			write(15) (delta_avg(m,k),k=Kmin(m),-1)
			write(15) (delta_avg(m,k),k=1,Kmax(m))
		end if
	end do
end if
if ((.not.readNumerical).or.ver>=5) then
	if ((.not.readNumerical).and.(.not.round_up_r0).and.R_atom_delta<=0d0) then
		write(15) r
	else
		write(15) r_original
	end if
end if
write(15) r, Q(1), Q(2), 0

if (Ep/=0d0) then
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		if ((IV==1.or.ion/=0d0).and.R_atom<=0d0) then
			if (k1>0) then
				n1_S(1)=k1 ! Subscript of the spherical Bessel functions in g[k1] in S1
				n1_S(2)=k1-1 ! Subscript of the spherical Bessel functions in f[k1] in S2
			else
				n1_S(1)=-k1-1 ! Subscript of the spherical Bessel functions in g[k1] in S1
				n1_S(2)=-k1 ! Subscript of the spherical Bessel functions in f[k1] in S2
			end if
		end if
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			if ((IV==1.or.ion/=0d0).and.R_atom<=0d0) then
				if (k2>0) then
					n2_S(2)=k2 ! Subscript of the spherical Bessel functions in g[k2] in S2
					n2_S(1)=k2-1 ! Subscript of the spherical Bessel functions in f[k2] in S1
				else
					n2_S(2)=-k2-1 ! Subscript of the spherical Bessel functions in g[k2] in S2
					n2_S(1)=-k2 ! Subscript of the spherical Bessel functions in f[k2] in S1
				end if
			end if
			l_start0(1)=iS1_lmin(k1,k2)
			l_start0(2)=iS2_lmin(k1,k2)
			pos_init(1)=pos1(k1,k2)
			pos_init(2)=pos2(k1,k2)
			if (lmax_MP==lmax.or.(.not.optimizePrec).and.n_words_S<=2) then
				l_start(1)=iS1_lmin(k1,k2)
				l_end(1)=iS1_lmax(k1,k2)
				l_start(2)=iS2_lmin(k1,k2)
				l_end(2)=iS2_lmax(k1,k2)
			else
				l_start(1)=iS1_lmin_MP(k1,k2)
				l_end(1)=iS1_lmax_MP(k1,k2)
				l_start(2)=iS2_lmin_MP(k1,k2)
				l_end(2)=iS2_lmax_MP(k1,k2)
			end if
			do m=1,2
				if (l_start(m)>l_end(m)) cycle
				call DefineBreakpoints(sz,l_start0(m),l_end(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				pos0=pos_init(m)
				do ibp_l=(l_start(m)-l_start0(m))/2+1,nbp_l
					pos=pos0+laa(ibp_l)
					if (m==1) then
						write(15) S1(pos)+factor_S(1)*S1a(pos), S1(pos)
						if (testRun) write(15) S1_test(pos)
					else
						write(15) S2(pos)+factor_S(2)*S2a(pos), S2(pos)
						if (testRun) write(15) S2_test(pos)
					end if
					if (IV>1.and.ion==0d0.or.R_atom>0d0) then
						if (m==1) then
							write(15) factor_S(1)*diff_S1(pos)
						else
							write(15) factor_S(2)*diff_S2(pos)
						end if
					else
	! The error estimate gives the order of the maximum possible absolute value of the analytical integral (over all phase shifts).
	! The true value of the S[m] integral is most likely between "numerical integral +/- 2*factor_S(m)*err_max(m)". In any case,
	! the difference between the numerical integral and the true value is certainly less than +/- 4*factor_S(m)*err_max(m).
						err_max(m)=dabs(S11_DP(n1_S(m),n2_S(m),l))
						err_test=dabs(S12_DP(n1_S(m),n2_S(m),l))
						if (err_test>err_max(m)) err_max(m)=err_test
						err_test=dabs(S21_DP(n1_S(m),n2_S(m),l))
						if (err_test>err_max(m)) err_max(m)=err_test
						err_test=dabs(S22_DP(n1_S(m),n2_S(m),l))
						if (err_test>err_max(m)) err_max(m)=err_test
						write(15) 2d0*factor_S(m)*err_max(m)
					end if
				end do
			end do
		end do
	end do
end if

if (lmax_MP/=lmax.and.(optimizePrec.or.n_words_S>2)) then
	! Determine the indices of the integrals to display
	l_S1=-1
	l_S2=-1
	do k1=Kmax(1),kmin1,-1
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=Kmax(2),kmin2,-1
			if (.not.k2_used(k2)) cycle
			if (l_S1<0.and.iS1_lmax_MP(k1,k2)>=iS1_lmin_MP(k1,k2).and.&
			    (k1/=k2.or.k1==kmin1.and.k2==kmin2)) then ! k1 and k2 are required to be different so that S1/=0 when Ep=0
				k1_S1=k1
				k2_S1=k2
				l_S1=iS1_lmax_MP(k1,k2)
			end if
			if (l_S2<0.and.iS2_lmax_MP(k1,k2)>=iS2_lmin_MP(k1,k2).and.&
			    (k1/=k2.or.k1==kmin1.and.k2==kmin2)) then ! k1 and k2 are required to be different so that S2/=0 when Ep=0
				k1_S2=k1
				k2_S2=k2
				l_S2=iS2_lmax_MP(k1,k2)
			end if
			if (l_S1>=0.and.l_S2>=0) exit
		end do
		if (l_S1>=0.and.l_S2>=0) exit
	end do
	if (l_S1>=0) then
		la_S1=(l_S1-iS1_lmin(k1_S1,k2_S1))/2
	else
		k1_S1=Kmax(1)
		k2_S1=Kmax(2)
		l_S1=0
		la_S1=0
	end if
	if (l_S2>=0) then
		la_S2=(l_S2-iS2_lmin(k1_S2,k2_S2))/2
	else
		k1_S2=Kmax(1)
		k2_S2=Kmax(2)
		l_S2=0
		la_S2=0
	end if
end if
k1=k1_S1
k2=k2_S1
l=l_S1
pos=pos1(k1,k2)+la_S1
call SaveCurTime()
print '(''S1('',I5,'','',I4,'','',I4,''):'')', k1,k2,l
if (Ep/=0d0) then
	print *, '     Total integral:              ', S1(pos)+factor_S(1)*S1a(pos)
	print *, '     Change after modifying delta:', factor_S(1)*diff_S1(pos)
	print *, '     Relative change:             ', factor_S(1)*diff_S1(pos)/dabs(S1(pos)+factor_S(1)*S1a(pos))
	if ((IV==1.or.ion/=0d0).and.R_atom<=0d0) then
		print *, '     Maximum error estimate:      ', 2d0*factor_S(1)*err_max(1)
		if (testRun) then
			print *, '     Total absolute uncertainty:  ', dsqrt((2d0*factor_S(1)*err_max(1))**2+(S1(pos)-S1_test(pos))**2)
			if (S1(pos)+factor_S(1)*S1a(pos)/=0d0) print *, '     Total relative uncertainty:  ', dsqrt((2d0*factor_S(1)*err_max(1))**2+(S1(pos)-S1_test(pos))**2)/dabs(S1(pos)+factor_S(1)*S1a(pos))
		end if
	else if (testRun) then
		print *, '     Total absolute uncertainty:  ', dsqrt((factor_S(1)*diff_S1(pos))**2+(S1(pos)-S1_test(pos))**2)
		if (S1(pos)+factor_S(1)*S1a(pos)/=0d0) print *, '     Total relative uncertainty:  ', dsqrt((factor_S(1)*diff_S1(pos))**2+(S1(pos)-S1_test(pos))**2)/dabs(S1(pos)+factor_S(1)*S1a(pos))
	end if
else
	delta1(1)=delta_avg(1,k1)-k1*0.5d0*pi_
	delta2(1)=delta_avg(2,k2)-k2*0.5d0*pi_
	if (mod(iS1_lmin(k1,k2),2)==0) then
		factor02(1)=dcos(delta1(1)-delta2(1))
		if (mod(iS1_lmin(k1,k2),4)/=0) factor02(1)=-factor02(1)
	else
		factor02(1)=dsin(delta1(1)-delta2(1))
		if (mod(iS1_lmin(k1,k2),4)==1) factor02(1)=-factor02(1)
	end if
	if(mod(la,2)/=0) factor02(1)=-factor02(1)
	S_=factor0(2*la+iS1_lmin(k1,k2))*factor02(1)
	print *, '     Limit of S1*Ep when Ep->0:   ', S_
	diff_S=0d0
	if (iExact/=2) then
		if (calculatePhaseShifts.or.ver>=5) then
			d_range(1)=delta_range(1,k1)
			d_range(2)=delta_range(2,k2)
		else if (tol_delta>0d0) then
			d_range(1)=tol_delta*delta1(1)
			d_range(2)=tol_delta*delta2(1)
		else
			d_range(1)=-tol_delta
			d_range(2)=-tol_delta
		end if
		delta1(2)=delta1(1)+d_range(1)
		delta2(2)=delta2(1)
		delta1(3)=delta1(1)
		delta2(3)=delta2(1)-d_range(2)
		do icalc=2,3
			if (mod(iS1_lmin(k1,k2),2)==0) then
				factor02(icalc)=dcos(delta1(icalc)-delta2(icalc))
				if (mod(iS1_lmin(k1,k2),4)/=0) factor02(icalc)=-factor02(icalc)
			else
				factor02(icalc)=dsin(delta1(icalc)-delta2(icalc))
				if (mod(iS1_lmin(k1,k2),4)==1) factor02(icalc)=-factor02(icalc)
			end if
			if(mod(la,2)/=0) factor02(icalc)=-factor02(icalc)
			diff_abs=dabs(factor0(2*la+iS1_lmin(k1,k2))*factor02(icalc)-S_)
			if (diff_abs>diff_S) diff_S=diff_abs
		end do
	end if
	print *, '     Change after modifying delta:', diff_S
	if (S_/=0d0) print *, '     Relative change:             ', diff_S/dabs(S_)
end if
print *
k1=k1_S2
k2=k2_S2
l=l_S2
pos=pos2(k1,k2)+la_S2
print '(''S2('',I5,'','',I4,'','',I4,''):'')', k1,k2,l
if (Ep/=0d0) then
	print *, '     Total integral:              ', S2(pos)+factor_S(2)*S2a(pos)
	print *, '     Change after modifying delta:', factor_S(2)*diff_S2(pos)
	print *, '     Relative change:             ', factor_S(2)*diff_S2(pos)/dabs(S2(pos)+factor_S(2)*S2a(pos))
	if ((IV==1.or.ion/=0d0).and.R_atom<=0d0) then
		print *, '     Maximum error estimate:      ', 2d0*factor_S(2)*err_max(2)
		if (testRun) then
			print *, '     Total absolute uncertainty:  ', dsqrt((2d0*factor_S(2)*err_max(2))**2+(S2(pos)-S2_test(pos))**2)
			if (S2(pos)+factor_S(2)*S2a(pos)/=0d0) print *, '     Total relative uncertainty:  ', dsqrt((2d0*factor_S(2)*err_max(2))**2+(S2(pos)-S2_test(pos))**2)/dabs(S2(pos)+factor_S(2)*S2a(pos))
		end if
	else if (testRun) then
		print *, '     Total absolute uncertainty:  ', dsqrt((factor_S(2)*diff_S2(pos))**2+(S2(pos)-S2_test(pos))**2)
		if (S2(pos)+factor_S(2)*S2a(pos)/=0d0) print *, '     Total relative uncertainty:  ', dsqrt((factor_S(2)*diff_S2(pos))**2+(S2(pos)-S2_test(pos))**2)/dabs(S2(pos)+factor_S(2)*S2a(pos))
	end if
else
	delta1(1)=delta_avg(1,k1)-k1*0.5d0*pi_
	delta2(1)=delta_avg(2,k2)-k2*0.5d0*pi_
	if (mod(iS2_lmin(k1,k2),2)==0) then
		factor02(1)=-dcos(delta1(1)-delta2(1))
		if (mod(iS2_lmin(k1,k2),4)/=0) factor02(1)=-factor02(1)
	else
		factor02(1)=-dsin(delta1(1)-delta2(1))
		if (mod(iS2_lmin(k1,k2),4)==1) factor02(1)=-factor02(1)
	end if
	if(mod(la,2)/=0) factor02(1)=-factor02(1)
	S_=factor0(2*la+iS2_lmin(k1,k2))*factor02(1)
	print *, '     Limit of S2*Ep when Ep->0:   ', S_
	diff_S=0d0
	if (iExact/=2) then
		if (calculatePhaseShifts.or.ver>=5) then
			d_range(1)=delta_range(1,k1)
			d_range(2)=delta_range(2,k2)
		else if (tol_delta>0d0) then
			d_range(1)=tol_delta*delta1(1)
			d_range(2)=tol_delta*delta2(1)
		else
			d_range(1)=-tol_delta
			d_range(2)=-tol_delta
		end if
		delta1(2)=delta1(1)+d_range(1)
		delta2(2)=delta2(1)
		delta1(3)=delta1(1)
		delta2(3)=delta2(1)-d_range(2)
		do icalc=2,3
			if (mod(iS2_lmin(k1,k2),2)==0) then
				factor02(icalc)=-dcos(delta1(icalc)-delta2(icalc))
				if (mod(iS2_lmin(k1,k2),4)/=0) factor02(icalc)=-factor02(icalc)
			else
				factor02(icalc)=-dsin(delta1(icalc)-delta2(icalc))
				if (mod(iS2_lmin(k1,k2),4)==1) factor02(icalc)=-factor02(icalc)
			end if
			if(mod(la,2)/=0) factor02(icalc)=-factor02(icalc)
			diff_abs=dabs(factor0(2*la+iS2_lmin(k1,k2))*factor02(icalc)-S_)
			if (diff_abs>diff_S) diff_S=diff_abs
		end do
	end if
	print *, '     Change after modifying delta:', diff_S
	if (S_/=0d0) print *, '     Relative change:             ', diff_S/dabs(S_)
end if
print *
call AdjustStartTime()
call GetElapsedTime(2,elapsed,elapsed_CPU)
call SaveCurTime()
if (totalTime<0.05d0.and.elapsed>=10d0*totalTime) then
	print '(''Subroutine S_INTEGRALS: elapsed time ='',F10.1,'' s'')', elapsed
else
	print '(''Subroutine S_INTEGRALS: elapsed time ='',F10.1,'' s (total time = '',F10.1,'' s)'')', elapsed, totalTime+elapsed
end if
print *
call AdjustStartTime()
totalTime=totalTime+elapsed

if (nSets_n>0.and.update_n<0) then
	do iSet_n=1,nSets_n
		call Delete_S_int(iZ,T(1),Ep0,prefix_n(iSet_n),suffix_n(iSet_n))
	end do
end if

if (Ep==0d0.or.del_S_n.and.(.not.readNumerical)) then
	close(15)
	close(16)
	if (Ep/=0d0.and.j_file/=1) ier=unlink(fileName_n)
	return
end if

if (lmax_MP==lmax.or.(.not.optimizePrec).and.n_words_S<=2) then
	call fileSize(sz,S_file_version,Ep0,nexp,kmin1,kmin2,Kmin,Kmax,isAbs_K,nk2_bp,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,size,nFormats,nEntriesMin)
	call flush(15)
	fsize=ftell(15)
	close(15)
	if (testRun.and.fsize==size(4).or.(.not.testRun).and.fsize==size(3)) then ! The size of the final file is correct
		if (readNumerical) then
			fsize_n=ftell(16)
			if (ver/=S_file_version) then
				call fileSize(sz,ver,Ep0,nexp,kmin1,kmin2,Kmin,Kmax,isAbs_K,nk2_bp,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,size_n,nFormats,nEntriesMin)
			else
				size_n=size
			end if
		end if
		close(16)
		if ((.not.readNumerical).or.testRun.and.fsize_n==size_n(2).or.(.not.testRun).and.fsize_n==size_n(1)) then ! The total number of the numerical integrals in the "_n" file is the same as in the complete file
			ier=unlink(fileName_n) ! and the file with the numerical integral data may be deleted (they are included in the final file)
		end if
	end if
else
	close(15)
	close(16)
end if

if (readNumerical.and.del_S_n) then
	do i=0,999
		if (i==0) then
			fileName_n=trim(fileName0)//'_n.dat'
		else
			if (i<10) then
				write(suffix2,'(''_n_'',I1)') i
			else if (i<100) then
				write(suffix2,'(''_n_'',I2)') i
			else
				write(suffix2,'(''_n_'',I3)') i
			end if
			fileName_n=trim(fileName0)//trim(suffix2)//'.dat'
		end if
		ier=unlink(fileName_n)
	end do
end if

return
end

subroutine power_series(Y0,y1,y2,r,V,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp,series_err,conv,dealloc,ion)
IMPLICIT NONE
integer IV,i,j,k,m,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp
double precision Y0(2),y1,y2,r,V,V_,series_err,ion,ion1
double precision g(0:200),f(0:200),ds(0:200),a,b,R_a
double precision term1,term2,term1_abs,term2_abs,term1_abs_prev,term1_abs_prev2,term2_abs_prev,term2_abs_prev2,g_abs,f_abs,rpow,rpow_corr,rpow_prev,Vg,Vf
double precision y1_deriv,y2_deriv,term1_deriv,term2_deriv,y1_deriv_aux,y2_deriv_aux
logical conv,dealloc
double precision pi,e_log10,alpha
integer nterms_max,nterms_old
integer, save :: n=0
integer, allocatable, save :: nterms(:,:)
double precision, save :: Energy(2)
double precision, allocatable, save :: f1(:,:),g1(:,:),f2(:,:),g2(:,:),f3(:,:),g3(:,:)
common/CONST0/ pi, e_log10, alpha, nterms_max
double precision E,E1,ZA,y,gam,E2,ZA2,gam2,kmg,kpg
complex*16 a_(1), b_(1), normFact1, normFact2
COMMON/CONST00/ E,E1,k, IV, ZA, a_,b_, y,gam, normFact1,normFact2, R_a
common/TaylorCoefs1/ ds
if (dealloc) then
	if (n>0) then
		deallocate(f1)
		deallocate(g1)
		deallocate(nterms)
		if (n==2) then
			deallocate(f2)
			deallocate(g2)
		end if
		if (allocated(f3)) then
			deallocate(f3)
			deallocate(g3)
		end if
		n=0
	end if
	return
end if
if (E/=E1) then
	do j=1,n
		if (Energy(j)==E) exit
	end do
	if (j>n) then
		n=n+1
		Energy(n)=E
		if (n==1) then
			allocate(f1(nterms_max,Kmin1:Kmax1))
			allocate(g1(nterms_max,Kmin1:Kmax1))
			allocate(nterms(min(Kmin1,Kmin2,max0(1,lmin)):max(Kmax1,Kmax2,max0(1,lmax)),3))
			nterms=0
		else if (n==2) then
			allocate(f2(nterms_max,Kmin2:Kmax2))
			allocate(g2(nterms_max,Kmin2:Kmax2))
		else
			print '(A)', 'Error: the number of electron energy values is too large.'
			print *
			stop
		end if
	end if
	E2=E+1d0
	ZA2=ZA*ZA
	gam2=2d0*gam
	kmg=k-gam
	kpg=k+gam
	V_=V
else
	j=3
	if (.not.allocated(f3)) then
		allocate(f3(nterms_max,max0(1,lmin):max0(1,lmax)))
		allocate(g3(nterms_max,max0(1,lmin):max0(1,lmax)))
	end if
	E2=E
	kmg=0
	kpg=2*k
	V_=0d0
end if
g(0)=Y0(1)
f(0)=Y0(2)
conv=.false.
y1=g(0)
y2=f(0)
term1_abs=dabs(y1)
term2_abs=dabs(y2)
term1_abs_prev=term1_abs
term2_abs_prev=term2_abs
if (r<=1d0) then
	rpow=1d200
	rpow_corr=1d-200
else
	rpow=1d-200
	rpow_corr=1d200
end if
y1_deriv=0d0
y2_deriv=0d0
nterms_old=nterms(k,j)
if (nterms_old>0) then
	if (j==1) then
		f(1:nterms_old)=f1(1:nterms_old,k)
		g(1:nterms_old)=g1(1:nterms_old,k)
	else if (j==2) then
		f(1:nterms_old)=f2(1:nterms_old,k)
		g(1:nterms_old)=g2(1:nterms_old,k)
	else
		f(1:nterms_old)=f3(1:nterms_old,k)
		g(1:nterms_old)=g3(1:nterms_old,k)
	end if
end if
ion1=1d0-ion
do i=1,nterms_max
	if (i>nterms_old) then
		if (j==3) then
			g(i)=E*f(i-1)/(kpg+i)
			f(i)=-E*g(i-1)/i
		else if (V_scr_0==1) then
			if (IV==1) then
				a=E1*g(i-1)/(kmg-i)
				b=E2*f(i-1)/(kpg+i)
			else
				if (expInterp==1) then
					Vg=0d0
					Vf=0d0
					do m=0,i-1
						Vg=Vg+ds(i-m)*g(m)
						Vf=Vf+ds(i-m)*f(m)
					end do
				else ! expInterp = 0, Taylor=0
					Vg=ds(1)*g(i-1)
					Vf=ds(1)*f(i-1)
				end if
				if (ion/=0d0) then
					Vg=Vg*ion1
					Vf=Vf*ion1
				end if
				a=(E1*g(i-1)+ZA*Vg)/(kmg-i)
				b=(E2*f(i-1)+ZA*Vf)/(kpg+i)
			end if
			g(i)=(1d0-ZA2/((gam2+i)*i))*(b+ZA/(kpg+i)*a)
			f(i)=a+ZA/(kmg-i)*g(i)
		else
			g(i)=(E2+ZA*ds(1))*f(i-1)/(kpg+i)
			f(i)=(E1+ZA*ds(1))*g(i-1)/(kmg-i)
		end if
	end if
	rpow_prev=rpow
	rpow=rpow*r
	g_abs=dabs(g(i))
	if (g_abs<1d0.and.r<=1d0.or.g_abs>=1d0.and.r>1d0) then
		term1=g(i)*rpow*rpow_corr
		term1_deriv=i*g(i)*rpow_prev*rpow_corr
	else
		term1=g(i)*rpow_corr*rpow
		term1_deriv=i*g(i)*rpow_corr*rpow_prev
	end if
	y1=y1+term1
	y1_deriv=y1_deriv+term1_deriv
	term1_abs_prev2=term1_abs_prev
	term1_abs_prev=term1_abs
	term1_abs=dabs(term1)
	f_abs=dabs(f(i))
	if (f_abs<1d0.and.r<=1d0.or.f_abs>=1d0.and.r>1d0) then
		term2=f(i)*rpow*rpow_corr
		term2_deriv=i*f(i)*rpow_prev*rpow_corr
	else
		term2=f(i)*rpow_corr*rpow
		term2_deriv=i*f(i)*rpow_corr*rpow_prev
	end if
	y2=y2+term2
	y2_deriv=y2_deriv+term2_deriv
	term2_abs_prev2=term2_abs_prev
	term2_abs_prev=term2_abs
	term2_abs=dabs(term2)
	if (i>1.and.term1_abs<dabs(y1)*series_err.and.term1_abs<=term1_abs_prev2.and.&
		term2_abs<dabs(y2)*series_err.and.term2_abs<=term2_abs_prev2) then
		if (r>0d0) then
			y1_deriv_aux=max(dabs(y1_deriv),dabs((E2-V_)*y2),dabs(-kpg*y1/r))
			y2_deriv_aux=max(dabs(y2_deriv),dabs(-(E1-V_)*y1),dabs(kmg*y2/r))
		else
			y1_deriv_aux=y1_deriv
			y2_deriv_aux=y2_deriv
		end if
		if (dabs(term1_deriv)<dabs(y1_deriv_aux)*series_err.and.dabs(term2_deriv)<dabs(y2_deriv_aux)*series_err) then
			if (conv) exit
			conv=.true.
		else
			conv=.false.
		end if
	else
		conv=.false.
	end if
end do
if (i>nterms_max) i=nterms_max
if (i>nterms_old) then
	if (j==1) then
		f1(nterms_old+1:i,k)=f(nterms_old+1:i)
		g1(nterms_old+1:i,k)=g(nterms_old+1:i)
	else if (j==2) then
		f2(nterms_old+1:i,k)=f(nterms_old+1:i)
		g2(nterms_old+1:i,k)=g(nterms_old+1:i)
	else
		f3(nterms_old+1:i,k)=f(nterms_old+1:i)
		g3(nterms_old+1:i,k)=g(nterms_old+1:i)
	end if
	nterms(k,j)=i
end if
return
end

subroutine power_series_QP(Y0,y1_DP,y2_DP,r_DP,V_DP,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp,series_err,conv,dealloc,ion)
use quadruple_precision
IMPLICIT NONE
integer IV,i,j,k,m,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp
double precision Y0(2),y1_DP,y2_DP,r_DP,V_DP,series_err,ion,R_a
double precision ds(0:200)
type (quad) y1,y2,term1,term2,term1_abs,term2_abs,term1_abs_prev,term1_abs_prev2,term2_abs_prev,term2_abs_prev2,g_abs,f_abs,rpow,rpow_corr,rpow_prev,Vg,Vf,ion1
type (quad) y1_deriv,y2_deriv,term1_deriv,term2_deriv,y1_deriv_aux,y2_deriv_aux,term_deriv_aux1,term_deriv_aux2
logical conv,dealloc
double precision pi_,e_log10,alpha
integer nterms_max,nterms_old
integer, save :: n=0
integer, allocatable, save :: nterms(:,:)
double precision, save :: Energy(2)
type (quad), allocatable, save :: f1(:,:),g1(:,:),f2(:,:),g2(:,:),f3(:,:),g3(:,:)
common/CONST0/ pi_, e_log10, alpha, nterms_max
double precision E_DP,E1_DP,ZA_DP,y,gam_DP
complex*16 a_(1), b_(1), normFact1, normFact2
COMMON/CONST00/ E_DP,E1_DP,k, IV, ZA_DP, a_,b_, y,gam_DP, normFact1,normFact2, R_a
common/TaylorCoefs1/ ds
type (quad) g(0:200),f(0:200),a,b,gam,E1,E2,ZA,ZA2,gam2,kmg,kpg,r,V,zero,one,two
if (dealloc) then
	if (n>0) then
		deallocate(f1)
		deallocate(g1)
		deallocate(nterms)
		if (n==2) then
			deallocate(f2)
			deallocate(g2)
		end if
		if (allocated(f3)) then
			deallocate(f3)
			deallocate(g3)
		end if
		n=0
	end if
	return
end if
zero=quad(0d0,0d0)
one=quad(1d0,0d0)
two=quad(2d0,0d0)
r=quad(r_DP,0d0)
if (E_DP/=E1_DP) then
	do j=1,n
		if (Energy(j)==E_DP) exit
	end do
	if (j>n) then
		n=n+1
		Energy(n)=E_DP
		if (n==1) then
			allocate(f1(nterms_max,Kmin1:Kmax1))
			allocate(g1(nterms_max,Kmin1:Kmax1))
			allocate(nterms(min(Kmin1,Kmin2,max0(1,lmin)):max(Kmax1,Kmax2,max0(1,lmax)),3))
			nterms=0
		else if (n==2) then
			allocate(f2(nterms_max,Kmin2:Kmax2))
			allocate(g2(nterms_max,Kmin2:Kmax2))
		else
			print '(A)', 'Error: the number of electron energy values is too large.'
			print *
			stop
		end if
	end if
	E1=quad(E1_DP,0d0)
	E2=quad(E_DP,0d0)+one
	ZA=quad(ZA_DP,0d0)
	ZA2=ZA*ZA
	if (V_scr_0==1) then
		gam=sqrt(k*k-ZA2)
	else
		gam=iabs(k)
	end if
	gam2=two*gam
	kmg=k-gam
	kpg=k+gam
	V=quad(V_DP,0d0)
	if (k>0) then
		f(0)=quad(Y0(2),0d0)
		if (V_scr_0==1) then
			g(0)=f(0)*kmg/ZA
		else
			g(0)=zero
		end if
	else
		g(0)=quad(Y0(1),0d0)
		if (V_scr_0==1) then
			f(0)=g(0)*ZA/kmg
		else
			f(0)=zero
		end if
	end if
else
	j=3
	if (.not.allocated(f3)) then
		allocate(f3(nterms_max,max0(1,lmin):max0(1,lmax)))
		allocate(g3(nterms_max,max0(1,lmin):max0(1,lmax)))
	end if
	E1=quad(E_DP,0d0)
	E2=E1
	kmg=0
	kpg=2*k
	V=zero
	g(0)=quad(Y0(1),0d0)
	f(0)=quad(Y0(2),0d0)
end if
conv=.false.
y1=g(0)
y2=f(0)
term1_abs=abs(y1)
term2_abs=abs(y2)
term1_abs_prev=term1_abs
term2_abs_prev=term2_abs
if (r<=one) then
	rpow=quad(1d200,0d0)
	rpow_corr=quad(1d-200,0d0)
else
	rpow=quad(1d-200,0d0)
	rpow_corr=quad(1d200,0d0)
end if
y1_deriv=zero
y2_deriv=zero
nterms_old=nterms(k,j)
if (nterms_old>0) then
	if (j==1) then
		f(1:nterms_old)=f1(1:nterms_old,k)
		g(1:nterms_old)=g1(1:nterms_old,k)
	else if (j==2) then
		f(1:nterms_old)=f2(1:nterms_old,k)
		g(1:nterms_old)=g2(1:nterms_old,k)
	else
		f(1:nterms_old)=f3(1:nterms_old,k)
		g(1:nterms_old)=g3(1:nterms_old,k)
	end if
end if
ion1=one-quad(ion,0d0)
do i=1,nterms_max
	if (i>nterms_old) then
		if (j==3) then
			g(i)=E1*f(i-1)/(kpg+i)
			f(i)=-E1*g(i-1)/i
		else if (V_scr_0==1) then
			if (IV==1) then
				a=E1*g(i-1)/(kmg-i)
				b=E2*f(i-1)/(kpg+i)
			else
				if (expInterp==1) then
					Vg=zero
					Vf=zero
					do m=0,i-1
						Vg=Vg+ds(i-m)*g(m)
						Vf=Vf+ds(i-m)*f(m)
					end do
				else ! expInterp = 0, Taylor=0
					Vg=ds(1)*g(i-1)
					Vf=ds(1)*f(i-1)
				end if
				if (ion/=0d0) then
					Vg=Vg*ion1
					Vf=Vf*ion1
				end if
				a=(E1*g(i-1)+ZA*Vg)/(kmg-i)
				b=(E2*f(i-1)+ZA*Vf)/(kpg+i)
			end if
			g(i)=(one-ZA2/((gam2+i)*i))*(b+ZA/(kpg+i)*a)
			f(i)=a+ZA/(kmg-i)*g(i)
		else
			g(i)=(E2+ZA*ds(1))*f(i-1)/(kpg+i)
			f(i)=(E1+ZA*ds(1))*g(i-1)/(kmg-i)
		end if
	end if
	rpow_prev=rpow
	rpow=rpow*r
	g_abs=abs(g(i))
	if (g_abs<one.and.r<=one.or.g_abs>=one.and.r>one) then
		term1=g(i)*rpow*rpow_corr
		term1_deriv=i*g(i)*rpow_prev*rpow_corr
	else
		term1=g(i)*rpow_corr*rpow
		term1_deriv=i*g(i)*rpow_corr*rpow_prev
	end if
	y1=y1+term1
	y1_deriv=y1_deriv+term1_deriv
	term1_abs_prev2=term1_abs_prev
	term1_abs_prev=term1_abs
	term1_abs=abs(term1)
	f_abs=abs(f(i))
	if (f_abs<one.and.r<=one.or.f_abs>=one.and.r>one) then
		term2=f(i)*rpow*rpow_corr
		term2_deriv=i*f(i)*rpow_prev*rpow_corr
	else
		term2=f(i)*rpow_corr*rpow
		term2_deriv=i*f(i)*rpow_corr*rpow_prev
	end if
	y2=y2+term2
	y2_deriv=y2_deriv+term2_deriv
	term2_abs_prev2=term2_abs_prev
	term2_abs_prev=term2_abs
	term2_abs=abs(term2)
	if (i>1.and.term1_abs<abs(y1)*series_err.and.term1_abs<=term1_abs_prev2.and.&
		term2_abs<abs(y2)*series_err.and.term2_abs<=term2_abs_prev2) then
		if (r>zero) then
			term_deriv_aux1=(E2-V)*y2
			term_deriv_aux2=-kpg*y1/r
			y1_deriv_aux=max(dabs(y1_deriv%hi),dabs(term_deriv_aux1%hi),dabs(term_deriv_aux2%hi))
			term_deriv_aux1=-(E1-V)*y1
			term_deriv_aux2=kmg*y2/r
			y2_deriv_aux=max(dabs(y2_deriv%hi),dabs(term_deriv_aux1%hi),dabs(term_deriv_aux2%hi))
		else
			y1_deriv_aux=y1_deriv
			y2_deriv_aux=y2_deriv
		end if
		if (abs(term1_deriv)<abs(y1_deriv_aux)*series_err.and.abs(term2_deriv)<abs(y2_deriv_aux)*series_err) then
			if (conv) exit
			conv=.true.
		else
			conv=.false.
		end if
	else
		conv=.false.
	end if
end do
if (i>nterms_max) i=nterms_max
if (i>nterms_old) then
	if (j==1) then
		f1(nterms_old+1:i,k)=f(nterms_old+1:i)
		g1(nterms_old+1:i,k)=g(nterms_old+1:i)
	else if (j==2) then
		f2(nterms_old+1:i,k)=f(nterms_old+1:i)
		g2(nterms_old+1:i,k)=g(nterms_old+1:i)
	else
		f3(nterms_old+1:i,k)=f(nterms_old+1:i)
		g3(nterms_old+1:i,k)=g(nterms_old+1:i)
	end if
	nterms(k,j)=i
end if
y1_DP=y1%hi
y2_DP=y2%hi
return
end

subroutine power_series_MP(Y0,y1_DP,y2_DP,r_DP,V_DP,n0,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp,series_err,conv,init,ion)
use mpmodule
IMPLICIT NONE
integer n0,IV,i,j,k,m,Kmin1,Kmax1,Kmin2,Kmax2,lmin,lmax,V_scr_0,expInterp,init
double precision Y0(2),y1_DP,y2_DP,r_DP,V_DP,series_err,ion,R_a
double precision ds(0:200)
type (mp_real) y1,y2,term1,term2,term1_abs,term2_abs,term1_abs_prev,term1_abs_prev2,term2_abs_prev,term2_abs_prev2,rpow,Vg,Vf,ion1
type (mp_real) y1_deriv,y2_deriv,term1_deriv,term2_deriv,y1_deriv_aux,y2_deriv_aux
logical conv
double precision pi,e_log10,alpha
integer nterms_max,nterms_old
integer, save :: n=0
integer, allocatable, save :: nterms(:,:)
double precision, save :: Energy(2)
type (mp_real), allocatable, save :: f1(:,:),g1(:,:),f2(:,:),g2(:,:),f3(:,:),g3(:,:)
common/CONST0/ pi, e_log10, alpha, nterms_max
double precision E_DP,E1_DP,ZA_DP,y,gam_DP
complex*16 a_(1), b_(1), normFact1, normFact2
COMMON/CONST00/ E_DP,E1_DP,k, IV, ZA_DP, a_,b_, y,gam_DP, normFact1,normFact2, R_a
common/TaylorCoefs1/ ds
type (mp_real) g(0:200),f(0:200),a,b,gam,E1,E2,ZA,ZA2,gam2,kmg,kpg,r,V,zero,one,two
if (init<0) then
	if (allocated(nterms)) deallocate(nterms)
	if (allocated(f1)) then
		deallocate(f1)
		deallocate(g1)
	end if
	if (allocated(f2)) then
		deallocate(f2)
		deallocate(g2)
	end if
	if (allocated(f3)) then
		deallocate(f3)
		deallocate(g3)
	end if
	n=0
	return
end if
zero=MPREAL('0.d0')
one=MPREAL('1.d0')
two=MPREAL('2.d0')
r=MPREALD(r_DP)
if (E_DP/=E1_DP) then
	do j=1,n
		if (Energy(j)==E_DP) exit
	end do
	if (j>n) then
		n=n+1
		Energy(n)=E_DP
		if (.not.allocated(nterms)) then
			allocate(nterms(min(Kmin1,Kmin2,max0(1,lmin)):max(Kmax1,Kmax2,max0(1,lmax)),3))
			nterms=0
		end if
		if (n0==1) then
			allocate(f1(nterms_max,Kmin1:Kmax1))
			allocate(g1(nterms_max,Kmin1:Kmax1))
		else
			allocate(f2(nterms_max,Kmin2:Kmax2))
			allocate(g2(nterms_max,Kmin2:Kmax2))
		end if
	end if
	E1=MPREALD(E1_DP)
	E2=MPREALD(E_DP)+one
	ZA=MPREALD(ZA_DP)
	ZA2=ZA*ZA
	if (V_scr_0==1) then
		gam=sqrt(k*k-ZA2)
	else
		gam=iabs(k)
	end if
	gam2=two*gam
	kmg=k-gam
	kpg=k+gam
	V=MPREALD(V_DP)
	if (k>0) then
		f(0)=MPREALD(Y0(2))
		if (V_scr_0==1) then
			g(0)=f(0)*kmg/ZA
		else
			g(0)=zero
		end if
	else
		g(0)=MPREALD(Y0(1))
		if (V_scr_0==1) then
			f(0)=g(0)*ZA/kmg
		else
			f(0)=zero
		end if
	end if
else
	if (.not.allocated(f3)) then
		allocate(f3(nterms_max,max0(1,lmin):max0(1,lmax)))
		allocate(g3(nterms_max,max0(1,lmin):max0(1,lmax)))
	end if
	E1=MPREALD(E1_DP)
	E2=E1
	kmg=0
	kpg=2*k
	V=zero
	g(0)=MPREALD(Y0(1))
	f(0)=MPREALD(Y0(2))
end if
if (init>0) nterms=0
j=n0
conv=.false.
y1=g(0)
y2=f(0)
term1_abs=abs(y1)
term2_abs=abs(y2)
term1_abs_prev=term1_abs
term2_abs_prev=term2_abs
rpow=one
y1_deriv=zero
y2_deriv=zero
nterms_old=nterms(k,j)
if (nterms_old>0) then
	if (j==1) then
		f(1:nterms_old)=f1(1:nterms_old,k)
		g(1:nterms_old)=g1(1:nterms_old,k)
	else if (j==2) then
		f(1:nterms_old)=f2(1:nterms_old,k)
		g(1:nterms_old)=g2(1:nterms_old,k)
	else
		f(1:nterms_old)=f3(1:nterms_old,k)
		g(1:nterms_old)=g3(1:nterms_old,k)
	end if
end if
ion1=one-MPREALD(ion)
do i=1,nterms_max
	if (i>nterms_old) then
		if (j==3) then
			g(i)=E1*f(i-1)/(kpg+i)
			f(i)=-E1*g(i-1)/i
		else if (V_scr_0==1) then
			if (IV==1) then
				a=E1*g(i-1)/(kmg-i)
				b=E2*f(i-1)/(kpg+i)
			else
				if (expInterp==1) then
					Vg=zero
					Vf=zero
					do m=0,i-1
						Vg=Vg+MPREALD(ds(i-m))*g(m)
						Vf=Vf+MPREALD(ds(i-m))*f(m)
					end do
				else ! expInterp = 0, Taylor=0
					Vg=MPREALD(ds(1))*g(i-1)
					Vf=MPREALD(ds(1))*f(i-1)
				end if
				if (ion/=0d0) then
					Vg=Vg*ion1
					Vf=Vf*ion1
				end if
				a=(E1*g(i-1)+ZA*Vg)/(kmg-i)
				b=(E2*f(i-1)+ZA*Vf)/(kpg+i)
			end if
			g(i)=(one-ZA2/((gam2+i)*i))*(b+ZA/(kpg+i)*a)
			f(i)=a+ZA/(kmg-i)*g(i)
		else
			g(i)=(E2+ZA*MPREALD(ds(1)))*f(i-1)/(kpg+i)
			f(i)=(E1+ZA*MPREALD(ds(1)))*g(i-1)/(kmg-i)
		end if
	end if
	term1_deriv=i*g(i)*rpow
	y1_deriv=y1_deriv+term1_deriv
	term2_deriv=i*f(i)*rpow
	y2_deriv=y2_deriv+term2_deriv
	rpow=rpow*r
	term1=g(i)*rpow
	y1=y1+term1
	term1_abs_prev2=term1_abs_prev
	term1_abs_prev=term1_abs
	term1_abs=abs(term1)
	term2=f(i)*rpow
	y2=y2+term2
	term2_abs_prev2=term2_abs_prev
	term2_abs_prev=term2_abs
	term2_abs=abs(term2)
	if (i>1.and.term1_abs<abs(y1)*MPREALD(series_err).and.term1_abs<=term1_abs_prev2.and.&
		term2_abs<abs(y2)*MPREALD(series_err).and.term2_abs<=term2_abs_prev2) then
		if (r>zero) then
			y1_deriv_aux=max(abs(y1_deriv),abs((E2-V)*y2),abs(-kpg*y1/r))
			y2_deriv_aux=max(abs(y2_deriv),abs(-(E1-V)*y1),abs(kmg*y2/r))
		else
			y1_deriv_aux=y1_deriv
			y2_deriv_aux=y2_deriv
		end if
		if (abs(term1_deriv)<abs(y1_deriv_aux)*MPREALD(series_err).and.abs(term2_deriv)<abs(y2_deriv_aux)*MPREALD(series_err)) then
			if (conv) exit
			conv=.true.
		else
			conv=.false.
		end if
	else
		conv=.false.
	end if
end do
if (i>nterms_max) i=nterms_max
if (i>nterms_old) then
	if (j==1) then
		f1(nterms_old+1:i,k)=f(nterms_old+1:i)
		g1(nterms_old+1:i,k)=g(nterms_old+1:i)
	else if (j==2) then
		f2(nterms_old+1:i,k)=f(nterms_old+1:i)
		g2(nterms_old+1:i,k)=g(nterms_old+1:i)
	else
		f3(nterms_old+1:i,k)=f(nterms_old+1:i)
		g3(nterms_old+1:i,k)=g(nterms_old+1:i)
	end if
	nterms(k,j)=i
end if
y1_DP=dble(y1)
y2_DP=dble(y2)
return
end

subroutine power_series2(Y0,r,r_prev,ibp_prev,series_err,rel,ncycles_max,prec_loss_thr,conv,prec_loss)
implicit none
integer nbp,ibp,ibp_prev,IV,ib,ib1,i,j,k,m,im,mstart,icycle,ncycles,V_scr_0,V_parms,appr
double precision Y0(2),Y0_abs(2),Y0_bak(2),r,r_prev,series_err,bp(0:5000),Q_fact_terms(0:5001),V(5000),Vstart,Va_prime(0:3),z
double precision v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt,E2
double precision g(0:200),f(0:200),ds(0:200),ds_term(200,0:200),ds2(0:200),Va(0:3,4999),prec_loss_thr
double precision r_start,r_end,x,term1,term2,term1_max,term2_max,term1_max2,term2_max2,term1_abs,term2_abs,term1_abs_prev,term2_abs_prev,term1_abs_prev2,term2_abs_prev2,xpow,xpow_corr,Vg,Vf
logical rel,conv,prec_loss,decrease
double precision pi_,e_log10,alpha,SCREENING_FUNCTION,R_a
integer ncycles_max,nterms_max,Taylor,expInterp,expExtrap,nTaylorCoefs,nexp
common/CONST0/ pi_, e_log10, alpha, nterms_max
double precision E_,E1,ZA,y,gam
complex*16 a(1), b(1), normFact1, normFact2
COMMON/CONST00/ E_,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
double precision ion,factor(200),expn(200),factor_lo(200),expn_lo(200),Q_factor,exp_fact(200),fact,ion1
logical Q_factor_calculated
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
common/const3/ ibp,nbp,bp,V,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs1/ ds
common/TaylorCoefs2/ ds_term,ds2,Va
common/exp_fact_power_series2/ exp_fact
common/coefs_power_series2/ g,f,i,ncycles
if (E_/=E1) E2=E_+1d0
ion1=1d0-ion
r_start=r_prev
do ib=ibp_prev,ibp
	icycle=1
	ncycles=1
	if (ib==ibp) then ! This includes the case of analytical potential ((IV==1.or.IV==2).and.appr==1), because then ibp=ibp_prev=1
		x=r-r_start
	else
		x=bp(ib)-r_start
	end if
	do while (icycle<=ncycles)
		r_end=r_start+x
		ib1=ib-1
		if (E_/=E1) then
			if (R_a>0d0.and.r_start>=(1d0-1d-14)*R_a) then
				Vstart=0d0
			else if (ib==ibp_prev.or.icycle>1) then ! analytical potential, or the initial point does not coincide with a breakpoint
				Vstart=SCREENING_FUNCTION(r_start)
				if (ib>1.and.ib<=nbp) then ! [tabular potential] Calculate the Taylor coefficients in the vicinity of r_start
					z=r_start-bp(ib1)
					Va_prime(0)=Vstart
					Va_prime(1)=a1(ib1)+2d0*a2(ib1)*z+3d0*a3(ib1)*z*z
					Va_prime(2)=a2(ib1)+3d0*a3(ib1)*z
					Va_prime(3)=a3(ib1)
					if (ion/=0d0) Va_prime(1:3)=Va_prime(1:3)*ion1
				end if
			else ! tabular potential, and the initial point coincides with a breakpoint
				Vstart=V(ib1)*ion1+ion
			end if
		end if
		Y0_bak=Y0
		prec_loss=.false.
		conv=.false.
		g(0)=Y0(1)
		f(0)=Y0(2)
		term1_max=dabs(g(0))
		term2_max=dabs(f(0))
		term1_abs_prev=term1_max
		term2_abs_prev=term2_max
		term1_abs_prev2=term1_max
		term2_abs_prev2=term2_max
		fact=1d0/r_start
		if (E_/=E1) then
			g(1)=((r_start*E2+ZA*Vstart)*f(0)-k*g(0))*fact
			f(1)=(-(r_start*E1+ZA*Vstart)*g(0)+k*f(0))*fact
		else
			g(1)=(r_start*E_*f(0)-k*g(0))*fact
			f(1)=(-r_start*E_*g(0)+k*f(0))*fact
		end if
		term1=g(1)*x
		Y0(1)=Y0(1)+term1
		term1_abs=dabs(term1)
		if (term1_abs>term1_max) term1_max=term1_abs
		Y0_abs(1)=dabs(Y0(1))
		if (Y0_abs(1)<prec_loss_thr*term1_max) then
			prec_loss=.true.
		else
			term2=f(1)*x
			Y0(2)=Y0(2)+term2
			term2_abs=dabs(term2)
			if (term2_abs>term2_max) term2_max=term2_abs
			Y0_abs(2)=dabs(Y0(2))
			if (Y0_abs(2)<prec_loss_thr*term2_max) then
				prec_loss=.true.
			else
				if (x<=1d0) then
					xpow=1d200*x
					xpow_corr=1d-200
				else
					xpow=1d-200*x
					xpow_corr=1d200
				end if
				do i=1,nterms_max-1
					decrease=term1_abs<=term1_abs_prev2.and.term2_abs<=term2_abs_prev2
					if (decrease) then
						term1_max2=dmax1(term1_abs,term1_abs_prev)
						term2_max2=dmax1(term2_abs,term2_abs_prev)
						if (rel) then
							if (term1_max2/Y0_abs(1)<series_err.and.term2_max2/Y0_abs(2)<series_err) then
								conv=.true.
								exit
							end if
						else if (term1_max2<series_err.and.term2_max2<series_err) then
							conv=.true.
							exit
						end if
					end if
					term1_abs_prev2=term1_abs_prev
					term2_abs_prev2=term2_abs_prev
					term1_abs_prev=term1_abs
					term2_abs_prev=term2_abs
					if (E_/=E1) then
						Vg=0d0
						Vf=0d0
						if (R_a<=0d0.or.r_start<(1d0-1d-14)*R_a) then
							if (IV==1.and.appr==1) then
								Vg=g(i)
								Vf=f(i)
							else if (IV==2.and.V_scr_0==1.and.(appr==1.or.ib==1.and.Taylor==0.or.ibp_prev>nbp.and.expExtrap==0)) then ! analytical potential
								do m=0,i
									im=i-m
									fact=0d0
									do j=1,nexp
										fact=fact+exp_fact(j)*ds_term(j,im)
									end do
									if (im/=0.and.ion/=0d0) fact=fact*ion1
									Vg=Vg+fact*g(m)
									Vf=Vf+fact*f(m)
								end do
							else if (ib==1) then ! tabular potential, r < bp(1)
								if (expInterp==1.and.V_scr_0==1) then
									do m=0,i-1
										Vg=Vg+ds(i-m)*g(m)
										Vf=Vf+ds(i-m)*f(m)
									end do
								else ! expInterp = 0, Taylor=0
									Vg=ds(1)*g(i-1)
									Vf=ds(1)*f(i-1)
								end if
								if (ion/=0d0) then
									Vg=Vg*ion1
									Vf=Vf*ion1
								end if
								Vg=Vg+ds(0)*g(i)
								Vf=Vf+ds(0)*f(i)
								Vg=Vg*Vstart
								Vf=Vf*Vstart
							else if (ibp_prev>nbp) then ! tabular potential, r > bp(nbp), exponential extrapolation
								do m=0,i-1
									Vg=Vg+ds2(i-m)*g(m)
									Vf=Vf+ds2(i-m)*f(m)
								end do
								if (ion/=0d0) then
									Vg=Vg*ion1
									Vf=Vf*ion1
								end if
								Vg=Vg+ds2(0)*g(i)
								Vf=Vf+ds2(0)*f(i)
								Vg=Vg*Vstart
								Vf=Vf*Vstart
							else if (ib==ibp_prev.or.icycle>1) then ! the initial point does not coincide with a breakpoint
								mstart=max(i-3,0)
								do m=mstart,i
									Vg=Vg+Va_prime(i-m)*g(m)
									Vf=Vf+Va_prime(i-m)*f(m)
								end do
							else
								mstart=max(i-3,0)
								do m=mstart,i-1
									Vg=Vg+Va(i-m,ib1)*g(m)
									Vf=Vf+Va(i-m,ib1)*f(m)
								end do
								if (ion/=0d0) then
									Vg=Vg*ion1
									Vf=Vf*ion1
								end if
								Vg=Vg+Vstart*g(i)
								Vf=Vf+Vstart*f(i)
							end if
						end if
						fact=1d0/(r_start*(i+1))
						g(i+1)=(-(i+k)*g(i)+r_start*E2*f(i)+ZA*Vf+E2*f(i-1))*fact
						f(i+1)=((-i+k)*f(i)-r_start*E1*g(i)-ZA*Vg-E1*g(i-1))*fact
					else
						fact=1d0/(r_start*(i+1))
						g(i+1)=(-(i+k)*g(i)+E_*(r_start*f(i)+f(i-1)))*fact
						f(i+1)=((-i+k)*f(i)-E_*(r_start*g(i)+g(i-1)))*fact
					end if
					xpow=xpow*x
					if (dabs(g(i+1))<1d0.and.x<=1d0.or.dabs(g(i+1))>=1d0.and.x>1d0) then
						term1=g(i+1)*xpow*xpow_corr
					else
						term1=g(i+1)*xpow_corr*xpow
					end if
					Y0(1)=Y0(1)+term1
					term1_abs=dabs(term1)
					if (term1_abs>term1_max) term1_max=term1_abs
					Y0_abs(1)=dabs(Y0(1))
					if (Y0_abs(1)<prec_loss_thr*term1_max) then
						prec_loss=.true.
						exit
					end if
					if (dabs(f(i+1))<1d0.and.x<=1d0.or.dabs(f(i+1))>=1d0.and.x>1d0) then
						term2=f(i+1)*xpow*xpow_corr
					else
						term2=f(i+1)*xpow_corr*xpow
					end if
					Y0(2)=Y0(2)+term2
					term2_abs=dabs(term2)
					if (term2_abs>term2_max) term2_max=term2_abs
					Y0_abs(2)=dabs(Y0(2))
					if (Y0_abs(2)<prec_loss_thr*term2_max) then
						prec_loss=.true.
						exit
					end if
				end do
				decrease=term1_abs<=term1_abs_prev2.and.term2_abs<=term2_abs_prev2
				if (i>=nterms_max.and.decrease) then
					term1_max2=dmax1(term1_abs,term1_abs_prev)
					term2_max2=dmax1(term2_abs,term2_abs_prev)
					if (rel) then
						if (term1_max2/Y0_abs(1)<series_err.and.term2_max2/Y0_abs(2)<series_err) conv=.true.
					else if (term1_max2<series_err.and.term2_max2<series_err) then
						conv=.true.
					end if
				end if
			end if
		end if
		if ((.not.conv).or.prec_loss) then ! Retry with the step size reduced by half
			x=0.5d0*x
			Y0=Y0_bak
			ncycles=icycle+2*(ncycles-icycle)+1
			if (ncycles_max>0.and.ncycles>ncycles_max) then
				conv=.false.
				return
			end if
		else
			icycle=icycle+1
			r_start=r_end
		end if
	end do
end do
return
end

subroutine u1_u2(pr,u1t,u2t,ier) ! Calculates the exact wave function for the case of point Coulomb field (used when iExact>0).
! The wave function calculated by this subroutine is normalized in the same way as the series solution of the Dirac equation
! (iExact=0), i.e., it differs from the energy-scale normalized solution (as defined in the textbook by M.E.Rose (1961), p.194)
! by the constant factor dsqrt(pi/(2*E*p)).
implicit none

interface
FUNCTION PFQ (A,B,IP,IQ,Z,LNPFQ,IX,NSIGFIG)
INTEGER LNPFQ,IX,IP,IQ,NSIGFIG
complex*16 A,B,Z,PFQ
DIMENSION A(IP),B(IQ)
end FUNCTION PFQ
end interface

double precision pr,u1t,u2t
integer ier,nCalls
complex*16 a(1),b(1),normFact1,normFact2,ipr,ipr_F
complex*16 ui,F_log
complex*16 log_2ipr,F100_log
double precision E,E1,ZA,y,gam,pi,R_a
integer k,IV,nCalls_FUNC,NSIGFIG
COMMON/CONST00/ E,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
COMMON/COUNT/ nCalls, nCalls_FUNC
data PI/3.1415926535897932384626433832795d0/
ier=0
if (pr<=0d0) then
	u1t=0d0
	u2t=0d0
	nCalls=nCalls+1
	return
end if
ui=dcmplx(0d0,1d0)
ipr=pr*ui
log_2ipr=ui*0.5d0*pi+dlog(2d0*pr)
NSIGFIG=10
F_log=PFQ(a,b,1,1,2d0*ipr,1,0,NSIGFIG)
if (idint(1d-2*nCalls)*100==nCalls) then
	NSIGFIG=10
	F100_log=PFQ(a,b,1,1,2d0*ipr,1,100,NSIGFIG)
	if (cdabs(F100_log-F_log)>1d-6) then
		call SaveCurTime()
		print '(A)','Error in S_INTEGRALS when calculating the hypergeometric function.'
		print *
		call AdjustStartTime()
		ier=1
		return
	end if
end if
ipr_F=cdexp(dlog(pr)*gam-ipr+F_log)
u1t=DREAL(normFact1*ipr_F)
u2t=DIMAG(normFact2*ipr_F)
nCalls=nCalls+1
end

subroutine limits(lmin,lmax,nmin,nmax,Kmin,Kmax,sz,n3min,n3max,kmax1)
implicit none
integer nmin(3),nmax(3),Kmin(2),Kmax(2),sz,n3min(0:sz,0:sz),n3max(0:sz,0:sz),kmax1(0:2*sz,3)
integer lmin,lmax,i,n1,n2,j
do i=1,2
	if (Kmin(i)*Kmax(i)<=0) then
		nmin(i)=0
	else
		nmin(i)=min0(iabs(Kmin(i)),iabs(Kmax(i)))-1
	end if
	nmax(i)=max0(iabs(Kmin(i)),iabs(Kmax(i)))
end do

do n1=nmin(1),nmax(1)
	do n2=nmin(2),nmax(2)
		n3min(n1,n2)=iabs(n1-n2)
		if (n1/=n2) n3min(n1,n2)=n3min(n1,n2)-1
		n3max(n1,n2)=n1+n2
		if (n3min(n1,n2)<lmin) n3min(n1,n2)=lmin
		if (n3max(n1,n2)>lmax) n3max(n1,n2)=lmax
	end do
end do

nmin(3)=1000000000
nmax(3)=0
do n1=nmin(1),nmax(1)
	do n2=nmin(2),nmax(2)
		if (n3min(n1,n2)>n3max(n1,n2)) cycle
		if (n3min(n1,n2)<nmin(3)) nmin(3)=n3min(n1,n2)
		if (n3max(n1,n2)>nmax(3)) nmax(3)=n3max(n1,n2)
	end do
end do

do j=1,3
	do i=nmin(j),nmax(j)
		kmax1(i,j)=i
	end do
end do
return
end

subroutine I_sum(r0,p,kmax,I12,sz,lgMaxRelErr,ier)
! Integrals from r0 to infinity of the expressions
!	sin(p(1)*r) * sin(p(2)*r) * sin(p(3)*r) / r^(k+1),
!	sin(p(1)*r) * sin(p(2)*r) * cos(p(3)*r) / r^(k+1),
!	sin(p(1)*r) * cos(p(2)*r) * sin(p(3)*r) / r^(k+1),
!	sin(p(1)*r) * cos(p(2)*r) * cos(p(3)*r) / r^(k+1),
!	cos(p(1)*r) * sin(p(2)*r) * sin(p(3)*r) / r^(k+1),
!	cos(p(1)*r) * sin(p(2)*r) * cos(p(3)*r) / r^(k+1),
!	cos(p(1)*r) * cos(p(2)*r) * sin(p(3)*r) / r^(k+1),
!	cos(p(1)*r) * cos(p(2)*r) * cos(p(3)*r) / r^(k+1),
! where k = 0, 1, ..., kmax.
!
! These integrals arise when calculating the integral from r0 to infinity of the expressions
!	jn1(p(1)*r) * jn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	jn1(p(1)*r) * yn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	yn1(p(1)*r) * jn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	yn1(p(1)*r) * yn2(p(2)*r) * jn3(p(3)*r) * r^2,
! where jn1,2,3 and yn1,2 are spherical Bessel functions of orders n1>=0, n2>=0 and n3>=0 ("j" and "y" denote the Bessel functions of the first and second kinds, respectively).
! When all Bessel functions are replaced by their closed-form expressions, a linear combination of the previously-mentioned integrals is obtained.
!
! Precision level of ~3000 significant digits is used.
!
use mpmodule
implicit none
integer kmax,sz,ier,n_words,i,j,n_digits,n_digits_si_ci
double precision r0,lgMaxRelErr
type (mp_real) p(3),p_prime(4),p_coef(4),threshold
type (mp_real) I12(2,2,2,0:4*sz) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is one less than the exponent in the denominator
type (mp_real) I1(4),I2(4),I0(0:4*sz,2,4),maxRelErr,I0a(0:4*sz,2,4),relDiff,zero,quart,one,r,err,bound,si,ci
ier=0
call mpgetprecwords(n_words)
if (n_words<2) n_words=2
call mpsetprec(3000)
zero=MPREAL('0.d0')
quart=MPREAL('0.25d0')
one=MPREAL('1.d0')
threshold=MPREAL('1.d-1000')
r=MPREALD(r0)
p_prime(1)=p(1)+p(2)+p(3)
p_prime(2)=p(1)+p(2)-p(3)
p_prime(3)=p(1)-p(2)+p(3)
p_prime(4)=p(1)-p(2)-p(3)
if (p_prime(4)<=zero) then
	call SaveCurTime()
	print '(A)', 'Error in S_INTEGRALS (subroutine I_sum): p(1) <= p(2) + p(3)'
	call AdjustStartTime()
	ier=1
	return
end if
call mpgetprec(n_digits)
err=MPREAL('0.1d0')**n_digits
maxRelErr=zero
do i=1,4
	bound=p_prime(i)*r
	call SaveCurTime()
	if (i==1) then
		print '(A)','     p'' = p(1) + p(2) + p(3)'
	else if (i==2) then
		print '(A)','     p'' = p(1) + p(2) - p(3)'
	else if (i==3) then
		print '(A)','     p'' = p(1) - p(2) + p(3)'
	else
		print '(A)','     p'' = p(1) - p(2) - p(3)'
	end if
	call AdjustStartTime()
	call I_int(bound,kmax+1,I0(0,1,i),I0(0,2,i),err,maxRelErr,si,ci,n_digits_si_ci,sz,ier)
	if (ier==0)then
		call I_int2(bound,kmax+1,I0a(0,1,i),I0a(0,2,i),2,maxRelErr,si,ci,n_digits_si_ci,sz) ! calculates the I1 and I2 integrals at a different precision level
		do j=0,kmax
			if (max(abs(I0(j,1,i)),abs(I0a(j,1,i)))>threshold) then
				relDiff=abs(I0(j,1,i)/I0a(j,1,i)-one)
				if (relDiff>maxRelErr) maxRelErr=relDiff
			end if
			if (max(abs(I0(j,2,i)),abs(I0a(j,2,i)))>threshold) then
				relDiff=abs(I0(j,2,i)/I0a(j,2,i)-one)
				if (relDiff>maxRelErr) maxRelErr=relDiff
			end if
		end do
	else
		ier=0
		call I_int2(bound,kmax+1,I0(0,1,i),I0(0,2,i),3,maxRelErr,si,ci,n_digits_si_ci,sz) ! calculates the I1 and I2 integrals at two precision levels and compares them
	end if
	p_coef(i)=one
end do
lgMaxRelErr=dble(log10(maxRelErr))
do j=0,kmax
	if (j>0) then
		do i=1,4
			p_coef(i)=p_prime(i)**j
		end do
	end if
	do i=1,4
		I1(i)=p_coef(i)*I0(j,1,i)
		I2(i)=p_coef(i)*I0(j,2,i)
	end do
	I12(1,1,1,j)=quart*(-I1(1)+I1(2)+I1(3)-I1(4))
	I12(1,1,2,j)=quart*(-I2(1)-I2(2)+I2(3)+I2(4))
	I12(1,2,1,j)=quart*(-I2(1)+I2(2)-I2(3)+I2(4))
	I12(1,2,2,j)=quart*(I1(1)+I1(2)+I1(3)+I1(4))
	I12(2,1,1,j)=quart*(-I2(1)+I2(2)+I2(3)-I2(4))
	I12(2,1,2,j)=quart*(I1(1)+I1(2)-I1(3)-I1(4))
	I12(2,2,1,j)=quart*(I1(1)-I1(2)+I1(3)-I1(4))
	I12(2,2,2,j)=quart*(I2(1)+I2(2)+I2(3)+I2(4))
end do
call mpsetprecwords(n_words)
return
end

subroutine S_int(r,p_MP,nmin,nmin_MP,nmax,nmax_MP,n3min,n3min_MP,n3max,n3max_MP,kmax,kmax_MP,kmin1,kmin2,Kmin_S,Kmax_S,isAbs_K,k2_used,&
			  nterms_tot_MP,nS_integrals_MP,nUsedIndexSets_MP,iS1_lmin,iS1_lmin_MP,iS1_lmax,iS1_lmax_MP,iS2_lmin,iS2_lmin_MP,iS2_lmax,iS2_lmax_MP,&
			  pos1,pos1_MP,pos2,pos2_MP,lmin,lmin_MP,lmax,lmax_MP,&
			  lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,kmax3,kmax3_MP,S1,S2,S11_DP,S12_DP,S21_DP,S22_DP,used,nmin0,nmax0,&
			  l_interp1,l_step_incr,l_step_max,l_k2_thr,S1_S2,optimizePrec,n_words_S,n_digits,tol_test_a,maxRelErr,coef11,coef12,coef21,coef22,sz,ier)
! Integrals from r0 to infinity of the expressions
!	jn1(p(1)*r) * jn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	jn1(p(1)*r) * yn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	yn1(p(1)*r) * jn2(p(2)*r) * jn3(p(3)*r) * r^2,
!	yn1(p(1)*r) * yn2(p(2)*r) * jn3(p(3)*r) * r^2,
! where jn1,2,3 and yn1,2 are spherical Bessel functions of orders n1, n2 and n3, of the first and second kinds, respectively
! (0 <= n1,2 <= sz,  0 <= n3 <= 2*sz).
!
! Each spherical Bessel function is a linear combination of the terms (1/z)^(k+1), with alternating sine and cosine factors
! (see http://dlmf.nist.gov/10.49). Consequently, the product of three spherical Bessel functions is a linear combination of
! the terms (1/z)^(k1+k2+k3+3), with factors equal to a product of three sinusoids or cosinusoids. The latter product gives rise
! to four integrals differing by their type (sine or cosine) and the lower bound (it is (p1+/-p2+/-p3)*r0, where p1 is the
! largest of the three p's). The exact sequence of those three sinusoids or cosinusoids in each term of the final sum is defined
! by the kinds of each of the three spherical Bessel functions and by parity of the orders of each of the original terms in the
! closed-form expressions for each of the three spherical Bessel functions. The factor r*r in the integrand causes a decrease of
! the exponent of the denominator by 2.
!
! The option S1_S2=1 should be used to recalculate S1 and S2 using a different set of coef11, coef12, coef21 and coef22,
! but the same set of S11, S12, S21, S22 (specified as input). The option S1_S2=-1 should be used to calculate only
! S11, S12, S21, S22, but not the S1 and S2 integrals.
!
! The option optimizePrec=.true. should be used to attempt to reduce the precision level (i.e., the number of significant digits)
! while keeping the relative error of the final values of the analytical integrals below the tolerance defined by parameter tol_test_a
! (this option can be used only with S1_S2=0 or -1).
!
use mpmodule
use quadruple_precision
implicit none
integer imax_a,sz,lmin,lmax,lmax_MP,lmax_MP_min,lmin_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,lmax_MP_prev,nmin0(3),nmax0(3),S1_S2
double precision r
type (mp_real) p_MP(3)
integer kmin1,kmin1_0,kmin2,kmin2_0,kmax(0:2*sz,3),kmax_MP(0:2*sz,3) ! kmax is one less than the largest order in the closed-form expression for the corresponding Bessel function
type (mp_real), allocatable :: I12(:,:,:,:) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is equal to k1+k2+k3
! I12_QP and I12_DP are the mantissas (significands) of I12 at three levels of precision
type (mp_real) I12_MP
type (quad) MP_to_QP
type (quad), allocatable :: I12_QP(:,:,:,:) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is equal to k1+k2+k3
type (mp_real) ten,test_MP(80),I12_abs
integer exponent_correction
integer(2), allocatable :: I12_exp(:,:,:,:)
double precision, allocatable ::  I12_DP(:,:,:,:) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is equal to k1+k2+k3
integer(1) p1,p2,p3
integer(1) iSinCos1(0:2*sz),iSinCos2(0:2*sz),iSinCos3(0:2*sz)
integer(1) iunit11(0:2*sz),iunit12(0:2*sz),iunit13(0:2*sz),iunit21(0:2*sz),iunit22(0:2*sz),iunit23(0:2*sz)
integer nmin(3),nmax(3),n3min(0:sz,0:sz),n3max(0:sz,0:sz),Kmin_S(2),Kmax_S(2),Kmax_0(2),kmax3(-sz:sz,-sz:sz),kmax3_MP(-sz:sz,-sz:sz)
integer nmin_MP(3),nmax_MP(3),n3min_MP(0:sz,0:sz),n3max_MP(0:sz,0:sz)
type (mp_real), allocatable :: c1(:),c2(:),c3(:)
! c[1,3]_MP, c[1,3]_QP and c[1,3]_DP are the mantissas (significands) of c[1,3] at three levels of precision
type (quad), allocatable :: c1_QP(:),c2_QP(:),c3_QP(:)
double precision, allocatable :: c1_DP(:),c2_DP(:),c3_DP(:)
integer(2), allocatable :: c1_exp(:),c2_exp(:),c3_exp(:)
type (mp_real), allocatable :: p_MP_pow(:,:),exponent(:)
integer(2) maxExp_MP,maxExp,iexp
parameter(maxExp_MP=20000)
integer(2) c1_exp_,c2_exp_,factor_exp
integer next(2),i1(2),i2(2),i3(2),isign(2),l_start0(2),l_start(2),l_end(2),pos_init(2)
double precision S1(*),S2(*),S_
integer nn1,nn2,nn3,jn1,jn2,jn3,i_n1(0:sz),i_n2(0:sz),i_n3(0:2*sz)
type (mp_real), allocatable :: S11(:,:,:),S12(:,:,:),S21(:,:,:),S22(:,:,:)
type (quad), allocatable :: S11_QP(:,:,:),S12_QP(:,:,:),S21_QP(:,:,:),S22_QP(:,:,:)
double precision S11_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S12_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),&
			  S21_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S22_DP(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3))
type (mp_real) coef11(-sz:sz),coef12(-sz:sz),coef21(-sz:sz),coef22(-sz:sz),coef11_S(2),coef12_S(2),coef21_S(2),coef22_S(2)
integer n1_S(2),n2_S(2)
type (mp_real), allocatable :: Iaux1(:,:), Iaux2(:,:), Iaux3(:,:), Iaux4(:,:)
type (mp_real) S11_maxPrec,S12_maxPrec,S21_maxPrec,S22_maxPrec
integer iS1_lmin(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), iS1_lmax(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
integer iS2_lmin(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), iS2_lmax(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
integer iS1_lmin_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), iS1_lmax_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
integer iS2_lmin_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), iS2_lmax_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
integer pos1(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), pos2(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
integer pos1_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2)), pos2_MP(kmin1:Kmax_S(1),kmin2:Kmax_S(2))
logical isAbs_K(2),k2_used(-sz:sz),optimizePrec,limitsRecalculated
integer(1) used(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3))
integer l_interp1,l_step_incr,l_step_max,l_k2_thr,nUsedIndexSets_nonInterp,nS_integrals_nonInterp
integer(8) nterms,nterms_tot,nterms_tot_nonInterp,nterms_tot_MP
integer ier,i,j,k,m,n_words,n_digits,n_digits_cur,nUsedIndexSets,nUsedIndexSets_MP,nS1,nS2,nS_integrals,nS_integrals_MP,kmax_tot,n1,n2,n3,n,n_2,n_3
integer n_words_test,n_words_min,n_words_max,n_words_S,incr,isc1,isc1_,is,i_21_,i_22_,k1,k2,k3,pos,isc2,isc2_,i_12_,i_22__,k2_,isc3,k3_
integer n_words_cur,n1_max,n2_max,n3_max
type (mp_real) zero,tenth,one,S11_test,S12_test,S21_test,S22_test,c1_,c2_,factor2,factor3,factor4,factor
character(1) sgn
character(4) n_digits_string
character(10) exponent_string
type (quad), allocatable :: exponent_QP(:)
type (quad) S11_test_QP,S12_test_QP,S21_test_QP,S22_test_QP,c1_QP_,c2_QP_,factor2_QP,factor3_QP,factor4_QP,factor_QP,zero_QP
double precision, allocatable :: exponent_DP(:)
double precision S11_test_DP,S12_test_DP,S21_test_DP,S22_test_DP,c1_DP_,c2_DP_,factor2_DP,factor3_DP,factor4_DP,factor_DP,relErr,maxRelErr_all(1000),maxNumber
double precision :: tol_test_a,maxRelErr,msg_interval=1d-3,msg_next,msg_factor,timeOfCall,elapsed,elapsed_CPU,msg_time=1d1,lgMaxRelErr
data next/2,1/isign/1,-1/
ier=0
call mpgetprecwords(n_words)
if (S1_S2>0) goto 10
if (n_words<2) then
	n_words=2
	call mpsetprecwords(2)
end if
call mpgetprec(n_digits)
call mpsetprec(3000)
allocate(I12(2,2,2,0:4*sz))
allocate(I12_QP(2,2,2,0:4*sz))
allocate(I12_DP(2,2,2,0:4*sz))
allocate(I12_exp(2,2,2,0:4*sz))
allocate(Iaux1(0:4*sz,2),Iaux2(0:4*sz,2),Iaux3(0:4*sz,2),Iaux4(0:4*sz,2))
if (n_words>3) then
	allocate(c1(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2))
	allocate(c2(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2))
	allocate(c3(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2))
else
	allocate(c1(nmin(1)*(nmin(1)+1)/2:nmin(1)*(nmin(1)+1)/2))
	allocate(c2(nmin(2)*(nmin(2)+1)/2:nmin(2)*(nmin(2)+1)/2))
	allocate(c3(nmin(3)*(nmin(3)+1)/2:nmin(3)*(nmin(3)+1)/2))
end if
allocate(c1_QP(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2))
allocate(c2_QP(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2))
allocate(c3_QP(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2))
allocate(c1_DP(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2))
allocate(c2_DP(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2))
allocate(c3_DP(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2))
allocate(c1_exp(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2))
allocate(c2_exp(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2))
allocate(c3_exp(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2))
one=MPREAL('1.d0')
ten=MPREAL('1.d1')
tenth=MPREAL('0.1d0')
allocate(exponent(-maxExp_MP:maxExp_MP), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "exponent")'
	ier=2
	return
end if
exponent(0)=one
do i=1,maxExp_MP
	exponent(i)=exponent(i-1)*ten
	exponent(-i)=exponent(-i+1)*tenth
end do

maxNumber=2d0**(MAXEXPONENT(1d0)-1)
maxExp=int(dlog10(maxNumber))
allocate(exponent_DP(-maxExp-1:maxExp+1))
allocate(exponent_QP(-maxExp-1:maxExp+1))
zero_QP=quad(0d0,0d0)
exponent_DP(-maxExp-1)=0d0
exponent_QP(-maxExp-1)=zero_QP
do i=-maxExp,maxExp
	if (i<0) then
		sgn='-'
	else
		sgn='+'
	end if
	if (iabs(i)>=1000) then
		write(exponent_string,'(''1D'',A1,I4)') sgn,iabs(i)
	else if (iabs(i)>=100) then
		write(exponent_string,'(''1D'',A1,I3)') sgn,iabs(i)
	else if (iabs(i)>=10) then
		write(exponent_string,'(''1D'',A1,I2)') sgn,iabs(i)
	else
		write(exponent_string,'(''1D'',A1,I1)') sgn,iabs(i)
	end if
	read (exponent_string,*) exponent_DP(i)
	call string_quad(exponent_string,exponent_QP(i),ier)
end do
exponent_DP(maxExp+1)=maxNumber
exponent_QP(maxExp+1)=maxNumber

Kmax_0=Kmax_S
kmin1_0=kmin1
kmin2_0=kmin2
limitsRecalculated=.false.
call nUsed(sz,kmax,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_S,Kmax_S,Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
		used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
		l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
kmax_tot=nmax(1)+nmax(2)+nmax(3)
test_MP(1)=MPREAL('1.e-19500')
test_MP(2)=MPREAL('1.e-19000')
test_MP(3)=MPREAL('1.e-18500')
test_MP(4)=MPREAL('1.e-18000')
test_MP(5)=MPREAL('1.e-17500')
test_MP(6)=MPREAL('1.e-17000')
test_MP(7)=MPREAL('1.e-16500')
test_MP(8)=MPREAL('1.e-16000')
test_MP(9)=MPREAL('1.e-15500')
test_MP(10)=MPREAL('1.e-15000')
test_MP(11)=MPREAL('1.e-14500')
test_MP(12)=MPREAL('1.e-14000')
test_MP(13)=MPREAL('1.e-13500')
test_MP(14)=MPREAL('1.e-13000')
test_MP(15)=MPREAL('1.e-12500')
test_MP(16)=MPREAL('1.e-12000')
test_MP(17)=MPREAL('1.e-11500')
test_MP(18)=MPREAL('1.e-11000')
test_MP(19)=MPREAL('1.e-10500')
test_MP(20)=MPREAL('1.e-10000')
test_MP(21)=MPREAL('1.e-9500')
test_MP(22)=MPREAL('1.e-9000')
test_MP(23)=MPREAL('1.e-8500')
test_MP(24)=MPREAL('1.e-8000')
test_MP(25)=MPREAL('1.e-7500')
test_MP(26)=MPREAL('1.e-7000')
test_MP(27)=MPREAL('1.e-6500')
test_MP(28)=MPREAL('1.e-6000')
test_MP(29)=MPREAL('1.e-5500')
test_MP(30)=MPREAL('1.e-5000')
test_MP(31)=MPREAL('1.e-4500')
test_MP(32)=MPREAL('1.e-4000')
test_MP(33)=MPREAL('1.e-3500')
test_MP(34)=MPREAL('1.e-3000')
test_MP(35)=MPREAL('1.e-2500')
test_MP(36)=MPREAL('1.e-2000')
test_MP(37)=MPREAL('1.e-1500')
test_MP(38)=MPREAL('1.e-1000')
test_MP(39)=MPREAL('1.e-500')
test_MP(40)=MPREAL('1.')
test_MP(41)=MPREAL('1.e500')
test_MP(42)=MPREAL('1.e1000')
test_MP(43)=MPREAL('1.e1500')
test_MP(44)=MPREAL('1.e2000')
test_MP(45)=MPREAL('1.e2500')
test_MP(46)=MPREAL('1.e3000')
test_MP(47)=MPREAL('1.e3500')
test_MP(48)=MPREAL('1.e4000')
test_MP(49)=MPREAL('1.e4500')
test_MP(50)=MPREAL('1.e5000')
test_MP(51)=MPREAL('1.e5500')
test_MP(52)=MPREAL('1.e6000')
test_MP(53)=MPREAL('1.e6500')
test_MP(54)=MPREAL('1.e7000')
test_MP(55)=MPREAL('1.e7500')
test_MP(56)=MPREAL('1.e8000')
test_MP(57)=MPREAL('1.e8500')
test_MP(58)=MPREAL('1.e9000')
test_MP(59)=MPREAL('1.e9500')
test_MP(60)=MPREAL('1.e10000')
test_MP(61)=MPREAL('1.e10500')
test_MP(62)=MPREAL('1.e11000')
test_MP(63)=MPREAL('1.e11500')
test_MP(64)=MPREAL('1.e12000')
test_MP(65)=MPREAL('1.e12500')
test_MP(66)=MPREAL('1.e13000')
test_MP(67)=MPREAL('1.e13500')
test_MP(68)=MPREAL('1.e14000')
test_MP(69)=MPREAL('1.e14500')
test_MP(70)=MPREAL('1.e15000')
test_MP(71)=MPREAL('1.e15500')
test_MP(72)=MPREAL('1.e16000')
test_MP(73)=MPREAL('1.e16500')
test_MP(74)=MPREAL('1.e17000')
test_MP(75)=MPREAL('1.e17500')
test_MP(76)=MPREAL('1.e18000')
test_MP(77)=MPREAL('1.e18500')
test_MP(78)=MPREAL('1.e19000')
test_MP(79)=MPREAL('1.e19500')
test_MP(80)=MPREAL('1.e20000')
imax_a=max0(nmax(1),nmax(2),nmax(3))
allocate(p_MP_pow(3,imax_a+1), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "p_MP_pow")'
	ier=2
	return
end if
do j=1,3
	p_MP_pow(j,1)=one/p_MP(j)
	do k=2,imax_a+1
		p_MP_pow(j,k)=p_MP_pow(j,k-1)/p_MP(j)
	end do
end do
call SBesJY_MP_coefs(sz,nmin,nmax,.true.,   iSinCos1,iSinCos2,iSinCos3,   iunit11,iunit12,iunit13,   iunit21,iunit22,iunit23,   kmax,p_MP_pow,&
	c1,c2,c3,exponent,test_MP,   c1_exp,c2_exp,c3_exp,   n_words>3,  c1_QP,c2_QP,c3_QP,  c1_DP,c2_DP,c3_DP)
deallocate(p_MP_pow)
call SaveCurTime()
print '(A)', 'Calculating the trigonometric integrals...'
call AdjustStartTime()
call I_sum(r,p_MP,kmax_tot,I12,sz,lgMaxRelErr,ier)
call SaveCurTime()
print *
call AdjustStartTime()
if (ier/=0) then
	ier=3
	return
end if
if (lgMaxRelErr>-n_digits+1) then
	print '(''Error: the maximum relative error of the trigonometric integrals (10^('',F9.3,'')) is incompatible with the requested precision level ('',I4,'' digits).'')', lgMaxRelErr, n_digits
	stop
end if
if (optimizePrec.or.n_words<=3) then
	do j=0,kmax_tot
		do n3=1,2
			do n2=1,2
				do n1=1,2
					I12_abs=abs(I12(n1,n2,n3,j))
					do m=1,79
						if (I12_abs<=test_MP(m)) exit
					end do
					exponent_correction=(m-40)*500-250
					m=idnint(dlog10(dabs(dble(I12(n1,n2,n3,j)*exponent(-exponent_correction)))))+exponent_correction
					I12_exp(n1,n2,n3,j)=m
					I12_MP=I12(n1,n2,n3,j)*exponent(-m)
					I12_QP(n1,n2,n3,j)=MP_to_QP(I12_MP)
					I12_DP(n1,n2,n3,j)=dble(I12_MP)
				end do
			end do
		end do
	end do
end if
zero=MPREAL('0.d0')
maxRelErr=0d0
if (optimizePrec) then
	call SaveCurTime()
	print '(A)', 'Optimizing the precision level...'
	call AdjustStartTime()
	lmax_MP_min=lmax_MP
	if (lmax>lmax_MP_min) then ! Optimization of lmax_MP is required; make the initial value of lmax_MP equal to lmax
		lmax_MP=lmax
		call S_l(sz,Kmin_S,Kmax_S,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,&
				 iS1_lmin_MP,iS1_lmax_MP,pos1_MP,iS2_lmin_MP,iS2_lmax_MP,pos2_MP,nS1,nS2,nS_integrals,ier,.true.)
		if (ier/=0) stop
		lmin_MP=min(lmin_1_MP,lmin_2_MP)
		lmax_MP=max(lmax_1_MP,lmax_2_MP)
		call limits(lmin_MP,lmax_MP,nmin_MP,nmax_MP,Kmin_S,Kmax_S,sz,n3min_MP,n3max_MP,kmax_MP)
		call nUsed(sz,kmax,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_S,Kmax_S,Kmax_0,isAbs_K,k2_used,iS1_lmin_MP,iS1_lmax_MP,iS2_lmin_MP,iS2_lmax_MP,&
				used,nmin0,nmax0,kmax3_MP,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
				l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
		limitsRecalculated=.true.
	end if
5 continue
	! The maximum indices:
	n1=n1_max
	n2=n2_max
	if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
		if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
			if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
				if (.not.k2_used(-n2)) then ! not used in the expression of f[-n2]
					print '(A)', 'Error in S_INTEGRALS (subroutine S_INT): incorrect set of test integrals.'
					ier=4
					return
				end if
			end if
		end if
	end if
	if (kmax3_MP(n1,n2)<0) then
		print '(A)', 'Error in S_INTEGRALS (subroutine S_INT): incorrect set of test integrals.'
		ier=4
		return
	end if
	n3=n3_max
	n_words_test=1 ! Corresponds to double precision (12-14 significant digits)
	n_words_min=2
	! The current (and maximum) precision level:
	n_words_max=n_words
	n_words_S=n_words_max
	call mpsetprecwords(n_words_S)
	! The increment to obtain the next precision level to be tested:
	incr=n_words_min-n_words_max
	! The tolerance to determine if the two compared values are significantly different:
	maxRelErr_all=0d0
	timeOfCall=0d0
	call SetStartTime(3)
	do while(incr/=0)
		call mpgetprec(n_digits_cur)
		call GetElapsedTime(3,elapsed,elapsed_CPU)
		if (elapsed_CPU-timeOfCall>=5d0) then
			call SaveCurTime()
			print '(''     Calculating the test integrals with'',I4,''-digit precision...'')', n_digits_cur
			call AdjustStartTime()
			timeOfCall=elapsed_CPU
		end if
!		tol=tenth**(n_digits_cur+5)
		! Calculate the four integrals corresponding to the maximum indices at the current precision level
		i1(1)=iunit11(n1)
		i1(2)=iunit21(n1)
		p1=1
		isc1=iSinCos1(n1)
		isc1_=next(isc1)
		is=isign(isc1)
		i_21_=-is
		i_22_=is
		if (n_words_S>3) then ! multiple precision; do not separate the mantissas (significands) from the exponents
			S11_test=zero
			S12_test=zero
			S21_test=zero
			S22_test=zero
			n=n1*(n1+1)/2
			do k1=0,kmax(n1,1)
				c1_=i1(p1)*c1(n)
				i2(1)=iunit12(n2)
				i2(2)=iunit22(n2)
				p2=1
				isc2=iSinCos2(n2)
				isc2_=next(isc2)
				is=isign(isc2)
				i_12_=-is
				i_22__=is*i_22_
				n_2=n2*(n2+1)/2
				do k2=0,kmax(n2,2)
					k2_=k1+k2
					c2_=c1_*i2(p2)*c2(n_2)
					factor2=c2_*i_12_
					factor3=c2_*i_21_
					factor4=c2_*i_22__
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					do k3=0,kmax(n3,3)
						k3_=k2_+k3
						factor=i3(p3)*c3(n_3)
						!Integral of jn1*jn2*jn3:
						S11_test=S11_test+factor*(c2_*I12(isc1,isc2,isc3,k3_))
						!Integral of jn1*yn2*jn3:
						S12_test=S12_test+factor*(factor2*I12(isc1,isc2_,isc3,k3_))
						!Integral of yn1*jn2*jn3:
						S21_test=S21_test+factor*(factor3*I12(isc1_,isc2,isc3,k3_))
						!Integral of yn1*yn2*jn3:
						S22_test=S22_test+factor*(factor4*I12(isc1_,isc2_,isc3,k3_))
						i3(p3)=-i3(p3)
						p3=next(p3)
						isc3=next(isc3)
						n_3=n_3+1
					end do
					i2(p2)=-i2(p2)
					p2=next(p2)
					isc2=isc2_
					isc2_=next(isc2)
					i_12_=-i_12_
					i_22__=-i_22__
					n_2=n_2+1
				end do
				i1(p1)=-i1(p1)
				p1=next(p1)
				isc1=isc1_
				isc1_=next(isc1)
				i_21_=-i_21_
				i_22_=-i_22_
				n=n+1
			end do
		else if (n_words_S==3) then ! quadruple precision; separate the mantissas (significands) from the exponents
			S11_test_QP=zero_QP
			S12_test_QP=zero_QP
			S21_test_QP=zero_QP
			S22_test_QP=zero_QP
			n=n1*(n1+1)/2
			do k1=0,kmax(n1,1)
				c1_QP_=i1(p1)*c1_QP(n)
				c1_exp_=c1_exp(n)
				i2(1)=iunit12(n2)
				i2(2)=iunit22(n2)
				p2=1
				isc2=iSinCos2(n2)
				isc2_=next(isc2)
				is=isign(isc2)
				i_12_=-is
				i_22__=is*i_22_
				n_2=n2*(n2+1)/2
				do k2=0,kmax(n2,2)
					k2_=k1+k2
					c2_QP_=c1_QP_*i2(p2)*c2_QP(n_2)
					c2_exp_=c1_exp_+c2_exp(n_2)
					factor2_QP=c2_QP_*i_12_
					factor3_QP=c2_QP_*i_21_
					factor4_QP=c2_QP_*i_22__
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					do k3=0,kmax(n3,3)
						k3_=k2_+k3
						factor_QP=i3(p3)*c3_QP(n_3)
						factor_exp=c3_exp(n_3)+c2_exp_
						!Integral of jn1*jn2*jn3:
						iexp=factor_exp+I12_exp(isc1,isc2,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S11_test_QP=S11_test_QP+factor_QP*(c2_QP_*I12_QP(isc1,isc2,isc3,k3_))*exponent_QP(iexp)
						end if
						!Integral of jn1*yn2*jn3:
						iexp=factor_exp+I12_exp(isc1,isc2_,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S12_test_QP=S12_test_QP+factor_QP*(factor2_QP*I12_QP(isc1,isc2_,isc3,k3_))*exponent_QP(iexp)
						end if
						!Integral of yn1*jn2*jn3:
						iexp=factor_exp+I12_exp(isc1_,isc2,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S21_test_QP=S21_test_QP+factor_QP*(factor3_QP*I12_QP(isc1_,isc2,isc3,k3_))*exponent_QP(iexp)
						end if
						!Integral of yn1*yn2*jn3:
						iexp=factor_exp+I12_exp(isc1_,isc2_,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S22_test_QP=S22_test_QP+factor_QP*(factor4_QP*I12_QP(isc1_,isc2_,isc3,k3_))*exponent_QP(iexp)
						end if
						i3(p3)=-i3(p3)
						p3=next(p3)
						isc3=next(isc3)
						n_3=n_3+1
					end do
					i2(p2)=-i2(p2)
					p2=next(p2)
					isc2=isc2_
					isc2_=next(isc2)
					i_12_=-i_12_
					i_22__=-i_22__
					n_2=n_2+1
				end do
				i1(p1)=-i1(p1)
				p1=next(p1)
				isc1=isc1_
				isc1_=next(isc1)
				i_21_=-i_21_
				i_22_=-i_22_
				n=n+1
			end do
			call mpsetprecwords(4)
			S11_test=MPREALD(S11_test_QP%hi)+MPREALD(S11_test_QP%lo)
			S12_test=MPREALD(S12_test_QP%hi)+MPREALD(S12_test_QP%lo)
			S21_test=MPREALD(S21_test_QP%hi)+MPREALD(S21_test_QP%lo)
			S22_test=MPREALD(S22_test_QP%hi)+MPREALD(S22_test_QP%lo)
			call mpsetprecwords(3)
		else ! double precision (n_words_S <= 2); separate the mantissas (significands) from the exponents
			S11_test_DP=0d0
			S12_test_DP=0d0
			S21_test_DP=0d0
			S22_test_DP=0d0
			n=n1*(n1+1)/2
			do k1=0,kmax(n1,1)
				c1_DP_=i1(p1)*c1_DP(n)
				c1_exp_=c1_exp(n)
				i2(1)=iunit12(n2)
				i2(2)=iunit22(n2)
				p2=1
				isc2=iSinCos2(n2)
				isc2_=next(isc2)
				is=isign(isc2)
				i_12_=-is
				i_22__=is*i_22_
				n_2=n2*(n2+1)/2
				do k2=0,kmax(n2,2)
					k2_=k1+k2
					c2_DP_=c1_DP_*i2(p2)*c2_DP(n_2)
					c2_exp_=c1_exp_+c2_exp(n_2)
					factor2_DP=c2_DP_*i_12_
					factor3_DP=c2_DP_*i_21_
					factor4_DP=c2_DP_*i_22__
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					do k3=0,kmax(n3,3)
						k3_=k2_+k3
						factor_DP=i3(p3)*c3_DP(n_3)
						factor_exp=c3_exp(n_3)+c2_exp_
						!Integral of jn1*jn2*jn3:
						iexp=factor_exp+I12_exp(isc1,isc2,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S11_test_DP=S11_test_DP+factor_DP*(c2_DP_*I12_DP(isc1,isc2,isc3,k3_))*exponent_DP(iexp)
						end if
						!Integral of jn1*yn2*jn3:
						iexp=factor_exp+I12_exp(isc1,isc2_,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S12_test_DP=S12_test_DP+factor_DP*(factor2_DP*I12_DP(isc1,isc2_,isc3,k3_))*exponent_DP(iexp)
						end if
						!Integral of yn1*jn2*jn3:
						iexp=factor_exp+I12_exp(isc1_,isc2,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S21_test_DP=S21_test_DP+factor_DP*(factor3_DP*I12_DP(isc1_,isc2,isc3,k3_))*exponent_DP(iexp)
						end if
						!Integral of yn1*yn2*jn3:
						iexp=factor_exp+I12_exp(isc1_,isc2_,isc3,k3_)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							S22_test_DP=S22_test_DP+factor_DP*(factor4_DP*I12_DP(isc1_,isc2_,isc3,k3_))*exponent_DP(iexp)
						end if
						i3(p3)=-i3(p3)
						p3=next(p3)
						isc3=next(isc3)
						n_3=n_3+1
					end do
					i2(p2)=-i2(p2)
					p2=next(p2)
					isc2=isc2_
					isc2_=next(isc2)
					i_12_=-i_12_
					i_22__=-i_22__
					n_2=n_2+1
				end do
				i1(p1)=-i1(p1)
				p1=next(p1)
				isc1=isc1_
				isc1_=next(isc1)
				i_21_=-i_21_
				i_22_=-i_22_
				n=n+1
			end do
			call mpsetprecwords(4)
			S11_test=MPREALD(S11_test_DP)
			S12_test=MPREALD(S12_test_DP)
			S21_test=MPREALD(S21_test_DP)
			S22_test=MPREALD(S22_test_DP)
			call mpsetprecwords(n_words_S)
		end if
		if (n_words_S==n_words) then ! set the values corresponding to the maximum precision
			if (n_words_S<4) call mpsetprecwords(4)
			S11_maxPrec=S11_test
			S12_maxPrec=S12_test
			S21_maxPrec=S21_test
			S22_maxPrec=S22_test
			if (n_words_S<4) call mpsetprecwords(n_words_S)
		else ! Compare with the maximum precision values at the test precision level
			if (n_words_S<4) call mpsetprecwords(4)
			maxRelErr=dble(S11_test/S11_maxPrec-one)
			relErr=dble(S12_test/S12_maxPrec-one)
			if (dabs(relErr)>dabs(maxRelErr)) maxRelErr=relErr
			relErr=dble(S21_test/S21_maxPrec-one)
			if (dabs(relErr)>dabs(maxRelErr)) maxRelErr=relErr
			relErr=dble(S22_test/S22_maxPrec-one)
			if (dabs(relErr)>dabs(maxRelErr)) maxRelErr=relErr
			maxRelErr_all(n_words_S)=maxRelErr
			if (n_words_S<=2) maxRelErr_all(1:2)=maxRelErr
			if (n_words_S<4) call mpsetprecwords(n_words_S)
			if (dabs(maxRelErr)>tol_test_a) then ! increase the precision level
				n_words_min=n_words_S
				incr=(n_words_max-n_words_min)/2
			else if (n_words_S==n_words_test) then
				n_words_max=n_words_S
				exit
			else ! decrease the precision level
				n_words_max=n_words_S
				incr=-((n_words_max-n_words_min)/2)
			end if
		end if
		n_words_S=n_words_S+incr
		call mpsetprecwords(n_words_S)
		if (n_words_S==n_words) exit
	end do
	if (n_words_max==n_words.and.lmax_MP==lmax_MP_min) then
		print '(''Error in S_INTEGRALS (subroutine S_INT): the requested maximum precision is not sufficient (maximum relative error ='',1pE12.5,'').'')', maxRelErr
		ier=1
		return
	end if
	if (n_words_S<n_words_max) then
		call mpsetprecwords(n_words_max)
		n_words_S=n_words_max
	end if
	if (lmax_MP>lmax_MP_min.and.(n_words_S>2.or.n_words_max==n_words)) then
		lmax_MP_prev=lmax_MP
		lmax_MP=lmin+idnint(0.9d0*(lmax_MP-lmin))
		if (lmax_MP>lmax_MP_prev-5) lmax_MP=lmax_MP_prev-5
		if (lmax_MP<lmax_MP_min) lmax_MP=lmax_MP_min
		call SaveCurTime()
		if (n_words_max<n_words) then ! the requested maximum precision is sufficient
			n_words_cur=n_words_S+1
			call mpsetprecwords(n_words_cur)
			call mpgetprec(n_digits)
			do while(n_words_cur>n_words_S)
				n_digits=n_digits-1
				call mpsetprec(n_digits)
				call mpgetprecwords(n_words_cur)
			end do
			n_digits=n_digits+1
			call SaveCurTime()
			print '(''Precision level of'',I4,'' digits required with lmax ='',I4,'' (maximum relative error ='',1pE12.5,''). Calculating with lmax ='', I4,''...'')', n_digits, lmax_MP_prev, maxRelErr_all(n_words_S), lmax_MP
			call AdjustStartTime()
		else ! the requested maximum precision is not sufficient
			call SaveCurTime()
			print '(''The requested maximum precision is not sufficient with lmax ='',I4,'' (maximum relative error ='',1pE12.5,''). Calculating with lmax ='', I4,''...'')', lmax_MP_prev, maxRelErr, lmax_MP
			call AdjustStartTime()
		end if
		call AdjustStartTime()
		call S_l(sz,Kmin_S,Kmax_S,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,&
				 iS1_lmin_MP,iS1_lmax_MP,pos1_MP,iS2_lmin_MP,iS2_lmax_MP,pos2_MP,nS1,nS2,nS_integrals,ier,.true.)
		if (ier/=0) stop
		lmin_MP=min(lmin_1_MP,lmin_2_MP)
		lmax_MP=max(lmax_1_MP,lmax_2_MP)
		call limits(lmin_MP,lmax_MP,nmin_MP,nmax_MP,Kmin_S,Kmax_S,sz,n3min_MP,n3max_MP,kmax_MP)
		call nUsed(sz,kmax,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_S,Kmax_S,Kmax_0,isAbs_K,k2_used,iS1_lmin_MP,iS1_lmax_MP,iS2_lmin_MP,iS2_lmax_MP,&
				used,nmin0,nmax0,kmax3_MP,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
				l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
		limitsRecalculated=.true.
		goto 5
	end if
	
else
	call mpsetprecwords(n_words) ! restore the initial precision level
	n_words_S=n_words
end if
deallocate(exponent)
if (n_words_S<=2) then
	n_digits=15
else if (n_words_S==3) then
	n_digits=30
else
	n_words_cur=n_words_S+1
	call mpsetprecwords(n_words_cur)
	call mpgetprec(n_digits)
	do while(n_words_cur>n_words_S)
		n_digits=n_digits-1
		call mpsetprec(n_digits)
		call mpgetprecwords(n_words_cur)
	end do
	n_digits=n_digits+1
end if
call SaveCurTime()
if (optimizePrec) maxRelErr=maxRelErr_all(n_words_S)
if (n_words_S<=2) then
	if (optimizePrec) then
		print '(''Double precision will be used (~15 significant digits, maximum relative error ='',1pE12.5,'').'')', maxRelErr
	else
		print '(A)', 'Double precision will be used (~15 significant digits).'
	end if
else if (n_words_S==3) then
	if (optimizePrec) then
		print '(''Quadruple precision will be used (~30 significant digits, maximum relative error ='',1pE12.5,'').'')', maxRelErr
	else
		print '(A)', 'Quadruple precision will be used (~30 significant digits).'
	end if
else
	write(n_digits_string,'(I4)') n_digits
	if (optimizePrec) then
		print '(''Multiple precision will be used (~'',A,'' significant digits, maximum relative error ='',1pE12.5,'').'')', n_digits_string(index(n_digits_string,' ',.true.)+1:len_trim(n_digits_string)),maxRelErr
	else
		print '(''Multiple precision will be used (~'',A,'' significant digits).'')', n_digits_string(index(n_digits_string,' ',.true.)+1:len_trim(n_digits_string))
	end if
end if
print *
call AdjustStartTime()
if ((.not.optimizePrec).and.lmax_MP/=lmax.and.n_words_S<=2) then
	lmax_MP=lmax
	call S_l(sz,Kmin_S,Kmax_S,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax_MP,lmin_1_MP,lmax_1_MP,lmin_2_MP,lmax_2_MP,&
			 iS1_lmin_MP,iS1_lmax_MP,pos1_MP,iS2_lmin_MP,iS2_lmax_MP,pos2_MP,nS1,nS2,nS_integrals,ier,.true.)
	if (ier/=0) stop
	lmin_MP=min(lmin_1_MP,lmin_2_MP)
	lmax_MP=max(lmax_1_MP,lmax_2_MP)
	call limits(lmin_MP,lmax_MP,nmin_MP,nmax_MP,Kmin_S,Kmax_S,sz,n3min_MP,n3max_MP,kmax_MP)
	call nUsed(sz,kmax,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_S,Kmax_S,Kmax_0,isAbs_K,k2_used,iS1_lmin_MP,iS1_lmax_MP,iS2_lmin_MP,iS2_lmax_MP,&
			used,nmin0,nmax0,kmax3_MP,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
			l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
	limitsRecalculated=.true.
end if
if (n_words_S>2.and.(.not.limitsRecalculated)) then
	nterms_tot_nonInterp=nterms_tot_MP
	nS_integrals_nonInterp=nS_integrals_MP
	nUsedIndexSets_nonInterp=nUsedIndexSets_MP
end if
call SaveCurTime()
print *, 'kmax(1)    =', nmax_MP(1)
print *, 'kmax(2)    =', nmax_MP(2)
print *, 'kmax(3)    =', nmax_MP(3)
kmax_tot=nmax_MP(1)+nmax_MP(2)+nmax_MP(3)
print *, 'kmax_tot   =', kmax_tot
print *
print *, 'nterms     =', nterms_tot_nonInterp
print *
print *, 'Number of S integrals =', nS_integrals_nonInterp
print *, 'Number of integrals of r^2*(j or y)_n1*(j or y)_n2*j_n3 =', 4*nUsedIndexSets_nonInterp
print *
call AdjustStartTime()
if (n_words_S<=2) then ! double precision is sufficient
	deallocate(c1)
	deallocate(c2)
	deallocate(c3)
	call S_int_DP(nmin,nmax,nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmax_MP,kmax3_MP,k2_used,S11_DP,S12_DP,S21_DP,S22_DP,iSinCos1,iSinCos2,iSinCos3,maxExp,exponent_DP,&
		iunit11,iunit12,iunit13,iunit21,iunit22,iunit23,I12_DP,I12_exp,c1_DP,c2_DP,c3_DP,c1_exp,c2_exp,c3_exp,used,nmin0,nmax0,sz,nterms_tot_nonInterp) ! The double-precision version
	if (optimizePrec) call mpsetprecwords(n_words) ! restore the initial precision level
	if (S1_S2<0) return
	goto 10
else if (n_words_S==3) then ! quadruple precision is sufficient
	deallocate(c1)
	deallocate(c2)
	deallocate(c3)
	allocate(S11_QP(nmin_MP(1):nmax_MP(1),nmin_MP(2):nmax_MP(2),nmin_MP(3):nmax_MP(3)), stat=ier)
	if (ier/=0) then
		print '(A)', 'Memory allocation error in S_INTEGRALS (array "S11_QP")'
		ier=2
		return
	end if
	allocate(S12_QP(nmin_MP(1):nmax_MP(1),nmin_MP(2):nmax_MP(2),nmin_MP(3):nmax_MP(3)), stat=ier)
	if (ier/=0) then
		print '(A)', 'Memory allocation error in S_INTEGRALS (array "S12_QP")'
		ier=2
		return
	end if
	allocate(S21_QP(nmin_MP(1):nmax_MP(1),nmin_MP(2):nmax_MP(2),nmin_MP(3):nmax_MP(3)), stat=ier)
	if (ier/=0) then
		print '(A)', 'Memory allocation error in S_INTEGRALS (array "S21_QP")'
		ier=2
		return
	end if
	allocate(S22_QP(nmin_MP(1):nmax_MP(1),nmin_MP(2):nmax_MP(2),nmin_MP(3):nmax_MP(3)), stat=ier)
	if (ier/=0) then
		print '(A)', 'Memory allocation error in S_INTEGRALS (array "S22_QP")'
		ier=2
		return
	end if
	call S_int_QP(nmin_MP,nmax_MP,n3min_MP,n3max_MP,kmax_MP,kmax3_MP,k2_used,S11_QP,S12_QP,S21_QP,S22_QP,iSinCos1,iSinCos2,iSinCos3,maxExp,exponent_QP,&
		iunit11,iunit12,iunit13,iunit21,iunit22,iunit23,I12_QP,I12_exp,c1_QP,c2_QP,c3_QP,c1_exp,c2_exp,c3_exp,used,nmin0,nmax0,sz,nterms_tot_nonInterp) ! The quadruple-precision version
	do n1=nmin_MP(1),nmax_MP(1)
		do n2=nmin_MP(2),nmax_MP(2)
			if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
				if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
					if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
						if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
					end if
				end if
			end if
			do n3=n3min_MP(n1,n2),n3max_MP(n1,n2)
				if (used(n1,n2,n3)==0) cycle
				S11_DP(n1,n2,n3)=S11_QP(n1,n2,n3)%hi
				S12_DP(n1,n2,n3)=S12_QP(n1,n2,n3)%hi
				S21_DP(n1,n2,n3)=S21_QP(n1,n2,n3)%hi
				S22_DP(n1,n2,n3)=S22_QP(n1,n2,n3)%hi
			end do
		end do
	end do
	deallocate(S11_QP)
	deallocate(S12_QP)
	deallocate(S21_QP)
	deallocate(S22_QP)
	if (optimizePrec) call mpsetprecwords(n_words) ! restore the initial precision level
	if (S1_S2<0) return
	goto 10
end if
! else multiple precision will be used
nn1=0
nn2=0
nn3=0
i_n1=0
i_n2=0
i_n3=0
do n1=nmin_MP(1),nmax_MP(1)
	do n2=nmin_MP(2),nmax_MP(2)
		do n3=n3min_MP(n1,n2),n3max_MP(n1,n2)
			if (used(n1,n2,n3)==0) cycle
			if (i_n1(n1)==0) then
				nn1=nn1+1
				i_n1(n1)=nn1
			end if
			if (i_n2(n2)==0) then
				nn2=nn2+1
				i_n2(n2)=nn2
			end if
			if (i_n3(n3)==0) then
				nn3=nn3+1
				i_n3(n3)=nn3
			end if
		end do
	end do
end do
allocate(S11(nn1,nn2,nn3), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "S11")'
	ier=2
	return
end if
allocate(S12(nn1,nn2,nn3), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "S12")'
	ier=2
	return
end if
allocate(S21(nn1,nn2,nn3), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "S21")'
	ier=2
	return
end if
allocate(S22(nn1,nn2,nn3), stat=ier)
if (ier/=0) then
	print '(A)', 'Memory allocation error in S_INTEGRALS (array "S22")'
	ier=2
	return
end if
nterms=0
msg_next=0d0
msg_factor=1d0/dble(nterms_tot_nonInterp)
call SetStartTime(3)
timeOfCall=0d0
S11=zero
S12=zero
S21=zero
S22=zero
do n1=nmin_MP(1),nmax_MP(1)
	jn1=i_n1(n1)
	if (jn1==0) cycle
	i1(1)=iunit11(n1)
	i1(2)=iunit21(n1)
	p1=1
	isc1=iSinCos1(n1)
	isc1_=next(isc1)
	is=isign(isc1)
	i_21_=-is
	i_22_=is
	n=n1*(n1+1)/2
	do k1=0,kmax_MP(n1,1)
		c1_=i1(p1)*c1(n)
		do n2=nmin_MP(2),nmax_MP(2)
			jn2=i_n2(n2)
			if (jn2==0) cycle
			if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
				if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
					if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
						if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
					end if
				end if
			end if
			if (kmax3_MP(n1,n2)<0) cycle
			i2(1)=iunit12(n2)
			i2(2)=iunit22(n2)
			p2=1
			isc2=iSinCos2(n2)
			isc2_=next(isc2)
			is=isign(isc2)
			i_12_=-is
			i_22__=is*i_22_
			n_2=n2*(n2+1)/2
			do k2=0,kmax_MP(n2,2)
				k2_=k1+k2
				c2_=c1_*i2(p2)*c2(n_2)
				factor2=c2_*i_12_
				factor3=c2_*i_21_
				factor4=c2_*i_22__
				do k3=0,kmax3_MP(n1,n2)
					k3_=k2_+k3
					!Terms of the integral of jn1*jn2*jn3:
					Iaux1(k3,1)=c2_*I12(isc1,isc2,1,k3_)
					Iaux1(k3,2)=c2_*I12(isc1,isc2,2,k3_)
					!Terms of the integral of jn1*yn2*jn3:
					Iaux2(k3,1)=factor2*I12(isc1,isc2_,1,k3_)
					Iaux2(k3,2)=factor2*I12(isc1,isc2_,2,k3_)
					!Terms of the integral of yn1*jn2*jn3:
					Iaux3(k3,1)=factor3*I12(isc1_,isc2,1,k3_)
					Iaux3(k3,2)=factor3*I12(isc1_,isc2,2,k3_)
					!Terms of the integral of yn1*yn2*jn3:
					Iaux4(k3,1)=factor4*I12(isc1_,isc2_,1,k3_)
					Iaux4(k3,2)=factor4*I12(isc1_,isc2_,2,k3_)
				end do
				do n3=n3min_MP(n1,n2),n3max_MP(n1,n2)
					jn3=i_n3(n3)
					if (jn3==0) cycle
					if (used(n1,n2,n3)==0) cycle
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					do k3=0,kmax_MP(n3,3)
						factor=i3(p3)*c3(n_3)
						!Integral of j[n1]*j[n2]*j[n3]:
						S11(jn1,jn2,jn3)=S11(jn1,jn2,jn3)+factor*Iaux1(k3,isc3)
						!Integral of j[n1]*y[n2]*j[n3]:
						S12(jn1,jn2,jn3)=S12(jn1,jn2,jn3)+factor*Iaux2(k3,isc3)
						!Integral of y[n1]*j[n2]*j[n3]:
						S21(jn1,jn2,jn3)=S21(jn1,jn2,jn3)+factor*Iaux3(k3,isc3)
						!Integral of y[n1]*y[n2]*j[n3]:
						S22(jn1,jn2,jn3)=S22(jn1,jn2,jn3)+factor*Iaux4(k3,isc3)
						i3(p3)=-i3(p3)
						nterms=nterms+1
						if (msg_factor*nterms>msg_next) then
							msg_next=msg_next+msg_interval
							call GetElapsedTime(3,elapsed,elapsed_CPU)
							if (elapsed_CPU-timeOfCall>=msg_time) then
								call SaveCurTime()
								print '(F10.1,'' s:'',F6.1,''% of terms calculated.'')', elapsed, msg_factor*nterms*1d2
								call AdjustStartTime()
								timeOfCall=elapsed_CPU
							end if
						end if
						p3=next(p3)
						isc3=next(isc3)
						n_3=n_3+1
					end do
				end do
				i2(p2)=-i2(p2)
				p2=next(p2)
				isc2=isc2_
				isc2_=next(isc2)
				i_12_=-i_12_
				i_22__=-i_22__
				n_2=n_2+1
			end do
		end do
		i1(p1)=-i1(p1)
		p1=next(p1)
		isc1=isc1_
		isc1_=next(isc1)
		i_21_=-i_21_
		i_22_=-i_22_
		n=n+1
	end do
end do
deallocate(c1)
deallocate(c2)
deallocate(c3)
call SaveCurTime()
if (timeOfCall>0d0) print *
call AdjustStartTime()
do n1=nmin_MP(1),nmax_MP(1)
	jn1=i_n1(n1)
	if (jn1==0) cycle
	do n2=nmin_MP(2),nmax_MP(2)
		jn2=i_n2(n2)
		if (jn2==0) cycle
		if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
			if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
				if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
					if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
				end if
			end if
		end if
		do n3=n3min_MP(n1,n2),n3max_MP(n1,n2)
			jn3=i_n3(n3)
			if (jn3==0) cycle
			S11_DP(n1,n2,n3)=dble(S11(jn1,jn2,jn3))
			S12_DP(n1,n2,n3)=dble(S12(jn1,jn2,jn3))
			S21_DP(n1,n2,n3)=dble(S21(jn1,jn2,jn3))
			S22_DP(n1,n2,n3)=dble(S22(jn1,jn2,jn3))
		end do
	end do
end do
deallocate(S11)
deallocate(S12)
deallocate(S21)
deallocate(S22)
if (optimizePrec) call mpsetprecwords(n_words) ! restore the initial precision level
if (S1_S2<0) return
10 continue
if (n_words<4) call mpsetprecwords(4)
do k1=kmin1,Kmax_S(1)
	if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin_S(1)) cycle
	if (k1>0) then
		n1_S(1)=k1 ! Subscript of the spherical Bessel functions in g[k1] in S1
		n1_S(2)=k1-1 ! Subscript of the spherical Bessel functions in f[k1] in S2
		coef11_S(1)=coef11(k1)
		coef12_S(1)=coef12(k1)
		coef11_S(2)=coef11(k1)
		coef12_S(2)=coef12(k1)
	else
		n1_S(1)=-k1-1 ! Subscript of the spherical Bessel functions in g[k1] in S1
		n1_S(2)=-k1 ! Subscript of the spherical Bessel functions in f[k1] in S2
		if (mod(k1,2)/=0) then
			coef11_S(1)=-coef12(k1)
			coef12_S(1)=coef11(k1)
			coef11_S(2)=coef12(k1)
			coef12_S(2)=-coef11(k1)
		else
			coef11_S(1)=coef12(k1)
			coef12_S(1)=-coef11(k1)
			coef11_S(2)=-coef12(k1)
			coef12_S(2)=coef11(k1)
		end if
	end if
	do k2=kmin2,Kmax_S(2)
		if (.not.k2_used(k2)) cycle
		if (lmax_MP==lmax) then
			l_start(1)=iS1_lmin(k1,k2)
			l_end(1)=iS1_lmax(k1,k2)
			l_start(2)=iS2_lmin(k1,k2)
			l_end(2)=iS2_lmax(k1,k2)
		else
			l_start(1)=iS1_lmin_MP(k1,k2)
			l_end(1)=iS1_lmax_MP(k1,k2)
			l_start(2)=iS2_lmin_MP(k1,k2)
			l_end(2)=iS2_lmax_MP(k1,k2)
		end if
		if (l_start(1)>l_end(1).and.l_start(2)>l_end(2)) cycle
		l_start0(1)=iS1_lmin(k1,k2)
		l_start0(2)=iS2_lmin(k1,k2)
		pos_init(1)=pos1(k1,k2)
		pos_init(2)=pos2(k1,k2)
		if (k2>0) then
			n2_S(2)=k2 ! Subscript of the spherical Bessel functions in g[k2] in S2
			n2_S(1)=k2-1 ! Subscript of the spherical Bessel functions in f[k2] in S1
			coef21_S(2)=coef21(k2)
			coef22_S(2)=coef22(k2)
			coef21_S(1)=coef21(k2)
			coef22_S(1)=coef22(k2)
		else
			n2_S(2)=-k2-1 ! Subscript of the spherical Bessel functions in g[k2] in S2
			n2_S(1)=-k2 ! Subscript of the spherical Bessel functions in f[k2] in S1
			if (mod(k2,2)/=0) then
				coef21_S(2)=-coef22(k2)
				coef22_S(2)=coef21(k2)
				coef21_S(1)=coef22(k2)
				coef22_S(1)=-coef21(k2)
			else
				coef21_S(2)=coef22(k2)
				coef22_S(2)=-coef21(k2)
				coef21_S(1)=-coef22(k2)
				coef22_S(1)=coef21(k2)
			end if
		end if
		do m=1,2
			n1=n1_S(m)
			n2=n2_S(m)
			pos=pos_init(m)+(l_start(m)-l_start0(m))/2
			do n3=l_start(m),l_end(m),2
				S_=dble(coef11_S(m)*(coef21_S(m)*MPREALD(S11_DP(n1,n2,n3))-coef22_S(m)*MPREALD(S12_DP(n1,n2,n3)))-&
				   coef12_S(m)*(coef21_S(m)*MPREALD(S21_DP(n1,n2,n3))-coef22_S(m)*MPREALD(S22_DP(n1,n2,n3))))
				if (m==1) then
					S1(pos)=S_
				else
					S2(pos)=S_
				end if
				pos=pos+1
			end do
		end do
	end do
end do
if (n_words<4) call mpsetprecwords(n_words)
return
end

subroutine S_int_DP(nmin0,nmax0,nmin,nmax,n3min,n3max,kmax,kmax3,k2_used,S11,S12,S21,S22,iSinCos1,iSinCos2,iSinCos3,maxExp,exponent,&
	iunit11,iunit12,iunit13,iunit21,iunit22,iunit23,I12,I12_exp,c1,c2,c3,c1_exp,c2_exp,c3_exp,used,nmin1,nmax1,sz,nterms_tot) ! Calculates the integrals using double precision
! Calculates the integrals of products of three spherical Bessel functions and r^2 using double precision.
implicit none
integer sz
integer kmax(0:2*sz,3) ! kmax is one less than the largest order in the closed-form expression for the corresponding Bessel function
double precision I12(2,2,2,0:4*sz) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is equal to k1+k2+k3
integer(2) I12_exp(2,2,2,0:4*sz)
integer(1) p1,p2,p3, iSinCos1(0:2*sz),iSinCos2(0:2*sz),iSinCos3(0:2*sz)
integer(1) iunit11(0:2*sz),iunit12(0:2*sz),iunit13(0:2*sz),iunit21(0:2*sz),iunit22(0:2*sz),iunit23(0:2*sz)
integer nmin0(3),nmax0(3),nmin(3),nmax(3),n3min(0:sz,0:sz),n3max(0:sz,0:sz),kmax3(-sz:sz,-sz:sz),nmin1(3),nmax1(3)
double precision c1(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
integer(2) c1_exp(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2_exp(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3_exp(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
integer(2) c1_exp_,c2_exp_,factor_exp,maxExp,iexp
integer next(2),i1(2),i2(2),i3(2),isign(2)
double precision S11(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)),S12(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)),&
			  S21(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)),S22(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)),S11_,S12_,S21_,S22_
double precision Iaux(0:8*(nmax(3)+1)-1)
integer(2) Iaux_exp(0:8*(nmax(3)+1)-1)
integer(1) used(nmin1(1):nmax1(1),nmin1(2):nmax1(2),nmin1(3):nmax1(3))
logical k2_used(-sz:sz)
integer n1,k1,n2,k2,n3,k3,  n,n_2,n_3, isc1,isc1_,is,i_21_,i_22_,  isc2,isc2_,i_12_,i_22__,  k2_,k3_,isc3,  pos_aux,pos_aux_max,pos_aux_max_3
double precision c1_,c2_,factor,factor2,factor3,factor4,term
double precision exponent(-maxExp-1:maxExp+1)
integer(8) nterms,nterms_tot
double precision :: msg_interval=1d-3,msg_next,msg_factor,timeOfCall,elapsed,elapsed_CPU,msg_time=1d1
data next/2,1/isign/1,-1/
nterms=0
msg_next=0d0
msg_factor=1d0/dble(nterms_tot)
call SetStartTime(3)
timeOfCall=0d0
pos_aux_max=8*(nmax(3)+1)-1
pos_aux_max_3=pos_aux_max-3
do n1=nmin(1),nmax(1)
	do n2=nmin(2),nmax(2)
		do n3=n3min(n1,n2),n3max(n1,n2)
			S11(n1,n2,n3)=0d0
			S12(n1,n2,n3)=0d0
			S21(n1,n2,n3)=0d0
			S22(n1,n2,n3)=0d0
		end do
	end do
end do
do n1=nmin(1),nmax(1)
	i1(1)=iunit11(n1)
	i1(2)=iunit21(n1)
	p1=1
	isc1=iSinCos1(n1)
	isc1_=next(isc1)
	is=isign(isc1)
	i_21_=-is
	i_22_=is
	n=n1*(n1+1)/2
	do k1=0,kmax(n1,1)
		c1_=i1(p1)*c1(n)
		c1_exp_=c1_exp(n)
		do n2=nmin(2),nmax(2)
			if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
				if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
					if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
						if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
					end if
				end if
			end if
			if (kmax3(n1,n2)<0) cycle
			i2(1)=iunit12(n2)
			i2(2)=iunit22(n2)
			p2=1
			isc2=iSinCos2(n2)
			isc2_=next(isc2)
			is=isign(isc2)
			i_12_=-is
			i_22__=is*i_22_
			n_2=n2*(n2+1)/2
			do k2=0,kmax(n2,2)
				k2_=k1+k2
				c2_=c1_*i2(p2)*c2(n_2)
				c2_exp_=c1_exp_+c2_exp(n_2)
				factor2=c2_*i_12_
				factor3=c2_*i_21_
				factor4=c2_*i_22__
				pos_aux=0
				if (kmax3(n1,n2)>nmax(3)) then
					print *
					print '(A)', 'Error in S_INTEGRALS (subroutine S_INT_DP): index of array "Iaux" is too large.'
					stop
				end if
				do k3=0,kmax3(n1,n2)
					k3_=k2_+k3
					!Terms of the integral of jn1*jn2*jn3:
					Iaux(pos_aux)=c2_*I12(isc1,isc2,1,k3_)
					!Terms of the integral of jn1*yn2*jn3:
					Iaux(pos_aux+1)=factor2*I12(isc1,isc2_,1,k3_)
					!Terms of the integral of yn1*jn2*jn3:
					Iaux(pos_aux+2)=factor3*I12(isc1_,isc2,1,k3_)
					!Terms of the integral of yn1*yn2*jn3:
					Iaux(pos_aux+3)=factor4*I12(isc1_,isc2_,1,k3_)

					Iaux(pos_aux+4)=c2_*I12(isc1,isc2,2,k3_)
					Iaux(pos_aux+5)=factor2*I12(isc1,isc2_,2,k3_)
					Iaux(pos_aux+6)=factor3*I12(isc1_,isc2,2,k3_)
					Iaux(pos_aux+7)=factor4*I12(isc1_,isc2_,2,k3_)

					!Exponents of the terms of the integral of jn1*jn2*jn3:
					Iaux_exp(pos_aux)=c2_exp_+I12_exp(isc1,isc2,1,k3_)
					!Exponents of the terms of the integral of jn1*yn2*jn3:
					Iaux_exp(pos_aux+1)=c2_exp_+I12_exp(isc1,isc2_,1,k3_)
					!Exponents of the terms of the integral of yn1*jn2*jn3:
					Iaux_exp(pos_aux+2)=c2_exp_+I12_exp(isc1_,isc2,1,k3_)
					!Exponents of the terms of the integral of yn1*yn2*jn3:
					Iaux_exp(pos_aux+3)=c2_exp_+I12_exp(isc1_,isc2_,1,k3_)

					Iaux_exp(pos_aux+4)=c2_exp_+I12_exp(isc1,isc2,2,k3_)
					Iaux_exp(pos_aux+5)=c2_exp_+I12_exp(isc1,isc2_,2,k3_)
					Iaux_exp(pos_aux+6)=c2_exp_+I12_exp(isc1_,isc2,2,k3_)
					Iaux_exp(pos_aux+7)=c2_exp_+I12_exp(isc1_,isc2_,2,k3_)

					pos_aux=pos_aux+8
				end do
				do n3=n3min(n1,n2),n3max(n1,n2)
					if (used(n1,n2,n3)==0) cycle
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					S11_=S11(n1,n2,n3)
					S12_=S12(n1,n2,n3)
					S21_=S21(n1,n2,n3)
					S22_=S22(n1,n2,n3)
					pos_aux=(isc3-1)*4
					do k3=0,kmax(n3,3)
						if (pos_aux>pos_aux_max_3) then
							print *
							print '(A)', 'Error in S_INTEGRALS (subroutine S_INT_DP): index of array "Iaux" is too large.'
							stop
						end if
						factor=i3(p3)*c3(n_3)
						factor_exp=c3_exp(n_3)
						!Integral of jn1*jn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term)>1d-19*dabs(S11_)) S11_=S11_+term
						end if
						pos_aux=pos_aux+1
						!Integral of jn1*yn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term)>1d-19*dabs(S12_)) S12_=S12_+term
						end if
						pos_aux=pos_aux+1
						!Integral of yn1*jn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term)>1d-19*dabs(S21_)) S21_=S21_+term
						end if
						pos_aux=pos_aux+1
						!Integral of yn1*yn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term)>1d-19*dabs(S22_)) S22_=S22_+term
						end if
						nterms=nterms+1
						if (msg_factor*nterms>msg_next) then
							msg_next=msg_next+msg_interval
							call GetElapsedTime(3,elapsed,elapsed_CPU)
							if (elapsed_CPU-timeOfCall>=msg_time) then
								call SaveCurTime()
								print '(F10.1,'' s:'',F6.1,''% of terms calculated.'')', elapsed, msg_factor*nterms*1d2
								call AdjustStartTime()
								timeOfCall=elapsed_CPU
							end if
						end if
						i3(p3)=-i3(p3)
						p3=next(p3)
						pos_aux=pos_aux+5+(next(isc3)-isc3)*4
						isc3=next(isc3)
						n_3=n_3+1
					end do
					S11(n1,n2,n3)=S11_
					S12(n1,n2,n3)=S12_
					S21(n1,n2,n3)=S21_
					S22(n1,n2,n3)=S22_
				end do
				i2(p2)=-i2(p2)
				p2=next(p2)
				isc2=isc2_
				isc2_=next(isc2)
				i_12_=-i_12_
				i_22__=-i_22__
				n_2=n_2+1
			end do
		end do
		i1(p1)=-i1(p1)
		p1=next(p1)
		isc1=isc1_
		isc1_=next(isc1)
		i_21_=-i_21_
		i_22_=-i_22_
		n=n+1
	end do
end do
call SaveCurTime()
if (timeOfCall>0d0) print *
call AdjustStartTime()
return
end

subroutine S_int_QP(nmin,nmax,n3min,n3max,kmax,kmax3,k2_used,S11,S12,S21,S22,iSinCos1,iSinCos2,iSinCos3,maxExp,exponent,&
	iunit11,iunit12,iunit13,iunit21,iunit22,iunit23,I12,I12_exp,c1,c2,c3,c1_exp,c2_exp,c3_exp,used,nmin1,nmax1,sz,nterms_tot) ! Calculates the integrals using quadruple precision
! Calculates the integrals of products of three spherical Bessel functions and r^2 using quadruple precision.
use quadruple_precision
implicit none
integer sz
integer kmax(0:2*sz,3) ! kmax is one less than the largest order in the closed-form expression for the corresponding Bessel function
type (quad) I12(2,2,2,0:4*sz) ! first three indices indicate the type of the corresponding factor (1 for sine, 2 for cosine), the last index is equal to k1+k2+k3
integer(2) I12_exp(2,2,2,0:4*sz)
integer(1) p1,p2,p3, iSinCos1(0:2*sz),iSinCos2(0:2*sz),iSinCos3(0:2*sz)
integer(1) iunit11(0:2*sz),iunit12(0:2*sz),iunit13(0:2*sz),iunit21(0:2*sz),iunit22(0:2*sz),iunit23(0:2*sz)
integer nmin(3),nmax(3),n3min(0:sz,0:sz),n3max(0:sz,0:sz),kmax3(-sz:sz,-sz:sz),nmin1(3),nmax1(3)
type (quad) c1(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
integer(2) c1_exp(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2_exp(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3_exp(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
integer(2) c1_exp_,c2_exp_,factor_exp,maxExp,iexp
integer next(2),i1(2),i2(2),i3(2),isign(2)
type (quad) S11(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S12(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),&
		  S21(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S22(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S11_,S12_,S21_,S22_
type (quad) Iaux(0:8*(nmax(3)+1)-1)
integer(2) Iaux_exp(0:8*(nmax(3)+1)-1)
integer(1) used(nmin1(1):nmax1(1),nmin1(2):nmax1(2),nmin1(3):nmax1(3))
logical k2_used(-sz:sz)
integer n1,k1,n2,k2,n3,k3,  n,n_2,n_3,  isc1,isc1_,is,i_21_,i_22_,  isc2,isc2_,i_12_,i_22__,  k2_,k3_,isc3,  pos_aux,pos_aux_max,pos_aux_max_3
type (quad) c1_,c2_,factor,factor2,factor3,factor4,term
type (quad) zero,exponent(-maxExp-1:maxExp+1)
integer(8) nterms,nterms_tot
double precision :: msg_interval=1d-3,msg_next,msg_factor,timeOfCall,elapsed,elapsed_CPU,msg_time=1d1
data next/2,1/isign/1,-1/
zero=quad(0d0,0d0)
nterms=0
msg_next=0d0
msg_factor=1d0/dble(nterms_tot)
call SetStartTime(3)
timeOfCall=0d0
pos_aux_max=8*(nmax(3)+1)-1
pos_aux_max_3=pos_aux_max-3
do n1=nmin(1),nmax(1)
	do n2=nmin(2),nmax(2)
		do n3=n3min(n1,n2),n3max(n1,n2)
			S11(n1,n2,n3)=zero
			S12(n1,n2,n3)=zero
			S21(n1,n2,n3)=zero
			S22(n1,n2,n3)=zero
		end do
	end do
end do
do n1=nmin(1),nmax(1)
	i1(1)=iunit11(n1)
	i1(2)=iunit21(n1)
	p1=1
	isc1=iSinCos1(n1)
	isc1_=next(isc1)
	is=isign(isc1)
	i_21_=-is
	i_22_=is
	n=n1*(n1+1)/2
	do k1=0,kmax(n1,1)
		c1_=i1(p1)*c1(n)
		c1_exp_=c1_exp(n)
		do n2=nmin(2),nmax(2)
			if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
				if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
					if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
						if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
					end if
				end if
			end if
			if (kmax3(n1,n2)<0) cycle
			i2(1)=iunit12(n2)
			i2(2)=iunit22(n2)
			p2=1
			isc2=iSinCos2(n2)
			isc2_=next(isc2)
			is=isign(isc2)
			i_12_=-is
			i_22__=is*i_22_
			n_2=n2*(n2+1)/2
			do k2=0,kmax(n2,2)
				k2_=k1+k2
				c2_=c1_*i2(p2)*c2(n_2)
				c2_exp_=c1_exp_+c2_exp(n_2)
				factor2=c2_*i_12_
				factor3=c2_*i_21_
				factor4=c2_*i_22__
				pos_aux=0
				if (kmax3(n1,n2)>nmax(3)) then
					print *
					print '(A)', 'Error in S_INTEGRALS (subroutine S_INT_QP): index of array "Iaux" is too large.'
					stop
				end if
				do k3=0,kmax3(n1,n2)
					k3_=k2_+k3
					!Terms of the integral of jn1*jn2*jn3:
					Iaux(pos_aux)=c2_*I12(isc1,isc2,1,k3_)
					!Terms of the integral of jn1*yn2*jn3:
					Iaux(pos_aux+1)=factor2*I12(isc1,isc2_,1,k3_)
					!Terms of the integral of yn1*jn2*jn3:
					Iaux(pos_aux+2)=factor3*I12(isc1_,isc2,1,k3_)
					!Terms of the integral of yn1*yn2*jn3:
					Iaux(pos_aux+3)=factor4*I12(isc1_,isc2_,1,k3_)

					Iaux(pos_aux+4)=c2_*I12(isc1,isc2,2,k3_)
					Iaux(pos_aux+5)=factor2*I12(isc1,isc2_,2,k3_)
					Iaux(pos_aux+6)=factor3*I12(isc1_,isc2,2,k3_)
					Iaux(pos_aux+7)=factor4*I12(isc1_,isc2_,2,k3_)

					!Exponents of the terms of the integral of jn1*jn2*jn3:
					Iaux_exp(pos_aux)=c2_exp_+I12_exp(isc1,isc2,1,k3_)
					!Exponents of the terms of the integral of jn1*yn2*jn3:
					Iaux_exp(pos_aux+1)=c2_exp_+I12_exp(isc1,isc2_,1,k3_)
					!Exponents of the terms of the integral of yn1*jn2*jn3:
					Iaux_exp(pos_aux+2)=c2_exp_+I12_exp(isc1_,isc2,1,k3_)
					!Exponents of the terms of the integral of yn1*yn2*jn3:
					Iaux_exp(pos_aux+3)=c2_exp_+I12_exp(isc1_,isc2_,1,k3_)

					Iaux_exp(pos_aux+4)=c2_exp_+I12_exp(isc1,isc2,2,k3_)
					Iaux_exp(pos_aux+5)=c2_exp_+I12_exp(isc1,isc2_,2,k3_)
					Iaux_exp(pos_aux+6)=c2_exp_+I12_exp(isc1_,isc2,2,k3_)
					Iaux_exp(pos_aux+7)=c2_exp_+I12_exp(isc1_,isc2_,2,k3_)

					pos_aux=pos_aux+8
				end do
				do n3=n3min(n1,n2),n3max(n1,n2)
					if (used(n1,n2,n3)==0) cycle
					i3(1)=iunit13(n3)
					i3(2)=iunit23(n3)
					p3=1
					isc3=iSinCos3(n3)
					n_3=n3*(n3+1)/2
					S11_=S11(n1,n2,n3)
					S12_=S12(n1,n2,n3)
					S21_=S21(n1,n2,n3)
					S22_=S22(n1,n2,n3)
					pos_aux=(isc3-1)*4
					do k3=0,kmax(n3,3)
						if (pos_aux>pos_aux_max_3) then
							print *
							print '(A)', 'Error in S_INTEGRALS (subroutine S_INT_QP): index of array "Iaux" is too large.'
							stop
						end if
						factor=i3(p3)*c3(n_3)
						factor_exp=c3_exp(n_3)
						!Integral of jn1*jn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term%hi)>1d-38*dabs(S11_%hi)) S11_=S11_+term
						end if
						pos_aux=pos_aux+1
						!Integral of jn1*yn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term%hi)>1d-38*dabs(S12_%hi)) S12_=S12_+term
						end if
						pos_aux=pos_aux+1
						!Integral of yn1*jn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term%hi)>1d-38*dabs(S21_%hi)) S21_=S21_+term
						end if
						pos_aux=pos_aux+1
						!Integral of yn1*yn2*jn3:
						iexp=factor_exp+Iaux_exp(pos_aux)
						if (iexp>=-maxExp) then
							if (iexp>maxExp) iexp=maxExp+1
							term=factor*Iaux(pos_aux)*exponent(iexp)
							if (dabs(term%hi)>1d-38*dabs(S22_%hi)) S22_=S22_+term
						end if
						nterms=nterms+1
						if (msg_factor*nterms>msg_next) then
							msg_next=msg_next+msg_interval
							call GetElapsedTime(3,elapsed,elapsed_CPU)
							if (elapsed_CPU-timeOfCall>=msg_time) then
								call SaveCurTime()
								print '(F10.1,'' s:'',F6.1,''% of terms calculated.'')', elapsed, msg_factor*nterms*1d2
								call AdjustStartTime()
								timeOfCall=elapsed_CPU
							end if
						end if
						i3(p3)=-i3(p3)
						p3=next(p3)
						pos_aux=pos_aux+5+(next(isc3)-isc3)*4
						isc3=next(isc3)
						n_3=n_3+1
					end do
					S11(n1,n2,n3)=S11_
					S12(n1,n2,n3)=S12_
					S21(n1,n2,n3)=S21_
					S22(n1,n2,n3)=S22_
				end do
				i2(p2)=-i2(p2)
				p2=next(p2)
				isc2=isc2_
				isc2_=next(isc2)
				i_12_=-i_12_
				i_22__=-i_22__
				n_2=n_2+1
			end do
		end do
		i1(p1)=-i1(p1)
		p1=next(p1)
		isc1=isc1_
		isc1_=next(isc1)
		i_21_=-i_21_
		i_22_=-i_22_
		n=n+1
	end do
end do
call SaveCurTime()
if (timeOfCall>0d0) print *
call AdjustStartTime()
return
end

subroutine nUsed(sz,kmax,nmin,nmax,n3min,n3max,kmin1,kmin1_0,kmin2,kmin2_0,Kmin_S,Kmax_S,Kmax_0,isAbs_K,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
			  used,nmin0,nmax0,kmax3,n1_max,n2_max,n3_max,nterms_tot,nUsedIndexSets,nS_integrals,&
			  l_interp1,l_step_incr,l_step_max,l_k2_thr,nterms_tot_nonInterp,nUsedIndexSets_nonInterp,nS_integrals_nonInterp)
! Determines the triplets of orders of the three spherical Bessel functions used in the integrand of all the S integrals.
implicit none
integer sz,kmin1,kmin1_0,kmin2,kmin2_0,n1_max,n2_max,n3_max,n123_max,nterms
integer l_interp1,l_step_incr,l_step_max,l_k2_thr,nUsedIndexSets,nUsedIndexSets_nonInterp,&
	nS_integrals,nS_integrals_nonInterp,k1,k2,m,n1,n2,n3,n123,nbp,laa(sz+1),la
integer kmax(0:2*sz,3) ! kmax is one less than the largest order in the closed-form expression for the corresponding Bessel function
integer nmin(3),nmax(3),n3min(0:sz,0:sz),n3max(0:sz,0:sz),Kmin_S(2),Kmax_S(2),Kmax_0(2),kmax3(-sz:sz,-sz:sz),nmin0(3),nmax0(3)
integer iS1_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)), iS1_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer iS2_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)), iS2_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer n1_S(2),n2_S(2),l_start(2),l_end(2)
logical isAbs_K(2),k2_used(-sz:sz),is_bp(0:sz)
integer(1), allocatable :: used0(:,:,:)
integer(1) used(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3))
integer(8) nterms_tot,nterms_tot_nonInterp
allocate(used0(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3)))
nterms_tot=0 ! the total number of the threefold products of the "c" coefficients in all integrals computed
! (each such product appears in four types of products of spherical Bessel functions: j*j*j, j*y*j, y*j*j, y*y*j)
nUsedIndexSets=0
nS_integrals=0
nterms_tot_nonInterp=0
nUsedIndexSets_nonInterp=0
nS_integrals_nonInterp=0
n1_max=0
n2_max=0
n3_max=-1
n123_max=0
used0=0
used=0
kmax3=-1
do k1=kmin1,Kmax_S(1)
	if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin_S(1)) cycle
	if (k1>0) then
		n1_S(1)=k1 ! Subscript of the spherical Bessel functions in g[k1] in S1
		n1_S(2)=k1-1 ! Subscript of the spherical Bessel functions in f[k1] in S2
	else
		n1_S(1)=-k1-1 ! Subscript of the spherical Bessel functions in g[k1] in S1
		n1_S(2)=-k1 ! Subscript of the spherical Bessel functions in f[k1] in S2
	end if
	do k2=kmin2,Kmax_S(2)
		if (.not.k2_used(k2)) cycle
		l_start(1)=iS1_lmin(k1,k2)
		l_end(1)=iS1_lmax(k1,k2)
		l_start(2)=iS2_lmin(k1,k2)
		l_end(2)=iS2_lmax(k1,k2)
		if (k2>0) then
			n2_S(2)=k2 ! Subscript of the spherical Bessel functions in g[k2] in S2
			n2_S(1)=k2-1 ! Subscript of the spherical Bessel functions in f[k2] in S1
		else
			n2_S(2)=-k2-1 ! Subscript of the spherical Bessel functions in g[k2] in S2
			n2_S(1)=-k2 ! Subscript of the spherical Bessel functions in f[k2] in S1
		end if
		do m=1,2
			if (l_start(m)>l_end(m)) cycle
			call DefineBreakpoints(sz,l_start(m),l_end(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp,laa,is_bp)
			n1=n1_S(m)
			n2=n2_S(m)
			la=0
			do n3=l_start(m),l_end(m),2
				nterms=0
				if (used0(n1,n2,n3)==0) then
					used0(n1,n2,n3)=1
					n123=n1+n2+n3
					if (n123>n123_max) then
						n1_max=n1
						n2_max=n2
						n3_max=n3
						n123_max=n123
					end if
					nUsedIndexSets=nUsedIndexSets+1
					nterms=(kmax(n1,1)+1)*(kmax(n2,2)+1)*(kmax(n3,3)+1)
					nterms_tot=nterms_tot+nterms
					if (kmax(n3,3)>kmax3(n1,n2)) kmax3(n1,n2)=kmax(n3,3)
				end if
				if (is_bp(la).and.used(n1,n2,n3)==0) then
					used(n1,n2,n3)=1
					nUsedIndexSets_nonInterp=nUsedIndexSets_nonInterp+1
					if (nterms==0) nterms=(kmax(n1,1)+1)*(kmax(n2,2)+1)*(kmax(n3,3)+1)
					nterms_tot_nonInterp=nterms_tot_nonInterp+nterms
				end if
				la=la+1
			end do
			nS_integrals=nS_integrals+la
			nS_integrals_nonInterp=nS_integrals_nonInterp+nbp
		end do
	end do
end do
return
end

subroutine I_int(x,n,I1,I2,err,maxRelErr,si,ci,n_digits_si_ci,sz,ier)
! Calculates arrays I1 and I2 of integrals of sin(t)/t^i and cos(t)/t^i, respectively,
! for i = 1, 2, ..., n from x to infinity, using the closed-form expressions, at the precision level of ~3000 digits.
! The variables with names starting with "err2_" are squared absolute errors, and "err_" are relative errors (not squared).
! The errors of function values are calculated taking into account both the uncertainties of function arguments and the rounding
!     errors caused by the arithmetic operations performed when calculating the function value.
use mpmodule
implicit none
integer n,sz,k
type (mp_real) x,I1(4*sz+1),I2(4*sz+1),err,maxRelErr,maxRelErr_bak,sum(2),lastTerm(2),si,ci,fsin,fcos,one,two,x1,zero,x1_power,factor_x1_power,factor,factor1,factor2
type (mp_real) err_si_ci,err_I1,err_I2,err2_x1,err2_sum(2),err2_lastTerm(2),err2_factor,err2_factor2,err2_si,err2_ci,err2_fsin,err2_fcos,err2_factor_x1_power,threshold,factorial
integer parity,sgn(2),next(2),nOperations,n_words,ier,n_digits_si_ci
character(20) buffer
data next/2,1/
maxRelErr_bak=maxRelErr
call SICI_MP(x,si,ci,n_digits_si_ci)
call mpgetprecwords(n_words)
if (n_words<2) n_words=2
if (n_digits_si_ci>3000) then
	call mpsetprec(n_digits_si_ci)
else
	call mpsetprec(3000)
end if
threshold=MPREAL('1.d-1000')
err_si_ci=MPREAL('0.1d0')**n_digits_si_ci
if (err_si_ci<err) err_si_ci=err
I1(1)=-si
I2(1)=-ci
if (n==1) then
	call mpsetprecwords(n_words)
	return
end if
fsin=sin(x)
fcos=cos(x)
one=MPREAL('1.d0')
two=MPREAL('2.d0')
x1=one/x
zero=MPREAL('0.d0')
sum(1)=zero
sum(2)=zero
sgn(1)=-1
sgn(2)=-1
parity=2
factorial=one
lastTerm(1)=-x1
lastTerm(2)=-one
x1_power=one
err2_x1=two*err*x1*err*x1
err2_lastTerm(1)=err2_x1
err2_lastTerm(2)=err*err
err2_sum(1)=zero
err2_sum(2)=zero
err2_fcos=(fsin*err*x)**2 + (err*fcos)**2
err2_fsin=(fcos*err*x)**2 + (err*fsin)**2
err2_ci=err_si_ci*ci*err_si_ci*ci
err2_si=err_si_ci*si*err_si_ci*si
do k=2,n
	if (k>3) then
		lastTerm(1)=factor_x1_power
		if (sgn(1)<0) lastTerm(1)=-lastTerm(1)
		if (parity==1) then
			sgn(1)=-sgn(1)
			lastTerm(1)=-lastTerm(1)
		end if
		err2_lastTerm(1)=err2_factor_x1_power
	end if
	if (k>2) then
		lastTerm(2)=factor_x1_power
		if (sgn(2)<0) lastTerm(2)=-lastTerm(2)
		if (parity==2) then
			sgn(2)=-sgn(2)
			lastTerm(2)=-lastTerm(2)
		end if
		err2_lastTerm(2)=err2_factor_x1_power
	end if
	sum(parity)=sum(parity)+lastTerm(parity)
	err2_sum(parity)=err2_sum(parity) + err2_lastTerm(parity) + (err*sum(parity))**2
	write(buffer,'(I19,''.'')') k-1
	factorial=factorial*MPREAL(buffer)
	if (parity==2) then
		factorial=-factorial

		factor=-sum(1)*fcos
		err2_factor=fcos*fcos*err2_sum(1) + sum(1)*sum(1)*err2_fcos + (err*factor)**2
		factor1=sum(2)*fsin
		factor=factor+factor1
		err2_factor=err2_factor + fsin*fsin*err2_sum(2) + sum(2)*sum(2)*err2_fsin + (err*factor1)**2 + (err*factor)**2
		factor2=x1*factor
		err2_factor2=x1*x1*err2_factor + factor*factor*err2_x1 + (err*factor2)**2
		factor2=factor2+ci
		err2_factor2=err2_factor2 + err2_ci + (err*factor2)**2
		I1(k)=factor2/factorial
		if(factor2==zero)exit
		err_I1=sqrt(err2_factor2/factor2/factor2 + err*err)

		factor=sum(2)*fcos
		err2_factor=fcos*fcos*err2_sum(2) + sum(2)*sum(2)*err2_fcos + (err*factor)**2
		factor1=sum(1)*fsin
		factor=factor+factor1
		err2_factor=err2_factor + fsin*fsin*err2_sum(1) + sum(1)*sum(1)*err2_fsin + (err*factor1)**2 + (err*factor)**2
		factor2=x1*factor
		err2_factor2=x1*x1*err2_factor + factor*factor*err2_x1 + (err*factor2)**2
		factor2=factor2-si
		err2_factor2=err2_factor2 + err2_si + (err*factor2)**2
		I2(k)=factor2/factorial
		if(factor2==zero)exit
		err_I2=sqrt(err2_factor2/factor2/factor2 + err*err)
	else
		factor=sum(2)*fcos
		err2_factor=fcos*fcos*err2_sum(2) + sum(2)*sum(2)*err2_fcos + (err*factor)**2
		factor1=sum(1)*fsin
		factor=factor+factor1
		err2_factor=err2_factor + fsin*fsin*err2_sum(1) + sum(1)*sum(1)*err2_fsin + (err*factor1)**2 + (err*factor)**2
		factor2=x1*factor
		err2_factor2=x1*x1*err2_factor + factor*factor*err2_x1 + (err*factor2)**2
		factor2=factor2-si
		err2_factor2=err2_factor2 + err2_si + (err*factor2)**2
		I1(k)=factor2/factorial
		if(factor2==zero)exit
		err_I1=sqrt(err2_factor2/factor2/factor2 + err*err)

		factor=sum(1)*fcos
		err2_factor=fcos*fcos*err2_sum(1) + sum(1)*sum(1)*err2_fcos + (err*factor)**2
		factor1=-sum(2)*fsin
		factor=factor+factor1
		err2_factor=err2_factor + fsin*fsin*err2_sum(2) + sum(2)*sum(2)*err2_fsin + (err*factor1)**2 + (err*factor)**2
		factor2=x1*factor
		err2_factor2=x1*x1*err2_factor + factor*factor*err2_x1 + (err*factor2)**2
		factor2=factor2-ci
		err2_factor2=err2_factor2 + err2_ci + (err*factor2)**2
		I2(k)=factor2/factorial
		if(factor2==zero)exit
		err_I2=sqrt(err2_factor2/factor2/factor2 + err*err)
	end if
	if (abs(I1(k))>threshold.and.err_I1>maxRelErr) maxRelErr=err_I1
	if (abs(I2(k))>threshold.and.err_I2>maxRelErr) maxRelErr=err_I2
	parity=next(parity)
	if (k>2) x1_power=x1_power*x1
	nOperations=k-1
!	x1_power=x1**MPREALD(k-2)
!	nOperations=2
	factor_x1_power=abs(factorial)*x1*x1_power
	err2_factor_x1_power=((k-1)*x1_power*factorial)**2*err2_x1 + nOperations*(err*factor_x1_power)**2
end do
if(k<=n)then
	maxRelErr=maxRelErr_bak
	ier=1
end if
call mpsetprecwords(n_words)
return
end

subroutine I_int2(x,n,I1,I2,mode,maxRelErr,si,ci,n_digits_si_ci,sz)
! Calculates arrays I1 and I2 of integrals of sin(t)/t^i and cos(t)/t^i, respectively, using the precision level
! of ~3000 digits (when mode = 1), or the precision level higher by one machine word than the precision level of
! ~3000 digits (when mode = 2), or both (when mode = 3), for i = 1, 2, ..., n from x to infinity, using the closed-form
! expressions and without keeping track of an accumulated rounding error.
! When mode = 3, I1 and I2 are the same as with mode = 2, and the maximum relative difference of the
! two estimates of each integral corresponding to different precison levels is returned in maxRelErr.
use mpmodule
implicit none
integer n,sz,k
type (mp_real) x,I1(4*sz+1),I2(4*sz+1),sum(2),lastTerm(2),si,ci,fsin,fcos,one,two,x1,zero,x1_power,factor_x1_power,factor,factor1,factor2
type (mp_real) I1_bak(4*sz+1),I2_bak(4*sz+1),relDiff,maxRelErr,threshold,factorial
integer mode,parity,sgn(2),next(2),n_words,n_words1,m,mmin,mmax,n_digits_si_ci
character(20) buffer
data next/2,1/
!call SICI_MP(x,si,ci,n_digits_si_ci)
call mpgetprecwords(n_words)
if (n_words<2) n_words=2
if (n_digits_si_ci>3000) then
	call mpsetprec(n_digits_si_ci)
else
	call mpsetprec(3000)
end if
threshold=MPREAL('1.d-1000')
call mpgetprecwords(n_words1)
mmin=0
if(mode==2)mmin=1
mmax=mode-1
if(mode==3)mmax=1
n_words1=n_words1+mmax
do m=mmax,mmin,-1
	call mpsetprecwords(n_words1)
	I1(1)=-si
	I2(1)=-ci
	if (n==1) then
		call mpsetprecwords(n_words)
		return
	end if
	fsin=sin(x)
	fcos=cos(x)
	one=MPREAL('1.d0')
	two=MPREAL('2.d0')
	x1=one/x
	zero=MPREAL('0.d0')
	sum(1)=zero
	sum(2)=zero
	sgn(1)=-1
	sgn(2)=-1
	parity=2
	factorial=one
	lastTerm(1)=-x1
	lastTerm(2)=-one
	x1_power=one
	do k=2,n
		if (k>3) then
			lastTerm(1)=factor_x1_power
			if (sgn(1)<0) lastTerm(1)=-lastTerm(1)
			if (parity==1) then
				sgn(1)=-sgn(1)
				lastTerm(1)=-lastTerm(1)
			end if
		end if
		if (k>2) then
			lastTerm(2)=factor_x1_power
			if (sgn(2)<0) lastTerm(2)=-lastTerm(2)
			if (parity==2) then
				sgn(2)=-sgn(2)
				lastTerm(2)=-lastTerm(2)
			end if
		end if
		sum(parity)=sum(parity)+lastTerm(parity)
		write(buffer,'(I19,''.'')') k-1
		factorial=factorial*MPREAL(buffer)
		if (parity==2) then
			factorial=-factorial

			factor=-sum(1)*fcos
			factor1=sum(2)*fsin
			factor=factor+factor1
			factor2=x1*factor
			factor2=factor2+ci
			I1(k)=factor2/factorial

			factor=sum(2)*fcos
			factor1=sum(1)*fsin
			factor=factor+factor1
			factor2=x1*factor
			factor2=factor2-si
			I2(k)=factor2/factorial
		else
			factor=sum(2)*fcos
			factor1=sum(1)*fsin
			factor=factor+factor1
			factor2=x1*factor
			factor2=factor2-si
			I1(k)=factor2/factorial

			factor=sum(1)*fcos
			factor1=-sum(2)*fsin
			factor=factor+factor1
			factor2=x1*factor
			factor2=factor2-ci
			I2(k)=factor2/factorial
		end if
		parity=next(parity)
		if (k>2) x1_power=x1_power*x1
		factor_x1_power=abs(factorial)*x1*x1_power
	end do
	if(m>mmin)then
		do k=1,n
			I1_bak(k)=I1(k)
			I2_bak(k)=I2(k)
		end do
		n_words1=n_words1-1
	end if
end do
if(mode==3)then
	do k=1,n
		if (max(abs(I1(k)),abs(I1_bak(k)))>threshold) then
			relDiff=abs(I1(k)/I1_bak(k)-one)
			if (relDiff>maxRelErr) maxRelErr=relDiff
		end if
		if (max(abs(I2(k)),abs(I2_bak(k)))>threshold) then
			relDiff=abs(I2(k)/I2_bak(k)-one)
			if (relDiff>maxRelErr) maxRelErr=relDiff
		end if
	end do
end if
call mpsetprecwords(n_words)
return
end

subroutine SICI_MP(x,si,ci,n_digits_si_ci)
! Calculates the sine and cosine integrals si(x) and ci(x) using the precision level of ~5000 digits.
! The estimate of the accumulated rounding error of the series expansions is compared with the relative
! uncertainty corresponding to the current (user-specified) precision level, and a warning message is
! displayed if the former exceeds the latter.
! The variables with names starting with "err2_" are the squared absolute errors, and "err_" are relative errors (not squared).
! The errors of function values are calculated taking into account both the uncertainties of function arguments and the rounding
!     errors caused by the arithmetic operations performed when calculating the function value.
use mpmodule
implicit none
type (mp_real) lastTerm,sum(2),err2_sum(2),zero,quart,half,one,two,ten,err_max,err_cur,tol,pi05,term_prev,term,err2_lastTerm
type (mp_real) x,si,ci,relErr_si,relErr_ci,x_lg,x2,test,err2_term,gam,fsin,fcos,f,g,GammaConstant,err2_x2,ifact
type (mp_real) err2_fsin,err2_fcos,err2_f,err2_g,transition
logical warning
integer next(2),n_words,n_digits,n_digits_cur,isum,k,n_digits_si_ci
data next/2,1/
warning=.false.
call mpgetprecwords(n_words)
if (n_words<2) n_words=2
call mpgetprec(n_digits)
call mpsetprec(5000)
call mpgetprec(n_digits_cur)
zero=MPREAL('0.d0')
quart=MPREAL('0.25d0')
half=MPREAL('0.5d0')
one=MPREAL('1.d0')
two=MPREAL('2.d0')
ten=MPREAL('10.d0')
transition=MPREAL('5757.5d0') ! When x = 5757.5, the relative error of both the convergent series and the asymptotic series is approximately equal to 1E-2498
err_max=one/ten**n_digits
err_cur=one/ten**n_digits_cur
tol=min(err_max*(ten**20),MPREAL('1.d-15'))
pi05=mppi()*half
err2_sum(1)=zero
err2_sum(2)=zero
if (x<transition) then
	ifact=one
	sum(1)=zero
	sum(2)=zero
	lastTerm=one
	term_prev=one
	term=one
	isum=1
	k=1
	err2_lastTerm=zero
	do while(term>err_cur.or.term>=term_prev)
		term_prev=term
		err2_lastTerm=(x*x*err2_lastTerm + lastTerm*lastTerm*(err_cur*x)**2)/k/k
		lastTerm=lastTerm*(x/k)
		err2_lastTerm=err2_lastTerm+two*(err_cur*lastTerm)**2
		term=lastTerm/k
		sum(isum)=sum(isum)+ifact*term
		err2_sum(isum)=err2_sum(isum) + (err2_lastTerm/k/k+(err_cur*term)**2) + (err_cur*sum(isum))**2
		if (isum==1) ifact=-ifact
		isum=next(isum)
		k=k+1
	end do
	si=sum(1)-pi05
	relErr_si=sqrt(err2_sum(1)+(err_cur*pi05)**2 + (err_cur*si)**2) / abs(si)
	gam=GammaConstant()
	ci=sum(2)+gam
	relErr_ci=err2_sum(2) + (err_cur*gam)**2 + (err_cur*ci)**2
	x_lg=log(x)
	ci=ci+x_lg
	relErr_ci=sqrt(relErr_ci + (err_cur**2+(err_cur*x_lg)**2) + (err_cur*ci)**2) / abs(ci)
	n_digits_si_ci=-idnint(dble(log10(max(relErr_si,relErr_ci))))
else
	ifact=one
	sum(1)=one
	sum(2)=one
	term=one
	term_prev=one
	isum=1
	k=2
	x2=one/x/x
	test=err_cur*1d2
	err2_x2=(two*x2*err_cur)**2+two*(err_cur*x2)**2
	err2_term=zero
	do while(term>test)
		if (isum==1) then
			ifact=-ifact
			err2_term=x2*x2*err2_term + term*term*err2_x2
			term=term*x2
			err2_term=err2_term + (err_cur*term)**2
		end if
		term=term*k
		err2_term=k*k*err2_term + (err_cur*term)**2
		if (isum==1) then
			if (term>=term_prev) exit
			term_prev=term
		end if
		sum(isum)=sum(isum)+ifact*term
		err2_sum(isum)=err2_sum(isum) + err2_term + (err_cur*sum(isum))**2
		isum=next(isum)
		k=k+1
	end do
	if (term>tol) then
		call SaveCurTime()
		print '(A)', 'Decimal logarithm of the absolute value of the last term in the asymptotic series expansion of sine and cosine integrals:'
		print *, dble(log10(term))
		call AdjustStartTime()
		warning=.true.
	end if
	fsin=sin(x)
	fcos=cos(x)
	err2_fsin=(fcos*err_cur*x)**2 + (err_cur*fsin)**2
	err2_fcos=(fsin*err_cur*x)**2 + (err_cur*fcos)**2
	f=sum(1)/x
	err2_f=err2_sum(1)/x/x + two*(f*err_cur)**2
	g=sum(2)*x2
	err2_g=err2_sum(2)*x2*x2 + sum(2)*sum(2)*err2_x2 + (g*err_cur)**2

	si=-f*fcos
	relErr_si=fcos*fcos*err2_f + f*f*err2_fcos + (err_cur*si)**2
	si=si-g*fsin
	relErr_si=sqrt(relErr_si + fsin*fsin*err2_g + g*g*err2_fsin + (err_cur*si)**2) / abs(si)

	ci=f*fsin
	relErr_ci=fsin*fsin*err2_f + f*f*err2_fsin + (err_cur*ci)**2
	ci=ci-g*fcos
	relErr_ci=sqrt(relErr_ci + fcos*fcos*err2_g + g*g*err2_fcos + (err_cur*ci)**2) / abs(ci)
	n_digits_si_ci=-idnint(dble(log10(max(relErr_si,relErr_ci,abs(term)))))
end if
call SaveCurTime()
if (relErr_si>tol.or.relErr_ci>tol) then
	print '(A)', 'Decimal logarithm of the relative error of the series expansion of sine and cosine integrals:'
	print *, -n_digits_si_ci
	print *, '(x =',dble(x),').'
	print *
else if (warning) then
	print *, '(x =',dble(x),').'
	print *
end if
call AdjustStartTime()
if (n_digits_si_ci<15) then
	print '(A)', 'Error: insufficient precision of trigonometric integrals.'
	print *
	stop
end if
call mpsetprecwords(n_words) ! restore the initial precision level
return
end

function GammaConstant()
use mpmodule
implicit none
type (mp_real) GammaConstant
! The Euler's constant (5000 digits):
GammaConstant=MPREAL('0&
.57721566490153286060651209008240243104215933593992359880576723488486772677766&
467093694706329174674951463144724980708248096050401448654283622417399764492353&
625350033374293733773767394279259525824709491600873520394816567085323315177661&
152862119950150798479374508570574002992135478614669402960432542151905877553526&
733139925401296742051375413954911168510280798423487758720503843109399736137255&
306088933126760017247953783675927135157722610273492913940798430103417771778088&
154957066107501016191663340152278935867965497252036212879226555953669628176388&
792726801324310104765059637039473949576389065729679296010090151251959509222435&
014093498712282479497471956469763185066761290638110518241974448678363808617494&
551698927923018773910729457815543160050021828440960537724342032854783670151773&
943987003023703395183286900015581939880427074115422278197165230110735658339673&
487176504919418123000406546931429992977795693031005030863034185698032310836916&
400258929708909854868257773642882539549258736295961332985747393023734388470703&
702844129201664178502487333790805627549984345907616431671031467107223700218107&
450444186647591348036690255324586254422253451813879124345735013612977822782881&
489459098638460062931694718871495875254923664935204732436410972682761608775950&
880951262084045444779922991572482925162512784276596570832146102982146179519579&
590959227042089896279712553632179488737642106606070659825619901028807561251991&
375116782176436190570584407835735015800560774579342131449885007864151716151945&
657061704324507500816870523078909370461430668481791649684254915049672431218378&
387535648949508684541023406016225085155838672349441878804409407701068837951113&
078720234263952269209716088569083825113787128368204911789259447848619911852939&
102930990592552669172744689204438697111471745715745732039352091223160850868275&
588901094516811810168749754709693666712102063048271658950493273148608749402070&
067425909182487596213738423114426531350292303175172257221628324883811245895743&
862398703757662855130331439299954018531341415862127886480761100301521196578006&
811777376350168183897338966398689579329914563886443103706080781744899579583245&
794189620260498410439225078604603625277260229196829958609883390137871714226917&
883819529844560791605197279736047591025109957791335157917722515025492932463250&
287476779484215840507599290401855764599018626926776437266057117681336559088155&
481074700006233637252889495546369714330120079130855526395954978230231440391497&
404947468259473208461852460587766948828795301040634917229218580087067706904279&
267432844469685149718256780958416544918514575331964063311993738215734508749883&
255608888735280190191550896885546825924544452772817305730108060617701136377318&
246292466008127716210186774468495951428179014511194893422883448253075311870186&
097612246231767497755641246198385640148412358717724955422482016151765799408062&
968342428905725947392696386338387438054713196764292683724907608750737852837023&
046865034905120342272174366897928486297290889267897770326246239122618887653005&
778627436060944436039280977081338369342355085839411267092187344145121878032761&
505094780554663005868455631524546053151132528188910792314913110323443024509334&
500030765586487422297177003317845391505669401599884929160911400294869020884853&
816970095515663470554452217640358629398286581312387013253588006256866269269977&
677377306832269009160851045150022610718025546592849389492775958975407615599337&
826482419795064186814378817185088540803679963142395400919643887500789000006279&
979428098863729925919777650404099220379404276168178371566865306693983091652432&
270595530417667366401167929590129305374497183080042758486350838080424667350935&
598323241169692148606498927636244329588548737897014897133435384480028904666509&
028453768962239830488140627305408795911896705749385443247869148085337702640677&
580812754587311176364787874307392066420112513527274996175450530855823566830683&
229176766770410352315350325101246563861567064498471326959693301678661383333334&
416579006058674971036468951745695971815537640783776501842783459918420159954314&
490477255523061476701659934163906609120540053221589020913408027822515338528995&
116654522458691859936712201321501448014242309862546044886725693431488704915930&
446401891645020224054953862918475862930778893506437715966069096046812437023054&
657031606799925871666752472194097779801863626256335825262794223932548601326935&
307013889374369238428789385127647408565486502815630677404422030644037568263091&
029175145722344410503693177114521708889074464160486887010838623114261284414259&
609563704006192005793350341552426240262064656935430612585265834521921214977718&
780695866085163349221048367379945925943403795600021927854183794177602033655946&
730788798380848163146782414923546491488766833684074928938652818630485898203548&
186243838481759976358490751807914806349439162847054822007549453489861338272357&
309221900307400968003376668449325055676549375303181125164105524923840776451498&
423957620127815523229449288545578538202489189424418570959195582081000715783840&
396274799858178808888657168306994360607359904210685114279131696995967923008289&
881560975')
return
end

function MP_to_QP(a) ! Converts a multiple-precision floating-point number "a" to a quadruple-precision number
use mpmodule
use mpfunc
use quadruple_precision
implicit none
type (mp_real) a
type (quad) MP_to_QP
integer ier,i,nd,nb
parameter(nd=55)
character(1) numberString1(8000)
character(70) numberString2
					integer mpnw ! not used
nb=nd+10
call mpeformat(a%mpr,nb,nd,numberString1(1:nb),mpnw)
numberString2=' '
do i=1,nb
	numberString2(i:i)=numberString1(i)
end do
call string_quad(numberString2,MP_to_QP,ier)
return
end

subroutine aCoef_MP(k,n,a_MP,nPrime_max,nPrime,primeFact,primes,primes_sz)
! Calculates a coefficient in the closed-form expressions of the spherical Bessel functions j[n](z) and y[n](z) as
! linear combinations of products of powers of (1/z) and trigonometric functions, using precision of ~5000 digits.
use mpmodule
implicit none
type (mp_real) a_MP
integer i,j,k,n
integer nPrime_max, nPrime(0:k+n),primeFact(nPrime_max,0:n+k),primes_sz,primes(primes_sz),pF(n+k),npk,nmk,nParts_max
parameter (nParts_max=10000)
integer(8) maximum,numerator,denominator,numerator_part(nParts_max),denominator_part(nParts_max)
integer nParts_numerator,nParts_denominator
character(20) buffer_num,buffer_denom
if (k==0.or.n==1.or.k>n) then
	a_MP=MPREAL('1.d0')
	return
end if
npk=n+k
maximum=1d18/10**(idint(dlog10(dble(npk)))+1)
pF(1:nPrime(npk))=primeFact(1:nPrime(npk),npk)
pF(1)=pF(1)-k
do i=1,nPrime(k)
	pF(i)=pF(i)-primeFact(i,k)
end do
nmk=n-k
do i=1,nPrime(nmk)
	pF(i)=pF(i)-primeFact(i,nmk)
end do
numerator=1
denominator=1
nParts_numerator=1
nParts_denominator=1
do i=1,nPrime(npk)
	if (pF(i)==0) cycle
	if (pF(i)>0) then
		do j=1,pF(i)
			numerator=numerator*primes(i)
			if (numerator>maximum) then
				if (nParts_numerator==nParts_max) then
					print '(A)', 'Error in S_INTEGRALS during calculation of coefficients of closed-form expressions of spherical Bessel functions.'
					print *
					stop
				end if
				numerator_part(nParts_numerator)=numerator
				nParts_numerator=nParts_numerator+1
				numerator=1
			end if
		end do
	else
		do j=1,-pF(i)
			denominator=denominator*primes(i)
			if (denominator>maximum) then
				if (nParts_denominator==nParts_max) then
					print '(A)', 'Error in S_INTEGRALS during calculation of coefficients of closed-form expressions of spherical Bessel functions.'
					print *
					stop
				end if
				denominator_part(nParts_denominator)=denominator
				nParts_denominator=nParts_denominator+1
				denominator=1
			end if
		end do
	end if
end do
write(buffer_num,'(I19,''.'')') numerator
write(buffer_denom,'(I19,''.'')') denominator
a_MP=MPREAL(buffer_num)/MPREAL(buffer_denom)
do i=1,max0(nParts_numerator,nParts_denominator)-1
	if (i>=nParts_denominator) then
		write(buffer_num,'(I19,''.'')') numerator_part(i)
		a_MP=a_MP*MPREAL(buffer_num)
	else if (i>=nParts_numerator) then
		write(buffer_denom,'(I19,''.'')') denominator_part(i)
		a_MP=a_MP/MPREAL(buffer_denom)
	else
		write(buffer_num,'(I19,''.'')') numerator_part(i)
		write(buffer_denom,'(I19,''.'')') denominator_part(i)
		a_MP=a_MP*(MPREAL(buffer_num)/MPREAL(buffer_denom))
	end if
end do
return
end

subroutine Read_S_int_a(program_version_a,program_timestamp_a,T1,Ep,r,r_fileName,sz,ndp,n_digits_max,tol_test_a,maxRelErr,&
	nmin,nmax,n3min,n3max,lmax_MP,k2_used,prefix,suffix,S11,S12,S21,S22,used,nmin0,nmax0,tm_a,version_max,i_data,ier)
! Reads the values of the integrals from r to infinity (S11, S12, S21, S22) from files.
implicit none
integer program_version_a
integer(8) program_timestamp_a
character(256) prefix,suffix,suffix2,fileName0,FileNameRoot_a
character(512) fileName
integer sz,ndp,n_digits,n_digits_max,nmin(3),nmax(3),nmin_file(3),nmax_file(3),n3min(0:sz,0:sz),n3max(0:sz,0:sz),i,n,i_data,ier,n1,n2,n3,lmax_MP,ftell,size
integer ndp_file,n3min_file,n3max_file,n3min_file_tot,n3max_file_tot,n3_max_new,n3_max,nMissing,nmin0(3),nmax0(3),n1_S(2),n2_S(2),l_start(2),l_end(2)
integer Kmin_file(2),Kmax_file(2),Kmax_file_0(2),kmin1_file,kmin1_file_0,kmin2_file,kmin2_file_0,lmin_file,lmax_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
	l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,laa_file(sz+1),nbp_l_file,ibp,k2_breakpoint_file(sz),k1,k2,nk2_bp_file,nS1_file,nS2_file,nIntegrals_file,ier_file
integer, allocatable :: iS1_lmin_file(:,:),iS2_lmin_file(:,:),iS1_lmax_file(:,:),iS2_lmax_file(:,:),pos1_file(:,:),pos2_file(:,:)
integer ik2_bp,m,ier1,ier2,ier3,ier4,ier5,ier6
double precision T1,Ep,r,r_fileName,E1,p,tol_test_a,maxRelErr,tm_a,tm_a_cur
double precision T1_file,Ep_file,r_file,emc2
double precision S11(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S12(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),&
			  S21(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),S22(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)),&
			  S11_,S12_,S21_,S22_
logical exists,k2_used(-sz:sz),k2_used_file(-sz:sz),skip,is_bp_file(0:sz),isAbs_K_file(2),available
integer(1) used(nmin0(1):nmax0(1),nmin0(2):nmax0(2),nmin0(3):nmax0(3))
integer(1), allocatable :: found(:,:,:)
integer(2) version,version_max
data emc2/0.5109989461d0/
allocate(found(nmin(1):nmax(1),nmin(2):nmax(2),nmin(3):nmax(3)))
n=0
if (trim(prefix)/='.') then
	if (r_fileName<=0d0) then
		fileName=FileNameRoot_a(T1,Ep,r)
	else
		fileName=FileNameRoot_a(T1,Ep,r_fileName)
	end if
	fileName0=trim(prefix)//'S_integrals_'//trim(fileName)//trim(suffix)
	if (i_data==2) fileName0=trim(fileName0)//'+'
	fileName0=trim(fileName0)//'_a'
else
	fileName0=suffix
end if
ier=0
found=0
n3min_file_tot=1000000000
n3max_file_tot=-1
n_digits_max=0
E1=T1/emc2
p=dsqrt((E1+2d0)*E1)
tm_a=0d0
tm_a_cur=0d0
program_version_a=0
program_timestamp_a=0
do i=0,999
	if (i==0) then
		fileName=trim(fileName0)//'.dat'
	else
		if (i<10) then
			write(suffix2,'(''_'',I1)') i
		else if (i<100) then
			write(suffix2,'(''_'',I2)') i
		else
			write(suffix2,'(''_'',I3)') i
		end if
		fileName=trim(fileName0)//trim(suffix2)//'.dat'
	end if
	inquire(FILE=fileName, EXIST=exists)
	if (.not.exists) cycle
	open(12,file=fileName,form='UNFORMATTED',access='STREAM')
	call fseek(12,0,2,ier)
	size=ftell(12)
	if (size==0) then
		close(12)
		cycle
	end if
	n=n+1
	rewind(12)
	if (mod(size,4)/=0) then
		read(12) version
	else
		version=0
	end if
	if (version>version_max) then
		print '(''Error in subroutine READ_S_INT_A: unsupported file version number specified in the file "'',A,''".'')',trim(fileName)
		print *
		ier=8
		close(12)
		return
	end if
	if (version>6) read(12) program_version_a,program_timestamp_a
	read(12) T1_file,Ep_file,r_file,ndp_file,n_digits
	if (version>4) then
		read(12) tol_test_a
	else
		tol_test_a=0d0
	end if
	if (version>5) then
		read(12) maxRelErr
	else
		maxRelErr=0d0
	end if
	if (version>1) read(12) tm_a_cur
	if (dabs(T1_file/T1-1d0)>1d-15.or.dabs(Ep_file/Ep-1d0)>1d-15) then
		print '(A)', 'Error in subroutine READ_S_INT_A: the values of the physical parameters specified in the file are different from the required values.'
		print *
		ier=4
		close(12)
		return
	end if
	if (dabs(r_file-r)*p>1d-6) then
		print '(''Error in subroutine READ_S_INT_A: the lower integration bound specified in the file ('',1pE25.17,'') is different from the required value ('',E25.17,'').'')', r_file,r
		print *
		ier=4
		close(12)
		return
	end if
	if (n_digits>n_digits_max) n_digits_max=n_digits
	if (version<4) then
		read(12) nmin_file(1),nmax_file(1),nmin_file(2),nmax_file(2)
	else
		read(12) Kmin_file(1),Kmax_file(1),isAbs_K_file(1),Kmin_file(2),Kmax_file(2),isAbs_K_file(2)
		kmin1_file=Kmin_file(1)
		if (isAbs_K_file(1)) kmin1_file=-Kmax_file(1)
		kmin2_file=Kmin_file(2)
		if (isAbs_K_file(2)) kmin2_file=-Kmax_file(2)
	end if
	k2_used_file=.false.
	nk2_bp_file=0
	if (version/=0) read(12) nk2_bp_file
	if (nk2_bp_file>0) then
		read(12) (k2_breakpoint_file(ik2_bp),ik2_bp=1,nk2_bp_file)
		if (version<4) then
			Kmin_file(2)=1
			if (version==3) read(12) Kmin_file(2)
		end if
		do k2=Kmin_file(2),k2_breakpoint_file(1)
			k2_used_file(k2)=.true.
			k2_used_file(-k2)=.true.
		end do
		do ik2_bp=2,nk2_bp_file
			if (k2_breakpoint_file(ik2_bp)<Kmin_file(2)) cycle
			k2_used_file(k2_breakpoint_file(ik2_bp))=.true.
			k2_used_file(-k2_breakpoint_file(ik2_bp))=.true.
		end do
	else if (isAbs_K_file(2)) then
		do k2=Kmin_file(2),Kmax_file(2)
			k2_used_file(k2)=.true.
			k2_used_file(-k2)=.true.
		end do
	else
		do k2=Kmin_file(2),Kmax_file(2)
			if (k2/=0) k2_used_file(k2)=.true.
		end do
	end if
	available=.false.
	if (version<4) then
		do n1=nmin_file(1),nmax_file(1)
			do n2=nmin_file(2),nmax_file(2)
				if (nk2_bp_file>0) then
					if (.not.k2_used_file(n2)) then ! not used in the expression of g[n2]
						if (.not.k2_used_file(n2+1)) then ! not used in the expression of f[n2+1]
							if (.not.k2_used_file(-n2-1)) then ! not used in the expression of g[-n2-1]
								if (.not.k2_used_file(-n2)) cycle ! not used in the expression of f[-n2]
							end if
						end if
					end if
				end if
				read(12) n3min_file,n3max_file
				if (n3min_file<n3min_file_tot) n3min_file_tot=n3min_file
				if (n3max_file>n3max_file_tot) n3max_file_tot=n3max_file
				skip=(n1<nmin(1).or.n1>nmax(1).or.n2<nmin(2).or.n2>nmax(2))
				do n3=n3min_file,n3max_file
					read(12) S11_,S12_,S21_,S22_
					if (skip) cycle
					if (n3<n3min(n1,n2).or.n3>n3max(n1,n2)) cycle
					if (used(n1,n2,n3)==0) cycle
					available=.true.
					found(n1,n2,n3)=1
					S11(n1,n2,n3)=S11_
					S12(n1,n2,n3)=S12_
					S21(n1,n2,n3)=S21_
					S22(n1,n2,n3)=S22_
				end do
			end do
		end do
	else
		read(12) lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file
		allocate(iS1_lmin_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier1)
		allocate(iS2_lmin_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier2)
		allocate(iS1_lmax_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier3)
		allocate(iS2_lmax_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier4)
		allocate(pos1_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier5)
		allocate(pos2_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier6)
		if (ier1/=0.or.ier2/=0.or.ier3/=0.or.ier4/=0.or.ier5/=0.or.ier6/=0) then
			print '(A)', 'Memory allocation error in subroutine READ_S_INT_A'
			print *
			ier=1
			close(12)
			return
		end if
		Kmax_file_0=Kmax_file
		kmin1_file_0=kmin1_file
		kmin2_file_0=kmin2_file
		lmin_file=min0(lmin_1_file,lmin_2_file)
		lmax_file=max0(lmax_1_file,lmax_2_file)
		call S_l(sz,Kmin_file,Kmax_file,Kmax_file_0,isAbs_K_file,kmin1_file,kmin1_file_0,kmin2_file,kmin2_file_0,k2_used_file,lmin_file,lmax_file,lmin_1_file,lmax_1_file,&
				lmin_2_file,lmax_2_file,iS1_lmin_file,iS1_lmax_file,pos1_file,iS2_lmin_file,iS2_lmax_file,pos2_file,nS1_file,nS2_file,nIntegrals_file,ier_file,.true.)
		if (ier_file/=0) then
			print '(A)', 'Error in subroutine READ_S_INT_A while reading the data from file.'
			print *
			stop
		end if
		deallocate(pos1_file)
		deallocate(pos2_file)
		read(12) l_interp1_file,l_step_incr_file,l_step_max_file
		if (version>5) then
			read(12) l_k2_thr_file
		else
			l_k2_thr_file=0
		end if
		do m=1,2
			nmin_file(m)=min(iabs(Kmin_file(m)),iabs(Kmax_file(m)))
			if (nmin_file(m)>0) nmin_file(m)=nmin_file(m)-1
			nmax_file(m)=max(iabs(Kmin_file(m)),iabs(Kmax_file(m)))
		end do
		if (lmin_1_file<n3min_file_tot) n3min_file_tot=lmin_1_file
		if (lmin_2_file<n3min_file_tot) n3min_file_tot=lmin_2_file
		if (lmax_1_file>n3max_file_tot) n3max_file_tot=lmax_1_file
		if (lmax_2_file>n3max_file_tot) n3max_file_tot=lmax_2_file
		do k1=kmin1_file,Kmax_file(1)
			if (k1==0.or.isAbs_K_file(1).and.iabs(k1)<Kmin_file(1)) cycle
			if (k1>0) then
				n1_S(1)=k1 ! Subscript of the spherical Bessel functions in g[k1] in S1
				n1_S(2)=k1-1 ! Subscript of the spherical Bessel functions in f[k1] in S2
			else
				n1_S(1)=-k1-1 ! Subscript of the spherical Bessel functions in g[k1] in S1
				n1_S(2)=-k1 ! Subscript of the spherical Bessel functions in f[k1] in S2
			end if
			do k2=kmin2_file,Kmax_file(2)
				if (.not.k2_used_file(k2)) cycle
				l_start(1)=iS1_lmin_file(k1,k2)
				l_end(1)=iS1_lmax_file(k1,k2)
				l_start(2)=iS2_lmin_file(k1,k2)
				l_end(2)=iS2_lmax_file(k1,k2)
				if (k2>0) then
					n2_S(2)=k2 ! Subscript of the spherical Bessel functions in g[k2] in S2
					n2_S(1)=k2-1 ! Subscript of the spherical Bessel functions in f[k2] in S1
				else
					n2_S(2)=-k2-1 ! Subscript of the spherical Bessel functions in g[k2] in S2
					n2_S(1)=-k2 ! Subscript of the spherical Bessel functions in f[k2] in S1
				end if
				do m=1,2
					if (l_start(m)>l_end(m)) cycle
					call DefineBreakpoints(sz,l_start(m),l_end(m),l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,k2,nbp_l_file,laa_file,is_bp_file)
					n1=n1_S(m)
					n2=n2_S(m)
					skip=n1<nmin(1).or.n1>nmax(1).or.n2<nmin(2).or.n2>nmax(2)
					do ibp=1,nbp_l_file
						read(12) S11_,S12_,S21_,S22_
						if (skip) cycle
						n3=l_start(m)+2*laa_file(ibp)
						if (n3<n3min(n1,n2).or.n3>n3max(n1,n2)) cycle
						if (used(n1,n2,n3)==0) cycle
						available=.true.
						found(n1,n2,n3)=1
						S11(n1,n2,n3)=S11_
						S12(n1,n2,n3)=S12_
						S21(n1,n2,n3)=S21_
						S22(n1,n2,n3)=S22_
					end do
				end do
			end do
		end do
		deallocate(iS1_lmin_file)
		deallocate(iS2_lmin_file)
		deallocate(iS1_lmax_file)
		deallocate(iS2_lmax_file)
	end if
	if (available) tm_a=tm_a_cur
	close(12)
end do
if (n==0) then
	print '(A)', 'Error in subroutine READ_S_INT_A: the data files do not exist.'
	print *
	ier=5
	return
end if
if (n3min_file_tot>nmin(3)) then
	print '(A)', 'Error in subroutine READ_S_INT_A: the value of lmin specified in the file is greater than the required value.'
	print *
	ier=6
	return
end if
if (n3max_file_tot<lmax_MP.or.ndp>0.and.n_digits_max<22.and.n3max_file_tot<nmax(3)) then
	print '(A)', 'Error in subroutine READ_S_INT_A: the value of lmax specified in the file is too small.'
	print *
	ier=6
	return
end if
if (ndp<0.or.n_digits_max>21) then
	lmax_MP=n3max_file_tot
	if (lmax_MP>nmax(3)) lmax_MP=nmax(3)
	n3_max_new=lmax_MP
else
	n3_max_new=nmax(3)
end if
nMissing=0
do n1=nmin(1),nmax(1)
	do n2=nmin(2),nmax(2)
		if (.not.k2_used(n2)) then ! not used in the expression of g[n2]
			if (.not.k2_used(n2+1)) then ! not used in the expression of f[n2+1]
				if (.not.k2_used(-n2-1)) then ! not used in the expression of g[-n2-1]
					if (.not.k2_used(-n2)) cycle ! not used in the expression of f[-n2]
				end if
			end if
		end if
		n3_max=n3max(n1,n2)
		if (n3_max>n3_max_new) n3_max=n3_max_new
		do n3=n3min(n1,n2),n3_max
			if (used(n1,n2,n3)/=0.and.found(n1,n2,n3)==0) nMissing=nMissing+1
		end do
	end do
end do
if (nMissing>0) then
	print '(''Values of '',I10,'' S integrals are missing.'')', nMissing
	print *
	ier=7
	return
end if
ier=0
end

subroutine SBesJY_MP_coefs(sz,nmin,nmax,jk,   iSinCos1,iSinCos2,iSinCos3,   iunit11,iunit12,iunit13,   iunit21,iunit22,iunit23,   kmax,p_MP_pow,&
	c1,c2,c3,exponent,test_MP,   c1_exp,c2_exp,c3_exp,   use_c,  c1_QP,c2_QP,c3_QP,  c1_DP,c2_DP,c3_DP)
use mpmodule
use quadruple_precision
implicit none

integer imin_a,imax_a,n_aCoefs,n_aCoefs_tot,i,k,m,n_words
type (mp_real) a_MP
double precision :: msg_interval=1d-3,msg_next,msg_factor,timeOfCall,elapsed,elapsed_CPU,msg_time=1d1
integer :: nPrime_max,sz2=10000
integer, allocatable :: primes(:),nPrime(:),primeFact(:,:)

integer sz,nmin(3),nmax(3),kmax(0:2*sz,3),nrem
integer(1) iSinCos1(0:2*sz),iSinCos2(0:2*sz),iSinCos3(0:2*sz)
integer(1) iunit11(0:2*sz),iunit12(0:2*sz),iunit13(0:2*sz),iunit21(0:2*sz),iunit22(0:2*sz),iunit23(0:2*sz)
type (mp_real) c1(nmin(1)*(nmin(1)+1)/2:*),c2(nmin(2)*(nmin(2)+1)/2:*),c3(nmin(3)*(nmin(3)+1)/2:*),p_MP_pow(3,*)
logical jk

integer exponent_correction,n
integer(2) c1_exp(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2_exp(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3_exp(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
double precision c1_DP(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2_DP(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3_DP(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
type (quad) MP_to_QP,c1_QP(nmin(1)*(nmin(1)+1)/2:nmax(1)*(nmax(1)+3)/2),c2_QP(nmin(2)*(nmin(2)+1)/2:nmax(2)*(nmax(2)+3)/2),c3_QP(nmin(3)*(nmin(3)+1)/2:nmax(3)*(nmax(3)+3)/2)
integer maxExp_MP
parameter (maxExp_MP=20000)
type (mp_real) test_MP(*),exponent(-maxExp_MP:maxExp_MP),c_abs,c,cMP
logical use_c,used

imin_a=min0(nmin(1),nmin(2),nmin(3))
imax_a=max0(nmax(1),nmax(2),nmax(3))

allocate(primes(sz2))
call ListOfPrimes(primes,sz2)
do i=1,sz2
	if (primes(i)>2*imax_a) exit
end do
nPrime_max=i-1
allocate(nPrime(0:2*imax_a))
allocate(primeFact(nPrime_max,0:2*imax_a))
call mpgetprecwords(n_words)
if (n_words<2) n_words=2
call mpsetprec(5000)
call SetStartTime(3)
timeOfCall=0d0
nPrime(0)=0
do i=1,2*imax_a
	call factFactorize(i,nPrime_max,primes,nPrime(i),primeFact(1:nPrime_max,i))
end do
n_aCoefs_tot=0
do i=imin_a,imax_a
	do k=0,max0(kmax(i,1),kmax(i,2),kmax(i,3))
		used=.false.
		if (nmin(1)<=i.and.i<=nmax(1)) used=(k<=kmax(i,1))
		if (.not.used) then
			if (nmin(2)<=i.and.i<=nmax(2)) used=(k<=kmax(i,2))
		end if
		if (.not.used) then
			if (nmin(3)<=i.and.i<=nmax(3)) used=(k<=kmax(i,3))
		end if
		if (used) n_aCoefs_tot=n_aCoefs_tot+1
	end do
end do
msg_next=0d0
msg_factor=1d0/dble(n_aCoefs_tot)
n_aCoefs=0
do i=imin_a,imax_a
	nrem=mod(i,4)
	if (nmin(1)<=i.and.i<=nmax(1)) then
		if (jk) then
			if (nrem==0) then
				iSinCos1(i)=1 ! corresponds to the first-order term
				iunit11(i)=1 ! corresponds to the first-order term
				iunit21(i)=1 ! corresponds to the second-order term
			else if (nrem==1) then
				iSinCos1(i)=2
				iunit11(i)=-1
				iunit21(i)=1
			else if (nrem==2) then
				iSinCos1(i)=1
				iunit11(i)=-1
				iunit21(i)=-1
			else
				iSinCos1(i)=2
				iunit11(i)=1
				iunit21(i)=-1
			end if
		else if (nrem==0) then
			iSinCos1(i)=2
			iunit11(i)=-1
			iunit21(i)=1
		else if (nrem==1) then
			iSinCos1(i)=1
			iunit11(i)=1
			iunit21(i)=1
		else if (nrem==2) then
			iSinCos1(i)=2
			iunit11(i)=1
			iunit21(i)=-1
		else
			iSinCos1(i)=1
			iunit11(i)=-1
			iunit21(i)=-1
		end if
	end if
	if (nmin(2)<=i.and.i<=nmax(2)) then
		if (jk) then
			if (nrem==0) then
				iSinCos2(i)=1 ! corresponds to the first-order term
				iunit12(i)=1 ! corresponds to the first-order term
				iunit22(i)=1 ! corresponds to the second-order term
			else if (nrem==1) then
				iSinCos2(i)=2
				iunit12(i)=-1
				iunit22(i)=1
			else if (nrem==2) then
				iSinCos2(i)=1
				iunit12(i)=-1
				iunit22(i)=-1
			else
				iSinCos2(i)=2
				iunit12(i)=1
				iunit22(i)=-1
			end if
		else if (nrem==0) then
			iSinCos2(i)=2
			iunit12(i)=-1
			iunit22(i)=1
		else if (nrem==1) then
			iSinCos2(i)=1
			iunit12(i)=1
			iunit22(i)=1
		else if (nrem==2) then
			iSinCos2(i)=2
			iunit12(i)=1
			iunit22(i)=-1
		else
			iSinCos2(i)=1
			iunit12(i)=-1
			iunit22(i)=-1
		end if
	end if
	if (nmin(3)<=i.and.i<=nmax(3)) then
		if (jk) then
			if (nrem==0) then
				iSinCos3(i)=1 ! corresponds to the first-order term
				iunit13(i)=1 ! corresponds to the first-order term
				iunit23(i)=1 ! corresponds to the second-order term
			else if (nrem==1) then
				iSinCos3(i)=2
				iunit13(i)=-1
				iunit23(i)=1
			else if (nrem==2) then
				iSinCos3(i)=1
				iunit13(i)=-1
				iunit23(i)=-1
			else
				iSinCos3(i)=2
				iunit13(i)=1
				iunit23(i)=-1
			end if
		else if (nrem==0) then
			iSinCos3(i)=2
			iunit13(i)=-1
			iunit23(i)=1
		else if (nrem==1) then
			iSinCos3(i)=1
			iunit13(i)=1
			iunit23(i)=1
		else if (nrem==2) then
			iSinCos3(i)=2
			iunit13(i)=1
			iunit23(i)=-1
		else
			iSinCos3(i)=1
			iunit13(i)=-1
			iunit23(i)=-1
		end if
	end if
	m=i*(i+1)/2
	do k=0,max0(kmax(i,1),kmax(i,2),kmax(i,3))
		used=.false.
		if (nmin(1)<=i.and.i<=nmax(1)) used=(k<=kmax(i,1))
		if (.not.used) then
			if (nmin(2)<=i.and.i<=nmax(2)) used=(k<=kmax(i,2))
		end if
		if (.not.used) then
			if (nmin(3)<=i.and.i<=nmax(3)) used=(k<=kmax(i,3))
		end if
		if (.not.used) then
			m=m+1
			cycle
		end if
		call aCoef_MP(k,i,a_MP,nPrime_max,nPrime,primeFact,primes,sz2)
		n_aCoefs=n_aCoefs+1
		if (msg_factor*n_aCoefs>msg_next) then
			msg_next=msg_next+msg_interval
			call GetElapsedTime(3,elapsed,elapsed_CPU)
			if (elapsed_CPU-timeOfCall>=msg_time) then
				call SaveCurTime()
				if (timeOfCall==0d0) print '(A)', 'Calculating the coefficients of the closed-form expressions of the spherical Bessel functions at multiple precision...'
				print '(F10.1,'' s:'',F6.1,''% of coefficients calculated.'')', elapsed, msg_factor*n_aCoefs*1d2
				call AdjustStartTime()
				timeOfCall=elapsed_CPU
			end if
		end if
		if (nmin(1)<=i.and.i<=nmax(1)) then
			if (k<=kmax(i,1)) then
				c=a_MP*p_MP_pow(1,k+1)
				c_abs=abs(c)
				do n=1,79
					if (c_abs<=test_MP(n)) exit
				end do
				exponent_correction=(n-40)*500-250
				n=idnint(dlog10(dabs(dble(c*exponent(-exponent_correction)))))+exponent_correction
				cMP=c*exponent(-n)
				c1_DP(m)=dble(cMP)
				c1_QP(m)=MP_to_QP(cMP)
				if (use_c) c1(m)=c
				c1_exp(m)=n
			end if
		end if
		if (nmin(2)<=i.and.i<=nmax(2)) then
			if (k<=kmax(i,2)) then
				c=a_MP*p_MP_pow(2,k+1)
				c_abs=abs(c)
				do n=1,79
					if (c_abs<=test_MP(n)) exit
				end do
				exponent_correction=(n-40)*500-250
				n=idnint(dlog10(dabs(dble(c*exponent(-exponent_correction)))))+exponent_correction
				cMP=c*exponent(-n)
				c2_DP(m)=dble(cMP)
				c2_QP(m)=MP_to_QP(cMP)
				if (use_c) c2(m)=c
				c2_exp(m)=n
			end if
		end if
		if (nmin(3)<=i.and.i<=nmax(3)) then
			if (k<=kmax(i,3)) then
				c=a_MP*p_MP_pow(3,k+1)
				c_abs=abs(c)
				do n=1,79
					if (c_abs<=test_MP(n)) exit
				end do
				exponent_correction=(n-40)*500-250
				n=idnint(dlog10(dabs(dble(c*exponent(-exponent_correction)))))+exponent_correction
				cMP=c*exponent(-n)
				c3_DP(m)=dble(cMP)
				c3_QP(m)=MP_to_QP(cMP)
				if (use_c) c3(m)=c
				c3_exp(m)=n
			end if
		end if
		m=m+1
	end do
end do
call SaveCurTime()
if (timeOfCall>0d0) print *
call AdjustStartTime()
call mpsetprecwords(n_words) ! restore the initial precision level
return
end

subroutine factFactorize(n,nPrime_max,primes,nPrime,primeFact)
implicit none
integer n,nPrime_max,primes(nPrime_max)
integer nPrime,primeFact(nPrime_max),i,x
do i=1,nPrime_max
	if (primes(i)>n) exit
	primeFact(i)=0
	x=n/primes(i)
	do while (x>0)
		primeFact(i)=primeFact(i)+x
		x=x/primes(i)
	end do
end do
nPrime=i-1
return
end

subroutine SBesJY_MP(n,z_DP,BesselJ,BesselY,SBesJY_MP_calculated,timeOfCall,msg_interval)
! Calculates the spherical Bessel functions of the first and second kinds.
! n is the order of the spherical Bessel functions.
use mpmodule
implicit none
integer n,i
double precision z_DP,z_DP_prev,BesselJ(0:*),BesselY(0:*),timeOfCall,msg_interval,elapsed,elapsed_CPU
logical SBesJY_MP_calculated(0:*)
common/SBesJY_MP_init/z_DP_prev
type (mp_real) z,fsin,fcos,j,y
type (mp_real), save :: z_inv,j1,j2,y1,y2
integer, save :: n_max
if (z_DP/=z_DP_prev) then
	z=MPREALD(z_DP)
	z_inv=MPREAL('1.d0')/z
	z_DP_prev=z_DP
	call MPCSSN(z,fcos,fsin)
	j2=fsin*z_inv
	y2=-fcos*z_inv
	j1=(j2-fcos)*z_inv
	y1=(y2-fsin)*z_inv
	BesselJ(0)=dble(j2)
	BesselY(0)=dble(y2)
	BesselJ(1)=dble(j1)
	BesselY(1)=dble(y1)
	SBesJY_MP_calculated(0:1)=.true.
	n_max=1
end if
do i=n_max+1,n
	call GetElapsedTime(1,elapsed,elapsed_CPU)
	if (elapsed_CPU-timeOfCall>=msg_interval) then
		call SaveCurTime()
		print '(F10.1,'' s:  Calculating spherical Bessel functions j_n and y_n for n ='',i8,''...'')', elapsed, i
		call AdjustStartTime()
		timeOfCall=elapsed_CPU
	end if
	j=(2*i-1)*z_inv*j1-j2
	y=(2*i-1)*z_inv*y1-y2
	BesselJ(i)=j
	BesselY(i)=y
	SBesJY_MP_calculated(i)=.true.
	j2=j1
	j1=j
	y2=y1
	y1=y
end do
n_max=n
return
end

subroutine SBESJ2(z,lmax,SBessel,SBessel2,knd,use_QP)
!
! Calculates the spherical Bessel functions of the kind "knd" and orders from 0 to lmax for the argument value z
!
! "knd" indicates the kind of the functions that have to be calculated:
! 1 - j[l], 2 - y[l], 3 - both.
!
! If use_QP = 0, then quadruple-precision arithmetic will not be used. If use_QP = 1, then QP will be used
! for calculating j[l] (but not y[l]) at z <= lmax (where j[l] is calculated by backward recursion).
! If use_QP = 2, then QP will always be used.
!
use ieee_arithmetic
use quadruple_precision
implicit none
integer use_QP,n,lmax,nm,knd,qp
double precision z,SBessel(0:*),SBessel2(0:*),maxNumber
logical br
if (knd/=2) then
	qp=use_QP
	br=z<=lmax
	if (br) then
		if (use_QP>0) then
			call SPHJ_QP(lmax,z,nm,SBessel)
		else
			call SPHJ(lmax,z,nm,SBessel)
		end if
		if (ieee_is_nan(SBessel(0))) then
			call SaveCurTime()
			print '(''Error in subroutine SPHJ (z ='',1pE25.17,''). Forward recursion will be used.'')', z
			call AdjustStartTime()
			br=.false.
			qp=2
		else
			do n=nm+1,lmax
				SBessel(n)=0d0
			end do
		end if
	end if
	if (.not.br) then
		if (qp>1) then
			call SPHJ2_QP(lmax,z,nm,SBessel)
		else
			call SPHJ2(lmax,z,nm,SBessel)
		end if
		if (nm<lmax) then
			maxNumber=dmax1(SBessel(nm),1d300)
			if (SBessel(nm)<0d0) maxNumber=-maxNumber
			do n=nm+1,lmax
				SBessel(n)=maxNumber
			end do
		end if
	end if
end if
if (knd/=1) then
	if (use_QP>1) then
		call SPHY_QP(lmax,z,nm,SBessel2)
	else
		call SPHY(lmax,z,nm,SBessel2)
	end if
	if (nm<lmax) then
		maxNumber=dmax1(SBessel2(nm),1d300)
		if (SBessel2(nm)<0d0) maxNumber=-maxNumber
		do n=nm+1,lmax
			SBessel2(n)=maxNumber
		end do
	end if
end if
return
end

subroutine ListOfPrimes(primes,n)
implicit none
integer n,primes(n),primes_sz
parameter (primes_sz=10000)
integer list(primes_sz) /&
      2,     3,     5,     7,    11,    13,    17,    19,    23,    29,&
     31,    37,    41,    43,    47,    53,    59,    61,    67,    71,&
     73,    79,    83,    89,    97,   101,   103,   107,   109,   113,&
    127,   131,   137,   139,   149,   151,   157,   163,   167,   173,&
    179,   181,   191,   193,   197,   199,   211,   223,   227,   229,&
    233,   239,   241,   251,   257,   263,   269,   271,   277,   281,&
    283,   293,   307,   311,   313,   317,   331,   337,   347,   349,&
    353,   359,   367,   373,   379,   383,   389,   397,   401,   409,&
    419,   421,   431,   433,   439,   443,   449,   457,   461,   463,&
    467,   479,   487,   491,   499,   503,   509,   521,   523,   541,&
    547,   557,   563,   569,   571,   577,   587,   593,   599,   601,&
    607,   613,   617,   619,   631,   641,   643,   647,   653,   659,&
    661,   673,   677,   683,   691,   701,   709,   719,   727,   733,&
    739,   743,   751,   757,   761,   769,   773,   787,   797,   809,&
    811,   821,   823,   827,   829,   839,   853,   857,   859,   863,&
    877,   881,   883,   887,   907,   911,   919,   929,   937,   941,&
    947,   953,   967,   971,   977,   983,   991,   997,  1009,  1013,&
   1019,  1021,  1031,  1033,  1039,  1049,  1051,  1061,  1063,  1069,&
   1087,  1091,  1093,  1097,  1103,  1109,  1117,  1123,  1129,  1151,&
   1153,  1163,  1171,  1181,  1187,  1193,  1201,  1213,  1217,  1223,&
   1229,  1231,  1237,  1249,  1259,  1277,  1279,  1283,  1289,  1291,&
   1297,  1301,  1303,  1307,  1319,  1321,  1327,  1361,  1367,  1373,&
   1381,  1399,  1409,  1423,  1427,  1429,  1433,  1439,  1447,  1451,&
   1453,  1459,  1471,  1481,  1483,  1487,  1489,  1493,  1499,  1511,&
   1523,  1531,  1543,  1549,  1553,  1559,  1567,  1571,  1579,  1583,&
   1597,  1601,  1607,  1609,  1613,  1619,  1621,  1627,  1637,  1657,&
   1663,  1667,  1669,  1693,  1697,  1699,  1709,  1721,  1723,  1733,&
   1741,  1747,  1753,  1759,  1777,  1783,  1787,  1789,  1801,  1811,&
   1823,  1831,  1847,  1861,  1867,  1871,  1873,  1877,  1879,  1889,&
   1901,  1907,  1913,  1931,  1933,  1949,  1951,  1973,  1979,  1987,&
   1993,  1997,  1999,  2003,  2011,  2017,  2027,  2029,  2039,  2053,&
   2063,  2069,  2081,  2083,  2087,  2089,  2099,  2111,  2113,  2129,&
   2131,  2137,  2141,  2143,  2153,  2161,  2179,  2203,  2207,  2213,&
   2221,  2237,  2239,  2243,  2251,  2267,  2269,  2273,  2281,  2287,&
   2293,  2297,  2309,  2311,  2333,  2339,  2341,  2347,  2351,  2357,&
   2371,  2377,  2381,  2383,  2389,  2393,  2399,  2411,  2417,  2423,&
   2437,  2441,  2447,  2459,  2467,  2473,  2477,  2503,  2521,  2531,&
   2539,  2543,  2549,  2551,  2557,  2579,  2591,  2593,  2609,  2617,&
   2621,  2633,  2647,  2657,  2659,  2663,  2671,  2677,  2683,  2687,&
   2689,  2693,  2699,  2707,  2711,  2713,  2719,  2729,  2731,  2741,&
   2749,  2753,  2767,  2777,  2789,  2791,  2797,  2801,  2803,  2819,&
   2833,  2837,  2843,  2851,  2857,  2861,  2879,  2887,  2897,  2903,&
   2909,  2917,  2927,  2939,  2953,  2957,  2963,  2969,  2971,  2999,&
   3001,  3011,  3019,  3023,  3037,  3041,  3049,  3061,  3067,  3079,&
   3083,  3089,  3109,  3119,  3121,  3137,  3163,  3167,  3169,  3181,&
   3187,  3191,  3203,  3209,  3217,  3221,  3229,  3251,  3253,  3257,&
   3259,  3271,  3299,  3301,  3307,  3313,  3319,  3323,  3329,  3331,&
   3343,  3347,  3359,  3361,  3371,  3373,  3389,  3391,  3407,  3413,&
   3433,  3449,  3457,  3461,  3463,  3467,  3469,  3491,  3499,  3511,&
   3517,  3527,  3529,  3533,  3539,  3541,  3547,  3557,  3559,  3571,&
   3581,  3583,  3593,  3607,  3613,  3617,  3623,  3631,  3637,  3643,&
   3659,  3671,  3673,  3677,  3691,  3697,  3701,  3709,  3719,  3727,&
   3733,  3739,  3761,  3767,  3769,  3779,  3793,  3797,  3803,  3821,&
   3823,  3833,  3847,  3851,  3853,  3863,  3877,  3881,  3889,  3907,&
   3911,  3917,  3919,  3923,  3929,  3931,  3943,  3947,  3967,  3989,&
   4001,  4003,  4007,  4013,  4019,  4021,  4027,  4049,  4051,  4057,&
   4073,  4079,  4091,  4093,  4099,  4111,  4127,  4129,  4133,  4139,&
   4153,  4157,  4159,  4177,  4201,  4211,  4217,  4219,  4229,  4231,&
   4241,  4243,  4253,  4259,  4261,  4271,  4273,  4283,  4289,  4297,&
   4327,  4337,  4339,  4349,  4357,  4363,  4373,  4391,  4397,  4409,&
   4421,  4423,  4441,  4447,  4451,  4457,  4463,  4481,  4483,  4493,&
   4507,  4513,  4517,  4519,  4523,  4547,  4549,  4561,  4567,  4583,&
   4591,  4597,  4603,  4621,  4637,  4639,  4643,  4649,  4651,  4657,&
   4663,  4673,  4679,  4691,  4703,  4721,  4723,  4729,  4733,  4751,&
   4759,  4783,  4787,  4789,  4793,  4799,  4801,  4813,  4817,  4831,&
   4861,  4871,  4877,  4889,  4903,  4909,  4919,  4931,  4933,  4937,&
   4943,  4951,  4957,  4967,  4969,  4973,  4987,  4993,  4999,  5003,&
   5009,  5011,  5021,  5023,  5039,  5051,  5059,  5077,  5081,  5087,&
   5099,  5101,  5107,  5113,  5119,  5147,  5153,  5167,  5171,  5179,&
   5189,  5197,  5209,  5227,  5231,  5233,  5237,  5261,  5273,  5279,&
   5281,  5297,  5303,  5309,  5323,  5333,  5347,  5351,  5381,  5387,&
   5393,  5399,  5407,  5413,  5417,  5419,  5431,  5437,  5441,  5443,&
   5449,  5471,  5477,  5479,  5483,  5501,  5503,  5507,  5519,  5521,&
   5527,  5531,  5557,  5563,  5569,  5573,  5581,  5591,  5623,  5639,&
   5641,  5647,  5651,  5653,  5657,  5659,  5669,  5683,  5689,  5693,&
   5701,  5711,  5717,  5737,  5741,  5743,  5749,  5779,  5783,  5791,&
   5801,  5807,  5813,  5821,  5827,  5839,  5843,  5849,  5851,  5857,&
   5861,  5867,  5869,  5879,  5881,  5897,  5903,  5923,  5927,  5939,&
   5953,  5981,  5987,  6007,  6011,  6029,  6037,  6043,  6047,  6053,&
   6067,  6073,  6079,  6089,  6091,  6101,  6113,  6121,  6131,  6133,&
   6143,  6151,  6163,  6173,  6197,  6199,  6203,  6211,  6217,  6221,&
   6229,  6247,  6257,  6263,  6269,  6271,  6277,  6287,  6299,  6301,&
   6311,  6317,  6323,  6329,  6337,  6343,  6353,  6359,  6361,  6367,&
   6373,  6379,  6389,  6397,  6421,  6427,  6449,  6451,  6469,  6473,&
   6481,  6491,  6521,  6529,  6547,  6551,  6553,  6563,  6569,  6571,&
   6577,  6581,  6599,  6607,  6619,  6637,  6653,  6659,  6661,  6673,&
   6679,  6689,  6691,  6701,  6703,  6709,  6719,  6733,  6737,  6761,&
   6763,  6779,  6781,  6791,  6793,  6803,  6823,  6827,  6829,  6833,&
   6841,  6857,  6863,  6869,  6871,  6883,  6899,  6907,  6911,  6917,&
   6947,  6949,  6959,  6961,  6967,  6971,  6977,  6983,  6991,  6997,&
   7001,  7013,  7019,  7027,  7039,  7043,  7057,  7069,  7079,  7103,&
   7109,  7121,  7127,  7129,  7151,  7159,  7177,  7187,  7193,  7207,&
   7211,  7213,  7219,  7229,  7237,  7243,  7247,  7253,  7283,  7297,&
   7307,  7309,  7321,  7331,  7333,  7349,  7351,  7369,  7393,  7411,&
   7417,  7433,  7451,  7457,  7459,  7477,  7481,  7487,  7489,  7499,&
   7507,  7517,  7523,  7529,  7537,  7541,  7547,  7549,  7559,  7561,&
   7573,  7577,  7583,  7589,  7591,  7603,  7607,  7621,  7639,  7643,&
   7649,  7669,  7673,  7681,  7687,  7691,  7699,  7703,  7717,  7723,&
   7727,  7741,  7753,  7757,  7759,  7789,  7793,  7817,  7823,  7829,&
   7841,  7853,  7867,  7873,  7877,  7879,  7883,  7901,  7907,  7919,&
   7927,  7933,  7937,  7949,  7951,  7963,  7993,  8009,  8011,  8017,&
   8039,  8053,  8059,  8069,  8081,  8087,  8089,  8093,  8101,  8111,&
   8117,  8123,  8147,  8161,  8167,  8171,  8179,  8191,  8209,  8219,&
   8221,  8231,  8233,  8237,  8243,  8263,  8269,  8273,  8287,  8291,&
   8293,  8297,  8311,  8317,  8329,  8353,  8363,  8369,  8377,  8387,&
   8389,  8419,  8423,  8429,  8431,  8443,  8447,  8461,  8467,  8501,&
   8513,  8521,  8527,  8537,  8539,  8543,  8563,  8573,  8581,  8597,&
   8599,  8609,  8623,  8627,  8629,  8641,  8647,  8663,  8669,  8677,&
   8681,  8689,  8693,  8699,  8707,  8713,  8719,  8731,  8737,  8741,&
   8747,  8753,  8761,  8779,  8783,  8803,  8807,  8819,  8821,  8831,&
   8837,  8839,  8849,  8861,  8863,  8867,  8887,  8893,  8923,  8929,&
   8933,  8941,  8951,  8963,  8969,  8971,  8999,  9001,  9007,  9011,&
   9013,  9029,  9041,  9043,  9049,  9059,  9067,  9091,  9103,  9109,&
   9127,  9133,  9137,  9151,  9157,  9161,  9173,  9181,  9187,  9199,&
   9203,  9209,  9221,  9227,  9239,  9241,  9257,  9277,  9281,  9283,&
   9293,  9311,  9319,  9323,  9337,  9341,  9343,  9349,  9371,  9377,&
   9391,  9397,  9403,  9413,  9419,  9421,  9431,  9433,  9437,  9439,&
   9461,  9463,  9467,  9473,  9479,  9491,  9497,  9511,  9521,  9533,&
   9539,  9547,  9551,  9587,  9601,  9613,  9619,  9623,  9629,  9631,&
   9643,  9649,  9661,  9677,  9679,  9689,  9697,  9719,  9721,  9733,&
   9739,  9743,  9749,  9767,  9769,  9781,  9787,  9791,  9803,  9811,&
   9817,  9829,  9833,  9839,  9851,  9857,  9859,  9871,  9883,  9887,&
   9901,  9907,  9923,  9929,  9931,  9941,  9949,  9967,  9973, 10007,&
  10009, 10037, 10039, 10061, 10067, 10069, 10079, 10091, 10093, 10099,&
  10103, 10111, 10133, 10139, 10141, 10151, 10159, 10163, 10169, 10177,&
  10181, 10193, 10211, 10223, 10243, 10247, 10253, 10259, 10267, 10271,&
  10273, 10289, 10301, 10303, 10313, 10321, 10331, 10333, 10337, 10343,&
  10357, 10369, 10391, 10399, 10427, 10429, 10433, 10453, 10457, 10459,&
  10463, 10477, 10487, 10499, 10501, 10513, 10529, 10531, 10559, 10567,&
  10589, 10597, 10601, 10607, 10613, 10627, 10631, 10639, 10651, 10657,&
  10663, 10667, 10687, 10691, 10709, 10711, 10723, 10729, 10733, 10739,&
  10753, 10771, 10781, 10789, 10799, 10831, 10837, 10847, 10853, 10859,&
  10861, 10867, 10883, 10889, 10891, 10903, 10909, 10937, 10939, 10949,&
  10957, 10973, 10979, 10987, 10993, 11003, 11027, 11047, 11057, 11059,&
  11069, 11071, 11083, 11087, 11093, 11113, 11117, 11119, 11131, 11149,&
  11159, 11161, 11171, 11173, 11177, 11197, 11213, 11239, 11243, 11251,&
  11257, 11261, 11273, 11279, 11287, 11299, 11311, 11317, 11321, 11329,&
  11351, 11353, 11369, 11383, 11393, 11399, 11411, 11423, 11437, 11443,&
  11447, 11467, 11471, 11483, 11489, 11491, 11497, 11503, 11519, 11527,&
  11549, 11551, 11579, 11587, 11593, 11597, 11617, 11621, 11633, 11657,&
  11677, 11681, 11689, 11699, 11701, 11717, 11719, 11731, 11743, 11777,&
  11779, 11783, 11789, 11801, 11807, 11813, 11821, 11827, 11831, 11833,&
  11839, 11863, 11867, 11887, 11897, 11903, 11909, 11923, 11927, 11933,&
  11939, 11941, 11953, 11959, 11969, 11971, 11981, 11987, 12007, 12011,&
  12037, 12041, 12043, 12049, 12071, 12073, 12097, 12101, 12107, 12109,&
  12113, 12119, 12143, 12149, 12157, 12161, 12163, 12197, 12203, 12211,&
  12227, 12239, 12241, 12251, 12253, 12263, 12269, 12277, 12281, 12289,&
  12301, 12323, 12329, 12343, 12347, 12373, 12377, 12379, 12391, 12401,&
  12409, 12413, 12421, 12433, 12437, 12451, 12457, 12473, 12479, 12487,&
  12491, 12497, 12503, 12511, 12517, 12527, 12539, 12541, 12547, 12553,&
  12569, 12577, 12583, 12589, 12601, 12611, 12613, 12619, 12637, 12641,&
  12647, 12653, 12659, 12671, 12689, 12697, 12703, 12713, 12721, 12739,&
  12743, 12757, 12763, 12781, 12791, 12799, 12809, 12821, 12823, 12829,&
  12841, 12853, 12889, 12893, 12899, 12907, 12911, 12917, 12919, 12923,&
  12941, 12953, 12959, 12967, 12973, 12979, 12983, 13001, 13003, 13007,&
  13009, 13033, 13037, 13043, 13049, 13063, 13093, 13099, 13103, 13109,&
  13121, 13127, 13147, 13151, 13159, 13163, 13171, 13177, 13183, 13187,&
  13217, 13219, 13229, 13241, 13249, 13259, 13267, 13291, 13297, 13309,&
  13313, 13327, 13331, 13337, 13339, 13367, 13381, 13397, 13399, 13411,&
  13417, 13421, 13441, 13451, 13457, 13463, 13469, 13477, 13487, 13499,&
  13513, 13523, 13537, 13553, 13567, 13577, 13591, 13597, 13613, 13619,&
  13627, 13633, 13649, 13669, 13679, 13681, 13687, 13691, 13693, 13697,&
  13709, 13711, 13721, 13723, 13729, 13751, 13757, 13759, 13763, 13781,&
  13789, 13799, 13807, 13829, 13831, 13841, 13859, 13873, 13877, 13879,&
  13883, 13901, 13903, 13907, 13913, 13921, 13931, 13933, 13963, 13967,&
  13997, 13999, 14009, 14011, 14029, 14033, 14051, 14057, 14071, 14081,&
  14083, 14087, 14107, 14143, 14149, 14153, 14159, 14173, 14177, 14197,&
  14207, 14221, 14243, 14249, 14251, 14281, 14293, 14303, 14321, 14323,&
  14327, 14341, 14347, 14369, 14387, 14389, 14401, 14407, 14411, 14419,&
  14423, 14431, 14437, 14447, 14449, 14461, 14479, 14489, 14503, 14519,&
  14533, 14537, 14543, 14549, 14551, 14557, 14561, 14563, 14591, 14593,&
  14621, 14627, 14629, 14633, 14639, 14653, 14657, 14669, 14683, 14699,&
  14713, 14717, 14723, 14731, 14737, 14741, 14747, 14753, 14759, 14767,&
  14771, 14779, 14783, 14797, 14813, 14821, 14827, 14831, 14843, 14851,&
  14867, 14869, 14879, 14887, 14891, 14897, 14923, 14929, 14939, 14947,&
  14951, 14957, 14969, 14983, 15013, 15017, 15031, 15053, 15061, 15073,&
  15077, 15083, 15091, 15101, 15107, 15121, 15131, 15137, 15139, 15149,&
  15161, 15173, 15187, 15193, 15199, 15217, 15227, 15233, 15241, 15259,&
  15263, 15269, 15271, 15277, 15287, 15289, 15299, 15307, 15313, 15319,&
  15329, 15331, 15349, 15359, 15361, 15373, 15377, 15383, 15391, 15401,&
  15413, 15427, 15439, 15443, 15451, 15461, 15467, 15473, 15493, 15497,&
  15511, 15527, 15541, 15551, 15559, 15569, 15581, 15583, 15601, 15607,&
  15619, 15629, 15641, 15643, 15647, 15649, 15661, 15667, 15671, 15679,&
  15683, 15727, 15731, 15733, 15737, 15739, 15749, 15761, 15767, 15773,&
  15787, 15791, 15797, 15803, 15809, 15817, 15823, 15859, 15877, 15881,&
  15887, 15889, 15901, 15907, 15913, 15919, 15923, 15937, 15959, 15971,&
  15973, 15991, 16001, 16007, 16033, 16057, 16061, 16063, 16067, 16069,&
  16073, 16087, 16091, 16097, 16103, 16111, 16127, 16139, 16141, 16183,&
  16187, 16189, 16193, 16217, 16223, 16229, 16231, 16249, 16253, 16267,&
  16273, 16301, 16319, 16333, 16339, 16349, 16361, 16363, 16369, 16381,&
  16411, 16417, 16421, 16427, 16433, 16447, 16451, 16453, 16477, 16481,&
  16487, 16493, 16519, 16529, 16547, 16553, 16561, 16567, 16573, 16603,&
  16607, 16619, 16631, 16633, 16649, 16651, 16657, 16661, 16673, 16691,&
  16693, 16699, 16703, 16729, 16741, 16747, 16759, 16763, 16787, 16811,&
  16823, 16829, 16831, 16843, 16871, 16879, 16883, 16889, 16901, 16903,&
  16921, 16927, 16931, 16937, 16943, 16963, 16979, 16981, 16987, 16993,&
  17011, 17021, 17027, 17029, 17033, 17041, 17047, 17053, 17077, 17093,&
  17099, 17107, 17117, 17123, 17137, 17159, 17167, 17183, 17189, 17191,&
  17203, 17207, 17209, 17231, 17239, 17257, 17291, 17293, 17299, 17317,&
  17321, 17327, 17333, 17341, 17351, 17359, 17377, 17383, 17387, 17389,&
  17393, 17401, 17417, 17419, 17431, 17443, 17449, 17467, 17471, 17477,&
  17483, 17489, 17491, 17497, 17509, 17519, 17539, 17551, 17569, 17573,&
  17579, 17581, 17597, 17599, 17609, 17623, 17627, 17657, 17659, 17669,&
  17681, 17683, 17707, 17713, 17729, 17737, 17747, 17749, 17761, 17783,&
  17789, 17791, 17807, 17827, 17837, 17839, 17851, 17863, 17881, 17891,&
  17903, 17909, 17911, 17921, 17923, 17929, 17939, 17957, 17959, 17971,&
  17977, 17981, 17987, 17989, 18013, 18041, 18043, 18047, 18049, 18059,&
  18061, 18077, 18089, 18097, 18119, 18121, 18127, 18131, 18133, 18143,&
  18149, 18169, 18181, 18191, 18199, 18211, 18217, 18223, 18229, 18233,&
  18251, 18253, 18257, 18269, 18287, 18289, 18301, 18307, 18311, 18313,&
  18329, 18341, 18353, 18367, 18371, 18379, 18397, 18401, 18413, 18427,&
  18433, 18439, 18443, 18451, 18457, 18461, 18481, 18493, 18503, 18517,&
  18521, 18523, 18539, 18541, 18553, 18583, 18587, 18593, 18617, 18637,&
  18661, 18671, 18679, 18691, 18701, 18713, 18719, 18731, 18743, 18749,&
  18757, 18773, 18787, 18793, 18797, 18803, 18839, 18859, 18869, 18899,&
  18911, 18913, 18917, 18919, 18947, 18959, 18973, 18979, 19001, 19009,&
  19013, 19031, 19037, 19051, 19069, 19073, 19079, 19081, 19087, 19121,&
  19139, 19141, 19157, 19163, 19181, 19183, 19207, 19211, 19213, 19219,&
  19231, 19237, 19249, 19259, 19267, 19273, 19289, 19301, 19309, 19319,&
  19333, 19373, 19379, 19381, 19387, 19391, 19403, 19417, 19421, 19423,&
  19427, 19429, 19433, 19441, 19447, 19457, 19463, 19469, 19471, 19477,&
  19483, 19489, 19501, 19507, 19531, 19541, 19543, 19553, 19559, 19571,&
  19577, 19583, 19597, 19603, 19609, 19661, 19681, 19687, 19697, 19699,&
  19709, 19717, 19727, 19739, 19751, 19753, 19759, 19763, 19777, 19793,&
  19801, 19813, 19819, 19841, 19843, 19853, 19861, 19867, 19889, 19891,&
  19913, 19919, 19927, 19937, 19949, 19961, 19963, 19973, 19979, 19991,&
  19993, 19997, 20011, 20021, 20023, 20029, 20047, 20051, 20063, 20071,&
  20089, 20101, 20107, 20113, 20117, 20123, 20129, 20143, 20147, 20149,&
  20161, 20173, 20177, 20183, 20201, 20219, 20231, 20233, 20249, 20261,&
  20269, 20287, 20297, 20323, 20327, 20333, 20341, 20347, 20353, 20357,&
  20359, 20369, 20389, 20393, 20399, 20407, 20411, 20431, 20441, 20443,&
  20477, 20479, 20483, 20507, 20509, 20521, 20533, 20543, 20549, 20551,&
  20563, 20593, 20599, 20611, 20627, 20639, 20641, 20663, 20681, 20693,&
  20707, 20717, 20719, 20731, 20743, 20747, 20749, 20753, 20759, 20771,&
  20773, 20789, 20807, 20809, 20849, 20857, 20873, 20879, 20887, 20897,&
  20899, 20903, 20921, 20929, 20939, 20947, 20959, 20963, 20981, 20983,&
  21001, 21011, 21013, 21017, 21019, 21023, 21031, 21059, 21061, 21067,&
  21089, 21101, 21107, 21121, 21139, 21143, 21149, 21157, 21163, 21169,&
  21179, 21187, 21191, 21193, 21211, 21221, 21227, 21247, 21269, 21277,&
  21283, 21313, 21317, 21319, 21323, 21341, 21347, 21377, 21379, 21383,&
  21391, 21397, 21401, 21407, 21419, 21433, 21467, 21481, 21487, 21491,&
  21493, 21499, 21503, 21517, 21521, 21523, 21529, 21557, 21559, 21563,&
  21569, 21577, 21587, 21589, 21599, 21601, 21611, 21613, 21617, 21647,&
  21649, 21661, 21673, 21683, 21701, 21713, 21727, 21737, 21739, 21751,&
  21757, 21767, 21773, 21787, 21799, 21803, 21817, 21821, 21839, 21841,&
  21851, 21859, 21863, 21871, 21881, 21893, 21911, 21929, 21937, 21943,&
  21961, 21977, 21991, 21997, 22003, 22013, 22027, 22031, 22037, 22039,&
  22051, 22063, 22067, 22073, 22079, 22091, 22093, 22109, 22111, 22123,&
  22129, 22133, 22147, 22153, 22157, 22159, 22171, 22189, 22193, 22229,&
  22247, 22259, 22271, 22273, 22277, 22279, 22283, 22291, 22303, 22307,&
  22343, 22349, 22367, 22369, 22381, 22391, 22397, 22409, 22433, 22441,&
  22447, 22453, 22469, 22481, 22483, 22501, 22511, 22531, 22541, 22543,&
  22549, 22567, 22571, 22573, 22613, 22619, 22621, 22637, 22639, 22643,&
  22651, 22669, 22679, 22691, 22697, 22699, 22709, 22717, 22721, 22727,&
  22739, 22741, 22751, 22769, 22777, 22783, 22787, 22807, 22811, 22817,&
  22853, 22859, 22861, 22871, 22877, 22901, 22907, 22921, 22937, 22943,&
  22961, 22963, 22973, 22993, 23003, 23011, 23017, 23021, 23027, 23029,&
  23039, 23041, 23053, 23057, 23059, 23063, 23071, 23081, 23087, 23099,&
  23117, 23131, 23143, 23159, 23167, 23173, 23189, 23197, 23201, 23203,&
  23209, 23227, 23251, 23269, 23279, 23291, 23293, 23297, 23311, 23321,&
  23327, 23333, 23339, 23357, 23369, 23371, 23399, 23417, 23431, 23447,&
  23459, 23473, 23497, 23509, 23531, 23537, 23539, 23549, 23557, 23561,&
  23563, 23567, 23581, 23593, 23599, 23603, 23609, 23623, 23627, 23629,&
  23633, 23663, 23669, 23671, 23677, 23687, 23689, 23719, 23741, 23743,&
  23747, 23753, 23761, 23767, 23773, 23789, 23801, 23813, 23819, 23827,&
  23831, 23833, 23857, 23869, 23873, 23879, 23887, 23893, 23899, 23909,&
  23911, 23917, 23929, 23957, 23971, 23977, 23981, 23993, 24001, 24007,&
  24019, 24023, 24029, 24043, 24049, 24061, 24071, 24077, 24083, 24091,&
  24097, 24103, 24107, 24109, 24113, 24121, 24133, 24137, 24151, 24169,&
  24179, 24181, 24197, 24203, 24223, 24229, 24239, 24247, 24251, 24281,&
  24317, 24329, 24337, 24359, 24371, 24373, 24379, 24391, 24407, 24413,&
  24419, 24421, 24439, 24443, 24469, 24473, 24481, 24499, 24509, 24517,&
  24527, 24533, 24547, 24551, 24571, 24593, 24611, 24623, 24631, 24659,&
  24671, 24677, 24683, 24691, 24697, 24709, 24733, 24749, 24763, 24767,&
  24781, 24793, 24799, 24809, 24821, 24841, 24847, 24851, 24859, 24877,&
  24889, 24907, 24917, 24919, 24923, 24943, 24953, 24967, 24971, 24977,&
  24979, 24989, 25013, 25031, 25033, 25037, 25057, 25073, 25087, 25097,&
  25111, 25117, 25121, 25127, 25147, 25153, 25163, 25169, 25171, 25183,&
  25189, 25219, 25229, 25237, 25243, 25247, 25253, 25261, 25301, 25303,&
  25307, 25309, 25321, 25339, 25343, 25349, 25357, 25367, 25373, 25391,&
  25409, 25411, 25423, 25439, 25447, 25453, 25457, 25463, 25469, 25471,&
  25523, 25537, 25541, 25561, 25577, 25579, 25583, 25589, 25601, 25603,&
  25609, 25621, 25633, 25639, 25643, 25657, 25667, 25673, 25679, 25693,&
  25703, 25717, 25733, 25741, 25747, 25759, 25763, 25771, 25793, 25799,&
  25801, 25819, 25841, 25847, 25849, 25867, 25873, 25889, 25903, 25913,&
  25919, 25931, 25933, 25939, 25943, 25951, 25969, 25981, 25997, 25999,&
  26003, 26017, 26021, 26029, 26041, 26053, 26083, 26099, 26107, 26111,&
  26113, 26119, 26141, 26153, 26161, 26171, 26177, 26183, 26189, 26203,&
  26209, 26227, 26237, 26249, 26251, 26261, 26263, 26267, 26293, 26297,&
  26309, 26317, 26321, 26339, 26347, 26357, 26371, 26387, 26393, 26399,&
  26407, 26417, 26423, 26431, 26437, 26449, 26459, 26479, 26489, 26497,&
  26501, 26513, 26539, 26557, 26561, 26573, 26591, 26597, 26627, 26633,&
  26641, 26647, 26669, 26681, 26683, 26687, 26693, 26699, 26701, 26711,&
  26713, 26717, 26723, 26729, 26731, 26737, 26759, 26777, 26783, 26801,&
  26813, 26821, 26833, 26839, 26849, 26861, 26863, 26879, 26881, 26891,&
  26893, 26903, 26921, 26927, 26947, 26951, 26953, 26959, 26981, 26987,&
  26993, 27011, 27017, 27031, 27043, 27059, 27061, 27067, 27073, 27077,&
  27091, 27103, 27107, 27109, 27127, 27143, 27179, 27191, 27197, 27211,&
  27239, 27241, 27253, 27259, 27271, 27277, 27281, 27283, 27299, 27329,&
  27337, 27361, 27367, 27397, 27407, 27409, 27427, 27431, 27437, 27449,&
  27457, 27479, 27481, 27487, 27509, 27527, 27529, 27539, 27541, 27551,&
  27581, 27583, 27611, 27617, 27631, 27647, 27653, 27673, 27689, 27691,&
  27697, 27701, 27733, 27737, 27739, 27743, 27749, 27751, 27763, 27767,&
  27773, 27779, 27791, 27793, 27799, 27803, 27809, 27817, 27823, 27827,&
  27847, 27851, 27883, 27893, 27901, 27917, 27919, 27941, 27943, 27947,&
  27953, 27961, 27967, 27983, 27997, 28001, 28019, 28027, 28031, 28051,&
  28057, 28069, 28081, 28087, 28097, 28099, 28109, 28111, 28123, 28151,&
  28163, 28181, 28183, 28201, 28211, 28219, 28229, 28277, 28279, 28283,&
  28289, 28297, 28307, 28309, 28319, 28349, 28351, 28387, 28393, 28403,&
  28409, 28411, 28429, 28433, 28439, 28447, 28463, 28477, 28493, 28499,&
  28513, 28517, 28537, 28541, 28547, 28549, 28559, 28571, 28573, 28579,&
  28591, 28597, 28603, 28607, 28619, 28621, 28627, 28631, 28643, 28649,&
  28657, 28661, 28663, 28669, 28687, 28697, 28703, 28711, 28723, 28729,&
  28751, 28753, 28759, 28771, 28789, 28793, 28807, 28813, 28817, 28837,&
  28843, 28859, 28867, 28871, 28879, 28901, 28909, 28921, 28927, 28933,&
  28949, 28961, 28979, 29009, 29017, 29021, 29023, 29027, 29033, 29059,&
  29063, 29077, 29101, 29123, 29129, 29131, 29137, 29147, 29153, 29167,&
  29173, 29179, 29191, 29201, 29207, 29209, 29221, 29231, 29243, 29251,&
  29269, 29287, 29297, 29303, 29311, 29327, 29333, 29339, 29347, 29363,&
  29383, 29387, 29389, 29399, 29401, 29411, 29423, 29429, 29437, 29443,&
  29453, 29473, 29483, 29501, 29527, 29531, 29537, 29567, 29569, 29573,&
  29581, 29587, 29599, 29611, 29629, 29633, 29641, 29663, 29669, 29671,&
  29683, 29717, 29723, 29741, 29753, 29759, 29761, 29789, 29803, 29819,&
  29833, 29837, 29851, 29863, 29867, 29873, 29879, 29881, 29917, 29921,&
  29927, 29947, 29959, 29983, 29989, 30011, 30013, 30029, 30047, 30059,&
  30071, 30089, 30091, 30097, 30103, 30109, 30113, 30119, 30133, 30137,&
  30139, 30161, 30169, 30181, 30187, 30197, 30203, 30211, 30223, 30241,&
  30253, 30259, 30269, 30271, 30293, 30307, 30313, 30319, 30323, 30341,&
  30347, 30367, 30389, 30391, 30403, 30427, 30431, 30449, 30467, 30469,&
  30491, 30493, 30497, 30509, 30517, 30529, 30539, 30553, 30557, 30559,&
  30577, 30593, 30631, 30637, 30643, 30649, 30661, 30671, 30677, 30689,&
  30697, 30703, 30707, 30713, 30727, 30757, 30763, 30773, 30781, 30803,&
  30809, 30817, 30829, 30839, 30841, 30851, 30853, 30859, 30869, 30871,&
  30881, 30893, 30911, 30931, 30937, 30941, 30949, 30971, 30977, 30983,&
  31013, 31019, 31033, 31039, 31051, 31063, 31069, 31079, 31081, 31091,&
  31121, 31123, 31139, 31147, 31151, 31153, 31159, 31177, 31181, 31183,&
  31189, 31193, 31219, 31223, 31231, 31237, 31247, 31249, 31253, 31259,&
  31267, 31271, 31277, 31307, 31319, 31321, 31327, 31333, 31337, 31357,&
  31379, 31387, 31391, 31393, 31397, 31469, 31477, 31481, 31489, 31511,&
  31513, 31517, 31531, 31541, 31543, 31547, 31567, 31573, 31583, 31601,&
  31607, 31627, 31643, 31649, 31657, 31663, 31667, 31687, 31699, 31721,&
  31723, 31727, 31729, 31741, 31751, 31769, 31771, 31793, 31799, 31817,&
  31847, 31849, 31859, 31873, 31883, 31891, 31907, 31957, 31963, 31973,&
  31981, 31991, 32003, 32009, 32027, 32029, 32051, 32057, 32059, 32063,&
  32069, 32077, 32083, 32089, 32099, 32117, 32119, 32141, 32143, 32159,&
  32173, 32183, 32189, 32191, 32203, 32213, 32233, 32237, 32251, 32257,&
  32261, 32297, 32299, 32303, 32309, 32321, 32323, 32327, 32341, 32353,&
  32359, 32363, 32369, 32371, 32377, 32381, 32401, 32411, 32413, 32423,&
  32429, 32441, 32443, 32467, 32479, 32491, 32497, 32503, 32507, 32531,&
  32533, 32537, 32561, 32563, 32569, 32573, 32579, 32587, 32603, 32609,&
  32611, 32621, 32633, 32647, 32653, 32687, 32693, 32707, 32713, 32717,&
  32719, 32749, 32771, 32779, 32783, 32789, 32797, 32801, 32803, 32831,&
  32833, 32839, 32843, 32869, 32887, 32909, 32911, 32917, 32933, 32939,&
  32941, 32957, 32969, 32971, 32983, 32987, 32993, 32999, 33013, 33023,&
  33029, 33037, 33049, 33053, 33071, 33073, 33083, 33091, 33107, 33113,&
  33119, 33149, 33151, 33161, 33179, 33181, 33191, 33199, 33203, 33211,&
  33223, 33247, 33287, 33289, 33301, 33311, 33317, 33329, 33331, 33343,&
  33347, 33349, 33353, 33359, 33377, 33391, 33403, 33409, 33413, 33427,&
  33457, 33461, 33469, 33479, 33487, 33493, 33503, 33521, 33529, 33533,&
  33547, 33563, 33569, 33577, 33581, 33587, 33589, 33599, 33601, 33613,&
  33617, 33619, 33623, 33629, 33637, 33641, 33647, 33679, 33703, 33713,&
  33721, 33739, 33749, 33751, 33757, 33767, 33769, 33773, 33791, 33797,&
  33809, 33811, 33827, 33829, 33851, 33857, 33863, 33871, 33889, 33893,&
  33911, 33923, 33931, 33937, 33941, 33961, 33967, 33997, 34019, 34031,&
  34033, 34039, 34057, 34061, 34123, 34127, 34129, 34141, 34147, 34157,&
  34159, 34171, 34183, 34211, 34213, 34217, 34231, 34253, 34259, 34261,&
  34267, 34273, 34283, 34297, 34301, 34303, 34313, 34319, 34327, 34337,&
  34351, 34361, 34367, 34369, 34381, 34403, 34421, 34429, 34439, 34457,&
  34469, 34471, 34483, 34487, 34499, 34501, 34511, 34513, 34519, 34537,&
  34543, 34549, 34583, 34589, 34591, 34603, 34607, 34613, 34631, 34649,&
  34651, 34667, 34673, 34679, 34687, 34693, 34703, 34721, 34729, 34739,&
  34747, 34757, 34759, 34763, 34781, 34807, 34819, 34841, 34843, 34847,&
  34849, 34871, 34877, 34883, 34897, 34913, 34919, 34939, 34949, 34961,&
  34963, 34981, 35023, 35027, 35051, 35053, 35059, 35069, 35081, 35083,&
  35089, 35099, 35107, 35111, 35117, 35129, 35141, 35149, 35153, 35159,&
  35171, 35201, 35221, 35227, 35251, 35257, 35267, 35279, 35281, 35291,&
  35311, 35317, 35323, 35327, 35339, 35353, 35363, 35381, 35393, 35401,&
  35407, 35419, 35423, 35437, 35447, 35449, 35461, 35491, 35507, 35509,&
  35521, 35527, 35531, 35533, 35537, 35543, 35569, 35573, 35591, 35593,&
  35597, 35603, 35617, 35671, 35677, 35729, 35731, 35747, 35753, 35759,&
  35771, 35797, 35801, 35803, 35809, 35831, 35837, 35839, 35851, 35863,&
  35869, 35879, 35897, 35899, 35911, 35923, 35933, 35951, 35963, 35969,&
  35977, 35983, 35993, 35999, 36007, 36011, 36013, 36017, 36037, 36061,&
  36067, 36073, 36083, 36097, 36107, 36109, 36131, 36137, 36151, 36161,&
  36187, 36191, 36209, 36217, 36229, 36241, 36251, 36263, 36269, 36277,&
  36293, 36299, 36307, 36313, 36319, 36341, 36343, 36353, 36373, 36383,&
  36389, 36433, 36451, 36457, 36467, 36469, 36473, 36479, 36493, 36497,&
  36523, 36527, 36529, 36541, 36551, 36559, 36563, 36571, 36583, 36587,&
  36599, 36607, 36629, 36637, 36643, 36653, 36671, 36677, 36683, 36691,&
  36697, 36709, 36713, 36721, 36739, 36749, 36761, 36767, 36779, 36781,&
  36787, 36791, 36793, 36809, 36821, 36833, 36847, 36857, 36871, 36877,&
  36887, 36899, 36901, 36913, 36919, 36923, 36929, 36931, 36943, 36947,&
  36973, 36979, 36997, 37003, 37013, 37019, 37021, 37039, 37049, 37057,&
  37061, 37087, 37097, 37117, 37123, 37139, 37159, 37171, 37181, 37189,&
  37199, 37201, 37217, 37223, 37243, 37253, 37273, 37277, 37307, 37309,&
  37313, 37321, 37337, 37339, 37357, 37361, 37363, 37369, 37379, 37397,&
  37409, 37423, 37441, 37447, 37463, 37483, 37489, 37493, 37501, 37507,&
  37511, 37517, 37529, 37537, 37547, 37549, 37561, 37567, 37571, 37573,&
  37579, 37589, 37591, 37607, 37619, 37633, 37643, 37649, 37657, 37663,&
  37691, 37693, 37699, 37717, 37747, 37781, 37783, 37799, 37811, 37813,&
  37831, 37847, 37853, 37861, 37871, 37879, 37889, 37897, 37907, 37951,&
  37957, 37963, 37967, 37987, 37991, 37993, 37997, 38011, 38039, 38047,&
  38053, 38069, 38083, 38113, 38119, 38149, 38153, 38167, 38177, 38183,&
  38189, 38197, 38201, 38219, 38231, 38237, 38239, 38261, 38273, 38281,&
  38287, 38299, 38303, 38317, 38321, 38327, 38329, 38333, 38351, 38371,&
  38377, 38393, 38431, 38447, 38449, 38453, 38459, 38461, 38501, 38543,&
  38557, 38561, 38567, 38569, 38593, 38603, 38609, 38611, 38629, 38639,&
  38651, 38653, 38669, 38671, 38677, 38693, 38699, 38707, 38711, 38713,&
  38723, 38729, 38737, 38747, 38749, 38767, 38783, 38791, 38803, 38821,&
  38833, 38839, 38851, 38861, 38867, 38873, 38891, 38903, 38917, 38921,&
  38923, 38933, 38953, 38959, 38971, 38977, 38993, 39019, 39023, 39041,&
  39043, 39047, 39079, 39089, 39097, 39103, 39107, 39113, 39119, 39133,&
  39139, 39157, 39161, 39163, 39181, 39191, 39199, 39209, 39217, 39227,&
  39229, 39233, 39239, 39241, 39251, 39293, 39301, 39313, 39317, 39323,&
  39341, 39343, 39359, 39367, 39371, 39373, 39383, 39397, 39409, 39419,&
  39439, 39443, 39451, 39461, 39499, 39503, 39509, 39511, 39521, 39541,&
  39551, 39563, 39569, 39581, 39607, 39619, 39623, 39631, 39659, 39667,&
  39671, 39679, 39703, 39709, 39719, 39727, 39733, 39749, 39761, 39769,&
  39779, 39791, 39799, 39821, 39827, 39829, 39839, 39841, 39847, 39857,&
  39863, 39869, 39877, 39883, 39887, 39901, 39929, 39937, 39953, 39971,&
  39979, 39983, 39989, 40009, 40013, 40031, 40037, 40039, 40063, 40087,&
  40093, 40099, 40111, 40123, 40127, 40129, 40151, 40153, 40163, 40169,&
  40177, 40189, 40193, 40213, 40231, 40237, 40241, 40253, 40277, 40283,&
  40289, 40343, 40351, 40357, 40361, 40387, 40423, 40427, 40429, 40433,&
  40459, 40471, 40483, 40487, 40493, 40499, 40507, 40519, 40529, 40531,&
  40543, 40559, 40577, 40583, 40591, 40597, 40609, 40627, 40637, 40639,&
  40693, 40697, 40699, 40709, 40739, 40751, 40759, 40763, 40771, 40787,&
  40801, 40813, 40819, 40823, 40829, 40841, 40847, 40849, 40853, 40867,&
  40879, 40883, 40897, 40903, 40927, 40933, 40939, 40949, 40961, 40973,&
  40993, 41011, 41017, 41023, 41039, 41047, 41051, 41057, 41077, 41081,&
  41113, 41117, 41131, 41141, 41143, 41149, 41161, 41177, 41179, 41183,&
  41189, 41201, 41203, 41213, 41221, 41227, 41231, 41233, 41243, 41257,&
  41263, 41269, 41281, 41299, 41333, 41341, 41351, 41357, 41381, 41387,&
  41389, 41399, 41411, 41413, 41443, 41453, 41467, 41479, 41491, 41507,&
  41513, 41519, 41521, 41539, 41543, 41549, 41579, 41593, 41597, 41603,&
  41609, 41611, 41617, 41621, 41627, 41641, 41647, 41651, 41659, 41669,&
  41681, 41687, 41719, 41729, 41737, 41759, 41761, 41771, 41777, 41801,&
  41809, 41813, 41843, 41849, 41851, 41863, 41879, 41887, 41893, 41897,&
  41903, 41911, 41927, 41941, 41947, 41953, 41957, 41959, 41969, 41981,&
  41983, 41999, 42013, 42017, 42019, 42023, 42043, 42061, 42071, 42073,&
  42083, 42089, 42101, 42131, 42139, 42157, 42169, 42179, 42181, 42187,&
  42193, 42197, 42209, 42221, 42223, 42227, 42239, 42257, 42281, 42283,&
  42293, 42299, 42307, 42323, 42331, 42337, 42349, 42359, 42373, 42379,&
  42391, 42397, 42403, 42407, 42409, 42433, 42437, 42443, 42451, 42457,&
  42461, 42463, 42467, 42473, 42487, 42491, 42499, 42509, 42533, 42557,&
  42569, 42571, 42577, 42589, 42611, 42641, 42643, 42649, 42667, 42677,&
  42683, 42689, 42697, 42701, 42703, 42709, 42719, 42727, 42737, 42743,&
  42751, 42767, 42773, 42787, 42793, 42797, 42821, 42829, 42839, 42841,&
  42853, 42859, 42863, 42899, 42901, 42923, 42929, 42937, 42943, 42953,&
  42961, 42967, 42979, 42989, 43003, 43013, 43019, 43037, 43049, 43051,&
  43063, 43067, 43093, 43103, 43117, 43133, 43151, 43159, 43177, 43189,&
  43201, 43207, 43223, 43237, 43261, 43271, 43283, 43291, 43313, 43319,&
  43321, 43331, 43391, 43397, 43399, 43403, 43411, 43427, 43441, 43451,&
  43457, 43481, 43487, 43499, 43517, 43541, 43543, 43573, 43577, 43579,&
  43591, 43597, 43607, 43609, 43613, 43627, 43633, 43649, 43651, 43661,&
  43669, 43691, 43711, 43717, 43721, 43753, 43759, 43777, 43781, 43783,&
  43787, 43789, 43793, 43801, 43853, 43867, 43889, 43891, 43913, 43933,&
  43943, 43951, 43961, 43963, 43969, 43973, 43987, 43991, 43997, 44017,&
  44021, 44027, 44029, 44041, 44053, 44059, 44071, 44087, 44089, 44101,&
  44111, 44119, 44123, 44129, 44131, 44159, 44171, 44179, 44189, 44201,&
  44203, 44207, 44221, 44249, 44257, 44263, 44267, 44269, 44273, 44279,&
  44281, 44293, 44351, 44357, 44371, 44381, 44383, 44389, 44417, 44449,&
  44453, 44483, 44491, 44497, 44501, 44507, 44519, 44531, 44533, 44537,&
  44543, 44549, 44563, 44579, 44587, 44617, 44621, 44623, 44633, 44641,&
  44647, 44651, 44657, 44683, 44687, 44699, 44701, 44711, 44729, 44741,&
  44753, 44771, 44773, 44777, 44789, 44797, 44809, 44819, 44839, 44843,&
  44851, 44867, 44879, 44887, 44893, 44909, 44917, 44927, 44939, 44953,&
  44959, 44963, 44971, 44983, 44987, 45007, 45013, 45053, 45061, 45077,&
  45083, 45119, 45121, 45127, 45131, 45137, 45139, 45161, 45179, 45181,&
  45191, 45197, 45233, 45247, 45259, 45263, 45281, 45289, 45293, 45307,&
  45317, 45319, 45329, 45337, 45341, 45343, 45361, 45377, 45389, 45403,&
  45413, 45427, 45433, 45439, 45481, 45491, 45497, 45503, 45523, 45533,&
  45541, 45553, 45557, 45569, 45587, 45589, 45599, 45613, 45631, 45641,&
  45659, 45667, 45673, 45677, 45691, 45697, 45707, 45737, 45751, 45757,&
  45763, 45767, 45779, 45817, 45821, 45823, 45827, 45833, 45841, 45853,&
  45863, 45869, 45887, 45893, 45943, 45949, 45953, 45959, 45971, 45979,&
  45989, 46021, 46027, 46049, 46051, 46061, 46073, 46091, 46093, 46099,&
  46103, 46133, 46141, 46147, 46153, 46171, 46181, 46183, 46187, 46199,&
  46219, 46229, 46237, 46261, 46271, 46273, 46279, 46301, 46307, 46309,&
  46327, 46337, 46349, 46351, 46381, 46399, 46411, 46439, 46441, 46447,&
  46451, 46457, 46471, 46477, 46489, 46499, 46507, 46511, 46523, 46549,&
  46559, 46567, 46573, 46589, 46591, 46601, 46619, 46633, 46639, 46643,&
  46649, 46663, 46679, 46681, 46687, 46691, 46703, 46723, 46727, 46747,&
  46751, 46757, 46769, 46771, 46807, 46811, 46817, 46819, 46829, 46831,&
  46853, 46861, 46867, 46877, 46889, 46901, 46919, 46933, 46957, 46993,&
  46997, 47017, 47041, 47051, 47057, 47059, 47087, 47093, 47111, 47119,&
  47123, 47129, 47137, 47143, 47147, 47149, 47161, 47189, 47207, 47221,&
  47237, 47251, 47269, 47279, 47287, 47293, 47297, 47303, 47309, 47317,&
  47339, 47351, 47353, 47363, 47381, 47387, 47389, 47407, 47417, 47419,&
  47431, 47441, 47459, 47491, 47497, 47501, 47507, 47513, 47521, 47527,&
  47533, 47543, 47563, 47569, 47581, 47591, 47599, 47609, 47623, 47629,&
  47639, 47653, 47657, 47659, 47681, 47699, 47701, 47711, 47713, 47717,&
  47737, 47741, 47743, 47777, 47779, 47791, 47797, 47807, 47809, 47819,&
  47837, 47843, 47857, 47869, 47881, 47903, 47911, 47917, 47933, 47939,&
  47947, 47951, 47963, 47969, 47977, 47981, 48017, 48023, 48029, 48049,&
  48073, 48079, 48091, 48109, 48119, 48121, 48131, 48157, 48163, 48179,&
  48187, 48193, 48197, 48221, 48239, 48247, 48259, 48271, 48281, 48299,&
  48311, 48313, 48337, 48341, 48353, 48371, 48383, 48397, 48407, 48409,&
  48413, 48437, 48449, 48463, 48473, 48479, 48481, 48487, 48491, 48497,&
  48523, 48527, 48533, 48539, 48541, 48563, 48571, 48589, 48593, 48611,&
  48619, 48623, 48647, 48649, 48661, 48673, 48677, 48679, 48731, 48733,&
  48751, 48757, 48761, 48767, 48779, 48781, 48787, 48799, 48809, 48817,&
  48821, 48823, 48847, 48857, 48859, 48869, 48871, 48883, 48889, 48907,&
  48947, 48953, 48973, 48989, 48991, 49003, 49009, 49019, 49031, 49033,&
  49037, 49043, 49057, 49069, 49081, 49103, 49109, 49117, 49121, 49123,&
  49139, 49157, 49169, 49171, 49177, 49193, 49199, 49201, 49207, 49211,&
  49223, 49253, 49261, 49277, 49279, 49297, 49307, 49331, 49333, 49339,&
  49363, 49367, 49369, 49391, 49393, 49409, 49411, 49417, 49429, 49433,&
  49451, 49459, 49463, 49477, 49481, 49499, 49523, 49529, 49531, 49537,&
  49547, 49549, 49559, 49597, 49603, 49613, 49627, 49633, 49639, 49663,&
  49667, 49669, 49681, 49697, 49711, 49727, 49739, 49741, 49747, 49757,&
  49783, 49787, 49789, 49801, 49807, 49811, 49823, 49831, 49843, 49853,&
  49871, 49877, 49891, 49919, 49921, 49927, 49937, 49939, 49943, 49957,&
  49991, 49993, 49999, 50021, 50023, 50033, 50047, 50051, 50053, 50069,&
  50077, 50087, 50093, 50101, 50111, 50119, 50123, 50129, 50131, 50147,&
  50153, 50159, 50177, 50207, 50221, 50227, 50231, 50261, 50263, 50273,&
  50287, 50291, 50311, 50321, 50329, 50333, 50341, 50359, 50363, 50377,&
  50383, 50387, 50411, 50417, 50423, 50441, 50459, 50461, 50497, 50503,&
  50513, 50527, 50539, 50543, 50549, 50551, 50581, 50587, 50591, 50593,&
  50599, 50627, 50647, 50651, 50671, 50683, 50707, 50723, 50741, 50753,&
  50767, 50773, 50777, 50789, 50821, 50833, 50839, 50849, 50857, 50867,&
  50873, 50891, 50893, 50909, 50923, 50929, 50951, 50957, 50969, 50971,&
  50989, 50993, 51001, 51031, 51043, 51047, 51059, 51061, 51071, 51109,&
  51131, 51133, 51137, 51151, 51157, 51169, 51193, 51197, 51199, 51203,&
  51217, 51229, 51239, 51241, 51257, 51263, 51283, 51287, 51307, 51329,&
  51341, 51343, 51347, 51349, 51361, 51383, 51407, 51413, 51419, 51421,&
  51427, 51431, 51437, 51439, 51449, 51461, 51473, 51479, 51481, 51487,&
  51503, 51511, 51517, 51521, 51539, 51551, 51563, 51577, 51581, 51593,&
  51599, 51607, 51613, 51631, 51637, 51647, 51659, 51673, 51679, 51683,&
  51691, 51713, 51719, 51721, 51749, 51767, 51769, 51787, 51797, 51803,&
  51817, 51827, 51829, 51839, 51853, 51859, 51869, 51871, 51893, 51899,&
  51907, 51913, 51929, 51941, 51949, 51971, 51973, 51977, 51991, 52009,&
  52021, 52027, 52051, 52057, 52067, 52069, 52081, 52103, 52121, 52127,&
  52147, 52153, 52163, 52177, 52181, 52183, 52189, 52201, 52223, 52237,&
  52249, 52253, 52259, 52267, 52289, 52291, 52301, 52313, 52321, 52361,&
  52363, 52369, 52379, 52387, 52391, 52433, 52453, 52457, 52489, 52501,&
  52511, 52517, 52529, 52541, 52543, 52553, 52561, 52567, 52571, 52579,&
  52583, 52609, 52627, 52631, 52639, 52667, 52673, 52691, 52697, 52709,&
  52711, 52721, 52727, 52733, 52747, 52757, 52769, 52783, 52807, 52813,&
  52817, 52837, 52859, 52861, 52879, 52883, 52889, 52901, 52903, 52919,&
  52937, 52951, 52957, 52963, 52967, 52973, 52981, 52999, 53003, 53017,&
  53047, 53051, 53069, 53077, 53087, 53089, 53093, 53101, 53113, 53117,&
  53129, 53147, 53149, 53161, 53171, 53173, 53189, 53197, 53201, 53231,&
  53233, 53239, 53267, 53269, 53279, 53281, 53299, 53309, 53323, 53327,&
  53353, 53359, 53377, 53381, 53401, 53407, 53411, 53419, 53437, 53441,&
  53453, 53479, 53503, 53507, 53527, 53549, 53551, 53569, 53591, 53593,&
  53597, 53609, 53611, 53617, 53623, 53629, 53633, 53639, 53653, 53657,&
  53681, 53693, 53699, 53717, 53719, 53731, 53759, 53773, 53777, 53783,&
  53791, 53813, 53819, 53831, 53849, 53857, 53861, 53881, 53887, 53891,&
  53897, 53899, 53917, 53923, 53927, 53939, 53951, 53959, 53987, 53993,&
  54001, 54011, 54013, 54037, 54049, 54059, 54083, 54091, 54101, 54121,&
  54133, 54139, 54151, 54163, 54167, 54181, 54193, 54217, 54251, 54269,&
  54277, 54287, 54293, 54311, 54319, 54323, 54331, 54347, 54361, 54367,&
  54371, 54377, 54401, 54403, 54409, 54413, 54419, 54421, 54437, 54443,&
  54449, 54469, 54493, 54497, 54499, 54503, 54517, 54521, 54539, 54541,&
  54547, 54559, 54563, 54577, 54581, 54583, 54601, 54617, 54623, 54629,&
  54631, 54647, 54667, 54673, 54679, 54709, 54713, 54721, 54727, 54751,&
  54767, 54773, 54779, 54787, 54799, 54829, 54833, 54851, 54869, 54877,&
  54881, 54907, 54917, 54919, 54941, 54949, 54959, 54973, 54979, 54983,&
  55001, 55009, 55021, 55049, 55051, 55057, 55061, 55073, 55079, 55103,&
  55109, 55117, 55127, 55147, 55163, 55171, 55201, 55207, 55213, 55217,&
  55219, 55229, 55243, 55249, 55259, 55291, 55313, 55331, 55333, 55337,&
  55339, 55343, 55351, 55373, 55381, 55399, 55411, 55439, 55441, 55457,&
  55469, 55487, 55501, 55511, 55529, 55541, 55547, 55579, 55589, 55603,&
  55609, 55619, 55621, 55631, 55633, 55639, 55661, 55663, 55667, 55673,&
  55681, 55691, 55697, 55711, 55717, 55721, 55733, 55763, 55787, 55793,&
  55799, 55807, 55813, 55817, 55819, 55823, 55829, 55837, 55843, 55849,&
  55871, 55889, 55897, 55901, 55903, 55921, 55927, 55931, 55933, 55949,&
  55967, 55987, 55997, 56003, 56009, 56039, 56041, 56053, 56081, 56087,&
  56093, 56099, 56101, 56113, 56123, 56131, 56149, 56167, 56171, 56179,&
  56197, 56207, 56209, 56237, 56239, 56249, 56263, 56267, 56269, 56299,&
  56311, 56333, 56359, 56369, 56377, 56383, 56393, 56401, 56417, 56431,&
  56437, 56443, 56453, 56467, 56473, 56477, 56479, 56489, 56501, 56503,&
  56509, 56519, 56527, 56531, 56533, 56543, 56569, 56591, 56597, 56599,&
  56611, 56629, 56633, 56659, 56663, 56671, 56681, 56687, 56701, 56711,&
  56713, 56731, 56737, 56747, 56767, 56773, 56779, 56783, 56807, 56809,&
  56813, 56821, 56827, 56843, 56857, 56873, 56891, 56893, 56897, 56909,&
  56911, 56921, 56923, 56929, 56941, 56951, 56957, 56963, 56983, 56989,&
  56993, 56999, 57037, 57041, 57047, 57059, 57073, 57077, 57089, 57097,&
  57107, 57119, 57131, 57139, 57143, 57149, 57163, 57173, 57179, 57191,&
  57193, 57203, 57221, 57223, 57241, 57251, 57259, 57269, 57271, 57283,&
  57287, 57301, 57329, 57331, 57347, 57349, 57367, 57373, 57383, 57389,&
  57397, 57413, 57427, 57457, 57467, 57487, 57493, 57503, 57527, 57529,&
  57557, 57559, 57571, 57587, 57593, 57601, 57637, 57641, 57649, 57653,&
  57667, 57679, 57689, 57697, 57709, 57713, 57719, 57727, 57731, 57737,&
  57751, 57773, 57781, 57787, 57791, 57793, 57803, 57809, 57829, 57839,&
  57847, 57853, 57859, 57881, 57899, 57901, 57917, 57923, 57943, 57947,&
  57973, 57977, 57991, 58013, 58027, 58031, 58043, 58049, 58057, 58061,&
  58067, 58073, 58099, 58109, 58111, 58129, 58147, 58151, 58153, 58169,&
  58171, 58189, 58193, 58199, 58207, 58211, 58217, 58229, 58231, 58237,&
  58243, 58271, 58309, 58313, 58321, 58337, 58363, 58367, 58369, 58379,&
  58391, 58393, 58403, 58411, 58417, 58427, 58439, 58441, 58451, 58453,&
  58477, 58481, 58511, 58537, 58543, 58549, 58567, 58573, 58579, 58601,&
  58603, 58613, 58631, 58657, 58661, 58679, 58687, 58693, 58699, 58711,&
  58727, 58733, 58741, 58757, 58763, 58771, 58787, 58789, 58831, 58889,&
  58897, 58901, 58907, 58909, 58913, 58921, 58937, 58943, 58963, 58967,&
  58979, 58991, 58997, 59009, 59011, 59021, 59023, 59029, 59051, 59053,&
  59063, 59069, 59077, 59083, 59093, 59107, 59113, 59119, 59123, 59141,&
  59149, 59159, 59167, 59183, 59197, 59207, 59209, 59219, 59221, 59233,&
  59239, 59243, 59263, 59273, 59281, 59333, 59341, 59351, 59357, 59359,&
  59369, 59377, 59387, 59393, 59399, 59407, 59417, 59419, 59441, 59443,&
  59447, 59453, 59467, 59471, 59473, 59497, 59509, 59513, 59539, 59557,&
  59561, 59567, 59581, 59611, 59617, 59621, 59627, 59629, 59651, 59659,&
  59663, 59669, 59671, 59693, 59699, 59707, 59723, 59729, 59743, 59747,&
  59753, 59771, 59779, 59791, 59797, 59809, 59833, 59863, 59879, 59887,&
  59921, 59929, 59951, 59957, 59971, 59981, 59999, 60013, 60017, 60029,&
  60037, 60041, 60077, 60083, 60089, 60091, 60101, 60103, 60107, 60127,&
  60133, 60139, 60149, 60161, 60167, 60169, 60209, 60217, 60223, 60251,&
  60257, 60259, 60271, 60289, 60293, 60317, 60331, 60337, 60343, 60353,&
  60373, 60383, 60397, 60413, 60427, 60443, 60449, 60457, 60493, 60497,&
  60509, 60521, 60527, 60539, 60589, 60601, 60607, 60611, 60617, 60623,&
  60631, 60637, 60647, 60649, 60659, 60661, 60679, 60689, 60703, 60719,&
  60727, 60733, 60737, 60757, 60761, 60763, 60773, 60779, 60793, 60811,&
  60821, 60859, 60869, 60887, 60889, 60899, 60901, 60913, 60917, 60919,&
  60923, 60937, 60943, 60953, 60961, 61001, 61007, 61027, 61031, 61043,&
  61051, 61057, 61091, 61099, 61121, 61129, 61141, 61151, 61153, 61169,&
  61211, 61223, 61231, 61253, 61261, 61283, 61291, 61297, 61331, 61333,&
  61339, 61343, 61357, 61363, 61379, 61381, 61403, 61409, 61417, 61441,&
  61463, 61469, 61471, 61483, 61487, 61493, 61507, 61511, 61519, 61543,&
  61547, 61553, 61559, 61561, 61583, 61603, 61609, 61613, 61627, 61631,&
  61637, 61643, 61651, 61657, 61667, 61673, 61681, 61687, 61703, 61717,&
  61723, 61729, 61751, 61757, 61781, 61813, 61819, 61837, 61843, 61861,&
  61871, 61879, 61909, 61927, 61933, 61949, 61961, 61967, 61979, 61981,&
  61987, 61991, 62003, 62011, 62017, 62039, 62047, 62053, 62057, 62071,&
  62081, 62099, 62119, 62129, 62131, 62137, 62141, 62143, 62171, 62189,&
  62191, 62201, 62207, 62213, 62219, 62233, 62273, 62297, 62299, 62303,&
  62311, 62323, 62327, 62347, 62351, 62383, 62401, 62417, 62423, 62459,&
  62467, 62473, 62477, 62483, 62497, 62501, 62507, 62533, 62539, 62549,&
  62563, 62581, 62591, 62597, 62603, 62617, 62627, 62633, 62639, 62653,&
  62659, 62683, 62687, 62701, 62723, 62731, 62743, 62753, 62761, 62773,&
  62791, 62801, 62819, 62827, 62851, 62861, 62869, 62873, 62897, 62903,&
  62921, 62927, 62929, 62939, 62969, 62971, 62981, 62983, 62987, 62989,&
  63029, 63031, 63059, 63067, 63073, 63079, 63097, 63103, 63113, 63127,&
  63131, 63149, 63179, 63197, 63199, 63211, 63241, 63247, 63277, 63281,&
  63299, 63311, 63313, 63317, 63331, 63337, 63347, 63353, 63361, 63367,&
  63377, 63389, 63391, 63397, 63409, 63419, 63421, 63439, 63443, 63463,&
  63467, 63473, 63487, 63493, 63499, 63521, 63527, 63533, 63541, 63559,&
  63577, 63587, 63589, 63599, 63601, 63607, 63611, 63617, 63629, 63647,&
  63649, 63659, 63667, 63671, 63689, 63691, 63697, 63703, 63709, 63719,&
  63727, 63737, 63743, 63761, 63773, 63781, 63793, 63799, 63803, 63809,&
  63823, 63839, 63841, 63853, 63857, 63863, 63901, 63907, 63913, 63929,&
  63949, 63977, 63997, 64007, 64013, 64019, 64033, 64037, 64063, 64067,&
  64081, 64091, 64109, 64123, 64151, 64153, 64157, 64171, 64187, 64189,&
  64217, 64223, 64231, 64237, 64271, 64279, 64283, 64301, 64303, 64319,&
  64327, 64333, 64373, 64381, 64399, 64403, 64433, 64439, 64451, 64453,&
  64483, 64489, 64499, 64513, 64553, 64567, 64577, 64579, 64591, 64601,&
  64609, 64613, 64621, 64627, 64633, 64661, 64663, 64667, 64679, 64693,&
  64709, 64717, 64747, 64763, 64781, 64783, 64793, 64811, 64817, 64849,&
  64853, 64871, 64877, 64879, 64891, 64901, 64919, 64921, 64927, 64937,&
  64951, 64969, 64997, 65003, 65011, 65027, 65029, 65033, 65053, 65063,&
  65071, 65089, 65099, 65101, 65111, 65119, 65123, 65129, 65141, 65147,&
  65167, 65171, 65173, 65179, 65183, 65203, 65213, 65239, 65257, 65267,&
  65269, 65287, 65293, 65309, 65323, 65327, 65353, 65357, 65371, 65381,&
  65393, 65407, 65413, 65419, 65423, 65437, 65447, 65449, 65479, 65497,&
  65519, 65521, 65537, 65539, 65543, 65551, 65557, 65563, 65579, 65581,&
  65587, 65599, 65609, 65617, 65629, 65633, 65647, 65651, 65657, 65677,&
  65687, 65699, 65701, 65707, 65713, 65717, 65719, 65729, 65731, 65761,&
  65777, 65789, 65809, 65827, 65831, 65837, 65839, 65843, 65851, 65867,&
  65881, 65899, 65921, 65927, 65929, 65951, 65957, 65963, 65981, 65983,&
  65993, 66029, 66037, 66041, 66047, 66067, 66071, 66083, 66089, 66103,&
  66107, 66109, 66137, 66161, 66169, 66173, 66179, 66191, 66221, 66239,&
  66271, 66293, 66301, 66337, 66343, 66347, 66359, 66361, 66373, 66377,&
  66383, 66403, 66413, 66431, 66449, 66457, 66463, 66467, 66491, 66499,&
  66509, 66523, 66529, 66533, 66541, 66553, 66569, 66571, 66587, 66593,&
  66601, 66617, 66629, 66643, 66653, 66683, 66697, 66701, 66713, 66721,&
  66733, 66739, 66749, 66751, 66763, 66791, 66797, 66809, 66821, 66841,&
  66851, 66853, 66863, 66877, 66883, 66889, 66919, 66923, 66931, 66943,&
  66947, 66949, 66959, 66973, 66977, 67003, 67021, 67033, 67043, 67049,&
  67057, 67061, 67073, 67079, 67103, 67121, 67129, 67139, 67141, 67153,&
  67157, 67169, 67181, 67187, 67189, 67211, 67213, 67217, 67219, 67231,&
  67247, 67261, 67271, 67273, 67289, 67307, 67339, 67343, 67349, 67369,&
  67391, 67399, 67409, 67411, 67421, 67427, 67429, 67433, 67447, 67453,&
  67477, 67481, 67489, 67493, 67499, 67511, 67523, 67531, 67537, 67547,&
  67559, 67567, 67577, 67579, 67589, 67601, 67607, 67619, 67631, 67651,&
  67679, 67699, 67709, 67723, 67733, 67741, 67751, 67757, 67759, 67763,&
  67777, 67783, 67789, 67801, 67807, 67819, 67829, 67843, 67853, 67867,&
  67883, 67891, 67901, 67927, 67931, 67933, 67939, 67943, 67957, 67961,&
  67967, 67979, 67987, 67993, 68023, 68041, 68053, 68059, 68071, 68087,&
  68099, 68111, 68113, 68141, 68147, 68161, 68171, 68207, 68209, 68213,&
  68219, 68227, 68239, 68261, 68279, 68281, 68311, 68329, 68351, 68371,&
  68389, 68399, 68437, 68443, 68447, 68449, 68473, 68477, 68483, 68489,&
  68491, 68501, 68507, 68521, 68531, 68539, 68543, 68567, 68581, 68597,&
  68611, 68633, 68639, 68659, 68669, 68683, 68687, 68699, 68711, 68713,&
  68729, 68737, 68743, 68749, 68767, 68771, 68777, 68791, 68813, 68819,&
  68821, 68863, 68879, 68881, 68891, 68897, 68899, 68903, 68909, 68917,&
  68927, 68947, 68963, 68993, 69001, 69011, 69019, 69029, 69031, 69061,&
  69067, 69073, 69109, 69119, 69127, 69143, 69149, 69151, 69163, 69191,&
  69193, 69197, 69203, 69221, 69233, 69239, 69247, 69257, 69259, 69263,&
  69313, 69317, 69337, 69341, 69371, 69379, 69383, 69389, 69401, 69403,&
  69427, 69431, 69439, 69457, 69463, 69467, 69473, 69481, 69491, 69493,&
  69497, 69499, 69539, 69557, 69593, 69623, 69653, 69661, 69677, 69691,&
  69697, 69709, 69737, 69739, 69761, 69763, 69767, 69779, 69809, 69821,&
  69827, 69829, 69833, 69847, 69857, 69859, 69877, 69899, 69911, 69929,&
  69931, 69941, 69959, 69991, 69997, 70001, 70003, 70009, 70019, 70039,&
  70051, 70061, 70067, 70079, 70099, 70111, 70117, 70121, 70123, 70139,&
  70141, 70157, 70163, 70177, 70181, 70183, 70199, 70201, 70207, 70223,&
  70229, 70237, 70241, 70249, 70271, 70289, 70297, 70309, 70313, 70321,&
  70327, 70351, 70373, 70379, 70381, 70393, 70423, 70429, 70439, 70451,&
  70457, 70459, 70481, 70487, 70489, 70501, 70507, 70529, 70537, 70549,&
  70571, 70573, 70583, 70589, 70607, 70619, 70621, 70627, 70639, 70657,&
  70663, 70667, 70687, 70709, 70717, 70729, 70753, 70769, 70783, 70793,&
  70823, 70841, 70843, 70849, 70853, 70867, 70877, 70879, 70891, 70901,&
  70913, 70919, 70921, 70937, 70949, 70951, 70957, 70969, 70979, 70981,&
  70991, 70997, 70999, 71011, 71023, 71039, 71059, 71069, 71081, 71089,&
  71119, 71129, 71143, 71147, 71153, 71161, 71167, 71171, 71191, 71209,&
  71233, 71237, 71249, 71257, 71261, 71263, 71287, 71293, 71317, 71327,&
  71329, 71333, 71339, 71341, 71347, 71353, 71359, 71363, 71387, 71389,&
  71399, 71411, 71413, 71419, 71429, 71437, 71443, 71453, 71471, 71473,&
  71479, 71483, 71503, 71527, 71537, 71549, 71551, 71563, 71569, 71593,&
  71597, 71633, 71647, 71663, 71671, 71693, 71699, 71707, 71711, 71713,&
  71719, 71741, 71761, 71777, 71789, 71807, 71809, 71821, 71837, 71843,&
  71849, 71861, 71867, 71879, 71881, 71887, 71899, 71909, 71917, 71933,&
  71941, 71947, 71963, 71971, 71983, 71987, 71993, 71999, 72019, 72031,&
  72043, 72047, 72053, 72073, 72077, 72089, 72091, 72101, 72103, 72109,&
  72139, 72161, 72167, 72169, 72173, 72211, 72221, 72223, 72227, 72229,&
  72251, 72253, 72269, 72271, 72277, 72287, 72307, 72313, 72337, 72341,&
  72353, 72367, 72379, 72383, 72421, 72431, 72461, 72467, 72469, 72481,&
  72493, 72497, 72503, 72533, 72547, 72551, 72559, 72577, 72613, 72617,&
  72623, 72643, 72647, 72649, 72661, 72671, 72673, 72679, 72689, 72701,&
  72707, 72719, 72727, 72733, 72739, 72763, 72767, 72797, 72817, 72823,&
  72859, 72869, 72871, 72883, 72889, 72893, 72901, 72907, 72911, 72923,&
  72931, 72937, 72949, 72953, 72959, 72973, 72977, 72997, 73009, 73013,&
  73019, 73037, 73039, 73043, 73061, 73063, 73079, 73091, 73121, 73127,&
  73133, 73141, 73181, 73189, 73237, 73243, 73259, 73277, 73291, 73303,&
  73309, 73327, 73331, 73351, 73361, 73363, 73369, 73379, 73387, 73417,&
  73421, 73433, 73453, 73459, 73471, 73477, 73483, 73517, 73523, 73529,&
  73547, 73553, 73561, 73571, 73583, 73589, 73597, 73607, 73609, 73613,&
  73637, 73643, 73651, 73673, 73679, 73681, 73693, 73699, 73709, 73721,&
  73727, 73751, 73757, 73771, 73783, 73819, 73823, 73847, 73849, 73859,&
  73867, 73877, 73883, 73897, 73907, 73939, 73943, 73951, 73961, 73973,&
  73999, 74017, 74021, 74027, 74047, 74051, 74071, 74077, 74093, 74099,&
  74101, 74131, 74143, 74149, 74159, 74161, 74167, 74177, 74189, 74197,&
  74201, 74203, 74209, 74219, 74231, 74257, 74279, 74287, 74293, 74297,&
  74311, 74317, 74323, 74353, 74357, 74363, 74377, 74381, 74383, 74411,&
  74413, 74419, 74441, 74449, 74453, 74471, 74489, 74507, 74509, 74521,&
  74527, 74531, 74551, 74561, 74567, 74573, 74587, 74597, 74609, 74611,&
  74623, 74653, 74687, 74699, 74707, 74713, 74717, 74719, 74729, 74731,&
  74747, 74759, 74761, 74771, 74779, 74797, 74821, 74827, 74831, 74843,&
  74857, 74861, 74869, 74873, 74887, 74891, 74897, 74903, 74923, 74929,&
  74933, 74941, 74959, 75011, 75013, 75017, 75029, 75037, 75041, 75079,&
  75083, 75109, 75133, 75149, 75161, 75167, 75169, 75181, 75193, 75209,&
  75211, 75217, 75223, 75227, 75239, 75253, 75269, 75277, 75289, 75307,&
  75323, 75329, 75337, 75347, 75353, 75367, 75377, 75389, 75391, 75401,&
  75403, 75407, 75431, 75437, 75479, 75503, 75511, 75521, 75527, 75533,&
  75539, 75541, 75553, 75557, 75571, 75577, 75583, 75611, 75617, 75619,&
  75629, 75641, 75653, 75659, 75679, 75683, 75689, 75703, 75707, 75709,&
  75721, 75731, 75743, 75767, 75773, 75781, 75787, 75793, 75797, 75821,&
  75833, 75853, 75869, 75883, 75913, 75931, 75937, 75941, 75967, 75979,&
  75983, 75989, 75991, 75997, 76001, 76003, 76031, 76039, 76079, 76081,&
  76091, 76099, 76103, 76123, 76129, 76147, 76157, 76159, 76163, 76207,&
  76213, 76231, 76243, 76249, 76253, 76259, 76261, 76283, 76289, 76303,&
  76333, 76343, 76367, 76369, 76379, 76387, 76403, 76421, 76423, 76441,&
  76463, 76471, 76481, 76487, 76493, 76507, 76511, 76519, 76537, 76541,&
  76543, 76561, 76579, 76597, 76603, 76607, 76631, 76649, 76651, 76667,&
  76673, 76679, 76697, 76717, 76733, 76753, 76757, 76771, 76777, 76781,&
  76801, 76819, 76829, 76831, 76837, 76847, 76871, 76873, 76883, 76907,&
  76913, 76919, 76943, 76949, 76961, 76963, 76991, 77003, 77017, 77023,&
  77029, 77041, 77047, 77069, 77081, 77093, 77101, 77137, 77141, 77153,&
  77167, 77171, 77191, 77201, 77213, 77237, 77239, 77243, 77249, 77261,&
  77263, 77267, 77269, 77279, 77291, 77317, 77323, 77339, 77347, 77351,&
  77359, 77369, 77377, 77383, 77417, 77419, 77431, 77447, 77471, 77477,&
  77479, 77489, 77491, 77509, 77513, 77521, 77527, 77543, 77549, 77551,&
  77557, 77563, 77569, 77573, 77587, 77591, 77611, 77617, 77621, 77641,&
  77647, 77659, 77681, 77687, 77689, 77699, 77711, 77713, 77719, 77723,&
  77731, 77743, 77747, 77761, 77773, 77783, 77797, 77801, 77813, 77839,&
  77849, 77863, 77867, 77893, 77899, 77929, 77933, 77951, 77969, 77977,&
  77983, 77999, 78007, 78017, 78031, 78041, 78049, 78059, 78079, 78101,&
  78121, 78137, 78139, 78157, 78163, 78167, 78173, 78179, 78191, 78193,&
  78203, 78229, 78233, 78241, 78259, 78277, 78283, 78301, 78307, 78311,&
  78317, 78341, 78347, 78367, 78401, 78427, 78437, 78439, 78467, 78479,&
  78487, 78497, 78509, 78511, 78517, 78539, 78541, 78553, 78569, 78571,&
  78577, 78583, 78593, 78607, 78623, 78643, 78649, 78653, 78691, 78697,&
  78707, 78713, 78721, 78737, 78779, 78781, 78787, 78791, 78797, 78803,&
  78809, 78823, 78839, 78853, 78857, 78877, 78887, 78889, 78893, 78901,&
  78919, 78929, 78941, 78977, 78979, 78989, 79031, 79039, 79043, 79063,&
  79087, 79103, 79111, 79133, 79139, 79147, 79151, 79153, 79159, 79181,&
  79187, 79193, 79201, 79229, 79231, 79241, 79259, 79273, 79279, 79283,&
  79301, 79309, 79319, 79333, 79337, 79349, 79357, 79367, 79379, 79393,&
  79397, 79399, 79411, 79423, 79427, 79433, 79451, 79481, 79493, 79531,&
  79537, 79549, 79559, 79561, 79579, 79589, 79601, 79609, 79613, 79621,&
  79627, 79631, 79633, 79657, 79669, 79687, 79691, 79693, 79697, 79699,&
  79757, 79769, 79777, 79801, 79811, 79813, 79817, 79823, 79829, 79841,&
  79843, 79847, 79861, 79867, 79873, 79889, 79901, 79903, 79907, 79939,&
  79943, 79967, 79973, 79979, 79987, 79997, 79999, 80021, 80039, 80051,&
  80071, 80077, 80107, 80111, 80141, 80147, 80149, 80153, 80167, 80173,&
  80177, 80191, 80207, 80209, 80221, 80231, 80233, 80239, 80251, 80263,&
  80273, 80279, 80287, 80309, 80317, 80329, 80341, 80347, 80363, 80369,&
  80387, 80407, 80429, 80447, 80449, 80471, 80473, 80489, 80491, 80513,&
  80527, 80537, 80557, 80567, 80599, 80603, 80611, 80621, 80627, 80629,&
  80651, 80657, 80669, 80671, 80677, 80681, 80683, 80687, 80701, 80713,&
  80737, 80747, 80749, 80761, 80777, 80779, 80783, 80789, 80803, 80809,&
  80819, 80831, 80833, 80849, 80863, 80897, 80909, 80911, 80917, 80923,&
  80929, 80933, 80953, 80963, 80989, 81001, 81013, 81017, 81019, 81023,&
  81031, 81041, 81043, 81047, 81049, 81071, 81077, 81083, 81097, 81101,&
  81119, 81131, 81157, 81163, 81173, 81181, 81197, 81199, 81203, 81223,&
  81233, 81239, 81281, 81283, 81293, 81299, 81307, 81331, 81343, 81349,&
  81353, 81359, 81371, 81373, 81401, 81409, 81421, 81439, 81457, 81463,&
  81509, 81517, 81527, 81533, 81547, 81551, 81553, 81559, 81563, 81569,&
  81611, 81619, 81629, 81637, 81647, 81649, 81667, 81671, 81677, 81689,&
  81701, 81703, 81707, 81727, 81737, 81749, 81761, 81769, 81773, 81799,&
  81817, 81839, 81847, 81853, 81869, 81883, 81899, 81901, 81919, 81929,&
  81931, 81937, 81943, 81953, 81967, 81971, 81973, 82003, 82007, 82009,&
  82013, 82021, 82031, 82037, 82039, 82051, 82067, 82073, 82129, 82139,&
  82141, 82153, 82163, 82171, 82183, 82189, 82193, 82207, 82217, 82219,&
  82223, 82231, 82237, 82241, 82261, 82267, 82279, 82301, 82307, 82339,&
  82349, 82351, 82361, 82373, 82387, 82393, 82421, 82457, 82463, 82469,&
  82471, 82483, 82487, 82493, 82499, 82507, 82529, 82531, 82549, 82559,&
  82561, 82567, 82571, 82591, 82601, 82609, 82613, 82619, 82633, 82651,&
  82657, 82699, 82721, 82723, 82727, 82729, 82757, 82759, 82763, 82781,&
  82787, 82793, 82799, 82811, 82813, 82837, 82847, 82883, 82889, 82891,&
  82903, 82913, 82939, 82963, 82981, 82997, 83003, 83009, 83023, 83047,&
  83059, 83063, 83071, 83077, 83089, 83093, 83101, 83117, 83137, 83177,&
  83203, 83207, 83219, 83221, 83227, 83231, 83233, 83243, 83257, 83267,&
  83269, 83273, 83299, 83311, 83339, 83341, 83357, 83383, 83389, 83399,&
  83401, 83407, 83417, 83423, 83431, 83437, 83443, 83449, 83459, 83471,&
  83477, 83497, 83537, 83557, 83561, 83563, 83579, 83591, 83597, 83609,&
  83617, 83621, 83639, 83641, 83653, 83663, 83689, 83701, 83717, 83719,&
  83737, 83761, 83773, 83777, 83791, 83813, 83833, 83843, 83857, 83869,&
  83873, 83891, 83903, 83911, 83921, 83933, 83939, 83969, 83983, 83987,&
  84011, 84017, 84047, 84053, 84059, 84061, 84067, 84089, 84121, 84127,&
  84131, 84137, 84143, 84163, 84179, 84181, 84191, 84199, 84211, 84221,&
  84223, 84229, 84239, 84247, 84263, 84299, 84307, 84313, 84317, 84319,&
  84347, 84349, 84377, 84389, 84391, 84401, 84407, 84421, 84431, 84437,&
  84443, 84449, 84457, 84463, 84467, 84481, 84499, 84503, 84509, 84521,&
  84523, 84533, 84551, 84559, 84589, 84629, 84631, 84649, 84653, 84659,&
  84673, 84691, 84697, 84701, 84713, 84719, 84731, 84737, 84751, 84761,&
  84787, 84793, 84809, 84811, 84827, 84857, 84859, 84869, 84871, 84913,&
  84919, 84947, 84961, 84967, 84977, 84979, 84991, 85009, 85021, 85027,&
  85037, 85049, 85061, 85081, 85087, 85091, 85093, 85103, 85109, 85121,&
  85133, 85147, 85159, 85193, 85199, 85201, 85213, 85223, 85229, 85237,&
  85243, 85247, 85259, 85297, 85303, 85313, 85331, 85333, 85361, 85363,&
  85369, 85381, 85411, 85427, 85429, 85439, 85447, 85451, 85453, 85469,&
  85487, 85513, 85517, 85523, 85531, 85549, 85571, 85577, 85597, 85601,&
  85607, 85619, 85621, 85627, 85639, 85643, 85661, 85667, 85669, 85691,&
  85703, 85711, 85717, 85733, 85751, 85781, 85793, 85817, 85819, 85829,&
  85831, 85837, 85843, 85847, 85853, 85889, 85903, 85909, 85931, 85933,&
  85991, 85999, 86011, 86017, 86027, 86029, 86069, 86077, 86083, 86111,&
  86113, 86117, 86131, 86137, 86143, 86161, 86171, 86179, 86183, 86197,&
  86201, 86209, 86239, 86243, 86249, 86257, 86263, 86269, 86287, 86291,&
  86293, 86297, 86311, 86323, 86341, 86351, 86353, 86357, 86369, 86371,&
  86381, 86389, 86399, 86413, 86423, 86441, 86453, 86461, 86467, 86477,&
  86491, 86501, 86509, 86531, 86533, 86539, 86561, 86573, 86579, 86587,&
  86599, 86627, 86629, 86677, 86689, 86693, 86711, 86719, 86729, 86743,&
  86753, 86767, 86771, 86783, 86813, 86837, 86843, 86851, 86857, 86861,&
  86869, 86923, 86927, 86929, 86939, 86951, 86959, 86969, 86981, 86993,&
  87011, 87013, 87037, 87041, 87049, 87071, 87083, 87103, 87107, 87119,&
  87121, 87133, 87149, 87151, 87179, 87181, 87187, 87211, 87221, 87223,&
  87251, 87253, 87257, 87277, 87281, 87293, 87299, 87313, 87317, 87323,&
  87337, 87359, 87383, 87403, 87407, 87421, 87427, 87433, 87443, 87473,&
  87481, 87491, 87509, 87511, 87517, 87523, 87539, 87541, 87547, 87553,&
  87557, 87559, 87583, 87587, 87589, 87613, 87623, 87629, 87631, 87641,&
  87643, 87649, 87671, 87679, 87683, 87691, 87697, 87701, 87719, 87721,&
  87739, 87743, 87751, 87767, 87793, 87797, 87803, 87811, 87833, 87853,&
  87869, 87877, 87881, 87887, 87911, 87917, 87931, 87943, 87959, 87961,&
  87973, 87977, 87991, 88001, 88003, 88007, 88019, 88037, 88069, 88079,&
  88093, 88117, 88129, 88169, 88177, 88211, 88223, 88237, 88241, 88259,&
  88261, 88289, 88301, 88321, 88327, 88337, 88339, 88379, 88397, 88411,&
  88423, 88427, 88463, 88469, 88471, 88493, 88499, 88513, 88523, 88547,&
  88589, 88591, 88607, 88609, 88643, 88651, 88657, 88661, 88663, 88667,&
  88681, 88721, 88729, 88741, 88747, 88771, 88789, 88793, 88799, 88801,&
  88807, 88811, 88813, 88817, 88819, 88843, 88853, 88861, 88867, 88873,&
  88883, 88897, 88903, 88919, 88937, 88951, 88969, 88993, 88997, 89003,&
  89009, 89017, 89021, 89041, 89051, 89057, 89069, 89071, 89083, 89087,&
  89101, 89107, 89113, 89119, 89123, 89137, 89153, 89189, 89203, 89209,&
  89213, 89227, 89231, 89237, 89261, 89269, 89273, 89293, 89303, 89317,&
  89329, 89363, 89371, 89381, 89387, 89393, 89399, 89413, 89417, 89431,&
  89443, 89449, 89459, 89477, 89491, 89501, 89513, 89519, 89521, 89527,&
  89533, 89561, 89563, 89567, 89591, 89597, 89599, 89603, 89611, 89627,&
  89633, 89653, 89657, 89659, 89669, 89671, 89681, 89689, 89753, 89759,&
  89767, 89779, 89783, 89797, 89809, 89819, 89821, 89833, 89839, 89849,&
  89867, 89891, 89897, 89899, 89909, 89917, 89923, 89939, 89959, 89963,&
  89977, 89983, 89989, 90001, 90007, 90011, 90017, 90019, 90023, 90031,&
  90053, 90059, 90067, 90071, 90073, 90089, 90107, 90121, 90127, 90149,&
  90163, 90173, 90187, 90191, 90197, 90199, 90203, 90217, 90227, 90239,&
  90247, 90263, 90271, 90281, 90289, 90313, 90353, 90359, 90371, 90373,&
  90379, 90397, 90401, 90403, 90407, 90437, 90439, 90469, 90473, 90481,&
  90499, 90511, 90523, 90527, 90529, 90533, 90547, 90583, 90599, 90617,&
  90619, 90631, 90641, 90647, 90659, 90677, 90679, 90697, 90703, 90709,&
  90731, 90749, 90787, 90793, 90803, 90821, 90823, 90833, 90841, 90847,&
  90863, 90887, 90901, 90907, 90911, 90917, 90931, 90947, 90971, 90977,&
  90989, 90997, 91009, 91019, 91033, 91079, 91081, 91097, 91099, 91121,&
  91127, 91129, 91139, 91141, 91151, 91153, 91159, 91163, 91183, 91193,&
  91199, 91229, 91237, 91243, 91249, 91253, 91283, 91291, 91297, 91303,&
  91309, 91331, 91367, 91369, 91373, 91381, 91387, 91393, 91397, 91411,&
  91423, 91433, 91453, 91457, 91459, 91463, 91493, 91499, 91513, 91529,&
  91541, 91571, 91573, 91577, 91583, 91591, 91621, 91631, 91639, 91673,&
  91691, 91703, 91711, 91733, 91753, 91757, 91771, 91781, 91801, 91807,&
  91811, 91813, 91823, 91837, 91841, 91867, 91873, 91909, 91921, 91939,&
  91943, 91951, 91957, 91961, 91967, 91969, 91997, 92003, 92009, 92033,&
  92041, 92051, 92077, 92083, 92107, 92111, 92119, 92143, 92153, 92173,&
  92177, 92179, 92189, 92203, 92219, 92221, 92227, 92233, 92237, 92243,&
  92251, 92269, 92297, 92311, 92317, 92333, 92347, 92353, 92357, 92363,&
  92369, 92377, 92381, 92383, 92387, 92399, 92401, 92413, 92419, 92431,&
  92459, 92461, 92467, 92479, 92489, 92503, 92507, 92551, 92557, 92567,&
  92569, 92581, 92593, 92623, 92627, 92639, 92641, 92647, 92657, 92669,&
  92671, 92681, 92683, 92693, 92699, 92707, 92717, 92723, 92737, 92753,&
  92761, 92767, 92779, 92789, 92791, 92801, 92809, 92821, 92831, 92849,&
  92857, 92861, 92863, 92867, 92893, 92899, 92921, 92927, 92941, 92951,&
  92957, 92959, 92987, 92993, 93001, 93047, 93053, 93059, 93077, 93083,&
  93089, 93097, 93103, 93113, 93131, 93133, 93139, 93151, 93169, 93179,&
  93187, 93199, 93229, 93239, 93241, 93251, 93253, 93257, 93263, 93281,&
  93283, 93287, 93307, 93319, 93323, 93329, 93337, 93371, 93377, 93383,&
  93407, 93419, 93427, 93463, 93479, 93481, 93487, 93491, 93493, 93497,&
  93503, 93523, 93529, 93553, 93557, 93559, 93563, 93581, 93601, 93607,&
  93629, 93637, 93683, 93701, 93703, 93719, 93739, 93761, 93763, 93787,&
  93809, 93811, 93827, 93851, 93871, 93887, 93889, 93893, 93901, 93911,&
  93913, 93923, 93937, 93941, 93949, 93967, 93971, 93979, 93983, 93997,&
  94007, 94009, 94033, 94049, 94057, 94063, 94079, 94099, 94109, 94111,&
  94117, 94121, 94151, 94153, 94169, 94201, 94207, 94219, 94229, 94253,&
  94261, 94273, 94291, 94307, 94309, 94321, 94327, 94331, 94343, 94349,&
  94351, 94379, 94397, 94399, 94421, 94427, 94433, 94439, 94441, 94447,&
  94463, 94477, 94483, 94513, 94529, 94531, 94541, 94543, 94547, 94559,&
  94561, 94573, 94583, 94597, 94603, 94613, 94621, 94649, 94651, 94687,&
  94693, 94709, 94723, 94727, 94747, 94771, 94777, 94781, 94789, 94793,&
  94811, 94819, 94823, 94837, 94841, 94847, 94849, 94873, 94889, 94903,&
  94907, 94933, 94949, 94951, 94961, 94993, 94999, 95003, 95009, 95021,&
  95027, 95063, 95071, 95083, 95087, 95089, 95093, 95101, 95107, 95111,&
  95131, 95143, 95153, 95177, 95189, 95191, 95203, 95213, 95219, 95231,&
  95233, 95239, 95257, 95261, 95267, 95273, 95279, 95287, 95311, 95317,&
  95327, 95339, 95369, 95383, 95393, 95401, 95413, 95419, 95429, 95441,&
  95443, 95461, 95467, 95471, 95479, 95483, 95507, 95527, 95531, 95539,&
  95549, 95561, 95569, 95581, 95597, 95603, 95617, 95621, 95629, 95633,&
  95651, 95701, 95707, 95713, 95717, 95723, 95731, 95737, 95747, 95773,&
  95783, 95789, 95791, 95801, 95803, 95813, 95819, 95857, 95869, 95873,&
  95881, 95891, 95911, 95917, 95923, 95929, 95947, 95957, 95959, 95971,&
  95987, 95989, 96001, 96013, 96017, 96043, 96053, 96059, 96079, 96097,&
  96137, 96149, 96157, 96167, 96179, 96181, 96199, 96211, 96221, 96223,&
  96233, 96259, 96263, 96269, 96281, 96289, 96293, 96323, 96329, 96331,&
  96337, 96353, 96377, 96401, 96419, 96431, 96443, 96451, 96457, 96461,&
  96469, 96479, 96487, 96493, 96497, 96517, 96527, 96553, 96557, 96581,&
  96587, 96589, 96601, 96643, 96661, 96667, 96671, 96697, 96703, 96731,&
  96737, 96739, 96749, 96757, 96763, 96769, 96779, 96787, 96797, 96799,&
  96821, 96823, 96827, 96847, 96851, 96857, 96893, 96907, 96911, 96931,&
  96953, 96959, 96973, 96979, 96989, 96997, 97001, 97003, 97007, 97021,&
  97039, 97073, 97081, 97103, 97117, 97127, 97151, 97157, 97159, 97169,&
  97171, 97177, 97187, 97213, 97231, 97241, 97259, 97283, 97301, 97303,&
  97327, 97367, 97369, 97373, 97379, 97381, 97387, 97397, 97423, 97429,&
  97441, 97453, 97459, 97463, 97499, 97501, 97511, 97523, 97547, 97549,&
  97553, 97561, 97571, 97577, 97579, 97583, 97607, 97609, 97613, 97649,&
  97651, 97673, 97687, 97711, 97729, 97771, 97777, 97787, 97789, 97813,&
  97829, 97841, 97843, 97847, 97849, 97859, 97861, 97871, 97879, 97883,&
  97919, 97927, 97931, 97943, 97961, 97967, 97973, 97987, 98009, 98011,&
  98017, 98041, 98047, 98057, 98081, 98101, 98123, 98129, 98143, 98179,&
  98207, 98213, 98221, 98227, 98251, 98257, 98269, 98297, 98299, 98317,&
  98321, 98323, 98327, 98347, 98369, 98377, 98387, 98389, 98407, 98411,&
  98419, 98429, 98443, 98453, 98459, 98467, 98473, 98479, 98491, 98507,&
  98519, 98533, 98543, 98561, 98563, 98573, 98597, 98621, 98627, 98639,&
  98641, 98663, 98669, 98689, 98711, 98713, 98717, 98729, 98731, 98737,&
  98773, 98779, 98801, 98807, 98809, 98837, 98849, 98867, 98869, 98873,&
  98887, 98893, 98897, 98899, 98909, 98911, 98927, 98929, 98939, 98947,&
  98953, 98963, 98981, 98993, 98999, 99013, 99017, 99023, 99041, 99053,&
  99079, 99083, 99089, 99103, 99109, 99119, 99131, 99133, 99137, 99139,&
  99149, 99173, 99181, 99191, 99223, 99233, 99241, 99251, 99257, 99259,&
  99277, 99289, 99317, 99347, 99349, 99367, 99371, 99377, 99391, 99397,&
  99401, 99409, 99431, 99439, 99469, 99487, 99497, 99523, 99527, 99529,&
  99551, 99559, 99563, 99571, 99577, 99581, 99607, 99611, 99623, 99643,&
  99661, 99667, 99679, 99689, 99707, 99709, 99713, 99719, 99721, 99733,&
  99761, 99767, 99787, 99793, 99809, 99817, 99823, 99829, 99833, 99839,&
  99859, 99871, 99877, 99881, 99901, 99907, 99923, 99929, 99961, 99971,&
  99989, 99991,100003,100019,100043,100049,100057,100069,100103,100109,&
 100129,100151,100153,100169,100183,100189,100193,100207,100213,100237,&
 100267,100271,100279,100291,100297,100313,100333,100343,100357,100361,&
 100363,100379,100391,100393,100403,100411,100417,100447,100459,100469,&
 100483,100493,100501,100511,100517,100519,100523,100537,100547,100549,&
 100559,100591,100609,100613,100621,100649,100669,100673,100693,100699,&
 100703,100733,100741,100747,100769,100787,100799,100801,100811,100823,&
 100829,100847,100853,100907,100913,100927,100931,100937,100943,100957,&
 100981,100987,100999,101009,101021,101027,101051,101063,101081,101089,&
 101107,101111,101113,101117,101119,101141,101149,101159,101161,101173,&
 101183,101197,101203,101207,101209,101221,101267,101273,101279,101281,&
 101287,101293,101323,101333,101341,101347,101359,101363,101377,101383,&
 101399,101411,101419,101429,101449,101467,101477,101483,101489,101501,&
 101503,101513,101527,101531,101533,101537,101561,101573,101581,101599,&
 101603,101611,101627,101641,101653,101663,101681,101693,101701,101719,&
 101723,101737,101741,101747,101749,101771,101789,101797,101807,101833,&
 101837,101839,101863,101869,101873,101879,101891,101917,101921,101929,&
 101939,101957,101963,101977,101987,101999,102001,102013,102019,102023,&
 102031,102043,102059,102061,102071,102077,102079,102101,102103,102107,&
 102121,102139,102149,102161,102181,102191,102197,102199,102203,102217,&
 102229,102233,102241,102251,102253,102259,102293,102299,102301,102317,&
 102329,102337,102359,102367,102397,102407,102409,102433,102437,102451,&
 102461,102481,102497,102499,102503,102523,102533,102539,102547,102551,&
 102559,102563,102587,102593,102607,102611,102643,102647,102653,102667,&
 102673,102677,102679,102701,102761,102763,102769,102793,102797,102811,&
 102829,102841,102859,102871,102877,102881,102911,102913,102929,102931,&
 102953,102967,102983,103001,103007,103043,103049,103067,103069,103079,&
 103087,103091,103093,103099,103123,103141,103171,103177,103183,103217,&
 103231,103237,103289,103291,103307,103319,103333,103349,103357,103387,&
 103391,103393,103399,103409,103421,103423,103451,103457,103471,103483,&
 103511,103529,103549,103553,103561,103567,103573,103577,103583,103591,&
 103613,103619,103643,103651,103657,103669,103681,103687,103699,103703,&
 103723,103769,103787,103801,103811,103813,103837,103841,103843,103867,&
 103889,103903,103913,103919,103951,103963,103967,103969,103979,103981,&
 103991,103993,103997,104003,104009,104021,104033,104047,104053,104059,&
 104087,104089,104107,104113,104119,104123,104147,104149,104161,104173,&
 104179,104183,104207,104231,104233,104239,104243,104281,104287,104297,&
 104309,104311,104323,104327,104347,104369,104381,104383,104393,104399,&
 104417,104459,104471,104473,104479,104491,104513,104527,104537,104543,&
 104549,104551,104561,104579,104593,104597,104623,104639,104651,104659,&
 104677,104681,104683,104693,104701,104707,104711,104717,104723,104729/
primes(1:n)=list(1:n)
return
end