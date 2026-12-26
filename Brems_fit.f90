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
subroutine Brems_fit(sz,Z,Z_V,ion,T,Ep,firstStage,thr_corr_plus,thr_corrRatio_plus,thr_diff_plus,thr_relSD_plus,theta_width_min_plus,theta_width_max_plus,Npasses_CS,Npasses_DCS,fit_SF_DCS,kmax_fit,kmin_fit,kmin_fit_ratio,theta_min_deg,theta_max_deg,np0,angles_specified,&
	theta_min_deg_ref,theta_max_deg_ref,np_ref,theta_deg,npoints,tol,rtol,tol_range_max,tol_range_max2,tol_err_test,theorSD_CS,theorSD_DCS,err_corr_ratio,fitMode,alt_CS_mode,skip_CS,thrCorr_extrap,maxPosCorr_extrap,minRatio_extrap,start_extrap,minPoints_extrap,nFit_extrap,thrAngle_extrap,&
	degree_extrap_min,degree_extrap_max,fitRef_extrap,maxChange_extrap,maxDiff_mu_extrap,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr,mode_mu,thrCorr_mu,maxCorr_mu,minWidth_mu,minPoints_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu,start_angle_mu,end_angle_mu,thr_range_mu,tol_mu,&
	fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,n_fitEndOffset_mu,fitStartOffset_mu,fitEnd_mu,MA_period_theta_mu,theta_mu,polyn_thr_mu,maxDeg_mu,minDeg_mu,&
	OF_type_mu,DCS_fit_mu,fitRef_mu,fitLog_mu,tol_corr_mu,fitDegree_mu_min,fitDegree_mu_max,polyn_mode_mu,compRef_mu,output_mu,mu0,mu_ref_max,verbosity_mu,spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified,splineExt_fitted_specified,&
	simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_thr_CS,simple_exp_thr_DCS,d_exp_CS,d_exp_DCS,d_polyn_CS,d_polyn_DCS,d_init_CS,d_init_DCS,polyn_thr_CS,polyn_thr_DCS,maxDeg_CS,maxDeg_DCS,minDeg_CS,minDeg_DCS,polyn_relErr_tol,&
	vary_h_CS,vary_h_DCS,vary_h_max,fit_test,Nfit_CS,Nfit_DCS,fitRange_CS,fitRange_DCS,fitRange2_CS,fitRange2_DCS,tol_corr_CS,tol_corr_DCS,tol_Nfit,output_interm0,output_interm1,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period_max_ratio,&
	shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_ratio,range_ratio_max,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,shiftSelection_CS,shiftSelection_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS,&
	fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS,maxRelErr,maxRelErr2,splineFit_wt,kmax_spline,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineExt,relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,&
	splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,splineLog,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,&
	minDeg_cos,maxDeg_cos,tol_spline,max_min_ratio_thr,spline_combine,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,splineExt_fitted,spline_theta_max_thr,relCorr_thr,splineIntRatio1_thr_fitted,&
	splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted,splineArg_fitted,splineLog_fitted,&
	splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,splineCS_wt_fitted_specified,CS_ref_spline,CS_ref_spline_bak,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,spline_maxRelErr,spline_tolRelSD,&
	default_spline_rangeMinMax,spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax,n_relCorrRangeMax,tol_0wt,smallAngleFraction,iFit,nErrMax,thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr,&
	wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,wt_Nfit_CS,wt_Nfit_DCS,prefix_fit_CS,prefix_fit_DCS,prefix,suffix,suffix2_CS,suffix2_DCS,prefix3,use_current_folder3,suffix3,suffix3a,verbosity,lmax3,lmax_decr3,Kmax12,fn_lmax3,folder_CS,checkTabPos,&
	T1_thr0,T2_thr0,Ep_thr0,Z_a_thr0,Z_a_b_thr0,T1_thr_fitted,T2_thr_fitted,Ep_thr_fitted,Z_a_thr_fitted,Z_a_b_thr_fitted,prefix_ref_fn,prefix_ref_pn,suffix_ref,auto_naming_ref,name_ref_DCS,name_ref_SF,prefix2_ref,col_ref,del_CS,additionalFiles_fit,&
	iPass,skip,totalTime,n_tol_test,tol_test,MA_file,suffix_MA,extrap_files,suffix_spline,suffix_extrap,appr_ref,IV_ref,V_parms,quad,factor,expn,factor_lo,expn_lo,nd_DCS,nd_DCS_specified,nd_F,nd_HG,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,Elwert,&
	relErr_tol,relErr_tol_ref,relErr_tol_spl,tol_change_HG,nTries_max_HG,err_test_int_HG,dirV_aux,file_parms,file_parms_lo,program_version,program_timestamp,i_data,update_files,relCorr_CS_mode_thr,relSD_CS_mode_thr,relDiff_CS_mode_thr,relCorr_spl_theta_CS_mode_thr,retry_CS_mode,prev_failure,failure)
implicit none

interface
subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
end subroutine WriteErrorMessage
end interface

integer sz,n_tol_test,n_cs_test,test,nCols,nCols_max,nTabs,nTabs_max,nLines,nCyc_col,kmax1_col,kmax2_col,lmax2_col,test_col
parameter(n_cs_test=14,nCols_max=100,nTabs_max=100)
integer tabPos(nTabs_max)
integer auto_naming_ref(2),col_ref(2)
character(256) fileName0_CS,fileName0_DCS,prefix_fit_CS,prefix_fit_DCS,prefix,suffix,suffix2_CS,suffix2_DCS,prefix3,prefix3_,suffix3,suffix3a,prefix_ref_fn(2),prefix_ref_pn(2),suffix_ref(2),name_ref_DCS(2),name_ref_SF(2),prefix2_ref(2),apprStr,suffix_MA,suffix_spline,suffix_extrap,strings(3)
character(256) FileNameRoot,fileName_CS, fileName_CS_ref, fileName_DCS0,fileName_DCS, fileName_shapeFn0,fileName_shapeFn, fileName_DCS_mu, fileName_suffix
character(256), save :: fileName_DCS_fitted_plus, fileName_DCS_parms_plus, fileName_shapeFn_fitted_plus
character(256) fileName_DCS_fitted, fileName_DCS_parms, fileName_shapeFn_fitted
character(256) NormalizeFileName, fileName_ref(2), fileName_ref_fn(2,2), fileName_ref_pn(2,2), fileName_ref_fn_normalized(2,2), fileName_ref_pn_normalized(2,2) ! first index identifies one of the two alternative reference DCS
character(256) fileName_CS_test,fileName_CS_test2,fileName_DCS_test,fileName_DCS_test2,dirV_aux,file_parms,file_parms_lo,fn,fn_lmax3,folder_CS,headers(nCols_max),write_lock_fn
logical checkTabPos,fit_test,ex,alt_CS_mode,skip_CS
character(1) tab,ch
double precision thr_corr_plus(2),thr_corrRatio_plus,thr_diff_plus,thr_relSD_plus,theta_width_min_plus,theta_width_max_plus,relDiff,rms_relDiff,rms_relDiff_test,rms_relDiff_cur,max_relDiff,max_relDiff_test,max_relDiff_cur,dcsMin,dcsMax,max_scaledDiff,max_scaledDiff_test,max_scaledDiff_cur
double precision coef0,coef_plus
double precision theta_min_deg,theta_max_deg(2),theta_min_deg_ref,theta_max_deg_ref(2),spline_theta_rangeMin,spline_theta_rangeMin_bak,spline_theta_rangeMax,spline_theta_rangeMax_bak,relCorrRangeMax(2),tol_0wt,smallAngleFraction,smallAngleFraction_final,smallAngleFractEndpoint
double precision spline_theta_max_thr,thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr
double precision fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,err_corr_ratio,kmin_fit_ratio,fsin,theta_min,theta_max(2)
double precision spline_theta_min(2),spline_theta_max(2),relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2),splineLastIntRatio_thr,max_min_ratio_thr
double precision spline_theta_min_fitted(2),spline_theta_min_fitted_bak(2),spline_theta_max_fitted(2),spline_theta_max_fitted_bak(2)
double precision relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted(2),splineIntRatio_max_fitted(2),splineLastIntRatio_thr_fitted,spline_theta2(2)
double precision T1_thr0(2),T2_thr0(2),Ep_thr0(2),Z_a_thr0(2),Z_a_b_thr0(2),T1_thr_fitted(2),T2_thr_fitted(2),Ep_thr_fitted(2),Z_a_thr_fitted(2),Z_a_b_thr_fitted(2),spline_maxRelErr,spline_tolRelSD,Z_a,Z_a_b,theta_file,ref_CS(2),totalTime,totalTime_bak
double precision ref(0:1801,0:6) ! 0: ref=1;  1,3,5: SF;  2,4,6: DCS
double precision Z,T(2),Ep,pi,alpha,emc2,ftemp,kmax_init,tol_err_test,tmp(nCols_max)
double precision thrCorr_mu,maxCorr_mu,minWidth_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu(2),start_angle_mu,start_angle_mu_bak,end_angle_mu,end_angle_mu_bak,thr_range_mu(2),tol_mu(2)
double precision fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,fitStartOffset_mu,fitEnd_mu,fitEnd_mu_bak,theta_mu,tol_corr_mu,mu0,mu0_bak,mu_ref_max,polyn_thr_mu(2)
double precision thrCorr_extrap(2),thrCorr_extrap_bak(2),maxPosCorr_extrap,minRatio_extrap,start_extrap,thrAngle_extrap(2),maxChange_extrap,maxDiff_mu_extrap
integer minPoints_extrap,nFit_extrap,degree_extrap_min,degree_extrap_max,fitRef_extrap,del_CS,i_data,use_current_folder3
logical spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,spline_theta_max_fitted_specified_bak,splineInt_min_fitted_specified,splineExt_fitted_specified,splineCS_wt_fitted_specified,update_files,retry_CS_mode,prev_failure,failure,retry
double precision CS_ref_spline,CS_ref_spline_bak,T1_CS_mode_thr,T2_CS_mode_thr,relCorr_CS_mode_thr,relSD_CS_mode_thr(2),relDiff_CS_mode_thr,relCorr_spl_theta_CS_mode_thr,tip_thr
double precision simple_exp_thr_CS,simple_exp_thr_DCS(2),d_exp_CS,d_exp_DCS(2),d_polyn_CS,d_polyn_DCS(2),d_init_CS,d_init_DCS(2),polyn_thr_CS,polyn_thr_DCS(2),polyn_relErr_tol
double precision elapsed,elapsed_CPU,avg_period_max_ratio,shift_k_max_ratio,range_ratio_max
double precision fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,&
	maxShiftErrRatio_CS,maxShiftErrRatio_DCS,maxRelErr,maxRelErr2,max_rel_err,dcs_max(0:1801),dcs2
double precision cs_test_ratio(n_cs_test),ca_test(n_cs_test),ca_test_SD(n_cs_test),MaxScaled
double precision dcs_maxRelSD_test(n_cs_test),dcs_maxScaledAbsSD_test(n_cs_test)
double precision shapeFn_maxRelSD_test(n_cs_test),shapeFn_maxScaledAbsSD_test(n_cs_test)
double precision dcs_maxRelDiff_test(n_cs_test),dcs_maxScaledAbsDiff_test(n_cs_test)
double precision shapeFn_maxRelDiff_test(n_cs_test),shapeFn_maxScaledAbsDiff_test(n_cs_test)
data cs_test_ratio/0.5d0,0.55d0,0.6d0,0.65d0,0.7d0,0.75d0,0.8d0,0.85d0,0.9d0,0.93d0,0.95d0,0.97d0,0.98d0,0.99d0/
double precision cs_opt,cs_test1,d_theta(2),cs(sz),cs2(sz),splIntRatio2(2),splineIntWidth_min2,splineIntWidth_max2,dcs_kmax_smoothed(0:1801,2),ion
integer firstStage,Npasses_CS,Npasses_DCS,fit_SF_DCS,fit_SF_DCS_bak,n_prev,kmax_fit,kmin_fit,kmax_spline,ncycles0,kmax_tot,kmax_tot0,kmax_tot1,ier,iZ,Z_V,i,j,m,m_max,n,l,npoints,npoints_file,ipoint_file(0:1801),np0(2),np(2),np_ref(2)
integer, save :: npoints_plus=0,n_offset
integer n_infl,nBuffer,n_join(2),n_join_test(2),n_join_opt(2),n_smallDiff,n_int,OF_type_mu,DCS_fit_mu,fitRef_mu(2),fitRef_mu_bak(2),fitRef_mu_opt,fitLog_mu(2),fitLog_mu_opt,fitDegree_mu_min(2),fitDegree_mu_max(2),fitDegree_mu
integer mode_mu,mode_mu_bak,polyn_mode_mu(2),compRef_mu,output_mu,verbosity_mu,n_fitEndOffset_mu,MA_period_theta_mu,MA_period_theta_mu_bak,maxDeg_mu(2),minDeg_mu(2),minPoints_mu
integer itemp,kmax(n_cs_test),kmax_cur,nSplInt2,splineArg2,splineRef2,splineLog2,iPass,unlink,theorSD_CS,theorSD_DCS,simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,maxDeg_CS,maxDeg_DCS(2),minDeg_CS,minDeg_DCS(2),vary_h_CS,vary_h_DCS,vary_h,vary_h_max
integer nFitPoints,Nfit_CS,Nfit_DCS,fitRange_CS,fitRange_CS_bak,fitRange_DCS,fitRange_DCS_bak,fitRange2_CS,fitRange2_DCS,fitRange_CS1(n_cs_test),fitRange_DCS1(n_cs_test)
integer tol_Nfit,output_interm0,output_interm1,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_min_DCS_bak,avg_period_max_DCS,avg_period_max_DCS_bak,avg_period
integer shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_max2_CS,shift_k_max2_DCS,MA_file,extrap_files,verbosity,lmax3,lmax_decr3,Kmax12,lmax2,shiftSelection_CS,shiftSelection_DCS
integer fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS,shift_k_max_CS1,shift_k_max_DCS1,nObs_DCS(0:1801),nTries_mu,nTries_mu2
double precision, allocatable :: dcs(:,:,:),dcs_MA(:,:),dcs_smoothed(:,:),dcs_extrap(:,:),dcs_file(:),dcs_diff(:),dcs_fitted_last(:),dcs0_MA(:),dcs_fitted_alt(:,:),dcs_SD_mu(:),shapeFn0_MA(:),dcs0_extrap(:),shapeFn0_extrap(:)
double precision, allocatable :: SF_relCorr(:),SF_ref_relDiff(:,:),SF_scaledAbsCorr(:),SFscaledAbsCorrExt(:),SF_scaledAbsSD(:),SF_scAbsSD_tot(:),DCS_scaledAbsCorr(:),DCSscaledAbsCorExt(:),DCS_scaledAbsSD(:),DCS_scAbsSD_tot(:)

double precision, allocatable :: dcs0(:),dcs_fitted_SD(:),dcs_fitted_SD_total(:),dcs_fitted(:),DCS_relCorr(:)
double precision, allocatable, save :: dcs0_plus(:),dcs_fitted_SD_plus(:),dcs_fitted_SD_total_plus(:),dcs_fitted_plus(:),DCS_relCorr_plus(:)

double precision, allocatable :: shapeFn0(:),shapeFn_fitted_SD(:),shapeFn_fitted_SD_total(:)
double precision, allocatable, save :: shapeFn0_plus(:),shapeFn_fitted_SD_plus(:),shapeFn_fitted_SD_total_plus(:)

double precision, allocatable :: shapeFn_fitted(:),shapeFn_fitted_alt(:,:),shapeFn_SD_mu(:),dcs_fitted_test(:),shapeFn_fitted_test(:)
double precision dcs0_maxScaled,dcs0_maxScaled_extrap,dcs_fitted_maxScaled,dcs_maxRelSD,dcs_maxScaledAbsSD,dcs_ref_rms_relDiff(2)
double precision shapeFn0_maxScaled,shapeFn0_maxScaled_extrap,shapeFn_fitted_maxScaled,shapeFn_maxRelSD,shapeFn_maxScaledAbsSD,shapeFn_ref_rms_relDiff(2)
double precision dcs_maxRelCorr,dcs_maxScaledAbsCorr,dcs_maxRelCorr_extrap,dcs_maxScaledAbsCorr_extrap,dcs_ref_maxRelDiff(2),ref_dcs_maxScaledAbsDiff(2),ref_relDiff(2)
double precision shapeFn_maxRelCorr,shapeFn_maxScaledAbsCorr,shapeFn_maxRelCorr_extrap,shapeFn_maxScaledAbsCorr_extrap,shapeFn_ref_maxRelDiff(2),ref_shapeFn_maxScaledAbsDiff(2)
logical angles_specified,additionalFiles_fit,exists,exists2,skip,vert,default_spline_rangeMinMax,old_format_test2
integer size,ftell,splineExt,n_spline_theta_min,n_spline_theta_max,n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineRef(0:2),splineRef_bak(0:2),splineArg(2),splineLog,spline_log(2),minDeg_cos,maxDeg_cos,spline_combine
integer splineExt_fitted,n_spline_theta_min_fitted,n_spline_theta_min_fitted_bak,n_spline_theta_max_fitted,n_spline_theta_max_fitted_bak,n_splineIntRatio_fitted(2),splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted
integer splineRef_fitted(0:3),splineRef_fitted_bak(0:3),splineArg_fitted(2),splineLog_fitted,spline_log_fitted(2)
integer minDeg_cos_fitted,maxDeg_cos_fitted,n_relCorrRangeMax,iFit,nErrMax,wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,wt_Nfit_CS,wt_Nfit_DCS,nErrMax_final,nErrTot,use_ref(2),use_ref_fitted(2),nCyc_file,Kmax1_file,Kmax2_file
double precision tol_test(n_tol_test),tol_corr_CS,tol_corr_DCS,rel_diff,Z_file,T1_file,Ep_file,corr_fact_lmax
data pi/3.1415926535897932384626433832795d0/,emc2/0.5109989461d0/

double precision theta(0:1801),theta_deg(0:1801),wt(0:1801),theta1(2),theta2(2),tol(3),rtol(3),tol_spline,tol_spline_fitted,coef(-1:452,-1:450),tol_range,tol_range_max,tol_range_max2,relDiff_S_int(1801),relDiff_lmax(1801)
double precision DCS_integral_test(n_cs_test),spline_theta0(2,0:1,0:1000),splIntRatio0(2,0:1,0:1000),splineIntWidth_min0(0:1,0:1000),splineIntWidth_max0(0:1,0:1000)
double precision, save :: DCS_integral_plus
double precision DCS_integral
double precision, allocatable :: rmsResidual(:),c(:,:),aa(:),ba(:),ca(:),da(:),ha(:),ca_err(:)
integer, allocatable :: ma(:),dataType(:),avg_p(:),isig(:),extrap0(:),kStart(:),kEnd(:)
integer m_pol_spl,nSplInt0(0:1,0:1000),splineRef0(0:1,0:1000),splineArg0(0:1,0:1000),splineLog0(0:1,0:1000),fitMode,theta_range_limit2(2,2)
integer splineFit_wt,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,splineDiff_wt,splineDiff_wt_tmp,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,splineSF_wt,geomAvg_fitted,mainDevType_fitted,devCapType_fitted

integer appr_ref(2),IV_ref(2),V_parms,quad,nexp,nTries_max_HG,err_test_int_HG,nd_DCS,nd_F,nd_HG,Elwert(2)
double precision factor(200),expn(200),factor_lo(200),expn_lo(200),x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min(2),relErr_tol,relErr_tol_ref,relErr_tol_spl,tol_change_HG,R_atom,pr_transition2
logical nd_DCS_specified

double precision R_1,R_2,factor_Fn
integer nuclear_model
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model

integer :: nWriteAttempts_max=20

character(25000) line

character(256) :: empty_file_name=''
character(1200) buffer(0:3)
character(1200), allocatable :: buffer_DCS_parms(:),buffer_DCS_fitted(:),buffer_shapeFn_fitted(:)
character(1200), allocatable, save :: buffer_DCS_parms_plus(:),buffer_DCS_fitted_plus(:),buffer_shapeFn_fitted_plus(:)

integer program_version,ndigits,buffer_size
integer(8) program_timestamp,ref_timestamp(2),CS_DCS_timestamp(2)
double precision join(3)
character(30) CS_DCS_timestamp_header(2),CS_DCS_timestamp_format(2),join_header(3),join_format(3),insert_header(5),insert_format(5),fmt,header
common /insert_values/ CS_DCS_timestamp,join,insert_header,insert_format,buffer_size
ref_timestamp(1:2)=0
buffer_size=1
CS_DCS_timestamp(1:2)=0
join(1:3)=0d0
CS_DCS_timestamp_header(1)=' _CS_timestamp'
CS_DCS_timestamp_header(2)=' DCS_timestamp'
join_header(1)='theta1+'
join_header(2)='theta2+'
join_header(3)='maxRelDif+'
!join_header(3)='rmsRelDif+'
do i=1,2
	ndigits=len_trim(CS_DCS_timestamp_header(i))
	if (ndigits<10) then
		write(CS_DCS_timestamp_format(i),'(''i'',i1)') ndigits
	else
		write(CS_DCS_timestamp_format(i),'(''i'',i2)') ndigits
	end if
end do
join_format(1:2)='0pF7.2'
join_format(3)='1pE10.3'
insert_header(1:2)=CS_DCS_timestamp_header(1:2)
insert_header(3:5)=join_header(1:3)
insert_format(1:2)=CS_DCS_timestamp_format(1:2)
insert_format(3:5)=join_format(1:3)

alpha=1d0/137.0359991d0
skip=.false.
np=np0
m_pol_spl=27

if (Z <= 0d0) then
	print '(A)', 'Error in BREMS_FIT: Z must be positive.'
	print *
	stop
end if

! T(1) is the initial kinetic energy of the electron in MeV.
if (T(1) <= 0d0) then
	print '(A)', 'Error in BREMS_FIT: initial kinetic energy of the electron T(1) is zero or negative.'
	print *
	stop
end if

! T(2) is the final kinetic energy of the electron in MeV.
if (T(2) <= 0d0 .or. T(2) > T(1)) then
	print '(A)', 'Error in BREMS_FIT: the final kinetic energy of the electron T(2) must be positive and not greater than T(1).'
	print *
	stop
end if

! Ep is the energy of the bremsstrahlung photon in MeV.
if (Ep < 0d0 .or. Ep >= T(1)) then
	print '(A)', 'Error in BREMS_FIT: the photon energy must be non-negative and less than T(1).'
	print *
	stop
end if

! Npasses_(D)CS specifies the number of overall "passes" when shift_k_mode_(D)CS > 1. If Npasses=2, then the
! first pass will be used only to determine the optimal endpoints of the fitting interval for (D)CS (and for
! each angle). Those endpoints are stored in the arrays kStart and kEnd. The second pass will use those values
! of kStart and kEnd in a manner similar to shift_mode=1, i.e., as the average over several fitting intervals
! of equal width, which are shifted by 1 relative to each other. Eight parameters are allowed to have different
! values for each of the two passes: fitRange_(D)CS, shift_k_max_(D)CS, fitFunc_(D)CS, and thr_ratio_h_(D)CS.
! The values of those parameters corresponding to pass 2 are specified by inserting "2" in the parameter name
! before "_CS" or "_DCS", i.e., fitRange2_(D)CS, shift_k_max2_(D)CS, fitFunc2_(D)CS, and thr_ratio_h2_(D)CS.
if (Npasses_CS<1.or.Npasses_CS>2) then
	print '(A)', 'Error in BREMS_FIT: Npasses_CS must be equal to 1 or 2.'
	print *
	stop
end if
if (Npasses_DCS<1.or.Npasses_DCS>2) then
	print '(A)', 'Error in BREMS_FIT: Npasses_DCS must be equal to 1 or 2.'
	print *
	stop
end if

! fit_SF_DCS specifies the function that must be fitted (SF or DCS) when fitMode/=0. "fit_SF_DCS=1" indicates
! the SF, and "fit_SF_DCS=2" indicates the DCS. If |fit_SF_DCS|=3 and the scaling ratio
! mu = (DCS(kmax) - DCS(K')) / (DCS(K) - DCS(K') is approximately constant in a sufficiently wide angular range
! where the partial-wave DCS is an increasing function of kmax, then the program will switch from fitting the
! DCS to fitting the SF after the maximum angle of the mentioned angular range (this endpoint is always close to the
! angle where the dependence DCS(kmax) reverses the direction of change). The difference between fit_SF_DCS=+3 and
! fit_SF_DCS=-3 is that in the former case the mu-correction of the DCS will be applied (in addition to the
! mentioned switch from fitting the DCS to fitting SF), whereas in the latter case the mu-correction will not be
! applied. See also the descriptions of parameters "thr_range_mu" and "tol_mu".
if ((fit_SF_DCS<1.or.fit_SF_DCS>3).and.fit_SF_DCS/=-3) then
	print '(A)', 'Error in BREMS_FIT: fit_SF_DCS must be equal to 1, 2, or +/-3.'
	print *
	stop
end if

! T1_CS_mode_thr and T2_CS_mode_thr are the threshold values of initial and final kinetic energy of the electron,
! respectively (in MeV), which must be exceeded in order to change the role assigned to the kmax-fitted CS (as compared
! to the role of the angular integral of the kmax-fitted DCS) when the photon energy is non-zero. At greater values of
! T1 or T2 and non-zero photon energy and at sufficiently large values of the ratio of outgoing and incident electron
! energies (see the description of parameter "tip_thr"), the kmax-fitting of the CS is not performed, and the final
! value of the CS is set equal to the angular integral of the final kmax-fitted DCS (at lower energies or in the case
! of zero photon energy or sufficiently close to the "tip" of the spectrum, the final estimate of the CS is the arithmetic
! average of the kmax-fitted CS and the angular integral of the final kmax-fitted DCS).

! tip_thr is the threshold value of the ratio of outgoing and incident electron energies (T2 / T1) that must be exceeded
! in order to enable the changes mentioned in the description of parameters "T1_CS_mode_thr" and "T2_CS_mode_thr" (i.e.,
! those changes are applied only when all three threshold values T1_CS_mode_thr, T2_CS_mode_thr, and tip_thr are exceeded).
! Parameter "tip_thr" is also used in the main program (file "Brems.f90") for applying the alternative default values of
! parameters Kmax1 and Kmax2 near the tip of the spectrum when T1 > T1_Kmax_mode_thr.

! mode_mu is used to specify the method of determining the optimal value of the scale factor "mu" for each "shift":
!
! If mode_mu=0, then only the additional moving-average smoothing of the angular dependence of the "normalized" PW DCS
! is performed inside the angular interval of approximately constant scale ratio mu = (DCS(kmax)-DCS(K'))/(DCS(K)-DCS(K'))
! prior to the kmax-fitting, but the subsequent mu-correction is skipped.
!
! If mode_mu=1, then the values of mu for each shift are optimized by minimizing the deviation of the mu-corrected DCS
! from the fitting polynomial in the extrapolation range, whereas the degree of the fitting polynomial (fitDegree_mu)
! is determined at the start of stage 3 by minimizing the standard deviation of the mu-corrected DCS over different values
! of the endpoint of the fitting interval, defined in terms of its offset from the first irregularity of the mu-corrected DCS
! (fitEndOffset_mu), or by minimizing the distortion of the mu-corrected DCS in the extrapolation interval (if only one value
! of fitEndOffset_mu is used).
!
! If mode_mu=2, then fitDegree_mu is determined at the start of stage 3 (as in the case mode_mu=1), but the values of mu for each
! shift are determined by stretched-exponential extrapolation to kmax->Inf of the scale ratio mu = (DCS(kmax)-DCS(K'))/(DCS(K)-DCS(K')),
! averaged over the angular interval where the absolute value of the relative correction of the PW DCS due to the kmax-fitting is
! between the values defined by parameters maxCorr_mu and thrCorr_mu, whereas the width and the number of points of that interval are
! greater than or equal to minWidth_mu and minPoints_mu, respectively, and the maximum absolute deviation of the mentioned scale ratio
! from 1 inside the mentioned angular interval is less than maxDev_mu. In this case, the polynomial fitting is performed only once
! for each degree of the fitting polynomial and for each value of fitEndOffset_mu, in order to calculate the extrapolated mu-corrected
! DCS corresponding to the mentioned fixed value of mu. If no such  angular interval exists, or if it is too narrow, then mu is
! optimized as in the case mode_mu=1 (i.e., the case mode_mu=2 then becomes equivalent to mode_mu=1). If DCS_fit_mu>0, then the
! data from the mentioned angular interval are also used for comparing the mu-corrected DCS with the kmax-fitted DCS (this comparison
! yields an additional term in the final standard deviation).
!
! If mode_mu=3, then the values of mu for each shift are determined as in the case mode_mu=2, whereas fitDegree_mu is determined
! for each shift separately by minimizing the standard deviation over different values of fitEndOffset_mu, or the distortion of
! the mu-corrected DCS in the extrapolation interval (if only one value of fitEndOffset_mu is used).
!
! If mode_mu=-1, then the angular polynomial fitting and extrapolation of the mu-corrected DCS will not be performed. In addition,
! if a fixed value of the final scale ratio (DCS(kmax->Inf)-DCS(K'))/(DCS(K)-DCS(K')) cannot be determined, then the mu-correction
! will not be performed in the current shift and in all subsequent shifts.

! In order to minimize the standard deviation of the mu-corrected DCS over different values of the endpoint of the fitting
! interval (fitEndOffset_mu), several equidistant values of fitEndOffset_mu are tested. The endpoints of the range of
! fitEndOffset_mu to be tested are defined by parameters "fitEndOffset_mu_min" and "fitEndOffset_mu_max", and the number of values
! of fitEndOffset_mu is specified using parameter "n_fitEndOffset_mu". In the case of a fixed value of the scale factor "mu" (i.e.,
! when this value is not obtained by optimization), parameters "fitEndOffset_mu0_min" and "fitEndOffset_mu0_max" are used.
! The optimization of the degree of the fitting polynomial (fitDegree_mu) is performed by testing several values - from the minimum
! degree defined by parameter "fitDegree_mu_min2" to the maximum degree defined by parameter "fitDegree_mu_max2" - and selecting the
! one that corresponds to the least sensitivity of the values of the fitting polynomial in the fitting and extrapolation intervals to
! the choice of the value of fitEndOffset_mu. The number "2" at the end of the names of the latter two parameters indicates that they
! must be used only when the PW DCS is a decreasing function of kmax. Otherwise, parameters "fitDegree_mu_min1" and "fitDegree_mu_max1"
! are used. However, they are not allowed to be different from each other. I.e., when the PW DCS is an increasing function of kmax,
! only one value of fitDegree_mu is allowed (it may be specified using the alias "fitDegree_mu1").
!
if (mode_mu<-1.or.mode_mu>3) then
	print '(A)', 'Error in BREMS_FIT: mode_mu must be equal to 0, +/-1, 2, or 3.'
	print *
	stop
end if
if (maxCorr_mu<=0d0) then
	print '(A)', 'Error in BREMS_FIT: maxCorr_mu must be positive.'
	print *
	stop
end if
if (thrCorr_mu<0d0) then
	print '(A)', 'Error in BREMS_FIT: thrCorr_mu cannot be negative.'
	print *
	stop
end if
if (thrCorr_mu>=maxCorr_mu) then
	print '(A)', 'Error in BREMS_FIT: thrCorr_mu must be less than maxCorr_mu.'
	print *
	stop
end if
if (maxDev_mu<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxDev_mu cannot be negative.'
	print *
	stop
end if
if (minWidth_mu<=0d0) then
	print '(A)', 'Error in BREMS_FIT: minWidth_mu must be positive.'
	print *
	stop
end if
if (minPoints_mu<=0) then
	print '(A)', 'Error in BREMS_FIT: minPoints_mu must be positive.'
	print *
	stop
end if

! If the angular interval of sufficiently small relative correction due to kmax-fitting is too narrow and the default or user-specified
! value of OF_type_mu is greater than 1, then the mu-fitting in the current shift is performed with "OF_type_mu=1" (in addition, if
! the default or user-specified value of DCS_fit_mu is equal to 1 or 2, then it is changed to 0 for the current shift). The maximum relative
! correction corresponding to the mentioned interval is controlled by parameter "maxCorr_mu2". The minimum width of the mentioned interval
! is controlled by parameter "minWidth_mu2".
if (maxCorr_mu2<=0d0) then
	print '(A)', 'Error in BREMS_FIT: maxCorr_mu2 must be positive.'
	print *
	stop
end if
if (minWidth_mu2<=0d0) then
	print '(A)', 'Error in BREMS_FIT: minWidth_mu2 must be positive.'
	print *
	stop
end if

! kmax_ratio_mu is the ratio of the starting and ending values of the interval of kmax where the ratio
! mu = (DCS(kmax) - DCS(K')) / (DCS(K) - DCS(K')) is initially calculated (at the start of stage 3).
if (kmax_ratio_mu<=0d0.or.kmax_ratio_mu>=1d0) then
	print '(A)', 'Error in BREMS_FIT: kmax_ratio_mu must be positive and less than 1.'
	print *
	stop
end if

! start_angle_mu is the starting angle of the angular range where the value of the ratio
! mu = (DCS(kmax) - DCS(K')) / (DCS(K) - DCS(K')) is calculated.

! end_angle_mu is the endpoint of the angular range where the value of the ratio
! mu = (DCS(kmax) - DCS(K')) / (DCS(K) - DCS(K')) is calculated.

! tol_range_ratio_mu1 is the maximum allowed value of the ratio start_angle_mu / (end_angle_mu - start_angle_mu) if the partial-wave DCS
! is an increasing function of kmax. tol_range_ratio_mu2 is the maximum allowed value of (180 - end_angle_mu) / (end_angle_mu - start_angle_mu)
! if the partial-wave DCS is a decreasing function of kmax. If this maximum is not exceeded, then the "mu correction", i.e., the replacement
! of the kmax-fitted DCS by the value of DCS(K") + mu_opt * (DCS(K) - DCS(K")), inside the angular interval [0, end_angle_mu]
! or [start_angle_mu, 180deg], respectively, can be applied. In addition, parameters tol_range_ratio_mu1 and tol_range_ratio_mu2 "double up" as
! the maximum allowed value of the ratio fitStartOffset_mu / (end_angle_mu - start_angle_mu) (if the partial-wave DCS is an increasing function of kmax)
! or of fitEndOffset_mu_max / (end_angle_mu - start_angle_mu) (if the partial-wave DCS is a decreasing function of kmax), respectively.
! If the original value of the ratio of fitStartOffset_mu or fitEndOffset_mu_max to end_angle_mu - start_angle_mu is greater
! than tol_range_ratio_mu1 or tol_range_ratio_mu2, respectively, then fitStartOffset_mu or fitEndOffset_mu_min and fitEndOffset_mu_max will be reduced
! so that the value of the mentioned ratio becomes equal to tol_range_ratio_mu.
if (tol_range_ratio_mu(1)<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_range_ratio_mu1 cannot be negative.'
	print *
	stop
end if
if (tol_range_ratio_mu(2)<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_range_ratio_mu2 cannot be negative.'
	print *
	stop
end if
if (tol_range_ratio_mu(1)>=1d0) then
	print '(A)', 'Error in BREMS_FIT: tol_range_ratio_mu1 must be less than 1.'
	print *
	stop
end if
if (tol_range_ratio_mu(2)>=1d0) then
	print '(A)', 'Error in BREMS_FIT: tol_range_ratio_mu2 must be less than 1.'
	print *
	stop
end if

! thr_range_mu is the minimum width of the angular range where the ratio mu = (DCS(kmax) - DCS(K')) / (DCS(K) - DCS(K'))
! is approximately independent of the angle if K' <= kmax <= K. The test for a constant value of mu is performed only when
! fit_SF_DCS = 2 or +/-3. If |fit_SF_DCS|=3 and the width of the mentioned interval is not less than thr_range_mu1 and the DCS
! increases with kmax, then the first angle greater than the right endpoint of the mentioned interval is treated as the point
! where the switch from fitting the DCS to fitting the SF must occur (see also the description of parameters "fit_SF_DCS" and
! "tol_mu"). If thr_range_mu[1,2] > 180, then fit_SF_DCS is reset to 2 and the mentioned test is not performed.

! tol_mu is the maximum allowed range of variation of the normalized differential of DCS over all angles belonging to the
! angular range where the test for stability of the scale factor "mu" (defined in the description of parameter "thr_range_mu")
! is performed. The angular interval mentioned in the description of parameter "thr_range_mu" is the widest interval among all
! angular intervals where the mentioned range of variation is less than tol_mu.
if (tol_mu(1)<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_mu1 cannot be negative.'
	print *
	stop
end if
if (tol_mu(2)<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_mu2 cannot be negative.'
	print *
	stop
end if

! fitStart_mu is the starting angle of the angular range for fitting of the mu-corrected DCS by a polynomial of cos(theta) when
! the partial-wave DCS is a decreasing function of kmax.

! fitEndOffset_mu is the offset that must be subtracted from the angle corresponding to the first irregularity in the
! angular dependence of the mu-corrected DCS in order to obtain the endpoint of the angular range for polynomial fitting of
! the mu-corrected DCS as a function of cos(theta) when the partial-wave DCS s a decreasing function of kmax. If the
! resulting endpoint is greater than the endpoint of the range of constant mu (or end_angle_mu), then the endpoint is set
! equal to the latter angle. A set of n_fitEndOffset_mu uniformly spaces values of fitEndOffset_mu (from fitEndOffset_mu_min
! to fitEndOffset_mu_max) is tested, and an average is calculated.
if (fitEndOffset_mu_max<fitEndOffset_mu_min) then
	print '(A)', 'Error in BREMS_FIT: fitEndOffset_mu_max cannot be less than fitEndOffset_mu_min.'
	print *
	stop
end if
if (fitEndOffset_mu0_max<fitEndOffset_mu0_min) then
	print '(A)', 'Error in BREMS_FIT: fitEndOffset_mu0_max cannot be less than fitEndOffset_mu0_min.'
	print *
	stop
end if
if (n_fitEndOffset_mu<=0) then
	print '(A)', 'Error in BREMS_FIT: n_fitEndOffset_mu must be positive.'
	print *
	stop
end if
if (n_fitEndOffset_mu>101) then
	print '(A)', 'Error in BREMS_FIT: n_fitEndOffset_mu cannot be greater than 101.'
	print *
	stop
end if
if (fitEndOffset_mu_min==fitEndOffset_mu_max) then
	n_fitEndOffset_mu=1
	if (fitEndOffset_mu0_min/=fitEndOffset_mu0_max) then
		print '(A)', 'Error in BREMS_FIT: when fitEndOffset_mu_min = fitEndOffset_mu_max, fitEndOffset_mu0_min must be equal to fitEndOffset_mu0_max.'
		print *
		stop
	end if
else if (n_fitEndOffset_mu==1) then
	fitEndOffset_mu_max=fitEndOffset_mu_min
end if
if (fitEndOffset_mu0_min==fitEndOffset_mu0_max) then
	n_fitEndOffset_mu=1
	if (fitEndOffset_mu_min/=fitEndOffset_mu_max) then
		print '(A)', 'Error in BREMS_FIT: when fitEndOffset_mu0_min = fitEndOffset_mu0_max, fitEndOffset_mu_min must be equal to fitEndOffset_mu_max.'
		print *
		stop
	end if
else if (n_fitEndOffset_mu==1) then
	fitEndOffset_mu0_max=fitEndOffset_mu0_min
end if

! fitStartOffset_mu is the offset that must be added to the angle corresponding to the start of the range where the mu ratio
! is approximately constant (or to start_angle_mu) in order to obtain the starting point of the angular range for polynomial
! fitting of the mu-corrected DCS as a function of cos(theta) when the partial-wave DCS is an increasing function of kmax.

! fitEnd_mu is the endpoint of the angular range for fitting of the mu-corrected DCS by a polynomial of cos(theta) when the
! partial-wave DCS is an increasing function of kmax.

! MA_period_theta_mu is used to specify the moving average period for additional smoothing of the angular dependence of the
! normalized PW DCS inside the interval of constant mu. If MA_period_theta_mu=0, then its value will be determined from the
! absolute value of parameter theta_mu (it is the number of points from 180-|theta_mu| to |theta_mu|).
if (MA_period_theta_mu<0) then
	print '(A)', 'Error in BREMS_FIT: MA_period_theta_mu cannot be negative.'
	print *
	stop
end if

! Parameter "theta_mu" is used for determining a fixed value of mu when the other methods fail. In such a case, the fixed value
! of mu is calculated at a specific value of theta, which is specified by parameter theta_mu. This approach relies on the fact that
! the values of the PW DCS used for the kmax-fitting are preprocessed by normalizing and averaging over a large number of consecutive
! values of theta (this number is specified by parameter "MA_period_theta_mu"). Consequently, it is reasonable to expect that the random
! errors in those values of PW DCS are sufficiently small to ensure a high accuracy of the kmax-fitted DCS, especially if all the values
! of theta used for the mentioned averaging can be grouped in pairs of values symmetric with respect to 90 deg. |theta_mu| cannot be less
! than 90. If theta_mu > 0, then this approach will be applied if the other methods of determining a fixed value of mu fail. If the PW DCS
! increases with kmax, then the fixed value of mu will be determined at the angle that is symmetrical to the specified value of theta_mu
! with respect to 90 deg, i.e., at 180 - theta_mu. For example, if theta_mu is 110 and the PW DCS increases with kmax, then the fixed
! value of mu will be determined for the angle of 70 deg. If theta_mu < 0, then this method of determining a fixed value of mu will not
! be applied (however, |theta_mu| may still be used for determining MA_period_theta_mu, as explained above).
if (dabs(theta_mu)<90d0-1d-12) then
	print '(A)', 'Error in BREMS_FIT: |theta_mu| cannot be less than 90.'
	print *
	stop
end if

! Parameter "OF_type_mu" indicates the type of the objective function (OF) to be used during the simplex fitting as a part of optimization of
! the scale factor "mu". "OF_type_mu=1" indicates the squared angular integral of the difference |DCS_mu - DCS_ext|, where DCS_ext is the
! polynomial approximation of DCS_mu. "OF_type_mu=2" indicates the sum of squared relative deviations of DCS_ext from DCS_mu. "OF_type_mu=3"
! differs from "OF_type_mu=2" only by an additional weighting factor of the mentioned squared relative deviations, which is equal to sin(theta) squared.
if (OF_type_mu<1.or.OF_type_mu>3) then
	print '(A)', 'Error in BREMS_FIT: OF_type_mu must be equal to 1, 2, or 3.'
	print *
	stop
end if

! Parameter "DCS_fit_mu" indicates if the kmax-fitted DCS must be used for comparison with the mu-corrected DCS during
! optimization of the scale factor "mu", if the relative correction of the DCS due to the kmax-fitting is between "thrCorr_mu" and
! "maxCorr_mu" in a sufficiently wide angular interval. Allowed values: 0 (do not use the kmax-fitted DCS during optimization of mu),
! 1 (use the kmax-fitted DCS only when calculating the final standard deviation after the simplex fitting), 2 (use the kmax-fitted DCS
! both when calculating the final standard deviation after the simplex fitting and in the definition of the OF for the simplex fitting).
if (DCS_fit_mu<0.or.DCS_fit_mu>2) then
	print '(A)', 'Error in BREMS_FIT: DCS_fit_mu must be equal to 0, 1, or 2.'
	print *
	stop
end if
if (DCS_fit_mu==2.and.OF_type_mu==1) then
	print '(A)', 'Error in BREMS_FIT: DCS_fit_mu cannot be equal to 2 when OF_type_mu is equal to 1.'
	print *
	stop
end if

! fitRef_mu[1,2] is the sequence number (0, 1 or 2) of the reference function that must be used as the divisor of the mu-corrected DCS
! in order to obtain the dependent variable of the polynomial fitting when the partial-wave DCS is an increasing function of kmax
! or a decreasing function of kmax, respectively. If fitRef_mu=3, then both fitRef_mu=1 and fitRef_mu=2 will be tried, and the
! value corresponding to the minimum deviation of the polynomial fit from the mu-corrected DCS will be chosen. If fitRef_mu=4, then
! all three alternatives (0, 1, and 2) will be tried. If fitRef_mu=-1, then only fitRef_mu=0 and fitRef_mu=1 will be tried.
! If fitRef_mu=-2, then only fitRef_mu=0 and fitRef_mu=2 will be tried.

if (fitRef_mu(1)<-2.or.fitRef_mu(1)>4) then
	print '(A)', 'Error in BREMS_FIT: fitRef_mu1 cannot be less than -2 or greater than 4.'
	print *
	stop
end if
if (fitRef_mu(2)<-2.or.fitRef_mu(2)>4) then
	print '(A)', 'Error in BREMS_FIT: fitRef_mu2 cannot be less than -2 or greater than 4.'
	print *
	stop
end if

! fitLog_mu[1,2] is the indicator (0, 1 or 2) of using the logarithm of the mu-corrected DCS (or of its ratio to the reference function)
! during the polynomial fitting. If fitLog_mu=0, then the logarithm will not be used. If fitLog_mu=1, then only the logarithm will be used.
! If fitLog_mu=2, then both approaches will be tried, and the value corresponding to the minimum deviation of the polynomial fit from the
! mu-corrected DCS will be chosen.

if (fitLog_mu(1)<0.or.fitLog_mu(1)>2) then
	print '(A)', 'Error in BREMS_FIT: fitLog_mu1 must be equal to 0, 1, or 2.'
	print *
	stop
end if
if (fitLog_mu(2)<0.or.fitLog_mu(2)>2) then
	print '(A)', 'Error in BREMS_FIT: fitLog_mu2 must be equal to 0, 1, or 2.'
	print *
	stop
end if

! "tol_corr_mu" is the tolerance of the relative correction of the DCS due to the kmax-fitting, which is used to increase the maximum
! endpoint of the angular range (theta'') for fitting of the mu-corrected DCS by a polynomial of cos(theta) when the partial-wave DCS
! is a decreasing function of kmax and an irregularity is found in the angular dependence of the mu-corrected DCS (see also the
! description of parameter "fitEndOffset_mu_min"). The mentioned increase occurs after locating the angular range where the values of
! the mentioned relative correction are less than tol_corr_mu. If the endpoint of the latter angular range (theta_tol) is greater than
! the angle corresponding to the mentioned irregularity (theta_irreg), then the maximum theta'' is set equal to min(theta_tol, theta_end),
! where theta_end is the endpoint of the range of constant mu (or the value of parameter "end_angle_mu"). If theta_tol is less than
! theta_irreg, but greater than the arithmetic average of theta_irreg and the angle that is offset by fitEndOffset_mu_min relative to
! theta_irreg to smaller angles, then the maximum theta'' is set equal to the value that is symmetric to the angle of the irregularity
! relative to theta_tol, unless the value obtained in this way is greater than theta_end. I.e., in this case the maximum theta'' is equal
! to min(2*theta_tol-theta_irreg, theta_end). In any case, all smaller values of theta'' are increased by the same amount, so that the
! intervals between the adjacent values of theta'' do not change.
if (tol_corr_mu<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_corr_mu cannot be negative.'
	print *
	stop
end if

! fitDegree_mu1 or fitDegree_mu2 is the degree of the polynomial used for fitting the mu-corrected DCS when the partial-wave DCS is an
! increasing function of kmax or a decreasing function of kmax, respectively. If the partial-wave DCS is a decreasing function of kmax,
! then all values of fitDegree_mu from fitDegree_mu_min(2) to fitDegree_mu_max(2) are tested. If either fitDegree_mu_min or fitDegree_mu_max
! is specified with the minus sign, then the polynomial fitting is replaced by the cubic spline fitting. In the latter case, fitDegree means
! the number of inter-knot intervals (which is one less than the number of knots), and all knots are equidistant. The argument of both
! the polynomial fitting and the spline fitting is sin(0.5*theta)^2, or, equivalently, -cos(theta).
if (iabs(fitDegree_mu_min(1))/=iabs(fitDegree_mu_max(1))) then
	print '(A)', 'Error in BREMS_FIT: |fitDegree_mu_min1| must be equal to |fitDegree_mu_max1|.'
	print *
	stop
end if
if (fitDegree_mu_max(1)==0) then
	print '(A)', 'Error in BREMS_FIT: fitDegree_mu_max1 cannot be zero.'
	print *
	stop
end if
if (iabs(fitDegree_mu_max(1))>50) then
	print '(A)', 'Error in BREMS_FIT: |fitDegree_mu_max1| cannot be greater than 50.'
	print *
	stop
end if
if (iabs(fitDegree_mu_min(2))>iabs(fitDegree_mu_max(2))) then
	print '(A)', 'Error in BREMS_FIT: |fitDegree_mu_min2| cannot be greater than |fitDegree_mu_max2|.'
	print *
	stop
end if
if (fitDegree_mu_min(2)==0) then
	print '(A)', 'Error in BREMS_FIT: fitDegree_mu_min2 cannot be zero.'
	print *
	stop
end if
if (iabs(fitDegree_mu_max(2))>50) then
	print '(A)', 'Error in BREMS_FIT: |fitDegree_mu_max2| cannot be greater than 50.'
	print *
	stop
end if
if (iabs(fitDegree_mu_min(2))<iabs(fitDegree_mu_max(2)).and.n_fitEndOffset_mu==1) then
	if (fitDegree_mu_min(2)>0) then
		print '(A)', 'Error in BREMS_FIT: multiple values of the degree of the mu-fitting polynomial are not allowed when a fixed value of fitEndOffset_mu is used.'
		print *
		stop
	else
		print '(A)', 'Error in BREMS_FIT: multiple values of the number of knots of the mu-fitting spline function are not allowed when a fixed value of fitEndOffset_mu is used.'
		print *
		stop
	end if
end if

! polyn_mode_mu[1,2] indicates the point of joining the unfitted mu-corrected DCS with its polynomial approximation
! when constructing the final DCS:
! 1 - it is the ending (starting) point of the polynomial fitting interval if the DCS decreases (increases) with kmax,
! 2 - it is the starting (ending) point of the polynomial fitting interval if the DCS decreases (increases) with kmax,
! 0 or 3 - the polynomial fit is not used for constructing the final DCS (it is used only for optimization of the scale factor "mu").
! In the case 1 or 2, the polynomial fit will be used for constructing the final DCS at all angles greater than the
! indicated point if the DCS decreases with kmax, and at all smaller angles otherwise.
if (polyn_mode_mu(1)<0.or.polyn_mode_mu(1)>3) then
	print '(A)', 'Error in BREMS_FIT: polyn_mode_mu1 cannot be negative or greater than 3.'
	print *
	stop
end if
if (polyn_mode_mu(2)<0.or.polyn_mode_mu(2)>3) then
	print '(A)', 'Error in BREMS_FIT: polyn_mode_mu2 cannot be negative or greater than 3.'
	print *
	stop
end if

! compRef_mu is the sequence number (1 or 2) of the reference function that must be used for comparison with the mu-corrected
! PW DCS at the start of stage 3.
if (compRef_mu<0.or.compRef_mu>2) then
	print '(A)', 'Error in BREMS_FIT: compRef_mu must be equal to 0, 1 or 2.'
	print *
	stop
end if

! If output_mu = +/-1, then a file with the values of endpoints of the "optimum" angular interval for calculation of the scale factor "mu"
! and with the values of r.m.s. and maximum relative deviations of the mu-corrected DCS from the reference DCS indicated by parameter
! "compRef_mu" will be updated, and a file with the values of the mu-corrected DCS and the reference DCS for all angles will be created.
! Those files contain the data for "shift 0". If output_mu=2, then, in addition to the mentioned files, a file with the same format as the
! first of the mentioned two files and with the data for each shift will be updated. If output_mu = 0, then those files will not be updated.
! If output_mu=-1, then the program will exit immediately after updating the first two mentioned files, and the kmax-fitting will not be performed.
if (output_mu<-1.or.output_mu>2) then
	print '(A)', 'Error in BREMS_FIT: output_mu must be equal to 0, +/-1, or 2.'
	print *
	stop
end if

! "mu" is a fixed non-zero value of the scale factor mu to be used in conjunction with the option "output_mu=-1".
! If mu = 0, then the value of the scale factor will be optimized iteratively.
if (mu0/=0d0.and.output_mu/=-1) then
	print '(A)', 'Error in BREMS_FIT: parameter "mu" can be non-zero only when output_mu=-1.'
	print *
	stop
end if

! "mu_ref_max" is the maximum allowed "reference" value of the scale factor mu. If the value of mu=mu_ref determined by stretched exponential
! fitting of the kmax-dependence of the average mu over the entire angular interval corresponding to approximately angle-independent mu(kmax) is
! between 1 and mu_ref_max, and two or more reference functions have to be tested during the polynomial fitting when estimating the optimal
! mu, then the choice of the "optimal" reference function will be based on proximitty of the corresponding value of mu to mu_ref.
! If mu_ref_max <= 1, then this modification will not be applied (i.e., the reference function corresponding to the minimum deviation of the
! polynomial fit from the mu-corrected DCS will be chosen).

! "verbosity_mu" is a "switch" (0 or 1) controlling output of messages about mu-fitting errors at the start of stage 3, when the initial
! analysis of the scaling propoerties of the angular dependence of the partial-wave DCS is performed. If verbosity_mu = 0, then only the
! messages corresponding to the first (smallest) degree of the mu-fitting polynomial will be output. If verbosity_mu = 1, then the error
! messages corresponding to all fitting degrees will be output.
if (verbosity_mu<0.or.verbosity_mu>1) then
	print '(A)', 'Error in BREMS_FIT: verbosity_mu must be equal to 0 or 1.'
	print *
	stop
end if

! Parameters polyn_thr_mu(1:2), maxDeg_mu(1:2), minDeg_mu(1:2) are counterparts of polyn_thr_DCS(1:2), maxDeg_DCS(1:2), and minDeg_DCS(1:2),
! respectively, to be used inside the angular range of approximately constant scale factor "mu".
if (maxDeg_mu(1)<1.or.maxDeg_mu(1)>27) then
	print '(A)', 'Error in BREMS_FIT: parameter maxDeg_mu1 must be positive and less than 28.'
	print *
	stop
end if
if (maxDeg_mu(2)<1.or.maxDeg_mu(2)>27) then
	print '(A)', 'Error in BREMS_FIT: parameter maxDeg_mu2 must be positive and less than 28.'
	print *
	stop
end if
if (minDeg_mu(1)<0.or.minDeg_mu(1)>maxDeg_mu(1)) then
	print '(A)', 'Error in BREMS_FIT: parameter minDeg_mu1 cannot be negative or greater than maxDeg_mu1.'
	print *
	stop
end if
if (minDeg_mu(2)<0.or.minDeg_mu(2)>maxDeg_mu(2)) then
	print '(A)', 'Error in BREMS_FIT: parameter minDeg_mu2 cannot be negative or greater than maxDeg_mu2.'
	print *
	stop
end if

! If kmax_fit > 0, then it is interpreted as the maximum value of kmax.
! If kmax_fit = -1, then all available cross section data will be used for fitting.

! kmin_fit is the minimum allowed value of Kmax after the reduction caused by the limit on the maximum error.

if (kmax_fit>0) then
	kmax_tot=kmax_fit
else
	kmax_tot=sz
end if

if (theta_min_deg<0d0.or.theta_min_deg>18d1) then
	print '(A)', 'Error in BREMS_FIT: theta_min must be non-negative and not greater than 180.'
	print *
	stop
end if
theta_min=theta_min_deg/18d1*pi

if (theta_max_deg(1)<0d0.or.theta_max_deg(1)>18d1.or.theta_max_deg(1)<theta_min_deg) then
	print '(A)', 'Error in BREMS_FIT: theta_max1 must be non-negative, greater than or equal to theta_min and not greater than 180.'
	print *
	stop
end if
theta_max(1)=theta_max_deg(1)/18d1*pi

if (np(1)<0.or.np(1)>1801) then
	print '(A)', 'Error in BREMS_FIT: np1 must be non-negative and less than 1802.'
	print *
	stop
end if
if (theta_max(1)==theta_min.and.np(1)>0) np(1)=1

if (np(2)>0) then
	npoints=np(1)+np(2)
	if (npoints>1801) then
		print '(A)', 'Error in BREMS_FIT: np1+np2 must be less than 1802.'
		print *
		stop
	end if
	if (theta_max_deg(2)<=theta_max_deg(1).or.theta_max_deg(2)>18d1) then
		print '(A)', 'Error in BREMS_FIT: when np2 > 0, theta_max2 must be greater than theta_max1 and not greater than 180.'
		print *
		stop
	end if
else if (np(2)==0) then
	npoints=np(1)
else
	print '(A)', 'Error in BREMS_FIT: np2 must be non-negative.'
	print *
	stop
end if
np(2)=np(2)+1
theta_max(2)=theta_max_deg(2)/18d1*pi

if (theta_min_deg>=1d-6.and.fit_SF_DCS/=2) then
	print '(A,F10.6,A)', 'Error in BREMS_FIT: fit_SF_DCS must be equal to 2, because the starting angle (',theta_min_deg,') is too large. In order to use fit_SF_DCS=1 or fit_SF_DCS=+/-3, the starting angle must be zero.'
	print *
	stop
end if

if (npoints_plus>0) then
	n_offset=npoints-npoints_plus
else
	n_offset=-1
end if

! tol(1) is the tolerance of the limiting value of the cross section.
if (tol(1)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: tol(1) must be positive.'
	print *
	stop
end if

! tol(2) is the tolerance of ln(d), where d is the constant term in the stretching exponent in the expression
! of the approximate cross section.
if (tol(2)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: tol(2) must be positive.'
	print *
	stop
end if

! tol(3) is the tolerance of sqrt(h), where h is the ratio of the slope and intercept of the stretching exponent.
if (tol(3)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: tol(3) must be positive.'
	print *
	stop
end if

! rtol(1) is the relative tolerance of the maximum difference between the limiting value of the cross section and the unfitted cross section inside the fitting interval.
if (rtol(1)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: rtol(1) must be positive.'
	print *
	stop
end if

! rtol(2) is the relative tolerance of ln(d).
if (rtol(2)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: rtol(2) must be positive.'
	print *
	stop
end if

! rtol(3) is the relative tolerance of sqrt(h).
if (rtol(3)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: rtol(3) must be positive.'
	print *
	stop
end if

! tol_range_max is the maximum relative range of the cross section (CS or DCS) allowed for skipping the kmax-fitting.
! If the range of relative variation of (D)CS in the current range of values of kmax is less than tol_range, then
! the fitting will not be performed, i.e., the final (D)CS will be set equal to the one obtained by truncating the
! series at the last value of kmax. Otherwise, the fitting will be performed, i.e., the final (D)CS will be set
! equal to the saturation value ("(D)CS[kmax->Inf]") returned by the fitting procedure. If the dependence of (D)CS
! on kmax is not suitable for fitting (i.e., not monotonous or out-of-sequence with respect to the one corresponding
! to the previous angle), then the value of tol_range will be increased by a factor of 2 or 2.5. This is done until
! the mentioned error condition does not occur or until tol_range exceeds tol_range_max. If tol_range is equal to
! tol_range_max, then the behavior of the program after detecting the mentioned error condition is different for
! CS and for DCS. In the case of fitting the CS, the program terminates the fitting for the current "shift" with an
! error message and flags this shift as a fitting failure (during the further processing, the CS fitting results
! corresponding to this shift will be excluded). In the case of fitting the DCS, each error point is replaced by the
! original "unfitted" value by default, as long as the number of consecutive error points in the angular dependence
! of DCS does not exceed a predefined value specified by parameter "nErrMax". Otherwise, the further behavior of the
! program during the fitting of the DCS depends on the value of parameter "tol_range_max2".
if (tol_range_max<tol_test(1)*(1d0-1d-12).or.tol_range_max>tol_test(n_tol_test)*(1d0+1d-12)) then
	print '(''Error in BREMS_FIT: tol_range_max must be between '',1pE8.1,'' and '',1pE8.1,''.'')', tol_test(1), tol_test(n_tol_test)
	print *
	stop
end if

! tol_range_max2 is used during kmax-fitting of the DCS after the number of consecutive irrecoverable error points
! in the angular dependence of the DCS exceeds the value specified by parameter "nErrMax". If tol_range_max2 is
! equal to tol_range_max, then the program terminates the fitting for the current "shift" with an error message
! and flags this shift as a fitting failure (during the further processing, the DCS fitting results corresponding
! to this shift will be excluded). If tol_range_max2 is greater than tol_range_max, then the variables tol_range
! and tol_range_max are increased simultaneously (in the same steps as before). This is done until the number of
! consecutive error points exceeds "nErrMax", or until tol_range_max exceeds tol_range_max2 (in the latter case,
! the current shift is flagged as a fitting failure). Parameter "tol_range_max2" makes it possible to increase
! tol_range not after the first fitting error, but only after the number of consecutive errors exceeds nErrMax
! (see also the description of parameter "tol_range_max"). Parameter "tol_range_max2" cannot be less than "tol_range_max".
if (tol_range_max2<tol_range_max*(1d0-1d-12).or.tol_range_max2>tol_test(n_tol_test)*(1d0+1d-12)) then
	print '(''Error in BREMS_FIT: tol_range_max2 must be between tol_range_max and '',1pE8.1,''.'')', tol_test(n_tol_test)
	print *
	stop
end if

! max_min_ratio_thr is the maximum allowed ratio of the maximum and minimum values of the DCS in the interval from 0 to 180 deg
! when the angular dependence of the DCS is allowed to have a minimum. I.e., if the value of the mentioned ratio is less than
! or equal to max_min_ratio_thr, then the DCS is allowed to have a minimum, and if the mentioned ratio is greater than
! max_min_ratio_thr, then the DCS is not allowed to have a minimum.
if (max_min_ratio_thr<1d0) then
	print '(A)', 'Error in BREMS_FIT: max_min_ratio_thr cannot be less than 1.'
	print *
	stop
end if

! range_ratio_max is the maximum allowed ratio of the values of the range of variation of the CS in any two
! fitting intervals ("shifts"). If it is exceeded, then the results obtained for the fitting interval with the
! larger range of variation will be ignored.
if (range_ratio_max<1d0) then
	print '(A)', 'Error in BREMS_FIT: range_ratio_max cannot be less than 1.'
	print *
	stop
end if

! tol_err_test is the maximum allowed relative difference of the original (unfitted) CS and the fitted CS for performing
! the error test. If the absolute value of the mentioned difference is less than tol_err_test, then the error test will be
! performed, otherwise it will not be performed. The error test is performed by redoing the fitting (i.e., calculating the
! extrapolated CS) at several smaller values of the endpoint of the range of values of kmax where the fitting is performed and
! then comparing the values of CS[kmax->Inf] returned by the fitting procedure with the original ("optimal") value, corresponding
! to the absolute maximum of the mentioned endpoint.
if (tol_err_test>1d0) then
	print '(A)', 'Error in BREMS_FIT: tol_err_test cannot exceed 1.'
	print *
	stop
end if

! If fitMode = 0, then only the CS data will be processed, otherwise both the CS and the DCS data will be processed.
! If fitMode = -1, then the program will skip the kmax-fitting of the DCS (only the optional angular spline fitting and extrapolation of the angular dependence will be performed).
! If fitMode = 1 and nErr < nErrMax, then an irrecoverable error during the kmax-fitting of the DCS will cause replacement of the fitted DCS with the original DCS.
! If fitMode = 2 and nErr < nErrMax, then an irrecoverable error during the kmax-fitting of the DCS will cause replacement of the fitted DCS with the log-linearly interpolated value.
if (fitMode<-1.or.fitMode>2) then
	print '(A)', 'Error in BREMS_FIT: fitMode must be 0, +/-1 or 2.'
	print *
	stop
end if
if (npoints==0) then
	fitMode=0
else if (fitMode==0) then
	npoints=0
end if

if (T(1)>T1_CS_mode_thr+1d-13.and.T(2)>T2_CS_mode_thr+1d-13.and.T(2)/T(1)>tip_thr*(1d0+1d-14).and.fitMode==0) then
	print '(A)', 'Error in BREMS_FIT: if T1 > T1_CS_mode_thr and T2 > T2_CS_mode_thr and T2/T1 > tip_thr, then parameter "fitMode" and at least one of parameters "np1" and "np2" must be nonzero.'
	print *
	stop
end if

! theorSD_CS and theorSD_DCS indicate if the theoretical estimate of the uncertainty of the fitted (D)CS (returned by the
! kmax-fitting procedure) should be added in quadrature with the empirical standard deviation over multiple "shifts".
if (theorSD_CS<0.or.theorSD_CS>1) then
	print '(A)', 'Error in BREMS_FIT: parameter theorSD_CS must be equal to 0 or 1.'
	print *
	stop
end if
if (theorSD_DCS<0.or.theorSD_DCS>1) then
	print '(A)', 'Error in BREMS_FIT: parameter theorSD_DCS must be equal to 0 or 1.'
	print *
	stop
end if

! err_corr_ratio is the fraction of the absolute correction of the partial-wave (D)CS due to kmax-fitting that must be added in quadrature
! to the initial estimate of the uncertainty of the (D)CS.
if (err_corr_ratio<0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter err_corr_ratio cannot be negative.'
	print *
	stop
end if
if (err_corr_ratio>1d0) then
	print '(A)', 'Error in BREMS_FIT: parameter err_corr_ratio cannot be greater than 1.'
	print *
	stop
end if

! simple_fit_CS and simple_fit_DCS indicate if the stretched-exponential fitting must be simplified by requiring that the fitted values
! corresponding to the initial and ending points of the kmax-fitting interval are exactly equal to the corresponding empirical values.
if (simple_fit_CS<0.or.simple_fit_CS>1) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_fit_CS must be equal to 0 or 1.'
	print *
	stop
end if
if (simple_fit_DCS<0.or.simple_fit_DCS>1) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_fit_DCS must be equal to 0 or 1.'
	print *
	stop
end if

! simple_exp_CS and simple_exp_DCS indicate if the simple exponential approximation of the dependence of (D)CS on kmax
! must be used. This option is applied either in the region of increase with kmax (simple_exp=1), or in the region of decrease
! with kmax (simple_exp=2), or both (simple_exp=3), if the reduced sum of squared residuals corresponding to the simple exponential
! approximation does not exceed the reduced sum of squared residuals corresponding to the stretched exponential approximation
! by a factor greater than 1 + simple_exp_thr_(D)CS  (see also the description of parameters simple_exp_thr_CS and simple_exp_thr_DCS).
! Any fixed value of the stretching exponent "d" may be used for the simple exponential fitting (thus, a more accurate term for
! this approximation is "fixed d approximation" rather than "simple exponential", because the latter term usally implies d = 1).
if (simple_exp_CS<0.or.simple_exp_CS>3) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_exp_CS must be equal to 0, 1, 2, or 3.'
	print *
	stop
end if
if (simple_exp_DCS<0.or.simple_exp_DCS>3) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_exp_DCS must be equal to 0, 1, 2, or 3.'
	print *
	stop
end if

! simple_exp_thr_CS and simple_exp_thr_DCS(1:2) are the threshold values of the relative deviations of the reduced sum of squared
! residuals (i.e., the sum of squared residuals divided by the number of degrees of freedom) obtained using a simple exponential
! approximation of the function (D)CS(kmax) from the corresponding reduced sum of squared residuals obtained using the stretched
! exponential approximation. If the mentioned relative deviation is greater than the threshold value, then the simple exponential
! approximation will not be applied. The suffix "1" or "2" corresponds to the increase or decrease of the partial-wave DCS with
! increasing kmax, respectively).
if (simple_exp_thr_CS<-1d0) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_exp_thr_CS cannot be less than -1.'
	print *
	stop
end if
if (simple_exp_thr_DCS(1)<-1d0) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_exp_thr_DCS1 cannot be less than -1.'
	print *
	stop
end if
if (simple_exp_thr_DCS(2)<-1d0) then
	print '(A)', 'Error in BREMS_FIT: parameter simple_exp_thr_DCS2 cannot be less than -1.'
	print *
	stop
end if

! d_exp_CS and d_exp_DCS(1:2) are the fixed values of parameter "d" (the stretching exponent) of the stretched-exponential fitting function to be used
! when the "simple exponential" option is selected (see above) for fitting the kmax-dependence of the partial-wave CS or DCS, respectively (the suffix
! "1" or "2" corresponds to the increase or decrease of the partial-wave DCS with increasing kmax, respectively). If a value of an exponent is specified
! with the minus sign, then the simple exponential fitting will be performed using the absolute value of the specified exponent, and in the case of a
! failure of the simple exponential fitting (with a fixed value of d) the fitting results corresponding to a more general four- or five-parameter fitting
! (with adjustable d) will be used instead.
if (d_exp_CS==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_exp_CS cannot be zero.'
	print *
	stop
end if
if (d_exp_DCS(1)==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_exp_DCS1 cannot be zero.'
	print *
	stop
end if
if (d_exp_DCS(2)==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_exp_DCS2 cannot be zero.'
	print *
	stop
end if

! d_polyn_CS and d_polyn_DCS(1:2) are the fixed values of parameter "d" (the stretching exponent) of the argument of the polynomial used for fitting
! the kmax-dependence of the partial-wave CS or DCS, respectively. The suffix "1" or "2" corresponds to the increase or decrease of the partial-wave DCS
! with increasing kmax, respectively. If d_polyn > 0, then the polynomial fitting will always use d = d_polyn and a non-adjustable initial value of b
! (the factor in the argument of the exponential, which is always optimized before the polynomial fitting). If d_polyn < 0, then the value of 
! d = |d_polyn| and a non-adjustable initial value of b would be used only in the case of a failure of the preceding three-, four- or five-parameter
! stretched-exponential fitting. In other cases, the argument of the polynomial would be set equal to the exponential obtained by the previous
! stretched-exponential fitting.
if (d_polyn_CS==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_polyn_CS cannot be zero.'
	print *
	stop
end if
if (d_polyn_DCS(1)==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_polyn_DCS1 cannot be zero.'
	print *
	stop
end if
if (d_polyn_DCS(2)==0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_polyn_DCS2 cannot be zero.'
	print *
	stop
end if

! d_init_CS and d_init_DCS(1:2) are the initial values of parameter "d" (the stretching exponent) of the stretched-exponential fitting function
! to be used when fitting the kmax-dependence of the partial-wave CS or DCS, respectively (the suffix "1" or "2" corresponds to the increase or
! decrease of the partial-wave DCS with increasing kmax, respectively). If vary_h_(D)CS > 1, then d_init_(D)CS(1:2) means the geometric average
! of the maximum and minimum initial values of d to be tested (the range of variation of ln(d) is in such a case equal to 10).
if (d_init_CS<=0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_init_CS must be positive.'
	print *
	stop
end if
if (d_init_DCS(1)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_init_DCS1 must be positive.'
	print *
	stop
end if
if (d_init_DCS(2)<=0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter d_init_DCS2 must be positive.'
	print *
	stop
end if

! polyn_thr_CS and polyn_thr_DCS(1:2) are the threshold absolute values of the relative correction of the CS or DCS due to the stretched-
! exponential fitting of the dependence (D)CS(kmax), which must be exceeded in order to apply the polynomial fitting of (D)CS
! as a function of exp(-a*kmax^d). The polynomial fitting will be also applied in the case of a fitting error during the stretched-
! exponential fitting. polyn_thr_DCS1 is used when the dependence DCS(kmax) is an increasing function, and polyn_thr_DCS2 is used
! when the dependence DCS(kmax) is a decreasing function.

! minDeg_(D)CS and maxDeg_(D)CS indicate the minimum and maximum degree of the polynomial to be used when fitting the dependence of (D)CS on exp(-a*kmax^d).
! "1" or "2" appended to "minDeg_DCS" and "maxDeg_DCS" indicate the direction of change of the PW DCS as a function of kmax required to
! apply the specified values of minDeg_DCS and maxDeg_DCS: "1" corresponds to increase with kmax, and "2" corresponds to decrease.
if (maxDeg_CS<1.or.maxDeg_CS>27) then
	print '(A)', 'Error in BREMS_FIT: parameter maxDeg_CS must be positive and less than 28.'
	print *
	stop
end if
if (maxDeg_DCS(1)<1.or.maxDeg_DCS(1)>27) then
	print '(A)', 'Error in BREMS_FIT: parameter maxDeg_DCS1 must be positive and less than 28.'
	print *
	stop
end if
if (maxDeg_DCS(2)<1.or.maxDeg_DCS(2)>27) then
	print '(A)', 'Error in BREMS_FIT: parameter maxDeg_DCS2 must be positive and less than 28.'
	print *
	stop
end if
if (minDeg_CS<0.or.minDeg_CS>maxDeg_CS) then
	print '(A)', 'Error in BREMS_FIT: parameter minDeg_CS cannot be negative or greater than maxDeg_CS.'
	print *
	stop
end if
if (minDeg_DCS(1)<0.or.minDeg_DCS(1)>maxDeg_DCS(1)) then
	print '(A)', 'Error in BREMS_FIT: parameter minDeg_DCS1 cannot be negative or greater than maxDeg_DCS1.'
	print *
	stop
end if
if (minDeg_DCS(2)<0.or.minDeg_DCS(2)>maxDeg_DCS(2)) then
	print '(A)', 'Error in BREMS_FIT: parameter minDeg_DCS2 cannot be negative or greater than maxDeg_DCS2.'
	print *
	stop
end if

! polyn_relErr_tol is the maximum allowed relative uncertainty of the zero-degree term obtained by the polynomial kmax-fitting.
if (polyn_relErr_tol<=0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter polyn_relErr_tol must be positive.'
	print *
	stop
end if

! vary_h_CS and vary_h_DCS indicate if the parameter "h" (slope coefficient of the stretching exponent) must be optimized when fitting
! the CS and the DCS, respectively. If |vary_h_CS(DCS)| > 0, then it is interpreted as the number of the fitting cycles. If vary_h_CS
! or vary_h_DCS is zero, then the corresponding stretching exponent will not depend on kmax (i.e., the mentioned slope coefficient will
! be zero). If vary_h_(D)CS > 0, then parameter h will be allowed to be non-zero only when (D)CS increases with kmax. If vary_h_(D)CS < 0,
! then parameter h will be allowed to be non-zero regardless of the direction of change of (D)CS as function of kmax.
if (iabs(vary_h_CS)>vary_h_max) then
	print '(''Error in BREMS_FIT: parameter vary_h_CS cannot be greater than'',I5,'' or less than'',I6,''.'')', vary_h_max, -vary_h_max
	print *
	stop
end if
if (iabs(vary_h_DCS)>vary_h_max) then
	print '(''Error in BREMS_FIT: parameter vary_h_DCS cannot be greater than'',I5,'' or less than'',I6,''.'')', vary_h_max, -vary_h_max
	print *
	stop
end if

! Nfit_(D)CS indicates the number of values of kmax inside the fitting interval. This number corresponds to
! fitRange_(D)CS = 2 (the number corresponding to fitRange_(D)CS = 1 will be less by half). If Nfit_(D)CS = 0, then
! this number will be calculated automatically from the values of parameters fitRange_(D)CS, shift_k_mode_(D)CS
! and kmax_fit. If Nfit_(D)CS < 0, then this parameter will be interpreted as the opposite of the value of
! kmax_fit that should be used for calculating the value of Nfit corresponding to fitRange_(D)CS = 2. In the
! case shift_k_mode_(D)CS=3, the value of Nfit_(D)CS (in conjunction with fitRange_(D)CS) defines the minimum
! width of the fitting interval (corresponding to shift 0).
if (Nfit_CS/=0.and.Nfit_CS<5.and.Nfit_CS>-7) then
	print '(A)', 'Error in BREMS_FIT: illegal value of parameter Nfit_CS.'
	print *
	stop
end if
if (Nfit_CS<0) Nfit_CS=nFitPoints(0,-Nfit_CS,2)
if (Nfit_DCS/=0.and.Nfit_DCS<5.and.Nfit_DCS>-7) then
	print '(A)', 'Error in BREMS_FIT: illegal value of parameter Nfit_DCS.'
	print *
	stop
end if
if (Nfit_DCS<0) Nfit_DCS=nFitPoints(0,-Nfit_DCS,2)

! fitRange_CS and fitRange_DCS indicate the method of calculating the width of the fitting interval
! when fitting the CS and the DCS, respectively. The allowed values of those two parameters are 1, 2, and 3.
! The value "2" corresponds to a fitting interval that is wider by a factor of 2 than with fitRange_(D)CS=1.
! The value "3" indicates that both fitting intervals should be used, and the corresponding fitting results should be averaged.
if (fitRange_CS<1.or.fitRange_CS>3) then
	print '(A)', 'Error in BREMS_FIT: parameter fitRange_CS must be equal to 1, 2, or 3.'
	print *
	stop
end if
if (fitRange_DCS<1.or.fitRange_DCS>3) then
	print '(A)', 'Error in BREMS_FIT: parameter fitRange_DCS must be equal to 1, 2, or 3.'
	print *
	stop
end if
! fitRange2_CS and fitRange2_DCS indicate the method of calculating the width of the fitting interval during the
! second pass when fitting the CS and the DCS, respectively. The allowed values of those two parameters are 2 and 3.
! The value "2" corresponds to a fitting interval that coincides with the interval selected during the first pass.
! The value "3" indicates that the interval with the width reduced by half should be used as well,
! and the fitting results should be averaged over both intervals in the same way as for fitRange_(D)CS=3.
if (Npasses_CS==2.and.(fitRange2_CS<2.or.fitRange2_CS>3)) then
	print '(A)', 'Error in BREMS_FIT: parameter fitRange2_CS must be equal to 2 or 3.'
	print *
	stop
end if
if (Npasses_DCS==2.and.(fitRange2_DCS<2.or.fitRange2_DCS>3)) then
	print '(A)', 'Error in BREMS_FIT: parameter fitRange2_DCS must be equal to 2 or 3.'
	print *
	stop
end if

! tol_corr_CS and tol_corr_DCS specify the maximum relative correction of the CS or DCS due to extrapolation,
! which must be excceded in order to add one more varied parameter (the slope coefficient of the stretching exponent).
! This parameter is used only when vary_h_CS or vary_h_DCS is non-zero.

! tol_Nfit specifies the minimum number of values of kmax in the fitting interval when the five-parameter stretched-
! exponential or polynomial fitting is possible (if the number of points is less than tol_Nfit, then the three- or four-
! parameter stretched-exponential fitting will be performed).
if (tol_Nfit<5) then
	print '(A)', 'Error in BREMS_FIT: tol_Nfit must be greater than 4.'
	print *
	stop
end if

! output_interm0 is a "switch", which indicates whether the files "DCS_interm0_....txt" and/or "ShapeFn_interm0_....txt"
! with the original fitting data for individual "shifts" (prior the angular spline fitting) must be created.
if (output_interm0<0.or.output_interm0>1) then
	print '(A)', 'Error in BREMS_FIT: output_interm0 must be equal to 0 or 1.'
	print *
	stop
end if

! output_interm1 is a "switch", which indicates whether the files "DCS_interm1_....txt" and/or "ShapeFn_interm1_....txt"
! with the spline-fitting data for individual "shifts", and the file "Data_interm1.txt" with the corresponding values
! of the spline-fitting parameters must be created.
if (output_interm1<0.or.output_interm1>1) then
	print '(A)', 'Error in BREMS_FIT: output_interm1 must be equal to 0 or 1.'
	print *
	stop
end if

! avg_period_min_(D)CS is the minimum averaging period. If avg_period_min_(D)CS > avg_period_max_(D)CS, then avg_period_min_(D)CS will be set equal to avg_period_max_(D)CS.
! avg_period_max_(D)CS is the maximum averaging period. If avg_period_max_(D)CS exceeds the value calculated from avg_period_max_ratio, then avg_period_max_(D)CS will be set equal to the latter value.
if (avg_period_max_CS<1) then
	print '(A)', 'Error in BREMS_FIT: avg_period_max_CS must be positive.'
	print *
	stop
end if
if (avg_period_max_DCS<1) then
	print '(A)', 'Error in BREMS_FIT: avg_period_max_DCS must be positive.'
	print *
	stop
end if
! avg_period_max_ratio is equal to the ratio of the maximum averaging period and the fitting interval width (with respect to kmax).
if (avg_period_max_ratio<0d0.or.avg_period_max_ratio>0.2500000001d0) then
	print '(A)', 'Error in BREMS_FIT: avg_period_max_ratio must be non-negative and not greater than 0.25.'
	print *
	stop
end if

! shift_k_mode specifies the method used for defining the fitting intervals ("shifts"):
!	1 - shifting by 1 for shift_k_max+1 fits,
!	2 - fixed interval width (corresponding to fitRange=1 or 2) for shift_k_max+1 fits inside a wider interval defined by fitRegionRatio,
!	3 - fixed endpoint (equal to the maximum kmax), but shifting startpoint for shift_k_max+1 fits inside a wider interval defined by fitRegionRatio.
if (shift_k_mode_CS<1.or.shift_k_mode_CS>3) then
	print '(A)', 'Error in BREMS_FIT: shift_k_mode_CS must be equal to 1, 2 or 3.'
	print *
	stop
end if
if (shift_k_mode_DCS<1.or.shift_k_mode_DCS>3) then
	print '(A)', 'Error in BREMS_FIT: shift_k_mode_DCS must be equal to 1, 2 or 3.'
	print *
	stop
end if
if (fitRange_CS==3.and.shift_k_mode_CS==3.or.fitRange_DCS==3.and.shift_k_mode_DCS==3) then
	print '(A)', 'Error in BREMS_FIT: fitRange_(D)CS and shift_k_mode_(D)CS cannot be both equal to 3.'
	print *
	stop
end if
! shift_k_max is equal to the number of shifts minus one. When shift_k_mode = 1, it is equal to the maximum
! decrement of the endpoint of the fitting interval of kmax, and if it exceeds the value calculated from
! shift_k_max_ratio, then shift_k_max will be set equal to the latter value.
if (shift_k_max_CS<0) then
	print '(A)', 'Error in BREMS_FIT: shift_k_max_CS must be non-negative.'
	print *
	stop
end if
if (shift_k_max_DCS<0) then
	print '(A)', 'Error in BREMS_FIT: shift_k_max_DCS must be non-negative.'
	print *
	stop
end if
! shift_k_max2 is equal to the number of shifts minus one during the second pass.
if (shift_k_max2_CS<0) then
	print '(A)', 'Error in BREMS_FIT: shift_k_max2_CS must be non-negative.'
	print *
	stop
end if
if (shift_k_max2_DCS<0) then
	print '(A)', 'Error in BREMS_FIT: shift_k_max2_DCS must be non-negative.'
	print *
	stop
end if
! shift_k_max_ratio is used only when shift_k_mode = 1. It is equal to the ratio of the maximum decrement
! of the endpoint of the fitting interval and the width of the fitting interval (with respect to kmax)
! corresponding to fitRange=2.
if (shift_k_max_ratio<0d0.or.shift_k_max_ratio>0.2500000001d0) then
	print '(A)', 'Error in BREMS_FIT: shift_k_max_ratio must be non-negative and not greater than 0.25.'
	print *
	stop
end if
! fitRegionRatio is used only when shift_k_mode > 1. It is equal to the ratio of the width of the interval containing
! all the fitting intervals ("shifts") to the maximum value of kmax.
if (fitRegionRatio_CS>1d0) then
	print '(A)', 'Error in BREMS_FIT: fitRegionRatio_CS cannot be greater than 1.'
	print *
	stop
end if
if (fitRegionRatio_DCS>1d0) then
	print '(A)', 'Error in BREMS_FIT: fitRegionRatio_DCS cannot be greater than 1.'
	print *
	stop
end if
! maxMovingAvgErrRatio is used only when shift_k_mode > 1. It indicates the maximum ratio of the moving average
! rms error to its minimum value among the shifts. This is one of the three criteria applied for selecting
! the shifts when shift_k_mode > 1. The other two criteria are defined by parameters range_ratio_max and maxShiftErrRatio.
if (maxMovingAvgErrRatio_CS<1d0) then
	print '(A)', 'Error in BREMS_FIT: maxMovingAvgErrRatio_CS cannot be less than 1.'
	print *
	stop
end if
if (maxMovingAvgErrRatio_DCS<1d0) then
	print '(A)', 'Error in BREMS_FIT: maxMovingAvgErrRatio_DCS cannot be less than 1.'
	print *
	stop
end if
! maxShiftErrRatio is used only when shift_k_mode > 1. This is one of the three criteria used for shift selection
! when shift_k_mode_(D)CS > 1 (the other two criteria are defined by parameters "range_ratio_max" and
! "maxMovingAvgErrRatio_(D)CS"). It indicates the maximum ratio of the variable defined by shiftSelection to its
! minimum value among the shifts. In the case shiftSelection=2, the valid values of the (D)CS are from
! optimalValue/maxShiftErrRatio to optimalValue*maxShiftErrRatio, where "optimalValue" is either the maximum
! fitted (D)CS, or the minimum fitted (D)CS (see the description of parameter shiftSelection).
if (maxShiftErrRatio_CS<1d0) then
	print '(A)', 'Error in BREMS_FIT: maxShiftErrRatio_CS cannot be less than 1.'
	print *
	stop
end if
if (maxShiftErrRatio_DCS<1d0) then
	print '(A)', 'Error in BREMS_FIT: maxShiftErrRatio_DCS cannot be less than 1.'
	print *
	stop
end if
! shiftSelection is used only when shift_k_mode > 1, in conjunction with parameter "maxShiftErrRatio". Parameter
! "shiftSelection_(D)CS" defines the meaning of the variable that is minimized or maximized during the selection of
! the "optimal" fitting interval. The possible values of shiftSelection are 1, 2, and 3. In addition, parameter
! "shiftSelection_DCS" is allowed to be equal to 4. The meanings of those values are the following:
!	1 - minimum product of the rms residual and the uncertainty of the kmax-fitted (D)CS,
!	2 - maximum value of the kmax-fitted (D)CS if it is an increasing function of kmax, or minimum value otherwise,
!	3 - minimum autocorrelation of residuals,
!	4 - minimum sum of the mean squared relative residual of the angular fitting (smoothing) and of
!		the squared relative difference of the fitted CS and the angular integral of the kmax-fitted DCS.
if (shiftSelection_CS<1.or.shiftSelection_CS>3) then
	print '(A)', 'Error in BREMS_FIT: shiftSelection_CS must be equal to 1, 2, or 3.'
	print *
	stop
end if
if (shiftSelection_DCS<1.or.shiftSelection_DCS>4) then
	print '(A)', 'Error in BREMS_FIT: shiftSelection_DCS must be equal to 1, 2, 3, or 4.'
	print *
	stop
end if
! fitFunc_CS and fitFunc_DCS control the form of the fitting function: the power function of kmax (fitFunc=1), or the stretched exponential
! of kmax (fitFunc=2). If fitFunc=3, then the power function will be used only if the value of (d + h * k_max) * ln(k_max) is less than d_h_thr.
if (fitFunc_CS<1.or.fitFunc_CS>3) then
	print '(A)', 'Error in BREMS_FIT: fitFunc_CS must be 1, 2, or 3.'
	print *
	stop
end if
if (Npasses_DCS==2.and.fitFunc_DCS<1) then
	print '(A)', 'Error in BREMS_FIT: when Npasses_DCS=2, fitFunc_DCS must be positive.'
	print *
	stop
end if
if (fitFunc_DCS<-3.or.fitFunc_DCS==0.or.fitFunc_DCS>3) then
	print '(A)', 'Error in BREMS_FIT: fitFunc_DCS must be +/-1, +/-2, or +/-3.'
!if (fitFunc_DCS<1.or.fitFunc_DCS>3) then
!	print '(A)', 'Error in BREMS_FIT: fitFunc_DCS must be 1, 2, or 3.'
	print *
	stop
end if
! fitFunc2_CS and fitFunc2_DCS control the form of the fitting function during the second pass.
if (fitFunc2_CS<1.or.fitFunc2_CS>3) then
	print '(A)', 'Error in BREMS_FIT: fitFunc2_CS must be 1, 2, or 3.'
	print *
	stop
end if
if (fitFunc2_DCS<1.or.fitFunc2_DCS>3) then
	print '(A)', 'Error in BREMS_FIT: fitFunc2_DCS must be 1, 2, or 3.'
	print *
	stop
end if

! If maxRelErr > 0, then kmax_tot may be decreased on the basis of the requirement that the maximum relative uncertainty of the 
! CS and the DCS due to uncertainties of the S integrals over all values of kmax must be less than maxRelErr.
if (maxRelErr<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxRelErr must be non-negative.'
	print *
	stop
end if
! If maxRelErr2 > 0, then kmax_tot may be decreased on the basis of the requirement that the maximum relative error of the 
! CS and the DCS due to truncation of the sums with respect to l over all values of kmax must be less than maxRelErr2.
if (maxRelErr2<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxRelErr2 must be non-negative.'
	print *
	stop
end if

! |splineFit_wt| indicates the weighting method applied during the angular spline fitting of the kmax-fitted DCS.
! |splineFit_wt|=1 means no weighting, |splineFit_wt|=2 means weighting by the inverse relative uncertainties squared.
! The sign indicates the weighting method used for averaging the kmax-fitted DCS and its uncertainties over multiple shifts
! during the optimization of the adjustable parameters (the knot spacing and the choice of the reference function,
! spline argument and the logarithm option): splineFit_wt>0 means no weighting, splineFit_wt<0 means weighting by the average
! value of the squared inverse relative uncertainty of the original kmax-fitted DCS (prior to the angular spline fitting).
! When splineFit_wt<0 and wt_avg_DCS=2, the same weights are also used for averaging the spline-fitted DCS over multiple
! shifts (in contrast, when splineFit_wt>0 and wt_avg_DCS=2, the weights are calculated using the uncertainties of the
! spline-fitted DCS).
if (splineFit_wt==0.or.iabs(splineFit_wt)>2) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineFit_wt" must be equal to +/-1 or +/-2.'
	print *
	stop
end if

! |spline_theta_max_thr| is the start of the angular range where the DCS is checked for existence of an extra maximum. If
! spline_theta_max_thr is specified with the minus sign, then it may be temporarily adjusted for the purpose of the angular
! spline fitting of the original (unfitted) DCS (inside the subroutine SplineFitting0_range). In such a case, the values of
! spline_theta_max1 and spline_theta_max2 are modified so that spline_theta_max2 is equal to the adjusted value of
! spline_theta_max_thr, whereas the difference spline_theta_max2 - spline_theta_max1 stays the same.
if (dabs(spline_theta_max_thr)<80d0-1d-12) then
	print '(A)', 'Error in BREMS_FIT: |spline_theta_max_thr| cannot be less than 80.'
	print *
	stop
end if

! kmax_spline is the value of kmax to use for the initial spline fitting of the PW DCS.
! if kmax_spline <= 0, then kmax_spline is reset to kmax_tot
if (kmax_spline>kmax_tot) then
	print '(A)', 'Error in BREMS_FIT: kmax_spline cannot be greater than the final value of kmax_fit.'
	print *
	stop
end if

! spline_theta_min and spline_theta_max are the endpoints of the angular range where
! the spline fitting of the original (unfitted) DCS is applied.
if (spline_theta_min(1)<0d0.or.spline_theta_max(2)>18d1.or.&
	spline_theta_min(1)>spline_theta_min(2).or.spline_theta_max(1)>spline_theta_max(2).or.&
	spline_theta_min(2)>dmin1(spline_theta_max(1),dabs(spline_theta_max_thr))) then
	print '(A)', 'Error in BREMS_FIT: illegal value of spline_theta_min[1,2] or spline_theta_max[1,2], or spline_theta_max_thr.'
	print *
	stop
end if
if (spline_theta_min(1)==spline_theta_min(2)) then
	n_spline_theta_min=1
else if (n_spline_theta_min==1) then
	spline_theta_min(2)=spline_theta_min(1)
else if (n_spline_theta_min<1.or.n_spline_theta_min>1001) then
	print '(A)', 'Error in BREMS_FIT: illegal value of n_spline_theta_min (it must be positive and less than 1002).'
	print *
	stop
end if
if (spline_theta_max(1)==spline_theta_max(2)) then
	n_spline_theta_max=1
else if (n_spline_theta_max==1) then
	spline_theta_max(2)=spline_theta_max(1)
else if (n_spline_theta_max<1.or.n_spline_theta_max>1001) then
	print '(A)', 'Error in BREMS_FIT: illegal value of n_spline_theta_max (it must be positive and less than 1002).'
	print *
	stop
end if

! splineExt specifies the conditions for the angular extrapolation of the original (unfitted) DCS.
! If splineExt=0, the angular extrapolation will not be performed.
! If splineExt<0, the angular extrapolation will always be performed.
! If splineExt>0, the angular extrapolation will be performed only after finding a large-angle distortion.
! If splineExt=2 or -2, then no small-angle extrapolation will be applied when spline-fitting the
!	original (unfitted) DCS. Instead, the data corresponding to theta < spline_theta_min will not be modified.
if (splineExt<-2.or.splineExt>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineExt (it must be equal to 0, or +/-1, or +/-2).'
	print *
	stop
end if

! splineIntRatio1_thr is the minimum allowed value ("threshold") of ratio of the widths of the rightmost and
! leftmost intervals of the cubic spline approximating the angular dependence of the original (unfitted)
! partial-wave DCS (the widths are assumed to form a geometric progression).
if (splineIntRatio1_thr<0d0) then
	print '(A)', 'Error in BREMS_FIT: splineIntRatio1_thr cannot be negative.'
	print *
	stop
end if

do i=1,2
	! splineIntRatio_min[_max] specifies the minimum and maximum ratio of the widths of the rightmost and
	! leftmost intervals of the cubic spline approximating the angular dependence of the original (unfitted)
	! DCS (the widths are assumed to form a geometric progression). The program will test n_splineIntRatio
	! values of this ratio, which are equidistant on the logarithmic scale. If n_splineIntRatio<0, then
	! the value of splineIntRatio will be subsequently "optimized" by the simplex method, minimizing the
	! sum of squared uncertainties of the logarithm of the DCS. If n_splineIntRatio=-1, then only the
	! simplex optimization will be performed, using splineIntRatio_min as the initial guess. In this case,
	! splineIntRatio_max is ignored. splineIntRatio_max is also ignored when n_splineIntRatio=1.
	! When the spline has only two knots (i.e., a single interval), these parameters are not used.
	! When the spline has three knots (i.e., two intervals) or n_splineIntRatio2=0, only the first set of
	! parameters is used. If splineIntRatio_min1<0, then the knot positions are determined on the basis
	! of the curvature (second derivative) of the PW DCS as a function of the angle (theta): a larger value
	! of the second derivative correspods to a larger knot density (smaller inter-knot intervals). This
	! provides a unique value of each knot, so that no iterative optimization is needed. The knots are found
	! in this case by projecting uniformly spaced points onto a density function, which is proportional to
	! the cumulative integral of the square root of the absolute value of the second derivative of the spline-
	! smoothed PW DCS. The absolute value of splineIntRatio_min1 is interpreted in this case as the minimum
	! number of points inside one inter-knot interval to be used for the mentioned spline smoothing 
	! of the PW DCS (which is needed for construction of the mentioned density function).
	if (i==1.and.splineIntRatio_min(i)>-4d0.and.splineIntRatio_min(i)<=0d0) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_min1" cannot be between -4 and 0.'
		print *
		stop
	else if (i==2.and.splineIntRatio_min(i)<=0d0) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_min2" must be positive.'
		print *
		stop
	end if
	if (splineIntRatio_max(i)<splineIntRatio_min(i)) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_max<1,2>" cannot be less than "splineIntRatio_min<1,2>".'
		print *
		stop
	end if
	if (splineIntRatio_max(i)==splineIntRatio_min(i)) then
		if (n_splineIntRatio(i)<0) then
			n_splineIntRatio(i)=-1
		else if (n_splineIntRatio(i)>0) then
			n_splineIntRatio(i)=1
		end if
	end if
end do
if (n_splineIntRatio(1)==0) then
	print '(A)', 'Error in BREMS_FIT: parameter "n_splineIntRatio1" cannot be zero.'
	print *
	stop
end if
if (n_splineIntRatio(2)<0.and.n_splineIntRatio(1)>0) then
	print '(A)', 'Error in BREMS_FIT: parameter "n_splineIntRatio2" cannot be negative when parameter "n_splineIntRatio1" is positive.'
	print *
	stop
end if
if (iabs(n_splineIntRatio(1))*max0(iabs(n_splineIntRatio(2)),1)>1001) then
	print '(A)', 'Error in BREMS_FIT: |n_splineIntRatio1|*max(|n_splineIntRatio2|,1) cannot be greater than 1001.'
	print *
	stop
end if

!"splineLastIntRatio_thr" is the minimum allowed ratio of the width of the last inter-knot interval (ending at
! spline_theta_max) and the width of the large-angle extrapolation interval (i.e., 180 deg - spline_theta_max)
! during the angular spline fitting of the partial-wave DCS. This parameter is not used when the large-angle
! extrapolation is not performed (i.e., when spline_theta_max = 180 deg).
if (splineLastIntRatio_thr<0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineLastIntRatio_thr" cannot be negative.'
	print *
	stop
end if

! The optimal number of knots of the cubic spline approximating the original partial-wave DCS will
! be determined by trying all values of the average spline interval from splineInt_min to splineInt_max
! in increments of 1 and then selecting the case corresponding to the smallest r.m.s. value of the
! relative uncertainty of the spline-fitted DCS over all values of the angle (including the points that
! are outside the spline-fitting range).
if (splineInt_min<3) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineInt_min" cannot be less than 3.'
	print *
	stop
end if
if (splineInt_max>180) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineInt_max" cannot be greater than 180.'
	print *
	stop
end if
if (splineInt_min>splineInt_max) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineInt_min" cannot be greater than "splineInt_max".'
	print *
	stop
end if

! nSplineKnots_max is the maximum number of knots of the cubic spline approximating the original partial-wave DCS.
if (nSplineKnots_max<2) then
	print '(A)', 'Error in BREMS_FIT: parameter "nSplineKnots_max" cannot be less than 2.'
	print *
	stop
end if

! splineRef controls the choice of the reference DCS for the angular spline fitting of the original (unfitted) DCS.
! If splineRef(0:2)=0, the angular spline fitting (and extrapolation) will not be performed. If |splineRef(0)|=1,
! then the angular spline fitting will be performed without dividing the DCS by the reference DCS. If |splineRef(1)|=1
! or |splineRef(2)|=1, then the ratio of the original DCS and one or both of the two alternative reference DCS will be
! fitted, too. If splineRef(0)=1, then the angular spline fitting will be performed only when the reference DCS is
! used. If splineRef(0)=-1, then the angular spline fitting will be performed regardless of whether the reference
! DCS is used or not. If splineRef(1)=-1 and splineRef(2)=-1, then the choice of the reference DCS is based on the
! similarity of the reference DCS to the original unfitted DCS inside the angular spline-fitting range.
do i=0,2
	if (splineRef(i)<-1.or.splineRef(i)>1) then
		print '(''Error in BREMS_FIT: illegal value of splineRef'',I1,'' (it must be equal to 0 or +/-1).'')', i
		print *
		stop
	end if
end do

! splineArg(1) and splineArg(2) control the choice of the argument for the angular spline fitting of the original (unfitted) DCS.
! When splineArg = 1, the argument is theta.
! When splineArg = 2, the argument is -cos(theta).
! When splineArg = 3, the argument is ln((1-cos(theta))/2).
do i=1,2
	if (splineArg(i)<1.or.splineArg(i)>3) then
		print '(''Error in BREMS_FIT: illegal value of splineArg'',I1,'' (it must be equal to 1, 2, or 3).'')', i
		print *
		stop
	end if
end do
if (splineArg(1)>splineArg(2)) then
	print '(A)', 'Error in BREMS_FIT: splineArg1 cannot be greater than splineArg2.'
	print *
	stop
end if

! splineLog specifies whether the fitted function should be replaced by its logarithm when performing the angular spline fitting
! of the original (unfitted) DCS. If splineLog=0, the mentioned replacement will not be applied. If splineLog=1, then the mentioned
! replacement will be applied. If splineLog=2, then both those methods will be applied.
if (splineLog<0.or.splineLog>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineLog (it must be equal to 0, 1, or 2).'
	print *
	stop
end if
if (splineLog==0) then
	spline_log(1)=0
	spline_log(2)=0
else if (splineLog==1) then
	spline_log(1)=1
	spline_log(2)=1
else
	spline_log(1)=0
	spline_log(2)=1
end if

! splineUnc_wt indicates if the r.m.s. value of the relative uncertainty of a spline-fitted value of the original partial-wave DCS,
! calculated over all angles, must be taken into account when calculating the total error (square root of the objective function)
! of the angular spline fitting of the DCS.
if (splineUnc_wt<0.or.splineUnc_wt>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineUnc_wt (it must be equal to 0 or 1).'
	print *
	stop
end if

! splineRes_wt indicates if the r.m.s. value of the relative residual of a spline-fitted value of the original partial-wave DCS,
! calculated over all angles, must be taken into account when calculating the total error (square root of the objective function)
! of the angular spline fitting of the DCS.
if (splineRes_wt<0.or.splineRes_wt>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineRes_wt (it must be equal to 0 or 1).'
	print *
	stop
end if

if (splineUnc_wt==0.and.splineRes_wt==0) then
	print '(A)', 'Error in BREMS_FIT: at least one of parameters "splineUnc_wt" and "splineRes_wt" must be non-zero.'
	print *
	stop
end if

! splineCS_wt indicates if the r.m.s. deviation of the integral of the angular dependence of the spline-fitted DCS from the CS
! must be taken into account when calculating the total error (square root of the objective function) of the spline fitting of
! the original partial-wave DCS.
if (splineCS_wt<0.or.splineCS_wt>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineCS_wt (it must be equal to 0 or 1).'
	print *
	stop
end if

! geomAvg indicates the averaging method to be used when calculating the objective function (OF), which is minimized during the angular
! spline fitting of the PW DCS, when two or more types of relative deviation are included in the definition of the OF: either the
! geometric average (geomAvg=1) or the arithmetic average (geomAvg=0) of the squared relative deviations.
if (geomAvg<0.or.geomAvg>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of geomAvg (it must be equal to 0 or 1).'
	print *
	stop
end if

! mainDevType indicates the type of relative deviation that must determine the value of the OF when two or more types of relative deviation
! are included in the definition of the OF. Since the value of the arithmetic average is determined by the largest of the terms used to
! calculate it, the values of all other terms (corresponding to the other types of relative deviation) are set equal to the value of the
! "main" relative deviation if they are greater than it and the option "geomAvg=0" is used (it is also possible to replace the original term
! with the geometric average of the original term and the "main" relative deviation, depending on the value of parameter "devCapType"). Since
! the value of the geometric average is determined by the smallest of the factors used to calculate it, the values of all other factors
! (corresponding to the other types of relative deviation) are set equal to the value of the "main" relative deviation if they are less than
! it and the option "geomAvg=1" is used (it is also possible to replace the original factor with the geometric average of the original factor
! and the "main" relative deviation, depending on the value of parameter "devCapType"). When mainDevType=0, all included types of relative
! deviation are treated equally when calculating the OF. This parameter is ignored when only one type of relative deviation is used in the
! definition of the OF.
if (mainDevType<0.or.mainDevType==1.or.mainDevType>4) then
	print '(A)', 'Error in BREMS_FIT: illegal value of mainDevType (it must be equal to 0, 2, 3, or 4).'
	print *
	stop
end if

if (mainDevType/=0.and.splineUnc_wt+splineRes_wt+splineCS_wt>1) then
	if (mainDevType==2.and.splineUnc_wt==0.or.&
		mainDevType==3.and.splineRes_wt==0.or.&
		mainDevType==4.and.splineCS_wt==0) then
		print '(A)', 'Error in BREMS_FIT: illegal value of mainDevType. It must coincide with the identification number of one of the used types of relative deviation:'
		print '(A)', '     2 - corresponds to "splineUnc_wt",'
		print '(A)', '     3 - corresponds to "splineRes_wt",'
		print '(A)', '     4 - corresponds to "splineCS_wt".'
		print *
		stop
	end if
end if

! devCapType is the number 1 or 2 indicating the type of the replacement applied to a term or factor in the definition of the OF when that
! term or factor is greater than the "main" relative deviation (in the case "geomAvg=0") or less than the "main" relative deviation (in the
! case "geomAvg=1"). If devCapType = 1, then the mentioned term or factor is set equal to the absolute value of the "main" relative
! deviation. If devCapType = 2, then the mentioned term or factor is set equal to the geometric average of the original term or factor and
! the "main" relative deviation. See also the description of parameter "mainDevType".
if (devCapType<1.or.devCapType>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of devCapType (it must be equal to 1 or 2).'
	print *
	stop
end if

! minDeg_cos and maxDeg_cos are the minimum and maximum degree (1, 2, or 3) of the polynomial fitting of the original partial-wave DCS
! when the number of knots is equal to the smallest possible value (two) and the required spline argument is -cos(theta).
! If maxDeg_cos<3, then only linear or quadratic polynomials will be used, and the number of knots will not be allowed to be greater than 2.
! If minDeg_cos=3, then only the cubic (spline) fitting will be performed, and any number of knots will be allowed.
! If minDeg_cos=1 and maxDeg_cos=3, then linear, quadratic and cubic polynomials will be used in the case of two knots, and cubic
! splines will be used in the case of a greater number of knots. If maxDeg_cos=0, then -cos(theta) will not be used as an argument of a
! polynomial or a of a spline function.
if (minDeg_cos<0.or.minDeg_cos>3.or.maxDeg_cos<0.or.maxDeg_cos>3) then
	print '(A)', 'Error in BREMS_FIT: parameters minDeg_cos and maxDeg_cos cannot be less than 0 or greater than 3.'
	print *
	stop
end if
if (maxDeg_cos>0) then
	if (minDeg_cos>maxDeg_cos) then
		print '(A)', 'Error in BREMS_FIT: minDeg_cos cannot be greater than maxDeg_cos, except when maxDeg_cos=0.'
		print *
		stop
	else if (minDeg_cos==0) then
		print '(A)', 'Error in BREMS_FIT: minDeg_cos cannot be zero, except when maxDeg_cos=0.'
		print *
		stop
	end if
end if

! tol_spline is the tolerance of the absolute change of the two angular knot density parameters during the angular spline fitting of the original
! partial-wave DCS.
if (tol_spline<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_spline cannot be negative.'
	print *
	stop
end if
if (tol_spline==0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_spline cannot be zero.'
	print *
	stop
end if

! spline_combine indicates if the kmax-fitted DCS data for different "shifts" should be combined into a single dataset for
! the subsequent spline fitting and extrapolation. This is possible only in the case shift_k_mode_DCS=1. If
! spline_combine=0, or if shift_k_mode_DCS>1, then the kmax-fitted DCS data for different shifts are spline-fitted and
! extrapolated separately, whereupon the spline fitting results are averaged over the valid shifts (with optional
! weighting) and spline-fitted again. If spline_combine=1, then the linear spline-fitting will also be performed
! separately for each shift, albeit with the same set of adjustable parameters, whereupon the spline fitting results
! will be processed in the same way as with "spline_combine=0". If spline_combine=2, then the initial spline fitting
! will be skipped, and only the average of the kmax-fitted DCS over multiple shifts will be spline-fitted.
if (spline_combine<0.or.spline_combine>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of spline_combine (it must be equal to 0, 1, or 2).'
	print *
	stop
end if

! spline_theta_min_fitted and spline_theta_max_fitted are the endpoints of the angular range where
! the spline fitting of the kmax-fitted DCS is applied.
if (spline_theta_min_fitted(1)<0d0.or.spline_theta_max_fitted(2)>18d1.or.&
	spline_theta_min_fitted(1)>spline_theta_min_fitted(2).or.spline_theta_max_fitted(1)>spline_theta_max_fitted(2).or.&
	spline_theta_min_fitted(2)>dmin1(spline_theta_max_fitted(1),dabs(spline_theta_max_thr))) then
	print '(A)', 'Error in BREMS_FIT: illegal value of spline_theta_min_fitted[1,2] or spline_theta_max_fitted[1,2], or |spline_theta_max_thr|.'
	print *
	stop
end if
if (spline_theta_min_fitted(1)==spline_theta_min_fitted(2)) then
	n_spline_theta_min_fitted=1
else if (n_spline_theta_min_fitted==1) then
	spline_theta_min_fitted(2)=spline_theta_min_fitted(1)
else if (n_spline_theta_min_fitted<1.or.n_spline_theta_min_fitted>201) then
	print '(A)', 'Error in BREMS_FIT: illegal value of n_spline_theta_min_fitted (it must be positive and less than 202).'
	print *
	stop
end if
if (spline_theta_max_fitted(1)==spline_theta_max_fitted(2)) then
	n_spline_theta_max_fitted=1
else if (n_spline_theta_max_fitted==1) then
	spline_theta_max_fitted(2)=spline_theta_max_fitted(1)
else if (n_spline_theta_max_fitted<1.or.n_spline_theta_max_fitted>201) then
	print '(A)', 'Error in BREMS_FIT: illegal value of n_spline_theta_max_fitted (it must be positive and less than 202).'
	print *
	stop
end if

! splineExt_fitted specifies the conditions for the angular extrapolation of the kmax-fitted DCS.
! If splineExt_fitted=0, the angular extrapolation will not be performed.
! If splineExt_fitted<0, the angular extrapolation will always be performed.
! If splineExt_fitted>0, the angular extrapolation will be performed only after finding an extra maximum
!	or minimum of the kmax-fitted DCS in the large-angle extrapolation range, or in the case of an irrecoverable
!	fitting error in the range theta < (180 + |spline_theta_max_thr|) / 2, or in the case of a large relative
!	correction of DCS due to the kmax-fitting (averaged over the different "shifts") at any angle (see also
!	the description of parameter "relCorr_thr").
! If splineExt_fitted=+/-2, the data corresponding to theta < spline_theta_min_fitted will not be modified
!  (i.e., they will not be replaced by the angular dependence extrapolated to small angles).
if (splineExt_fitted<-2.or.splineExt_fitted>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineExt_fitted (it must be equal to 0, +/-1, or +/-2).'
	print *
	stop
end if
if (splineExt_fitted==0) then
	spline_theta_min_fitted(1)=0d0
	spline_theta_min_fitted(2)=0d0
	n_spline_theta_min_fitted=1
	spline_theta_max_fitted(1)=18d1
	spline_theta_max_fitted(2)=18d1
	n_spline_theta_max_fitted=1
	if (default_spline_rangeMinMax) then
		spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
		spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
	end if
end if

! "relCorr_thr" defines an alternative condition for performing the angular extrapolation of the kmax-fitted DCS
! in the case splineExt_fitted>0: the angular extrapolation will be performed if the relative correction of the DCS
! due to the kmax-fitting (averaged over different "shifts") at any angle is greater than |relCorr_thr| when positive,
! or greater than |relCorr_thr|/(1+|relCorr_thr|) in absolute value when negative. If relCorr_thr>0 or if the spline fitting
! of the original PW DCS has not been performed, then the correction is calculated relative to the original PW DCS,
! otherwise it is relative to the spline approximation of the original PW DCS.

! splineIntRatio1_thr_fitted is the minimum allowed value ("threshold") of ratio of the widths of the rightmost and
! leftmost intervals of the cubic spline approximating the angular dependence of the kmax-fitted DCS (the widths
! are assumed to form a geometric progression).
if (splineIntRatio1_thr_fitted<0d0) then
	print '(A)', 'Error in BREMS_FIT: splineIntRatio1_thr_fitted cannot be negative.'
	print *
	stop
end if

do i=1,2
	! Parameters splineIntRatio_min[_max]_fitted and n_splineIntRatio_fitted are used for spline fitting of
	! the kmax-fitted DCS, and are completely analogous to the three parameters without "_fitted" in the name.
	if (i==1.and.splineIntRatio_min_fitted(i)>-4d0.and.splineIntRatio_min_fitted(i)<=0d0) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_min_fitted1" cannot be between -4 and 0.'
		print *
		stop
	else if (i==2.and.splineIntRatio_min_fitted(i)<=0d0) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_min_fitted2" must be positive.'
		print *
		stop
	end if
	if (splineIntRatio_max_fitted(i)<splineIntRatio_min_fitted(i)) then
		print '(A)', 'Error in BREMS_FIT: parameter "splineIntRatio_max_fitted<1,2>" cannot be less than "splineIntRatio_min_fitted<1,2>".'
		print *
		stop
	end if
	if (splineIntRatio_max_fitted(i)==splineIntRatio_min_fitted(i)) then
		if (n_splineIntRatio_fitted(i)<0) then
			n_splineIntRatio_fitted(i)=-1
		else if (n_splineIntRatio_fitted(i)>0) then
			n_splineIntRatio_fitted(i)=1
		end if
	end if
end do
if (n_splineIntRatio_fitted(1)==0) then
	print '(A)', 'Error in BREMS_FIT: parameter "n_splineIntRatio_fitted1" cannot be zero.'
	print *
	stop
end if
if (n_splineIntRatio_fitted(2)<0.and.n_splineIntRatio_fitted(1)>0) then
	print '(A)', 'Error in BREMS_FIT: parameter "n_splineIntRatio_fitted2" cannot be negative when parameter "n_splineIntRatio_fitted1" is positive.'
	print *
	stop
end if
if (iabs(n_splineIntRatio_fitted(1))*max0(iabs(n_splineIntRatio_fitted(2)),0)>1001) then
	print '(A)', 'Error in BREMS_FIT: |n_splineIntRatio_fitted1*n_splineIntRatio_fitted2| cannot be greater than 1001.'
	print *
	stop
end if

!"splineLastIntRatio_thr_fitted" is the minimum allowed ratio of the width of the last inter-knot interval (ending at
! spline_theta_max_fitted) and the width of the large-angle extrapolation interval (i.e., 180 deg - spline_theta_max_fitted)
! during the angular spline fitting of the kmax-fited DCS. This parameter is not used when the large-angle
! extrapolation is not performed (i.e., when spline_theta_max_fitted = 180 deg).
if (splineLastIntRatio_thr_fitted<0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineLastIntRatio_thr_fitted" cannot be negative.'
	print *
	stop
end if

! The optimal number of knots of the cubic spline approximating the kmax-fitted DCS will be determined by trying
! all values of the average inter-knot interval from |splineInt_max_fitted| to splineInt_min_fitted in decrements
! of 1 and then selecting the case corresponding to the smallest r.m.s. value of the relative uncertainty of the
! spline-fitted DCS over all values of the angle (including the points that are outside the spline-fitting range).
! If splineInt_max_fitted is specified with the minus sign, then the program will select the smallest number of
! knots such that the other adjustable parameters can be determined successfully (i.e., there is no angular spline
! fitting error).
if (splineInt_min_fitted<3) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineInt_min_fitted" cannot be less than 3.'
	print *
	stop
end if
if (iabs(splineInt_max_fitted)>180) then
	print '(A)', 'Error in BREMS_FIT: the absolute value of parameter "splineInt_max_fitted" cannot be greater than 180.'
	print *
	stop
end if
if (splineInt_min_fitted>iabs(splineInt_max_fitted)) then
	print '(A)', 'Error in BREMS_FIT: parameter "splineInt_min_fitted" cannot be greater than |splineInt_max_fitted|.'
	print *
	stop
end if

! nSplineKnots_max_fitted is the maximum number of knots of the cubic spline approximating the kmax-fitted DCS.
if (nSplineKnots_max_fitted<2) then
	print '(A)', 'Error in BREMS_FIT: parameter "nSplineKnots_max_fitted" cannot be less than 2.'
	print *
	stop
end if

! splineRef_fitted controls the choice of the reference DCS for the angular spline fitting of the kmax-fitted DCS.
! If splineRef_fitted(0:3)=0, the angular spline fitting (and extrapolation) will not be performed. If |splineRef_fitted0|=1,
! then the angular spline fitting will be performed without dividing the DCS by the reference DCS. If |splineRef_fitted1|=1 or
! |splineRef_fitted(2)|=1, then the ratio of the kmax-fitted DCS and one or both of the two alternative reference DCS will be fitted,
! too. If |splineRef_fitted3|=1, then then the ratio of the kmax-fitted DCS and the original (unfitted) PW DCS will be fitted, too.
! In the latter case, the moving average of the unfitted DCS is used. This moving average may be additionally spline-fitted
! and extrapolated, depending on the values of parameters "splineRef0", "splineRef1", "splineRef2", "splineExt" (if
! splineRef(0:2) are zero, then splineRef_fitted(0:2) are used in their place, and if the latter three parameters are also
! zero, then the effect is the same as in the case "splineRef0=1 splineRef1=0 splineRef2=0"). If splineRef_fitted(0,3)=1, then the
! angular spline fitting will be performed only when the reference DCS is used. If splineRef_fitted(0,3)=-1, then the
! angular spline fitting will be performed regardless of whether the reference DCS is used or not. If splineRef_fitted1=-1 or
! splineRef_fitted2=-1 and |splineRef_fitted3|=1, then the choice of the denominator (either the reference DCS or the unfitted
! DCS) is based on the similarity of the reference DCS to the original kmax-fitted DCS inside the angular spline-fitting range. If
! both splineRef_fitted1=-1 and splineRef_fitted2=-1, then an additional choice is made between the two reference DCS.
do i=0,3
	if (splineRef_fitted(i)<-1.or.splineRef_fitted(i)>1) then
		print '(''Error in BREMS_FIT: illegal value of splineRef_fitted'',I1,'' (it must be equal to 0 or +/-1).'')', i
		print *
		stop
	end if
end do

! splineArg_fitted(1) and splineArg_fitted(2) control the choice of the argument for the angular spline fitting of the kmax-fitted DCS.
! When splineArg_fitted = 1, the argument is theta.
! When splineArg_fitted = 2, the argument is -cos(theta).
! When splineArg_fitted = 3, the argument is ln((1-cos(theta))/2).
do i=1,2
	if (splineArg_fitted(i)<1.or.splineArg_fitted(i)>3) then
		print '(''Error in BREMS_FIT: illegal value of splineArg_fitted'',I1,'' (it must be equal to 1, 2, or 3).'')', i
		print *
		stop
	end if
end do
if (splineArg_fitted(1)>splineArg_fitted(2)) then
	print '(A)', 'Error in BREMS_FIT: splineArg_fitted1 cannot be greater than splineArg_fitted2.'
	print *
	stop
end if

! splineLog_fitted specifies whether the fitted function should be replaced by its logarithm when performing the angular spline
! fitting of the unfitted DCS. If splineLog_fitted=0, the mentioned replacement will not be applied. If splineLog_fitted=1, then
! the mentioned replacement will be applied. If splineLog_fitted=2, then both those methods will be applied.
if (splineLog_fitted<0.or.splineLog_fitted>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineLog_fitted (it must be equal to 0, 1, or 2).'
	print *
	stop
end if
if (splineLog_fitted==0) then
	spline_log_fitted(1)=0
	spline_log_fitted(2)=0
else if (splineLog_fitted==1) then
	spline_log_fitted(1)=1
	spline_log_fitted(2)=1
else
	spline_log_fitted(1)=0
	spline_log_fitted(2)=1
end if

! splineDiff_wt indicates if the r.m.s. value of the relative deviation of a spline-fitted value of the kmax-fitted DCS from its average,
! calculated over all valid "shifts" and all angles, must be taken into account when calculating the total error (square root of the
! objective function) of the angular spline fitting of the kmax-fitted DCS.
if (splineDiff_wt<0.or.splineDiff_wt>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineDiff_wt (it must be equal to 0 or 1).'
	print *
	stop
end if

! splineUnc_wt_fitted indicates if the r.m.s. value of the relative uncertainty of a spline-fitted value of the kmax-fitted DCS,
! calculated over all valid "shifts" and all angles, must be taken into account when calculating the total error (square root of
! the objective function) of the angular spline fitting of the DCS.
if (splineUnc_wt_fitted<0.or.splineUnc_wt_fitted>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineUnc_wt_fitted (it must be equal to 0 or 1).'
	print *
	stop
end if

! splineRes_wt_fitted indicates if the r.m.s. value of the relative residual of a spline-fitted value of the kmax-fitted DCS,
! calculated over all valid "shifts" and all angles, must be taken into account when calculating the total error (square root
! of the objective function) of the angular spline fitting of the DCS.
if (splineRes_wt_fitted<0.or.splineRes_wt_fitted>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineRes_wt_fitted (it must be equal to 0 or 1).'
	print *
	stop
end if

if (splineUnc_wt_fitted==0.and.splineRes_wt_fitted==0) then
	print '(A)', 'Error in BREMS_FIT: at least one of parameters "splineUnc_wt_fitted" and "splineRes_wt_fitted" must be non-zero.'
	print *
	stop
end if

! splineCS_wt_fitted indicates if the r.m.s. deviation of the integral of the angular dependence of the spline-fitted DCS from
! the "reference" CS (which is equal to the kmax-fitted CS by default) must be taken into account when calculating the total
! error (square root of the objective function) of the spline fitting of the kmax-fitted DCS.
if (splineCS_wt_fitted<0.or.splineCS_wt_fitted>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineCS_wt_fitted (it must be equal to 0 or 1).'
	print *
	stop
end if

! CS_ref_spline is the "reference" value of the CS which is used for calculation of one of the terms in the definition of the
! objective function when splineCS_wt_fitted=1 (see the description of parameter splineCS_wt_fitted).
! If CS_ref_spline is zero and splineCS_wt_fitted=1, then CS_ref_spline will be assigned the default value.
! If CS_ref_spline is non-zero and splineCS_wt_fitted=0, then CS_ref_spline will be reset to zero.
if (CS_ref_spline<0d0) then
	print '(A)', 'Error in BREMS_FIT: parameter "CS_ref_spline" cannot be negative.'
	print *
	stop
end if
if (splineCS_wt_fitted==0) CS_ref_spline=0d0

! splineSF_wt indicates if the average squared relative difference between the spline-fitted shape function and the
! reference shape function No. splineSF_wt must be taken into account when calculating the total error (square root of the
! objective function) of the angular spline fitting of the kmax-fitted DCS.
if (splineSF_wt<0.or.splineSF_wt>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of splineSF_wt (it must be equal to 0, 1, or 2).'
	print *
	stop
end if

! geomAvg_fitted indicates the averaging method to be used when calculating the objective function (OF), which is minimized during the angular
! spline fitting of the kmax-fitted DCS, when two or more types of relative deviation are included in the definition of the OF: either the
! geometric average (geomAvg_fitted=1) or the arithmetic average (geomAvg_fitted=0) of the squared relative deviations.
if (geomAvg_fitted<0.or.geomAvg_fitted>1) then
	print '(A)', 'Error in BREMS_FIT: illegal value of geomAvg_fitted (it must be equal to 0 or 1).'
	print *
	stop
end if

! mainDevType_fitted indicates the type of relative deviation that must determine the value of the OF when two or more types of relative deviation
! are included in the definition of the OF. Since the value of the arithmetic average is determined by the largest of the terms used to calculate it,
! the values of all other terms (corresponding to the other types of relative deviation) are set equal to the value of the "main" relative deviation
! if they are greater than it and the option "geomAvg_fitted=0" is used (it is also possible to replace the original term with the geometric average
! of the original term and the "main" relative deviation, depending on the value of parameter "devCapType_fitted"). Since the value of the geometric
! average is determined by the smallest of the factors used to calculate it, the values of all other factors (corresponding to the other types of
! relative deviation) are set equal to the value of the "main" relative deviation if they are less than it and the option "geomAvg_fitted=1" is used
! (it is also possible to replace the original factor with the geometric average of the original factor and the "main" relative deviation, depending
! on the value of parameter "devCapType_fitted"). When mainDevType_fitted=0, all included types of relative deviation are treated equally when
! calculating the OF. This parameter is ignored when only one type of relative deviation is used in the definition of the OF.
if (mainDevType_fitted<0.or.mainDevType_fitted>5) then
	print '(A)', 'Error in BREMS_FIT: illegal value of mainDevType_fitted (it must be equal to 0, 1, 2, 3, 4, or 5).'
	print *
	stop
end if

! devCapType_fitted is the number 1 or 2 indicating the type of the replacement applied to a term or factor in the definition of the OF when that
! term or factor is greater than the "main" relative deviation (in the case "geomAvg_fitted=0") or less than the "main" relative deviation (in the
! case "geomAvg_fitted=1"). If devCapType_fitted = 1, then the mentioned term or factor is set equal to the absolute value of the "main" relative
! deviation. If devCapType_fitted = 2, then the mentioned term or factor is set equal to the geometric average of the original term or factor and
! the "main" relative deviation. See also the description of parameter "mainDevType_fitted".
if (devCapType_fitted<1.or.devCapType_fitted>2) then
	print '(A)', 'Error in BREMS_FIT: illegal value of devCapType_fitted (it must be equal to 1 or 2).'
	print *
	stop
end if

splineDiff_wt_tmp=splineDiff_wt
if (spline_combine/=1) splineDiff_wt_tmp=0
if (mainDevType_fitted/=0.and.splineDiff_wt_tmp+splineUnc_wt_fitted+splineRes_wt_fitted+splineCS_wt_fitted+splineSF_wt>1) then
	if (mainDevType_fitted==1.and.splineDiff_wt_tmp==0.or.&
		mainDevType_fitted==2.and.splineUnc_wt_fitted==0.or.&
		mainDevType_fitted==3.and.splineRes_wt_fitted==0.or.&
		mainDevType_fitted==4.and.splineCS_wt_fitted==0.or.&
		mainDevType_fitted==5.and.splineSF_wt==0) then
		print '(A)', 'Error in BREMS_FIT: illegal value of mainDevType_fitted. It must coincide with the identification number of one of the used types of relative deviation:'
		print '(A)', '     1 - corresponds to "splineDiff_wt",'
		print '(A)', '     2 - corresponds to "splineUnc_wt_fitted",'
		print '(A)', '     3 - corresponds to "splineRes_wt_fitted",'
		print '(A)', '     4 - corresponds to "splineCS_wt_fitted",'
		print '(A)', '     5 - corresponds to "splineSF_wt".'
		print *
		stop
	end if
end if

! minDeg_cos_fitted and maxDeg_cos_fitted are the minimum and maximum degree (1, 2, or 3) of the polynomial fitting of the kmax-fitted DCS
! when the number of knots is equal to the smallest possible value (two) and the required spline argument is -cos(theta).
! If maxDeg_cos_fitted<3, then only linear or quadratic polynomials will be used, and the number of knots will not be allowed to be greater than 2.
! If minDeg_cos_fitted=3, then only the cubic (spline) fitting will be performed, and any number of knots will be allowed.
! If minDeg_cos_fitted=1 and maxDeg_cos_fitted=3, then linear, quadratic and cubic polynomials will be used in the case of two knots, and cubic
! splines will be used in the case of a greater number of knots. If maxDeg_cos_fitted=0, then -cos(theta) will not be used as an argument of a
! polynomial or a of a spline function.
if (minDeg_cos_fitted<0.or.minDeg_cos_fitted>3.or.maxDeg_cos_fitted<0.or.maxDeg_cos_fitted>3) then
	print '(A)', 'Error in BREMS_FIT: parameters minDeg_cos_fitted and maxDeg_cos_fitted cannot be less than 0 or greater than 3.'
	print *
	stop
end if
if (maxDeg_cos_fitted>0) then
	if (minDeg_cos_fitted>maxDeg_cos_fitted) then
		print '(A)', 'Error in BREMS_FIT: minDeg_cos_fitted cannot be greater than maxDeg_cos_fitted, except when maxDeg_cos_fitted=0.'
		print *
		stop
	else if (minDeg_cos_fitted==0) then
		print '(A)', 'Error in BREMS_FIT: minDeg_cos_fitted cannot be zero, except when maxDeg_cos_fitted=0.'
		print *
		stop
	end if
end if

! tol_spline_fitted is the tolerance of the absolute change of the natural logarithm of the two angular knot density parameters during
! the angular spline fitting of the kmax-fitted DCS.
if (tol_spline_fitted<0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_spline_fitted cannot be negative.'
	print *
	stop
end if
if (tol_spline_fitted==0d0) then
	print '(A)', 'Error in BREMS_FIT: tol_spline_fitted cannot be zero.'
	print *
	stop
end if

! spline_theta_rangeMin is the minimum width of the angular spline-fitting interval.
if (spline_theta_rangeMin<=0d0.or.spline_theta_rangeMax<=0d0) then
	print '(A)', 'Error in BREMS_FIT: spline_theta_rangeMin and spline_theta_rangeMax must be positive.'
	print *
	stop
end if
if (spline_theta_rangeMin>spline_theta_rangeMax) then
	print '(A)', 'Error in BREMS_FIT: spline_theta_rangeMin cannot be greater than spline_theta_rangeMax.'
	print *
	stop
end if

! relCorrRangeMax is the maximum range of the relative correction ("relCorrRange") due to the fitting with respect
! to kmax inside the angular spline-fitting interval. The position of the spline-fitting interval will be chosen so
! as to obtain the smallest possible value of relCorrRange while keeping both spline_theta_min_fitted and
! spline_theta_max_fitted inside the interval. If the mentioned value of relCorrRange is less than relCorrRangeMax,
! then the width of the spline-fitting interval will be increased and its position will be optimized again. The final
! endpoints of the spline-fitting interval will correspond to the maximum value of relCorrRange that did not exceed
! relCorrRangeMax. If such a value of relCorrRange cannot be obtained even with the minimum width of the spline-
! fitting interval, then the current value of spline_theta_range will be rejected. If relCorrRangeMax=0, then the
! width of the spline-fitting interval will not be changed, and its position will correspond to the minimum value of
! relCorrRange. In thic case, the current value of spline_theta_range will not be rejected even if
! relCorrRange > relCorrRangeMax.
if (relCorrRangeMax(1)<0d0.or.relCorrRangeMax(2)<0d0) then
	print '(A)', 'Error in BREMS_FIT: relCorrRangeMax1 and relCorrRangeMax2 must be non-negative.'
	print *
	stop
end if
if (relCorrRangeMax(1)>relCorrRangeMax(2)) then
	print '(A)', 'Error in BREMS_FIT: relCorrRangeMax1 cannot be greater than relCorrRangeMax2.'
	print *
	stop
end if
if (relCorrRangeMax(1)==0d0.and.relCorrRangeMax(1)>0d0) then
	print '(A)', 'Error in BREMS_FIT: when relCorrRangeMax1 is zero, relCorrRangeMax2 must also be zero.'
	print *
	stop
end if
if (n_relCorrRangeMax<1.or.n_relCorrRangeMax>201) then
	print '(A)', 'Error in BREMS_FIT: illegal value of n_relCorrRangeMax (it must be positive and less than 202).'
	print *
	stop
end if
if (relCorrRangeMax(1)==relCorrRangeMax(2)) then
	n_relCorrRangeMax=1
else if (n_relCorrRangeMax==1) then
	relCorrRangeMax(2)=relCorrRangeMax(1)
end if

if (n_spline_theta_min_fitted*n_spline_theta_max_fitted*n_relCorrRangeMax>10001) then
	print '(A)', 'Error in BREMS_FIT: the number of combinations of adjustable parameters defining the spline-fitting interval (n_spline_theta_min_fitted*n_spline_theta_max_fitted*n_relCorrRangeMax) is too large (it cannot be greater than 10001).'
	print *
	stop
end if

! spline_maxRelErr is the maximum allowed relative uncertainty (returned by the kmax-fitting procedure) for using a given
! data point of the kmax-fitted DCS for the angular spline fitting. If spline_maxRelErr is zero or negative, then it will be
! ignored (i.e., the relative uncertainty will not be taken into account when determining whether a given data point should be
! used for the angular spline fitting).

! spline_tolRelSD is the initial value of the maximum allowed relative standard deviation (calculated over multiple "shifts")
! for using a given data point of the kmax-fitted DCS for the angular spline fitting. If the total number of points removed due to
! this criterion is greater than the number of points with non-zero weigths before this removal, then spline_tolRelSD will be
! increased by a factor of 1.25. In this way, the process will be repeated until the total number of the removed points becomes
! less than half of the initial number of points with non-zero weights. If spline_tolRelSD is zero or negative, then it will be
! ignored (i.e., the standard deviation will not be taken into account when determining whether a given data point should be used
! for the spline fitting).

! tol_0wt is the maximum allowed fraction of points with zero weights in the angular dependence of the kmax-fitted DCS.
if (tol_0wt<0d0.or.tol_0wt>1d0) then
	print '(A)', 'Error in BREMS_FIT: tol_0wt cannot be negative or greater than 1.'
	print *
	stop
end if

! smallAngleFraction is the minimum fraction of the total kmax-fitted DCS integral that must belong to the small-angle extrapolation
! range. The endpoint of the small-angle extrapolation interval is calculated as the smallest of three angles:
! 1) the angle calculated using parameters "spline_theta_min_fitted1", "spline_theta_min_fitted2" and "n_spline_theta_min_fitted",
! 2) the angle obtained while optimizing the range of the relative correction inside the spline-fitting interval (see the
! description of parameter relCorrRangeMax), 3) the angular integration endpoint such that the value of the integral of the fitted
! DCS from 0 to that angle is approximately equal to smallAngleFraction times the fitted CS (the value of the fitted CS is
! approximately equal to the total angular integral of the kmax-fitted DCS).
if (smallAngleFraction<0d0.or.smallAngleFraction>1d0) then
	print '(A)', 'Error in BREMS_FIT: smallAngleFraction cannot be negative or greater than 1.'
	print *
	stop
end if

! "degree_extrap_min" and "degree_extrap_max" are the minimum and maximum degree of the polynomial used for the angular fitting and
! large-angle extrapolation in the case of sufficiently small negative corrections of the partial-wave DCS due to the kmax-fitting.
if (degree_extrap_min>degree_extrap_max) then
	print '(A)', 'Error in BREMS_FIT: degree_extrap_min cannot be greater than degree_extrap_max.'
	print *
	stop
end if
if (degree_extrap_min<1.or.degree_extrap_max>20) then
	print '(A)', 'Error in BREMS_FIT: the allowed values of degree_extrap_min and degree_extrap_max are 1, 2, 3, ..., 20.'
	print *
	stop
end if

! "fitRef_extrap" is the identifier of the reference function to be used for the angular fitting and large-angle extrapolation
! in the case of sufficiently small negative corrections of the partial-wave DCS due to the kmax-fitting.
if (fitRef_extrap<0.or.fitRef_extrap>2) then
	print '(A)', 'Error in BREMS_FIT: the allowed values of fitRef_extrap are 0, 1, 2.'
	print *
	stop
end if

!"thrCorr_extrap1" and "thrCorr_extrap2" are the two threshold values of the negative relative correction (without the minus sign).
if (thrCorr_extrap(1)<0d0.or.thrCorr_extrap(2)<0d0.or.thrCorr_extrap(1)>0.9d0.or.thrCorr_extrap(2)>0.9d0.or.thrCorr_extrap(1)>thrCorr_extrap(2)) then
	print '(A)', 'Error in BREMS_FIT: illegal value of thrCorr_extrap1 or thrCorr_extrap2. These two parameters cannot be negative or greater than 0.9, and thrCorr_extrap1 cannot be greater thrCorr_extrap2.'
	print *
	stop
end if
!"maxPosCorr_extrap" is the maximum allowed positive relative correction. If the relative correction of the PW DCS due to the kmax-
! fitting is positive and greater than this value at any angle, then the large-angle polynomial extrapolation will not be performed.
if (maxPosCorr_extrap<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxPosCorr_extrap cannot be negative.'
	print *
	stop
end if
!"start_extrap" is the starting angle (in degrees) of the polynomial fitting interval.
if (start_extrap<=0d0.or.start_extrap>=180d0-1d-12) then
	print '(A)', 'Error in BREMS_FIT: start_extrap must be between 0 and 180.'
	print *
	stop
end if
!"thrAngle_extrap1" and "thrAngle_extrap2" are the two threshold values of the endpoint of the polynomial fitting interval (in degrees).
if (thrAngle_extrap(1)<=start_extrap+1d-12.or.thrAngle_extrap(2)>=180d0-1d-12.or.thrAngle_extrap(1)>thrAngle_extrap(2)) then
	print '(A)', 'Error in BREMS_FIT: illegal value of thrAngle_extrap1 or thrAngle_extrap2. These two parameters must satisfy the inequalities start_extrap < thrAngle_extrap1 < thrAngle_extrap2 < 180.'
	print *
	stop
end if
!"nFit_extrap" is the number of polynomial fitting cycles. Each polynomial fitting differs from the previous one by a smaller value of
! the endpoint of the fitting interval. The current fitting interval is obtained from the previous one by excluding the last data point.
if (nFit_extrap<1) then
	print '(A)', 'Error in BREMS_FIT: nFit_extrap must be positive.'
	print *
	stop
end if
!"minPoints_extrap" is the smallest allowed number of data points used for the polynomial fitting.
if (minPoints_extrap<degree_extrap_max+3) then
	print '(A)', 'Error in BREMS_FIT: minPoints_extrap must be greater than degree_extrap_max + 2.'
	print *
	stop
end if
!"minRatio_extrap" is the smallest allowed ratio of the extrapolated DCS (after the weighted averaging over all fitting cycles) at any point
! inside the large-angle extrapolation interval to the value of the extrapolated DCS at the starting angle of this interval.
if (minRatio_extrap<0d0.or.minRatio_extrap>1d0) then
	print '(A)', 'Error in BREMS_FIT: minRatio_extrap cannot be negative or greater than 1.'
	print *
	stop
end if
!"maxChange_extrap" is the maximum allowed relative deviation of the extrapolated DCS corresponding to the degree of the extrapolating polynomial
! equal to degree_extrap_opt + 1 from the extrapolated DCS corresponding to degree_extrap_opt at any point inside the large-angle extrapolation interval.
if (maxChange_extrap<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxChange_extrap cannot be negative.'
	print *
	stop
end if
!"maxDiff_mu_extrap" controls the extension of the polynomial fitting interval on the basis of the relative deviation of the mu-corrected DCS
! (calculated using the value of the scale factor mu corresponding to smaller angles) from the kmax-fitted DCS. This interval will be extended by
! adding all points where the mentioned relative deviation is less than maxDiff_mu_extrap in absolute value.
if (maxDiff_mu_extrap<0d0) then
	print '(A)', 'Error in BREMS_FIT: maxDiff_mu_extrap cannot be negative.'
	print *
	stop
end if

! If iFit = 0, then the DCS data will be processed only if fitMode is non-zero and the file with the kmax-fitted DCS is absent or empty.
if (iFit<0.or.iFit>1) then
	print '(A)', 'Error in BREMS_FIT: iFit must be 0 or 1.'
	print *
	stop
end if

if (output_mu<0.and.iFit==0) then
	iFit=1
	call SaveCurTime()
	print '(A)', 'Warning: parameter "iFit" will be reset to 1, because parameter "output_mu" is negative.'
	print *
	call AdjustStartTime()
end if

if (nErrMax<0.or.nErrMax>1801) then
	print '(A)', 'Error in BREMS_FIT: nErrMax must be non-negative and less than 1802.'
	print *
	stop
end if

! thr_ratio_h_(D)CS is the threshold value of the ratio of the absolute difference between the estimates of the fitted
! (D)CS corresponding to h = 0 and h > 0 and the larger of the two corresponding absolute uncertainties, which must be
! exceeded in order to use the result corresponding to h > 0 unconditionally (i.e., without the additional requirement
! for the uncertainty corresponding to h > 0 to be less than the uncertainty corresponding to h = 0). The default value
! is thr_ratio_h_(D)CS=1, which means that the additional requirement will be applied only when the larger of the two
! confidence intervals contains the value of the fitted (D)CS corresponding to the other fitting mode.
! If thr_ratio_h_(D)CS=0, then the result corresponding to h > 0 will always be used (i.e., the uncertainties
! corresponding to h = 0 and h > 0 will never be compared). If thr_ratio_h_(D)CS is set equal to an extremely large
! value, then the two uncertainties will always be compared, and the result corresponding to the smaller
! uncertainty will always be used. This parameter has an effect only when vary_h_(D)CS is non-zero.
if (thr_ratio_h_CS<0d0) then
	print '(A)', 'Error in BREMS_FIT: thr_ratio_h_CS must be non-negative.'
	print *
	stop
end if
if (thr_ratio_h_DCS<0d0) then
	print '(A)', 'Error in BREMS_FIT: thr_ratio_h_DCS must be non-negative.'
	print *
	stop
end if
! thr_ratio_h2_(D)CS is the value of thr_ratio_h_(D)CS during the second pass.
if (thr_ratio_h2_CS<0d0) then
	print '(A)', 'Error in BREMS_FIT: thr_ratio_h2_CS must be non-negative.'
	print *
	stop
end if
if (thr_ratio_h2_DCS<0d0) then
	print '(A)', 'Error in BREMS_FIT: thr_ratio_h2_DCS must be non-negative.'
	print *
	stop
end if

! d_h_thr is the threshold (smallest allowed) value of the expression (d + h * k_max) * ln(k_max) when the stretched
! exponential is used for fitting, whereas the alternative power form is also allowed (|fitFunc|=3). If the actual value of
! this expression is less than the threshold value, then the fitting will be redone using the power function.
if (d_h_thr<=0d0.or.d_h_thr>0.1d0) then
	print '(A)', 'Error in BREMS_FIT: d_h_thr must be between 0 and 0.1.'
	print *
	stop
end if

! wt_avg_(D)CS specifies the weigting method when calculating the average over multiple "shifts". wt_avg_(D)CS=1 indicates
! no weighting, wt_avg_(D)CS=2 indicates weighting by inverse squared uncertainties (corresponding to either the original
! kmax-fitted DCS or the spline-fitted DCS, depending on the sign of splineFit_wt).
if (wt_avg_CS<1.or.wt_avg_CS>2) then
	print '(A)', 'Error in BREMS_FIT: wt_avg_CS must be equal to 1 or 2.'
	print *
	stop
end if
if (wt_avg_DCS<1.or.wt_avg_DCS>2) then
	print '(A)', 'Error in BREMS_FIT: wt_avg_DCS must be equal to 1 or 2.'
	print *
	stop
end if

! The next six parameters are used to determine which of the valid "shifts" should be included into the average. The minimum
! number of included observations is nmin = max(nAvg, fractAvg*ntot), where ntot is the total number of observations (shifts).
! This "minimum" set consists of nmin shifts with the smallest absolute values of the SD, plus all shifts corresponding to 
! relative range of variation less than 0.1%. All remaining shifts are excluded, unless the corresponding absolute SD exceeds
! the maximum absolute SD of the "minimum" set by a factor less than SDratio. In the case wt_avg_(D)CS=2, all shifts in the
! "minimum" set have an equal weight, equal to the inverse squared maximum SD among the mentioned nmin shifts (this is needed
! in order to avoid unrealistically small uncertainties, which could otherwise appear if one shift was accidentally assigned
! a very small SD), whereas all included shifts that do not belong to the minimum set are assigned a weight equal to the
! inverse squared SD of the corresponding shift.
if (nAvg_CS<1) then
	print '(A)', 'Error in BREMS_FIT: nAvg_CS must be positive.'
	print *
	stop
end if
if (nAvg_DCS<1) then
	print '(A)', 'Error in BREMS_FIT: nAvg_DCS must be positive.'
	print *
	stop
end if
if (fractAvg_CS<0d0.or.fractAvg_CS>1d0) then
	print '(A)', 'Error in BREMS_FIT: fractAvg_CS cannot be negative or greater than 1.'
	print *
	stop
end if
if (fractAvg_DCS<0d0.or.fractAvg_DCS>1d0) then
	print '(A)', 'Error in BREMS_FIT: fractAvg_DCS cannot be negative or greater than 1.'
	print *
	stop
end if
if (SDratio_CS<1d0) then
	print '(A)', 'Error in BREMS_FIT: SDratio_CS cannot be less than 1.'
	print *
	stop
end if
if (SDratio_DCS<1d0) then
	print '(A)', 'Error in BREMS_FIT: SDratio_DCS cannot be less than 1.'
	print *
	stop
end if

! wt_Nfit_(D)CS specifies the weighting method when averaging the fitting results over the two alternative widths
! of the fitting interval. wt_Nfit_(D)CS=1 indicates that equal weights must be assigned to both fitting intervals.
! wt_Nfit_(D)CS=2 indicates weighting by inverse squared uncertainties.
if (wt_Nfit_CS<1.or.wt_Nfit_CS>2) then
	print '(A)', 'Error in BREMS_FIT: wt_Nfit_CS must be equal to 1 or 2.'
	print *
	stop
end if
if (wt_Nfit_DCS<1.or.wt_Nfit_DCS>2) then
	print '(A)', 'Error in BREMS_FIT: wt_Nfit_DCS must be equal to 1 or 2.'
	print *
	stop
end if

! prefix_fit_(D)CS is the name of the folder with the (D)CS data files created in stage 2 (by subroutine Bremsstrahlung).
! The folder name must end with the slash '/'. This parameter is used only when firstStage = 3 and parameter "prefix"
! of subroutine Bremsstrahlung is not '.'. In other cases, or if this parameter is not specified, Brems_fit will search
! for the cross section data files in the current folder.

fileName0_CS=' '
if (trim(prefix_fit_CS)=='.') then
	if (trim(suffix)/=''.or.trim(suffix2_CS)/='') then
		! If prefix_fit_CS is '.', then the concatenation of "suffix" and "suffix2_CS" must be the full name of the input file
		! (without the extension ".txt" and without the prefix added by subroutine Bremsstrahlung).
		fileName0_CS=trim(suffix)//trim(suffix2_CS)
		if (len_trim(fileName0_CS)==0) then
			print '(A)', 'Error in BREMS_FIT: the specified name of the inpt file with the CS data is empty.'
			print *
			stop
		end if
	end if
	prefix_fit_CS=''
end if
fileName0_DCS=' '
if (trim(prefix_fit_DCS)=='.') then
	if (trim(suffix)/=''.or.trim(suffix2_DCS)/='') then
		! If prefix_fit_DCS is '.', then the concatenation of "suffix" and "suffix2_DCS" must be the full name of the input file
		! (without the extension ".txt" and without the prefix added by subroutine Bremsstrahlung).
		fileName0_DCS=trim(suffix)//trim(suffix2_DCS)
		if (len_trim(fileName0_DCS)==0) then
			print '(A)', 'Error in BREMS_FIT: the specified name of the inpt file with the DCS data is empty.'
			print *
			stop
		end if
	end if
	prefix_fit_DCS=''
end if

! "prefix3" is the prefix (possibly including the folder name) that is inserted at the beginning of the names of all output files.

! "use_current_folder3" is a "switch" controlling usage of prefix3 in the names of files that are modified by appending one or several lines
! (such as file "CS_fitted.txt"). If use_current_folder3=1, then prefix3 will not be inserted in the names of those files,
! i.e., only the names of files that are overwritten in each run of BREMS (such as the "DCS_fitted_..." file) will be modified.
if (use_current_folder3<0.or.use_current_folder3>1) then
	print '(A)', 'Error in BREMS_FIT: use_current_folder3 must be equal to 0 or 1.'
	print *
	stop
end if
if (use_current_folder3==0) then
	prefix3_=prefix3
else
	prefix3_=''
end if

! "suffix3" is the suffix that is appended to the names of files "DCS_fitted_...", "ShapeFn_fitted_...", and "DCS_parms_...".

! "suffix3a" is the suffix that is appended to the name of the file with the moving average of the original PW DCS, as well as
! to the names of files with the spline-smoothed and spline-extrapolated PW DCS and PW SF (the string defined by parameter
! "suffix3a" is appended to the suffix defined by parameters or "suffix_MA", "suffix_spline", or "suffix_extrap").

! "del_CS" indicates whether the original (unfitted) cross section data files should be deleted just before the normal return.
if (del_CS<0.or.del_CS>2) then
	print '(A)', 'Error in BREMS_FIT: del_CS must be equal to 0, 1, or 2.'
	print *
	stop
end if

! "additionalFiles_fit" indicates whether the files "CS_parms.txt", "DCS_parms_....txt" and "Errors.txt" should be
! created or updated.

! T1_thr0 is the minimum value of initial kinetic energy of the electron (T1) allowing the use of the reference DCS when
! spline-fitting the original (unfitted) DCS. I.e., if T1 < T1_thr0, then the angular spline fitting of the ratio of the
! original DCS and the reference DCS will not be performed, even when splineRef(1,2) = 1 and the other conditions for the
! mentioned fitting are satisfied.

! T2_thr0 is the minimum value of final kinetic energy of the electron (T2) allowing the use of the reference DCS when
! spline-fitting the original (unfitted) DCS. I.e., if T2 < T2_thr0, then the angular spline fitting of the ratio of the
! original DCS and the reference DCS will not be performed, even when splineRef(1,2) = 1 and the other conditions for the
! mentioned fitting are satisfied.

! Ep_thr0 is the minimum value of bremsstrahlung photon energy (Ep) allowing the use of the reference DCS when
! spline-fitting the original (unfitted) DCS. I.e., if Ep < Ep_thr0, then the angular spline fitting of the ratio of the
! original DCS and the reference DCS will not be performed, even when splineRef(1,2) = 1 and the other conditions for the
! mentioned fitting are satisfied.

! Z_a_thr0 is the maximum value of the product of the atomic number and the fine-structure constant (Z_a = Z*alpha) 
! allowing the use of the reference DCS when spline-fitting the original (unfitted) DCS. I.e., if Z_a >= Z_a_thr0, then
! the angular spline fitting of the ratio of the original DCS and the reference DCS will not be performed, even when
! splineRef(1,2) = 1 and the other conditions for the mentioned fitting are satisfied.

! Z_a_b_thr0 is the maximum value of Z_a_b=Z*alpha/beta, where Z is the atomic number, alpha is and the fine-structure
! constant and beta is the ratio of the final speed of the electron and the speed of light, allowing the use of the
! reference DCS when spline-fitting the original (unfitted) DCS. I.e., if Z_a_b >= Z_a_b_thr0, then the angular spline
! fitting of the ratio of the original DCS and the reference DCS will not be performed, even when splineRef(1,2) = 1 and the
! other conditions for the mentioned fitting are satisfied.

! Parameters T1_thr_fitted, T2_thr_fitted, Ep_thr_fitted, Z_a_thr_fitted and Z_a_b_thr_fitted are the threshold values of
! T1, T2, Ep, Z*alpha and Z*alpha/beta, which are used to determine if the angular spline fitting of the kmax-fitted DCS is possible.
! Their usage is analogous to the usage of parameters T1_thr0, T2_thr0, Ep_thr, Z_a_thr0 and Z_a_b_thr0, which are described above.

! "extrap_files" indicates whether the files with the spline-fitted and/or extrapolated angular dependences of the original
! (unfitted) DCS and SF should be created in the case when such spline fitting or extrapolation is necessary.
if (extrap_files/=0.and.extrap_files/=1) then
	print '(A)', 'Error in BREMS_FIT: parameter "extrap_files" must be equal to 0 or 1.'
	print *
	stop
end if

! "MA_file" indicates if the file with the moving average of the original DCS must be created.
if (MA_file/=0.and.MA_file/=1) then
	print '(A)', 'Error in BREMS_FIT: parameter "MA_file" must be equal to 0 or 1.'
	print *
	stop
end if

! "verbosity" controls output of messages about irrecoverable kmax-fitting errors in stage 3. Allowed values:
! 0 - no messages about irrecoverable kmax-fitting errors, except after exceeding the maximum allowed number of such errors,
! 1 - only messages about irrecoverable kmax-fitting errors that occur at theta < 0.5 * (180 + |spline_theta_max_thr|),
! 2 - messages about all irrecoverable kmax-fitting errors.
if (verbosity<0.or.verbosity>2) then
	print '(A)', 'Error in BREMS_FIT: parameter "verbosity" must be equal to 0, 1, or 2.'
	print *
	stop
end if

! Parameters "lmax3", "lmax_decr3" and "Kmax12" control the optional adjustment of the component of the relative uncertainty of the final
! kmax-fitted DCS related to its sensitivity to the decrease of lmax (shown in column "relDiff_lmax" of the file "DCS_fitted_*").
! The adjustment consists in an additional increase by the factor equal to max(1, 0.5 * (Kmax12 – lmax3) / |lmax_decr3|).
! If lmax3 = -1, then Kmax12 and lmax3 are set equal to the default or user-specified values of Kmax1+Kmax2 and lmax, respectively.
! If lmax_decr3 = 1, then lmax_decr3 is set equal to lmax_decr (which is either the default value or specified by the user).
! If either lmax3 is zero or lmax_decr3 >= lmax3, then this adjustment is not applied.
if ((len_trim(fn_lmax3)==0.or.trim(fn_lmax3)=='.').and.lmax3/=0.and.lmax_decr3/=0) then
	if (lmax3<-1) then
		print '(A)', 'Error in BREMS_FIT: parameter "lmax3" cannot be less than -1.'
		print *
		stop
	end if
	if (Kmax12<lmax3) then
		print '(A)', 'Error in BREMS_FIT: parameter "Kmax12" cannot be less than parameter "lmax3".'
		print *
		stop
	end if
	if (lmax_decr3>1) then
		print '(A)', 'Error in BREMS_FIT: parameter "lmax_decr3" cannot be greater than 1.'
		print *
		stop
	end if
	if (lmax3>0.and.lmax_decr3<-lmax3) then
		lmax3=0
		lmax_decr3=0
	end if
end if

! Parameter "fn_lmax3" controls reading of the mentioned parameters "lmax3", "lmax_decr3" and "Kmax12" from the file "CS.txt" created in
! stage 2. If fn_lmax is not an empty string and not equal to the period '.', then the mentioned three parameters will be ignored and the
! program will attempt to open the specified file and find the last line corresponding to the specified values of Z, T1 and Ep in it.
! If such a line is found, then the values of Kmax1, Kmax2, lmax3 and lmax_decr3 will be read from it. If fn_lmax is equal to the period '.',
! then the mentioned values will be read from the file "DSC_..._test2.txt", unless an old format of this file (without the additional
! lines at the beginning) is detected.

! "folder_CS" is the name of the folder where the file indicated by parameter "fn_lmax3" is located.

! "suffix_MA" is the suffix appended to the name of the file with the moving average of the original (unfitted) DCS. This suffix is inserted
! before the string defined by parameter "suffix3a".
if (len_trim(suffix_MA)==0) then
	print '(A)', 'Error in BREMS_FIT: parameter "suffix_MA" cannot be an empty string.'
	print *
	stop
end if

! "suffix_spline" and "suffix_extrap" are the suffixes appended to the names of files with the spline-fitted and spline-extrapolated
! angular dependences of the original (unfitted) DCS and SF. Those suffixes are inserted before the string defined by parameter "suffix3a".
if (len_trim(suffix_spline)==0) then
	print '(A)', 'Error in BREMS_FIT: parameter "suffix_spline" cannot be an empty string.'
	print *
	stop
end if
if (len_trim(suffix_extrap)==0) then
	print '(A)', 'Error in BREMS_FIT: parameter "suffix_extrap" cannot be an empty string.'
	print *
	stop
end if

! "appr_ref1" and "appr_ref2" are indicators of the approximation to be used when calculating one of 
! the two alternative reference DCS if the corresponding data file does not exist. Three values are
! allowed: 0 (Born approximation), -1 (leading-order Sommerfeld-Maue approximation), -2 (Sommerfeld-Maue
! approximation with the next-to-leading order correction).
do i=1,2
	if (appr_ref(i)>0.or.appr_ref(i)<-2) then
		print '(''Error in BREMS_FIT: parameter "appr_ref'',i1,''" must be equal to 0, -1, or -2.'')', i
		print *
		stop
	end if
end do

! "IV_ref1" and "IV_ref2" indicate the type of screening to be used when calculating one of the two
! alternative reference DCS if the corresponding data file does not exist. Four values are allowed:
! +/-1 (no screening), +/-2 (screening function equal to a linear combination of up to 200 decaying exponentials).
! A negative value indicates that the program must be terminated with an error message if a corresponding
! file does not exist.
do i=1,2
	if (IV_ref(i)==0.or.iabs(IV_ref(i))>2) then
		print '(''Error in BREMS_FIT: parameter "IV_ref'',i1,''" must be equal to +/-1 or +/-2.'')', i
		print *
		stop
	end if
end do

! "auto_naming_ref1" and "auto_naming_ref2" indicate if the name of the file with the data of reference function
! No. 1 or No. 2 must be generated automatically (using a concatenation of the values of Z, T1 and Ep).
do i=1,2
	if (auto_naming_ref(i)<0.or.auto_naming_ref(i)>2) then
		print '(''Error in BREMS_FIT: parameter "auto_naming_ref'',i1,''" must be equal to 0, 1, or 2.'')', i
		print *
		stop
	end if
end do

! "col_ref1" and "col_ref2" indicate the number of the column with the data of reference function No. 1 or No. 2
! in the corresponding data file.
do i=1,2
	if (col_ref(i)<2) then
		print '(''Error in BREMS_FIT: parameter "col_ref'',i1,''" cannot be less than 2.'')', i
		print *
		stop
	end if
end do

if (np(1)>1) then
	d_theta(1)=(theta_max(1)-theta_min)/(np(1)-1)
else
	d_theta(1)=0d0
end if
do n=1,np(1)
	theta(n)=theta_min+(n-1)*d_theta(1)
end do
if (np(2)>1) d_theta(2)=(theta_max(2)-theta_max(1))/(np(2)-1)
do n=np(1)+1,npoints
	theta(n)=theta_max(1)+(n-np(1))*d_theta(2)
end do

Z_a=Z*alpha
Z_a_b=Z_a/dsqrt(1d0-1d0/(1d0+T(2)/emc2)**2)

tab=char(9)
iZ=idnint(Z)
fileName_CS=FileNameRoot(iZ,T(1),Ep)
fileName_DCS=fileName_CS
if (Z_V==iZ) then
	fileName_CS_ref=fileName_CS
else
	fileName_CS_ref=FileNameRoot(Z_V,T(1),Ep)
end if
if (len_trim(fileName0_CS)==0) fileName0_CS=trim(fileName_CS)//trim(suffix)//trim(suffix2_CS)
if (len_trim(fileName0_DCS)==0) fileName0_DCS=trim(fileName_DCS)//trim(suffix)//trim(suffix2_DCS)

fileName_CS=trim(prefix_fit_CS)//'_CS_'//trim(fileName0_CS)//'.txt'
fileName_CS_test=trim(prefix_fit_CS)//'_CS_'//trim(fileName0_CS)//'_test.txt'
fileName_CS_test2=trim(prefix_fit_CS)//'_CS_'//trim(fileName0_CS)//'_test2.txt'
fileName_DCS0='DCS_'//trim(fileName0_DCS)
fileName_DCS=trim(prefix_fit_DCS)//trim(fileName_DCS0)//'.txt'
fileName_DCS_test=trim(prefix_fit_DCS)//trim(fileName_DCS0)//'_test.txt'
fileName_DCS_test2=trim(prefix_fit_DCS)//trim(fileName_DCS0)//'_test2.txt'
fileName_shapeFn0='ShapeFn_'//trim(fileName0_DCS)
fileName_shapeFn=trim(prefix_fit_DCS)//trim(fileName_shapeFn0)//'.txt'
fileName_DCS_fitted=trim(prefix3)//'DCS_fitted_'//trim(fileName0_DCS)//trim(suffix3)//'.txt'
if (i_data==2) fileName_DCS_fitted_plus=fileName_DCS_fitted
fileName_DCS_mu=trim(prefix3)//'DCS_mu_'//trim(fileName0_DCS)//trim(suffix3)//'.txt'
fileName_suffix=trim(fileName0_DCS)//trim(suffix3)//'.txt'
if (fitMode/=0.and.iFit==0) then
	size=0
	inquire(FILE=fileName_DCS_fitted, EXIST=exists)
	if (exists) then
		open(24,file=fileName_DCS_fitted,position='APPEND')
		size=ftell(24)
		close(24)
	end if
	if (size>0) then
		call SaveCurTime()
		print '(A)', 'The files with the fitted DCS data already exist. The fitting will not be performed. Use option "iFit=1" or "overwrite=1" to overwrite the existing files with the fitted DCS data.'
		print *
		call AdjustStartTime()
		skip=.true.
		return
	end if
end if
if (iPass==1) return

if (alt_CS_mode.and.splineCS_wt/=0) then
	call SaveCurTime()
	print '(A)', 'Parameter splineCS_wt will be reset to zero, because T1 > T1_CS_mode_thr and T2 > T2_CS_mode_thr and T2/T1 > tip_thr and Ep is non-zero.'
	print *
	call AdjustStartTime()
	splineCS_wt=0
	if (mainDevType==4) mainDevType=0
end if
if (skip_CS.and.CS_ref_spline==0d0.and.splineCS_wt_fitted/=0) then
	if (splineCS_wt_fitted_specified.and.alt_CS_mode) then
		call SaveCurTime()
		print '(A)', 'Parameter splineCS_wt_fitted will be reset to zero, because T1 > T1_CS_mode_thr and T2 > T2_CS_mode_thr and T2/T1 > tip_thr and Ep is non-zero and CS_ref_spline = 0.'
		print *
		call AdjustStartTime()
	end if
	splineCS_wt_fitted=0
	if (mainDevType_fitted==4) mainDevType_fitted=0
end if
if (splineCS_wt_fitted==0.and.(.not.splineExt_fitted_specified).and.iabs(splineExt_fitted)==1) then
	call SaveCurTime()
	if (splineExt_fitted==1) then
		print '(A)', 'Parameter splineExt_fitted will be reset to 2, because splineCS_wt_fitted = 0.'
		print *
		call AdjustStartTime()
		splineExt_fitted=2
	else
		print '(A)', 'Parameter splineExt_fitted will be reset to -2, because splineCS_wt_fitted = 0.'
		print *
		call AdjustStartTime()
		splineExt_fitted=-2
	end if
end if

use_ref(1:2)=0
use_ref_fitted(1:2)=0
ref_relDiff(1:2)=0d0
ref_CS(1:2)=0d0
if (fitMode/=0) then
	do i=1,2
		if (auto_naming_ref(i)/=0) then
			if (auto_naming_ref(i)==1) then
				if (appr_ref(i)==0) then
					apprStr='_Born_'
				else if (appr_ref(i)==-1) then
					apprStr='_SM_LO_'
				else if (appr_ref(i)==-2) then
					apprStr='_SM_NLO_'
				end if
				if (iabs(IV_ref(i))==2) apprStr=trim(apprStr)//'screened_'
			else
				apprStr=prefix2_ref(i)
			end if
			fileName_ref_fn(i,1)=trim(prefix_ref_fn(i))//'ShapeFn'//trim(apprStr)//trim(fileName_CS_ref)//trim(suffix_ref(i))//'.txt'
			fileName_ref_fn(i,2)=trim(prefix_ref_fn(i))//'DCS'//trim(apprStr)//trim(fileName_CS_ref)//trim(suffix_ref(i))//'.txt'
			fileName_ref_pn(i,1)=trim(prefix_ref_pn(i))//'ShapeFn'//trim(apprStr)//trim(fileName_CS_ref)//trim(suffix_ref(i))//'.txt'
			fileName_ref_pn(i,2)=trim(prefix_ref_pn(i))//'DCS'//trim(apprStr)//trim(fileName_CS_ref)//trim(suffix_ref(i))//'.txt'
		else
			fileName_ref_fn(i,1)=trim(prefix_ref_fn(i))//trim(name_ref_SF(i))
			call InsertSuffix(fileName_ref_fn(i,1),suffix_ref(i))
			fileName_ref_fn(i,2)=trim(prefix_ref_fn(i))//trim(name_ref_DCS(i))
			call InsertSuffix(fileName_ref_fn(i,2),suffix_ref(i))
			fileName_ref_pn(i,1)=trim(prefix_ref_pn(i))//trim(name_ref_SF(i))
			call InsertSuffix(fileName_ref_pn(i,1),suffix_ref(i))
			fileName_ref_pn(i,2)=trim(prefix_ref_pn(i))//trim(name_ref_DCS(i))
			call InsertSuffix(fileName_ref_pn(i,2),suffix_ref(i))
		end if
		fileName_ref_fn_normalized(i,1)=NormalizeFileName(fileName_ref_fn(i,1))
		fileName_ref_fn_normalized(i,2)=NormalizeFileName(fileName_ref_fn(i,2))
		fileName_ref_pn_normalized(i,1)=NormalizeFileName(fileName_ref_pn(i,1))
		fileName_ref_pn_normalized(i,2)=NormalizeFileName(fileName_ref_pn(i,2))
		if (T(1)>=T1_thr0(i)*(1d0-1d-14).and.T(2)>=T2_thr0(i)*(1d0-1d-14).and.Ep>=Ep_thr0(i)*(1d0-1d-14).and.Z_a<Z_a_thr0(i).and.Z_a_b<Z_a_b_thr0(i)) use_ref(i)=1
		if (T(1)>=T1_thr_fitted(i)*(1d0-1d-14).and.T(2)>=T2_thr_fitted(i)*(1d0-1d-14).and.Ep>=Ep_thr_fitted(i)*(1d0-1d-14).and.Z_a<Z_a_thr_fitted(i).and.Z_a_b<Z_a_b_thr_fitted(i)) use_ref_fitted(i)=1
	end do
	do i=1,2
		if (use_ref(i)==0.and.use_ref_fitted(i)==0) cycle
		if (fileName_ref_fn_normalized(i,1)==fileName_ref_fn_normalized(i,2).or.fileName_ref_pn_normalized(i,1)==fileName_ref_pn_normalized(i,2)) then
			print '(A)', 'Error in BREMS_FIT: the name of a reference DCS data file cannot be the same as the name of the corresponding reference SF data file.'
			print *
			stop
		end if
	end do
	if ((use_ref(1)/=0.or.use_ref_fitted(1)/=0).and.(use_ref(2)/=0.or.use_ref_fitted(2)/=0)) then
		if (fileName_ref_fn_normalized(1,2)==fileName_ref_fn_normalized(2,2).or.fileName_ref_pn_normalized(1,2)==fileName_ref_pn_normalized(2,2)) then
			print '(A)', 'Error in BREMS_FIT: the names of reference DCS data files corresponding to the two approximations must be different.'
			print *
			stop
		end if
		if (fileName_ref_fn_normalized(1,1)==fileName_ref_fn_normalized(2,1).or.fileName_ref_pn_normalized(1,1)==fileName_ref_pn_normalized(2,1)) then
			print '(A)', 'Error in BREMS_FIT: the names of reference SF data files corresponding to the two approximations must be different.'
			print *
			stop
		end if
	end if
	if (use_ref(1)/=0.or.use_ref_fitted(1)/=0.or.use_ref(2)/=0.or.use_ref_fitted(2)/=0) then
		if (relErr_tol<=0d0) then
			print '(A)', 'Error in BREMS_FIT: parameter "relErr_tol" must be positive.'
			print *
			stop
		end if
		if (relErr_tol_ref<=0d0) then
			print '(A)', 'Error in BREMS_FIT: parameter "relErr_tol_ref" must be positive.'
			print *
			stop
		end if
		if (relErr_tol>1d-2) then
			print '(A)', 'Error in BREMS_FIT: parameter "relErr_tol" cannot be greater than 0.01.'
			print *
			stop
		end if
		if (relErr_tol_ref>1d-2) then
			print '(A)', 'Error in BREMS_FIT: parameter "relErr_tol_ref" cannot be greater than 0.01.'
			print *
			stop
		end if
	end if
end if

fileName_ShapeFn_fitted=trim(prefix3)//'ShapeFn_fitted_'//trim(fileName0_DCS)//trim(suffix3)//'.txt'
fileName_DCS_parms=trim(prefix3)//'DCS_parms_'//trim(fileName0_DCS)//trim(suffix3)//'.txt'
if (i_data==2) then
	fileName_shapeFn_fitted_plus=fileName_shapeFn_fitted
	fileName_DCS_parms_plus=fileName_DCS_parms
end if
inquire(FILE=fileName_CS, EXIST=exists)
if (exists) then
	call file_time(fileName_CS,len_trim(fileName_CS),CS_DCS_timestamp(1))
	open(15,file=fileName_CS,position='APPEND')
	size=ftell(15)
	if (size==0) then
		exists=.false.
		CS_DCS_timestamp(1)=0
	else
		rewind(15)
	end if
end if
if (.not.exists) then
	print '(A)', 'Error in BREMS_FIT: the cross section data file does not exist or is empty.'
	print *
	stop
end if
if (maxRelErr>0d0) then
	inquire(FILE=fileName_CS_test, EXIST=exists)
	if (exists) then
		open(25,file=fileName_CS_test,position='APPEND')
		size=ftell(25)
		if (size==0) then
			exists=.false.
			close(25)
			ier=unlink(fileName_CS_test)
		else
			rewind(25)
		end if
	end if
	if (.not.exists) then
		call SaveCurTime()
		print '(A)', 'Warning: the uncertainties of the input cross sections caused by the uncertainties of the S integrals will not be taken into account, because the test data files are absent or empty.'
		print *
		call AdjustStartTime()
		maxRelErr=0d0
		maxRelErr2=0d0
	end if
else
	maxRelErr2=0d0
end if
if (maxRelErr2>0d0) then
	inquire(FILE=fileName_CS_test2, EXIST=exists2)
	if (exists2) then
		open(35,file=fileName_CS_test2,position='APPEND')
		size=ftell(35)
		if (size==0) then
			exists2=.false.
			close(35)
			ier=unlink(fileName_CS_test2)
		else
			rewind(35)
		end if
	end if
	if (.not.exists2) then
		call SaveCurTime()
		print '(A)', 'Warning: the uncertainties of the input cross sections caused by the truncation of the sums in their expressions with respect to l will not be taken into account, because the test data files are absent or empty.'
		print *
		call AdjustStartTime()
		maxRelErr2=0d0
	end if
end if
if (fitMode/=0) then
	inquire(FILE=fileName_DCS, EXIST=exists)
	if (exists) then
		open(16,file=fileName_DCS,position='APPEND')
		size=ftell(16)
		if (size==0) then
			exists=.false.
		else
			rewind(16)
		end if
	end if
	if (.not.exists) then
		print '(A)', 'Error in BREMS_FIT: the differential cross section data file does not exist or is empty.'
		print *
		stop
	end if
	if (maxRelErr>0d0) then
		inquire(FILE=fileName_DCS_test, EXIST=exists)
		if (exists) then
			open(26,file=fileName_DCS_test,position='APPEND')
			size=ftell(26)
			if (size==0) then
				exists=.false.
				close(26)
				ier=unlink(fileName_DCS_test)
			else
				rewind(26)
			end if
		end if
		if (.not.exists) then
			call SaveCurTime()
			print '(A)', 'Warning: the uncertainties of the input cross sections caused by the uncertainties of the S integrals will not be taken into account, because the test data files are absent or empty.'
			print *
			call AdjustStartTime()
			maxRelErr=0d0
			maxRelErr2=0d0
		end if
	else
		maxRelErr2=0d0
	end if
	if (maxRelErr2>0d0) then
		inquire(FILE=fileName_DCS_test2, EXIST=exists2)
		if (exists2) then
			open(36,file=fileName_DCS_test2,position='APPEND')
			size=ftell(36)
			if (size==0) then
				exists2=.false.
				close(36)
				ier=unlink(fileName_DCS_test2)
			else
				rewind(36)
			end if
		end if
		if (.not.exists2) then
			call SaveCurTime()
			print '(A)', 'Warning: the uncertainties of the input cross sections caused by the truncation of the sums in their expressions with respect to l will not be taken into account, because the test data files are absent or empty.'
			print *
			call AdjustStartTime()
			maxRelErr2=0d0
		end if
	end if
end if
if (maxRelErr==0d0) then
	test=0
else if (maxRelErr2==0d0) then
	test=1
else
	test=2
end if

ncycles0=0
do m=0,test
	i=0
	read(15+10*m,*,iostat=ier) strings(1),strings(2)
	if (ier==0) then
		if (trim(strings(1))=='ncycles0'.and.trim(strings(2))=='=') then
			rewind(15+10*m)
			read(15+10*m,*,iostat=ier) strings(1),strings(2),strings(3)
			if (ier==0) read(strings(3),*,iostat=ier) itemp
			if (ier==0) then
				if (ncycles0==0) then
					ncycles0=itemp
					if (ncycles0<kmax_tot) kmax_tot=ncycles0
				end if
				read(15+m*10,*,iostat=ier)
			end if
		end if
		if (ier==0) then
			do i=1,kmax_tot
				if (m==0) then
					read(15+10*m,*,iostat=ier) ftemp, cs(i)
				else
					read(15+10*m,*,iostat=ier) ftemp, dcs(i,0,m)
				end if
				if (ier/=0) exit
				if (m==0.and.i==1.and.ftemp<1d0-1d-12) then
					avg_period=idnint(-2d0*ftemp+3d0)
					if (dabs(-2d0*ftemp+3d0-dble(avg_period))>1d-12) then
						print '(A)', 'Error in BREMS_FIT: the initial value of kmax in the CS data file is not equal to 1 or to 1 - (n/2), where n is a positive integer.'
						print *
						stop
					end if
					call SaveCurTime()
					if (avg_period_min_CS/=avg_period) print '(''avg_period_min_CS and avg_period_max_CS have been set equal to'',I5,''.'')', avg_period
					call AdjustStartTime()
					avg_period_min_CS=-avg_period
					avg_period_max_CS=-avg_period
				end if
			end do
			close(15+10*m)
			i=i-1
			if (ier<=0.and.i>1) then
				old_format_test2=.true.
				ier=0
				if (fitMode/=0) then
					read(16+10*m,*,iostat=ier) strings(1),strings(2)
					if (ier==0) rewind(16+10*m)
					if (ier==0.and.trim(strings(1))=='Kmax1'.and.trim(strings(2))=='=') then
						old_format_test2=.false.
						read(16+10*m,*,iostat=ier) strings(1),strings(2),strings(3)
						if (ier==0) read(strings(3),*,iostat=ier) Kmax1_file
						if (ier==0) read(16+10*m,*,iostat=ier) strings(1),strings(2),strings(3)
						if (ier==0.and.trim(strings(1))=='Kmax2'.and.trim(strings(2))=='=') read(strings(3),*,iostat=ier) Kmax2_file
						if (ier==0) read(16+10*m,*,iostat=ier) strings(1),strings(2),strings(3)
						if (ier==0.and.trim(strings(1))=='lmax2'.and.trim(strings(2))=='=') read(strings(3),*,iostat=ier) lmax2
						if (ier==0) read(16+10*m,*,iostat=ier) strings(1),strings(2),strings(3)
						if (ier==0.and.trim(strings(1))=='l_test'.and.trim(strings(2))=='=') read(strings(3),*,iostat=ier) itemp
						if (ier==0.and.trim(fn_lmax3)=='.'.and.m==2) then
							if (lmax3>0.or.lmax_decr3<0) then
								print '(''Values of parameters lmax3, lmax_decr3, and Kmax12, which are specified in file "'',A,''", will override the default or user-specified values.'')', trim(fileName_DCS_test2)
								print *
							end if
							Kmax12=Kmax1_file+Kmax2_file
							lmax3=lmax2
							lmax_decr3=itemp-lmax3
						end if
					end if
				end if
				if (ier==0) then
					if (i<kmax_tot) kmax_tot=i
					if (fitMode/=0) then
						call ReadTheta(angles_specified,16+10*m,npoints,npoints_file,ipoint_file,theta(1),theta_max,np,d_theta,ier,vert,kmax_init)
						if (.not.old_format_test2) then
							read(16+10*m,*) strings(1)
							read(16+10*m,*) strings(1)
							read(16+10*m,*) strings(1)
							read(16+10*m,*) strings(1)
						end if
						theta_min_deg=theta(1)*18d1/pi
						theta_max_deg(1)=theta_max(1)*18d1/pi
						theta_max_deg(2)=theta_max(2)*18d1/pi
						theta_deg(1:npoints)=theta(1:npoints)*18d1/pi
						if (theta_deg(1)>=1d-6.and.fit_SF_DCS/=2) then
							print '(A,F10.6,A)', 'Error in BREMS_FIT: fit_SF_DCS must be equal to 2, because the starting angle (',theta_deg(1),') is too large. In order to use fit_SF_DCS=1 or fit_SF_DCS=+/-3, the starting angle must be zero.'
							print *
							stop
						end if
					end if
					if (m==0) then
						allocate(dcs(1:kmax_tot,0:npoints,0:test))
						allocate(dcs_MA(1:kmax_tot,0:npoints))
						allocate(dcs_smoothed(1:kmax_tot,0:npoints))
						allocate(dcs_extrap(1:kmax_tot,0:npoints))
						dcs(1:kmax_tot,0,0)=cs(1:kmax_tot)
						dcs_extrap(1:kmax_tot,0)=cs(1:kmax_tot)
						ref(0:npoints,0)=1d0
						ref(0:npoints,1:6)=0d0
						totalTime_bak=totalTime
						do j=1,2
							if (use_ref(j)/=0.or.use_ref_fitted(j)/=0) then
								call SaveCurTime()
								print '(''Reference DCS No.'',I2,'' will be used for cubic spline fitting of the angular dependence of the DCS, or for comparison with it. If this is not required, use T1_thr'',I1,''>T1, or T2_thr'',I1,''>T2, or Ep_thr'',I1,''>Ep.'')', j,j,j,j
								call AdjustStartTime()
								fileName_ref(1)=fileName_ref_pn(j,1)
								fileName_ref(2)=fileName_ref_pn(j,2)
								if (nuclear_model<0.and.(fileName_ref_fn(j,1)/=fileName_ref_pn(j,1).or.fileName_ref_fn(j,2)/=fileName_ref_pn(j,2))) call NuclearParameters(Z,T,Ep,-1)
								if (nuclear_model>0) then
									fileName_ref(1)=fileName_ref_fn(j,1)
									fileName_ref(2)=fileName_ref_fn(j,2)
								end if
								do i=2,1,-1
									inquire(FILE=fileName_ref(i),EXIST=exists)
									if (exists) then
										open(17,file=fileName_ref(i),iostat=ier,position='APPEND')
										if (ier==0) then
											size=ftell(17)
											if (size==0) exists=.false.
											close(17)
										end if
									end if
									if (.not.exists) then
										if (IV_ref(j)<0) then
											print '(A,A,A)', 'Error in BREMS_FIT: the reference data file "',trim(fileName_ref(i)),'" does not exist or is empty. If the reference file is not required, use T1_thr>T1, or T2_thr>T2, or Ep_thr>Ep.'
											print *
											stop
										end if
										call SaveCurTime()
										print '(A,A,A)', 'The reference data file "',trim(fileName_ref(i)),'" does not exist or is empty. The corresponding data will be recalculated and the file will be recreated.'
										call AdjustStartTime()
										R_atom=0d0
										pr_transition2=0d0
										call Born_SM_appr(Z,T,Ep,iabs(IV_ref(j)),Z_V,ion,appr_ref(j),V_parms,quad,R_atom,pr_transition2,nexp,factor,expn,factor_lo,expn_lo,theta_min_deg_ref,theta_max_deg_ref,np_ref,&
											nd_DCS,nd_DCS_specified,nd_F,nd_HG,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,Elwert,max_min_ratio_thr,relErr_tol,tol_change_HG,nTries_max_HG,err_test_int_HG,&
											dirV_aux,file_parms,file_parms_lo,.true.,fileName_ref(1),fileName_ref(2),1,checkTabPos,totalTime,program_version,program_timestamp,ier)
										if (ier/=0) exit
									end if
									open(17,file=fileName_ref(i),iostat=ier)
									if (ier==0) read(17,*,iostat=ier)
									if (ier==0) then
										do n=1,npoints
											read(17,*,iostat=ier) theta_file,(ref(n,2*j-2+i),l=1,col_ref(j)-1)
											do while(ier==0.and.theta_file/18d1*pi-theta(n)<-1d-14*theta(n))
												read(17,*,iostat=ier) theta_file,(ref(n,2*j-2+i),l=1,col_ref(j)-1)
											end do
											if (ier/=0) exit
											if (theta_file/18d1*pi-theta(n)>1d-14*theta(n)) then
												print '(A,A,A)', 'Error in BREMS_FIT: some of the required angles are not represented in the reference data file "',trim(fileName_ref(i)),'".'
												print *
												stop
											end if
										end do
									end if
									if (ier/=0) then
										print '(A,A,A)', 'Error in BREMS_FIT while reading the reference data from the file "',trim(fileName_ref(i)),'".'
										print *
										stop
									end if
									close(17)
								end do
								call SaveCurTime()
								if (i>0) then
									print '(''Warning: reference DCS No. '',I1,'' will not be used due to a numerical integration error.'')', j
									use_ref(j)=0
									use_ref_fitted(j)=0
								else
									do n=1,npoints
										if (ref(n,2*j)<=0d0) exit
									end do
									if (n<=npoints) then
										print '(''Warning: values of reference DCS No. '',I1,'' are zero or negative. This reference DCS will not be used.'')', j
										use_ref(j)=0
										use_ref_fitted(j)=0
									else
										ref(0,2*j-1)=1d0
										ref(0,2*j)=ref(1,2*j)/ref(1,2*j-1)
										do n=2,npoints
											ref_CS(j)=ref(n,2*j)/ref(n,2*j-1)
											if (dabs(ref_CS(j)-ref(0,2*j))>1d-4*ref(0,2*j)) then
												print '(''Error in BREMS_FIT: the ratio of reference DCS No. '',I1,'' and the corresponding reference shape function is not constant.'')', j
												print *
												stop
											end if
										end do
										call InflectionCheck(ref(1:npoints,2*j),theta_deg(1:npoints),npoints,wt,.false.,1,1,1d2,n_infl,-relErr_tol_ref,ref(1:npoints,2*j),0d0,2,3,1)
										if (n_infl<=npoints) then
											print '(''Error in BREMS_FIT: irregular large-angle dependence of reference DCS No. '',I1,''. This error may be eliminated by increasing parameter relErr_tol_ref (it is currently equal to'',1pE12.4,'').'')', j, relErr_tol_ref
											print *
											stop
										end if
										call file_time(fileName_ref(2),len_trim(fileName_ref(2)),ref_timestamp(j))
									end if
								end if
								print *
								call AdjustStartTime()
							end if
							if (use_ref(j)==0.and.use_ref_fitted(j)==0) ref(0:npoints,2*j-1:2*j)=0d0
						end do
						totalTime=totalTime_bak
					end if
					if (fitMode/=0) then
						if (vert) then
							n_prev=0
							do n=1,npoints
								do n_prev=n_prev+1,ipoint_file(n)-1
									read(16+10*m,*)
								end do
								line=' '
								read(16+10*m,'(A)') line
	!							read(line,*,iostat=ier) ftemp, (dcs(i,n,m),i=1,kmax_tot)
	!							i=i-1 ! Does not work with GNU Fortran, because the value of i is not carried over from the read.
								i=-1
								l=1
								call ReadValue(line,l,ftemp)
								do while(l>0.and.i<kmax_tot-1)
									i=i+1
									call ReadValue(line,l,dcs(i+1,n,m))
								end do
								if (l>0) i=i+1
								if (ier>0.or.i<2) exit
								if (i<kmax_tot.or.dcs(i,n,m)<=0d0) then
									ier=1
									exit
								end if
							end do
						else
							allocate(dcs_file(1:npoints_file))
							do i=1,kmax_tot
								read(16+10*m,*,iostat=ier) ftemp, (dcs_file(n),n=1,npoints_file)
								if (ier/=0) exit
								if (m==0.and.i==1) kmax_init=ftemp
								do n=1,npoints
									dcs(i,n,m)=dcs_file(ipoint_file(n))
								end do
							end do
							i=i-1
							if (i<kmax_tot) ier=1
							deallocate(dcs_file)
						end if
						close(16+10*m)
						if (m==0.and.ier<=0.and.i>1.and.kmax_init<1d0-1d-12) then
							avg_period=idnint(-2d0*kmax_init+3d0)
							if (dabs(-2d0*kmax_init+3d0-dble(avg_period))>1d-12) then
								print '(A)', 'Error in BREMS_FIT: the initial value of kmax in the DCS data file is not equal to 1 or to 1 - (n/2), where n is a positive integer.'
								print *
								stop
							end if
							if (avg_period_min_DCS/=avg_period) then
								call SaveCurTime()
								print '(''avg_period_min_DCS and avg_period_max_DCS have been set equal to'',I5,''.'')', avg_period
								print *
								call AdjustStartTime()
							end if
							avg_period_min_DCS=-avg_period
							avg_period_max_DCS=-avg_period
						end if
					end if
				end if
			end if
		end if
	end if
	if (ier>0.or.i<2) then
		print '(A)', 'An error occurred in BREMS_FIT while reading the cross sections from files.'
		print *
		stop
	end if
end do

if (use_ref(1)==0.and.use_ref(2)==0.and.splineRef(0)>0) then
	splineRef(0)=0
	call SaveCurTime()
	print '(A)', 'Warning: parameter "splineRef0" will be reset to 0, because neither reference function No. 1 nor No. 2 is used for spline fitting of the original partial-wave DCS.'
	print *
	call AdjustStartTime()
end if
if (use_ref(1)==0) splineRef(1)=0
if (use_ref(2)==0) splineRef(2)=0
if (splineRef(1)*splineRef(2)<0) then
	splineRef(1)=1
	splineRef(2)=1
end if
if (use_ref_fitted(1)==0.and.use_ref_fitted(2)==0) then
	if (splineRef_fitted(0)>0) then
		splineRef_fitted(0)=0
		call SaveCurTime()
		print '(A)', 'Warning: parameter "splineRef_fitted0" will be reset to 0, because neither reference function No. 1 nor No. 2 is used for spline fitting of the kmax-fitted DCS.'
		print *
		call AdjustStartTime()
	end if
	if (splineRef_fitted(3)>0) then
		splineRef_fitted(3)=0
		call SaveCurTime()
		print '(A)', 'Warning: parameter "splineRef_fitted3" will be reset to 0, because neither reference function No. 1 nor No. 2 is used for spline fitting of the kmax-fitted DCS.'
		print *
		call AdjustStartTime()
	end if
end if
if (use_ref_fitted(1)==0) then
	splineRef_fitted(1)=0
	if (splineSF_wt==1) splineSF_wt=0
end if
if (use_ref_fitted(2)==0) then
	splineRef_fitted(2)=0
	if (splineSF_wt==2) splineSF_wt=0
end if
call SaveCurTime()
if (fitRef_extrap>0) then
	j=3
	if (use_ref(1)==0.and.use_ref_fitted(1)==0.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		j=0
	else if (fitRef_extrap==1.and.use_ref(1)==0.and.use_ref_fitted(1)==0) then
		j=2
	else if (fitRef_extrap==2.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		j=1
	end if
	if (j<3) then
		print '(''Warning: parameter "fitRef_extrap" will be changed to '',I2,''.'')', j
		print *
		fitRef_extrap=j
	end if
end if
do i=1,2
	if (thr_range_mu(i)>180d0+1d-12.or.fitRef_mu(i)==0) cycle
	j=-3
	if (use_ref(1)==0.and.use_ref_fitted(1)==0.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		j=0
	else if (iabs(fitRef_mu(i))/=2.and.use_ref(1)==0.and.use_ref_fitted(1)==0) then
		j=2
		if (fitRef_mu(i)==4) j=-2
	else if (iabs(fitRef_mu(i))>=2.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		j=1
		if (fitRef_mu(i)==4) j=-1
	end if
	if (j>=-2) then
		print '(''Warning: parameter "fitRef_mu'',I1,''" will be changed to '',I2,''.'')', i,j
		print *
		fitRef_mu(i)=j
	end if
end do
if ((thr_range_mu(1)<=180d0+1d-12.or.thr_range_mu(2)<=180d0+1d-12).and.compRef_mu/=0.and.output_mu/=0) then
	if (use_ref(1)==0.and.use_ref_fitted(1)==0.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		print '(A)', 'Warning: parameter "compRef_mu" will be changed to 0.'
		print *
		compRef_mu=0
	else if (compRef_mu==1.and.use_ref(1)==0.and.use_ref_fitted(1)==0) then
		print '(A)', 'Warning: parameter "compRef_mu" will be changed to 2.'
		print *
		compRef_mu=2
	else if (compRef_mu==2.and.use_ref(2)==0.and.use_ref_fitted(2)==0) then
		print '(A)', 'Warning: parameter "compRef_mu" will be changed to 1.'
		print *
		compRef_mu=1
	end if
end if
if (splineRef(0)<0) splineRef(0)=1
if (splineRef_fitted(0)<0) splineRef_fitted(0)=1
if (splineRef_fitted(3)<0) splineRef_fitted(3)=1 ! Beyond this point, only splineRef[_fitted](1) and splineRef[_fitted](2) can be negative.
if (fitMode/=0) then
	if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.output_mu>=0) then
		print '(A)', 'Cubic spline fitting of the angular dependence of the original partial-wave DCS and kmax-fitted DCS will be performed. If this is not required, use splineRef=0 and splineRef_fitted=0.'
		print *
	else if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
		print '(A)', 'Cubic spline fitting of the angular dependence of the original partial-wave DCS will be performed. If this is not required, use splineRef=0.'
		print *
	else if (splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.output_mu>=0) then
		print '(A)', 'Cubic spline fitting of the angular dependence of the kmax-fitted DCS will be performed. If this is not required, use splineRef_fitted=0.'
		print *
	end if
end if
call AdjustStartTime()

if (spline_combine==1.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0) then ! do not exclude any of the "shifts" on the basis of the uncertainty of the kmax-fitted DCS
	if (splineFit_wt>0) wt_avg_DCS=1
	nAvg_DCS=1000
	fractAvg_DCS=1d0
	SDratio_DCS=1d10
end if

if (kmin_fit<1) kmin_fit=idnint(kmin_fit_ratio*kmax_tot)
kmax_tot0=kmax_tot

if (len_trim(fn_lmax3)>0.and.trim(fn_lmax3)/='.') then
	if (trim(folder_CS)=='.') then
		i=scan(prefix_fit_CS,'/\',.true.)
		if (i>0) then
			folder_CS=prefix_fit_CS(1:i)
		else
			folder_CS=''
		end if
	end if
	j=len_trim(folder_CS)
	if (j>0) then
		ch='/'
		i=scan(folder_CS,'/\',.true.)
		if (i==0) then
			n=scan(fn_lmax3,'/\')
			if (n>0) ch=fn_lmax3(n:n)
		else
			ch=folder_CS(i:i)
		end if
		if (i<j) folder_CS=folder_CS(1:j)//ch
		fn_lmax3=trim(folder_CS)//fn_lmax3
	end if
	if (lmax3/=0.or.lmax_decr3/=0) then
		print '(''Values of parameters lmax3, lmax_decr3, and Kmax12, which are specified in file "'',A,''", will override the default or user-specified values.'')', trim(fn_lmax3)
		print *
	end if
	size=0
	inquire(FILE=fn_lmax3, EXIST=exists)
	if (exists) then
		open(10,file=fn_lmax3,position='APPEND')
		size=ftell(10)
		exists=(size>0)
	end if
	if (.not.exists) then
		print '(''Error in BREMS_FIT: file "'',A,''" does not exist or is empty.'')', trim(fn_lmax3)
		print *
		stop
	end if
	rewind(10)
	lmax3=0
	lmax_decr3=0
	Kmax12=0
	nTabs=0
	nLines=1
	if (checkTabPos) call TabPositions(fn_lmax3,10,nLines,nTabs_max,nTabs,tabPos,ier,.true.)
	call ReadHeader(10,nCols_max,nCols,headers,ier)
	if (ier==1.and.nCols>nCols_max) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": the number of columns is greater than '',I3,''.'')', trim(fn_lmax3),nCols_max
		print *
		stop
	else if (ier>=0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''".'')', trim(fn_lmax3)
		print *
		stop
	else
		ier=0
	end if
	nCyc_col=0
	kmax1_col=0
	kmax2_col=0
	lmax2_col=0
	test_col=0
	j=0
	do i=1,nCols
		if (trim(headers(i))=='nCyc') then
			if (nCyc_col>0) then
				print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn_lmax3),'nCyc'
				print *
				stop
			end if
			nCyc_col=i
			if (i>j) j=i
		else if (trim(headers(i))=='kmax1') then
			if (kmax1_col>0) then
				print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn_lmax3),'kmax1'
				print *
				stop
			end if
			kmax1_col=i
			if (i>j) j=i
		else if (trim(headers(i))=='kmax2') then
			if (kmax2_col>0) then
				print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn_lmax3),'kmax2'
				print *
				stop
			end if
			kmax2_col=i
			if (i>j) j=i
		else if (trim(headers(i))=='lmax2') then
			if (lmax2_col>0) then
				print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn_lmax3),'lmax2'
				print *
				stop
			end if
			lmax2_col=i
			if (i>j) j=i
		else if (trim(headers(i))=='test') then
			if (test_col>0) then
				print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn_lmax3),'test'
				print *
				stop
			end if
			test_col=i
			if (i>j) j=i
		end if
	end do
	if (nCyc_col==0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn_lmax3),'nCyc'
		print *
		stop
	else if (kmax1_col==0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn_lmax3),'kmax1'
		print *
		stop
	else if (kmax2_col==0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn_lmax3),'kmax2'
		print *
		stop
	else if (lmax2_col==0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn_lmax3),'lmax2'
		print *
		stop
	else if (test_col==0) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn_lmax3),'test'
		print *
		stop
	end if
	if (nCyc_col<4.or.kmax1_col<4.or.kmax2_col<4.or.lmax2_col<4.or.test_col<4) then
		print '(''An error occurred in BREMS_FIT while reading the file "'',A,''": the sequence number of at least one of columns "nCyc", "kmax1", "kmax2", "lmax2", "test" is less than 4.'')', trim(fn_lmax3)
		print *
		stop
	end if
	do while(ier==0)
		nLines=nLines+1
		if (checkTabPos) call TabPositions(fn_lmax3,10,nLines,nTabs_max,nTabs,tabPos,ier,.true.)
		read(10,*,iostat=ier) Z_file,T1_file,Ep_file,(tmp(i),i=4,j)
		nCyc_file=idnint(tmp(nCyc_col))
		if (ier==0.and.dabs(Z_file-Z)<1d-12.and.dabs(T1_file-T(1))<1d-12.and.dabs(Ep_file-Ep)<1d-12.and.nCyc_file>1) then
			Kmax1_file=idnint(tmp(kmax1_col))
			Kmax2_file=idnint(tmp(kmax2_col))
			Kmax12=Kmax1_file+Kmax2_file
			lmax2=idnint(tmp(lmax2_col))
			lmax3=lmax2
			itemp=idnint(tmp(test_col))
			lmax_decr3=itemp-lmax3
		end if
	end do
	close(10)
	if (ier>0) then
		print '(''An error occurred in BREMS_FIT while reading the data from file "'',A,''".'')', trim(fn_lmax3)
		print *
		stop
	end if
	if (Kmax12==0) then
		print '(''Error in BREMS_FIT: the required data have not been found in file "'',A,''", or an error has been detected in the data.'')', trim(fn_lmax3)
		print *
		stop
	end if
	if (lmax3<0) then
		print '(''Error in BREMS_FIT while reading the data from file "'',A,''": lmax2 cannot be negative.'')', trim(fn_lmax3)
		print *
		stop
	end if
	if (Kmax12<lmax3) then
		print '(''Error in BREMS_FIT while reading the data from file "'',A,''": kmax1 + kmax2 cannot be less than lmax2.'')', trim(fn_lmax3)
		print *
		stop
	end if
	if (lmax_decr3>0) then
		print '(''Error in BREMS_FIT while reading the data from file "'',A,''": the entry in column "test" cannot be greater than lmax2.'')', trim(fn_lmax3)
		print *
		stop
	else if (lmax_decr3<-lmax3) then
		print '(''Error in BREMS_FIT while reading the data from file "'',A,''": the entry in column "test" cannot be negative.'')', trim(fn_lmax3)
		print *
		stop
	end if
	if (lmax3==0) lmax_decr3=0
	if (lmax_decr3==0) lmax3=0
end if

corr_fact_lmax=1d0
if (lmax3>0.and.lmax_decr3<0.and.Kmax12>=lmax3) corr_fact_lmax=dmax1(1d0,0.5d0*(Kmax12-lmax3)/(-lmax_decr3))

relDiff_S_int(1:npoints)=0d0
relDiff_lmax(1:npoints)=0d0
if (maxRelErr>0d0) then
	m_max=1
	if (maxRelErr2==0d0) m_max=0
	do n=0,npoints
		dcs_max(n)=0d0
		do i=1,kmax_tot
			if (dcs(i,n,0)>dcs_max(n)) dcs_max(n)=dcs(i,n,0)
		end do
	end do
	allocate(dcs_diff(1:kmax_tot))
	do m=m_max,0,-1
		if (m==0) then
			max_rel_err=maxRelErr
		else
			max_rel_err=maxRelErr2
		end if
		kmax_tot1=kmax_tot
		do n=0,npoints
			do i=1,kmax_tot
				dcs_diff(i)=dabs(dcs(i,n,0)-dcs(i,n,m+1))
			end do
			do while(.true.)
				if (m==0) then
					do i=1,kmax_tot
						if (dcs_diff(i)/dcs_max(n)>max_rel_err) exit
					end do
					i=i-1
				else
					do i=kmax_tot,1,-1
						if (dcs_diff(i)/dcs_max(n)<=max_rel_err) exit
					end do
				end if
				if (i==0) then
					if (m==0) then
						print '(A)', 'Warning: kmax was reduced on the basis of the limit on the maximum relative error of the CS and the DCS caused by the uncertainties of the S integrals (increase maxRelErr or set it to zero to prevent this).'
					else
						print '(A)', 'Warning: kmax was reduced on the basis of the limit on the maximum relative error of the CS and the DCS caused by truncation of the sums with respect to l (increase maxRelErr2 or set it to zero to prevent this).'
					end if
					print '(A)', 'Error in BREMS_FIT: kmax is zero.'
					print *
					stop
				else if (i==kmax_tot) then
					exit
				end if
				kmax_tot=i
			end do
		end do
		if (kmax_tot<kmax_tot1) then
			call SaveCurTime()
			if (m==0) then
				print '(A)', 'Warning: kmax was reduced on the basis of the limit on the maximum relative error of the CS and the DCS caused by the uncertainties of the S integrals (increase maxRelErr or set it to zero to prevent this).'
			else
				print '(A)', 'Warning: kmax was reduced on the basis of the limit on the maximum relative error of the CS and the DCS caused by truncation of the sums with respect to l (increase maxRelErr2 or set it to zero to prevent this).'
			end if
			print *
			call AdjustStartTime()
		end if
	end do
	deallocate(dcs_diff)
	do n=1,npoints
		relDiff_S_int(n)=dcs(kmax_tot,n,1)/dcs(kmax_tot,n,0)-1d0
	end do
	if (maxRelErr2/=0d0) then
		do n=1,npoints
			relDiff_lmax(n)=(dcs(kmax_tot,n,2)/dcs(kmax_tot,n,0)-1d0)*corr_fact_lmax
		end do
	end if
end if

if (kmax_spline<=0) then
	kmax_spline=kmax_tot
else if (kmax_spline>kmax_tot) then
	print '(A)', 'Error in BREMS_FIT: kmax_spline cannot be greater than the final value of kmax_fit.'
	print *
	stop
end if

call SaveCurTime()
print *, 'kmax =', kmax_tot, ',   CS =', dcs(kmax_tot,0,0)
print *
call AdjustStartTime()

if (kmax_tot<kmax_tot0.and.kmax_tot<kmin_fit) then
	print '(A)', 'Error in BREMS_FIT: kmax is too small.'
	print *
	stop
end if

if (kmax_tot<7) then
	print '(A)', 'Error in BREMS_FIT: fitting cannot be performed, because the value of kmax is too small.'
	print *
	stop
end if

if (Nfit_CS>kmax_tot) then
	print '(A)', 'Error in BREMS_FIT: Nfit_CS is greater than kmax.'
	print *
	stop
end if
if (fitMode/=0.and.Nfit_DCS>kmax_tot) then
	print '(A)', 'Error in BREMS_FIT: Nfit_DCS is greater than kmax.'
	print *
	stop
end if

if (avg_period_min_CS>kmax_tot/4) then
	print '(A)', 'Error in BREMS_FIT: avg_period_min_CS is too large.'
	print *
	stop
else if (-avg_period_min_CS>kmax_tot/4) then
	print '(A)', 'Error in BREMS_FIT: the averaging period specified in the CS data file is too large.'
	print *
	stop
end if
if (avg_period_min_DCS>kmax_tot/4) then
	print '(A)', 'Error in BREMS_FIT: avg_period_min_DCS is too large.'
	print *
	stop
else if (-avg_period_min_DCS>kmax_tot/4) then
	print '(A)', 'Error in BREMS_FIT: the averaging period specified in the DCS data file is too large.'
	print *
	stop
end if

allocate(rmsResidual(0:npoints))
allocate(dataType(0:npoints))
allocate(avg_p(0:npoints))
allocate(isig(0:npoints))
allocate(extrap0(0:npoints))
allocate(kStart(0:npoints))
allocate(kEnd(0:npoints))
allocate(ca(0:npoints))
allocate(ca_err(0:npoints))
allocate(ma(0:npoints))
allocate(c(0:npoints,-1:26))
allocate(aa(0:npoints))
allocate(ba(0:npoints))
allocate(da(0:npoints))
allocate(ha(0:npoints))
allocate(dcs_fitted_last(0:npoints))
allocate(dcs_fitted(0:npoints),DCS_relCorr(0:npoints),DCS_fitted_SD(0:npoints),DCS_fitted_SD_total(0:npoints),shapeFn_fitted_SD(0:npoints),shapeFn_fitted_SD_total(0:npoints))
allocate(dcs0(0:npoints),shapeFn0(0:npoints))
allocate(dcs_SD_mu(npoints))
allocate(shapeFn_fitted(0:npoints))
allocate(shapeFn_SD_mu(npoints))
allocate(dcs_fitted_test(0:npoints))
allocate(shapeFn_fitted_test(0:npoints))
allocate(dcs0_MA(0:max0(1,npoints)))
allocate(shapeFn0_MA(0:npoints))
allocate(dcs0_extrap(0:npoints))
allocate(shapeFn0_extrap(0:npoints))
allocate(SF_relCorr(0:npoints))
allocate(SF_ref_relDiff(2,0:npoints),SF_scaledAbsCorr(0:npoints),SFscaledAbsCorrExt(0:npoints),SF_scaledAbsSD(0:npoints),SF_scAbsSD_tot(0:npoints),DCS_scaledAbsCorr(0:npoints),DCSscaledAbsCorExt(0:npoints),DCS_scaledAbsSD(0:npoints),DCS_scAbsSD_tot(0:npoints))

allocate(dcs_fitted_alt(0:npoints,2))
allocate(shapeFn_fitted_alt(0:npoints,2))
dcs_fitted_alt(0:npoints,1:2)=-1d0
shapeFn_fitted_alt(0:npoints,1:2)=-1d0
avg_period_min_DCS_bak=avg_period_min_DCS
avg_period_max_DCS_bak=avg_period_max_DCS
mode_mu_bak=mode_mu
mu0_bak=mu0
MA_period_theta_mu_bak=MA_period_theta_mu
start_angle_mu_bak=start_angle_mu
end_angle_mu_bak=end_angle_mu
fitRef_mu_bak(1:2)=fitRef_mu(1:2)
fitEnd_mu_bak=fitEnd_mu
fitRange_CS_bak=fitRange_CS
fitRange_DCS_bak=fitRange_DCS
splineRef_bak(0:2)=splineRef(0:2)
splineRef_fitted_bak(0:3)=splineRef_fitted(0:3)
fit_SF_DCS_bak=fit_SF_DCS
spline_theta_max_fitted_specified_bak=spline_theta_max_fitted_specified
spline_theta_max_fitted_bak(1:2)=spline_theta_max_fitted(1:2)
spline_theta_min_fitted_bak(1:2)=spline_theta_min_fitted(1:2)
n_spline_theta_min_fitted_bak=n_spline_theta_min_fitted
n_spline_theta_max_fitted_bak=n_spline_theta_max_fitted
spline_theta_rangeMin_bak=spline_theta_rangeMin
spline_theta_rangeMax_bak=spline_theta_rangeMax
thrCorr_extrap_bak(1:2)=thrCorr_extrap(1:2)
if ((.not.fit_test).or.output_mu<0.or.maxRelErr<=0d0) then
	test=0
else if (maxRelErr2<=0d0) then
	test=1
else
	test=2
end if

1 continue

if (fit_test.and.output_mu>=0.and.maxRelErr>0d0) then
	call SaveCurTime()
	if (update_files) then
		if (test==2) then
			print *
			print '(A)', 'Processing the data in files "_CS_..._test2" and "DCS_..._test2":'
			print *
		else if (test==1) then
			print *
			print '(A)', 'Processing the data in files "_CS_..._test" and "DCS_..._test":'
			print *
		else
			print *
			print '(A)', 'Processing the data in the main "_CS_..." and "DCS_..." files:'
			print *
		end if
	else if (test==2) then
		print *
		print '(A)', 'Processing the data in files "_CS_..._test2" and "DCS_..._test2" of the alternative dataset:'
		print *
	else if (test==1) then
		print *
		print '(A)', 'Processing the data in files "_CS_..._test" and "DCS_..._test" of the alternative dataset:'
		print *
	else
		print *
		print '(A)', 'Processing the data in the main "_CS_..." and "DCS_..." files of the alternative dataset:'
		print *
	end if
	call AdjustStartTime()
end if

dcs0_MA(1)=-1d0
dcs_MA(1:kmax_tot,0:npoints)=-1d0
dcs_extrap(1:kmax_tot,0:npoints)=dcs(1:kmax_tot,0:npoints,test)

retry=(.not.prev_failure).and.retry_CS_mode

call Fit(Z,T,Ep,sz,dcs_MA(1:kmax_tot,0:npoints),dcs_smoothed(1:kmax_tot,0:npoints),dcs_extrap(1:kmax_tot,0:npoints),ref(0:npoints,0:6),spline_maxRelErr,spline_tolRelSD,theta,d_theta,npoints,np,fitMode,skip_CS,relCorr_spl_theta_CS_mode_thr,&
	thrCorr_extrap,maxPosCorr_extrap,minRatio_extrap,start_extrap,minPoints_extrap,nFit_extrap,thrAngle_extrap,degree_extrap_min,degree_extrap_max,fitRef_extrap,maxChange_extrap,maxDiff_mu_extrap,tip_thr,n_tol_test,tol_test,nErrMax,firstStage,Npasses_CS,Npasses_DCS,&
	fit_SF_DCS,kmax_tot,kmax_tot,tol,rtol,tol_range_max,tol_range_max2,range_ratio_max,tol_range,rmsResidual,dataType,kStart,kEnd,avg_p,isig,m_pol_spl,extrap0,nSplInt0,spline_theta0,splIntRatio0,splineIntWidth_min0,splineIntWidth_max0,splineArg0,splineRef0,splineLog0,dcs_kmax_smoothed,ma,&
	c,aa,ba,ca,da,ha,ca_err,dcs_fitted_last,dcs_fitted,dcs_fitted_plus,DCS_relCorr_plus,thr_corr_plus,n_offset,dcs_fitted_alt,corr_fact_lmax,dcs_fitted_SD,&
	shapeFn_fitted,shapeFn_fitted_alt,shapeFn_fitted_SD,nTries_mu,dcs_SD_mu,shapeFn_SD_mu,relDiff_S_int,relDiff_lmax,dcs_fitted_SD_total,shapeFn_fitted_SD_total,&
	splineFit_wt,kmax_spline,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineExt,relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,splineInt_min,splineInt_max,&
	nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,spline_combine,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,splineExt_fitted,&
	spline_theta_max_thr,relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted,splineArg_fitted,spline_log_fitted,&
	splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,CS_ref_spline,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,&
	thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr,wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,wt_Nfit_CS,wt_Nfit_DCS,theorSD_CS,theorSD_DCS,err_corr_ratio,&
	mode_mu,thrCorr_mu,maxCorr_mu,minWidth_mu,minPoints_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu,start_angle_mu,end_angle_mu,thr_range_mu,tol_mu,&
	fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,n_fitEndOffset_mu,fitStartOffset_mu,fitEnd_mu,&
	MA_period_theta_mu,theta_mu,polyn_thr_mu,maxDeg_mu,minDeg_mu,OF_type_mu,DCS_fit_mu,fitRef_mu,fitLog_mu,tol_corr_mu,fitRef_mu_opt,fitLog_mu_opt,fitDegree_mu_min,fitDegree_mu_max,fitDegree_mu,polyn_mode_mu,compRef_mu,output_mu,mu0,mu_ref_max,verbosity_mu,&
	spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified,simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_thr_CS,simple_exp_thr_DCS,d_exp_CS,d_exp_DCS,d_polyn_CS,d_polyn_DCS,d_init_CS,d_init_DCS,&
	polyn_thr_CS,polyn_thr_DCS,maxDeg_CS,maxDeg_DCS,minDeg_CS,minDeg_DCS,polyn_relErr_tol,vary_h_CS,vary_h_DCS,Nfit_CS,Nfit_DCS,fitRange_CS,fitRange_DCS,fitRange2_CS,fitRange2_DCS,fitRange_CS1(1),fitRange_DCS1(1),&
	tol_corr_CS,tol_corr_DCS,tol_Nfit,output_interm0,output_interm1,fileName_suffix,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period_max_ratio,&
	shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_ratio,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,&
	shiftSelection_CS,shiftSelection_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS,fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS,shift_k_max_CS1,shift_k_max_DCS1,nObs_DCS,&
	theta_range_limit2,spline_theta2,nSplInt2,splIntRatio2,splineIntWidth_min2,splineIntWidth_max2,splineArg2,splineRef2,splineLog2,coef,max_min_ratio_thr,default_spline_rangeMinMax,spline_theta_rangeMin,spline_theta_rangeMax,relErr_tol_spl,&
	relCorrRangeMax,n_relCorrRangeMax,tol_0wt,smallAngleFraction,smallAngleFraction_final,smallAngleFractEndpoint,DCS_integral,nErrTot,nErrMax_final,verbosity,ier,.true.,test==0,&
	MA_file,suffix_MA,extrap_files,suffix_spline,suffix_extrap,prefix3,prefix3_,suffix3a,fileName_DCS0,fileName_shapeFn0,fileName_DCS_mu,i_data,retry,failure)

2 continue

if (test>0.or.failure) then
	avg_period_min_DCS=avg_period_min_DCS_bak
	avg_period_max_DCS=avg_period_max_DCS_bak
	mode_mu=mode_mu_bak
	mu0=mu0_bak
	MA_period_theta_mu=MA_period_theta_mu_bak
	start_angle_mu=start_angle_mu_bak
	end_angle_mu=end_angle_mu_bak
	fitRef_mu(1:2)=fitRef_mu_bak(1:2)
	fitEnd_mu=fitEnd_mu_bak
	fitRange_CS=fitRange_CS_bak
	fitRange_DCS=fitRange_DCS_bak
	splineRef(0:2)=splineRef_bak(0:2)
	splineRef_fitted(0:3)=splineRef_fitted_bak(0:3)
	fit_SF_DCS=fit_SF_DCS_bak
	spline_theta_max_fitted_specified=spline_theta_max_fitted_specified_bak
	spline_theta_max_fitted(1:2)=spline_theta_max_fitted_bak(1:2)
	spline_theta_min_fitted(1:2)=spline_theta_min_fitted_bak(1:2)
	n_spline_theta_min_fitted=n_spline_theta_min_fitted_bak
	n_spline_theta_max_fitted=n_spline_theta_max_fitted_bak
	spline_theta_rangeMin=spline_theta_rangeMin_bak
	spline_theta_rangeMax=spline_theta_rangeMax_bak
	thrCorr_extrap(1:2)=thrCorr_extrap_bak(1:2)
	if (failure) return
	dcs_fitted_alt(0:npoints,test)=dcs_fitted(0:npoints)
	shapeFn_fitted_alt(0:npoints,test)=shapeFn_fitted(0:npoints)
	test=test-1
	goto 1
end if

do n=1,npoints
	if (dcs_fitted_alt(n,1)>0d0) then
		if (relDiff_S_int(n)/=0d0) then
			relDiff_S_int(n)=dsqrt(relDiff_S_int(n)**2+(dcs_fitted_alt(n,1)/dcs_fitted(n)-1d0)**2)
		else
			relDiff_S_int(n)=dcs_fitted_alt(n,1)/dcs_fitted(n)-1d0
		end if
	end if
	if (dcs_fitted_alt(n,2)>0d0) then
		if (relDiff_lmax(n)/=0d0) then
			relDiff_lmax(n)=dsqrt(relDiff_lmax(n)**2+corr_fact_lmax**2*(dcs_fitted_alt(n,2)/dcs_fitted(n)-1d0)**2)
		else
			relDiff_lmax(n)=corr_fact_lmax*(dcs_fitted_alt(n,2)/dcs_fitted(n)-1d0)
		end if
	end if
end do
dcs_fitted_alt(0:npoints,1:2)=-1d0
shapeFn_fitted_alt(0:npoints,1:2)=-1d0

dcs0_MA(0:npoints)=dcs_MA(kmax_tot,0:npoints)
shapeFn0_MA(0:npoints)=dcs0_MA(0:npoints)/dcs0_MA(0)
if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
	dcs0(0:npoints)=dcs_kmax_smoothed(0:npoints,2)
	shapeFn0(0:npoints)=dcs_kmax_smoothed(0:npoints,1)
	dcs0_extrap(0:npoints)=dcs0(0:npoints)
	shapeFn0_extrap(0:npoints)=shapeFn0(0:npoints)
else
	dcs0(0:npoints)=dcs0_MA(0:npoints)
	shapeFn0(0:npoints)=shapeFn0_MA(0:npoints)
	dcs0_extrap(0:npoints)=dcs_extrap(kmax_tot,0:npoints)
	shapeFn0_extrap(0:npoints)=dcs0_extrap(0:npoints)/dcs0_extrap(0)
end if

if (fitMode/=0) then
	DCS_relCorr(1:npoints)=dcs_fitted(1:npoints)/dcs0(1:npoints)-1d0
	SF_relCorr(1:npoints)=shapeFn_fitted(1:npoints)/shapeFn0(1:npoints)-1d0
end if

if (i_data==2) then
	npoints_plus=npoints
	DCS_integral_plus=DCS_integral
	if (npoints>0) then
		allocate(dcs_fitted_plus(0:npoints),DCS_relCorr_plus(0:npoints),DCS_fitted_SD_plus(0:npoints),DCS_fitted_SD_total_plus(0:npoints),shapeFn_fitted_SD_plus(0:npoints),shapeFn_fitted_SD_total_plus(0:npoints))
		allocate(dcs0_plus(0:npoints),shapeFn0_plus(0:npoints))
		dcs_fitted_plus=dcs_fitted
		DCS_relCorr_plus=DCS_relCorr
		DCS_fitted_SD_plus=DCS_fitted_SD
		DCS_fitted_SD_total_plus=DCS_fitted_SD_total
		shapeFn_fitted_SD_plus=shapeFn_fitted_SD
		shapeFn_fitted_SD_total_plus=shapeFn_fitted_SD_total
		dcs0_plus=dcs0
		shapeFn0_plus=shapeFn0
	end if
end if

if (.not.prev_failure) then
	if (dcs_fitted(0)/dcs0(0)-1d0>=relCorr_CS_mode_thr) then
		call SaveCurTime()
		print '(A)', 'Error: the relative correction of the CS due to kmax-fitting is too large.'
		failure=.true.
	else if (CS_ref_spline_bak==0d0.and.dabs(dcs_fitted_SD(0)/dcs_fitted(0))>=relSD_CS_mode_thr(1).or.&
			 CS_ref_spline_bak/=0d0.and.dabs(dcs_fitted_SD(0)/dcs_fitted(0))>=relSD_CS_mode_thr(2)) then
		call SaveCurTime()
		print '(A)', 'Error: the relative standard error of the final kmax-fitted CS is too large.'
		failure=.true.
	else if (CS_ref_spline_bak/=0d0.and.dabs(dcs_fitted(0)/CS_ref_spline_bak-1d0)>=relDiff_CS_mode_thr) then
		call SaveCurTime()
		print '(A)', 'Error: the relative deviation of the final kmax-fitted CS from the reference value is too large.'
		failure=.true.
	end if
	if (failure) then
		if (retry_CS_mode) then
			print '(A)', 'An alternative CS-fitting mode will be applied.'
			print *
			call AdjustStartTime()
			goto 2
		end if
		print *
		stop
	end if
end if

dcs_ref_maxRelDiff(1:2)=0d0
shapeFn_ref_maxRelDiff(1:2)=0d0
if (fitMode/=0) then
	allocate(buffer_DCS_parms(0:npoints+2),buffer_DCS_fitted(0:npoints+2),buffer_shapeFn_fitted(0:npoints+2))
	n_smallDiff=0
	if (i_data==1.and.npoints_plus>0) then
		n_join(1)=npoints+1
		n_join(2)=0
		n_int=0
		do n=npoints,n_offset+1,-1
			relDiff=dcs_fitted_plus(n-n_offset)/dcs_fitted(n)-1d0
			ex=(dabs(DCS_relCorr_plus(n-n_offset))>=thr_corrRatio_plus*dabs(DCS_relCorr(n)).and.dabs(DCS_relCorr_plus(n-n_offset))>=1d-2.and.dabs(DCS_relCorr(n))>=1d-2)
			if ((.not.ex).and.dabs(DCS_relCorr(n))<thr_corr_plus(1).and.dabs(DCS_relCorr_plus(n-n_offset))<thr_corr_plus(2).and.dabs(relDiff)<thr_diff_plus.and.dcs_fitted_SD_total_plus(n-n_offset)/dcs_fitted_plus(n-n_offset)<thr_relSD_plus) then
				n_join_test(1)=n
				if (n_smallDiff==0) then
					n_int=n_int+1
					n_join_test(2)=n
					rms_relDiff_test=relDiff**2
					max_relDiff_test=relDiff
                    dcsMin=dcs_fitted(n)
                    dcsMax=dcs_fitted(n)
				else
					rms_relDiff_test=rms_relDiff_test+relDiff**2
					if (dabs(relDiff)>dabs(max_relDiff_test)) max_relDiff_test=relDiff
					if (dcs_fitted(n)>dcsMax) then
						dcsMax=dcs_fitted(n)
					else if (dcs_fitted(n)<dcsMin) then
						dcsMin=dcs_fitted(n)
					end if
				end if
				n_smallDiff=n_smallDiff+1
            end if
			if ((n_join_test(1)/=n.or.n==n_offset+1).and.n_smallDiff>0) then
				if (theta_deg(n_join_test(2))-theta_deg(n_join_test(1))>=theta_width_min_plus-1d-12) then
					max_scaledDiff_test=max_relDiff_test/(dcsMax/dcsMin)
					if (theta_deg(n_join_test(2))-theta_deg(n_join_test(1))>theta_width_max_plus+1d-12) then
						! Among all subintervals with width equal to or slightly greater than theta_width_max_plus,
						! select the one with the smallest value of the maximum relative difference between the two DCS:
						do i=n_join_test(1),n_join_test(2)
							do j=i,n_join_test(2)
								if (theta_deg(j)-theta_deg(i)>=theta_width_max_plus-1d-12) exit
							end do
							if (j>n_join_test(2)) exit
							rms_relDiff_cur=0d0
							max_relDiff_cur=0d0
							do m=i,j
								relDiff=dcs_fitted_plus(m-n_offset)/dcs_fitted(m)-1d0
								if (dabs(relDiff)>=dabs(max_relDiff_cur)) max_relDiff_cur=relDiff
								rms_relDiff_cur=rms_relDiff_cur+relDiff**2
								if (m==i) then
									dcsMin=dcs_fitted(m)
									dcsMax=dcs_fitted(m)
								else if (dcs_fitted(m)>dcsMax) then
									dcsMax=dcs_fitted(m)
								else if (dcs_fitted(m)<dcsMin) then
									dcsMin=dcs_fitted(m)
								end if
							end do
							max_scaledDiff_cur=max_relDiff_cur/(dcsMax/dcsMin)
							if (dabs(max_scaledDiff_cur)<dabs(max_scaledDiff_test).or.i==n_join_test(1)) then
								n_join_opt(1)=i
								n_join_opt(2)=j
								max_relDiff_test=max_relDiff_cur
								rms_relDiff_test=rms_relDiff_cur
								max_scaledDiff_test=max_scaledDiff_cur
							end if
						end do
						n_join_test(1:2)=n_join_opt(1:2)
					end if
					if (n_int==1.or.dabs(max_scaledDiff_test)<=dabs(max_scaledDiff)) then
						n_join(1:2)=n_join_test(1:2)
						rms_relDiff=rms_relDiff_test
						max_relDiff=max_relDiff_test
						max_scaledDiff=max_scaledDiff_test
					end if
				else
					n_int=n_int-1
				end if
				n_smallDiff=0
			end if
			if (ex) exit
		end do
		if (n_join(1)<=npoints) then
			n_smallDiff=n_join(2)-n_join(1)+1 ! > 0
			! In the transition region (from theta_deg(n_join(1)) to theta_deg(n_join(2)-1)), the original DCS is replaced by a weighted average of the original and alternative DCS,
			! whereas the uncertainty of the DCS is obtained by adding up the weighted uncertainties of the original and alternative DCS in quadrature.
			rms_relDiff=dsqrt(rms_relDiff/(n_join(2)-n_join(1)+1))
			do n=n_join(1),n_join(2)-1
				coef_plus=(theta_deg(n)-theta_deg(n_join(1)-1))/(theta_deg(n_join(2))-theta_deg(n_join(1)-1))
				coef0=1d0-coef_plus
				dcs2=dcs_fitted(n)
				dcs_fitted(n)=coef0*dcs_fitted(n)+coef_plus*dcs_fitted_plus(n-n_offset)
				dcs2=dabs(coef0*(dcs_fitted(n)-dcs2))+dabs(coef_plus*(dcs_fitted(n)-dcs_fitted_plus(n-n_offset)))
				dcs_fitted_SD(n)=dsqrt(coef0**2*dcs_fitted_SD(n)**2+coef_plus**2*dcs_fitted_SD_plus(n-n_offset)**2)+dcs2
				dcs_fitted_SD_total(n)=dsqrt(coef0**2*dcs_fitted_SD_total(n)**2+coef_plus**2*dcs_fitted_SD_total_plus(n-n_offset)**2)+dcs2
				DCS_relCorr(n)=dcs_fitted(n)/dcs0(n)-1d0
				shapeFn_fitted(n)=dcs_fitted(n)/DCS_integral
				shapeFn_fitted_SD(n)=dcs_fitted_SD(n)/DCS_integral
				shapeFn_fitted_SD_total(n)=dcs_fitted_SD_total(n)/DCS_integral
				SF_relCorr(n)=shapeFn_fitted(n)/shapeFn0(n)-1d0
				if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) SF_ref_relDiff(1,n)=shapeFn_fitted(n)/ref(n,1)-1d0
				if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) SF_ref_relDiff(2,n)=shapeFn_fitted(n)/ref(n,3)-1d0
			end do
			do n=n_join(2),npoints
				dcs_fitted(n)=dcs_fitted_plus(n-n_offset)
				dcs_fitted_SD(n)=dcs_fitted_SD_plus(n-n_offset)
				dcs_fitted_SD_total(n)=dcs_fitted_SD_total_plus(n-n_offset)
				dcs0(n)=dcs0_plus(n-n_offset)
				dcs0_extrap(n)=dcs0(n)
				DCS_relCorr(n)=DCS_relCorr_plus(n-n_offset)
				shapeFn_fitted(n)=dcs_fitted_plus(n-n_offset)/DCS_integral
				shapeFn_fitted_SD(n)=shapeFn_fitted_SD_plus(n-n_offset)*(DCS_integral_plus/DCS_integral)
				shapeFn_fitted_SD_total(n)=shapeFn_fitted_SD_total_plus(n-n_offset)*(DCS_integral_plus/DCS_integral)
				shapeFn0(n)=shapeFn0_plus(n-n_offset)*(dcs0_plus(0)/dcs0(0))
				shapeFn0_extrap(n)=shapeFn0(n)
				SF_relCorr(n)=shapeFn_fitted(n)/shapeFn0(n)-1d0
				if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) SF_ref_relDiff(1,n)=shapeFn_fitted(n)/ref(n,1)-1d0
				if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) SF_ref_relDiff(2,n)=shapeFn_fitted(n)/ref(n,3)-1d0
			end do
			fmt='1pE25.17'
			write(header,'(A25)') 'ShapeFn_MA[kmax]'
			call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,shapeFn0(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			write(header,'(A25)') 'ShapeFn_extrap[kmax]'
			call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,shapeFn0(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			write(header,'(A25)') 'ShapeFn_fitted'
			call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,shapeFn_fitted(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			fmt='1pE18.10'
			write(header,'(A18)') 'SF_relCorr'
			call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_relCorr(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) then
				write(header,'(A18)') 'SF_ref1_relDiff'
				call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_ref_relDiff(1,n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			end if
			if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) then
				write(header,'(A18)') 'SF_ref2_relDiff'
				call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_ref_relDiff(2,n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
			end if
		else if (n==npoints.and.dabs(DCS_relCorr(npoints))<thr_corr_plus(1).and.dabs(DCS_relCorr_plus(npoints-n_offset))<thr_corr_plus(2).and.dabs(relDiff)<thr_diff_plus.and.dcs_fitted_SD_total_plus(npoints-n_offset)/dcs_fitted_plus(npoints-n_offset)<thr_relSD_plus) then ! ex=.true.
			! In this case, the difference of the two DCS is sufficiently small to eliminate the need for the alternative DCS.
			n_smallDiff=-1
		else
			n_smallDiff=0
		end if
	end if
	dcs0_maxScaled=MaxScaled(theta,dcs0,npoints)
	shapeFn0_maxScaled=MaxScaled(theta,shapeFn0,npoints)
	dcs0_maxScaled_extrap=MaxScaled(theta,dcs0_extrap,npoints)
	shapeFn0_maxScaled_extrap=MaxScaled(theta,shapeFn0_extrap,npoints)
	dcs_fitted_maxScaled=MaxScaled(theta,dcs_fitted,npoints)
	shapeFn_fitted_maxScaled=MaxScaled(theta,shapeFn_fitted,npoints)
	call MaxErr(theta,dcs_fitted,dcs_fitted_SD_total,npoints,dcs_maxRelSD,dcs_maxScaledAbsSD)
	dcs_maxScaledAbsSD=dcs_maxScaledAbsSD/dcs_fitted_maxScaled
	call MaxErr(theta,shapeFn_fitted,shapeFn_fitted_SD_total,npoints,shapeFn_maxRelSD,shapeFn_maxScaledAbsSD)
	shapeFn_maxScaledAbsSD=shapeFn_maxScaledAbsSD/shapeFn_fitted_maxScaled
	call MaxDiff(theta,dcs_fitted,dcs0,npoints,dcs_maxRelCorr,dcs_maxScaledAbsCorr)
	dcs_maxScaledAbsCorr=dcs_maxScaledAbsCorr/dcs0_maxScaled
	call MaxDiff(theta,shapeFn_fitted,shapeFn0,npoints,shapeFn_maxRelCorr,shapeFn_maxScaledAbsCorr)
	shapeFn_maxScaledAbsCorr=shapeFn_maxScaledAbsCorr/shapeFn0_maxScaled
	call MaxDiff(theta,dcs_fitted,dcs0_extrap,npoints,dcs_maxRelCorr_extrap,dcs_maxScaledAbsCorr_extrap)
	dcs_maxScaledAbsCorr_extrap=dcs_maxScaledAbsCorr_extrap/dcs0_maxScaled_extrap
	call MaxDiff(theta,shapeFn_fitted,shapeFn0_extrap,npoints,shapeFn_maxRelCorr_extrap,shapeFn_maxScaledAbsCorr_extrap)
	shapeFn_maxScaledAbsCorr_extrap=shapeFn_maxScaledAbsCorr_extrap/shapeFn0_maxScaled_extrap
	if (n_smallDiff>0) then
		do n=n_join(2),npoints
			fsin=dsin(theta(n))
			SF_scaledAbsCorr(n)=fsin*(shapeFn_fitted(n)-shapeFn0(n))/shapeFn0_maxScaled
			DCS_scaledAbsCorr(n)=fsin*(dcs_fitted(n)-dcs0(n))/dcs0_maxScaled
			SFscaledAbsCorrExt(n)=fsin*(shapeFn_fitted(n)-shapeFn0_extrap(n))/shapeFn0_maxScaled_extrap
			DCSscaledAbsCorExt(n)=fsin*(dcs_fitted(n)-dcs0_extrap(n))/dcs0_maxScaled_extrap
			SF_scaledAbsSD(n)=fsin*shapeFn_fitted_SD(n)/shapeFn_fitted_maxScaled
			DCS_scaledAbsSD(n)=fsin*dcs_fitted_SD(n)/dcs_fitted_maxScaled
			SF_scAbsSD_tot(n)=fsin*shapeFn_fitted_SD_total(n)/shapeFn_fitted_maxScaled
			DCS_scAbsSD_tot(n)=fsin*dcs_fitted_SD_total(n)/dcs_fitted_maxScaled
		end do
		fmt='1pE18.10'
		write(header,'(A18)') 'SF_scaledAbsCorr'
		call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_scaledAbsCorr(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A18)') 'DCS_scaledAbsCorr'
		call Write_buffer2(buffer_DCS_fitted_plus,npoints_plus,header,fmt,DCS_scaledAbsCorr(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A18)') 'SFscaledAbsCorrExt'
		call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SFscaledAbsCorrExt(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A18)') 'DCSscaledAbsCorExt'
		call Write_buffer2(buffer_DCS_fitted_plus,npoints_plus,header,fmt,DCSscaledAbsCorExt(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		fmt='1pE16.8'
		write(header,'(A16)') 'SF_scaledAbsSD'
		call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_scaledAbsSD(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A16)') 'DCS_scaledAbsSD'
		call Write_buffer2(buffer_DCS_fitted_plus,npoints_plus,header,fmt,DCS_scaledAbsSD(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A16)') 'SF_scAbsSD_tot'
		call Write_buffer2(buffer_shapeFn_fitted_plus,npoints_plus,header,fmt,SF_scAbsSD_tot(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
		write(header,'(A16)') 'DCS_scAbsSD_tot'
		call Write_buffer2(buffer_DCS_fitted_plus,npoints_plus,header,fmt,DCS_scAbsSD_tot(n_join(2):npoints),n_join(2)-n_offset,npoints_plus)
	end if
	do j=1,2
		if (use_ref(j)/=0.or.use_ref_fitted(j)/=0) then
			call MaxDiff(theta,dcs_fitted,ref(0:npoints,2*j),npoints,dcs_ref_maxRelDiff(j),ref_dcs_maxScaledAbsDiff(j))
			call MaxDiff(theta,shapeFn_fitted,ref(0:npoints,2*j-1),npoints,shapeFn_ref_maxRelDiff(j),ref_shapeFn_maxScaledAbsDiff(j))
		end if
	end do
else
	dcs_fitted_maxScaled=0d0
	shapeFn_fitted_maxScaled=0d0
	dcs_maxRelSD=0d0
	dcs_maxScaledAbsSD=0d0
	shapeFn_maxRelSD=0d0
	shapeFn_maxScaledAbsSD=0d0
	dcs_maxRelCorr=0d0
	dcs_maxScaledAbsCorr=0d0
	shapeFn_maxRelCorr=0d0
	shapeFn_maxScaledAbsCorr=0d0
	dcs_maxRelCorr_extrap=0d0
	dcs_maxScaledAbsCorr_extrap=0d0
	shapeFn_maxRelCorr_extrap=0d0
	shapeFn_maxScaledAbsCorr_extrap=0d0
end if

shapeFn_ref_rms_relDiff(1:2)=0d0
dcs_ref_rms_relDiff(1:2)=0d0
if (fitMode/=0) then
	do j=1,2
		if (use_ref(j)==0.and.use_ref_fitted(j)==0) cycle
		do n=1,npoints
			shapeFn_ref_rms_relDiff(j)=shapeFn_ref_rms_relDiff(j)+(shapeFn_fitted(n)/ref(n,2*j-1)-1d0)**2
			dcs_ref_rms_relDiff(j)=dcs_ref_rms_relDiff(j)+(dcs_fitted(n)/ref(n,2*j)-1d0)**2
		end do
		shapeFn_ref_rms_relDiff(j)=dsqrt(shapeFn_ref_rms_relDiff(j)/npoints)
		dcs_ref_rms_relDiff(j)=dsqrt(dcs_ref_rms_relDiff(j)/npoints)
	end do
	if (additionalFiles_fit) then
		write(buffer_DCS_parms(0),'(A22,  A1,A6,4(A1,A4),  A1,A25,A1,A15,  A1,A4, A1,A6,  14(A1,A25))') 'theta', tab,'kStart', tab,'kEnd', tab,'Nfit', tab,'nAvg', tab,'data',&
			tab,'rmsResidual', tab,'c_relErr', tab,'sign', tab,'degree', tab,'c', tab,'a(c1)', tab,'b', tab,'d', tab,'h', tab,'c2', tab,'c3', tab,'c4', tab,'c5', tab,'c6', tab,'c7', tab,'c8', tab,'c9', tab,'c10'
	end if
	write(buffer_shapeFn_fitted(0),'(A22,A1,6(A25,A1),A4,   8(A1,A18),   2(A1,A4,2(A1,A16)))')&
		'theta', tab,'ShapeFn_MA[kmax]', tab,'ShapeFn_extrap[kmax]', tab,'ShapeFn_fitted', tab,'ShapeFn_ref1', tab,'ShapeFn_ref2', tab,'sin(theta)*ShapeFn_fitted', tab,'data',&
		tab,'SF_relCorr', tab,'SF_scaledAbsCorr', tab,'SF_relCorr_extrap', tab,'SFscaledAbsCorrExt', tab,'SF_ref1_relDiff', tab,'SF_ref2_relDiff', tab,'relDiff_S_int', tab,'relDiff_lmax',&
		tab,'nObs',	tab,'SF_relSD', tab,'SF_scaledAbsSD', tab,'n_mu', tab,'SF_relSD_tot', tab,'SF_scAbsSD_tot'
	write(buffer_DCS_fitted(0),'(A22,A1,6(A25,A1),A4,   8(A1,A18),   2(A1,A4,2(A1,A16)))')&
		'theta', tab,'DCS_smoothed[kmax]', tab,'DCS_extrap[kmax]', tab,'DCS_fitted', tab,'DCS_ref1', tab,'DCS_ref2', tab,'sin(theta)*DCS_fitted', tab,'data',&
		tab,'DCS_relCorr', tab,'DCS_scaledAbsCorr', tab,'DCS_relCorr_extrap', tab,'DCSscaledAbsCorExt', tab,'DCS_ref1_relDiff', tab,'DCS_ref2_relDiff', tab,'relDiff_S_int', tab,'relDiff_lmax',&
		tab,'nObs',	tab,'DCS_relSD', tab,'DCS_scaledAbsSD', tab,'n_mu',	tab,'DCS_relSD_tot', tab,'DCS_scAbsSD_tot'
	do n=1,npoints
		if (additionalFiles_fit) then
			write(buffer_DCS_parms(n),'(F22.17,  A1,i6,4(A1,i4),  1p,A1,E25.17,A1,E15.7,  A1,i4)') theta(n)/pi*18d1, tab,kStart(n), tab,kEnd(n), tab,kEnd(n)-kStart(n)+1, tab,avg_p(n), tab,dataType(n),&
				tab,rmsResidual(n), tab,ca_err(n)/ca(n),   tab,isig(n)
			if (ba(n)<0d0) then
				vary_h=iabs(vary_h_DCS)
				if (ha(n)==0d0) vary_h=0
				write(buffer_DCS_fitted(n),'(A1,i6,1p,5(A1,E25.17))') tab,-vary_h, tab,ca(n), tab,aa(n), tab,ba(n), tab,da(n), tab,ha(n)
			else
				ba(n)=-ba(n)
				if (ma(n)==0) then
					write(buffer_DCS_fitted(n),'(A1,i6,A1,1pE25.17)') tab,0, tab,ca(n)
				else if (ma(n)<=m_pol_spl) then
					write(buffer_DCS_fitted(n),'(A1,i6,1p,31(A1,E25.17))') tab,ma(n), tab,ca(n), tab,c(n,1), tab,ba(n), tab,da(n), tab,ha(n), (tab,c(n,i), i=2,ma(n))
				else
					write(buffer_DCS_fitted(n),'(A1,i6,1p,31(A1,E25.17))') tab,ma(n), tab,ca(n), tab,c(n,1), tab,ba(n), tab,da(n), tab,ha(n), (tab,c(n,i), i=2,ma(n)-2), tab,c(n,-1), tab,c(n,ma(n)-1)
				end if
			end if
			buffer_DCS_parms(n)=trim(buffer_DCS_parms(n))//trim(buffer_DCS_fitted(n))
		end if
		fsin=dsin(theta(n))
		if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) ref_relDiff(1)=shapeFn_fitted(n)/ref(n,1)-1d0
		if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) ref_relDiff(2)=shapeFn_fitted(n)/ref(n,3)-1d0
		if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
			dcs2=shapeFn0(n)
		else
			dcs2=shapeFn0_extrap(n)
		end if
		nTries_mu2=nTries_mu
		if (dcs_SD_mu(n)<0d0.or.mode_mu==0) nTries_mu2=0
		write(buffer_shapeFn_fitted(n),'(F22.17,A1,1p,6(E25.17,A1),i4,   6(A1,E18.10),   2(A1,E18.10),   2(A1,i4,2(A1,E16.8)))')&
			theta(n)/pi*18d1, tab,shapeFn0(n), tab,dcs2, tab,shapeFn_fitted(n), tab,ref(n,1), tab,ref(n,3), tab,dsin(theta(n))*shapeFn_fitted(n), tab,dataType(n),&
			tab,SF_relCorr(n), tab,fsin*(shapeFn_fitted(n)-shapeFn0(n))/shapeFn0_maxScaled, tab,shapeFn_fitted(n)/shapeFn0_extrap(n)-1d0, tab,fsin*(shapeFn_fitted(n)-shapeFn0_extrap(n))/shapeFn0_maxScaled_extrap, tab,ref_relDiff(1), tab,ref_relDiff(2),&
			tab,relDiff_S_int(n), tab,relDiff_lmax(n),&
			tab,nObs_DCS(n),tab,shapeFn_fitted_SD(n)/shapeFn_fitted(n), tab,fsin*shapeFn_fitted_SD(n)/shapeFn_fitted_maxScaled,&
			tab,nTries_mu2,tab,shapeFn_fitted_SD_total(n)/shapeFn_fitted(n), tab,fsin*shapeFn_fitted_SD_total(n)/shapeFn_fitted_maxScaled
		if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) ref_relDiff(1)=dcs_fitted(n)/ref(n,2)-1d0
		if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) ref_relDiff(2)=dcs_fitted(n)/ref(n,4)-1d0
		if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
			dcs2=dcs0(n)
		else
			dcs2=dcs0_extrap(n)
		end if
		write(buffer_DCS_fitted(n),'(F22.17,A1,1p,6(E25.17,A1),i4,   8(A1,E18.10),   2(A1,i4,2(A1,E16.8)))')&
			theta(n)/pi*18d1, tab,dcs0(n), tab,dcs2, tab,dcs_fitted(n), tab,ref(n,2), tab,ref(n,4), tab,dsin(theta(n))*dcs_fitted(n), tab,dataType(n),&
			tab,DCS_relCorr(n), tab,fsin*(dcs_fitted(n)-dcs0(n))/dcs0_maxScaled, tab,dcs_fitted(n)/dcs0_extrap(n)-1d0, tab,fsin*(dcs_fitted(n)-dcs0_extrap(n))/dcs0_maxScaled_extrap, tab,ref_relDiff(1), tab,ref_relDiff(2), tab,relDiff_S_int(n), tab,relDiff_lmax(n),&
			tab,nObs_DCS(n),tab,dcs_fitted_SD(n)/dcs_fitted(n), tab,fsin*dcs_fitted_SD(n)/dcs_fitted_maxScaled,&
			tab,nTries_mu2,tab,dcs_fitted_SD_total(n)/dcs_fitted(n), tab,fsin*dcs_fitted_SD_total(n)/dcs_fitted_maxScaled
	end do
	if (i_data==2.and.npoints_plus>0) then
		allocate(buffer_DCS_parms_plus(0:npoints_plus+2),buffer_shapeFn_fitted_plus(0:npoints_plus+2),buffer_DCS_fitted_plus(0:npoints_plus+2))
		buffer_DCS_parms_plus=buffer_DCS_parms
		buffer_shapeFn_fitted_plus=buffer_shapeFn_fitted
		buffer_DCS_fitted_plus=buffer_DCS_fitted
	end if
	if (i_data==1.and.npoints_plus>0.and.n_smallDiff==0) then
		call SaveCurTime()
		print '(A)', 'Error in BREMS_FIT: the original kmax-fitted DCS cannot be joined smoothly with the alternative kmax-fitted DCS (corresponding to a greater ratio Kmax1 / Kmax2).'
		if (retry) then
			print '(A)', 'An alternative CS-fitting mode will be applied.'
			print *
			call AdjustStartTime()
			failure=.true.
			goto 2
		end if
		print *
		stop
	end if
	if (i_data==1.and.npoints_plus>0.and.n_smallDiff>0) then ! n_join(1)<=npoints
		! The final kmax-fitted DCS is obtained by joining the original and alternative DCS at theta_deg(n_join(2)).
		join(1)=theta_deg(n_join(1))
		join(2)=theta_deg(n_join(2))
		join(3)=max_relDiff
!		join(3)=rms_relDiff
		call SaveCurTime()
		if (n_join(1)==n_join(2)) then
			print '(''The original kmax-fitted DCS and the alternative kmax-fitted DCS will be joined at theta = '',F6.2,'' deg (relative difference of the two DCS = '',1pE10.3,'').'')', join(1), max_relDiff
		else if (join(2)<1d2) then
			print '(''The original kmax-fitted DCS and the alternative kmax-fitted DCS will be joined at theta = '',F6.2,'' --'',F6.2,'' deg (relative difference of the two DCS in the transition interval: max = '',1pE10.3,'', rms ='',1pE10.3,'').'')', join(1), join(2), max_relDiff, rms_relDiff
		else
			print '(''The original kmax-fitted DCS and the alternative kmax-fitted DCS will be joined at theta = '',F6.2,'' --'',F7.2,'' deg (relative difference of the two DCS in the transition interval: max = '',1pE10.3,'', rms ='',1pE10.3,'').'')', join(1), join(2), max_relDiff, rms_relDiff
		end if
		print *
		call AdjustStartTime()
		if (additionalFiles_fit) buffer_DCS_parms(n_join(2):npoints)=buffer_DCS_parms_plus(n_join(2)-n_offset:npoints_plus)
		if (theta_deg(1)<1d-6) buffer_shapeFn_fitted(n_join(2):npoints)=buffer_shapeFn_fitted_plus(n_join(2)-n_offset:npoints_plus)
		buffer_DCS_fitted(n_join(2):npoints)=buffer_DCS_fitted_plus(n_join(2)-n_offset:npoints_plus)
	end if
	if (additionalFiles_fit) then
		if (i_data==1.and.npoints_plus>0) ier=unlink(fileName_DCS_parms_plus)
		nBuffer=npoints
		call Write_buffer(-21,fileName_DCS_parms,0,-1,buffer_DCS_parms,nBuffer,1,nWriteAttempts_max,ier)
	end if
	if (theta_deg(1)<1d-6) then
		if (i_data==1.and.npoints_plus>0) ier=unlink(fileName_shapeFn_fitted_plus)
		nBuffer=npoints
		call Write_buffer(-23,fileName_shapeFn_fitted,0,-1,buffer_shapeFn_fitted,nBuffer,1,nWriteAttempts_max,ier)
	end if
	ier=unlink(fileName_DCS_fitted_plus)
	nBuffer=npoints
	call Write_buffer(-24,fileName_DCS_fitted,0,-1,buffer_DCS_fitted,nBuffer,1,nWriteAttempts_max,ier)
	call file_time(fileName_DCS_fitted,len_trim(fileName_DCS_fitted),CS_DCS_timestamp(2))
end if

call GetElapsedTime(2,elapsed,elapsed_CPU)

if (update_files.or.output_interm1/=0) then
	write_lock_fn='write_lock3'
	inquire(file=write_lock_fn,EXIST=exists)
	if (exists) ier=unlink(write_lock_fn)
	if (exists.and.ier/=0) then
		call SaveCurTime()
		print '(A)', 'Waiting for write access...'
		do while (exists.and.ier/=0)
			call sleep(2)
			inquire(file=write_lock_fn,EXIST=exists)
			if (exists) ier=unlink(write_lock_fn)
		end do
		open(97,file=write_lock_fn,status='NEW',iostat=ier)
		print *
		call AdjustStartTime()
	else
		open(97,file=write_lock_fn,status='NEW',iostat=ier)
	end if
end if

if (update_files) then

! Output the results of kmax-fitting:
if (i_data==1) then
	fn=trim(prefix3_)//'CS_fitted.txt'
else
	fn=trim(prefix3_)//'CS_fitted+.txt'
end if
write(buffer(0),'(A10,2(A1,A25),A1,A5,A1,A4,   A1,A9,A1,A10,A1,A8,A1,A9,A1,A4,   A1,A11,A1,A12,2(A1,A10),   2(A1,A11),A1,A6,2(A1,A19),   2(A1,A12),3(A1,A6),   2(A1,A12),A1,A7,2(A1,A19),   2(A1,A13),3(A1,A7),'//&
		'   A1,A7,A1,A4,3(A1,A19),A1,A20,A1,A10,2(A1,A12),2(A1,A7),A1,A10,   5(A1,A15),   4(A1,A15),   5(A1,A15),   A1,A15,A1,A16,A1,A15,   A1,A15,A1,A16,A1,A15,   A1,A10,A1,A12,   A1,A9,3(A1,A14),2(A1,A))',iostat=ier)&
	'Z',tab,'T1(MeV)',tab,'Ep(MeV)',tab,'kmax0',tab,'kmax',&
	tab,'vary_h_CS',tab,'vary_h_DCS',tab,'shift_CS',tab,'shift_DCS',tab,'nObs',&
	tab,'fitRange_CS',tab,'fitRange_DCS',tab,'maxRelErr',tab,'maxRelErr2',&
	tab,'splThetaMin',tab,'splThetaMax',tab,'nKnots',tab,'splIntRatio_1',tab,'splIntRatio_2',tab,'minSplIntWth',tab,'maxSplIntWth',tab,'splRef',tab,'splArg',tab,'splLog',&
	tab,'splThetaMin2',tab,'splThetaMax2',tab,'nKnots2',tab,'splIntRatio2_1',tab,'splIntRatio2_2',tab,'minSplIntWth2',tab,'maxSplIntWth2',tab,'splRef2',tab,'splArg2',tab,'splLog2',&
	tab,'nErrTot',tab,'nErr',tab,'CS_MA[kmax]',tab,'CS_ref_spline',tab,'CS_fitted[k->Inf]',tab,'DCSint(10th_orderNC)',tab,'rel_diff',tab,'ref1_CS',tab,'ref2_CS',tab,trim(join_header(1)),tab,trim(join_header(2)),tab,trim(join_header(3)),&
	tab,'CS_relCorr',tab,'DCS_maxRelCorr',tab,'DCS_maxScCorr',tab,'SF_maxRelCorr',tab,'SF_maxScCorr',&
	tab,'DCS_maxRelC_ext',tab,'DCS_maxScC_ext',tab,'SF_maxRelC_ext',tab,'SF_maxScC_ext',&
	tab,'CS_fitted_relSD',tab,'DCS_maxRelSD',tab,'DCS_maxScaledSD',tab,'SF_maxRelSD',tab,'SF_maxScaledSD',&
	tab,'CS_ref1_relDiff',tab,'DCS_ref1_maxRelD',tab,'SF_ref1_maxRelD',&
	tab,'CS_ref2_relDiff',tab,'DCS_ref2_maxRelD',tab,'SF_ref2_maxRelD',&
	tab,'time',tab,'total_time',tab,'BREMS_ver',tab,'exe_timestamp',tab,'ref1_timestamp',tab,'ref2_timestamp',tab,trim(CS_DCS_timestamp_header(1)),tab,trim(CS_DCS_timestamp_header(2))
if (use_ref(1)/=0.or.use_ref_fitted(1)/=0) ref_relDiff(1)=dcs_fitted(0)/ref_CS(1)-1d0
if (use_ref(2)/=0.or.use_ref_fitted(2)/=0) ref_relDiff(2)=dcs_fitted(0)/ref_CS(2)-1d0
if (splineRef2<0) then
	spline_theta2(1)=-1d0
	spline_theta2(2)=-1d0
end if
if (DCS_integral/=0d0.and.dcs_fitted(0)/=0d0) then
	rel_diff=DCS_integral/dcs_fitted(0)-1d0
else if (DCS_integral/=0d0.and.CS_ref_spline/=0d0) then
	rel_diff=DCS_integral/CS_ref_spline-1d0
else if (dcs_fitted(0)/=0d0.and.CS_ref_spline/=0d0) then
	rel_diff=dcs_fitted(0)/CS_ref_spline-1d0
else
	rel_diff=0d0
end if
write(buffer(1),'(F10.6,1p,2(A1,E25.17),A1,i5,A1,i4,   A1,i9,A1,i10,A1,i8,A1,i9,A1,i4,   A1,i11,A1,i12,2(A1,E10.3),   2(A1,0pF11.5),A1,i6,1p,2(A1,E19.13),   2(A1,0pF12.8),3(A1,i6),   2(A1,F12.5),A1,i7,1p,2(A1,E19.13),   2(A1,0pF13.8),3(A1,i7),'//&
		'   A1,i7,A1,i4,1p,3(A1,E19.13),A1,E20.13,A1,E10.3,2(A1,E12.6),A1,'//trim(join_format(1))//',A1,'//trim(join_format(2))//',A1,'//trim(join_format(3))//',   1p,5(A1,E15.8),   4(A1,E15.8),   5(A1,E15.8),   A1,E15.8,A1,E16.8,A1,E15.8,   A1,E15.8,A1,E16.8,A1,E15.8,'//&
		'   A1,0pF10.3,A1,F12.3,  A1,i9,3(A1,i14),A1,'//trim(CS_DCS_timestamp_format(1))//',A1,'//trim(CS_DCS_timestamp_format(2))//')',iostat=ier)&
	Z,tab,T(1),tab,Ep,tab,kmax_tot0,tab,kmax_tot,&
	tab,vary_h_CS,tab,vary_h_DCS,tab,shift_k_max_CS1,tab,shift_k_max_DCS1,tab,nObs_DCS(0),&
	tab,fitRange_CS1(1),tab,fitRange_DCS1(1),tab,maxRelErr,tab,maxRelErr2,&
	tab,spline_theta0(1,extrap0(0),kEnd(0)),tab,spline_theta0(2,extrap0(0),kEnd(0)),tab,nSplInt0(extrap0(0),kEnd(0))+1,tab,splIntRatio0(1,extrap0(0),kEnd(0)),tab,splIntRatio0(2,extrap0(0),kEnd(0)),&
	tab,splineIntWidth_min0(extrap0(0),kEnd(0)),tab,splineIntWidth_max0(extrap0(0),kEnd(0)),tab,splineRef0(extrap0(0),kEnd(0)),tab,splineArg0(extrap0(0),kEnd(0)),tab,splineLog0(extrap0(0),kEnd(0)),&
	tab,spline_theta2(1),tab,spline_theta2(2),tab,nSplInt2+1,tab,splIntRatio2(1),tab,splIntRatio2(2),tab,splineIntWidth_min2,tab,splineIntWidth_max2,tab,splineRef2,tab,splineArg2,tab,splineLog2,&
	tab,nErrTot,tab,nErrMax_final,tab,dcs0(0),tab,CS_ref_spline,tab,dcs_fitted(0),tab,DCS_integral,tab,rel_diff,tab,ref_CS(1),tab,ref_CS(2),tab,join(1),tab,join(2),tab,join(3),&
	tab,dcs_fitted(0)/dcs0(0)-1d0,tab,dcs_maxRelCorr,tab,dcs_maxScaledAbsCorr,tab,shapeFn_maxRelCorr,tab,shapeFn_maxScaledAbsCorr,&
	tab,dcs_maxRelCorr_extrap,tab,dcs_maxScaledAbsCorr_extrap,tab,shapeFn_maxRelCorr_extrap,tab,shapeFn_maxScaledAbsCorr_extrap,&
	tab,dcs_fitted_SD(0)/dcs_fitted(0),tab,dcs_maxRelSD,tab,dcs_maxScaledAbsSD,tab,shapeFn_maxRelSD,tab,shapeFn_maxScaledAbsSD,&
	tab,ref_relDiff(1),tab,dcs_ref_maxRelDiff(1),tab,shapeFn_ref_maxRelDiff(1),&
	tab,ref_relDiff(2),tab,dcs_ref_maxRelDiff(2),tab,shapeFn_ref_maxRelDiff(2),&
	tab,elapsed,tab,totalTime+elapsed,tab,program_version,tab,program_timestamp,tab,ref_timestamp(1),tab,ref_timestamp(2),tab,CS_DCS_timestamp(1),tab,CS_DCS_timestamp(2)
nBuffer=1
call Write_buffer(0,fn,2,5,buffer,nBuffer,0,0,ier)

call Write_buffer(20,empty_file_name,0,0,buffer,0,2,nWriteAttempts_max,ier)
if (ier==0) then
	if (checkTabPos) then
		open(18,file=fn,position='APPEND',iostat=ier)
		if (ier==0) then
			call CheckFileFormat(fn,18,1)
			close(18)
		end if
	end if
else
	if (fitMode/=0) then
		if (additionalFiles_fit) ier=unlink(fileName_DCS_parms)
		ier=unlink(fileName_shapeFn_fitted)
		ier=unlink(fileName_DCS_fitted)
	end if
	stop
end if

do i=1,2
	if (theta_range_limit2(i,1)>0) then
		theta1(i)=theta(theta_range_limit2(i,1))*18d1/pi
	else if (theta_range_limit2(i,1)==0) then
		theta1(i)=-1d0
	else
		theta1(i)=-2d0
	end if
	if (theta_range_limit2(i,2)>0) then
		theta2(i)=theta(theta_range_limit2(i,2))*18d1/pi
	else if (theta_range_limit2(i,2)==0) then
		theta2(i)=-1d0
	else
		theta2(i)=-2d0
	end if
end do
if (additionalFiles_fit) then
	if (i_data==1) then
		fn=trim(prefix3_)//'CS_parms.txt'
	else
		fn=trim(prefix3_)//'CS_parms+.txt'
	end if
	do n=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
		open(20,file=fn,position='APPEND',iostat=ier)
		if (ier/=0) then
			call WriteErrorMessage(fn,n,nWriteAttempts_max)
			cycle
		end if
		size=ftell(20)
		if (size==0) then
			write(20,'(A10,A1,A25,A1,A25,  A1,A5,A1,A4,  A1,A11,A1,A12,  2(A1,A14),  3(A1,A21),  A1,A8,2(A1,A21),A1,A6,2(A1,A21),2(A1,A12),3(A1,A6),  2(A1,A21),A1,A7,2(A1,A21),2(A1,A13),3(A1,A7),  2(A1,A24),  4(A1,A22),  A1,A7,A1,A4,A1,A6,3(A1,A4),  2(A1,A),  A1,A21,A1,A14,  A1,A4, A1,A6,  10(A1,A21))',&
				iostat=ier) 'Z', tab,'T1(MeV)', tab,'Ep(MeV)',    tab,'kmax0', tab,'kmax',    tab,'fitRange_CS', tab,'fitRange_DCS',    tab,'maxRelErr', tab,'maxRelErr2',   tab,'CS_MA[kmax]', tab,'CS_fitted[k->Inf]', tab,'tol_range',&
				 tab,'splFitWt', tab,'spline_theta_min', tab,'spline_theta_max', tab,'nKnots', tab,'splIntRatio_1', tab,'splIntRatio_2', tab,'minSplIntWth', tab,'maxSplIntWth', tab,'splRef', tab,'splArg', tab,'splLog',&
				 tab,'spline_theta_min2', tab,'spline_theta_max2', tab,'nKnots2', tab,'splIntRatio2_1', tab,'splIntRatio2_2', tab,'minSplIntWth2', tab,'maxSplIntWth2', tab,'splRef2', tab,'splArg2', tab,'splLog2',&
				 tab,'smallAngleFraction_final',tab,'smallAngleFractEndpoint',  tab,'SF_theta_limit_1', tab,'SF_theta_limit_2', tab,'DCS_theta_limit_1', tab,'DCS_theta_limit_2',   tab,'nErrTot', tab,'nErr', tab,'kStart', tab,'kEnd', tab,'Nfit', tab,'nAvg',&
				 tab,trim(CS_DCS_timestamp_header(1)), tab,trim(CS_DCS_timestamp_header(2)),   tab,'rmsResidual', tab,'c_relErr',    tab,'sign', tab,'degree',    tab,'c', tab,'a(c1)', tab,'b', tab,'d', tab,'h', tab,'c2', tab,'c3', tab,'c4', tab,'c5', tab,'c6'
			if (ier/=0) then
				close(20)
				call WriteErrorMessage(fn,n,nWriteAttempts_max)
				cycle
			end if
		end if
		write(20,'(F10.6,A1,1pE25.17,A1,E25.17,  A1,i5,A1,i4,  A1,i11,A1,i12,  2(A1,E14.7),  3(A1,E21.14),  A1,i8,2(A1,F21.14),A1,i6,2(A1,E21.14),   2(A1,0pF12.8),3(A1,i6),  2(A1,F21.14),A1,i7,1p,2(A1,E21.14),2(A1,0pF13.8),3(A1,i7),  2(A1,F24.17),  4(A1,0pF22.14),  A1,i7,A1,i4,A1,i6,3(A1,i4),'//&
				'  A1,'//trim(CS_DCS_timestamp_format(1))//',A1,'//trim(CS_DCS_timestamp_format(2))//',  A1,1pE21.14,A1,E14.7,  A1,i4)',advance='NO',iostat=ier)&
			 Z, tab,T(1), tab,Ep,    tab,kmax_tot0, tab,kmax_tot,    tab,fitRange_CS1(1), tab,fitRange_DCS1(1),    tab,maxRelErr, tab,maxRelErr2,    tab,dcs0(0), tab,dcs_fitted(0), tab,tol_range,&
			 tab,splineFit_wt,  tab,spline_theta0(1,extrap0(0),kEnd(0)),tab,spline_theta0(2,extrap0(0),kEnd(0)),tab,nSplInt0(extrap0(0),kEnd(0))+1,tab,splIntRatio0(1,extrap0(0),kEnd(0)),tab,splIntRatio0(2,extrap0(0),kEnd(0)),&
			 tab,splineIntWidth_min0(extrap0(0),kEnd(0)),tab,splineIntWidth_max0(extrap0(0),kEnd(0)),tab,splineRef0(extrap0(0),kEnd(0)),tab,splineArg0(extrap0(0),kEnd(0)),tab,splineLog0(extrap0(0),kEnd(0)),&
			 tab,spline_theta2(1),tab,spline_theta2(2),tab,nSplInt2+1,tab,splIntRatio2(1),tab,splIntRatio2(2),tab,splineIntWidth_min2,tab,splineIntWidth_max2,tab,splineRef2,tab,splineArg2,tab,splineLog2,&
			 tab,smallAngleFraction_final,tab,smallAngleFractEndpoint/pi*18d1, (tab,theta1(i), tab,theta2(i), i=1,2), tab,nErrTot, tab,nErrMax_final, tab,kStart(0), tab,kEnd(0), tab,kEnd(0)-kStart(0)+1, tab,avg_p(0),&
			 tab,CS_DCS_timestamp(1), tab,CS_DCS_timestamp(2),   tab,rmsResidual(0), tab,ca_err(0)/ca(0),    tab,isig(0)
		if (ier/=0) then
			close(20)
			call WriteErrorMessage(fn,n,nWriteAttempts_max)
			cycle
		end if	
		if (ba(0)<0d0) then
			vary_h=iabs(vary_h_CS)
			if (ha(0)==0d0) vary_h=0
			write(20,'(A1,i6,1p,5(A1,E21.14))') tab,-vary_h, tab,ca(0), tab,aa(0), tab,ba(0), tab,da(0), tab,ha(0)
		else
			ba(0)=-ba(0)
			if (ma(0)==0) then
				write(20,'(A1,i6,A1,1pE21.14)') tab,0, tab,ca(0)
			else if (ma(0)<=m_pol_spl) then
				write(20,'(A1,i6,1p,31(A1,E21.14))') tab,ma(0), tab,ca(0), tab,c(0,1), tab,ba(0), tab,da(0), tab,ha(0), (tab,c(0,i), i=2,ma(0))
			else
				write(20,'(A1,i6,1p,31(A1,E21.14))') tab,ma(0), tab,ca(0), tab,c(0,1), tab,ba(0), tab,da(0), tab,ha(0), (tab,c(0,i), i=2,ma(0)-2), tab,c(0,-1), tab,c(0,ma(0)-1)
			end if
		end if
		close(20)
		exit
	end do
	if (ier/=0) then
		print '(''An error occurred in BREMS_FIT when attempting to write to the file "'',A,''".'')', trim(fn)
		print *
		stop
	end if
end if

else if (output_interm1/=0) then

call Write_buffer(20,empty_file_name,0,0,buffer,0,2,nWriteAttempts_max,ier)
close(97)
ier=unlink(write_lock_fn)

end if

call SaveCurTime()
print '(''Fitted CS =                '',1pE25.17)', dcs_fitted(0)
print '(''Correction due to fitting ='',1pE12.4,'' %'')', 1d2*(dcs_fitted(0)/dcs0(0)-1d0)
if (DCS_integral/=0d0.and.DCS_integral/=dcs_fitted(0)) print '(''Fitted DCS integral =      '',1pE25.17,'' (deviation from the fitted CS ='',E12.4,'' %)'')', DCS_integral, 1d2*(DCS_integral/dcs_fitted(0)-1d0)
print *
call AdjustStartTime()

if (update_files) then

if (additionalFiles_fit) then
	! Estimate the quantities related to the errors of the fitting
	if (i_data==1) then
		fn=trim(prefix3_)//'Errors.txt'
	else
		fn=trim(prefix3_)//'Errors+.txt'
	end if
	do n=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
		open(22,file=fn,position='APPEND',iostat=ier)
		if (ier/=0) then
			call WriteErrorMessage(fn,n,nWriteAttempts_max)
			cycle
		end if
		size=ftell(22)
		if (size==0) then
			write(22,'(A10,2(A1,A25),   A1,A4,A1,A11,A1,A12,A1,A12,   3X,2(A1,A21),A1,A22,   3X,5(A1,A25),   3X,4(A1,A18),   3X,5(A1,A16))',iostat=ier)&
				'Z',tab,'T1(MeV)',tab,'Ep(MeV)',   tab,'kmax',tab,'fitRange_CS',tab,'fitRange_DCS',tab,'tol_err_test',   tab,'CS_MA[kmax]',tab,'CS[k->Inf]',tab,'DCS_integral',&
				tab,'1-CS_MA[kmax]/CS[k->Inf]',tab,'1-DCS_integral/CS[k->Inf]',tab,'CS_MA[kmax]/CS_fit_opt-1',tab,'CS[k->Inf]/CS_fit_opt-1',tab,'DCS_int/DCS_int_opt-1',&
				tab,'DCS_maxRelDiff',tab,'DCS_maxScaledDiff',tab,'SF_maxRelDiff',tab,'SF_maxScaledDiff',&
				tab,'CS_fitted_relSD',tab,'DCS_maxRelSD',tab,'DCS_maxScaledSD',tab,'SF_maxRelSD',tab,'SF_maxScaledSD'
			if (ier/=0) then
				close(22)
				call WriteErrorMessage(fn,n,nWriteAttempts_max)
				cycle
			end if
		end if
		write(22,'(F10.6,1p,2(A1,E25.17),   A1,i4,A1,i11,A1,i12,A1,E12.4,   3X,2(A1,E21.14),A1,E22.14,   3X,5(A1,E25.17),   3X,4(A1,E18.10),   3X,5(A1,E16.8))',iostat=ier)&
			Z,tab,T(1),tab,Ep,   tab,kmax_tot,tab,fitRange_CS1(1),tab,fitRange_DCS1(1),tab,tol_err_test,   tab,dcs0(0),tab,dcs_fitted(0),tab,DCS_integral,&
			tab,1d0-dcs0(0)/dcs_fitted(0),tab,1d0-DCS_integral/dcs_fitted(0),tab,dcs0(0)/dcs_fitted(0)-1d0,tab,0d0,tab,0d0,&
			tab,0d0,tab,0d0,tab,0d0,tab,0d0,&
			tab,dcs_fitted_SD(0)/dcs_fitted(0),tab,dcs_maxRelSD,tab,dcs_maxScaledAbsSD,tab,shapeFn_maxRelSD,tab,shapeFn_maxScaledAbsSD
		close(22)
		if (ier==0) exit
		call WriteErrorMessage(fn,n,nWriteAttempts_max)
	end do
	if (ier/=0) then
		print '(''An error occurred in BREMS_FIT when attempting to write to the file "'',A,''".'')', trim(fn)
		print *
		stop
	end if
end if

if (dabs(1d0-dcs0(0)/dcs_fitted(0))<tol_err_test) then
	if (Nfit_CS==0.and.Nfit_DCS==0.and.shift_k_mode_CS==1.and.shift_k_mode_DCS==1) then
		! Use the extrapolated CS in place of the true CS for estimating the fitting errors at smaller kmax:
		cs_opt=dcs_fitted(0)
		kmax=0
		kmax_cur=1
		cs2(kmax_tot)=dcs0(0)
		if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
			cs2(1:kmax_tot-1)=cs(1:kmax_tot-1)
		else
			cs2(1:kmax_tot-1)=dcs_MA(1:kmax_tot-1,0)
		end if
		do i=1,n_cs_test
			cs_test1=cs_test_ratio(i)*cs_opt
			do while(kmax_cur<kmax_tot)
				kmax_cur=kmax_cur+1
				if (cs2(kmax_cur)>=cs_test1) exit
			end do
			if (kmax_cur==kmax_tot) exit
			if (kmax_cur<7) cycle
			call SaveCurTime()
			print *, 'kmax =', kmax_cur, ',   CS =', cs2(kmax_cur)
			call AdjustStartTime()
			call Fit(Z,T,Ep,sz,dcs_MA(1:kmax_tot,0:npoints),dcs_smoothed(1:kmax_tot,0:npoints),dcs_extrap(1:kmax_tot,0:npoints),ref(0:npoints,0:6),spline_maxRelErr,spline_tolRelSD,theta,d_theta,npoints,np,fitMode,skip_CS,relCorr_spl_theta_CS_mode_thr,thrCorr_extrap,&
				maxPosCorr_extrap,minRatio_extrap,start_extrap,minPoints_extrap,nFit_extrap,thrAngle_extrap,degree_extrap_min,degree_extrap_max,fitRef_extrap,maxChange_extrap,maxDiff_mu_extrap,tip_thr,n_tol_test,tol_test,nErrMax,firstStage,Npasses_CS,Npasses_DCS,&
				fit_SF_DCS,kmax_cur,kmax_tot,tol,rtol,tol_range_max,tol_range_max2,range_ratio_max,tol_range,rmsResidual,dataType,kStart,kEnd,avg_p,isig,m_pol_spl,extrap0,nSplInt0,spline_theta0,splIntRatio0,splineIntWidth_min0,splineIntWidth_max0,splineArg0,splineRef0,splineLog0,dcs_kmax_smoothed,&
				ma,c,aa,ba,ca,da,ha,ca_err,dcs_fitted_last,dcs_fitted_test,dcs_fitted_plus,DCS_relCorr_plus,thr_corr_plus,n_offset,dcs_fitted_alt,corr_fact_lmax,dcs_fitted_SD,&
				shapeFn_fitted_test,shapeFn_fitted_alt,shapeFn_fitted_SD,nTries_mu,dcs_SD_mu,shapeFn_SD_mu,relDiff_S_int,relDiff_lmax,dcs_fitted_SD_total,shapeFn_fitted_SD_total,&
				splineFit_wt,kmax_spline,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineExt,relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,splineInt_min,splineInt_max,&
				nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,spline_combine,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,&
				splineExt_fitted,spline_theta_max_thr,relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,&
				splineRef_fitted,splineArg_fitted,spline_log_fitted,splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,CS_ref_spline,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,&
				thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr,wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,wt_Nfit_CS,wt_Nfit_DCS,theorSD_CS,theorSD_DCS,err_corr_ratio,&
				mode_mu,thrCorr_mu,maxCorr_mu,minWidth_mu,minPoints_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu,start_angle_mu,end_angle_mu,thr_range_mu,tol_mu,&
				fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,n_fitEndOffset_mu,fitStartOffset_mu,fitEnd_mu,&
				MA_period_theta_mu,theta_mu,polyn_thr_mu,maxDeg_mu,minDeg_mu,OF_type_mu,DCS_fit_mu,fitRef_mu,fitLog_mu,tol_corr_mu,fitRef_mu_opt,fitLog_mu_opt,fitDegree_mu_min,fitDegree_mu_max,fitDegree_mu,polyn_mode_mu,compRef_mu,output_mu,mu0,mu_ref_max,verbosity_mu,&
				spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified,simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_thr_CS,simple_exp_thr_DCS,d_exp_CS,d_exp_DCS,d_polyn_CS,d_polyn_DCS,d_init_CS,d_init_DCS,&
				polyn_thr_CS,polyn_thr_DCS,maxDeg_CS,maxDeg_DCS,minDeg_CS,minDeg_DCS,polyn_relErr_tol,vary_h_CS,vary_h_DCS,Nfit_CS,Nfit_DCS,fitRange_CS,fitRange_DCS,fitRange2_CS,fitRange2_DCS,fitRange_CS1(i),fitRange_DCS1(i),&
				tol_corr_CS,tol_corr_DCS,tol_Nfit,output_interm0,output_interm1,fileName_suffix,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period_max_ratio,&
				shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_ratio,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,&
				shiftSelection_CS,shiftSelection_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS,fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS,shift_k_max_CS1,shift_k_max_DCS1,nObs_DCS,&
				theta_range_limit2,spline_theta2,nSplInt2,splIntRatio2,splineIntWidth_min2,splineIntWidth_max2,splineArg2,splineRef2,splineLog2,coef,max_min_ratio_thr,default_spline_rangeMinMax,spline_theta_rangeMin,spline_theta_rangeMax,relErr_tol_spl,&
				relCorrRangeMax,n_relCorrRangeMax,tol_0wt,smallAngleFraction,smallAngleFraction_final,smallAngleFractEndpoint,DCS_integral_test(i),nErrTot,nErrMax_final,verbosity,ier,.false.,.true.,&
				0,suffix_MA,0,suffix_spline,suffix_extrap,prefix3,prefix3_,suffix3a,fileName_DCS0,fileName_shapeFn0,fileName_DCS_mu,i_data,retry,failure)
			if (failure) then
				close(97)
				ier=unlink(write_lock_fn)
				return
			end if
			if (ier/=0) cycle
			call SaveCurTime()
			print '(''Fitted CS =   '',1pE25.17,'' ('',E11.4,'' %)'')', dcs_fitted_test(0), 1d2*(dcs_fitted_test(0)/cs_opt-1d0)
			print '(''DCS integral ='',1pE25.17,'' ('',E11.4,'' %)'')', DCS_integral_test(i), 1d2*(DCS_integral_test(i)/dcs_fitted_test(0)-1d0)
			print *
			call AdjustStartTime()
			if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) cs2(kmax_cur)=dcs_kmax_smoothed(0,2)
			if (additionalFiles_fit) then
				ca_test(i)=dcs_fitted_test(0)
				ca_test_SD(i)=dcs_fitted_SD(0)
				if (fitMode/=0) then
					call MaxErr(theta,dcs_fitted_test,dcs_fitted_SD,npoints,dcs_maxRelSD_test(i),dcs_maxScaledAbsSD_test(i))
					dcs_maxScaledAbsSD_test(i)=dcs_maxScaledAbsSD_test(i)/MaxScaled(theta,dcs_fitted_test,npoints)
					call MaxErr(theta,shapeFn_fitted_test,shapeFn_fitted_SD,npoints,shapeFn_maxRelSD_test(i),shapeFn_maxScaledAbsSD_test(i))
					shapeFn_maxScaledAbsSD_test(i)=shapeFn_maxScaledAbsSD_test(i)/MaxScaled(theta,shapeFn_fitted_test,npoints)
					call MaxDiff(theta,dcs_fitted_test,dcs_fitted,npoints,dcs_maxRelDiff_test(i),dcs_maxScaledAbsDiff_test(i))
					dcs_maxScaledAbsDiff_test(i)=dcs_maxScaledAbsDiff_test(i)/dcs_fitted_maxScaled
					call MaxDiff(theta,shapeFn_fitted_test,shapeFn_fitted,npoints,shapeFn_maxRelDiff_test(i),shapeFn_maxScaledAbsDiff_test(i))
					shapeFn_maxScaledAbsDiff_test(i)=shapeFn_maxScaledAbsDiff_test(i)/shapeFn_fitted_maxScaled
				else
					dcs_maxScaledAbsSD_test(i)=0d0
					shapeFn_maxScaledAbsSD_test(i)=0d0
					dcs_maxScaledAbsDiff_test(i)=0d0
					shapeFn_maxScaledAbsDiff_test(i)=0d0
				end if
			end if
			kmax(i)=kmax_cur
		end do
		if (additionalFiles_fit) then
			do i=n_cs_test,1,-1
				if (kmax(i)==0) cycle
				fn=trim(prefix3_)//'Errors.txt'
				do n=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
					open(22,file=fn,position='APPEND',iostat=ier)
					if (ier/=0) then
						call WriteErrorMessage(fn,n,nWriteAttempts_max)
						cycle
					end if
					write(22,'(F10.6,1p,2(A1,E25.17),   A1,i4,A1,i11,A1,i12,A1,E12.4,   3X,3(A1,E25.17),   3X,5(A1,E25.17),   3X,4(A1,E18.10),   3X,5(A1,E16.8))',iostat=ier)&
						Z,tab,T(1),tab,Ep,    tab,kmax(i),tab,fitRange_CS1(i),tab,fitRange_DCS1(i),tab,tol_err_test,    tab,cs2(kmax(i)),tab,ca_test(i),tab,DCS_integral_test(i),&
						tab,1d0-cs2(kmax(i))/ca_test(i),tab,1d0-DCS_integral_test(i)/ca_test(i),tab,cs2(kmax(i))/cs_opt-1d0,tab,ca_test(i)/cs_opt-1d0,tab,(DCS_integral_test(i)-DCS_integral)/(DCS_integral+1d-300),&
						tab,dcs_maxRelDiff_test(i),tab,dcs_maxScaledAbsDiff_test(i),tab,shapeFn_maxRelDiff_test(i),tab,shapeFn_maxScaledAbsDiff_test(i),&
						tab,ca_test_SD(i)/ca_test(i),tab,dcs_maxRelSD_test(i),tab,dcs_maxScaledAbsSD_test(i),tab,shapeFn_maxRelSD_test(i),tab,shapeFn_maxScaledAbsSD_test(i)
					close(22)
					if (ier==0) exit
					call WriteErrorMessage(fn,n,nWriteAttempts_max)
				end do
				if (ier/=0) then
					print '(''An error occurred in BREMS_FIT when attempting to write to the file "'',A,''".'')', trim(fn)
					print *
					stop
				end if
			end do
		end if
	else
		call SaveCurTime()
		print '(A)', 'Warning: the fitting errors at smaller kmax will not be estimated, because the following requirement is not satisfied:'
		print '(A)', '     Nfit_CS = Nfit_DCS = 0,   shift_k_mode_CS = shift_k_mode_DCS = 1.'
		print *
		call AdjustStartTime()
	end if
end if

close(97)
ier=unlink(write_lock_fn)

end if

if (del_CS>=2) then
	ier=unlink(fileName_CS)
	ier=unlink(fileName_DCS)
end if
if (del_CS>=1) then
	ier=unlink(fileName_CS_test)
	ier=unlink(fileName_CS_test2)
	ier=unlink(fileName_DCS_test)
	ier=unlink(fileName_DCS_test2)
	if (trim(prefix)/='.') then
		ier=unlink(trim(prefix_fit_DCS)//'DCS1'//trim(suffix)//trim(suffix2_DCS)//'.txt')
		ier=unlink(trim(prefix_fit_DCS)//'ShapeFn1'//trim(suffix)//trim(suffix2_DCS)//'.txt')
	else
		ier=unlink(trim(prefix_fit_DCS)//'DCS1'//trim(suffix2_DCS)//'.txt')
		ier=unlink(trim(prefix_fit_DCS)//'ShapeFn1'//trim(suffix2_DCS)//'.txt')
	end if
	ier=unlink(trim(prefix_fit_DCS)//'ShapeFn_'//trim(fileName0_DCS)//'.txt')
end if
call GetElapsedTime(2,elapsed,elapsed_CPU)
call SaveCurTime()
if (totalTime<0.05d0.and.elapsed>=10d0*totalTime) then
	print '(''Subroutine BREMS_FIT: elapsed time ='',F10.1,'' s'')', elapsed
else
	print '(''Subroutine BREMS_FIT: elapsed time ='',F10.1,'' s (total time = '',F10.1,'' s)'')', elapsed, totalTime+elapsed
end if
print *
call AdjustStartTime()
totalTime=totalTime+elapsed
return
end

subroutine ReadValue(line,pos,value)
implicit none
character(len=*) :: line
integer pos
double precision value
integer i1,i2,ier
character(1) tab
character(2) set
i2=len_trim(line)
if (pos>i2) then
	pos=0
	value=0d0
	return
end if
tab=char(9)
i1=pos
do while(line(i1:i1)==' '.or.line(i1:i1)==tab)
	i1=i1+1
end do
read(line(i1:i2),*,iostat=ier) value
if (ier/=0) then
	pos=0
	value=0d0
	return
end if
set(1:1)=' '
set(2:2)=tab
pos=scan(line(i1:i2),set)
if (pos==0) then
	pos=i2+1
else
	pos=pos+i1-1
end if
return
end

function NormalizeFileName(fileName)
implicit none
character(256) NormalizeFileName,fileName
character(1) c
integer offset,i
NormalizeFileName=fileName
offset=ichar('A')-ichar('a')
do i=1,len_trim(fileName)
	c=fileName(i:i)
	if (c=='\') then
		c='/'
	else if (c>='A'.and.c<='Z') then
		c=char(ichar(c)-offset)
	end if
	NormalizeFileName(i:i)=c
end do
return
end

subroutine InsertSuffix(fileName,suffix)
implicit none
character(256) fileName,suffix,ext
character(1) c
integer pos,offset,i
if (trim(suffix)=='') return
pos=index(fileName,'.',.true.)
if (pos==0.or.pos<index(fileName,'/',.true.).or.pos<index(fileName,'\',.true.).or.pos/=len_trim(fileName)-3) then
	fileName=trim(fileName)//trim(suffix)//'.txt'
	return
end if
offset=ichar('A')-ichar('a')
ext=fileName(pos+1:len_trim(fileName))
do i=1,3
	c=ext(i:i)
	if (c>='A'.and.c<='Z') c=char(ichar(c)-offset)
	ext(i:i)=c
end do
if (ext(1:3)/='txt') then
	fileName=trim(fileName)//trim(suffix)//'.txt'
	return
end if
if (pos==1) then
	fileName=trim(suffix)//trim(fileName)
	return
end if
fileName=fileName(1:pos-1)//trim(suffix)//fileName(pos:len_trim(fileName))
return
end

function SE0(p,functionType,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
implicit none
double precision SE0,p(3),x1(1000),y(1000),y1(1000),a,b,c,d,h,x
double precision offset,sumX,sumY,sumX2,sumXY,xAvg,yAvg,x1a
integer i,ia(0:999),n,functionType,ifirst,ilast,ier
logical leastSquares,exclude
double precision x1_prev,y1_prev
ier=0
if (functionType==1) then ! c +/- exp(a-1)*k_max**(-d-h*k_max)
	d=dexp(p(1))
	h=p(2)*p(2)
else ! c +/- exp(a+b*k_max**(d+h*k_max))
	c=p(1)
	d=dexp(p(2))
	h=p(3)*p(3)
end if
sumX=0d0
sumY=0d0
n=0
do i=ifirst,ilast
	if (functionType/=1) then
		if (i>ifirst) then ! exclude two adjacent points bracketing a change of the sign of c-y
			if ((c-y(i))*(c-y(i-1))<=0d0) then
				if (.not.exclude) then
					sumX=sumX-x1_prev
					sumY=sumY-y1_prev
					n=n-1
				end if
				exclude=.true.
			else
				exclude=.false.
			end if
		else
			exclude=.false.
		end if
		if (dabs(c-y(i))<1d-15*dmax1(dabs(c),dabs(y(i)))) exclude=.true. ! exclude extremely large negative values of ln|c-y|
		if (exclude) cycle
	end if
	x=dble(i)-offset
	x1(i)=x**(d+h*x)
	if (functionType==1) x1(i)=1d0/x1(i)
	sumX=sumX+x1(i)
	if (functionType==1) then
		y1(i)=y(i)
	else
		y1(i)=dlog(dabs(c-y(i)))
		x1_prev=x1(i)
		y1_prev=y1(i)
	end if
	sumY=sumY+y1(i)
	ia(n)=i
	n=n+1
end do
if (n<2) then
	ier=1
	return
end if
xAvg=sumX/n
yAvg=sumY/n
sumX2=0d0
sumXY=0d0
do i=0,n-1
	x1a=x1(ia(i))-xAvg
	sumX2=sumX2+x1a**2
	sumXY=sumXY+x1a*(y1(ia(i))-yAvg)
end do
b=sumXY/sumX2 ! when functionType=1, this is actually +/-exp(a-1), whereas b=-1
a=(sumY-b*sumX)/n ! when functionType=1, this is actually c
SE0=0d0
if (functionType==1) then
	if (leastSquares) then
		do i=ifirst,ilast
			SE0=SE0+(y(i)-(a+b*x1(i)))**2
		end do
	else
		do i=ifirst,ilast
			SE0=SE0+dabs(y(i)-(a+b*x1(i)))
		end do
	end if
	c=a
	a=dlog(dabs(b))+1d0
	b=-1d0
else if (leastSquares) then
	if (c>0d0) then
		do i=ifirst,ilast
			SE0=SE0+(y(i)-c+dexp(a+b*x1(i)))**2
		end do
	else
		do i=ifirst,ilast
			SE0=SE0+(y(i)-c-dexp(a+b*x1(i)))**2
		end do
	end if
else if (c>0d0) then
	do i=ifirst,ilast
		SE0=SE0+dabs(y(i)-c+dexp(a+b*x1(i)))
	end do
else
	do i=ifirst,ilast
		SE0=SE0+dabs(y(i)-c-dexp(a+b*x1(i)))
	end do
end if
return
end

function SE1(p,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
implicit none
double precision SE1,p(3),x(1000),xa(1000),y(1000),ya(1000),a,b,c,d,h,exp_avg,yAvg,x1(1000),xAvg,x1a
double precision offset,sumX,sumY,sumX2,sumX2_test,sumXY,lnSumX,lnSumX2,lnSumXY,lnXY,lnAvgX
integer i,n,ifirst,ilast,ier,isig,isig_x
logical leastSquares
n=ilast-ifirst+1
if (n<2) then
	ier=1
	return
end if
ier=0
b=-dexp(p(1))
d=dexp(p(2))
h=p(3)*p(3)
exp_avg=0d0
do i=ifirst,ilast
	x(i)=dble(i)-offset
	x(i)=x(i)**(d+h*x(i))
	exp_avg=exp_avg+x(i)
end do
exp_avg=exp_avg/n
sumX=0d0
sumX2=0d0
sumY=0d0
sumXY=0d0
SE1=0d0
do i=ifirst,ilast
	x(i)=b*(x(i)-exp_avg)
	x1(i)=dexp(x(i))
	sumX=sumX+x1(i)
	sumY=sumY+y(i)
end do
xAvg=sumX/n
yAvg=sumY/n
sumX2_test=0d0
do i=ifirst,ilast
	sumX2_test=sumX2_test+x1(i)**2
	x1a=x1(i)-xAvg
	ya(i)=y(i)-yAvg
	sumX2=sumX2+x1a**2
	sumXY=sumXY+x1a*ya(i)
end do
if (sumX2_test<1d200) then
	a=sumXY/sumX2 ! This is actually +/-exp(a+b*exp_avg)
	c=(sumY-a*sumX)/n
	SE1=0d0
	if (leastSquares) then
		do i=ifirst,ilast
			SE1=SE1+(y(i)-(c+a*x1(i)))**2
		end do
	else
		do i=ifirst,ilast
			SE1=SE1+dabs(y(i)-(c+a*x1(i)))
		end do
	end if
	a=dlog(dabs(a))-b*exp_avg
else ! possible floating-point overflow, use logarithm of sumX, sumX2, and sumXY
	do i=ifirst,ilast
		if (i==ifirst) then
			lnSumX=x(i)
		else if (x(i)<lnSumX) then
			lnSumX=lnSumX+dlog(1d0+dexp(x(i)-lnSumX))
		else
			lnSumX=x(i)+dlog(1d0+dexp(lnSumX-x(i)))
		end if
	end do
	lnAvgX=lnSumX-dlog(dble(n))
	isig=0 ! the sign of sumXY
	lnSumXY=0d0
	do i=ifirst,ilast
		if (x(i)==lnAvgX) cycle
		if (x(i)>lnAvgX) then
			xa(i)=x(i)+dlog(1d0-dexp(lnAvgX-x(i)))
			isig_x=1
		else
			xa(i)=lnAvgX+dlog(1d0-dexp(x(i)-lnAvgX))
			isig_x=-1
		end if
		if (i==ifirst) then
			lnSumX2=2d0*xa(i)
		else if (2d0*xa(i)<lnSumX2) then
			lnSumX2=lnSumX2+dlog(1d0+dexp(2d0*xa(i)-lnSumX2))
		else
			lnSumX2=2d0*xa(i)+dlog(1d0+dexp(lnSumX2-2d0*xa(i)))
		end if
		if (ya(i)==0d0) cycle
		lnXY=xa(i)+dlog(dabs(ya(i)))
		if (isig>0.and.ya(i)*isig_x<0d0.or.isig<0.and.ya(i)*isig_x>0d0) then
			if (lnXY>lnSumXY) then
				isig=-isig
				lnSumXY=lnXY+dlog(1d0-dexp(lnSumXY-lnXY))
			else if (lnXY==lnSumXY) then
				isig=0
				lnSumXY=0d0
			else
				lnSumXY=lnSumXY+dlog(1d0-dexp(lnXY-lnSumXY))
			end if
		else if (isig==0) then
			if (ya(i)*isig_x>0d0) then
				isig=1
			else
				isig=-1
			end if
			lnSumXY=lnXY
		else if (lnXY<lnSumXY) then
			lnSumXY=lnSumXY+dlog(1d0+dexp(lnXY-lnSumXY))
		else
			lnSumXY=lnXY+dlog(1d0+dexp(lnSumXY-lnXY))
		end if
	end do
	a=lnSumXY-lnSumX2 ! This is actually a+b*exp_avg
	c=(sumY-isig*dexp(a+lnSumX))/n
	if (leastSquares) then
		do i=ifirst,ilast
			SE1=SE1+(y(i)-(c+isig*dexp(a+x(i))))**2
		end do
	else
		do i=ifirst,ilast
			SE1=SE1+dabs(y(i)-(c+isig*dexp(a+x(i))))
		end do
	end if
	a=a-b*exp_avg
end if
return
end

function SE1a(p,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
implicit none
double precision SE1a,p(3),x(1000),y(1000),a,b,c,d,h
double precision offset,factor,ln_a
integer i,ifirst,ilast,ier
logical leastSquares
if (ilast-ifirst+1<2) then
	ier=1
	return
end if
ier=0
b=-dexp(p(1))
d=dexp(p(2))
h=p(3)*p(3)
do i=ifirst,ilast
	x(i)=dble(i)-offset
	x(i)=b*x(i)**(d+h*x(i))
end do
factor=-(y(ilast)-y(ifirst))
ln_a=-x(ifirst)-dlog(1d0-dexp(x(ilast)-x(ifirst)))
c=-factor*dexp(ln_a+x(ifirst))+y(ifirst)
SE1a=0d0
if (leastSquares) then
	do i=ifirst+1,ilast-1
		SE1a=SE1a+(y(i)-(c+factor*dexp(ln_a+x(i))))**2
	end do
else
	do i=ifirst+1,ilast-1
		SE1a=SE1a+dabs(y(i)-(c+factor*dexp(ln_a+x(i))))
	end do
end if
a=ln_a+dlog(dabs(factor))
return
end

subroutine simplex(func,p0,incr0,n,m,tol,rtol,fmin,ier_max,ier)
! Minimization of a function using the Nelder-Mead (simplex) method
! n is the number of varied parameters, m (>=n) is the number of parameters used by func.
! tol and rtol are the arrays of absolute and relative tolerances, respectively.
use ieee_arithmetic
implicit none
external func
integer m,n,n1,ier_max,ier,i,j,k
double precision func,p0(m),incr0(m),tol(m),rtol(m),fmin,p(m,n+1),f(n+1),f_bak,a(m),r(m),fr,e(m),fe,c(m),fc,p_bak(n),sum
double precision :: alpha=1d0,gamma=2d0,eta=0.5d0,sigma=0.5d0,factor
logical initial_simplex

integer*8 count
integer :: count_test=100
double precision :: relChange_tol=1d-5,pmin_cur(n),pmax_cur(n),diff(n),pmin(n),pmax(n),diff_min(n),pmin_prev(n),pmax_prev(n),diff_min_prev(n)

if (n<1.or.m<n) then
	ier=-1
	return
end if
ier=0
n1=n+1
factor=1d0/dble(n)

! Construction of the initial simplex:
initial_simplex=.true.
do k=1,m
	p(k,1)=p0(k)
end do
f(1)=func(p(1,1))
if (.not.ieee_is_finite(f(1))) then
	ier=1
	if (ier>ier_max) return
end if
do i=2,n1
	do k=1,m
		p(k,i)=p0(k)
	end do
	k=i-1
	p(k,i)=p0(k)+incr0(k)
	f(i)=func(p(1,i))
	if (.not.ieee_is_finite(f(i))) then
		ier=1
		if (ier>ier_max) return
	end if
end do
do k=n1,m
	a(k)=p0(k)
	r(k)=p0(k)
	e(k)=p0(k)
	c(k)=p0(k)
end do

count=0
do i=1,n
	pmin(i)=0d0
	pmax(i)=-1d0
end do

! Sorting:
1 do i=1,n
	do j=i+1,n1
		if (f(j)<f(i)) then
			f_bak=f(j)
			do k=1,n
				p_bak(k)=p(k,j)
			end do
			f(j)=f(i)
			do k=1,n
				p(k,j)=p(k,i)
			end do
			f(i)=f_bak
			do k=1,n
				p(k,i)=p_bak(k)
			end do
		end if
	end do
end do

if (count>0.and.count/count_test*count_test==count) then
	if (count>count_test) then
		do k=1,n
			if (dabs(pmin(k)-pmin_prev(k))/dmax1(dabs(pmin(k)),dabs(pmax(k)))>relChange_tol) exit
			if (dabs(pmax(k)-pmax_prev(k))/dmax1(dabs(pmin(k)),dabs(pmax(k)))>relChange_tol) exit
			if (dabs(diff_min(k)/diff_min_prev(k)-1d0)>relChange_tol) exit
		end do
		if (k>n) then
			ier=-2
			return
		end if
	end if
	do k=1,n
		pmin_prev(k)=pmin(k)
		pmax_prev(k)=pmax(k)
		diff_min_prev(k)=diff_min(k)
		pmin(k)=0d0
		pmax(k)=-1d0
		diff_min(k)=-1d0
	end do
end if

count=count+1

do k=1,n
	pmin_cur(k)=0d0
	pmax_cur(k)=-1d0
end do
do j=1,n1
	do k=1,n
		if (pmin_cur(k)>pmax_cur(k)) then
			pmin_cur(k)=p(k,j)
			pmax_cur(k)=p(k,j)
		else if (p(k,j)<pmin_cur(k)) then
			pmin_cur(k)=p(k,j)
		else if (p(k,j)>pmax_cur(k)) then
			pmax_cur(k)=p(k,j)
		end if
	end do
end do
do k=1,n
	diff(k)=pmax_cur(k)-pmin_cur(k)
end do

if (ier<=ier_max.or.(.not.initial_simplex)) then
	! Checking the dimensions of the simplex:
	do k=1,n
		if (diff(k)>tol(k)) then
			if (rtol(k)<=0d0) goto 2
			if (diff(k)/dmax1(dabs(pmax_cur(k)),dabs(pmin_cur(k)))>rtol(k)) goto 2
		end if
	end do
end if
do i=1,n
	p0(i)=p(i,1)
end do
fmin=func(p0)
if (.not.ieee_is_finite(fmin)) ier=2
return

2 initial_simplex=.false.
do k=1,n
	if (pmin(k)>pmax(k)) then
		pmin(k)=pmin_cur(k)
		pmax(k)=pmax_cur(k)
	else if (pmin_cur(k)<pmin(k)) then
		pmin(k)=pmin_cur(k)
	else if (pmax_cur(k)>pmax(k)) then
		pmax(k)=pmax_cur(k)
	end if
	if (diff_min(k)<0d0.or.diff(k)<diff_min(k)) diff_min(k)=diff(k)
end do

! Centroid (arithmetic average of all vertices except the last one):
do k=1,n
	sum=0d0
	do i=1,n
		sum=sum+p(k,i)
	end do
	a(k)=factor*sum
end do

! Reflection:
do k=1,n
	r(k)=a(k)+alpha*(a(k)-p(k,n1))
end do
fr=func(r)
if (n>1.and.f(1)<=fr.and.fr<f(n)) then
	f(n1)=fr
	do k=1,n
		p(k,n1)=r(k)
	end do
	goto 1
else if (fr<f(1)) then
	goto 4
else
	goto 5
end if

! Expansion:
4 do k=1,n
	e(k)=a(k)+gamma*(a(k)-p(k,n1))
end do
fe=func(e)
if (fe<fr) then
	f(n1)=fe
	do k=1,n
		p(k,n1)=e(k)
	end do
else
	f(n1)=fr
	do k=1,n
		p(k,n1)=r(k)
	end do
end if
goto 1

! Contraction along one dimension away from the high point:
5 do k=1,n
	c(k)=p(k,n1)+eta*(a(k)-p(k,n1))
end do
fc=func(c)
if (fc<f(n1)) then
	f(n1)=fc
	do k=1,n
		p(k,n1)=c(k)
	end do
	goto 1
end if

! Proportional contraction towards the low point:
do i=2,n1
	do k=1,n
		p(k,i)=p(k,1)+sigma*(p(k,i)-p(k,1))
	end do
	f(i)=func(p(1,i))
end do
goto 1

return
end

function Pol_spl(p)
use ieee_arithmetic
implicit none
external dummy_subroutine_QP
double precision Pol_spl,p(3),x(1801),y(1801),y_err0(1801),offset,b,d,h,w,kmax
integer ifirst,ilast,n1,i,j,m,m_pol_spl,ier
double precision r(0:27,-1:26),r_lo(-1:26),r_err(-1:26),kn(0:25),wt0(1801),wt0_lo(1801),parms(1)
double precision sum_fact,y_appr(1801),y_err(1801),SSE_wt,maxAbsDev,maxRelDev
integer n_fit,i_abs,i_rel
common /Pol_spl_data/ y,wt0,wt0_lo,offset,ifirst,ilast,m,m_pol_spl
common /Pol_spl_data2/ r,r_lo,r_err,sum_fact,y_appr,y_err,SSE_wt,maxAbsDev,maxRelDev,n_fit,i_abs,i_rel
logical init_LinReg,init_wt
n1=ilast-ifirst+1
b=-dexp(p(1))
d=dexp(p(2))
h=p(3)
i=n1
do j=ifirst,ilast
	kmax=j-offset
	x(i)=dexp(b*kmax**(d+h*kmax))
	i=i-1
end do
if (m<=m_pol_spl) then
	init_LinReg=.true.
	call LinReg_QP(x,y,wt0,wt0_lo,.false.,y_err0,n1+1,1,n1,m+1,1,dummy_subroutine_QP,1,parms,.false.,sum_fact,r(m,0:m),r_lo(0:m),r_err(0:m),&
		y_appr,y_err,n_fit,SSE_wt,Pol_spl,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.false.,.false.,init_LinReg,init_wt,ier)
else
	w=dble(ilast-ifirst)/(m-2)
	kn(0)=ilast-offset
	do i=1,m-3
		kn(i)=kn(0)-i*w
	end do
	kn(m-2)=ifirst-offset
	kn(0)=0d0
	do i=1,m-2
		kn(i)=dexp(b*kn(i)**(d+h*kn(i)))
	end do
	call SplineFit2_QP(x,y,n1,kn,m-2,r(m,-1:26),r_err,y_appr,y_err,SSE_wt,Pol_spl,ier)
end if
if (ier/=0) Pol_spl=ieee_value(Pol_spl,ieee_signaling_nan)
return
end

function SumLength(y,y_appr,n,m)
implicit none
integer SumLength,n,m,nRuns_length(1000),count,count_max,nLongest,nAdd,i
double precision y(1000),y_appr(1000),sgn,sgn_prev
nRuns_length(1:n)=0
sgn_prev=sign(1d0,y(1)-y_appr(1))
count=1
count_max=1
do i=2,n
	sgn=sign(1d0,y(i)-y_appr(i))
	if (sgn==sgn_prev) then
		count=count+1
	else
		if (count>count_max) count_max=count
		nRuns_length(count)=nRuns_length(count)+1
		count=1
	end if
	sgn_prev=sgn
end do
if (count>count_max) count_max=count
nRuns_length(count)=nRuns_length(count)+1
SumLength=0
nLongest=0
do i=count_max,1,-1
	if (nRuns_length(i)==0) cycle
	nAdd=nRuns_length(i)
	if (nLongest+nAdd>m+2) nAdd=m+2-nLongest
	SumLength=SumLength+nAdd*i
	nLongest=nLongest+nAdd
	if (nLongest==m+2) exit
end do
return
end

function SE(p)
use ieee_arithmetic
implicit none
double precision SE,SE0,p(3),y(1000),offset,a,b,c,d,h
integer functionType,ifirst,ilast,ier
logical leastSquares
common /fitData/ y,offset,a,b,c,d,h,functionType,ifirst,ilast,leastSquares
SE=SE0(p,functionType,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
if (ier/=0) SE=ieee_value(SE,ieee_signaling_nan)
return
end

function SE2(p)
use ieee_arithmetic
implicit none
double precision SE2,SE1,p(3),y(1000),offset,a,b,c,d,h
integer functionType,ifirst,ilast,ier
logical leastSquares
common /fitData/ y,offset,a,b,c,d,h,functionType,ifirst,ilast,leastSquares
SE2=SE1(p,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
if (ier/=0) SE2=ieee_value(SE2,ieee_signaling_nan)
return
end

function SE3(p)
use ieee_arithmetic
implicit none
double precision SE3,SE1a,p(3),y(1000),offset,a,b,c,d,h
integer functionType,ifirst,ilast,ier
logical leastSquares
common /fitData/ y,offset,a,b,c,d,h,functionType,ifirst,ilast,leastSquares
SE3=SE1a(p,y,ifirst,ilast,offset,leastSquares,a,b,c,d,h,ier)
if (ier/=0) SE3=ieee_value(SE3,ieee_signaling_nan)
return
end

function ConfidenceInterval(SEmin,mode)
!
! mode=0:	The result is equal to the reduced r.m.s. difference between the fitted and original data,
!			i.e., sqrt(SSE/(n-m)/n), where n is the number of fitted points, and m is the number of varied
!			parameters. This method of calculation corresponds to the Taylor series expansion of the
!			fitting function in the vicinity of the optimal set of parameters (i.e., replacement of the
!			original nonlinear fitting function by an equivalent function that is linear in the varied
!			parameters), followed by orthogonalization of the m basis functions. The basis function
!			corresponding to the constant term in the fitting function is equal to 1, which leads to the
!			mentioned expression of its uncertainty. This estimate of the uncertainty it is not affected
!			by a possible correlation between the constant term and the other varied parameters.
!
! mode=1:	The result is equal to sqrt(Var_Covar[1]*SSE/(n-m)), where Var_Covar[1] is the diagonal element
!			of the variance-covariance matrix corresponding to the first varied parameter (which is the
!			constant term in the fitting function). This estimate of the uncertainty is greater than in the
!			case mode=0, because it is affected by correlation between the constant term and the other
!			parameters. Large correlation implies that practically the same values of SSE and of the fitted
!			CS or DCS (SF) can be obtained by a relatively large correlated change of the intercept and the slope.
!
use quadruple_precision
implicit none
double precision ConfidenceInterval,a,b,c,d,h,SEmin,f(1000),offset
type(quad) x(1000),sumX,sumX2,lnSumX,lnSumX2,exp_avg,c_err,zero,one,two
integer mode,functionType,ifirst,ilast,n,i
logical leastSquares
common /fitData/ f,offset,a,b,c,d,h,functionType,ifirst,ilast,leastSquares
n=ilast-ifirst+1
if (mode==0) then
	ConfidenceInterval=dsqrt(SEmin/(n-2)/n)
	return
end if
zero=quad(0d0,0d0)
exp_avg=zero
do i=ifirst,ilast
	x(i)=quad(dble(i),0d0)-offset
	x(i)=x(i)**(d+h*x(i))
	if (functionType/=1) exp_avg=exp_avg+x(i)
end do
if (functionType/=1) then
	exp_avg=exp_avg/n
	do i=ifirst,ilast
		x(i)=b*(x(i)-exp_avg)
	end do
end if
one=quad(1d0,0d0)
two=quad(2d0,0d0)
sumX=zero
sumX2=zero
do i=ifirst,ilast
	if (functionType==1) then
		x(i)=one/x(i)
		sumX=sumX+x(i)
		sumX2=sumX2+x(i)**2
	else if (i==ifirst) then
		lnSumX=x(i)
		lnSumX2=two*x(i)
	else
		if (x(i)<lnSumX) then
			lnSumX=lnSumX+log(one+exp(x(i)-lnSumX))
		else
			lnSumX=x(i)+log(one+exp(lnSumX-x(i)))
		end if
		if (two*x(i)<lnSumX2) then
			lnSumX2=lnSumX2+log(one+exp(two*x(i)-lnSumX2))
		else
			lnSumX2=two*x(i)+log(one+exp(lnSumX2-two*x(i)))
		end if
	end if
end do
if (functionType==1) then
	c_err=sqrt(quad(SEmin,0d0)/(n-2)/(n-sumX**2/sumX2))
else
	c_err=sqrt(quad(SEmin,0d0)/(n-2)/(n-exp(two*lnSumX-lnSumX2)))
end if
ConfidenceInterval=c_err%hi
return
end

subroutine BasisFunctions2(t,g,m,n)
implicit none
integer m,n,i
double precision t(n),g(m,n),t2
if (m==2) then
	do i=1,n
		g(1,i)=1d0-t(i)
		g(2,i)=t(i)
	end do
else if (m==3) then
	do i=1,n
		t2=t(i)**2
		g(1,i)=1d0-t2
		g(2,i)=t2
		g(3,i)=t(i)-t2
	end do
end if
return
end

subroutine SplineFit2_QP(x,y,n,kn,nInt,s,err,y_appr,y_appr_err,SSE_wt,SSE,ier)
implicit none
external BasisFunctions0_QP
integer n,nInt,i,j,m,ier,n_start1(0:449),n_end1(0:449),n_fitted
integer start_knot,end_knot,nVars,start_var,end_var
double precision x(n),y(n),y_err(n),kn(0:nInt),wt(n),wt_lo(n),s(-1:nInt+1),s_lo(-1:nInt+1),err(-1:nInt+1),y_appr(n),y_appr_err(n)
double precision knots(-1:452),tx(1801),h(-1:451),der(-1:452,-1:452),dummy(1),sum_fact,SSE_wt,SSE,maxAbsDev,maxRelDev
integer jx(1801),i_abs,i_rel
common /basis/ h,der,tx,jx,start_knot,start_var
logical init_LinReg,init_wt
ier=0
m=nInt+1
knots(0:nInt)=kn(0:nInt)
j=0
jx(1)=0
n_start1(0)=1
do i=2,n
	if (j<nInt-1) then
		do while(x(i)>knots(j+1)*(1d0+1d-14))
			n_end1(j)=i-1
			j=j+1
			n_start1(j)=i
		end do
	end if
	jx(i)=j
end do
n_end1(nInt-1)=n
start_knot=0
end_knot=nInt
do i=0,end_knot-1
	h(i)=knots(i+1)-knots(i)
end do
do i=1,n
	tx(i)=(x(i)-knots(jx(i)))/h(jx(i))
end do
start_var=-1 ! corresponds to the first derivative at x = 0
end_var=m ! corresponds to the first derivative at x = x(n)
nVars=m+2 ! values of the spline at the m knots and the values of the first derivative at the endpoints
call Derivatives(h,start_knot,end_knot,start_var,end_var,der)
wt(1:n)=1d0
wt_lo(1:n)=0d0
init_LinReg=.true.
call LinReg_QP(x,y,wt,wt_lo,.false.,y_err,n,1,n,nVars,5,BasisFunctions0_QP,1,dummy,.false.,sum_fact,s(start_var:end_var),s_lo(start_var:end_var),err(start_var:end_var),&
	y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
return
end

subroutine Extrap_mu(kmax_mu_start,kmax_tot,kmax_tot0,i_start,i_end,npoints,mu,mu0,ier)
implicit none
external SSE_mu
integer kmax_mu_start,kmax_mu_start_,kmax_tot,kmax_tot_,kmax_tot0,i_start,i_end,npoints,ier,i,j,n
double precision mu(npoints,0:kmax_tot0),mu0,muAvg(1000),atol_mu(2),rtol_mu(2),p(2),incr0(2),SEmin,lambda_mu,C_mu,SSE_mu
common /SSE_mu_parms/ kmax_mu_start_,kmax_tot_,muAvg
kmax_mu_start_=kmax_mu_start
kmax_tot_=kmax_tot
n=0
do j=kmax_mu_start+1,kmax_tot-1
	n=n+1
	muAvg(n)=0d0
	do i=i_start,i_end
		muAvg(n)=muAvg(n)+mu(i,j)
	end do
	muAvg(n)=muAvg(n)/(i_end-i_start+1)
end do
atol_mu(1:2)=1d-9
rtol_mu(1:2)=0d0
p(1:2)=dlog(0.5d0)
incr0(1:2)=0.05d0
call simplex(SSE_mu,p,incr0,2,2,atol_mu,rtol_mu,SEmin,0,ier)
if (ier==0) then
	lambda_mu=dexp(p(1))
	C_mu=dexp(p(2))
	mu0=1d0/(1d0-dexp(lambda_mu*(kmax_mu_start**C_mu-kmax_tot**C_mu)))
end if
return
end

subroutine BestFitRef(fitRef_start,fitRef_end,skip1,nTries_mu2,mu_ref,mu_opt2,npoints,i_start,i_end,dcs_fitted_mu1,dcs_fitted_mu2,dcs_SD_mu_cur2,use_dcs_fitted,dcs_fitted,fitRef_mu_opt,fitRef_exclude)
implicit none
integer nTypes
parameter(nTypes=5)
integer fitRef,fitRef_start,fitRef_end,nTries_mu2(0:2),npoints,i_start,i_end,fitRef_mu_opt,fitRef_exclude
logical skip1,use_dcs_fitted
double precision mu_ref,mu_opt2(0:2),dcs_fitted_mu1(npoints),dcs_fitted_mu2(0:2,npoints),dcs_SD_mu_cur2(0:2,npoints),dcs_fitted(0:npoints)
double precision tmp,test(0:2,0:nTypes),minimum(0:nTypes,2),thr(0:nTypes),thr_ratio(0:nTypes)
data thr/0.02d0,0.02d0,0.05d0,0.02d0,0d0,0d0/ ! maximum allowed value of minimum(i,1). A value of 0 means that the corresponding criterion is not applied.
data thr_ratio/0.5d0,0.5d0,0.5d0,0.5d0,1d0,1d0/ ! maximum allowed value of minimum(i,1)/minimum(i,2). A value of 1 means that minimum(i,2) is not used.
!data thr/0.05d0,0.05d0,0.1d0,0.05d0,0d0,0d0/ ! maximum allowed value of minimum(i,1). A value of 0 means that the corresponding criterion is not applied.
!data thr_ratio/1d0,1d0,1d0,1d0,1d0,1d0/ ! maximum allowed value of minimum(i,1)/minimum(i,2). A value of 1 means that minimum(i,2) is not used.
integer fitRef_min(0:nTypes,2),fitRef_count,start_type,used(3),nRuns,i,j,n
start_type=0
if (.not.use_dcs_fitted) start_type=1
fitRef_count=0
do fitRef=fitRef_start,fitRef_end
	if (fitRef==1.and.skip1) cycle
	if (nTries_mu2(fitRef)==0.or.mu_opt2(fitRef)<=1d0) cycle
	fitRef_count=fitRef_count+1
	used(fitRef_count)=fitRef
	test(fitRef,start_type:nTypes)=0d0
	do i=i_start,i_end
		if (dcs_fitted_mu1(i)>dcs_fitted_mu2(fitRef,i)) then
			tmp=dabs(dcs_fitted_mu1(i)/dcs_fitted_mu2(fitRef,i)-1d0)
		else
			tmp=dabs(dcs_fitted_mu2(fitRef,i)/dcs_fitted_mu1(i)-1d0)
		end if
		if (tmp>test(fitRef,2)) test(fitRef,2)=tmp
		test(fitRef,3)=test(fitRef,3)+tmp**2
		tmp=dabs(dcs_SD_mu_cur2(fitRef,i)/dcs_fitted_mu2(fitRef,i))
		if (tmp>test(fitRef,4)) test(fitRef,4)=tmp
		test(fitRef,5)=test(fitRef,5)+tmp**2
		if (.not.use_dcs_fitted) cycle
		if (dcs_fitted(i)>dcs_fitted_mu2(fitRef,i)) then
			tmp=dabs(dcs_fitted(i)/dcs_fitted_mu2(fitRef,i)-1d0)
		else
			tmp=dabs(dcs_fitted_mu2(fitRef,i)/dcs_fitted(i)-1d0)
		end if
		test(fitRef,0)=test(fitRef,0)+tmp**2
	end do
	test(fitRef,1)=dabs((mu_opt2(fitRef)-mu_ref)/(mu_ref-1d0))
	test(fitRef,3)=dsqrt(test(fitRef,3)/(i_end-i_start+1))
	test(fitRef,5)=dsqrt(test(fitRef,5)/(i_end-i_start+1))
	if (use_dcs_fitted) test(fitRef,0)=dsqrt(test(fitRef,0)/(i_end-i_start+1))
end do
if (fitRef_count==0) then
	fitRef_mu_opt=fitRef_start
	return
else if (fitRef_count==1) then
	fitRef_mu_opt=used(1)
	return
else if (fitRef_count==2) then
	nRuns=1
else ! fitRef_count =3
	nRuns=3
end if
fitRef_exclude=-1
fitRef_mu_opt=-1
do n=1,nRuns
	if (used(1)==fitRef_exclude.or.used(2)==fitRef_exclude) then
		if (n<3) used(3-n)=3-n
		cycle
	end if
	do j=1,2
		fitRef=used(j)
		if (j==1) then
			fitRef_mu_opt=-1
			minimum(0:nTypes,1)=test(fitRef,0:nTypes)
			fitRef_min(0:nTypes,1)=fitRef
			cycle
		end if
		do i=start_type,nTypes
			if (test(fitRef,i)<minimum(i,1)) then
				minimum(i,2)=minimum(i,1)
				fitRef_min(i,2)=fitRef_min(i,1)
				minimum(i,1)=test(fitRef,i)
				fitRef_min(i,1)=fitRef
			else
				minimum(i,2)=test(fitRef,i)
				fitRef_min(i,2)=fitRef
			end if
		end do
	end do
	do i=start_type,nTypes
		if (minimum(i,1)<thr(i).and.minimum(i,1)<=thr_ratio(i)*minimum(i,2)) then
			fitRef_mu_opt=fitRef_min(i,1)
			exit
		end if
	end do
	if (fitRef_count==3) then
		if (fitRef_mu_opt>=0) then
			if (fitRef_exclude>=0) exit
			fitRef_exclude=n-fitRef_mu_opt
			fitRef_mu_opt=-1
		end if
		if (n<3) used(3-n)=3-n
	end if
end do
return
end

function SSE_mu(p)
implicit none
double precision SSE_mu,p(2),muAvg(1000),lambda,C,factor,term1,term2,term
integer kmax_mu_start,kmax_tot,kmax,n
common /SSE_mu_parms/ kmax_mu_start,kmax_tot,muAvg
lambda=dexp(p(1))
C=dexp(p(2))
term1=dexp(-lambda*dble(kmax_mu_start)**C)
term2=dexp(-lambda*dble(kmax_tot)**C)
factor=1d0/(term1-term2)
SSE_mu=0d0
n=0
do kmax=kmax_mu_start+1,kmax_tot-1
	n=n+1
	term=dexp(-lambda*dble(kmax)**C)
	SSE_mu=SSE_mu+(factor*(term1-term)-muAvg(n))**2
end do
return
end

function quickMedian(array_size,numbers)
implicit none
integer array_size,n
double precision quickMedian,quick_nth,numbers(array_size)
n=array_size/2+1
if (mod(array_size,2)==0) then
	quickMedian=0.5d0*(quick_nth(array_size,numbers,n-1)+quick_nth(array_size,numbers,n))
else
	quickMedian=quick_nth(array_size,numbers,n)
end if
return
end

recursive function quick_nth(array_size,numbers,n) result(res)
implicit none
integer array_size,n,i,nu,no,ne
double precision res,numbers(array_size),underPivot(array_size),overPivot(array_size),equalPivot(array_size),pivot
pivot=numbers(array_size/2+1)
nu=0
no=0
ne=0
do i=1,array_size
	if (numbers(i)<pivot) then
		nu=nu+1
		underPivot(nu)=numbers(i)
	else if (numbers(i)>pivot) then
		no=no+1
		overPivot(no)=numbers(i)
	else
		ne=ne+1
		equalPivot(ne)=numbers(i)
	end if
end do
if (n<=nu) then
	res=quick_nth(nu,underPivot,n)
else if (n<=nu+ne) then
	res=pivot
else
	res=quick_nth(no,overPivot,n-nu-ne)
end if
return
end

subroutine Fit(Z,T,Ep,sz,dcs_MA,dcs_smoothed,dcs,ref,spline_maxRelErr,spline_tolRelSD,theta,d_theta,npoints,np,fitMode0,skip_CS,relCorr_spl_theta_CS_mode_thr,&
	thrCorr_extrap,maxPosCorr_extrap,minRatio_extrap,start_extrap,minPoints_extrap,nFit_extrap,thrAngle_extrap,degree_extrap_min0,degree_extrap_max0,fitRef_extrap,maxChange_extrap,maxDiff_mu_extrap,tip_thr,n_tol_test,tol_test,&
	nErrMax,firstStage,Npasses_CS,Npasses_DCS,fit_SF_DCS0,kmax_tot1,kmax_tot0,tol,rtol,tol_range_max0,tol_range_max2,range_ratio_max,tol_range,rmsResidual,dataType,kStart,kEnd,avg_p,isig,m_pol_spl,extrap0,nSplInt0,spline_theta0,splIntRatio0,splineIntWidth_min0,splineIntWidth_max0,&
	splineArg0,splineRef0,splineLog0,dcs_kmax_smoothed,ma,c,aa,ba,ca,da,ha,ca_err,dcs_fitted,dcs_fitted_avg,dcs_fitted_plus,DCS_relCorr_plus,thr_corr_plus,n_offset,dcs_fitted_alt,corr_fact_lmax,&
	dcs_fitted_SD,shapeFn_fitted_avg,shapeFn_fitted_alt,shapeFn_fitted_SD,nTries_mu,dcs_SD_mu,shapeFn_SD_mu,relDiff_S_int,relDiff_lmax,dcs_fitted_SD_total,shapeFn_fitted_SD_total,&
	splineFit_wt,kmax_spline,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineExt,relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,splineInt_min,splineInt_max,&
	nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,spline_combine,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,splineExt_fitted,&
	spline_theta_max_thr,relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted,splineArg_fitted,spline_log_fitted,&
	splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,CS_ref_spline,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,&
	thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr,wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,wt_Nfit_CS,wt_Nfit_DCS,theorSD_CS,theorSD_DCS,err_corr_ratio,&
	mode_mu,thrCorr_mu,maxCorr_mu,minWidth_mu,minPoints_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu,start_angle_mu,end_angle_mu,thr_range_mu,tol_mu,&
	fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,n_fitEndOffset_mu,fitStartOffset_mu,fitEnd_mu,&
	MA_period_theta_mu,theta_mu,polyn_thr_mu,maxDeg_mu,minDeg_mu,OF_type_mu,DCS_fit_mu,fitRef_mu,fitLog_mu,tol_corr_mu,fitRef_mu_opt,fitLog_mu_opt,fitDegree_mu_min,fitDegree_mu_max,fitDegree_mu,polyn_mode_mu,compRef_mu,output_mu,mu0,mu_ref_max,verbosity_mu,&
	spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified,simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_thr_CS,simple_exp_thr_DCS,d_exp_CS,d_exp_DCS,d_polyn_CS,d_polyn_DCS,d_init_CS,d_init_DCS,&
	polyn_thr_CS,polyn_thr_DCS,maxDeg_CS,maxDeg_DCS,minDeg_CS,minDeg_DCS,polyn_relErr_tol,vary_h_CS,vary_h_DCS,Nfit_CS,Nfit_DCS,fitRange_CS0,fitRange_DCS0,fitRange2_CS,fitRange2_DCS,fitRange_CS_2,fitRange_DCS_2,&
	tol_corr_CS,tol_corr_DCS,tol_Nfit,output_interm0,output_interm1,fileName_suffix,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period_max_ratio,&
	shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS0,shift_k_max_DCS0,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_ratio,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,&
	shiftSelection_CS,shiftSelection_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS,fitFunc_CS,fitFunc_DCS0,fitFunc2_CS,fitFunc2_DCS,shift_k_max_CS,shift_k_max_DCS,nObs_DCS,&
	theta_range_limit2,spline_theta2,nSplInt2,splIntRatio2,splineIntWidth_min2,splineIntWidth_max2,splineArg2,splineRef2,splineLog2,coef,max_min_ratio_thr,default_spline_rangeMinMax,spline_theta_rangeMin,spline_theta_rangeMax,relErr_tol_spl,&
	relCorrRangeMax,n_relCorrRangeMax,tol_0wt,smallAngleFraction,smallAngleFraction_final,smallAngleFractEndpoint,DCS_integral_avg,nErrTot,nErrMax_final,verbosity,ier,stopOnError,createFiles,&
	MA_file,suffix_MA,extrap_files,suffix_spline,suffix_extrap,prefix3,prefix3_,suffix3a,fileName_DCS0,fileName_shapeFn0,fileName_DCS_mu,i_data,retry,failure)
use ieee_arithmetic
implicit none
external SE,SE2,SE3,Pol_spl,dummy_subroutine_QP

integer sz,n_tol_test
double precision pi
double precision Z,T(2),Ep,d_theta(2),d_theta_(2),coef_interp,coef_relSD_interp,rmsDev,maxDev,rmsDev_min,SSE_all(-1000:0),SSE_wt,SSE,tol_SD,dcs_avg,dcs_SD,tip_thr
double precision splIntRatio2(2),splineIntWidth_min2,splineIntWidth_max2,spline_theta_rangeMin,spline_theta_rangeMax,relErr_tol_spl,relCorrRangeMax(2),tol_0wt,smallAngleFraction,smallAngleFraction_final,smallAngleFractEndpoint,spline_theta_max_thr,spline_theta2(2)
integer nSplInt2_all(-1000:0),splineArg2_all(-1000:0),splineRef2_all(-1000:0),splineLog2_all(-1000:0),ifirst1_new,ifirst2_new,n_0wt
double precision splIntRatio2_all(2,-1000:0),err_rms_all(5,-1000:0),err_max_all(5,-1000:0),err_tot_all(-1000:0),err_rms(5),err_max(5),err_rms1_bak,err_max1_bak,err_tot,spline_theta2_all(2,-1000:0),splineIntWidth_min_all(-1000:0),splineIntWidth_max_all(-1000:0)
double precision thrCorr_extrap(2),maxPosCorr_extrap,minRatio_extrap,start_extrap,thrAngle_extrap(2),maxChange_extrap,maxDiff_mu_extrap,sum_xy,sum_x2
integer minPoints_extrap,nFit_extrap,degree_extrap_min0,degree_extrap_max0,degree_extrap_min,degree_extrap_max,degree_extrap_opt,degree_extrap,fitRef_extrap,count_extrap,n_wt_extrap_nonZero,last_wt_extrap_nonZero
character(2) number_suffix
integer firstStage,Npasses,Npasses_CS,Npasses_DCS,Npasses_max,iPass,fit_SF_DCS0,fit_SF_DCS,kmax_tot1,kmax_tot0,kmax_tot,kmax_spline,ier,ier_opt,i,j,j_start,j_end,j_incr,n,nmax,n1,n_all,npoints,npoints2,npoints2_0,dcs_count,n0,n_end,np(2),np_(2),nSplInt2,splineArg2,splineRef2,splineLog2,extrap
integer nErrTot_all(-1000:0),nErrTot,nErrTot2(2),nErrTot_bak,nErrMax,nErrMax_final_all(-1000:0),nErrMax_final,nErrMax_final2(2),nErrMax_final_bak,nErr,nInitialErrors,verbosity,wt_avg_CS,wt_avg_DCS,wt_avg,nAvg_CS,nAvg_DCS,nAvg,nAvgMin,wt_Nfit_CS,wt_Nfit_DCS,wt_Nfit,j1,j2,n_smallAngleFractEndpoint
integer nFitPoints,nStart,ifirst3,ifirst4,n_fitted_all(-1000:0),n_fitted,splineExt,n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineRef(0:2),splineArg(2),spline_log(2),minDeg_cos,maxDeg_cos,spline_combine
integer OF_type_mu,OF_type_mu_tmp,DCS_fit_mu,DCS_fit_mu_tmp,fitRef_mu(2),fitRef_mu_tmp(2),fitRef_mu_tmp2(2),fitRef_mu_opt,fitRef_mu_opt1,fitRef_mu_opt2,fitRef_exclude,fitLog_mu(2),fitLog_mu_opt,fitLog_mu_opt1,fitLog_mu_opt2(0:2),MA_period_theta_mu,maxDeg_mu(2),minDeg_mu(2)
integer n_fitEndOffset_mu,nTries_mu,nTries_mu1,nTries_mu2(0:2),fitDegree_mu_min(2),fitDegree_mu_max(2),fitDegree_mu_min_tmp,fitDegree_mu_max_tmp,fitDegree_mu1,fitDegree_mu2(0:2),fitDegree_mu,fitRef,fitRef_start,fitRef_end,fitRef_start_tmp,fitRef_end_tmp,polyn_mode_mu(2),compRef_mu
integer output_mu,verbosity_mu,minPoints_mu,n_spline_theta_min,n_spline_theta_max,splineExt_fitted,n_spline_theta_min_fitted,n_spline_theta_max_fitted,n_splineIntRatio_fitted(2),splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted
integer splineRef_fitted(0:3),splineArg_fitted(2),spline_log_fitted(2),minDeg_cos_fitted,maxDeg_cos_fitted,n_relCorrRangeMax,n_offset,i_data
integer, save :: splineRef_fitted_init(0:3),n_spline_theta_min_fitted_init,n_spline_theta_max_fitted_init
double precision, save :: spline_theta_min_fitted_init(2),spline_theta_max_fitted_init(2)
double precision tol_test(n_tol_test),dcs(kmax_tot0,0:npoints),dcs_MA(kmax_tot0,0:npoints),dcs_smoothed(1:kmax_tot0,0:npoints),ref(0:npoints,0:6),dcs_fitted(0:npoints),dcs_fitted_mu(npoints),dcs_fitted_mu1(npoints),dcs_fitted_mu2(0:2,npoints),spline_maxRelErr,spline_tolRelSD
double precision diff_fitted_mu(npoints),avg_diff_mu,SD_diff_mu
double precision spline_theta_min(2),spline_theta_max(2),relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2),spline_theta_min_fitted(2),spline_theta_max_fitted(2)
double precision relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted(2),splineIntRatio_max_fitted(2),splineLastIntRatio_thr,splineLastIntRatio_thr_fitted
double precision thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,thr_ratio_h,d_h_thr,fractAvg_CS,fractAvg_DCS,fractAvg,SDratio_CS,SDratio_DCS,SDratio,err_corr_ratio
double precision kstart_last,kstart_last_CS,kstart_last_DCS,kstart_step,kstart_step_CS,kstart_step_DCS,tmp
double precision dcs_fitted_avg2(2,0:npoints),dcs_fitted_SD2(2,0:npoints),shapeFn_fitted_avg2(2,0:npoints),shapeFn_fitted_SD2(2,0:npoints),err_bak(npoints)
double precision dcs_fitted_avg(0:npoints),dcs_fitted_plus(0:npoints-n_offset),DCS_relCorr_plus(0:npoints-n_offset),thr_corr_plus(2),dcs_fitted_alt(0:npoints,2),corr_fact_lmax,corr_fact,dcs_fitted_SD(0:npoints),dcs_fitted_SD_total(0:npoints)
double precision shapeFn_fitted_avg(0:npoints),shapeFn_fitted_alt(0:npoints,2),shapeFn_fitted_SD(0:npoints),shapeFn_fitted_SD_total(0:npoints)
double precision norm1,norm2,wtErr2_sum,dcs_fitted_avg_tmp(1,npoints),dcs_fitted_SD_tmp(1,npoints)
logical stopOnError,createFiles,leastSquares,fittingError2,addDCSintegral,default_spline_rangeMinMax,smallAngleExtrap,retry,failure
data pi/3.1415926535897932384626433832795d0/

double precision f(1000),SEmin,SEmin0,theta_deg(1801),theta(0:1801),x_spline(npoints,3),sin2(npoints,2),sine(npoints),theta1,theta2,spline_theta0(2,0:1,0:1000),splIntRatio0(2,0:1,0:1000),splineIntWidth_min0(0:1,0:1000),splineIntWidth_max0(0:1,0:1000),err,err_prev,ref1(1801),ref1_SF(1801)
double precision rel_range_all_bak(0:npoints),rel_range2(2,0:npoints),range_min(0:npoints),rmsMovingAvgErr_min(0:npoints),rmsResidual_cErr_min(0:npoints),corrResidual_min(0:npoints),w,w2,w_prev,w2_prev,avgRelErr_all(-1000:0),relCorr_spl_theta_CS_mode_thr
logical success(0:1,-1000:0),checkRef3,skip_CS
double precision, allocatable :: SF(:,:),rmsMovingAvgErr_all(:,:),rmsResidual_all(:,:),corrResidual_all(:,:),range_all(:,:),rel_range_all(:,:),term0(:,:),term(:,:),term_bak(:,:),c_err(:,:),c_err_bak(:),c_err2_all(:,:),wt(:,:),wt_bak(:,:)
double precision, allocatable, save :: SF_extrap(:,:),dcs_MA_bak(:,:)
double precision thrCorr_mu,maxCorr_mu,minWidth_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu(2),start_angle_mu,start_angle_mu_bak,end_angle_mu,end_angle_mu_bak,thr_range_mu(2),tol_mu(2)
double precision fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,fit_end_offset_mu,fit_end_offset_mu_min,fit_end_offset_mu_max,fitStartOffset_mu,fitEnd_mu,theta_mu,polyn_thr_mu(2),tol_corr_mu,mu0,mu_ref,mu_ref_max,mu_opt,mu_opt2(0:2)
double precision CS_ref_spline,CS_ref_spline_
logical spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified
double precision simple_exp_thr,simple_exp_thr_CS,simple_exp_thr_DCS(2),d_exp,d_exp_CS,d_exp_DCS(2),d_polyn,d_polyn_CS,d_polyn_DCS(2),d_init,log_d_init,d_init_CS,d_init_DCS(2),polyn_thr_CS,polyn_thr_DCS(2),pol_thr_DCS(2),polyn_relErr_tol,SE,SE2,SE3,corr,tol_corr,tol_corr_CS,tol_corr_DCS
integer theorSD,theorSD_CS,theorSD_DCS,simple_fit,simple_fit_CS,simple_fit_DCS,simple_exp,simple_exp_CS,simple_exp_DCS,max_deg,min_deg,maxDeg(2),minDeg(2),maxDeg_CS,maxDeg_DCS(2),minDeg_CS,minDeg_DCS(2),vary_h,vary_h_CS,vary_h_DCS,Nfit_CS,Nfit_DCS,Nfit_
integer fitRange,fitRange_CS0,fitRange_DCS0,fitRange2_CS,fitRange2_DCS,fitRange_CS_1,fitRange_DCS_1,fitRange_CS_2,fitRange_DCS_2,fitRange_CS,fitRange_DCS,tol_Nfit,output_interm0,output_interm1
integer nSplInt0(0:1,0:1000),splineRef0(0:1,0:1000),splineArg0(0:1,0:1000),splineLog0(0:1,0:1000),order_ref(4,2),splineLog
integer, save :: extrap01(0:1000),extrap00(0:1000)
integer avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period,avg_period_min0,avg_period_max0,avg_period_min,avg_period_max,nFuncTypes
integer avg_period0,isig0,isig_prev0,theta_range_limit0(2),start,dec,shift_min,shift_max,nSuccess,nValidShifts,nValidShifts_bak,nValidShifts0,validShift(1001),validShift_bak(1001),validShift_tmp(1)
data order_ref/0,1,3,5,  0,2,4,6/,  validShift_tmp/0/
double precision totalPositiveRange,totalNegativeRange,minimum,maximum,frange0,d_h,TotalErr
integer shift_k,shift_k_max,shift_k_max_max,shift_k_max_CS0,shift_k_max_DCS0,shift_k_max2,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_opt(0:npoints)
integer nObs_DCS(0:1801),nObs_DCS2(2,0:1801),shift_k_mode,shift_k_mode_CS,shift_k_mode_DCS,shiftSelection,shiftSelection_CS,shiftSelection_DCS,fitFunc,fitFunc_CS,fitFunc_DCS0,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS
double precision avg_period_max_ratio,shift_k_max_ratio,offset,off,dcs_kmax_smoothed(0:1801,2)
double precision spline_theta_min_fitted_tmp(2),spline_theta_max_fitted_tmp(2),spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp(2)
integer splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp(0:3),splineArg_fitted_tmp(2),spline_log_fitted_tmp(2),ifirst4_tmp,n_spline_theta_min_fitted_tmp,n_spline_theta_max_fitted_tmp,n_relCorrRangeMax_tmp
double precision fitRegionRatio,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,maxShiftErrRatio,maxShiftErrRatio_CS,maxShiftErrRatio_DCS
double precision p(3),incr0(3),tol(3),rtol(3),tol_spline,tol_spline_fitted,coef(-1:452,-1:450),max_min_ratio_thr,tol_range,tol_range_max,tol_range_max0,tol_range_max2,range_ratio_max
double precision, save :: tol1
double precision p_opt(3),SEmin_opt,wt1,wt2,maxErr,medianErr
integer iCycle,nFitSuccess,iFitCycle,nFitCycles,confInt_mode,unlink
double precision r(0:27,-1:26),r_lo(-1:26),r_err(-1:26),cOpt(-1:27),cOpt_err(-1:27),y(1801),wt0(1801),wt0_lo(1801)
double precision sum_fact,y_appr0(1801),y_appr(1801),y_err(1801),maxAbsDev,maxRelDev,rmsRelDiff,rmsRelDiff2,rmsRelDiff_prev,maxRelDev_spline
logical maxRelDev_spl_checked(1000)
integer m,m_opt,m_opt_len,m_pol_spl,m_pol_spl_,ma(0:npoints),m_bak(0:npoints),n_fit,i_abs,i_rel,SumLength,sum_length0,sum_length,sum_length_min
double precision a_opt,a_opt0,a_opt_bak,b_opt,b_opt0,b_opt_bak,b_opt_len,b_cur,c_opt,c_opt0,c_opt_bak,c_err0,d_opt,d_opt0,d_opt_bak,d_cur,d_opt_len,h_opt,h_opt0,h_opt_bak,h_cur,SEmin_opt_len,fmin,fmax,f_avg,f_center,frange,frange_rel,frange_rel_min,cs0,p02step
double precision fr1,fr2,fr3
data fr1/25d0/,fr2/2d2/,fr3/2d1/
!					data fr1/25d2/,fr2/2d4/,fr3/2d3/
double precision :: ConfidenceInterval,apprValue,residual,residual_prev,Pol_spl
double precision rmsResidual(0:npoints),c(0:npoints,-1:26),aa(0:npoints),ba(0:npoints),ca(0:npoints),da(0:npoints),ha(0:npoints),ca_err(0:npoints),relCorr_avg2(2,0:npoints)
double precision rmsResidual2(2,0:npoints),aa2(2,0:npoints),ba2(2,0:npoints),ca2(2,0:npoints),da2(2,0:npoints),ha2(2,0:npoints),ca2_err(2,0:npoints)
double precision rmsResidual_bak(0:npoints),corrResidual_bak(0:npoints),c_bak(0:npoints,-1:26),aa_bak(0:npoints),ba_bak(0:npoints),ca_bak(0:npoints),da_bak(0:npoints),ha_bak(0:npoints),relCorr_bak(0:npoints)
double precision avg_first,avg_last,SD_first,SD_last,Tot_err,relCorr,range,max_range,max_range_end,wt_extrap(npoints),parms(1)
double precision, allocatable :: y_appr_opt(:,:),y_err_opt(:,:)
double precision y_avg_opt(npoints),y_SD_opt(npoints)
integer i_start_extrap,i_thrCorr(2),i_thrAngle2,i_max_range_end,i_max_range_end_0
logical init_LinReg,init_wt,extrap_largeAngles
integer :: kStart2(2,0:npoints),kEnd2(2,0:npoints),avg_p2(2,0:npoints),isig2(2,0:npoints),extrap02(2,0:npoints)
integer :: kStart(0:npoints),kEnd(0:npoints),avg_p(0:npoints),isig(0:npoints),extrap0(0:npoints),isig_min,nCorrect,isig_tmp
integer :: kStart_bak(0:npoints),kEnd_bak(0:npoints),avg_p_bak(0:npoints),isig_bak(0:npoints),extrap0_bak(0:npoints),errType_bak(0:npoints)
integer, allocatable :: m2(:,:),m_all(:,:),kStart_all(:,:),kEnd_all(:,:),avg_p_all(:,:),isig_all(:,:),extrap0_all(:,:),errType(:,:)
double precision, allocatable :: c2(:,:,:),c_all(:,:,:),aa_all(:,:),ba_all(:,:),ca_all(:,:),da_all(:,:),ha_all(:,:),relCorr_all(:,:)
integer func,functionType,functionType0,dat,dataType(0:npoints),nDataTypes,ifirst,ilast,fitMode0,fitMode,isig_prev,theta_range_limit(2),theta_range_limit2(2,2),theta_range_limit_bak(2),cur,n_dat(2)
integer splineFit_wt,spl_fit_wt,splineUnc_wt,splineRes_wt,splineCS_wt,spl_CS_wt,geomAvg,mainDevType,devCapType
integer splineDiff_wt,spl_diff_wt,splineUnc_wt_fitted,spl_unc_wt_fitted,splineRes_wt_fitted,spl_res_wt_fitted,splineCS_wt_fitted,spl_CS_wt_fitted,splineSF_wt,spl_SF_wt,geomAvg_fitted,geom_avg_fitted,mainDevType_fitted,mainDevType_fitted_,main_dev_type_fitted,devCapType_fitted,dev_cap_type_fitted
common /fitData/ f,offset,a_opt,b_opt,c_opt,d_opt,h_opt,functionType,ifirst,ilast,leastSquares
integer i_min,i_max
common /Pol_spl_data/ y,wt0,wt0_lo,off,i_min,i_max,m,m_pol_spl_
common /Pol_spl_data2/ r,r_lo,r_err,sum_fact,y_appr,y_err,SSE_wt,maxAbsDev,maxRelDev,n_fit,i_abs,i_rel

integer MA_file,extrap_files
character(1) tab
character(30) header(sz)
character(256) fileName_DCS0,fileName_shapeFn0,suffix_MA,suffix_spline,suffix_extrap,prefix3,prefix3_,suffix3a,fileName_suffix,fileName_DCS_mu,fileName_DCS_mu_tmp,fileName_mu_range,fn,message_prefix

double precision elapsed,elapsed_CPU,timeOfCall,timeOfCall_bak
character(6) dataStr,dataStr_time,dataStr_final

integer npoints_NC,n_reg
parameter(npoints_NC=11)
double precision DCS_int,DCS_integral_avg,DCS_integral_avg2(2),DCS_integral1(-1000:0),DCS_integral_SD,DCS_integral_SD2(2),factor_NC,coef_NC0(npoints_NC),coef_NC(npoints_NC,2),d_theta_NC(2)
! Coefficients of the tenth-order (eleven-point) Newton-Cotes formula:
data coef_NC0/16067d0,106300d0,-48525d0,272400d0,-260550d0,427368d0,-260550d0,272400d0,-48525d0,106300d0,16067d0/

common /th/ theta_deg
common /ref_spl/ ref1,ref1_SF,CS_ref_spline_,spl_diff_wt,spl_unc_wt_fitted,spl_res_wt_fitted,spl_CS_wt_fitted,geom_avg_fitted,main_dev_type_fitted,dev_cap_type_fitted,splineLog,spl_fit_wt,spl_SF_wt
common /DCS_int_data/ coef_NC,d_theta_,np_,n_reg

double precision d_dcs_min,d_dcs_max,dcs_change_min,dcs_change_max,d_dcs_range,d_dcs_diff,dcs_range,mu_avg,mu_opt_cur,d_dcs_range_opt
double precision, allocatable :: d_dcs(:,:),dcs_change(:,:)
integer, save :: type_mu,n_mu_start,n_mu_end,kmax_mu_0,n_fitStart_mu
integer kmax_mu_start,i_start,i_end,ifirst_,ilast_,mode_mu
double precision relDiff_S_int(npoints),relDiff_lmax(npoints),dev(11)
double precision dcs_SD_mu(npoints),dcs_SD_mu1(npoints),dcs_SD_mu2(0:2,npoints),dcs_SD_mu_cur(npoints),dcs_SD_mu_cur1(npoints),dcs_SD_mu_cur2(0:2,npoints),shapeFn_SD_mu(npoints),w_all,w_cur,infl_angle1,infl_angle2,mu_corr_thr,fitEnd_mu_max,fitEnd_mu_max_min
data mu_corr_thr/0.01d0/
integer n_infl,n_mu_start_all,n_mu_end_all,pos
character(1200), allocatable, save :: buffer_mu(:),buffer_mu1(:),buffer_mu2(:,:),buffer_interm1(:)
integer, save :: nBuffer_mu,nBuffer_mu1,nBuffer_mu2(0:2),nBuffer_interm1,n_symmetric(0:1801),i_avg_start_mu,i_avg_end_mu,avg_period_theta,n_theta_mu(2)
character(256) :: empty_file_name=''
integer :: nWriteAttempts_max=20
logical avg,largeCorr,skipInitialErrors
!double precision :: avg_half_width_mu=30d0

double precision median,quickMedian,wt_mu
double precision, allocatable, save :: mu(:,:)

double precision spline_theta_end,splIntRatio2_tmp(2),spline_theta2_tmp(2),splineIntWidth_min2_tmp,splineIntWidth_max2_tmp,err_rms_tmp(5),err_max_tmp(5),err_tot_tmp,coef_tmp(-1:452,-1:450),SSE_wt_tmp,SSE_tmp
integer nSplInt2_tmp,n_fitted_tmp

integer(8) CS_DCS_timestamp(2)
double precision join(3)
character(30) CS_DCS_timestamp_header(2),CS_DCS_timestamp_format(2),insert_header(5),insert_format(5)
integer buffer_size
common /insert_values/ CS_DCS_timestamp,join,insert_header,insert_format,buffer_size

CS_DCS_timestamp_header(1:2)=insert_header(1:2)
CS_DCS_timestamp_format(1:2)=insert_format(1:2)

d_theta_=d_theta
np_=np
factor_NC=5d0/299376d0
n_smallAngleFractEndpoint=1
smallAngleFraction_final=0d0
smallAngleFractEndpoint=0d0

m_pol_spl_=m_pol_spl

spl_diff_wt=splineDiff_wt
spl_unc_wt_fitted=splineUnc_wt_fitted
spl_res_wt_fitted=splineRes_wt_fitted
geom_avg_fitted=geomAvg_fitted
main_dev_type_fitted=mainDevType_fitted
dev_cap_type_fitted=devCapType_fitted
spl_SF_wt=splineSF_wt

if (iabs(splineExt_fitted)<2) then
	smallAngleExtrap=.true.
else
	smallAngleExtrap=.false.
end if

do i=1,npoints
	theta_deg(i)=theta(i)*18d1/pi
	x_spline(i,1)=theta(i)
	x_spline(i,2)=-dcos(theta(i))
	if (theta(i)>0d0) then
		if (theta_deg(i)>=1d-2) then
			x_spline(i,3)=dlog(0.5d0*(1-dcos(theta(i))))
		else
			x_spline(i,3)=dlog(0.25d0*theta(i)**2)
		end if
	end if
	sin2(i,1)=dsin(0.5d0*theta(i))**2
	sin2(i,2)=dsin(0.5d0*(pi-theta(i)))**2
	sine(i)=dsin(theta(i))
end do

do i=1,npoints
	if (theta_deg(i)>dabs(spline_theta_max_thr)+1d-7) exit
end do
ifirst3=i
do i=ifirst3,npoints
	if (theta_deg(i)>0.5d0*(180d0+dabs(spline_theta_max_thr))+1d-7) exit
end do
ifirst4=i

do i=npoints,1,-1
	if (theta_deg(i)<=thrAngle_extrap(2)+1d-7) exit
end do
i_thrAngle2=i
do i=npoints,1,-1
	if (theta_deg(i)<=start_extrap+1d-7) exit
end do
i_start_extrap=i

if (stopOnError) then
	n_theta_mu(1:2)=0
	do i=npoints,1,-1
		if (theta_deg(i)<=dabs(theta_mu)+1d-12) exit
	end do
	if (i>=1) then
		if (theta_deg(i)>=90d0-1d-12) then
			if (theta_mu>0d0) n_theta_mu(2)=i
			do j=1,i
				if (theta_deg(j)>=180d0-theta_deg(i)-1d-7) exit
			end do
			if (j<=i) then
				if (MA_period_theta_mu<=0) MA_period_theta_mu=i-j+1
				if (theta_deg(j)<=90d0+1d-12.and.theta_mu>0d0) n_theta_mu(1)=j
			end if
		end if
	end if
	if (MA_period_theta_mu<=0) MA_period_theta_mu=1
end if

leastSquares=.true.

call SetStartTime(1)
timeOfCall=0d0

if (fitMode0/=0) then
	nmax=npoints
	n_reg=1
	if (np(2)>1) n_reg=2
	do i=1,n_reg
		d_theta_NC(i)=factor_NC*d_theta(i)
		do n=1,npoints_NC
			coef_NC(n,i)=coef_NC0(n)*d_theta_NC(i)
		end do
	end do
else
	nmax=0
end if

if (shift_k_mode_CS==1) then
	fitRange_CS=fitRange_CS0
	if (fitRange_CS0==3) fitRange_CS=1
end if
shift_k_max_CS=shift_k_max_CS0
if (shift_k_mode_CS==1) shift_k_max_CS=min(shift_k_max_CS0,idnint(shift_k_max_ratio*nFitPoints(Nfit_CS,kmax_tot1,2)))
fitRange_CS=fitRange_CS0

if (fitMode0/=0) then
	shift_k_max_DCS=shift_k_max_DCS0
	if (shift_k_mode_DCS==1) shift_k_max_DCS=min(shift_k_max_DCS0,idnint(shift_k_max_ratio*nFitPoints(Nfit_DCS,kmax_tot1,2)))
else
	shift_k_max_DCS=-1
	shift_k_max2_DCS=-1
end if
fitRange_DCS=fitRange_DCS0

if (stopOnError.and.fitMode0/=0) then
	buffer_size=max0(shift_k_max_DCS,shift_k_max2_DCS)+2
	if (allocated(buffer_mu)) then
		deallocate(buffer_mu,buffer_mu1,buffer_mu2)
		if (allocated(buffer_interm1)) deallocate(buffer_interm1)
	end if
	allocate(buffer_mu(0:buffer_size))
	allocate(buffer_mu1(0:buffer_size))
	allocate(buffer_mu2(0:2,0:buffer_size))
	if (output_interm1/=0) allocate(buffer_interm1(0:buffer_size))
end if

do fitMode=0,fitMode0,sign(max(iabs(fitMode0),1),fitMode0) ! CS and DCS (or SF)
	if (fitMode==0) then
		Npasses=Npasses_CS
		shift_k_mode=shift_k_mode_CS
		fitRegionRatio=fitRegionRatio_CS
		fitRange=fitRange_CS
		Nfit_=Nfit_CS
		shift_k_max=shift_k_max_CS
		shift_k_max2=shift_k_max2_CS
	else
		Npasses=Npasses_DCS
		shift_k_mode=shift_k_mode_DCS
		fitRegionRatio=fitRegionRatio_DCS
		fitRange=fitRange_DCS
		Nfit_=Nfit_DCS
		shift_k_max=shift_k_max_DCS
		shift_k_max2=shift_k_max2_DCS
	end if
	if (shift_k_mode==1) cycle
	n_all=idnint(kmax_tot1*fitRegionRatio)
	n1=nFitPoints(Nfit_,kmax_tot1,fitRange)
	if (shift_k_max>n_all-n1) then
		if (fitMode==0) then
			print '(A)', 'Error in BREMS_FIT (subroutine FIT): the requested number of fitting intervals of the CS is too large.'
		else
			print '(A)', 'Error in BREMS_FIT (subroutine FIT): the requested number of fitting intervals of the DCS is too large.'
		end if
		print *
		stop
	end if
	if (Npasses==2.and.shift_k_max2>kmax_tot1-n_all) then
		if (fitMode==0) then
			print '(A)', 'Error in BREMS_FIT (subroutine FIT): the requested number of fitting intervals of the CS during the second pass is too large.'
		else
			print '(A)', 'Error in BREMS_FIT (subroutine FIT): the requested number of fitting intervals of the DCS during the second pass is too large.'
		end if
		print *
		stop
	end if
	kstart_last=kmax_tot1-n1+1
	kstart_step=0d0
	if (shift_k_max>0) kstart_step=dble(n_all-n1)/shift_k_max
	if (fitMode==0) then
		kstart_last_CS=kstart_last
		kstart_step_CS=kstart_step
	else
		kstart_last_DCS=kstart_last
		kstart_step_DCS=kstart_step
	end if
end do

shift_k_max_max=max(shift_k_max_CS,shift_k_max_DCS)
if (Npasses_CS==2) shift_k_max_max=max(shift_k_max_max,shift_k_max2_CS)
if (fitMode0/=0.and.Npasses_DCS==2) shift_k_max_max=max(shift_k_max_max,shift_k_max2_DCS)
allocate(rmsMovingAvgErr_all(-shift_k_max_max:0,0:nmax))
allocate(rmsResidual_all(-shift_k_max_max:0,0:nmax))
allocate(corrResidual_all(-shift_k_max_max:0,0:nmax))
allocate(range_all(-shift_k_max_max:0,0:nmax))
allocate(rel_range_all(-shift_k_max_max:0,0:nmax))
allocate(term0(-shift_k_max_max:0,0:nmax))
allocate(term(-shift_k_max_max:0,0:nmax))
allocate(term_bak(-shift_k_max_max:0,0:nmax))
allocate(c_err(-shift_k_max_max:0,0:nmax))
allocate(c_err_bak(0:nmax))
allocate(c_err2_all(-shift_k_max_max:0,0:nmax))
allocate(kStart_all(-shift_k_max_max:0,0:nmax))
allocate(kEnd_all(-shift_k_max_max:0,0:nmax))
allocate(avg_p_all(-shift_k_max_max:0,0:nmax))
allocate(isig_all(-shift_k_max_max:0,0:nmax))
allocate(extrap0_all(-shift_k_max_max:0,0:nmax))
allocate(ca_all(-shift_k_max_max:0,0:nmax))
allocate(m_all(-shift_k_max_max:0,0:nmax))
allocate(c_all(-shift_k_max_max:0,0:nmax,-1:26))
allocate(m2(2,0:nmax))
allocate(c2(2,0:nmax,-1:26))
wt0=1d0
wt0_lo=0d0
allocate(aa_all(-shift_k_max_max:0,0:nmax))
allocate(ba_all(-shift_k_max_max:0,0:nmax))
allocate(da_all(-shift_k_max_max:0,0:nmax))
allocate(ha_all(-shift_k_max_max:0,0:nmax))
allocate(relCorr_all(-shift_k_max_max:0,0:nmax))
allocate(errType(-shift_k_max_max:0,0:nmax))
if (nmax>0) then
	allocate(wt(-shift_k_max_max:0,nmax))
	allocate(wt_bak(-shift_k_max_max:0,nmax))
end if
ier=0

if (fitMode0>0.and.npoints>=181) then
	addDCSintegral=(theta_deg(1)<1d-6.and.theta_deg(npoints)>180d0-1d-6)
	if (addDCSintegral) then
		if (theta(2)-theta(1)>1.000001d0*pi/18d1.or.theta(npoints)-theta(npoints-1)>1.000001d0*pi/18d1) addDCSintegral=.false.
	end if
else
	addDCSintegral=.false.
end if
if (addDCSintegral) then
	spl_CS_wt=splineCS_wt
	spl_CS_wt_fitted=splineCS_wt_fitted
else
	spl_CS_wt=0
	spl_CS_wt_fitted=0
end if

fitFunc_DCS=iabs(fitFunc_DCS0)

if (stopOnError) then ! The initial call to Fit
	tol1=tol(1)
	dcs_MA(1:kmax_tot1,0)=dcs(1:kmax_tot1,0) ! kmax_tot1=kmax_tot0, because stopOnError=.true. 
	if (avg_period_min_CS>=0) then
		avg_period=max(iabs(avg_period_min_CS),1)
		if (avg_period_min_CS==0.and.kmax_tot1>=80) avg_period=5
		if (avg_period>1) then
			do i=kmax_tot1,2,-1 ! kmax_tot1=kmax_tot0, because stopOnError=.true. 
				do j=i-1,i-avg_period+1,-1
					if (j>0) then
						dcs_MA(i,0)=dcs_MA(i,0)+dcs_MA(j,0)
					else
						dcs_MA(i,0)=dcs_MA(i,0)+dcs_MA(1,0)
					end if
				end do
				dcs_MA(i,0)=dcs_MA(i,0)/avg_period
			end do
		end if
	end if
	dcs_MA(1:kmax_tot1,1:npoints)=dcs(1:kmax_tot1,1:npoints)
	if (avg_period_min_DCS>=0) then
		avg_period=max(iabs(avg_period_min_DCS),1)
		if (avg_period_min_DCS==0.and.kmax_tot1>=80) avg_period=5
		if (avg_period>1) then
			do n=1,npoints
				do i=kmax_tot1,2,-1 ! kmax_tot1=kmax_tot0, because stopOnError=.true. 
					do j=i-1,i-avg_period+1,-1
						if (j>0) then
							dcs_MA(i,n)=dcs_MA(i,n)+dcs_MA(j,n)
						else
							dcs_MA(i,n)=dcs_MA(i,n)+dcs_MA(1,n)
						end if
					end do
					dcs_MA(i,n)=dcs_MA(i,n)/avg_period
				end do
			end do
			if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
				avg_period_min_DCS=-avg_period
				avg_period_max_DCS=-avg_period
			end if
		end if
	else
		avg_period=-avg_period_min_DCS
	end if
	n_symmetric(0:npoints)=0
	do n=1,npoints
		if (n_symmetric(n)/=0) cycle
		n_symmetric(n)=n
		if (theta_deg(n)>90d0+1d-12) cycle
		do i=n+1,npoints
			if (theta_deg(i)<180d0-theta_deg(n)-1d-12) cycle
			if (theta_deg(i)>180d0-theta_deg(n)+1d-12) exit
			n_symmetric(n)=i
			exit
		end do
		if (n_symmetric(n)>n) n_symmetric(i)=n
	end do
	start_angle_mu_bak=start_angle_mu
	end_angle_mu_bak=end_angle_mu
	if (allocated(dcs_MA_bak)) deallocate(dcs_MA_bak)
	allocate(dcs_MA_bak(kmax_tot1,0:npoints))
	dcs_MA_bak(1:kmax_tot1,0:npoints)=dcs_MA(1:kmax_tot1,0:npoints)
	if (firstStage==3) then ! display the values of avg_period_min_CS and avg_period_min_DCS
		avg_period_min=max(iabs(avg_period_min_CS),1)
		if (avg_period_min_CS==0.and.kmax_tot1>=80) avg_period_min=5
		call SaveCurTime()
		print '(''avg_period_min_CS = '',i5)', avg_period_min
		avg_period_min=max(iabs(avg_period_min_DCS),1)
		if (avg_period_min_DCS==0.and.kmax_tot1>=80) avg_period_min=5
		print '(''avg_period_min_DCS ='',i5)', avg_period_min
		print *
		call AdjustStartTime()
	end if
end if
100 continue
if (stopOnError) then ! The initial call to Fit
	start_angle_mu=start_angle_mu_bak
	end_angle_mu=end_angle_mu_bak
	n_mu_start=npoints+1
	n_mu_end=1
	type_mu=1
	nTries_mu=0
	dcs_SD_mu(1:npoints)=-1d0
	shapeFn_SD_mu(1:npoints)=-1d0
	i_avg_start_mu=0
	i_avg_end_mu=0
	avg_period_theta=1
	extrap01=0
	extrap00=0
	nSplInt0=-2
	spline_theta0=-1d0
	splIntRatio0=0d0
	splineIntWidth_min0=0d0
	splineIntWidth_max0=0d0
	splineRef0=-1
	splineArg0=0
	splineLog0=0
	if (allocated(SF_extrap)) deallocate(SF_extrap)
	allocate(SF_extrap(kmax_tot1,0:nmax))
	do i=1,kmax_tot1
		SF_extrap(i,0:nmax)=dcs_MA(i,0:nmax)/dcs_MA(i,0)
	end do
	if (fitMode0/=0) then
		if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
			timeOfCall_bak=timeOfCall
			timeOfCall=1d8
			dcs(1:kmax_tot1,1:npoints)=dcs_MA(1:kmax_tot1,1:npoints) ! kmax_tot1=kmax_tot0, because stopOnError=.true.
			call SaveCurTime()
			print '(A)', 'Performing the angular spline fitting of the partial-wave DCS...'
			print *
			call AdjustStartTime()
			call SplineFitting0_range(kmax_tot1,1,kmax_tot0,kmax_spline,splineExt,x_spline,npoints,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,relRange_thr,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,spline_theta0,&
				splIntRatio0,splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,spl_CS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,ref(1:npoints,0:4:2),theta_deg,dcs,dcs_MA(1:kmax_tot0,0),dcs_smoothed,SF_extrap,nSplInt0,&
				splineRef0,splineArg0,splineLog0,coef,splineIntWidth_min0,splineIntWidth_max0,spline_theta_max_thr,max_min_ratio_thr,relErr_tol_spl,extrap01,extrap00,timeOfCall)
			timeOfCall=timeOfCall_bak
			maxRelDev_spl_checked(1:kmax_tot0)=.false.
			maxRelDev_spline=0d0
			do n=1,npoints
				tmp=dabs(dcs(kmax_spline,n)/dcs_MA_bak(kmax_spline,n)-1d0)
				if (tmp>maxRelDev_spline) maxRelDev_spline=tmp
			end do
			maxRelDev_spl_checked(kmax_spline)=.true.
		else
			dcs_smoothed(1:kmax_tot1,1:npoints)=dcs_MA(1:kmax_tot1,1:npoints)
		end if
	end if
end if

if (fitMode0/=0) then
	if (.not.allocated(SF)) allocate(SF(kmax_tot1,npoints))
	do i=1,kmax_tot1
		do n=1,npoints
			SF(i,n)=dcs(i,n)/dcs(i,0)
		end do
	end do
	ref(1:npoints,5)=SF_extrap(kmax_tot1,1:npoints)
	ref(1:npoints,6)=dcs(kmax_tot1,1:npoints)
end if

tab=char(9)
if (stopOnError.and.createFiles.and.fitMode0/=0.and.(MA_file/=0.and.avg_period>1.or.extrap_files/=0.and.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0)) then
	if (avg_period<=1) then
		header(1)='kmax=1'
	else if (avg_period==2) then
		header(1)='kmax=0.5'
	else if (avg_period==3) then
		header(1)='kmax=0'
	else
		i=1-(avg_period-1)/2
		header(2)=''
		if (mod(avg_period,2)==0) header(2)='.5'
		if (-i<10) then
			write(header(1),'(''kmax=-'',I1,A)') -i,trim(header(2))
		else if (-i<100) then
			write(header(1),'(''kmax=-'',I2,A)') -i,trim(header(2))
		else if (-i<1000) then
			write(header(1),'(''kmax=-'',I3,A)') -i,trim(header(2))
		else
			write(header(1),'(''kmax=-'',I4,A)') -i,trim(header(2))
		end if
	end if
	do i=2,min(kmax_tot1,9)
		write(header(i),'(''kmax='',I1)') i
	end do
	do i=10,min(kmax_tot1,99)
		write(header(i),'(''kmax='',I2)') i
	end do
	do i=100,min(kmax_tot1,999)
		write(header(i),'(''kmax='',I3)') i
	end do
	do i=1000,kmax_tot1
		write(header(i),'(''kmax='',I4)') i
	end do
	if (createFiles.and.MA_file/=0.and.avg_period>1) then
		open(11,file=trim(prefix3)//trim(fileName_DCS0)//trim(suffix_MA)//trim(suffix3a)//'.txt')
		write(11,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,kmax_tot1)
		do n=1,npoints
			write(11,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs_MA(i,n),i=1,kmax_tot1)
		end do
		close(11)
	end if
	if (createFiles.and.extrap_files/=0.and.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
		open(11,file=trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
		open(12,file=trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
		if (splineExt/=0) then
			open(13,file=trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
			open(14,file=trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
		end if
		do n=11,14
			if (n<=12.or.splineExt/=0.and.n>=13) write(n,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,kmax_tot1)
		end do
		do n=1,npoints
			write(11,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs_smoothed(i,n),i=1,kmax_tot1)
			write(12,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs_smoothed(i,n)/dcs_MA(i,0),i=1,kmax_tot1)
		end do
		close(11)
		close(12)
		if (splineExt/=0) then
			do n=1,npoints
				write(13,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs(i,n),i=1,kmax_tot1)
				write(14,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,SF_extrap(i,n),i=1,kmax_tot1)
			end do
			close(13)
			close(14)
		end if
	end if
end if

if (fitRef_mu(type_mu)==-2) then
	fitRef_start=0
	fitRef_end=2
else if (fitRef_mu(type_mu)==-1) then
	fitRef_start=0
	fitRef_end=1
else if (fitRef_mu(type_mu)<=2) then
	fitRef_start=fitRef_mu(type_mu)
	fitRef_end=fitRef_mu(type_mu)
else if (fitRef_mu(type_mu)==3) then
	fitRef_start=1
	fitRef_end=2
else if (fitRef_mu(type_mu)==4) then
	fitRef_start=0
	fitRef_end=2
end if

splineRef_fitted_init(0:3)=splineRef_fitted(0:3)
spline_theta_min_fitted_init(1:2)=spline_theta_min_fitted(1:2)
spline_theta_max_fitted_init(1:2)=spline_theta_max_fitted(1:2)
n_spline_theta_min_fitted_init=n_spline_theta_min_fitted
n_spline_theta_max_fitted_init=n_spline_theta_max_fitted

if ((thr_range_mu(1)<=180d0+1d-12.or.thr_range_mu(2)<=180d0+1d-12).and.stopOnError.and.iabs(fit_SF_DCS0)>=2.and.n_mu_end<=n_mu_start.and.fitMode0/=0) then

	infl_angle1=0d0
	infl_angle2=0d0
	n_mu_start_all=npoints+1
	n_mu_end_all=0
	w_all=0d0
	d_dcs_range_opt=1d0
	avg_period=max(iabs(avg_period_min_DCS),1)
	if (avg_period_min_DCS==0.and.kmax_tot0>=80) avg_period=5
	kmax_mu_0=kmax_tot0*kmax_ratio_mu
	if (kmax_mu_0<avg_period+2) then
		kmax_mu_0=avg_period+2
	else if (kmax_mu_0>kmax_tot0-avg_period-1) then
		kmax_mu_0=kmax_tot0-avg_period-1
	end if
	kmax_mu_start=kmax_tot0-nFitPoints(0,kmax_tot0,2)+1
	call InflectionCheck(dcs(kmax_mu_0,1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,1,1,1d2,n_infl,-1d-5,dcs(kmax_mu_0,1:npoints),max_min_ratio_thr,1,2,0)
	if (n_infl<=npoints) infl_angle1=theta_deg(n_infl-1)
	call InflectionCheck(dcs(kmax_tot0,1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,1,1,1d2,n_infl,-1d-5,dcs(kmax_tot0,1:npoints),max_min_ratio_thr,1,2,0)
	if (n_infl<=npoints) infl_angle2=theta_deg(n_infl-1)
	n_fitStart_mu=1

	if (infl_angle1>0d0.or.infl_angle2>0d0) then

		if (start_angle_mu>=0d0.and.start_angle_mu<180d0) then
			do i=npoints,1,-1
				if (theta_deg(i)<start_angle_mu+1d-7) exit
			end do
			n_mu_start=i
			i_start=n_mu_start
			i_end=n_mu_start
		end if
		if (end_angle_mu>0d0.and.end_angle_mu<=180d0+1d-12) then
			do i=1,npoints
				if (theta_deg(i)>end_angle_mu-1d-7) exit
			end do
			n_mu_end=i
			j_start=n_mu_end
			j_end=n_mu_end
		end if
		w=0d0
		if (n_mu_end>n_mu_start) then
			call SaveCurTime()
			if (n_mu_end<n_mu_start+2) then
				print '(A)', 'The requested angular interval for calculation of the scale factor mu = (DCS(kmax) - DCS(K'')) / (DCS(K) - DCS(K'')) is too narrow. This interval will be calculated using parameters "thr_range_mu" and "tol_mu".'
				print *
				n_mu_start=npoints+1
				n_mu_end=1
			else
				w=theta_deg(n_mu_end)-theta_deg(n_mu_start)
				print '(''The angular interval where the scale factor mu = (DCS(kmax) - DCS(K'''')) / (DCS(K) - DCS(K'''')) will be calculated: '',F6.2,'' <= theta <= '',F6.2''.'')', theta_deg(n_mu_start), theta_deg(n_mu_end)
			end if
			call AdjustStartTime()
		end if
		if (n_mu_start>npoints) then
			i_start=2
			i_end=npoints-1
		end if
		if (n_mu_end<=1) then
			j_start=i_start+1
			j_end=npoints
		end if
		allocate(d_dcs(kmax_mu_0:kmax_tot0,npoints),dcs_change(kmax_mu_0:kmax_tot0,npoints))
		do i=1,npoints
			d_dcs(kmax_mu_0,i)=(dcs(kmax_mu_0,i)-dcs(kmax_mu_0-avg_period,i))/avg_period
			d_dcs_min=d_dcs(kmax_mu_0,i)
			d_dcs_max=d_dcs_min
			dcs_change(kmax_mu_0,i)=0d0
			dcs_change_min=0d0
			dcs_change_max=0d0
			do m=kmax_mu_0+1,kmax_tot0
				d_dcs(m,i)=(dcs(m,i)-dcs(m-avg_period,i))/avg_period
				if (d_dcs(m,i)<d_dcs_min) then
					d_dcs_min=d_dcs(m,i)
				else if (d_dcs(m,i)>d_dcs_max) then
					d_dcs_max=d_dcs(m,i)
				end if
				dcs_change(m,i)=dcs(m,i)-dcs(kmax_mu_0,i)
				if (dcs_change(m,i)<dcs_change_min) then
					dcs_change_min=dcs_change(m,i)
				else if (dcs_change(m,i)>dcs_change_max) then
					dcs_change_max=dcs_change(m,i)
				end if
			end do
			d_dcs_range=d_dcs_max-d_dcs_min
			dcs_range=dcs_change_max-dcs_change_min
			do m=kmax_mu_0,kmax_tot0
				d_dcs(m,i)=d_dcs(m,i)/d_dcs_range
				dcs_change(m,i)=dcs_change(m,i)/dcs_range
			end do
		end do
		d_dcs_range_opt=0d0
		call GetElapsedTime(1,elapsed,elapsed_CPU)
		timeOfCall_bak=elapsed_CPU
		timeOfCall=elapsed_CPU
		do i=i_start,i_end
			do j=max(i+1,j_start),j_end
				w_cur=theta_deg(j)-theta_deg(i)
				if (w_cur<dmin1(thr_range_mu(1),thr_range_mu(2))-1d-12) cycle
				d_dcs_range=0d0
				do m=kmax_mu_0+1,kmax_tot0
					if (.not.ieee_is_finite(d_dcs(m,i))) exit
					call GetElapsedTime(1,elapsed,elapsed_CPU)
					if (timeOfCall>=0d0.and.elapsed_CPU-timeOfCall>=5d0) then
						call SaveCurTime()
						print '(A)', 'Locating the widest angular interval corresponding to approximately constant scale factor "mu"...'
						print *
						call AdjustStartTime()
						timeOfCall_bak=elapsed_CPU
						timeOfCall=-1d0
					end if
					d_dcs_min=d_dcs(m,i)
					d_dcs_max=d_dcs_min
					dcs_change_min=dcs_change(m,i)
					dcs_change_max=dcs_change_min
					do n=i+1,j
						if (.not.ieee_is_finite(d_dcs(m,n))) exit
						if (d_dcs(m,n)<d_dcs_min) then
							d_dcs_min=d_dcs(m,n)
						else if (d_dcs(m,n)>d_dcs_max) then
							d_dcs_max=d_dcs(m,n)
						end if
						if (dcs_change(m,n)<dcs_change_min) then
							dcs_change_min=dcs_change(m,n)
						else if (dcs_change(m,n)>dcs_change_max) then
							dcs_change_max=dcs_change(m,n)
						end if
					end do
					if (n<=j) exit
					d_dcs_diff=d_dcs_max-d_dcs_min
					if (d_dcs_diff>dabs(d_dcs_range)) then
						d_dcs_range=d_dcs_diff
						if (dcs_change_max<-dcs_change_min) d_dcs_range=-d_dcs_range
					end if
				end do
				if (m<=kmax_tot0) cycle
				if (d_dcs_range>0d0.and.w_cur<thr_range_mu(1)-1d-12.or.d_dcs_range<=0d0.and.w_cur<thr_range_mu(2)-1d-12) cycle
				if (w_cur>w-1d-12.and.&
					(d_dcs_range>0d0.and.d_dcs_range<tol_mu(1).and.theta_deg(i)/w_cur<=tol_range_ratio_mu(1).or.&
					 d_dcs_range<=0d0.and.-d_dcs_range<tol_mu(2).and.(18d1-theta_deg(j))/w_cur<=tol_range_ratio_mu(2))) then
					n_mu_start=i
					n_mu_end=j
					w=theta_deg(j)-theta_deg(i)
					d_dcs_range_opt=d_dcs_range
				else if (d_dcs_range_opt==0d0.or.n_mu_end<=n_mu_start.and.dabs(d_dcs_range)<dabs(d_dcs_range_opt)) then
					n_mu_start_all=i
					n_mu_end_all=j
					w_all=theta_deg(j)-theta_deg(i)
					d_dcs_range_opt=d_dcs_range
				end if
			end do
		end do
		timeOfCall=timeOfCall_bak
		if (n_mu_end>n_mu_start) then
			n_mu_start_all=n_mu_start
			n_mu_end_all=n_mu_end
			w_all=w
		end if
		deallocate(d_dcs)
		deallocate(dcs_change)
		if (w<=0d0) then
			if (iabs(fit_SF_DCS0)==3) fit_SF_DCS0=2
			n_mu_start=npoints+1
			n_mu_end=1
		else if (iabs(fit_SF_DCS0)==3.and.(d_dcs_range_opt<=0d0.or.n_mu_end==npoints)) then
			fit_SF_DCS0=2
		end if

		nTries_mu=1
		if (n_mu_end_all>n_mu_start_all) then
			if (d_dcs_range_opt>0d0) then
				type_mu=1 ! the PW DCS is an increasing function of kmax
				if (fitStartOffset_mu/w_all>tol_range_ratio_mu(1)) fitStartOffset_mu=w_all*tol_range_ratio_mu(1)
				fitStart_mu=theta_deg(n_mu_start_all)+fitStartOffset_mu
				avg_period_theta=-MA_period_theta_mu
			else
				type_mu=2 ! the PW DCS is a decreasing function of kmax
				if (fitEndOffset_mu_max/w_all>tol_range_ratio_mu(2)) then
					fit_end_offset_mu=fitEndOffset_mu_max
					fitEndOffset_mu_max=w_all*tol_range_ratio_mu(2)
					fitEndOffset_mu_min=fitEndOffset_mu_min-(fit_end_offset_mu-fitEndOffset_mu_max)
					if (fitEndOffset_mu_min<0d0) fitEndOffset_mu_min=0d0
					if (fitEndOffset_mu_min==fitEndOffset_mu_max) n_fitEndOffset_mu=1
				end if
				if (fitEndOffset_mu0_max/w_all>tol_range_ratio_mu(2)) then
					fit_end_offset_mu=fitEndOffset_mu0_max
					fitEndOffset_mu0_max=w_all*tol_range_ratio_mu(2)
					fitEndOffset_mu0_min=fitEndOffset_mu0_min-(fit_end_offset_mu-fitEndOffset_mu0_max)
					if (fitEndOffset_mu0_min<0d0) fitEndOffset_mu0_min=0d0
					if (fitEndOffset_mu0_min==fitEndOffset_mu0_max) n_fitEndOffset_mu=1
				end if
				if (n_fitEndOffset_mu==1) then
					fitEndOffset_mu_max=fitEndOffset_mu_min
					fitEndOffset_mu0_max=fitEndOffset_mu0_min
				end if
				if (fitStart_mu<=theta_deg(n_mu_start_all)+1d-7) fitStart_mu=theta_deg(n_mu_start_all)
				nTries_mu=n_fitEndOffset_mu
				avg_period_theta=MA_period_theta_mu
			end if
			do i=1,npoints
				if (theta_deg(i)>=dabs(fitStart_mu)-1d-7) exit
			end do
			n_fitStart_mu=i
		end if

		mu_ref=0d0
		if (n_mu_end>n_mu_start) then
			call SaveCurTime()
			if (i_end>i_start.or.j_end>j_start) print '(''The angular interval where the scale factor mu = (DCS(kmax) - DCS(K'''')) / (DCS(K) - DCS(K'''')) is approximately independent of the angle: '',F6.2,'' <= theta <= '',F6.2''.'')', theta_deg(n_mu_start), theta_deg(n_mu_end)
			if (d_dcs_range_opt<=0d0.and.(18d1-theta_deg(n_mu_end)-1d-12)/w>tol_range_ratio_mu(2)) then
				print '(A)', 'The "mu correction" of the partial-wave DCS will not be applied, because the endpoint of the angular interval of constant mu is too small.'
				call AdjustStartTime()
			else if (d_dcs_range_opt>0d0.and.(theta_deg(n_mu_start)-1d-12)/w>tol_range_ratio_mu(1)) then
				print '(A)', 'The "mu correction" of the partial-wave DCS will not be applied, because the starting point of the angular interval of constant mu is too large.'
				call AdjustStartTime()
			else if (mu0==0d0) then
				call AdjustStartTime()
				if (allocated(mu)) deallocate(mu)
				allocate(mu(npoints,0:kmax_tot0))
				do i=n_mu_start,n_mu_end
					call FitInfo0(dcs(1:kmax_tot0,i),kmax_mu_start,kmax_tot0,avg_period,cs0,f,tmp)
					dcs_range=f(kmax_tot0)
					do n=kmax_mu_start,kmax_tot0
						mu(i,n)=f(n)/dcs_range
					end do
				end do
				call Extrap_mu(kmax_mu_start,kmax_tot0,kmax_tot0,n_mu_start,n_mu_end,npoints,mu,mu_ref,ier)
				if (ier==0) then
					if (type_mu==2) then
						i_start=n_mu_start
						i_end=npoints
					else
						i_start=1
						i_end=n_mu_end
					end if
					maxRelDev=0d0
					do i=i_start,i_end
						tmp=(dcs(kmax_mu_start,i)+mu_ref*(dcs(kmax_tot0,i)-dcs(kmax_mu_start,i)))/dcs(kmax_tot0,i)-1d0
						if (dabs(tmp)>dabs(maxRelDev)) maxRelDev=tmp
					end do
					if (dabs(maxRelDev)<mu_corr_thr) then
						call SaveCurTime()
						print '(''The maximum relative change of the DCS due to the "mu correction" using the stretched-exponential extrapolation of the scale factor mu(kmax) is equal to maxRelChange ='',1pE11.3,''.'')', maxRelDev
						print '(''The mu correction of the partial-wave DCS will not be applied, because |maxRelChange| < '',F7.5,''.'')', mu_corr_thr
						call AdjustStartTime()
						n_mu_start=npoints+1
						n_mu_end=1
						mu0=mu_ref
					end if
				end if
			end if
			call SaveCurTime()
			print *
			call AdjustStartTime()
		end if

		if (createFiles.and.output_mu/=0) then
			fileName_DCS_mu_tmp=fileName_DCS_mu
			if (i_data==1) then
				fileName_mu_range=trim(prefix3_)//'mu_range.txt'
			else
				fileName_mu_range=trim(prefix3_)//'mu_range+.txt'
			end if
		else
			fileName_DCS_mu_tmp=''
			fileName_mu_range=''
		end if
		mu_avg=0d0
		nBuffer_mu=0
		fitRef_mu_tmp(type_mu)=fitRef_mu(type_mu)
		10 continue
		mu_opt=0d0
		if (mu_ref<=1d0.or.mu_ref>dabs(mu_ref_max).or.mu0/=0d0.or.fitRef_start==fitRef_end) then
			if (mu0/=0d0) then
				message_prefix='[Fixed mu]'
				fit_end_offset_mu_min=fitEndOffset_mu0_min
				fit_end_offset_mu_max=fitEndOffset_mu0_max
			else
				message_prefix='[Minimization of |DCS_ext - DCS_mu|]'
				fit_end_offset_mu_min=fitEndOffset_mu_min
				fit_end_offset_mu_max=fitEndOffset_mu_max
			end if
			call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,d_dcs_range_opt,type_mu,OF_type_mu,0,fitRef_mu_tmp,fitRef_mu_opt,fitLog_mu,fitLog_mu_opt,tol_corr_mu,&
				nTries_mu,fit_end_offset_mu_min,fit_end_offset_mu_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min(type_mu),fitDegree_mu_max(type_mu),fitDegree_mu,npoints,0,0,dcs_fitted,&
				kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot0,tol_range_ratio_mu,mu_avg,mu0,mu_opt,verbosity_mu,&
				ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu,dcs_SD_mu,dcs_SD_mu,fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu,nBuffer_mu,.true.,.false.,message_prefix)
		else ! determine fitRef by comparison with the mu-corrected DCS corresponding to a fixed reference value of mu
			nBuffer_mu1=0
			message_prefix='[Fixed reference mu]'
			nTries_mu1=nTries_mu
			dcs_SD_mu1(1:npoints)=-1d0
			call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,d_dcs_range_opt,type_mu,OF_type_mu,0,fitRef_mu,fitRef_mu_opt1,fitLog_mu,fitLog_mu_opt1,tol_corr_mu,&
				nTries_mu1,fitEndOffset_mu0_min,fitEndOffset_mu0_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min(type_mu),fitDegree_mu_max(type_mu),fitDegree_mu1,npoints,0,0,dcs_fitted,&
				kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot0,tol_range_ratio_mu,mu_avg,mu_ref,mu_opt,verbosity_mu,&
				ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu1,dcs_SD_mu1,dcs_SD_mu1,fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu1,nBuffer_mu1,.true.,.false.,message_prefix)
			if (nTries_mu1==0) then
				mu_ref=0d0
				goto 10
			end if
			nTries_mu1=nTries_mu
			do fitRef=fitRef_start,fitRef_end
				if (fitRef_mu(type_mu)==-2.and.fitRef==1) cycle
				fitRef_mu_tmp(type_mu)=fitRef
				mu_opt2(fitRef)=0d0
				nTries_mu2(fitRef)=nTries_mu1
				dcs_SD_mu_cur2(fitRef,1:npoints)=0d0
				dcs_SD_mu2(fitRef,1:npoints)=-1d0
				nBuffer_mu2(fitRef)=0
				write(message_prefix,'(''[Minimization of |DCS_ext - DCS_mu|, fitRef = '',i1,'']'')') fitRef
				call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,d_dcs_range_opt,type_mu,OF_type_mu,0,fitRef_mu_tmp,fitRef_mu_opt2,fitLog_mu,fitLog_mu_opt2(fitRef),tol_corr_mu,&
					nTries_mu2(fitRef),fitEndOffset_mu_min,fitEndOffset_mu_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min(type_mu),fitDegree_mu_max(type_mu),fitDegree_mu2(fitRef),npoints,0,0,dcs_fitted,&
					kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot0,tol_range_ratio_mu,mu_avg,mu0,mu_opt2(fitRef),verbosity_mu,&
					ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu2(fitRef,1:npoints),dcs_SD_mu_cur2(fitRef,1:npoints),dcs_SD_mu2(fitRef,1:npoints),&
					fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu2(fitRef,0:buffer_size),nBuffer_mu2(fitRef),.true.,.false.,message_prefix)
			end do
			call BestFitRef(fitRef_start,fitRef_end,fitRef_mu(type_mu)==-2,nTries_mu2,mu_ref,mu_opt2,npoints,n_mu_start,n_mu_end,dcs_fitted_mu1,dcs_fitted_mu2,dcs_SD_mu_cur2,.false.,dcs_fitted,fitRef_mu_opt,fitRef_exclude)
			if (fitRef_mu_opt<0) then
				if (fitRef_exclude>=0) then ! possible only when fitRef_mu = 4 (all three reference functions)
					if (fitRef_exclude==0) then
						fitRef_mu_tmp(type_mu)=3 ! reference functions No. 1 and No. 2
					else if (fitRef_exclude==1) then
						fitRef_mu_tmp(type_mu)=-2 ! reference functions No. 0 and No. 2
					else ! fitRef_exclude = 2
						fitRef_mu_tmp(type_mu)=-1 ! reference functions No. 0 and No. 1
					end if
				end if
				mu_ref=0d0
				goto 10
			end if
			fitLog_mu_opt=fitLog_mu_opt2(fitRef_mu_opt)
			fitDegree_mu=fitDegree_mu2(fitRef_mu_opt)
			mu_opt=mu_opt2(fitRef_mu_opt)
			nTries_mu=nTries_mu2(fitRef_mu_opt)
			dcs_fitted_mu(1:npoints)=dcs_fitted_mu2(fitRef_mu_opt,1:npoints)
			dcs_SD_mu(1:npoints)=dcs_SD_mu2(fitRef_mu_opt,1:npoints)
			nBuffer_mu=nBuffer_mu2(fitRef_mu_opt)
			buffer_mu=buffer_mu2(fitRef_mu_opt,0:buffer_size)
		end if
		if (len_trim(fileName_mu_range)/=0.and.nBuffer_mu>0) call Write_buffer(0,fileName_mu_range,2,2,buffer_mu,nBuffer_mu,0,0,ier)

		if (mu_ref/=0d0.and.mu0/=0d0) mu0=0d0
		nBuffer_mu=0
		nBuffer_mu2=0
		dcs_SD_mu(1:npoints)=-1d0
		
		if (n_mu_end<=n_mu_start) nTries_mu=0
		if (nTries_mu==0) then
			n_mu_end=0
			n_mu_end_all=0
		else if ((.not.spline_theta_min_fitted_specified).and.n_mu_end>n_mu_start.and.type_mu==2.and.skip_CS) then
			spline_theta_min_fitted(1:2)=start_angle_mu
			n_spline_theta_min_fitted=1
			if (default_spline_rangeMinMax) then
				spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
				spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
			end if
		end if

	else

		fitDegree_mu=fitDegree_mu_min(2)
		start_angle_mu=0d0
		end_angle_mu=0d0

	end if

!	if (nTries_mu>0.and.type_mu==2) then
!		do i=1,npoints
!			if (theta_deg(i)>=90d0-avg_half_width_mu-1d-12) exit
!		end do
!		i_avg_start_mu=i
!		do i=npoints,i_avg_start_mu,-1
!			if (theta_deg(i)<=90d0+avg_half_width_mu+1d-12) exit
!		end do
!		i_avg_end_mu=i
!	end if

end if

if (output_mu<0) then
	call Write_buffer(20,empty_file_name,0,0,buffer_mu,0,2,nWriteAttempts_max,ier)
	stop
end if

if (iabs(fit_SF_DCS0)==3) then
	if (n_mu_end>n_mu_start) then
		call SaveCurTime()
		print '(''At theta ='',F7.2,'' deg, the program will switch from fitting the DCS to fitting the shape function.'')', theta_deg(n_mu_end+1)
		print *
		call AdjustStartTime()
	else
		fit_SF_DCS0=2
	end if
end if

spline_theta_end=-1d0
if (stopOnError.and.splineExt_fitted/=0.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.&
	splineExt/=0.and.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
	spline_theta_end=spline_theta0(2,extrap01(kmax_tot1),kmax_tot1)
	if (dabs(spline_theta_end-spline_theta_max_fitted(2))>1d-12) then
		spline_theta_max_fitted(1)=spline_theta_max_fitted(1)+(spline_theta_end-spline_theta_max_fitted(2))
		spline_theta_max_fitted(2)=spline_theta_end
		spline_theta_max_fitted_specified=.true.
		call SaveCurTime()
		print '(''Parameters "spline_theta_max_fitted1" and "spline_theta_max_fitted2" will be changed to '',F9.5,'' deg and '',F9.5,'' deg, respectively.'')', spline_theta_max_fitted(1), spline_theta_max_fitted(2)
		if (default_spline_rangeMinMax) then
			spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
			spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
		end if
		print *
		call AdjustStartTime()
	end if
end if

checkRef3=splineRef(0)==0.and.splineRef(1)==0.and.splineRef(2)==0.or.splineExt==0

if (fitMode0/=0) then
	Npasses_max=max(Npasses_CS,Npasses_DCS)
else
	Npasses_max=Npasses_CS
end if

do iPass=1,Npasses_max

if (Npasses_max==2) then
	call SaveCurTime()
	print *
	print '(''******* Pass No. '',I1,'' *******'')', iPass
	print *
	call AdjustStartTime()
end if

success=.false.

do fitMode=max(0,iPass-nPasses_CS)*fitMode0,fitMode0,sign(max(iabs(fitMode0),1),fitMode0) ! CS and DCS (or SF)

200 continue
nFitCycles=1
dataStr_time=''
dataStr_final=''
nBuffer_mu=0
nBuffer_interm1=0
if (fitMode==0) then
	n0=0
	n_end=0
	theorSD=theorSD_CS
	simple_fit=simple_fit_CS
	simple_exp=simple_exp_CS
	simple_exp_thr=simple_exp_thr_CS
	d_exp=d_exp_CS
	d_polyn=d_polyn_CS
	d_init=d_init_CS
	tol_corr=tol_corr_CS
	kstart_last=kstart_last_CS
	kstart_step=kstart_step_CS
	Nfit_=Nfit_CS
	if (iPass==1) then
		if (fitRange_CS0==3) nFitCycles=2
		shift_k_mode=shift_k_mode_CS
		thr_ratio_h=thr_ratio_h_CS
		fitFunc=fitFunc_CS
		fitRange_CS_1=fitRange_CS0
	else
		if (fitRange2_CS==3) nFitCycles=2
		shift_k_max_CS=shift_k_max2_CS
		shift_k_mode=1
		thr_ratio_h=thr_ratio_h2_CS
		fitFunc=fitFunc2_CS
		fitRange_CS_1=fitRange2_CS
	end if
	shift_k_max=shift_k_max_CS
	avg_period_min0=avg_period_min_CS
	avg_period_max0=avg_period_max_CS
	fitRange_CS=fitRange_CS_1
	dataStr='CS'
	if (fitMode0/=0) dataStr_time=' (CS)'
else
	n0=1
	n_end=npoints
	theorSD=theorSD_DCS
	simple_fit=simple_fit_DCS
	simple_exp=simple_exp_DCS
	simple_exp_thr=simple_exp_thr_DCS(1) ! will be modified after determining the direction of change of DCS(kmax)
	d_exp=d_exp_DCS(1) ! will be modified after determining the direction of change of DCS(kmax)
	d_polyn=d_polyn_DCS(1) ! will be modified after determining the direction of change of DCS(kmax)
	d_init=d_init_DCS(1) ! will be modified after determining the direction of change of DCS(kmax)
	tol_corr=tol_corr_DCS
	kstart_last=kstart_last_DCS
	kstart_step=kstart_step_DCS
	Nfit_=Nfit_DCS
	if (iPass==1) then
		if (fitRange_DCS0==3) nFitCycles=2
		shift_k_mode=shift_k_mode_DCS
		thr_ratio_h=thr_ratio_h_DCS
		fitFunc=fitFunc_DCS
		fitRange_DCS_1=fitRange_DCS0
	else
		if (fitRange2_DCS==3) nFitCycles=2
		shift_k_max_DCS=shift_k_max2_DCS
		shift_k_mode=1
		thr_ratio_h=thr_ratio_h2_DCS
		fitFunc=fitFunc2_DCS
		fitRange_DCS_1=fitRange2_DCS
	end if
	shift_k_max=shift_k_max_DCS
	avg_period_min0=avg_period_min_DCS
	avg_period_max0=avg_period_max_DCS
	fitRange_DCS=fitRange_DCS_1
end if

if (fitMode==0.or.iabs(fit_SF_DCS0)<3) then
	nDataTypes=1
	fit_SF_DCS=iabs(fit_SF_DCS0)
else
	nDataTypes=2
end if

theta_range_limit2=-1

dcs_fitted_avg2(1:nDataTypes,n0:n_end)=0d0
dcs_fitted_SD2(1:nDataTypes,n0:n_end)=0d0
shapeFn_fitted_avg2(1:nDataTypes,n0:n_end)=0d0
shapeFn_fitted_SD2(1:nDataTypes,n0:n_end)=0d0
relCorr_avg2(1:nDataTypes,n0:n_end)=0d0
nObs_DCS2(1:nDataTypes,n0:n_end)=0
DCS_integral_avg2=0d0
DCS_integral_SD2=0d0

do dat=1,nDataTypes ! SF and DCS

if (fitMode/=0.and.iPass==2.and.nPasses_DCS==1) then ! possible only when nDataTypes = 1
	goto 5 ! reuse the fitted SF and DCS calculated in pass 1
end if

if (nDataTypes==2) fit_SF_DCS=dat

if (fitMode/=0) then
	dataStr_time=''
	dataStr_final=''
	if (fit_SF_DCS==1) then
		dataStr='SF'
		if (nDataTypes==2) then
			dataStr_time=' (SF)'
			dataStr_final='SF: '
		end if
	else ! fit_SF_DCS=2
		dataStr='DCS'
		if (nDataTypes==2) then
			dataStr_time=' (DCS)'
			dataStr_final='DCS:'
		end if
	end if
end if

range_all(-shift_k_max:0,n0:n_end)=0d0
term0(-shift_k_max:0,n0:n_end)=0d0
term(-shift_k_max:0,n0:n_end)=0d0
m_all(-shift_k_max:0,n0:n_end)=0
c_err(-shift_k_max:0,n0:n_end)=0d0
c_err2_all(-shift_k_max:0,n0:n_end)=0d0
range_min(n0:n_end)=-1d0
rmsMovingAvgErr_min(n0:n_end)=-1d0
rmsResidual_cErr_min(n0:n_end)=-1d0
corrResidual_min(n0:n_end)=-1d0

nSplInt2_all(-shift_k_max:0)=-2
splIntRatio2_all(1:2,-shift_k_max:0)=0d0
splineRef2_all(-shift_k_max:0)=0
splineArg2_all(-shift_k_max:0)=0
splineLog2_all(-shift_k_max:0)=0
err_rms_all(1:5,-shift_k_max:0)=0d0
err_max_all(1:5,-shift_k_max:0)=0d0
err_tot_all(-shift_k_max:0)=0d0
spline_theta2_all(1:2,-shift_k_max:0)=0d0

extrap_largeAngles=.false.
degree_extrap_min=degree_extrap_min0
degree_extrap_max=degree_extrap_max0
i_max_range_end_0=0
success(n0,-shift_k_max-1)=.false.

do shift_k=-shift_k_max,0 ! different endpoints and/or starting points of the fitting interval

success(n0,shift_k)=.false.

if (fitMode==0) then
	fitRange_CS_2=0
else
	fitRange_DCS_2=0
end if

errType_bak(n0:n_end)=0
ca_bak(n0:n_end)=0d0
c_err_bak(n0:n_end)=0d0

do iFitCycle=1,nFitCycles ! two widths of the fitting interval (fitRange = 1 and 2)

	if (fitRange_CS_1==3) fitRange_CS=iFitCycle
	if (fitRange_DCS_1==3) fitRange_DCS=iFitCycle

	if (fitMode==0) then
		fitRange=fitRange_CS
	else
		fitRange=fitRange_DCS
	end if

	tol_range_max=tol_range_max0
	cur=1
	tol_range=tol_test(1)
	1 continue
	nCorrect=nmax
	n=n0
!	2 continue
	nErrTot_all(shift_k)=0
	nErr=0
	nErrMax_final_all(shift_k)=0
	nStart=n
	if (nStart>1) nStart=1

	theta_range_limit=0
	spline_theta2(1)=0
	spline_theta2(2)=180d0
	nSplInt2=-2
	splIntRatio2=0d0
	splineIntWidth_min2=0d0
	splineIntWidth_max2=0d0
	splineArg2=0
	splineRef2=-1
	splineLog2=0
	coef=0d0
	if (n_end>=nStart) then
		errType(shift_k,nStart:n_end)=0
		rmsResidual_all(shift_k,nStart:n_end)=0d0
		rmsResidual(nStart:n_end)=0d0
	end if
	nInitialErrors=0
	skipInitialErrors=(fit_SF_DCS==2.and.nTries_mu>0.and.mode_mu>0.and.type_mu==2.and.skip_CS)

	! A loop for nonlinear fitting of CS(k_max) and DCS(k_max):
	do n=nStart,n_end
		if (n<2) isig_prev=0
		if (iPass==2) then
			kmax_tot=kEnd(n)+shift_k
			n1=kEnd(n)-kStart(n)+1
			if (fitRange==1) n1=n1/2
		else if (shift_k_mode==1) then
			kmax_tot=kmax_tot1+shift_k
			n1=nFitPoints(Nfit_,kmax_tot,fitRange)
			if (n1>kmax_tot) then
				write(6, '(''Error in BREMS_FIT (subroutine FIT): the requested number of fitting intervals of the '',A,'' is too large.'')') trim(dataStr)
				print *
				stop
			end if
		else if (shift_k_mode==2) then
			n1=nFitPoints(Nfit_,kmax_tot1,fitRange)
			if (iFitCycle<nFitCycles) then
				kmax_tot=idnint(kstart_last+shift_k*kstart_step)+nFitPoints(Nfit_,kmax_tot1,2)-1
			else
				kmax_tot=idnint(kstart_last+shift_k*kstart_step)+n1-1
			end if
		else if (shift_k_mode==3) then
			kmax_tot=kmax_tot1
			n1=kmax_tot-idnint(kstart_last+shift_k*kstart_step)+1
		end if

		if (n==0) then
			minDeg(1:2)=minDeg_CS
			maxDeg(1:2)=maxDeg_CS
		else if (nTries_mu<=0.or.n<n_mu_start.or.n>n_mu_end) then
			pol_thr_DCS(1:2)=polyn_thr_DCS(1:2)
			minDeg(1:2)=minDeg_DCS(1:2)
			maxDeg(1:2)=maxDeg_DCS(1:2)
		else
			pol_thr_DCS(1:2)=polyn_thr_mu(1:2)
			minDeg(1:2)=minDeg_mu(1:2)
			maxDeg(1:2)=maxDeg_mu(1:2)
		end if
		avg=(n>0.and.n>=i_avg_start_mu.and.n<=i_avg_end_mu)

		! Determine the range of values of k_max to be tested:
		ifirst=kmax_tot-n1+1
		ilast=kmax_tot
		kStart_all(shift_k,n)=ifirst
		kEnd_all(shift_k,n)=kmax_tot
		
		if (n>0.and.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
			do i=ifirst,kmax_tot
				maxRelDev=0d0
				if (extrap01(i)<0.or.extrap00(i)<0) exit
				if (stopOnError.and.(.not.maxRelDev_spl_checked(i))) then
					do j=1,npoints
						tmp=dabs(dcs(i,j)/dcs_MA_bak(i,j)-1d0)
						if (tmp>maxRelDev) maxRelDev=tmp
					end do
					maxRelDev_spl_checked(i)=.true.
					if (maxRelDev>maxRelDev_spl_ratio*maxRelDev_spline.and.maxRelDev>maxRelDev_spl.or.maxRelDev_spline>maxRelDev_spl_ratio*maxRelDev.and.maxRelDev_spline>maxRelDev_spl) then
						call SaveCurTime()
						print *
						if (maxRelDev>maxRelDev_spl_ratio*maxRelDev_spline) then
							print '(''The maximum relative deviation of spline-fitted DCS from the original partial-wave DCS at kmax ='',I4,'' is greater by a factor of'',1pE9.2,'' than at kmax ='',I4,''.'')',i,maxRelDev/maxRelDev_spline,kmax_spline
						else
							print '(''The maximum relative deviation of spline-fitted DCS from the original partial-wave DCS at kmax ='',I4,'' is greater by a factor of'',1pE9.2,'' than at kmax ='',I4,''.'')',kmax_spline,maxRelDev_spline/maxRelDev,i
						end if
						call AdjustStartTime()
						exit
					end if
				end if
			end do
			if (i<=kmax_tot) then
				if (maxRelDev==0d0) then
					if (iFitCycle<nFitCycles.or.fitRange_DCS_2/=0) goto 4
					if (shift_k/=0) goto 3
				end if
				ier=1
				if (stopOnError) then
					dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
					dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
					if (createFiles.and.extrap_files/=0) then
						ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
						ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
						if (splineExt/=0) then
							ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
							ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
						end if
						ier=1
					end if
					call SaveCurTime()
					if (maxRelDev==0d0) print *
					write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS.'')') trim(dataStr)
					print *
					call AdjustStartTime()
					splineRef(0:2)=0
					goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
				end if
				return
			end if
		end if

		call GetElapsedTime(1,elapsed,elapsed_CPU)
		if (elapsed_CPU-timeOfCall>=5d0) then
			call SaveCurTime()
			write(6,'(F10.1,'' s'',A,'': '')',advance='NO') elapsed,trim(dataStr_time)
			if (shift_k_max>0) write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4,'', '')',advance='NO') shift_k, ifirst, kmax_tot, n1
			if (nFitCycles==2) write(6,'(''cycle ='',i2,'', '')',advance='NO') iFitCycle
			if (n==0) then
				print '(''n ='',I4)', n
			else
				print '(''n ='',I4,'',  theta ='',F7.2)', n, theta_deg(n)
			end if
			call AdjustStartTime()
			timeOfCall=elapsed_CPU
		end if

		! Determine the averaging period:
		avg_period_max=min(iabs(avg_period_max0),max(1,idnint(avg_period_max_ratio*n1)))
		avg_period_min=max(iabs(avg_period_min0),1)
		if (avg_period_min0==0.and.kmax_tot1>=80) avg_period_min=5
		if (avg_period_min>avg_period_max) avg_period_max=avg_period_min
!		if (avg_period_min>avg_period_max) avg_period_min=avg_period_max
		if (ifirst<avg_period_min) avg_period_min=ifirst
		if (ifirst<avg_period_max) avg_period_max=ifirst
		if (avg_period_min0<0) then ! in this case, avg_period_min0 = avg_period_max0
			if (avg_period_max/=-avg_period_max0.or.avg_period_min/=-avg_period_min0) then
				call SaveCurTime()
				print '(A)', 'Error in BREMS_FIT: an illegal value of the averaging period has been specified.'
				print *
				call AdjustStartTime()
				ier=3
				if (stopOnError) stop
				return
			end if
			avg_period_min=1
			avg_period_max=1
		end if
		300 continue		
		do avg_period=avg_period_min,avg_period_max
			if (n==0) then
				call FitInfo(dcs,n,0,-1,n_symmetric,.false.,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,1,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
				if (skip_CS) isig_all(shift_k,n)=0
			else if (fit_SF_DCS==1) then
				call FitInfo(SF,n,n_mu_start,n_mu_end,n_symmetric,avg,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
			else ! fit_SF_DCS=2
				call FitInfo(dcs,n,n_mu_start,n_mu_end,n_symmetric,avg,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
			end if
			if (avg_period==avg_period_min.or.frange_rel<frange_rel_min) then
				frange_rel_min=frange_rel
				isig_min=isig_all(shift_k,n)
			end if
			if (.not.(isig_all(shift_k,n)==2.or.isig_all(shift_k,n)==1.and.n>1.and.isig_prev==-1)) exit
		end do
		avg_p_all(shift_k,n)=min(avg_period,avg_period_max)
		if (avg_period_min0>=0) then
			offset=0.5d0*(avg_p_all(shift_k,n)-1d0)
		else
			offset=0.5d0*(-avg_period_min0-1d0)
		end if
		range_all(shift_k,n)=frange
		rel_range_all(shift_k,n)=frange_rel
		if (avg_period>avg_period_max.and.(n==0.or.(.not.skipInitialErrors).or.n>=i_start)) then
			! Irregular shape of the dependence on k_max (non-monotonous or out-of-sequence with respect to the previous angle where isig was non-zero)
			if (isig_min==2) then
				do while(frange_rel_min>=tol_range.and.cur<n_tol_test.and.tol_range<=1.00001d0*tol_range_max)
					cur=cur+1
					tol_range=tol_test(cur)
				end do
			else
				cur=cur+1
				if (cur<=n_tol_test) tol_range=tol_test(cur)
			end if
			if (tol_range<=1.00001d0*tol_range_max.and.(isig_min==2.and.frange_rel_min<tol_range.or.&
													isig_min/=2.and.cur<=n_tol_test)) then
				call SaveCurTime()
				if (shift_k_max>0.or.nFitCycles==2.or.n>0) then
					write(6,'(''['')',advance='NO')
					if (shift_k_max>0) then
						write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
						if (nFitCycles==2.or.n>0) write(6,'('', '')',advance='NO')
					end if
					if (nFitCycles==2) then
						write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
						if (n>0) write(6,'('', '')',advance='NO')
					end if
					if (n>0) write(6,'(''theta ='',F7.2,'' degrees'')',advance='NO') theta_deg(n)
					write(6,'(''] '')',advance='NO')
				end if
				write(6,'(''tol_range will be increased to'',F6.3,''.'')') tol_range
				call AdjustStartTime()
				goto 300
			end if
			if (tol_range>1.00001d0*tol_range_max) then
				cur=cur-1
				tol_range=tol_test(cur)
			end if
			if (n==0) then
				call SaveCurTime()
				if (shift_k_max>0.or.nFitCycles==2) then
					write(6,'(''['')',advance='NO')
					if (shift_k_max>0) then
						write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
						if (nFitCycles==2) write(6,'('', '')',advance='NO')
					end if
					if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
					write(6,'(''] '')',advance='NO')
				end if
				print '(''kmax-fitting error 1 in BREMS_FIT (irregular shape of '',A,''(k_max)).'')', trim(dataStr)
				call AdjustStartTime()
				if (iFitCycle<nFitCycles.or.fitRange_CS_2/=0) goto 4
				if (shift_k/=0) goto 3
				ier=1
				if (stopOnError) then
					if (retry) then
						call SaveCurTime()
						print '(A)', 'An alternative CS-fitting mode will be applied.'
						print *
						call AdjustStartTime()
						failure=.true.
						return
					end if
					stop
				end if
				return
			end if
			errType(shift_k,n)=1
			nCorrect=nCorrect-1
			nErrTot_all(shift_k)=nErrTot_all(shift_k)+1
			nErr=nErr+1
			if (nErr==n) nInitialErrors=n
			if (nErr>nErrMax_final_all(shift_k)) nErrMax_final_all(shift_k)=nErr
			if (verbosity==2.or.verbosity==1.and.n<ifirst4.or.verbosity==0.and.n<ifirst4.and.nErr>nErrMax) then
				call SaveCurTime()
				if (shift_k_max>0.or.nFitCycles==2) then
					write(6,'(''['')',advance='NO')
					if (shift_k_max>0) then
						write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
						if (nFitCycles==2) write(6,'('', '')',advance='NO')
					end if
					if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
					write(6,'(''] '')',advance='NO')
				end if
				print '(''kmax-fitting error 1 in BREMS_FIT at theta ='',F7.2,'' degrees (irregular shape of '',A,''(k_max)).'')', theta_deg(n),trim(dataStr)
				call AdjustStartTime()
			end if
			if (n<ifirst4.and.nErr>nErrMax) then
				call SaveCurTime()
				print '(''Too many consecutive fitting errors. This error can be prevented by increasing parameter nErrMax (it is currently equal to'',I4,'').'')', nErrMax
				if (iFitCycle==nFitCycles.and.fitRange_DCS_2/=0.and.Npasses_DCS==1) then
					print '(A)', 'The kmax-fitting of the DCS will be redone using only the smaller one of the two widths of the fitting interval (fitRange_DCS=1).'
					print *
					call AdjustStartTime()
					fitRange_DCS0=1
					goto 200
				end if
				if (tol_range_max<tol_range_max2*(1d0-1d-12)) then
					if (cur>=n_tol_test) then
						tol_range_max=tol_range_max2
					else if (tol_test(cur+1)<tol_range_max2*(1d0+1d-12)) then
						cur=cur+1
						tol_range=tol_test(cur)
						tol_range_max=tol_test(cur)
					else	
						tol_range_max=tol_range_max2
					end if
					write(6,'(''Fitting of the '',A,'' will be restarted with tol_range ='',F6.3,''.'')') trim(dataStr),tol_range
					call AdjustStartTime()
					goto 1 ! retry with a greater tol_range_max (=tol_range)
				end if
				print *
				call AdjustStartTime()
				if (iFitCycle<nFitCycles) goto 4
				if (shift_k/=0) goto 3
				ier=1
				if (stopOnError) then
					if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
						dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
						dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
						if (createFiles.and.extrap_files/=0) then
							ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
							ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
							if (splineExt/=0) then
								ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
								ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
							end if
							ier=1
						end if
						call SaveCurTime()
						print *
						write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS.'')') trim(dataStr)
						print *
						call AdjustStartTime()
						splineRef(0:2)=0
						goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
					end if
					stop
				end if
				return
			end if
			if (nCorrect==1) then
				call SaveCurTime()
				if (verbosity==2.or.verbosity==1.and.n<ifirst4.or.&
					iFitCycle==nFitCycles.and.fitRange_DCS_2==0.and.shift_k==0.and.stopOnError) then
					if (shift_k_max>0.or.nFitCycles==2) then
						write(6,'(''['')',advance='NO')
						if (shift_k_max>0) then
							write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
							if (nFitCycles==2) write(6,'('', '')',advance='NO')
						end if
						if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
						write(6,'(''] '')',advance='NO')
					end if
					print '(''kmax-fitting error 1 in BREMS_FIT at theta ='',F7.2,'' degrees (irregular shape of '',A,''(k_max)).'')', theta_deg(n),trim(dataStr)
				end if
				print '(A)', 'The number of points where the kmax-fitting was successful is too small.'
				print *
				call AdjustStartTime()
				if (iFitCycle<nFitCycles.or.fitRange_DCS_2/=0) goto 4
				if (shift_k/=0) goto 3
				ier=1
				if (stopOnError) then
					if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
						dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
						dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
						if (createFiles.and.extrap_files/=0) then
							ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
							ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
							if (splineExt/=0) then
								ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
								ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
							end if
							ier=1
						end if
						call SaveCurTime()
						print *
						write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS.'')') trim(dataStr)
						print *
						call AdjustStartTime()
						splineRef(0:2)=0
						goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
					end if
					stop
				end if
				return
			end if
			cycle
		else if (avg_period>avg_period_max) then
			errType(shift_k,n)=1
			nCorrect=nCorrect-1
			nErrTot_all(shift_k)=nErrTot_all(shift_k)+1
			nErr=nErr+1
			if (nErr==n) nInitialErrors=n
			if (nErr>nErrMax_final_all(shift_k)) nErrMax_final_all(shift_k)=nErr
			cycle
		end if
    
		avg_period0=avg_period
		isig0=isig_all(shift_k,n)
		isig_prev0=isig_prev
		frange0=frange
		theta_range_limit0=theta_range_limit
		if (isig_all(shift_k,n)==0.or.fitFunc==2.or.fitMode<0) then ! stretched exponential
			nFuncTypes=1
			functionType=2
		else if (fitFunc==1) then ! power function
			nFuncTypes=1
			functionType=1
		else if (fitFunc==3) then ! power function (functionType=1) or stretched exponential (functionType=2)
			nFuncTypes=2
			functionType=nFuncTypes
		end if
		do func=functionType,functionType-nFuncTypes+1,-1
			functionType=func
			avg_period=avg_period0
			isig_all(shift_k,n)=isig0
			isig_prev=isig_prev0
			frange=frange0
			theta_range_limit=theta_range_limit0
			fittingError2=.false.
			if (isig_all(shift_k,n)/=0.and.fitMode>=0) then
				if (fitMode==0) then
					vary_h=vary_h_CS
				else
					vary_h=vary_h_DCS
					simple_exp_thr=simple_exp_thr_DCS(1)
					d_exp=d_exp_DCS(1)
					d_polyn=d_polyn_DCS(1)
					d_init=d_init_DCS(1)
					if (isig_all(shift_k,n)==-1) then
						simple_exp_thr=simple_exp_thr_DCS(2)
						d_exp=d_exp_DCS(2)
						d_polyn=d_polyn_DCS(2)
						d_init=d_init_DCS(2)
					end if
				end if
				if (vary_h>0.and.isig_all(shift_k,n)==-1) vary_h=0
				vary_h=iabs(vary_h)
				do while(.TRUE.) ! at this point, functionType=func
					if (functionType==1) then
						start=2 ! the starting position in the array of parameters that are varied iteratively (p(3))
						dec=1 ! the decrease of the number of parameters used
					else
						start=1
						dec=0
					end if
					p(1)=isig_all(shift_k,n)*1.5d0*frange
					incr0(1)=isig_all(shift_k,n)*0.5d0*frange
					tol(1)=tol1*frange
					ier_opt=-1
					if (functionType/=1.and.(simple_exp==3.or.isig_all(shift_k,n)==1.and.simple_exp==1.or.isig_all(shift_k,n)==-1.and.simple_exp==2)) then ! try the simple exponential fitting before attempting the more complex fitting
						p(2)=dlog(dabs(d_exp)) ! d_opt = |d_exp|
						p(3)=0d0 ! h_opt = 0
						call simplex(SE,p,incr0,1,3,tol,rtol,SEmin0,0,ier_opt) ! One-dimensional simplex method (parameter c)
						if (ier_opt==0) then
							p(1)=dlog(-b_opt)
							incr0(1)=0.1d0
							tol(1)=tol1
							if (simple_fit==0) then
								call simplex(SE2,p,incr0,1,3,tol,rtol,SEmin0,0,ier_opt) ! One-dimensional simplex method (parameter b)
							else
								call simplex(SE3,p,incr0,1,3,tol,rtol,SEmin0,0,ier_opt) ! One-dimensional simplex method (parameter b)
							end if
							d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
							corr=(cs0+c_opt)/(cs0+f(kmax_tot))-1d0
						end if
						p_opt=p
						fittingError2=ier_opt/=0.or.(.not.((isig_all(shift_k,n)/=1.or.&
									c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
									n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
									(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0)))
						if (fittingError2) ier_opt=1
						a_opt0=a_opt
						b_opt0=b_opt
						c_opt0=c_opt
						d_opt0=d_opt
						h_opt0=h_opt
					end if
					p(1)=isig_all(shift_k,n)*1.5d0*frange
					incr0(1)=isig_all(shift_k,n)*0.5d0*frange
					tol(1)=tol1*frange
					p(2)=dlog(d_init)
					if (vary_h>1) then
						log_d_init=p(2)+5d0
						p(2)=log_d_init
						p02step=10d0/(vary_h-1)
					end if
					incr0(2)=dmax1(0.1d0,1d1*tol(2))
					p(3)=0d0
					call simplex(SE,p(start),incr0(start),2-dec,3-dec,tol(start),rtol(start),SEmin,0,ier) ! One- or two-dimensional simplex method (parameters c and d) with h = 0.
					if (ier==0.and.functionType/=1) then
						p(1)=dlog(-b_opt)
						incr0(1)=0.1d0
						tol(1)=tol1
						if (simple_fit==0) then
							call simplex(SE2,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d) with h = 0.
						else
							call simplex(SE3,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d) with h = 0.
						end if
					end if
					if (ier==0) then
						d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
						fittingError2=.not.((isig_all(shift_k,n)/=1.or.&
									c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
									n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
									(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0))
						corr=(cs0+c_opt)/(cs0+f(kmax_tot))-1d0
					else
						fittingError2=.true.
					end if
					if (ier_opt==0.and.(fittingError2.or.SEmin0/(n1-3)<(1d0+simple_exp_thr)*SEmin/(n1-4+dec)).or.&
						d_exp>0d0.and.ier_opt>=0) then ! use the results of the initial simple exponential fitting
						p=p_opt
						ier=ier_opt
						functionType=2
						a_opt=a_opt0
						b_opt=b_opt0
						c_opt=c_opt0
						d_opt=d_opt0
						h_opt=h_opt0
						SEmin=SEmin0
						fittingError2=ier_opt>0.or.(.not.fittingError2).and.SEmin0/(n1-3)>=(1d0+simple_exp_thr)*SEmin/(n1-4+dec)
						d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
						corr=(cs0+c_opt)/(cs0+f(kmax_tot))-1d0
					else if (functionType/=1.and.(d_exp<0d0.or.ier_opt<0)) then
						p(1)=isig_all(shift_k,n)*1.5d0*frange
						incr0(1)=isig_all(shift_k,n)*0.5d0*frange
						tol(1)=tol1*frange
						call simplex(SE,p,incr0,1,3,tol,rtol,SEmin,0,ier) ! One-dimensional simplex method (parameter c) with d obtained previously and with h = 0
						if (ier==0) then
							p(1)=dlog(-b_opt)
							incr0(1)=0.1d0
							tol(1)=tol1
							if (simple_fit==0) then
								call simplex(SE2,p,incr0,1,3,tol,rtol,SEmin,0,ier) ! One-dimensional simplex method (parameter b) with d obtained previously and with h = 0
							else
								call simplex(SE3,p,incr0,1,3,tol,rtol,SEmin,0,ier) ! One-dimensional simplex method (parameter b) with d obtained previously and with h = 0
							end if
						end if
						if (ier==0) then
							d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
							corr=(cs0+c_opt)/(cs0+f(kmax_tot))-1d0
						end if
						fittingError2=ier/=0.or.(.not.((isig_all(shift_k,n)/=1.or.&
									c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
									n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
									(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0)))
					end if
					if (vary_h/=0.and.n1>=tol_Nfit.and.(fittingError2.or.dabs(corr)>tol_corr)) then ! If not, then the results of the initial three- or four-parameter stretched exponential fitting (with h = 0) will be used.
						p(1)=c_opt
						incr0(1)=isig_all(shift_k,n)*0.5d0*frange
						tol(1)=tol1*frange
						p(3)=1d-5
						call simplex(SE,p(start),incr0(start),2-dec,3-dec,tol(start),rtol(start),SEmin,0,ier) ! One- or two-dimensional simplex method (parameters c and d) with h fixed
						if (functionType/=1.and.ier==0) then
							p(1)=dlog(-b_opt)
							incr0(1)=0.1d0
							tol(1)=tol1
							if (simple_fit==0) then
								call simplex(SE2,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d) with h fixed
							else
								call simplex(SE3,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d) with h fixed
							end if
						end if
						if (ier==0) then
							p(1)=c_opt
							incr0(1)=isig_all(shift_k,n)*0.5d0*frange
							tol(1)=tol1*frange
							incr0(3)=dmax1(0.1d0,1d1*tol(3))
							call simplex(SE,p(start),incr0(start),3-dec,3-dec,tol(start),rtol(start),SEmin,0,ier) ! Two- or three-dimensional simplex method (parameters c, d, and h)
							if (functionType/=1.and.ier==0) then
								p(1)=dlog(-b_opt)
								incr0(1)=0.1d0
								tol(1)=tol1
								incr0(3)=1d-3
								if (simple_fit==0) then
									call simplex(SE2,p,incr0,3,3,tol,rtol,SEmin,0,ier) ! Three-dimensional simplex method (parameters b, d, and h)
								else
									call simplex(SE3,p,incr0,3,3,tol,rtol,SEmin,0,ier) ! Three-dimensional simplex method (parameters b, d, and h)
								end if
							end if
							d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
							fittingError2=ier/=0.or.(.not.((isig_all(shift_k,n)/=1.or.&
										c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
										n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
										(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0)))
							if (vary_h>1) then ! multiple fitting attempts
								if (.not.fittingError2) then
									p(1)=c_opt
									p_opt=p
									nFitSuccess=1
									SEmin_opt=SEmin
								else
									p_opt(1)=isig_all(shift_k,n)*1.5d0*frange
									p_opt(2)=0d0
									p_opt(3)=1d-5
									nFitSuccess=0
								end if
								ier_opt=ier
								do iCycle=2,vary_h
									p(1)=isig_all(shift_k,n)*1.5d0*frange
									incr0(1)=isig_all(shift_k,n)*0.5d0*frange
									tol(1)=tol1*frange
									p(2)=log_d_init-(iCycle-1)*p02step
									p(3)=1d-5
									incr0(3)=dmax1(0.1d0,1d1*tol(3))
									call simplex(SE,p(start),incr0(start),3-dec,3-dec,tol(start),rtol(start),SEmin,0,ier) ! Two- or three-dimensional simplex method (parameters c, d, and h)
									if (functionType/=1.and.ier==0) then
										p(1)=dlog(-b_opt)
										incr0(1)=0.1d0
										tol(1)=tol1
										incr0(3)=1d-3
										if (simple_fit==0) then
											call simplex(SE2,p,incr0,3,3,tol,rtol,SEmin,0,ier) ! Three-dimensional simplex method (parameters b, d, and h)
										else
											call simplex(SE3,p,incr0,3,3,tol,rtol,SEmin,0,ier) ! Three-dimensional simplex method (parameters b, d, and h)
										end if
									end if
									d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
									fittingError2=ier/=0.or.(.not.((isig_all(shift_k,n)/=1.or.&
												c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
												n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
												(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0)))
									if (.not.fittingError2) then
										nFitSuccess=nFitSuccess+1
										if (SEmin<SEmin_opt.or.nFitSuccess==1) then
											p(1)=c_opt
											p_opt=p
											SEmin_opt=SEmin
											ier_opt=0
										end if
									end if
								end do
								p=p_opt
								SEmin=SEmin_opt
								ier=ier_opt
							end if
						end if
						if (ier==0) then
							incr0(1)=isig_all(shift_k,n)*0.5d0*frange
							tol(1)=tol1*frange
							call simplex(SE,p(start),incr0(start),2-dec,3-dec,tol(start),rtol(start),SEmin,0,ier) ! One- or two-dimensional simplex method (parameters c and d)
							if (functionType/=1.and.ier==0) then
								p(1)=dlog(-b_opt)
								incr0(1)=0.1d0
								tol(1)=tol1
								if (simple_fit==0) then
									call simplex(SE2,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d)
								else
									call simplex(SE3,p,incr0,2,3,tol,rtol,SEmin,0,ier) ! Two-dimensional simplex method (parameters b and d)
								end if
							end if
							d_h=(d_opt+h_opt*kmax_tot)*dlog(dble(kmax_tot))
							fittingError2=ier/=0.or.(.not.((isig_all(shift_k,n)/=1.or.&
										c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
										n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
										(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0)))
						else
							fittingError2=.true.
						end if
					end if
					c_opt0=0d0
					if (.not.fittingError2) then
						a_opt0=a_opt
						b_opt0=b_opt
						c_opt0=c_opt
						d_opt0=d_opt
						h_opt0=h_opt
						SEmin0=SEmin
						corr=(cs0+c_opt)/(cs0+f(kmax_tot))-1d0
					end if
					functionType0=functionType
					if (fittingError2.or.(n==0.and.dabs(corr)>=polyn_thr_CS.or.n>0.and.(isig_all(shift_k,n)==1.and.pol_thr_DCS(1)>=0d0.and.corr>=pol_thr_DCS(1).or.isig_all(shift_k,n)==-1.and.pol_thr_DCS(2)>=0d0.and.corr<=-pol_thr_DCS(2)))) then ! use polynomial fitting
						i=n1
						do j=ifirst,kmax_tot
							y(i)=cs0+f(j)
							i=i-1
						end do
						if (.not.fittingError2) then
							i=n1
							do j=ifirst,kmax_tot
								if (functionType==1) then
									y_appr0(i)=cs0+c_opt-isig_all(shift_k,n)*dexp(a_opt-1d0)*(j-offset)**(-d_opt-h_opt*(j-offset))
								else
									y_appr0(i)=cs0+c_opt-isig_all(shift_k,n)*dexp(a_opt+b_opt*(j-offset)**(d_opt+h_opt*(j-offset)))
								end if
								i=i-1
							end do
							sum_length0=SumLength(y,y_appr0,n1,3-dec)
						else
							y_appr0(1:n1)=-1d0
							sum_length0=-1
						end if
						functionType=0
						start=1
						dec=0
					end if
					if (functionType==0.and.n1>=tol_Nfit.and.(fittingError2.or.dabs(corr)>tol_corr)) then ! polynomial fitting
						if (isig_all(shift_k,n)/=-1) then
							max_deg=maxDeg(1)
							min_deg=minDeg(1)
						else
							max_deg=maxDeg(2)
							min_deg=minDeg(2)
						end if
						max_deg=min(max_deg,n1/4)
						if (min_deg>max_deg) then
							write(6, '(''Error in BREMS_FIT (subroutine FIT): the number of points inside the kmax-fitting interval ('',I3,'') is too small for the requested minimum degree of the fitting polynomial ('',I3,'').'')') n1,min_deg
							print *
							stop
						end if
						m_opt=-1
						off=offset
						i_min=ifirst
						i_max=kmax_tot
						if (functionType0==2.and.(.not.fittingError2).and.d_polyn<0d0) then
							b_cur=b_opt
							d_cur=d_opt
							h_cur=h_opt
							p(1)=dlog(-b_cur)
							p(2)=dlog(d_cur)
							p(3)=h_cur
						else
							d_cur=dabs(d_polyn)
							h_cur=0d0
							p(1)=dlog((2d0/(ifirst+kmax_tot-2d0*offset))**d_cur)
							p(2)=dlog(d_cur)
							p(3)=h_cur
							h_opt=h_cur
							m=1
							tol(1)=tol1
							call simplex(Pol_spl,p,incr0,1,3,tol,rtol,SEmin,0,ier)
!							call simplex(Pol_spl,p,incr0,2,3,tol,rtol,SEmin,0,ier)
							if (ier==0) then
								b_cur=-dexp(p(1))
								d_cur=dexp(p(2))
								fittingError2=.false.
							else
								fittingError2=.true.
							end if
						end if
						if (.not.fittingError2) then
							incr0(1:2)=0.1d0
							do m=min_deg,max_deg
								SEmin=Pol_spl(p)
								if (.not.ieee_is_finite(SEmin)) exit
								cOpt(m)=r(m,0)
								c_opt=cOpt(m)-cs0
								fittingError2=.not.((isig_all(shift_k,n)/=1.or.&
											c_opt>0d0.and.(n==0.and.c_opt<fmax+fr1*frange.or.&
											n>0.and.c_opt<fmax+fr2*frange.and.cs0+c_opt<fr3*(cs0+fmax))).and.&
											(isig_all(shift_k,n)/=-1.or.c_opt<0d0.and.c_opt>fmin-fr2*frange.and.cs0+c_opt>0d0))
								if (fittingError2) cycle
								cOpt_err(m)=r_err(0)
								if (m_opt>=0) then
									if (cOpt_err(m)/cOpt(m)>polyn_relErr_tol.and.cOpt_err(m)>cOpt_err(m_opt)) cycle
								end if
								sum_length=SumLength(y,y_appr,n1,m)
								if (m_opt<0.or.sum_length<sum_length_min) then
									sum_length_min=sum_length
									m_opt_len=m
									b_opt_len=b_cur
									d_opt_len=d_cur
									SEmin_opt_len=SEmin
								end if
								m_opt=m
								b_opt=b_cur
								d_opt=d_cur
								SEmin_opt=SEmin
							end do
							if (m_opt>=1) then
								if (dble(sum_length)/n1>0.7d0.and.dble(sum_length_min)/n1<0.5d0.and.cOpt_err(m_opt_len)/cOpt(m_opt_len)<dmax1(1d-2,cOpt_err(m_opt)/cOpt(m_opt))) then
									m_opt=m_opt_len
									b_opt=b_opt_len
									d_opt=d_opt_len
									SEmin_opt=SEmin_opt_len
								end if
								SEmin=SEmin_opt
								if (m_opt<=2.and.c_opt0/=0d0.and.SEmin>SEmin0*(1d0+1d-9)) then
									functionType=functionType0
									a_opt=a_opt0
									b_opt=b_opt0
									c_opt=c_opt0
									d_opt=d_opt0
									h_opt=h_opt0
									SEmin=SEmin0
								else
									if (m_opt<=m_pol_spl) then
										cOpt(0:m_opt)=r(m_opt,0:m_opt)
										cOpt(m_opt+1:26)=0d0
									else
										cOpt(-1:m_opt-1)=r(m_opt,-1:m_opt-1)
										if (m_opt<27) cOpt(m_opt:26)=0d0
									end if
									c_opt=cOpt(0)-cs0
									cOpt_err(0)=cOpt_err(m_opt)
								end if
								fittingError2=.false.
							else
								fittingError2=.true.
							end if
						end if
					else if (functionType==0.and.(.not.fittingError2)) then
						functionType=functionType0
					end if
					if (.not.fittingError2) exit
					do avg_period=avg_period+1,avg_period_max
						if (n==0) then
							call FitInfo(dcs,n,0,-1,n_symmetric,.false.,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,1,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
						else if (fit_SF_DCS==1) then
							call FitInfo(SF,n,n_mu_start,n_mu_end,n_symmetric,avg,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
						else ! fit_SF_DCS=2
							call FitInfo(dcs,n,n_mu_start,n_mu_end,n_symmetric,avg,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all(shift_k,n),.true.,isig_all(shift_k,n))
						end if
						if (.not.(isig_all(shift_k,n)==2.or.isig_all(shift_k,n)==1.and.n>1.and.isig_prev==-1)) exit
					end do
					if (avg_period>avg_period_max.or.isig_all(shift_k,n)==0) exit
					offset=0.5d0*(avg_period-1d0)
					functionType=func
				end do
			end if
			avg_p_all(shift_k,n)=min(avg_period,avg_period_max)
			if (avg_period_min0>=0) then
				offset=0.5d0*(avg_p_all(shift_k,n)-1d0)
			else
				offset=0.5d0*(-avg_period_min0-1d0)
			end if
			range_all(shift_k,n)=frange
			rel_range_all(shift_k,n)=frange_rel
			rmsResidual_all(shift_k,n)=0d0
			corrResidual_all(shift_k,n)=0d0
			residual_prev=0d0
			if (isig_all(shift_k,n)/=0) then
				if (avg_period<=avg_period_max.and.fitMode>=0) then ! fittingError2=.false.
					if (functionType==0) then
						nErr=0
						m_all(shift_k,n)=m_opt
						c_err(shift_k,n)=cOpt_err(0)
						if (c_err(shift_k,n)>0d0.and.c_err(shift_k,n)<1d-10*dabs(cs0)) c_err(shift_k,n)=1d-10*dabs(cs0)
						ca_all(shift_k,n)=cOpt(0)
						c_all(shift_k,n,-1:26)=cOpt(-1:26)
						aa_all(shift_k,n)=a_opt
						ba_all(shift_k,n)=-b_opt
						da_all(shift_k,n)=d_opt
						ha_all(shift_k,n)=h_opt
					else
						if (d_h<d_h_thr.and.func==2.and.nFuncTypes==2) cycle ! try the power function
						nErr=0
						confInt_mode=1 ! 0 or 1
						c_err(shift_k,n)=ConfidenceInterval(SEmin,confInt_mode)
						if (c_err(shift_k,n)>0d0.and.c_err(shift_k,n)<1d-10*dabs(cs0)) c_err(shift_k,n)=1d-10*dabs(cs0)
						if (h_opt/=0d0.and.c_opt0/=0d0) then
							a_opt_bak=a_opt
							b_opt_bak=b_opt
							c_opt_bak=c_opt
							d_opt_bak=d_opt
							h_opt_bak=h_opt
							a_opt=a_opt0
							b_opt=b_opt0
							c_opt=c_opt0
							d_opt=d_opt0
							h_opt=h_opt0
							c_err0=ConfidenceInterval(SEmin0,confInt_mode)
							if (c_err0>0d0.and.c_err0<1d-10*dabs(cs0)) c_err0=1d-10*dabs(cs0)
							if (c_err(shift_k,n)<=0d0.or.c_err0<c_err(shift_k,n).and.dabs(c_opt-c_opt0)<thr_ratio_h*c_err(shift_k,n)) then
								c_err(shift_k,n)=c_err0
							else
								a_opt=a_opt_bak
								b_opt=b_opt_bak
								c_opt=c_opt_bak
								d_opt=d_opt_bak
								h_opt=h_opt_bak
							end if
						end if
						if (c_err(shift_k,n)<0d0) c_err(shift_k,n)=0d0
						ca_all(shift_k,n)=cs0+c_opt
						aa_all(shift_k,n)=a_opt
						ba_all(shift_k,n)=b_opt
						da_all(shift_k,n)=d_opt
						ha_all(shift_k,n)=h_opt
					end if
					if (n==0) then
						tmp=cs0+f(kmax_tot)
					else if (fit_SF_DCS==1) then
						if (relCorr_thr>0d0.or.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
							tmp=dcs_MA(kmax_tot,n)/dcs_MA(kmax_tot,0)
						else
							tmp=dcs(kmax_tot,n)/dcs_MA(kmax_tot,0)
						end if
					else if (relCorr_thr>0d0.or.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
						tmp=dcs_MA(kmax_tot,n)
					else
						tmp=dcs(kmax_tot,n)
					end if
					relCorr_all(shift_k,n)=ca_all(shift_k,n)/tmp-1d0
					if (dabs(relCorr_all(shift_k,n))>1d-12.and.c_err(shift_k,n)>0d0) c_err(shift_k,n)=dsqrt(c_err(shift_k,n)**2+err_corr_ratio**2*(ca_all(shift_k,n)-tmp)**2)
				else if (avg_period>avg_period_max.and.(n==0.or.(.not.skipInitialErrors).or.n>=i_start)) then! fittingError2=.true.
					! Irregular shape of the fitting curve (cs0+c_opt is on the wrong side of the range of variation of CS, or negative,
					! or it exceeds the original value by a factor greater than 20, or differs from the original value by more than 200 widths of the range of variation)
					cur=cur+1
					if (cur<=n_tol_test) then
						tol_range=tol_test(cur)
						if (tol_range<=1.00001d0*tol_range_max) then
							call SaveCurTime()
							if (shift_k_max>0.or.nFitCycles==2.or.n>0) then
								write(6,'(''['')',advance='NO')
								if (shift_k_max>0) then
									write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
									if (nFitCycles==2.or.n>0) write(6,'('', '')',advance='NO')
								end if
								if (nFitCycles==2) then
									write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
									if (n>0) write(6,'('', '')',advance='NO')
								end if
								if (n>0) write(6,'(''theta ='',F7.2,'' degrees'')',advance='NO') theta_deg(n)
								write(6,'(''] '')',advance='NO')
							end if
							write(6,'(''tol_range will be increased to'',F6.3,''.'')') tol_range
							call AdjustStartTime()
							goto 300
						end if
					end if
					if (tol_range>1.00001d0*tol_range_max) then
						cur=cur-1
						tol_range=tol_test(cur)
					end if
					if (n==0) then
						call SaveCurTime()
						if (shift_k_max>0.or.nFitCycles==2) then
							write(6,'(''['')',advance='NO')
							if (shift_k_max>0) then
								write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
								if (nFitCycles==2) write(6,'('', '')',advance='NO')
							end if
							if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
							write(6,'(''] '')',advance='NO')
						end if
						print '(''kmax-fitting error 2 in BREMS_FIT (CS[kmax->Inf] is too different from the original value).'')'
						call AdjustStartTime()
						if (iFitCycle<nFitCycles.or.fitRange_CS_2/=0) goto 4
						call SaveCurTime()
						print *
						call AdjustStartTime()
						if (shift_k/=0) goto 3
						ier=2
						if (stopOnError) then
							if (retry) then
								call SaveCurTime()
								print '(A)', 'An alternative CS-fitting mode will be applied.'
								print *
								call AdjustStartTime()
								failure=.true.
								return
							end if
							stop
						end if
						return
					end if
					errType(shift_k,n)=2
					nCorrect=nCorrect-1
					nErrTot_all(shift_k)=nErrTot_all(shift_k)+1
					nErr=nErr+1
					if (nErr==n) nInitialErrors=n
					if (nErr>nErrMax_final_all(shift_k)) nErrMax_final_all(shift_k)=nErr
					if (verbosity==2.or.verbosity==1.and.n<ifirst4.or.verbosity==0.and.n<ifirst4.and.nErr>nErrMax) then
						call SaveCurTime()
						if (shift_k_max>0.or.nFitCycles==2) then
							write(6,'(''['')',advance='NO')
							if (shift_k_max>0) then
								write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
								if (nFitCycles==2) write(6,'('', '')',advance='NO')
							end if
							if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
							write(6,'(''] '')',advance='NO')
						end if
						print '(''kmax-fitting error 2 in BREMS_FIT at theta ='',F7.2,'' degrees ('',A,''[kmax->Inf] is too different from the original value).'')', theta_deg(n),trim(dataStr)
						call AdjustStartTime()
					end if
					if (n<ifirst4.and.nErr>nErrMax) then
						call SaveCurTime()
						print '(''Too many consecutive fitting errors. This error can be prevented by increasing parameter nErrMax (it is currently equal to'',I4,'').'')', nErrMax
						if (tol_range_max<tol_range_max2*(1d0-1d-12)) then
							if (cur>=n_tol_test) then
								tol_range_max=tol_range_max2
							else if (tol_test(cur+1)<tol_range_max2*(1d0+1d-12)) then
								cur=cur+1
								tol_range=tol_test(cur)
								tol_range_max=tol_test(cur)
							else	
								tol_range_max=tol_range_max2
							end if
							write(6,'(''Fitting of the '',A,'' will be restarted with tol_range ='',F6.3,''.'')') trim(dataStr),tol_range
							call AdjustStartTime()
							goto 1 ! retry with a greater tol_range_max (=tol_range)
						end if
						call AdjustStartTime()
						if (iFitCycle<nFitCycles.or.fitRange_DCS_2/=0) goto 4
						call SaveCurTime()
						print *
						call AdjustStartTime()
						if (shift_k/=0) goto 3
						ier=2
						if (stopOnError) then
							if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
								dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
								dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
								if (createFiles.and.extrap_files/=0) then
									ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
									ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
									if (splineExt/=0) then
										ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
										ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
									end if
									ier=2
								end if
								call SaveCurTime()
								print *
								write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS.'')') trim(dataStr)
								print *
								call AdjustStartTime()
								splineRef(0:2)=0
								goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
							end if
							stop
						end if
						return
					end if
					if (fitMode==2.and.nCorrect==1) then
						call SaveCurTime()
						if (verbosity==2.or.verbosity==1.and.n<ifirst4.or.&
							iFitCycle==nFitCycles.and.fitRange_DCS_2==0.and.shift_k==0.and.stopOnError) then
							if (shift_k_max>0.or.nFitCycles==2) then
								write(6,'(''['')',advance='NO')
								if (shift_k_max>0) then
									write(6,'(''shift ='',i4,'', k_start ='',i4,'', k_end ='',i4,'', Nfit ='',i4)',advance='NO') shift_k, ifirst, kmax_tot, n1
									if (nFitCycles==2) write(6,'('', '')',advance='NO')
								end if
								if (nFitCycles==2) write(6,'(''cycle ='',i2)',advance='NO') iFitCycle
								write(6,'(''] '')',advance='NO')
							end if
							print '(''kmax-fitting error 2 in BREMS_FIT at theta ='',F7.2,'' degrees ('',A,''[kmax->Inf] is too different from the original value).'')', theta_deg(n),trim(dataStr)
						end if
						print '(A)', 'The number of points where the kmax-fitting was successful is too small.'
						call AdjustStartTime()
						if (iFitCycle<nFitCycles.or.fitRange_DCS_2/=0) goto 4
						call SaveCurTime()
						print *
						call AdjustStartTime()
						if (shift_k/=0) goto 3
						ier=2
						if (stopOnError) then
							if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
								dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
								dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
								if (createFiles.and.extrap_files/=0) then
									ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
									ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
									if (splineExt/=0) then
										ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
										ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
									end if
									ier=2
								end if
								call SaveCurTime()
								print *
								write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS.'')') trim(dataStr)
								print *
								call AdjustStartTime()
								splineRef(0:2)=0
								goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
							end if
							stop
						end if
						return
					end if
					exit
				else if (avg_period>avg_period_max) then
					errType(shift_k,n)=2
					nCorrect=nCorrect-1
					nErrTot_all(shift_k)=nErrTot_all(shift_k)+1
					nErr=nErr+1
					if (nErr==n) nInitialErrors=n
					if (nErr>nErrMax_final_all(shift_k)) nErrMax_final_all(shift_k)=nErr
					exit
				end if
				if (n>0) then
					if (isig_all(shift_k,n)/=isig_prev) isig_prev=isig_all(shift_k,n) ! possible only when isig(n)=-1 and isig_prev=1
					if (isig_all(shift_k,n)==1) then
						theta_range_limit(1)=n
					else if (theta_range_limit(2)==0) then
						theta_range_limit(2)=n
					end if
				end if
				if (fitMode>=0) then
					if (functionType==0) then
						m=m_opt
						p(1)=dlog(-b_opt)
						p(2)=dlog(d_opt)
						p(3)=h_opt
						SEmin=Pol_spl(p)
					end if
					do i=ifirst,kmax_tot
						if (functionType==0) then
							apprValue=y_appr(kmax_tot-i+1)-cs0
						else if (functionType==1) then
							apprValue=c_opt-isig_all(shift_k,n)*dexp(a_opt-1d0)*(i-offset)**(-d_opt-h_opt*(i-offset))
						else if (functionType==2) then
							apprValue=c_opt-isig_all(shift_k,n)*dexp(a_opt+b_opt*(i-offset)**(d_opt+h_opt*(i-offset)))
						end if
						residual=apprValue-f(i)
						rmsResidual_all(shift_k,n)=rmsResidual_all(shift_k,n)+residual**2
						corrResidual_all(shift_k,n)=corrResidual_all(shift_k,n)+residual*residual_prev
						residual_prev=residual
					end do
				end if
			end if
			if (isig_all(shift_k,n)==0.or.fitMode<0) then
				nErr=0
				c_opt=0d0
				ca_all(shift_k,n)=cs0+f(kmax_tot)
				m_all(shift_k,n)=0
				c_all(shift_k,n,-1:26)=0d0
				c_all(shift_k,n,0)=ca_all(shift_k,n)
				aa_all(shift_k,n)=0d0
				ba_all(shift_k,n)=0d0
				ha_all(shift_k,n)=0d0
				da_all(shift_k,n)=0d0
				relCorr_all(shift_k,n)=0d0
!				if (iFitCycle<nFitCycles) then
!					c_err(shift_k,n)=frange
!				else
					c_err(shift_k,n)=-frange
!				end if
				apprValue=f(kmax_tot)
				do i=ifirst,kmax_tot
					residual=apprValue-f(i)
					rmsResidual_all(shift_k,n)=rmsResidual_all(shift_k,n)+residual**2
					corrResidual_all(shift_k,n)=corrResidual_all(shift_k,n)+residual*residual_prev
					residual_prev=residual
				end do
			end if
			corrResidual_all(shift_k,n)=corrResidual_all(shift_k,n)/rmsResidual_all(shift_k,n)
			rmsResidual_all(shift_k,n)=dsqrt(rmsResidual_all(shift_k,n)/n1)
			exit
		end do
	end do

	do n=n0,n_end
		dcs_kmax_smoothed(n,1:2)=0d0
		do i=kmax_tot-avg_p_all(shift_k,n)+1,kmax_tot
			dcs_kmax_smoothed(n,1)=dcs_kmax_smoothed(n,1)+dcs(i,n)/dcs(i,0)
			dcs_kmax_smoothed(n,2)=dcs_kmax_smoothed(n,2)+dcs(i,n)
		end do
		dcs_kmax_smoothed(n,1:2)=dcs_kmax_smoothed(n,1:2)/avg_p_all(shift_k,n)
	end do
	if (fitMode/=0) then
		if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
			ref(1:npoints,5)=dcs_kmax_smoothed(1:npoints,1)
			ref(1:npoints,6)=dcs_kmax_smoothed(1:npoints,2)
		end if
		if (nCorrect<npoints) then
			if (errType(shift_k,1)>0) then
				do j1=2,npoints
					if (errType(shift_k,j1)<=0) exit
				end do
				do j2=j1+1,npoints
					if (errType(shift_k,j2)<=0) exit
				end do
				if (fitMode==1) then
					ca_all(shift_k,1)=dcs_kmax_smoothed(1,fit_SF_DCS)
				else if (fitMode==2) then
					coef_interp=dlog(ca_all(shift_k,j2)/ca_all(shift_k,j1))/(theta(j2)-theta(j1))
					ca_all(shift_k,1)=ca_all(shift_k,j1)*dexp(coef_interp*(theta(1)-theta(j1)))
				end if
				coef_relSD_interp=(dabs(c_err(shift_k,j2)/ca_all(shift_k,j2))-dabs(c_err(shift_k,j1)/ca_all(shift_k,j1)))/(theta(j2)-theta(j1))
				c_err(shift_k,1)=dabs(c_err(shift_k,j1)/ca_all(shift_k,j1)*ca_all(shift_k,1))
				errType(shift_k,1)=-errType(shift_k,1)
				nCorrect=nCorrect+1
				m_all(shift_k,1)=0
				c_all(shift_k,1,-1:26)=0d0
				c_all(shift_k,1,0)=ca_all(shift_k,1)
				aa_all(shift_k,1)=0d0
				ba_all(shift_k,1)=0d0
				da_all(shift_k,1)=0d0
				ha_all(shift_k,1)=0d0
				relCorr_all(shift_k,1)=0d0
				corrResidual_all(shift_k,1)=0d0
				rmsResidual_all(shift_k,1)=0d0
				if (iPass==Npasses) then
					kStart_all(shift_k,1)=0
					kEnd_all(shift_k,1)=0
				end if
			end if
			if (errType(shift_k,npoints)>0) then
				do j2=npoints-1,1,-1
					if (errType(shift_k,j2)<=0) exit
				end do
				do j1=j2-1,1,-1
					if (errType(shift_k,j1)<=0) exit
				end do
				if (fitMode==1) then
					ca_all(shift_k,npoints)=dcs_kmax_smoothed(npoints,fit_SF_DCS)
				else if (fitMode==2) then
					coef_interp=dlog(ca_all(shift_k,j2)/ca_all(shift_k,j1))/(theta(j2)-theta(j1))
					ca_all(shift_k,npoints)=ca_all(shift_k,j1)*dexp(coef_interp*(theta(npoints)-theta(j1)))
				end if
				coef_relSD_interp=(dabs(c_err(shift_k,j2)/ca_all(shift_k,j2))-dabs(c_err(shift_k,j1)/ca_all(shift_k,j1)))/(theta(j2)-theta(j1))
				c_err(shift_k,npoints)=dabs(c_err(shift_k,j2)/ca_all(shift_k,j2)*ca_all(shift_k,npoints))
				errType(shift_k,npoints)=-errType(shift_k,npoints)
				nCorrect=nCorrect+1
				m_all(shift_k,npoints)=0
				c_all(shift_k,npoints,-1:26)=0d0
				c_all(shift_k,npoints,0)=ca_all(shift_k,npoints)
				aa_all(shift_k,npoints)=0d0
				ba_all(shift_k,npoints)=0d0
				da_all(shift_k,npoints)=0d0
				ha_all(shift_k,npoints)=0d0
				relCorr_all(shift_k,npoints)=0d0
				corrResidual_all(shift_k,npoints)=0d0
				rmsResidual_all(shift_k,npoints)=0d0
				if (iPass==Npasses_DCS) then
					kStart_all(shift_k,npoints)=0
					kEnd_all(shift_k,npoints)=0
				end if
			end if
			n=0
			do while (n<npoints-1.and.nCorrect<npoints)
				n=n+1
				if (errType(shift_k,n)<=0) then
					if (errType(shift_k,n+1)<=0) cycle
					j1=n
					do j2=n+2,npoints
						if (errType(shift_k,j2)<=0) exit
					end do
					if (fitMode==2) coef_interp=dlog(ca_all(shift_k,j2)/ca_all(shift_k,j1))/(theta(j2)-theta(j1))
					coef_relSD_interp=(dabs(c_err(shift_k,j2)/ca_all(shift_k,j2))-dabs(c_err(shift_k,j1)/ca_all(shift_k,j1)))/(theta(j2)-theta(j1))
				else
					if (fitMode==1) then
						ca_all(shift_k,n)=dcs_kmax_smoothed(n,fit_SF_DCS)
					else
						ca_all(shift_k,n)=ca_all(shift_k,j1)*dexp(coef_interp*(theta(n)-theta(j1)))
					end if
					c_err(shift_k,n)=(dabs(c_err(shift_k,j1)/ca_all(shift_k,j1))+coef_relSD_interp*(theta(n)-theta(j1)))*ca_all(shift_k,n)
					errType(shift_k,n)=-errType(shift_k,n)
					nCorrect=nCorrect+1
					m_all(shift_k,n)=0
					c_all(shift_k,n,-1:26)=0d0
					c_all(shift_k,n,0)=ca_all(shift_k,n)
					aa_all(shift_k,n)=0d0
					ba_all(shift_k,n)=0d0
					da_all(shift_k,n)=0d0
					ha_all(shift_k,n)=0d0
					relCorr_all(shift_k,n)=0d0
					corrResidual_all(shift_k,n)=0d0
					rmsResidual_all(shift_k,n)=0d0
					if (iPass==Npasses) then
						kStart_all(shift_k,n)=0
						kEnd_all(shift_k,n)=0
					end if
				end if
			end do
			do n=1,npoints
				errType(shift_k,n)=-errType(shift_k,n)
			end do
		end if
		fitRange_DCS_2=fitRange_DCS_2+fitRange_DCS
	else
		fitRange_CS_2=fitRange_CS_2+fitRange_CS
	end if

	if (iFitCycle<nFitCycles) then
		rmsResidual_bak(n0:n_end)=rmsResidual_all(shift_k,n0:n_end)
		corrResidual_bak(n0:n_end)=corrResidual_all(shift_k,n0:n_end)
		kStart_bak(n0:n_end)=kStart_all(shift_k,n0:n_end)
		kEnd_bak(n0:n_end)=kEnd_all(shift_k,n0:n_end)
		avg_p_bak(n0:n_end)=avg_p_all(shift_k,n0:n_end)
		isig_bak(n0:n_end)=isig_all(shift_k,n0:n_end)
		extrap0_bak(n0:n_end)=extrap0_all(shift_k,n0:n_end)
		ca_bak(n0:n_end)=ca_all(shift_k,n0:n_end)
		m_bak(n0:n_end)=m_all(shift_k,n0:n_end)
		c_bak(n0:n_end,-1:26)=c_all(shift_k,n0:n_end,-1:26)
		aa_bak(n0:n_end)=aa_all(shift_k,n0:n_end)
		ba_bak(n0:n_end)=ba_all(shift_k,n0:n_end)
		da_bak(n0:n_end)=da_all(shift_k,n0:n_end)
		ha_bak(n0:n_end)=ha_all(shift_k,n0:n_end)
		relCorr_bak(n0:n_end)=relCorr_all(shift_k,n0:n_end)
		c_err_bak(n0:n_end)=c_err(shift_k,n0:n_end)
		rel_range_all_bak(n0:n_end)=rel_range_all(shift_k,n0:n_end)
		errType_bak(n0:n_end)=errType(shift_k,n0:n_end)
		if (fitMode/=0) then
			theta_range_limit_bak=theta_range_limit
			nErrTot_bak=nErrTot_all(shift_k)
			nErrMax_final_bak=nErrMax_final_all(shift_k)
		end if
	end if

	4 continue
end do

if (nFitCycles==2) then
	if (fitMode==0) then
		fitRange=fitRange_CS_2
		wt_Nfit=wt_Nfit_CS
	else
		fitRange=fitRange_DCS_2
		wt_Nfit=wt_Nfit_DCS
	end if
	do n=n0,n_end
		if (fitRange==1.or.fitRange==3.and.(errType(shift_k,n)/=0.and.errType_bak(n)==0.or.wt_Nfit==2.and.c_err_bak(n)==0d0)) then
			wt1=1d0
			wt2=0d0
			dcs_fitted(n)=ca_bak(n)
			c_err(shift_k,n)=c_err_bak(n)
			errType(shift_k,n)=errType_bak(n)
		else if (fitRange==2.or.dabs(ca_all(shift_k,n)-ca_bak(n))<-c_err(shift_k,n).or.errType(shift_k,n)==0.and.errType_bak(n)/=0.or.wt_Nfit==2.and.c_err(shift_k,n)==0d0.or.m_all(shift_k,n)>0.or.m_bak(n)>0) then
			wt1=0d0
			wt2=1d0
			dcs_fitted(n)=ca_all(shift_k,n)
		else
			i=1
			if (c_err(shift_k,n)<0d0.or.c_err_bak(n)<0d0) i=-1
			if (wt_Nfit==1) then
				wt1=1d0
				wt2=1d0
				dcs_fitted(n)=0.5d0*(ca_bak(n)+ca_all(shift_k,n))
				relCorr_all(shift_k,n)=0.5d0*(relCorr_bak(n)+relCorr_all(shift_k,n))
				if (rel_range_all_bak(n)>=tol_test(1).or.ca_all(shift_k,n)==ca_bak(n)) then
					c_err(shift_k,n)=0.5d0*dsqrt(dmin1(dabs(c_err_bak(n)),dabs(ca_all(shift_k,n)-ca_bak(n)))**2+dmax1(dabs(c_err(shift_k,n)),dabs(ca_all(shift_k,n)-ca_bak(n)))**2)
				else
					c_err(shift_k,n)=0.5d0*dsqrt(dmin1(dabs(c_err_bak(n)),dabs(ca_all(shift_k,n)-ca_bak(n)))**2+(ca_all(shift_k,n)-ca_bak(n))**2)
				end if
			else ! wt_Nfit = 2, c_err_bak(n)/=0.and.c_err(shift_k,n)/=0
				wt1=1d0/c_err_bak(n)**2
				wt2=1d0/c_err(shift_k,n)**2
				norm1=wt1+wt2
				wt1=wt1/norm1
				wt2=wt2/norm1
				dcs_fitted(n)=wt1*ca_bak(n)+wt2*ca_all(shift_k,n)
				relCorr_all(shift_k,n)=wt1*relCorr_bak(n)+wt2*relCorr_all(shift_k,n)
				c_err(shift_k,n)=dsqrt((wt1*(ca_bak(n)-dcs_fitted(n)))**2+(wt2*(ca_all(shift_k,n)-dcs_fitted(n)))**2+1d0/norm1)
			end if
			if (i<0) c_err(shift_k,n)=-c_err(shift_k,n)
		end if
		if (wt2==0d0) then
			rmsResidual_all(shift_k,n)=rmsResidual_bak(n)
			corrResidual_all(shift_k,n)=corrResidual_bak(n)
			kStart_all(shift_k,n)=kStart_bak(n)
			kEnd_all(shift_k,n)=kEnd_bak(n)
			avg_p_all(shift_k,n)=avg_p_bak(n)
			isig_all(shift_k,n)=isig_bak(n)
			extrap0_all(shift_k,n)=extrap0_bak(n)
			ca_all(shift_k,n)=ca_bak(n)
			m_all(shift_k,n)=m_bak(n)
			c_all(shift_k,n,-1:26)=c_bak(n,-1:26)
			aa_all(shift_k,n)=aa_bak(n)
			ba_all(shift_k,n)=ba_bak(n)
			da_all(shift_k,n)=da_bak(n)
			ha_all(shift_k,n)=ha_bak(n)
			relCorr_all(shift_k,n)=relCorr_bak(n)
		end if
	end do
	if (fitMode/=0.and.fitRange==1) then
		theta_range_limit=theta_range_limit_bak
		nErrTot_all(shift_k)=nErrTot_bak
		nErrMax_final_all(shift_k)=nErrMax_final_bak
	end if
else
	dcs_fitted(n0:n_end)=ca_all(shift_k,n0:n_end)
end if

c_err2_all(shift_k,0)=c_err(shift_k,0)
if (fitMode==0) then
	success(n0,shift_k)=.true.
	term0(shift_k,0)=dcs_fitted(0)
	term(shift_k,0)=dcs_fitted(0)
	DCS_integral1(shift_k)=0d0
	cycle
end if

splineRef_fitted_tmp(0:3)=splineRef_fitted(0:3)

!kmax_mu_start=kmax_tot-n1+1
kmax_mu_start=kmax_tot-nFitPoints(0,kmax_tot,2)+1

do j=1,2
	max_range=0d0
	max_range_end=0d0
	i_thrCorr(j)=0
	if (n_offset>=0.and.type_mu==2.and.fit_SF_DCS==2.and.nTries_mu>0.and.mode_mu/=0) cycle ! disable large-angle polynomial extrapolation when fitting the original DCS, if the alternative DCS is used and the mu-correction is applied at large angles
	do n=1,npoints
		relCorr=0d0
		do i=n,npoints
			if ((errType(shift_k,i)/=0.or.errType_bak(i)/=0).and.rel_range_all(shift_k,i)>1d-2) exit
			relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
			if (dabs(relCorr)>=thrCorr_extrap(j).or.relCorr>=maxPosCorr_extrap) exit
		end do
		if (relCorr>maxPosCorr_extrap) then
			max_range=0d0
			max_range_end=0d0
			i_thrCorr(j)=0
			exit
		end if
		range=theta_deg(max0(1,i-1))-theta_deg(n)
		if (range>max_range) then
			max_range=range
			i_thrCorr(j)=max0(1,i-1)
			max_range_end=theta_deg(i_thrCorr(j))
		end if
	end do
	if (max_range_end<thrAngle_extrap(1)-1d-12.or.max_range_end-max_range>start_extrap+1d-12.or.i_thrCorr(j)-i_start_extrap+1-nFit_extrap+1<minPoints_extrap) i_thrCorr(j)=0
end do
if (i_thrCorr(2)==0) then
	i_max_range_end=0
else if (i_thrCorr(1)>=i_thrCorr(2)) then
	i_max_range_end=i_thrCorr(2)
else if (i_thrCorr(1)>=i_thrAngle2) then
	i_max_range_end=i_thrCorr(1)
else if (i_thrCorr(2)>=i_thrAngle2) then
	i_max_range_end=i_thrAngle2
else
	i_max_range_end=i_thrCorr(2)
end if
if (extrap_largeAngles.and.i_max_range_end<i_max_range_end_0) i_max_range_end=i_max_range_end_0
i_max_range_end_0=i_max_range_end
if (i_max_range_end>0.and.i_max_range_end<npoints) then
	do i=i_start_extrap,npoints
		relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
!		if (errType(shift_k,i)/=0.or.errType_bak(i)/=0.or.c_err(shift_k,i)<=0d0.or.c_err_bak(i)<0d0.or.relCorr==0d0) then
		if (errType(shift_k,i)/=0.or.errType_bak(i)/=0) then
			wt_extrap(i)=0d0
			cycle
		end if
		wt_extrap(i)=1d0/dcs_fitted(i)**2
!		wt_extrap(i)=1d0/c_err(shift_k,i)**2
	end do
	if (n_mu_start<=i_start_extrap.and.n_mu_end>i_max_range_end.and.maxDiff_mu_extrap>0d0) then
		sum_xy=0d0
		sum_x2=0d0
		do n=i_start_extrap,i_max_range_end
			if (wt_extrap(n)==0d0) cycle
			tmp=(dcs(kmax_tot,n)-dcs(kmax_mu_start,n))/(dcs_fitted(n)-dcs(kmax_mu_start,n))
			sum_xy=sum_xy+wt_extrap(n)*tmp
			sum_x2=sum_x2+wt_extrap(n)*tmp**2
		end do
		mu_opt_cur=sum_xy/sum_x2
		do n=i_max_range_end+1,n_mu_end
			if (wt_extrap(n)==0d0) exit
			tmp=dcs(kmax_mu_start,n)+mu_opt_cur*(dcs(kmax_tot,n)-dcs(kmax_mu_start,n))
			if (dabs(tmp/dcs_fitted(n)-1d0)>=maxDiff_mu_extrap) exit
		end do
		i_max_range_end=n-1
	end if
end if
if (i_max_range_end>0.and.i_max_range_end<npoints) then
	n_wt_extrap_nonZero=0
	do i=i_start_extrap,i_max_range_end-nFit_extrap+1
		if (wt_extrap(i)/=0d0) n_wt_extrap_nonZero=n_wt_extrap_nonZero+1
	end do
	last_wt_extrap_nonZero=0
	if (wt_extrap(i-1)/=0d0) last_wt_extrap_nonZero=i-1
	do j=i,i_max_range_end
		if (wt_extrap(j)/=0d0) last_wt_extrap_nonZero=j
	end do
	if (n_wt_extrap_nonZero>=degree_extrap_max+3.and.last_wt_extrap_nonZero>0) then
		if (fitRef_extrap/=0) then
			do m=i_start_extrap,npoints
				if (wt_extrap(m)/=0d0) wt_extrap(m)=1d0
			end do		
			ref(1:npoints,0)=dcs_fitted(1:npoints)
			dcs_fitted(1:npoints)=dcs_fitted(1:npoints)/ref(1:npoints,2*fitRef_extrap)
		end if
		if (.not.allocated(y_appr_opt)) then
			allocate(y_appr_opt(i_start_extrap:npoints,degree_extrap_min:degree_extrap_max+1))
			allocate(y_err_opt(i_start_extrap:npoints,degree_extrap_min:degree_extrap_max+1))
		end if
		y_appr_opt(i_start_extrap:npoints,degree_extrap_min:degree_extrap_max+1)=0d0
		y_err_opt(i_start_extrap:npoints,degree_extrap_min:degree_extrap_max+1)=0d0
		do degree_extrap=degree_extrap_min,degree_extrap_max+1
			y_avg_opt(i_start_extrap:npoints)=0d0
			y_SD_opt(i_start_extrap:npoints)=0d0
			count_extrap=0
			do m=i_max_range_end-nFit_extrap+1,i_max_range_end
				if (wt_extrap(m)==0d0) cycle
				init_LinReg=.true.
				call LinReg_QP(sin2(1:npoints,2),dcs_fitted(1:npoints),wt_extrap,wt0_lo,.true.,c_err(shift_k,1:npoints),npoints,i_start_extrap,m-i_start_extrap+1,degree_extrap+1,1,dummy_subroutine_QP,1,parms,.false.,sum_fact,r(0,0:degree_extrap),r_lo(0:degree_extrap),r_err(0:degree_extrap),&
					y_appr,y_err,n_fit,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
				if (ier/=0) then
					if (degree_extrap<degree_extrap_min+2) then
						print '(''Error in BREMS_FIT (subroutine FIT): large-angle polynomial extrapolation cannot be performed because of a polynomial fitting error (degree of the polynomial is equal to '',I2,'').'')', degree_extrap
						print *
						stop
					end if
					degree_extrap_max=degree_extrap-2
					exit
				end if
				y_appr_opt(i_start_extrap:npoints,degree_extrap)=y_appr_opt(i_start_extrap:npoints,degree_extrap)+y_appr(i_start_extrap:npoints)/y_err(i_start_extrap:npoints)**2
				y_err_opt(i_start_extrap:npoints,degree_extrap)=y_err_opt(i_start_extrap:npoints,degree_extrap)+1d0/y_err(i_start_extrap:npoints)**2
				y_avg_opt(i_start_extrap:npoints)=y_avg_opt(i_start_extrap:npoints)+y_appr(i_start_extrap:npoints)
				y_SD_opt(i_start_extrap:npoints)=y_SD_opt(i_start_extrap:npoints)+y_appr(i_start_extrap:npoints)**2
				count_extrap=count_extrap+1
			end do
			if (ier/=0) exit
			y_appr_opt(i_start_extrap:npoints,degree_extrap)=y_appr_opt(i_start_extrap:npoints,degree_extrap)/y_err_opt(i_start_extrap:npoints,degree_extrap)
			y_err_opt(i_start_extrap:npoints,degree_extrap)=1/dsqrt(y_err_opt(i_start_extrap:npoints,degree_extrap))
			y_avg_opt(i_start_extrap:npoints)=y_avg_opt(i_start_extrap:npoints)/count_extrap
			if (count_extrap>1) then
				y_SD_opt(i_start_extrap:npoints)=(y_SD_opt(i_start_extrap:npoints)/count_extrap-y_avg_opt(i_start_extrap:npoints)**2)/(count_extrap-1)
				do i=i_start_extrap,npoints
					if (y_SD_opt(i)<0d0) y_SD_opt(i)=0d0
				end do
			else
				y_SD_opt(i_start_extrap:npoints)=0d0
			end if
			y_err_opt(i_start_extrap:npoints,degree_extrap)=dsqrt(y_err_opt(i_start_extrap:npoints,degree_extrap)**2+y_SD_opt(i_start_extrap:npoints))
		end do
		if (fitRef_extrap/=0) then
			dcs_fitted(1:npoints)=ref(1:npoints,0)
			ref(1:npoints,0)=1d0
		end if
		if (.not.extrap_largeAngles) then
			do degree_extrap=degree_extrap_min,degree_extrap_max
				rmsRelDiff=0d0
				rmsRelDiff2=0d0
				do i=i_start_extrap,npoints
					if (dabs(y_appr_opt(i,degree_extrap+1))>dabs(y_appr_opt(i,degree_extrap))) then
						tmp=dabs(y_appr_opt(i,degree_extrap+1)/y_appr_opt(i,degree_extrap)-1d0)
					else
						tmp=dabs(y_appr_opt(i,degree_extrap)/y_appr_opt(i,degree_extrap+1)-1d0)
					end if
					rmsRelDiff=rmsRelDiff+tmp**2
					if (degree_extrap>degree_extrap_min) then
						if (dabs(y_appr_opt(i,degree_extrap+1))>dabs(y_appr_opt(i,degree_extrap-1))) then
							tmp=dabs(y_appr_opt(i,degree_extrap+1)/y_appr_opt(i,degree_extrap-1)-1d0)
						else
							tmp=dabs(y_appr_opt(i,degree_extrap-1)/y_appr_opt(i,degree_extrap+1)-1d0)
						end if
						rmsRelDiff2=rmsRelDiff2+tmp**2
					end if
				end do
				rmsRelDiff=dsqrt(rmsRelDiff/(npoints-i_start_extrap+1))
				if (degree_extrap==degree_extrap_min) then
					degree_extrap_opt=degree_extrap
				else if (rmsRelDiff<rmsRelDiff_prev.and.rmsRelDiff<rmsRelDiff2.and.rmsRelDiff_prev<rmsRelDiff2) then
					degree_extrap_opt=degree_extrap
				else
					rmsRelDiff=rmsRelDiff_prev
					exit
				end if
				rmsRelDiff_prev=rmsRelDiff
			end do
			tmp=dmin1(y_appr_opt(last_wt_extrap_nonZero+1,degree_extrap_opt)/y_appr_opt(last_wt_extrap_nonZero,degree_extrap_opt),y_appr_opt(last_wt_extrap_nonZero+1,degree_extrap_opt)/dcs_fitted(last_wt_extrap_nonZero))
			do i=last_wt_extrap_nonZero+2,npoints
				tmp=dmin1(tmp,y_appr_opt(i,degree_extrap_opt)/y_appr_opt(last_wt_extrap_nonZero,degree_extrap_opt),y_appr_opt(i,degree_extrap_opt)/dcs_fitted(last_wt_extrap_nonZero))
			end do
			if (tmp<minRatio_extrap.or.1d0/tmp<minRatio_extrap) then
				i_max_range_end=0
			else
				if (rmsRelDiff>maxChange_extrap) then
					i_max_range_end=0
				else if (T(1)>3d0+1d-12.and.T(2)/T(1)<=tip_thr*(1d0+1d-14).and.success(n0,shift_k-1).and.stopOnError.and.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))/=0) then
					dcs_MA(1:kmax_tot0,0:npoints)=dcs_MA_bak(1:kmax_tot0,0:npoints)
					dcs(1:kmax_tot0,0:npoints)=dcs_MA(1:kmax_tot0,0:npoints)
					if (createFiles.and.extrap_files/=0) then
						ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
						ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_spline)//trim(suffix3a)//'.txt')
						if (splineExt/=0) then
							ier=unlink(trim(prefix3)//trim(fileName_DCS0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
							ier=unlink(trim(prefix3)//trim(fileName_shapeFn0)//trim(suffix_extrap)//trim(suffix3a)//'.txt')
						end if
						ier=0
					end if
					call SaveCurTime()
					print *
					write(6,'(''Fitting of the '',A,'' will be restarted without the angular spline fitting of the original partial-wave DCS in order to reduce errors at large angles.'')') trim(dataStr)
					print *
					call AdjustStartTime()
					splineRef(0:2)=0
					goto 100 ! redo the calculations using the moving average of the original (unfitted) partial-wave DCS
				end if
			end if
		end if
	else
		call SaveCurTime()
		print '(''[shift ='',I4,'']  Large-angle polynomial extrapolation cannot be performed, because the number of data points with non-zero weights is too small.'')', shift_k
		call AdjustStartTime()
		thrCorr_extrap(1:2)=0d0
		i_max_range_end=0
		i_max_range_end_0=0
		extrap_largeAngles=.false.
	end if
end if
if (i_max_range_end>0.and.(.not.extrap_largeAngles)) then
	extrap_largeAngles=.true.
	degree_extrap_min=degree_extrap_opt
	degree_extrap_max=degree_extrap_opt
	relCorr=dcs_fitted(i_max_range_end)/dcs(kmax_tot,i_max_range_end)-1d0
	call SaveCurTime()
	if (i_max_range_end==npoints) then
		print '(''[shift ='',I4,'']  The relative correction of the DCS due to kmax-fitting is equal to '',1pE8.1,'' at theta = '',0pF6.2,''.'')', shift_k,relCorr,theta_deg(npoints)
	else
		if (mod(degree_extrap_opt,10)==0.or.mod(degree_extrap_opt,10)>3.or.mod(degree_extrap_opt,100)>=11.and.mod(degree_extrap_opt,100)<=13) then
			number_suffix='th'
		else if (mod(degree_extrap_opt,10)==1) then
			number_suffix='st'
		else if (mod(degree_extrap_opt,10)==2) then
			number_suffix='nd'
		else ! mod(degree_extrap_opt,10) = 3
			number_suffix='rd'
		end if
		print '(''[shift ='',I4,'']  The absolute value of the relative correction of the DCS due to kmax-fitting does not exceed'',1pE8.1,'' at '',0pF6.2,'' < theta < '',F6.2,''. At greater angles, the DCS will be calculated by '',I2,A,''-degree polynomial extrapolation.'')',&
			shift_k,dabs(relCorr),start_extrap,theta_deg(i_max_range_end),degree_extrap_opt,trim(number_suffix)
	end if
	if ((.not.spline_theta_max_fitted_specified).and.dabs(spline_theta_max_fitted(1)-spline_theta_max_fitted_init(2))>1d-12.and.&
		splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0) then
		print '(''The endpoint of the angular spline-fitting interval will be changed to '',F6.2,'' degrees.'')', spline_theta_max_fitted_init(2)
	end if
	call AdjustStartTime()
end if
if (extrap_largeAngles) then
	if (type_mu==2.and.fit_SF_DCS==2.and.nTries_mu>0.and.mode_mu/=0) then
		call SaveCurTime()
		print '(A)', 'The "mu correction" of the DCS will not be applied in the current shift and in all subsequent shifts.'
		print *
		call AdjustStartTime()
		if (len_trim(fileName_mu_range)/=0.and.nBuffer_mu>0) then
			nBuffer_mu=nBuffer_mu+1
			buffer_mu(nBuffer_mu)=''
			call Write_buffer(0,fileName_mu_range,2,2,buffer_mu,nBuffer_mu,0,0,ier)
		end if
		fitEnd_mu=0d0
		nTries_mu=0
!		n_mu_end=0
!		n_mu_end_all=0
		mode_mu=0
		call AdjustStartTime()
	end if
	do i=i_max_range_end+1,npoints
		if (fitRef_extrap==0) then
			dcs_fitted(i)=y_appr_opt(i,degree_extrap_opt)
			c_err(shift_k,i)=dsqrt(y_err_opt(i,degree_extrap_opt)**2+(y_appr_opt(i,degree_extrap_opt+1)-dcs_fitted(i))**2)
	!		c_err(shift_k,i)=y_err_opt(i,degree_extrap_opt)
		else
			dcs_fitted(i)=y_appr_opt(i,degree_extrap_opt)*ref(i,2*fitRef_extrap)
			c_err(shift_k,i)=dsqrt((y_err_opt(i,degree_extrap_opt)*ref(i,2*fitRef_extrap))**2+(y_appr_opt(i,degree_extrap_opt+1)*ref(i,2*fitRef_extrap)-dcs_fitted(i))**2)
	!		c_err(shift_k,i)=y_err_opt(i,degree_extrap_opt)*ref(i,2*fitRef_extrap)
		end if
		errType(shift_k,i)=0
		errType_bak(i)=0
	end do
	if (.not.spline_theta_max_fitted_specified) then
		spline_theta_max_fitted(1:2)=spline_theta_max_fitted_init(2)
		n_spline_theta_max_fitted=1
		if (default_spline_rangeMinMax) then
			spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
			spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
		end if
		spline_theta_max_fitted_init(1:2)=spline_theta_max_fitted(1:2)
		n_spline_theta_max_fitted_init=n_spline_theta_max_fitted
	end if
else
	degree_extrap_max=degree_extrap_max0
end if

c_err2_all(shift_k,1:npoints)=c_err(shift_k,1:npoints)
wt(shift_k,1)=ieee_value(wt(shift_k,1),ieee_signaling_nan)
if (npoints>1) wt(shift_k,2:npoints)=wt(shift_k,1)
n_0wt=0 ! total number of points with zero weights
j=0 ! number of points with zero weights inside the interval theta > (180 + |spline_theta_max_thr|) / 2
do n=1,npoints
	if (errType(shift_k,n)/=0.or.&
		spline_maxRelErr>0d0.and.c_err(shift_k,n)/dcs_fitted(n)>=spline_maxRelErr.or.&
		n>=ifirst4.and.j>0.and.spline_combine/=2.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0) then
		! remove the error points and the points with large uncertainties (and if spline_combine < 2, then also all points after the first error inside the interval theta > (180 + |spline_theta_max_thr|) / 2)
		wt(shift_k,n)=0d0
		n_0wt=n_0wt+1
		if (n>=ifirst4) j=j+1
		if (errType(shift_k,n)==0) errType(shift_k,n)=-1
	end if
end do

mu_opt_cur=0d0

if (fit_SF_DCS==2.and.nTries_mu>0.and.mode_mu/=0) then

	dcs_SD_mu_cur(1:npoints)=0d0

	if (type_mu==1) then
		do i=1,n_mu_end
			relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
			if ((dabs(relCorr)>=mu_corr_thr.and.c_err(shift_k,i)>0d0).or.errType(shift_k,i)/=0.or.errType_bak(i)/=0) exit
		end do
	else
		do i=n_mu_start,npoints
			relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
			if ((dabs(relCorr)>=mu_corr_thr.and.c_err(shift_k,i)>0d0).or.errType(shift_k,i)/=0.or.errType_bak(i)/=0) exit
		end do
	end if

	if ((.not.createFiles).or.output_mu/=2) then
		fileName_mu_range=''
	else if (i_data==1) then
		fileName_mu_range=trim(prefix3_)//'mu.txt'
	else
		fileName_mu_range=trim(prefix3_)//'mu+.txt'
	end if

	if (type_mu==1.and.i>n_mu_end.or.type_mu==2.and.i>npoints) then

		if (len_trim(fileName_mu_range)/=0.and.nBuffer_mu>0) then
			nBuffer_mu=nBuffer_mu+1
			buffer_mu(nBuffer_mu)=''
			call Write_buffer(0,fileName_mu_range,2,2,buffer_mu,nBuffer_mu,0,0,ier)
		end if
		call SaveCurTime()
		print '(''[shift ='',I4,'']  The relative correction of the DCS due to kmax-fitting is less than '',F7.5,'' inside the entire angular interval where the "mu correction" has to be applied.'')', shift_k,mu_corr_thr
		print '(A)', 'The "mu correction" of the DCS will not be applied in the current shift and in all subsequent shifts.'
		print *
		call AdjustStartTime()
		fitEnd_mu=0d0
		nTries_mu=0
!		n_mu_end=0
!		n_mu_end_all=0
		mode_mu=0

	else

		avg_period=max(iabs(avg_period_min_DCS),1)
		if (avg_period_min_DCS==0.and.kmax_tot0>=80) avg_period=5
		if (mode_mu<=2) then
			fitDegree_mu_min_tmp=fitDegree_mu
			fitDegree_mu_max_tmp=fitDegree_mu
		else
			fitDegree_mu_min_tmp=fitDegree_mu_min(type_mu)
			fitDegree_mu_max_tmp=fitDegree_mu_max(type_mu)
		end if
		do i=n_mu_start,n_mu_end
			call FitInfo(dcs,i,n_mu_start,n_mu_end,n_symmetric,i>=i_avg_start_mu.and.i<=i_avg_end_mu,kmax_mu_start,kmax_tot0,kmax_tot,npoints,avg_p_all(shift_k,i),avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,tmp,.false.,isig_tmp)
			dcs_range=f(kmax_tot)
			mu(i,0)=(dcs_fitted(i)-cs0)/dcs_range
			do n=kmax_mu_start,kmax_tot
				mu(i,n)=f(n)/dcs_range
			end do
		end do
		i_start=n_mu_start
		i_end=i_start
		j=0
		max_range=0d0
		if (n_offset>=0) then
			do n=max0(n_mu_start,1+n_offset),n_mu_end
				do i=n,n_mu_end
					if (errType(shift_k,i)/=0.or.errType_bak(i)/=0) exit
!					if (dabs(dcs_fitted(i)/dcs(kmax_tot,i)-1d0)<thr_corr_plus(1)) exit ! include only points with relatively large corrections
					if (dabs(dcs_fitted(i)/dcs(kmax_tot,i)-1d0)<0.1d0) exit ! include only points with relatively large corrections
					if (dabs(DCS_relCorr_plus(i-n_offset))>=thr_corr_plus(2)) exit
				end do
				range=theta_deg(max0(1,i-1))-theta_deg(n)
				if (range>max_range) then
					i_start=n
					i_end=i-1
					j=i-n
					max_range=range
				end if
			end do
		end if
		if (j>=minPoints_mu.and.max_range>=minWidth_mu-1d-12) then
			do i=i_start,i_end
				call FitInfo(dcs,i,n_mu_start,n_mu_end,n_symmetric,.false.,kmax_mu_start,kmax_tot0,kmax_tot,npoints,avg_p_all(shift_k,i),avg_period_theta,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,tmp,.false.,isig_tmp)
				dcs_range=f(kmax_tot)
				ref(i,0)=(dcs_fitted_plus(i-n_offset)-cs0)/dcs_range
			end do
			mu0=quickMedian(i_end-i_start+1,ref(i_start:i_end,0))
			ref(i_start:i_end,0)=1d0
		else
			i_start=n_mu_start
			i_end=i_start
			j=0
			max_range=0d0
			do n=n_mu_start,n_mu_end
				do i=n,n_mu_end
					if (errType(shift_k,i)/=0.or.errType_bak(i)/=0) exit
					relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
					if (dabs(relCorr)<=thrCorr_mu.or.dabs(relCorr)>maxCorr_mu) exit
				end do
				range=theta_deg(max0(1,i-1))-theta_deg(n)
				if (range>max_range) then
					i_start=n
					i_end=i-1
					j=i-n
					max_range=range
				end if
			end do
			mu0=0d0
		end if
		mu_avg=0d0
		maxDev=0d0
		mu_ref=0d0
		ifirst_=0
		if (mu0==0.and.mode_mu>=2.and.j>=minPoints_mu.and.max_range>=minWidth_mu-1d-12) then
			pos=1
			do i=i_start,i_end
				dev(pos)=mu(i,0)-1d0
				if (i>=i_start+10) then
					median=quickMedian(11,dev)
					if (dabs(median)>dabs(maxDev)) maxDev=median
				end if
				pos=pos+1
				if (pos>11) pos=1
			end do
			if (dabs(maxDev)<maxDev_mu) then
				call Extrap_mu(kmax_mu_start,kmax_tot,kmax_tot0,i_start,i_end,npoints,mu,mu0,ier)
			end if
			if (mu0==0d0) then ! dabs(maxDev)>=maxDev_mu.or.ier/=0
				ifirst_=i_start
				ilast_=ifirst_
				j=0
				max_range=0d0
				do n=i_start,i_end
					do i=n,i_end
						relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
						if (dabs(relCorr)<tol_test(1).or.c_err(shift_k,i)<=0d0.or.mu(i,0)<=1d0) exit
					end do
					range=theta_deg(max0(1,i-1))-theta_deg(n)
					if (range>max_range) then
						ifirst_=n
						ilast_=i-1
						j=i-n
						max_range=range
					end if
				end do
				if (max_range>=minWidth_mu-1d-12.and.j>=minPoints_mu) then
					mu_ref=0d0
					tmp=0d0
					do i=ifirst_,ilast_
						wt_mu=1d0/(dcs_fitted(i)-dcs(kmax_mu_start,i))**2
!						wt_mu=1d0/c_err(shift_k,i)**2
						mu_ref=mu_ref+wt_mu*(dcs(kmax_tot,i)-dcs(kmax_mu_start,i))*(dcs_fitted(i)-dcs(kmax_mu_start,i))
						tmp=tmp+wt_mu*(dcs(kmax_tot,i)-dcs(kmax_mu_start,i))**2
					end do
					mu_ref=mu_ref/tmp
					mu_avg=mu_ref
				else
					ifirst_=0
				end if
			end if
		end if

		max_range=0d0
		do n=n_mu_start,n_mu_end
			do i=n,n_mu_end
				if (errType(shift_k,i)/=0.or.errType_bak(i)/=0) exit
				relCorr=dcs_fitted(i)/dcs(kmax_tot,i)-1d0
				if (dabs(relCorr)>maxCorr_mu2) exit
			end do
			range=theta_deg(max0(1,i-1))-theta_deg(n)
			if (range>max_range) max_range=range
		end do
		largeCorr=(max_range<minWidth_mu2-1d-12)
		OF_type_mu_tmp=OF_type_mu
		DCS_fit_mu_tmp=DCS_fit_mu
		fitRef_mu_tmp(type_mu)=fitRef_mu(type_mu)
		fitRef_start_tmp=fitRef_start
		fitRef_end_tmp=fitRef_end
		if (largeCorr) then
			OF_type_mu_tmp=1
			DCS_fit_mu_tmp=0
			splineRef_fitted_tmp(0)=0
			if (fitRef_mu(type_mu)==4) then
				fitRef_mu_tmp(type_mu)=3
				fitRef_start_tmp=1
			else if (fitRef_mu(type_mu)==-1) then
				fitRef_mu_tmp(type_mu)=1
				fitRef_start_tmp=1
			else if (fitRef_mu(type_mu)==-2) then
				fitRef_mu_tmp(type_mu)=2
				fitRef_start_tmp=2
			end if
		end if

		if (mu0==0d0.and.&
			(type_mu==1.and.n_theta_mu(1)/=0.and.n_theta_mu(1)>=n_mu_start.and.n_theta_mu(1)+MA_period_theta_mu-1<=n_mu_end.or.&
			 type_mu==2.and.n_theta_mu(2)/=0.and.n_theta_mu(2)<=n_mu_end.and.n_theta_mu(2)-MA_period_theta_mu+1>=n_mu_start)) then
			if (mu(n_theta_mu(type_mu),0)/=1d0) mu0=mu(n_theta_mu(type_mu),0)
		end if
		if (mode_mu>0) then
			if (mu0==0d0.and.mu_ref==0d0.and.dabs(mu_ref_max)>1d0) then
				do i=n_mu_start,n_mu_end
					call FitInfo0(dcs(1:kmax_tot0,i),kmax_mu_start,kmax_tot,avg_period,cs0,f,tmp)
					dcs_range=f(kmax_tot)
					do n=kmax_mu_start,kmax_tot
						mu(i,n)=f(n)/dcs_range
					end do
				end do
				call Extrap_mu(kmax_mu_start,kmax_tot,kmax_tot0,n_mu_start,n_mu_end,npoints,mu,mu_ref,ier)
				if (mu_ref>dabs(mu_ref_max)) mu_ref=0d0
			end if
			fileName_DCS_mu_tmp=''
			fitEnd_mu_max_min=180d0
			20 continue
			mu_opt=0d0
			if (mu_ref<=1d0.or.mu_ref_max<0d0.and.mu_ref>-mu_ref_max.or.mu0/=0d0.or.fitRef_start_tmp==fitRef_end_tmp) then
				if (mu0/=0d0) then
					write(message_prefix,'(''[shift ='',i4,'', fixed mu]'')') shift_k
					fit_end_offset_mu_min=fitEndOffset_mu0_min
					fit_end_offset_mu_max=fitEndOffset_mu0_max
				else
					write(message_prefix,'(''[shift ='',i4,'', minimization of |DCS_ext - DCS_mu|]'')') shift_k
					fit_end_offset_mu_min=fitEndOffset_mu_min
					fit_end_offset_mu_max=fitEndOffset_mu_max
				end if
				call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,maxDev,type_mu,OF_type_mu_tmp,DCS_fit_mu_tmp,fitRef_mu_tmp,fitRef_mu_opt,fitLog_mu,fitLog_mu_opt,tol_corr_mu,&
					nTries_mu,fit_end_offset_mu_min,fit_end_offset_mu_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min_tmp,fitDegree_mu_max_tmp,fitDegree_mu,npoints,ifirst_,ilast_,dcs_fitted,&
					kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot,tol_range_ratio_mu,mu_avg,mu0,mu_opt,verbosity_mu,&
					ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu,dcs_SD_mu_cur,dcs_SD_mu,fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu,nBuffer_mu,.false.,shift_k==0,message_prefix)
				if (nTries_mu>0.and.fitEnd_mu_max<fitEnd_mu_max_min) fitEnd_mu_max_min=fitEnd_mu_max
			else ! determine fitRef by comparison with the mu-corrected DCS corresponding to a fixed reference value of mu
				nTries_mu1=nTries_mu
				dcs_SD_mu_cur1(1:npoints)=0d0
				dcs_SD_mu1(1:npoints)=dcs_SD_mu(1:npoints)
				nBuffer_mu1=nBuffer_mu
				buffer_mu1=buffer_mu
				write(message_prefix,'(''[shift ='',i4,'', fixed reference mu]'')') shift_k
				call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,maxDev,type_mu,OF_type_mu_tmp,DCS_fit_mu_tmp,fitRef_mu_tmp,fitRef_mu_opt1,fitLog_mu,fitLog_mu_opt1,tol_corr_mu,&
					nTries_mu1,fitEndOffset_mu0_min,fitEndOffset_mu0_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min_tmp,fitDegree_mu_max_tmp,fitDegree_mu1,npoints,ifirst_,ilast_,dcs_fitted,&
					kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot,tol_range_ratio_mu,mu_avg,mu_ref,mu_opt,verbosity_mu,&
					ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu1,dcs_SD_mu_cur1,dcs_SD_mu1,fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu1,nBuffer_mu1,.false.,shift_k==0,message_prefix)
				if (nTries_mu1==0) then
					mu_ref=0d0
					goto 20
				end if
				if (fitEnd_mu_max<fitEnd_mu_max_min) fitEnd_mu_max_min=fitEnd_mu_max
				nTries_mu1=nTries_mu
				dcs_SD_mu1(1:npoints)=dcs_SD_mu(1:npoints)
				nBuffer_mu1=nBuffer_mu
				buffer_mu1=buffer_mu
				do fitRef=fitRef_start_tmp,fitRef_end_tmp
					if (fitRef_mu_tmp(type_mu)==-2.and.fitRef==1) cycle
					fitRef_mu_tmp2(type_mu)=fitRef
					mu_opt2(fitRef)=0d0
					nTries_mu2(fitRef)=nTries_mu1
					dcs_SD_mu_cur2(fitRef,1:npoints)=0d0
					dcs_SD_mu2(fitRef,1:npoints)=dcs_SD_mu1(1:npoints)
					nBuffer_mu2(fitRef)=nBuffer_mu1
					buffer_mu2(fitRef,0:buffer_size)=buffer_mu1
					write(message_prefix,'(''[shift ='',i4,'', minimization of |DCS_ext - DCS_mu|, fitRef = '',i1,'']'')') shift_k,fitRef
					call Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start_all,n_mu_end_all,w_all,maxDev,type_mu,OF_type_mu_tmp,DCS_fit_mu_tmp,fitRef_mu_tmp2,fitRef_mu_opt1,fitLog_mu,fitLog_mu_opt2(fitRef),tol_corr_mu,&
						nTries_mu2(fitRef),fitEndOffset_mu_min,fitEndOffset_mu_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min_tmp,fitDegree_mu_max_tmp,fitDegree_mu2(fitRef),npoints,ifirst_,ilast_,dcs_fitted,&
						kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot,tol_range_ratio_mu,mu_avg,mu0,mu_opt2(fitRef),verbosity_mu,&
						ref,x_spline(1:npoints,2),sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu2(fitRef,1:npoints),dcs_SD_mu_cur2(fitRef,1:npoints),dcs_SD_mu2(fitRef,1:npoints),&
						fitEnd_mu_max,fileName_DCS_mu_tmp,fileName_mu_range,buffer_mu2(fitRef,0:buffer_size),nBuffer_mu2(fitRef),.false.,shift_k==0,message_prefix)
					if (nTries_mu2(fitRef)>0.and.fitEnd_mu_max<fitEnd_mu_max_min) fitEnd_mu_max_min=fitEnd_mu_max
				end do
				if (ifirst_>0) then
					i_start=ifirst_
					i_end=ilast_
				else
					i_start=n_mu_start
					i_end=n_mu_end
				end if
				call BestFitRef(fitRef_start_tmp,fitRef_end_tmp,fitRef_mu_tmp(type_mu)==-2,nTries_mu2,mu_ref,mu_opt2,npoints,i_start,i_end,dcs_fitted_mu1,dcs_fitted_mu2,dcs_SD_mu_cur2,ifirst_>0,dcs_fitted,fitRef_mu_opt,fitRef_exclude)
				if (fitRef_mu_opt<0) then
					if (fitRef_exclude>=0) then ! possible only when fitRef_mu_tmp = 4 (all three reference functions)
						if (fitRef_exclude==0) then
							fitRef_mu_tmp(type_mu)=3 ! reference functions No. 1 and No. 2
							fitRef_start_tmp=1
						else if (fitRef_exclude==1) then
							fitRef_mu_tmp(type_mu)=-2 ! reference functions No. 0 and No. 2
						else ! fitRef_exclude = 2
							fitRef_mu_tmp(type_mu)=-1 ! reference functions No. 0 and No. 1
							fitRef_end_tmp=1
						end if
					end if
					mu_ref=0d0
					goto 20
				end if
				fitLog_mu_opt=fitLog_mu_opt2(fitRef_mu_opt)
				fitDegree_mu=fitDegree_mu2(fitRef_mu_opt)
				mu_opt=mu_opt2(fitRef_mu_opt)
				nTries_mu=nTries_mu2(fitRef_mu_opt)
				dcs_fitted_mu(1:npoints)=dcs_fitted_mu2(fitRef_mu_opt,1:npoints)
				dcs_SD_mu_cur(1:npoints)=dcs_SD_mu_cur2(fitRef_mu_opt,1:npoints)
				dcs_SD_mu(1:npoints)=dcs_SD_mu2(fitRef_mu_opt,1:npoints)
				nBuffer_mu=nBuffer_mu2(fitRef_mu_opt)
				buffer_mu=buffer_mu2(fitRef_mu_opt,0:buffer_size)
			end if
			if (shift_k==0.and.len_trim(fileName_mu_range)/=0.and.nBuffer_mu>0) call Write_buffer(0,fileName_mu_range,2,2,buffer_mu,nBuffer_mu,0,0,ier)
			if (.not.largeCorr) then
				do i=1,npoints
					dcs_fitted_mu(i)=dcs(kmax_mu_start,i)+mu_opt*(dcs(kmax_tot,i)-dcs(kmax_mu_start,i))
				end do
			end if
		else if (mu0/=0d0) then
			do i=1,npoints
				dcs_fitted_mu(i)=dcs(kmax_mu_start,i)+mu0*(dcs(kmax_tot,i)-dcs(kmax_mu_start,i))
			end do
		else
			call SaveCurTime()
			print '(A)', 'A fixed value of the final scale ratio mu=(DCS(kmax->Inf)-DCS(K''))/(DCS(K)-DCS(K'')) could not be determined.'
			print '(A)', 'The "mu correction" of the DCS will not be applied in the current shift and in all subsequent shifts.'
			print *
			call AdjustStartTime()
			fitEnd_mu=0d0
			nTries_mu=0
!			n_mu_end=0
!			n_mu_end_all=0
			mode_mu=0
		end if
	
	end if
	
	if (nTries_mu>0) then
		if (type_mu==2) then
			i_start=n_mu_start
			i_end=npoints
		else
			i_start=1
			i_end=n_mu_end
		end if
		diff_fitted_mu(1:npoints)=dcs_fitted_mu(1:npoints)/dcs_fitted(1:npoints)-1d0
		dcs_fitted(i_start:i_end)=dcs_fitted_mu(i_start:i_end)
		if (nTries_mu>1) then
			do n=i_start,i_end
				c_err(shift_k,n)=dsqrt(c_err(shift_k,n)**2+dcs_SD_mu_cur(n)**2)
				c_err2_all(shift_k,n)=c_err(shift_k,n)
			end do
		end if
		do n=i_start,i_end
			if (relCorr_thr>0d0.or.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
				relCorr_all(shift_k,n)=dcs_fitted(n)/dcs_MA(kmax_tot,n)-1d0
			else
				relCorr_all(shift_k,n)=dcs_fitted(n)/dcs(kmax_tot,n)-1d0
			end if
		end do
		j=0
		do n=i_start,i_end
			if (dcs_fitted(n)>0d0.and.(n<ifirst4.or.j==0)) then
				if (wt(shift_k,n)==0d0) then ! restore a non-zero weight (i.e., accept the point for spline fitting)
					wt(shift_k,n)=ieee_value(wt(shift_k,n),ieee_signaling_nan)
					errType(shift_k,n)=0
					n_0wt=n_0wt-1
				end if
			else if (wt(shift_k,n)/=0d0) then ! remove the negative values of the DCS and all points after the first error inside the interval theta > (180 + |spline_theta_max_thr|) / 2
				wt(shift_k,n)=0d0
				n_0wt=n_0wt+1
				if (n>=ifirst4) j=j+1
				if (errType(shift_k,n)==0) errType(shift_k,n)=-1
			end if
		end do
		if (type_mu==2.and.mode_mu>0) then
			if (skip_CS.and.i_start<=nInitialErrors) then
				print '(A)', 'Error in BREMS_FIT (subroutine FIT): the angle corresponding to the first non-error point is greater than the starting angle of the spline-fitting interval.'
				print *
				stop
			end if
			if (i_start>1) then
				do n=i_start,min0(i_start+19,npoints)
					if (errType(shift_k,n)/=0) exit
					if (largeCorr.and.theta_deg(n)>=fitEnd_mu_max_min.or.(.not.largeCorr).and.theta_deg(n)>=end_angle_mu) exit
				end do
				if (n==i_start+20) then
					avg_diff_mu=0d0
					do j=i_start,n-1
						avg_diff_mu=avg_diff_mu+diff_fitted_mu(j)
					end do
					avg_diff_mu=avg_diff_mu/(n-i_start)
					SD_diff_mu=0d0
					do j=i_start,n-1
						SD_diff_mu=SD_diff_mu+(diff_fitted_mu(j)-avg_diff_mu)**2
					end do
					SD_diff_mu=sqrt(SD_diff_mu/(n-i_start-1))
					if (dabs(avg_diff_mu)>2.093d0*SD_diff_mu/dsqrt(dble(n-i_start))) then
						! relative difference between the original kmax-fitted DCS and the mu-fitted DCS is statistically significant at the 95 % confidence level
						do n=i_start-1,1,-1
							c_err2_all(shift_k,n)=sqrt(c_err2_all(shift_k,n)**2+(dcs_fitted(n)*avg_diff_mu)**2)
						end do
						do n=i_start-1,1,-1
							if (dabs(diff_fitted_mu(n))>dabs(avg_diff_mu)+2.093d0*SD_diff_mu.or.diff_fitted_mu(n)*avg_diff_mu<=0d0) exit
						end do
						do j=i_start-1,n+1,-1
							dcs_fitted(j)=dcs_fitted_mu(j)
							if (relCorr_thr>0d0.or.splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) then
								relCorr_all(shift_k,j)=dcs_fitted(j)/dcs_MA(kmax_tot,j)-1d0
							else
								relCorr_all(shift_k,j)=dcs_fitted(j)/dcs(kmax_tot,j)-1d0
							end if
						end do
					end if
				end if
			end if
			if ((.not.spline_theta_min_fitted_specified).and.skip_CS) then
				do n=i_start-1,1,-1
					if (relCorr_all(shift_k,n)>=relCorr_spl_theta_CS_mode_thr.or.errType(shift_k,n)/=0) exit
				end do
				spline_theta_min_fitted(1:2)=theta_deg(n+1)
				n_spline_theta_min_fitted=1
			end if
			if (.not.spline_theta_max_fitted_specified) then
				if (largeCorr) then
					spline_theta_max_fitted(1:2)=fitEnd_mu_max_min
				else
					spline_theta_max_fitted(1:2)=end_angle_mu
				end if
				n_spline_theta_max_fitted=1
			end if
			if (default_spline_rangeMinMax.and.((.not.spline_theta_max_fitted_specified).or.(.not.spline_theta_min_fitted_specified).and.skip_CS)) then
				spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
				spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
			end if
		end if
	else
		mu_opt_cur=0d0
		n_mu_start=npoints+1
		n_mu_end=1
		splineRef_fitted(0:3)=splineRef_fitted_init(0:3)
		splineRef_fitted_tmp(0:3)=splineRef_fitted(0:3)
		if (type_mu==2.and.mode_mu/=0) then
			if (mode_mu>0) then
				spline_theta_min_fitted(1:2)=spline_theta_min_fitted_init(1:2)
				n_spline_theta_min_fitted=n_spline_theta_min_fitted_init
				spline_theta_max_fitted(1:2)=spline_theta_max_fitted_init(1:2)
				n_spline_theta_max_fitted=n_spline_theta_max_fitted_init
			end if
			if (default_spline_rangeMinMax) then
				spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
				spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
			end if
		end if
	end if

else if (fit_SF_DCS/=2.or.nTries_mu==0) then
	
	i_avg_start_mu=0
	i_avg_end_mu=0

end if

if (dble(n_0wt)/npoints>tol_0wt) then
	write(6, '(''Error in BREMS_FIT (subroutine FIT): the fraction of data points with zero weights is'',F7.4,'', which is greater than tol_0wt ='',F7.4,''.'')') dble(n_0wt)/npoints, tol_0wt
	print *
	stop
end if

do n=1,npoints
	if (wt(shift_k,n)/=0d0.and.relCorr_all(shift_k,n)<0d0) relCorr_all(shift_k,n)=relCorr_all(shift_k,n)/(1d0+relCorr_all(shift_k,n))
end do

term0(shift_k,1:npoints)=dcs_fitted(1:npoints)
if (splineRef_fitted_tmp(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.iPass==Npasses_DCS.and.(shift_k_mode/=1.or.spline_combine==0)) then
	if (fit_SF_DCS==1) then
		CS_ref_spline_=1d0
	else if (CS_ref_spline>0d0) then
		CS_ref_spline_=CS_ref_spline
	else
		CS_ref_spline_=dcs_fitted_avg2(1,0)
	end if
	call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(shift_k,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,relCorr_thr,&
		splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2_all(1:2,shift_k),splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted_tmp,splineArg_fitted,spline_log_fitted,&
		ref(1:npoints,0:6),order_ref(1:4,fit_SF_DCS),.false.,checkRef3,npoints+1,theta_deg(1:npoints),dcs_fitted(1:npoints),c_err2_all(shift_k,1:npoints),&
		splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2_all(shift_k),splineRef2_all(shift_k),splineArg2_all(shift_k),splineLog2_all(shift_k),&
		coef(-1:452,-1:450),n_fitted_all(shift_k),SSE_wt,SSE_all(shift_k),smallAngleExtrap,ifirst3,isign(min0(1,iabs(splineExt_fitted)),splineExt_fitted)*ifirst4,max_min_ratio_thr,relErr_tol_spl,spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax,n_relCorrRangeMax,smallAngleFraction,&
		relCorr_all(shift_k,1:npoints),extrap,spline_theta2_all(1:2,shift_k),.true.,splineIntWidth_min_all(shift_k),splineIntWidth_max_all(shift_k),err_rms_all(1:5,shift_k),err_max_all(1:5,shift_k),err_tot_all(shift_k),ifirst1_new,ifirst2_new)
end if
term(shift_k,1:npoints)=dcs_fitted(1:npoints)
DCS_integral1(shift_k)=DCS_int(term(shift_k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
avgRelErr_all(shift_k)=DCS_int(c_err(shift_k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)/DCS_integral1(shift_k)

success(n0,shift_k)=.true.
if (theta_range_limit(1)>0) then
	theta1=theta_deg(theta_range_limit(1))
else
	theta1=-1d0
end if
if (theta_range_limit(2)>0) then
	theta2=theta_deg(theta_range_limit(2))
else
	theta2=-1d0
end if
if (shift_k==0) then
	call SaveCurTime()
	print '(A,'' tol_range ='',1pE8.1,'',  theta_limits ='',0pF7.2,'' and'',F7.2)', trim(dataStr_final), tol_range,theta1,theta2
	if (stopOnError) print *
	call AdjustStartTime()
end if

3 continue

end do

if (fitMode/=0) then
	err=0d0
	do shift_k=-shift_k_max,0
		if (dabs(avgRelErr_all(shift_k))>err) err=dabs(avgRelErr_all(shift_k))
	end do
	if (err==0d0) err=1d0
	do shift_k=-shift_k_max,0
		if (avgRelErr_all(shift_k)==0d0) exit
	end do
	if (shift_k<=0) then
		do shift_k=-shift_k_max,0
			avgRelErr_all(shift_k)=err
		end do
	end if
end if
	
shift_k_opt(n0:n_end)=0
if (fitMode/=0.and.shift_k_mode>1.and.shiftSelection_DCS==4) then
	rmsDev_min=-1d0
	do shift_k=-shift_k_max,0
		if (.not.success(1,shift_k)) cycle
		rmsDev=dsqrt(SSE_all(shift_k)/n_fitted_all(shift_k))
		if (addDCSintegral) then
			if (fit_SF_DCS==1) then
				rmsDev=rmsDev+dabs(DCS_integral1(shift_k)-1d0)
			else ! fit_SF_DCS=2
				rmsDev=rmsDev+dabs(DCS_integral1(shift_k)/dcs_fitted_avg(0)-1d0)
			end if
		end if
		if (rmsDev_min<0d0.or.rmsDev<rmsDev_min) then
			rmsDev_min=rmsDev
			shift_k_opt(n0:npoints)=shift_k
		end if
	end do
else
	do n=n0,n_end
		do shift_k=-shift_k_max,0
			if ((.not.success(n0,shift_k)).or.n==0.and.range_min(0)>=0d0.and.range_all(shift_k,0)>range_ratio_max*range_min(0)) cycle
			if (range_min(n)<0d0.or.range_all(shift_k,n)<range_min(n)) range_min(n)=range_all(shift_k,n)
			if (rmsMovingAvgErr_min(n)<0d0.or.rmsMovingAvgErr_all(shift_k,n)<rmsMovingAvgErr_min(n)) rmsMovingAvgErr_min(n)=rmsMovingAvgErr_all(shift_k,n)
		end do
	end do
	if (shift_k_mode>1) then
		do n=n0,n_end
			if (n==0) then
				maxMovingAvgErrRatio=maxMovingAvgErrRatio_CS
				shiftSelection=shiftSelection_CS
			else
				maxMovingAvgErrRatio=maxMovingAvgErrRatio_DCS
				shiftSelection=shiftSelection_DCS
			end if
			totalPositiveRange=0d0
			totalNegativeRange=0d0
			nSuccess=0
			do shift_k=-shift_k_max,0
				if ((.not.success(n0,shift_k)).or.n==0.and.range_all(shift_k,0)>range_ratio_max*range_min(0)) cycle
				if (rmsMovingAvgErr_all(shift_k,n)>maxMovingAvgErrRatio*rmsMovingAvgErr_min(n)) cycle
				if (shiftSelection==1) then
					if (rmsResidual_cErr_min(n)<0d0.or.rmsResidual_all(shift_k,n)*dabs(c_err2_all(shift_k,n))<rmsResidual_cErr_min(n)) then
						rmsResidual_cErr_min(n)=rmsResidual_all(shift_k,n)*dabs(c_err2_all(shift_k,n))
						shift_k_opt(n)=shift_k
					end if
				else if (shiftSelection==2) then
					if (nSuccess==0) then
						minimum=term(shift_k,n)
						maximum=term(shift_k,n)
						shift_min=shift_k
						shift_max=shift_k
					else if (term(shift_k,n)<minimum) then
						minimum=term(shift_k,n)
						shift_min=shift_k
					else if (term(shift_k,n)>maximum) then
						maximum=term(shift_k,n)
						shift_max=shift_k
					end if
					if (isig_all(shift_k,n)>0) then
						totalPositiveRange=totalPositiveRange+range_all(shift_k,n)
					else if (isig_all(shift_k,n)<0) then
						totalNegativeRange=totalNegativeRange+range_all(shift_k,n)
					end if
					nSuccess=nSuccess+1
				else if (shiftSelection==3) then
					if (corrResidual_min(n)<0d0.or.corrResidual_all(shift_k,n)<corrResidual_min(n)) then
						corrResidual_min(n)=corrResidual_all(shift_k,n)
						shift_k_opt(n)=shift_k
					end if
				end if
			end do
			if (shiftSelection==2) then
				if (totalPositiveRange>totalNegativeRange) then
					shift_k_opt(n)=shift_max
				else if (totalPositiveRange<totalNegativeRange) then
					shift_k_opt(n)=shift_min
				end if
			end if
		end do
	end if
end if

nErrTot2(dat)=0
nErr=0
nErrMax_final2(dat)=0
if (fitMode/=0) theta_range_limit2(fit_SF_DCS,1:2)=0
do n=n0,n_end
	rmsResidual2(dat,n)=rmsResidual_all(shift_k_opt(n),n)
	kStart2(dat,n)=kStart_all(shift_k_opt(n),n)
	kEnd2(dat,n)=kEnd_all(shift_k_opt(n),n)
	if (kStart2(dat,n)<=0.or.kEnd2(dat,n)<=0) then
		nErrTot2(dat)=nErrTot2(dat)+1
		nErr=nErr+1
		if (nErr>nErrMax_final2(dat)) nErrMax_final2(dat)=nErr
	else
		nErr=0
	end if
	avg_p2(dat,n)=avg_p_all(shift_k_opt(n),n)
	isig2(dat,n)=isig_all(shift_k_opt(n),n)
	extrap02(dat,n)=extrap0_all(shift_k_opt(n),n)
	if (n>0) then
		if (isig2(dat,n)==1.and.n>=theta_range_limit2(fit_SF_DCS,1)) then
			theta_range_limit2(fit_SF_DCS,1)=n
		else if (isig2(dat,n)==-1.and.(theta_range_limit2(fit_SF_DCS,2)==0.or.n<=theta_range_limit2(fit_SF_DCS,2))) then
			theta_range_limit2(fit_SF_DCS,2)=n
		end if
	end if
	ca2(dat,n)=ca_all(shift_k_opt(n),n)
	ca2_err(dat,n)=c_err(shift_k_opt(n),n)
	m2(dat,n)=m_all(shift_k_opt(n),n)
	c2(dat,n,-1:26)=c_all(shift_k_opt(n),n,-1:26)
	aa2(dat,n)=aa_all(shift_k_opt(n),n)
	ba2(dat,n)=ba_all(shift_k_opt(n),n)
	da2(dat,n)=da_all(shift_k_opt(n),n)
	ha2(dat,n)=ha_all(shift_k_opt(n),n)
	rel_range2(dat,n)=rel_range_all(shift_k_opt(n),n)
end do

5 continue

nValidShifts=0
do shift_k=-shift_k_max,0
	if ((.not.success(n0,shift_k)).or.n0==0.and.range_all(shift_k,0)>range_ratio_max*range_min(0)) cycle
	nValidShifts=nValidShifts+1
	validShift(nValidShifts)=shift_k
end do

if (fitMode/=0.and.nValidShifts>1.and.spline_tolRelSD>0d0) then ! remove some points on the basis of the relative standard deviation over multiple shifts
	do j=1,nValidShifts
		shift_k=validShift(j)
		wt_bak(shift_k,1:npoints)=wt(shift_k,1:npoints)
	end do
	npoints2_0=0
	do n=1,npoints
		dcs_count=0
		do j=1,nValidShifts
			shift_k=validShift(j)
			if (wt(shift_k,n)/=0d0) dcs_count=dcs_count+1
		end do
		if (dcs_count/=0) npoints2_0=npoints2_0+1
	end do
	tol_SD=spline_tolRelSD/1.25d0
	npoints2=0
	do while(npoints2<npoints2_0/2)
		tol_SD=tol_SD*1.25d0
		npoints2=0
		do j=1,nValidShifts
			shift_k=validShift(j)
			wt(shift_k,1:npoints)=wt_bak(shift_k,1:npoints)
		end do
		do n=1,npoints
			dcs_avg=0d0
			dcs_count=0
			do j=1,nValidShifts
				shift_k=validShift(j)
				if (wt(shift_k,n)/=0d0) then
					dcs_avg=dcs_avg+term(shift_k,n)
					dcs_count=dcs_count+1
				end if
			end do
			if (dcs_count==0) cycle
			dcs_avg=dcs_avg/dcs_count
			dcs_SD=0d0
			if (dcs_count>1) then
				do j=1,nValidShifts
					shift_k=validShift(j)
					if (wt(shift_k,n)/=0d0) dcs_SD=dcs_SD+(term(shift_k,n)-dcs_avg)**2
				end do
				dcs_SD=dsqrt(dcs_SD/(dcs_count-1))
				if (dcs_SD>tol_SD*dcs_avg) then
					do j=1,nValidShifts
						wt(validShift(j),n)=0d0
					end do
					cycle
				end if
			end if
			npoints2=npoints2+1
		end do
	end do
end if

if (createFiles.and.output_interm0/=0.and.shift_k_mode==1.and.fitMode/=0.and.stopOnError) then
	if (fit_SF_DCS==1) then
		open(99,file=trim(prefix3)//'ShapeFn_interm0_'//trim(fileName_suffix))
	else
		open(99,file=trim(prefix3)//'DCS_interm0_'//trim(fileName_suffix))
	end if
	write(99,'(A22)',advance='NO') 'theta'
	do i=1,nValidShifts
		shift_k=validShift(i)
		if (shift_k==0) then
			write(99,'(3(A1,A22,''('',I1,'')''),A1,A4,''(''I1,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k,tab,'relCorr',shift_k,tab,'t',shift_k
		else if (shift_k>-10) then
			write(99,'(3(A1,A21,''('',I2,'')''),A1,A3,''(''I2,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k,tab,'relCorr',shift_k,tab,'t',shift_k
		else if (shift_k>-100) then
			write(99,'(3(A1,A20,''('',I3,'')''),A1,A2,''(''I3,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k,tab,'relCorr',shift_k,tab,'t',shift_k
		else
			write(99,'(3(A1,A19,''('',I4,'')''),A1,A1,''(''I4,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k,tab,'relCorr',shift_k,tab,'t',shift_k
		end if
	end do
	write(99,*)
	do n=1,npoints
		write(99,'(F22.17)',advance='NO') theta_deg(n)
		do i=1,nValidShifts
			shift_k=validShift(i)
			err=c_err(shift_k,n)
			if (err<0d0.and.rel_range_all(shift_k,n)>=tol_test(1)) err=-err
			write(99,'(1p,3(A1,1pE25.17),A1,I7)',advance='NO') tab,term0(shift_k,n),tab,err,tab,relCorr_all(shift_k,n),tab,errType(shift_k,n)
		end do
		write(99,*)
	end do
	close(99)
end if

if (fitMode/=0.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.shift_k_mode==1) then
	if (fit_SF_DCS==1) then
		CS_ref_spline_=1d0
	else if (CS_ref_spline>0d0) then
		CS_ref_spline_=CS_ref_spline
	else
		CS_ref_spline_=dcs_fitted_avg2(1,0)
	end if
	if (spline_combine==1) then
		term_bak(-shift_k_max:0,1:npoints)=term(-shift_k_max:0,1:npoints)
		wt_bak(-shift_k_max:0,1:npoints)=wt(-shift_k_max:0,1:npoints)
		call SplineFitting_alt(x_spline,shift_k_max,nValidShifts,validShift,wt(-shift_k_max:0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,&
			relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2(1:2),splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted,splineArg_fitted,spline_log_fitted,&
			ref(1:npoints,0:6),order_ref(1:4,fit_SF_DCS),.false.,checkRef3,npoints+1,theta_deg(1:npoints),term(-shift_k_max:0,1:npoints),c_err2_all(-shift_k_max:0,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,&
			minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2,splineRef2,splineArg2,splineLog2,coef(-1:452,-1:450),n_fitted,SSE_wt,SSE,smallAngleExtrap,ifirst3,isign(min0(1,iabs(splineExt_fitted)),splineExt_fitted)*ifirst4,max_min_ratio_thr,relErr_tol_spl,&
			spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax,n_relCorrRangeMax,smallAngleFraction,relCorr_all(-shift_k_max:0,1:npoints),extrap,spline_theta2(1:2),.true.,splineIntWidth_min2,splineIntWidth_max2,err_rms(1:5),err_max(1:5),err_tot,ifirst1_new,ifirst2_new)
		err_rms1_bak=err_rms(1)
		err_max1_bak=err_max(1)
		ref1(1:npoints)=1d0
		splineLog=0
		spl_fit_wt=splineFit_wt
		err=0d0
		do i=1,nValidShifts
			shift_k=validShift(i)
			DCS_integral1(shift_k)=DCS_int(term(shift_k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
			avgRelErr_all(shift_k)=DCS_int(c_err(shift_k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)/DCS_integral1(shift_k)
			if (dabs(avgRelErr_all(shift_k))>err) err=dabs(avgRelErr_all(shift_k))
		end do
		if (err==0d0) err=1d0
		do i=1,nValidShifts
			if (avgRelErr_all(validShift(i))==0d0) exit
		end do
		if (i<=nValidShifts) then
			do i=1,nValidShifts
				avgRelErr_all(validShift(i))=err
			end do
		end if
		do i=1,nValidShifts
			shift_k=validShift(i)
			splIntRatio2_all(1:2,shift_k)=splIntRatio2(1:2)
			nSplInt2_all(shift_k)=nSplInt2
			splineRef2_all(shift_k)=splineRef2
			splineArg2_all(shift_k)=splineArg2
			splineLog2_all(shift_k)=splineLog2
			spline_theta2_all(1:2,shift_k)=spline_theta2(1:2)
			splineIntWidth_min_all(shift_k)=splineIntWidth_min2
			splineIntWidth_max_all(shift_k)=splineIntWidth_max2
			if (splineFit_wt>0) then
				do n=1,npoints
					if (wt(shift_k,n)/=0d0) wt(shift_k,n)=1d0
				end do
			else
				do n=1,npoints
					if (wt(shift_k,n)/=0d0) wt(shift_k,n)=1d0/avgRelErr_all(shift_k)**2
				end do
			end if
			err_tot=dsqrt(TotalErr(0,1,validShift_tmp,npoints,ifirst1_new,ifirst2_new-ifirst1_new,term_bak(shift_k,1:npoints),term(shift_k,1:npoints),c_err2_all(shift_k,1:npoints),wt(shift_k,1:npoints),npoints+1,err_rms(1:5),err_max(1:5)))
			err_rms_all(1,shift_k)=err_rms1_bak
			err_rms_all(2:5,shift_k)=err_rms(2:5)
			err_max_all(1,shift_k)=err_max1_bak
			err_max_all(2:5,shift_k)=err_max(2:5)
			err_tot_all(shift_k)=dsqrt(Tot_err(err_rms_all(1:5,shift_k),splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,splineSF_wt,geomAvg_fitted,mainDevType_fitted,devCapType_fitted))
			wt(shift_k,1:npoints)=wt_bak(shift_k,1:npoints)
		end do
	end if
end if

if (createFiles.and.output_interm1/=0.and.shift_k_mode==1.and.fitMode/=0.and.stopOnError.and.spline_combine/=2.and.splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0) then
	if (fit_SF_DCS==1) then
		open(99,file=trim(prefix3)//'ShapeFn_interm1_'//trim(fileName_suffix))
	else
		open(99,file=trim(prefix3)//'DCS_interm1_'//trim(fileName_suffix))
	end if
	write(99,'(A22)',advance='NO') 'theta'
	do i=1,nValidShifts
		shift_k=validShift(i)
		if (shift_k==0) then
			write(99,'(A1,A22,''('',I1,'')'',A1,A12,''(''I1,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k
		else if (shift_k>-10) then
			write(99,'(A1,A21,''('',I2,'')'',A1,A11,''(''I2,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k
		else if (shift_k>-100) then
			write(99,'(A1,A20,''('',I3,'')'',A1,A10,''(''I3,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k
		else
			write(99,'(A1,A19,''('',I4,'')'',A1,A9,''(''I4,'')'')',advance='NO') tab,'fitted',shift_k,tab,'err',shift_k
		end if
	end do
	write(99,*)
	do n=1,npoints
		write(99,'(F22.17)',advance='NO') theta_deg(n)
		do i=1,nValidShifts
			shift_k=validShift(i)
			write(99,'(A1,1pE25.17,A1,E15.7)',advance='NO') tab,term(shift_k,n),tab,c_err2_all(shift_k,n)
		end do
		write(99,*)
	end do
	close(99)
	write(buffer_interm1(0),'(A10,2(A1,A25),A1,A5,   2(A1,A18),A1,A6,2(A1,A25),2(A1,A15),3(A1,A6),   2(5X,5(A1,A15)),   5X,A1,A15,5X,   2(A1,A25,A1,A15),   2(A1,A))') 'Z',tab,'T1(MeV)',tab,'Ep(MeV)',tab,'shift',&
		tab,'spline_theta_min',tab,'spline_theta_max',tab,'nKnots',tab,'splIntRatio_1',tab,'splIntRatio_2',tab,'minSplIntWidth',tab,'maxSplIntWidth',tab,'splRef',tab,'splArg',tab,'splLog',&
		tab,'err1_rms',tab,'err2_rms',tab,'err3_rms',tab,'err4_rms',tab,'err5_rms',tab,'err1_max',tab,'err2_max',tab,'err3_max',tab,'err4_max',tab,'err5_max',tab,'err_tot',tab,'DCS_first',tab,'relErr_first',tab,'DCS_last',tab,'relErr_last',&
		tab,trim(CS_DCS_timestamp_header(1)),tab,trim(CS_DCS_timestamp_header(2))
	do i=1,nValidShifts
		shift_k=validShift(i)
		write(buffer_interm1(i),'(F10.6,1p,2(A1,E25.17),A1,I5,   2(A1,0pF18.10),A1,I6,1p,2(A1,E25.17),2(A1,0pF15.9),   3(A1,I6),   1p,2(5X,5(A1,E15.7)),   5X,A1,E15.7,5X,   2(A1,E25.17,A1,E15.7),   A1,'//trim(CS_DCS_timestamp_format(1))//',A1,'//trim(CS_DCS_timestamp_format(2))//')')&
			Z,tab,T(1),tab,Ep,tab,shift_k,   tab,spline_theta2_all(1,shift_k),tab,spline_theta2_all(2,shift_k),tab,nSplInt2_all(shift_k)+1,tab,splIntRatio2_all(1,shift_k),tab,splIntRatio2_all(2,shift_k),tab,splineIntWidth_min_all(shift_k),tab,splineIntWidth_max_all(shift_k),&
			tab,splineRef2_all(shift_k),tab,splineArg2_all(shift_k),tab,splineLog2_all(shift_k),&
			tab,err_rms_all(1,shift_k),tab,err_rms_all(2,shift_k),tab,err_rms_all(3,shift_k),tab,err_rms_all(4,shift_k),tab,err_rms_all(5,shift_k),tab,err_max_all(1,shift_k),tab,err_max_all(2,shift_k),tab,err_max_all(3,shift_k),tab,err_max_all(4,shift_k),tab,err_max_all(5,shift_k),&
			tab,err_tot_all(shift_k),tab,term(shift_k,1),tab,c_err2_all(shift_k,1)/term(shift_k,1),tab,term(shift_k,npoints),tab,c_err2_all(shift_k,npoints)/term(shift_k,npoints),   tab,CS_DCS_timestamp(1),tab,CS_DCS_timestamp(2)
	end do
	buffer_interm1(nValidShifts+1)=''
	nBuffer_interm1=nValidShifts+1
	if (i_data==1) then
		fn=trim(prefix3_)//'Data_interm1.txt'
	else
		fn=trim(prefix3_)//'Data_interm1+.txt'
	end if
	call Write_buffer(0,fn,2,2,buffer_interm1,nBuffer_interm1,0,0,ier)
end if

nValidShifts_bak=nValidShifts
validShift_bak(1:nValidShifts)=validShift(1:nValidShifts)
do n=n0,n_end
	if (n==0) then
		maxMovingAvgErrRatio=maxMovingAvgErrRatio_CS
		shiftSelection=shiftSelection_CS
		maxShiftErrRatio=maxShiftErrRatio_CS
		wt_avg=wt_avg_CS
		nAvg=nAvg_CS
		fractAvg=fractAvg_CS
		SDratio=SDratio_CS
	else
		maxMovingAvgErrRatio=maxMovingAvgErrRatio_DCS
		shiftSelection=shiftSelection_DCS
		maxShiftErrRatio=maxShiftErrRatio_DCS
		wt_avg=wt_avg_DCS
		nAvg=nAvg_DCS
		fractAvg=fractAvg_DCS
		SDratio=SDratio_DCS
	end if
	if (shift_k_mode==1) then
		nValidShifts=nValidShifts_bak
		validShift(1:nValidShifts)=validShift_bak(1:nValidShifts)
	else
		nValidShifts=0
		do shift_k=-shift_k_max,0
			if ((.not.success(n0,shift_k)).or.n==0.and.range_all(shift_k,0)>range_ratio_max*range_min(0)) cycle
			if (shiftSelection==4) then
				if (shift_k/=shift_k_opt(n)) cycle
			else
				if (rmsMovingAvgErr_all(shift_k,n)>maxMovingAvgErrRatio*rmsMovingAvgErr_min(n)) cycle
				if (shiftSelection==1) then
					if (rmsResidual_all(shift_k,n)*dabs(c_err2_all(shift_k,n))>maxShiftErrRatio*rmsResidual_cErr_min(n)) cycle
				else if (shiftSelection==2) then
					if (term(shift_k,n)>maxShiftErrRatio*term(shift_k_opt(n),n).or.term(shift_k,n)<1d0/maxShiftErrRatio*term(shift_k_opt(n),n)) cycle
				else if (shiftSelection==3) then
					if (corrResidual_all(shift_k,n)>maxShiftErrRatio*corrResidual_min(n)) cycle
				end if
			end if
			nValidShifts=nValidShifts+1
			validShift(nValidShifts)=shift_k
		end do
	end if
	nAvgMin=max0(min0(nAvg,shift_k_max+1),idnint(fractAvg*(shift_k_max+1)))
	do i=1,nValidShifts-1 ! sort the shifts by the absolute uncertainty
		do j=i+1,nValidShifts
			if (dabs(c_err2_all(validShift(j),n))<dabs(c_err2_all(validShift(i),n))) then
				shift_k=validShift(j)
				validShift(j)=validShift(i)
				validShift(i)=shift_k
			end if
		end do
	end do
	j=min0(nAvgMin,nValidShifts)
	maxErr=dabs(c_err2_all(validShift(j),n))
	medianErr=dabs(c_err2_all(validShift(j/2+1),n))
	if (j/2*2==j) medianErr=0.5d0*(medianErr+dabs(c_err2_all(validShift(j/2),n)))
	j_start=1
	j_incr=1
	if (nValidShifts>nAvgMin) then
		nValidShifts0=nAvgMin
		do j=nAvgMin+1,nValidShifts
			shift_k=validShift(j)
			if (rel_range_all(shift_k,n)>=tol_test(1).or.c_err2_all(shift_k,n)>0d0) cycle
			nValidShifts0=nValidShifts0+1
			validShift(j)=validShift(nValidShifts0)
			validShift(nValidShifts0)=shift_k
		end do
		do j=nValidShifts0+1,nValidShifts
			if (dabs(c_err2_all(validShift(j),n))>SDratio*medianErr) exit
		end do
		nValidShifts=j-1
		j_end=nValidShifts
		do j=1,nValidShifts
			if (validShift(j)==0) exit
		end do
		if (j<nValidShifts) then ! shift No. 0 is kept at the end of the list
			if (j>nValidShifts0) then
				validShift(j)=validShift(nValidShifts)
				validShift(nValidShifts)=0
			else
				validShift(j)=validShift(1)
				validShift(1)=0
				j_start=nValidShifts
				j_end=1
				j_incr=-1
			end if
		end if
	else
		nValidShifts0=nValidShifts
		j_end=nValidShifts
		do j=1,nValidShifts
			if (validShift(j)==0) exit
		end do
		if (j<nValidShifts) then ! shift No. 0 is kept at the end of the list
			validShift(j)=validShift(nValidShifts)
			validShift(nValidShifts)=0
		end if
	end if
	i=0
	wtErr2_sum=0d0
	norm1=0d0
	norm2=0d0
	do j=j_start,j_end,j_incr
		shift_k=validShift(j)
		err=c_err2_all(shift_k,n)
		if (wt_avg==1) then
			w=1d0
		else if (n==0.or.splineFit_wt>0) then
			if (j<=nValidShifts0.or.c_err2_all(shift_k,n)==0d0) then
				if (j<=nValidShifts0.and.maxErr/=0d0) then
					err=maxErr
				else
					err=1d-10*dabs(term(shift_k,n))
				end if
			end if
			w=1d0/err**2
		else
			w=1d0/avgRelErr_all(shift_k)**2
		end if
		w2=w*w
		if (shift_k_mode==1.and.shift_k/=0.or.shift_k_mode>1.and.i<0.or.& ! i is the number of the last valid shift
			rel_range_all(shift_k,n)>=tol_test(1).or.c_err2_all(shift_k,n)>0d0) then
			if (shift_k_mode>1.and.nObs_DCS2(dat,n)==1.and.rel_range_all(i,n)<tol_test(1).and.c_err2_all(i,n)<=0d0) then
				! Move shift No. i from the "special case" category to the "regular" category
				if (fit_SF_DCS==2.or.n==0) then
					dcs_fitted_avg2(dat,n)=w_prev*term(i,n)
					if (DCS_integral1(i)/=0d0) then
						shapeFn_fitted_avg2(dat,n)=w_prev*(term(i,n)/DCS_integral1(i))
					else if (n/=0) then
						shapeFn_fitted_avg2(dat,n)=w_prev*(term(i,n)/dcs_fitted_avg2(1,0))
					end if
				else ! fit_SF_DCS=1, n>0
					shapeFn_fitted_avg2(dat,n)=w_prev*term(i,n)
					dcs_fitted_avg2(dat,n)=w_prev*(term(i,n)*dcs_fitted_avg2(1,0))
				end if
				wtErr2_sum=w2_prev*err_prev**2
				norm1=w_prev
				norm2=w2_prev
				relCorr_avg2(dat,n)=w_prev*relCorr_all(i,n)
			end if
			if (fit_SF_DCS==2.or.n==0) then
				dcs_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)+w*term(shift_k,n)
				! The angular integral of the SF is required to be exactly 1:
				if (DCS_integral1(shift_k)/=0d0) then
					shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)+w*term(shift_k,n)/DCS_integral1(shift_k)
				else if (n/=0) then
					shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)+w*term(shift_k,n)/dcs_fitted_avg2(1,0)
				end if
			else ! fit_SF_DCS=1, n>0
				shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)+w*term(shift_k,n)
				! The angular integral of the DCS is required to be exactly DCS_integral1(shift_k)*dcs_fitted_avg(0):
				dcs_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)+w*term(shift_k,n)*dcs_fitted_avg2(1,0)
			end if
			wtErr2_sum=wtErr2_sum+w2*err**2
			norm1=norm1+w
			norm2=norm2+w2
			relCorr_avg2(dat,n)=relCorr_avg2(dat,n)+w*relCorr_all(shift_k,n)
			nObs_DCS2(dat,n)=nObs_DCS2(dat,n)+1
		else ! special case (identified by negative uncertainties of the kmax-fitted DCS and kmax-fitted SF)
			if (fit_SF_DCS==2.or.n==0) then
				dcs_fitted_avg2(dat,n)=term(shift_k,n)
				dcs_fitted_SD2(dat,n)=-range_all(shift_k,n)
				! The angular integral of the SF is required to be exactly 1:
				if (DCS_integral1(shift_k)/=0d0) then
					shapeFn_fitted_avg2(dat,n)=term(shift_k,n)/DCS_integral1(shift_k)
					shapeFn_fitted_SD2(dat,n)=-range_all(shift_k,n)/DCS_integral1(shift_k)
				else if (n/=0) then
					shapeFn_fitted_avg2(dat,n)=term(shift_k,n)/dcs_fitted_avg2(1,0)
					shapeFn_fitted_SD2(dat,n)=-range_all(shift_k,n)/dcs_fitted_avg2(1,0)
				end if
			else ! fit_SF_DCS=1, n>0
				shapeFn_fitted_avg2(dat,n)=term(shift_k,n)
				shapeFn_fitted_SD2(dat,n)=-range_all(shift_k,n)
				! The angular integral of the DCS is required to be exactly DCS_integral1(shift_k)*dcs_fitted_avg(0):
				dcs_fitted_avg2(dat,n)=term(shift_k,n)*dcs_fitted_avg2(1,0)
				dcs_fitted_SD2(dat,n)=-range_all(shift_k,n)*dcs_fitted_avg2(1,0)
			end if
			nObs_DCS2(dat,n)=1
			norm2=0d0 ! another indicator of the special case
			relCorr_avg2(dat,n)=relCorr_all(shift_k,n)
		end if
		i=shift_k
		err_prev=err
		w_prev=w
		w2_prev=w2
	end do
	if (norm2>0d0) then ! at this point, dcs_fitted_SD2(dat,n)=0 and shapeFn_fitted_SD2(dat,n)=0
		if (wt_avg==1) then
			dcs_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)/nObs_DCS2(dat,n)
			shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)/nObs_DCS2(dat,n)
			relCorr_avg2(dat,n)=relCorr_avg2(dat,n)/nObs_DCS2(dat,n)
		else
			dcs_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)/norm1
			shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)/norm1
			relCorr_avg2(dat,n)=relCorr_avg2(dat,n)/norm1
		end if
		if (nObs_DCS2(dat,n)>1) then ! Calculate the standard deviations.
			! The values of "..._avg2,SD2(dat,n) will be subsequently updated due to angular smoothing and extrapolation.
			do j=1,nValidShifts
				shift_k=validShift(j)
				if (wt_avg==1) then
					w2=1d0
				else if (n==0.or.splineFit_wt>0) then
					if (j>nValidShifts0.and.c_err2_all(shift_k,n)/=0d0) then
						err=c_err2_all(shift_k,n)
					else if (j<=nValidShifts0.and.maxErr/=0d0) then
						err=maxErr
					else
						err=1d-10*dabs(term(shift_k,n))
					end if
					w2=1d0/err**4
				else
					w2=1d0/avgRelErr_all(shift_k)**4
				end if
				if (fit_SF_DCS==2.or.n==0) then
					dcs_fitted_SD2(dat,n)=dcs_fitted_SD2(dat,n)+w2*(term(shift_k,n)-dcs_fitted_avg2(dat,n))**2
					if (DCS_integral1(shift_k)/=0d0) then
						shapeFn_fitted_SD2(dat,n)=shapeFn_fitted_SD2(dat,n)+w2*(term(shift_k,n)/DCS_integral1(shift_k)-shapeFn_fitted_avg2(dat,n))**2
					else
						shapeFn_fitted_SD2(dat,n)=shapeFn_fitted_SD2(dat,n)+w2*(term(shift_k,n)/dcs_fitted_avg2(1,0)-shapeFn_fitted_avg2(dat,n))**2
					end if
				else ! fit_SF_DCS=1, n>0
					shapeFn_fitted_SD2(dat,n)=shapeFn_fitted_SD2(dat,n)+w2*(term(shift_k,n)-shapeFn_fitted_avg2(dat,n))**2
					dcs_fitted_SD2(dat,n)=dcs_fitted_SD2(dat,n)+w2*(term(shift_k,n)*dcs_fitted_avg2(1,0)-dcs_fitted_avg2(dat,n))**2
				end if
			end do
			dcs_fitted_SD2(dat,n)=dsqrt(dcs_fitted_SD2(dat,n)/norm2*nObs_DCS2(dat,n)/(nObs_DCS2(dat,n)-1))
			shapeFn_fitted_SD2(dat,n)=dsqrt(shapeFn_fitted_SD2(dat,n)/norm2*nObs_DCS2(dat,n)/(nObs_DCS2(dat,n)-1))
		end if
		if (theorSD/=0) then
			if (fit_SF_DCS==2.or.n==0) then
				dcs_fitted_SD2(dat,n)=dsqrt(dcs_fitted_SD2(dat,n)**2+wtErr2_sum/norm2)
				if (n/=0) shapeFn_fitted_SD2(dat,n)=dsqrt(shapeFn_fitted_SD2(dat,n)**2+wtErr2_sum/norm2*(shapeFn_fitted_avg2(dat,n)/dcs_fitted_avg2(dat,n))**2)
			else ! fit_SF_DCS=1, n>0
				shapeFn_fitted_SD2(dat,n)=dsqrt(shapeFn_fitted_SD2(dat,n)**2+wtErr2_sum/norm2)
				dcs_fitted_SD2(dat,n)=dsqrt(dcs_fitted_SD2(dat,n)**2+wtErr2_sum/norm2*(dcs_fitted_avg2(dat,n)/shapeFn_fitted_avg2(dat,n))**2)
			end if
		end if
	end if
end do

if (fitMode==0) cycle

if (splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.shift_k_mode==1) then
	! spline_combine<2: additional angular spline fitting for smoothing the spline-fitted DCS after the averaging over multiple shifts.
	! spline_combine=2: angular spline fitting of the average kmax-fitted DCS.
	wt(0,1)=ieee_value(wt(0,1),ieee_signaling_nan)
	if (npoints>1) wt(0,2:npoints)=wt(0,1)
	if (spline_combine/=2) then
		spline_theta_min_fitted_tmp(1:2)=spline_theta_min_fitted_init(1)
		n_spline_theta_min_fitted_tmp=1
		spline_theta_max_fitted_tmp(1:2)=spline_theta_max_fitted_init(2)
		n_spline_theta_max_fitted_tmp=1
		splineInt_min_fitted_tmp=min0(5,splineInt_min_fitted)
		splineInt_max_fitted_tmp=180
		nSplineKnots_max_fitted_tmp=62
		if (spline_theta_min_fitted(1)==0d0.and.n_spline_theta_min_fitted==1) then
			splineRef_fitted_tmp(0:3)=0
			splineArg_fitted_tmp(1)=3
			splineArg_fitted_tmp(2)=1
			spline_log_fitted_tmp(1)=1
			spline_log_fitted_tmp(2)=0
			do j=1,nValidShifts
				shift_k=validShift(j)
				if (splineRef2_all(shift_k)==0) then
					splineRef_fitted_tmp(0)=1
				else if (splineRef2_all(shift_k)==1) then
					splineRef_fitted_tmp(1)=1
				else if (splineRef2_all(shift_k)==2) then
					splineRef_fitted_tmp(2)=1
				else
					splineRef_fitted_tmp(3)=1
				end if
				if (splineArg2_all(shift_k)<splineArg_fitted_tmp(1)) splineArg_fitted_tmp(1)=splineArg2_all(shift_k)
				if (splineArg2_all(shift_k)>splineArg_fitted_tmp(2)) splineArg_fitted_tmp(2)=splineArg2_all(shift_k)
				if (splineLog2_all(shift_k)<spline_log_fitted_tmp(1)) spline_log_fitted_tmp(1)=splineLog2_all(shift_k)
				if (splineLog2_all(shift_k)>spline_log_fitted_tmp(2)) spline_log_fitted_tmp(2)=splineLog2_all(shift_k)
			end do
		else
			splineRef_fitted_tmp(0:3)=splineRef_fitted(0:3)
			splineArg_fitted_tmp(1:2)=splineArg_fitted(1:2)
			spline_log_fitted_tmp(1:2)=spline_log_fitted(1:2)
		end if
		CS_ref_spline_=0d0
		if (mainDevType_fitted==4) then
			mainDevType_fitted_=0
		else
			mainDevType_fitted_=mainDevType_fitted
		end if
		spline_theta_rangeMin_tmp=spline_theta_max_fitted_tmp(1)-spline_theta_min_fitted_tmp(2)
		spline_theta_rangeMax_tmp=spline_theta_max_fitted_tmp(2)-spline_theta_min_fitted_tmp(1)
		relCorrRangeMax_tmp(1:2)=0d0
		n_relCorrRangeMax_tmp=1
	else
		spline_theta_min_fitted_tmp(1:2)=spline_theta_min_fitted(1:2)
		n_spline_theta_min_fitted_tmp=n_spline_theta_min_fitted
		spline_theta_max_fitted_tmp(1:2)=spline_theta_max_fitted(1:2)
		n_spline_theta_max_fitted_tmp=n_spline_theta_max_fitted
		splineInt_min_fitted_tmp=splineInt_min_fitted
		splineInt_max_fitted_tmp=splineInt_max_fitted
		nSplineKnots_max_fitted_tmp=nSplineKnots_max_fitted
		splineRef_fitted_tmp(0:3)=splineRef_fitted(0:3)
		splineArg_fitted_tmp(1:2)=splineArg_fitted(1:2)
		spline_log_fitted_tmp(1:2)=spline_log_fitted(1:2)
		if (fit_SF_DCS==1) then
			CS_ref_spline_=1d0
		else if (CS_ref_spline>0d0) then
			CS_ref_spline_=CS_ref_spline
		else
			CS_ref_spline_=dcs_fitted_avg2(1,0)
		end if
		mainDevType_fitted_=mainDevType_fitted
		spline_theta_rangeMin_tmp=spline_theta_rangeMin
		spline_theta_rangeMax_tmp=spline_theta_rangeMax
		relCorrRangeMax_tmp(1:2)=relCorrRangeMax(1:2)
		n_relCorrRangeMax_tmp=n_relCorrRangeMax
	end if
	ifirst4_tmp=isign(min0(1,iabs(splineExt_fitted)),splineExt_fitted)*ifirst4
	if (nValidShifts>1.or.spline_combine==2) then
		if (fit_SF_DCS==1) then
			err_bak(1:npoints)=shapeFn_fitted_SD2(dat,1:npoints)
			call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
				splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
				ref(1:npoints,0:6),order_ref(1:4,1),.false.,checkRef3,npoints+1,theta_deg(1:npoints),shapeFn_fitted_avg2(dat,1:npoints),shapeFn_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,&
				minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2,splineRef2,splineArg2,splineLog2,coef(-1:452,-1:450),n_fitted,SSE_wt,SSE,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
				spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2(1:2),.true.,splineIntWidth_min2,splineIntWidth_max2,err_rms(1:5),err_max(1:5),err_tot,ifirst1_new,ifirst2_new)
			do n=1,npoints
				if (dabs(err_bak(n))>=dabs(shapeFn_fitted_SD2(dat,n))) shapeFn_fitted_SD2(dat,n)=err_bak(n)
			end do
		else ! fit_SF_DCS=2
			err_bak(1:npoints)=dcs_fitted_SD2(dat,1:npoints)
			call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
				splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
				ref(1:npoints,0:6),order_ref(1:4,2),.false.,checkRef3,npoints+1,theta_deg(1:npoints),dcs_fitted_avg2(dat,1:npoints),dcs_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,&
				minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2,splineRef2,splineArg2,splineLog2,coef(-1:452,-1:450),n_fitted,SSE_wt,SSE,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
				spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2(1:2),.true.,splineIntWidth_min2,splineIntWidth_max2,err_rms(1:5),err_max(1:5),err_tot,ifirst1_new,ifirst2_new)
			do n=1,npoints
				if (dabs(err_bak(n))>=dabs(dcs_fitted_SD2(dat,n))) dcs_fitted_SD2(dat,n)=err_bak(n)
			end do
		end if
		if (spline_combine==2) then
			if (theta_deg(1)==0d0.and.(spline_theta_min_fitted_tmp(1)>0d0.or.n_spline_theta_min_fitted_tmp>1)) then ! Additional smoothing at small angles (< spline_theta_min_fitted_tmp(1))
				spline_theta_min_fitted_tmp(1:2)=0d0
				n_spline_theta_min_fitted_tmp=1
				spline_theta_max_fitted_tmp(1:2)=180d0
				n_spline_theta_max_fitted_tmp=1
				splineInt_min_fitted_tmp=min0(5,splineInt_min_fitted)
				splineInt_max_fitted_tmp=180
				nSplineKnots_max_fitted_tmp=62
				if (spline_theta_min_fitted(1)==0d0.and.n_spline_theta_min_fitted==1) then
					splineRef_fitted_tmp(0:3)=0
					splineRef_fitted_tmp(splineRef2)=1
					splineArg_fitted_tmp(1:2)=splineArg2
					spline_log_fitted_tmp(1:2)=splineLog2
				else
					splineRef_fitted_tmp(0:3)=splineRef_fitted(0:3)
					splineArg_fitted_tmp(1:2)=splineArg_fitted(1:2)
					spline_log_fitted_tmp(1:2)=spline_log_fitted(1:2)
				end if
				spline_theta_rangeMin_tmp=spline_theta_max_fitted_tmp(1)-spline_theta_min_fitted_tmp(2)
				spline_theta_rangeMax_tmp=spline_theta_max_fitted_tmp(2)-spline_theta_min_fitted_tmp(1)
				relCorrRangeMax_tmp(1:2)=0d0
				n_relCorrRangeMax_tmp=1
				wt(0,1)=ieee_value(wt(0,1),ieee_signaling_nan)
				if (npoints>1) wt(0,2:npoints)=wt(0,1)
				if (fit_SF_DCS==1) then
					err_bak(1:npoints)=shapeFn_fitted_SD2(dat,1:npoints)
					call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
						splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2_tmp(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
						ref(1:npoints,0:6),order_ref(1:4,1),.false.,checkRef3,npoints+1,theta_deg(1:npoints),shapeFn_fitted_avg2(dat,1:npoints),shapeFn_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,&
						devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2_tmp,splineRef2,splineArg2,splineLog2,coef_tmp(-1:452,-1:450),n_fitted_tmp,SSE_wt_tmp,SSE_tmp,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
						spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2_tmp(1:2),.true.,splineIntWidth_min2_tmp,splineIntWidth_max2_tmp,&
						err_rms_tmp(1:5),err_max_tmp(1:5),err_tot_tmp,ifirst1_new,ifirst2_new)
					do n=1,npoints
						if (dabs(err_bak(n))>=dabs(shapeFn_fitted_SD2(dat,n))) shapeFn_fitted_SD2(dat,n)=err_bak(n)
					end do
				else ! fit_SF_DCS=2
					err_bak(1:npoints)=dcs_fitted_SD2(dat,1:npoints)
					call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
						splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2_tmp(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
						ref(1:npoints,0:6),order_ref(1:4,2),.false.,checkRef3,npoints+1,theta_deg(1:npoints),dcs_fitted_avg2(dat,1:npoints),dcs_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,&
						minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2_tmp,splineRef2,splineArg2,splineLog2,coef_tmp(-1:452,-1:450),n_fitted_tmp,SSE_wt_tmp,SSE_tmp,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
						spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2_tmp(1:2),.true.,splineIntWidth_min2_tmp,splineIntWidth_max2_tmp,&
						err_rms_tmp(1:5),err_max_tmp(1:5),err_tot_tmp,ifirst1_new,ifirst2_new)
					do n=1,npoints
						if (dabs(err_bak(n))>=dabs(dcs_fitted_SD2(dat,n))) dcs_fitted_SD2(dat,n)=err_bak(n)
					end do
				end if
			end if
			if (fit_SF_DCS==1) then
				avg_first=shapeFn_fitted_avg2(dat,1)
				avg_last=shapeFn_fitted_avg2(dat,npoints)
				SD_first=shapeFn_fitted_SD2(dat,1)
				SD_last=shapeFn_fitted_SD2(dat,npoints)
			else ! fit_SF_DCS=2
				avg_first=dcs_fitted_avg2(dat,1)
				avg_last=dcs_fitted_avg2(dat,npoints)
				SD_first=dcs_fitted_SD2(dat,1)
				SD_last=dcs_fitted_SD2(dat,npoints)
			end if
			if (createFiles.and.output_interm1/=0) then
				write(buffer_interm1(0),'(A10,2(A1,A25),A1,A5,   2(A1,A18),A1,A6,2(A1,A25),2(A1,A15),3(A1,A6),   2(5X,5(A1,A15)),   5X,A1,A15,5X,   2(A1,A25,A1,A15),   2(A1,A))') 'Z',tab,'T1(MeV)',tab,'Ep(MeV)',tab,'shift',&
					tab,'spline_theta_min',tab,'spline_theta_max',tab,'nKnots',tab,'splIntRatio_1',tab,'splIntRatio_2',tab,'minSplineIntervalWidth',tab,'maxSplineIntervalWidth',tab,'splRef',tab,'splArg',tab,'splLog',&
					tab,'err1_rms',tab,'err2_rms',tab,'err3_rms',tab,'err4_rms',tab,'err5_rms',tab,'err1_max',tab,'err2_max',tab,'err3_max',tab,'err4_max',tab,'err5_max',tab,'err_tot',tab,'DCS_first',tab,'relErr_first',tab,'DCS_last',tab,'relErr_last',&
					tab,trim(CS_DCS_timestamp_header(1)),tab,trim(CS_DCS_timestamp_header(2))
				write(buffer_interm1(1),'(F10.6,1p,2(A1,E25.17),A1,I5,   2(A1,0pF18.10),A1,I6,1p,2(A1,E25.17),2(A1,0pF15.9),   3(A1,I6),   1p,2(5X,5(A1,E15.7)),   5X,A1,E15.7,5X,   2(A1,E25.17,A1,E15.7),   A1,'//trim(CS_DCS_timestamp_format(1))//',A1,'//trim(CS_DCS_timestamp_format(2))//')')&
					Z,tab,T(1),tab,Ep,tab,0,   tab,spline_theta2(1),tab,spline_theta2(2),tab,nSplInt2+1,tab,splIntRatio2(1),tab,splIntRatio2(2),tab,splineIntWidth_min2,tab,splineIntWidth_max2,&
					tab,splineRef2,tab,splineArg2,tab,splineLog2,   tab,err_rms(1),tab,err_rms(2),tab,err_rms(3),tab,err_rms(4),tab,err_rms(5),tab,err_max(1),tab,err_max(2),tab,err_max(3),tab,err_max(4),tab,err_max(5),tab,err_tot,&
					tab,avg_first,tab,SD_first/avg_first,tab,avg_last,tab,SD_last/avg_last,   tab,CS_DCS_timestamp(1),tab,CS_DCS_timestamp(2)
				if (i_data==1) then
					buffer_interm1(2)=''
					nBuffer_interm1=2
					fn=trim(prefix3_)//'Data_interm1.txt'
				else
					nBuffer_interm1=1
					fn=trim(prefix3_)//'Data_interm1+.txt'
				end if
				call Write_buffer(0,fn,2,2,buffer_interm1,nBuffer_interm1,0,0,ier)
			end if
		end if
	else
		if (theta_deg(1)==0d0.and.(spline_theta_min_fitted(1)>0d0.or.n_spline_theta_min_fitted>1)) then ! Additional smoothing at small angles (< spline_theta_min_fitted(1))
			wt(0,1)=ieee_value(wt(0,1),ieee_signaling_nan)
			if (npoints>1) wt(0,2:npoints)=wt(0,1)
			if (fit_SF_DCS==1) then
				err_bak(1:npoints)=shapeFn_fitted_SD2(dat,1:npoints)
				call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
					splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2_tmp(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
					ref(1:npoints,0:6),order_ref(1:4,1),.false.,checkRef3,npoints+1,theta_deg(1:npoints),shapeFn_fitted_avg2(dat,1:npoints),shapeFn_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,&
					minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2_tmp,splineRef2,splineArg2,splineLog2,coef_tmp(-1:452,-1:450),n_fitted_tmp,SSE_wt_tmp,SSE_tmp,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
					spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2_tmp(1:2),.true.,splineIntWidth_min2_tmp,splineIntWidth_max2_tmp,&
					err_rms_tmp(1:5),err_max_tmp(1:5),err_tot_tmp,ifirst1_new,ifirst2_new)
				do n=1,npoints
					if (dabs(err_bak(n))>=dabs(shapeFn_fitted_SD2(dat,n))) shapeFn_fitted_SD2(dat,n)=err_bak(n)
				end do
			else ! fit_SF_DCS=2
				err_bak(1:npoints)=dcs_fitted_SD2(dat,1:npoints)
				call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,n_spline_theta_min_fitted_tmp,spline_theta_max_fitted_tmp,n_spline_theta_max_fitted_tmp,relCorr_thr,splineIntRatio1_thr_fitted,&
					splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2_tmp(1:2),splineInt_min_fitted_tmp,splineInt_max_fitted_tmp,nSplineKnots_max_fitted_tmp,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,&
					ref(1:npoints,0:6),order_ref(1:4,2),.false.,checkRef3,npoints+1,theta_deg(1:npoints),dcs_fitted_avg2(dat,1:npoints),dcs_fitted_SD2(dat,1:npoints),splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,CS_ref_spline_,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,&
					minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,nSplInt2_tmp,splineRef2,splineArg2,splineLog2,coef_tmp(-1:452,-1:450),n_fitted_tmp,SSE_wt_tmp,SSE_tmp,smallAngleExtrap,ifirst3,ifirst4_tmp,max_min_ratio_thr,relErr_tol_spl,&
					spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_avg2(dat,1:npoints),extrap,spline_theta2_tmp(1:2),.true.,splineIntWidth_min2_tmp,splineIntWidth_max2_tmp,&
					err_rms_tmp(1:5),err_max_tmp(1:5),err_tot_tmp,ifirst1_new,ifirst2_new)
				do n=1,npoints
					if (dabs(err_bak(n))>=dabs(dcs_fitted_SD2(dat,n))) dcs_fitted_SD2(dat,n)=err_bak(n)
				end do
			end if
		end if
		if (spline_combine==0) then
			shift_k=validShift(1)
			splIntRatio2(1:2)=splIntRatio2_all(1:2,shift_k)
			nSplInt2=nSplInt2_all(shift_k)
			splineRef2=splineRef2_all(shift_k)
			splineArg2=splineArg2_all(shift_k)
			splineLog2=splineLog2_all(shift_k)
			n_fitted=n_fitted_all(shift_k)
			SSE=SSE_all(shift_k)
			spline_theta2(1:2)=spline_theta2_all(1:2,shift_k)
			splineIntWidth_min2=splineIntWidth_min_all(shift_k)
			splineIntWidth_max2=splineIntWidth_max_all(shift_k)
			err_rms(1:5)=err_rms_all(1:5,shift_k)
			err_max(1:5)=err_max_all(1:5,shift_k)
			err_tot=err_tot_all(shift_k)
		end if
	end if
end if
if (fit_SF_DCS==1) then
	DCS_integral_avg2(dat)=DCS_int(shapeFn_fitted_avg2(dat,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
else ! fit_SF_DCS=2
	DCS_integral_avg2(dat)=DCS_int(dcs_fitted_avg2(dat,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
end if

do n=1,npoints
	if (fit_SF_DCS==1) then
		dcs_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)*dcs_fitted_avg2(1,0)
		dcs_fitted_SD2(dat,n)=shapeFn_fitted_SD2(dat,n)*dcs_fitted_avg2(1,0)
		if (addDCSintegral) then ! to ensure that the shape function is normalized
			shapeFn_fitted_avg2(dat,n)=shapeFn_fitted_avg2(dat,n)/DCS_integral_avg2(dat)
			shapeFn_fitted_SD2(dat,n)=shapeFn_fitted_SD2(dat,n)/DCS_integral_avg2(dat)
		end if
	else ! fit_SF_DCS=2
		if (addDCSintegral) then ! to ensure that the shape function is normalized
			shapeFn_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)/DCS_integral_avg2(dat)
			shapeFn_fitted_SD2(dat,n)=dcs_fitted_SD2(dat,n)/DCS_integral_avg2(dat)
		else
			shapeFn_fitted_avg2(dat,n)=dcs_fitted_avg2(dat,n)/dcs_fitted_avg2(1,0)
			shapeFn_fitted_SD2(dat,n)=dcs_fitted_SD2(dat,n)/dcs_fitted_avg2(1,0)
		end if
	end if
end do
if (fit_SF_DCS==1.and.addDCSintegral) DCS_integral_avg2(dat)=DCS_integral_avg2(dat)*dcs_fitted_avg2(1,0)

end do

end do

n_dat=0 ! number of times when a given dataset (SF or DCS) was flagged as the optimal one
fit_SF_DCS=iabs(fit_SF_DCS0)
do n=0,nmax
	if (n==0.or.iabs(fit_SF_DCS0)<3) then
		dat=1
	else if (n>n_mu_end.and.n_mu_end>n_mu_start) then
		dat=1
		fit_SF_DCS=1
	else
		dat=2
		fit_SF_DCS=2
	end if
	if (n>0) n_dat(dat)=n_dat(dat)+1
	dataType(n)=fit_SF_DCS
	dcs_fitted_avg(n)=dcs_fitted_avg2(dat,n)
	dcs_fitted_SD(n)=dcs_fitted_SD2(dat,n)
	shapeFn_fitted_avg(n)=shapeFn_fitted_avg2(dat,n)
	shapeFn_fitted_SD(n)=shapeFn_fitted_SD2(dat,n)
	nObs_DCS(n)=nObs_DCS2(dat,n)
	rmsResidual(n)=rmsResidual2(dat,n)
	kStart(n)=kStart2(dat,n)
	kEnd(n)=kEnd2(dat,n)
	avg_p(n)=avg_p2(dat,n)
	isig(n)=isig2(dat,n)
	ca(n)=ca2(dat,n)
	ca_err(n)=ca2_err(dat,n)
	if (n==0) then
		extrap0(0)=0
		do i=kStart(0),kEnd(0)
			if (extrap01(i)/=0) exit
		end do
		if (i<=kEnd(0)) extrap0(0)=1
	else
		extrap0(n)=extrap02(dat,n)
	end if
	c(n,-1:26)=c2(dat,n,-1:26)
	ma(n)=m2(dat,n)
	aa(n)=aa2(dat,n)
	ba(n)=ba2(dat,n)
	da(n)=da2(dat,n)
	ha(n)=ha2(dat,n)
end do
if (n_dat(1)>=n_dat(2)) then
	dat=1
else
	dat=2
end if
DCS_integral_avg=DCS_integral_avg2(dat)
DCS_integral_SD=DCS_integral_SD2(dat)
nErrTot=nErrTot2(dat)
nErrMax_final=nErrMax_final2(dat)

if (fitMode0==0) cycle

if (splineRef_fitted(0)+iabs(splineRef_fitted(1))+iabs(splineRef_fitted(2))+splineRef_fitted(3)/=0.and.iabs(fit_SF_DCS0)==3.and.n_dat(1)/=0) then ! otherwise, the additional smoothing is not needed (the kmax-fitted DCS has already been smoothed)
	wt(0,1)=ieee_value(wt(0,1),ieee_signaling_nan)
	if (npoints>1) wt(0,2:npoints)=wt(0,1)
	err_bak(1:npoints)=dcs_fitted_SD(1:npoints)
	spline_theta_min_fitted_tmp(1:2)=spline_theta_min_fitted_init(1)
	spline_theta_max_fitted_tmp(1:2)=spline_theta_max_fitted_init(2)
	splineRef_fitted_tmp(0:3)=1
	if (ref(1,2)==0d0) splineRef_fitted_tmp(1)=0
	if (ref(1,4)==0d0) splineRef_fitted_tmp(2)=0
	splineArg_fitted_tmp(1)=1
	splineArg_fitted_tmp(2)=3
	spline_log_fitted_tmp(1)=0
	spline_log_fitted_tmp(2)=1
	if (mainDevType_fitted==4) then
		mainDevType_fitted_=0
	else
		mainDevType_fitted_=mainDevType_fitted
	end if
	spline_theta_rangeMin_tmp=spline_theta_max_fitted_tmp(1)-spline_theta_min_fitted_tmp(2)
	spline_theta_rangeMax_tmp=spline_theta_max_fitted_tmp(2)-spline_theta_min_fitted_tmp(1)
	relCorrRangeMax_tmp(1:2)=-1d0
	n_relCorrRangeMax_tmp=1
	dcs_fitted_avg_tmp(1,1:npoints)=dcs_fitted_avg(1:npoints)
	dcs_fitted_SD_tmp(1,1:npoints)=dcs_fitted_SD(1:npoints)
	call SplineFitting_alt(x_spline,0,1,validShift_tmp,wt(0,1:npoints),npoints,splineFit_wt,splineSF_wt,spline_theta_min_fitted_tmp,1,spline_theta_max_fitted_tmp,1,relCorr_thr,splineIntRatio1_thr_fitted,&
		splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splIntRatio2(1:2),min0(5,splineInt_min_fitted),180,62,splineRef_fitted_tmp,splineArg_fitted_tmp,spline_log_fitted_tmp,ref(1:npoints,0:6),order_ref(1:4,2),&
		.false.,checkRef3,npoints+1,theta_deg(1:npoints),dcs_fitted_avg_tmp,dcs_fitted_SD_tmp,splineUnc_wt_fitted,splineRes_wt_fitted,spl_CS_wt_fitted,0d0,geomAvg_fitted,mainDevType_fitted_,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,&
		tol_spline_fitted,nSplInt2,splineRef2,splineArg2,splineLog2,coef(-1:452,-1:450),n_fitted,SSE_wt,SSE,smallAngleExtrap,ifirst3,0,max_min_ratio_thr,relErr_tol_spl,&
		spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,n_relCorrRangeMax_tmp,smallAngleFraction,relCorr_all(0,1:npoints),extrap,spline_theta2(1:2),.true.,splineIntWidth_min2,splineIntWidth_max2,err_rms(1:5),err_max(1:5),err_tot,ifirst1_new,ifirst2_new)
	dcs_fitted_avg(1:npoints)=dcs_fitted_avg_tmp(1,1:npoints)
	dcs_fitted_SD(1:npoints)=dcs_fitted_SD_tmp(1,1:npoints)
	do n=1,npoints
		if (dabs(err_bak(n))>=dabs(dcs_fitted_SD(n))) dcs_fitted_SD(n)=err_bak(n)
	end do
	DCS_integral_avg=DCS_int(dcs_fitted_avg(1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
	do n=1,npoints
		if (addDCSintegral) then ! to ensure that the shape function is normalized
			shapeFn_fitted_avg(n)=dcs_fitted_avg(n)/DCS_integral_avg
			shapeFn_fitted_SD(n)=dcs_fitted_SD(n)/DCS_integral_avg
		else
			shapeFn_fitted_avg(n)=dcs_fitted_avg(n)/dcs_fitted_avg(0)
			shapeFn_fitted_SD(n)=dcs_fitted_SD(n)/dcs_fitted_avg(0)
		end if
	end do
end if

if (n_mu_end>n_mu_start) then
	do n=1,npoints
		if (dcs_SD_mu(n)<0d0) cycle
		if (addDCSintegral) then
			shapeFn_SD_mu(n)=dcs_SD_mu(n)/DCS_integral_avg
		else
			shapeFn_SD_mu(n)=dcs_SD_mu(n)/dcs_fitted_avg(0)
		end if
	end do
end if

dcs_fitted_SD_total(0:npoints)=dcs_fitted_SD(0:npoints)
shapeFn_fitted_SD_total(0:npoints)=shapeFn_fitted_SD(0:npoints)
if (createFiles) then
	corr_fact=1d0
	do i=1,2
		if (i==2) corr_fact=corr_fact_lmax
		if (dcs_fitted_alt(0,i)>0d0) dcs_fitted_SD_total(0)=dsqrt(dcs_fitted_SD_total(0)**2+corr_fact**2*(dcs_fitted_alt(0,i)-dcs_fitted_avg(0))**2)
		if (shapeFn_fitted_alt(0,i)>0d0) shapeFn_fitted_SD_total(0)=dsqrt(shapeFn_fitted_SD_total(0)**2+corr_fact**2*(shapeFn_fitted_alt(0,i)-shapeFn_fitted_avg(0))**2)
	end do
	do n=1,npoints
		err=relDiff_S_int(n)**2+relDiff_lmax(n)**2
		if (err>0d0) then
			dcs_fitted_SD_total(n)=dsqrt(dcs_fitted_SD_total(n)**2+err*dcs_fitted_avg(n)**2)
			shapeFn_fitted_SD_total(n)=dsqrt(shapeFn_fitted_SD_total(n)**2+err*shapeFn_fitted_avg(n)**2)
		end if
		corr_fact=1d0
		do i=1,2
			if (i==2) corr_fact=corr_fact_lmax
			if (dcs_fitted_alt(n,i)>0d0) dcs_fitted_SD_total(n)=dsqrt(dcs_fitted_SD_total(n)**2+corr_fact**2*(dcs_fitted_alt(n,i)-dcs_fitted_avg(n))**2)
			if (shapeFn_fitted_alt(n,i)>0d0) shapeFn_fitted_SD_total(n)=dsqrt(shapeFn_fitted_SD_total(n)**2+corr_fact**2*(shapeFn_fitted_alt(n,i)-shapeFn_fitted_avg(n))**2)
		end do
	end do
end if

if (addDCSintegral) then
	DCS_integral_avg=DCS_int(dcs_fitted_avg(1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.false.,0D0,smallAngleFraction,smallAngleFraction_final,n_smallAngleFractEndpoint)
	smallAngleFractEndpoint=theta(n_smallAngleFractEndpoint)
	if (dcs_fitted_SD(0)>=0d0) then
		d_theta_=-d_theta
		tmp=DCS_int(dcs_fitted_SD_total(1),np,n_reg,theta(1),d_theta_,npoints_NC,coef_NC,.true.,.false.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
		d_theta_=d_theta
		if (.not.skip_CS) then
			dcs_fitted_avg(0)=0.5d0*(dcs_fitted_avg(0)+DCS_integral_avg)
			dcs_fitted_SD(0)=dsqrt(dcs_fitted_SD(0)**2+(dcs_fitted_avg(0)-DCS_integral_avg)**2+tmp**2)
		else
			dcs_fitted_avg(0)=DCS_integral_avg
			dcs_fitted_SD(0)=tmp
		end if
	end if
end if

end do

return
end

subroutine FitInfo0(cs_init,ifirst,kmax_tot,avg_period,cs0,f,rmsMovingAvgErr_all)
implicit none
double precision cs_init(*),cs0,f(*),rmsMovingAvgErr_all
integer ifirst,jfirst,kmax_tot,avg_period,i,j,n,offset
double precision cs(1000),movingAvgErr
jfirst=ifirst-avg_period+1
cs(jfirst:kmax_tot)=cs_init(jfirst:kmax_tot)
offset=avg_period/2
! Calculate the moving average and offset the Y values so that the first value is zero:
cs0=0d0
do j=jfirst,ifirst
	cs0=cs0+cs(j)
end do
cs0=cs0/avg_period
rmsMovingAvgErr_all=0d0
do i=ifirst,kmax_tot
	f(i)=0d0
	do j=i-avg_period+1,i
		f(i)=f(i)+cs(j)
	end do
	f(i)=f(i)/avg_period
	if (mod(avg_period,2)/=0) then
		movingAvgErr=f(i)-cs(i-offset)
	else
		movingAvgErr=f(i)-0.5d0*(cs(i-offset)+cs(i-offset+1))
	end if
	f(i)=f(i)-cs0
	rmsMovingAvgErr_all=rmsMovingAvgErr_all+movingAvgErr**2
end do
n=kmax_tot-ifirst+1
rmsMovingAvgErr_all=dsqrt(rmsMovingAvgErr_all/n)
return
end

subroutine fMinMax(cs0,ifirst,kmax_tot,f,fmin,fmax,f_avg,frange,frange_rel,f_center)
implicit none
integer ifirst,kmax_tot,i,icenter,n
double precision cs0,f(*),fmin,fmax,f_avg,frange,frange_rel,f_center,fsum
! Determine the range of values of CS or DCS in the corresponding range of k_max:
fmin=f(ifirst)
fmax=f(ifirst)
fsum=f(ifirst)
do i=ifirst+1,kmax_tot
	if (f(i)<fmin) then
		fmin=f(i)
	else if (f(i)>fmax) then
		fmax=f(i)
	end if
	fsum=fsum+f(i)
end do
n=kmax_tot-ifirst+1
f_avg=fsum/n
frange=fmax-fmin
frange_rel=frange/dabs(cs0+f_avg)
icenter=(ifirst+kmax_tot)/2
if (icenter*2==ifirst+kmax_tot) then
	f_center=f(icenter)
else
	f_center=0.5d0*(f(icenter)+f(icenter+1))
end if
return
end

subroutine FitInfo(dcs,n_cur,n_min,n_max,n_symmetric,avg,ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta0,tol_range,cs0,f,fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all,calculate_isig,isig)
implicit none
integer ifirst,kmax_tot0,kmax_tot,npoints,avg_period,avg_period_theta0,avg_period_theta,isig,i,dir,part
integer n_cur,n_min,n_max,n_symmetric(0:npoints)
double precision dcs(kmax_tot0,0:npoints),cs0,f(kmax_tot),f_add(kmax_tot),fmin,fmax,f_avg,frange,frange_rel,f_center,rmsMovingAvgErr_all
double precision cs0_2,f_add_2(1000),fmax_2,frange_2,rmsMovingAvgErr_all_2,offset_2
double precision tol_range
logical avg,calculate_isig
double precision f_smoothed(1000),x(1000),diff(1000),diff_smoothed(1000),tol_abs,diff2,ic,sumX2,sumY,sumY2,sumXY,a,b,SSE,errb,linearFit
integer n,ier,offset,n_start,n_incr
double precision norm_term,norm_fact

f(ifirst:kmax_tot)=0d0
if (n_cur<n_min.or.n_cur>n_max.or.avg_period_theta0==0) then
	avg_period_theta=1
	n_start=n_cur
	n_incr=1
else if (avg_period_theta0>0) then
	avg_period_theta=min0(avg_period_theta0,n_cur-n_min+1)
	n_start=n_cur-avg_period_theta+1
	n_incr=1
else ! avg_period_theta0<0
	avg_period_theta=min0(-avg_period_theta0,n_max-n_cur+1)
	n_start=n_cur+avg_period_theta-1
	n_incr=-1
end if
do n=n_start,n_cur,n_incr
	call FitInfo0(dcs(1:kmax_tot,n),ifirst,kmax_tot,avg_period,cs0,f_add,rmsMovingAvgErr_all)
	call fMinMax(cs0,ifirst,kmax_tot,f_add,fmin,fmax,f_avg,frange,frange_rel,f_center)
	if (avg.and.n_symmetric(n)/=n) then
		call FitInfo0(dcs(1:kmax_tot,n_symmetric(n)),ifirst,kmax_tot,avg_period,cs0_2,f_add_2,rmsMovingAvgErr_all_2)
		call fMinMax(cs0_2,ifirst,kmax_tot,f_add_2,fmin,fmax_2,f_avg,frange_2,frange_rel,f_center)
		offset_2=fmax-fmax_2*frange/frange_2
		do i=ifirst,kmax_tot
			f_add(i)=0.5d0*(f_add(i)+f_add_2(i)*frange/frange_2+offset_2)
		end do
		if (avg_period_theta<=1) call fMinMax(cs0,ifirst,kmax_tot,f_add,fmin,fmax,f_avg,frange,frange_rel,f_center)
	end if
	if (avg_period_theta>=2) then
!		norm_term=-f_add(ifirst)
		norm_term=0d0
		norm_fact=1d0/(f_add(kmax_tot)+norm_term)
		do i=ifirst,kmax_tot
			f(i)=f(i)+(f_add(i)+norm_term)*norm_fact;
		end do
	else
		f(ifirst:kmax_tot)=f_add(ifirst:kmax_tot)
	end if
end do
if (avg_period_theta>=2) then
	f(ifirst:kmax_tot)=cs0+f(ifirst:kmax_tot)*((f_add(kmax_tot)-f_add(ifirst))/avg_period_theta)
	call FitInfo0(f,ifirst,kmax_tot,1,cs0_2,f,rmsMovingAvgErr_all_2)
	call fMinMax(cs0_2,ifirst,kmax_tot,f,fmin,fmax,f_avg,frange,frange_rel,f_center)
end if
if (.not.calculate_isig) return

! Determine the direction of change of CS(k_max) or DCS(k_max):
if (frange_rel<tol_range) then ! no significant change
	isig=0
else
	! Calculate the slope coefficient of the differential of f
	! (needed to determine if the function f is significantly different from a linear dependence):
	offset=avg_period/2
	do i=ifirst,kmax_tot
		x(i)=i-offset
	end do
	n=kmax_tot-ifirst
	call DSG13(x(ifirst),f(ifirst),f_smoothed(ifirst),n+1,ier)
	do i=1,n
		diff(i)=f_smoothed(ifirst+i)-f_smoothed(ifirst+i-1)
	end do
	if (diff(1)>0d0) then
		dir=1
	else if (diff(1)==0d0) then
		dir=0
	else
		dir=-1
	end if
	call DSG13(x(ifirst),diff(1),diff_smoothed,n,ier)
	ic=0.5d0*(1+n)
	sumX2=0d0
	sumY=0d0
	sumY2=0d0
	sumXY=0d0
	do i=1,n
		sumX2=sumX2+(i-ic)**2
		sumY=sumY+diff_smoothed(i)
		sumY2=sumY2+diff_smoothed(i)**2
		sumXY=sumXY+(i-ic)*diff_smoothed(i)
	end do
	b=sumXY/sumX2
	a=sumY/n
	SSE=0d0
	do i=1,n
		SSE=SSE+(a+b*(i-ic)-diff_smoothed(i))**2
	end do
	errb=dsqrt(SSE/n/(n-2)/(sumX2/n))

	part=0
	tol_abs=0.5d0*tol_range*frange/n
	do i=1,n
		linearFit=a+b*(i-ic)
		diff2=linearFit-diff_smoothed(i)
		if (part==0) then
			if (dir>0.and.diff2>tol_abs.or.dir<0.and.diff2<-tol_abs) then
				dir=0
				exit
			end if
			if (dir>0.and.diff2<-tol_abs.or.dir<0.and.diff2>tol_abs) part=1
		else if (part==1.and.(dir>0.and.diff2>tol_abs.or.dir<0.and.diff2<-tol_abs)) then
			part=2
		else if (part==2.and.(dir>0.and.diff2<-tol_abs.or.dir<0.and.diff2>tol_abs)) then
			part=3
		else if (part==3.and.(dir>0.and.diff2>tol_abs.or.dir<0.and.diff2<-tol_abs)) then
			dir=0
			exit
		end if
	end do
	if (part<3) dir=0

	if ((dir>0.or.b<-3d0*errb).and.f_avg>0d0.and.f(kmax_tot)>f_avg.and.2d0*f_center>f(kmax_tot)) then ! increasing function of k_max with a tendency to saturation
		isig=1
	else if ((dir<0.or.b>3d0*errb).and.f_avg<0d0.and.f(kmax_tot)<f_avg.and.2d0*f_center<f(kmax_tot)) then ! decreasing function of k_max with a tendency to saturation
		isig=-1
	else ! non-monotonous function of k_max, or no tendency to saturation
		isig=2
	end if
end if
return
end

function OF_mu(p)
use ieee_arithmetic
implicit none
external dummy_subroutine_QP
double precision OF_mu,p(1),dcs1(1801),dcs2(1801),dcs_fitted(1801),y_err0(1801),theta_deg(1801),ref(1801,0:2),&
	fitStart_mu,fitEnd_mu,sin2(1801),sine(1801),cosine(1801),dev_integral_max(0:2,0:1),mu_opt_test(0:2,0:1),dcs_pol_cur(1801,0:2,0:1),SD(0:2,0:1)
double precision mu,dcs_test_cur(1801),dcs_test_fit(1801),wt_mu(1801),&
	spline_theta(2),knots0(-1:452),splineIntWidth_min,splineIntWidth_max,r(-1:51),r_lo(-1:51),r_err(-1:51),&
	sum_fact,y_appr(1801),y_err(1801),maxAbsDev,maxRelDev,SSE_wt_mu,SSE_mu,parms(1),&
	dev_integral,dev_integral_plus,dev_integral_minus,dev_prev,dev,add,y_appr_max
double precision, save :: dcs_fit(1801),dcs1_ref(1801),log_y_appr_max
data y_appr_max/1d100/
double precision,save :: wt0(1801),wt_mu_lo(1801),OF_mu_min
logical spline,init_wt,init_LinReg
logical,save :: error
integer OF_type_mu,DCS_fit_mu,fitRef,fitLog,npoints,n_mu_start,n_mu_end,n_fitStart_mu,n_fitEnd_mu,ifirst,ilast,type_mu,fitDeg,fitCount_mu,fitCount_mu_max,ier_LinReg,n_fitEnd_mu_cur(0:2,0:1),nTries_mu
integer n,i_start,i_end,i_start0,i_end0,nKnots,start_knot0,n_fit,i_abs,i_rel
common /OF_mu_parms/ dcs1,dcs2,dcs_fitted,theta_deg,ref,fitStart_mu,fitEnd_mu,sin2,sine,cosine,dev_integral_max,mu_opt_test,dcs_pol_cur,SD,&
	OF_type_mu,DCS_fit_mu,fitRef,fitLog,npoints,n_mu_start,n_mu_end,n_fitStart_mu,n_fitEnd_mu,ifirst,ilast,type_mu,fitDeg,fitCount_mu,fitCount_mu_max,spline,init_LinReg,ier_LinReg,n_fitEnd_mu_cur,nTries_mu
OF_mu=0d0
fitCount_mu=fitCount_mu+1
if (fitCount_mu==1) then
	wt0(1:npoints)=1d0
	wt_mu_lo(1:npoints)=0d0
	log_y_appr_max=dlog(y_appr_max)
	if (DCS_fit_mu/=0) then
		dcs_fit(1:npoints)=dcs_fitted(1:npoints)/ref(1:npoints,fitRef)
		dcs1_ref(1:npoints)=dcs1(1:npoints)/ref(1:npoints,fitRef)
	end if
	error=.false.
else if (fitCount_mu>fitCount_mu_max) then
	OF_mu=ieee_value(OF_mu,ieee_signaling_nan)
	error=.true.
	return
else if (error) then
	OF_mu=ieee_value(OF_mu,ieee_signaling_nan)
	return
end if
mu=p(1)
do n=1,npoints
	dcs_test_cur(n)=dcs1(n)+mu*(dcs2(n)-dcs1(n))
!	if (dcs_test_cur(n)<=0d0) exit
end do
!if (n<=npoints.or.type_mu==2.and.n_fitEnd_mu<=n_fitStart_mu+2*fitDeg) then
if (type_mu==2.and.n_fitEnd_mu<=n_fitStart_mu+2*fitDeg) then
	OF_mu=ieee_value(OF_mu,ieee_signaling_nan)
	error=.true.
	return
end if
do n=1,npoints
	if (fitRef/=0) dcs_test_cur(n)=dcs_test_cur(n)/ref(n,fitRef)
	if (fitLog==0) then
		dcs_test_fit(n)=dcs_test_cur(n)
		wt_mu(n)=1d0/dcs_test_cur(n)**2
	else
		dcs_test_fit(n)=dlog(dcs_test_cur(n))
		wt_mu(n)=1d0
	end if
end do
init_wt=.true.
if (spline) then
	spline_theta(1)=fitStart_mu
	spline_theta(2)=fitEnd_mu
	call SplineFit(theta_deg(1:npoints),cosine(1:npoints),dcs_test_fit,wt_mu,.false.,y_err0,npoints,n_fitStart_mu,n_fitEnd_mu-n_fitStart_mu+1,spline_theta,fitDeg,knots0,nKnots,start_knot0,1d0,0d0,&
		r(-1:fitDeg+1),r_err(-1:fitDeg+1),y_appr,y_err,2,n_fit,splineIntWidth_min,splineIntWidth_max,SSE_wt_mu,SSE_mu,ier_LinReg)
else
!	call LinReg(sin2(1:npoints),dcs_test_fit,wt_mu,.false.,y_err0,npoints,n_fitStart_mu,n_fitEnd_mu-n_fitStart_mu+1,fitDeg+1,1,dummy_subroutine,1,parms,.false.,sum_fact,r(0:fitDeg),r_err(0:fitDeg),&
!		y_appr,y_err,n_fit,SSE_wt_mu,SSE_mu,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.false.,.false.,init_LinReg,init_wt,ier_LinReg)
	call LinReg_QP(sin2(1:npoints),dcs_test_fit,wt_mu,wt_mu_lo,.false.,y_err0,npoints,n_fitStart_mu,n_fitEnd_mu-n_fitStart_mu+1,fitDeg+1,1,dummy_subroutine_QP,1,parms,.false.,sum_fact,r(0:fitDeg),r_lo(0:fitDeg),r_err(0:fitDeg),&
		y_appr,y_err,n_fit,SSE_wt_mu,SSE_mu,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.false.,.false.,init_LinReg,init_wt,ier_LinReg)
end if
if (ier_LinReg/=0) then
	OF_mu=ieee_value(OF_mu,ieee_signaling_nan)
	error=.true.
	return
end if
if (fitLog==1) then
	do n=1,npoints
		if (y_appr(n)<=log_y_appr_max) then
			y_appr(n)=dexp(y_appr(n))
		else
			y_appr(n)=y_appr_max
		end if
	end do
	SSE_wt_mu=0d0
	do n=n_fitStart_mu,n_fitEnd_mu
		SSE_wt_mu=SSE_wt_mu+(y_appr(n)/dcs_test_cur(n)-1d0)**2
	end do
end if
if (type_mu==2) then
	i_start0=n_mu_start
	i_end0=n_fitStart_mu-1
	i_start=n_fitStart_mu
	i_end=npoints
!	i_end=n_mu_end
else
	i_start=1
	i_end=n_fitEnd_mu
	i_start0=n_fitEnd_mu+1
	i_end0=n_mu_end
end if
if (OF_type_mu==1.or.nTries_mu==1) then
	dev_integral=0d0
	dev_integral_plus=0d0
	dev_integral_minus=0d0
	dev_prev=y_appr(i_start)-dcs_test_cur(i_start)
	if (fitRef/=0) dev_prev=dev_prev*ref(i_start,fitRef)
	do n=i_start+1,i_end
		dev=y_appr(n)-dcs_test_cur(n)
		if (fitRef/=0) dev=dev*ref(n,fitRef)
		add=0.5d0*(dev+dev_prev)*(sin2(n)-sin2(n-1))
		dev_integral=dev_integral+add
		if (add>0d0) then
			dev_integral_plus=dev_integral_plus+add
		else
			dev_integral_minus=dev_integral_minus+add
		end if
		dev_prev=dev
	end do
	OF_mu=dev_integral**2
!					OF_mu=dev_integral**2+dmax1(dev_integral_plus,-dev_integral_minus)**2
else if (OF_type_mu==2) then
	OF_mu=0d0
	do n=i_start,i_end
		OF_mu=OF_mu+(y_appr(n)/dcs_test_cur(n)-1d0)**2
	end do
	if (DCS_fit_mu==2.and.ifirst>0) then
		do n=max0(i_start,ifirst),min0(i_end,ilast)
			OF_mu=OF_mu+((y_appr(n)-dcs1_ref(n))/(dcs_fit(n)-dcs1_ref(n))-1d0)**2
		end do
		do n=max0(i_start0,ifirst),min0(i_end0,ilast)
			OF_mu=OF_mu+((dcs_test_cur(n)-dcs1_ref(n))/(dcs_fit(n)-dcs1_ref(n))-1d0)**2
		end do
	end if
else if (OF_type_mu==3) then
	OF_mu=0d0
	do n=i_start,i_end
		OF_mu=OF_mu+sine(n)**2*(y_appr(n)/dcs_test_cur(n)-1d0)**2
	end do
	if (DCS_fit_mu==2.and.ifirst>0) then
		do n=max0(i_start,ifirst),min0(i_end,ilast)
			OF_mu=OF_mu+sine(n)**2*((y_appr(n)-dcs1_ref(n))/(dcs_fit(n)-dcs1_ref(n))-1d0)**2
		end do
		do n=max0(i_start0,ifirst),min0(i_end0,ilast)
			OF_mu=OF_mu+sine(n)**2*((dcs_test_cur(n)-dcs1_ref(n))/(dcs_fit(n)-dcs1_ref(n))-1d0)**2
		end do
	end if
end if
if (fitCount_mu==1.or.OF_mu<OF_mu_min) then
	if (nTries_mu==1) dev_integral_max(fitRef,fitLog)=dmax1(dev_integral_plus,-dev_integral_minus)
	mu_opt_test(fitRef,fitLog)=mu
	n_fitEnd_mu_cur(fitRef,fitLog)=n_fitEnd_mu
	dcs_pol_cur(1:npoints,fitRef,fitLog)=y_appr(1:npoints)*ref(1:npoints,fitRef)
	SD(fitRef,fitLog)=dsqrt(SSE_wt_mu/(n_fitEnd_mu-n_fitStart_mu-fitDeg))
	OF_mu_min=OF_mu
end if
return
end

subroutine Fit_mu(Z,T,Ep,dcs,dcs_MA,avg_period,theta_deg,n_mu_start,n_mu_end,w_all,d_dcs_range_opt__maxDev_mu,type_mu,OF_type_mu,DCS_fit_mu,fitRef_mu,fitRef_mu_opt,fitLog_mu,fitLog_mu_opt,tol_corr_mu,&
	nTries_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitStart_mu,n_fitStart_mu,fitDegree_mu_min_bak,fitDegree_mu_max_bak,fitDegree_mu,npoints,ifirst,ilast,dcs_fitted,&
	kmax_mu_0,kmax_mu_start,max_min_ratio_thr,start_angle_mu,end_angle_mu,kmax_tot0,kmax_tot,tol_range_ratio_mu,mu_avg,mu0,mu,verbosity_mu,&
	ref,cosine,sin2,sine,polyn_mode_mu,compRef_mu,dcs_fitted_mu,dcs_SD_mu,dcs_SD_mu_max,fitEnd_mu_max,fileName_DCS_mu,fileName_mu_range,buffer_mu,nBuffer_mu,&
	writeToFile,appendEmptyLine,message_prefix)
use quadruple_precision
implicit none
external dummy_subroutine_QP,OF_mu
integer avg_period,kmax_tot0,kmax_tot,npoints,n_mu_start,n_mu_end,type_mu,fitRef,fitRef_start,fitRef_end,fitLog,fitLog_start,fitLog_end,nTries_mu,n_fitStart_mu,fitDeg,fitDeg_prev,ifirst,ilast
integer OF_type_mu,DCS_fit_mu,fitRef_mu(2),fitRef_mu_opt,fitLog_mu(2),fitLog_mu_opt,fitDegree_mu_min_bak,fitDegree_mu_max_bak,fitDegree_mu_min,fitDegree_mu_max,fitDegree_mu,kmax_mu_0,kmax_mu_start,iTry_mu,n_fitEnd_mu_0,n_fitEnd_mu
double precision Z,T(2),Ep,w_all,theta_deg(npoints),d_dcs_range_opt__maxDev_mu,fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,dcs(kmax_tot0,0:npoints),dcs_MA(kmax_tot0,0:npoints),dcs_fitted(0:npoints)
double precision OF_mu,p(1),incr0(1),tol(1),rtol(1),rel_err_tol,fmin
data incr0/1d-4/,tol/1d-9/,rtol/0d0/,rel_err_tol/1d-4/
type (quad) dcs_test_all(npoints,0:2,0:1),dcs_test2_all(npoints,0:2,0:1),dcs_pol_all(npoints,0:2,0:1),dcs_pol2_all(npoints,0:2,0:1),mu_all(0:2,0:1),mu2_all(0:2,0:1),zero,term_QP
double precision fitEnd_mu_min_cur(0:2,0:1),fitEnd_mu_max_cur(0:2,0:1),fitEnd_mu_min,fitEnd_mu_max,tol_corr_mu,mu_opt_cur,mu,mu2,mu_fixed
double precision mu_opt_test(0:2,0:1),dev_integral_max(0:2,0:1),dev
double precision fit_end_offset_mu,fitEnd_mu,fitEnd_mu_0,max_min_ratio_thr,wt0(npoints),tol_range_ratio_mu(2),mu_avg,mu0
integer i,j,n_infl,n_infl_0,verbosity_mu,fitCount_mu_max,fitCount_mu
double precision dcs_test_cur(npoints),dcs_test2_cur(npoints),ref(0:npoints,0:6),cosine(npoints),sin2(npoints,2),sine(npoints)
integer n,ier,ier_LinReg,i_start,i_end,i_start0,i_end0,n_fitEnd_mu_cur(0:2,0:1),polyn_mode_mu(2),fitDeg_opt(0:2,0:1)
double precision dcs_SD_mu(npoints),dcs_SD_mu_max(npoints),dcs_pol_cur(1801,0:2,0:1),dcs_pol2_cur(npoints)
double precision SD(0:2,0:1),SD_cur,SD_cur2,SD_max(0:2,0:1),SD_prev(0:2,0:1),SD_opt(0:2,0:1),SD_diff,SD_diff_opt(0:2,0:1),SD_opt2,SD_max2
double precision start_angle_mu,end_angle_mu,dcs_test(npoints),dcs_test2(npoints),dcs_pol(npoints),dcs_pol2(npoints),dcs_fitted_mu(npoints)
double precision rms_dev_mu(9),max_dev_mu(9),max_corr_mu(9),max_SD_mu(9),infl_angle1,infl_angle2,dcs_cur,dcs_combined(2),dcs_combined_SD(2)
integer n_dev_mu(9),i_max_SD_mu(9),compRef_mu,nBuffer_mu,n_tol_corr_mu
character(256) fileName_DCS_mu,fileName_mu_range,message_prefix
character(1200) buffer_mu(0:nBuffer_mu+2)
character(1) tab
character(30) header
logical writeToFile,appendEmptyLine,skip(0:2,0:1),opt_found(0:2,0:1),msg
integer n_used
double precision mu_thr
logical init_LinReg,irreg,spline
data mu_thr/1.000000001d0/
integer message_prefix_length
double precision mu_init
logical prev_available(-2:-1,0:2,0:1)
double precision dcs_pol_prev(npoints,-2:-1,0:2,0:1),mu_opt(0:2,0:1),mu2_opt(0:2,0:1),mu_test,mu_incr
double precision dcs_test_opt(npoints,0:2,0:1),dcs_test2_opt(npoints,0:2,0:1),dcs_pol_opt(npoints,0:2,0:1),dcs_pol2_opt(npoints,0:2,0:1)
integer n_fitEnd_mu_opt(0:2,0:1),n_infl_prev,pos
double precision fitEnd_mu_min_opt(0:2,0:1),fitEnd_mu_max_opt(0:2,0:1),rel_dev(11),median,quickMedian
double precision dcs1(1801),dcs2(1801),dcs_fit(1801),theta(1801),DCS_ref(1801,0:2),fitStart_mu_,sin2_(1801),sine_(1801),cosine_(1801)
integer OF_type_mu_,DCS_fit_mu_,npoints_,n_mu_start_,n_mu_end_,n_fitStart_mu_,ifirst_,ilast_,type_mu_,nTries_mu_
common /OF_mu_parms/ dcs1,dcs2,dcs_fit,theta,DCS_ref,fitStart_mu_,fitEnd_mu,sin2_,sine_,cosine_,dev_integral_max,mu_opt_test,dcs_pol_cur,SD,&
	OF_type_mu_,DCS_fit_mu_,fitRef,fitLog,npoints_,n_mu_start_,n_mu_end_,n_fitStart_mu_,n_fitEnd_mu,ifirst_,ilast_,type_mu_,fitDeg,fitCount_mu,fitCount_mu_max,spline,init_LinReg,ier_LinReg,n_fitEnd_mu_cur,nTries_mu_

integer(8) CS_DCS_timestamp(2)
double precision join(3)
character(30) CS_DCS_timestamp_header(2),CS_DCS_timestamp_format(2),insert_header(5),insert_format(5)
integer buffer_size
common /insert_values/ CS_DCS_timestamp,join,insert_header,insert_format,buffer_size

CS_DCS_timestamp_header(1:2)=insert_header(1:2)
CS_DCS_timestamp_format(1:2)=insert_format(1:2)

dcs_SD_mu(1:npoints)=-1d0
msg=.false.

if (n_mu_end<=n_mu_start) return

dcs1(1:npoints)=dcs(kmax_mu_start,1:npoints)
dcs2(1:npoints)=dcs(kmax_tot,1:npoints)
theta(1:npoints)=theta_deg(1:npoints)
DCS_ref(1:npoints,0)=ref(1:npoints,0)
DCS_ref(1:npoints,1)=ref(1:npoints,2)
DCS_ref(1:npoints,2)=ref(1:npoints,4)
sin2_(1:npoints)=sin2(1:npoints,type_mu)
sine_(1:npoints)=sine(1:npoints)
OF_type_mu_=OF_type_mu
DCS_fit_mu_=DCS_fit_mu
npoints_=npoints
n_mu_start_=n_mu_start
n_mu_end_=n_mu_end
n_fitStart_mu_=n_fitStart_mu
ifirst_=ifirst
ilast_=ilast
if (ifirst>0) dcs_fit(1:npoints)=dcs_fitted(1:npoints)
type_mu_=type_mu
nTries_mu_=nTries_mu
fitCount_mu_max=1000

message_prefix_length=len_trim(message_prefix)
if (message_prefix_length>0) message_prefix_length=message_prefix_length+2

if (fitRef_mu(type_mu)==-2) then
	fitRef_start=0
	fitRef_end=2
else if (fitRef_mu(type_mu)==-1) then
	fitRef_start=0
	fitRef_end=1
else if (fitRef_mu(type_mu)<=2) then
	fitRef_start=fitRef_mu(type_mu)
	fitRef_end=fitRef_mu(type_mu)
else if (fitRef_mu(type_mu)==3) then
	fitRef_start=1
	fitRef_end=2
else if (fitRef_mu(type_mu)==4) then
	fitRef_start=0
	fitRef_end=2
end if

if (fitLog_mu(type_mu)==0) then
	fitLog_start=0
	fitLog_end=0
else if (fitLog_mu(type_mu)==1) then
	fitLog_start=1
	fitLog_end=1
else if (fitLog_mu(type_mu)==2) then
	fitLog_start=0
	fitLog_end=1
end if

wt0(1:npoints)=1d0
tab=char(9)
zero=quad(0d0,0d0)

if (mu_avg/=0d0) then
	mu_init=mu_avg
else
	mu_init=0d0
end if
opt_found(0:2,0:1)=.false.
SD_opt(0:2,0:1)=-1d0
SD_diff_opt(0:2,0:1)=-1d0
SD_prev(0:2,0:1)=-1d0
fitDeg_opt(0:2,0:1)=0
SD_opt2=-1d0
fitDegree_mu=0
fitRef_mu_opt=0
fitLog_mu_opt=0
if (mu0/=0d0) then
	mu_fixed=mu0
else
	mu_fixed=mu
end if
mu=0d0
mu2=0d0
dcs_test(1:npoints)=0d0
dcs_pol(1:npoints)=0d0
n_fitEnd_mu=-1
fitDeg_prev=0
spline=(fitDegree_mu_min_bak<0.or.fitDegree_mu_max_bak<0)
if (spline) cosine_(1:npoints)=cosine(1:npoints)
fitDegree_mu_min=iabs(fitDegree_mu_min_bak)
fitDegree_mu_max=iabs(fitDegree_mu_max_bak)
prev_available(-2:-1,fitRef_start:fitRef_end,fitLog_start:fitLog_end)=.false.

do fitDeg=fitDegree_mu_min,fitDegree_mu_max

	skip(fitRef_start:fitRef_end,fitLog_start:fitLog_end)=.false.
	n_used=(fitRef_end-fitRef_start+1)*(fitLog_end-fitLog_start+1)
	if (fitRef_mu(type_mu)==-2) then
		skip(1,fitLog_start:fitLog_end)=.true.
		n_used=n_used-(fitLog_end-fitLog_start+1)
	end if
	fitEnd_mu_min_cur(0:2,0:1)=0d0
	fitEnd_mu_max_cur(0:2,0:1)=-1d0
	mu_opt_test(0:2,0:1)=0d0
	SD_max(0:2,0:1)=0d0
	do fitRef=fitRef_start,fitRef_end
		do fitLog=fitLog_start,fitLog_end
			if ((.not.skip(fitRef,fitLog)).and.(.not.opt_found(fitRef,fitLog))) then
				do n=1,npoints
					dcs_test_all(n,fitRef,fitLog)=zero
					dcs_test2_all(n,fitRef,fitLog)=zero
					dcs_pol_all(n,fitRef,fitLog)=zero
					dcs_pol2_all(n,fitRef,fitLog)=zero
				end do
			end if
			mu_all(fitRef,fitLog)=zero
			mu2_all(fitRef,fitLog)=zero
		end do
	end do

	do iTry_mu=1,nTries_mu

		mu_opt_cur=0d0
		mu_opt_test(0:2,0:1)=0d0

		if (fitDeg==fitDegree_mu_min.and.iTry_mu==1) then
			n_fitEnd_mu_0=0
			if (type_mu==2.and.(18d1-theta_deg(n_mu_end))/(theta_deg(n_mu_end)-theta_deg(min0(n_mu_start,npoints)))<=tol_range_ratio_mu(2)) then
				if (mu_fixed/=0) then
					mu_test=mu_fixed
				else if (mu_init/=0d0) then
					mu_test=mu_init
				else
					mu_test=1d0
				end if
				do n=1,npoints
					dcs_test_cur(n)=dcs1(n)+mu_test*(dcs2(n)-dcs1(n))
					if (dcs_test_cur(n)<=0d0) exit
				end do
				if (mu_fixed/=0) then
					call InflectionCheck(dcs_test_cur(1:n-1),theta_deg(1:n-1),npoints,wt0(1:n-1),.false.,n_mu_start,n_mu_start,1d2,n_infl,-rel_err_tol,dcs_test_cur(1:n-1),max_min_ratio_thr,0,1,0)
					fitEnd_mu=theta_deg(n_infl-1)
				else
					if (n>npoints) then
						mu_incr=5d-2
					else
						mu_incr=-1d-3
					end if
					do while(mu_incr>0d0.and.n>npoints.or.mu_incr<0d0.and.n<=npoints)
						mu_test=mu_test+mu_incr
						do n=1,npoints
							dcs_test_cur(n)=dcs1(n)+mu_test*(dcs2(n)-dcs1(n))
							if (dcs_test_cur(n)<=0d0) exit
						end do
						if (mu_incr>0d0.and.n<=npoints) mu_incr=-1d-3
					end do
					call InflectionCheck(dcs_test_cur(1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_mu_start,n_mu_start,1d2,n_infl,-rel_err_tol,dcs_test_cur(1:npoints),max_min_ratio_thr,0,1,0)
					n_infl_prev=n_infl
					if (mu_avg==0d0) mu_init=mu_test
					do while(n_infl>=n_infl_prev)
						n_infl_prev=n_infl
						mu_test=mu_test+mu_incr
						do n=1,npoints
							dcs_test_cur(n)=dcs1(n)+mu_test*(dcs2(n)-dcs1(n))
						end do
						call InflectionCheck(dcs_test_cur(1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_mu_start,n_mu_start,1d2,n_infl,-rel_err_tol,dcs_test_cur(1:npoints),max_min_ratio_thr,0,1,0)
						if (mu_avg==0d0.and.n_infl>n_infl_prev) mu_init=mu_test
					end do
					n_infl=n_infl_prev
					fitEnd_mu=theta_deg(n_infl-1)
					if (mu_avg==0d0) then
						mu_init=0.5d0*(mu_init+(mu_test-mu_incr))
						do n=1,npoints
							dcs_test_cur(n)=dcs1(n)+mu_init*(dcs2(n)-dcs1(n))
						end do
					end if
				end if
				if (n_infl<=npoints) then
					n_tol_corr_mu=1
					if (tol_corr_mu>0d0) then
						if (npoints-n_mu_start>20) then
							pos=1
							do n=n_mu_start,npoints
								rel_dev(pos)=dcs_test_cur(n)/dcs2(n)-1d0
								if (n>=n_mu_start+10) then
									median=quickMedian(11,rel_dev)
									if (dabs(median)>tol_corr_mu) exit
								end if
								pos=pos+1
								if (pos>11) pos=1
							end do
							n_tol_corr_mu=n-6
						else
							do n=n_mu_start,npoints
								if (dabs(dcs_test_cur(n)/dcs2(n)-1d0)>tol_corr_mu) exit
							end do
							n_tol_corr_mu=n-1
							if (n_tol_corr_mu==0) n_tol_corr_mu=1
						end if
					end if
				end if
				n_infl_0=n_infl
			else if (type_mu==1.and.theta_deg(min0(n_mu_start,npoints))/(theta_deg(n_mu_end)-theta_deg(min0(n_mu_start,npoints)))<=tol_range_ratio_mu(1)) then
				if (fitEnd_mu>=theta_deg(n_mu_end)-1d-7) fitEnd_mu=theta_deg(n_mu_end)
			else
				fitEnd_mu=0d0
			end if
			if (fitEnd_mu>0d0) then
				do i=npoints,1,-1
					if (theta_deg(i)<=dabs(fitEnd_mu)+1d-7) exit
				end do
				n_fitEnd_mu_0=i
			end if
			n_fitEnd_mu=n_fitEnd_mu_0
			fitEnd_mu_0=fitEnd_mu
		end if

		if (n_fitEnd_mu_0>0) then
			n_infl=n_infl_0
			if (type_mu==2) then
				fit_end_offset_mu=fitEndOffset_mu_min+(iTry_mu-1)*(fitEndOffset_mu_max-fitEndOffset_mu_min)/max0(1,nTries_mu-1)
				if (n_infl>npoints) then
					fitEnd_mu=theta_deg(n_mu_end)-fit_end_offset_mu+fitEndOffset_mu_min
				else if (theta_deg(n_tol_corr_mu)<theta_deg(n_infl-1)-0.5d0*fitEndOffset_mu_min) then
					fitEnd_mu=dmin1(fitEnd_mu_0,theta_deg(n_infl-1)-fit_end_offset_mu)
				else if (theta_deg(n_tol_corr_mu)<theta_deg(n_infl-1)) then
					fitEnd_mu=dmin1(fitEnd_mu_0,2d0*theta_deg(n_tol_corr_mu)-theta_deg(n_infl-1)+fitEndOffset_mu_min-fit_end_offset_mu)
				else
					fitEnd_mu=dmin1(fitEnd_mu_0,theta_deg(n_tol_corr_mu)+fitEndOffset_mu_min-fit_end_offset_mu)
				end if
				do i=npoints,1,-1
					if (theta_deg(i)<=dabs(fitEnd_mu)+1d-7) exit
				end do
				n_fitEnd_mu=i
			end if
			init_LinReg=.true.
			n_used=(fitRef_end-fitRef_start+1)*(fitLog_end-fitLog_start+1)
			do fitRef=fitRef_start,fitRef_end
				do fitLog=fitLog_start,fitLog_end
					if (skip(fitRef,fitLog).or.opt_found(fitRef,fitLog)) then
						n_used=n_used-1
						cycle
					end if
					fitCount_mu=0
					ier=0
					if (mu_fixed/=0d0) then
						p(1)=mu_fixed
						fmin=OF_mu(p)
					else
						if (mu_init/=0d0) then
							p(1)=mu_init
						else
							p(1)=1d0
						end if
						call simplex(OF_mu,p,incr0,1,1,tol,rtol,fmin,0,ier)
					end if
					mu_opt_test(fitRef,fitLog)=p(1)
					if (ier/=0.or.mu_fixed==0d0.and.mu_opt_test(fitRef,fitLog)<mu_thr) then
						mu_opt_test(fitRef,fitLog)=0d0
						skip(fitRef,fitLog)=.true.
						n_used=n_used-1
						if (n_used==0) then
							if ((.not.msg).or.verbosity_mu/=0) then
								call SaveCurTime()
								if (message_prefix_length>0) write(6,'(A)',advance='NO') message_prefix(1:message_prefix_length)
								if (fitDegree_mu_min<fitDegree_mu_max) write(6,'(''[fitDegree = '',i2,''] '')',advance='NO') fitDeg
								if (nTries_mu>1.and.fitEnd_mu>0d0) write(6,'(''fitEndOffset_mu ='',F6.2,'' deg ('',I3,'' /'',I3,''): '')',advance='NO') fit_end_offset_mu,iTry_mu,nTries_mu
								if (ier==0) then ! mu < mu_thr
									print '(A)', 'A mu-fitting error in BREMS_FIT: the optimal scale factor "mu" is less than or equal to 1.'
								else if (fitCount_mu>fitCount_mu_max) then
									print '(A)', 'A mu-fitting error in BREMS_FIT: the number of iterations is too large.'
								else if (ier_LinReg/=0) then
									if (spline) then
										print '(A)', 'A mu-fitting error in BREMS_FIT: the error occurred during the spline fitting.'
									else
										print '(A)', 'A mu-fitting error in BREMS_FIT: the error occurred during the polynomial fitting.'
									end if
								else if (n_infl<=npoints) then
									print '(A)', 'A mu-fitting error in BREMS_FIT: the point of irregularity in DCS_mu(theta) is too close to the angle "fitStart_mu".'
								else if (spline) then
									print '(A)', 'A mu-fitting error in BREMS_FIT: the interval of the spline fitting of the dependence DCS_mu(theta) is too narrow.'
								else
									print '(A)', 'A mu-fitting error in BREMS_FIT: the interval of the polynomial fitting of the dependence DCS_mu(theta) is too narrow.'
								end if
								call AdjustStartTime()
								msg=.true.
							end if
							exit
						end if
					end if
				end do
			end do
		else
			if ((.not.msg).or.verbosity_mu/=0) then
				call SaveCurTime()
				if (message_prefix_length>0) write(6,'(A)',advance='NO') message_prefix(1:message_prefix_length)
				if (fitDegree_mu_min<fitDegree_mu_max) write(6,'(''[fitDegree = '',i2,''] '')',advance='NO') fitDeg
				if (nTries_mu>1.and.fitEnd_mu>0d0) write(6,'(''fitEndOffset_mu ='',F6.2,'' deg ('',I3,'' /'',I3,''): '')',advance='NO') fit_end_offset_mu,iTry_mu,nTries_mu
				if (spline) then
					print '(A)', 'A mu-fitting error in BREMS_FIT: the spline fitting interval is too narrow.'
				else
					print '(A)', 'A mu-fitting error in BREMS_FIT: the polynomial fitting interval is too narrow.'
				end if
				call AdjustStartTime()
				msg=.true.
			end if
			n_used=0
			exit
		end if
		
		n_used=(fitRef_end-fitRef_start+1)*(fitLog_end-fitLog_start+1)
		do fitRef=fitRef_start,fitRef_end
			do fitLog=fitLog_start,fitLog_end
				if (skip(fitRef,fitLog).or.opt_found(fitRef,fitLog)) then
					n_used=n_used-1
					cycle
				end if
				if (mu_opt_test(fitRef,fitLog)==0d0) then
					skip(fitRef,fitLog)=.true.
					n_used=n_used-1
					cycle
				end if
				do n=1,npoints
					dcs_test_cur(n)=dcs1(n)+mu_opt_test(fitRef,fitLog)*(dcs2(n)-dcs1(n))
					if (n>=n_fitStart_mu.and.n<=n_fitEnd_mu_cur(fitRef,fitLog).and.dcs_test_cur(n)<=0d0) exit
				end do
				if (n>npoints) then
					do n=1,npoints
						term_QP=quad(dcs_test_cur(n),0d0)
						dcs_test_all(n,fitRef,fitLog)=dcs_test_all(n,fitRef,fitLog)+term_QP
						dcs_test2_all(n,fitRef,fitLog)=dcs_test2_all(n,fitRef,fitLog)+term_QP**2
						term_QP=quad(dcs_pol_cur(n,fitRef,fitLog),0d0)
						dcs_pol_all(n,fitRef,fitLog)=dcs_pol_all(n,fitRef,fitLog)+term_QP
						dcs_pol2_all(n,fitRef,fitLog)=dcs_pol2_all(n,fitRef,fitLog)+term_QP**2
					end do
					term_QP=quad(mu_opt_test(fitRef,fitLog),0d0)
					mu_all(fitRef,fitLog)=mu_all(fitRef,fitLog)+term_QP
					mu2_all(fitRef,fitLog)=mu2_all(fitRef,fitLog)+term_QP**2
					fitEnd_mu=theta_deg(n_fitEnd_mu_cur(fitRef,fitLog))
					if (fitEnd_mu_max_cur(fitRef,fitLog)<0d0) then
						fitEnd_mu_min_cur(fitRef,fitLog)=fitEnd_mu
						fitEnd_mu_max_cur(fitRef,fitLog)=fitEnd_mu
					else if (fitEnd_mu<fitEnd_mu_min_cur(fitRef,fitLog)) then
						fitEnd_mu_min_cur(fitRef,fitLog)=fitEnd_mu
					else if (fitEnd_mu>fitEnd_mu_max_cur(fitRef,fitLog)) then
						fitEnd_mu_max_cur(fitRef,fitLog)=fitEnd_mu
					end if
					if (SD(fitRef,fitLog)>SD_max(fitRef,fitLog)) SD_max(fitRef,fitLog)=SD(fitRef,fitLog)
				else
					mu_opt_test(fitRef,fitLog)=0d0
					skip(fitRef,fitLog)=.true.
					n_used=n_used-1
					if (n_used==0.and.((.not.msg).or.verbosity_mu/=0)) then
						call SaveCurTime()
						if (message_prefix_length>0) write(6,'(A)',advance='NO') message_prefix(1:message_prefix_length)
						if (fitDegree_mu_min<fitDegree_mu_max) write(6,'(''[fitDegree = '',i2,''] '')',advance='NO') fitDeg
						if (nTries_mu>1.and.fitEnd_mu>0d0) write(6,'(''fitEndOffset_mu ='',F6.2,'' deg ('',I3,'' /'',I3,''): '')',advance='NO') fit_end_offset_mu,iTry_mu,nTries_mu
						if (spline) then
							print '(A)', 'A negative value of the mu-corrected DCS has been found inside the spline fitting interval.'
						else
							print '(A)', 'A negative value of the mu-corrected DCS has been found inside the polynomial fitting interval.'
						end if
						call AdjustStartTime()
						msg=.true.
					end if
				end if
			end do
		end do
		if (n_used==0) exit

	end do

	if (n_used==0.and.fitDeg==fitDegree_mu_max.and.SD_opt2<0d0) then
		nTries_mu=0
		call SaveCurTime()
		if (message_prefix_length>0) write(6,'(A)',advance='NO') message_prefix(1:message_prefix_length)
		print '(A)', 'The "mu correction" of the partial-wave DCS will not be applied.'
		call AdjustStartTime()
		msg=.true.
		exit
	end if

	if (type_mu==2) then
		i_start0=n_mu_start
		i_end0=n_fitStart_mu-1
		i_start=n_fitStart_mu
		i_end=npoints
	else
		i_start=1
		i_end=n_fitEnd_mu_0
		i_start0=n_fitEnd_mu_0+1
		i_end0=n_mu_end
	end if

	n_used=(fitRef_end-fitRef_start+1)*(fitLog_end-fitLog_start+1)
	if (fitRef_mu(type_mu)==-2) n_used=n_used-(fitLog_end-fitLog_start+1)
	do fitRef=fitRef_start,fitRef_end
		do fitLog=fitLog_start,fitLog_end
			if (opt_found(fitRef,fitLog)) then
				n_used=n_used-1
				cycle
			end if
			if (mu_opt_test(fitRef,fitLog)==0d0.or.skip(fitRef,fitLog)) then
				prev_available(-2,fitRef,fitLog)=prev_available(-1,fitRef,fitLog)
				if (prev_available(-1,fitRef,fitLog)) then
					dcs_pol_prev(1:npoints,-2,fitRef,fitLog)=dcs_pol_prev(1:npoints,-1,fitRef,fitLog)
					prev_available(-2,fitRef,fitLog)=.true.
				end if
				prev_available(-1,fitRef,fitLog)=.false.
				cycle
			end if
			if (nTries_mu>1) then
				do n=1,npoints
					dcs_test2_cur(n)=(dcs_test2_all(n,fitRef,fitLog)-dcs_test_all(n,fitRef,fitLog)**2/nTries_mu)/(nTries_mu-1)
					if (dcs_test2_cur(n)<=0d0) then
						dcs_test2_cur(n)=0d0
					else
						dcs_test2_cur(n)=dsqrt(dcs_test2_cur(n))
					end if
					dcs_pol2_cur(n)=(dcs_pol2_all(n,fitRef,fitLog)-dcs_pol_all(n,fitRef,fitLog)**2/nTries_mu)/(nTries_mu-1)
					if (dcs_pol2_cur(n)<=0d0) then
						dcs_pol2_cur(n)=0d0
					else
						dcs_pol2_cur(n)=dsqrt(dcs_pol2_cur(n))
					end if
				end do
			else
				dcs_test2_cur(1:npoints)=0d0
				dcs_pol2_cur(1:npoints)=0d0
			end if
			do n=1,npoints
				dcs_test_cur(n)=dcs_test_all(n,fitRef,fitLog)/nTries_mu
				dcs_pol_cur(n,fitRef,fitLog)=dcs_pol_all(n,fitRef,fitLog)/nTries_mu
			end do
			do n=i_start0,i_end0
				if (dcs_test_cur(n)<=0d0) exit
			end do
			irreg=(n<=i_end0)
			if (type_mu==2.and.(.not.irreg)) then
				call InflectionCheck(dcs_pol_cur(1:npoints,fitRef,fitLog),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_fitStart_mu,n_fitStart_mu,1d2,n_infl,-rel_err_tol,dcs_pol_cur(1:npoints,fitRef,fitLog),max_min_ratio_thr,0,1,0)
	!			call InflectionCheck(dcs_pol_cur(1:npoints,fitRef,fitLog),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_fitStart_mu,n_fitStart_mu,1d2,n_infl,-1d-3,dcs2(1:npoints),max_min_ratio_thr,0,1,0)
				if (n_infl<=npoints) irreg=.true.
			end if
			SD_cur=0d0
			do n=i_start,i_end
				if (dcs_pol_cur(n,fitRef,fitLog)<=0d0) irreg=.true.
				SD_cur=SD_cur+(dcs_pol2_cur(n)/dcs_pol_cur(n,fitRef,fitLog))**2
	!			SD_cur=SD_cur+(dcs_pol2_cur(n)/dcs2(n))**2
			end do
			SD_cur=SD_cur/(i_end-i_start+1)
			SD_max(fitRef,fitLog)=dsqrt(SD_max(fitRef,fitLog)**2+SD_cur)
			SD_cur=dsqrt(SD_cur)
			if (DCS_fit_mu/=0.and.ifirst>0) then
				SD_cur2=0d0
				do n=ifirst,ilast
					SD_cur2=SD_cur2+((dcs_test_cur(n)-dcs1(n))/(dcs_fitted(n)-dcs1(n))-1d0)**2
				end do
				SD_cur2=SD_cur2/(ilast-ifirst+1)
				SD_max(fitRef,fitLog)=dsqrt(SD_max(fitRef,fitLog)**2+SD_cur2)
				SD_cur2=dsqrt(SD_cur2)
			end if
			if (SD_opt(fitRef,fitLog)<0d0.or.SD_max(fitRef,fitLog)<SD_opt(fitRef,fitLog)) then
				SD_opt(fitRef,fitLog)=SD_max(fitRef,fitLog)
				fitDeg_opt(fitRef,fitLog)=fitDeg
				dcs_test_opt(1:npoints,fitRef,fitLog)=dcs_test_cur(1:npoints)
				dcs_test2_opt(1:npoints,fitRef,fitLog)=dcs_test2_cur(1:npoints)
				dcs_pol_opt(1:npoints,fitRef,fitLog)=dcs_pol_cur(1:npoints,fitRef,fitLog)
				dcs_pol2_opt(1:npoints,fitRef,fitLog)=dcs_pol2_cur(1:npoints)
				mu_opt(fitRef,fitLog)=mu_all(fitRef,fitLog)/nTries_mu
				mu2_opt(fitRef,fitLog)=0d0
				if (nTries_mu>1.and.mu_fixed==0d0) mu2_opt(fitRef,fitLog)=(mu2_all(fitRef,fitLog)-mu_all(fitRef,fitLog)**2/nTries_mu)/(nTries_mu-1)
				if (mu2_opt(fitRef,fitLog)>0d0) then
					mu2_opt(fitRef,fitLog)=dsqrt(mu2_opt(fitRef,fitLog))
				else
					mu2_opt(fitRef,fitLog)=0d0
				end if
				n_fitEnd_mu_opt(fitRef,fitLog)=n_fitEnd_mu_cur(fitRef,fitLog)
				fitEnd_mu_min_opt(fitRef,fitLog)=fitEnd_mu_min_cur(fitRef,fitLog)
				fitEnd_mu_max_opt(fitRef,fitLog)=fitEnd_mu_max_cur(fitRef,fitLog)
				SD_diff_opt(fitRef,fitLog)=-1d0
				do i=-2,-1
					if (.not.prev_available(i,fitRef,fitLog)) cycle
					SD_diff=0d0
					do n=i_start,i_end
						SD_diff=SD_diff+(dcs_pol_prev(n,i,fitRef,fitLog)/dcs_pol_cur(n,fitRef,fitLog)-1d0)**2
					end do
					SD_diff=dsqrt(SD_diff/(i_end-i_start+1))
					if (SD_diff_opt(fitRef,fitLog)<0d0.or.SD_diff<SD_diff_opt(fitRef,fitLog)) SD_diff_opt(fitRef,fitLog)=SD_diff
				end do
			else if (fitDeg-fitDeg_opt(fitRef,fitLog)<=2) then
				SD_diff=0d0
				do n=i_start,i_end
					SD_diff=SD_diff+(dcs_pol_cur(n,fitRef,fitLog)/dcs_pol_opt(n,fitRef,fitLog)-1d0)**2
				end do
				SD_diff=dsqrt(SD_diff/(i_end-i_start+1))
				if (SD_diff_opt(fitRef,fitLog)<0d0.or.SD_diff<SD_diff_opt(fitRef,fitLog)) SD_diff_opt(fitRef,fitLog)=SD_diff
			end if
			if (SD_diff_opt(fitRef,fitLog)>=0d0) then
				SD_max2=dsqrt(SD_opt(fitRef,fitLog)**2+SD_diff_opt(fitRef,fitLog)**2)
				if (SD_opt2<0d0.or.SD_max2<SD_opt2) then
					fitDegree_mu=fitDeg_opt(fitRef,fitLog)
					if (nTries_mu>1) then
						fitRef_mu_opt=fitRef
						fitLog_mu_opt=fitLog
					end if
					dcs_test(1:npoints)=dcs_test_opt(1:npoints,fitRef,fitLog)
					dcs_test2(1:npoints)=dcs_test2_opt(1:npoints,fitRef,fitLog)
					dcs_pol(1:npoints)=dcs_pol_opt(1:npoints,fitRef,fitLog)
					dcs_pol2(1:npoints)=dcs_pol2_opt(1:npoints,fitRef,fitLog)
					mu=mu_opt(fitRef,fitLog)
					mu2=mu2_opt(fitRef,fitLog)
					n_fitEnd_mu=n_fitEnd_mu_opt(fitRef,fitLog)
					fitEnd_mu_min=fitEnd_mu_min_opt(fitRef,fitLog)
					fitEnd_mu_max=fitEnd_mu_max_opt(fitRef,fitLog)
					SD_opt2=SD_max2
				end if
			end if
			if (fitDeg-fitDeg_opt(fitRef,fitLog)>=2.and.prev_available(-1,fitRef,fitLog).and.SD_max(fitRef,fitLog)>SD_prev(fitRef,fitLog)) then
				opt_found(fitRef,fitLog)=.true.
				n_used=n_used-1
				cycle
			end if
			SD_prev(fitRef,fitLog)=SD_max(fitRef,fitLog)
			prev_available(-2,fitRef,fitLog)=prev_available(-1,fitRef,fitLog)
			if (prev_available(-1,fitRef,fitLog)) dcs_pol_prev(1:npoints,-2,fitRef,fitLog)=dcs_pol_prev(1:npoints,-1,fitRef,fitLog)
			prev_available(-1,fitRef,fitLog)=.true.
			dcs_pol_prev(1:npoints,-1,fitRef,fitLog)=dcs_pol_cur(1:npoints,fitRef,fitLog)
		end do
	end do
	if (n_used==0) exit
	
	fitDeg_prev=fitDeg

end do

if (nTries_mu>0) then
	if (type_mu==2) then
		i_start=n_mu_start
		i_end=npoints
	else
		i_start=1
		i_end=n_mu_end
	end if
end if

if (nTries_mu==1) then
	fitRef_mu_opt=-1
	fitLog_mu_opt=-1
	do fitRef=fitRef_start,fitRef_end
		do fitLog=fitLog_start,fitLog_end
			if (mu_opt_test(fitRef,fitLog)==0d0.or.skip(fitRef,fitLog).or.opt_found(fitRef,fitLog)) cycle
			if (fitRef_mu_opt<0) then
				fitRef_mu_opt=fitRef
				fitLog_mu_opt=fitLog
			else if (dev_integral_max(fitRef,fitLog)<dev_integral_max(fitRef_mu_opt,fitLog_mu_opt)) then
				fitRef_mu_opt=fitRef
				fitLog_mu_opt=fitLog
			end if
		end do
	end do
	do n=1,npoints
		dcs_test(n)=dcs_test_all(n,fitRef_mu_opt,fitLog_mu_opt)
		dcs_pol(n)=dcs_pol_all(n,fitRef_mu_opt,fitLog_mu_opt)
	end do
	dcs_test2(1:npoints)=0d0
	dcs_pol2(1:npoints)=0d0
	mu=mu_all(fitRef_mu_opt,fitLog_mu_opt)
	mu2=0d0
	n_fitEnd_mu=n_fitEnd_mu_cur(fitRef_mu_opt,fitLog_mu_opt)
	fitEnd_mu_min=fitEnd_mu_min_cur(fitRef_mu_opt,fitLog_mu_opt)
	fitEnd_mu_max=fitEnd_mu_max_cur(fitRef_mu_opt,fitLog_mu_opt)
	dcs_SD_mu(i_start:i_end)=0d0
	if (i_start>1) dcs_SD_mu(1:i_start-1)=-1d0
	if (i_end<npoints) dcs_SD_mu(i_end+1:npoints)=-1d0
else if (nTries_mu==0) then
	fitDegree_mu=fitDegree_mu_min
	mu=0d0
	mu2=0d0
	n_fitEnd_mu=n_fitEnd_mu_0
	n_mu_start=npoints+1
	n_mu_end=1
	dcs_SD_mu(1:npoints)=-1d0
end if

if (n_mu_start<=n_mu_end) then
	start_angle_mu=theta_deg(n_mu_start)
	end_angle_mu=theta_deg(n_mu_end)
else
	start_angle_mu=0d0
	end_angle_mu=0d0
end if

fitStart_mu=0d0
if (mu/=0d0) fitStart_mu=theta_deg(n_fitStart_mu)
fitStart_mu_=fitStart_mu
if (mu/=0d0.and.nTries_mu>0) then
	do n=1,npoints
		if (polyn_mode_mu(type_mu)==0.or.polyn_mode_mu(type_mu)==3.or.&
			polyn_mode_mu(type_mu)==1.and.(type_mu==1.and.n>=n_fitStart_mu.or.type_mu==2.and.n<=n_fitEnd_mu).or.&
			polyn_mode_mu(type_mu)==2.and.(type_mu==1.and.n>=n_fitEnd_mu.or.type_mu==2.and.n<=n_fitStart_mu)) then
			dcs_fitted_mu(n)=dcs_test(n)
			dcs_SD_mu(n)=dcs_test2(n)
		else
			dcs_fitted_mu(n)=dcs_pol(n)
			dcs_SD_mu(n)=dcs_pol2(n)
		end if
	end do
end if
if (nTries_mu>0) then
	do n=i_start,i_end
		if (dcs_SD_mu(n)>dcs_SD_mu_max(n)) dcs_SD_mu_max(n)=dcs_SD_mu(n)
	end do
end if

if (spline) fitDegree_mu=-fitDegree_mu
if (len_trim(fileName_mu_range)/=0) then
	if (type_mu==2) then
		infl_angle1=0d0
		call InflectionCheck(dcs(kmax_mu_0,1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_mu_start,n_mu_start,1d2,n_infl,-rel_err_tol,dcs(kmax_mu_0,1:npoints),max_min_ratio_thr,0,1,0)
		if (n_infl<=npoints) infl_angle1=theta_deg(n_infl-1)
		infl_angle2=0d0
		call InflectionCheck(dcs2(1:npoints),theta_deg(1:npoints),npoints,wt0(1:npoints),.false.,n_mu_start,n_mu_start,1d2,n_infl,-rel_err_tol,dcs2(1:npoints),max_min_ratio_thr,0,1,0)
		if (n_infl<=npoints) infl_angle2=theta_deg(n_infl-1)
	end if
	n_dev_mu(1:9)=0
	rms_dev_mu(1:9)=0d0
	max_dev_mu(1:9)=0d0
	max_corr_mu(1:9)=0d0
	max_SD_mu(1:9)=0d0
	i_max_SD_mu(1:9)=0
	do j=1,9
		if (j==1) then ! 1 to 4 correspond to the unfitted mu-corrected DCS
			if (type_mu==1) then
				i_start=1
				i_end=n_fitStart_mu-1
			else
				i_start=n_fitEnd_mu+1
				i_end=npoints
			end if
		else if (j==2) then
			i_start=n_fitStart_mu
			i_end=n_fitEnd_mu
		else if (j==3) then
			if (type_mu==1) then
				i_start=n_fitEnd_mu+1
				i_end=n_mu_end
			else
				i_start=n_mu_start
				i_end=n_fitStart_mu-1
			end if
		else if (j==4) then
			if (type_mu==1) then
				i_start=n_mu_end+1
				i_end=npoints
			else
				i_start=1
				i_end=n_mu_start-1
			end if
		else if (j==5) then ! 5 to 7 correspond to the polynomial fit and extrapolation of the mu-corrected DCS
			if (type_mu==1) then
				i_start=1
				i_end=n_fitStart_mu-1
			else
				i_start=n_fitEnd_mu+1
				i_end=npoints
			end if
		else if (j==6) then
			i_start=n_fitStart_mu
			i_end=n_fitEnd_mu
		else if (j==7) then
			if (type_mu==1) then
				i_start=n_fitEnd_mu+1
				i_end=npoints
			else
				i_start=1
				i_end=n_fitStart_mu-1
			end if
		else if (type_mu==1) then ! j = 8 or 9 (two "combined" datasets)
			i_start=1
			i_end=n_mu_end
		else
			i_start=n_mu_start
			i_end=npoints
		end if
		n_dev_mu(j)=i_end-i_start+1
		do n=i_start,i_end
			SD_cur=0d0
			if (mu==0d0.or.j<=4.or.&
				j==8.and.(type_mu==1.and.n>=n_fitStart_mu.or.type_mu==2.and.n<=n_fitEnd_mu).or.&
				j==9.and.(type_mu==1.and.n>=n_fitEnd_mu.or.type_mu==2.and.n<=n_fitStart_mu)) then
				dcs_cur=dcs_test(n)
				if (dcs_cur/=0d0) SD_cur=dcs_test2(n)/dabs(dcs_cur)
			else
				dcs_cur=dcs_pol(n)
				if (dcs_cur/=0d0) SD_cur=dcs_pol2(n)/dabs(dcs_cur)
			end if
			if (dcs_cur/=0d0.and.compRef_mu/=0) then
				if (dcs_cur>ref(n,2*compRef_mu)) then
					dev=dcs_cur/ref(n,2*compRef_mu)-1d0
				else
					dev=1d0-ref(n,2*compRef_mu)/dcs_cur
				end if
				rms_dev_mu(j)=rms_dev_mu(j)+dev**2
				if (dabs(dev)>dabs(max_dev_mu(j))) max_dev_mu(j)=dev
			end if
			if (dcs_cur==0d0) then
				dev=0d0
			else if (dcs_cur>dcs2(n)) then
				dev=dcs_cur/dcs2(n)-1d0
			else
				dev=1d0-dcs2(n)/dcs_cur
			end if
			if (dabs(dev)>dabs(max_corr_mu(j))) max_corr_mu(j)=dev
			if (SD_cur>max_SD_mu(j)) then
				max_SD_mu(j)=SD_cur
				i_max_SD_mu(j)=n
			end if
		end do
		if (n_dev_mu(j)>0.and.rms_dev_mu(j)>0d0) rms_dev_mu(j)=dsqrt(rms_dev_mu(j)/n_dev_mu(j))
	end do
	if (nBuffer_mu==0) then
		if (writeToFile.and.(.not.appendEmptyLine)) then ! file "mu_range.txt"
			header='mu_range_normalized'
		else ! file "mu.txt"
			header='maxDev_mu'
		end if
		write(buffer_mu(0),'(A10,2(A1,A25),  3(A1,A4),A1,A9,  2(A1,A15),A1,A16,  4(A1,A16),A1,A9,  2(A1,A14),  2(A1,A20),A1,A15, 2(A1,A9), A1,A12, A1,A10,   9(A1,A14,2(A1,A15),A1,A14,A1,A6),   2(A1,A))') 'Z',tab,'T1(MeV)',tab,'Ep(MeV)',  tab,'K''',tab,'K"',tab,'K',tab,'MA_period',&
			tab,'start_angle_mu',tab,'end_angle_mu',tab,'angular_width_mu',  tab,'fitStart_mu',tab,'fitEnd_mu_min',tab,'fitEnd_mu_max',tab,'fit_width_mu_min',tab,'nTries_mu',&
			tab,'infl_angle_K''',tab,'infl_angle_K',  tab,trim(header),tab,'mu_opt_avg',tab,'mu_opt_SD',tab,'fitRef_mu',tab,'fitLog_mu',tab,'fitDegree_mu',tab,'compRef_mu',&
			tab,'rmsRelDev1',tab,'maxRelDev1',tab,'maxRelCorr1',tab,'maxRelSD1',tab,'n1',   tab,'rmsRelDev2',tab,'maxRelDev2',tab,'maxRelCorr2',tab,'maxRelSD2',tab,'n2',&
			tab,'rmsRelDev3',tab,'maxRelDev3',tab,'maxRelCorr3',tab,'maxRelSD3',tab,'n3',   tab,'rmsRelDev4',tab,'maxRelDev4',tab,'maxRelCorr4',tab,'maxRelSD4',tab,'n4',&
			tab,'rmsRelDevFit1',tab,'maxRelDevFit1',tab,'maxRelCorrFit1',tab,'maxRelSDfit1',   tab,'nFit1',   tab,'rmsRelDevFit2',tab,'maxRelDevFit2',tab,'maxRelCorrFit2',tab,'maxRelSDfit2',tab,'nFit2',&
			tab,'rmsRelDevFit3',tab,'maxRelDevFit3',tab,'maxRelCorrFit3',tab,'maxRelSDfit3',   tab,'nFit3',   tab,'rmsRelDevComb1',tab,'maxRelDevComb1',tab,'maxRelCorrComb1',tab,'maxRelSDcomb1',tab,'nComb1',&
			tab,'rmsRelDevComb2',tab,'maxRelDevComb2',tab,'maxRelCorrComb2',tab,'maxRelSDcomb2',tab,'nComb2',tab,trim(CS_DCS_timestamp_header(1)),tab,trim(CS_DCS_timestamp_header(2))
	end if
	nBuffer_mu=nBuffer_mu+1
	write(buffer_mu(nBuffer_mu),'(F10.6,1p,2(A1,E25.17),  3(A1,i4),A1,i9,  0p, 2(A1,F15.11),A1,F16.11,  4(A1,F16.11),A1,I9,  2(A1,F14.9),  2(A1,F20.15),A1,F15.10, 2(A1,i9), A1,i12, A1,i10,  1p, 9(A1,E14.8,2(A1,E15.8),A1,E14.8,A1,i6),   A1,'&
		//trim(CS_DCS_timestamp_format(1))//',A1,'//trim(CS_DCS_timestamp_format(2))//')') Z,tab,T(1),tab,Ep,   tab,kmax_mu_0,tab,kmax_mu_start,tab,kmax_tot,tab,avg_period,&
		tab,start_angle_mu,tab,end_angle_mu,tab,w_all,   tab,fitStart_mu,tab,fitEnd_mu_min,tab,fitEnd_mu_max,tab,fitEnd_mu_min-fitStart_mu,tab,nTries_mu,   tab,infl_angle1,tab,infl_angle2,&
		tab,d_dcs_range_opt__maxDev_mu,  tab,mu,tab,mu2,tab,fitRef_mu_opt,tab,fitLog_mu_opt,tab,fitDegree_mu,tab,compRef_mu,&
		(tab,rms_dev_mu(j), tab,max_dev_mu(j), tab,max_corr_mu(j), tab,max_SD_mu(j), tab,n_dev_mu(j), j=1,9), tab,CS_DCS_timestamp(1),tab,CS_DCS_timestamp(2)
	if (appendEmptyLine) then
		nBuffer_mu=nBuffer_mu+1
		buffer_mu(nBuffer_mu)=''
	end if
end if

if (len_trim(fileName_DCS_mu)/=0.and.mu/=0d0) then
	open(20,file=fileName_DCS_mu)
	if (spline) then
		write(20,'(A22,4(A1,A25,A1,A15),5(A1,A25))') 'theta', tab,'DCS_mu',tab,'DCS_mu_SD',&
			tab,'DCS_mu_spline',tab,'DCS_mu_spl_SD', tab,'DCS_mu_combined1',tab,'DCS_mu_comb1_SD', tab,'DCS_mu_combined2',tab,'DCS_mu_comb2_SD',&
			tab,'DCS_ref1', tab,'DCS_ref2', tab,'PW_DCS(K'')', tab,'PW_DCS(K")', tab,'PW_DCS(K)'
	else
		write(20,'(A22,4(A1,A25,A1,A15),5(A1,A25))') 'theta', tab,'DCS_mu',tab,'DCS_mu_SD',&
			tab,'DCS_mu_polynomial',tab,'DCS_mu_polyn_SD', tab,'DCS_mu_combined1',tab,'DCS_mu_comb1_SD', tab,'DCS_mu_combined2',tab,'DCS_mu_comb2_SD',&
			tab,'DCS_ref1', tab,'DCS_ref2', tab,'PW_DCS(K'')', tab,'PW_DCS(K")', tab,'PW_DCS(K)'
	end if
	do n=1,npoints
		if (type_mu==1.and.n>=n_fitStart_mu.or.type_mu==2.and.n<=n_fitEnd_mu) then
			dcs_combined(1)=dcs_test(n)
			dcs_combined_SD(1)=dcs_test2(n)
		else
			dcs_combined(1)=dcs_pol(n)
			dcs_combined_SD(1)=dcs_pol2(n)
		end if
		if (type_mu==1.and.n>=n_fitEnd_mu.or.type_mu==2.and.n<=n_fitStart_mu) then
			dcs_combined(2)=dcs_test(n)
			dcs_combined_SD(2)=dcs_test2(n)
		else
			dcs_combined(2)=dcs_pol(n)
			dcs_combined_SD(2)=dcs_pol2(n)
		end if
		write(20,'(F22.17,1p,4(A1,E25.17,A1,E15.7),5(A1,E25.17))') theta_deg(n), tab,dcs_test(n),tab,dcs_test2(n),&
			tab,dcs_pol(n),tab,dcs_pol2(n), tab,dcs_combined(1),tab,dcs_combined_SD(1), tab,dcs_combined(2),tab,dcs_combined_SD(2),&
			tab,ref(n,2), tab,ref(n,4), tab,dcs(kmax_mu_0,n), tab,dcs1(n), tab,dcs2(n)
	end do
	close(20)
end if

if (msg) print *

return
end
	
subroutine Write_buffer(unit,fileName,insert_start,insert_end,buffer,nBuffer,mode,nWriteAttempts_max,ier)
! mode = 0: copy the data from buffer to writeData, and store the fileName
! mode = 1: write the data in buffer to the file indicated by fileName (bypassing writeData)
! mode = 2: write the data in writeData to the files (the other arguments are ignored)
implicit none

interface
subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
end subroutine WriteErrorMessage
end interface

character(256) fileName,fn
integer unit,unit_tmp,insert_start,insert_end,nBuffer,mode,mode_tmp,nWriteAttempts_max,n,i,j,k,k1,k2,l,m,ftell,ier
character(1200) buffer(0:nBuffer+2)
integer,save :: nWrites
integer buffer_size,nWrites_max,nWr
parameter(nWrites_max=20)
integer,save :: nLines(nWrites_max),insert(nWrites_max,2)
character(1200),save :: fileNames(nWrites_max)
character(1200),allocatable,save :: writeData(:,:)
integer(8) value_int8(2)
double precision value_dbl(3)
character(30) header(5),fmt(5)
common /insert_values/ value_int8,value_dbl,header,fmt,buffer_size
logical init
common /Write_buffer_init/ init
ier=0
1 continue
mode_tmp=mode
unit_tmp=unit
if (init) then
	if (nWrites>0.and.allocated(writeData)) then
		mode_tmp=2
		unit_tmp=20
	else
		if (allocated(writeData)) deallocate(writeData)
		init=.false.
	end if
end if
if (.not.allocated(writeData)) then
	nWrites=0
	if (mode_tmp==0.and.buffer_size>0) allocate(writeData(nWrites_max,0:buffer_size))
end if
if (mode_tmp==0) then
	nWrites=nWrites+1
	if (nWrites>nWrites_max) then
		print '(''An error occurred in BREMS_FIT when attempting to store the data to be written to the file "'',A,''": the total number of stored datasets to be written to files is too large.'')', trim(fileName)
		print *
		stop
	end if
	fileNames(nWrites)=fileName
	insert(nWrites,1)=insert_start
	insert(nWrites,2)=insert_end
	if (nBuffer>buffer_size) then
		print '(''An error occurred in BREMS_FIT when attempting to store the data to be written to the file "'',A,''": the number of lines is too large.'')', trim(fileName)
		print *
		stop
	end if
	nLines(nWrites)=nBuffer
	writeData(nWrites,0:nBuffer)=buffer(0:nBuffer)
	nBuffer=0
else
	if (mode_tmp==1) then
		nWr=1
	else
		nWr=nWrites
	end if
	do m=1,nWr
		if (mode_tmp==1) then
			fn=fileName
			n=nBuffer
			k1=insert_start
			k2=insert_end
		else
			fn=fileNames(m)
			n=nLines(m)
			k1=insert(m,1)
			k2=insert(m,2)
		end if
		do k=k1,k2
			if (len_trim(header(k))==0) cycle
			if (mode_tmp==1) then
				i=index(trim(buffer(0)),trim(header(k)))
			else
				i=index(trim(writeData(m,0)),trim(header(k)))
			end if
			if (i==0) then
				print '(''An error occurred in BREMS_FIT when attempting to write to the file "'',A,''": substring "'',A,''" was not found in the header line.'')', trim(fn),trim(header(k))
				print *
				stop
			end if
			l=i+len_trim(header(k))-1
			if (k<=2) then
				if (mode_tmp==1) then
					do j=1,n
						if (len_trim(buffer(j))<l) cycle
						write(buffer(j)(i:l),'('//trim(fmt(k))//')') value_int8(k)
					end do
				else
					do j=1,n
						if (len_trim(writeData(m,j))<l) cycle
						write(writeData(m,j)(i:l),'('//trim(fmt(k))//')') value_int8(k)
					end do
				end if
			else if (mode_tmp==1) then
				do j=1,n
					if (len_trim(buffer(j))<l) cycle
					write(buffer(j)(i:l),'('//trim(fmt(k))//')') value_dbl(k-2)
				end do
			else
				do j=1,n
					if (len_trim(writeData(m,j))<l) cycle
					write(writeData(m,j)(i:l),'('//trim(fmt(k))//')') value_dbl(k-2)
				end do
			end if
		end do
	end do
	do m=1,nWr
		if (mode_tmp==1) then
			fn=fileName
		else
			fn=fileNames(m)
		end if
		do n=1,nWriteAttempts_max ! up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
			j=0
			if (unit_tmp>0) then
				open(unit_tmp,file=fn,position='APPEND',iostat=ier)
				if (ftell(unit_tmp)>0) j=1
			else
				open(iabs(unit_tmp),file=fn,iostat=ier)
			end if
			if (ier/=0) then
				call WriteErrorMessage(fn,n,nWriteAttempts_max)
				cycle
			end if
			if (mode_tmp==1) then
				write(iabs(unit_tmp),'(A)',iostat=ier) (trim(buffer(i)),i=j,nBuffer)
			else
				write(iabs(unit_tmp),'(A)',iostat=ier) (trim(writeData(m,i)),i=j,nLines(m))
			end if
			close(iabs(unit_tmp))
			if (ier==0) exit
			call WriteErrorMessage(fn,n,nWriteAttempts_max)
		end do
		if (ier/=0) then
			call SaveCurTime()
			print '(''An error occurred in BREMS_FIT when attempting to write to the file "'',A,''".'')', trim(fn)
			print *
			call AdjustStartTime()
			if (mode_tmp==1) stop
			return
		end if
	end do
	if (mode_tmp==1) then
		nBuffer=0
	else
		nWrites=0
		if (init) goto 1
	end if
end if
return
end

subroutine Write_buffer2(buffer,nBuffer,header,fmt,replace,replace_start,replace_end)
implicit none
integer nBuffer,replace_start,replace_end,i,l,j
character(1200) buffer(0:nBuffer+2)
character(30) header,fmt
double precision replace(replace_start:replace_end)
if (replace_start<1) then
	print '(''An error occurred in BREMS_FIT when attempting to write to an output buffer: the sequence number of the first line to be modified is zero or negative.'')'
	print *
	stop
end if
if (replace_end>nBuffer) then
	print '(''An error occurred in BREMS_FIT when attempting to write to an output buffer: the sequence number of the last line to be modified is greater than the buffer size.'')'
	print *
	stop
end if
i=index(trim(buffer(0)),trim(header))
if (i==0) then
	print '(''An error occurred in BREMS_FIT when attempting to write to an output buffer: substring "'',A,''" was not found in the header line.'')', trim(header)
	print *
	stop
end if
l=i+len_trim(header)-1
do j=replace_start,replace_end
	if (len_trim(buffer(j))<l) then
		print '(''An error occurred in BREMS_FIT when attempting to write to an output buffer: a line was found with length less than the position of the last character in column header "'',A,''".'')', trim(header)
		print *
		stop
	end if
	write(buffer(j)(i:l),'('//trim(fmt)//')') replace(j)
end do
return
end

subroutine MaxErr(theta,f,err,npoints,maxRelErr,maxScaledErr)
implicit none
integer npoints,i
double precision theta(0:npoints),f(0:npoints),err(0:npoints),maxRelErr,maxScaledErr,relErr,fsin,errtest
fsin=dsin(theta(1))
maxScaledErr=err(1)*fsin
maxRelErr=err(1)/(dabs(f(1))+1d-300)
do i=2,npoints
	fsin=dsin(theta(i))
	errtest=err(i)*fsin
	if (dabs(errtest)>dabs(maxScaledErr)) maxScaledErr=errtest
	relErr=err(i)/(dabs(f(i))+1d-300)
	if (dabs(relErr)>dabs(maxRelErr)) maxRelErr=relErr
end do
return
end

subroutine MaxDiff(theta,f,f0,npoints,maxRelDiff,maxScaledDiff)
implicit none
integer npoints,i
double precision theta(0:npoints),f(0:npoints),f0(0:npoints),maxRelDiff,maxScaledDiff,diff,relDiff,fsin,difftest
fsin=dsin(theta(1))
diff=f(1)-f0(1)
maxScaledDiff=diff*fsin
maxRelDiff=diff/(dabs(f0(1))+1d-300)
do i=2,npoints
	fsin=dsin(theta(i))
	diff=f(i)-f0(i)
	difftest=diff*fsin
	if (dabs(difftest)>dabs(maxScaledDiff)) maxScaledDiff=difftest
	relDiff=diff/(dabs(f0(i))+1d-300)
	if (dabs(relDiff)>dabs(maxRelDiff)) maxRelDiff=relDiff
end do
return
end

function MaxScaled(theta,f,npoints)
implicit none
integer npoints,i
double precision MaxScaled,theta(0:npoints),f(0:npoints),ftest
MaxScaled=dabs(f(1)*dsin(theta(1)))
do i=2,npoints
	ftest=dabs(f(i)*dsin(theta(i)))
	if (ftest>MaxScaled) MaxScaled=ftest
end do
return
end

integer function nFitPoints(Nfit,kmax,tp)
implicit none
integer Nfit,kmax,tp
if (tp==1) then
	if (Nfit>0) then
		nFitPoints=Nfit/2
	else
		nFitPoints=idnint(0.125d0*kmax+0.6d0*dsqrt(dble(kmax)))
	end if
else if (Nfit>0) then
	nFitPoints=Nfit
else
	nFitPoints=idnint(0.25d0*kmax+1.2d0*dsqrt(dble(kmax)))
end if
if (nFitPoints<3) nFitPoints=3
return
end

subroutine SplineFitting0_range(i_max,i_min,kmax_tot,kmax_spline,splineExt,x_spline,npoints,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,relRange_thr,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,spline_theta0,&
	splIntRatio0,splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,ref_spline,theta_deg,dcs,dcs_MA,dcs_smoothed,SF_extrap,nSplInt0,splineRef0,splineArg0,splineLog0,&
	coef,splineIntWidth_min0,splineIntWidth_max0,spline_theta_max_thr,max_min_ratio_thr,relErr_tol_spl,extrap01,extrap00,timeOfCall)
implicit none
integer i_max,i_min,i,j,kmax_tot,kmax_spline,kmax_test,kmax,nFitPoints,splineExt_init,splineExt,splineExt_tmp,npoints,n_spline_theta_min,n_spline_theta_max,extrap
integer n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineRef(0:2),splineArg(2),spline_log(2),minDeg_cos,maxDeg_cos,nSplInt0(0:1,0:1000),splineRef0(0:1,0:1000),splineArg0(0:1,0:1000),splineLog0(0:1,0:1000),extrap01(0:1000),extrap00(0:1000)
integer splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType
integer, save :: ifirst3,ifirst4,ifirst3_old,ifirst4_old,ifirst_spline
double precision x_spline(npoints,3),spline_theta_min(2),spline_theta_max(2),dcs_MA(kmax_tot,0:npoints),spline_theta_max_thr,max_min_ratio_thr,relErr_tol_spl,tol_spline
double precision relRange_thr,splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2),splineLastIntRatio_thr,wt(npoints),dcs_max
double precision spline_theta0(2,0:1,0:1000),splIntRatio0(2,0:1,0:1000),splineIntWidth_min0(0:1,0:1000),splineIntWidth_max0(0:1,0:1000),ref_spline(npoints,3)
double precision theta_deg(1801),dcs(kmax_tot,0:npoints),dcs_smoothed(kmax_tot,0:npoints),SF_extrap(kmax_tot,0:npoints),coef(-1:452,-1:450)
double precision timeOfCall
double precision spline_theta_min_tmp(2),spline_theta_max_tmp(2),splineIntRatio_min_tmp(2),splineIntRatio_max_tmp(2),spline_theta_max_thr_tmp
integer n_splineIntRatio_tmp(2),splineInt_min_tmp,splineInt_max_tmp,splineRef_tmp(0:3),splineArg_tmp(2),spline_log_tmp(2),n_irreg,n_irreg_tmp,n_infl
data n_splineIntRatio_tmp/1,1/
integer nKnots,nKnots_bak,deg_cos_tmp
double precision knots(-1:452),knots_bak(-1:452)
integer, save :: nKn(2,0:1),if3(2),if4(2),K_splExt
double precision, save :: kn(2,0:1,-1:452)
common /knotData/ knots,nKnots
double precision kmin_spl_ratio
integer kmax_spl(2),iStart(2),iEnd(2),K,n
nKnots_bak=nKnots
knots_bak=knots
splineExt_init=splineExt
kmin_spl_ratio=1d0
!					kmin_spl_ratio=0.2d0
kmax_spl(1)=idnint(kmin_spl_ratio*kmax_spline) ! the set of knots used for kmax < kmax_spl(1) will be the same as for kmax=kmax_spl(1)
kmax_spl(2)=kmax_spline ! the set of knots used for kmax > kmax_spl(2) will be the same as for kmax=kmax_spl(2)=kmax_spline
K_splExt=kmax_spl(2)
if (extrap01(kmax_spline)==0.and.nSplInt0(0,kmax_spline)<=-2.and.nSplInt0(1,kmax_spline)<=-2) then ! The angular spline fitting for kmax_spl(1) <= kmax <= kmax_spline has not been performed yet
	do i=1,npoints
		if (theta_deg(i)>dabs(spline_theta_max_thr)+1d-7) exit
	end do
	ifirst3=i
	ifirst3_old=i
	do i=ifirst3,npoints
		if (theta_deg(i)>0.5d0*(180d0+dabs(spline_theta_max_thr))+1d-7) exit
	end do
	ifirst4=i
	ifirst4_old=i
	dcs_smoothed(1:kmax_tot,0:npoints)=dcs(1:kmax_tot,0:npoints)
	do K=kmax_spl(1),kmax_spl(2)
		ifirst3=ifirst3_old
		ifirst4=ifirst4_old
		n_irreg=npoints+1
		n_infl=npoints+1
		if (spline_theta_max_thr<0d0.and.splineExt/=0) then ! search for an extra minimum (inflections are ignored by setting ifirst4 = npoints + 1)
			call InflectionCheck(dcs(K,1:npoints),theta_deg(1:npoints),npoints,wt,.false.,ifirst3,npoints+1,1d2,n_infl,-1d-3,dcs(K,1:npoints),max_min_ratio_thr,1,0,0)
			if (n_infl<=npoints) n_irreg=n_infl-1
		end if
		if (n_infl>npoints) then
			spline_theta_max_thr_tmp=spline_theta_max_thr
			spline_theta_max_tmp(1:2)=spline_theta_max(1:2)
			if (spline_theta_max_thr<0d0.and.splineExt>0) then
				K_splExt=K
				splineExt=0
			end if
		else
			dcs_max=dcs(K,n_irreg)
			do i=n_infl,npoints
				if (dcs(K,i)>dcs_max) dcs_max=dcs(K,i)
			end do
			if (dcs_max<=dcs(K,n_irreg).or.n_irreg==1) then
				print '(A)', 'Error in BREMS_FIT: irregular large-angle dependence of the original (unfitted) partial-wave DCS.'
				print *
				stop
			end if
			do i=n_irreg-1,1,-1
				if (dcs(K,i)>dcs_max) exit
			end do
			n_infl=i+1
			kmax_test=K-nFitPoints(0,K,2)+1
			do i=n_infl,n_irreg-1
				do kmax=kmax_test,K
					if (dmax1(dcs(K,i),dcs(kmax,i))/dmin1(dcs(K,i),dcs(kmax,i))-1d0>relRange_thr) exit
				end do
				if (kmax<=K) exit
			end do
			n_infl=i
			spline_theta_max_thr_tmp=theta_deg(n_infl-1)
			spline_theta_max_tmp(2)=spline_theta_max_thr_tmp
			spline_theta_max_tmp(1)=spline_theta_max_tmp(2)-(spline_theta_max(2)-spline_theta_max(1))
			do i=1,npoints
				if (theta_deg(i)>spline_theta_max_thr_tmp+1d-7) exit
			end do
			ifirst3=i
			do i=ifirst3,npoints
				if (theta_deg(i)>0.5d0*(180d0+spline_theta_max_thr_tmp)+1d-7) exit
			end do
			ifirst4=i
			if (spline_theta_max_thr<0d0.and.splineExt>0) splineExt=-splineExt
		end if
		call SplineFitting0(K,kmax_tot,splineExt,x_spline,npoints,spline_theta_min,n_spline_theta_min,spline_theta_max_tmp,n_spline_theta_max,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,spline_theta0,splIntRatio0,&
			splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,ref_spline,theta_deg,dcs,dcs_MA(K,0),SF_extrap,nSplInt0,splineRef0,splineArg0,splineLog0,&
			coef,splineIntWidth_min0,splineIntWidth_max0,ifirst3,ifirst4,.false.,n_irreg,max_min_ratio_thr,relErr_tol_spl,extrap01(K),.true.,timeOfCall)
		if (extrap01(K)>0) then
			if (K==kmax_spl(1)) then
				nKn(1,1)=nKnots
				kn(1,1,-1:452)=knots(-1:452)
			end if
			if (K==kmax_spl(2)) then
				nKn(2,1)=nKnots
				kn(2,1,-1:452)=knots(-1:452)
			end if
			splineExt_tmp=0
			n_irreg_tmp=npoints+1
			call SplineFitting0(K,kmax_tot,splineExt_tmp,x_spline,npoints,spline_theta_min,n_spline_theta_min,spline_theta_max_tmp,n_spline_theta_max,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,spline_theta0,splIntRatio0,&
				splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,ref_spline,theta_deg,dcs_smoothed,dcs_MA(K,0),SF_extrap,nSplInt0,splineRef0,splineArg0,splineLog0,&
				coef,splineIntWidth_min0,splineIntWidth_max0,ifirst3_old,ifirst4_old,.false.,n_irreg_tmp,max_min_ratio_thr,relErr_tol_spl,extrap00(K),.true.,timeOfCall)
		else
			dcs_smoothed(K,0:npoints)=dcs(K,0:npoints)	
		end if
		if (K==kmax_spl(1)) then
			nKn(1,0)=nKnots
			kn(1,0,-1:452)=knots(-1:452)
			if3(1)=ifirst3
			if4(1)=ifirst4
		end if
		if (K==kmax_spl(2)) then
			nKn(2,0)=nKnots
			kn(2,0,-1:452)=knots(-1:452)
			if3(2)=ifirst3
			if4(2)=ifirst4
		end if
		if (extrap01(K)<0.or.extrap00(K)<0) then
			print '(A)', 'Error in BREMS_FIT while spline-fitting the original partial-wave DCS.'
			print *
			stop
		end if
		if (extrap01(K)==0.or.iabs(splineExt)<=1) then
			ifirst_spline=1
		else
			do i=1,npoints
				if (theta_deg(i)>=spline_theta0(1,1,K)-1d-12) exit
			end do
			ifirst_spline=i
		end if
		dcs_MA(K,ifirst_spline:npoints)=dcs_smoothed(K,ifirst_spline:npoints)
		if (extrap01(K)==0) then
			dcs(K,1:npoints)=dcs_smoothed(K,1:npoints)
		else if (ifirst_spline>1) then
			dcs(K,1:ifirst_spline-1)=dcs_MA(K,1:ifirst_spline-1)
		end if
	end do
end if
iStart(1)=i_min
iEnd(1)=kmax_spl(1)-1
iStart(2)=kmax_spl(2)+1
iEnd(2)=i_max
do n=1,2
	do j=0,extrap01(kmax_spl(n))
		spline_theta_min_tmp(1)=spline_theta0(1,j,kmax_spl(n))
		spline_theta_min_tmp(2)=spline_theta_min_tmp(1)
		spline_theta_max_tmp(1)=spline_theta0(2,j,kmax_spl(n))
		spline_theta_max_tmp(2)=spline_theta_max_tmp(1)
		splineIntRatio_min_tmp(1)=splIntRatio0(1,j,kmax_spl(n))
		splineIntRatio_max_tmp(1)=splineIntRatio_min_tmp(1)
		splineIntRatio_min_tmp(2)=splIntRatio0(2,j,kmax_spl(n))
		splineIntRatio_max_tmp(2)=splineIntRatio_min_tmp(2)
		splineInt_min_tmp=idnint((spline_theta_max_tmp(1)-spline_theta_min_tmp(1))/max0(nSplInt0(j,kmax_spl(n)),1))
		deg_cos_tmp=min0(nSplInt0(j,kmax_spl(n))+2,3)
		splineInt_max_tmp=splineInt_min_tmp
		splineRef_tmp(0:3)=0
		splineRef_tmp(splineRef0(j,kmax_spl(n)))=1
		splineArg_tmp(1)=splineArg0(j,kmax_spl(n))
		splineArg_tmp(2)=splineArg_tmp(1)
		spline_log_tmp(1)=splineLog0(j,kmax_spl(n))
		spline_log_tmp(2)=spline_log_tmp(1)
		if (j==0) then
			splineExt_tmp=0
			nKnots=nKn(n,0)
			knots(-1:452)=kn(n,0,-1:452)
		else
			if (n==1.and.K_splExt>kmax_spl(1)) then
				splineExt_tmp=splineExt_init
			else
				splineExt_tmp=splineExt
			end if
			nKnots=nKn(n,1)
			knots(-1:452)=kn(n,1,-1:452)
		end if
		do i=iStart(n),iEnd(n)
			if (extrap01(i)==0.and.(nSplInt0(0,i)<=-2.or.nSplInt0(1,i)<=-2)) then ! The angular spline fitting for the current value of kmax=i has not been performed yet
				spline_theta0(1:2,j,i)=spline_theta0(1:2,j,kmax_spl(n))
				nSplInt0(j,i)=nSplInt0(j,kmax_spl(n))
				splIntRatio0(1:2,j,i)=splIntRatio0(1:2,j,kmax_spl(n))
				splineIntWidth_min0(j,i)=splineIntWidth_min0(j,kmax_spl(n))
				splineIntWidth_max0(j,i)=splineIntWidth_max0(j,kmax_spl(n))
				splineRef0(j,i)=splineRef0(j,kmax_spl(n))
				splineArg0(j,i)=splineArg0(j,kmax_spl(n))
				splineLog0(j,i)=splineLog0(j,kmax_spl(n))
				if (j==0) then
					call SplineFitting0(i,kmax_tot,splineExt_tmp,x_spline,npoints,spline_theta_min_tmp,1,spline_theta_max_tmp,1,splineIntRatio1_thr,splineIntRatio_min_tmp,splineIntRatio_max_tmp,n_splineIntRatio_tmp,splineLastIntRatio_thr,spline_theta0,splIntRatio0,&
						splineInt_min_tmp,splineInt_max_tmp,-1,splineRef_tmp,splineArg_tmp,spline_log_tmp,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,deg_cos_tmp,deg_cos_tmp,tol_spline,ref_spline,theta_deg,dcs_smoothed,dcs_MA(i,0),SF_extrap,nSplInt0,&
						splineRef0,splineArg0,splineLog0,coef,splineIntWidth_min0,splineIntWidth_max0,ifirst3_old,ifirst4_old,.true.,npoints+1,0d0,relErr_tol_spl,extrap,.false.,timeOfCall)
					if (extrap01(kmax_spl(n))==0) dcs(i,0:npoints)=dcs_smoothed(i,0:npoints)
				else
					call SplineFitting0(i,kmax_tot,splineExt_tmp,x_spline,npoints,spline_theta_min_tmp,1,spline_theta_max_tmp,1,splineIntRatio1_thr,splineIntRatio_min_tmp,splineIntRatio_max_tmp,n_splineIntRatio_tmp,splineLastIntRatio_thr,spline_theta0,splIntRatio0,&
						splineInt_min_tmp,splineInt_max_tmp,-1,splineRef_tmp,splineArg_tmp,spline_log_tmp,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,deg_cos_tmp,deg_cos_tmp,tol_spline,ref_spline,theta_deg,dcs,dcs_MA(i,0),SF_extrap,nSplInt0,&
						splineRef0,splineArg0,splineLog0,coef,splineIntWidth_min0,splineIntWidth_max0,if3(n),if4(n),.true.,npoints+1,0d0,relErr_tol_spl,extrap,.false.,timeOfCall)
				end if
				if (j==0) extrap00(i)=extrap
				if (j<extrap01(kmax_spl(n))) cycle
				extrap01(i)=extrap
				if (extrap<0) cycle
				dcs_MA(i,ifirst_spline:npoints)=dcs_smoothed(i,ifirst_spline:npoints)
				if (j==0) then
					dcs(i,1:npoints)=dcs_smoothed(i,1:npoints)
				else if (ifirst_spline>1) then
					dcs(i,1:ifirst_spline-1)=dcs_MA(i,1:ifirst_spline-1)
				end if
			end if
		end do
	end do
end do
nKnots=nKnots_bak
knots=knots_bak
return
end

subroutine SplineFitting0(i,kmax_tot,splineExt,x_spline,npoints,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,splineLastIntRatio_thr,spline_theta0,splIntRatio0,splineInt_min,splineInt_max,&
	nSplineKnots_max,splineRef,splineArg,spline_log,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,ref_spline,theta_deg,dcs,CS,SF_extrap,nSplInt0,splineRef0,splineArg0,splineLog0,coef,splineIntWidth_min0,splineIntWidth_max0,ifirst3,ifirst4,&
	allowInflection,n_infl,max_min_ratio_thr,relErr_tol_spl,extrap,stopOnErr,timeOfCall)
! Spline fitting and spline extrapolation of the angular dependence of the original (unfitted) DCS or SF
! ifirst4 is currently not used. In the calls to SplineFitting_alt(), it is replaced with npoints+1.
use ieee_arithmetic
implicit none
integer i,kmax_tot,splineExt,npoints,n_spline_theta_min,n_spline_theta_max,n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineRef(0:2),splineArg(2),spline_log(2),minDeg_cos,maxDeg_cos,nSplInt0(0:1,0:1000),splineRef0(0:1,0:1000),splineArg0(0:1,0:1000),splineLog0(0:1,0:1000)
integer validShift(1),ifirst3,ifirst4,n_infl,n_fitted,n,extrap,order(4),splineRef_tmp(0:3),ifirst1_new,ifirst2_new,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType
data order/0,1,2,0/,validShift/0/
double precision x_spline(npoints,3),spline_theta_min(2),spline_theta_max(2),spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp(2),relCorr(npoints),wt(1,npoints)
double precision splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2),splineLastIntRatio_thr,dcs_err(1,npoints),max_min_ratio_thr,relErr_tol_spl,tol_spline
data relCorrRangeMax_tmp/-1d0,-1d0/ ! simplified definition of the small- and large-angle extrapolation intervals
double precision spline_theta0(2,0:1,0:1000),splIntRatio0(2,0:1,0:1000),splineIntWidth_min0(0:1,0:1000),splineIntWidth_max0(0:1,0:1000),ref_spline(npoints,3),ref(npoints,0:6)
double precision theta_deg(1801),dcs(kmax_tot,0:npoints),CS,SF_extrap(kmax_tot,0:npoints),coef(-1:452,-1:450)
double precision SSE_wt,SSE,err_rms(5),err_max(5),err_tot
double precision timeOfCall,elapsed,elapsed_CPU
logical allowInflection,stopOnErr
integer nKnots
double precision knots(-1:452)
common /knotData/ knots,nKnots
n=min0(iabs(splineExt),1)
wt(1,1)=ieee_value(wt(1,1),ieee_signaling_nan)
if (npoints>1) wt(1,2:npoints)=wt(1,1)
ref(1:npoints,0:2)=ref_spline(1:npoints,1:3)
splineRef_tmp(0)=splineRef(0)
splineRef_tmp(1)=splineRef(1)
splineRef_tmp(2)=splineRef(2)
splineRef_tmp(3)=0
if (splineRef(0)+iabs(splineRef(1))+iabs(splineRef(2))==0) splineRef_tmp(0)=1
call GetElapsedTime(1,elapsed,elapsed_CPU)
if (elapsed_CPU-timeOfCall>=10d0) then
	call SaveCurTime()
	print '(F10.1,'' s: Performing the angular spline fitting for kmax ='',I4,'' ...'')',elapsed,i
	print *
	call AdjustStartTime()
	timeOfCall=elapsed_CPU
end if
dcs_err=0d0
spline_theta_rangeMin_tmp=spline_theta_max(1)-spline_theta_min(2)
spline_theta_rangeMax_tmp=spline_theta_max(2)-spline_theta_min(1)
call SplineFitting_alt(x_spline,0,1,validShift,wt,npoints,1,0,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,0d0,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,&
	n_splineIntRatio,splineLastIntRatio_thr,splIntRatio0(1:2,n,i),splineInt_min,splineInt_max,nSplineKnots_max,splineRef_tmp,splineArg,spline_log,ref,order,allowInflection,.false.,n_infl,theta_deg(1:npoints),&
	dcs(i,1:npoints),dcs_err,splineUnc_wt,splineRes_wt,splineCS_wt,CS,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,nSplInt0(n,i),splineRef0(n,i),splineArg0(n,i),splineLog0(n,i),coef(-1:452,-1:450),n_fitted,SSE_wt,SSE,iabs(splineExt)<2,&
	ifirst3,isign(n,splineExt)*(npoints+1),max_min_ratio_thr,relErr_tol_spl,spline_theta_rangeMin_tmp,spline_theta_rangeMax_tmp,relCorrRangeMax_tmp,1,1d0,relCorr,&
	extrap,spline_theta0(1:2,n,i),stopOnErr,splineIntWidth_min0(n,i),splineIntWidth_max0(n,i),err_rms(1:5),err_max(1:5),err_tot,ifirst1_new,ifirst2_new)
if (extrap<0) return
if (extrap>0) then
	if (splineExt>0) splineExt=-splineExt
else if (splineExt/=0) then
	splIntRatio0(1:2,0,i)=splIntRatio0(1:2,1,i)
	nSplInt0(0,i)=nSplInt0(1,i)
	splineRef0(0,i)=splineRef0(1,i)
	splineArg0(0,i)=splineArg0(1,i)
	splineLog0(0,i)=splineLog0(1,i)
	spline_theta0(1:2,0,i)=spline_theta0(1:2,1,i)
	splineIntWidth_min0(0,i)=splineIntWidth_min0(1,i)
	splineIntWidth_max0(0,i)=splineIntWidth_max0(1,i)
	splineExt=0
end if
SF_extrap(i,1:npoints)=dcs(i,1:npoints)/CS
return
end

subroutine SplineFitting_alt(x,shift_k_max,nValidShifts,validShift,wt_bak,npoints,splineFit_wt,splineSF_wt,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,relCorr_thr,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,&
	n_splineIntRatio,splineLastIntRatio_thr,splineIntRatio,splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,spline_log,ref,order,allowInflection,checkRef3,n_irreg,theta,&
	dcs_bak,y_err_bak,splineUnc_wt,splineRes_wt,splineCS_wt,CS,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,nSplInt,i_min,j_min,k_min,coef,n_fitted,SSE_wt,SSE,smallAngleExtrap,ifirst3,ifirst4,max_min_ratio_thr,relErr_tol_spl,&
	spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax,n_relCorrRangeMax,smallAngleFraction,relCorr,extrap,spline_theta,stopOnErr,splineIntWidth_min,splineIntWidth_max,err_rms,err_max,err_tot_min,ifirst1_new,ifirst2_new)
! ref(npoints,0:6) is a set of 7 reference DCS, of which only up to 4 can be used (the zero-based sequence numbers of the used
!	reference DCS are specified in the array "order(4)"). If SplineFitting_alt is called from subroutine "Fit" in the file
!	"Brems_fit.f90", then the meanings of the 7 reference DCS are the following: (0) equal to 1 (i.e., no reference),
!	(1) equal to the reference SF loaded from the file whose name is defined by parameters "auto_naming_ref1" and "prefix_ref1" and
!	"name_ref_SF1", (2) equal to the reference DCS loaded from the file whose name is defined by parameters "auto_naming_ref1",
!	"prefix_ref1" and "name_ref_DCS1", (3) equal to the reference SF loaded from the file whose name is defined by
!	parameters "auto_naming_ref2", "prefix_ref2" and "name_ref_SF2", (4) equal to the reference DCS loaded from the file whose
!	name is defined by parameters "auto_naming_ref2", "prefix_ref2" and "name_ref_DCS2", (5) equal to the moving average
!	of the original (i.e., unfitted) SF calculated in stage 2, (6) equal to the moving average of the original (i.e.,
!	unfitted) DCS calculated in stage 2. In this case, there are two possible sequences of the three elements of the array
!	"order": 0, 2, 4, 6 (when fitting the DCS), or 0, 1, 3, 5 (when fitting the SF). The mentioned moving averages may have
!	been additionally spline-fitted and extrapolated, depending on the values of parameters "splineRef0", "splineRef1",
!	"splineRef2", "splineExt" (if splineRef(0:2) zero, then splineRef_fitted(0:2) are used in their place, and if the latter
!	three parameters are also zero, then the effect is the same as in the case "splineRef0=1 splineRef1=0 splineRef2=0").
use ieee_arithmetic
implicit none
integer shift_k_max,nValidShifts,validShift(nValidShifts),npoints,npoints2,splineFit_wt,spl_fit_wt,spl_fit_wt_bak,n_spline_theta_min,n_spline_theta_max,n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max
integer splineRef(0:3),splineArg(2),spline_log(2),minDeg_cos,maxDeg_cos,order(4)
integer n_irreg,nSplInt,n_smallAngleFractEndpoint,ifirst1,ifirst1_new,ifirst1a,ifirst1b,ifirst2,ifirst2_new,ifirst2a,ifirst2b,ifirst2_tmp,ifirst3,ifirst4,n_relCorrRangeMax,extrap,n_fitted,ier,splineLog,n_skip_ref(3),dcs_count(npoints)
integer splineInt_min_tmp,splineInt_max_tmp,nSplineKnots_max_tmp
integer, allocatable :: ifirst1_alt(:),ifirst2_alt(:)
logical allowInflection,checkRef3,smallAngleExtrap,stopOnErr,msg,skip_ref(0:3),inflectionFound
double precision x(npoints,3),wt_bak(-shift_k_max:0,npoints),ref(npoints,0:6),ref1(1801),ref1_SF(1801),theta(npoints),spline_theta_min(2),spline_theta_max(2),relCorr_thr,splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2),splineLastIntRatio_thr,splineIntRatio(2)
double precision dcs_bak(-shift_k_max:0,npoints)
integer splineDiff_wt,splineUnc_wt,spl_unc_wt,spl_unc_wt_bak,splineRes_wt,spl_res_wt,spl_res_wt_bak,splineCS_wt,spl_CS_wt,spl_CS_wt_bak,splineSF_wt,spl_SF_wt,spl_SF_wt_bak,geomAvg,geom_avg,geom_avg_bak,mainDevType,main_dev_type,main_dev_type_bak,devCapType,dev_cap_type,dev_cap_type_bak
double precision CS,CS_,CS_bak,coef(-1:452,-1:450),y_err_bak(-shift_k_max:0,npoints),SSE_wt,SSE,max_min_ratio_thr,relErr_tol_spl,relErr_tol_spl_all(0:3),tol_spline
double precision spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax(2),smallAngleFraction,smallAngleFraction_final,relCorr(-shift_k_max:0,npoints),spline_theta(2),TotalErr
double precision splineIntRatio_alt(2),SSE_wt_alt,SSE_alt,spline_theta_alt(2),avgRelErr_all(-shift_k_max:0)
double precision, allocatable :: coef_alt(:,:,:),dcs_alt(:,:),y_err_alt(:,:),wt_alt(:,:),dcs(:,:),y_err(:,:),wt(:,:),relCorr_range(:,:),thetaLimit(:,:)
double precision splineIntWidth_min,splineIntWidth_max,splineIntWidth_min_alt,splineIntWidth_max_alt
double precision err_rms_alt(5),err_max_alt(5),err_rms(5),err_max(5),err_tot,err_tot_min,diff,avg_diff(3),SD_diff(3),max_diff(3),avg_abs_diff(3),err
integer i_min,j_min,k_min,nSplInt_alt,n_fitted_alt,i0,i,j,k,n,s,v,it1,it2,ir,n_infl,n_infl_tmp,nThetaInt,iThetaInt,nInfl2_max,nInfl2_max_,n_used
double precision dt1,dt2,dr,theta_min,theta_max,corrRange_max,corrRangeMin,relCorrMax,relCorrMax_all(npoints),relCorrMin,relCorrMin_all(npoints),relCorrAvg,thetaMin,thetaMax
double precision elapsed,elapsed_CPU,timeOfCall
integer npoints_NC,np(2),n_reg
parameter(npoints_NC=11)
double precision coef_NC(npoints_NC,2),d_theta(2),DCS_integral,DCS_int
common /ref_spl/ ref1,ref1_SF,CS_,splineDiff_wt,spl_unc_wt,spl_res_wt,spl_CS_wt,geom_avg,main_dev_type,dev_cap_type,splineLog,spl_fit_wt,spl_SF_wt
common /DCS_int_data/ coef_NC,d_theta,np,n_reg
integer nKnots,nKnots_alt
double precision knots(-1:452),knots_alt(-1:452)
common /knotData/ knots_alt,nKnots_alt
allocate(coef_alt(-shift_k_max:0,-1:452,-1:450))
allocate(dcs_alt(-shift_k_max:0,npoints))
allocate(y_err_alt(-shift_k_max:0,npoints))
allocate(wt_alt(-shift_k_max:0,npoints))
allocate(dcs(-shift_k_max:0,npoints))
allocate(y_err(-shift_k_max:0,npoints))
allocate(wt(-shift_k_max:0,npoints))
allocate(relCorr_range(npoints,npoints))
allocate(thetaLimit(2,npoints*(npoints+1)/2))
allocate(ifirst1_alt(npoints*(npoints+1)/2))
allocate(ifirst2_alt(npoints*(npoints+1)/2))

spl_unc_wt_bak=spl_unc_wt
spl_res_wt_bak=spl_res_wt
spl_CS_wt_bak=spl_CS_wt
CS_bak=CS_
spl_fit_wt_bak=spl_fit_wt
spl_SF_wt_bak=spl_SF_wt
geom_avg_bak=geom_avg
main_dev_type_bak=main_dev_type
dev_cap_type_bak=dev_cap_type

spl_unc_wt=splineUnc_wt
spl_res_wt=splineRes_wt
spl_CS_wt=splineCS_wt
CS_=CS
spl_fit_wt=splineFit_wt
spl_SF_wt=splineSF_wt
geom_avg=geomAvg
main_dev_type=mainDevType
dev_cap_type=devCapType

dcs_count(1:npoints)=0
do v=1,nValidShifts
	s=validShift(v)
	do n=1,npoints
		if (wt_bak(s,n)/=0d0) dcs_count(n)=dcs_count(n)+1
	end do
end do	

relErr_tol_spl_all(0)=1d-3
relErr_tol_spl_all(1)=relErr_tol_spl
relErr_tol_spl_all(2)=relErr_tol_spl
relErr_tol_spl_all(3)=1d-3

do n=1,npoints
	relCorrMax_all(n)=-1d0
	relCorrMin_all(n)=0d0
	do v=1,nValidShifts
		s=validShift(v)
		if (wt_bak(s,n)==0d0) cycle
		if (relCorrMax_all(n)<relCorrMin_all(n)) then
			relCorrMax_all(n)=relCorr(s,n)
			relCorrMin_all(n)=relCorr(s,n)
		else if (relCorr(s,n)>relCorrMax_all(n)) then
			relCorrMax_all(n)=relCorr(s,n)
		else if (relCorr(s,n)<relCorrMin_all(n)) then
			relCorrMin_all(n)=relCorr(s,n)
		end if
	end do
end do
do i=1,npoints
	relCorr_range(i,1:npoints)=-1d0
	relCorrMax=relCorrMax_all(i)
	relCorrMin=relCorrMin_all(i)
	relCorr_range(i,1)=relCorrMax-relCorrMin ! first subscript - starting point, second subscript - number of points in the angular range
	do j=i+1,npoints
		if (dcs_count(j)==0) then
			relCorr_range(i,j-i+1)=relCorr_range(i,j-i)
			cycle
		end if
		if (relCorr_range(i,j-i)<0d0) then
			relCorrMax=relCorrMax_all(j)
			relCorrMin=relCorrMin_all(j)
		else if (relCorrMax_all(j)>relCorrMax) then
			relCorrMax=relCorrMax_all(j)
		else if (relCorrMin_all(j)<relCorrMin) then
			relCorrMin=relCorrMin_all(j)
		end if
		relCorr_range(i,j-i+1)=relCorrMax-relCorrMin
	end do
end do

dt1=0d0
dt2=0d0
dr=0d0
if (n_spline_theta_min>1) dt1=(spline_theta_min(2)-spline_theta_min(1))/(n_spline_theta_min-1)
if (n_spline_theta_max>1) dt2=(spline_theta_max(2)-spline_theta_max(1))/(n_spline_theta_max-1)
if (n_relCorrRangeMax>1) dr=(relCorrRangeMax(2)-relCorrRangeMax(1))/(n_relCorrRangeMax-1)

nThetaInt=0

call SetStartTime(3)
timeOfCall=0d0
msg=.false.
inflectionFound=.false.

do it1=0,n_spline_theta_min-1

	theta_min=spline_theta_min(1)+it1*dt1
	do i=1,npoints
		if (theta(i)>=theta_min-1d-7) exit
	end do
	ifirst1=i
	n_smallAngleFractEndpoint=npoints+1
	if (CS>0d0) then
		DCS_integral=DCS_int(dcs_bak(0,1:npoints),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.true.,0d0,smallAngleFraction,smallAngleFraction_final,n_smallAngleFractEndpoint)
		if (n_smallAngleFractEndpoint<ifirst1) then
			ifirst1=n_smallAngleFractEndpoint
			theta_min=theta(ifirst1)
		end if
	end if

	if (splineFit_wt<0) then
		err=0d0
		do v=1,nValidShifts
			s=validShift(v)
			DCS_integral=DCS_int(dcs_bak(s,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.true.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
			avgRelErr_all(s)=DCS_int(y_err_bak(s,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.true.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)/DCS_integral
			if (dabs(avgRelErr_all(s))>err) err=dabs(avgRelErr_all(s))
		end do
		if (err==0d0) err=1d0
		do v=1,nValidShifts
			if (avgRelErr_all(validShift(v))==0d0) exit
		end do
		if (v<=nValidShifts) then
			do v=1,nValidShifts
				avgRelErr_all(validShift(v))=err
			end do
		end if
	end if

	do it2=0,n_spline_theta_max-1

		theta_max=spline_theta_max(1)+it2*dt2
		if (theta_max-theta_min<60d0-1d-12) cycle
		do i=ifirst1,npoints
			if (theta(i)>theta_max+1d-7) exit
		end do
		ifirst2=i

		do ir=0,n_relCorrRangeMax-1

			corrRange_max=relCorrRangeMax(1)+ir*dr
		
			ifirst1_alt(nThetaInt+1)=ifirst1
			ifirst2_alt(nThetaInt+1)=ifirst2
			if (corrRange_max<0d0) then ! simplified definition of the small- and large-angle extrapolation intervals
				if (ifirst4<0) then
					n_infl=0 ! unconditional extrapolation
				else if (ifirst4==0) then
					n_infl=npoints+1 ! no extrapolation
				else ! when spline_theta_max_thr < 0, this branch is skipped due to modification of splineExt in subroutine SplineFitting0_range
					n_infl=npoints+1
					do j=1,nValidShifts
						k=validShift(j)
						call InflectionCheck(dcs_bak(k,1:npoints),theta,npoints,wt_bak(k,1:npoints),.true.,ifirst2_alt(nThetaInt+1)-1,npoints+1,1d2,n_infl_tmp,-1d-3,dcs_bak(k,1:npoints),max_min_ratio_thr,1,0,0)
!						call InflectionCheck(dcs_bak(k,1:npoints),theta,npoints,wt_bak(k,1:npoints),.true.,ifirst2_alt(nThetaInt+1)-1,ifirst4,1d2,n_infl_tmp,-1d-3,dcs_bak(k,1:npoints),max_min_ratio_thr,1,2,0)
						if (n_infl_tmp<n_infl) n_infl=n_infl_tmp
						if (n_infl<=npoints) exit
					end do
				end if
				if (n_infl>npoints) then ! extrapolation will not be performed
					ifirst1_alt(nThetaInt+1)=1 ! if the extrapolation to large angles is not performed, then the extrapolation to small angles is not performed as well
					ifirst2_alt(nThetaInt+1)=npoints+1
				else if (ifirst4>0) then ! an irregularity has been found in the extrapolation range
					ifirst2_alt(nThetaInt+1)=n_infl
!					if (ifirst2_alt(nThetaInt+1)>ifirst3) ifirst2_alt(nThetaInt+1)=ifirst3
				end if
			else
				ifirst1a=0
				ifirst2a=0
				ifirst2_tmp=npoints+1 ! the maximum allowed sequence number of the last data point in the angular spline-fitting range + 1
				if (ifirst4/=0) then
					ifirst2a=npoints+1
					do j=1,nValidShifts
						k=validShift(j)
						call InflectionCheck(dcs_bak(k,1:npoints),theta,npoints,wt_bak(k,1:npoints),.true.,ifirst2_alt(nThetaInt+1)-1,npoints+1,1d2,ifirst2a,-1d-3,dcs_bak(k,1:npoints),max_min_ratio_thr,1,0,0)
!						call InflectionCheck(dcs_bak(k,1:npoints),theta,npoints,wt_bak(k,1:npoints),.true.,ifirst2_alt(nThetaInt+1)-1,iabs(ifirst4),1d2,ifirst2a,-1d-3,dcs_bak(k,1:npoints),max_min_ratio_thr,1,2,0)
!						if (ifirst2a>ifirst3.and.ifirst2a<=npoints) ifirst2a=ifirst3
						if (ifirst2a<ifirst2_tmp) ifirst2_tmp=ifirst2a
						if (ifirst2_tmp<=ifirst2_alt(nThetaInt+1)) exit ! the smallest possible value of ifirst2_tmp has been reached
					end do
					if (ifirst2_tmp<ifirst2_alt(nThetaInt+1)) ifirst2_alt(nThetaInt+1)=ifirst2_tmp
					if (ifirst2_tmp<=npoints) inflectionFound=.true.
				end if
				ifirst1b=0
				ifirst2b=0
				do j=ifirst2_alt(nThetaInt+1)-ifirst1_alt(nThetaInt+1),ifirst2_tmp-1 ! number of data points inside the angular spline-fitting range
					corrRangeMin=-1d0
					do i=max0(ifirst2_alt(nThetaInt+1)-j,1),ifirst1_alt(nThetaInt+1) ! sequence number of the data point corresponding to the left endpoint of the angular spline-fitting range
						k=i+j-1 ! sequence number of the data point corresponding to the right endpoint of the angular spline-fitting range
						if (k>=ifirst2_tmp) exit
						if (theta(k)-theta(i)<spline_theta_rangeMin-1d-7.or.theta(k)-theta(i)>spline_theta_rangeMax+1d-7) cycle
						if (relCorr_range(i,j)<0d0) cycle
						if (corrRangeMin<0d0.or.relCorr_range(i,j)<corrRangeMin) then
							corrRangeMin=relCorr_range(i,j)
							ifirst1a=i
							ifirst2a=i+j
						end if
					end do
					if (corrRangeMin<0d0) cycle
					if (corrRange_max<=0d0) exit
					if (corrRangeMin<=corrRange_max) then
						ifirst1b=ifirst1a
						ifirst2b=ifirst2a
					else
						ifirst1a=ifirst1b
						ifirst2a=ifirst2b
						exit
					end if
				end do
				if (ifirst1a<1.or.ifirst2a<1) cycle
				ifirst1_alt(nThetaInt+1)=ifirst1a
				ifirst2_alt(nThetaInt+1)=ifirst2a
			end if
	
			do j=ifirst1_alt(nThetaInt+1),ifirst2_alt(nThetaInt+1)-1
				if (dcs_count(j)>0) exit
			end do
			do k=ifirst2_alt(nThetaInt+1)-1,ifirst1_alt(nThetaInt+1),-1
				if (dcs_count(k)>0) exit
			end do
			if (k<=j) cycle
			do i=1,nThetaInt
				if (theta(j)==thetaLimit(1,i).and.theta(k)==thetaLimit(2,i)) exit
			end do
			if (i<=nThetaInt) cycle
			spline_theta_alt(1)=theta(j)
			spline_theta_alt(2)=theta(k)
			nThetaInt=nThetaInt+1
			thetaLimit(1,nThetaInt)=spline_theta_alt(1)
			thetaLimit(2,nThetaInt)=spline_theta_alt(2)
		end do
	end do
end do

thetaMin=181d0
thetaMax=-1d0
do iThetaInt=1,nThetaInt
	if (thetaLimit(1,iThetaInt)<thetaMin) thetaMin=thetaLimit(1,iThetaInt)
	if (thetaLimit(2,iThetaInt)>thetaMax) thetaMax=thetaLimit(2,iThetaInt)
end do

skip_ref(0:3)=.false.
!if (splineRef(1)<0.and.splineRef(2)<0.or.splineRef(3)/=0.and.(splineRef(1)<0.or.splineRef(2)<0)) skip_ref(0)=.true.
n_skip_ref(1:3)=0
n_infl=-1
n_used=iabs(splineRef(1))+iabs(splineRef(2))+splineRef(3)
if ((splineRef(1)<0.or.splineRef(2)<0).and.splineRef(3)/=0.and.checkRef3) then
	s=validShift(nValidShifts)
	wt_alt(s,1:npoints)=1d0
	call InflectionCheck(ref(1:npoints,order(4)),theta,npoints,wt_alt(s,1:npoints),.false.,1,1,1d2,n_infl,-1d-3,ref(1:npoints,order(4)),max_min_ratio_thr,1,2,0)
	if (n_infl<=npoints) then
		skip_ref(3)=.true.
		n_used=n_used-1
	end if
end if
if ((splineRef(1)<0.or.splineRef(2)<0).and.n_used>1) then ! one reference function will be selected on the basis of its similarity to the original DCS
	do v=1,nValidShifts
		s=validShift(v)
		avg_diff(1:3)=0d0
		npoints2=0
		do n=1,npoints
			if (wt_bak(s,n)==0d0.or.theta(n)<thetaMin-1d-12.or.theta(n)>thetaMax+1d-12) cycle
			npoints2=npoints2+1
			avg_diff(1)=avg_diff(1)+dlog(dcs_bak(s,n)/ref(n,order(2)))
			avg_diff(2)=avg_diff(2)+dlog(dcs_bak(s,n)/ref(n,order(3)))
			if (splineRef(3)/=0.and.(.not.skip_ref(3))) avg_diff(3)=avg_diff(3)+dlog(dcs_bak(s,n)/ref(n,order(4)))
		end do
		if (npoints2==0) cycle
		avg_diff(1)=avg_diff(1)/npoints2
		avg_diff(2)=avg_diff(2)/npoints2
		if (splineRef(3)/=0.and.(.not.skip_ref(3))) avg_diff(3)=avg_diff(3)/npoints2
		SD_diff(1:3)=0d0
		max_diff(1:3)=0d0
		avg_abs_diff(1:3)=0d0
		do n=1,npoints
			if (wt_bak(s,n)==0d0.or.theta(n)<thetaMin-1d-12.or.theta(n)>thetaMax+1d-12) cycle
			do i=1,3
				if (i==3.and.(splineRef(3)==0.or.skip_ref(3))) exit
				diff=dlog(dcs_bak(s,n)/ref(n,order(i+1)))-avg_diff(i)
				SD_diff(i)=SD_diff(i)+diff**2
				avg_abs_diff(i)=avg_abs_diff(i)+dabs(diff)
				if (dabs(diff)>dabs(max_diff(i))) max_diff(i)=diff
			end do
		end do
		do i=1,2
			SD_diff(i)=dsqrt(SD_diff(i)/npoints2)
			avg_abs_diff(i)=avg_abs_diff(i)/npoints2
		end do
		if (splineRef(3)/=0.and.(.not.skip_ref(3))) then
			SD_diff(3)=dsqrt(SD_diff(3)/npoints2)
			avg_abs_diff(3)=avg_abs_diff(3)/npoints2
		end if
		if (splineRef(1)<0.and.splineRef(2)<0) then
			if (SD_diff(1)>SD_diff(2)) then
				n_skip_ref(1)=n_skip_ref(1)+1
			else
				n_skip_ref(2)=n_skip_ref(2)+1
			end if
		end if
		if (splineRef(1)/=0.and.splineRef(3)/=0.and.(.not.skip_ref(3))) then
	!		if (SD_diff(1)>SD_diff(3)) then
			if (SD_diff(1)>15d0*SD_diff(3)) then
				n_skip_ref(1)=n_skip_ref(1)+1
			else
				n_skip_ref(3)=n_skip_ref(3)+1
			end if
		end if
		if (splineRef(2)/=0.and.splineRef(3)/=0.and.(.not.skip_ref(3))) then
	!		if (SD_diff(2)>SD_diff(3)) then
			if (SD_diff(2)>15d0*SD_diff(3)) then
				n_skip_ref(2)=n_skip_ref(2)+1
			else
				n_skip_ref(3)=n_skip_ref(3)+1
			end if
		end if
	end do
	if (splineRef(1)<0.and.splineRef(2)<0) then
		if (n_skip_ref(1)>n_skip_ref(2)) then
			skip_ref(1)=.true.
		else
			skip_ref(2)=.true.
		end if
	end if
	if (splineRef(1)/=0.and.(.not.skip_ref(1)).and.splineRef(3)/=0.and.(.not.skip_ref(3))) then
		if (n_skip_ref(1)>n_skip_ref(3)) then
			skip_ref(1)=.true.
		else
			skip_ref(3)=.true.
		end if
	end if
	if (splineRef(2)/=0.and.(.not.skip_ref(2)).and.splineRef(3)/=0.and.(.not.skip_ref(3))) then
		if (n_skip_ref(2)>n_skip_ref(3)) then
			skip_ref(2)=.true.
		else
			skip_ref(3)=.true.
		end if
	end if
end if

splineInt_min_tmp=splineInt_min
splineInt_max_tmp=splineInt_max
nSplineKnots_max_tmp=nSplineKnots_max
if (ifirst4>0.and.nSplineKnots_max>=0.and.(.not.inflectionFound).and.relCorrRangeMax(1)>=0d0.and.relCorrRangeMax(2)>=0d0) then
	j=npoints+1
	relCorrMax=0d0
	do n=1,npoints
		if (dcs_count(n)==0.and.j>npoints) j=n
		relCorrAvg=0d0
		do i=1,nValidShifts
			relCorrAvg=relCorrAvg+dabs(relCorr(validShift(i),n))
		end do
		relCorrAvg=relCorrAvg/nValidShifts
		if (relCorrAvg>relCorrMax) relCorrMax=relCorrAvg
	end do
	if (j>=min0(npoints+1,ifirst4).and.relCorrMax<=dabs(relCorr_thr)) then ! extrapolation will be replaced by spline fitting at 0 <= theta <= 180 deg
		nThetaInt=1
		thetaLimit(1,1)=0d0
		thetaLimit(2,1)=180d0
		ifirst1_alt(1)=1
		ifirst2_alt(1)=npoints+1
		splineInt_min_tmp=min0(5,splineInt_min)
		splineInt_max_tmp=iabs(splineInt_max)
		nSplineKnots_max_tmp=62 ! no limitation
	end if
end if

nInfl2_max=0
!if (splineRef(3)/=0.and.(.not.skip_ref(3))) then ! in this case, the reference function may have one extra irregularity (at the start of the spline-fitting range of the original PW DCS, when |splineExt| > 1)
!	if (n_infl<=0) then ! if not, then the check for inflection has been already performed
!		s=validShift(nValidShifts)
!		wt_alt(s,1:npoints)=1d0
!		call InflectionCheck(ref(1:npoints,order(4)),theta,npoints,wt_alt(s,1:npoints),.false.,1,1,1d2,n_infl,-1d-3,ref(1:npoints,order(4)),max_min_ratio_thr,1,2,0)
!	end if
!	if (n_infl<=npoints) nInfl2_max=1
!end if

if (splineSF_wt>0) ref1_SF(1:npoints)=ref(1:npoints,2*splineSF_wt-1)

nSplInt_alt=nSplInt
splineIntRatio_alt(1:2)=splineIntRatio(1:2)
coef_alt(validShift(nValidShifts),-1:452,-1:450)=coef(-1:452,-1:450)
n_fitted_alt=n_fitted
SSE_wt_alt=SSE_wt
SSE_alt=SSE
spline_theta_alt(1:2)=spline_theta(1:2)
splineIntWidth_min_alt=splineIntWidth_min
splineIntWidth_max_alt=splineIntWidth_max
err_rms_alt(1:5)=err_rms(1:5)
err_max_alt(1:5)=err_max(1:5)
ifirst1_alt(iThetaInt)=ifirst1_new
ifirst2_alt(iThetaInt)=ifirst2_new

err_tot_min=-1d0
do iThetaInt=1,nThetaInt
	spline_theta_alt(1)=thetaLimit(1,iThetaInt)
	spline_theta_alt(2)=thetaLimit(2,iThetaInt)
	call GetElapsedTime(3,elapsed,elapsed_CPU)
	if (elapsed_CPU-timeOfCall>=5d0) then
		call SaveCurTime()
		if (timeOfCall==0d0) then
			print '(A)', 'Performing multiple angular spline fitting for various endpoints of the fitting interval...'
			msg=.true.
		end if
		write(6,'(F10.1,'' s: '',F8.3,'' <= theta <='',F8.3,'' deg  ('',i5,'' /'',i5,'' )'')') elapsed, spline_theta_alt(1), spline_theta_alt(2), iThetaInt, nThetaInt
		call AdjustStartTime()
		timeOfCall=elapsed_CPU
	end if
	do i=0,3
		if (splineRef(i)==0.or.skip_ref(i)) cycle
		i0=order(i+1)
		ref1(1:npoints)=ref(1:npoints,i0)
		nInfl2_max_=0
		if (i==3) nInfl2_max_=nInfl2_max ! in this case, the reference function may have one extra irregularity (at the start of the spline-fitting range of the original DCS, when splineExt < 0)
		do j=splineArg(1),splineArg(2)
			do k=spline_log(1),spline_log(2)
				splineLog=k
				if (nSplineKnots_max_tmp>=0) nKnots_alt=-1 ! else a fixed set of knots defined in /knotData/ will be used
				do v=1,nValidShifts
					s=validShift(v)
					dcs_alt(s,1:npoints)=dcs_bak(s,1:npoints)
					y_err_alt(s,1:npoints)=y_err_bak(s,1:npoints)
					wt_alt(s,1:npoints)=wt_bak(s,1:npoints)
				end do
				call SplineFitting(x(1:npoints,j),shift_k_max,nValidShifts,validShift,wt_alt(-shift_k_max:0,1:npoints),npoints,splineFit_wt,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,&
					n_splineIntRatio,splineLastIntRatio_thr,splineIntRatio_alt(1:2),splineInt_min_tmp,splineInt_max_tmp,nSplineKnots_max_tmp,j,k,minDeg_cos,maxDeg_cos,tol_spline,allowInflection,n_irreg,nInfl2_max_,ref1(1:npoints),theta(1:npoints),&
					dcs_alt(-shift_k_max:0,1:npoints),y_err_alt(-shift_k_max:0,1:npoints),nSplInt_alt,coef_alt(-shift_k_max:0,-1:452,-1:450),n_fitted_alt,SSE_wt_alt,SSE_alt,smallAngleExtrap,&
					splineIntWidth_min_alt,splineIntWidth_max_alt,ifirst1_alt(iThetaInt),ifirst2_alt(iThetaInt),ifirst3,ifirst4,max_min_ratio_thr,relErr_tol_spl_all(i),spline_theta_alt(1:2),ier)
				if (ier/=0) cycle
				do v=1,nValidShifts
					s=validShift(v)
					if (splineFit_wt>0) then
						do n=1,npoints
							if (wt_alt(s,n)/=0d0) wt_alt(s,n)=1d0
						end do
					else
						do n=1,npoints
							if (wt_alt(s,n)/=0d0) wt_alt(s,n)=1d0/avgRelErr_all(s)**2
						end do
					end if
				end do
				ref1(1:npoints)=1d0
				splineLog=0
				err_tot=dsqrt(TotalErr(shift_k_max,nValidShifts,validShift,npoints,ifirst1_alt(iThetaInt),ifirst2_alt(iThetaInt)-ifirst1_alt(iThetaInt),dcs_bak,&
					dcs_alt(-shift_k_max:0,1:npoints),y_err_alt(-shift_k_max:0,1:npoints),wt_alt(-shift_k_max:0,1:npoints),n_irreg,err_rms_alt(1:5),err_max_alt(1:5)))
				ref1(1:npoints)=ref(1:npoints,i0)
				if (err_tot_min<0d0.or.err_tot<err_tot_min) then
					err_tot_min=err_tot
					i_min=i
					j_min=j
					k_min=k
					dcs=dcs_alt(-shift_k_max:0,1:npoints)
					y_err=y_err_alt(-shift_k_max:0,1:npoints)
					wt=wt_alt(-shift_k_max:0,1:npoints)
					nSplInt=nSplInt_alt
					splineIntRatio(1:2)=splineIntRatio_alt(1:2)
					coef=coef_alt(validShift(nValidShifts),-1:452,-1:450)
					n_fitted=n_fitted_alt
					SSE_wt=SSE_wt_alt
					SSE=SSE_alt
					spline_theta(1:2)=spline_theta_alt(1:2)
					splineIntWidth_min=splineIntWidth_min_alt
					splineIntWidth_max=splineIntWidth_max_alt
					err_rms(1:5)=err_rms_alt(1:5)
					err_max(1:5)=err_max_alt(1:5)
					ifirst1_new=ifirst1_alt(iThetaInt)
					ifirst2_new=ifirst2_alt(iThetaInt)
					extrap=0
					if (ifirst1_new>1.or.ifirst2_new<=npoints) extrap=1
					nKnots=nKnots_alt
					knots(-1:452)=knots_alt(-1:452)
				end if
			end do
		end do
	end do
end do
nKnots_alt=nKnots
knots_alt(-1:452)=knots(-1:452)

spl_unc_wt=spl_unc_wt_bak
spl_res_wt=spl_res_wt_bak
spl_CS_wt=spl_CS_wt_bak
CS_=CS_bak
spl_fit_wt=spl_fit_wt_bak
spl_SF_wt=spl_SF_wt_bak
geom_avg=geom_avg_bak
main_dev_type=main_dev_type_bak
dev_cap_type=dev_cap_type_bak

if (err_tot_min<0d0) then
	if (stopOnErr) then
		print '(A)', 'Angular spline fitting error in BREMS_FIT.'
		print *
		stop
	end if
	extrap=-1
	return
end if
if (msg) then
	call SaveCurTime()
	print *
	call AdjustStartTime()
end if
dcs_bak(-shift_k_max:0,1:npoints)=dcs(-shift_k_max:0,1:npoints)
y_err_bak(-shift_k_max:0,1:npoints)=y_err(-shift_k_max:0,1:npoints)
wt_bak(-shift_k_max:0,1:npoints)=wt(-shift_k_max:0,1:npoints)
return
end

subroutine SplineFitting(x,shift_k_max,nValidShifts,validShift,wt,npoints,splineFit_wt,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,&
	n_splineIntRatio,splineLastIntRatio_thr,splineIntRatio,splineInt_min,splineInt_max,nSplineKnots_max,splineArg,splineLog,minDeg_cos,maxDeg_cos,tol_spline,allowInflection,n_irreg,nInfl2_max,ref,theta,dcs_fitted,y_err,nSplInt,coef,n_fitted,SSE_wt,SSE,&
	smallAngleExtrap,splineIntWidth_min,splineIntWidth_max,ifirst1,ifirst2,ifirst3,ifirst4,max_min_ratio_thr,relErr_tol_spl,spline_theta,ier)
! ifirst1 is the sequence number of the first point in the spline-fitting range.
! ifirst2 is the sequence number of the first point in the large-angle extrapolation range.
! ifirst3 is the sequence number of the first point in the range theta >= |spline_theta_max_thr|.
! ifirst4 is used as a switch, which can prevent large-angle extrapolation and check for an inflection (ifirst4=0).
use ieee_arithmetic
implicit none
external func,BasisFunctions2
integer npmax
parameter (npmax=50000)
integer shift_k_max,nValidShifts,validShift(nValidShifts),npoints,splineFit_wt,n_splineIntRatio(2),n_ratio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineArg,splineLog,minDeg_cos,maxDeg_cos,n_irreg,n_irreg_,nInfl2_max,nSplInt
integer ifirst,ifirst1,ifirst2,ifirst3,ifirst4,nStart,nSplInt_cur,nSplInt_prev,deg_cos,deg_cos_cur,splineInt,np_used,n_fitted,i,j,k,s,jmax,ier,n_infl,nParms
logical allowInflection,smallAngleExtrap,init,init_LinReg,init_wt
double precision x(npoints),y(-shift_k_max:0,npoints),y0(npmax),y_err0(npmax),wt(-shift_k_max:0,npoints),wt_TotalErr(-shift_k_max:0,npoints),ref(npoints),theta(npoints),spline_theta(2),spline_theta_(2),max_min_ratio_thr,relErr_tol_spl
double precision splineIntRatio1_thr,splineIntRatio1_thr_,splineIntRatio_min(2),splineIntRatio_max(2),splineLastIntRatio_thr,splineIntRatio(2),splineIntWidth_min,splineIntWidth_max,w,dcs_fitted(-shift_k_max:0,npoints),y_err(-shift_k_max:0,npoints),dcs_test(npoints)
double precision coef(-1:452,-1:450),coef_err(-1:452),y_appr(-shift_k_max:0,npoints),y_appr_err(-shift_k_max:0,npoints),SSE_wt,SSE,spline_avgRelErr,spline_avgRelErr_cur,avgRelErr,avgRelErr_min,avgRelErr_all(-shift_k_max:0)
double precision func,x_(1801),wt_(npmax),wt_TotalErr_(npmax),splineIntRatio_cur(2),spl_int_ratio(2,0:1001+1),spl_int_ratio2,delta(2),incr0(2),tol(2),rtol(2),tol_spline,fmin,TotalErr,err_rms(5),err_max(5),err,parms(1),sum_fact,maxAbsDev,maxRelDev
integer n_shifts,n_all,splineArg_,i_abs,i_rel
common /fitData_splRatio/ x_,y0,y_err0,wt_,wt_TotalErr_,spline_theta_,splineIntRatio1_thr_,nSplInt_cur,n_shifts,n_all,ifirst,np_used,splineArg_,n_irreg_,init
integer npoints_NC,np(2),n_reg,n_smallAngleFractEndpoint
parameter(npoints_NC=11)
double precision coef_NC(npoints_NC,2),d_theta(2),d_theta_ratio,DCS_integral,DCS_int,smallAngleFraction_final
common /DCS_int_data/ coef_NC,d_theta,np,n_reg
double precision t(1801)
double precision y_avg(npoints),wt_avg(npoints),y_avg_err(npoints),knots(-1:452),knots_cur(-1:452),y2(-1:452),secondDerivative(npoints),densityFunction(npoints),curDens
integer nKnots,nKnots_cur,start_knot,start_knot_cur
common /knotData/ knots,nKnots
if (splineArg==2) then
	if (maxDeg_cos==0) then
		ier=2
		return
	else if (minDeg_cos<3) then
		t(1:npoints)=(x(1:npoints)-x(ifirst1))/(x(ifirst2-1)-x(ifirst1))
	end if
end if
ier=0
np_used=ifirst2-ifirst1
if (n_reg==2.and.np(1)>1) d_theta_ratio=d_theta(2)/d_theta(1)
err=0d0
do j=1,nValidShifts
	k=validShift(j)
	if (splineFit_wt<0) then
		DCS_integral=DCS_int(dcs_fitted(k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.true.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
		avgRelErr_all(k)=DCS_int(y_err(k,1:npoints),np,n_reg,theta(1),d_theta,npoints_NC,coef_NC,.true.,.true.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)/DCS_integral
	end if
end do
if (err==0d0) err=1d0
do j=1,nValidShifts
	if (avgRelErr_all(validShift(j))==0d0) exit
end do
if (j<=nValidShifts) then
	do j=1,nValidShifts
		avgRelErr_all(validShift(j))=err
	end do
end if
if (splineIntRatio_min(1)<0d0) then
	y_avg(1:npoints)=0d0
	wt_avg(1:npoints)=0d0
end if
do j=1,nValidShifts
	k=validShift(j)
	do i=1,npoints
		if (wt(k,i)==0d0) then
			wt_TotalErr(k,i)=0d0
		else if (splineFit_wt>0) then
			wt_TotalErr(k,i)=1d0
		else
			wt_TotalErr(k,i)=1d0/avgRelErr_all(k)**2
		end if
		if (splineLog/=0) then
			y(k,i)=dlog(dcs_fitted(k,i)/ref(i))
			y_err(k,i)=dlog(1d0+dabs(y_err(k,i))/dcs_fitted(k,i)) ! relative uncertainty
		else
			y(k,i)=dcs_fitted(k,i)/ref(i)
			y_err(k,i)=dabs(y_err(k,i))/ref(i) ! absolute uncertainty
		end if
		if (ieee_is_nan(wt(k,i))) then
			if (iabs(splineFit_wt)==2) then
				wt(k,i)=1d0/y_err(k,i)**2
			else if (splineLog/=0) then
				wt(k,i)=1d0
			else
				wt(k,i)=1d0/y(k,i)**2
			end if
		end if
!		if (mod(i,4)/=1) wt(k,i)=-wt(k,i)
		if (n_reg==2.and.np(1)>1.and.i>=np(1)) wt(k,i)=d_theta_ratio*wt(k,i)
		if (splineIntRatio_min(1)<0d0.and.wt(k,i)/=0d0) then
			y_avg(i)=y_avg(i)+y(k,i)
			wt_avg(i)=wt_avg(i)+1d0
		end if
	end do
end do
w=spline_theta(2)-spline_theta(1)
if (nKnots<0) then
	if (splineIntRatio_min(1)<0d0) then
		do i=1,npoints
			if (wt_avg(i)/=0d0) then
				y_avg(i)=y_avg(i)/wt_avg(i)
				wt_avg(i)=1d0
			end if
		end do
		nSplInt=min0(max0(idnint((np_used-1)/(-splineIntRatio_min(1))),1),60)
		call SplineFit(theta,x,y_avg(1:npoints),wt_avg(1:npoints),.false.,y_avg_err(1:npoints),npoints,ifirst1,np_used,spline_theta,nSplInt,knots,nKnots,start_knot,splineIntRatio_min(1),0d0,&
			coef(-1:nSplInt+1,nSplInt),coef_err(-1:nSplInt+1),y_appr(0,1:npoints),y_appr_err(0,1:npoints),1,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
		if (ier/=0) return
		if (knots(nSplInt)<theta(npoints).and.splineLastIntRatio_thr>0d0) then
			if ((knots(nSplInt)-knots(nSplInt-1))/(theta(npoints)-knots(nSplInt))<splineLastIntRatio_thr) then
				ier=19
				return
			end if
		end if
		call spl(knots(start_knot:start_knot+nKnots-1),coef(start_knot:start_knot+nKnots-1,nSplInt),nKnots,0d0,0d0,y2)
		j=start_knot+nKnots-1
		do i=ifirst2-1,ifirst1,-1
			do while(j>start_knot.and.theta(i)<knots(j)+1d-12)
				j=j-1
			end do
			secondDerivative(i)=y2(j)+(y2(j+1)-y2(j))*(theta(i)-knots(j))/(knots(j+1)-knots(j))
		end do
		densityFunction(ifirst1)=0d0
		do i=ifirst1+1,ifirst2-1
			densityFunction(i)=densityFunction(i-1)+0.5d0*(dsqrt(dabs(secondDerivative(i-1)))+dsqrt(dabs(secondDerivative(i))))*(theta(i)-theta(i-1))
		end do
		do i=ifirst1+1,ifirst2-2
			densityFunction(i)=densityFunction(i)/densityFunction(ifirst2-1)
		end do
		densityFunction(ifirst2-1)=1d0
	else
		if (n_splineIntRatio(1)<0.or.n_splineIntRatio(2)<0) then
			x_(1:npoints)=x(1:npoints)
			if (nValidShifts*npoints>npmax) then
				print '(A)', 'Error in subroutine SplineFitting (called in in BREMS_FIT): the total number of data points in all valid shifts is too large.'
				print *
				stop
			end if
			k=1
			do j=1,nValidShifts
				do i=1,npoints
					y0(k)=y(validShift(j),i)
					y_err0(k)=y_err(validShift(j),i)
					wt_(k)=wt(validShift(j),i)
					wt_TotalErr_(k)=wt_TotalErr(validShift(j),i)
					k=k+1
				end do
			end do
			spline_theta_=spline_theta
			ifirst=ifirst1
			n_shifts=nValidShifts
			n_all=npoints
			splineArg_=splineArg
			n_irreg_=n_irreg
			incr0(1:2)=0.1d0
			tol(1:2)=tol_spline
			rtol(1:2)=0d0
			init=.true.
		end if
		splineIntRatio(1:2)=-1d0
		n_ratio(1:2)=iabs(n_splineIntRatio(1:2))
		spl_int_ratio(1:2,1)=splineIntRatio_min(1:2)
		do i=1,2
			if (n_ratio(i)>2) then
				delta(i)=dlog(splineIntRatio_max(i)/splineIntRatio_min(i))/(n_ratio(i)-1)
				do j=2,n_ratio(i)-1
					spl_int_ratio(i,j)=splineIntRatio_min(i)*dexp((j-1)*delta(i))
				end do
			end if
			if (n_ratio(i)>1) spl_int_ratio(i,n_ratio(i))=splineIntRatio_max(i)
		end do
		if (n_ratio(2)==0) spl_int_ratio(2,1)=0d0
	end if
	nSplInt=-1
	splineInt=iabs(splineInt_max)+1
	nSplInt_cur=0
	if (splineArg==2) deg_cos_cur=minDeg_cos-1
	do while(splineInt>splineInt_min.or.nSplInt_cur==1.and.splineArg==2.and.deg_cos_cur<maxDeg_cos)
		nSplInt_prev=nSplInt_cur
		if (nSplInt_prev/=1.or.splineArg/=2.or.deg_cos_cur==maxDeg_cos) then
			splineInt=min(idnint(w/(nSplInt_cur+1)),splineInt-1)
			if (splineInt<splineInt_min) splineInt=splineInt_min
			nSplInt_cur=max0(idnint(w/splineInt),1)
			if (nSplInt_cur>=nSplineKnots_max.or.nSplInt_cur==nSplInt_prev.or.nSplInt_cur>1.and.splineArg==2.and.maxDeg_cos<3) exit
		end if
		if (nSplInt_cur==1.and.splineArg==2.and.deg_cos_cur<maxDeg_cos) deg_cos_cur=deg_cos_cur+1
		if (splineIntRatio_min(1)<0d0) then
			knots_cur(0)=spline_theta(1)
			j=ifirst1
			do i=1,nSplInt_cur-1
				curDens=dble(i)/nSplInt_cur
				do while(densityFunction(j)<curDens)
					j=j+1
				end do
				knots_cur(i)=theta(j-1)+(theta(j)-theta(j-1))*(curDens-densityFunction(j-1))/(densityFunction(j)-densityFunction(j-1))
			end do
			knots_cur(nSplInt_cur)=spline_theta(2)
		else
			jmax=n_ratio(2)
			if (nSplInt_cur<3.or.n_ratio(2)==0) then
				jmax=1
				splineIntRatio_cur(2)=0d0
			end if
			if (nSplInt_cur==1) then
				if (splineArg==3.and.spline_theta(1)==0d0) goto 1
				splineIntRatio_cur(1)=1d0
			else if (n_ratio(1)>1.or.jmax>1) then
				avgRelErr_min=-1d0
				do i=1,n_ratio(1)
					if (spl_int_ratio(1,i)<splineIntRatio1_thr) cycle
					do j=1,jmax
						spl_int_ratio2=spl_int_ratio(2,j)
						if (nSplInt_cur==2) spl_int_ratio2=0d0
						do k=1,nValidShifts
							s=validShift(k)
							call SplineFit(theta,x,y(s,1:npoints),wt(s,1:npoints),.true.,y_err(s,1:npoints),npoints,ifirst1,np_used,spline_theta,nSplInt_cur,knots_cur,nKnots_cur,start_knot_cur,spl_int_ratio(1,i),spl_int_ratio2,&
								coef(-1:nSplInt_cur+1,nSplInt_cur),coef_err(-1:nSplInt_cur+1),y_appr(s,1:npoints),y_appr_err(s,1:npoints),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
							if (ier/=0) exit
							if (knots_cur(nSplInt_cur)<theta(npoints).and.splineLastIntRatio_thr>0d0) then
								if ((knots_cur(nSplInt_cur)-knots_cur(nSplInt_cur-1))/(theta(npoints)-knots_cur(nSplInt_cur))<splineLastIntRatio_thr) then
									ier=19
									exit
								end if
							end if
						end do
						if (ier/=0) cycle
						avgRelErr=TotalErr(shift_k_max,nValidShifts,validShift,npoints,ifirst1,np_used,y,y_appr,y_appr_err,wt_TotalErr,n_irreg,err_rms,err_max)
						if (ieee_is_nan(avgRelErr).or.avgRelErr<0d0.or.err_rms(3)<0d0) cycle
						if (avgRelErr_min<0d0.or.avgRelErr<avgRelErr_min) then
							avgRelErr_min=avgRelErr
							splineIntRatio_cur(1)=spl_int_ratio(1,i)
							splineIntRatio_cur(2)=spl_int_ratio2
						end if
					end do
				end do
				if (avgRelErr_min<0d0) goto 1
			else
				splineIntRatio_cur(1:2)=splineIntRatio_min(1:2)
				if (nSplInt_cur<3.or.n_ratio(2)==0) splineIntRatio_cur(2)=0d0
			end if
			if (nSplInt_cur>1.and.n_splineIntRatio(1)<0) then
				if (splineIntRatio_cur(1)<splineIntRatio1_thr) then
					ier=17
					goto 1
				end if
				if (splineIntRatio1_thr>0d0) then
					spl_int_ratio(1,0)=dsqrt(dlog(splineIntRatio_cur(1)/splineIntRatio1_thr))
				else
					spl_int_ratio(1,0)=dlog(splineIntRatio_cur(1))
				end if
				if (splineIntRatio_cur(2)>0d0) then
					spl_int_ratio(2,0)=dlog(splineIntRatio_cur(2))
				else
					spl_int_ratio(2,0)=ieee_value(spl_int_ratio(2,0),ieee_negative_inf)
				end if
				splineIntRatio1_thr_=splineIntRatio1_thr
				nParms=2
				if (n_splineIntRatio(2)>=0.or.nSplInt_cur==2) nParms=1
				call simplex(func,spl_int_ratio(1:2,0),incr0,nParms,2,tol,rtol,fmin,1,ier)
				if (ier<0.or.ier>1) goto 1
				splineIntRatio_cur(1:2)=dexp(spl_int_ratio(1:2,0))
			end if
		end if
		do k=1,nValidShifts
			s=validShift(k)
			if (nSplInt_cur==1.and.splineArg==2.and.deg_cos_cur<3) then
				init_LinReg=.true.
				call LinReg(t(1:npoints),y(s,1:npoints),wt(s,1:npoints),.true.,y_err(s,1:npoints),npoints,ifirst1,np_used,deg_cos_cur+1,5,BasisFunctions2,1,parms,.false.,sum_fact,coef(-1:deg_cos_cur-1,deg_cos_cur-2),coef_err(-1:deg_cos_cur-1),&
					y_appr(s,1:npoints),y_appr_err(s,1:npoints),n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
				knots_cur(0:1)=spline_theta(1:2)
				splineIntWidth_min=w
				splineIntWidth_max=w
			else if (splineIntRatio_min(1)<0d0) then
				call SplineFit(theta,x,y(s,1:npoints),wt(s,1:npoints),.true.,y_err(s,1:npoints),npoints,ifirst1,-np_used,spline_theta,nSplInt_cur,knots_cur,nKnots_cur,start_knot_cur,0d0,0d0,&
					coef(-1:nSplInt_cur+1,nSplInt_cur),coef_err(-1:nSplInt_cur+1),y_appr(s,1:npoints),y_appr_err(s,1:npoints),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
			else
				call SplineFit(theta,x,y(s,1:npoints),wt(s,1:npoints),.true.,y_err(s,1:npoints),npoints,ifirst1,np_used,spline_theta,nSplInt_cur,knots_cur,nKnots_cur,start_knot_cur,splineIntRatio_cur(1),splineIntRatio_cur(2),&
					coef(-1:nSplInt_cur+1,nSplInt_cur),coef_err(-1:nSplInt_cur+1),y_appr(s,1:npoints),y_appr_err(s,1:npoints),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
			end if
			if (ier/=0) exit
			if (knots_cur(nSplInt_cur)<theta(npoints).and.splineLastIntRatio_thr>0d0) then
				if ((knots_cur(nSplInt_cur)-knots_cur(nSplInt_cur-1))/(theta(npoints)-knots_cur(nSplInt_cur))<splineLastIntRatio_thr) then
					ier=19
					exit
				end if
			end if
		end do
		if (ier/=0) goto 1
		do j=1,nValidShifts
			k=validShift(j)
			if (splineLog/=0) then
				do i=1,npoints
					dcs_test(i)=dexp(y_appr(k,i))*ref(i)
				end do
			else
				do i=1,npoints
					if (y_appr(k,i)<=0d0) exit
					dcs_test(i)=y_appr(k,i)*ref(i)
				end do
				if (i<=npoints) exit ! a negative or zero value of the DCS has been found
			end if
			if ((.not.allowInflection).and.ifirst4/=0) then
				call InflectionCheck(dcs_test(1:npoints),theta,npoints,wt(k,1:npoints),.false.,1,1,1d2,n_infl,-relErr_tol_spl,dcs_test(1:npoints),max_min_ratio_thr,1+nInfl2_max,2+nInfl2_max,nInfl2_max)
			else
				call InflectionCheck(dcs_test(1:npoints),theta,npoints,wt(k,1:npoints),.false.,1,1,1d2,n_infl,-relErr_tol_spl,dcs_test(1:npoints),0d0,2+nInfl2_max,3+nInfl2_max,nInfl2_max)
			end if
			if (n_infl<=npoints) exit ! an extra inflection point has been found, or the DCS has a maximum at theta > 100 deg
		end do
		if (j<=nValidShifts) goto 1
		spline_avgRelErr_cur=TotalErr(shift_k_max,nValidShifts,validShift,npoints,ifirst1,np_used,y,y_appr,y_appr_err,wt_TotalErr,n_irreg,err_rms,err_max)
		if (ieee_is_nan(spline_avgRelErr_cur).or.spline_avgRelErr_cur<0d0.or.err_rms(3)<0d0) goto 1
		if (nSplInt<0.or.spline_avgRelErr_cur<spline_avgRelErr) then
			spline_avgRelErr=spline_avgRelErr_cur
			nSplInt=nSplInt_cur
			deg_cos=deg_cos_cur
			if (splineIntRatio_min(1)<0d0) then
				splineIntRatio(1)=splineIntRatio_min(1)
				splineIntRatio(2)=0d0
			else
				splineIntRatio(1:2)=splineIntRatio_cur(1:2)
			end if
			knots(0:nSplInt)=knots_cur(0:nSplInt)
			nKnots=nKnots_cur
			start_knot=start_knot_cur
		end if
		1 continue
		if (splineInt_max<0.and.nSplInt>0.and.(splineArg/=2.or.deg_cos_cur==maxDeg_cos)) exit
	end do
	if (nSplInt<0) then
		ier=2
		return
	end if
else ! use a fixed set of knots defined in /knotData/
	if (nKnots<2) then
		if (splineArg/=2) then
			ier=3
			return
		end if
		nSplInt=1
		deg_cos=nKnots+1
	else
		nSplInt=nKnots-1
		deg_cos=3
		if (splineIntRatio_min(1)>=0d0) np_used=-np_used
	end if
	if (knots(0)/=spline_theta(1).or.knots(nSplInt)/=spline_theta(2)) then
		ier=20
		return
	end if
end if
do j=1,nValidShifts
	k=validShift(j)
	if (nSplInt==1.and.splineArg==2.and.deg_cos<3) then
		init_LinReg=.true.
		call LinReg(t(1:npoints),y(k,1:npoints),wt(k,1:npoints),.true.,y_err(k,1:npoints),npoints,ifirst1,np_used,deg_cos+1,5,BasisFunctions2,1,parms,.false.,sum_fact,coef(-1:deg_cos-1,deg_cos-2),coef_err(-1:deg_cos-1),&
			y_appr(k,1:npoints),y_appr_err(k,1:npoints),n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
		knots(0)=spline_theta(1)
		knots(1)=spline_theta(2)
		splineIntWidth_min=w
		splineIntWidth_max=w
	else if (splineIntRatio_min(1)<0d0) then
		call SplineFit(theta,x,y(k,1:npoints),wt(k,1:npoints),.true.,y_err(k,1:npoints),npoints,ifirst1,-np_used,spline_theta,nSplInt,knots,nKnots,start_knot,0d0,0d0,&
			coef(-1:nSplInt+1,nSplInt),coef_err(-1:nSplInt+1),y_appr(k,1:npoints),y_appr_err(k,1:npoints),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
	else
		call SplineFit(theta,x,y(k,1:npoints),wt(k,1:npoints),.true.,y_err(k,1:npoints),npoints,ifirst1,np_used,spline_theta,nSplInt,knots,nKnots,start_knot,splineIntRatio(1),splineIntRatio(2),&
			coef(-1:nSplInt+1,nSplInt),coef_err(-1:nSplInt+1),y_appr(k,1:npoints),y_appr_err(k,1:npoints),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
	end if
	if (ier/=0) exit
	if (knots(nSplInt)<theta(npoints).and.splineLastIntRatio_thr>0d0) then
		if ((knots(nSplInt)-knots(nSplInt-1))/(theta(npoints)-knots(nSplInt))<splineLastIntRatio_thr) then
			ier=19
			exit
		end if
	end if
end do
if (nSplInt==1.and.splineArg==2.and.deg_cos<3) nSplInt=deg_cos-2
nKnots=nSplInt+1
if (ier/=0) return
nStart=1
if (.not.smallAngleExtrap) nStart=ifirst1
do j=1,nValidShifts
	k=validShift(j)
	if (splineLog/=0) then
		dcs_fitted(k,nStart:npoints)=dexp(y_appr(k,nStart:npoints))*ref(nStart:npoints)
		y_err(k,nStart:npoints)=y_appr_err(k,nStart:npoints)*dcs_fitted(k,nStart:npoints)
	else
		dcs_fitted(k,nStart:npoints)=y_appr(k,nStart:npoints)*ref(nStart:npoints)
		y_err(k,nStart:npoints)=y_appr_err(k,nStart:npoints)*ref(nStart:npoints)
	end if
end do
return
end

subroutine SplineFit(theta,x,y,wt,use_y_err,y_err,n_all,n_start,n0,spline_theta,nInt0,knots0,nKnots,start_knot0,splineIntRatio1,splineIntRatio2,s,err,y_appr,y_appr_err,splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
implicit none
external BasisFunctions,BasisFunctions0_QP
integer n_all,n_start,n_end,n0,n,nInt0,nInt,n_fitted,i,j,m,splineArg,ier,n_start1(0:449),n_end1(0:449)
integer nKnots,start_knot,start_knot0,end_knot,nVars,start_var,end_var
double precision theta(n_all),x(n_all),y_err(n_all),y(*),wt(*),knots0(-1:452),spline_theta(2),splineIntRatio1,splineIntRatio2,s(-1:nInt0+1),err(-1:nInt0+1),y_appr(*),y_appr_err(*),exp_a,b,c
double precision w,knots(-1:452),tx(1801),h(-1:451),der(-1:452,-1:452),dummy(1),sum_fact,splineIntWidth_min,splineIntWidth_max,splineIntWidth,SSE_wt,SSE,maxAbsDev,maxRelDev,r
double precision :: pi=3.1415926535897932384626433832795d0
integer jx(1801),i_min,i_abs,i_rel
integer :: n_min1=4,count
common /basis/ h,der,tx,jx,start_knot,start_var
double precision np_avg,np_tot
logical use_y_err,init_LinReg,init_wt
ier=0
n=iabs(n0)
n_end=n_start+n-1
nInt=nInt0
m=nInt+1
if (n0>0) then
	knots(0)=spline_theta(1)
else ! use the specified set of knots
	if (knots0(0)/=spline_theta(1).or.knots0(nInt)/=spline_theta(2)) then
		ier=20
		return
	end if
	knots(0:nInt)=knots0(0:nInt)
end if
if (n0<=0.or.splineIntRatio1<0d0) then
	if (n0>0) then ! calculate the knots so that there is approximately equal number of points inside each inter-knot interval
		nInt=min0(max0(idnint((n-1)/(-splineIntRatio1)),1),60)
		np_avg=(n-1)/dble(nInt) ! average number of points inside one inter-knot interval
	end if
	do i=1,nInt
		if (n0>0) then
			np_tot=n_start+i*np_avg
			knots(i)=theta(idnint(n_start+i*np_avg))
		end if
		splineIntWidth=knots(i)-knots(i-1)
		if (i==1) then
			splineIntWidth_min=splineIntWidth
			splineIntWidth_max=splineIntWidth
		else if (splineIntWidth<splineIntWidth_min) then
			splineIntWidth_min=splineIntWidth
		else if (splineIntWidth>splineIntWidth_max) then
			splineIntWidth_max=splineIntWidth
		end if
	end do
else if (nInt<3.or.splineIntRatio2<=0d0) then
	if (dabs(splineIntRatio1-1d0)<1d-14.or.nInt==1) then
		w=(spline_theta(2)-spline_theta(1))/nInt
		do i=1,nInt-1
			knots(i)=spline_theta(1)+i*w
		end do
	else
		r=splineIntRatio1**(1d0/(nInt-1)) ! ratio of the widths of two consecutive intervals
		w=(spline_theta(2)-spline_theta(1))*(1d0-r)/(1d0-r**nInt) ! width of the first interval
		knots(1)=spline_theta(1)+w
		do i=2,nInt-1
			w=w*r
			knots(i)=knots(i-1)+w
		end do
	end if
	knots(nInt)=spline_theta(2)
	if (splineIntRatio1>=1d0) then
		splineIntWidth_min=knots(1)-spline_theta(1)
		splineIntWidth_max=spline_theta(2)-knots(nInt-1)
	else
		splineIntWidth_min=spline_theta(2)-knots(nInt-1)
		splineIntWidth_max=knots(1)-spline_theta(1)
	end if
else
	b=dlog(splineIntRatio1)/(nInt-1)
	c=dlog(splineIntRatio2/splineIntRatio1)/(2*(nInt-1)**2)
	knots(1)=1d0
	splineIntWidth_min=1d0
	splineIntWidth_max=1d0
	do i=1,nInt-1
		splineIntWidth=dexp(b*i+c*i*i)
		if (splineIntWidth>splineIntWidth_max) then
			splineIntWidth_max=splineIntWidth
		else if (splineIntWidth<splineIntWidth_min) then
			splineIntWidth_min=splineIntWidth
		end if
		knots(i+1)=knots(i)+splineIntWidth
	end do
	exp_a=(spline_theta(2)-spline_theta(1))/knots(nInt)
	splineIntWidth_max=exp_a*splineIntWidth_max
	splineIntWidth_min=exp_a*splineIntWidth_min
	do i=1,nInt-1
		knots(i)=spline_theta(1)+exp_a*knots(i)
	end do
	knots(nInt)=spline_theta(2)
end if
j=0
jx(n_start)=0
n_start1(0)=n_start
do i=n_start+1,n_end
	if (j<nInt-1) then
		do while(theta(i)>knots(j+1)*(1d0+1d-14))
			n_end1(j)=i-1
			j=j+1
			n_start1(j)=i
		end do
	end if
	jx(i)=j
end do
n_end1(nInt-1)=n_end
if (n_min1>0) then
	do j=0,nInt-1
		count=0
		do i=n_start1(j),n_end1(j)
			if (wt(i)<=0d0) cycle
			count=count+1
			if (count==n_min1) exit
		end do
		if (i>n_end1(j)) then
			ier=-7
			return
		end if
	end do
end if
start_knot=0
end_knot=nInt
nKnots=m
if (splineArg==1) then
	knots(-1)=0d0
	knots(m)=18d1
	if (spline_theta(1)>1d-14) then
		nKnots=nKnots+1
		start_knot=-1
	end if
	if (spline_theta(2)<18d1*(1d0-1d-14)) then
		nKnots=nKnots+1
		end_knot=m
	end if
	knots0(start_knot:end_knot)=knots(start_knot:end_knot)
	do i=start_knot,end_knot
		knots(i)=knots(i)/18d1*pi
	end do
	i_min=start_knot
	if (n_start>1) jx(1:n_start-1)=-1
	if (n_end<n_all) jx(n_end+1:n_all)=nInt
else if (splineArg==2) then
	knots0(start_knot:end_knot)=knots(start_knot:end_knot)
	do i=0,nInt
		knots(i)=-dcos(knots(i)/18d1*pi)
	end do
	i_min=0
	if (n_start>1) jx(1:n_start-1)=0
	if (n_end<n_all) jx(n_end+1:n_all)=nInt-1
else
	if (knots(0)/=0d0) then
		start_knot=-1
		knots(-1)=0d0
		nKnots=nKnots+1
	end if
	knots0(start_knot:end_knot)=knots(start_knot:end_knot)
	h(start_knot)=-knots(start_knot+1)/18d1*pi
	i_min=start_knot+1
	do i=i_min,nInt
		if (knots(i)>=1d-2) then
			knots(i)=dlog(0.5d0*(1d0-dcos(knots(i)/18d1*pi)))
		else
			knots(i)=dlog(0.25d0*(knots(i)/18d1*pi)**2)
		end if
	end do
	if (n_start>1) jx(1:n_start-1)=start_knot
	if (n_end<n_all) jx(n_end+1:n_all)=nInt-1
end if
do i=i_min,end_knot-1
	h(i)=knots(i+1)-knots(i)
end do
i_min=1
if (splineArg==3) then
	if (knots(0)/=0d0) then
		do i=1,n_start-1
			tx(i)=theta(i)/18d1*pi/(-h(-1))
		end do
		i_min=n_start
	else
		do i=1,n_end1(0)
			tx(i)=theta(i)/18d1*pi/(-h(0))
		end do
		i_min=n_end1(0)+1
	end if
end if
do i=i_min,n_all
	tx(i)=(x(i)-knots(jx(i)))/h(jx(i))
end do
if (splineArg==1) then
	start_var=start_knot ! the first derivative at theta = 0 is not adjustable (it is zero)
	end_var=end_knot ! the first derivative at theta = 180deg is not adjustable (it is zero)
	nVars=nKnots
else if (splineArg==2) then
	start_var=-1 ! corresponds to the first derivative at theta = theta_min
	end_var=m ! corresponds to the first derivative at theta = theta_max
	nVars=m+2 ! values of the spline at the m knots and the values of the first derivative at the two endpoints
else ! splineArg==3
	start_var=start_knot ! the first derivative at theta = 0 is not adjustable (it is zero)
	end_var=m ! corresponds to the first derivative at theta = theta_max
	nVars=nKnots+1 ! values of the spline at the knots and the first derivative at theta = theta_max
end if
start_knot0=start_knot
call Derivatives(h,start_knot,end_knot,start_var,end_var,der)
init_LinReg=.true.
call LinReg(x,y,wt,use_y_err,y_err,n_all,n_start,n,nVars,5,BasisFunctions,1,dummy,.false.,sum_fact,s(start_var:end_var),err(start_var:end_var),&
	y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
!							wt_lo(1:n_all)=0d0
!							call LinReg_QP(x,y,wt,wt_lo,use_y_err,y_err,n_all,n_start,n,nVars,5,BasisFunctions0_QP,1,dummy,.false.,sum_fact,s(start_var:end_var),s_lo(start_var:end_var),err(start_var:end_var),&
!								y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.true.,.true.,.false.,init_LinReg,init_wt,ier)
return
end

double precision function func(ln_splineIntRatio)
use ieee_arithmetic
implicit none
integer npmax
parameter (npmax=50000)
integer splineArg,n_infl,ier,n_shifts,n_all,n_start,n,nInt,n_fitted,i,nKnots,start_knot
double precision ln_splineIntRatio(2),splineIntRatio(2),splineIntRatio1_thr,spline_theta(2),theta(1801),x(1801),y0(npmax),y_err0(npmax),wt_(npmax),wt_TotalErr_(npmax)
double precision, allocatable, save :: y(:,:),wt(:,:),wt_TotalErr(:,:),y_appr(:,:),y_appr_err(:,:)
integer, save :: shiftNum(1001)
double precision s(-1:452),err(-1:452),splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,knots(-1:452),TotalErr,err_rms(5),err_max(5)
logical init
common /th/ theta
common /fitData_splRatio/ x,y0,y_err0,wt_,wt_TotalErr_,spline_theta,splineIntRatio1_thr,nInt,n_shifts,n_all,n_start,n,splineArg,n_infl,init
if (init.and.allocated(y)) deallocate(y,wt,wt_TotalErr,y_appr,y_appr_err)
if (.not.allocated(y)) then
	allocate(y(-n_shifts+1:0,n_all))
	allocate(wt(-n_shifts+1:0,n_all))
	allocate(wt_TotalErr(-n_shifts+1:0,n_all))
	allocate(y_appr(-n_shifts+1:0,n_all))
	allocate(y_appr_err(-n_shifts+1:0,n_all))
	do i=1,n_shifts
		shiftNum(i)=-n_shifts+i
		y(shiftNum(i),1:n_all)=y0((i-1)*n_all+1:i*n_all)
		wt(shiftNum(i),1:n_all)=wt_((i-1)*n_all+1:i*n_all)
		wt_TotalErr(shiftNum(i),1:n_all)=wt_TotalErr_((i-1)*n_all+1:i*n_all)
	end do
end if
init=.false.
if (splineIntRatio1_thr>0d0) then
	splineIntRatio(1)=splineIntRatio1_thr*dexp(ln_splineIntRatio(1)**2)
else
	splineIntRatio(1)=dexp(ln_splineIntRatio(1))
end if
if (ieee_is_finite(ln_splineIntRatio(2))) then
	splineIntRatio(2)=dexp(ln_splineIntRatio(2))
else
	splineIntRatio(2)=0d0
end if
do i=1,n_shifts
	call SplineFit(theta,x,y0((i-1)*n_all+1:i*n_all),wt_((i-1)*n_all+1:i*n_all),.true.,y_err0((i-1)*n_all+1:i*n_all),n_all,n_start,n,spline_theta,nInt,knots,nKnots,start_knot,splineIntRatio(1),splineIntRatio(2),s(-1:nInt+1),err(-1:nInt+1),&
		y_appr(shiftNum(i),1:n_all),y_appr_err(shiftNum(i),1:n_all),splineArg,n_fitted,splineIntWidth_min,splineIntWidth_max,SSE_wt,SSE,ier)
	if (ier/=0) then
		func=ieee_value(func,ieee_signaling_nan)
		return
	end if
end do
func=TotalErr(n_shifts-1,n_shifts,shiftNum,n_all,n_start,n,y,y_appr,y_appr_err,wt_TotalErr,n_infl,err_rms,err_max)
return
end

double precision function TotalErr(shift_k_max,nValidShifts,validShift,n_all,n_start,n,y,y_appr,y_appr_err,wt,n_infl,err_rms,err_max)
implicit none
integer shift_k_max,nValidShifts,validShift(nValidShifts),n_all,n_start,n,n_infl,i,j,s,splineLog,splineFit_wt,n_smallAngleFractEndpoint,n_fitted
double precision y(-shift_k_max:0,n_all),y_err(-shift_k_max:0,n_all),y_appr(-shift_k_max:0,n_all),y_appr_err(-shift_k_max:0,n_all),wt(-shift_k_max:0,n_all),y0(-shift_k_max:0,n_all),err,theta(1801),ref(1801),ref_SF(1801),smallAngleFraction_final,CS
integer splineDiff_wt,splineUnc_wt,splineRes_wt,splineCS_wt,splineSF_wt,geomAvg,mainDevType,devCapType
double precision err_rms(5),err_max(5),wt_norm(1801),wt_norm2(1801),y_avg,Tot_err,wt_reg,wt_reg_norm
integer npoints_NC,np(2),n_reg
parameter(npoints_NC=11)
double precision coef_NC(npoints_NC,2),d_theta(2),DCS_integral(1001),DCS_int
double precision, allocatable, save :: dcs_fitted(:,:)
integer, save :: shift_k_max_bak,n_all_bak
common /th/ theta
common /ref_spl/ ref,ref_SF,CS,splineDiff_wt,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,splineLog,splineFit_wt,splineSF_wt
common /DCS_int_data/ coef_NC,d_theta,np,n_reg
if (allocated(dcs_fitted).and.(shift_k_max/=shift_k_max_bak.or.n_all/=n_all_bak)) deallocate(dcs_fitted)
if (.not.allocated(dcs_fitted)) then
	allocate(dcs_fitted(-shift_k_max:0,n_all))
	shift_k_max_bak=shift_k_max
	n_all_bak=n_all
end if
do j=1,nValidShifts
	s=validShift(j)
	if (splineLog/=0) then
		y0(s,1:n_all)=dexp(y(s,1:n_all))*ref(1:n_all)
		dcs_fitted(s,1:n_all)=dexp(y_appr(s,1:n_all))*ref(1:n_all)
		y_err(s,1:n_all)=y_appr_err(s,1:n_all)*dcs_fitted(s,1:n_all)
	else
		y0(s,1:n_all)=y(s,1:n_all)*ref(1:n_all)
		dcs_fitted(s,1:n_all)=y_appr(s,1:n_all)*ref(1:n_all)
		y_err(s,1:n_all)=y_appr_err(s,1:n_all)*ref(1:n_all)
	end if
end do

wt_reg=1d0
if (n_reg==2.and.np(1)>1) wt_reg=d_theta(2)/d_theta(1)

err_max(1)=0d0
err_rms(1)=0d0
if (nValidShifts>1) then ! calculate the r.m.s. and maximum relative differences between the spline-fitted values corresponding to different shifts and the average spline-fitted value
	wt_reg_norm=0d0
	do i=1,n_all
		y_avg=0d0
		wt_norm(i)=0d0
		wt_norm2(i)=0d0
		do j=1,nValidShifts
			s=validShift(j)
			y_avg=y_avg+dcs_fitted(s,i)
			wt_norm(i)=wt_norm(i)+dabs(wt(s,i))
			wt_norm2(i)=wt_norm2(i)+wt(s,i)**2
		end do
		if (wt_norm(i)/=0d0) then
			wt_norm(i)=1d0/wt_norm(i)
			wt_norm2(i)=1d0/wt_norm2(i)
		end if
		y_avg=y_avg/nValidShifts
		err=0d0
		do j=1,nValidShifts
			err=err+(dcs_fitted(validShift(j),i)/y_avg-1d0)**2
		end do
		err=err/nValidShifts
		if (n_reg==1.or.i<np(1)) then
			err_rms(1)=err_rms(1)+err
			wt_reg_norm=wt_reg_norm+1d0
		else
			err_rms(1)=err_rms(1)+wt_reg*err
			wt_reg_norm=wt_reg_norm+wt_reg
		end if
		err=dsqrt(err)
		if (err>err_max(1)) err_max(1)=err
	end do
	err_rms(1)=dsqrt(err_rms(1)/wt_reg_norm)
else
	s=validShift(1)
	do i=n_start,n_all
		wt_norm(i)=0d0
		wt_norm2(i)=0d0
		if (wt(s,i)==0d0) cycle
		wt_norm(i)=1d0/dabs(wt(s,i))
		wt_norm2(i)=1d0/wt(s,i)**2
	end do
end if

err_max(2)=0d0
err_rms(2)=0d0
wt_reg_norm=0d0
do i=1,n_all ! calculate the r.m.s. and maximum estimates of the relative uncertainty
	err=0d0
	do j=1,nValidShifts
		s=validShift(j)
		err=err+(y_err(s,i)/dcs_fitted(s,i))**2
	end do
	err=err/nValidShifts
	if (n_reg==1.or.i<np(1)) then
		err_rms(2)=err_rms(2)+err
		wt_reg_norm=wt_reg_norm+1d0
	else
		err_rms(2)=err_rms(2)+wt_reg*err
		wt_reg_norm=wt_reg_norm+wt_reg
	end if
	err=dsqrt(err)
	if (err>err_max(2)) err_max(2)=err
end do
err_rms(2)=dsqrt(err_rms(2)/wt_reg_norm)

err_max(3)=0d0
err_rms(3)=0d0
wt_reg_norm=0d0
n_fitted=0
do i=n_start,n_start+n-1 ! calculate the r.m.s. and maximum estimates of the relative deviations of the spline-fitted values from the original values inside the angular spline-fitting interval
	if (wt_norm(i)==0d0) cycle
	err=0d0
	do j=1,nValidShifts
		s=validShift(j)
		if (wt(s,i)/=0d0) err=err+(wt(s,i)*(dcs_fitted(s,i)/y0(s,i)-1d0))**2
	end do
	err=err*wt_norm2(i)
	if (n_reg==1.or.i<np(1)) then
		err_rms(3)=err_rms(3)+err
		wt_reg_norm=wt_reg_norm+1d0
	else
		err_rms(3)=err_rms(3)+wt_reg*err
		wt_reg_norm=wt_reg_norm+wt_reg
	end if
	err=dsqrt(err)
	if (err>err_max(3)) err_max(3)=err
	n_fitted=n_fitted+1
end do
err_rms(3)=dsqrt(err_rms(3)/wt_reg_norm)
s=validShift(nValidShifts)
do i=n_infl,n_all ! check for intersection in the large-angle extrapolation range
	if (dcs_fitted(s,i)>y0(s,i)) exit
end do
if (i<=n_all) err_rms(3)=-err_rms(3) ! a negative value of err_rms(3) indicates a positive value of dcs_fitted - y0 in the large-angle extrapolation range

if (CS>0d0.and.splineCS_wt>0.or.splineSF_wt/=0) then ! calculate the r.m.s. and maximum relative deviations from the CS of the angular integrals of the spline-fitted DCS corresponding to different shifts
	do j=1,nValidShifts
		DCS_integral(j)=DCS_int(dcs_fitted(validShift(j),1:n_all),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.true.,0D0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
	end do
end if

err_max(4)=0d0
err_rms(4)=0d0
if (CS>0d0.and.splineCS_wt>0) then ! calculate the r.m.s. and maximum relative deviations from the CS of the angular integrals of the spline-fitted DCS corresponding to different shifts
	do j=1,nValidShifts
		err=DCS_integral(j)/CS-1d0
		err_rms(4)=err_rms(4)+err**2
		if (dabs(err)>dabs(err_max(4))) err_max(4)=err
	end do
	err_rms(4)=dsqrt(err_rms(4)/nValidShifts)
end if

err_max(5)=0d0
err_rms(5)=0d0
if (splineSF_wt/=0) then
	wt_reg_norm=0d0
	do i=1,n_all ! calculate the r.m.s. and maximum estimates of the relative difference between the fitted shape function and the reference shape function
		err=0d0
		do j=1,nValidShifts
			s=validShift(j)
			err=err+(dcs_fitted(s,i)/DCS_integral(j)/ref_SF(i)-1d0)**2
		end do
		err=err/nValidShifts
		if (n_reg==1.or.i<np(1)) then
			err_rms(5)=err_rms(5)+err
			wt_reg_norm=wt_reg_norm+1d0
		else
			err_rms(5)=err_rms(5)+wt_reg*err
			wt_reg_norm=wt_reg_norm+wt_reg
		end if
		err=dsqrt(err)
		if (err>err_max(5)) err_max(5)=err
	end do
	err_rms(5)=dsqrt(err_rms(5)/wt_reg_norm)
end if
TotalErr=Tot_err(err_rms,splineDiff_wt*min0(1,nValidShifts-1),splineUnc_wt,splineRes_wt,splineCS_wt,splineSF_wt,geomAvg,mainDevType,devCapType)
return
end

function Tot_err(err_rms,splineDiff_wt,splineUnc_wt,splineRes_wt,splineCS_wt,splineSF_wt,geomAvg,mainDevType,devCapType)
implicit none
double precision Tot_err,err_rms(5),term(0:5)
integer splineDiff_wt,splineUnc_wt,splineRes_wt,splineCS_wt,splineSF_wt,geomAvg,mainDevType,devCapType,i,count,last
term(1:5)=0d0
if (splineDiff_wt>0.and.err_rms(1)>0d0) term(1)=err_rms(1)
if (splineUnc_wt>0.and.err_rms(2)>0d0) term(2)=err_rms(2)
if (splineRes_wt>0.and.err_rms(3)/=0d0) term(3)=dabs(err_rms(3))
if (splineCS_wt>0.and.err_rms(4)>0d0) term(4)=err_rms(4)
if (splineSF_wt>0.and.err_rms(5)>0d0) term(5)=err_rms(5)
if (geomAvg==0) then
	Tot_err=0d0
else
	Tot_err=1d0
end if
count=0
do i=1,5
	if (term(i)==0d0) cycle
	if (geomAvg==0) then
		if (count==1) then
			if (mainDevType>0.and.last/=mainDevType.and.term(last)>term(mainDevType)) then
				if (devCapType==1) then
					Tot_err=term(mainDevType)**2
				else
					Tot_err=dabs(term(mainDevType)*term(last))
				end if
			end if
		end if
		if (count==0.or.mainDevType==0.or.term(i)<term(mainDevType)) then
			Tot_err=Tot_err+term(i)**2
		else if (devCapType==1) then
			Tot_err=Tot_err+term(mainDevType)**2
		else
			Tot_err=Tot_err+dabs(term(mainDevType)*term(i))
		end if
	else
		if (count==1) then
			if (mainDevType>0.and.last/=mainDevType.and.term(last)<term(mainDevType)) then
				if (devCapType==1) then
					Tot_err=term(mainDevType)
				else
					Tot_err=dsqrt(dabs(term(mainDevType)*term(last)))
				end if
			end if
		end if
		if (count==0.or.mainDevType==0.or.term(i)>term(mainDevType)) then
			Tot_err=Tot_err*term(i)
		else if (devCapType==1) then
			Tot_err=Tot_err*term(mainDevType)
		else
			Tot_err=Tot_err*dsqrt(dabs(term(mainDevType)*term(i)))
		end if
	end if
	count=count+1
	last=i
end do
if (count==0) then
	Tot_err=0d0
else if (geomAvg==0) then
	Tot_err=Tot_err/count
else if (count==1) then
	Tot_err=Tot_err**2
else if (count>2) then
	Tot_err=(Tot_err**2)**(1d0/count)
end if
return
end

subroutine Derivatives(h,start_knot,end_knot,start_var,end_var,der)
!
! Calculates the derivatives of the second derivatives of the spline at all the knots with respect to
! the values of the spline at all the knots and (optionally) with respect to the first derivatives of
! the spline at the leftmost and rightmost knots.
!
! If start_var=start_knot-1, the "start" variable is the first derivative at the leftmost knot of the spline.
! If start_var=start_knot, the "start" variable is the starting value of the spline.
! If end_var=end_knot+1, the "end" variable is the first derivative at the rightmost knot of the spline.
! If end_var=end_knot, the "end" variable is the ending value of the spline.
!
! In the special case start_var=start_knot and end_var=end_knot+1, theta is used as the spline argument
! inside the first interval (0 <= theta <= knots(start_knot+1)), whereas ln[(1-cos(theta))/2] is used in the
! subsequent intervals. In this case, the second derivative at theta = 0 is with respect to theta
! (this derivative appears on the left-hand side of the first two equations of the tridiagonal system of
! linear equations that is solved as a part of the solution).
!
implicit none
double precision h(-1:451),a(-1:452),b(-1:452),c(-1:452),d(-1:452),der(-1:452,-1:452),sin1,cos1,cos11,pi
integer start_knot,end_knot,nKnots,start_var,end_var,i,j,i_min,j_min
data pi/3.1415926535897932384626433832795d0/
nKnots=end_knot-start_knot+1
if (h(start_knot)>0d0) then
	b(start_knot)=2d0*h(start_knot)
	c(start_knot)=h(start_knot)
	j_min=start_knot+1
	i_min=start_var
else ! splineArg=3 (in this case theta is used as the spline argument at small angles, whereas ln[(1-cos(theta))/2] is used in the subsequent intervals)
	! In this case, start_var=start_knot, and h(start_knot) is opposite to the value of theta at the first non-zero knot.
	sin1=dsin(-h(start_knot))
	cos1=dcos(-h(start_knot))
	if (-h(start_knot)>=1d-2/18d1*pi) then
		cos11=1d0-cos1
	else
		cos11=0.5d0*h(start_knot)**2
	end if
	b(start_knot)=2d0*(-h(start_knot))*(1d0+0.25d0*(-h(start_knot))/sin1)
	c(start_knot)=-h(start_knot)*(1d0+cos1)/cos11
	a(start_knot+1)=-3d0*(-h(start_knot))*cos11/sin1
	b(start_knot+1)=2d0*h(start_knot+1)
	c(start_knot+1)=h(start_knot+1)
	j_min=start_knot+2
	i_min=j_min ! the first "regular" variable
end if
do j=j_min,end_knot-1
	a(j)=h(j-1)
	b(j)=2d0*(h(j-1)+h(j))
	c(j)=h(j)
end do
if (j_min<=end_knot) then
	a(end_knot)=h(end_knot-1)
	b(end_knot)=2d0*h(end_knot-1)
end if
do i=start_var,end_var
	d(start_knot:end_knot)=0d0
	if (i<i_min) then ! splineArg=3
		if (i==start_var) then ! the corresponding variable is the value of the spline at theta=0
			d(i)=-6d0*(1d0/(-h(i))+0.5d0/sin1)
			d(i+1)=18d0*cos11/sin1/(-h(i))
		else ! i=start_var+1, the corresponding variable is the value of the spline at the first non-zero knot
			d(i-1)=6d0*(1d0/(-h(start_knot))+0.5d0/sin1)
			d(i)=-6d0/h(i)-18d0*cos11/sin1/(-h(start_knot))
			d(i+1)=6d0/h(i)
		end if
	else if (i<start_knot) then
		d(start_knot)=-6d0
	else if (i==start_knot) then
		d(i)=-6d0/h(i)
		d(i+1)=6d0/h(i)
	else if (i<end_knot) then
		d(i-1)=6d0/h(i-1)
		d(i)=-6d0*(1d0/h(i-1)+1d0/h(i))
		d(i+1)=6d0/h(i)
	else if (i==end_knot) then
		d(i-1)=6d0/h(i-1)
		d(i)=-6d0/h(i-1)
	else
		d(end_knot)=6d0
	end if
	call Tridiag(a(start_knot:end_knot),b(start_knot:end_knot),c(start_knot:end_knot),d(start_knot:end_knot),nKnots,der(start_knot:end_knot,i))
end do
return
end

subroutine BasisFunctions(dummy_x,g,m,n_used) ! m = end_var-start_var+1, n_used=n_end-n_start+1
implicit none
integer m,n_used,jx(1801),start_knot,start_var,end_var,i,i2,j,n
double precision dummy_x(n_used),g(0:m-1,n_used),h(-1:451),der(-1:452,-1:452),tx(1801),h2,t,t1,c,d,sin1,cos1,cos11,pi,f1,f2,f3
data pi/3.1415926535897932384626433832795d0/
common /basis/ h,der,tx,jx,start_knot,start_var
end_var=start_var+m-1
if (h(start_knot)<0d0) then ! splineArg=3 (in this case, h(start_knot) is opposite to the value of theta at the first non-zero knot)
	sin1=dsin(-h(start_knot))
	cos1=dcos(-h(start_knot))
	if (-h(start_knot)>=1d-2/18d1*pi) then
		cos11=1d0-cos1
	else
		cos11=0.5d0*h(start_knot)**2
	end if
	f1=-0.5d0*h(start_knot)/sin1
	f2=(1d0+cos1)/cos11
	f3=3d0/(-h(start_knot)*sin1)
end if
do n=1,n_used
	j=jx(n)
	h2=h(j)**2
	t=tx(n)
	t1=1d0-t
	c=(t1**3-t1)/6d0
	d=(t**3-t)/6d0
	if (j>start_knot.or.h(start_knot)>0d0) then
		do i=start_var,end_var
			i2=i-start_var
			g(i2,n)=h2*(c*der(j,i)+d*der(j+1,i))
			if (i==j) then
				g(i2,n)=g(i2,n)+t1
			else if (i==j+1) then
				g(i2,n)=g(i2,n)+t
			end if
		end do
	else
		do i=start_var,end_var
			i2=i-start_var
			g(i2,n)=h2*(c*der(j,i)+d*(f1*der(j,i)+f2*der(j+1,i)))
			if (i==j) then
				g(i2,n)=g(i2,n)+h2*d*f3+t1
			else if (i==j+1) then
				g(i2,n)=g(i2,n)-h2*d*f3+t
			end if
		end do
	end if
end do
return
end
