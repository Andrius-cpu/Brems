!****************************************************************************
!
! Copyright (C) 2017 - 2026 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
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
implicit none
integer sz,sz1,sz2,sz_default_non_tip,sz_default_tip,sz_default,nAliases,nParms,nPrm,parmNum(4),n_T1_bp1,n_T1_bp,n_Ep_T1_bp
parameter (sz=2000,sz1=1000,sz2=200,sz_default_non_tip=500,sz_default_tip=1000,nParms=562,nAliases=224,n_T1_bp1=5,n_T1_bp=8,n_Ep_T1_bp=4)

integer IV,nterms_max,nterms_max_J,nterms3_max,iExact,nPoints,method,S_data,Kmin(2),Kmin_bak(2,2),Kmax(2),Kmax_bak(2,2),Kmax1_0,lmax_0,isAbs0_K(2),isAbs0_K_bak(2,2),k2_breakpoint(sz),k2_breakpoint_bak(sz,2),k2_step_first,k2_step_first_bak(2),k2_step_last,k2_step_last_bak(2)
integer l_interp1,l_interp1_bak(2),l_step_incr,l_step_max,l_k2_thr,lmin,lmin_bak(2),lmax,lmax_bak(2),lmax_MP,lmax_MP_bak(2),j_QP,j_file,ndp,iTestRun,iSkip,start_suffix,Jtest_interval,Jtest_period,update_n,split_n,split_a,piece_n
integer(8) piece_a
double precision Z,T(2),Ep,nmult_ratio,pr_transition,step(2),pr_incr,r_incr_max,pr_Bessel,pr_Bessel_init,pr_Bessel_bak(2),lmax_MP_ratio,lmax_MP_ratio_bak(2),tol_A,tol_delta,pr_transition2,pr_transition2_init,pr_transition2_bak(2)
double precision R_atom,R_atom_init,R_atom_bak(2),R_atom_delta,R_atom_delta_bak(2),r0_Kmax_p_min,tol_V,delta_V_max,acc_fact,Q_last,Ep00,r_fileName,r_spline,r_spline_init,r_spline_bak(2),T1_Kmax_mode_thr,tip_thr,tol_test_a,tol_test_a_bak
double precision T1_Kmax_mode_thr_plus(0:2),R_atom_delta_plus
integer Kmax1_min_plus,Kmax1_max_plus,Kmax_plus(2)
logical :: r_spline_specified=.false.,IV_specified=.false.,default_l_k2_thr=.false.,S_data_specified=.false.,show_k2_step_first=.false.,show_k2_step_last=.false.
character(256) prefix,suffix,prefix0,suffix0,suffix0_init,suffix0_bak(2),dirV,dirV_aux,fn_V,file_r_spline,prefix_suffix_n,splitInfo

integer lmax2,lmax2_bak,k12ratio,k12ratio_0,k12ratio_bak(2),k2_excl_last,lmax_decr,lmax_decr_bak(2),np(2),np_bak(2),iCalculate,iCalculate_bak,lock_3j,update_3j_start,update_3j_end,update_3j_format,only_3j,start_3j,end_3j,use_current_folder2
double precision theta_min,theta_min_bak,theta_max(2),theta_max_bak(2),theta(0:1801),dt
character(256) prefix2,suffix2_CS,suffix2_DCS,suffix2_CS_p,suffix2_DCS_p,dir_3j

integer Npasses_CS,Npasses_CS_bak,Npasses_DCS,Npasses_DCS_bak,fit_SF_DCS,fit_SF_DCS_bak,kmax_fit,kmax_fit_bak,kmin_fit,kmax_spline,kmax_spline_bak,fitMode,fitMode_bak,splineFit_wt,splineFit_wt_bak,splineUnc_wt,splineRes_wt,splineCS_wt,nTheta
integer geomAvg,mainDevType,devCapType,splineUnc_wt_fitted,splineUnc_wt_fitted_init,splineUnc_wt_fitted_bak,splineRes_wt_fitted,splineCS_wt_fitted,splineCS_wt_fitted_init,splineCS_wt_fitted_bak,splineDiff_wt,splineSF_wt,geomAvg_fitted
integer mainDevType_fitted,devCapType_fitted,use_current_folder3
double precision thr_corr_plus(2),thr_corrRatio_plus,thr_diff_plus,thr_relSD_plus,theta_width_min_plus,theta_width_max_plus,theta_min_plus,extrap_offset_plus
double precision thrCorr_extrap(2),thrCorr_extrap_bak(2),maxPosCorr_extrap,minRatio_extrap,start_extrap,thrAngle_extrap(2),thrAngle_extrap_bak(2),maxChange_extrap,maxDiff_mu_extrap
integer n_extrap_plus,minPoints_extrap,nFit_extrap,degree_extrap_min,degree_extrap_max,fitRef_extrap,fitRef_extrap_bak,mode_mu,n_fitEndOffset_mu,verbosity_mu,MA_period_theta_mu,maxDeg_mu(2),minDeg_mu(2),OF_type_mu,DCS_fit_mu
integer fitRef_mu(2),fitLog_mu(2),fitDegree_mu_min(2),fitDegree_mu_max(2),polyn_mode_mu(2),compRef_mu,output_mu,output_mu_bak,minPoints_mu
integer n_spline_theta_min,n_spline_theta_max,n_splineIntRatio(2),splineInt_min,splineInt_max,nSplineKnots_max,splineExt,splineRef(0:2),splineRef_bak(0:2),splineArg(2),splineLog,minDeg_cos,maxDeg_cos,MA_file,MA_file_bak,extrap_files,extrap_files_bak
integer spline_combine,spline_combine_bak,n_spline_theta_min_fitted,n_spline_theta_min_fitted_bak,n_spline_theta_max_fitted,n_spline_theta_max_fitted_bak,n_splineIntRatio_fitted(2),splineInt_min_fitted,splineInt_min_fitted_init,splineInt_min_fitted_bak,splineInt_max_fitted,nSplineKnots_max_fitted
integer splineExt_fitted,splineExt_fitted_init,splineExt_fitted_bak,splineRef_fitted(0:3),splineRef_fitted_bak(0:3),splineArg_fitted(2),splineLog_fitted
integer minDeg_cos_fitted,maxDeg_cos_fitted,n_relCorrRangeMax,iFit,nErrMax,wt_avg_CS,wt_avg_DCS,wt_avg_DCS_bak,nAvg_CS,nAvg_DCS,wt_Nfit_CS,wt_Nfit_DCS,theorSD_CS,theorSD_DCS,simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_DCS_bak
integer maxDeg_CS,maxDeg_DCS(2),maxDeg_DCS_bak(2),minDeg_CS,minDeg_DCS(2)
integer vary_h_CS,vary_h_DCS,Nfit_CS,Nfit_CS_bak,Nfit_DCS,Nfit_DCS_bak,fitRange_CS,fitRange_CS_bak,fitRange_DCS,fitRange_DCS_bak,fitRange2_CS,fitRange2_DCS,tol_Nfit
integer verbosity,lmax3,lmax_decr3,Kmax12,lmax3_bak,lmax_decr3_bak
logical checkTabPos,fit_test,prev_failure,failure,alt_CS_mode,skip_CS,retry_CS_mode
integer output_interm0,output_interm0_bak,output_interm1,avg_period_min_CS,avg_period_min_CS_bak,avg_period_max_CS,avg_period_max_CS_bak,avg_period_min_DCS,avg_period_min_DCS_bak,avg_period_max_DCS,avg_period_max_DCS_bak
integer shift_k_mode_CS,shift_k_mode_CS_bak,shift_k_mode_DCS,shift_k_mode_DCS_bak,shift_k_max_CS,shift_k_max_CS_bak,shift_k_max_DCS,shift_k_max_DCS_bak,shift_k_max2_CS,shift_k_max2_DCS,shiftSelection_CS,shiftSelection_DCS,fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS
double precision tol(3),rtol(3),tol_range_max,tol_range_max_bak,tol_range_max2,tol_range_max2_bak,tol_err_test,tol_spline,tol_spline_fitted
double precision T2_thr_mu(2),kmax_ratio_mu,start_angle_mu,end_angle_mu,tol_range_ratio_mu(2),thr_range_mu(2),thr_range_mu_bak(2),tol_mu(2)
double precision fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,fitStartOffset_mu,fitEnd_mu,theta_mu,tol_corr_mu,mu,mu_ref_max,maxDev_mu,polyn_thr_mu(2)
double precision thrCorr_mu,maxCorr_mu,minWidth_mu,maxCorr_mu2,minWidth_mu2
double precision CS_ref_spline,CS_ref_spline_bak,simple_exp_thr_CS,simple_exp_thr_DCS(2),simple_exp_thr_DCS_bak(2),d_exp_CS,d_exp_DCS(2),d_exp_DCS_bak(2),d_polyn_CS,d_polyn_DCS(2),d_polyn_DCS_bak(2),d_init_CS,d_init_DCS(2),polyn_thr_CS,polyn_thr_DCS(2),polyn_thr_DCS_bak(2),polyn_relErr_tol
double precision T1_CS_mode_thr,T2_CS_mode_thr,relCorr_CS_mode_thr,relSD_CS_mode_thr(2),relDiff_CS_mode_thr,relCorr_spl_theta_CS_mode_thr
double precision avg_period_max_ratio,shift_k_max_ratio,range_ratio_max,fitRegionRatio_CS,fitRegionRatio_DCS,maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS
double precision maxRelErr,maxRelErr_bak,maxRelErr2,maxRelErr2_bak,spline_theta_min(2),spline_theta_max(2),relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min(2),splineIntRatio_max(2)
double precision max_min_ratio_thr,spline_theta_min_fitted(2),spline_theta_min_fitted_bak(2),spline_theta_max_fitted(2),spline_theta_max_fitted_bak(2),relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted(2),splineIntRatio_max_fitted(2),splineLastIntRatio_thr,splineLastIntRatio_thr_fitted
double precision spline_maxRelErr,spline_tolRelSD,spline_theta_rangeMin,spline_theta_rangeMin_bak,spline_theta_rangeMax,spline_theta_rangeMax_bak,relCorrRangeMax(2),tol_0wt,smallAngleFraction,spline_theta_max_thr,spline_theta_max_thr_bak
double precision thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr
double precision fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,err_corr_ratio,tol_corr_CS,tol_corr_DCS,T1_thr0(2),T2_thr0(2),Ep_thr0(2),Z_a_thr0(2),Z_a_b_thr0(2),T1_thr_fitted(2),T2_thr_fitted(2),Ep_thr_fitted(2),Z_a_thr_fitted(2),Z_a_b_thr_fitted(2)
character(256) prefix_fit_CS,prefix_fit_DCS,prefix3,suffix3,suffix3a,prefix_ref_fn(2),prefix_ref_pn(2),suffix_ref(2),name_ref_DCS(2),name_ref_SF(2),prefix2_ref(2),suffix_MA,suffix_spline,suffix_extrap,fn_lmax3,fn_lmax3_bak,folder_CS

double precision mass,Rn,lred_Rn_thr,Rn_max,Rc,R_1,R_2,factor_Fn
integer V_scr_0,nuclear_model,Rn_grid

double precision T2_min_Born,relErr_tol,relErr_tol_ref,relErr_tol_spl,tol_change_HG,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min(2)
integer del_CS,del_CS_,Z_max_Born,nTries_max_HG,err_test_int_HG,nd_DCS,nd_F,nd_HG,Z_def,accuracy_level,firstStage,lastStage,overwrite,appr_ref(2),IV_ref(2),Elwert(2),auto_naming_ref(2),col_ref(2)
logical del_S_int,del_S_int_plus,del_S_n,additionalFiles_fit,show_CPU_time,fittingPossible,Kmax_specified(2),default_spline_rangeMinMax,default_spline_rangeMinMax_bak,thr_range_mu_specified(2)
logical :: nd_DCS_specified=.false.
common/showCPUtime/ show_CPU_time

integer V_parms,Taylor,expInterp,expExtrap,appr,quad,Z_V,nr
character(256) file_parms,file_parms_lo,file_Taylor

double precision Zi_V,Zi,ion_V,tol_factor,ion1,ion,factor(200),expn(200),factor_lo(200),expn_lo(200),Q_factor,rmin,rmax
logical :: Q_factor_calculated,exists,Taylor_specified=.false.,expInterp_specified=.false.,V_scr_0_specified=.false.

integer nexp_min,nexp_max,nTries_rmax,nTaylorCoefs_max
double precision R_atom_max,rmax_R_atom_ratio_min,rmax_R_atom_ratio_max,V_max_large_r_max_ratio

double precision CS_int_T1_low_min,CS_int_T1_low_max(2),CS_int_T1_high_min(2),CS_int_T1_high_max,CS_int_Ep_T1_min,CS_int_Ep_T1_max,CS_int_Ep_T1_max_thr,CS_int_relErrThr(2),CS_int_spline_wt_thr
integer CS_int,CS_int_appr_low(0:1),CS_int_IV_low(0:1),CS_int_appr_high(0:1),CS_int_IV_high(0:1),CS_int_appr_interm(0:1),CS_int_IV_interm(0:1),CS_int_nKnots_min,CS_int_nKnots_max
character(256) CS_int_T1_fn,CS_int_Ep_T1_fn,CS_int_fn_low(0:1),CS_int_fn_high(0:1),CS_int_fn_interm(0:1),CS_int_grid_fn_prefix,CS_int_grid_fn_suffix,CS_int_fn,CS_int_spline_fn_prefix,CS_int_spline_fn_suffix
integer n_CS_int_T1_max,n_CS_int_Ep_T1_max,CS_int_useHeaders(0:2),CS_int_colNum_CS(0:2),CS_int_colNum_relErr(0:2),CS_int_colNum_rel_diff(0:2),CS_int_isAbsErr(0:2),CS_int_np,CS_int_exclude_large_T1_T2
character(256) CS_int_header_CS(0:2),CS_int_header_relErr(0:2),CS_int_header_rel_diff(0:2)
parameter(n_CS_int_T1_max=100,n_CS_int_Ep_T1_max=20)
double precision CS_int_T1(n_CS_int_T1_max),CS_int_T1_excl(n_CS_int_T1_max),CS_int_Ep_T1(n_CS_int_Ep_T1_max)
integer :: n_CS_int_T1_low,n_CS_int_T1_excl,n_CS_int_T1,n_CS_int_Ep_T1=11
data CS_int_Ep_T1(1:11)/0d0,0.1d0,0.2d0,0.3d0,0.4d0,0.5d0,0.6d0,0.7d0,0.8d0,0.9d0,0.95d0/

integer maxInputFiles
parameter(maxInputFiles=100)
character(256) inputFileName(maxInputFiles)
integer nInputFiles,curInputFile

integer :: firstStage2,lastStage2,ncycles0=0,lmax_MP_tmp,lmax0,lmax_max,nexp,i_data,i_data_min,i_data_max,i_data_max1,i_data_start,i_data_end,i_data_incr
double precision :: emc2,p2,p21ratio,Ep_T1_ratio,photon_energy,d,tm_n,tm_a,totalTime,kmin_fit_ratio=0.5d0
data emc2/0.5109989461d0/
character(256) buffer,c,source_name
logical Ep00_specified,prefix0_specified,suffix0_specified,pr_transition_specified,lmax_decr_specified,angles_specified,angles_specified_bak
logical :: iSkip_specified=.false.,iCalculate_specified=.false.,iFit_specified=.false.,skip(2),lmax2_specified=.false.
logical :: splineFit_wt_specified=.false.,splineUnc_wt_specified=.false.,splineRes_wt_specified=.false.,splineUnc_wt_fitted_specified=.false.,splineRef_specified(0:2)=.false.
logical :: thrCorr_extrap_specified=.false.,thrAngle_extrap_specified=.false.,extrap_specified=.false.
logical :: wt_avg_DCS_specified=.false.,fn_lmax3_specified=.false.,spline_combine_specified=.false.,spline_theta_min_specified=.false.,spline_theta_max_specified=.false.,spline_theta_max_thr_specified=.false.,relRange_thr_specified=.false.,fitRange_CS_specified=.false.,fitRange_DCS_specified=.false.
logical :: spline_theta_min_fitted_specified=.false.,spline_theta_min_fitted_specified_bak,spline_theta_max_fitted_specified=.false.,spline_theta_max_fitted_specified_bak,n_spline_theta_max_fitted_specified=.false.,splineInt_min_fitted_specified=.false.,splineInt_max_fitted_specified=.false.
logical :: extrap_offset_plus_specified=.false.,splineCS_wt_fitted_specified=.false.,splineExt_fitted_specified=.false.,splineRef_fitted0_specified=.false.,DCS_int_firstCall,Write_buffer_firstCall,mu_specified=.false.,T1_CS_mode_thr_specified=.false.,tol_range_max_specified=.false.
logical :: avg_period_specified=.false.,simple_exp_DCS_specified=.false.,Nfit_specified=.false.,spline_theta_range_specified=.false.,shift_k_mode_specified=.false.,shift_k_max_specified=.false.
logical :: Npasses_specified=.false.,fit_SF_DCS_specified=.false.,fitMode_specified=.false.,fit_CS_specified=.false.,fit_DCS_specified=.false.
logical :: maxRelErr2_specified=.false.,kmax_fit_specified=.false.
common /DCS_int_init/ DCS_int_firstCall
common /Write_buffer_init/ Write_buffer_firstCall
integer i,j,k,n,al,num,ier,curStage,iPass,startStage,endStage,stageIncr,i1,i2,j1,j2,Kmax2_test
double precision tol_A_default(2),tol_delta_default(2),Q_last_default(2),Ep_T1_coef,T1_coef,T2_coef,Kmax_1,Kmax_2,Kmax_3
data tol_A_default/1d-7,2d-9/,tol_delta_default/-1d-7,-2d-9/,Q_last_default/-1d-8,-1d-10/
character(30) parmNames(nParms)
data parmNames/'Z','T1','T2','Ep','IV','nterms_max','nterms_max_J','nmult_ratio','nterms3_max','pr_transition','iExact','step1','pr_incr','r_incr_max','nPoints','method',&
	'S_data','pr_Bessel','T1_Kmax_mode_thr','tip_thr','Kmin1','Kmax1','isAbs_K1','Kmin2','Kmax2','isAbs_K2','k2_breakpoint1','k2_step_first','k2_step_last',&
	'lmin','lmax','lmax_MP','lmax_MP_ratio','l_interp1','l_step_incr','l_step_max','l_k2_thr','tol_A','tol_delta','pr_transition2','R_atom','R_atom_delta','r0_Kmax_p_min','tol_V','delta_V_max','acc_fact','j_QP','j_file',&
	'T1_Kmax_mode_thr0+','T1_Kmax_mode_thr1+','T1_Kmax_mode_thr2+','Kmax1_min+','Kmax1_max+','R_atom_delta+',&
	'nuclear_model','A','Rn','lred_Rn_thr','Rn_max','Rn_grid','V_scr_0',&

	'Q_last','ndp','tol_test_a','iTestRun','iSkip','prefix','suffix','Ep00','r_fileName','prefix0','suffix0','dirV','dirV_aux','fn_V','r_spline','file_r_spline','start_suffix',&
	'Jtest_interval','Jtest_period','update_n','prefix_suffix_n','split_n','split_a','splitInfo','piece_n','piece_a',&
	'lmax2','k12ratio','k2_excl_last','lmax_decr','theta_min','theta_max1','np1','theta_max2','np2','iCalculate','prefix2','use_current_folder2','suffix2_CS','suffix2_DCS','dir_3j','lock_3j','update_3j_start','update_3j_end','update_3j_format','only_3j','start_3j','end_3j',&
	'thr_corr1+','thr_corr2+','thr_corrRatio+','thr_diff+','thr_relSD+','theta_width_min+','theta_width_max+','theta_min+','extrap_offset+','n_extrap+',&
	'Npasses_CS','Npasses_DCS','fit_SF_DCS','kmax_fit','kmin_fit','tol1','tol2','tol3','rtol1','rtol2','rtol3','tol_range_max','tol_range_max2','tol_err_test','theorSD_CS','theorSD_DCS','err_corr_ratio','fitMode',&

	'thrCorr_extrap1','thrCorr_extrap2','maxPosCorr_extrap','minRatio_extrap','start_extrap','minPoints_extrap','nFit_extrap','thrAngle_extrap1','thrAngle_extrap2','degree_extrap_min','degree_extrap_max','fitRef_extrap','maxChange_extrap','maxDiff_mu_extrap',&
	'T2_thr_mu1','T2_thr_mu2','mode_mu','thrCorr_mu','maxCorr_mu','minWidth_mu','minPoints_mu','maxCorr_mu2','minWidth_mu2','maxDev_mu',&
	'kmax_ratio_mu','start_angle_mu','end_angle_mu','tol_range_ratio_mu1','tol_range_ratio_mu2','polyn_thr_mu1','polyn_thr_mu2','maxDeg_mu1','maxDeg_mu2','minDeg_mu1','minDeg_mu2',&
	'thr_range_mu1','thr_range_mu2','tol_mu1','tol_mu2','fitStart_mu','fitEndOffset_mu_min','fitEndOffset_mu_max','fitEndOffset_mu0_min','fitEndOffset_mu0_max','n_fitEndOffset_mu','fitStartOffset_mu','fitEnd_mu','MA_period_theta_mu','theta_mu','OF_type_mu','DCS_fit_mu',&
	'fitRef_mu1','fitRef_mu2','fitLog_mu1','fitLog_mu2','tol_corr_mu','fitDegree_mu_min1','fitDegree_mu_max1','fitDegree_mu_min2','fitDegree_mu_max2','polyn_mode_mu1','polyn_mode_mu2','compRef_mu','output_mu','mu','mu_ref_max','verbosity_mu',&

	'simple_fit_CS','simple_fit_DCS','simple_exp_CS','simple_exp_DCS','simple_exp_thr_CS','simple_exp_thr_DCS1','simple_exp_thr_DCS2','d_exp_CS','d_exp_DCS1','d_exp_DCS2','d_polyn_CS','d_polyn_DCS1','d_polyn_DCS2','d_init_CS','d_init_DCS1','d_init_DCS2',&
	'polyn_thr_CS','polyn_thr_DCS1','polyn_thr_DCS2','T1_CS_mode_thr','T2_CS_mode_thr','relCorr_CS_mode_thr','relSD_CS_mode_thr1','relSD_CS_mode_thr2','relDiff_CS_mode_thr','relCorr_spl_theta_CS_mode_thr','retry_CS_mode',&
	'maxDeg_CS','maxDeg_DCS1','maxDeg_DCS2','minDeg_CS','minDeg_DCS1','minDeg_DCS2','polyn_relErr_tol','vary_h_CS','vary_h_DCS','fit_test',&
	'Nfit_CS','Nfit_DCS','fitRange_CS','fitRange_DCS','fitRange2_CS','fitRange2_DCS','tol_corr_CS','tol_corr_DCS','tol_Nfit','output_interm0','output_interm1',&
	'avg_period_min_CS','avg_period_max_CS','avg_period_min_DCS','avg_period_max_DCS','avg_period_max_ratio','shift_k_mode_CS','shift_k_mode_DCS','shift_k_max_CS','shift_k_max_DCS','shift_k_max2_CS','shift_k_max2_DCS','shift_k_max_ratio','range_ratio_max',&

	'fitRegionRatio_CS','fitRegionRatio_DCS','maxMovingAvgErrRatio_CS','maxMovingAvgErrRatio_DCS','shiftSelection_CS','shiftSelection_DCS','maxShiftErrRatio_CS','maxShiftErrRatio_DCS','fitFunc_CS','fitFunc_DCS','fitFunc2_CS','fitFunc2_DCS','maxRelErr','maxRelErr2','splineFit_wt',&
	'kmax_spline','spline_theta_min1','spline_theta_min2','n_spline_theta_min','spline_theta_max1','spline_theta_max2','n_spline_theta_max','splineExt','relRange_thr','maxRelDev_spl','maxRelDev_spl_ratio',&
	'splineIntRatio1_thr','splineIntRatio_min1','splineIntRatio_min2','splineIntRatio_max1','splineIntRatio_max2','n_splineIntRatio1','n_splineIntRatio2','splineLastIntRatio_thr','splineInt_min','splineInt_max','nSplineKnots_max',&
	'splineRef0','splineRef1','splineRef2','splineArg1','splineArg2','splineLog','splineCS_wt','minDeg_cos','maxDeg_cos','tol_spline','max_min_ratio_thr','MA_file','suffix_MA','extrap_files','suffix_spline','suffix_extrap','spline_combine','splineSF_wt',&
	'spline_theta_min_fitted1','spline_theta_min_fitted2','n_spline_theta_min_fitted','spline_theta_max_fitted1','spline_theta_max_fitted2','n_spline_theta_max_fitted','splineExt_fitted','relCorr_thr',&

	'splineIntRatio1_thr_fitted','splineIntRatio_min_fitted1','splineIntRatio_min_fitted2','splineIntRatio_max_fitted1','splineIntRatio_max_fitted2','n_splineIntRatio_fitted1','n_splineIntRatio_fitted2','splineLastIntRatio_thr_fitted','splineInt_min_fitted','splineInt_max_fitted',&
	'nSplineKnots_max_fitted','splineRef_fitted0','splineRef_fitted1','splineRef_fitted2','splineRef_fitted3','splineArg_fitted1','splineArg_fitted2','splineLog_fitted',&
	'splineUnc_wt','splineRes_wt','geomAvg','mainDevType','devCapType','splineDiff_wt','splineUnc_wt_fitted','splineRes_wt_fitted','splineCS_wt_fitted','CS_ref_spline','geomAvg_fitted','mainDevType_fitted','devCapType_fitted','minDeg_cos_fitted','maxDeg_cos_fitted','tol_spline_fitted',&
	'spline_maxRelErr','spline_tolRelSD','spline_theta_rangeMin','spline_theta_rangeMax','relCorrRangeMax1','relCorrRangeMax2','n_relCorrRangeMax','tol_0wt',&
	'smallAngleFraction','spline_theta_max_thr','iFit','nErrMax','thr_ratio_h_CS','thr_ratio_h_DCS','thr_ratio_h2_CS','thr_ratio_h2_DCS','d_h_thr','wt_avg_CS','wt_avg_DCS',&

	'nAvg_CS','nAvg_DCS','fractAvg_CS','fractAvg_DCS','SDratio_CS','SDratio_DCS','wt_Nfit_CS','wt_Nfit_DCS','prefix_fit_CS','prefix_fit_DCS','prefix3','use_current_folder3','suffix3','suffix3a','verbosity','lmax3','lmax_decr3','Kmax12','fn_lmax3','folder_CS','checkTabPos',&
	'T1_thr0_1','T1_thr0_2','T2_thr0_1','T2_thr0_2','Ep_thr0_1','Ep_thr0_2','Z_a_thr0_1','Z_a_thr0_2','Z_a_b_thr0_1','Z_a_b_thr0_2',&
	'T1_thr_fitted_1','T1_thr_fitted_2','T2_thr_fitted_1','T2_thr_fitted_2','Ep_thr_fitted_1','Ep_thr_fitted_2','Z_a_thr_fitted_1','Z_a_thr_fitted_2','Z_a_b_thr_fitted_1','Z_a_b_thr_fitted_2',&
	'appr_ref1','appr_ref2','IV_ref1','IV_ref2','prefix_ref_fn1','prefix_ref_fn2','prefix_ref_pn1','prefix_ref_pn2','suffix_ref1','suffix_ref2',&
	'auto_naming_ref1','auto_naming_ref2','name_ref_DCS1','name_ref_DCS2','name_ref_SF1','name_ref_SF2','prefix2_ref1','prefix2_ref2','col_ref1','col_ref2',&

	'T2_min_Born','Z_max_Born','relErr_tol','relErr_tol_ref','relErr_tol_spl','tol_change_HG','nTries_max_HG','err_test_int_HG','nd_DCS','nd_F','nd_HG','x_HG_transform_thr','T1_scrCorr_mode_thr','adapt_theta_min1','adapt_theta_min2','Elwert1','Elwert2',&
	'Z_def','accuracy_level','firstStage','lastStage','overwrite','del_S_int','del_S_int+','del_S_n','del_CS','additionalFiles_fit','show_CPU_time',&
	'V_parms','Taylor','expInterp','expExtrap','file_parms','file_parms_lo','file_Taylor','appr','quad',&
	'Z_V','Zi_V','Zi','exp1','factor1','exp2','factor2','exp3','factor3','rmin','rmax','nr',&
	'R_atom_max','nexp_min','nexp_max','rmax_R_atom_ratio_min','rmax_R_atom_ratio_max','nTries_rmax','V_max_large_r_max_ratio','nTaylorCoefs_max',&

	'CS_int','CS_int_T1_fn','CS_int_Ep_T1_fn','CS_int_grid_fn_prefix','CS_int_grid_fn_suffix','CS_int_fn','CS_int_Ep_T1_min','CS_int_Ep_T1_max','CS_int_Ep_T1_max_thr','CS_int_relErrThr1','CS_int_relErrThr2',&
	'CS_int_T1_low_min','CS_int_T1_low_max1','CS_int_T1_low_max2','CS_int_T1_high_min1','CS_int_T1_high_min2','CS_int_T1_high_max','CS_int_exclude_large_T1_T2',&
	'CS_int_fn_low','CS_int_appr_low','CS_int_IV_low','CS_int_fn_high','CS_int_appr_high','CS_int_IV_high','CS_int_fn_interm','CS_int_appr_interm','CS_int_IV_interm',&
	'CS_int_fn_low_0','CS_int_appr_low_0','CS_int_IV_low_0','CS_int_fn_high_0','CS_int_appr_high_0','CS_int_IV_high_0','CS_int_fn_interm_0','CS_int_appr_interm_0','CS_int_IV_interm_0',&
	'CS_int_useHeaders0','CS_int_header_CS0','CS_int_colNum_CS0','CS_int_header_relErr0','CS_int_colNum_relErr0','CS_int_isAbsErr0',&

	'CS_int_useHeaders1','CS_int_header_CS1','CS_int_colNum_CS1','CS_int_header_relErr1','CS_int_colNum_relErr1','CS_int_header_rel_diff1','CS_int_colNum_rel_diff1','CS_int_isAbsErr1',&
	'CS_int_useHeaders2','CS_int_header_CS2','CS_int_colNum_CS2','CS_int_header_relErr2','CS_int_colNum_relErr2','CS_int_isAbsErr2',&
	'CS_int_nKnots_min','CS_int_nKnots_max','CS_int_spline_wt_thr','CS_int_np','CS_int_spline_fn_prefix','CS_int_spline_fn_suffix',&

	'in'/
character(30) aliases(5,nAliases)
data aliases/&
	'stage',				'firstStage','lastStage','','',&
	'n_terms_max',			'nterms_max','nterms_max_J','','',&
	'Kmin',					'Kmin1','Kmin2','','',&
	'Kmax',					'Kmax1','Kmax2','','',&
	'K1',					'Kmin1','Kmax1','','',&
	'K2',					'Kmin2','Kmax2','','',&
	'Km',					'Kmin1','Kmax1','Kmin2','Kmax2',&
	'isAbs_K',				'isAbs_K1','isAbs_K2','','',&
	'k2_step',				'k2_step_first','k2_step_last','','',&
	'l',					'lmin','lmax','','',&
	'lm',					'lmax','lmax_MP','','',&
	'R_a_delta',			'R_atom_delta','R_atom_delta+','','',&
	'T1_mode_thr',			'T1_Kmax_mode_thr','T1_CS_mode_thr','','',&
	'dir_V',				'dirV','dirV_aux','','',&
	'del_S',				'del_S_int','del_S_int+','','',&
	'prefix123',			'prefix','prefix2','prefix3','',&
	'prefix23',				'prefix2','prefix3','','',&
	'prefix12',				'prefix','prefix2','','',&
	'prefix13',				'prefix','prefix3','','',&
	'use_current_folder',	'use_current_folder2','use_current_folder3','','',&
	'suffix2',				'suffix2_CS','suffix2_DCS','','',&
	'suffix_3',				'suffix3','suffix3a','','',&
	'prefix_fit',			'prefix_fit_CS','prefix_fit_DCS','','',&
	'Npasses',				'Npasses_CS','Npasses_DCS','','',&
	'tol',					'tol1','tol2','tol3','',&
	'rtol',					'rtol1','rtol2','rtol3','',&
	'thr_corr+',			'thr_corr1+','thr_corr2+','','',&
	'tol_spl',				'tol_spline','tol_spline_fitted','','',&
	'theorSD',				'theorSD_CS','theorSD_DCS','','',&
	'simple_fit',			'simple_fit_CS','simple_fit_DCS','','',&
	'simple_exp',			'simple_exp_CS','simple_exp_DCS','','',&
	'simple_exp_thr',		'simple_exp_thr_CS','simple_exp_thr_DCS1','simple_exp_thr_DCS2','',&
	'simple_exp_thr_DCS',	'simple_exp_thr_DCS1','simple_exp_thr_DCS2','','',&
	'simple_exp_thr_incr',	'simple_exp_thr_CS','simple_exp_thr_DCS1','','',&
	'd_exp',				'd_exp_CS','d_exp_DCS1','d_exp_DCS2','',&
	'd_exp_DCS',			'd_exp_DCS1','d_exp_DCS2','','',&
	'd_exp_incr',			'd_exp_CS','d_exp_DCS1','','',&
	'd_polyn',				'd_polyn_CS','d_polyn_DCS1','d_polyn_DCS2','',&
	'd_polyn_DCS',			'd_polyn_DCS1','d_polyn_DCS2','','',&
	'd_polyn_incr',			'd_polyn_CS','d_polyn_DCS1','','',&
	'd_init',				'd_init_CS','d_init_DCS1','d_init_DCS2','',&
	'd_init_DCS',			'd_init_DCS1','d_init_DCS2','','',&
	'd_init_incr',			'd_init_CS','d_init_DCS1','','',&
	'polyn_thr',			'polyn_thr_CS','polyn_thr_DCS1','polyn_thr_DCS2','',&
	'polyn_thr_DCS',		'polyn_thr_DCS1','polyn_thr_DCS2','','',&
	'polyn_thr_incr',		'polyn_thr_CS','polyn_thr_DCS1','','',&
	'thrCorr_extrap',		'thrCorr_extrap1','thrCorr_extrap2','','',&
	'thrAngle_extrap',		'thrAngle_extrap1','thrAngle_extrap2','','',&
	'T2_thr_mu',			'T2_thr_mu1','T2_thr_mu2','','',&
	'tol_range_ratio_mu',	'tol_range_ratio_mu1','tol_range_ratio_mu2','','',&
	'thr_range_mu',			'thr_range_mu1','thr_range_mu2','','',&
	'tol_mu',				'tol_mu1','tol_mu2','','',&
	'max_corr_mu',			'maxCorr_mu','maxCorr_mu2','','',&
	'min_width_mu',			'minWidth_mu','minWidth_mu2','','',&
	'fitEndOffset_mu',		'fitEndOffset_mu_min','fitEndOffset_mu_max','','',&
	'fitEndOffset_mu0',		'fitEndOffset_mu0_min','fitEndOffset_mu0_max','','',&
	'fit_end_offset_mu',	'fitEndOffset_mu_min','fitEndOffset_mu_max','fitEndOffset_mu0_min','fitEndOffset_mu0_max',&
	'fitRef_mu',			'fitRef_mu1','fitRef_mu2','','',&
	'fitLog_mu',			'fitLog_mu1','fitLog_mu2','','',&
	'ref_mu1',				'fitRef_mu1','compRef_mu','','',&
	'ref_mu2',				'fitRef_mu2','compRef_mu','','',&
	'ref_mu',				'fitRef_mu1','fitRef_mu2','compRef_mu','',&
	'fitDegree_mu',			'fitDegree_mu_min1','fitDegree_mu_max1','fitDegree_mu_min2','fitDegree_mu_max2',&
	'fitDegree_mu1',		'fitDegree_mu_min1','fitDegree_mu_max1','','',&
	'fitDegree_mu2',		'fitDegree_mu_min2','fitDegree_mu_max2','','',&
	'polyn_mode_mu',		'polyn_mode_mu1','polyn_mode_mu2','','',&
	'degree_extrap',		'degree_extrap_min','degree_extrap_max','','',&
	'minDeg',				'minDeg_CS','minDeg_DCS1','minDeg_DCS2','',&
	'maxDeg_DCS',			'maxDeg_DCS1','maxDeg_DCS2','','',&
	'maxDeg_incr',			'maxDeg_CS','maxDeg_DCS1','','',&
	'maxDeg',				'maxDeg_CS','maxDeg_DCS1','maxDeg_DCS2','',&
	'minDeg_DCS',			'minDeg_DCS1','minDeg_DCS2','','',&
	'minDeg_incr',			'minDeg_CS','minDeg_DCS1','','',&
	'deg_CS',				'minDeg_CS','maxDeg_CS','','',&
	'deg_DCS',				'minDeg_DCS1','maxDeg_DCS1','minDeg_DCS2','maxDeg_DCS2',&
	'deg_DCS1',				'minDeg_DCS1','maxDeg_DCS1','','',&
	'deg_DCS2',				'minDeg_DCS2','maxDeg_DCS2','','',&
	'deg_incr',				'minDeg_CS','maxDeg_CS','minDeg_DCS1','maxDeg_DCS1',&
	'polyn_thr_mu',			'polyn_thr_mu1','polyn_thr_mu2','','',&
	'minDeg_mu',			'minDeg_mu1','minDeg_mu2','','',&
	'maxDeg_mu',			'maxDeg_mu1','maxDeg_mu2','','',&
	'deg_mu1',				'minDeg_mu1','maxDeg_mu1','','',&
	'deg_mu2',				'minDeg_mu2','maxDeg_mu2','','',&
	'deg_mu',				'minDeg_mu1','maxDeg_mu1','minDeg_mu2','maxDeg_mu2',&
	'vary_h',				'vary_h_CS','vary_h_DCS','','',&
	'Nfit',					'Nfit_CS','Nfit_DCS','','',&
	'fitRange',				'fitRange_CS','fitRange_DCS','','',&
	'fitRange2',			'fitRange2_CS','fitRange2_DCS','','',&
	'tol_corr',				'tol_corr_CS','tol_corr_DCS','','',&
	'shift_k_mode',			'shift_k_mode_CS','shift_k_mode_DCS','','',&
	'shift_k_max',			'shift_k_max_CS','shift_k_max_DCS','','',&
	'shift_k_max2',			'shift_k_max2_CS','shift_k_max2_DCS','','',&
	'fitRegionRatio',		'fitRegionRatio_CS','fitRegionRatio_DCS','','',&
	'maxMovingAvgErrRatio',	'maxMovingAvgErrRatio_CS','maxMovingAvgErrRatio_DCS','','',&
	'shiftSelection',		'shiftSelection_CS','shiftSelection_DCS','','',&
	'maxShiftErrRatio',		'maxShiftErrRatio_CS','maxShiftErrRatio_DCS','','',&
	'fitFunc',				'fitFunc_CS','fitFunc_DCS','','',&
	'fitFunc2',				'fitFunc2_CS','fitFunc2_DCS','','',&
	'thr_ratio_h',			'thr_ratio_h_CS','thr_ratio_h_DCS','','',&
	'thr_ratio_h2',			'thr_ratio_h2_CS','thr_ratio_h2_DCS','','',&
	'wt_avg',				'wt_avg_CS','wt_avg_DCS','','',&
	'nAvg',					'nAvg_CS','nAvg_DCS','','',&
	'fractAvg',				'fractAvg_CS','fractAvg_DCS','','',&
	'SDratio',				'SDratio_CS','SDratio_DCS','','',&
	'wt_Nfit',				'wt_Nfit_CS','wt_Nfit_DCS','','',&
	'prefix_ref_fn',		'prefix_ref_fn1','prefix_ref_fn2','','',&
	'prefix_ref_pn',		'prefix_ref_pn1','prefix_ref_pn2','','',&
	'prefix_ref1',			'prefix_ref_fn1','prefix_ref_pn1','','',&
	'prefix_ref2',			'prefix_ref_fn2','prefix_ref_pn2','','',&
	'prefix_ref',			'prefix_ref_fn1','prefix_ref_fn2','prefix_ref_pn1','prefix_ref_pn2',&
	'suffix_ref',			'suffix_ref1','suffix_ref2','','',&
	'auto_naming_ref',		'auto_naming_ref1','auto_naming_ref2','','',&
	'name_ref_DCS',			'name_ref_DCS1','name_ref_DCS2','','',&
	'name_ref_SF',			'name_ref_SF1','name_ref_SF2','','',&
	'prefix2_ref',			'prefix2_ref1','prefix2_ref2','','',&
	'col_ref',				'col_ref1','col_ref2','','',&
	'appr_ref',				'appr_ref1','appr_ref2','','',&
	'IV_ref',				'IV_ref1','IV_ref2','','',&
	'nd',					'nd_DCS','nd_F','nd_HG','',&
	'np',					'np1','np2','','',&
	'theta_max',			'theta_max1','theta_max2','','',&
	'theta0',				'theta_min','adapt_theta_min1','adapt_theta_min2','',&
	'splineInt',			'splineInt_min','splineInt_max','','',&
	'splineInt_fitted',		'splineInt_min_fitted','splineInt_max_fitted','','',&
	'splineArg',			'splineArg1','splineArg2','','',&
	'splineArg_fitted',		'splineArg_fitted1','splineArg_fitted2','','',&
	'spl_arg',				'splineArg1','splineArg2','splineArg_fitted1','splineArg_fitted2',&
	'spl_int_min',			'splineInt_min','splineInt_min_fitted','','',&
	'spl_int_max',			'splineInt_max','splineInt_max_fitted','','',&
	'spl_int',				'splineInt_min','splineInt_max','splineInt_min_fitted','splineInt_max_fitted',&
	'n_spl_knots_max',		'nSplineKnots_max','nSplineKnots_max_fitted','','',&
	'splineRef',			'splineRef0','splineRef1','splineRef2','',&
	'splineRef_fitted',		'splineRef_fitted0','splineRef_fitted1','splineRef_fitted2','splineRef_fitted3',&
	'spl_log',				'splineLog','splineLog_fitted','','',&
	'spline_theta_min',		'spline_theta_min1','spline_theta_min2','','',&
	'spline_theta_max',		'spline_theta_max1','spline_theta_max2','','',&
	'spline_int_ratio1_thr','splineIntRatio1_thr','splineIntRatio1_thr_fitted','','',&
	'splineIntRatio_min',	'splineIntRatio_min1','splineIntRatio_min2','','',&
	'splineIntRatio_max',	'splineIntRatio_max1','splineIntRatio_max2','','',&
	'splineIntRatio1',		'splineIntRatio_min1','splineIntRatio_max1','','',&
	'splineIntRatio2',		'splineIntRatio_min2','splineIntRatio_max2','','',&
	'splineIntRatio1_thr_min','splineIntRatio1_thr','splineIntRatio_min1','','',&
	'splineIntRatio1_thr_min_fitted','splineIntRatio1_thr_fitted','splineIntRatio_min_fitted1','','',&
	'spline_theta_min_fitted','spline_theta_min_fitted1','spline_theta_min_fitted2','','',&
	'spline_theta_max_fitted','spline_theta_max_fitted1','spline_theta_max_fitted2','','',&
	'splineIntRatio_min_fitted','splineIntRatio_min_fitted1','splineIntRatio_min_fitted2','','',&
	'splineIntRatio_max_fitted','splineIntRatio_max_fitted1','splineIntRatio_max_fitted2','','',&
	'splineIntRatio_fitted1','splineIntRatio_min_fitted1','splineIntRatio_max_fitted1','','',&
	'splineIntRatio_fitted2','splineIntRatio_min_fitted2','splineIntRatio_max_fitted2','','',&
	'n_splineIntRatio',		'n_splineIntRatio1','n_splineIntRatio2','','',&
	'n_splineIntRatio_fitted','n_splineIntRatio_fitted1','n_splineIntRatio_fitted2','','',&
	'spl_lastIntRatio_thr',	'splineLastIntRatio_thr','splineLastIntRatio_thr_fitted','','',&
	'spl_theta_min',		'spline_theta_min1','spline_theta_min2','spline_theta_min_fitted1','spline_theta_min_fitted2',&
	'spl_theta_max',		'spline_theta_max1','spline_theta_max2','spline_theta_max_fitted1','spline_theta_max_fitted2',&
	'spl_int_ratio1_thr_min','splineIntRatio_min1','splineIntRatio1_thr','splineIntRatio_min_fitted1','splineIntRatio1_thr_fitted',&
	'spl_int_ratio_min1',	'splineIntRatio_min1','splineIntRatio_min_fitted1','','',&
	'spl_int_ratio_min2',	'splineIntRatio_min2','splineIntRatio_min_fitted2','','',&
	'spl_int_ratio_max1',	'splineIntRatio_max1','splineIntRatio_max_fitted1','','',&
	'spl_int_ratio_max2',	'splineIntRatio_max2','splineIntRatio_max_fitted2','','',&
	'n_spl_int_ratio1',		'n_splineIntRatio1','n_splineIntRatio_fitted1','','',&
	'n_spl_int_ratio2',		'n_splineIntRatio2','n_splineIntRatio_fitted2','','',&
	'min_deg_cos',			'minDeg_cos','minDeg_cos_fitted','','',&
	'max_deg_cos',			'maxDeg_cos','maxDeg_cos_fitted','','',&
	'deg_cos0',				'minDeg_cos','maxDeg_cos','','',&
	'deg_cos_fitted',		'minDeg_cos_fitted','maxDeg_cos_fitted','','',&
	'deg_cos',				'minDeg_cos','maxDeg_cos','minDeg_cos_fitted','maxDeg_cos_fitted',&
	'spl_unc_wt',			'splineUnc_wt','splineUnc_wt_fitted','','',&
	'spl_res_wt',			'splineRes_wt','splineRes_wt_fitted','','',&
	'spl_CS_wt',			'splineCS_wt','splineCS_wt_fitted','','',&
	'geom_avg',				'geomAvg','geomAvg_fitted','','',&
	'main_dev_type',		'mainDevType','mainDevType_fitted','','',&
	'dev_cap_type',			'devCapType','devCapType_fitted','','',&
	'spline_theta_range',	'spline_theta_rangeMin','spline_theta_rangeMax','','',&
	'relCorrRangeMax',		'relCorrRangeMax1','relCorrRangeMax2','','',&
	'relSD_CS_mode_thr',	'relSD_CS_mode_thr1','relSD_CS_mode_thr2','','',&
	'output_interm',		'output_interm0','output_interm1','','',&
	'avg_period_min',		'avg_period_min_CS','avg_period_min_DCS','','',&
	'avg_period_max',		'avg_period_max_CS','avg_period_max_DCS','','',&
	'avg_period_CS',		'avg_period_min_CS','avg_period_max_CS','','',&
	'avg_period_DCS',		'avg_period_min_DCS','avg_period_max_DCS','','',&
	'avg_period',			'avg_period_min_CS','avg_period_max_CS','avg_period_min_DCS','avg_period_max_DCS',&
	'adapt_theta_min',		'adapt_theta_min1','adapt_theta_min2','','',&
	'rel_err_tol',			'relErr_tol','relErr_tol_ref','','',&
	'Elwert',				'Elwert1','Elwert2','','',&
	'T1_thr1',				'T1_thr0_1','T1_thr_fitted_1','','',&
	'T2_thr1',				'T2_thr0_1','T2_thr_fitted_1','','',&
	'Ep_thr1',				'Ep_thr0_1','Ep_thr_fitted_1','','',&
	'Z_a_thr1',				'Z_a_thr0_1','Z_a_thr_fitted_1','','',&
	'Z_a_b_thr1',			'Z_a_b_thr0_1','Z_a_b_thr_fitted_1','','',&
	'T1_thr2',				'T1_thr0_2','T1_thr_fitted_2','','',&
	'T2_thr2',				'T2_thr0_2','T2_thr_fitted_2','','',&
	'Ep_thr2',				'Ep_thr0_2','Ep_thr_fitted_2','','',&
	'Z_a_thr2',				'Z_a_thr0_2','Z_a_thr_fitted_2','','',&
	'Z_a_b_thr2',			'Z_a_b_thr0_2','Z_a_b_thr_fitted_2','','',&
	'T1_thr0',				'T1_thr0_1','T1_thr0_2','','',&
	'T2_thr0',				'T2_thr0_1','T2_thr0_2','','',&
	'Ep_thr0',				'Ep_thr0_1','Ep_thr0_2','','',&
	'Z_a_thr0',				'Z_a_thr0_1','Z_a_thr0_2','','',&
	'Z_a_b_thr0',			'Z_a_b_thr0_1','Z_a_b_thr0_2','','',&
	'T1_thr_fitted',		'T1_thr_fitted_1','T1_thr_fitted_2','','',&
	'T2_thr_fitted',		'T2_thr_fitted_1','T2_thr_fitted_2','','',&
	'Ep_thr_fitted',		'Ep_thr_fitted_1','Ep_thr_fitted_2','','',&
	'Z_a_thr_fitted',		'Z_a_thr_fitted_1','Z_a_thr_fitted_2','','',&
	'Z_a_b_thr_fitted',		'Z_a_b_thr_fitted_1','Z_a_b_thr_fitted_2','','',&
	'T1_thr',				'T1_thr0_1','T1_thr_fitted_1','T1_thr0_2','T1_thr_fitted_2',&
	'T2_thr',				'T2_thr0_1','T2_thr_fitted_1','T2_thr0_2','T2_thr_fitted_2',&
	'Ep_thr',				'Ep_thr0_1','Ep_thr_fitted_1','Ep_thr0_2','Ep_thr_fitted_2',&
	'Z_a_thr',				'Z_a_thr0_1','Z_a_thr_fitted_1','Z_a_thr0_2','Z_a_thr_fitted_2',&
	'Z_a_b_thr',			'Z_a_b_thr0_1','Z_a_b_thr_fitted_1','Z_a_b_thr0_2','Z_a_b_thr_fitted_2',&
	'CS_int_useHeaders',	'CS_int_useHeaders0','CS_int_useHeaders1','CS_int_useHeaders2','',&
	'CS_int_isAbsErr',		'CS_int_isAbsErr0','CS_int_isAbsErr1','CS_int_isAbsErr2','',&
	'CS_int_T1_low_max',	'CS_int_T1_low_max1','CS_int_T1_low_max2','','',&
	'CS_int_T1_high_min',	'CS_int_T1_high_min1','CS_int_T1_high_min2','','',&
	'CS_int_Ep_T1',			'CS_int_Ep_T1_min','CS_int_Ep_T1_max','','',&
	'CS_int_relErrThr',		'CS_int_relErrThr1','CS_int_relErrThr2','','',&
	'CS_int_T1_min',		'CS_int_T1_low_min','CS_int_T1_high_min2','','',&
	'CS_int_T1_max',		'CS_int_T1_high_max','CS_int_T1_low_max2','','',&
	'CS_int_input_fn',		'CS_int_fn_low','CS_int_fn_high','CS_int_fn_interm','',&
	'CS_int_appr',			'CS_int_appr_low','CS_int_appr_high','CS_int_appr_interm','',&
	'CS_int_IV',			'CS_int_IV_low','CS_int_IV_high','CS_int_IV_interm','',&
	'CS_int_input_fn_0',	'CS_int_fn_low_0','CS_int_fn_high_0','CS_int_fn_interm_0','',&
	'CS_int_appr_0',		'CS_int_appr_low_0','CS_int_appr_high_0','CS_int_appr_interm_0','',&
	'CS_int_IV_0',			'CS_int_IV_low_0','CS_int_IV_high_0','CS_int_IV_interm_0','',&
	'CS_int_nKnots',		'CS_int_nKnots_min','CS_int_nKnots_max','',''/
integer parmTypes(nParms) ! types of the parameters (2 - double precision, 1 - integer, 0 - character*256)
data parmTypes/2,2,2,2,1,1,1,2,1,2,1,2,2,2,1,1,   1,2,2,2,1,1,1,1,1,1,1,1,1,   1,1,1,2,1,1,1,1,2,2,2,2,2,2,2,2,2,1,1,   2,2,2,1,1,2,   1,2,2,2,2,1,1,&
	2,1,2,1,1,0,0,2,2,0,0,0,0,0,2,0,1,   1,1,1,0,1,1,0,1,2,   1,1,1,1,2,2,1,2,1,1,0,1,0,0,0,1,1,1,1,1,1,1,   2,2,2,2,2,2,2,2,2,1,   1,1,1,1,1,2,2,2,2,2,2,2,2,2,1,1,2,1,&
	2,2,2,2,2,1,1,2,2,1,1,1,2,2,   2,2,1,2,2,2,1,2,2,2,   2,2,2,2,2,2,2,1,1,1,1,   2,2,2,2,2,2,2,2,2,1,2,2,1,2,1,1,   1,1,1,1,2,1,1,1,1,1,1,1,1,2,2,1,&
	1,1,1,1,2,2,2,2,2,2,2,2,2,2,2,2,   2,2,2,2,2,2,2,2,2,2,1,   1,1,1,1,1,1,2,1,1,1,   1,1,1,1,1,1,2,2,1,1,1,   1,1,1,1,2,1,1,1,1,1,1,2,2,&
	2,2,2,2,1,1,2,2,1,1,1,1,2,2,1,   1,2,2,1,2,2,1,1,2,2,2,   2,2,2,2,2,1,1,2,1,1,1,   1,1,1,1,1,1,1,1,1,2,2,1,0,1,0,0,1,1,   2,2,1,2,2,1,1,2,&
	2,2,2,2,2,1,1,2,1,1,   1,1,1,1,1,1,1,1,   1,1,1,1,1,1,1,1,1,2,1,1,1,1,1,2,   2,2,2,2,2,2,1,2,   2,2,1,1,2,2,2,2,2,1,1,&
	1,1,2,2,2,2,1,1,0,0,0,1,0,0,1,1,1,1,0,0,1,   2,2,2,2,2,2,2,2,2,2,   2,2,2,2,2,2,2,2,2,2,   1,1,1,1,0,0,0,0,0,0,   1,1,0,0,0,0,0,0,1,1,&
	2,1,2,2,2,2,1,1,1,1,1,2,2,2,2,1,1,   1,1,1,1,1,1,1,1,1,1,1,   1,1,1,1,0,0,0,1,1,   1,2,2,2,2,2,2,2,2,2,2,1,   2,1,1,2,2,1,2,1,&
	1,0,0,0,0,0,2,2,2,2,2,   2,2,2,2,2,2,1,   0,1,1,0,1,1,0,1,1,   0,1,1,0,1,1,0,1,1,   1,0,1,0,1,1,&
	1,0,1,0,1,0,1,1,   1,0,1,0,1,1,   1,1,2,1,0,0,&
	0/
logical parmSpecified_cmdLine(nParms),parmSpecified(nParms),aliasSpecified_cmdLine(nAliases),aliasSpecified(nAliases),is_comment
integer nargs,iargc,iarg,ftell
double precision T1_bp(n_T1_bp),Ep_T1_bp(n_Ep_T1_bp),lmax_MP_ratio0,lmax_MP_ratio_max,kmax_fact
data T1_bp/1d-5,1d-4,1d-3,1d-2,1d-1,1d0,3d0,1d1/,Ep_T1_bp/0d0,1d-1,4d-1,0.95d0/
integer kmax_default(n_Ep_T1_bp,n_T1_bp1)
data kmax_default/&
	20,15,15,10,& ! T1 <= 10 eV (Ep/T1 = 0, 0.1, 0.4, 0.95)
	30,25,25,20,& ! T1 = 100 eV
	40,35,30,30,& ! T1 = 1 keV
	60,50,40,40,& ! T1 = 10 keV
	100,80,60,60/ ! T1 = 100 keV
integer kmax_default_MeV(n_Ep_T1_bp,n_T1_bp-n_T1_bp1+1,2),kmax_default_MeV_0(n_T1_bp-n_T1_bp1+1,2)
data kmax_default_MeV/&
	!accuracy_level = 1:
	100,80,60,60,& ! T1 = 100 keV
	130,100,80,80,& ! T1 = 1 MeV 
	160,130,130,100,& ! T1 = 3 MeV
	450,400,320,240,& ! T1 >= 10 MeV
	!accuracy_level = 2:
	100,80,60,60,& ! T1 = 100 keV
	160,130,130,100,& ! T1 = 1 MeV
	200,160,160,130,& ! T1 = 3 MeV
	500,500,400,300/ ! T1 >= 10 MeV (the first number in this row must be the largest one in the array kmax_default_MeV)
data kmax_default_MeV_0/&
	!accuracy_level = 1:
	100,& ! T1 = 100 keV
	130,& ! T1 = 1 MeV 
	160,& ! T1 = 3 MeV
	450,& ! T1 >= 10 MeV
	!accuracy_level = 2:
	100,& ! T1 = 100 keV
	170,& ! T1 = 1 MeV
	250,& ! T1 = 3 MeV
	500/ ! T1 >= 10 MeV (this number must be the largest one in the array kmax_default_MeV_0)
integer :: Z_plus=7,kmax_default_MeV_plus=20,kmax_default_MeV_0_plus=50,kmax_default_MeV_max,kmax_default_MeV_0_max
integer :: kmax_default_MeV_plus2=50,kmax_default_MeV_0_plus2=100 ! for use at T1 > 3MeV
! (if Z = 1 and 1MeV <= T1 <= 3MeV, kmax_default_MeV will be increased by kmax_default_MeV_plus and capped
!           at kmax_default_MeV_max, which is equal to the largest element in the initial array kmax_default_MeV;
! if 1 < Z < Z_plus and 1MeV <= T1 <= 3MeV, kmax_default_MeV(T1>=1MeV) will be increased by a value obtained
!           by linear interpolation with respect to Z and capped at kmax_default_MeV_max;
! if T1 > 3MeV, kmax_default_MeV_plus2 will be used instead of kmax_default_MeV_plus;
! if Ep = 0, the mentioned increase and maximum value are defined using the variables whose name ends with
!           "_0_plus" or "_0_plus2", and the array kmax_default_MeV_0)
integer n_tol_test,nTaylorCoefs,parm_aliasNum(nParms),alias_parmNum(4,nAliases)
parameter(n_tol_test=6)
double precision tol_test(n_tol_test)
data tol_test/1d-3,2d-3,5d-3,1d-2,2d-2,5d-2/
integer vary_h_CS_default(2),vary_h_DCS_default(2)
!data vary_h_CS_default/50,100/,vary_h_DCS_default/5,10/
data vary_h_CS_default/10,20/,vary_h_DCS_default/0,0/

double precision pi,e_log10,alpha
common/CONST0/ pi, e_log10, alpha, nterms_max
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
double precision c1,expFact1, c2,expFact2
data c1/0.7111d0/,c2/0.2889d0/,expFact1/0.175d0/,expFact2/1.6625d0/

double precision DCS_prev(0:1801),screening_correction(0:1801),absErr_prev(0:1801),relErr_prev(0:1801),elapsed_prev
integer appr_prev,IV_prev,nEval_prev(0:1801)
common/ScrCorr/ appr_prev,IV_prev,DCS_prev,screening_correction,absErr_prev,relErr_prev,nEval_prev,elapsed_prev

common /nuclear_parms/ mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model

integer(2) :: S_file_version=27
integer :: program_version,vary_h_max=1000
integer(8) program_timestamp
character(30) version_string

logical warning
common/warn/ warning
warning=.false.

version_string='1.5.8.10' ! must not start with a space

print *
print '(A)', ' BREMS v'//trim(version_string)
print *

version_string=' '//trim(version_string)//'.'
j=1
k=1
n=0
do i=2,len_trim(version_string)
	if (n==4) stop 'Error: the number of components of the version number is greater than 4.'
	if (version_string(i:i)/='.') cycle
	if (i-k<2.or.i-k>3) stop 'Error: at least one component of the version number is either missing or too long.'
	if (i-k==2) then
		version_string(j:j)='0'
	else ! i - k = 3
		version_string(j:j)=version_string(i-2:i-2)
	end if
	version_string(j+1:j+1)=version_string(i-1:i-1)
	j=j+2
	k=i
	n=n+1
end do
if (n<4) stop 'Error: the number of components of the version number is less than 4.'
read(version_string,'(I8)') program_version

call getarg(0,buffer)
call file_time(buffer,len_trim(buffer),program_timestamp)
if (program_timestamp<=0) then
	print *, 'Warning: the timestamp of the current executable file could not be determined.'
	print *
	program_timestamp=0
end if

pi=3.1415926535897932384626433832795d0
alpha=1d0/137.0359991d0

kmax_default_MeV_max=kmax_default_MeV(1,n_T1_bp-n_T1_bp1+1,2)
kmax_default_MeV_0_max=kmax_default_MeV_0(n_T1_bp-n_T1_bp1+1,2)

parmSpecified_cmdLine=.false.
parmSpecified=.false.
aliasSpecified_cmdLine=.false.
aliasSpecified=.false.
call CheckParmNames(nParms,parmNames,parmTypes,nAliases,aliases,parm_aliasNum,alias_parmNum)

Z=0d0 ! The atomic number must be specified by the user
T(1)=-1d0 ! The kinetic energy of the incident electron must be specified by the user
T(2)=-2d0 ! Either the final kinetic energy of the electron T(2) or the photon energy Ep must be specified by the user
Ep=-2d0 ! Either the final kinetic energy of the electron T(2) or the photon energy Ep must be specified by the user
IV=0 ! if not specified by the user, will be set to the default value
nterms_max=100
nterms_max_J=150
nmult_ratio=0d0
nterms3_max=20
pr_transition_specified=.false.
iExact=0
step(1)=1d-3
pr_incr=1d-1
r_incr_max=0d0 ! if not specified by the user, will be set to the default value
nPoints=1000000000
method=3
S_data=3
pr_Bessel=0d0
T1_Kmax_mode_thr=1d1
T1_CS_mode_thr=1d1
T2_CS_mode_thr=3d0
relCorr_CS_mode_thr=3d-1
relSD_CS_mode_thr(1)=5d-2
relSD_CS_mode_thr(2)=5d-3
!relSD_CS_mode_thr(2)=1d-2
relDiff_CS_mode_thr=2d-2
relCorr_spl_theta_CS_mode_thr=1d-2
retry_CS_mode=.true.
tip_thr=0.1d0
!tip_thr=0.07d0
!tip_thr=0.03d0
Kmin(1)=1
Kmax(1)=-sz-1 ! if not specified by the user, will be set to the default value
isAbs0_K(1)=-1 ! if not specified by the user, isAbs0_K(1) will be set to the default value
Kmin(2)=1
Kmax(2)=-sz-1 ! if not specified by the user, will be set to the default value
isAbs0_K(2)=-1 ! if not specified by the user, isAbs0_K(2) will be set to the default value
k2_breakpoint(1)=1 ! if not specified by the user, will be set to the default value
k2_step_first=-1 ! if not specified by the user, will be set to the default value
k2_step_last=-1 ! if not specified by the user, will be set to the default value
lmin=0
lmax=-1 ! if not specified by the user, will be set to the default value
lmax_MP=-1 ! if not specified by the user, will be set to the value calculated using lmax_MP_ratio
lmax_MP_ratio=0d0 ! if lmax_MP is not specified by the user and lmax_MP_ratio is zero, then lmax_MP_ratio will be set to the default value
l_interp1=-2 ! if not specified by the user, will be set to the default value
l_step_incr=0 ! if not specified by the user, will be set to the default value
l_step_max=0 ! if not specified by the user, will be set to the default value
l_k2_thr=-1 ! if not specified by the user, will be set to the default value
tol_A=-1d0 ! if not specified by the user, will be set to the default value
tol_delta=2d0 ! if not specified by the user, will be set to the default value
pr_transition2=0.5d0 ! if not specified by the user, will be set to the default value
R_atom=-0.5d0 ! if not specified by the user, will be set to the default value
R_atom_delta=0d0
r0_Kmax_p_min=1.1d0
tol_V=0d0 ! if not specified by the user, will be set to the default value
delta_V_max=-1d0 ! if not specified by the user, will be set to the default value
acc_fact=1d0
j_QP=-1 ! if not specified by the user, will be set to the default value
j_file=0

T1_Kmax_mode_thr_plus(0)=1d0
T1_Kmax_mode_thr_plus(1)=10d0
T1_Kmax_mode_thr_plus(2)=85d0
Kmax1_min_plus=500
Kmax1_max_plus=2000
R_atom_delta_plus=0d0

Q_last=1d0 ! if not specified by the user, will be set to the default value
ndp=1 ! if not specified by the user, will be set to the default value
tol_test_a=1d-6
iTestRun=1
iSkip=-1
prefix=''
suffix=''
r_fileName=0d0
Ep00_specified=.false.
prefix0_specified=.false.
suffix0_specified=.false.
dirV='V/Kohn-Sham/'
dirV_aux='V/Kohn-Sham/'
fn_V=''
r_spline=-1d0
file_r_spline=''
start_suffix=0
Jtest_interval=-1
Jtest_period=20
update_n=0
prefix_suffix_n=''
split_n=0
split_a=0
splitInfo='SplitInfo.txt'
piece_n=0
piece_a=0

V_parms=2
Taylor=1
expInterp=1
expExtrap=1
file_parms='FitData.txt'
file_parms_lo='FitData_lo.txt'
file_Taylor='TaylorCoefs.txt'
appr=-3 ! if not specified by the user, will be set to the default value
quad=1
Z_V=0

Zi_V=0d0
Zi=0d0
expn=0d0
expn_lo=0d0
factor=0d0
factor_lo=0d0

rmin=1d1
rmax=1d4
nr=601

nuclear_model=-3
mass=0d0
Rn=0d0
lred_Rn_thr=40d0
Rn_max=20d0
Rn_grid=400
V_scr_0=1
Rc=0d0
R_1=0d0
R_2=0d0

lmax2=-1 ! if not specified by the user, will be set to the default value
k12ratio=0 ! if not specified by the user, will be set to the default value
k2_excl_last=-1 ! if not specified by the user, will be set to the default value
lmax_decr_specified=.false.
angles_specified=.false.
theta_min=0d0
theta_max(1)=-1d0 ! if not specified by the user, will be set to the default value
np(1)=-1 ! if not specified by the user, will be set to the default value
theta_max(2)=18d1
np(2)=-1 ! if not specified by the user, will be set to the default value
iCalculate=1
prefix2=''
use_current_folder2=0
suffix2_CS=''
suffix2_DCS=''
dir_3j='3j'
lock_3j=0
update_3j_start=81
update_3j_end=160
update_3j_format=0
only_3j=0
start_3j=81
end_3j=2000

!thr_corr_plus(1)=0.3d0
!thr_corr_plus(2)=0.1d0
thr_corr_plus(1)=0.99d0
thr_corr_plus(2)=0.05d0
thr_corrRatio_plus=1d1
thr_diff_plus=3d-2
thr_relSD_plus=3d-2
!theta_width_min_plus=5d0
theta_width_min_plus=3d0
theta_width_max_plus=30d0
theta_min_plus=30d0
extrap_offset_plus=20d0
n_extrap_plus=5

Npasses_CS=0 ! if not specified by the user, will be set to the default value. Npasses_CS can be set to 2 only when shift_k_mode_CS > 1.
Npasses_DCS=0 ! if not specified by the user, will be set to the default value. Npasses_DCS can be set to 2 only when shift_k_mode_DCS > 1.
fit_SF_DCS=2
kmax_fit=-1 ! kmax_fit=-1 indicates all available data. If kmax_fit=-2, then it will be reset to min(Kmax1,Kmax2) automatically
kmin_fit=1 ! if kmin_fit<1, then it will be reset to the initial value of max(Kmax1,Kmax2)/2 automatically
tol(1)=1d-6
tol(2)=1d-6
tol(3)=1d-9
rtol(1)=1d-9
rtol(2)=1d-9
rtol(3)=1d-9
tol_range_max=2d-2
tol_range_max2=5d-2
tol_err_test=0d0
theorSD_CS=1
theorSD_DCS=1
err_corr_ratio=1d-1
fitMode=1

thrCorr_extrap(1)=0.05d0
thrCorr_extrap(2)=0.3d0
maxPosCorr_extrap=1d0
minRatio_extrap=0.03d0
start_extrap=110d0
minPoints_extrap=31
nFit_extrap=21
thrAngle_extrap(1)=160d0
thrAngle_extrap(2)=170d0
degree_extrap_min=1
degree_extrap_max=10
fitRef_extrap=1
maxChange_extrap=0.4d0
maxDiff_mu_extrap=0d0

T2_thr_mu(1)=1d0
T2_thr_mu(2)=0.1d0
mode_mu=3
thrCorr_mu=0d0
maxCorr_mu=0.3d0
minWidth_mu=20d0
minPoints_mu=30
maxCorr_mu2=0.02d0
minWidth_mu2=140d0
maxDev_mu=0.02d0
!maxDev_mu=0.1d0
kmax_ratio_mu=0.5d0
start_angle_mu=-1d0
end_angle_mu=-1d0
tol_range_ratio_mu(1:2)=0.3d0
thr_range_mu(1)=181d0
thr_range_mu(2)=120d0
thr_range_mu_specified(1:2)=.false.
tol_mu(1:2)=0.1d0
fitStart_mu=90d0
fitEndOffset_mu_min=20d0
fitEndOffset_mu_max=30d0
fitEndOffset_mu0_min=2d0
fitEndOffset_mu0_max=12d0
n_fitEndOffset_mu=11
fitStartOffset_mu=0d0
fitEnd_mu=80d0
MA_period_theta_mu=0
theta_mu=-110d0
OF_type_mu=2
!OF_type_mu=3
DCS_fit_mu=2
fitRef_mu(1:2)=-1
!fitRef_mu(1:2)=4
fitLog_mu(1:2)=0
!fitLog_mu(1:2)=2
tol_corr_mu=0.5d0
!tol_corr_mu=0.2d0
fitDegree_mu_min(1)=3
fitDegree_mu_max(1)=3
fitDegree_mu_min(2)=1
fitDegree_mu_max(2)=20
!fitDegree_mu_max(2)=30
polyn_mode_mu(1:2)=2
compRef_mu=1
output_mu=0
mu=0d0
mu_ref_max=-1d0
!mu_ref_max=2d0
verbosity_mu=0
! The next six parameters are counterparts of polyn_thr_DCS(1:2), maxDeg_DCS(1:2), and minDeg_DCS(1:2),
! to be used inside the angular range of approximately constant scale factor "mu":
polyn_thr_mu(1)=0.2d0
polyn_thr_mu(2)=-1d0
maxDeg_mu(1:2)=6 ! the maximum allowed value is 27
minDeg_mu(1:2)=0

simple_fit_CS=0
simple_fit_DCS=0
simple_exp_CS=0
simple_exp_DCS=2
simple_exp_thr_CS=1d-2
simple_exp_thr_DCS(1:2)=simple_exp_thr_CS
d_exp_CS=1d0
d_exp_DCS(1:2)=d_exp_CS
d_polyn_CS=0.5d0
d_polyn_DCS(1:2)=d_polyn_CS
d_init_CS=dexp(-5d0)
d_init_DCS(1:2)=d_init_CS
polyn_thr_CS=0.2d0
polyn_thr_DCS(1)=polyn_thr_CS
polyn_thr_DCS(2)=-1d0
maxDeg_CS=6 ! the maximum allowed value is 27
maxDeg_DCS(1:2)=maxDeg_CS ! the maximum allowed value is 27
minDeg_CS=0
minDeg_DCS(1:2)=0
polyn_relErr_tol=5d-2
vary_h_CS=vary_h_max+1 ! if not specified by the user, will be set to the default value
vary_h_DCS=vary_h_max+1 ! if not specified by the user, will be set to the default value
fit_test=.true.
Nfit_CS=0
Nfit_DCS=0
fitRange_CS=-1 ! if not specified by the user, will be set to the default value
fitRange_DCS=-1 ! if not specified by the user, will be set to the default value
fitRange2_CS=-1 ! if not specified by the user, will be set to the default value
fitRange2_DCS=-1 ! if not specified by the user, will be set to the default value
tol_corr_CS=5d-3
tol_corr_DCS=5d-3
tol_Nfit=10
output_interm0=0
output_interm1=0
avg_period_min_CS=0 ! if not specified by the user, will be set to the default value
avg_period_max_CS=0 ! if not specified by the user, will be set to the default value
avg_period_min_DCS=0 ! if not specified by the user, will be set to the default value
avg_period_max_DCS=0 ! if not specified by the user, will be set to the default value
avg_period_max_ratio=0.25d0
shift_k_mode_CS=1
shift_k_mode_DCS=1
shift_k_max_CS=-1 ! if not specified by the user, will be set to the default value
shift_k_max_DCS=-1 ! if not specified by the user, will be set to the default value
shift_k_max2_CS=19
shift_k_max2_DCS=19
shift_k_max_ratio=0.25d0 ! used only with shift_k_mode = 1
range_ratio_max=1d1
fitRegionRatio_CS=0.8d0 ! used only with shift_k_mode_CS > 1 (during the first pass)
fitRegionRatio_DCS=0.8d0 ! used only with shift_k_mode_DCS > 1 (during the first pass)
maxMovingAvgErrRatio_CS=1d30 ! used only with shift_k_mode_CS > 1 (during the first pass)
maxMovingAvgErrRatio_DCS=1d30 ! used only with shift_k_mode_DCS > 1 (during the first pass)
shiftSelection_CS=1 ! used only with shift_k_mode_CS > 1 (during the first pass)
shiftSelection_DCS=4 ! used only with shift_k_mode_DCS > 1 (during the first pass)
maxShiftErrRatio_CS=1d0 ! used only with shift_k_mode_CS > 1, can be greater than 1 only when Npasses_CS=1
maxShiftErrRatio_DCS=1d0 ! used only with shift_k_mode_DCS > 1, can be greater than 1 only when Npasses_DCS=1
fitFunc_CS=2
fitFunc_DCS=2
fitFunc2_CS=2
fitFunc2_DCS=2
maxRelErr=-1d0 ! if not specified by the user, will be set to the default value
maxRelErr2=-1d0 ! if not specified by the user, will be set to the default value

splineFit_wt=-1

kmax_spline=-1 ! if kmax_spline <= 0, then it will be reset to kmax_fit
spline_theta_min(1:2)=10d0
n_spline_theta_min=1
spline_theta_max(1)=170d0
spline_theta_max(2)=180d0
n_spline_theta_max=6
splineExt=0
relRange_thr=0.1d0
maxRelDev_spl=0.1d0
maxRelDev_spl_ratio=10d0
splineIntRatio1_thr=0d0
splineIntRatio_min(1:2)=1d-10
splineIntRatio_max(1:2)=1d10
n_splineIntRatio(1:2)=-21
splineLastIntRatio_thr=1d0
splineInt_min=3
splineInt_max=60
nSplineKnots_max=62 ! no limitation
splineRef(0:1)=1
splineRef(2)=0
splineArg(1)=1
splineArg(2)=2
splineLog=2
splineUnc_wt=0
splineRes_wt=1
!splineUnc_wt=1
!splineRes_wt=0
splineCS_wt=0
geomAvg=1
mainDevType=2
devCapType=2
minDeg_cos=1
maxDeg_cos=3
tol_spline=1d-4
max_min_ratio_thr=10d0

MA_file=0
suffix_MA='_MA'
extrap_files=0
suffix_spline='_spline'
suffix_extrap='_spline_extrap'

spline_combine=0
!spline_combine=1

spline_theta_min_fitted(1:2)=0d0
n_spline_theta_min_fitted=1
spline_theta_max_fitted(1)=100d0
spline_theta_max_fitted(2)=180d0
n_spline_theta_max_fitted=17
splineExt_fitted=-2
!splineExt_fitted=-1
relCorr_thr=-0.3d0
splineIntRatio1_thr_fitted=0d0
splineIntRatio_min_fitted(1:2)=1d-10
splineIntRatio_max_fitted(1:2)=1d10
n_splineIntRatio_fitted(1:2)=-21
splineLastIntRatio_thr_fitted=1d0
splineInt_min_fitted=10
splineInt_max_fitted=180
nSplineKnots_max_fitted=62 ! no limitation
splineRef_fitted(0)=-1
splineRef_fitted(1)=1
splineRef_fitted(2)=0
splineRef_fitted(3)=-1
splineArg_fitted(1:2)=2
splineLog_fitted=2
splineDiff_wt=1 ! used only when spline_combine=1
splineUnc_wt_fitted=1
splineRes_wt_fitted=1
splineCS_wt_fitted=1
!splineCS_wt_fitted=0
CS_ref_spline=0d0 ! if splineCS_wt_fitted=1, then CS_ref_spline will be assigned the default value
splineSF_wt=0
geomAvg_fitted=0
mainDevType_fitted=3
!mainDevType_fitted=0
!mainDevType_fitted=2
devCapType_fitted=2
minDeg_cos_fitted=1
maxDeg_cos_fitted=3
tol_spline_fitted=1d-4

spline_maxRelErr=1d-1
spline_tolRelSD=1d-2
spline_theta_rangeMin=0d0 ! if not specified by the user, will be set to the default value
spline_theta_rangeMax=0d0 ! if not specified by the user, will be set to the default value
relCorrRangeMax(1:2)=0d0
n_relCorrRangeMax=1
tol_0wt=0.5d0
!tol_0wt=0.4d0
smallAngleFraction=1d0 ! used only when spline_theta_min_fitted > 0, has no effect when equal to 1

spline_theta_max_thr=80d0
!spline_theta_max_thr=-80d0 ! a negative value of this parameter indicates that spline_theta_max must be determined from the magnitude of the large-angle distortion

iFit=1
nErrMax=-1 ! if not specified by the user, will be set to the default value
thr_ratio_h_CS=1d0
thr_ratio_h_DCS=1d10
thr_ratio_h2_CS=1d0
thr_ratio_h2_DCS=1d10
d_h_thr=2d-3
wt_avg_CS=1
wt_avg_DCS=1
nAvg_CS=5
nAvg_DCS=5
fractAvg_CS=0.25d0
fractAvg_DCS=0.5d0
!fractAvg_DCS=1d0 ! all successful "shifts" will be assigned equal weights
SDratio_CS=3d0
SDratio_DCS=3d0
wt_Nfit_CS=1
wt_Nfit_DCS=1
prefix_fit_CS=''
prefix_fit_DCS=''
prefix3=''
use_current_folder3=0
suffix3=''
suffix3a=''
verbosity=0
lmax3=-1
lmax_decr3=1
Kmax12=0
fn_lmax3='.'
folder_CS='.'
checkTabPos=.true.

T1_thr0(1:2)=-1d0 ! if not specified by the user, will be set to the default value
T2_thr0(1:2)=-1d0 ! if not specified by the user, will be set to the default value
Ep_thr0(1:2)=-1d0 ! if not specified by the user, will be set to the default value
Z_a_thr0(1:2)=1d0 ! no limitation, because the maximum value of Z*alpha is less than 1
Z_a_b_thr0(1:2)=1d10 ! no limitation (both reference functions will always be used)

T1_thr_fitted(1:2)=-1d0 ! if not specified by the user, will be set to the default value
T2_thr_fitted(1:2)=-1d0 ! if not specified by the user, will be set to the default value
Ep_thr_fitted(1:2)=-1d0 ! if not specified by the user, will be set to the default value
Z_a_thr_fitted(1:2)=1d0 ! no limitation, because the maximum value of Z*alpha is less than 1
Z_a_b_thr_fitted(1:2)=1d10 ! no limitation (both reference functions will always be used)

appr_ref(1)=0
appr_ref(2)=-2
IV_ref(1)=0
IV_ref(2)=0
prefix_ref_fn(1:2)=''
prefix_ref_pn(1:2)=''
suffix_ref(1:2)=''
auto_naming_ref(1:2)=1
name_ref_DCS(1)='ref1_DCS.txt'
name_ref_DCS(2)='ref2_DCS.txt'
name_ref_SF(1)='ref1_SF.txt'
name_ref_SF(2)='ref2_SF.txt'
prefix2_ref(1:2)='_fitted_'
col_ref(1:2)=2

T2_min_Born=0.5d0
Z_max_Born=2
relErr_tol=1d-5 ! Used only in the case of numerical integration of the TDCS (appr=0 and nd_DCS=0, or appr<0).
relErr_tol_ref=2d-3
relErr_tol_spl=1d-4
tol_change_HG=1d-9 ! Used only with appr < 0. Negative values are equivalent to zero.
nTries_max_HG=4 ! Used only with appr < 0 and tol_change_HG > 0.
err_test_int_HG=11  ! Used only with appr < 0 and tol_change_HG > 0. 
nd_DCS=200 ! Calculation of the analytical expression of the screened-Born-approximation DCS with precision of 200 significant digits
nd_F=30 ! Calculation of the atomic form factor at quadruple precision
nd_HG=15 ! Calculation of the hypergeometric function at double precision
x_HG_transform_thr=0.7d0
T1_scrCorr_mode_thr=1d-2
adapt_theta_min(1)=0d0 ! if adapt_theta_min < 0, the SDCS corresponding to the Born approximation will not be calculated by triple numerical adaptive integration of the TDCS
adapt_theta_min(2)=-1d0 ! if adapt_theta_min < 0, the SDCS corresponding to the SM approximation will not be calculated by triple numerical adaptive integration of the TDCS
Elwert(1:2)=1

Z_def=-1 ! if not specified by the user, will be set to the default value (when Z_def=0, it will be set equal to Z)

accuracy_level=0 ! if not specified by the user, will be set to the default value
firstStage=1
lastStage=3
overwrite=-1 ! if not specified by the user, will be ignored
del_S_int=.false.
del_S_int_plus=.false.
del_S_n=.true.
del_CS=1
additionalFiles_fit=.false.
show_CPU_time=.false.

R_atom_max=1d-6
nexp_min=2
nexp_max=50
rmax_R_atom_ratio_min=0.02d0
rmax_R_atom_ratio_max=0.1d0
nTries_rmax=81
V_max_large_r_max_ratio=10d0
nTaylorCoefs_max=200

CS_int=0
CS_int_T1_fn='CS_int_T1.txt'
CS_int_Ep_T1_fn=''
CS_int_grid_fn_prefix='CS_int/CS_int_'
CS_int_grid_fn_suffix=''
CS_int_fn=''
!CS_int_fn='CS_int.txt'
CS_int_Ep_T1_min=0.1d0
CS_int_Ep_T1_max=0.95d0
CS_int_Ep_T1_max_thr=1d0
CS_int_relErrThr(1:2)=0.05d0
CS_int_T1_low_min=1d-1
CS_int_T1_low_max(1)=1d1
CS_int_T1_low_max(2)=0d0
CS_int_T1_high_min(1)=5d1
CS_int_T1_high_min(2)=0d0
CS_int_T1_high_max=3d2
CS_int_exclude_large_T1_T2=1

CS_int_fn_low(1)='CS_fitted.txt'
CS_int_appr_low(1)=1
CS_int_IV_low(1)=0
CS_int_fn_high(1)='CS_Born_SM.txt'
CS_int_appr_high(1)=-2
CS_int_IV_high(1)=2
CS_int_fn_interm(1)='CS_fitted.txt'
CS_int_appr_interm(1)=1
CS_int_IV_interm(1)=0

CS_int_fn_low(0)=''
CS_int_appr_low(0)=2
CS_int_IV_low(0)=3
CS_int_fn_high(0)=''
CS_int_appr_high(0)=2
CS_int_IV_high(0)=3
CS_int_fn_interm(0)=''
CS_int_appr_interm(0)=2
CS_int_IV_interm(0)=3

CS_int_useHeaders(0)=1
CS_int_header_CS(0)='CS_brems'
CS_int_colNum_CS(0)=39
CS_int_header_relErr(0)='CS_brems_relErr'
CS_int_colNum_relErr(0)=42
CS_int_header_rel_diff(0)=''
CS_int_colNum_rel_diff(0)=0
CS_int_isAbsErr(0)=0

CS_int_useHeaders(1)=1
CS_int_header_CS(1)='CS_fitted[k->Inf]'
CS_int_colNum_CS(1)=39
CS_int_header_relErr(1)='CS_fitted_relSD'
CS_int_colNum_relErr(1)=56
CS_int_header_rel_diff(1)='rel_diff'
CS_int_colNum_rel_diff(1)=41
CS_int_isAbsErr(1)=0

CS_int_useHeaders(2)=1
CS_int_header_CS(2)='CS'
CS_int_colNum_CS(2)=17
CS_int_header_relErr(2)='relErr_CS'
CS_int_colNum_relErr(2)=19
CS_int_header_rel_diff(2)=''
CS_int_colNum_rel_diff(2)=0
CS_int_isAbsErr(2)=0

CS_int_nKnots_min=-7 ! seven or eight grid points inside each inter-knot interval
CS_int_nKnots_max=-4 ! four or five grid points inside each inter-knot interval
CS_int_spline_wt_thr=1d-2 ! weighting of squared residuals by (CS_int_spline_wt_thr / |relative uncertainty|) ^ 2 when the ratio in parentheses is < 1
CS_int_np=0
CS_int_spline_fn_prefix='CS_int_'
CS_int_spline_fn_suffix='_spline'

nInputFiles=0
curInputFile=0

nargs=iargc()
if (nargs==0) goto 3
iarg=1
call getarg(1,buffer)
source_name=' on the command line'
ier=0
1 do while(ier==0)
	call ReadParameter(buffer,source_name,nParms,parmNames,parmTypes,nAliases,aliases,alias_parmNum,num,d,i,c,is_comment)
	if (is_comment) goto 2
	if (num>0) then
		nPrm=1
		parmNum(1)=num
	else
		num=-num
		if (aliasSpecified(num).and.(curInputFile==0.or.(.not.aliasSpecified_cmdLine(num)))) then
			write(6, '(''Error'',A,'': duplicate specification of parameter "'',A,''".'')') trim(source_name),trim(aliases(1,num))
			print *
			stop
		end if
		aliasSpecified(num)=.true.
		if (curInputFile/=0.and.aliasSpecified_cmdLine(num)) then
			write(6, '(''Specification of parameter "'',A,''" in the input file overridden by the corresponding command-line argument.'')') trim(aliases(1,num))
			goto 2
		end if
		do j=1,4
			if (alias_parmNum(j,num)==0) exit
			parmNum(j)=alias_parmNum(j,num)
		end do
		nPrm=j-1
	end if
	do j=1,nPrm
		num=parmNum(j)
		if (num<nParms.and.parmSpecified(num).and.(curInputFile==0.or.(.not.parmSpecified_cmdLine(num)))) then
			write(6, '(''Error'',A,'': duplicate specification of parameter "'',A,''".'')') trim(source_name),trim(parmNames(num))
			print *
			stop
		end if
		parmSpecified(num)=.true.
		if (num<nParms.and.curInputFile/=0.and.parmSpecified_cmdLine(num)) then
			write(6, '(''Specification of parameter "'',A,''" in the input file overridden by the corresponding command-line argument.'')') trim(parmNames(num))
		else if (num==1) then
			if (d==0d0) then
				write(6, '(''Error'',A,'': a zero value of the atomic number has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Z=d
		else if (num==2) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': illegal value of the initial kinetic energy of the electron (T1 must be positive).'')') trim(source_name)
				print *
				stop
			end if
			T(1)=d
		else if (num==3) then
			if (d<-1d0) then
				write(6, '(''Error'',A,'': illegal value of the ratio of the final and initial kinetic energies of the electron (it cannot be greater than 1).'')') trim(source_name)
				print *
				stop
			end if
			if (d==0d0) then
				write(6, '(''Error'',A,'': the final kinetic energy of the electron cannot be zero.'')') trim(source_name)
				print *
				stop
			end if
			T(2)=d
		else if (num==4) then
			if (d<=-1d0) then
				write(6, '(''Error'',A,'': illegal value of the ratio of the photon energy and the initial kinetic energy of the electron (it must be less than 1).'')') trim(source_name)
				print *
				stop
			end if
			Ep=d
		else if (num==5) then
			if (i<=0) then
				write(6, '(''Error'',A,'': a non-positive value of the potential type IV has been specified.'')') trim(source_name)
				print *
				stop
			end if
			IV=i
			IV_specified=.true.
		else if (num==6) then
			nterms_max=i
		else if (num==7) then
			nterms_max_J=i
		else if (num==8) then
			nmult_ratio=d
		else if (num==9) then
			nterms3_max=i
		else if (num==10) then
			pr_transition=d
			pr_transition_specified=.true.
		else if (num==11) then
			iExact=i
		else if (num==12) then
			step(1)=d
		else if (num==13) then
			pr_incr=d
		else if (num==14) then
			if (d==0d0) then
				write(6, '(''Error'',A,'': a zero value of the maximum integration step (r_incr_max) has been specified.'')') trim(source_name)
				print *
				stop
			end if
			r_incr_max=d
		else if (num==15) then
			nPoints=i
		else if (num==16) then
			method=i
		else if (num==17) then
			if (i<1.or.i>3) then
				write(6, '(''Error'',A,'': an illegal value of S_data has been specified (allowed values are 1, 2, and 3).'')') trim(source_name)
				print *
				stop
			end if
			S_data=i
			S_data_specified=.true.
		else if (num==18) then
			pr_Bessel=d
		else if (num==19) then
			T1_Kmax_mode_thr=d
		else if (num==20) then
			tip_thr=d
		else if (num==21) then
			Kmin(1)=i
		else if (num==22) then
			if (i<-sz.or.i>sz) then
				write(6, '(''Error'',A,'': the absolute value of Kmax1 is too large.'')') trim(source_name)
				print *
				stop
			end if
			Kmax(1)=i
		else if (num==23) then
			if (i<0) then
				write(6, '(''Error'',A,'': isAbs_K1 must be 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			isAbs0_K(1)=i
		else if (num==24) then
			Kmin(2)=i
		else if (num==25) then
			if (i<-sz.or.i>sz) then
				write(6, '(''Error'',A,'': the absolute value of Kmax2 is too large.'')') trim(source_name)
				print *
				stop
			end if
			Kmax(2)=i
		else if (num==26) then
			if (i<0) then
				write(6, '(''Error'',A,'': isAbs_K2 must be 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			isAbs0_K(2)=i
		else if (num==27) then
			if (i==1) then
				write(6, '(''Error'',A,'': the first breakpoint of k2 cannot be equal to 1.'')') trim(source_name)
				print *
				stop
			end if
			k2_breakpoint(1)=i
		else if (num==28) then
			if (i<0) then
				write(6, '(''Error'',A,'': the first increment of k2 cannot be negative.'')') trim(source_name)
				print *
				stop
			end if
			k2_step_first=i
		else if (num==29) then
			if (i<0) then
				write(6, '(''Error'',A,'': the last increment of k2 cannot be negative.'')') trim(source_name)
				print *
				stop
			end if
			k2_step_last=i
		else if (num==30) then
			lmin=i
		else if (num==31) then
			if (i<0) then
				write(6, '(''Error'',A,'': illegal value of lmax (it must be non-negative).'')') trim(source_name)
				print *
				stop
			end if
			lmax=i
		else if (num==32) then
			if (i<0) then
				write(6, '(''Error'',A,'': illegal value of lmax_MP (it must be non-negative).'')') trim(source_name)
				print *
				stop
			end if
			lmax_MP=i
		else if (num==33) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': illegal value of lmax_MP_ratio (it must be non-negative).'')') trim(source_name)
				print *
				stop
			end if
			lmax_MP_ratio=d
		else if (num==34) then
			if (i<-1) then
				write(6, '(''Error'',A,'': illegal value of l_interp1 (it must be greater than -2).'')') trim(source_name)
				print *
				stop
			end if
			l_interp1=i
		else if (num==35) then
			if (i<1) then
				write(6, '(''Error'',A,'': illegal value of l_step_incr (it must be positive).'')') trim(source_name)
				print *
				stop
			end if
			l_step_incr=i
		else if (num==36) then
			if (i<1) then
				write(6, '(''Error'',A,'': illegal value of l_step_max (it must be positive).'')') trim(source_name)
				print *
				stop
			end if
			l_step_max=i
		else if (num==37) then
			if (i<0) then
				write(6, '(''Error'',A,'': illegal value of l_k2_thr (it cannot be negative).'')') trim(source_name)
				print *
				stop
			end if
			l_k2_thr=i
		else if (num==38) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of tol_A has been specified.'')') trim(source_name)
				print *
				stop
			end if
			tol_A=d
		else if (num==39) then
			if (d>1d0) then
				write(6, '(''Error'',A,'': illegal value of tol_delta (it cannot be greater than 1).'')') trim(source_name)
				print *
				stop
			end if
			tol_delta=d
		else if (num==40) then
			if (d>0d0.and.d<1d0) then
				write(6, '(''Error'',A,'': illegal value of pr_transition2 (when it is positive, it cannot be less than 1).'')') trim(source_name)
				print *
				stop
			end if
			pr_transition2=d
		else if (num==41) then
			if (d/=0d0.and.dabs(d)<1d0) then
				write(6, '(''Error'',A,'': illegal value of R_atom (when it is non-zero, |R_atom| cannot be less than 1).'')') trim(source_name)
				print *
				stop
			end if
			R_atom=d
		else if (num==42) then
			R_atom_delta=d
		else if (num==43) then
			r0_Kmax_p_min=d
		else if (num==44) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a negative or zero value of parameter "tol_V" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			tol_V=d
		else if (num==45) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of the maximum relative change of the interaction potential (delta_V_max) has been specified.'')') trim(source_name)
				print *
				stop
			end if
			delta_V_max=d
		else if (num==46) then
			acc_fact=d
		else if (num==47) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of the switch "j_QP" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			j_QP=i
		else if (num==48) then
			j_file=i
		else if (num==49) then
			T1_Kmax_mode_thr_plus(0)=d
		else if (num==50) then
			T1_Kmax_mode_thr_plus(1)=d
		else if (num==51) then
			T1_Kmax_mode_thr_plus(2)=d
		else if (num==52) then
			Kmax1_min_plus=i
		else if (num==53) then
			Kmax1_max_plus=i
		else if (num==54) then
			R_atom_delta_plus=d
		else if (num==55) then
			nuclear_model=i
		else if (num==56) then
			mass=d
		else if (num==57) then
			Rn=d
		else if (num==58) then
			lred_Rn_thr=d
		else if (num==59) then
			Rn_max=d
		else if (num==60) then
			Rn_grid=i
		else if (num==61) then
			if (i<0.or.i>1) then
				write(6, '(''Error'',A,'': parameter V_scr_0 must be equal to 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			V_scr_0=i
			V_scr_0_specified=.true.
		else if (num==62) then
			if (d>0d0) then
				write(6, '(''Error'',A,'': a positive value of Q_last has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Q_last=d
		else if (num==63) then
			if (i>0.and.i<15) then
				write(6, '(''Error'',A,'': illegal value of ndp (when ndp > 0, it cannot be less than 15).'')') trim(source_name)
				print *
				stop
			end if
			ndp=i
		else if (num==64) then
			tol_test_a=d
		else if (num==65) then
			iTestRun=i
		else if (num==66) then
			iSkip=i
			iSkip_specified=.true.
		else if (num==67) then
			prefix=c
		else if (num==68) then
			suffix=c
		else if (num==69) then
			Ep00=d
			Ep00_specified=.true.
		else if (num==70) then
			r_fileName=d
		else if (num==71) then
			prefix0=c
			prefix0_specified=.true.
		else if (num==72) then
			suffix0=c
			suffix0_specified=.true.
		else if (num==73) then
			dirV=c
!			n=len_trim(dirV)
!			if (n>0) then
!				if (dirV(n:n)/='/'.and.dirV(n:n)/='\') dirV(n+1:n+1)='/'
!			end if
		else if (num==74) then
			dirV_aux=c
		else if (num==75) then
			fn_V=c
		else if (num==76) then
			r_spline=d
			r_spline_specified=.true.
		else if (num==77) then
			file_r_spline=c
		else if (num==78) then
			start_suffix=i
		else if (num==79) then
			Jtest_interval=i
		else if (num==80) then
			Jtest_period=i
		else if (num==81) then
			update_n=i
		else if (num==82) then
			prefix_suffix_n=c
		else if (num==83) then
			split_n=i
		else if (num==84) then
			split_a=i
		else if (num==85) then
			splitInfo=c
		else if (num==86) then
			piece_n=i
		else if (num==87) then
			piece_a=int8(d+0.5d0)
		
		else if (num==88) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of lmax2 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			lmax2=i
			lmax2_specified=.true.
		else if (num==89) then
			if (i<1) then
				write(6, '(''Error'',A,'': a zero or negative value of k12ratio has been specified.'')') trim(source_name)
				print *
				stop
			end if
			k12ratio=i
		else if (num==90) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of k2_excl_last has been specified.'')') trim(source_name)
				print *
				stop
			end if
			k2_excl_last=i
		else if (num==91) then
			lmax_decr=i
			lmax_decr_specified=.true.
		else if (num==92) then
			theta_min=d
			angles_specified=.true.
		else if (num==93) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of theta_max1 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			theta_max(1)=d
			angles_specified=.true.
		else if (num==94) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of np1 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			np(1)=i
			angles_specified=.true.
		else if (num==95) then
			theta_max(2)=d
			angles_specified=.true.
		else if (num==96) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of np2 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			np(2)=i
			angles_specified=.true.
		else if (num==97) then
			iCalculate=i
			iCalculate_specified=.true.
		else if (num==98) then
			prefix2=c
		else if (num==99) then
			use_current_folder2=i
		else if (num==100) then
			suffix2_CS=c
		else if (num==101) then
			suffix2_DCS=c
		else if (num==102) then
			dir_3j=c
			n=len_trim(dir_3j)
			if (n>0) then
				if (dir_3j(n:n)=='/'.or.dir_3j(n:n)=='\') dir_3j(n:n)=' '
			end if
		else if (num==103) then
			lock_3j=i
		else if (num==104) then
			update_3j_start=i
		else if (num==105) then
			update_3j_end=i
		else if (num==106) then
			update_3j_format=i
		else if (num==107) then
			only_3j=i
		else if (num==108) then
			start_3j=i
		else if (num==109) then
			end_3j=i

		else if (num==110) then
			thr_corr_plus(1)=d
		else if (num==111) then
			thr_corr_plus(2)=d
		else if (num==112) then
			thr_corrRatio_plus=d
		else if (num==113) then
			thr_diff_plus=d
		else if (num==114) then
			thr_relSD_plus=d
		else if (num==115) then
			theta_width_min_plus=d
		else if (num==116) then
			theta_width_max_plus=d
		else if (num==117) then
			theta_min_plus=d
		else if (num==118) then
			extrap_offset_plus=d
			extrap_offset_plus_specified=.true.
		else if (num==119) then
			n_extrap_plus=i
			if (n_extrap_plus<2) extrap_offset_plus_specified=.true.
		else if (num==120) then
			if (i<1) then
				write(6, '(''Error'',A,'': parameter "Npasses_CS" cannot be less than 1.'')') trim(source_name)
				print *
				stop
			end if
			Npasses_CS=i
			Npasses_specified=.true.
		else if (num==121) then
			if (i<1) then
				write(6, '(''Error'',A,'': parameter "Npasses_DCS" cannot be less than 1.'')') trim(source_name)
				print *
				stop
			end if
			Npasses_DCS=i
			Npasses_specified=.true.
		else if (num==122) then
			fit_SF_DCS=i
			fit_SF_DCS_specified=.true.
		else if (num==123) then
			if (i==0.or.i<-2) then
				write(6, '(''Error'',A,'': parameter "kmax_fit" cannot be zero or less than -2.'')') trim(source_name)
				print *
				stop
			end if
			kmax_fit=i
			kmax_fit_specified=.true.
		else if (num==124) then
			kmin_fit=i
		else if (num==125) then
			tol(1)=d
		else if (num==126) then
			tol(2)=d
		else if (num==127) then
			tol(3)=d
		else if (num==128) then
			rtol(1)=d
		else if (num==129) then
			rtol(2)=d
		else if (num==130) then
			rtol(3)=d
		else if (num==131) then
			tol_range_max=d
			tol_range_max_specified=.true.
		else if (num==132) then
			tol_range_max2=d
			tol_range_max_specified=.true.
		else if (num==133) then
			tol_err_test=d
		else if (num==134) then
			theorSD_CS=i
		else if (num==135) then
			theorSD_DCS=i
		else if (num==136) then
			err_corr_ratio=d
		else if (num==137) then
			fitMode=i
			fitMode_specified=.true.
		else if (num==138) then
			thrCorr_extrap(1)=d
			thrCorr_extrap_specified=.true.
		else if (num==139) then
			thrCorr_extrap(2)=d
			thrCorr_extrap_specified=.true.
		else if (num==140) then
			maxPosCorr_extrap=d
			extrap_specified=.true.
		else if (num==141) then
			minRatio_extrap=d
			extrap_specified=.true.
		else if (num==142) then
			start_extrap=d
			extrap_specified=.true.
		else if (num==143) then
			minPoints_extrap=i
			extrap_specified=.true.
		else if (num==144) then
			nFit_extrap=i
			extrap_specified=.true.
		else if (num==145) then
			thrAngle_extrap(1)=d
			thrAngle_extrap_specified=.true.
		else if (num==146) then
			thrAngle_extrap(2)=d
			thrAngle_extrap_specified=.true.
		else if (num==147) then
			degree_extrap_min=i
			extrap_specified=.true.
		else if (num==148) then
			degree_extrap_max=i
			extrap_specified=.true.
		else if (num==149) then
			fitRef_extrap=i
			extrap_specified=.true.
		else if (num==150) then
			maxChange_extrap=d
			extrap_specified=.true.
		else if (num==151) then
			maxDiff_mu_extrap=d
			extrap_specified=.true.
		else if (num==152) then
			T2_thr_mu(1)=d
			mu_specified=.true.
		else if (num==153) then
			T2_thr_mu(2)=d
			mu_specified=.true.
		else if (num==154) then
			mode_mu=i
			mu_specified=.true.
		else if (num==155) then
			thrCorr_mu=d
			mu_specified=.true.
		else if (num==156) then
			maxCorr_mu=d
			mu_specified=.true.
		else if (num==157) then
			minWidth_mu=d
			mu_specified=.true.
		else if (num==158) then
			minPoints_mu=i
			mu_specified=.true.
		else if (num==159) then
			maxCorr_mu2=d
		else if (num==160) then
			minWidth_mu2=d
			mu_specified=.true.
		else if (num==161) then
			maxDev_mu=d
			mu_specified=.true.
		else if (num==162) then
			kmax_ratio_mu=d
			mu_specified=.true.
		else if (num==163) then
			start_angle_mu=d
			mu_specified=.true.
		else if (num==164) then
			end_angle_mu=d
			mu_specified=.true.
		else if (num==165) then
			tol_range_ratio_mu(1)=d
			mu_specified=.true.
		else if (num==166) then
			tol_range_ratio_mu(2)=d
			mu_specified=.true.
		else if (num==167) then
			polyn_thr_mu(1)=d
			mu_specified=.true.
		else if (num==168) then
			polyn_thr_mu(2)=d
			mu_specified=.true.
		else if (num==169) then
			maxDeg_mu(1)=i
			mu_specified=.true.
		else if (num==170) then
			maxDeg_mu(2)=i
			mu_specified=.true.
		else if (num==171) then
			minDeg_mu(1)=i
			mu_specified=.true.
		else if (num==172) then
			minDeg_mu(2)=i
			mu_specified=.true.
		else if (num==173) then
			thr_range_mu(1)=d
			thr_range_mu_specified(1)=.true.
		else if (num==174) then
			thr_range_mu(2)=d
			thr_range_mu_specified(2)=.true.
		else if (num==175) then
			tol_mu(1)=d
			mu_specified=.true.
		else if (num==176) then
			tol_mu(2)=d
			mu_specified=.true.
		else if (num==177) then
			fitStart_mu=d
			mu_specified=.true.
		else if (num==178) then
			fitEndOffset_mu_min=d
			mu_specified=.true.
		else if (num==179) then
			fitEndOffset_mu_max=d
			mu_specified=.true.
		else if (num==180) then
			fitEndOffset_mu0_min=d
			mu_specified=.true.
		else if (num==181) then
			fitEndOffset_mu0_max=d
			mu_specified=.true.
		else if (num==182) then
			n_fitEndOffset_mu=i
			mu_specified=.true.
		else if (num==183) then
			fitStartOffset_mu=d
			mu_specified=.true.
		else if (num==184) then
			fitEnd_mu=d
			mu_specified=.true.
		else if (num==185) then
			MA_period_theta_mu=i
			mu_specified=.true.
		else if (num==186) then
			theta_mu=d
			mu_specified=.true.
		else if (num==187) then
			OF_type_mu=i
			mu_specified=.true.
		else if (num==188) then
			DCS_fit_mu=i
			mu_specified=.true.
		else if (num==189) then
			fitRef_mu(1)=i
			mu_specified=.true.
		else if (num==190) then
			fitRef_mu(2)=i
			mu_specified=.true.
		else if (num==191) then
			fitLog_mu(1)=i
			mu_specified=.true.
		else if (num==192) then
			fitLog_mu(2)=i
			mu_specified=.true.
		else if (num==193) then
			tol_corr_mu=d
			mu_specified=.true.
		else if (num==194) then
			fitDegree_mu_min(1)=i
			mu_specified=.true.
		else if (num==195) then
			fitDegree_mu_max(1)=i
			mu_specified=.true.
		else if (num==196) then
			fitDegree_mu_min(2)=i
			mu_specified=.true.
		else if (num==197) then
			fitDegree_mu_max(2)=i
			mu_specified=.true.
		else if (num==198) then
			polyn_mode_mu(1)=i
			mu_specified=.true.
		else if (num==199) then
			polyn_mode_mu(2)=i
			mu_specified=.true.
		else if (num==200) then
			compRef_mu=i
			mu_specified=.true.
		else if (num==201) then
			output_mu=i
			mu_specified=.true.
		else if (num==202) then
			mu=d
		else if (num==203) then
			mu_ref_max=d
		else if (num==204) then
			verbosity_mu=i
		else if (num==205) then
			simple_fit_CS=i
			fit_CS_specified=.true.
		else if (num==206) then
			simple_fit_DCS=i
		else if (num==207) then
			simple_exp_CS=i
			fit_CS_specified=.true.
		else if (num==208) then
			simple_exp_DCS=i
			simple_exp_DCS_specified=.true.
		else if (num==209) then
			simple_exp_thr_CS=d
			fit_CS_specified=.true.
		else if (num==210) then
			simple_exp_thr_DCS(1)=d
			simple_exp_DCS_specified=.true.
		else if (num==211) then
			simple_exp_thr_DCS(2)=d
			simple_exp_DCS_specified=.true.
		else if (num==212) then
			d_exp_CS=d
			fit_CS_specified=.true.
		else if (num==213) then
			d_exp_DCS(1)=d
			simple_exp_DCS_specified=.true.
		else if (num==214) then
			d_exp_DCS(2)=d
			simple_exp_DCS_specified=.true.
		else if (num==215) then
			d_polyn_CS=d
			fit_CS_specified=.true.
		else if (num==216) then
			d_polyn_DCS(1)=d
			fit_DCS_specified=.true.
		else if (num==217) then
			d_polyn_DCS(2)=d
			fit_DCS_specified=.true.
		else if (num==218) then
			d_init_CS=d
			fit_CS_specified=.true.
		else if (num==219) then
			d_init_DCS(1)=d
			fit_DCS_specified=.true.
		else if (num==220) then
			d_init_DCS(2)=d
			fit_DCS_specified=.true.
		else if (num==221) then
			polyn_thr_CS=d
			fit_CS_specified=.true.
		else if (num==222) then
			polyn_thr_DCS(1)=d
			fit_DCS_specified=.true.
		else if (num==223) then
			polyn_thr_DCS(2)=d
			fit_DCS_specified=.true.
		else if (num==224) then
			T1_CS_mode_thr=d
			T1_CS_mode_thr_specified=.true.
		else if (num==225) then
			T2_CS_mode_thr=d
		else if (num==226) then
			relCorr_CS_mode_thr=d
		else if (num==227) then
			relSD_CS_mode_thr(1)=d
		else if (num==228) then
			relSD_CS_mode_thr(2)=d
		else if (num==229) then
			relDiff_CS_mode_thr=d
		else if (num==230) then
			relCorr_spl_theta_CS_mode_thr=d
		else if (num==231) then
			retry_CS_mode=(i/=0)
		else if (num==232) then
			maxDeg_CS=i
			fit_CS_specified=.true.
		else if (num==233) then
			maxDeg_DCS(1)=i
			fit_DCS_specified=.true.
		else if (num==234) then
			maxDeg_DCS(2)=i
			fit_DCS_specified=.true.
		else if (num==235) then
			minDeg_CS=i
			fit_CS_specified=.true.
		else if (num==236) then
			minDeg_DCS(1)=i
			fit_DCS_specified=.true.
		else if (num==237) then
			minDeg_DCS(2)=i
			fit_DCS_specified=.true.
		else if (num==238) then
			polyn_relErr_tol=d
			fit_CS_specified=.true.
			fit_DCS_specified=.true.
		else if (num==239) then
			if (iabs(i)>vary_h_max) then
				write(6, '(''Error'',A,'': parameter "vary_h_CS" cannot be greater than'',I5,'' or less than'',I6,''.'')') trim(source_name), vary_h_max, -vary_h_max
				print *
				stop
			end if
			vary_h_CS=i
			fit_CS_specified=.true.
		else if (num==240) then
			if (iabs(i)>vary_h_max) then
				write(6, '(''Error'',A,'': parameter "vary_h_DCS" cannot be greater than'',I5,'' or less than'',I6,''.'')') trim(source_name), vary_h_max, -vary_h_max
				print *
				stop
			end if
			vary_h_DCS=i
			fit_DCS_specified=.true.
		else if (num==241) then
			fit_test=(i/=0)
		else if (num==242) then
			Nfit_CS=i
			Nfit_specified=.true.
		else if (num==243) then
			Nfit_DCS=i
			Nfit_specified=.true.
		else if (num==244) then
			if (i<=0) then
				write(6, '(''Error'',A,'': a zero or negative value of parameter "fitRange_CS" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			fitRange_CS=i
			fitRange_CS_specified=.true.
		else if (num==245) then
			if (i<=0) then
				write(6, '(''Error'',A,'': a zero or negative value of parameter "fitRange_DCS" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			fitRange_DCS=i
			fitRange_DCS_specified=.true.
		else if (num==246) then
			if (i<=0) then
				write(6, '(''Error'',A,'': a zero or negative value of parameter "fitRange2_CS" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			fitRange2_CS=i
		else if (num==247) then
			if (i<=0) then
				write(6, '(''Error'',A,'': a zero or negative value of parameter "fitRange2_DCS" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			fitRange2_DCS=i
		else if (num==248) then
			tol_corr_CS=d
			fit_CS_specified=.true.
		else if (num==249) then
			tol_corr_DCS=d
			fit_DCS_specified=.true.
		else if (num==250) then
			tol_Nfit=i
		else if (num==251) then
			output_interm0=i
		else if (num==252) then
			output_interm1=i
		else if (num==253) then
			if (i<1) then
				write(6, '(''Error'',A,'': a non-positive value of avg_period_min_CS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			avg_period_min_CS=i
			avg_period_specified=.true.
		else if (num==254) then
			if (i<1) then
				write(6, '(''Error'',A,'': a non-positive value of avg_period_max_CS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			avg_period_max_CS=i
			avg_period_specified=.true.
		else if (num==255) then
			if (i<1) then
				write(6, '(''Error'',A,'': a non-positive value of avg_period_min_DCS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			avg_period_min_DCS=i
			avg_period_specified=.true.
		else if (num==256) then
			if (i<1) then
				write(6, '(''Error'',A,'': a non-positive value of avg_period_max_DCS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			avg_period_max_DCS=i
			avg_period_specified=.true.
		else if (num==257) then
			avg_period_max_ratio=d
		else if (num==258) then
			shift_k_mode_CS=i
			shift_k_mode_specified=.true.
		else if (num==259) then
			shift_k_mode_DCS=i
			shift_k_mode_specified=.true.
		else if (num==260) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of shift_k_max_CS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			shift_k_max_CS=i
			shift_k_max_specified=.true.
		else if (num==261) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of shift_k_max_DCS has been specified.'')') trim(source_name)
				print *
				stop
			end if
			shift_k_max_DCS=i
			shift_k_max_specified=.true.
		else if (num==262) then
			shift_k_max2_CS=i
		else if (num==263) then
			shift_k_max2_DCS=i
		else if (num==264) then
			shift_k_max_ratio=d
		else if (num==265) then
			range_ratio_max=d
		else if (num==266) then
			fitRegionRatio_CS=d
		else if (num==267) then
			fitRegionRatio_DCS=d
		else if (num==268) then
			maxMovingAvgErrRatio_CS=d
		else if (num==269) then
			maxMovingAvgErrRatio_DCS=d
		else if (num==270) then
			shiftSelection_CS=i
		else if (num==271) then
			shiftSelection_DCS=i
		else if (num==272) then
			maxShiftErrRatio_CS=d
		else if (num==273) then
			maxShiftErrRatio_DCS=d
		else if (num==274) then
			fitFunc_CS=i
			fit_CS_specified=.true.
		else if (num==275) then
			fitFunc_DCS=i
			fit_DCS_specified=.true.
		else if (num==276) then
			fitFunc2_CS=i
		else if (num==277) then
			fitFunc2_DCS=i
		else if (num==278) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of maxRelErr has been specified.'')') trim(source_name)
				print *
				stop
			end if
			maxRelErr=d
		else if (num==279) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of maxRelErr2 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			maxRelErr2=d
			maxRelErr2_specified=.true.
		else if (num==280) then
			splineFit_wt=i
			splineFit_wt_specified=.true.
		else if (num==281) then
			kmax_spline=i
		else if (num==282) then
			spline_theta_min(1)=d
			spline_theta_min_specified=.true.
		else if (num==283) then
			spline_theta_min(2)=d
			spline_theta_min_specified=.true.
		else if (num==284) then
			n_spline_theta_min=i
		else if (num==285) then
			spline_theta_max(1)=d
			spline_theta_max_specified=.true.
		else if (num==286) then
			spline_theta_max(2)=d
			spline_theta_max_specified=.true.
		else if (num==287) then
			n_spline_theta_max=i
		else if (num==288) then
			splineExt=i
		else if (num==289) then
			relRange_thr=d
			relRange_thr_specified=.true.
		else if (num==290) then
			maxRelDev_spl=d
		else if (num==291) then
			maxRelDev_spl_ratio=d
		else if (num==292) then
			splineIntRatio1_thr=d
		else if (num==293) then
			splineIntRatio_min(1)=d
		else if (num==294) then
			splineIntRatio_min(2)=d
		else if (num==295) then
			splineIntRatio_max(1)=d
		else if (num==296) then
			splineIntRatio_max(2)=d
		else if (num==297) then
			n_splineIntRatio(1)=i
		else if (num==298) then
			n_splineIntRatio(2)=i
		else if (num==299) then
			splineLastIntRatio_thr=d
		else if (num==300) then
			splineInt_min=i
		else if (num==301) then
			splineInt_max=i
		else if (num==302) then
			nSplineKnots_max=i
		else if (num==303) then
			splineRef(0)=i
			splineRef_specified(0)=.true.
		else if (num==304) then
			splineRef(1)=i
			splineRef_specified(1)=.true.
		else if (num==305) then
			splineRef(2)=i
			splineRef_specified(2)=.true.
		else if (num==306) then
			splineArg(1)=i
		else if (num==307) then
			splineArg(2)=i
		else if (num==308) then
			splineLog=i
		else if (num==309) then
			splineCS_wt=i
		else if (num==310) then
			minDeg_cos=i
		else if (num==311) then
			maxDeg_cos=i
		else if (num==312) then
			tol_spline=d
		else if (num==313) then
			max_min_ratio_thr=d
		else if (num==314) then
			MA_file=i
		else if (num==315) then
			suffix_MA=c
		else if (num==316) then
			extrap_files=i
		else if (num==317) then
			suffix_spline=c
		else if (num==318) then
			suffix_extrap=c
		else if (num==319) then
			spline_combine=i
			spline_combine_specified=.true.
		else if (num==320) then
			splineSF_wt=i
		else if (num==321) then
			spline_theta_min_fitted(1)=d
			spline_theta_min_fitted_specified=.true.
		else if (num==322) then
			spline_theta_min_fitted(2)=d
			spline_theta_min_fitted_specified=.true.
		else if (num==323) then
			n_spline_theta_min_fitted=i
			if (n_spline_theta_min_fitted<2) spline_theta_min_fitted_specified=.true.
		else if (num==324) then
			spline_theta_max_fitted(1)=d
			spline_theta_max_fitted_specified=.true.
		else if (num==325) then
			spline_theta_max_fitted(2)=d
			spline_theta_max_fitted_specified=.true.
		else if (num==326) then
			n_spline_theta_max_fitted=i
			n_spline_theta_max_fitted_specified=.true.
		else if (num==327) then
			splineExt_fitted=i
			splineExt_fitted_specified=.true.
		else if (num==328) then
			relCorr_thr=d
		else if (num==329) then
			splineIntRatio1_thr_fitted=d
		else if (num==330) then
			splineIntRatio_min_fitted(1)=d
		else if (num==331) then
			splineIntRatio_min_fitted(2)=d
		else if (num==332) then
			splineIntRatio_max_fitted(1)=d
		else if (num==333) then
			splineIntRatio_max_fitted(2)=d
		else if (num==334) then
			n_splineIntRatio_fitted(1)=i
		else if (num==335) then
			n_splineIntRatio_fitted(2)=i
		else if (num==336) then
			splineLastIntRatio_thr_fitted=d
		else if (num==337) then
			splineInt_min_fitted=i
			splineInt_min_fitted_specified=.true.
		else if (num==338) then
			splineInt_max_fitted=i
			splineInt_max_fitted_specified=.true.
		else if (num==339) then
			nSplineKnots_max_fitted=i
		else if (num==340) then
			if (i<-1.or.i>1) then
				write(6, '(''Error'',A,'': |splineRef_fitted0| cannot be greater than 1.'')') trim(source_name)
				print *
				stop
			end if
			splineRef_fitted(0)=i
			splineRef_fitted0_specified=.true.
		else if (num==341) then
			if (i<-1.or.i>1) then
				write(6, '(''Error'',A,'': |splineRef_fitted1| cannot be greater than 1.'')') trim(source_name)
				print *
				stop
			end if
			splineRef_fitted(1)=i
		else if (num==342) then
			if (i<-1.or.i>1) then
				write(6, '(''Error'',A,'': |splineRef_fitted2| cannot be greater than 1.'')') trim(source_name)
				print *
				stop
			end if
			splineRef_fitted(2)=i
		else if (num==343) then
			splineRef_fitted(3)=i
		else if (num==344) then
			splineArg_fitted(1)=i
		else if (num==345) then
			splineArg_fitted(2)=i
		else if (num==346) then
			splineLog_fitted=i
		else if (num==347) then
			splineUnc_wt=i
			splineUnc_wt_specified=.true.
		else if (num==348) then
			splineRes_wt=i
			splineRes_wt_specified=.true.
		else if (num==349) then
			geomAvg=i
		else if (num==350) then
			mainDevType=i
		else if (num==351) then
			devCapType=i
		else if (num==352) then
			splineDiff_wt=i
		else if (num==353) then
			splineUnc_wt_fitted=i
			splineUnc_wt_fitted_specified=.true.
		else if (num==354) then
			splineRes_wt_fitted=i
		else if (num==355) then
			splineCS_wt_fitted=i
			splineCS_wt_fitted_specified=.true.
		else if (num==356) then
			CS_ref_spline=d
		else if (num==357) then
			geomAvg_fitted=i
		else if (num==358) then
			mainDevType_fitted=i
		else if (num==359) then
			devCapType_fitted=i
		else if (num==360) then
			minDeg_cos_fitted=i
		else if (num==361) then
			maxDeg_cos_fitted=i
		else if (num==362) then
			tol_spline_fitted=d
		else if (num==363) then
			spline_maxRelErr=d
		else if (num==364) then
			spline_tolRelSD=d
		else if (num==365) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a negative or zero value of spline_theta_rangeMin has been specified.'')') trim(source_name)
				print *
				stop
			end if
			spline_theta_rangeMin=d
			spline_theta_range_specified=.true.
		else if (num==366) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a negative or zero value of spline_theta_rangeMax has been specified.'')') trim(source_name)
				print *
				stop
			end if
			spline_theta_rangeMax=d
			spline_theta_range_specified=.true.
		else if (num==367) then
			relCorrRangeMax(1)=d
		else if (num==368) then
			relCorrRangeMax(2)=d
		else if (num==369) then
			n_relCorrRangeMax=i
		else if (num==370) then
			tol_0wt=d
		else if (num==371) then
			smallAngleFraction=d
		else if (num==372) then
			spline_theta_max_thr=d
			spline_theta_max_thr_specified=.true.
		else if (num==373) then
			iFit=i
			iFit_specified=.true.
		else if (num==374) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of nErrMax has been specified.'')') trim(source_name)
				print *
				stop
			end if
			nErrMax=i
		else if (num==375) then
			thr_ratio_h_CS=d
			fit_CS_specified=.true.
		else if (num==376) then
			thr_ratio_h_DCS=d
			fit_DCS_specified=.true.
		else if (num==377) then
			thr_ratio_h2_CS=d
		else if (num==378) then
			thr_ratio_h2_DCS=d
		else if (num==379) then
			d_h_thr=d
		else if (num==380) then
			wt_avg_CS=i
		else if (num==381) then
			wt_avg_DCS=i
			wt_avg_DCS_specified=.true.
		else if (num==382) then
			nAvg_CS=i
		else if (num==383) then
			nAvg_DCS=i
		else if (num==384) then
			fractAvg_CS=d
		else if (num==385) then
			fractAvg_DCS=d
		else if (num==386) then
			SDratio_CS=d
		else if (num==387) then
			SDratio_DCS=d
		else if (num==388) then
			wt_Nfit_CS=i
		else if (num==389) then
			wt_Nfit_DCS=i
		else if (num==390) then
			prefix_fit_CS=c
		else if (num==391) then
			prefix_fit_DCS=c
		else if (num==392) then
			prefix3=c
		else if (num==393) then
			use_current_folder3=i
		else if (num==394) then
			suffix3=c
		else if (num==395) then
			suffix3a=c
		else if (num==396) then
			verbosity=i
		else if (num==397) then
			lmax3=i
		else if (num==398) then
			lmax_decr3=i
		else if (num==399) then
			Kmax12=i
		else if (num==400) then
			fn_lmax3=c
			fn_lmax3_specified=.true.
		else if (num==401) then
			folder_CS=c
		else if (num==402) then
			checkTabPos=(i/=0)

		else if (num==403) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T1_thr0_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T1_thr0(1)=d
		else if (num==404) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T1_thr0_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T1_thr0(2)=d
		else if (num==405) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T2_thr0_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T2_thr0(1)=d
		else if (num==406) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T2_thr0_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T2_thr0(2)=d
		else if (num==407) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "Ep_thr0_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Ep_thr0(1)=d
		else if (num==408) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "Ep_thr0_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Ep_thr0(2)=d
		else if (num==409) then
			Z_a_thr0(1)=d
		else if (num==410) then
			Z_a_thr0(2)=d
		else if (num==411) then
			Z_a_b_thr0(1)=d
		else if (num==412) then
			Z_a_b_thr0(2)=d
		else if (num==413) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T1_thr_fitted_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T1_thr_fitted(1)=d
		else if (num==414) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T1_thr_fitted_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T1_thr_fitted(2)=d
		else if (num==415) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T2_thr_fitted_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T2_thr_fitted(1)=d
		else if (num==416) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "T2_thr_fitted_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			T2_thr_fitted(2)=d
		else if (num==417) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "Ep_thr_fitted_1" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Ep_thr_fitted(1)=d
		else if (num==418) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': a negative value of parameter "Ep_thr_fitted_2" has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Ep_thr_fitted(2)=d
		else if (num==419) then
			Z_a_thr_fitted(1)=d
		else if (num==420) then
			Z_a_thr_fitted(2)=d
		else if (num==421) then
			Z_a_b_thr_fitted(1)=d
		else if (num==422) then
			Z_a_b_thr_fitted(2)=d
		else if (num==423) then
			appr_ref(1)=i
		else if (num==424) then
			appr_ref(2)=i
		else if (num==425) then
			if (i==0) then
				write(6, '(''Error'',A,'': parameter "IV_ref1" cannot be zero.'')') trim(source_name)
				print *
				stop
			end if
			IV_ref(1)=i
		else if (num==426) then
			if (i==0) then
				write(6, '(''Error'',A,'': parameter "IV_ref2" cannot be zero.'')') trim(source_name)
				print *
				stop
			end if
			IV_ref(2)=i
		else if (num==427) then
			prefix_ref_fn(1)=c
		else if (num==428) then
			prefix_ref_fn(2)=c
		else if (num==429) then
			prefix_ref_pn(1)=c
		else if (num==430) then
			prefix_ref_pn(2)=c
		else if (num==431) then
			suffix_ref(1)=c
		else if (num==432) then
			suffix_ref(2)=c
		else if (num==433) then
			auto_naming_ref(1)=i
		else if (num==434) then
			auto_naming_ref(2)=i
		else if (num==435) then
			name_ref_DCS(1)=c
		else if (num==436) then
			name_ref_DCS(2)=c
		else if (num==437) then
			name_ref_SF(1)=c
		else if (num==438) then
			name_ref_SF(2)=c
		else if (num==439) then
			prefix2_ref(1)=c
		else if (num==440) then
			prefix2_ref(2)=c
		else if (num==441) then
			col_ref(1)=i
		else if (num==442) then
			col_ref(2)=i

		else if (num==443) then
			T2_min_Born=d
		else if (num==444) then
			Z_max_Born=i
		else if (num==445) then
			relErr_tol=d
		else if (num==446) then
			relErr_tol_ref=d
		else if (num==447) then
			relErr_tol_spl=d
		else if (num==448) then
			tol_change_HG=d
		else if (num==449) then
			nTries_max_HG=i
		else if (num==450) then
			err_test_int_HG=i
		else if (num==451) then
			nd_DCS=i
			nd_DCS_specified=.true.
		else if (num==452) then
			nd_F=i
		else if (num==453) then
			nd_HG=i
		else if (num==454) then
			x_HG_transform_thr=d
		else if (num==455) then
			T1_scrCorr_mode_thr=d
		else if (num==456) then
			adapt_theta_min(1)=d
		else if (num==457) then
			adapt_theta_min(2)=d
		else if (num==458) then
			Elwert(1)=i
		else if (num==459) then
			Elwert(2)=i
		else if (num==460) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of Z_def has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Z_def=i
		else if (num==461) then
			if (i<-2.or.i>2) then
				write(6, '(''Error'',A,'': illegal value of accuracy_level (the accuracy level must be 0, +/-1 or +/-2).'')') trim(source_name)
				print *
				stop
			end if
			if (i/=0) accuracy_level=i
		else if (num==462) then
			if (i<1.or.i>3) then
				print '(A)', 'Error: illegal value of firstStage has been specified (firstStage must be 1, 2 or 3).'
				print *
				stop
			end if
			firstStage=i
		else if (num==463) then
			if (i<1.or.i>3) then
				print '(A)', 'Error: illegal value of lastStage has been specified (lastStage must be 1, 2 or 3).'
				print *
				stop
			end if
			lastStage=i
		else if (num==464) then
			if (i<-1.or.i>1) then
				print '(A)', 'Error: illegal value of parameter "overwrite" has been specified (overwrite must be 0 or +/-1).'
				print *
				stop
			end if
			overwrite=i
		else if (num==465) then
			del_S_int=(i/=0)
		else if (num==466) then
			del_S_int_plus=(i/=0)
		else if (num==467) then
			del_S_n=(i/=0)
		else if (num==468) then
			del_CS=i
		else if (num==469) then
			additionalFiles_fit=(i/=0)
		else if (num==470) then
			show_CPU_time=(i/=0)
		else if (num==471) then
			V_parms=i
		else if (num==472) then
			Taylor=i
			Taylor_specified=.true.
		else if (num==473) then
			expInterp=i
			expInterp_specified=.true.
		else if (num==474) then
			expExtrap=i
		else if (num==475) then
			file_parms=c
		else if (num==476) then
			file_parms_lo=c
		else if (num==477) then
			file_Taylor=c
		else if (num==478) then
			if (i<-2) then
				write(6, '(''Error'',A,'': parameter "appr" cannot be less than -2.'')') trim(source_name)
				print *
				stop
			end if
			if (i>4) then
				write(6, '(''Error'',A,'': parameter "appr" cannot be greater than 4.'')') trim(source_name)
				print *
				stop
			end if
			appr=i
		else if (num==479) then
			quad=i
		else if (num==480) then
			if (i<0.or.i>100) then
				write(6, '(''Error'',A,'': an illegal value of parameter "Z_V" has been specified (it must be non-negative and less than 101).'')') trim(source_name)
				print *
				stop
			end if
			Z_V=i
		else if (num==481) then
			Zi_V=d
		else if (num==482) then
			Zi=d
		else if (num==483) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a zero or negative value of exp1 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			expn(1)=d
		else if (num==484) then
			if (d==0d0) then
				write(6, '(''Error'',A,'': a zero value of factor1 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			factor(1)=d
		else if (num==485) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a zero or negative value of exp2 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			expn(2)=d
		else if (num==486) then
			if (d==0d0) then
				write(6, '(''Error'',A,'': a zero value of factor2 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			factor(2)=d
		else if (num==487) then
			if (d<=0d0) then
				write(6, '(''Error'',A,'': a zero or negative value of exp3 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			expn(3)=d
		else if (num==488) then
			if (d==0d0) then
				write(6, '(''Error'',A,'': a zero value of factor3 has been specified.'')') trim(source_name)
				print *
				stop
			end if
			factor(3)=d
		else if (num==489) then
			rmin=d
		else if (num==490) then
			rmax=d
		else if (num==491) then
			nr=i

		else if (num==492) then
			R_atom_max=d
		else if (num==493) then
			nexp_min=i
		else if (num==494) then
			nexp_max=i
		else if (num==495) then
			rmax_R_atom_ratio_min=d
		else if (num==496) then
			rmax_R_atom_ratio_max=d
		else if (num==497) then
			nTries_rmax=i
		else if (num==498) then
			V_max_large_r_max_ratio=d
		else if (num==499) then
			nTaylorCoefs_max=i

		else if (num==500) then
			CS_int=i
		else if (num==501) then
			CS_int_T1_fn=c
		else if (num==502) then
			CS_int_Ep_T1_fn=c
		else if (num==503) then
			CS_int_grid_fn_prefix=c
		else if (num==504) then
			CS_int_grid_fn_suffix=c
		else if (num==505) then
			CS_int_fn=c
		else if (num==506) then
			CS_int_Ep_T1_min=d
		else if (num==507) then
			CS_int_Ep_T1_max=d
		else if (num==508) then
			CS_int_Ep_T1_max_thr=d
		else if (num==509) then
			CS_int_relErrThr(1)=d
		else if (num==510) then
			CS_int_relErrThr(2)=d
		else if (num==511) then
			CS_int_T1_low_min=d
		else if (num==512) then
			CS_int_T1_low_max(1)=d
		else if (num==513) then
			CS_int_T1_low_max(2)=d
		else if (num==514) then
			CS_int_T1_high_min(1)=d
		else if (num==515) then
			CS_int_T1_high_min(2)=d
		else if (num==516) then
			CS_int_T1_high_max=d
		else if (num==517) then
			CS_int_exclude_large_T1_T2=i

		else if (num==518) then
			CS_int_fn_low(1)=c
		else if (num==519) then
			CS_int_appr_low(1)=i
		else if (num==520) then
			CS_int_IV_low(1)=i
		else if (num==521) then
			CS_int_fn_high(1)=c
		else if (num==522) then
			CS_int_appr_high(1)=i
		else if (num==523) then
			CS_int_IV_high(1)=i
		else if (num==524) then
			CS_int_fn_interm(1)=c
		else if (num==525) then
			CS_int_appr_interm(1)=i
		else if (num==526) then
			CS_int_IV_interm(1)=i

		else if (num==527) then
			CS_int_fn_low(0)=c
		else if (num==528) then
			CS_int_appr_low(0)=i
		else if (num==529) then
			CS_int_IV_low(0)=i
		else if (num==530) then
			CS_int_fn_high(0)=c
		else if (num==531) then
			CS_int_appr_high(0)=i
		else if (num==532) then
			CS_int_IV_high(0)=i
		else if (num==533) then
			CS_int_fn_interm(0)=c
		else if (num==534) then
			CS_int_appr_interm(0)=i
		else if (num==535) then
			CS_int_IV_interm(0)=i

		else if (num==536) then
			CS_int_useHeaders(0)=i
		else if (num==537) then
			CS_int_header_CS(0)=c
		else if (num==538) then
			CS_int_colNum_CS(0)=i
		else if (num==539) then
			CS_int_header_relErr(0)=c
		else if (num==540) then
			CS_int_colNum_relErr(0)=i
		else if (num==541) then
			CS_int_isAbsErr(0)=i

		else if (num==542) then
			CS_int_useHeaders(1)=i
		else if (num==543) then
			CS_int_header_CS(1)=c
		else if (num==544) then
			CS_int_colNum_CS(1)=i
		else if (num==545) then
			CS_int_header_relErr(1)=c
		else if (num==546) then
			CS_int_colNum_relErr(1)=i
		else if (num==547) then
			CS_int_header_rel_diff(1)=c
		else if (num==548) then
			CS_int_colNum_rel_diff(1)=i
		else if (num==549) then
			CS_int_isAbsErr(1)=i

		else if (num==550) then
			CS_int_useHeaders(2)=i
		else if (num==551) then
			CS_int_header_CS(2)=c
		else if (num==552) then
			CS_int_colNum_CS(2)=i
		else if (num==553) then
			CS_int_header_relErr(2)=c
		else if (num==554) then
			CS_int_colNum_relErr(2)=i
		else if (num==555) then
			CS_int_isAbsErr(2)=i

		else if (num==556) then
			CS_int_nKnots_min=i
		else if (num==557) then
			CS_int_nKnots_max=i
		else if (num==558) then
			CS_int_spline_wt_thr=d
		else if (num==559) then
			CS_int_np=i
		else if (num==560) then
			CS_int_spline_fn_prefix=c
		else if (num==561) then
			CS_int_spline_fn_suffix=c

		else if (num==562) then
			if (nInputFiles==maxInputFiles) then
				write(6, '(''Error'',A,'': the number of input files is too large.'')') trim(source_name)
				print *
				stop
			end if
			nInputFiles=nInputFiles+1
			inputFileName(nInputFiles)=c
			do n=1,nInputFiles-1
				if (inputFileName(n)==inputFileName(nInputFiles)) then
					write(6, '(''Error'',A,'': duplicate file name has been found ("'',A,''").'')') trim(source_name),trim(inputFileName(nInputFiles))
					print *
					stop
				end if
			end do
		end if
	end do
2	if (curInputFile/=0) then
		buffer=''
		read(10,*,iostat=ier) buffer
	else if (iarg<nargs) then
		iarg=iarg+1
		call getarg(iarg,buffer)
	else
		exit
	end if
end do
3 if (curInputFile<nInputFiles) then
	if (curInputFile==0) then
		parmSpecified_cmdLine=parmSpecified
		parmSpecified=.false.
		aliasSpecified_cmdLine=aliasSpecified
		aliasSpecified=.false.
	else
		close(10)
	end if
	curInputFile=curInputFile+1
	source_name=' in the input file "'//trim(inputFileName(curInputFile))//'"'
	inquire(file=inputFileName(curInputFile),exist=exists)
	if (exists) then
		open(10,file=inputFileName(curInputFile),position='APPEND',iostat=ier)
		if (ier==0) then
			if (ftell(10)/=0) then
				rewind(10)
				read(10,*,iostat=ier) buffer
				goto 1
			else
				close(10)
				exists=.false.
				write(6, '(''Error: the file "'',A,''" is empty.'')') trim(inputFileName(curInputFile))
			end if
		else
			exists=.false.
			write(6, '(''Error: the file "'',A,''" could not be opened.'')') trim(inputFileName(curInputFile))
		end if
	else
		write(6, '(''Error: the file "'',A,''" does not exist.'')') trim(inputFileName(curInputFile))
	end if
	if (.not.exists) then
		print *
		stop
	end if
end if
if (nInputFiles>0) close(10)

totalTime=0d0
DCS_int_firstCall=.true.
Write_buffer_firstCall=.true.

if (only_3j/=0) then
	call mpsetprec(300)
	call Bremsstrahlung(sz,sz1,sz2,Z,T,photon_energy,Z_V,Kmin,Kmax,isAbs0_K,k2_breakpoint,k2_step_first,k2_step_last,lmin,lmax,lmax2,k12ratio,k2_excl_last,lmax_decr,l_interp1,l_step_incr,l_step_max,l_k2_thr,&
		theta_min,theta_max,np,angles_specified,iCalculate,prefix,suffix,prefix2,use_current_folder2,suffix2_CS,suffix2_DCS,dir_3j,lock_3j,update_3j_start,update_3j_end,update_3j_format,only_3j,start_3j,end_3j,&
		checkTabPos,(del_S_int.and.firstStage==1),(del_S_int_plus.and.firstStage==1),iPass,skip(1),ncycles0,tm_n,tm_a,totalTime,S_file_version,program_version,program_timestamp,0)
	stop
else
	call mpsetprec(5000)
end if

if (Z==0d0) then
	print '(A)', 'Error: the atomic number (Z) has not been specified.'
	print *
	stop
end if
if (Z_V<=0) then
	Z_V=idnint(dabs(Z))
	if (Z_V==0) then
		print '(A)', 'Error: illegal value of parameter "Z_V", obtained by rounding "Z" to the nearest integer (it cannot be zero).'
		print *
		stop
	end if
end if

ion_V=Zi_V/Z_V
ion=Zi/dabs(Z)
if (ion==1d0.and.IV/=1) then
	if (IV_specified) then
		print '(A)', 'Error: illegal value of parameter "IV". If Zi = Z, then IV must be equal to 1.'
		print *
		stop
	end if
	print '(A)', 'Parameter "IV" will be reset to 1, because Zi = Z.'
	print *
	IV=1
	ion=0d0
	Zi=0d0
end if

if (Z<0d0) then
	print '(A)', 'A negative value of Z has been specified. The least squares fitting of the screening function corresponding to the specified value of |Z| by a linear combination of decaying exponentials will be performed.'
	print *
	call FitExp(Z_V,ion_V,R_atom_max,nexp_min,nexp_max,rmax_R_atom_ratio_min,rmax_R_atom_ratio_max,nTries_rmax,V_max_large_r_max_ratio,nTaylorCoefs_max,dirV,dirV_aux,fn_V,r_spline,file_r_spline,file_Taylor)
	stop
end if

if (T(1)<=0d0) then
	print '(A)', 'Error: the kinetic energy of the incident electron (T1) has not been specified.'
	print *
	stop
end if
if (T(2)<-1d0.and.Ep<=-1d0) then
	print '(A)', 'Error: neither the final kinetic energy of the electron (T2) nor the photon energy (Ep) have been specified.'
	print *
	stop
end if
if (T(2)>=-1d0.and.Ep>-1d0) then
	print '(A)', 'Error: both the final kinetic energy of the electron (T2) and the photon energy (Ep) have been specified (only one of them must be specified).'
	print *
	stop
end if
if (T(2)>T(1)) then
	print '(A)', 'Error: the final kinetic energy of the electron (T2) cannot be greater than the initial energy (T1).'
	print *
	stop
else if (Ep>=T(1)) then
	print '(A)', 'Error: the energy of the photon (Ep) must be less than the final kinetic energy of the electron (T1).'
	print *
	stop
end if
if (T(2)>=-1d0) then
	if (T(2)<0d0) T(2)=-T(2)*T(1)
	Ep=T(1)-T(2)
	if (Ep<0d0) Ep=0d0
	Ep_T1_ratio=Ep/T(1)
	photon_energy=Ep
else if (Ep>0d0) then
	Ep_T1_ratio=Ep/T(1)
	photon_energy=Ep
	T(2)=T(1)-photon_energy
else
	Ep_T1_ratio=-Ep
	photon_energy=Ep_T1_ratio*T(1)
	T(2)=T(1)-photon_energy
end if
if (photon_energy<1d-30) photon_energy=0d0
if (T(1)-T(2)<1d-30) T(2)=T(1)
if (Ep_T1_ratio<1d-30) Ep_T1_ratio=0d0

if (firstStage>lastStage) then
	print '(A)', 'Error: illegal value of firstStage or lastStage has been specified:'
	print *, '     firstStage =', firstStage,','
	print *, '     lastStage = ', lastStage,'.'
	print '(A)', 'firstStage cannot be greater than lastStage.'
	print *
	stop
end if

if (CS_int/=0) then
	if (lastStage==3.and.CS_int>=2.and.(splineCS_wt_fitted/=0.or.(.not.splineCS_wt_fitted_specified))) print '(A)', 'The interpolated value of the single differential cross section will be used instead of the default or user-specified value of CS_ref_spline.'
	call Brems_CS_interp(Z,T(1),photon_energy,CS_int,CS_int_T1_fn,CS_int_Ep_T1_fn,CS_int_grid_fn_prefix,CS_int_grid_fn_suffix,CS_int_fn,CS_int_Ep_T1_min,CS_int_Ep_T1_max,CS_int_Ep_T1_max_thr,CS_int_relErrThr,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr,&
		CS_int_T1_low_min,CS_int_T1_low_max,CS_int_T1_high_min,CS_int_T1_high_max,CS_int_exclude_large_T1_T2,CS_int_fn_low,CS_int_appr_low,CS_int_IV_low,CS_int_fn_high,CS_int_appr_high,CS_int_IV_high,CS_int_fn_interm,CS_int_appr_interm,CS_int_IV_interm,&
		CS_int_useHeaders,CS_int_header_CS,CS_int_colNum_CS,CS_int_header_relErr,CS_int_colNum_relErr,CS_int_header_rel_diff,CS_int_colNum_rel_diff,CS_int_isAbsErr,checkTabPos,CS_int_T1,CS_int_T1_excl,&
		n_CS_int_T1_max,n_CS_int_T1_low,n_CS_int_T1_excl,n_CS_int_T1,CS_int_Ep_T1,n_CS_int_Ep_T1_max,n_CS_int_Ep_T1,CS_ref_spline,&
		CS_int_nKnots_min,CS_int_nKnots_max,CS_int_spline_wt_thr,CS_int_np,CS_int_spline_fn_prefix,CS_int_spline_fn_suffix)
	if (iabs(CS_int)>=2.and.CS_ref_spline<=0d0) then
		print '(A)', 'CS-interpolation error: the interpolated value is zero or negative.'
		if (lastStage==3.and.(splineCS_wt_fitted/=0.or.(.not.splineCS_wt_fitted_specified))) then
			print *
			stop
		end if
	end if
	if (CS_int<=1) stop
end if

if (T(1)<1d0-1d-12) then
	if (theta_max(1)<0d0) theta_max(1)=180d0
	if (np(1)<0) np(1)=181
	if (np(2)<0) np(2)=0
else if (T(1)<3d0+1d-12) then
	if (theta_max(1)<0d0) theta_max(1)=10d0
	if (np(1)<0) np(1)=51
	if (np(2)<0) np(2)=170
else if (T(1)<3d1+1d-11) then
	if (theta_max(1)<0d0) theta_max(1)=10d0
	if (np(1)<0) np(1)=101
	if (np(2)<0) np(2)=340
else
	if (theta_max(1)<0d0) theta_max(1)=10d0
	if (np(1)<0) np(1)=501
	if (np(2)<0) np(2)=340
end if

if (theta_max(1)<180d0-1d-12.and.theta_min_plus<theta_max(1)-1d-12) then
	print '(A)', 'Error: when theta_max1<180, parameter "theta_min+" cannot be less than theta_max1.'
	print *
	stop
end if
if (theta_min_plus>=dmax1(theta_max(1),theta_max(2))-1d-12) then
	print '(A)', 'Error: parameter "theta_min+" must be less than max(theta_max1,theta_max2).'
	print *
	stop
end if

if (firstStage==1) then
	if (split_n/=0.or.split_a/=0.or.iTestRun==-2) then
		if (lastStage>1) lastStage=1
		appr=1 ! to ensure that the Born or Sommerfeld-Maue (SM) approximations are not applied
		nuclear_model=0
		V_scr_0=1
		if (IV/=1) IV=3 ! to ensure that the coefficients of the screening function are not loaded or calculated
	end if
	if (IV<3.and.appr<-2.and.Z<=Z_max_Born.and.T(2)>=T2_min_Born-1d-12) appr=0
	if (appr<=0.and.appr>=-2.and.(IV<=0.or.IV>=3)) then
		if (IV>=3) print '(A)', 'Warning: parameter IV will be reset to 2 (approximation of the screening function by a linear combination of exponentials), because appr <= 0.'
		IV=2
	end if
end if
if (IV<=0) then
	IV=3
	if (firstStage==1.and.iTestRun/=-2) print '(''IV =                '',i5)', IV
end if

if (IV==1.and.Taylor.ne.0) then
	if (Taylor_specified) then
		print '(A)', 'Error: in the case "IV=1" , parameter "Taylor" must be zero.'
		print *
		stop
	end if
	Taylor=0
end if
	
if (firstStage==1.and.(appr>0.or.appr<-2.or.IV>=3).and.iTestRun/=-2) then
	if (nuclear_model<0) then
		if (V_scr_0==0.and.V_scr_0_specified) then
			print '(A)', 'Error: if parameter "nuclear_model" is initially negative, then parameter "V_scr_0" cannot be initially equal to 0.'
			print *
			stop
		end if
		V_scr_0=1
	end if
	call NuclearParameters(Z,T,photon_energy,1)
	if (nuclear_model==0.and.Z>137d0+1d-12) then
		print '(A)', 'Error: in the case of the point-nucleus approximation, Z cannot be greater than 137.'
		print *
		stop
	end if
	if (nuclear_model/=0) then
		if (V_scr_0==1.and.V_scr_0_specified) then
			print '(A)', 'Error: in the case of a finite nucleus, parameter "V_scr_0" cannot be equal to 1.'
			print *
			stop
		end if
		V_scr_0=0
		if (IV<=2.and.(appr==1.or.appr<-2)) then ! appr = 1 or appr has not been specified (appr = -3)
			if (appr==1) then
				print '(A)', 'Error: if parameter "nuclear_model" is nonzero and IV <= 2, then parameter "appr" cannot be equal to 1.'
				print *
				stop
			end if
			appr=2
		end if
	else if (V_scr_0==0) then
		if (Taylor.ne.0) then
			if (.not.Taylor_specified) then
				Taylor=0
			else
				print '(A)', 'Error: in the case "nuclear_model=0 V_scr_0=0", parameter "Taylor" must be zero.'
				print *
				stop
			end if
		end if
		if (expInterp.eq.1) then
			if (.not.expInterp_specified) then
				expInterp=0
			else
				print '(A)', 'Error: in the case "nuclear_model=0 V_scr_0=0", parameter "expInterp" cannot be equal to 1.'
				print *
				stop
			end if
		end if
		if (r_spline.lt.0d0) then
			if (.not.r_spline_specified) then
				r_spline=0d0
			else
				print '(A)', 'Error: in the case "nuclear_model=0 V_scr_0=0", parameter "r_spline" cannot be negative.'
				print *
				stop
			end if
		end if
		if (Zi_V.ne.0d0.or.Zi.ne.0d0) then
			print '(A)', 'Error: in the case "nuclear_model=0 V_scr_0=0", parameters "Zi_V" and "Zi" must be equal to 0.'
			print *
			stop
		end if
		if (IV<=2) then
			print '(A)', 'Error: in the case "nuclear_model=0 V_scr_0=0", parameter "IV" must be greater than 2.'
			print *
			stop
		end if
	else if (expInterp.eq.0.and.Taylor.ne.0) then
		if (expInterp_specified) then
			print '(A)', 'Error: when parameter "Taylor" is nonzero, parameter "expInterp" must be equal to 1.'
			print *
			stop
		else
			print '(A)', 'Error: when expInterp = 0, parameter "Taylor" must be equal to 0.'
			print *
			stop
		end if
	end if
end if

if (firstStage>1.or.appr<=0.and.appr>=-2.and.IV<3) call mpsetprec(300)

appr_prev=1
IV_prev=0
if (firstStage==1) then
	call Born_SM_appr(Z,T,photon_energy,IV,Z_V,ion,appr,V_parms,quad,R_atom,pr_transition2,nexp,factor,expn,factor_lo,expn_lo,theta_min,theta_max,np,&
		nd_DCS,nd_DCS_specified,nd_F,nd_HG,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,Elwert,max_min_ratio_thr,relErr_tol,tol_change_HG,nTries_max_HG,err_test_int_HG,&
		dirV_aux,file_parms,file_parms_lo,.false.,prefix,suffix,overwrite,checkTabPos,totalTime,program_version,program_timestamp,ier)
	if (appr<=0.and.(IV==1.or.IV==2).or.ier/=0) stop
end if

if (accuracy_level==0) then
	accuracy_level=1
	if (T(1)>=3d0+1d-12) accuracy_level=2
	print '(''accuracy_level =    '',i5)', accuracy_level
end if

al=abs(accuracy_level)
if (accuracy_level<0) then
	write(6, '(''Accuracy level set to'',I2,''. Some control parameters will be reset (explicit specifications of those parameters will be ignored).'')') al
	if (Kmin(1)/=1.and.firstStage<3) print '(''Kmin1 =             '',i5)', 1
	Kmin(1)=1
	Kmax(1)=-sz-1
	isAbs0_K(1)=-1
	if (Kmin(2)/=1.and.firstStage<3) print '(''Kmin2 =             '',i5)', 1
	Kmin(2)=1
	Kmax(2)=-sz-1
	isAbs0_K(2)=-1
	k2_breakpoint(1)=1
	k2_step_first=-1
	k2_step_last=-1
	lmax=-1
	lmax2=-1
	lmax_MP=-1
	lmax_MP_ratio=0d0
	tol_A=-1d0
	tol_delta=2d0
	pr_transition2=0.5d0
	R_atom=-0.5d0
	j_QP=-1
	Q_last=1d0
	vary_h_CS=vary_h_max+1
	vary_h_DCS=vary_h_max+1
	fitRange_CS=-1
	fitRange_DCS=-1
	fitRange2_CS=-1
	fitRange2_DCS=-1
	Z_def=-1
end if

if (Z_def==0.or.Z_def<0.and.T(1)<3d0+1d-12) then
	Z_def=idnint(Z)
else if (Z_def<0) then
	Z_def=max0(idnint(Z),Z_plus)
	if (Z_def/=idnint(Z)) print '(''Z_def =             '',i5)', Z_def
end if
if (T(1)>=3d0+1d-12) then
	kmax_default_MeV_plus=kmax_default_MeV_plus2
	kmax_default_MeV_0_plus=kmax_default_MeV_0_plus2
end if
do n=1,2
	do j=2,n_T1_bp-n_T1_bp1+1
		if (Z_def<Z_plus) kmax_default_MeV_0(j,n)=kmax_default_MeV_0(j,n)+idnint(kmax_default_MeV_0_plus*(1d0-dble(Z_def-1)/(Z_plus-1)))
		if (kmax_default_MeV_0(j,n)<250) then
			kmax_default_MeV_0(j,n)=idnint(kmax_default_MeV_0(j,n)*0.2d0)*5
		else
			kmax_default_MeV_0(j,n)=idnint(kmax_default_MeV_0(j,n)*0.1d0)*10
		end if
		if (kmax_default_MeV_0(j,n)>kmax_default_MeV_0_max) kmax_default_MeV_0(j,n)=kmax_default_MeV_0_max
		do i=1,n_Ep_T1_bp
			if (Z_def<Z_plus) kmax_default_MeV(i,j,n)=kmax_default_MeV(i,j,n)+idnint(kmax_default_MeV_plus*(1d0-dble(Z_def-1)/(Z_plus-1)))
			if (kmax_default_MeV(i,j,n)<250) then
				kmax_default_MeV(i,j,n)=idnint(kmax_default_MeV(i,j,n)*0.2d0)*5
			else
				kmax_default_MeV(i,j,n)=idnint(kmax_default_MeV(i,j,n)*0.1d0)*10
			end if
			if (kmax_default_MeV(i,j,n)>kmax_default_MeV_max) kmax_default_MeV(i,j,n)=kmax_default_MeV_max
		end do
	end do
end do

if ((IV==1.or.ion/=0d0).and.T(1)<1d-1) then
	if (T(1)<=1d-4) then
		kmax_fact=3d0
	else
		kmax_fact=(1d0-2d0*dlog10(T(1)))/3d0
	end if
	do j=1,n_T1_bp1
		do i=1,n_Ep_T1_bp
			Kmax_1=kmax_default(i,j)*kmax_fact
			if (Kmax_1<=245d0+1d-12) then
				kmax_default(i,j)=idnint(Kmax_1*0.2d0)*5
			else if (Kmax_1<dble(sz_default_non_tip)) then
				kmax_default(i,j)=idnint(Kmax_1*0.1d0)*10
			else
				kmax_default(i,j)=sz_default_non_tip
			end if
		end do
	end do
	do n=1,2
		do j=2,n_T1_bp-n_T1_bp1+1
			Kmax_1=kmax_default_MeV_0(j,n)*kmax_fact
			if (Kmax_1<=245d0+1d-12) then
				kmax_default_MeV_0(j,n)=idnint(Kmax_1*0.2d0)*5
			else if (Kmax_1<dble(sz_default_non_tip)) then
				kmax_default_MeV_0(j,n)=idnint(Kmax_1*0.1d0)*10
			else
				kmax_default_MeV_0(j,n)=sz_default_non_tip
			end if
			do i=1,n_Ep_T1_bp
				Kmax_1=kmax_default_MeV(i,j,n)*kmax_fact
				if (Kmax_1<=245d0+1d-12) then
					kmax_default_MeV(i,j,n)=idnint(Kmax_1*0.2d0)*5
				else if (Kmax_1<dble(sz_default_non_tip)) then
					kmax_default_MeV(i,j,n)=idnint(Kmax_1*0.1d0)*10
				else
					kmax_default_MeV(i,j,n)=sz_default_non_tip
				end if
			end do
		end do
	end do
end if

if (.not.pr_transition_specified) then
	if (IV>=3.or.appr>1) then
		pr_transition=0d0
	else
		pr_transition=1d1
	end if
end if

do i=1,n_Ep_T1_bp
	if (Ep_T1_ratio<Ep_T1_bp(i)) exit
end do
if (i==1) then
	Ep_T1_coef=0d0
	i1=1
	i2=1
else if (i<=n_Ep_T1_bp) then
	Ep_T1_coef=(Ep_T1_ratio-Ep_T1_bp(i-1))/(Ep_T1_bp(i)-Ep_T1_bp(i-1))
	i1=i-1
	i2=i
else
	Ep_T1_coef=0d0
	i1=n_Ep_T1_bp
	i2=n_Ep_T1_bp
end if

if (ndp==1) then
	if (dmin1(T(1)-photon_energy,photon_energy)>1d-1) then
		ndp=-100
	else
		ndp=-300
	end if
	if (firstStage==1.and.Ep/=0d0) print '(''ndp =               '',i5)', ndp
end if

p2=dsqrt((T(2)/emc2+2d0)*T(2)/emc2)
p21ratio=p2/dsqrt((T(1)/emc2+2d0)*T(1)/emc2)

if (T(2)/T(1)>tip_thr*(1d0+1d-14).or.T(1)<=T1_Kmax_mode_thr+1d-13) then
	sz_default=sz_default_non_tip
else if (T(1)<=3d0*T1_Kmax_mode_thr+1d-13) then
	sz_default=idnint((sz_default_non_tip+(sz_default_tip-sz_default_non_tip)/(2d0*T1_Kmax_mode_thr)*(T(1)-T1_Kmax_mode_thr))*0.1d0)*10
else
	sz_default=sz_default_tip
end if

do i=1,2
	Kmax_specified(i)=Kmax(i)>=-sz
	if (Kmax_specified(i)) then
		if (i==1.or.k12ratio>0.or.Kmax_specified(1)) cycle
		print '(A)', 'Warning: parameter Kmax2 will be ignored, because neither Kmax1 or k12ratio has been specified.'
		Kmax_specified(2)=.false.
	end if
	if (T(1)<=T1_Kmax_mode_thr+1d-13.or.Ep==0d0) then
		do j=1,n_T1_bp
			if (T1_bp(j)>T(1)) exit
		end do
		if (j==1) then
			Kmax(i)=idnint(kmax_default(i1,1)+Ep_T1_coef*(kmax_default(i2,1)-kmax_default(i1,1)))
		else if (j<=n_T1_bp1) then
			Kmax_1=kmax_default(i1,j-1)+Ep_T1_coef*(kmax_default(i2,j-1)-kmax_default(i1,j-1))
			Kmax_2=kmax_default(i1,j)+Ep_T1_coef*(kmax_default(i2,j)-kmax_default(i1,j))
			T1_coef=dlog(T(1)/T1_bp(j-1))/dlog(T1_bp(j)/T1_bp(j-1))
			Kmax(i)=idnint(Kmax_1+T1_coef*(Kmax_2-Kmax_1))
		else if (Ep/=0d0) then
			j1=j-n_T1_bp1
			Kmax_1=kmax_default_MeV(i1,j1,al)+Ep_T1_coef*(kmax_default_MeV(i2,j1,al)-kmax_default_MeV(i1,j1,al))
			if (j<=n_T1_bp) then
				j2=j1+1
				Kmax_2=kmax_default_MeV(i1,j2,al)+Ep_T1_coef*(kmax_default_MeV(i2,j2,al)-kmax_default_MeV(i1,j2,al))
				T1_coef=dlog(T(1)/T1_bp(j-1))/dlog(T1_bp(j)/T1_bp(j-1))
				Kmax_3=Kmax_1+T1_coef*(Kmax_2-Kmax_1)
				if (i==1.or.p21ratio>0.5d0+1d-14) then
					Kmax(i)=idnint(Kmax_3*0.2d0)*5
				else
					Kmax(i)=max0(30,idnint(Kmax_3*p21ratio*0.2d0)*5)
				end if
				if (Kmax(i)>=250) Kmax(i)=idnint((Kmax_1+T1_coef*(Kmax_2-Kmax_1))*0.1d0)*10
			else
				if (i==1.or.p21ratio>0.5d0+1d-14) then
					Kmax(i)=idnint(Kmax_1*0.2d0)*5
				else
					Kmax(i)=max0(30,idnint(Kmax_1*p21ratio*0.2d0)*5)
				end if
				if (Kmax(i)>=250) Kmax(i)=idnint(Kmax_1*0.1d0)*10
			end if
		else
			j1=j-n_T1_bp1
			Kmax_1=kmax_default_MeV_0(j1,al)
			if (j<=n_T1_bp) then
				j2=j1+1
				Kmax_2=kmax_default_MeV_0(j2,al)
				T1_coef=dlog(T(1)/T1_bp(j-1))/dlog(T1_bp(j)/T1_bp(j-1))
				Kmax(i)=idnint((Kmax_1+T1_coef*(Kmax_2-Kmax_1))*0.2d0)*5
				if (Kmax(i)>=250) Kmax(i)=idnint((Kmax_1+T1_coef*(Kmax_2-Kmax_1))*0.1d0)*10
			else
				Kmax(i)=idnint(Kmax_1*0.2d0)*5
				if (Kmax(i)>=250) Kmax(i)=idnint(Kmax_1*0.1d0)*10
			end if
		end if
		if (i==2.and.Ep/=0d0) then
			do j=1,n_T1_bp
				if (T1_bp(j)>T(2)) exit
			end do
			if (j==1) then
				Kmax2_test=kmax_default(1,1)
			else if (j<=n_T1_bp1) then
				Kmax_1=kmax_default(1,j-1)
				Kmax_2=kmax_default(1,j)
				T2_coef=dlog(T(2)/T1_bp(j-1))/dlog(T1_bp(j)/T1_bp(j-1))
				Kmax2_test=idnint(Kmax_1+T2_coef*(Kmax_2-Kmax_1))
			else
				j1=j-n_T1_bp1
				Kmax_1=kmax_default_MeV_0(j1,al)
				if (j<=n_T1_bp) then
					j2=j1+1
					Kmax_2=kmax_default_MeV_0(j2,al)
					T2_coef=dlog(T(2)/T1_bp(j-1))/dlog(T1_bp(j)/T1_bp(j-1))
					Kmax2_test=idnint((Kmax_1+T2_coef*(Kmax_2-Kmax_1))*0.2d0)*5
					if (Kmax2_test>=250) Kmax2_test=idnint((Kmax_1+T2_coef*(Kmax_2-Kmax_1))*0.1d0)*10
				else
					Kmax2_test=idnint(Kmax_1*0.2d0)*5
					if (Kmax2_test>=250) Kmax2_test=idnint(Kmax_1*0.1d0)*10
				end if
			end if
			if (Kmax2_test<Kmax(2)) Kmax(2)=Kmax2_test
			if (Kmax(2)>80) then
				if (Kmax(2)<250) then
					Kmax(2)=idnint(Kmax(2)*0.2d0)*5
				else
					Kmax(2)=idnint(Kmax(2)*0.1d0)*10
				end if
			end if
		end if
	else
		if (i==1) then
			if (T(2)/T(1)>tip_thr*(1d0+1d-14)) then
				Kmax_1=800d0/(1d0+p21ratio)
			else
				Kmax_1=sz1/(1d0+p21ratio)
			end if
		else
			Kmax_1=max(iabs(Kmin(1)),iabs(Kmax(1)))*p21ratio
		end if
		if (T(2)/T(1)>tip_thr*(1d0+1d-14)) then
			Kmax(i)=max0(50,idnint(Kmax_1*0.2d0)*5)
		else
			Kmax(i)=max0(30,idnint(Kmax_1*0.2d0)*5)
		end if
		if (Kmax(i)>sz_default) then
			Kmax(i)=sz_default
		else if (Kmax(i)>=250) then
			Kmax(i)=idnint(Kmax_1*0.1d0)*10
		end if
	end if
end do

k12ratio_0=k12ratio
if (k12ratio<=0) then
	k12ratio=idnint(dble(max(iabs(Kmin(1)),iabs(Kmax(1))))/max(iabs(Kmin(2)),iabs(Kmax(2))))
	if (T(2)/T(1)<0.5d0-1d-14.and.k12ratio/=2) k12ratio=max(iabs(Kmin(1)),iabs(Kmax(1)))/max(iabs(Kmin(2)),iabs(Kmax(2)))
	if (k12ratio==0) k12ratio=1
end if

Kmax1_0=Kmax(1)
if (.not.Kmax_specified(1)) then
	Kmax(1)=k12ratio*max(iabs(Kmin(2)),iabs(Kmax(2)))
	if (max(iabs(Kmin(1)),iabs(Kmax(1)))+max(iabs(Kmin(2)),iabs(Kmax(2)))>sz1.and.k12ratio>1.and.k12ratio_0<=0) then
		k12ratio=k12ratio-1
		Kmax(1)=k12ratio*max(iabs(Kmin(2)),iabs(Kmax(2)))
	end if
	if ((.not.Kmax_specified(2)).and.Kmax(1)>sz_default) then
		Kmax_1=dble(sz_default)/k12ratio
		if (T(2)/T(1)>tip_thr*(1d0+1d-14)) then
			Kmax(2)=max0(50,idnint(Kmax_1*0.2d0)*5)
		else
			Kmax(2)=max0(30,idnint(Kmax_1*0.2d0)*5)
		end if
		if (Kmax(2)>=250) Kmax(2)=idnint(Kmax_1*0.1d0)*10
		Kmax(1)=k12ratio*max(iabs(Kmin(2)),iabs(Kmax(2)))
	end if
end if

if (k12ratio_0<=0) then
	if (firstStage<=2) print '(''k12ratio =          '',i5)', k12ratio
else if (Kmax_specified(1)) then
	print '(A)', 'Warning: parameter k12ratio will be ignored, because Kmax1 has been specified.'
end if

if (firstStage<=2) then
	if (.not.Kmax_specified(1)) print '(''Kmax1 =             '',i5)', Kmax(1)
	if (.not.Kmax_specified(2)) print '(''Kmax2 =             '',i5)', Kmax(2)
	if (max(iabs(Kmin(1)),iabs(Kmax(1)))>sz) then
		print '(A)', 'Error: the value of max(|Kmax1|,|Kmin1|) is too large.'
		print *
		stop
	end if
	if (max(iabs(Kmin(2)),iabs(Kmax(2)))>sz2.and.max(iabs(Kmin(1)),iabs(Kmax(1)))+max(iabs(Kmin(2)),iabs(Kmax(2)))>sz1) then
		print '(A)', 'Error: the value of max(|Kmax1|,|Kmin1|) + max(|Kmax2|,|Kmin2|) is too large.'
		print *
		stop
	end if
end if

do i=1,2
	if (isAbs0_K(i)>=0) cycle
	isAbs0_K(i)=0
	if (Kmin(i)>0.and.Kmax(i)>0) isAbs0_K(i)=1
	if (firstStage<3) then
		if (i==1) then
			print '(''isAbs_K1 =          '',i5)', isAbs0_K(i)
		else
			print '(''isAbs_K2 =          '',i5)', isAbs0_K(i)
		end if
	end if
end do

if (isAbs0_K(2)==1.and.(Ep/=0d0.and.Kmax(2)>=80.or.Ep==0d0.and.Kmax(2)>=120)) then
	i=30
	if (Kmax(2)>300.and.k12ratio==1.or.Kmax(2)>=250.and.k12ratio>1) then
		j=10
		n=10
	else
		j=5
		n=5
	end if
else
	i=0
	j=0
	n=0
end if
if (k2_breakpoint(1)==1) then
	if (firstStage<3.and.k2_breakpoint(1)/=i) print '(''k2_breakpoint1 =    '',i5)', i
	k2_breakpoint(1)=i
end if
if (k2_breakpoint(1)==0) then
	j=0
	n=0
end if
if (k2_step_first<0.or.k2_breakpoint(1)==0) then
	show_k2_step_first=(firstStage<3.and.k2_breakpoint(1)>1.and.k2_breakpoint(1)<Kmax(2).and.k2_step_first/=j)
	k2_step_first=j
end if
if (k2_step_last<0.or.k2_breakpoint(1)==0) then
	show_k2_step_last=(firstStage<3.and.k2_breakpoint(1)>1.and.k2_breakpoint(1)<Kmax(2).and.k2_step_last/=n)
	k2_step_last=n
end if
if ((show_k2_step_first.or.show_k2_step_last).and.k2_step_first==k2_step_last) then
	print '(''k2_step =           '',i5)', k2_step_first
else
	if (show_k2_step_first) print '(''k2_step_first =     '',i5)', k2_step_first
	if (show_k2_step_last) print '(''k2_step_first =     '',i5)', k2_step_last
end if

if (k2_excl_last<0) then
	if (IV==1.or.ion/=0d0) then
		k2_excl_last=1
	else
		k2_excl_last=0
	end if
!	if (firstStage<3.and.lastStage>1.and.k2_breakpoint(1)>1.and.k2_breakpoint(1)<Kmax(2)) print '(''k2_excl_last =      '',i5)', k2_excl_last
end if

lmax0=lmax
lmax_max=max(iabs(Kmax(1)),iabs(Kmin(1)))+max(iabs(Kmax(2)),iabs(Kmin(2)))
if (max(iabs(Kmax(2)),iabs(Kmin(2)))>sz2.and.lmax_max>sz1) lmax_max=sz1
if (lmax<0) then
	if (T(1)<=T1_Kmax_mode_thr+1d-13.or.Ep==0d0) then
		lmax_0=max(iabs(Kmax1_0),iabs(Kmax(1)),iabs(Kmax(2)),iabs(Kmin(1)),iabs(Kmin(2)))
		if (al==2) lmax_0=lmax_0+idnint(0.25d0*min(max(iabs(Kmax1_0),iabs(Kmax(1)),iabs(Kmin(1))),max(iabs(Kmax(2)),iabs(Kmin(2)))))
		lmax=min(lmax_0,lmax_max)
	else
		lmax=lmax_max
	end if
	if (firstStage<3) print '(''lmax =              '',i5)', lmax
end if
if (lmin>lmax) then
	print '(A)', 'Error: illegal value of lmin or lmax has been specified:'
	print *, '     lmin =', lmin,','
	print *, '     lmax =', lmax,'.'
	print '(A)', 'lmin cannot be greater than lmax.'
	print *
	stop
end if

if (lmax_MP<0.and.lmax_MP_ratio<=0d0) then
	if (Ep_T1_ratio>=0.9499999999999d0.or.T(1)>T1_Kmax_mode_thr+1d-13.and.Ep/=0d0) then
		lmax_MP_ratio=1d0
	else if (lmax-lmin>=80) then
		lmax_MP_ratio=1d0/3d0+Ep_T1_ratio/0.95d0*(2d0/3d0)
	else
		lmax_MP_ratio0=1d0-(lmax-lmin)/8d1*(2d0/3d0)
		lmax_MP_ratio=lmax_MP_ratio0+Ep_T1_ratio/0.95d0*(1d0-lmax_MP_ratio0)
		if (lmax>lmin) then
			lmax_MP_ratio_max=(1d0/3d0+Ep_T1_ratio/0.95d0*(2d0/3d0))*8d1/(lmax-lmin)
			if (lmax_MP_ratio>lmax_MP_ratio_max) lmax_MP_ratio=lmax_MP_ratio_max
		end if
	end if
	if (lmax_MP_ratio>1d0) lmax_MP_ratio=1d0
end if

if (l_k2_thr<0) then
	l_k2_thr=30
	default_l_k2_thr=.true.
end if
if (Ep==0d0) then
	if (l_interp1<-1) l_interp1=-1
else
	lmax_MP_tmp=lmax_MP
	if (lmax_MP_ratio>0d0.and.lmax_MP_ratio<=1d0) then
		lmax_MP_tmp=idnint(lmin+(lmax-lmin)*lmax_MP_ratio)
		if (firstStage==1) print '(''lmax_MP =           '',i5)', lmax_MP_tmp
	end if
	if (lmax_MP_tmp<lmin.or.lmax_MP_tmp>lmax) then
		print '(A)', 'Error: illegal value of lmax_MP or lmax_MP_ratio has been specified (lmax_MP cannot be less than lmin or greater than lmax).'
		print *
		stop
	end if
	if (l_interp1<-1) then
		if (isAbs0_K(2)==1.and.T(1)>=3d0+1d-12.and.Kmax(2)+max(iabs(Kmax1_0),iabs(Kmax(1)),iabs(Kmin(1)))>400.and.&
			(al==1.and.lmax>100.or.al==2.and.lmax>125).and.Kmax(2)>l_k2_thr) then
			l_interp1=80
		else
			l_interp1=-1
		end if
		if (l_interp1>-1.and.firstStage<3) print '(''l_interp1 =          '',i4)', l_interp1
	else if (l_interp1>-1.and.max0(iabs(Kmin(2)),iabs(Kmax(2)))<=l_k2_thr) then
		if (firstStage<3) print '(A)', 'Warning: l_interp1 will be reset to -1 (no interpolation with respect to l), because max(|Kmin2|,|Kmax2|) <= l_k2_thr.'
		l_interp1=-1
	end if
	if (l_interp1>-1.and.lmax_MP_tmp/=lmax) then
		if (lmax0<0) then
			if (lmax_MP_ratio>0d0.and.lmax_MP_ratio<=1d0.and.firstStage==2) print '(''lmax_MP =           '',i5)', lmax_MP_tmp
			if (lmax/=lmax_MP_tmp) then
				lmax=(lmax+lmax_MP_tmp)/2
				if (firstStage<3) then
					print '(A)', 'Warning: lmax and lmax_MP will be reset to their arithmetic average, because interpolation with respect to l has been requested.'
					print '(''lmax =               '',i4)', lmax
				end if
			end if
		else if (firstStage==1) then
			print '(A)', 'Warning: lmax_MP will be set equal to lmax, because interpolation with respect to l has been requested.'
		end if
		lmax_MP_tmp=lmax
		lmax_MP_ratio=1d0
	end if
end if

if (lmax2<0.or.lmax2>lmax) lmax2=lmax
if (.not.lmax_decr_specified) then
	if (lmax2>=lmax_max.or.lmax2==0) then
		lmax_decr=0
	else
		lmax_decr=-max(1,min(10,idnint(lmax2/1d1)))
	end if
end if

if (l_step_incr<1) then
	l_step_incr=2
	if (firstStage<3.and.l_interp1>-1) print '(''l_step_incr =        '',i4)', l_step_incr
end if
if (l_step_max<1) then
	l_step_max=58
	if (firstStage<3.and.l_interp1>-1) print '(''l_step_max =         '',i4)', l_step_max
end if
if (default_l_k2_thr.and.firstStage<3.and.l_interp1>-1) print '(''l_k2_thr =           '',i4)', l_k2_thr

ion1=ion
if (IV==1) ion1=1d0
tol_factor=dmax1(5d3*dabs(ion1),1d0)
if (tol_A<0d0) then
	if (Ep==0d0.and.dabs(R_atom)<1d0) then ! R_atom=0 (either by default, or specified explicitly)
		tol_A=tol_A_default(2)*tol_factor
	else if (method==3.and.R_atom/=0d0.and.(tol_delta==0d0.or.tol_delta>1d0)) then ! R_atom/=0 (either by default, or specified explicitly)
		tol_A=0d0
	else
		tol_A=tol_A_default(al)*tol_factor
	end if
	if (firstStage==1.and.iTestRun/=-2) print '(''tol_A =             '',1pE14.6)', tol_A
end if
if (tol_delta>1d0) then
	if (Ep==0d0.and.dabs(R_atom)<1d0) then ! R_atom=0 (either by default, or specified explicitly)
		tol_delta=tol_delta_default(2)*tol_factor
	else if (method==3.and.R_atom/=0d0.and.tol_A==0d0) then ! R_atom/=0 (either by default, or specified explicitly)
		tol_delta=0d0
	else
		tol_delta=tol_delta_default(al)*tol_factor
	end if
	if (firstStage==1.and.iTestRun/=-2) print '(''tol_delta =         '',1pE14.6)', tol_delta
end if
if (Q_last>0d0) then
	if (Ep/=0d0) then
		Q_last=Q_last_default(al)
	else
		Q_last=0d0
	end if
	if (firstStage==1.and.iTestRun/=-2) print '(''Q_last =            '',1pE14.6)', Q_last
end if

call Default_R_atom_pr_transition2(R_atom,IV,ion,pr_transition2,photon_energy,T(1),p2,(firstStage==1))

if (firstStage==1.and.Ep==0d0.and.(IV==1.or.ion/=0d0).and.isAbs0_K(1)/=0.and.isAbs0_K(2)/=0.and.Kmin(1)==1.and.Kmin(2)==1.and.max0(Kmax(1),Kmax(2))<=idnint(p2*R_atom)) then
	print '(''WARNING: soft-photon cross sections for an ion may be inaccurate if Kmax < p*R_atom ='',1pE8.1,'' (current value of Kmax is equal to'',I5,'').'')', p2*R_atom,max0(Kmax(1),Kmax(2))
end if

if (acc_fact/=1d0) then
	if (acc_fact<=0d0) then
		print '(A)', 'Error: the correction factor of the step sizes and tolerances controlling the accuracy of the numerical solution (acc_fact) must be positive.'
		print *
		stop
	end if
	if (firstStage==1) then
		if (method/=1) then
			print '(''Values of parameters "pr_incr", "r_incr_max", and "delta_V_max" will be modified by the factor acc_fact ='',1pE15.7,''.'')', acc_fact
		else
			print '(''Values of parameters "step1", "pr_incr", "r_incr_max", and "delta_V_max" will be modified by the factor acc_fact ='',1pE15.7,''.'')', acc_fact
		end if
	end if
	step(1)=step(1)*acc_fact
	pr_incr=pr_incr*acc_fact
	r_incr_max=r_incr_max*acc_fact
	delta_V_max=delta_V_max*acc_fact
end if
if (r_incr_max==0d0) then
	r_incr_max=-1d-2
	if (firstStage==1) print '(''r_incr_max =        '',1pE14.6)', r_incr_max
end if
if (delta_V_max<0d0) then
	delta_V_max=1d-2
	if (firstStage==1) print '(''delta_V_max =       '',1pE14.6)', delta_V_max
end if
if (tol_V<=0d0) then
	if (Ep==0d0) then
		tol_V=1d-10
	else
		tol_V=1d0
	end if
	if (tol_V<1d0.and.firstStage==1.and.IV/=1.and.ion==0d0) print '(''tol_V =             '',1pE14.6)', tol_V
end if

if (j_QP<0) then
	j_QP=2
!	j_QP=2*(al-1)
!	if (firstStage==1) print '(''j_QP =              '',i5)', j_QP
end if

fittingPossible=Kmin(1)==1.and.Kmin(2)==1.and.isAbs0_K(1)/=0.and.isAbs0_K(2)/=0.and.Kmax(1)>1.and.Kmax(2)>1
if (lastStage==3.and.(.not.fittingPossible)) then
	if (firstStage<3) then
		print '(A)', 'Warning: the requirements for the nonlinear fitting of the CS and DCS as a function of kmax are not satisfied. lastStage will be set to 2.'
		lastStage=2
	else
		print *
		print '(A)', 'Error: the requirements for the nonlinear fitting of the CS and DCS as a function of kmax are not satisfied. The kmax-fitting will not be performed.'
		print *
		stop
	end if
end if
if (S_data>1.and.((.not.fittingPossible).or.T(1)<=T1_Kmax_mode_thr_plus(0)+1d-10.or.Kmax(2)<25.or.Ep==0d0.or.T(1)>3d0+1d-12.and.T(2)/T(1)<=1d-4*(1d0+1d-9))) then
	if (S_data==2) then
		print *
		print '(A)', 'Error: the option "S_data=2" is not compatible with the current values of other parameters.'
		print *
		stop
	end if
	if (S_data_specified) print '(A)', 'Warning: S_data will be reset to 1.'
	S_data=1
end if

if (T(1)>3d0+1d-12.and.T(2)/T(1)<=1d-4*(1d0+1d-9)) then ! Modify the spline fitting conditions so as to minimize distortions of the angular dependence of the final kmax-fitted DCS
	if (fitRange_CS<=0) fitRange_CS=1
	if (fitRange_DCS<=0) fitRange_DCS=1
	if (.not.spline_theta_max_fitted_specified) spline_theta_max_fitted(1:2)=dmax1(theta_max(1),theta_max(2))
	if (.not.splineInt_min_fitted_specified) then
		if ((.not.splineInt_max_fitted_specified).or.splineInt_max_fitted>=5) then
			splineInt_min_fitted=5
		else
			splineInt_min_fitted=splineInt_max_fitted
		end if
	end if
	if (.not.splineRef_specified(0)) splineRef(0)=0
	if (.not.splineRef_specified(1)) splineRef(1)=0
	if (.not.splineRef_specified(2)) splineRef(2)=0
	if (.not.splineFit_wt_specified) splineFit_wt=-2
	if (.not.wt_avg_DCS_specified) wt_avg_DCS=2
	if (.not.spline_combine_specified) spline_combine=2
end if
if (T(1)>3d0+1d-12.and.T(2)/T(1)<=2d-3+1d-12.and.(.not.thrCorr_extrap_specified).and.(.not.thrAngle_extrap_specified)) thrCorr_extrap(1:2)=0d0

splineCS_wt_fitted_init=splineCS_wt_fitted
if (CS_ref_spline>0d0.and.(.not.splineCS_wt_fitted_specified)) splineCS_wt_fitted=1
splineInt_min_fitted_init=splineInt_min_fitted
splineExt_fitted_init=splineExt_fitted
splineUnc_wt_fitted_init=splineUnc_wt_fitted
alt_CS_mode=(T(1)>T1_CS_mode_thr+1d-13.and.T(2)>T2_CS_mode_thr+1d-13.and.T(2)/T(1)>tip_thr*(1d0+1d-14).and.Ep/=0d0)

if (T(2)/T(1)<=tip_thr*(1d0+1d-14).and.(.not.splineExt_fitted_specified)) splineExt_fitted=-2

if (T(1)<=T1_Kmax_mode_thr+1d-13.and.T(2)<=T2_thr_mu(1)+1d-13.or.T(1)>T1_Kmax_mode_thr+1d-13.and.T(2)<=T2_thr_mu(2)+1d-13) then
	if (.not.thr_range_mu_specified(1)) thr_range_mu(1)=181d0
	if (.not.thr_range_mu_specified(2)) thr_range_mu(2)=181d0
end if
	
if (maxRelErr<0d0) then
	maxRelErr=5d-2
	if (lastStage==3) print '(''maxRelErr =         '',1pE14.6)', maxRelErr
end if
if (lmax_decr>0.and.maxRelErr>0d0) then
	maxRelErr=0d0
	if (lastStage==3) print '(A)', 'Warning: maxRelErr has been set to 0, because lmax_decr > 0.'
end if

if (maxRelErr2<0d0) then
	if (maxRelErr>0d0) then
		maxRelErr2=1d-3
	else
		maxRelErr2=0d0
	end if
	if (lastStage==3) print '(''maxRelErr2 =        '',1pE14.6)', maxRelErr2
end if
if (maxRelErr==0d0.and.maxRelErr2>0d0) then
	maxRelErr2=0d0
	if (lastStage==3) print '(A)', 'Warning: maxRelErr2 has been set to 0, because maxRelErr = 0.'
end if
if (lmax_decr>=0.and.maxRelErr2>0d0) then
	maxRelErr2=0d0
	if (lastStage==3) print '(A)', 'Warning: maxRelErr2 has been set to 0, because lmax_decr >= 0.'
end if

if (nErrMax<0) then
	if (T(1)<3d0+1d-12) then
		nErrMax=6
	else
		nErrMax=12
	end if
	if (lastStage==3) print '(''nErrMax =           '',i5)', nErrMax
end if

if (iabs(vary_h_CS)>vary_h_max) then
	vary_h_CS=vary_h_CS_default(al)
	if (lastStage==3.and.(.not.alt_CS_mode)) print '(''vary_h_CS =         '',i5)', vary_h_CS
end if
if (iabs(vary_h_DCS)>vary_h_max) then
	vary_h_DCS=vary_h_DCS_default(al)
	if (lastStage==3.and.fitMode/=0) print '(''vary_h_DCS =        '',i5)', vary_h_DCS
end if

if (fittingPossible.and.kmax_fit==-2) then
	kmax_fit=min(Kmax(1),Kmax(2))
	if (lastStage==3) print '(''kmax_fit =          '',i5)', kmax_fit
end if

if (shift_k_max_CS<0) then
	if (shift_k_mode_CS==1) then
		shift_k_max_CS=1000 ! the maximum shift will be equal to -shift_k_max_ratio times the number of points in the fitting interval corresponding to fitRange_CS=2
	else
		shift_k_max_CS=19
	end if
end if

if (shift_k_max_DCS<0) then
	if (shift_k_mode_DCS==1) then
		shift_k_max_DCS=1000 ! the maximum shift will be equal to -shift_k_max_ratio times the number of points in the fitting interval corresponding to fitRange_DCS=2
	else
		shift_k_max_DCS=19
	end if
end if

if ((Npasses_CS==2.or.Npasses_CS<1).and.shift_k_mode_CS==1) then
	if (lastStage==3) then
		if (Npasses_CS==2) then
			print '(A)', 'Error: Npasses_CS cannot be equal to 2, because shift_k_mode_CS = 1.'
			print *
			stop
		else
!			if (.not.alt_CS_mode) print '(''Npasses_CS =        '',i5)', 1
		end if
	end if
	Npasses_CS=1
end if
if ((Npasses_DCS==2.or.Npasses_DCS<1).and.fitMode/=0.and.shift_k_mode_DCS==1) then
	if (lastStage==3) then
		if (Npasses_DCS==2) then
			print '(A)', 'Error: Npasses_DCS cannot be equal to 2, because shift_k_mode_DCS = 1.'
			print *
			stop
		else
!			print '(''Npasses_DCS =       '',i5)', 1
		end if
	end if
	Npasses_DCS=1
end if
if (Npasses_CS<1) then
	Npasses_CS=2
	if (lastStage==3.and.(.not.alt_CS_mode)) print '(''Npasses_CS =        '',i5)', Npasses_CS
end if
if (Npasses_DCS<1) then
	if (fitMode/=0) then
		Npasses_DCS=2
		if (lastStage==3) print '(''Npasses_DCS =       '',i5)', Npasses_DCS
	else
		Npasses_DCS=1
	end if
end if

if (Npasses_CS==2) then
	if (fitRange_CS<1) then
		fitRange_CS=3
		if (shift_k_mode_CS==3) fitRange_CS=2
		if (lastStage==3.and.(.not.alt_CS_mode)) print '(''fitRange_CS =       '',i5)', fitRange_CS
	else if (shift_k_mode_CS==3.and.fitRange_CS==3) then
		fitRange_CS=2
		if (lastStage==3) print '(A)', 'Warning: fitRange_CS has been reset to 2, because fitRange_CS and shift_k_mode_CS cannot be both equal to 3.'
	else if ((.not.fitRange_CS_specified).and.lastStage==3) then
		if (.not.alt_CS_mode) print '(''fitRange_CS =       '',i5)', fitRange_CS
	end if
	if (fitRange2_CS<1) then
		fitRange2_CS=2
		if (shift_k_mode_CS==2.and.fitRange_CS==3) fitRange2_CS=3
		if (lastStage==3.and.(.not.alt_CS_mode)) print '(''fitRange2_CS =      '',i5)', fitRange2_CS
	else if (shift_k_mode_CS==3.and.fitRange2_CS==3) then
		fitRange2_CS=2
		if (lastStage==3.and.(.not.alt_CS_mode)) print '(A)', 'Warning: fitRange2_CS has been reset to 2, because fitRange2_CS and shift_k_mode_CS cannot be both equal to 3.'
	end if
	if (maxShiftErrRatio_CS>1d0) then
		maxShiftErrRatio_CS=1d0
!		if (lastStage==3.and.(.not.alt_CS_mode)) print '(A)', 'Warning: maxShiftErrRatio_CS has been reset to 1, because Npasses_CS = 2.'
	end if
else if (fitRange_CS<1.or.(.not.fitRange_CS_specified)) then
	if (fitRange_CS<1) fitRange_CS=3
	if (lastStage==3.and.(.not.alt_CS_mode)) print '(''fitRange_CS =       '',i5)', fitRange_CS
end if

if (Npasses_DCS==2) then
	if (fitRange_DCS<1) then
		fitRange_DCS=2
!		fitRange_DCS=3
		if (shift_k_mode_DCS==3) fitRange_DCS=2
		if (lastStage==3.and.fitMode/=0) print '(''fitRange_DCS =      '',i5)', fitRange_DCS
	else if (shift_k_mode_DCS==3.and.fitRange_DCS==3) then
		fitRange_DCS=2
		if (lastStage==3.and.fitMode/=0) print '(A)', 'Warning: fitRange_DCS has been reset to 2, because fitRange_DCS and shift_k_mode_DCS cannot be both equal to 3.'
	else if ((.not.fitRange_DCS_specified).and.lastStage==3.and.fitMode/=0) then
		print '(''fitRange_DCS =      '',i5)', fitRange_DCS
	end if
	if (fitRange2_DCS<1) then
		fitRange2_DCS=2
		if (shift_k_mode_DCS==2.and.fitRange_DCS==3) fitRange2_DCS=3
		if (lastStage==3.and.fitMode/=0) print '(''fitRange2_DCS =     '',i5)', fitRange2_DCS
	else if (shift_k_mode_DCS==3.and.fitRange2_DCS==3) then
		fitRange2_DCS=2
		if (lastStage==3) print '(A)', 'Warning: fitRange2_DCS has been reset to 2, because fitRange2_DCS and shift_k_mode_DCS cannot be both equal to 3.'
	end if
	if (maxShiftErrRatio_DCS>1d0) then
		maxShiftErrRatio_DCS=1d0
!		if (lastStage==3.and.fitMode/=0) print '(A)', 'Warning: maxShiftErrRatio_DCS has been reset to 1, because Npasses_DCS = 2.'
	end if
else if (Npasses_DCS==1.and.Npasses_CS==2.and.fit_SF_DCS==3) then
	print '(A)', 'Error: Npasses_DCS cannot be equal to 1, because Npasses_CS = 2 and fit_SF_DCS = 3.'
	print *
	stop
else if (fitRange_DCS<1.or.(.not.fitRange_DCS_specified)) then
	if (fitRange_DCS<1) fitRange_DCS=2
!	if (fitRange_DCS<1) fitRange_DCS=3
	if (lastStage==3.and.fitMode/=0) print '(''fitRange_DCS =      '',i5)', fitRange_DCS
end if

if (overwrite>=0) then
	if (iSkip_specified.or.iCalculate_specified.or.iFit_specified) print '(A)', 'Specification of parameter "overwrite" takes priority over the specifications of parameters "iSkip", "iCalculate" and "iFit".'
	if (overwrite>0) then
		iSkip=-1
		iCalculate=1
		iFit=1
	else
		iSkip=1
		iCalculate=0
		iFit=0
	end if
end if

if (fittingPossible) then
	if (avg_period_min_CS<1) then
		if (k2_step_last/=0) then
			avg_period_min_CS=k2_step_last
			if (firstStage<=2.and.lastStage==3.and.(.not.alt_CS_mode)) print '(''avg_period_min_CS = '',i5)', avg_period_min_CS
		else if (firstStage<=2.and.lastStage==3.and.(.not.alt_CS_mode)) then
			if (kmax_fit>=80.or.kmax_fit==-1.and.Kmax(2)>=80) then
				print '(''avg_period_min_CS = '',i5)', 5
			else
				print '(''avg_period_min_CS = '',i5)', 1
			end if
		end if
	end if
	if (avg_period_min_DCS<1) then
		if (k2_step_last/=0) then
			avg_period_min_DCS=k2_step_last
			if (firstStage<=2.and.lastStage==3.and.fitMode/=0) print '(''avg_period_min_DCS ='',i5)', avg_period_min_DCS
		else if (firstStage<=2.and.lastStage==3.and.fitMode/=0) then
			if (kmax_fit>=80.or.kmax_fit==-1.and.Kmax(2)>=80) then
				print '(''avg_period_min_DCS ='',i5)', 5
			else
				print '(''avg_period_min_DCS ='',i5)', 1
			end if
		end if
	end if
end if
if (avg_period_max_CS<1) avg_period_max_CS=1000
if (avg_period_max_DCS<1) avg_period_max_DCS=1000

if (spline_theta_rangeMin<=0d0.and.spline_theta_rangeMax<=0d0) then
	spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
	spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
	default_spline_rangeMinMax=.true.
else if (spline_theta_rangeMax<=0d0) then
	spline_theta_rangeMax=spline_theta_rangeMin
	default_spline_rangeMinMax=.false.
else if (spline_theta_rangeMin<=0d0) then
	spline_theta_rangeMin=spline_theta_rangeMax
	default_spline_rangeMinMax=.false.
end if

do i=1,2
	if (IV_ref(i)==0) IV_ref(i)=min0(IV,2)
	if (T1_thr0(i)<0d0) then
		if (iabs(IV_ref(i))==1.or.appr_ref(i)==0) then ! pure Coulomb potential or Born approximation
			T1_thr0(i)=0d0 ! no limitation on T1
		else ! screened potential and SM approximation
			T1_thr0(i)=5d-5 ! reference DCS No. i will not be used when T1 < 50 eV
		end if
	end if
	if (T2_thr0(i)<0d0) then
		if (iabs(IV_ref(i))==1.or.appr_ref(i)==0) then ! pure Coulomb potential or Born approximation
			T2_thr0(i)=0d0 ! no limitation on T2
		else ! screened potential and SM approximation
			T2_thr0(i)=2.5d-6 ! reference DCS No. i will not be used when T2 < 2.5 eV
		end if
	end if
	if (Ep_thr0(i)<0d0) then
		if (appr_ref(i)==0) then ! Born approximation
			Ep_thr0(i)=0d0 ! no limitation on Ep
		else ! SM approximation
			Ep_thr0(i)=1d-10 ! reference DCS No. i will not be used when Ep = 0
		end if
	end if
	if (T1_thr_fitted(i)<0d0) then
		if (iabs(IV_ref(i))==1.or.appr_ref(i)==0) then ! pure Coulomb potential or Born approximation
			T1_thr_fitted(i)=0d0 ! no limitation on T1
		else ! screened potential and SM approximation
			T1_thr_fitted(i)=5d-5 ! reference DCS No. i will not be used when T1 < 50 eV
		end if
	end if
	if (T2_thr_fitted(i)<0d0) then
		if (iabs(IV_ref(i))==1.or.appr_ref(i)==0) then ! pure Coulomb potential or Born approximation
			T2_thr_fitted(i)=0d0 ! no limitation on T2
		else ! screened potential and SM approximation
			T2_thr_fitted(i)=2.5d-6 ! reference DCS No. i will not be used when T2 < 2.5 eV
		end if
	end if
	if (Ep_thr_fitted(i)<0d0) then
		if (appr_ref(i)==0) then ! Born approximation
			Ep_thr_fitted(i)=0d0 ! no limitation on Ep
		else ! SM approximation
			Ep_thr_fitted(i)=1d-10 ! reference DCS No. i will not be used when Ep = 0
		end if
	end if
end do

if (lastStage==3.and.CS_ref_spline==0d0.and.alt_CS_mode.and.&
	(splineCS_wt_fitted/=0.or.(.not.splineCS_wt_fitted_specified)).and.output_mu/=-1.and.(S_data/=2.and.theta_min<1d-6.or.S_data==2.and.theta_min_plus<1d-6)) then
	print *
	print '(A)', 'Warning: if the CS-interpolation data are available, then the option "CS_int=2" is recommended in order to improve accuracy of the final DDCS.'
else if (lastStage==3.and.CS_ref_spline>0d0.and.splineCS_wt_fitted/=0.and.(S_data/=2.and.theta_min>=1d-6.or.S_data==2.and.theta_min_plus>=1d-6)) then
	print *
	if (CS_int>1) then
		print '(A)', 'Warning: parameter CS_int will have no effect, because the minimum angle is nonzero.'
	else
		print '(A)', 'Warning: parameter CS_ref_spline will not be used, because the minimum angle is nonzero.'
	end if
end if
	
print *

firstStage2=firstStage
lastStage2=lastStage
if (Ep/=0d0.and.iTestRun==-2.and.firstStage==1) lastStage2=1
skip(1:2)=.false.
tm_n=-1d0
tm_a=-1d0
lmax2_bak=lmax2
lmax3_bak=lmax3
lmax_decr3_bak=lmax_decr3

Kmin_bak(1:2,1)=Kmin(1:2)
Kmax_bak(1:2,1)=Kmax(1:2)
k12ratio_bak(1)=k12ratio
lmax_bak(1)=lmax
lmax_MP_bak(1)=lmax_MP
lmax_MP_ratio_bak(1)=lmax_MP_ratio
lmin_bak(1)=lmin
lmax_decr_bak(1)=lmax_decr
l_interp1_bak(1)=l_interp1
isAbs0_K_bak(1:2,1)=isAbs0_K(1:2)
k2_breakpoint_bak(1:sz,1)=k2_breakpoint(1:sz)
k2_step_first_bak(1)=k2_step_first
k2_step_last_bak(1)=k2_step_last
R_atom_delta_bak(1)=R_atom_delta
R_atom_bak(1)=R_atom
pr_transition2_bak(1)=pr_transition2
pr_Bessel_bak(1)=pr_Bessel
r_spline_bak(1)=r_spline
suffix0_bak(1)=suffix0
theta_min_bak=theta_min
theta_max_bak(1:2)=theta_max(1:2)
np_bak(1:2)=np(1:2)
tol_test_a_bak=tol_test_a
iCalculate_bak=iCalculate
if (S_data>1) then
	if (T1_Kmax_mode_thr_plus(1)<T1_Kmax_mode_thr_plus(0)) then
		print '(A)', 'Error: parameter "T1_Kmax_mode_thr1+" cannot be less than parameter "T1_Kmax_mode_thr0+".'
		print *
		stop
	end if
	if (T1_Kmax_mode_thr_plus(2)<T1_Kmax_mode_thr_plus(1)) then
		print '(A)', 'Error: parameter "T1_Kmax_mode_thr2+" cannot be less than parameter "T1_Kmax_mode_thr1+".'
		print *
		stop
	end if
	if (T(1)>=T1_Kmax_mode_thr_plus(2)-1d-10) then
		Kmax_plus(1)=Kmax1_max_plus
	else if (T(1)>T1_Kmax_mode_thr_plus(1)+1d-10) then
		Kmax_plus(1)=idnint(Kmax1_min_plus+(T(1)-T1_Kmax_mode_thr_plus(1))/(T1_Kmax_mode_thr_plus(2)-T1_Kmax_mode_thr_plus(1))*(Kmax1_max_plus-Kmax1_min_plus))
	else
		Kmax_plus(1)=Kmax(1)
	end if
	Kmax_plus(2)=min0(30, max0(15, Kmax(2)/4))
	Kmax_plus(1)=(Kmax_plus(1)/Kmax_plus(2))*Kmax_plus(2)
	if (Kmax(1)>=Kmax_plus(1).and.Kmax(2)>=Kmax_plus(2).and.lmax_MP_tmp>=Kmax_plus(1)+Kmax_plus(2)) then
		Kmin_bak(1,2)=Kmin(1)
	else
		Kmin_bak(1,2)=min0(Kmax(1),lmax_MP_tmp-Kmax_plus(2))+1
		if (Kmin_bak(1,2)<1) then
			if (S_data==2) then
				print *
				print '(A)', 'Error: the option "S_data=2" is not compatible with the current values of other parameters.'
				print *
				stop
			end if
			if (S_data_specified) print '(A)', 'Warning: S_data will be reset to 1.'
			S_data=1
		end if
	end if
	Kmax_bak(1,2)=Kmax_plus(1)
	Kmin_bak(2,2)=1
	Kmax_bak(2,2)=Kmax_plus(2)
	k12ratio_bak(2)=Kmax_plus(1)/Kmax_plus(2)
	lmax_bak(2)=Kmax_plus(1)+Kmax_plus(2)
	lmax_MP_bak(2)=lmax_bak(2)
	lmax_MP_ratio_bak(2)=1d0
	lmin_bak(2)=0
	lmax_decr_bak(2)=max0(lmax_decr,0)
	l_interp1_bak(2)=-1
	isAbs0_K_bak(1:2,2)=1
	k2_breakpoint_bak(1,2)=0
	R_atom_delta_bak(2)=R_atom_delta_plus
	R_atom_bak(2)=R_atom
	pr_transition2_bak(2)=pr_transition2
	pr_Bessel_bak(2)=pr_Bessel
	r_spline_bak(2)=r_spline
	suffix0_bak(2)=suffix0
end if
if (S_data==1) then
	i_data_min=1
	i_data_max=1
else if (S_data==2) then
	i_data_min=2
	i_data_max=2
else
	i_data_min=1
	i_data_max=2
	R_atom_init=R_atom
	pr_transition2_init=pr_transition2
	pr_Bessel_init=pr_Bessel
	r_spline_init=r_spline
	suffix0_init=suffix0
end if
if (S_data==2.and.firstStage<=2.and.lastStage>=2.and.lmax2_specified) call W('Warning: when S_data=2, parameter lmax2 cannot be specified by the user.')
if (S_data==2.and.lastStage==3) then
	if (thr_range_mu_specified(1).or.thr_range_mu_specified(2)) call W('Warning: when S_data=2, parameters thr_range_mu1 and thr_range_mu2 cannot be specified by the user (the mu-correction is disabled).')
	if (mu_specified) call W('Warning: when S_data=2, specification of parameters controlling the mu-correction will have no effect (the mu-correction is disabled).')
	if (splineRef_specified(0).or.splineRef_specified(1).or.splineRef_specified(2)) call W('Warning: when S_data=2, parameters splineRef0, splineRef1, and splineRef2 cannot be specified by the user (they are equal to zero).')
	if (T1_CS_mode_thr_specified) call W('Warning: when S_data=2, parameter T1_CS_mode_thr cannot be specified by the user (T1_CS_mode_thr = 0).')
	if (fitRange_CS_specified.or.fitRange_DCS_specified) call W('Warning: when S_data=2, parameters fitRange_CS and fitRange_DCS cannot be specified by the user (they are equal to 1).')
	if (fitMode_specified) call W('Warning: when S_data=2, parameter fitMode cannot be modified by the user (fitMode = 1).')
	if (fit_SF_DCS_specified) call W('Warning: when S_data=2, parameter fit_SF_DCS cannot be modified by the user (fit_SF_DCS = 2).')
	if (Nfit_specified) call W('Warning: when S_data=2, parameters Nfit_CS and Nfit_DCS cannot be modified by the user (they are equal to 0).')
	if (tol_range_max_specified) call W('Warning: when S_data=2, parameters tol_range_max and tol_range_max2 cannot be specified by the user (they are equal to 0.002).')
	if (spline_theta_min_fitted_specified) call W('Warning: when S_data=2, parameters spline_theta_min_fitted[1,2] and n_spline_theta_min_fitted cannot be specified by the user (the start of the spline-fitting interval is equal to theta_min+).')
	if (spline_theta_max_fitted_specified.or.n_spline_theta_max_fitted_specified)&
		call W('Warning: when S_data=2, specification of parameters spline_theta_max_fitted[1,2] and n_spline_theta_max_fitted will have no effect (the endpoint of the spline-fitting interval is controlled by parameters extrap_offset+ and n_extrap+).')
	if (spline_theta_max_thr_specified) call W('Warning: when S_data=2, parameter spline_theta_max_thr cannot be specified by the user.')
	if (spline_theta_range_specified) call W('Warning: when S_data=2, parameters spline_theta_rangeMin and spline_theta_rangeMax cannot be specified by the user.')
	if (extrap_specified.or.thrCorr_extrap_specified.or.thrAngle_extrap_specified) then
		if (T(1)>3d0+1d-12.and.T(2)/T(1)<=2d-3+1d-12) then
			call W('Warning: when S_data=2 and T1 > 3 MeV and T2/T1 <= 0.02, parameters controlling large-angle polynomial extrapolation cannot be specified by the user (polynomial extrapolation is disabled).')
		else if (extrap_specified) then
			call W('Warning: when S_data=2, some parameters controlling large-angle polynomial extrapolation cannot be specified by the user (only thrCorr_extrap1, thrCorr_extrap2, thrAngle_extrap1 and thrAngle_extrap2 can be modified).')
		end if
	end if
	if (avg_period_specified) call W('Warning: when S_data=2, parameters avg_period_min_(D)CS and avg_period_max_(D)CS cannot be specified by the user (theay are equal to 1).')
	if (shift_k_mode_specified) call W('Warning: when S_data=2, parameters shift_k_mode_CS and shift_k_mode_DCS cannot be modified by the user (they are equal to 1).')
	if (shift_k_max_specified) call W('Warning: when S_data=2, parameters shift_k_max_CS and shift_k_max_DCS cannot be modified by the user (they are equal to 1000).')
	if (Npasses_specified) call W('Warning: when S_data=2, parameters Npasses_CS and Npasses_DCS cannot be modified by the user (they are equal to 1).')
	if (simple_exp_DCS_specified) call W('Warning: when S_data=2, parameters controlling the conditions of simple exponential extrapolation of DCS(kmax) cannot be modified by the user (the fitting function is c +/- exp(a + b * kmax)).')
	if (fit_DCS_specified) call W('Warning: when S_data=2, the user cannot control fitting of DCS(kmax) (this dependence is always fitted by a superposition of a decaying exponential of kmax and a constant).')
	if (fit_CS_specified) call W('Warning: when S_data=2, the user cannot control fitting of CS(kmax) (this dependence is not fitted).')
	if (maxRelErr2_specified) call W('Warning: when S_data=2, parameter maxRelErr2 cannot be modified by the user (maxRelErr2 = 0).')
	if (splineFit_wt_specified) call W('Warning: when S_data=2, parameter splineFit_wt cannot be modified by the user (splineFit_wt = -2).')
	if (wt_avg_DCS_specified) call W('Warning: when S_data=2, parameter wt_avg_DCS cannot be modified by the user (wt_avg_DCS = 2).')
	if (spline_combine_specified) call W('Warning: when S_data=2, parameter spline_combine cannot be modified by the user (spline_combine = 2).')
	if (fn_lmax3_specified) call W('Warning: when S_data=2, parameter fn_lmax3 cannot be modified by the user (fn_lmax3 = ''.'').')
	if (kmax_fit_specified) call W('Warning: when S_data=2, parameter kmax_fit cannot be modified by the user (kmax_fit = -1).')
end if
if (warning) print *
if (T(1)>3d0+1d-12.and.T(2)/T(1)<=1d-4*(1d0+1d-9).and.(.not.spline_theta_max_fitted_specified)) spline_theta_max_fitted_specified=.true.
avg_period_min_CS_bak=avg_period_min_CS
avg_period_max_CS_bak=avg_period_max_CS
avg_period_min_DCS_bak=avg_period_min_DCS
avg_period_max_DCS_bak=avg_period_max_DCS
if (S_data==3) then
	angles_specified_bak=angles_specified
	thr_range_mu_bak(1:2)=thr_range_mu(1:2)
	splineRef_bak(0:2)=splineRef(0:2)
	fitRange_CS_bak=fitRange_CS
	fitRange_DCS_bak=fitRange_DCS
	fitRange_DCS_bak=fitRange_DCS
	fitMode_bak=fitMode
	fit_SF_DCS_bak=fit_SF_DCS
	Nfit_CS_bak=Nfit_CS
	Nfit_DCS_bak=Nfit_DCS
	tol_range_max_bak=tol_range_max
	tol_range_max2_bak=tol_range_max2
	spline_theta_min_fitted_bak(1:2)=spline_theta_min_fitted(1:2)
	n_spline_theta_min_fitted_bak=n_spline_theta_min_fitted
	spline_theta_max_fitted_bak(1:2)=spline_theta_max_fitted(1:2)
	n_spline_theta_max_fitted_bak=n_spline_theta_max_fitted
	spline_theta_min_fitted_specified_bak=spline_theta_min_fitted_specified
	spline_theta_max_fitted_specified_bak=spline_theta_max_fitted_specified
	spline_theta_max_thr_bak=spline_theta_max_thr
	default_spline_rangeMinMax_bak=default_spline_rangeMinMax
	spline_theta_rangeMin_bak=spline_theta_rangeMin
	spline_theta_rangeMax_bak=spline_theta_rangeMax
	shift_k_mode_CS_bak=shift_k_mode_CS
	shift_k_mode_DCS_bak=shift_k_mode_DCS
	shift_k_max_CS_bak=shift_k_max_CS
	shift_k_max_DCS_bak=shift_k_max_DCS
	Npasses_CS_bak=Npasses_CS
	Npasses_DCS_bak=Npasses_DCS
	simple_exp_DCS_bak=simple_exp_DCS
	d_exp_DCS_bak(1:2)=d_exp_DCS(1:2)
	simple_exp_thr_DCS_bak(1:2)=simple_exp_thr_DCS(1:2)
	polyn_thr_DCS_bak(1:2)=polyn_thr_DCS(1:2)
	d_polyn_DCS_bak(1:2)=d_polyn_DCS(1:2)
	maxDeg_DCS_bak(1:2)=maxDeg_DCS(1:2)
	maxRelErr_bak=maxRelErr
	maxRelErr2_bak=maxRelErr2
	splineFit_wt_bak=splineFit_wt
	wt_avg_DCS_bak=wt_avg_DCS
	fn_lmax3_bak=fn_lmax3
	spline_combine_bak=spline_combine
	kmax_fit_bak=kmax_fit
	kmax_spline_bak=kmax_spline
	extrap_files_bak=extrap_files
	output_interm0_bak=output_interm0
	output_mu_bak=output_mu
	MA_file_bak=MA_file
	thrCorr_extrap_bak(1:2)=thrCorr_extrap(1:2)
	thrAngle_extrap_bak(1:2)=thrAngle_extrap(1:2)
	fitRef_extrap_bak=fitRef_extrap
end if
CS_ref_spline_bak=CS_ref_spline
splineCS_wt_fitted_bak=splineCS_wt_fitted
splineInt_min_fitted_bak=splineInt_min_fitted
splineExt_fitted_bak=splineExt_fitted
splineRef_fitted_bak(0:3)=splineRef_fitted(0:3)
splineUnc_wt_fitted_bak=splineUnc_wt_fitted

do iPass=1,2
	if (iPass==1) then
		startStage=lastStage2
		if (firstStage<3.or.S_data<3) then
			endStage=firstStage+1
		else
			endStage=3
		end if
		stageIncr=-1
	else
		startStage=firstStage2
		endStage=lastStage2
		stageIncr=1
	end if
	do curStage=startStage,endStage,stageIncr
		if (curStage==1) then
			if (S_data>1.and.(Kmax_bak(1,1)<Kmax_plus(1).or.Kmax_bak(2,1)<Kmax_plus(2).or.lmax_MP_tmp<Kmax_plus(1)+Kmax_plus(2))) then
				i_data_max1=i_data_max
			else
				i_data_max1=1
			end if
			if (i_data_min<=i_data_max1) then
				print '(A)', 'STAGE 1:'
			else ! possible only when S_data = 2
				print '(A)', 'Warning: stage 1 will be skipped, because the alternative set of S integrals is entirely contained inside the original dataset.'
			end if
			print *
			do i_data=i_data_min,i_data_max1
				Kmin(1:2)=Kmin_bak(1:2,i_data)
				Kmax(1:2)=Kmax_bak(1:2,i_data)
				k12ratio=k12ratio_bak(i_data)
				lmax=lmax_bak(i_data)
				lmax_MP=lmax_MP_bak(i_data)
				lmax_MP_ratio=lmax_MP_ratio_bak(i_data)
				lmin=lmin_bak(i_data)
				l_interp1=l_interp1_bak(i_data)
				isAbs0_K(1:2)=isAbs0_K_bak(1:2,i_data)
				k2_breakpoint(1:sz)=k2_breakpoint_bak(1:sz,i_data)
				k2_step_first=k2_step_first_bak(i_data)
				k2_step_last=k2_step_last_bak(i_data)
				R_atom_delta=R_atom_delta_bak(i_data)
				R_atom=R_atom_bak(i_data)
				pr_transition2=pr_transition2_bak(i_data)
				pr_Bessel=pr_Bessel_bak(i_data)
				r_spline=r_spline_bak(i_data)
				suffix0=suffix0_bak(i_data)
				tol_test_a=tol_test_a_bak
				if (i_data==2) then
					call SaveCurTime()
					if (S_data==3) then
						print '(A)', 'Calculating additional S integrals:'
					else
						print '(A)', 'Calculating additional S integrals only:'
					end if
					print '(''     Kmin1'''' =         '',i5)', Kmin(1)
					print '(''     Kmax1'''' =         '',i5)', Kmax(1)
					print '(''     Kmax2'''' =         '',i5)', Kmax(2)
					print '(''     k12ratio'''' =      '',i5)', k12ratio
					print '(''     lmax''''  =         '',i5)', lmax
					print '(''     l_interp1'''' =     '',i5)', l_interp1
					print '(''     k2_breakpoint1'''' ='',i5)', k2_breakpoint(1)
					print *
					call AdjustStartTime()
				end if
				if (S_data==3) then
					tm_n=-1d0
					tm_a=-1d0
				end if
				call mpsetprec(5000)
				call S_integrals(sz,Z,T,photon_energy,IV,Z_V,ion_V,rmin,rmax,nr,nterms_max,nterms_max_J,nmult_ratio,nterms3_max,pr_transition,iExact,step,pr_incr,r_incr_max,nPoints,method,&
					i_data,pr_Bessel,Kmin,Kmax,isAbs0_K,k2_breakpoint,k2_step_first,k2_step_last,lmin,lmax,lmax_MP,lmax_MP_ratio,l_interp1,l_step_incr,l_step_max,l_k2_thr,tol_A,tol_delta,&
					pr_transition2,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max,j_QP,j_file,Q_last,ndp,tol_test_a,iTestRun,iSkip,prefix,suffix,Ep00,r_fileName,prefix0,suffix0,dirV,dirV_aux,fn_V,r_spline,file_r_spline,file_Taylor,start_suffix,&
					Jtest_interval,Jtest_period,update_n,prefix_suffix_n,split_n,split_a,splitInfo,piece_n,piece_a,del_S_n,Ep00_specified,prefix0_specified,suffix0_specified,tm_n,tm_a,totalTime,S_file_version,program_version,program_timestamp)
				if ((split_n/=0.or.split_a/=0).and.i_data==i_data_max1) stop
			end do
			call mpsetprec(300)
			if (Ep/=0d0.and.(ndp==0.or.iTestRun==-2).and.i_data==i_data_max1) then
				if (lastStage==1) stop
				print '(A)', 'Error: cross sections will not be calculated, because the calculation of the total S integrals (from 0 to infinity) has not been requested.'
				print *
				stop
			end if
		else if (curStage==2) then
			if (iPass==2) then
				call SaveCurTime()
				print '(A)', 'STAGE 2:'
				print *
				call AdjustStartTime()
			end if
			if (S_data>1) then
				theta_min=theta_min_bak
				theta_max(1:2)=theta_max_bak(1:2)
				np(1:2)=np_bak(1:2)
				DCS_int_firstCall=.true.
			end if
			do i_data=i_data_min,i_data_max
				if (skip(i_data)) cycle
				Kmin(1:2)=Kmin_bak(1:2,i_data)
				if (i_data==2) Kmin(1)=1
				Kmax(1:2)=Kmax_bak(1:2,i_data)
				k12ratio=k12ratio_bak(i_data)
				lmax=lmax_bak(i_data)
				lmin=lmin_bak(i_data)
				lmax_decr=lmax_decr_bak(i_data)
				l_interp1=l_interp1_bak(i_data)
				isAbs0_K(1:2)=isAbs0_K_bak(1:2,i_data)
				k2_breakpoint(1:sz)=k2_breakpoint_bak(1:sz,i_data)
				k2_step_first=k2_step_first_bak(i_data)
				k2_step_last=k2_step_last_bak(i_data)
				if (i_data==1) then
					lmax2=lmax2_bak
					suffix2_CS_p=suffix2_CS
					suffix2_DCS_p=suffix2_DCS
				else
					lmax2=lmax
					suffix2_CS_p='+'//suffix2_CS
					suffix2_DCS_p='+'//suffix2_DCS
					if (iPass==2) then
						call SaveCurTime()
						if (S_data==3.and.(.not.skip(1))) then
							print *
							print '(A)', 'Processing the alternative set of S integrals:'
						else
							print '(A)', 'Processing the alternative set of S integrals only:'
						end if
						print '(''     Kmin1'''' =         '',i5)', Kmin(1)
						print '(''     Kmax1'''' =         '',i5)', Kmax(1)
						print '(''     Kmax2'''' =         '',i5)', Kmax(2)
						print '(''     k12ratio'''' =      '',i5)', k12ratio
						print '(''     lmax''''  =         '',i5)', lmax
						print '(''     l_interp1'''' =     '',i5)', l_interp1
						print '(''     k2_breakpoint1'''' ='',i5)', k2_breakpoint(1)
						print *
						call AdjustStartTime()
					end if
				end if
				if (S_data==3) then
					tm_n=-1d0
					tm_a=-1d0
				end if
				iCalculate=iCalculate_bak
				call Bremsstrahlung(sz,sz1,sz2,Z,T,photon_energy,Z_V,Kmin,Kmax,isAbs0_K,k2_breakpoint,k2_step_first,k2_step_last,lmin,lmax,lmax2,k12ratio,k2_excl_last,lmax_decr,l_interp1,l_step_incr,l_step_max,l_k2_thr,&
					theta_min,theta_max,np,angles_specified,iCalculate,prefix,suffix,prefix2,use_current_folder2,suffix2_CS_p,suffix2_DCS_p,dir_3j,lock_3j,update_3j_start,update_3j_end,update_3j_format,only_3j,start_3j,end_3j,&
					checkTabPos,(del_S_int.and.firstStage==1.and.i_data==i_data_max),(del_S_int_plus.and.firstStage==1),iPass,skip(i_data),ncycles0,tm_n,tm_a,totalTime,S_file_version,program_version,program_timestamp,i_data-1)
			end do
		else
			if (trim(prefix)=='.') then
				prefix_fit_CS='.'
				prefix_fit_DCS='.'
			else if (firstStage<3) then
				prefix_fit_CS=prefix2
				prefix_fit_DCS=prefix2
			end if
			if (iPass==2) then
				if (firstStage<3.and.kmin_fit<1) kmin_fit=idnint(kmin_fit_ratio*ncycles0)
				call SaveCurTime()
				print '(A)', 'STAGE 3:'
				print *
				call AdjustStartTime()
			end if
			if (len_trim(fn_lmax3)==0.and.lmax3/=0.and.lmax_decr3/=0) then
				if (lmax3==-1) then
					Kmax12=Kmax(1)+Kmax(2)
					lmax3=lmax2
				end if
				if (lmax_decr3==1) lmax_decr3=lmax_decr
			end if
			del_CS_=del_CS
			if (firstStage==3) del_CS_=0
			if (iPass==1) then
				i_data_start=i_data_min
				i_data_end=i_data_max
				i_data_incr=1
			else
				i_data_start=i_data_max
				i_data_end=i_data_min
				i_data_incr=-1
			end if
			do i_data=i_data_start,i_data_end,i_data_incr
				prev_failure=(i_data==2).or.(.not.alt_CS_mode).or.relCorr_CS_mode_thr<=0d0.or.CS_ref_spline_bak==0d0.and.relSD_CS_mode_thr(1)<=0d0.or.CS_ref_spline_bak/=0d0.and.(relSD_CS_mode_thr(2)<=0d0.or.relDiff_CS_mode_thr<=0d0)
				call SetStartTime(2)
				4 continue
				if (i_data==1.and.prev_failure) then
					CS_ref_spline=CS_ref_spline_bak
					skip_CS=alt_CS_mode
				else
					CS_ref_spline=0d0
					if (i_data==1) then
						skip_CS=.false. ! fit CS(kmax)
					else
						skip_CS=.true. ! do not fit CS(kmax)
					end if
				end if
				if (i_data==1.and.((.not.prev_failure).or.alt_CS_mode.and.CS_ref_spline_bak>0d0).and.((.not.splineCS_wt_fitted_specified).or.splineCS_wt_fitted_init/=0)) then
					splineCS_wt_fitted=1
					if (splineInt_min_fitted_specified) then
						splineInt_min_fitted=splineInt_min_fitted_bak
					else
						splineInt_min_fitted=20
					end if
					if (splineExt_fitted_specified.or.(.not.skip_CS)) then
						splineExt_fitted=splineExt_fitted_bak
					else
						splineExt_fitted=-1
					end if
					if (splineRef_fitted0_specified.or.(.not.skip_CS)) then
						splineRef_fitted(0)=splineRef_fitted_bak(0)
					else
						splineRef_fitted(0)=0
					end if
					if (splineUnc_wt_fitted_specified.or.splineRes_wt_fitted==0.or.(.not.skip_CS)) then
						splineUnc_wt_fitted=splineUnc_wt_fitted_bak
					else
!						splineUnc_wt_fitted=0
						splineUnc_wt_fitted=splineUnc_wt_fitted_bak
					end if
				else
					if (i_data==1) then
						splineCS_wt_fitted=splineCS_wt_fitted_bak
					else
						splineCS_wt_fitted=splineCS_wt_fitted_init
					end if
					splineInt_min_fitted=splineInt_min_fitted_init
					splineExt_fitted=splineExt_fitted_init
					splineRef_fitted(0)=splineRef_fitted_bak(0)
					splineUnc_wt_fitted=splineUnc_wt_fitted_init
				end if
				failure=.false.
				DCS_int_firstCall=.true.
				Write_buffer_firstCall=.true.
				if (S_data==3) then
					fit_SF_DCS=fit_SF_DCS_bak
					splineRef_fitted(1:3)=splineRef_fitted_bak(1:3)
					thrCorr_extrap(1:2)=thrCorr_extrap_bak(1:2)
					thrAngle_extrap(1:2)=thrAngle_extrap_bak(1:2)
					fitRef_extrap=fitRef_extrap_bak
				end if
				if (i_data==1) then
					suffix2_CS_p=suffix2_CS
					suffix2_DCS_p=suffix2_DCS
					if (iPass==2.and.S_data==3) then
						theta_min=theta_min_bak
						theta_max(1:2)=theta_max_bak(1:2)
						np(1:2)=np_bak(1:2)
						angles_specified=angles_specified_bak
						thr_range_mu(1:2)=thr_range_mu_bak(1:2)
						splineRef(0:2)=splineRef_bak(0:2)
						fitRange_CS=fitRange_CS_bak
						fitRange_DCS=fitRange_DCS_bak
						fitMode=fitMode_bak
						fit_SF_DCS=fit_SF_DCS_bak
						Nfit_CS=Nfit_CS_bak
						Nfit_DCS=Nfit_DCS_bak
						tol_range_max=tol_range_max_bak
						tol_range_max2=tol_range_max2_bak
						spline_theta_min_fitted(1:2)=spline_theta_min_fitted_bak(1:2)
						n_spline_theta_min_fitted=n_spline_theta_min_fitted_bak
						spline_theta_max_fitted(1:2)=spline_theta_max_fitted_bak(1:2)
						n_spline_theta_max_fitted=n_spline_theta_max_fitted_bak
						spline_theta_min_fitted_specified=spline_theta_min_fitted_specified_bak
						spline_theta_max_fitted_specified=spline_theta_max_fitted_specified_bak
						spline_theta_max_thr=spline_theta_max_thr_bak
						default_spline_rangeMinMax=default_spline_rangeMinMax_bak
						spline_theta_rangeMin=spline_theta_rangeMin_bak
						spline_theta_rangeMax=spline_theta_rangeMax_bak
						avg_period_min_CS=avg_period_min_CS_bak
						avg_period_max_CS=avg_period_max_CS_bak
						avg_period_min_DCS=avg_period_min_DCS_bak
						avg_period_max_DCS=avg_period_max_DCS_bak
						shift_k_mode_CS=shift_k_mode_CS_bak
						shift_k_mode_DCS=shift_k_mode_DCS_bak
						shift_k_max_CS=shift_k_max_CS_bak
						shift_k_max_DCS=shift_k_max_DCS_bak
						Npasses_CS=Npasses_CS_bak
						Npasses_DCS=Npasses_DCS_bak
						simple_exp_DCS=simple_exp_DCS_bak
						d_exp_DCS(1:2)=d_exp_DCS_bak(1:2)
						simple_exp_thr_DCS(1:2)=simple_exp_thr_DCS_bak(1:2)
						polyn_thr_DCS(1:2)=polyn_thr_DCS_bak(1:2)
						d_polyn_DCS(1:2)=d_polyn_DCS_bak(1:2)
						maxDeg_DCS(1:2)=maxDeg_DCS_bak(1:2)
						maxRelErr=maxRelErr_bak
						maxRelErr2=maxRelErr2_bak
						splineFit_wt=splineFit_wt_bak
						wt_avg_DCS=wt_avg_DCS_bak
						fn_lmax3=fn_lmax3_bak
						spline_combine=spline_combine_bak
						kmax_fit=kmax_fit_bak
						kmax_spline=kmax_spline_bak
						extrap_files=extrap_files_bak
						output_interm0=output_interm0_bak
						output_mu=output_mu_bak
						MA_file=MA_file_bak
						call SaveCurTime()
						print *
						print '(A)', 'Processing the main partial-wave dataset:'
						print *
						call AdjustStartTime()
					end if
				else
					suffix2_CS_p='+'//suffix2_CS
					suffix2_DCS_p='+'//suffix2_DCS
					if (fitMode==0.or.iPass==2.and.np(1)+np(2)<102) then
						print '(A)', 'Error: the alternative partial-wave dataset cannot be processed, because fitMode = 0, or the number of values of the photon emission angle is too small (it must be greater than 101).'
						print *
						stop
					end if
					if (np(2)==0) then
						dt=(theta_max(1)-theta_min)/(np(1)-1)
					else
						dt=(theta_max(2)-theta_max(1))/np(2)
					end if
					theta_min=theta_min_plus
					theta_max(1)=dmax1(theta_max(1),theta_max(2))
					np(1)=idnint((theta_max(1)-theta_min)/dt)+1
					np(2)=0
					if (np(1)<101) then
						print '(A)', 'Error: the alternative partial-wave dataset cannot be processed, because the corresponding number of values of the photon emission angle is too small (it must be greater than 100).'
						print *
						stop
					end if
					angles_specified=.true.
					thr_range_mu(1:2)=181d0 ! no "mu-correction"
					splineRef(0:2)=0 ! no spline fitting of the angular dependence of the partial-wave DCS
					fitRange_CS=1
					fitRange_DCS=1
					fitMode=1
					fit_SF_DCS=2
					Nfit_CS=0
					Nfit_DCS=0
					tol_range_max=2d-3
					tol_range_max2=2d-3
					spline_theta_min_fitted(1:2)=theta_min
					spline_theta_min_fitted_specified=.true.
					if (T(1)>3d0+1d-12.and.T(2)/T(1)<=1d-4*(1d0+1d-9).and.(.not.extrap_offset_plus_specified)) then
						extrap_offset_plus=0d0
						extrap_offset_plus_specified=.true.
					end if
					spline_theta_max_fitted(1)=dmax1(theta_max(1)-extrap_offset_plus,0.5d0*(theta_min+theta_max(1)))
					spline_theta_max_fitted(2)=theta_max(1)
					n_spline_theta_max_fitted=n_extrap_plus
					spline_theta_max_fitted_specified=extrap_offset_plus_specified
					spline_theta_max_thr=dmax1(dabs(spline_theta_max_thr),theta_min)
					default_spline_rangeMinMax=.true.
					spline_theta_rangeMin=spline_theta_max_fitted(1)-spline_theta_min_fitted(2)
					spline_theta_rangeMax=spline_theta_max_fitted(2)-spline_theta_min_fitted(1)
					if (T(1)>3d0+1d-12.and.T(2)/T(1)<=2d-3+1d-12) then
						thrCorr_extrap(1:2)=0d0
					else if (S_data==3.or.(.not.thrCorr_extrap_specified).and.(.not.thrAngle_extrap_specified)) then
!						thrCorr_extrap(1:2)=1d-1
						thrCorr_extrap(1:2)=2d-1
						thrAngle_extrap(1:2)=160d0
					end if
					fitRef_extrap=0
					avg_period_min_CS=1
					avg_period_max_CS=1
					avg_period_min_DCS=1
					avg_period_max_DCS=1
					shift_k_mode_CS=1
					shift_k_mode_DCS=1
					shift_k_max_CS=1000
					shift_k_max_DCS=1000
					Npasses_CS=1
					Npasses_DCS=1
					simple_exp_DCS=3
					d_exp_DCS(1:2)=1d0
					simple_exp_thr_DCS(1:2)=1d100 ! perform only stretched-exponential fitting of DCS(kmax) with a fixed stretching exponent
					polyn_thr_DCS(1:2)=-1d0
					d_polyn_DCS(1:2)=-d_exp_DCS(1:2)
					maxDeg_DCS(1:2)=1
					maxRelErr2=0d0
					splineFit_wt=-2
					wt_avg_DCS=2
					spline_combine=2
					fn_lmax3='.'
					kmax_fit=-1
					kmax_spline=-1
					if (S_data==3) then
						extrap_files=0
						output_interm0=0
						output_mu=0
						MA_file=0
					end if
					call SaveCurTime()
					if (iPass==2) then
						if (S_data==3) then
							print '(A)', 'Processing the alternative partial-wave dataset:'
						else
							print '(A)', 'Processing the alternative partial-wave dataset only:'
						end if
						print *
						call AdjustStartTime()
					end if
				end if
				call Brems_fit(sz,Z,Z_V,ion,T,photon_energy,firstStage,thr_corr_plus,thr_corrRatio_plus,thr_diff_plus,thr_relSD_plus,theta_width_min_plus,theta_width_max_plus,Npasses_CS,Npasses_DCS,fit_SF_DCS,kmax_fit,kmin_fit,kmin_fit_ratio,theta_min,theta_max,np,angles_specified,&
					theta_min_bak,theta_max_bak,np_bak,theta,nTheta,tol,rtol,tol_range_max,tol_range_max2,tol_err_test,theorSD_CS,theorSD_DCS,err_corr_ratio,fitMode,alt_CS_mode,skip_CS,thrCorr_extrap,maxPosCorr_extrap,minRatio_extrap,start_extrap,minPoints_extrap,nFit_extrap,thrAngle_extrap,&
					degree_extrap_min,degree_extrap_max,fitRef_extrap,maxChange_extrap,maxDiff_mu_extrap,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr,mode_mu,thrCorr_mu,maxCorr_mu,minWidth_mu,minPoints_mu,maxCorr_mu2,minWidth_mu2,maxDev_mu,kmax_ratio_mu,tol_range_ratio_mu,&
					start_angle_mu,end_angle_mu,thr_range_mu,tol_mu,fitStart_mu,fitEndOffset_mu_min,fitEndOffset_mu_max,fitEndOffset_mu0_min,fitEndOffset_mu0_max,n_fitEndOffset_mu,fitStartOffset_mu,fitEnd_mu,MA_period_theta_mu,theta_mu,polyn_thr_mu,maxDeg_mu,minDeg_mu,&
					OF_type_mu,DCS_fit_mu,fitRef_mu,fitLog_mu,tol_corr_mu,fitDegree_mu_min,fitDegree_mu_max,polyn_mode_mu,compRef_mu,output_mu,mu,mu_ref_max,verbosity_mu,spline_theta_min_fitted_specified,spline_theta_max_fitted_specified,splineInt_min_fitted_specified,splineExt_fitted_specified,&
					simple_fit_CS,simple_fit_DCS,simple_exp_CS,simple_exp_DCS,simple_exp_thr_CS,simple_exp_thr_DCS,d_exp_CS,d_exp_DCS,d_polyn_CS,d_polyn_DCS,d_init_CS,d_init_DCS,polyn_thr_CS,polyn_thr_DCS,maxDeg_CS,maxDeg_DCS,minDeg_CS,minDeg_DCS,polyn_relErr_tol,&
					vary_h_CS,vary_h_DCS,vary_h_max,fit_test,Nfit_CS,Nfit_DCS,fitRange_CS,fitRange_DCS,fitRange2_CS,fitRange2_DCS,tol_corr_CS,tol_corr_DCS,tol_Nfit,output_interm0,output_interm1,avg_period_min_CS,avg_period_max_CS,avg_period_min_DCS,avg_period_max_DCS,avg_period_max_ratio,&
					shift_k_mode_CS,shift_k_mode_DCS,shift_k_max_CS,shift_k_max_DCS,shift_k_max2_CS,shift_k_max2_DCS,shift_k_max_ratio,range_ratio_max,fitRegionRatio_CS,fitRegionRatio_DCS,&
					maxMovingAvgErrRatio_CS,maxMovingAvgErrRatio_DCS,shiftSelection_CS,shiftSelection_DCS,maxShiftErrRatio_CS,maxShiftErrRatio_DCS,fitFunc_CS,fitFunc_DCS,fitFunc2_CS,fitFunc2_DCS,maxRelErr,maxRelErr2,&
					splineFit_wt,kmax_spline,spline_theta_min,n_spline_theta_min,spline_theta_max,n_spline_theta_max,splineExt,relRange_thr,maxRelDev_spl,maxRelDev_spl_ratio,splineIntRatio1_thr,splineIntRatio_min,splineIntRatio_max,n_splineIntRatio,&
					splineLastIntRatio_thr,splineInt_min,splineInt_max,nSplineKnots_max,splineRef,splineArg,splineLog,splineUnc_wt,splineRes_wt,splineCS_wt,geomAvg,mainDevType,devCapType,minDeg_cos,maxDeg_cos,tol_spline,max_min_ratio_thr,spline_combine,splineSF_wt,&
					spline_theta_min_fitted,n_spline_theta_min_fitted,spline_theta_max_fitted,n_spline_theta_max_fitted,splineExt_fitted,spline_theta_max_thr,&
					relCorr_thr,splineIntRatio1_thr_fitted,splineIntRatio_min_fitted,splineIntRatio_max_fitted,n_splineIntRatio_fitted,splineLastIntRatio_thr_fitted,splineInt_min_fitted,splineInt_max_fitted,nSplineKnots_max_fitted,splineRef_fitted,splineArg_fitted,splineLog_fitted,&
					splineDiff_wt,splineUnc_wt_fitted,splineRes_wt_fitted,splineCS_wt_fitted,splineCS_wt_fitted_specified,CS_ref_spline,CS_ref_spline_bak,geomAvg_fitted,mainDevType_fitted,devCapType_fitted,minDeg_cos_fitted,maxDeg_cos_fitted,tol_spline_fitted,&
					spline_maxRelErr,spline_tolRelSD,default_spline_rangeMinMax,spline_theta_rangeMin,spline_theta_rangeMax,relCorrRangeMax,n_relCorrRangeMax,tol_0wt,smallAngleFraction,iFit,nErrMax,&
					thr_ratio_h_CS,thr_ratio_h_DCS,thr_ratio_h2_CS,thr_ratio_h2_DCS,d_h_thr,wt_avg_CS,wt_avg_DCS,nAvg_CS,nAvg_DCS,fractAvg_CS,fractAvg_DCS,SDratio_CS,SDratio_DCS,wt_Nfit_CS,wt_Nfit_DCS,&
					prefix_fit_CS,prefix_fit_DCS,prefix,suffix,suffix2_CS_p,suffix2_DCS_p,prefix3,use_current_folder3,suffix3,suffix3a,verbosity,lmax3,lmax_decr3,Kmax12,fn_lmax3,folder_CS,checkTabPos,&
					T1_thr0,T2_thr0,Ep_thr0,Z_a_thr0,Z_a_b_thr0,T1_thr_fitted,T2_thr_fitted,Ep_thr_fitted,Z_a_thr_fitted,Z_a_b_thr_fitted,&
					prefix_ref_fn,prefix_ref_pn,suffix_ref,auto_naming_ref,name_ref_DCS,name_ref_SF,prefix2_ref,col_ref,del_CS_,additionalFiles_fit,iPass,skip(i_data),totalTime,n_tol_test,tol_test,MA_file,suffix_MA,extrap_files,suffix_spline,suffix_extrap,&
					appr_ref,IV_ref,V_parms,quad,factor,expn,factor_lo,expn_lo,nd_DCS,nd_DCS_specified,nd_F,nd_HG,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,Elwert,relErr_tol,relErr_tol_ref,relErr_tol_spl,tol_change_HG,nTries_max_HG,err_test_int_HG,dirV_aux,file_parms,file_parms_lo,&
					program_version,program_timestamp,i_data,i_data==i_data_end,relCorr_CS_mode_thr,relSD_CS_mode_thr,relDiff_CS_mode_thr,relCorr_spl_theta_CS_mode_thr,retry_CS_mode,prev_failure,failure)
				if (failure) then
					prev_failure=.true.
					mu=0d0
					avg_period_min_CS=avg_period_min_CS_bak
					avg_period_max_CS=avg_period_max_CS_bak
					avg_period_min_DCS=avg_period_min_DCS_bak
					avg_period_max_DCS=avg_period_max_DCS_bak
					goto 4
				end if
				if (iPass==1.and.S_data==3) then
					if (skip(1)) then
						skip(2)=.true.
					else  ! In this case, the alternative set of results must be recalculated even if the corresponding output files already exist.
						iFit=1
					end if
					exit
				end if
			end do
			if (iPass==1) then
				if (lmax3_bak==-1) lmax3=-1
				if (lmax_decr3_bak==1) lmax_decr3=1
			end if
		end if
		if (iPass==1.and.(S_data==1.and.skip(1).or.S_data==2.and.skip(2).or.skip(1).and.skip(2))) then
			firstStage2=curStage+1
			exit
		end if
	end do
end do
stop
end

subroutine W(message)
implicit none
character*(*) message
logical warning
common/warn/ warning
print '(A)', trim(message)
warning=.true.
return
end
