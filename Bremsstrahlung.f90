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
subroutine Bremsstrahlung(sz,sz1,sz2,Z,T,Ep0,Z_V,Kmin,Kmax,isAbs0_K,k2_breakpoint,k2_step_first,k2_step_last,lmin,lmax,lmax2,k12ratio,k2_excl_last,lmax_decr,l_interp1,l_step_incr,l_step_max,l_k2_thr,&
	theta_min_deg,theta_max_deg,np0,angles_specified,iCalculate,prefix,suffix,prefix2,use_current_folder2,suffix2_CS,suffix2_DCS,dir_3j,lock_3j,update_3j_start,update_3j_end,update_3j_format,only_3j,start_3j,end_3j,&
	checkTabPos,del_S_int,del_S_int_plus,iPass,skip,ncycles,tm_n,tm_a,totalTime,S_file_version,program_version,program_timestamp,alt)
implicit none
integer sz,sz1,sz2

interface
double precision FUNCTION RAND(DUMMY)
implicit none
double precision DUMMY
end FUNCTION RAND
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

character(256) fileName0, fileName_CS0, fileName_DCS0, prefix, suffix, suffix_plus, prefix2, prefix2_, suffix2_CS, suffix2_DCS, dir_3j, fn_suffix(0:2), fileName, dir, lock_fn, write_lock_fn
character(256) fileName_CS(0:2), fileName_DCS(0:2), fileName_ShapeFn
character(256) fileName_CS_tmp(0:2), fileName_DCS_tmp(0:2), buffer, FileNameRoot, fn
character(30) header(sz)
character(1) tab
logical :: isAbs_K(2),A1,A2,suffixModified=.false.,skip,checkTabPos
double precision Z,T(2),E(2),Ep0,Ep,p1,delta(2,-sz:sz),delta_test(2,-sz:sz),delta_range(2,-sz:sz),A0(2,-sz:sz),A0_test(2,-sz:sz),A0_range(2,-sz:sz),r0_original,r0,Q(2),Zi
double precision theta_min_deg,theta_max_deg(2)
double precision theta_min,theta_max(2),totalTime
double precision pi05,lambda0,alpha,emc2,pi,Compton
double precision m,C,d_theta(2),elapsed,elapsed_CPU,timeOfCall
double precision diff,cs_maxDiff,dcs_maxDiff,cs_max,tm_n_file,tm_a_file,tm_n,tm_a,tm_t
integer Kmin(2),Kmax(2),Kmax_0(2),lmin,lmax,lmax2,k12ratio,k2_excl_last,lmax_decr,lmax_test,lmin_1,lmax_1,lmin_2,lmax_2,nS1,nS2,nIntegrals,nIntegrals_nonInterp,kmax_tot,kmin1,kmin1_0,kmin2,kmin2_0,nFactors,unlink,&
	ier,size,iZ,Z_V,isAbs0_K(2),i,i_out,i_out_prev,j,j2,k,n,n_prev,n_out,n_out_prev,l,ipoint_file(0:1801),np0(2),np(2),npoints,ncycles,ncycles_Rfact,ncycles_DCS(0:1801,0:2),ncycles_DCS_max(0:2),nsubcycles,nsubcycles2,kmax_3j,kmax_3j_2
integer k1_start,k1_end,k1_step,k2_start,k2_end,k2_step,kmax1_file,kmax2_file,lmax_file,nFiles,nIntegrals_missing
integer k1,k1_sign,k2,n_k2_ma_used,i_k2,i_k2_ma,i_k2_ma_all(-sz:sz),n_l_ma,i_l,i_l_ma,i_l_ma_all(0:sz),&
	l1,ma,ma_max,m_plus1,m_minus1,m_plus2,m_minus2,ftell,na,la,iPass,use_current_folder2
integer, allocatable :: iS1_lmin(:,:), iS2_lmin(:,:), iS1_lmax(:,:), iS2_lmax(:,:), pos1(:,:), pos2(:,:)
integer l_interp1,l_step_incr,l_step_max,l_k2_thr,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear
integer l_step_incr_out,l_step_max_out,l_k2_thr_out
double precision cosine(-sz:sz),sine(-sz:sz),fact,DCS_integral(0:2),dcs_cur(1801)
double precision, allocatable :: sum_plus1_c(:,:),sum_plus1_s(:,:),sum_plus2_c(:,:),sum_plus2_s(:,:),sum_minus1_c(:,:),sum_minus1_s(:,:),sum_minus2_c(:,:),sum_minus2_s(:,:)
integer index_min_max(2,2,3) ! first index - S1 or S2, second index - min or max, third index - k1, k2 or l
double precision S_min_max(2,2) ! the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
double precision error_min_max(2,2) ! errors of the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
integer(2) ver
double precision, allocatable :: dcs(:,:,:),dcs_thr(:,:),dcs_file(:),dcs_diff(:,:,:),f(:)
double precision, allocatable :: S1(:),S2(:),S1_test(:),S2_test(:),S1_mod(:),S2_mod(:)
integer(1), allocatable :: defined1(:),defined2(:)
double precision, allocatable :: Y(:,:),CY_plus(:,:),CY_minus(:,:),R_plus(:,:,:),R_minus(:,:,:)
integer(2), allocatable :: la1(:), la2(:), nla1(:,:), nla2(:,:)
integer nS12(2)
data emc2/0.5109989461d0/pi/3.1415926535897932384626433832795d0/Compton/386.1592679588d0/
logical del_S_int,del_S_int_plus,angles_specified,exists,exists_tmp,testRun,asymp,numericalIntegralsOnly,errorsAvailable
double precision theta(1801),theta_deg(1801),theta_tmp,err_Z,err_E,err_Ep,err_R,err_ion,err_Rn,R_atom_prev,R_atom_delta_prev,randNum,ftemp,kmax_init
integer iCalculate,alt,lock_3j,update_3j_start,update_3j_end,update_3j_format,update_3j_start_,update_3j_end_,update_3j_format_,only_3j,only_3j_,start_3j,end_3j,itemp,NCALL,err_IV,err_nucl,ISEED1,ISEED2
integer test,sz0
parameter(sz0=5000)
integer(8) pos_correction_3j(0:sz0),n_coefs_3j
logical available_3j(0:sz0),vert
DOUBLE PRECISION FL(4*sz+2),P
COMMON/RSEED/ISEED1,ISEED2
COMMON/NCL/ NCALL
COMMON/N3j/ n_coefs_3j,kmax_3j,available_3j,pos_correction_3j,dir,kmax_3j_2,update_3j_start_,update_3j_end_,update_3j_format_,only_3j_

integer n_reg,npoints_NC,n_smallAngleFractEndpoint,pos,pos0
parameter(npoints_NC=11)
double precision DCS_int,factor_NC,coef_NC0(npoints_NC),coef_NC(npoints_NC,2),d_theta_NC(2),smallAngleFraction_final
! Coefficients of the tenth-order (eleven-point) Newton-Cotes formula:
data coef_NC0/16067d0,106300d0,-48525d0,272400d0,-260550d0,427368d0,-260550d0,272400d0,-48525d0,106300d0,16067d0/

integer :: IV_file=0,nterms_max_file=0,nterms_max_J_file=0,Jtest_interval_file=0,Jtest_period_file=0,nterms3_max_file=0,iExact_file=0,ndp_file=0,n_digits_file=0,nPoints_file=0,method_file=0,j_QP_file=0,iTestRun_file=0
double precision Z_file,T_file(2),Ep_file,ion_file,nmult_ratio_file,pr_transition_file,step_file,pr_incr_file,r_incr_max_file,pr_Bessel_file,&
	tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom,R_atom_delta,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,Q_last_file,tol_test_a_file,&
	factor(200),expn(200),rmin,rmax,mass,Rn,lred_Rn_thr,Rn_max,Rc
data Z_file,T_file(1:2),Ep_file,ion_file,nmult_ratio_file,pr_transition_file,step_file,pr_incr_file,r_incr_max_file,pr_Bessel_file,&
	tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom,R_atom_delta,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,Q_last_file,tol_test_a_file,&
	factor,expn,rmin,rmax,mass,Rn,lred_Rn_thr,Rn_max,Rc/22*0d0,200*0d0,200*0d0,7*0d0/
integer :: Kmin_file(2),Kmax_file(2),nbp_file,nexp,k2_breakpoint_file(sz),lmin_1_file=0,lmax_1_file=0,lmin_2_file=0,lmax_2_file=0,&
	l_interp1_file=0,l_step_incr_file=0,l_step_max_file=0,l_k2_thr_file=0,V_parms=0,appr=0,n_r_bp=0,V_scr_0=0,nuclear_model=0,Rn_grid=0
logical isAbs_K_file(2)
integer(2) :: S_file_version,version_file
integer :: program_version,program_version_n=0,program_version_a=0
integer(8) :: program_timestamp,program_timestamp_n=0,program_timestamp_a=0,S_int_timestamp=0,CS_timestamp=0

integer nbp,ibp,ibp2,k2_test,k2_test_prev,k2_breakpoint(sz),k2_step_first,k2_step_last
double precision maxRelErr_a,k2_step1,k2_step_incr,k2_breakpoint_cur,log_DCS_term,ratio_terms,log_DCS_term_prev,ratio_terms_prev,log_DCS_term0
logical k2_used(-sz:sz)

double precision, allocatable :: DCS_terms(:,:,:),DCS_term_last(:,:,:),DCS_term_last1(:,:),DCS_term_last2(:,:,:)
double precision x(sz),yy(sz),y2(sz),yp1
double precision x_tmp(sz),yy_tmp(sz),y2_tmp(sz),add
integer k2_abs,k2_abs_max,k2_max,n_tmp,k2_excl_last_tmp,ibp_excl(sz),nexcl,iex

integer :: nWriteAttempts_max=20

character(25000) line

if (sz0<sz) then
	print *, 'Coding error in BREMSSTRAHLUNG: Parameter sz0 is less than the value of formal parameter sz.'
	print *
	stop
end if

call SetStartTime(1)

! "dir_3j" is the name of the folder where the files containing the Wigner 3j coefficients are located.

! "lock_3j" is a "switch" (0 or 1) indicating if access to the 3j folder must be blocked until all R factors are
! calculated (i.e., until all needed Wigner 3j coefficients are loaded or calculated). If lock_3j = 1, then a
! temporary read-only file will be opened in the 3j folder during the calculation of the R factors. If another
! instance of the program (with lock_3j set to 1) attempts to access the same folder, it will first check for
! existence of the mentioned file, and then attempt to delete it if it exists. If the delete attempt is not successful,
! then the program will wait until the mentioned file is closed by the instance that created it.
if (lock_3j<0.or.lock_3j>1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: "lock_3j" must be 0 or 1.'
	print *
	stop
end if

! Parameters "update_3j_start" and "update_3j_end" are used to define the range of values of max(l1,l2) where the
! existing Wigner 3j coefficient data must be recalculated and the corresponding data files must be replaced by new
! files (they are smaller approximately by half than the old files due to absence of the redundant Wigner 3j coefficients,
! which are not needed for the calculation of the bremsstrahlung cross sections). The remaining 3j coefficients will
! not be recalculated, whereas the corresponding existing data files may be modified or not, depending on parameter
! "update_3j_format".
if (update_3j_format<0.or.update_3j_format>1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: "update_3j_format" must be 0 or 1.'
	print *
	stop
end if
update_3j_start_=update_3j_start
update_3j_end_=update_3j_end
update_3j_format_=update_3j_format

! Parameter "only_3j" is used to turn on calculation of the Wigner 3j coefficients only. In this mode, the program
! creates the 3j data files corresponding to the range of max(l1,l2) defined by parameters "start_3j" and "end_3j",
! and then exits immediately. The only parameters used in this mode are those that are relevant to calculation of
! the Wigner 3j coefficients (those are the parameters whose names contain characters "3j").
if (only_3j<0.or.only_3j>1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: "only_3j" must be 0 or 1.'
	print *
	stop
end if
only_3j_=only_3j

kmax_3j=80
kmax_3j_2=sz

if (only_3j==1) then
	print '(A)', 'The option "only_3j=1" is used. Only the data files with the Wigner 3j coefficients will be created or updated to the latest format.'
	print '(A)', '[All parameters that are not needed for the calculation of the Wigner 3j coefficients will be ignored.]'
	print *
	if (start_3j>end_3j) then
		print '(A)', 'Error in BREMSSTRAHLUNG: "start_3j" cannot be greater than "end_3j".'
		print *
		stop
	end if
	if (start_3j<=kmax_3j) then
		print '(''Error in BREMSSTRAHLUNG: "start_3j" must be greater than '',I3,''.'')', kmax_3j
		print *
		stop
	end if
	if (end_3j>kmax_3j_2) then
		print '(''Error in BREMSSTRAHLUNG: "end_3j" cannot be greater than '',I4,''.'')', kmax_3j_2
		print *
		stop
	end if
end if

NCALL=0
n_coefs_3j=0
available_3j=.false.

call getarg(0,fileName) ! read the executable path specified on the command line
dir=''
pos=index(fileName,'\',.true.)
if (pos==0.and.index(dir_3j,'\')==0) then
	pos=index(fileName,'/',.true.)
	if (pos>0) then ! Linux
		dir=fileName
		dir(pos+1:len_trim(fileName))=' '
	end if
else ! Windows
	dir=fileName
	pos=max(pos,index(fileName,'/',.true.))
	dir(pos+1:len_trim(fileName))=' '
	do i=1,pos ! replace all forward slashes by backslashes, because otherwise the 'mkdir' command will fail
		if (dir(i:i)=='/') dir(i:i)='\'
	end do
	do i=1,len_trim(dir_3j) ! replace all forward slashes by backslashes, because otherwise the 'mkdir' command will fail
		if (dir_3j(i:i)=='/') dir_3j(i:i)='\'
	end do
end if
if (dir_3j(1:1)/='/'.and.dir_3j(1:1)/='\'.and.index(dir_3j,':')==0) then ! the 3j-directory path is relative
	dir=trim(dir)//trim(dir_3j)
else ! the 3j-directory path is absolute (complete)
	dir=dir_3j
end if

if (only_3j/=0) then ! only the data files with the Wigner 3j coefficients will be created (or updated to the latest format)
	if (lock_3j/=0) then
		lock_fn=trim(dir)//'/read'
		inquire(file=lock_fn,EXIST=exists)
		if (exists) ier=unlink(lock_fn)
		if (exists.and.ier/=0) then
			call SaveCurTime()
			print '('' Waiting for access to folder "'',A,''"...'')', trim(dir)
			do while (exists.and.ier/=0)
				call sleep(2)
				inquire(file=lock_fn,EXIST=exists)
				if (exists) ier=unlink(lock_fn)
			end do
			open(98,file=lock_fn,status='NEW',iostat=ier)
			print *
			call AdjustStartTime()
		else
			open(98,file=lock_fn,status='NEW',iostat=ier)
		end if
	end if
	call SetStartTime(2)
	do i=start_3j,end_3j
		ftemp=P(1,0d0,i,0,0,FL,sz,sz1,sz2)
	end do
	stop
end if

factor_NC=5d0/299376d0

fn_suffix(0)=''
fn_suffix(1)='_test'
fn_suffix(2)='_test2'

Kmin_file=0
Kmax_file=0
isAbs_K_file=.false.
skip=.false.

pi05=0.5d0*pi

buffer=' in BREMSSTRAHLUNG'
call Check_Z_E_theta(Z,Z_V,T,Ep0,theta_min_deg,theta_max_deg,np0,theta_min,theta_max,np,d_theta,theta,theta_deg,npoints,buffer)

if (isAbs0_K(1) < 0 .or. isAbs0_K(2) > 1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: isAbs_K(1) must be equal to 0 or 1.'
	print *
	stop
end if
isAbs_K(1)=(isAbs0_K(1)/=0)

if (isAbs0_K(2) < 0 .or. isAbs0_K(2) > 1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: isAbs_K(2) must be equal to 0 or 1.'
	print *
	stop
end if
isAbs_K(2)=(isAbs0_K(2)/=0)

if (lmin<0.or.Kmin(1)<-sz.or.Kmax(1)>sz.or.Kmin(2)<-sz.or.Kmax(2)>sz) then
	print '(A)', 'Error in BREMSSTRAHLUNG: at least one of the three subscripts is out of range.'
	print *
	stop
end if
if (lmin>lmax.or.Kmin(1)>Kmax(1).or.Kmin(2)>Kmax(2)) then
	print '(A)', 'Error in BREMSSTRAHLUNG: the specified minimum value of at least one subscript is greater than the maximum value.'
	print *
	stop
end if

! lmax2 is the upper limit of summation with respect to l when calculating the R factors. If interpolation
! with respect to l is not applied, then setting lmax2 to a value less than lmax is equivalent to decreasing lmax
! to lmax2. If interpolation with respect to l applied, then there is no longer such equivalence, because
! parameter "lmax" defines not only the limits of l, but also the knots of the cubic spline interpolation.
! Hence, if lmax is decreased to lmax2 without recalculating the S integrals, then the program will use the values
! of the mentioned knots that are different from those in the S integral data file (created using a larger value
! of lmax), causing an abnormal termination.

! lmax_decr must be equal a non-positive increment of lmax that must be applied for testing the sensitivity of the
! cross sections to the value of lmax. The testing is performed only if the parameters Kmin and isAbs_K conform
! to the format required to calculate the dependence on k (i.e., isAbs_K[1,2]=.TRUE., Kmin[1,2]=1) and lmax_decr is
! non-positive.
if (lmax_decr<-lmax2) then
	print '(A)', 'Error in BREMSSTRAHLUNG: lmax_decr must be not less than -lmax2.'
	print *
	stop
end if

! l_interp1 is the starting point of the interpolation range of l. If the parity of l_interp1 is
! different from the parity of l needed for a particular pair of k1 and k2, then the starting point
! of the interpolation range corresponding to those k1 and k2 will be increased by 1.
! If l_interp1 = -1 or l_interp1 >= lmax, then the S integrals will not be interpolated with respect to l.
if (Ep0==0d0.and.l_interp1>-1.and.l_interp1<lmax) then
	print '(A)', 'Error in BREMSSTRAHLUNG: in the case of zero photon energy, parameter l_interp1 must be either -1 or not less than lmax.'
	print *
	stop
end if

! l_step_incr is the increment of the interval between the interpolation breakpoints of l inside the
! interpolation range.
if (l_step_incr<2.or.mod(l_step_incr,2)/=0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: l_step_incr must be a positive even integer.'
	print *
	stop
end if

! l_step_max is the maximum interval between the interpolation breakpoints of l inside the
! interpolation range.
if (l_step_max<4.or.mod(l_step_max,2)/=0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: l_step_max must be a positive even integer greater than 3.'
	print *
	stop
end if

! l_k2_thr is the threshold value of |k2| that must be exceeded in order to apply the interpolation with respect to l.
if (l_k2_thr<0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: l_k2_thr cannot be negative.'
	print *
	stop
end if

if (Kmin(1)==0.or.Kmax(1)==0.or.Kmin(2)==0.or.Kmax(2)==0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: Kmin and Kmax cannot be zero.'
	print *
	stop
end if
if (isAbs_K(1).and.Kmin(1)<0.or.isAbs_K(2).and.Kmin(2)<0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: when isAbs_K=.true., Kmin must be positive.'
	print *
	stop 
end if
nbp=-1
if (Kmin(1)==1.and.Kmin(2)==1.and.isAbs_K(1).and.isAbs_K(2).and.Kmax(2)>1) then
	if (k2_breakpoint(1)<1.or.k2_breakpoint(1)>=Kmax(2)) then
		nbp=0
		if (tm_n<0d0.and.tm_a<0d0.and.k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
			call SaveCurTime()
			print '(A)', 'Warning: values of k2 will not be skipped and interpolation with respect to k2 will not be performed.'
			print *
			call AdjustStartTime()
		end if
		k2_breakpoint(1)=0
		k2_step_first=0
		k2_step_last=0
	else if (k2_breakpoint(1)<=3) then
		print '(A)', 'Error in BREMSSTRAHLUNG: the first breakpoint of k2 must be greater than 3.'
		print *
		stop
	end if
	if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)<Kmax(2)) then
		if (k2_step_first>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the first increment of k2 is too large.'
			print *
			stop
		else if (k2_step_first<1) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the first increment of k2 must be greater than 1.'
			print *
			stop
		else if (k2_step_last>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the last increment of k2 is too large.'
			print *
			stop
		else if (k2_step_last<k2_step_first) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the last increment of k2 cannot be less than the first increment.'
			print *
			stop
		end if
	end if
else
	nbp=0
	if (tm_n<0d0.and.tm_a<0d0.and.k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
		call SaveCurTime()
		print '(A)', 'Warning: values of k2 will not be skipped and interpolation with respect to k2 will not be performed.'
		print *
		call AdjustStartTime()
	end if
	k2_breakpoint(1)=0
	k2_step_first=0
	k2_step_last=0
end if

if (k2_excl_last<0.or.k2_excl_last>1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: k2_excl_last must be equal to 0 or 1.'
	print *
	stop
end if

! "iCalculate" indicates whether the cross section files with the data for different k should be regenerated.
! If iCalculate=0 or -1, then the cross sections will be calculated only when the data files do not exist,
! or when the parameters Kmin and isAbs_K do not conform to the format required to calculate the dependence on k.
! If iCalculate=0, then the above applies to the shape functions, too. If iCalculate=-1, then the files with the
! shape functions will be regenerated regardless of whether the cross sections are calculated or loaded from the
! existing files.
if (iCalculate==-1.and.npoints==0) then
	print '(A)', 'Error in BREMSSTRAHLUNG: "iCalculate" cannot be equal to -1 when only the single differential cross section is required (np1=np2=0).'
	print *
	stop
end if
if (iCalculate<-1.or.iCalculate>1) then
	print '(A)', 'Error in BREMSSTRAHLUNG: "iCalculate" must be 0 or +/-1.'
	print *
	stop
end if

fileName0=' '
if (trim(prefix)=='.') then
	if (trim(suffix)=='') then
		prefix=''
	else
		! If "prefix" is '.', then parameter "suffix" must be the full name of the input file (without the extension ".dat")
		! If the specified file name includes the folder name, then the output prefixes "_CS_", "DCS_" and "ShapeFn_" will be added to the
		! folder name (the corresponding folders must exist), otherwise all output files will be placed in the current folder.
		fileName0=suffix
		if (len_trim(fileName0)==0) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the specified input file name is empty.'
			print *
			stop
		end if
	end if
end if

! "prefix2" is the prefix (possibly including the folder name) that is inserted at the beginning of the names of all output files.

! "use_current_folder2" is a "switch" controlling usage of prefix2 in the names of files that are modified by appending a line
! (such as file "CS.txt"). If use_current_folder2=1, then prefix2 will not be inserted in the names of those files,
! i.e., only the names of files that are overwritten in each run of BREMS (such as the "DCS_..." file) will be modified.
if (use_current_folder2<0.or.use_current_folder2>1) then
	print '(A)', 'Error in BREMS_FIT: use_current_folder2 must be equal to 0 or 1.'
	print *
	stop
end if
if (use_current_folder2==0) then
	prefix2_=prefix2
else
	prefix2_=''
end if

! "del_S_int" indicates whether the S integral data files must be deleted just before the normal return.
! "del_S_int+" indicates whether the alternative S integral data files (with '+' at the end of the filename) must be deleted just before the normal return.

alpha=1d0/137.0359991d0

! Convert the energies to relativistic units (m = c = h/(2*pi) = 1):
E(1)=1d0+T(1)/emc2
E(2)=1d0+T(2)/emc2
Ep=Ep0/emc2
p1=dsqrt((E(1)+1d0)*T(1)/emc2)

k2_used=.false.
if (nbp/=0) then
	do k2=1,k2_breakpoint(1)
		k2_used(k2)=.true.
		k2_used(-k2)=.true.
	end do
	if (k2_step_first==k2_step_last) then
		nbp=(Kmax(2)-k2_breakpoint(1))/k2_step_first+1
		do i=2,nbp
			k2_breakpoint(i)=k2_breakpoint(1)+(i-1)*k2_step_first
			k2_used(k2_breakpoint(i))=.true.
			k2_used(-k2_breakpoint(i))=.true.
		end do
		if (k2_breakpoint(nbp)<Kmax(2)) then
			nbp=nbp+1
			k2_breakpoint(nbp)=Kmax(2)
			k2_used(k2_breakpoint(nbp))=.true.
			k2_used(-k2_breakpoint(nbp))=.true.
		end if
	else
		nbp=idnint(2d0*(Kmax(2)-k2_breakpoint(1))/(k2_step_first+k2_step_last))+1
		k2_step_incr=dble(k2_step_last-k2_step_first)/(nbp-2)
		k2_breakpoint_cur=k2_breakpoint(1)+(nbp-1)*k2_step_first+0.5d0*(nbp-2)*(nbp-1)*k2_step_incr
		k2_step_incr=k2_step_incr*(Kmax(2)-k2_breakpoint(1))/(k2_breakpoint_cur-k2_breakpoint(1))
		k2_step1=k2_step_first
		k2_step1=k2_step1*(Kmax(2)-k2_breakpoint(1))/(k2_breakpoint_cur-k2_breakpoint(1))
		k2_breakpoint_cur=k2_breakpoint(1)
		do i=2,nbp
			k2_breakpoint_cur=k2_breakpoint_cur+k2_step1
			k2_breakpoint(i)=idnint(k2_breakpoint_cur)
			k2_used(k2_breakpoint(i))=.true.
			k2_used(-k2_breakpoint(i))=.true.
			k2_step1=k2_step1+k2_step_incr
		end do
		k2_step_first=k2_breakpoint(2)-k2_breakpoint(1)
		k2_step_last=Kmax(2)-k2_breakpoint(nbp-1)
	end if
else if (isAbs_K(2)) then
	do k2=Kmin(2),Kmax(2)
		k2_used(k2)=.true.
		k2_used(-k2)=.true.
	end do
else
	do k2=Kmin(2),Kmax(2)
		if (k2/=0) k2_used(k2)=.true.
	end do
end if
kmin2=Kmin(2)
if (isAbs_K(2)) kmin2=-Kmax(2)
n_k2_ma_used=0
do k2=kmin2,Kmax(2)
	if (.not.k2_used(k2)) cycle
	i_k2_ma_all(k2)=n_k2_ma_used ! the subscript corresponding to (k2,ma) is equal to i_k2_ma_all(k2) + ma, where 1 <= ma <= ma_max, and ma_max=|k2|
	n_k2_ma_used=n_k2_ma_used+iabs(k2)
end do

lambda0=(Compton**2*1d1)*(32d0*alpha/Z**2/dsqrt(E(1)*E(1)-1d0))*E(1)*E(2)*dsqrt(E(2)*E(2)-1d0)
if (Ep0/=0d0) lambda0=lambda0*Ep**2

tab=char(9)
iZ=idnint(Z)
if (isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.Kmax(1)>1.and.Kmax(2)>1) then
	if (iCalculate>0.and.iPass==1) return
	if (lmax_decr>0) then
		if (iPass>1) then
			call SaveCurTime()
			print '(A)', 'lmax_decr > 0. Testing for errors will not be performed.'
			print *
			call AdjustStartTime()
			lmax_decr=-lmax-1
		end if
		lmax_test=-1
		test=0
	else if (lmax_decr==0) then
		test=1
	else
		test=2
	end if
	nsubcycles=2
	if (len_trim(fileName0)==0) then
		fileName_CS0=FileNameRoot(iZ,T(1),Ep0)
		fileName0=trim(fileName_CS0)//trim(suffix)
	end if
	fileName_CS0=trim(prefix2)//'_CS_'//trim(fileName0)
	fileName_DCS0=trim(prefix2)//'DCS_'//trim(fileName0)
	do l=0,2
		fileName_CS(l)=trim(fileName_CS0)//trim(suffix2_CS)//trim(fn_suffix(l))//'.txt'
		fileName_CS_tmp(l)=trim(fileName_CS0)//trim(suffix2_CS)//'_tmp'//trim(fn_suffix(l))//'.txt'
		fileName_DCS(l)=trim(fileName_DCS0)//trim(suffix2_DCS)//trim(fn_suffix(l))//'.txt'
		fileName_DCS_tmp(l)=trim(fileName_DCS0)//trim(suffix2_DCS)//'_tmp'//trim(fn_suffix(l))//'.txt'
	end do
	fileName_ShapeFn=trim(prefix2)//'ShapeFn_'//trim(fileName0)//trim(suffix2_DCS)//'.txt'
	ier=0
	inquire(FILE=fileName_CS(0),EXIST=exists)
	if (.not.exists) then ! create a new file
		exists_tmp=.false.
		do n=1,20 ! Up to 20 open attempts
			open(15,file=fileName_CS(0),iostat=ier)
			if (ier==0.or.exists_tmp) exit
			call WriteErrorMessage(fileName_CS(0),n,20,.true.)
			inquire(FILE=fileName_CS(0),EXIST=exists_tmp)
		end do
		if (ier/=0) stop 'Failure to open a file.'
	end if
	if (iCalculate>0) then
		if (exists) then ! otherwise, an empty file has been already opened for writing
			ier=unlink(fileName_CS(0))
			if (ier==0) open(15,file=fileName_CS(0),iostat=ier)
		end if
		if (ier/=0) then
			print '(''File "'',A,''" could not be opened for writing.'')', trim(fileName_CS(0))
			print *
			call AdjustStartTime()
			skip=.true.
			return
		end if	
	else
		if (exists) then ! otherwise, an empty file has been already opened for writing
			open(15,file=fileName_CS(0),position='APPEND',iostat=ier)
			if (ier==0) then
				size=ftell(15)
				if (size==0) then
					close(15)
					if (unlink(fileName_CS(0))==0) then
						exists=.false.
						open(15,file=fileName_CS(0),iostat=ier)
					end if
				else if (npoints>0) then
					rewind(15)
					inquire(FILE=fileName_DCS(0),EXIST=exists)
					if (exists) then
						open(10,file=fileName_DCS(0),position='APPEND')
						size=ftell(10)
						close(10)
						if (size==0) exists=.false.
					end if
				end if
			end if
		end if
		if (ier/=0.or.exists.and.size==0) then ! the "_CS" file could not be opened, or its size is zero and it could not be deleted
			if (ier==0) close(15)
			call SaveCurTime()
			print '(''File "'',A,''" could not be opened.'')', trim(fileName_CS(0))
			print *
			call AdjustStartTime()
			skip=.true.
			return
		else if (.not.exists) then
			if (iPass==1) then
				close(15)
				return
			end if
			iCalculate=1
		else if (iCalculate==0) then
			close(15)
			call SaveCurTime()
			print '(A)', 'The cross section data files already exist and they will not be overwritten. Use option "iCalculate=1" or "overwrite=1" to overwrite an existing file with cross section data.'
			print *
			call AdjustStartTime()
			skip=.true.
			return
		end if
	end if
	call kl_change(k12ratio,Kmax,lmax,ncycles,sz,nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
	ncycles_Rfact=max(Kmax(1),Kmax(2))
else
	if (iPass==1) return
	iCalculate=1
	test=0
	lmax_decr=-lmax-1
	lmax_test=-1
	ncycles=1
	nsubcycles=1
	nsubcycles2=1
	ncycles_Rfact=1
end if

do i=1,min(ncycles,9)
	write(header(i),'(''kmax='',I1)') i
end do
do i=10,min(ncycles,99)
	write(header(i),'(''kmax='',I2)') i
end do
do i=100,min(ncycles,999)
	write(header(i),'(''kmax='',I3)') i
end do
do i=1000,ncycles
	write(header(i),'(''kmax='',I4)') i
end do

write_lock_fn='write_lock2'

DCS_integral=0d0

if (iCalculate>0) then
1 continue
	kmin1=Kmin(1)
	if (isAbs_K(1)) kmin1=-Kmax(1)
	kmin2=Kmin(2)
	if (isAbs_K(2)) kmin2=-Kmax(2)
	allocate(iS1_lmin(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(iS2_lmin(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(iS1_lmax(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(iS2_lmax(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(pos1(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(pos2(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(nla1(kmin1:Kmax(1),kmin2:Kmax(2)))
	allocate(nla2(kmin1:Kmax(1),kmin2:Kmax(2)))
	Kmax_0=Kmax
	kmin1_0=kmin1
	kmin2_0=kmin2
	call S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
			 iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nS1,nS2,nIntegrals,ier,.true.)
	if (ier/=0) then
		print *
		stop
	end if
	allocate(S1(nS1))
	allocate(S2(nS2))
	allocate(S1_test(nS1))
	allocate(S2_test(nS2))
	allocate(S1_mod(nS1))
	allocate(S2_mod(nS2))
	allocate(defined1(nS1))
	defined1=0
	allocate(defined2(nS2))
	defined2=0
	if (l_interp1>=lmax) l_interp1=-1
	if (l_interp1>-1) then
		nIntegrals_nonInterp=nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
										iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
	else
		nIntegrals_nonInterp=nIntegrals
	end if
	nIntegrals_missing=nIntegrals_nonInterp
	version_file=S_file_version
	R_atom_prev=-1d0
	R_atom_delta_prev=0d0 ! this ensures that differences of R_atom_delta_prev in different files will not be treated as an error
	call Read_S_int(program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,S_int_timestamp,Z,T,Ep0,0,0d0,0,0d0,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,delta,delta_test,delta_range,A0,A0_test,A0_range,&
		r0_original,r0,Q,S1,S2,defined1,defined2,nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_mod,S2_mod,prefix,suffix,alt,&
		0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,0,sz,&
		nFiles,kmax1_file,kmax2_file,lmax_file,tm_n_file,tm_a_file,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
		Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
		tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom,R_atom_delta,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
		version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nbp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
		l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
		V_parms,appr,nexp,factor,expn,n_r_bp,rmin,rmax,V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid)
	if ((.not.suffixModified).and.ier==5) then
		suffix=trim(suffix)//'_t'
		call Read_S_int(program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,S_int_timestamp,Z,T,Ep0,0,0d0,0,0d0,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,delta,delta_test,delta_range,A0,A0_test,A0_range,&
			r0_original,r0,Q,S1,S2,defined1,defined2,nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_mod,S2_mod,prefix,suffix,alt,&
			0,999,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,0,sz,&
			nFiles,kmax1_file,kmax2_file,lmax_file,tm_n_file,tm_a_file,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
			Z_file,T_file,Ep_file,IV_file,ion_file,nterms_max_file,nterms_max_J_file,Jtest_interval_file,Jtest_period_file,nmult_ratio_file,nterms3_max_file,pr_transition_file,iExact_file,step_file,pr_incr_file,r_incr_max_file,nPoints_file,method_file,pr_Bessel_file,&
			tol_A_file,tol_delta_file,pr_transition2_file,R_atom_init_file,R_atom,R_atom_delta,r0_Kmax_p_min_file,tol_V_file,delta_V_max_file,j_QP_file,Q_last_file,iTestRun_file,ndp_file,n_digits_file,tol_test_a_file,maxRelErr_a,&
			version_file,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nbp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
			l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
			V_parms,appr,nexp,factor,expn,n_r_bp,rmin,rmax,V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid)
		if (ier==5) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the data files do not exist.'
			print *
			stop
		end if
		suffixModified=.true.
	end if
	if (ier==7) then
		call SaveCurTime()
		if (Ep0/=0d0) then
			print '(''Values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
		else
			print '(''The phase shifts needed for estimating values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
		end if
		print *
		call AdjustStartTime()
	else if (ier/=0) then
		if (ier/=5.and.ier/=8) then
			print *, 'Kmax1_file =',kmax1_file
			print *, 'Kmax2_file =',kmax2_file
			print *, 'lmax_file  =',lmax_file
			print *
		end if
		stop
	end if
	if (err_Z>=0d0.or.err_E>=0d0.or.err_Ep>=0d0.or.err_R>=0d0) then
		print '(A)', 'Error in BREMSSTRAHLUNG: values of the physical parameters in the data file are different from the required values.'
		print *
		stop
	end if
	deallocate(S1_test)
	deallocate(S2_test)
	lmin=min(lmin_1,lmin_2)
	lmax=max(lmax_1,lmax_2)
	if (ncycles>1.and.ier==7.and.min(kmax1_file,kmax2_file)>1.and.&
	    (kmax1_file<Kmax(1).or.kmax2_file<Kmax(2).or.lmax_file<lmax.and.lmax_file>=lmin)) then
		if (kmax1_file<Kmax(1)) then
			Kmax(1)=kmax1_file
			call SaveCurTime()
			print *, 'Kmax1 reduced to', kmax1_file
			call AdjustStartTime()
		end if
		if (kmax2_file<Kmax(2)) then
			Kmax(2)=kmax2_file
			if (nbp>0) call k2bp_change(sz,Kmax(2),nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
			call SaveCurTime()
			print *, 'Kmax2 reduced to', Kmax(2)
			call AdjustStartTime()
		end if
		if (lmax_file<lmax) then
			lmax=lmax_file
			call SaveCurTime()
			print *, 'lmax reduced to ', lmax_file
			if (lmax<-lmax_decr.and.test==2) then
				test=1
				print '(A)', 'Testing of the sensitivity of the cross sections to the value of lmax will not be performed.'
			end if
			call AdjustStartTime()
		end if
		call SaveCurTime()
		print *
		call AdjustStartTime()
		call kl_change(k12ratio,Kmax,lmax,ncycles,sz,nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
		ncycles_Rfact=max(Kmax(1),Kmax(2))
		deallocate(iS1_lmin)
		deallocate(iS2_lmin)
		deallocate(iS1_lmax)
		deallocate(iS2_lmax)
		deallocate(pos1)
		deallocate(pos2)
		deallocate(nla1)
		deallocate(nla2)
		deallocate(S1)
		deallocate(S2)
		deallocate(S1_mod)
		deallocate(S2_mod)
		deallocate(defined1)
		deallocate(defined2)
		goto 1
	end if
	if (ier==7.and.ver<25.and.l_interp1>=0.and.l_k2_thr>0.and.&
	    min(kmax1_file,kmax2_file)>=1.and.kmax1_file>=Kmax(1).and.kmax2_file>=Kmax(2).and.lmax_file>=lmax.and.&
		l_interp1_file==l_interp1.and.l_step_incr_file==l_step_incr.and.l_step_max_file==l_step_max) then
		print '(A)', 'Note: the input data file was created with an older version of BREMS, which always used "l_k2_thr=0".'
		print *
	end if
	if (ier/=0) then
		if (ier/=5) then
			print *, 'Kmax1_file =',kmax1_file
			print *, 'Kmax2_file =',kmax2_file
			print *, 'lmax_file  =',lmax_file
			print *
		end if
		stop
	end if
	if (Ep==0d0.and.(IV_file==1.or.ion_file/=0d0).and.isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.max0(Kmax(1),Kmax(2))<=idnint(p1*R_atom)) then
		print '(''WARNING: soft-photon cross sections for an ion may be inaccurate if Kmax < p*R_atom ='',1pE8.1,'' (current value of Kmax is equal to'',I5,'').'')', p1*R_atom,max0(Kmax(1),Kmax(2))
		print *
	end if
	if (l_interp1>=0) then
		l_step_incr_out=l_step_incr
		l_step_max_out=l_step_max
		l_k2_thr_out=l_k2_thr
	else
		l_step_incr_out=0
		l_step_max_out=0
		l_k2_thr_out=0
	end if
	if (lmax<lmax2) then
		if (-lmax<=lmax_decr.and.lmax_decr<0) then
			lmax_decr=-max0(idnint(dble(lmax)/lmax2*(-lmax_decr)),min(10,idnint(lmax/1d1)),1)
			lmax2=lmax
			if (lmax_decr<-lmax2) then
				print '(A)', 'Error in BREMSSTRAHLUNG: after reducing lmax2 to lmax, lmax_decr became less than -lmax2.'
				print *
				stop
			end if
		else
			lmax_decr=-lmax-1
			lmax2=lmax
		end if
	end if
	if (tm_n<0d0) tm_n=tm_n_file
	if (tm_a<0d0) tm_a=tm_a_file
	if (test/=0) then
		lmax_test=lmax2+lmax_decr
		if (lmax_test<lmin) then
			if (.not.errorsAvailable) then
				test=0
			else ! test only the effect of the uncertainties of the S integrals
				test=1
				lmax_decr=0
				lmax_test=lmax2
			end if
		else if (lmax_test==lmax2.and.(.not.errorsAvailable)) then
			test=0
			lmax_test=-1
			lmax_decr=-lmax-1
		end if
		if (.not.errorsAvailable) then
			call SaveCurTime()
			print '(A)', 'Warning: at least one of the input files does not contain the data needed for estimating the uncertainties of the S integrals.'
			print *
			call AdjustStartTime()
		end if
	end if

	allocate(dcs(1:ncycles,0:npoints,0:test))
	if (nbp>0) then
		allocate(dcs_thr(0:npoints,0:test))
		dcs_thr(0,0:test)=0d0
	end if
	allocate(f(1:ncycles))
	if (test/=0) allocate(dcs_diff(1:ncycles,0:npoints,test))

	if (test/=0.and.errorsAvailable) then ! Create a test set of S integrals by adding or subtracting the uncertainty
		ISEED1=1372
		ISEED2=2107
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				pos0=pos1(k1,k2)
				na=(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2
				do la=0,na
					randNum=RAND(0d0)
					pos=pos0+la
					if (randNum<0.5d0) then
						S1_mod(pos)=S1(pos)-S1_mod(pos)
					else
						S1_mod(pos)=S1(pos)+S1_mod(pos)
					end if
				end do
				pos0=pos2(k1,k2)
				na=(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2
				do la=0,na
					randNum=RAND(0d0)
					pos=pos0+la
					if (randNum<0.5d0) then
						S2_mod(pos)=S2(pos)-S2_mod(pos)
					else
						S2_mod(pos)=S2(pos)+S2_mod(pos)
					end if
				end do
			end do
		end do
	else if (test/=0) then
		S1_mod=S1
		S2_mod=S2
	end if

	k2_abs_max=max(iabs(Kmax(2)),iabs(kmin2))
	kmax_tot=max(iabs(Kmax(1)),iabs(kmin1),k2_abs_max)

	if (ncycles==1) then
		k1_start=kmin1
		k1_end=Kmax(1)
		k1_step=1
		k2_start=kmin2
		k2_end=Kmax(2)
		k2_step=1
		k2_max=k2_abs_max
	end if

	nFactors=0
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			nFactors=nFactors+2*iabs(k2)
		end do
	end do
	call SaveCurTime()
	print *, 'Number of R factors = ', nFactors
	call AdjustStartTime()
	allocate(R_plus(0:test,kmin1:Kmax(1),n_k2_ma_used),stat=ier)
	if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "R_plus")'
	allocate(R_minus(0:test,kmin1:Kmax(1),n_k2_ma_used),stat=ier)
	if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "R_minus")'
	if (ncycles_Rfact>kmax_3j.and.lock_3j/=0) then
		lock_fn=trim(dir)//'/read'
		inquire(file=lock_fn,EXIST=exists)
		if (exists) ier=unlink(lock_fn)
		if (exists.and.ier/=0) then
			call SaveCurTime()
			print '('' Waiting for access to folder "'',A,''"...'')', trim(dir)
			do while (exists.and.ier/=0)
				call sleep(2)
				inquire(file=lock_fn,EXIST=exists)
				if (exists) ier=unlink(lock_fn)
			end do
			open(98,file=lock_fn,status='NEW',iostat=ier)
			print *
			call AdjustStartTime()
		else
			open(98,file=lock_fn,status='NEW',iostat=ier)
		end if
	end if
	call SetStartTime(2)
	timeOfCall=-10d0
	R_plus=0d0
	R_minus=0d0
	ibp=1
	do i=1,ncycles_Rfact
		if (ncycles_Rfact>1) k2_max=min(i,Kmax(2))
		do j=1,nsubcycles
			if (ncycles_Rfact>1) then
				if (j==1) then ! "left" and "right" rows of the square, including the corners
					if (i>Kmax(1)) cycle
					k1_start=-i
					k1_step=2*i
					k2_start=-k2_max
					k2_step=1
				else ! "bottom" and "top" rows of the square, excluding the corners
					if (i>Kmax(2)) cycle
					if (i<=Kmax(1)) then
						k1_start=-i+1
					else
						k1_start=-Kmax(1)
					end if
					k1_step=1
					k2_start=-i
					k2_step=2*i
				end if
				if (nbp>0) then
					if (-k2_start>k2_breakpoint(ibp)) then
						k2_start=-k2_breakpoint(ibp+1) ! "snap" to the next breakpoint of k2 (in the "Y", or "vertical" direction)
						if (j==2) then
							ibp=ibp+1
							k2_step=2*k2_breakpoint(ibp) ! "fill" the "bottom" and "top" rows of the square (excluding the corners)
						end if
					else if (ibp>1) then
						k2_start=-k2_breakpoint(ibp)
						if (j==2) cycle ! the "bottom" and "top" rows of the square are already filled
					end if
				end if
				k1_end=-k1_start
				k2_end=-k2_start
			end if
			do k1=k1_start,k1_end,k1_step
				if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
				if (k1>0) then
					l1=k1
				else
					l1=-k1-1
				end if
				do k2=k2_start,k2_end,k2_step
					if (.not.k2_used(k2)) cycle
					i_k2=i_k2_ma_all(k2)
					ma_max=iabs(k2)
					do ma=1,ma_max
						m=ma-0.5d0
						m_plus1=idnint(m-1d0-0.5d0) ! subscript is "+", superscript is "+"
						A1=m_plus1>=-l1.and.m_plus1<=l1
						m_plus2=idnint(m+1d0-0.5d0) ! subscript is "+", superscript is "-"
						A2=m_plus2>=-l1.and.m_plus2<=l1
						if (.not.A1) then
							m_minus1=idnint(m-1d0+0.5d0) ! subscript is "-", superscript is "+"
							A1=m_minus1>=-l1.and.m_minus1<=l1
						end if
						if (.not.A2) then
							m_minus2=idnint(m+1d0+0.5d0) ! subscript is "-", superscript is "-"
							A2=m_minus2>=-l1.and.m_minus2<=l1
						end if
						i_k2_ma=i_k2+ma
						if (A1) then ! superscript is "+"
							call Rfact(1,k1,k2,m,Kmin,Kmax,kmin1,kmin2,lmax2,lmax_test,sz,sz1,sz2,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
								pos1,pos2,S1,S2,S1_mod,S2_mod,test,R_plus(0,k1,i_k2_ma),FL)
						else
							do l=0,test
								R_plus(l,k1,i_k2_ma)=0d0
							end do
						end if
						if (A2) then ! superscript is "-"
							call Rfact(-1,k1,k2,m,Kmin,Kmax,kmin1,kmin2,lmax2,lmax_test,sz,sz1,sz2,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
								pos1,pos2,S1,S2,S1_mod,S2_mod,test,R_minus(0,k1,i_k2_ma),FL)
						else
							do l=0,test
								R_minus(l,k1,i_k2_ma)=0d0
							end do
						end if
					end do
				end do
			end do
		end do
		if (i>kmax_3j.and.i>=k2_end) then
			itemp=P(1,0d0,-1,0,0,FL,sz,sz1,sz2) ! deallocate coefs_3j
			n_coefs_3j=0
			available_3j=.false.
		end if
	end do
	itemp=P(1,0d0,-1,0,0,FL,sz,sz1,sz2) ! deallocate coefs_3j
	if (ncycles_Rfact>kmax_3j.and.lock_3j/=0) then
		close(98)
		ier=unlink(lock_fn)
	end if
	if (allocated(S1)) deallocate(S1)
	if (allocated(S2)) deallocate(S2)
	if (allocated(S1_mod)) deallocate(S1_mod)
	if (allocated(S2_mod)) deallocate(S2_mod)
	if (allocated(iS1_lmin)) deallocate(iS1_lmin)
	if (allocated(iS1_lmax)) deallocate(iS1_lmax)
	if (allocated(iS2_lmin)) deallocate(iS2_lmin)
	if (allocated(iS2_lmax)) deallocate(iS2_lmax)
	if (allocated(pos1)) deallocate(pos1)
	if (allocated(pos2)) deallocate(pos2)
	if (allocated(nla1)) deallocate(nla1)
	if (allocated(nla2)) deallocate(nla2)
	call GetElapsedTime(2,elapsed,elapsed_CPU)
	call SaveCurTime()
	print '(''R factors calculated in'',F10.1,'' s'')', elapsed
	print *
	call AdjustStartTime()

	if (npoints>0) then
		n_l_ma=-1
		do l=0,kmax_tot
			i_l_ma_all(l)=n_l_ma+min0(l,k2_abs_max+1)+1 ! the subscript corresponding to (l,ma) is equal to i_l_ma_all(l)+ma, where -l<=ma <=l
			n_l_ma=n_l_ma+2*min0(l,k2_abs_max+1)+1
		end do
		allocate(Y(0:n_l_ma,npoints),stat=ier)
		if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "Y")'
		allocate(CY_plus(-1:n_l_ma,2),stat=ier)
		if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "CY_plus")'
		CY_plus(-1,1:2)=0d0
		allocate(CY_minus(-1:n_l_ma,2),stat=ier)
		if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "CY_minus")'
		CY_minus(-1,1:2)=0d0
		call SaveCurTime()
		print '(A)', 'Calculating spherical harmonics...'
		call AdjustStartTime()
		call SetStartTime(2)
		timeOfCall=0d0
		ier=-1
		do n=1,npoints
			call GetElapsedTime(2,elapsed,elapsed_CPU)
			if (elapsed_CPU-timeOfCall>=5d0) then
				call SaveCurTime()
				print '(F10.1,'' s:  n ='',I4,'',  theta ='',F7.2)', elapsed, n, theta_deg(n)
				call AdjustStartTime()
				timeOfCall=elapsed_CPU
			end if
			i=n
			if (theta(n)<=pi05) then
				theta_tmp=theta(n)
			else
				theta_tmp=pi-theta(n)
				if (theta(1)<pi05) then
					do i=1,n-1
						if (dabs(theta(i)-theta_tmp)<1d-12) exit
					end do
				end if
			end if
			if (i==n) call SphericalHarmonics(dcos(theta_tmp),Y(0:n_l_ma,n),kmax_tot,k2_abs_max+1,n_l_ma,i_l_ma_all)
			if (theta(n)>pi05) then
				do l=0,kmax_tot
					i_l=i_l_ma_all(l)
					ma_max=min0(l,k2_abs_max+1)
					do ma=-ma_max,ma_max
						i_l_ma=i_l+ma
						if (i<n) Y(i_l_ma,n)=Y(i_l_ma,i)
						if (mod(l+ma,2)/=0) Y(i_l_ma,n)=-Y(i_l_ma,n)
					end do
				end do
			end if
		end do
		call GetElapsedTime(2,elapsed,elapsed_CPU)
		call SaveCurTime()
		print '(''Spherical harmonics calculated in'',F10.1,'' s'')', elapsed
		print *
		call AdjustStartTime()
		allocate(sum_plus1_c(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_plus1_s(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_plus2_c(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_plus2_s(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_minus1_c(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_minus1_s(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_minus2_c(kmin2:Kmax(2),k2_abs_max))
		allocate(sum_minus2_s(kmin2:Kmax(2),k2_abs_max))
		n_reg=1
		if (np(2)>1) n_reg=2
		do i=1,n_reg
			d_theta_NC(i)=factor_NC*d_theta(i)
			do j=1,npoints_NC
				coef_NC(j,i)=coef_NC0(j)*d_theta_NC(i)
			end do
		end do
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			if (k1>0) then
				l1=k1
			else
				l1=-k1-1
			end if
			cosine(k1)=dcos(delta(1,k1))
			sine(k1)=dsin(delta(1,k1))
			if (mod(l1,2)/=0.or.k1<0) then
				cosine(k1)=-cosine(k1)
				sine(k1)=-sine(k1)
			end if
		end do
	end if
	allocate(DCS_terms(0:k2_abs_max,0:npoints,0:test))
	if (nbp>0) then
		allocate(DCS_term_last(0:sz,0:npoints,0:test))
		allocate(DCS_term_last1(0:npoints,0:test))
		allocate(DCS_term_last2(0:sz,0:npoints,0:test))
	end if

	call SaveCurTime()
	print '(A)', 'Calculating cross sections...'
	call AdjustStartTime()
	call SetStartTime(2)
	timeOfCall=0d0
	if (nbp>0) then
		do ibp=1,nbp
			x(ibp)=k2_breakpoint(ibp)
		end do
	end if
	DCS_terms=0d0
	dcs=0d0

	ncycles_DCS_max=0
	do l=0,test
		if (ncycles>1) then
			open(45+l*10,file=fileName_CS_tmp(l))
!			if (l==1) write(45+l*10,'(''ncycles0 ='',I4)') ncycles
			write(45+l*10,'(A4,A1,A25)') 'kmax', tab,'CS'
			if (npoints>0) then
				open(46+l*10,file=fileName_DCS_tmp(l))
				if (l==2) then
					write(46+l*10,'(''Kmax1 =  '',I5)') Kmax(1)
					write(46+l*10,'(''Kmax2 =  '',I5)') Kmax(2)
					write(46+l*10,'(''lmax2 =  '',I5)') lmax2
					write(46+l*10,'(''l_test = '',I5)') lmax_test
				end if
				write(46+l*10,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,ncycles)
			end if
			if (l==1.and.(.not.errorsAvailable)) then
				dcs(1:ncycles,0:npoints,l)=dcs(1:ncycles,0:npoints,0)
				ncycles_DCS(0:npoints,l)=ncycles_DCS(0:npoints,0)
				ncycles_DCS_max(l)=ncycles_DCS_max(0)
				do i=1,ncycles
					write(45+l*10,'(i4,A1,1pE25.17)') i, tab,dcs(i,0,l)
				end do
				close(45+l*10)
				if (npoints>0) then
					do n=1,npoints
						write(46+l*10,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n),(tab,dcs(i,n,0),i=1,ncycles)
					end do
					close(46+l*10)
				end if
				cycle
			end if
		end if
		do n=0,npoints
			if (n>0) then
				do j=0,kmax_tot
					i_l=i_l_ma_all(j)
					ma_max=min0(j,k2_abs_max+1)
					do ma=-ma_max,ma_max
						i_l_ma=i_l+ma
						! k = j:
						if (j/=0) then
							CY_plus(i_l_ma,1)=Y(i_l_ma,n)*C(1,j,ma+0.5d0)
							CY_minus(i_l_ma,1)=Y(i_l_ma,n)*C(-1,j,ma-0.5d0)
						else
							CY_plus(i_l_ma,1)=0d0
							CY_minus(i_l_ma,1)=0d0
						end if
						! k = -j - 1:
						CY_plus(i_l_ma,2)=Y(i_l_ma,n)*C(1,-j-1,ma+0.5d0)
						CY_minus(i_l_ma,2)=Y(i_l_ma,n)*C(-1,-j-1,ma-0.5d0)
					end do
				end do
				sum_plus1_c=0d0
				sum_plus1_s=0d0
				sum_plus2_c=0d0
				sum_plus2_s=0d0
				sum_minus1_c=0d0
				sum_minus1_s=0d0
				sum_minus2_c=0d0
				sum_minus2_s=0d0
			end if
			ibp=1
			do i=1,ncycles
				if (ncycles>1) k2_max=i
				do j=1,nsubcycles
					if (ncycles>1) then
						if (j==1) then ! "left" and "right" rows of the square, excluding the corners
							if (i>Kmax(1)) cycle
							k1_start=(-i+1)*k12ratio-1
							k1_step=-2*k1_start
							k2_start=-(k2_max-1) ! "-1" reflects the fact that the corners are excluded
							k2_step=1
							nsubcycles2=k12ratio
						else ! "bottom" and "top" rows of the square, including the corners
							k1_start=-i*k12ratio
							k1_step=1
							k2_start=-i
							k2_step=2*i
							nsubcycles2=1
						end if
						if (nbp>0) then
							if (j==1.and.-k2_start>=k2_breakpoint(ibp).or.j==2.and.-k2_start>k2_breakpoint(ibp)) then ! equality occurs at j=1 only
								! "Snap" to the next breakpoint of k2 (in the "Y", or "vertical" direction):
								if (j==1) then
									k2_start=-(k2_breakpoint(ibp+1)-1) ! "fill" the "left" and "right" rows of the square (excluding the corners)
									if (k2_excl_last==1) then
										DCS_term_last(ibp,n,l)=dlog(DCS_terms(k2_breakpoint(ibp),n,l))
										if (ibp==1) DCS_term_last1(n,l)=DCS_term_last(1,n,l)-DCS_term_last(0,n,l)
										if (n==0) then
											call spl(x,DCS_term_last(1,n,l),ibp,DCS_term_last1(n,l),1d40,DCS_term_last2(1,n,l))
										else
											call spl(x,DCS_term_last(1,n,l),ibp,1d40,1d40,DCS_term_last2(1,n,l))
										end if
									end if
								else
									ibp=ibp+1
									k2_start=-k2_breakpoint(ibp)
									k2_step=2*k2_breakpoint(ibp) ! "fill" the "bottom" and "top" rows of the square (including the corners)
								end if
							else if (ibp>1) then ! the "bottom" and "top" rows of the square are already filled (excluding the endpoints, i.e., the corners of the square)
								k2_start=-k2_breakpoint(ibp) ! "fill" the "left" and "right" rows of the square (including the corners)
								if (j==2) cycle
							end if
						end if
						k1_end=-k1_start
						k2_end=-k2_start
					end if
					if (n==0) then
						do j2=1,nsubcycles2
							do k1=k1_start,k1_end,k1_step
								if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
								do k2=k2_start,k2_end,k2_step
									if (.not.k2_used(k2)) cycle
									i_k2=i_k2_ma_all(k2)
									k2_abs=iabs(k2)
									ma_max=k2_abs
									do ma=1,ma_max
										i_k2_ma=i_k2+ma
										DCS_terms(k2_abs,0,l)=DCS_terms(k2_abs,0,l)+R_plus(l,k1,i_k2_ma)**2+R_minus(l,k1,i_k2_ma)**2
									end do
								end do
							end do
							if (nsubcycles2>1) then
								k1_start=k1_start-1
								k1_end=k1_end+1
								k1_step=k1_step+2
							end if
						end do
					else
						do k2=k2_start,k2_end,k2_step
							if (.not.k2_used(k2)) cycle
							i_k2=i_k2_ma_all(k2)
							k2_abs=iabs(k2)
							ma_max=k2_abs
							do ma=1,ma_max
								i_k2_ma=i_k2+ma
								m=ma-0.5d0
								m_plus1=idnint(m-1d0-0.5d0) ! subscript is "+", superscript is "+"
								m_plus2=idnint(m+1d0-0.5d0) ! subscript is "+", superscript is "-"
								m_minus1=idnint(m-1d0+0.5d0) ! subscript is "-", superscript is "+"
								m_minus2=idnint(m+1d0+0.5d0) ! subscript is "-", superscript is "-"
								if (nsubcycles2>1) then
									k1_start=(-i+1)*k12ratio-1
									k1_step=-2*k1_start
									k1_end=-k1_start
								end if
								do j2=1,nsubcycles2
									do k1=k1_start,k1_end,k1_step
										if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
										if (k1>0) then
											l1=k1
											k1_sign=1
										else
											l1=-k1-1
											k1_sign=2
										end if
										if (j==2) then
											if (m_plus1>=-l1.and.m_plus1<=l1) then
												fact=CY_plus(i_l_ma_all(l1)+m_plus1,k1_sign)*R_plus(l,k1,i_k2_ma)
												sum_plus1_c(k2,ma)=sum_plus1_c(k2,ma)+cosine(k1)*fact
												sum_plus1_s(k2,ma)=sum_plus1_s(k2,ma)+sine(k1)*fact
											end if
											if (m_minus1>=-l1.and.m_minus1<=l1) then
												fact=CY_minus(i_l_ma_all(l1)+m_minus1,k1_sign)*R_plus(l,k1,i_k2_ma)
												sum_minus1_c(k2,ma)=sum_minus1_c(k2,ma)+cosine(k1)*fact
												sum_minus1_s(k2,ma)=sum_minus1_s(k2,ma)+sine(k1)*fact
											end if
											if (m_plus2>=-l1.and.m_plus2<=l1) then
												fact=CY_plus(i_l_ma_all(l1)+m_plus2,k1_sign)*R_minus(l,k1,i_k2_ma)
												sum_plus2_c(k2,ma)=sum_plus2_c(k2,ma)+cosine(k1)*fact
												sum_plus2_s(k2,ma)=sum_plus2_s(k2,ma)+sine(k1)*fact
											end if
											if (m_minus2>=-l1.and.m_minus2<=l1) then
												fact=CY_minus(i_l_ma_all(l1)+m_minus2,k1_sign)*R_minus(l,k1,i_k2_ma)
												sum_minus2_c(k2,ma)=sum_minus2_c(k2,ma)+cosine(k1)*fact
												sum_minus2_s(k2,ma)=sum_minus2_s(k2,ma)+sine(k1)*fact
											end if
										else
											if (m_plus1>=-l1.and.m_plus1<=l1) then
												fact=CY_plus(i_l_ma_all(l1)+m_plus1,k1_sign)*R_plus(l,k1,i_k2_ma)
												add=cosine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_plus1_c(k2,ma))
												sum_plus1_c(k2,ma)=sum_plus1_c(k2,ma)+add
												add=sine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_plus1_s(k2,ma))
												sum_plus1_s(k2,ma)=sum_plus1_s(k2,ma)+add
											end if
											if (m_minus1>=-l1.and.m_minus1<=l1) then
												fact=CY_minus(i_l_ma_all(l1)+m_minus1,k1_sign)*R_plus(l,k1,i_k2_ma)
												add=cosine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_minus1_c(k2,ma))
												sum_minus1_c(k2,ma)=sum_minus1_c(k2,ma)+add
												add=sine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_minus1_s(k2,ma))
												sum_minus1_s(k2,ma)=sum_minus1_s(k2,ma)+add
											end if
											if (m_plus2>=-l1.and.m_plus2<=l1) then
												fact=CY_plus(i_l_ma_all(l1)+m_plus2,k1_sign)*R_minus(l,k1,i_k2_ma)
												add=cosine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_plus2_c(k2,ma))
												sum_plus2_c(k2,ma)=sum_plus2_c(k2,ma)+add
												add=sine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_plus2_s(k2,ma))
												sum_plus2_s(k2,ma)=sum_plus2_s(k2,ma)+add
											end if
											if (m_minus2>=-l1.and.m_minus2<=l1) then
												fact=CY_minus(i_l_ma_all(l1)+m_minus2,k1_sign)*R_minus(l,k1,i_k2_ma)
												add=cosine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_minus2_c(k2,ma))
												sum_minus2_c(k2,ma)=sum_minus2_c(k2,ma)+add
												add=sine(k1)*fact
												DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+add*(add+2d0*sum_minus2_s(k2,ma))
												sum_minus2_s(k2,ma)=sum_minus2_s(k2,ma)+add
											end if
										end if
									end do
									if (nsubcycles2>1) then
										k1_start=k1_start-1
										k1_end=k1_end+1
										k1_step=k1_step+2
									end if
								end do
								if (j==2) DCS_terms(k2_abs,n,l)=DCS_terms(k2_abs,n,l)+sum_plus1_c(k2,ma)**2+sum_plus1_s(k2,ma)**2+sum_plus2_c(k2,ma)**2+sum_plus2_s(k2,ma)**2+sum_minus1_c(k2,ma)**2+sum_minus1_s(k2,ma)**2+sum_minus2_c(k2,ma)**2+sum_minus2_s(k2,ma)**2
							end do
						end do
					end if
				end do

				if (nbp>0.and.k2_excl_last==1.and.k2_max==k2_breakpoint(1)-1) DCS_term_last(0,n,l)=dlog(DCS_terms(k2_max,n,l))
				if (nbp>0.and.ibp>1) then
					if (DCS_terms(k2_breakpoint(1)-2,n,l)<=0d0.or.DCS_terms(k2_breakpoint(1)-3,n,l)<=0d0) then
						if (n==0) then
							print '(A)', 'Error in BREMSSTRAHLUNG: the terms of the CS corresponding to some values of k2 needed for cubic spline interpolation are zero or negative.'
							print *
							stop
						else
							print '(A)', 'Error in BREMSSTRAHLUNG: the terms of the DCS corresponding to some values of k2 needed for cubic spline interpolation are zero or negative.'
							print *
							stop
						end if
					end if
					log_DCS_term_prev=dlog(DCS_terms(k2_breakpoint(1)-2,n,l))
					ratio_terms_prev=log_DCS_term_prev-dlog(DCS_terms(k2_breakpoint(1)-3,n,l))
					nexcl=0
					k2_excl_last_tmp=k2_excl_last
					k2_test=k2_breakpoint(1)-1
					if (DCS_terms(k2_test,n,l)>0d0) then
						log_DCS_term=dlog(DCS_terms(k2_test,n,l))
						ratio_terms=log_DCS_term-log_DCS_term_prev
						log_DCS_term0=log_DCS_term
					end if
					do ibp2=0,ibp
						if (ibp2>0) then
							k2_test=k2_breakpoint(ibp2)
							if (DCS_terms(k2_test,n,l)>0d0) then
								log_DCS_term=dlog(DCS_terms(k2_test,n,l))
								ratio_terms=(log_DCS_term-log_DCS_term_prev)/(k2_test-k2_test_prev)
							end if
						end if
						if (DCS_terms(k2_test,n,l)<=0d0.or.DCS_terms(k2_test,n,l)<=dcs_thr(n,l).and.&
							ratio_terms-ratio_terms_prev<=-2d0.and.(n==0.or.ibp2>1)) then
							if (n==0) then
								print '(A)', 'Error in BREMSSTRAHLUNG: the terms of the CS corresponding to some values of k2 needed for cubic spline interpolation are zero or negative.'
								print *
								stop
							else if (ibp2<=2) then
								print '(A)', 'Error in BREMSSTRAHLUNG: the terms of the DCS corresponding to some values of k2 needed for cubic spline interpolation are less than the threshold value, or negative.'
								print *
								stop
							end if
							if (nexcl==0) then
								n_tmp=ibp2-1
								x_tmp(1:n_tmp)=x(1:n_tmp)
								yy_tmp(1:n_tmp)=yy(1:n_tmp)
							end if
							if (ibp2==ibp) k2_excl_last_tmp=0
							nexcl=nexcl+1
							ibp_excl(nexcl)=ibp2
						else
							if (ibp2>0) then
								yy(ibp2)=log_DCS_term
								if (nexcl>0) then ! only possible when n > 0
									n_tmp=n_tmp+1
									x_tmp(n_tmp)=x(ibp2)
									yy_tmp(n_tmp)=yy(ibp2)
								end if
							end if
							k2_test_prev=k2_test
							log_DCS_term_prev=log_DCS_term
							ratio_terms_prev=ratio_terms
						end if
					end do
					yp1=yy(1)-log_DCS_term0
					if (nexcl>0) then ! only possible when n > 0
						call spl(x_tmp,yy_tmp,n_tmp-k2_excl_last_tmp,1d40,1d40,y2_tmp)
						do iex=1,nexcl
							call splint(x_tmp,yy_tmp,yp1,y2_tmp,n_tmp-k2_excl_last_tmp,x(ibp_excl(iex)),yy(ibp_excl(iex)))
						end do
					end if
					if (n==0) then
						call spl(x,yy,ibp-k2_excl_last,yp1,1d40,y2)
					else
						call spl(x,yy,ibp-k2_excl_last,1d40,1d40,y2)
					end if
					do k2_abs=k2_breakpoint(1)+1,k2_max-k2_excl_last
						call splint(x,yy,yp1,y2,ibp-k2_excl_last,dble(k2_abs),DCS_terms(k2_abs,n,l))
						DCS_terms(k2_abs,n,l)=dexp(DCS_terms(k2_abs,n,l))
					end do
					if (k2_excl_last==1.and.k2_max<k2_breakpoint(ibp)) then
						call splint(x,DCS_term_last(1,n,l),DCS_term_last1(n,l),DCS_term_last2(1,n,l),ibp-1,dble(k2_max),DCS_terms(k2_max,n,l))
						DCS_terms(k2_max,n,l)=dexp(DCS_terms(k2_max,n,l))
					end if
				end if
				do k2_abs=1,k2_max
					dcs(i,n,l)=dcs(i,n,l)+DCS_terms(k2_abs,n,l)
				end do
				if (n>0.and.nbp>0) dcs_thr(n,l)=1d-50*dcs(i,n,l)
				dcs(i,n,l)=lambda0*dcs(i,n,l)
				if (l>0) dcs_diff(i,n,l)=dabs(dcs(i,n,l)-dcs(i,n,0))

				call GetElapsedTime(2,elapsed,elapsed_CPU)
				if (elapsed_CPU-timeOfCall>=5d0) then
					call SaveCurTime()
					write(6,'(F10.1,'' s:  '')',advance='NO') elapsed
					if (test>0) write(6,'(''test ='',I2,'',  '')',advance='NO') l
					if (ncycles>1) then
						n_out=n
						i_out=i
						if (n==0) then
							write(6,'(''kmax ='',I4,'',  '')',advance='NO') i
						else if (n>1.and.(n_out_prev<n-1.or.n_out_prev==n-1.and.i_out_prev<ncycles_DCS(n-1,l))) then
							n_out=n-1
							i_out=ncycles_DCS(n-1,l)
						end if
						if (n>0) then
							write(6,'(''theta('',I4,'') ='',F7.2,'',  '')',advance='NO') n_out,theta_deg(n_out)
							write(6,'(''kmax ='',I4,'',  '')',advance='NO') i_out
							write(6,'(''DCS ='',1pE25.17)') dcs(i_out,n_out,l)
						end if
						n_out_prev=n_out
						i_out_prev=i_out
					else if (n>0) then
						write(6,'(''theta('',I4,'') ='',F7.2,'',  '')',advance='NO') n,theta_deg(n)
						write(6,'(''DCS ='',1pE25.17)') dcs(i,n,l)
					end if
					if (n==0) write(6,'(''CS ='',1pE25.17)') dcs(i,0,l)
					call AdjustStartTime()
					call GetElapsedTime(2,elapsed,elapsed_CPU)
					timeOfCall=elapsed_CPU
				end if
			end do
			i=ncycles
			if (ncycles>1) then
				if (n==0) then
					call GetElapsedTime(2,elapsed,elapsed_CPU)
					call SaveCurTime()
					write(6,'(F10.1,'' s:  '')',advance='NO') elapsed
					if (test>0) write(6,'(''test ='',I2,'',  '')',advance='NO') l
					write(6,'(''kmax ='',I4,'',  CS ='',1pE25.17)') i,dcs(i,0,l)
					call AdjustStartTime()
					n_out_prev=0
					i_out_prev=i
					call GetElapsedTime(2,elapsed,elapsed_CPU)
					timeOfCall=elapsed_CPU
					do k=1,i
						write(45+l*10,'(i4,A1,1pE25.17)') k, tab,dcs(k,0,l)
					end do
					close(45+l*10)
				else
					write(46+l*10,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n),(tab,dcs(k,n,l),k=1,i)
					call flush(46+l*10)
				end if
			end if
			ncycles_DCS(n,l)=i
			if (i>ncycles_DCS_max(l)) ncycles_DCS_max(l)=i
		end do
		if (ncycles>1) then
			close(46+l*10)
			if (l==0.and.npoints>0) then
				open(17,file=fileName_ShapeFn)
				write(17,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,ncycles_DCS_max(0))
				do n=1,npoints
					write(17,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs(i,n,0)/dcs(i,0,0),i=1,ncycles_DCS(n,0))
				end do
				close(17)
			end if
		end if
	end do
	
	if (ncycles>1) then
		do l=0,test
			if (l>0) open(15+l*10,file=fileName_CS(l)) ! l=0 is already open
!			if (l==1) write(15+l*10,'(''ncycles0 ='',I4)') ncycles
			if (npoints>0) then
				write(15+l*10,'(A4,A1,A25,A1,A25,A1,A15)') 'kmax', tab,'CS', tab,'DCS_integral', tab,'rel_diff'
				do i=1,ncycles_DCS(0,l)
					do n=1,npoints
						dcs_cur(n)=dcs(min(i,ncycles_DCS(n,l)),n,l)
					end do
					DCS_integral(l)=DCS_int(dcs_cur,np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
					write(15+l*10,'(i4,A1,1pE25.17,A1,E25.17,A1,E15.7)') i, tab,dcs(i,0,l), tab,DCS_integral(l), tab,DCS_integral(l)/dcs(i,0,l)-1d0
				end do
				close(15+l*10)
				ier=unlink(fileName_CS_tmp(l))
				open(16+l*10,file=fileName_DCS(l))
				if (l==2) then
					write(16+l*10,'(''Kmax1 =  '',I5)') Kmax(1)
					write(16+l*10,'(''Kmax2 =  '',I5)') Kmax(2)
					write(16+l*10,'(''lmax2 =  '',I5)') lmax2
					write(16+l*10,'(''l_test = '',I5)') lmax_test
				end if
				write(16+l*10,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,ncycles_DCS_max(l))
				do n=1,npoints
					write(16+l*10,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs(i,n,l),i=1,ncycles_DCS(n,l))
				end do
				close(16+l*10)
				ier=unlink(fileName_DCS_tmp(l))
			else
				write(15+l*10,'(A4,A1,A25)') 'kmax', tab,'CS'
				do i=1,ncycles_DCS(0,l)
					write(15+l*10,'(i4,A1,1pE25.17)') i, tab,dcs(i,0,l)
				end do
				close(15+l*10)
				ier=unlink(fileName_CS_tmp(l))
			end if
		end do
		call file_time(fileName_CS(0),len_trim(fileName_CS(0)),CS_timestamp)
	else if (npoints>0) then
		DCS_integral(0)=DCS_int(dcs(1,1:npoints,0),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
	end if

	call SaveCurTime()
	if (timeOfCall>0d0) print *
	call AdjustStartTime()
	call GetElapsedTime(2,elapsed,elapsed_CPU)
	call SaveCurTime()
	print '(''Cross sections calculated in'',F10.1,'' s'')', elapsed
	print *
	call AdjustStartTime()
	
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
	
	if (ncycles==1.and.npoints>0) then
		fn=trim(prefix2_)//'DCS.txt'
		do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
			open(16,file=fn,position='APPEND',iostat=ier)
			if (ier/=0) then
				call WriteErrorMessage(fn,k,nWriteAttempts_max)
				cycle
			end if
			size=ftell(16)
			if (size==0) then
				write(16,'(A10,A1,A25,A1,A25,  A1,A25,  3(A1,A4),  6(A1,A5),A1,A6,2(A1,A5),A1,A6,  3(A1,A5),  3(A1,A7),A1,A8,  1801(A1,F25.17))',iostat=ier) 'Z', tab,'T1(MeV)', tab,'Ep(MeV)',&
					tab,'R_atom',    tab,'IV', tab,'nexp', tab,'nCyc',    tab,'kmin1', tab,'kmax1', tab,'k1abs', tab,'kmin2', tab,'kmax2', tab,'k2abs', tab,'k2_bp1', tab,'dk2_1', tab,'dk2_n', tab,'k2excl',&
					tab,'lmin', tab,'lmax', tab,'lmax2',    tab,'l_int1', tab,'d_lstep', tab,'stepMax', tab,'l_k2_thr',    (tab,theta_deg(n),n=1,npoints)
				if (ier/=0) then
					close(16)
					call WriteErrorMessage(fn,k,nWriteAttempts_max)
					cycle
				end if
			end if
			write(16,'(F10.6,A1,1pE25.17,A1,E25.17,  A1,E25.17,  3(A1,i4),  6(A1,i5),A1,i6,2(A1,i5),A1,i6,  3(A1,i5),  3(A1,i7),A1,i8,  1801(A1,E25.17))',iostat=ier) Z, tab,T(1), tab,Ep0,&
				tab,R_atom, tab,IV_file, tab,nexp, tab,ncycles, tab,Kmin(1), tab,Kmax(1), tab,isAbs0_K(1), tab,Kmin(2), tab,Kmax(2), tab,isAbs0_K(2), tab,k2_breakpoint(1), tab,k2_step_first, tab,k2_step_last, tab,k2_excl_last,&
				tab,lmin, tab,lmax, tab,lmax2,    tab,l_interp1, tab,l_step_incr_out, tab,l_step_max_out, tab,l_k2_thr_out,    (tab, dcs(1,n,0),n=1,npoints)
			close(16)
			if (ier==0) exit
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
		end do
		if (ier/=0) then
			print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
			print *
			stop
		end if
	end if
	call GetElapsedTime(1,elapsed,elapsed_CPU)
	if (alt==0) then
		fn=trim(prefix2_)//'CS.txt'
	else
		fn=trim(prefix2_)//'CS+.txt'
	end if
	do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
		open(15,file=fn,position='APPEND',iostat=ier)
		if (ier/=0) then
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		size=ftell(15)
		if (size==0) then
			write(15,'(A10,A1,A25,A1,A25,  A1,A25,  A1,A4,  A1,A10,A1,A4,A1,A21,  2(A1,A4),  6(A1,A5),A1,A6,2(A1,A5),A1,A6,  4(A1,A5),  3(A1,A7),A1,A8,  2(A1,A25),A1,A15,4(A1,A25),   4(A1,A12),A1,A9,3(A1,A15))',iostat=ier) 'Z', tab,'T1(MeV)', tab,'Ep(MeV)',&
				tab,'R_atom',    tab,'IV',    tab,'Zi', tab,'nucl', tab,'Rn(fm)',   tab,'nexp', tab,'nCyc',    tab,'kmin1', tab,'kmax1', tab,'k1abs', tab,'kmin2', tab,'kmax2', tab,'k2abs', tab,'k2_bp1', tab,'dk2_1', tab,'dk2_n', tab,'k2excl',&
				tab,'lmin', tab,'lmax', tab,'lmax2', tab,'test',    tab,'l_int1', tab,'d_lstep', tab,'stepMax', tab,'l_k2_thr',    tab,'CS', tab,'DCS_integral', tab,'rel_diff', tab,'max|relDiff_CS|', tab,'max|relDiff_DCS|', tab,'max|relDiff2_CS|', tab,'max|relDiff2_DCS|',&
				tab,'t[0_to_r0]', tab,'t[r0_to_Inf]', tab,'t[CS_DCS]', tab,'total_time', tab,'BREMS_ver', tab,'exe_timestamp', tab,'S_int_timestamp', tab,'_CS_timestamp'
			if (ier/=0) then
				close(15)
				call WriteErrorMessage(fn,k,nWriteAttempts_max)
				cycle
			end if
		end if
		if (IV_file==1) then
			Zi=Z
		else
			Zi=Z*ion_file
		end if
		write(15,'(F10.6,A1,1pE25.17,A1,E25.17,  A1,E25.17,  A1,i4,  A1,0pF10.6,A1,i4,A1,F21.15,1p,  2(A1,i4),  6(A1,i5),A1,i6,2(A1,i5),A1,i6,  4(A1,i5),  3(A1,i7),A1,i8,  2(A1,E25.17),A1,E15.7)',advance='NO',iostat=ier) Z, tab,T(1), tab,Ep0,&
			tab,R_atom,    tab,IV_file,    tab,Zi, tab,nuclear_model, tab,Rn*Compton,    tab,nexp, tab,ncycles_DCS_max(0),    tab,Kmin(1), tab,Kmax(1), tab,isAbs0_K(1), tab,Kmin(2), tab,Kmax(2), tab,isAbs0_K(2), tab,k2_breakpoint(1), tab,k2_step_first, tab,k2_step_last, tab,k2_excl_last,&
			tab,lmin, tab,lmax, tab,lmax2, tab,lmax_test,    tab,l_interp1, tab,l_step_incr_out, tab,l_step_max_out, tab,l_k2_thr_out,    tab,dcs(ncycles_DCS(0,0),0,0), tab,DCS_integral(0), tab,DCS_integral(0)/dcs(ncycles_DCS(0,0),0,0)-1d0
		if (ier/=0) then
			close(15)
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		do l=1,2
			if (l>test) then
				write(15,'(2(A1,A25))',advance='NO') tab,'0',tab,'0'
				cycle
			end if
			dcs_maxDiff=0d0
			do n=0,npoints
				cs_max=0d0
				diff=0d0
				do i=1,ncycles_DCS(n,l)
					if (dcs(i,n,l)>cs_max) cs_max=dcs(i,n,l)
					if (dcs_diff(i,n,l)>diff) diff=dcs_diff(i,n,l)
				end do
				diff=diff/cs_max
				if (n==0) then
					cs_maxDiff=diff
				else if (diff>dcs_maxDiff) then
					dcs_maxDiff=diff
				end if
			end do
			write(15,'(A1,1pE25.17)',advance='NO') tab,cs_maxDiff
			if (npoints>0) then
				write(15,'(A1,1pE25.17)',advance='NO') tab,dcs_maxDiff
			else
				write(15,'(A1,A25)',advance='NO') tab,'0'
			end if
		end do
		write(15,'(4(A1,F12.3),A1,i9,3(A1,i15))',iostat=ier) tab,tm_n, tab,tm_a, tab,elapsed, tab,totalTime+elapsed, tab,program_version, tab,program_timestamp, tab,S_int_timestamp, tab,CS_timestamp
		if (ier==0.and.checkTabPos) call CheckFileFormat(fn,15,1)
		close(15)
		exit
	end do
	if (ier/=0) then
		print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
		print *
		if (ncycles>1) then
			ier=unlink(filename_CS(0))
			if (npoints>0) ier=unlink(filename_DCS(0))
		end if
		stop
	end if
	if (IV_file==2) then
		if (alt==0) then
			fn=trim(prefix2_)//'CS_2.txt'
		else
			fn=trim(prefix2_)//'CS_2+.txt'
		end if
		do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
			open(18,file=fn,position='APPEND',iostat=ier)
			if (ier/=0) then
				call WriteErrorMessage(fn,k,nWriteAttempts_max)
				cycle
			end if
			size=ftell(18)
			if (size==0) then
				write(18,'(A10,A1,A25,A1,A25,  A1,A25,  A1,A10,A1,A4,A1,A21,  A1,A7,A1,A4,  A1,A5,2(A1,A25),  A1,A4,  6(A1,A5),A1,A6,2(A1,A5),A1,A6,  4(A1,A5),  3(A1,A7),A1,A8,  2(A1,A25),A1,A15,  4(A1,A25),   4(A1,A12),A1,A9,3(A1,A15),  A1,A4,3(A1,A29,A1,A25))',iostat=ier)&
					'Z', tab,'T1(MeV)', tab,'Ep(MeV)',    tab,'R_atom',    tab,'Zi',tab,'nucl',tab,'Rn(fm)',    tab,'V_parms', tab,'appr',    tab,'nbp', tab,'rMin', tab,'rMax',&
					tab,'nCyc',    tab,'kmin1', tab,'kmax1', tab,'k1abs', tab,'kmin2', tab,'kmax2', tab,'k2abs', tab,'k2_bp1', tab,'dk2_1', tab,'dk2_n', tab,'k2excl',&
					tab,'lmin', tab,'lmax', tab,'lmax2', tab,'test',    tab,'l_int1', tab,'d_lstep', tab,'stepMax', tab,'l_k2_thr',    tab,'CS', tab,'DCS_integral', tab,'rel_diff',&
					tab,'max|relDiff_CS|', tab,'max|relDiff_DCS|', tab,'max|relDiff2_CS|', tab,'max|relDiff2_DCS|',&
					tab,'t[0_to_r0]', tab,'t[r0_to_Inf]', tab,'t[CS_DCS]', tab,'total_time', tab,'BREMS_ver', tab,'exe_timestamp', tab,'S_int_timestamp', tab,'_CS_timestamp',&
					tab,'nexp', tab,'factor1', tab,'exp1', tab,'factor2', tab,'exp2', tab,'factor3', tab,'exp3'
				if (ier/=0) then
					close(18)
					call WriteErrorMessage(fn,k,nWriteAttempts_max)
					cycle
				end if
			end if
			write(18,'(F10.6,A1,1pE25.17,A1,E25.17,  A1,E25.17,  A1,0pF10.6,A1,i4,A1,F21.15,1p,  A1,i7,A1,i4,  A1,i5,2(A1,E25.17),  A1,i4,  6(A1,i5),A1,i6,2(A1,i5),A1,i6,  4(A1,i5),  3(A1,i7),A1,i8,  2(A1,E25.17),A1,E15.7)',advance='NO',iostat=ier)&
				Z, tab,T(1), tab,Ep0,    tab,R_atom,    tab,Z*ion_file, tab,nuclear_model, tab,Rn*Compton,    tab,V_parms, tab,appr,    tab,n_r_bp, tab,rmin, tab,rmax,&
				tab,ncycles_DCS_max(0),    tab,Kmin(1), tab,Kmax(1), tab,isAbs0_K(1), tab,Kmin(2), tab,Kmax(2), tab,isAbs0_K(2), tab,k2_breakpoint(1), tab,k2_step_first, tab,k2_step_last, tab,k2_excl_last,&
				tab,lmin, tab,lmax, tab,lmax2, tab,lmax_test,   tab,l_interp1, tab,l_step_incr_out, tab,l_step_max_out, tab,l_k2_thr_out,    tab,dcs(ncycles_DCS(0,0),0,0), tab,DCS_integral(0), tab,DCS_integral(0)/dcs(ncycles_DCS(0,0),0,0)-1d0
			if (ier/=0) then
				close(18)
				call WriteErrorMessage(fn,k,nWriteAttempts_max)
				cycle
			end if
			do l=1,2
				if (l>test) then
					write(18,'(2(A1,A25))',advance='NO') tab,'0',tab,'0'
					cycle
				end if
				dcs_maxDiff=0d0
				do n=0,npoints
					cs_max=0d0
					diff=0d0
					do i=1,ncycles_DCS(n,l)
						if (dcs(i,n,l)>cs_max) cs_max=dcs(i,n,l)
						if (dcs_diff(i,n,l)>diff) diff=dcs_diff(i,n,l)
					end do
					diff=diff/cs_max
					if (n==0) then
						cs_maxDiff=diff
					else if (diff>dcs_maxDiff) then
						dcs_maxDiff=diff
					end if
				end do
				write(18,'(A1,1pE25.17)',advance='NO') tab,cs_maxDiff
				if (npoints>0) then
					write(18,'(A1,1pE25.17)',advance='NO') tab,dcs_maxDiff
				else
					write(18,'(A1,A25)',advance='NO') tab,'0'
				end if
			end do
			write(18,'(4(A1,F12.3),A1,i9,3(A1,i15))',advance='NO',iostat=ier) tab,tm_n, tab,tm_a, tab,elapsed, tab,totalTime+elapsed, tab,program_version, tab,program_timestamp, tab,S_int_timestamp, tab,CS_timestamp
			if (ier==0) then
				if (IV_file==2) then
					write(18,'(A1,i4,  1p,3(A1,E29.17,A1,E25.17))',iostat=ier) tab,nexp, (tab,factor(i), tab,expn(i), i=1,3)
				else
					write(18,*,iostat=ier)
				end if
				if (ier==0.and.checkTabPos) call CheckFileFormat(fn,18,1)
				close(18)
				exit
			end if
			close(18)
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
		end do
		if (ier/=0) then
			print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
			print *
			if (ncycles>1) then
				ier=unlink(filename_CS(0))
				if (npoints>0) ier=unlink(filename_DCS(0))
			end if
			stop
		end if
	end if

else

	call SaveCurTime()
	print '(A)', 'Cross sections will be read from the existing files.'
	print *
	call AdjustStartTime()
	inquire(FILE=fileName_CS(0),EXIST=exists)
	if (exists) then
		open(15,file=fileName_CS(0),position='APPEND',iostat=ier)
		if (ier/=0) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the cross section data file could not be opened for reading.'
			stop
		end if
		size=ftell(15)
		if (size==0) then
			exists=.false.
		else
			rewind(15)
		end if
	end if
	if (.not.exists) then
		print '(A)', 'Error in BREMSSTRAHLUNG: the cross section data file does not exist or is empty.'
		stop
	end if
	read(15,*,iostat=ier)
	if (ier==0) then
		inquire(FILE=fileName_DCS(0),EXIST=exists)
		if (exists) then
			open(16,file=fileName_DCS(0),position='APPEND',iostat=ier)
			if (ier/=0) then
				print '(A)', 'Error in BREMSSTRAHLUNG: the differential cross section data file could not be opened for reading.'
				stop
			end if
			size=ftell(16)
			if (size==0) then
				exists=.false.
			else
				rewind(16)
			end if
		end if
		if (.not.exists) then
			print '(A)', 'Error in BREMSSTRAHLUNG: the differential cross section data file does not exist or is empty.'
			stop
		end if
		call ReadTheta(angles_specified,16,npoints,npoints_file,ipoint_file,theta,theta_max,np,d_theta,ier,vert,kmax_init)
	end if
	if (ier==0) then
		allocate(dcs(1:ncycles,0:npoints,0:0))
		test=0
		skip=.true.
		itemp=-1
		do i=1,ncycles
			read(15,*,iostat=ier) itemp, dcs(i,0,0)
			if (ier/=0) exit
		end do
		if (ier<=0.and.itemp>1) then
			if (itemp<ncycles) then
				ncycles_DCS(0,0)=itemp
			else
				ncycles_DCS(0,0)=ncycles
			end if
			itemp=-1
			if (vert) then
				ncycles_DCS_max(0)=0
				n_prev=0
				do n=1,npoints
					do n_prev=n_prev+1,ipoint_file(n)-1
						read(16,*)
					end do
					line=' '
					read(16,'(A)') line
					read(line,*,iostat=ier) ftemp, (dcs(i,n,0),i=1,ncycles)
					itemp=i-1
					if (ier>0.or.itemp<2) exit
					do while(dcs(itemp,n,0)<=0d0)
						itemp=itemp-1
						if (itemp==1) exit
					end do
					if (itemp<2) exit
					ncycles_DCS(n,0)=itemp
					if (ncycles_DCS(n,0)>ncycles_DCS_max(0)) ncycles_DCS_max(0)=ncycles_DCS(n,0)
				end do
			else
				allocate(dcs_file(1:npoints_file))
				do i=1,ncycles
					read(16,*,iostat=ier) itemp, (dcs_file(n),n=1,npoints_file)
					if (ier/=0) exit
					do n=1,npoints
						dcs(i,n,0)=dcs_file(ipoint_file(n))
					end do
				end do
			end if
		end if
	end if
	if (ier>0.or.itemp<2) then
		print '(A)', 'An error occurred in BREMSSTRAHLUNG while reading the cross sections from files.'
		print *
		stop
	end if
	if (vert.and.ncycles_DCS_max(0)<ncycles.or.(.not.vert).and.itemp<ncycles) then
		if (vert) then
			Kmax(1)=ncycles_DCS_max(0)
		else
			Kmax(1)=itemp
		end if
		ncycles=Kmax(1)
		call SaveCurTime()
		print *, 'Kmax reduced to ', Kmax(1)
		print *
		call AdjustStartTime()
	end if
	if (.not.vert) then
		do n=1,npoints
			ncycles_DCS(n,0)=ncycles
		end do
		ncycles_DCS_max(0)=ncycles
	end if
	kmax_tot=ncycles
	close(15)
	close(16)
	n_reg=1
	if (np(2)>1) n_reg=2
	do i=1,n_reg
		d_theta_NC(i)=factor_NC*d_theta(i)
		do j=1,npoints_NC
			coef_NC(j,i)=coef_NC0(j)*d_theta_NC(i)
		end do
	end do
	do n=1,npoints
		dcs_cur(n)=dcs(ncycles_DCS(n,0),n,0)
	end do
	DCS_integral(0)=DCS_int(dcs_cur,np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
	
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

if (npoints>0) then
	if (ncycles<=1) then
		fn=trim(prefix2)//'ShapeFn.txt'
		do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
			open(17,file=fn,position='APPEND',iostat=ier)
			if (ier/=0) then
				call WriteErrorMessage(fn,k,nWriteAttempts_max)
				cycle
			end if
			size=ftell(17)
			if (size==0) then
				write(17,'(A10,A1,A25,A1,A25,  A1,A25,  3(A1,A4),  6(A1,A5),A1,A6,2(A1,A5),A1,A6,  3(A1,A5),  3(A1,A7),A1,A8,  1801(A1,F25.17))',iostat=ier) 'Z', tab,'T1(MeV)', tab,'Ep(MeV)',&
					tab,'R_atom',    tab,'IV', tab,'nexp', tab,'nCyc',    tab,'kmin1', tab,'kmax1', tab,'k1abs', tab,'kmin2', tab,'kmax2', tab,'k2abs', tab,'k2_bp1', tab,'dk2_1', tab,'dk2_n', tab,'k2excl',&
					tab,'lmin', tab,'lmax', tab,'lmax2',    tab,'l_int1', tab,'d_lstep', tab,'stepMax', tab,'l_k2_thr', (tab,theta_deg(n),n=1,npoints)
				if (ier/=0) then
					close(17)
					call WriteErrorMessage(fn,k,nWriteAttempts_max)
					cycle
				end if
			end if
			write(17,'(F10.6,A1,1pE25.17,A1,E25.17,  A1,E25.17,  3(A1,i4),  6(A1,i5),A1,i6,2(A1,i5),A1,i6,  3(A1,i5),  3(A1,i7),A1,i8,  1801(A1,E25.17))',iostat=ier) Z, tab,T(1), tab,Ep0,&
				tab,R_atom, tab,IV_file, tab,nexp, tab,ncycles, tab,Kmin(1), tab,Kmax(1), tab,isAbs0_K(1), tab,Kmin(2), tab,Kmax(2), tab,isAbs0_K(2), tab,k2_breakpoint(1), tab,k2_step_first, tab,k2_step_last, tab,k2_excl_last,&
				tab,lmin, tab,lmax, tab,lmax2,    tab,l_interp1, tab,l_step_incr_out, tab,l_step_max_out, tab,l_k2_thr_out,    (tab,dcs(1,n,0)/dcs(1,0,0),n=1,npoints)
			close(17)
			if (ier==0) exit
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
		end do
		if (ier/=0) then
			print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
			print *
			stop
		end if
	else if (iCalculate<0) then
		open(17,file=fileName_ShapeFn)
		write(17,'(A22,1000(A1,A25))') 'theta', (tab,trim(header(i)),i=1,ncycles_DCS_max(0))
		do n=1,npoints
			write(17,'(F22.17,1p,1000(A1,E25.17))') theta_deg(n), (tab,dcs(i,n,0)/dcs(i,0,0),i=1,ncycles_DCS(n,0))
		end do
		close(17)
	end if
	call SaveCurTime()
	print '(''CS ='',1pE25.17,'',  DCS integral ='',E25.17,'',  rel. diff. ='',E15.7)', dcs(ncycles_DCS(0,0),0,0), DCS_integral(0), DCS_integral(0)/dcs(ncycles_DCS(0,0),0,0)-1d0
	call AdjustStartTime()
	if (trim(prefix)/='.') then
		fn=trim(prefix2)//'DCS1'//trim(suffix)//trim(suffix2_DCS)//'.txt'
	else
		fn=trim(prefix2)//'DCS1'//trim(suffix2_DCS)//'.txt'
	end if
	do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
		ier=0
		inquire(FILE=fn,EXIST=exists)
		if (exists) ier=unlink(fn)
		if (ier==0) open(11,file=fn,iostat=ier)
		if (ier/=0) then
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		write(11,'(A22,A1,A25)',iostat=ier) 'theta', tab,'DCS'
		if (ier/=0) then
			close(11)
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		do n=1,npoints
			write(11,'(F22.17,A1,1pE25.17)',iostat=ier) theta_deg(n), tab,dcs(ncycles_DCS(n,0),n,0)
			if (ier/=0) exit
		end do
		close(11)
		if (ier==0) exit
		call WriteErrorMessage(fn,k,nWriteAttempts_max)
	end do
	if (ier/=0) then
		call SaveCurTime()
		print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
		print *
		call AdjustStartTime()
	end if
	if (trim(prefix)/='.') then
		fn=trim(prefix2)//'ShapeFn1'//trim(suffix)//trim(suffix2_DCS)//'.txt'
	else
		fn=trim(prefix2)//'ShapeFn1'//trim(suffix2_DCS)//'.txt'
	end if
	do k=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
		ier=0
		inquire(FILE=fn,EXIST=exists)
		if (exists) ier=unlink(fn)
		if (ier==0) open(13,file=fn,iostat=ier)
		if (ier/=0) then
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		write(13,'(A22,A1,A25)',iostat=ier) 'theta', tab,'ShapeFn'
		if (ier/=0) then
			close(13)
			call WriteErrorMessage(fn,k,nWriteAttempts_max)
			cycle
		end if
		do n=1,npoints
			write(13,'(F22.17,A1,1pE25.17)',iostat=ier) theta_deg(n), tab,dcs(ncycles_DCS(n,0),n,0)/dcs(ncycles_DCS(0,0),0,0)
			if (ier/=0) exit
		end do
		close(13)
		if (ier==0) exit
		call WriteErrorMessage(fn,k,nWriteAttempts_max)
	end do
	if (ier/=0) then
		call SaveCurTime()
		print '(''An error occurred in BREMSSTRAHLUNG when attempting to write to the file "'',A,''".'')', trim(fn)
		print *
		call AdjustStartTime()
	end if
else
	call SaveCurTime()
	print '(''CS ='',1pE25.17)', dcs(ncycles_DCS(0,0),0,0)
	call AdjustStartTime()
end if
call SaveCurTime()
print *
call AdjustStartTime()

close(97)
ier=unlink(write_lock_fn)

if (del_S_int) call Delete_S_int(iZ,T,Ep0,prefix,suffix)
if (alt/=0.and.del_S_int_plus) then
	suffix_plus=trim(suffix)//'+'
	call Delete_S_int(iZ,T,Ep0,prefix,suffix_plus)
end if


call GetElapsedTime(1,elapsed,elapsed_CPU)
call SaveCurTime()
if (totalTime<0.05d0.and.elapsed>=10d0*totalTime) then
	print '(''Subroutine BREMSSTRAHLUNG: elapsed time ='',F10.1,'' s'')', elapsed
else
	print '(''Subroutine BREMSSTRAHLUNG: elapsed time ='',F10.1,'' s (total time = '',F10.1,'' s)'')', elapsed, totalTime+elapsed
end if
print *
call AdjustStartTime()
totalTime=totalTime+elapsed

return
end

subroutine kl_change(k12ratio,Kmax,lmax,ncycles,sz,nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
implicit none
integer k12ratio,Kmax(2),lmax,ncycles,sz,nbp,k2_breakpoint(sz),k2_step_first,k2_step_last,Kmax2_old,i
logical k2_used(-sz:sz),change
change=.false.
if (k12ratio*Kmax(2)>Kmax(1)) then
	Kmax2_old=Kmax(2)
	Kmax(2)=Kmax(1)/k12ratio
	if (Kmax(2)<2) then
		print '(A)', 'Error in BREMSSTRAHLUNG: the value of k12ratio is too large.'
		print *
		stop
	end if
	if (nbp>0) then
		call k2bp_change(sz,Kmax(2),nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
	else
		do i=-Kmax2_old,-Kmax(2)-1
			k2_used(i)=.false.
		end do
		do i=Kmax(2)+1,Kmax2_old
			k2_used(i)=.false.
		end do
	end if
	call SaveCurTime()
	print '(A,i4,A)', 'Warning: Kmax2 will be reduced to Kmax1/k12ratio =',Kmax(2),'.'
	call AdjustStartTime()
	change=.true.
end if
if (k12ratio*Kmax(2)<Kmax(1)) then
	Kmax(1)=k12ratio*Kmax(2)
	call SaveCurTime()
	print '(A,i4,A)', 'Warning: Kmax1 will be reduced to k12ratio*Kmax2 =',Kmax(1),'.'
	call AdjustStartTime()
	change=.true.
end if
if (lmax>Kmax(1)+Kmax(2)) then
	lmax=Kmax(1)+Kmax(2)
	call SaveCurTime()
	print '(A,i4,A)', 'Warning: lmax will be reduced to Kmax1+Kmax2 =',lmax,'.'
	call AdjustStartTime()
	change=.true.
end if
call SaveCurTime()
if (change) print *
call AdjustStartTime()
ncycles=min(Kmax(1),Kmax(2))
if (ncycles<2) then
	print '(A)', 'Error in BREMSSTRAHLUNG: either Kmax1 or Kmax2 is too small.'
	print *
	stop
end if
return
end

subroutine k2bp_change(sz,Kmax2,nbp,k2_breakpoint,k2_used,k2_step_first,k2_step_last)
implicit none
integer sz,Kmax2,nbp,k2_breakpoint(sz),k2_step_first,k2_step_last,ibp,k2
logical k2_used(-sz:sz)
if (nbp<=0) return
do ibp=nbp,2,-1
	if (k2_breakpoint(ibp)<=Kmax2) exit
	k2_used(k2_breakpoint(ibp))=.false.
	k2_used(-k2_breakpoint(ibp))=.false.
end do
if (Kmax2>=k2_breakpoint(2)) then
	nbp=ibp
	Kmax2=k2_breakpoint(nbp)
	k2_step_last=Kmax2-k2_breakpoint(nbp-1)
else
	nbp=0
	if (Kmax2>k2_breakpoint(1)) then
		Kmax2=k2_breakpoint(1)
	else
		do k2=k2_breakpoint(1),Kmax2+1,-1
			k2_used(k2)=.false.
			k2_used(-k2)=.false.
		end do
	end if
	k2_breakpoint(1)=0
	k2_step_first=0
	k2_step_last=0
end if
return
end

function C(isign,k,m)
implicit none
double precision C,m,j
integer isign,k
j=iabs(k)-0.5d0
if (abs(m)>j+1d-3) then
	C=0d0
	return
end if
if (isign==-1) then
	C=dsqrt((k+m+0.5d0)/(2*k+1))
else if (k>0) then
	C=-dsqrt((k-m+0.5d0)/(2*k+1))
else
	C=dsqrt((k-m+0.5d0)/(2*k+1))
end if
return
end

function P(isign,m,l2,l1,l,FL,sz,sz1,sz2)
use mpmodule
implicit none
double precision P,m
integer sz,sz1,sz2
DOUBLE PRECISION FL(4*sz+2),F3J,F3J_QP_MP,elapsed,elapsed_CPU,tmpVal
double precision, allocatable, save :: coefs_3j(:)
double precision, allocatable :: tmp(:)
integer isign,l2,l1,l,ier,n_old,ma,l2_start,l2_end,unlink,system,precision_level,precision_level_max,precision_level_min
character(256) fileName,lock_fileName,dir
character(256), save :: fileName_prev=''

integer size,ftell,size_correct,size_oldVer,m_1,pos_1,pos_2,i,j
integer l2a,l2b,l1a,l1b,l1b_max,la,kmax_3j,kmax_3j_2,update_3j_start,update_3j_end,update_3j_format,only_3j,sz0
parameter(sz0=5000)
integer(8) n_coefs_3j,n_coefs_3j_1,pos_correction_3j(0:sz0),N_3j
logical exists,available_3j(0:sz0),skip

double precision :: msg_interval=1d-3,msg_next,msg_factor,timeOfCall,msg_time=1d1

COMMON/N3j/ n_coefs_3j,kmax_3j,available_3j,pos_correction_3j,dir,kmax_3j_2,update_3j_start,update_3j_end,update_3j_format,only_3j

if (sz0<sz) then
	print *, 'Coding error in BREMSSTRAHLUNG: Parameter sz0 of function P is less than the value of formal parameter sz.'
	print *
	stop
end if

P=0d0
if (l2<0) then
	if (allocated(coefs_3j)) deallocate(coefs_3j)
	return
end if

if (only_3j==0) then
	m_1=idnint(m-isign*0.5d0)
	if (iabs(m_1)>min(l2,l1).or.l<iabs(l2-l1).or.l>l2+l1) return
	if (l2>=l1) then
		l2a=l2
		l1a=l1
	else
		l2a=l1
		l1a=l2
	end if
else
	l2a=l2
end if
if (.not.available_3j(l2a)) then ! load or calculate the 3j coefficients
	n_old=n_coefs_3j
	if (l2a<=kmax_3j) then
		if (2*kmax_3j<=sz1) then
			n_coefs_3j=int8((kmax_3j**2/3d0)*(kmax_3j**2/4d0)+2d0/3d0*kmax_3j*kmax_3j**2+23d0/12d0*kmax_3j**2+7d0/3d0*kmax_3j+1.01d0)
		else if (kmax_3j<sz1-sz2) then
			n_coefs_3j=N_3j(kmax_3j,sz1-kmax_3j,sz1)+sz1-kmax_3j+1
		else
			n_coefs_3j=N_3j(kmax_3j,sz2,kmax_3j+sz2)+sz2+1
		end if
		l2_start=0
		l2_end=kmax_3j
		do i=0,kmax_3j
			pos_correction_3j(i)=n_old
		end do
	else
		if (2*l2a<=sz1) then
			n_coefs_3j=int8((l2a**2/3d0)*(l2a**2/4d0)+2d0/3d0*l2a*l2a**2+23d0/12d0*l2a**2+7d0/3d0*l2a+1.01d0)
		else if (l2a<sz1-sz2) then
			n_coefs_3j=N_3j(l2a,sz1-l2a,sz1)+sz1-l2a+1
		else
			n_coefs_3j=N_3j(l2a,sz2,l2a+sz2)+sz2+1
		end if
		l2b=l2a-1
		n_coefs_3j_1=int8((l2b**2/3d0)*(l2b**2/4d0)+2d0/3d0*l2b*l2b**2+23d0/12d0*l2b**2+7d0/3d0*l2b+1.01d0)
		size_correct=(n_coefs_3j-n_coefs_3j_1)*8
		l2_start=l2a
		l2_end=l2a
		pos_correction_3j(l2a)=n_old-n_coefs_3j_1
	end if
	n_coefs_3j=n_coefs_3j+pos_correction_3j(l2a)
	if (n_coefs_3j>int8(4d9)) stop 'Memory allocation error in BREMSSTRAHLUNG (the number of 3j coefficients stored in memory is too large)'
	i=n_coefs_3j
	if (n_old==0) then
		allocate(coefs_3j(0:i-1),stat=ier)
		if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "coefs_3j")'
	else
		allocate(tmp(0:i-1),stat=ier)
		if (ier/=0) stop 'Memory allocation error in BREMSSTRAHLUNG (array "tmp")'
		tmp(0:n_old-1)=coefs_3j
		call move_alloc(tmp,coefs_3j)
	end if
	if (l2a>kmax_3j.and.l2a<=kmax_3j_2) then
		if (l2a<100) then
			write(fileName,'(A,''/3j_'',I2,''.dat'')') trim(dir),l2a
			write(lock_fileName,'(A,''/lock_'',I2,''.dat'')') trim(dir),l2a
		else if (l2a<1000) then
			write(fileName,'(A,''/3j_'',I3,''.dat'')') trim(dir),l2a
			write(lock_fileName,'(A,''/lock_'',I3,''.dat'')') trim(dir),l2a
		else
			write(fileName,'(A,''/3j_'',I4,''.dat'')') trim(dir),l2a
			write(lock_fileName,'(A,''/lock_'',I4,''.dat'')') trim(dir),l2a
		end if
		open(10,file=fileName,form='UNFORMATTED',access='STREAM',position='APPEND',iostat=ier)
		if (ier==0) then
			size=ftell(10)
			if (size==size_correct) then
				rewind(10)
				j=n_coefs_3j
				read(10,iostat=ier) (coefs_3j(i),i=n_old,j-1)
				if (ier==0) then
					close(10)
					available_3j(l2a)=.true.
					if (fileName/=fileName_prev) then
						call GetElapsedTime(2,elapsed,elapsed_CPU)
						call SaveCurTime()
						print '(F10.1,'' s:  3j coefficients loaded from file '',A)', elapsed, trim(fileName)
						call AdjustStartTime()
						fileName_prev=fileName
					end if
					goto 1
				end if
			else if (size/=0) then
				call GetElapsedTime(2,elapsed,elapsed_CPU)
				if (l2a<=500) then
					size_oldVer=int8(2d0/3d0*l2a*l2a**2+2.5d0*l2a**2+17d0/6d0*l2a+1.01d0)*8
					if (size==size_oldVer) then
						call SaveCurTime()
						print '(F10.1,'' s:  Incorrect size of the file "'',A,''". This file appears to be created with a version of BREMS older than v1.5.6.0.'')', elapsed, trim(fileName)
						call AdjustStartTime()
						if (l2a<update_3j_start.or.l2a>update_3j_end) then
							call SaveCurTime()
							if (update_3j_format==0) then
								print '(A)', 'The 3j coefficients will be loaded from the existing file, and it will not be modified.'
							else
								print '(A)', 'The 3j coefficients will be loaded from the existing file, and it will be updated by removing the redundant 3j coefficients.'
							end if
							call AdjustStartTime()
							rewind(10)
							i=n_old
							l2b=l2a
							do l1b=0,l2b
								skip=.false.
								do la=l2b-l1b,l2b+l1b
									if (.not.skip) then
										read(10,iostat=ier) (coefs_3j(j),j=i,i+l1b)
										i=i+l1b+1
									else
										read(10,iostat=ier) (tmpVal,j=0,l1b)
									end if
									if (ier/=0) exit
									skip=.not.skip
								end do
								if (la<=l2b+l1b) exit
							end do
							if (l1b>l2b) then
								if (fileName/=fileName_prev) then
									call GetElapsedTime(2,elapsed,elapsed_CPU)
									call SaveCurTime()
									print '(F10.1,'' s:  3j coefficients loaded from file '',A)', elapsed, trim(fileName)
									call AdjustStartTime()
									fileName_prev=fileName
								end if
								available_3j(l2a)=.true.
								close(10)
								if (update_3j_format==0) goto 1
								ier=0
								inquire(file=lock_fileName,EXIST=exists)
								if (exists) ier=unlink(lock_fileName)
								if (ier==0) open(99,file=lock_fileName,status='NEW',iostat=ier)
								if (ier==0) then
									open(10,file=fileName,form='UNFORMATTED',access='STREAM',status='REPLACE',iostat=ier)
									if (ier/=0) then
										close(99)
										j=unlink(lock_fileName)
									end if
								end if
								if (ier==0) then ! a new file has been opened successfully
									write(10,iostat=ier) (coefs_3j(j),j=n_old,i-1)
									close(10)
									close(99)
									ier=unlink(lock_fileName)
								end if
								goto 1
							end if
						end if
					else
						call SaveCurTime()
						print '(F10.1,'' s:  Incorrect size of the file "'',A,''".'')', elapsed, trim(fileName)
						call AdjustStartTime()
					end if
				else
					call SaveCurTime()
					print '(F10.1,'' s:  Incorrect size of the file "'',A,''".'')', elapsed, trim(fileName)
					call AdjustStartTime()
				end if
			end if
			close(10)
		else
			size=0
			ier=system('mkdir '//trim(dir))
		end if
		ier=0
		inquire(file=lock_fileName,EXIST=exists)
		if (exists) ier=unlink(lock_fileName)
		if (ier==0) open(99,file=lock_fileName,status='NEW',iostat=ier)
		if (ier==0) then
			open(10,file=fileName,form='UNFORMATTED',access='STREAM',status='REPLACE',iostat=ier)
			if (ier/=0) then
				close(99)
				j=unlink(lock_fileName)
			end if
		end if
		if (size==size_correct.or.size==0) then
			call GetElapsedTime(2,elapsed,elapsed_CPU)
			call SaveCurTime()
			print '(F10.1,'' s:  An error occurred in BREMSSTRAHLUNG while reading the 3j coefficients from file '',A)', elapsed, trim(fileName)
			call AdjustStartTime()
		end if
		call SaveCurTime()
		if (ier==0) then
			print '(A)', 'The 3j coefficients will be recalculated and an attempt will be made to recreate the file. '
		else if (only_3j==0) then
			print '(A)', 'The 3j coefficients will be recalculated. '
		else
			call AdjustStartTime()
			return
		end if
		call AdjustStartTime()
	end if
	precision_level=15
	precision_level_min=15
	precision_level_max=14
	i=n_old
	print '(''Number of 3j coefficients ='',I10)', n_coefs_3j-n_old
	msg_next=0d0
	msg_factor=1d0/dble(n_coefs_3j-n_old)
	call SetStartTime(4)
	timeOfCall=0d0
	do l2b=l2_start,l2_end
		available_3j(l2b)=.true.
		if (l2b<sz1-sz2) then
			l1b_max=min0(l2b,sz1-l2b)
		else
			l1b_max=sz2
		end if
		do l1b=0,l1b_max
			do la=l2b-l1b,l2b+l1b,2
				do ma=0,l1b
					if (l2b<=80.and.l1b<=80.and.la<=80) then ! use double precision
						coefs_3j(i)=F3J(2*l2b,2*l1b,2*la,-2*ma,2*ma,0,FL,sz,precision_level)
					else ! use quadruple or multiple precision
						coefs_3j(i)=F3J_QP_MP(2*l2b,2*l1b,2*la,-2*ma,2*ma,0,FL,sz,precision_level)
					end if
					if (precision_level>0.and.(coefs_3j(i)/=0d0.or.precision_level<=15)) then
						if (precision_level==1) stop 'Error in values of the angular momenta (subroutine BREMSSTRAHLUNG).'
						if (precision_level_min>precision_level_max) then
							precision_level_min=precision_level
							precision_level_max=precision_level
						else if (precision_level>precision_level_max) then
							precision_level_max=precision_level
						else if (precision_level<precision_level_min) then
							precision_level_min=precision_level
						end if
					end if
					i=i+1
					if (msg_factor*(i-n_old)>msg_next) then
						msg_next=msg_next+msg_interval
						call GetElapsedTime(4,elapsed,elapsed_CPU)
						if (elapsed_CPU-timeOfCall>=msg_time) then
							call SaveCurTime()
							print '(F10.1,'' s:'',F6.1,''% of 3j coefficients calculated.'')', elapsed, msg_factor*(i-n_old)*1d2
							call AdjustStartTime()
							timeOfCall=elapsed_CPU
						end if
					end if
				end do
			end do
		end do
		if (l2b>kmax_3j.and.l2b<=kmax_3j_2) then
			call SaveCurTime()
			print '(''Maximum precision level ='',I4,'' digits.'')', precision_level_max
			call AdjustStartTime()
		end if
	end do
	if (l2a>kmax_3j.and.l2a<=kmax_3j_2.and.ier==0) then ! a new file has been opened successfully
		j=n_coefs_3j
		write(10,iostat=ier) (coefs_3j(i),i=n_old,j-1)
		close(10)
		close(99)
		ier=unlink(lock_fileName)
	end if
end if
1 continue
if (only_3j/=0) return
pos_1=N_3j(l2a,l1a,l)+pos_correction_3j(l2a)
pos_2=pos_1+m_1
P=(-1)**((l2+l1+l)/2)*(2d0*l+1)*coefs_3j(pos_1)*coefs_3j(pos_2)
return
end

function N_3j(l2,l1,l) ! l2 >= l1, l2 - l1 <= l <= l2 + l1, mod(l1+l2+l,2) = 0, m = 0
implicit none
integer*8 N_3j
integer l2,l1,l,l2_1,l1_1
double precision a,b
l2_1=l2-1
a=(l2_1**2/3d0)*(l2_1**2/4d0)+2d0/3d0*l2_1*l2_1**2+23d0/12d0*l2_1**2+7d0/3d0*l2_1+1d0
l1_1=l1-1
b=l1_1**3/3d0+1.5d0*l1_1**2+13d0*l1_1/6d0+1d0
N_3j=int8(a+b+0.5d0*(l-l2+l1)*(l1+1)+0.01d0)
return
end

function Q(n,isign,m,k1,k2,l1,l2,eta)
implicit none
double precision Q,m,C
integer n,isign,k1,k2,l1,l2,eta
if (n==1) then
	Q=eta*(-1)**idnint(m-isign*0.5d0)*dsqrt((2d0*l2+1)*(2d0*l1+1))*C(isign,-k2,m)*C(-isign,k1,m-isign)
else
	Q=-eta*(-1)**idnint(m-isign*0.5d0)*dsqrt((2d0*l2+1)*(2d0*l1+1))*C(isign,k2,m)*C(-isign,-k1,m-isign)
end if
return
end

subroutine Rfact(isign,k1,k2,m,Kmin,Kmax,kmin1,kmin2,lmax2,lmax_test,sz,sz1,sz2,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,&
	pos1,pos2,S1,S2,S1_mod,S2_mod,test,R,FL)
implicit none
integer sz,sz1,sz2
integer Kmin(2),Kmax(2),kmin1,kmin2,lmax2,lmax_test,test,pos
double precision m,sum(0:2),P,P_factor,Q,Q_factor,R(0:test)
integer isign,k1,k2,l1,l2,eta1,eta2,l1prime,l2prime,l
integer iS1_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS1_lmax(kmin1:Kmax(1),kmin2:Kmax(2)),pos1(kmin1:Kmax(1),kmin2:Kmax(2))
integer iS2_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS2_lmax(kmin1:Kmax(1),kmin2:Kmax(2)),pos2(kmin1:Kmax(1),kmin2:Kmax(2))
double precision S1(*), S2(*)
double precision S1_mod(*), S2_mod(*)
double precision FL(4*sz+2)

if (k1>0) then
	l1=k1
	eta1=-1
else
	l1=-k1-1
	eta1=1
end if
l1prime=l1+eta1
if (k2>0) then
	l2=k2
	eta2=-1
else
	l2=-k2-1
	eta2=1
end if
l2prime=l2+eta2
R=0d0
sum=0d0
pos=pos1(k1,k2)
do l=iS1_lmin(k1,k2),iS1_lmax(k1,k2),2
	if (l>lmax2) exit
	P_factor=P(isign,m,l2prime,l1,l,FL,sz,sz1,sz2)
	sum(0)=sum(0)+P_factor*S1(pos)
	if (test/=0) then
		sum(1)=sum(1)+P_factor*S1_mod(pos)
		if (l<=lmax_test) sum(2)=sum(2)+P_factor*S1(pos)
	end if
	pos=pos+1
end do
if (sum(0)/=0d0.or.sum(1)/=0d0.or.sum(2)/=0d0) then
	Q_factor=Q(1,isign,m,k1,k2,l1,l2prime,eta2)
	do l=0,test
		R(l)=Q_factor*sum(l)
	end do
end if
sum=0d0
pos=pos2(k1,k2)
do l=iS2_lmin(k1,k2),iS2_lmax(k1,k2),2
	if (l>lmax2) exit
	P_factor=P(isign,m,l2,l1prime,l,FL,sz,sz1,sz2)
	sum(0)=sum(0)+P_factor*S2(pos)
	if (test/=0) then
		sum(1)=sum(1)+P_factor*S2_mod(pos)
		if (l<=lmax_test) sum(2)=sum(2)+P_factor*S2(pos)
	end if
	pos=pos+1
end do
if (sum(0)/=0d0.or.sum(1)/=0d0.or.sum(2)/=0d0) then
	Q_factor=Q(2,isign,m,k1,k2,l1prime,l2,eta1)
	do l=0,test
		R(l)=R(l)+Q_factor*sum(l)
	end do
end if
return
end

subroutine SphericalHarmonics(x0,Y,sz,m_max0,n_l_m,i_l_m_all)
! Y(i_l_m_all(l)+m) are the values of the preexponential factors of the spherical harmonic at the argument value x >= 0.
use mpmodule
implicit none
integer sz,m_max0,m_max,m_max1,m_max2,n_l_m,i_l_m_all(0:*),i_l,l,m,sig,count,count_0,count_max
data count_max/3/
double precision x0,Y(0:n_l_m),Y_abs,Y_abs_prev
type (mp_real) x,x2,P(0:sz,-2:0),fact,fact2
type (mp_real) zero,half,one,two,four
call mpsetprec(50)
zero=MPREAL('0.d0')
half=MPREAL('0.5d0')
one=MPREAL('1.d0')
two=MPREAL('2.d0')
four=MPREAL('4.d0')
x=MPREALD(x0)
if (x<one) x2=sqrt(one-x*x)
do l=0,sz
	m_max=min0(l,m_max0)
	m_max1=min0(l-1,m_max0)
	m_max2=min0(l-2,m_max0)
	! Calculate the associated Legendre polynomials:
	if (l>=2) P(0:l,-2)=P(0:l,-1) ! polynomials corresponding to l-2
	if (l>=1) P(0:l,-1)=P(0:l,0) ! polynomials corresponding to l-1
	if (l==0) then
		P(0,0)=one
	else if (x>=one) then
		P(0,0)=one
		do m=1,m_max
			P(m,0)=zero
		end do
	else
		fact=two*l-one
		do m=0,m_max2
			P(m,0)=(fact*x*P(m,-1)-(-one+l+m)*P(m,-2))/(l-m)
		end do
		P(l-1,0)=x*fact*P(l-1,-1) ! m=l-1
		P(l,0)=-fact*x2*P(l-1,-1) ! m=l
	end if
	! Calculate the preexponential factors of the spherical harmonics:
	fact=sqrt((two*l+one)/(four*MPPI()))
	i_l=i_l_m_all(l)
	Y(i_l)=fact*P(0,0)
	Y_abs_prev=dabs(Y(i_l))
	count=0
	count_0=0
	fact2=one
	sig=-1
	do m=1,m_max
		if (count_0==count_max) then
			Y(i_l+m)=0d0
			Y(i_l-m)=0d0
			cycle
		end if
		fact2=fact2*sqrt((l-m+one)*(l+m))
		Y(i_l+m)=fact*P(m,0)/fact2
		Y_abs=dabs(Y(i_l+m))
		if (Y_abs<Y_abs_prev) then
			count=count+1
			if (Y_abs==0d0) count_0=1
		else if (Y_abs==Y_abs_prev) then
			if (Y_abs==0d0.and.count>=count_max) count_0=count_0+1
		else
			count=0
			count_0=0
		end if
		Y(i_l-m)=Y(i_l+m)
		if (sig<0) Y(i_l+m)=-Y(i_l+m)
		sig=-sig
		Y_abs_prev=Y_abs
	end do
end do
end
