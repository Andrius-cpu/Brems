!****************************************************************************
!
! Copyright (C) 2017 - 2024 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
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

integer sz,sz1,sz2,sz_default_non_tip,sz_default_tip,sz_default,nAliases,nParms,nPrm,parmNum(4),n_T1_bp1,n_T1_bp,n_Ep_T1_bp
parameter (sz=2000,sz1=1000,sz2=200,sz_default_non_tip=500,sz_default_tip=1000,nParms=45,nAliases=9,n_T1_bp1=5,n_T1_bp=8,n_Ep_T1_bp=4)
character(256) buffer,prefix,suffix,prefix_t,fileName0,fileName_t,c,source_name,FileNameRoot
logical isAbs_K(2),testRun,asymp,numericalIntegralsOnly,errorsAvailable,create_t_file,exists,display_S_integrals
double precision Z,T(2),Ep,photon_energy,lmax_MP_ratio,de_0,de,delta(2,-sz:sz),delta_test(2,-sz:sz),delta_range(2,-sz:sz),A_0,A(2,-sz:sz),A_test(2,-sz:sz),A_range(2,-sz:sz),r_original,r,Q(2),err_Z,err_E,err_Ep,err_R,err_ion,err_Rn,R_atom_prev,R_atom_delta_prev,T1_Kmax_mode_thr,tip_thr,Zi,ion
integer Kmin(2),Kmax(2),Kmax_0(2),Kmax1_0,Kmax2_0,lmax_0,isAbs0_K(2),kmin1,kmin1_0,kmin2,kmin2_0,lmax_MP_tmp,lmin,lmax,lmax0,lmax_max,lmax_MP,lmin_1,lmax_1,lmin_2,lmax_2,k12ratio,k12ratio_0,nS1,nS2,nIntegrals,ier,iZ,i,j,i1,i2,j1,j2,Kmax2_test,iargc,nargs,iarg,IV,n_
integer S_data,Kmax1_min_plus,Kmax1_max_plus
double precision T1_Kmax_mode_thr_plus(0:2)
integer k1_out,k2_out,kmax1_file,kmax2_file,lmax_file,err_IV,err_nucl,k,m,ftell,iDelta,version_abs,first,last,check,nFiles
double precision, allocatable :: S1(:),S2(:),S1_test(:),S2_test(:),S1_err(:),S2_err(:)
integer, allocatable :: iS1_lmin(:,:),iS2_lmin(:,:),iS1_lmax(:,:),iS2_lmax(:,:),pos1(:,:),pos2(:,:)
integer index_min_max(2,2,3) ! first index - S1 or S2, second index - min or max, third index - k1, k2 or l
double precision S_min_max(2,2) ! the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
double precision error_min_max(2,2) ! errors of the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
integer k1,k2,l,la,na,n,nmax,k_start,Z_def,accuracy_level,al,pos0,pos,pos_2
integer(2) ver,i_isAbs_K
integer :: IV0=0,nterms_max=0,nterms_max_J=0,nterms3_max=0,Jtest_interval=0,Jtest_period=0,iExact=0,ndp=0,n_digits=0,nPoints=0,method=0,j_QP=0,iTestRun=0
integer i_fact,num,parm_aliasNum(nParms),alias_parmNum(4,nAliases)
double precision ZA,E(2),p(3),y,gam,gy_arg,eta,delta00,delta0(2,-sz:sz),Ep_T1_ratio,d,tm_n,tm_a,tm_t,phase_corr(2)
complex*16 gy,gy_log,aux,exp_ieta,normFact,CLOGAM
integer maxInputFiles
parameter(maxInputFiles=10)
character(256) inputFileName(maxInputFiles)
integer nInputFiles,curInputFile
double precision :: emc2=0.5109989461d0,p21ratio,pi=3.1415926535897932384626433832795d0,alpha=0.00729735256843177932505765924685d0,pi05
character(30) parmNames(nParms)
data parmNames/'Z','T1','T2','Ep','IV','Zi',   'T1_Kmax_mode_thr','tip_thr',   'S_data','T1_Kmax_mode_thr0+','T1_Kmax_mode_thr1+','T1_Kmax_mode_thr2+','Kmax1_min+','Kmax1_max+',   'Kmin1','Kmax1','isAbs_K1',   'Kmin2','Kmax2','isAbs_K2',&
	'k12ratio',   'k2_breakpoint1','k2_step_first','k2_step_last',   'lmin','lmax','lmax_MP','lmax_MP_ratio',   'l_interp1','l_step_incr','l_step_max','l_k2_thr',   'iDelta',&
	'k1','k2',   'prefix','suffix',   'prefix_t',  'Z_def','accuracy_level',   '_n',   'first','last',   'check',   'in'/
character(30) aliases(5,nAliases)
data aliases/&
	'Kmin',		'Kmin1','Kmin2','','',&
	'Kmax',		'Kmax1','Kmax2','','',&
	'K1',		'Kmin1','Kmax1','','',&
	'K2',		'Kmin2','Kmax2','','',&
	'Km',		'Kmin1','Kmax1','Kmin2','Kmax2',&
	'isAbs_K',	'isAbs_K1','isAbs_K2','','',&
	'k2_step',	'k2_step_first','k2_step_last','','',&
	'l',		'lmin','lmax','','',&
	'lm',		'lmax','lmax_MP','',''/
integer parmTypes(nParms) ! types of the parameters (2 - double precision, 1 - integer, 0 - character*256)
data parmTypes/2,2,2,2,1,2,   2,2,   1,2,2,2,1,1,   1,1,1,   1,1,1,&
			   1,   1,1,1,   1,1,1,2,   1,1,1,1,   1,&
			   1,1,   0,0,  0,   1,1,   1,   1,1,   1,   0/
logical parmSpecified_cmdLine(nParms),parmSpecified(nParms),aliasSpecified_cmdLine(nAliases),aliasSpecified(nAliases)
double precision Z_file,T_file(2),Ep0,ion_file,nmult_ratio,pr_transition,step_init,pr_incr_init,r_incr_max_init,pr_Bessel,&
	tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,Q_last_init,tol_test_a,&
	factor(200),expn(200),rmin,rmax,mass,Rn,lred_Rn_thr,Rn_max,Rc
data Z_file,T_file(1:2),Ep0,ion_file,nmult_ratio,pr_transition,step_init,pr_incr_init,r_incr_max_init,pr_Bessel,&
	tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,Q_last_init,tol_test_a,&
	factor,expn,rmin,rmax,mass,Rn,lred_Rn_thr,Rn_max,Rc/22*0d0,200*0d0,200*0d0,7*0d0/
integer :: program_version_n=0,program_version_a=0,Kmin_file(2),Kmax_file(2),k2_breakpoint_file(sz),nk2_bp_file,lmin_1_file=0,lmax_1_file=0,lmin_2_file=0,lmax_2_file=0,&
	l_interp1_file=0,l_step_incr_file=0,l_step_max_file=0,l_k2_thr_file=0,V_parms=0,appr=0,nbp=0,V_scr_0=0,nuclear_model=0,Rn_grid=0
integer(8) :: program_timestamp_n=0,program_timestamp_a=0,S_int_timestamp=0,remainder
integer part(6)
integer nk2_bp,nexp,k2_breakpoint(sz),k2_step_first,k2_step_last,l_interp1,l_step_incr,l_step_max,l_k2_thr,nIntegrals_nonInterp,nIntegrals_missing
integer nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear
integer nLinear_tmp,k1abs_linear_min_tmp,k2abs_linear_min_tmp,l_linear_min_tmp,k1_linear_tmp,k2_linear_tmp,l_linear_tmp
double precision k2_step,k2_step_incr,k2_breakpoint_cur
logical :: isAbs_K_file(2),k2_used(-sz:sz),is_comment,Kmax_specified(2),S_data_specified=.false.,fittingPossible
integer(2) :: version_max=27,version
double precision maxRelErr_a,T1_bp(n_T1_bp),Ep_T1_bp(n_Ep_T1_bp),lmax_MP_ratio0,lmax_MP_ratio_max,kmax_fact
data T1_bp/1d-5,1d-4,1d-3,1d-2,1d-1,1d0,3d0,1d1/,Ep_T1_bp/0d0,1d-1,4d-1,0.95d0/
double precision Ep_T1_coef,T1_coef,T2_coef,Kmax_1,Kmax_2,Kmax_3,diff,Compton,S_out,S2_out
data Compton/386.1592679588d0/
integer(2), allocatable :: la1(:),la2(:),nla1(:,:),nla2(:,:)
integer nS12(2)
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

double precision, allocatable :: S1_tmp(:),S2_tmp(:),S1_test_tmp(:),S2_test_tmp(:),S1_err_tmp(:),S2_err_tmp(:)
integer(1), allocatable :: defined1(:),defined2(:)
double precision :: maxAbsDiff=0d0,maxRelDiff=0d0,relDiff_maxAbsDiff=0d0,absDiff_maxRelDiff=0d0,diff_tmp,rel_diff_tmp
integer :: k1_maxAbsDiff=0,k2_maxAbsDiff=0,l_maxAbsDiff=-1,k1_maxRelDiff=0,k2_maxRelDiff=0,l_maxRelDiff=-1

pi05=0.5d0*pi

print *

call mpsetprec(1000)

kmax_default_MeV_max=kmax_default_MeV(1,n_T1_bp-n_T1_bp1+1,2)
kmax_default_MeV_0_max=kmax_default_MeV_0(n_T1_bp-n_T1_bp1+1,2)

parmSpecified_cmdLine=.false.
parmSpecified=.false.
aliasSpecified_cmdLine=.false.
aliasSpecified=.false.
call CheckParmNames(nParms,parmNames,parmTypes,nAliases,aliases,parm_aliasNum,alias_parmNum)

Z=-1d0 ! The atomic number must be specified by the user
T(1)=-1d0 ! The kinetic energy of the incident electron must be specified by the user
T(2)=-2d0 ! Either the final kinetic energy of the electron T(2) or the photon energy Ep must be specified by the user
Ep=-2d0 ! Either the final kinetic energy of the electron T(2) or the photon energy Ep must be specified by the user
IV=0 ! if not specified by the user, will be set to the default value
Zi=0d0

T1_Kmax_mode_thr=1d1
tip_thr=0.1d0
!tip_thr=0.07d0
!tip_thr=0.03d0

S_data=1
T1_Kmax_mode_thr_plus(0)=1d0
T1_Kmax_mode_thr_plus(1)=10d0
T1_Kmax_mode_thr_plus(2)=85d0
Kmax1_min_plus=500
Kmax1_max_plus=2000

Kmin(1)=1
Kmax(1)=-sz-1 ! if not specified by the user, will be set to the default value
isAbs0_K(1)=-1 ! if not specified by the user, isAbs0_K(1) will be set to the default value
Kmin(2)=1
Kmax(2)=-sz-1 ! if not specified by the user, will be set to the default value
isAbs0_K(2)=-1 ! if not specified by the user, isAbs0_K(2) will be set to the default value
k12ratio=0 ! if not specified by the user, will be set to the default value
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

iDelta=1
k1_out=0
k2_out=0
prefix=''
suffix=''
create_t_file=.false.
Z_def=-1 ! if not specified by the user, will be set to the default value (when Z_def=0, it will be set equal to Z)
accuracy_level=0 ! if not specified by the user, will be set to the default value
n_=0
first=0
last=999
check=0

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
			if (d<=0d0) then
				write(6, '(''Error'',A,'': illegal value of the atomic number (Z must be positive).'')') trim(source_name)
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
		else if (num==6) then
			Zi=d
		else if (num==7) then
			T1_Kmax_mode_thr=d
		else if (num==8) then
			tip_thr=d
		else if (num==9) then
			if (i<1.or.i>3) then
				write(6, '(''Error'',A,'': an illegal value of S_data has been specified (allowed values are 1, 2, and 3).'')') trim(source_name)
				print *
				stop
			end if
			S_data=i
			S_data_specified=.true.
		else if (num==10) then
			T1_Kmax_mode_thr_plus(0)=d
		else if (num==11) then
			T1_Kmax_mode_thr_plus(1)=d
		else if (num==12) then
			T1_Kmax_mode_thr_plus(2)=d
		else if (num==13) then
			Kmax1_min_plus=i
		else if (num==14) then
			Kmax1_max_plus=i
		else if (num==15) then
			Kmin(1)=i
		else if (num==16) then
			if (i<-sz.or.i>sz) then
				write(6, '(''Error'',A,'': the absolute value of Kmax1 is too large.'')') trim(source_name)
				print *
				stop
			end if
			Kmax(1)=i
		else if (num==17) then
			if (i<0.or.i>1) then
				write(6, '(''Error'',A,'': isAbs_K1 must be 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			isAbs0_K(1)=i
			isAbs_K(1)=(i/=0)
		else if (num==18) then
			Kmin(2)=i
		else if (num==19) then
			if (i<-sz.or.i>sz) then
				write(6, '(''Error'',A,'': the absolute value of Kmax2 is too large.'')') trim(source_name)
				print *
				stop
			end if
			Kmax(2)=i
		else if (num==20) then
			if (i<0.or.i>1) then
				write(6, '(''Error'',A,'': isAbs_K2 must be 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			isAbs0_K(2)=i
			isAbs_K(2)=(i/=0)
		else if (num==21) then
			if (i<1) then
				write(6, '(''Error'',A,'': a zero or negative value of k12ratio has been specified.'')') trim(source_name)
				print *
				stop
			end if
			k12ratio=i
		else if (num==22) then
			if (i==1) then
				write(6, '(''Error'',A,'': the first breakpoint of k2 cannot be equal to 1.'')') trim(source_name)
				print *
				stop
			end if
			k2_breakpoint(1)=i
		else if (num==23) then
			if (i<0) then
				write(6, '(''Error'',A,'': the first increment of k2 cannot be negative.'')') trim(source_name)
				print *
				stop
			end if
			k2_step_first=i
		else if (num==24) then
			if (i<0) then
				write(6, '(''Error'',A,'': the last increment of k2 cannot be negative.'')') trim(source_name)
				print *
				stop
			end if
			k2_step_last=i
		else if (num==25) then
			lmin=i
		else if (num==26) then
			if (i<0) then
				write(6, '(''Error'',A,'': at least one of the three subscripts is out of range.'')') trim(source_name)
				print *
				stop
			end if
			lmax=i
		else if (num==27) then
			if (i<0) then
				write(6, '(''Error'',A,'': illegal value of lmax_MP (it must be non-negative).'')') trim(source_name)
				print *
				stop
			end if
			lmax_MP=i
		else if (num==28) then
			if (d<0d0) then
				write(6, '(''Error'',A,'': illegal value of lmax_MP_ratio (it must be non-negative).'')') trim(source_name)
				print *
				stop
			end if
			lmax_MP_ratio=d
		else if (num==29) then
			if (i<-1) then
				write(6, '(''Error'',A,'': illegal value of l_interp1 (it must be greater than -2).'')') trim(source_name)
				print *
				stop
			end if
			l_interp1=i
		else if (num==30) then
			if (i<1) then
				write(6, '(''Error'',A,'': illegal value of l_step_incr (it must be positive).'')') trim(source_name)
				print *
				stop
			end if
			l_step_incr=i
		else if (num==31) then
			if (i<1) then
				write(6, '(''Error'',A,'': illegal value of l_step_max (it must be positive).'')') trim(source_name)
				print *
				stop
			end if
			l_step_max=i
		else if (num==32) then
			if (i<0) then
				write(6, '(''Error'',A,'': illegal value of l_k2_thr (it cannot be negative).'')') trim(source_name)
				print *
				stop
			end if
			l_k2_thr=i
		else if (num==33) then
			if (i<0.or.i>1) then
				write(6, '(''Error'',A,'': iDelta must be equal to 0 or 1.'')') trim(source_name)
				print *
				stop
			end if
			iDelta=i
		else if (num==34) then
			k1_out=i
		else if (num==35) then
			k2_out=i
		else if (num==36) then
			prefix=c
		else if (num==37) then
			suffix=c
		else if (num==38) then
			prefix_t=c
			create_t_file=.true.
		else if (num==39) then
			if (i<0) then
				write(6, '(''Error'',A,'': a negative value of Z_def has been specified.'')') trim(source_name)
				print *
				stop
			end if
			Z_def=i
		else if (num==40) then
			if (i<-2.or.i>2) then
				write(6, '(''Error'',A,'': illegal value of accuracy_level (the accuracy level must be 0, +/-1 or +/-2).'')') trim(source_name)
				print *
				stop
			end if
			if (i/=0) accuracy_level=i
		else if (num==41) then
			if (i<0.or.i>2) then
				write(6, '(''Error'',A,'': illegal value of parameter "_n" (it must be 0, 1, or 2).'')') trim(source_name)
				print *
				stop
			end if
			n_=i
		else if (num==42) then
			if (i<0.or.i>999) then
				write(6, '(''Error'',A,'': illegal value of parameter "first" (it must be non-negative and less than 1000).'')') trim(source_name)
				print *
				stop
			end if
			first=i
		else if (num==43) then
			if (i<0.or.i>999) then
				write(6, '(''Error'',A,'': illegal value of parameter "last" (it must be non-negative and less than 1000).'')') trim(source_name)
				print *
				stop
			end if
			last=i
		else if (num==44) then
			if (i<0.or.i>1) then
				write(6, '(''Error'',A,'': illegal value of parameter "check" (it must be equal to 0 or 1).'')') trim(source_name)
				print *
				stop
			end if
			check=i

		else if (num==45) then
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

if (Z<=0d0) then
	print '(A)', 'Error: the atomic number (Z) has not been specified.'
	print *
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
	if (T(2)<0) T(2)=-T(2)*T(1)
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

if (IV<=0) IV=3
ion=Zi/dabs(Z)

if (first>last) then
	print '(A)', 'Error: parameter "first" cannot be greater than "last".'
	print *
	stop
end if

if (accuracy_level==0) then
	accuracy_level=1
	if (T(1)>=3d0+1d-12) accuracy_level=2
	print '(''accuracy_level ='',i5)', accuracy_level
end if

al=abs(accuracy_level)
if (accuracy_level<0) then
	write(6, '(''Accuracy level set to'',I2,''. Some control parameters will be reset (explicit specifications of those parameters will be ignored).'')') al
	if (Kmin(1)/=1) print '(''Kmin1 =         '',i5)', 1
	Kmin(1)=1
	Kmax(1)=-sz-1
	isAbs0_K(1)=-1
	if (Kmin(2)/=1) print '(''Kmin2 =         '',i5)', 1
	Kmin(2)=1
	Kmax(2)=-sz-1
	isAbs0_K(2)=-1
	k2_breakpoint(1)=1
	k2_step_first=-1
	k2_step_last=-1
	lmax=-1
	lmax_MP=-1
	lmax_MP_ratio=0d0
end if

iZ=idnint(Z)
if (Z_def==0.or.Z_def<0.and.T(1)<3d0+1d-12) then
	Z_def=iZ
else if (Z_def<0) then
	Z_def=max0(iZ,Z_plus)
	if (Z_def/=iZ) print '(''Z_def =         '',i5)', Z_def
end if
if (T(1)>3d0+1d-12) then
	kmax_default_MeV_plus=kmax_default_MeV_plus2
	kmax_default_MeV_0_plus=kmax_default_MeV_0_plus2
end if
do n=1,2
	do j=2,n_T1_bp-n_T1_bp1+1
		if (Z_def<Z_plus) kmax_default_MeV_0(j,n)=kmax_default_MeV_0(j,n)+idnint(kmax_default_MeV_0_plus*(1d0-dble(Z_def-1)/(Z_plus-1)))
		if (kmax_default_MeV_0(j,n)<=300) then
			kmax_default_MeV_0(j,n)=idnint(kmax_default_MeV_0(j,n)*0.2d0)*5
		else
			kmax_default_MeV_0(j,n)=idnint(kmax_default_MeV_0(j,n)*0.1d0)*10
		end if
		if (kmax_default_MeV_0(j,n)>kmax_default_MeV_0_max) kmax_default_MeV_0(j,n)=kmax_default_MeV_0_max
		do i=1,n_Ep_T1_bp
			if (Z_def<Z_plus) kmax_default_MeV(i,j,n)=kmax_default_MeV(i,j,n)+idnint(kmax_default_MeV_plus*(1d0-dble(Z_def-1)/(Z_plus-1)))
			if (kmax_default_MeV(i,j,n)<=300) then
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

p21ratio=dsqrt((T(2)/emc2+2d0)*T(2)/emc2)/dsqrt((T(1)/emc2+2d0)*T(1)/emc2)

if (T(2)/T(1)>tip_thr*(1d0+1d-14).or.T(1)<=T1_Kmax_mode_thr+1d-13) then
	sz_default=sz_default_non_tip
else if (T(1)<=3d0*T1_Kmax_mode_thr+1d-13) then
	sz_default=idnint((sz_default_non_tip+(sz_default_tip-sz_default_non_tip)/(2d0*T1_Kmax_mode_thr)*(T(1)-T1_Kmax_mode_thr))*0.1d0)*10
else
	sz_default=sz_default_tip
end if

Kmax2_0=Kmax(2)
do i=1,2
	Kmax_specified(i)=Kmax(i)>=-sz
	if (Kmax_specified(i).and.(i==1.or.k12ratio>0.or.Kmax_specified(1))) cycle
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
if (Kmax_specified(2).and.k12ratio<=0.and.(.not.Kmax_specified(1))) Kmax(2)=Kmax2_0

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
	print '(''k12ratio =      '',i5)', k12ratio
else if (Kmax_specified(1)) then
	print '(A)', 'Warning: parameter k12ratio will be ignored, because Kmax1 has been specified.'
end if

if (.not.Kmax_specified(1)) print '(''Kmax1 =         '',i5)', Kmax(1)
if (.not.Kmax_specified(2)) print '(''Kmax2 =         '',i5)', Kmax(2)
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

do i=1,2
	if (isAbs0_K(i)>=0) cycle
	isAbs0_K(i)=0
	if (Kmin(i)>0.and.Kmax(i)>0) isAbs0_K(i)=1
	isAbs_K(i)=(isAbs0_K(i)/=0)
	if (i==1) then
		print '(''isAbs_K1 =      '',i5)', isAbs0_K(i)
	else
		print '(''isAbs_K2 =      '',i5)', isAbs0_K(i)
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
	if (k2_breakpoint(1)/=i) print '(''k2_breakpoint1 ='',i5)', i
	k2_breakpoint(1)=i
end if
if (k2_breakpoint(1)==0) then
	j=0
	n=0
end if
if (k2_step_first<0.or.k2_breakpoint(1)==0) then
	if (k2_breakpoint(1)>1.and.k2_breakpoint(1)<Kmax(2).and.k2_step_first/=j) print '(''k2_step_first = '',i5)', j
	k2_step_first=j
end if
if (k2_step_last<0.or.k2_breakpoint(1)==0) then
	if (k2_breakpoint(1)>1.and.k2_breakpoint(1)<Kmax(2).and.k2_step_last/=n) print '(''k2_step_last =  '',i5)', n
	k2_step_last=n
end if

lmax0=lmax
lmax_max=max(iabs(Kmax(1)),iabs(Kmin(1)))+max(iabs(Kmax(2)),iabs(Kmin(2)))
if (max(iabs(Kmax(2)),iabs(Kmin(2)))>sz2.and.lmax_max>sz1) lmax_max=sz1
if (lmax<0) then
	if (T(1)<=T1_Kmax_mode_thr+1d-13.or.Ep==0d0) then
		lmax_0=max(iabs(Kmax1_0),iabs(Kmax(2)),iabs(Kmin(1)),iabs(Kmin(2)))
		if (al==2) lmax_0=lmax_0+idnint(0.25d0*min(max(iabs(Kmax1_0),iabs(Kmin(1))),max(iabs(Kmax(2)),iabs(Kmin(2)))))
		lmax=min(lmax_0,lmax_max)
	else
		lmax=lmax_max
	end if
	print '(''lmax =          '',i5)', lmax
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

if (Ep==0d0) then
	if (l_interp1<-1) l_interp1=-1
else
	lmax_MP_tmp=lmax_MP
	if (lmax_MP_ratio>0d0.and.lmax_MP_ratio<=1d0) then
		lmax_MP_tmp=idnint(lmin+(lmax-lmin)*lmax_MP_ratio)
		print '(''lmax_MP =       '',i5)', lmax_MP_tmp
	end if
	if (lmax_MP_tmp<lmin.or.lmax_MP_tmp>lmax) then
		print '(A)', 'Error: illegal value of lmax_MP or lmax_MP_ratio has been specified (lmax_MP cannot be less than lmin or greater than lmax).'
		print *
		stop
	end if
	if (l_interp1<-1) then
		if (isAbs0_K(2)==1.and.T(1)>=3d0+1d-12.and.Kmax(2)+max(iabs(Kmin(1)),iabs(Kmax1_0))>400.and.&
			(al==1.and.lmax>100.or.al==2.and.lmax>125)) then
			l_interp1=80
		else
			l_interp1=-1
		end if
		if (l_interp1>-1) print '(''l_interp1 =      '',i4)', l_interp1
	end if
	if (l_interp1>-1.and.lmax_MP_tmp/=lmax) then
		if (lmax0<0) then
			if (lmax/=lmax_MP_tmp) then
				lmax=(lmax+lmax_MP_tmp)/2
				print '(A)', 'Warning: lmax and lmax_MP will be reset to their arithmetic average, because interpolation with respect to l has been requested.'
				print '(''lmax =           '',i4)', lmax
			end if
		else
			print '(A)', 'Warning: lmax_MP will be set equal to lmax, because interpolation with respect to l has been requested.'
		end if
		lmax_MP_ratio=1d0
	end if
end if
if (Ep==0d0.and.l_interp1>-1.and.l_interp1<lmax) then
	print '(A)', 'Error: in the case of zero photon energy, parameter l_interp1 must be either -1 or not less than lmax.'
	print *
	stop
end if

if (l_step_incr<1) then
	l_step_incr=2
	if (l_interp1>-1) print '(''l_step_incr =    '',i4)', l_step_incr
end if
if (l_step_incr<2.or.mod(l_step_incr,2)/=0) then
	print '(A)', 'Error: l_step_incr must be a positive even integer.'
	print *
	stop
end if

if (l_step_max<1) then
	l_step_max=58
	if (l_interp1>-1) print '(''l_step_max =     '',i4)', l_step_max
end if
if (l_step_max<4.or.mod(l_step_max,2)/=0) then
	print '(A)', 'Error: l_step_max must be a positive even integer greater than 3.'
	print *
	stop
end if

if (l_k2_thr<0) then
	l_k2_thr=30
	if (l_interp1>-1) print '(''l_k2_thr =       '',i4)', l_k2_thr
end if

fittingPossible=Kmin(1)==1.and.Kmin(2)==1.and.isAbs0_K(1)/=0.and.isAbs0_K(2)/=0.and.Kmax(1)>1.and.Kmax(2)>1
if (S_data>1.and.((.not.fittingPossible).or.T(1)<=T1_Kmax_mode_thr_plus(0)+1d-10.or.Kmax(2)<25.or.Ep==0d0.or.T(1)>3d0+1d-12.and.T(2)/T(1)<=1d-4*(1d0+1d-9))) then
	if (S_data_specified) print '(A)', 'Warning: S_data will be reset to 1.'
	S_data=1
end if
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
	Kmax1_0=Kmax(1)
	Kmax2_0=Kmax(2)
	if (T(1)>=T1_Kmax_mode_thr_plus(2)-1d-10) then
		Kmax(1)=Kmax1_max_plus
	else if (T(1)>T1_Kmax_mode_thr_plus(1)+1d-10) then
		Kmax(1)=idnint(Kmax1_min_plus+(T(1)-T1_Kmax_mode_thr_plus(1))/(T1_Kmax_mode_thr_plus(2)-T1_Kmax_mode_thr_plus(1))*(Kmax1_max_plus-Kmax1_min_plus))
	end if
	Kmax(2)=min0(30, max0(15, Kmax(2)/4))
	Kmax(1)=(Kmax(1)/Kmax(2))*Kmax(2)
	if ((Kmax1_0<Kmax(1).or.Kmax2_0<Kmax(2).or.lmax_MP_tmp<Kmax(1)+Kmax(2)).and.S_data==3) then
		Kmin(1)=min0(Kmax1_0,lmax_MP_tmp-Kmax(2))+1
		if (Kmin(1)<1) then
			print *
			print '(A)', 'Error: the option "S_data=3" is not compatible with the current values of other parameters.'
			print *
			stop
		end if
	end if
	k12ratio=Kmax(1)/Kmax(2)
	lmax=Kmax(1)+Kmax(2)
	lmax_MP=lmax
	lmax_MP_ratio=1d0
	lmin=0
	l_interp1=-1
	k2_breakpoint(1)=0
	print *
	if (S_data==2) then
		print '(A)', 'Only the alternative set of S integrals will be loaded:'
	else
		print '(A)', 'Only the part of the alternative dataset that is not contained in the original dataset will be loaded:'
	end if
	print '(''     Kmin1'''' =         '',i5)', Kmin(1)
	print '(''     Kmax1'''' =         '',i5)', Kmax(1)
	print '(''     Kmax2'''' =         '',i5)', Kmax(2)
	print '(''     k12ratio'''' =      '',i5)', k12ratio
	print '(''     lmax''''  =         '',i5)', lmax
	print '(''     l_interp1'''' =     '',i5)', l_interp1
	print '(''     k2_breakpoint1'''' ='',i5)', k2_breakpoint(1)
	print *
end if
Kmin_file=0
Kmax_file=0
isAbs_K_file=.false.
if (lmin<0.or.lmax>2*sz.or.Kmin(1)<-sz.or.Kmax(1)>sz.or.Kmin(2)<-sz.or.Kmax(2)>sz) then
	print '(A)', 'Error: at least one of the three subscripts is out of range.'
	print *
	stop
end if
if (lmin>lmax.or.Kmin(1)>Kmax(1).or.Kmin(2)>Kmax(2)) then
	print '(A)', 'Error: the specified minimum value of at least one subscript is greater than the maximum value.'
	print *
	stop
end if
if (Kmin(1)==0.or.Kmax(1)==0.or.Kmin(2)==0.or.Kmax(2)==0) then
	print '(A)', 'Error: Kmin and Kmax cannot be zero.'
	print *
	stop
end if
if (isAbs_K(1).and.Kmin(1)<0.or.isAbs_K(2).and.Kmin(2)<0) then
	print '(A)', 'Error: when isAbs_K=.true., Kmin must be positive.'
	print *
	stop
end if
nk2_bp=-1
if (isAbs_K(2).and.Kmax(2)>1) then
	if (k2_breakpoint(1)<1.or.k2_breakpoint(1)>=Kmax(2)) then
		nk2_bp=0
		if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
			print '(A)', 'Warning: values of k2 will not be skipped.'
			print *
		end if
		k2_breakpoint(1)=Kmax(2)
		k2_step_first=0
		k2_step_last=0
	else if (k2_breakpoint(1)==1) then
		print '(A)', 'Error: the first breakpoint of k2 must be greater than 1.'
		print *
		stop
	end if
	if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)<Kmax(2)) then
		if (k2_step_first>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error: the first increment of k2 is too large.'
			print *
			stop
		else if (k2_step_first<1) then
			print '(A)', 'Error: the first increment of k2 must be greater than 1.'
			print *
			stop
		else if (k2_step_last>Kmax(2)-k2_breakpoint(1)) then
			print '(A)', 'Error: the last increment of k2 is too large.'
			print *
			stop
		else if (k2_step_last<k2_step_first) then
			print '(A)', 'Error: the last increment of k2 cannot be less than the first increment.'
			print *
			stop
		end if
	end if
else
	nk2_bp=0
	if (k2_breakpoint(1)/=0.and.k2_breakpoint(1)/=Kmax(2)) then
		print '(A)', 'Warning: values of k2 will not be skipped.'
		print *
	end if
	k2_breakpoint(1)=0
	k2_step_first=0
	k2_step_last=0
end if
fileName0=' '
if (trim(prefix)=='.') then
	if (trim(suffix)/='') then
		! If prefix is '.', then suffix must be the full name of the input file (without the extension ".dat").
		! If the specified file name includes the folder name, then the "_t" file prefix (variable "prefix_t") will be added to the
		! folder name (the corresponding folder must exist), otherwise the "_t" file will be placed in the current folder.
		fileName0=suffix
		if (len_trim(fileName0)==0) then
			print '(A)', 'Error: the specified input file name is empty.'
			print *
			stop
		end if
	else
		prefix=''
	end if
end if

if (Ep==0d0.and.l_interp1>-1.and.l_interp1<lmax) then
	print '(A)', 'Error: in the case of zero photon energy, parameter l_interp1 must be either -1 or not less than lmax.'
	print *
	stop
end if

print *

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

kmin1=Kmin(1)
if (isAbs_K(1)) kmin1=-Kmax(1)
kmin2=Kmin(2)
if (isAbs_K(2)) kmin2=-Kmax(2)
display_S_integrals=k1_out>=kmin1.and.k1_out<=Kmax(1).and.k1_out/=0.and.(.not.isAbs_K(1).or.iabs(k1_out)>=Kmin(1)).and.&
    k2_out>=kmin2.and.k2_out<=Kmax(2).and.k2_out/=0.and.(.not.isAbs_K(2).or.iabs(k2_out)>=Kmin(2))
if (display_S_integrals.and.nk2_bp>0.and.iabs(k2_out)>k2_breakpoint(1)) then
	do i=2,nk2_bp
		if (k2_used(k2_breakpoint(i)).and.k2_breakpoint(i)==iabs(k2_out)) exit
	end do
	if (i>nk2_bp) display_S_integrals=.false.
end if

4 continue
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
allocate(S1_err(nS1))
allocate(S2_err(nS2))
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
version=version_max
nIntegrals_missing=nIntegrals_nonInterp
R_atom_prev=-1d0
R_atom_delta_prev=-1d0
call Read_S_int(program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,S_int_timestamp,Z,T,photon_energy,0,0d0,0,0d0,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,&
	delta,delta_test,delta_range,A,A_test,A_range,r_original,r,Q,S1,S2,defined1,defined2,nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix,suffix,S_data-1,&
	first,last,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals_nonInterp,index_min_max,S_min_max,error_min_max,n_,sz,&
	nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
	Z_file,T_file,Ep0,IV0,ion_file,nterms_max,nterms_max_J,Jtest_interval,Jtest_period,nmult_ratio,nterms3_max,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints,method,pr_Bessel,&
	tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,j_QP,Q_last_init,iTestRun,ndp,n_digits,tol_test_a,maxRelErr_a,&
	version,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
	l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
	V_parms,appr,nexp,factor,expn,nbp,rmin,rmax,V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid)
version_abs=iabs(int(version))
deallocate(defined1)
deallocate(defined2)
lmin=min(lmin_1,lmin_2)
lmax=max(lmax_1,lmax_2)
if (ier==7) then
	if (photon_energy/=0d0) then
		print '(''Values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
	else
		print '(''The phase shifts needed for estimating values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
	end if
	print *
end if
if (ier==7.and.isAbs_K(1).and.isAbs_K(2).and.Kmin(1)==1.and.Kmin(2)==1.and.min(kmax1_file,kmax2_file)>=1.and.&
	(kmax1_file<Kmax(1).or.kmax2_file<Kmax(2).or.lmax_file<lmax.and.lmax_file>=lmin)) then
	if (kmax1_file<Kmax(1)) then
		Kmax(1)=kmax1_file
		print *, 'Kmax1 reduced to', kmax1_file
	end if
	if (kmax2_file<Kmax(2).or.Ep==0d0.and.Kmax(1)<Kmax(2)) then
		Kmax(2)=kmax2_file
		if (Ep==0d0.and.Kmax(1)<Kmax(2)) Kmax(2)=Kmax(1)
		if (nk2_bp>0) then
			do i=nk2_bp,2,-1
				if (k2_breakpoint(i)<=Kmax(2)) exit
				k2_used(k2_breakpoint(i))=.false.
				k2_used(-k2_breakpoint(i))=.false.
			end do
			if (Kmax(2)>=k2_breakpoint(2)) then
				nk2_bp=i
				Kmax(2)=k2_breakpoint(nk2_bp)
				k2_step_last=Kmax(2)-k2_breakpoint(nk2_bp-1)
			else
				nk2_bp=0
				if (Kmax(2)>k2_breakpoint(1)) then
					Kmax(2)=k2_breakpoint(1)
				else
					do k2=k2_breakpoint(1),Kmax(2)+1,-1
						k2_used(k2)=.false.
						k2_used(-k2)=.false.
					end do
					k2_breakpoint(1)=Kmax(2)
				end if
				k2_step_first=0
				k2_step_last=0
			end if
		end if
		print *, 'Kmax2 reduced to', Kmax(2)
	end if
	if (lmax_file<lmax) then
		lmax=lmax_file
		print *, 'lmax reduced to ', lmax_file
	end if
	print *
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
	deallocate(S1_test)
	deallocate(S2_test)
	deallocate(S1_err)
	deallocate(S2_err)
	kmin1=-Kmax(1)
	kmin2=-Kmax(2)
	display_S_integrals=k1_out>=kmin1.and.k1_out<=Kmax(1).and.k1_out/=0.and.iabs(k1_out)>=Kmin(1).and.&
		k2_out>=kmin2.and.k2_out<=Kmax(2).and.k2_out/=0.and.iabs(k2_out)>=Kmin(2)
	if (display_S_integrals.and.nk2_bp>0.and.iabs(k2_out)>k2_breakpoint(1)) then
		do i=2,nk2_bp
			if (k2_breakpoint(i)==iabs(k2_out)) exit
		end do
		if (i>nk2_bp) display_S_integrals=.false.
	end if
	goto 4
end if
if (ier==7.and.ver<25.and.l_interp1>=0.and.l_k2_thr>0.and.&
	min(kmax1_file,kmax2_file)>=1.and.kmax1_file>=Kmax(1).and.kmax2_file>=Kmax(2).and.lmax_file>=lmax.and.&
	l_interp1_file==l_interp1.and.l_step_incr_file==l_step_incr.and.l_step_max_file==l_step_max) then
	print '(A)', 'Note: the input data file was created with an older version of BREMS, which always used "l_k2_thr=0".'
	print *
end if
if (ier==8) stop
if (ier==5) then
	print '(A)', 'Error: the data files do not exist.'
	print *
	stop
end if
print *, 'Kmax1_file =',kmax1_file
print *, 'Kmax2_file =',kmax2_file
print *, 'lmax_file  =',lmax_file
print *

if (n_==2) then
	if (.not.testRun) then
		print '(A)', 'Error: the values of the "test" numerical S integrals and the corresponding phase shifts cannot be displayed, because they are absent in some of the input data files.'
		print '(A)', 'Use the option "_n=0" or "_n=1"  in order to display the original S integrals (either total or numerical only) and the corresponding phase shifts.'
		print *
		stop
	end if
	if ((iDelta/=0.or.display_S_integrals).and.ver<27) then
		print '(A)', 'Warning: the "test" phase shifts will not be displayed, because they are absent in some of the input data files.'
		print *
		iDelta=0
	end if
end if

if (create_t_file) then
	if (n_<2.or.ver>=27) then
		if (len_trim(fileName0)==0) then
			fileName0=FileNameRoot(iZ,T(1),photon_energy)
			fileName_t=trim(prefix_t)//'S_integrals_'//trim(fileName0)//trim(suffix)//'_t.dat'
		else
			fileName_t=trim(prefix_t)//trim(fileName0)//'_t.dat'
		end if
		inquire(FILE=fileName_t, EXIST=exists)
		if (exists) then
			open(10,iostat=ier,file=fileName_t,form='UNFORMATTED',access='STREAM')
			if (ier==0) then
				call fseek(10,0,2,ier)
				if (ftell(10)/=0) then
					print '(''File "'',A,''" already exists and it will not be overwritten.'')',trim(fileName_t)
					print *
					if (.not.display_S_integrals) then
						if (k1_out/=0.and.k2_out/=0) then
							print '(A)', 'The values of S integrals and phase shifts will not be displayed, because the data corresponding to the specified values of k1 and k2 are not available.'
							print *
						end if
						stop
					end if
					create_t_file=.false.
				end if
			else
				print '(''An error occurred when attempting to open the file "'',A,''".'')',trim(fileName_t)
				print *
				if (.not.display_S_integrals) stop
				create_t_file=.false.
			end if
		end if
	else
		print '(A)', 'Warning: The "_t" file will not be created, because the values of the "test" phase shifts are absent in some of the input data files.'
		print '(A)', 'Use the option "_n=0" or "_n=1" in order to create the "_t" file with the original S integrals (either total or numerical only) and the corresponding phase shifts.'
		print *
		create_t_file=.false.
	end if
end if

if (check/=0.and.(l_interp1==-1.or.l_interp1>=lmax)) then
	print '(A)', 'The interpolated S integrals will not be compared with the original ones, because the interpolation with respect to l has not been requested.'
	print *
	check=0
end if
if (check/=0) then
	print '(A)', 'Comparing the interpolated S integrals with the original ones...'
	print '(A)', ' [The S integral data files must contain the complete set of the integrals]'
	print *
	allocate(S1_test_tmp(nS1))
	allocate(S2_test_tmp(nS2))
	allocate(S1_tmp(nS1))
	allocate(S2_tmp(nS2))
	allocate(S1_err_tmp(nS1))
	allocate(S2_err_tmp(nS2))
	allocate(defined1(nS1))
	defined1=0
	allocate(defined2(nS2))
	defined2=0
	nIntegrals_missing=nIntegrals
	R_atom_prev=-1d0
	R_atom_delta_prev=-1d0
	call Read_S_int(program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,S_int_timestamp,Z,T,photon_energy,0,0d0,0,0d0,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,0d0,delta,delta_test,delta_range,A,A_test,A_range,&
		r_original,r,Q,S1_tmp,S2_tmp,defined1,defined2,nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test_tmp,S2_test_tmp,S1_err_tmp,S2_err_tmp,prefix,suffix,S_data-1,&
		first,last,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,-1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals,index_min_max,S_min_max,error_min_max,n_,sz,&
		nFiles,kmax1_file,kmax2_file,lmax_file,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,.true.,&
		Z_file,T_file,Ep0,IV0,ion_file,nterms_max,nterms_max_J,Jtest_interval,Jtest_period,nmult_ratio,nterms3_max,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints,method,pr_Bessel,&
		tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,j_QP,Q_last_init,iTestRun,ndp,n_digits,tol_test_a,maxRelErr_a,&
		version,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
		l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear_tmp,k1abs_linear_min_tmp,k2abs_linear_min_tmp,l_linear_min_tmp,k1_linear_tmp,k2_linear_tmp,l_linear_tmp,&
		V_parms,appr,nexp,factor,expn,nbp,rmin,rmax,V_scr_0,nuclear_model,mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid)
	if (ier==7) then
		if (photon_energy/=0d0) then
			print '(''Values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
		else
			print '(''The phase shifts needed for estimating values of '',I10,'' S integrals are missing.'')', nIntegrals_missing
		end if
		print *
	end if
	if (ier/=0) then
		print '(A)', 'Quitting because of an error in the subroutine READ_S_INT.'
		print *
		stop
	end if
	if (n_<2) then
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				pos0=pos1(k1,k2)
				na=(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2
				do la=0,na
					pos=pos0+la
					diff_tmp=S1(pos)-S1_tmp(pos)
					rel_diff_tmp=diff_tmp/S1_tmp(pos)
					if(dabs(diff_tmp)>dabs(maxAbsDiff)) then
						maxAbsDiff=diff_tmp
						k1_maxAbsDiff=k1
						k2_maxAbsDiff=k2
						l_maxAbsDiff=iS1_lmin(k1,k2)+2*la
						relDiff_maxAbsDiff=rel_diff_tmp
					end if
					if(dabs(rel_diff_tmp)>dabs(maxRelDiff)) then
						maxRelDiff=rel_diff_tmp
						k1_maxRelDiff=k1
						k2_maxRelDiff=k2
						l_maxRelDiff=iS1_lmin(k1,k2)+2*la
						absDiff_maxRelDiff=diff_tmp
					end if
				end do
				pos0=pos2(k1,k2)
				na=(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2
				do la=0,na
					pos=pos0+la
					diff_tmp=S2(pos)-S2_tmp(pos)
					rel_diff_tmp=diff_tmp/S2_tmp(pos)
					if(dabs(diff_tmp)>dabs(maxAbsDiff)) then
						maxAbsDiff=diff_tmp
						k1_maxAbsDiff=k1
						k2_maxAbsDiff=k2
						l_maxAbsDiff=iS2_lmin(k1,k2)+2*la
						relDiff_maxAbsDiff=rel_diff_tmp
					end if
					if(dabs(rel_diff_tmp)>dabs(maxRelDiff)) then
						maxRelDiff=rel_diff_tmp
						k1_maxRelDiff=k1
						k2_maxRelDiff=k2
						l_maxRelDiff=iS2_lmin(k1,k2)+2*la
						absDiff_maxRelDiff=diff_tmp
					end if
				end do
			end do
		end do
	else
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				pos0=pos1(k1,k2)
				na=(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2
				do la=0,na
					pos=pos0+la
					diff_tmp=S1_test(pos)-S1_test_tmp(pos)
					rel_diff_tmp=diff_tmp/S1_test_tmp(pos)
					if(dabs(diff_tmp)>dabs(maxAbsDiff)) then
						maxAbsDiff=diff_tmp
						k1_maxAbsDiff=k1
						k2_maxAbsDiff=k2
						l_maxAbsDiff=iS1_lmin(k1,k2)+2*la
						relDiff_maxAbsDiff=rel_diff_tmp
					end if
					if(dabs(rel_diff_tmp)>dabs(maxRelDiff)) then
						maxRelDiff=rel_diff_tmp
						k1_maxRelDiff=k1
						k2_maxRelDiff=k2
						l_maxRelDiff=iS1_lmin(k1,k2)+2*la
						absDiff_maxRelDiff=diff_tmp
					end if
				end do
				pos0=pos2(k1,k2)
				na=(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2
				do la=0,na
					pos=pos0+la
					diff_tmp=S2(pos)-S2_tmp(pos)
					rel_diff_tmp=diff_tmp/S2_tmp(pos)
					if(dabs(diff_tmp)>dabs(maxAbsDiff)) then
						maxAbsDiff=diff_tmp
						k1_maxAbsDiff=k1
						k2_maxAbsDiff=k2
						l_maxAbsDiff=iS2_lmin(k1,k2)+2*la
						relDiff_maxAbsDiff=rel_diff_tmp
					end if
					if(dabs(rel_diff_tmp)>dabs(maxRelDiff)) then
						maxRelDiff=rel_diff_tmp
						k1_maxRelDiff=k1
						k2_maxRelDiff=k2
						l_maxRelDiff=iS2_lmin(k1,k2)+2*la
						absDiff_maxRelDiff=diff_tmp
					end if
				end do
			end do
		end do
	end if
	deallocate(S1_tmp)
	deallocate(S2_tmp)
	deallocate(S1_test_tmp)
	deallocate(S2_test_tmp)
	deallocate(S1_err_tmp)
	deallocate(S2_err_tmp)
	deallocate(defined1)
	deallocate(defined2)
end if
if (k1_out/=0.and.k2_out/=0.and.(.not.display_S_integrals)) then
	print '(A)', 'The values of S integrals and phase shifts will not be displayed, because the data corresponding to the specified values of k1 and k2 are not available.'
	print *
end if
print *, 'Number of files loaded:',nFiles
! Eonvert the energies to relativistic units (m = c = h/(2*pi) = 1)
do n=1,2
	E(n)=T(n)/emc2
	p(n)=dsqrt((E(n)+2d0)*E(n))
	E(n)=E(n)+1d0
end do
p(3)=photon_energy/emc2
print '(A)', 'Data from the last loaded file with the S integral data:'
if (version_abs>22) then
	do n=1,2
		if (n==1) then
			if (program_version_n==0) cycle
			remainder=program_version_n
		else
			if (program_version_a==0.or.program_version_n==program_version_a.and.program_timestamp_n==program_timestamp_a) exit
			remainder=program_version_a
		end if
		j=1000000
		do i=1,3
			part(i)=remainder/j
			remainder=remainder-part(i)*j
			j=j/100
		end do
		part(4)=remainder
		write(buffer,'(I3)') part(1)
		j=4
		do i=2,4
			if (part(i)<10) then
				write(buffer(j:j+1),'(''.'',I1)') part(i)
				j=j+2
			else
				write(buffer(j:j+2),'(''.'',I2)') part(i)
				j=j+3
			end if
		end do
		if (version<=25.or.program_version_n==program_version_a.and.program_timestamp_n==program_timestamp_a) then ! old version, or numerical integrals only, or identical _n and _a executables
			print *, '     BREMS version =   ',trim(buffer)
		else if (n==1) then
			print *, 'BREMS version (_n) =   ',trim(buffer)
		else
			print *, 'BREMS version (_a) =   ',trim(buffer)
		end if
		if (n==1) then
			remainder=program_timestamp_n
		else
			remainder=program_timestamp_a
		end if
		j=100000000
		part(1)=remainder/j/100
		remainder=remainder-int8(100)*part(1)*j
		do i=2,5
			part(i)=remainder/j
			remainder=remainder-part(i)*j
			j=j/100
		end do
		part(6)=remainder
		write(buffer,'(I5)') part(1)
		j=6
		do i=2,3
			if (part(i)<10) then
				write(buffer(j:j+2),'(''-0'',I1)') part(i)
			else
				write(buffer(j:j+2),'(''-'',I2)') part(i)
			end if
			j=j+3
		end do
		write(buffer(j:j+2),'(1X,I2)') part(4)
		j=j+3
		do i=5,6
			if (part(i)<10) then
				write(buffer(j:j+2),'('':0'',I1)') part(i)
			else
				write(buffer(j:j+2),'('':'',I2)') part(i)
			end if
			j=j+3
		end do
		if (version<=25.or.program_version_n==program_version_a.and.program_timestamp_n==program_timestamp_a) then ! old version, or numerical integrals only, or identical _n and _a executables
			print *, '     Brems.exe time =  ',trim(buffer)
			exit
		else if (n==1) then
			print *, 'BREMS.exe time (_n) =   ',trim(buffer)
		else
			print *, 'BREMS.exe time (_a) =   ',trim(buffer)
		end if
	end do
end if
if (version/=0) then
	print *, '     Z =               ',Z_file
	if (version_abs<9) T_file(2)=T_file(1)-Ep0
	print *, '     T1 (MeV) =        ',T_file(1)
	print *, '     T2 (MeV) =        ',T_file(2)
	print *, '     Ep (MeV) =        ',Ep0
	print *, '     IV =              ',IV0
	if (IV0/=1.and.version_abs>17) print *, '     Zi =              ',ion_file*Z_file
	if (IV0==2) then
		print *, '     V_parms =         ',V_parms
		print *, '     appr =            ',appr
		print *, '     nexp =            ',nexp
		do i=1,nexp
			print '(''      factor('',i3,'') = '',1pE24.17,'',  exp('',i3,'') = '',E24.17)',i,factor(i),i,expn(i)
		end do
	end if
	if (version_abs>9) print *, '     nterms_max =      ',nterms_max
	if (version_abs>14) then
		print *, '     nterms_max_J =    ',nterms_max_J
		print *, '     Jtest_interval =  ',Jtest_interval
		print *, '     Jtest_period =    ',Jtest_period
	end if
	if (version_abs>21) print *, '     nmult_ratio =     ',nmult_ratio
	if (version_abs>20) print *, '     nterms3_max =     ',nterms3_max
	print *, '     pr_transition =   ',pr_transition
	print *, '     iExact =          ',iExact
	print *, '     step(1) =         ',step_init
	print *, '     pr_incr =         ',pr_incr_init
	print *, '     r_incr_max =      ',r_incr_max_init
	if (version_abs>2) print *, '     nPoints =         ',nPoints
	if (version_abs>8) print *, '     method =          ',method
	print *, '     pr_Bessel =       ',pr_Bessel
	print *, '     tol_A =           ',tol_A_init
	print *, '     tol_delta =       ',tol_delta_init
	print *, '     pr_transition2 =  ',pr_transition2_init
	if (version_abs>2) then
		if (version_abs>7.or.R_atom_init<0d0) print *, '     R_atom_init =     ',R_atom_init
		if (version_abs>7.or.R_atom>=0d0) print *, '     R_atom =          ',R_atom
		if (version_abs>18) print *, '     R_atom_delta =    ',R_atom_delta
	end if
	if (version_abs>16) then
		print *, '     r0_Kmax_p_min =   ',r0_Kmax_p_min
		print *, '     tol_V =           ',tol_V
	end if
	if (version_abs>5) print *, '     delta_V_max =     ',delta_V_max_init
	if (version_abs>11) print *, '     j_QP =            ',j_QP
	print *, '     Q_last =          ',Q_last_init
	if (version_abs>5) print *, '     iTestRun =        ',iTestRun
	if (IV0==1.or.IV0==2.and.appr==1) then
		print *, '     nbp =             ',0
	else
		print *, '     nbp =             ',nbp
		print *, '     rmin =            ',rmin
		print *, '     rmax =            ',rmax
	end if
	if (version_abs>19) print *, '     V_scr_0 =         ',V_scr_0
	print *, '     nuclear_model =   ',nuclear_model
	if (nuclear_model>0.or.lred_Rn_thr/=0d0) then
		print *, '     A =               ',mass
		print *, '     Rn =              ',Rn*Compton,' (fm)'
		if (nuclear_model/=0) then
			if (Rc<Rn_max) print *, '     Rc =              ',Rc*Compton,' (fm)'
			print *, '     Rn_max =          ',Rn_max*Compton,' (fm)'
			print *, '     Rn_grid =         ',Rn_grid
		end if
		print *, '     1/p(1) =          ',1d0/p(1)*Compton,' (fm)'
		print *, '     1/(p(1)*Rn) =     ',1d0/(p(1)*Rn)
		if (version_abs>20.and.lred_Rn_thr/=0d0) print *, '     lred_Rn_thr =     ',lred_Rn_thr
	end if
	if (version>6) then
		print *, '     time [0 to r0] =  ',tm_n
		print *, '     time [r0 to Inf] =',tm_a
		print *, '     total time =      ',tm_t
	end if
	if (version>0) then
		print *, '     ndp =             ',ndp
		print *, '     n_digits =        ',n_digits
		if (ndp<0) then
			if (version>23.and.tol_test_a/=0d0) print *, '     tol_test_a =      ',tol_test_a
			if (version>24.and.maxRelErr_a/=0d0) print *, '     maxRelErr_a =     ',maxRelErr_a
		end if
	else if (version<-6) then
		print *, '     time =            ',tm_n
	end if
end if
print *, '     Kmin(1) =         ',Kmin_file(1)
print *, '     Kmax(1) =         ',Kmax_file(1)
if (isAbs_K_file(1)) then
	i_isAbs_K=1
else
	i_isAbs_K=0
end if
print *, '     isAbs_K(1) =      ',i_isAbs_K
print *, '     Kmin(2) =         ',Kmin_file(2)
print *, '     Kmax(2) =         ',Kmax_file(2)
if (isAbs_K_file(2)) then
	i_isAbs_K=1
else
	i_isAbs_K=0
end if
print *, '     isAbs_K(2) =      ',i_isAbs_K
if (nk2_bp_file>0) then
	print *, '     nk2_bp =          ',nk2_bp_file
	do i=1,nk2_bp_file
		print '(''      k2_breakpoint('',i3,'') ='',i5)',i,k2_breakpoint_file(i)
	end do
end if
print *, '     lmin_1 =          ',lmin_1_file
print *, '     lmax_1 =          ',lmax_1_file
print *, '     lmin_2 =          ',lmin_2_file
print *, '     lmax_2 =          ',lmax_2_file
if (version_abs>12) then
	print *, '     l_interp1 =       ',l_interp1_file
	print *, '     l_step_incr =     ',l_step_incr_file
	print *, '     l_step_max =      ',l_step_max_file
end if
if (version_abs>24) print *, '     l_k2_thr =        ',l_k2_thr_file
if (version_abs>4.and.r_original/=r) then
	print *, '     r0_original =     ',r_original
	print *, '     r0_extended =     ',r
else if (r/=0d0) then
	print *, '     r0 =              ',r
end if
print *, '     Q(1) =            ',Q(1)
print *, '     Q(2) =            ',Q(2)
print *, '     version =         ',version_abs
if (ier==0) then
	if (Ep0/=0d0) then
		if (testRun) then
			print '(A)', 'All the files contain the test numerical integral data.'
		else
			print '(A)', 'At least one of the files does not contain the test numerical integral data.'
		end if
	end if
	if (ver>1) then
		if (asymp) then
			print '(A)', 'All wave functions attained the asymptotic form.'
		else
			print '(A)', 'Some of the wave functions did not attain the asymptotic form.'
		end if
	end if
	if (Ep0/=0d0) then
		if (.not.numericalIntegralsOnly) then
			print '(A)', 'All the files contain the total integrals (from 0 to infinity).'
		else
			print '(A)', 'At least one of the files contains only the numerical integrals (from 0 to r0).'
		end if
	end if
	if (errorsAvailable) then
		print '(A)', 'All the files contain the data needed for estimating the uncertainties of the S integrals.'
	else
		print '(A)', 'At least one of the files does not contain the data needed for estimating the uncertainties of the S integrals.'
	end if
	print *, 'Minimum version number:   ', ver
end if
print *
if (ier/=0) stop
if (err_Z>=0d0.or.err_E>=0d0.or.err_Ep>=0d0.or.err_R>=0d0) then
	print '(A)', 'Warning: values of some physical parameters in the data file are different from the specified values.'
	print *
end if
if (ier/=0) stop
if (version/=0.and.IV0==1.and.iExact/=2) then
	ZA=Z*alpha
	do n=1,2
		y=ZA*E(n)/p(n)
		if (R_atom>0d0) phase_corr(n)=y*dlog(2d0*p(n)*R_atom)
		if (n==1) then
			k_start=kmin1
		else
			k_start=kmin2
		end if
		do k=k_start,Kmax(n)
			if (k==0.or.isAbs_K(n).and.iabs(k)<Kmin(n)) cycle
			gam=dsqrt(k*k-ZA*ZA)
			gy=dcmplx(gam,y)
			gy_log=CLOGAM(gy)
			aux=-dcmplx(k,-y/E(n))/gy
			exp_ieta=cdsqrt(aux)
			eta=datan2(dimag(exp_ieta),dreal(exp_ieta))
			normFact=exp_ieta*gy
			if (k>0) then ! u2/r**gam must be positive when r=0
				if (dimag(normFact)>0d0) then
					eta=eta+pi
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
					eta=eta+pi
					exp_ieta=-exp_ieta
					normFact=-normFact
				end if
			end if
			! The phase shift for the exact point-Coulomb wave functions (defined as
			! in [M. E. Rose (1961),p.194]), excluding the logarithmic term depending
			! on r (the phase correction integral):
			gy_arg=dimag(gy_log)
			delta00=-gy_arg+eta-pi05*gam
			! Modify delta according to Tseng and Pratt (1971), i.e., add (k + 1) * pi/2:
			delta0(n,k)=delta00+(k+1)*pi05
			! Adjust delta so that it is always between -pi and +pi:
			call adjust_delta(delta0(n,k))
		end do
	end do
end if
if (n_==2) then
	print '(A)', 'Only the results of "test" numerical integration will be displayed below, because the option "_n=2" has been specified.'
	print '(A)', 'Use the option "_n=0" or "_n=1" in order to display the original S integrals (either total or numerical only) and the corresponding phase shifts.'
	print *
end if
if (iDelta/=0) then
	nmax=2
	if (Ep==0d0) nmax=1
	do n=1,nmax
		if (version_abs<5.or.Ep==0d0.and.IV0==1.and.iExact==2) then
			print '(''Phase shifts for energy T'',I1,'' ='',1pE24.16,'' MeV:'')', n, T(n)
		else
			print '(''Phase shifts and normalization factors for energy T'',I1,'' ='',1pE24.16,'' MeV:'')', n, T(n)
		end if
		print *
		write (6,'(A6)',advance='NO') 'k'
		if (version_abs>=5.and.(Ep/=0d0.or.IV0/=1.or.iExact/=2)) write (6,'(4x,A24,2x,A14)',advance='NO') 'A','A_range'
		write (6,'(4x,A24,4x,A24)',advance='NO') 'delta''','delta'
		if (version_abs>=5.and.(IV0/=1.or.iExact/=2)) write (6,'(2x,A14)',advance='NO') 'delta_range'
		if (version/=0.and.IV0==1.and.iExact/=2) then
			write (6,'(7x,A24,2x,A14)',advance='NO') 'exact delta', 'difference'
			if (R_atom>0d0) write (6,'(2x,A14)',advance='NO') 'difference2'
		end if
		print *
		if (n==1) then
			k_start=kmin1
		else
			k_start=kmin2
		end if
		do k=k_start,Kmax(n)
			if (n==1) then
				if (k==0.or.isAbs_K(n).and.iabs(k)<Kmin(n)) cycle
			else if (.not.k2_used(k)) then
				cycle
			end if
			write (6,'(I6)',advance='NO') k
			if (n_<2) then
				A_0=A(n,k)
				de_0=delta(n,k)
			else
				A_0=A_test(n,k)
				de_0=delta_test(n,k)
			end if
			if (version_abs>=5.and.(Ep/=0d0.or.IV0/=1.or.iExact/=2)) write (6,'(4x,1pE24.16,2x,E14.6)',advance='NO') A_0, A_range(n,k)
			de=de_0
			if (k<0) then
				de=de+pi05
				call adjust_delta(de)
			end if
			write (6,'(4x,1pE24.16,4x,E24.16)',advance='NO') de_0,de
			if (version_abs>=5.and.(IV0/=1.or.iExact/=2)) write (6,'(2x,1pE14.6)',advance='NO') delta_range(n,k)
			if (version/=0.and.IV0==1.and.iExact/=2) then
				diff=de-delta0(n,k)
				call adjust_delta(diff)
				write (6,'(7x,1pE24.16,2x,E14.6)',advance='NO') delta0(n,k), diff
				if (R_atom>0d0) then
					diff=de-delta0(n,k)-phase_corr(n)
					call adjust_delta(diff)
					write (6,'(2x,1pE14.6)',advance='NO') diff
				end if
			end if
			print *
		end do
		print *
	end do
end if
print *, 'Number of integrals =', nIntegrals
print *
if (l_interp1>-1.and.l_interp1<lmax) then
	print '(''Number of non-interpolated integrals ='',I10)', nIntegrals_nonInterp
	print '(''Number of interpolated integrals     ='',I10)', nIntegrals-nIntegrals_nonInterp
	print *
end if
if (nIntegrals_nonInterp<nIntegrals) then
	print '(''Number of integrals interpolated on the logarithmic scale  ='',I10)', nIntegrals-nIntegrals_nonInterp-nLinear
	print '(''Number of integrals interpolated on the linear scale       ='',I10)', nLinear
!	if (nLinear>0) then
!		print '(''       Minimum absolute indices of integrals interpolated on the linear scale:'')'
!		print '(''                |k1|min ='',I6)', k1abs_linear_min
!		print '(''                |k2|min ='',I6)', k2abs_linear_min
!		print '(''                l_min   ='',I6)', l_linear_min
!		print '(''       Indices corresponding to the minimum |k1|+|k2|+l:'')'
!		print '(''                k1 ='',I6)', k1_linear
!		print '(''                k2 ='',I6)', k2_linear
!		print '(''                l  ='',I6)', l_linear
!	end if
	print *
	if (check/=0) then
		print '(A)', 'Maximum absolute difference of interpolated and non-interpolated S integrals, and the corresponding k1, k2 and l:'
		print *, 'maxAbsDiff =',maxAbsDiff
		print *, 'k1_maxAbsDiff =',k1_maxAbsDiff
		print *, 'k2_maxAbsDiff =',k2_maxAbsDiff
		print *, 'l_maxAbsDiff  =',l_maxAbsDiff
		print *, 'relDiff_maxAbsDiff  =',relDiff_maxAbsDiff
		print *
		print '(A)', 'Maximum relative difference of interpolated and non-interpolated S integrals, and the corresponding k1, k2 and l:'
		print *, 'maxRelDiff =',maxRelDiff
		print *, 'k1_maxRelDiff =',k1_maxRelDiff
		print *, 'k2_maxRelDiff =',k2_maxRelDiff
		print *, 'l_maxRelDiff  =',l_maxRelDiff
		print *, 'absDiff_maxRelDiff  =',absDiff_maxRelDiff
		print *
	end if
end if
if (nIntegrals_nonInterp>2) then
	print '(A)', 'Maximum integrals:'
	print *
end if
k1=index_min_max(1,2,1)
k2=index_min_max(1,2,2)
la=index_min_max(1,2,3)
l=2*la+iS1_lmin(k1,k2)
pos=pos1(k1,k2)+la
S_out=S1(pos)
if (n_==2) S_out=S1_test(pos)
print '(''S1('',I6,'','',I6,'','',I6,'') =    '', 1pE23.16)', k1,k2,l,S_out
print '(''err_S1('',I6,'','',I6,'','',I6,'') ='', 1pE23.16)', k1,k2,l,error_min_max(1,2)
print *
k1=index_min_max(2,2,1)
k2=index_min_max(2,2,2)
la=index_min_max(2,2,3)
l=2*la+iS2_lmin(k1,k2)
pos=pos2(k1,k2)+la
S_out=S2(pos)
if (n_==2) S_out=S2_test(pos)
print '(''S2('',I6,'','',I6,'','',I6,'') =    '', 1pE23.16)', k1,k2,l,S_out
print '(''err_S2('',I6,'','',I6,'','',I6,'') ='', 1pE23.16)', k1,k2,l,error_min_max(2,2)
print *
if (nIntegrals>2) then
	print '(A)', 'Minimum integrals:'
	print *
	k1=index_min_max(1,1,1)
	k2=index_min_max(1,1,2)
	la=index_min_max(1,1,3)
	l=2*la+iS1_lmin(k1,k2)
	pos=pos1(k1,k2)+la
	S_out=S1(pos)
	if (n_==2) S_out=S1_test(pos)
	print '(''S1('',I6,'','',I6,'','',I6,'') =    '', 1pE23.16)', k1,k2,l,S_out
	print '(''err_S1('',I6,'','',I6,'','',I6,'') ='', 1pE23.16)', k1,k2,l,error_min_max(1,1)
	print *
	k1=index_min_max(2,1,1)
	k2=index_min_max(2,1,2)
	la=index_min_max(2,1,3)
	l=2*la+iS2_lmin(k1,k2)
	pos=pos2(k1,k2)+la
	S_out=S2(pos)
	if (n_==2) S_out=S2_test(pos)
	print '(''S2('',I6,'','',I6,'','',I6,'') =    '', 1pE23.16)', k1,k2,l,S_out
	print '(''err_S2('',I6,'','',I6,'','',I6,'') ='', 1pE23.16)', k1,k2,l,error_min_max(2,1)
	print *
end if
if (display_S_integrals) then
	if (n_<2.or.ver>=27) then
		nmax=2
		if (Ep==0d0.and.k2_out==k1_out) nmax=1
		do n=1,nmax
			if (n==1) then
				k=k1_out
			else
				k=k2_out
			end if
			if (n_<2) then
				de_0=delta(n,k)
			else
				de_0=delta_test(n,k)
			end if
			de=de_0
			if (k<0) then
				de=de+pi05
				call adjust_delta(de)
			end if
			if (k1_out<0.or.k2_out<0) write (6,'(''delta'',I1,''''''('',I6,'') = '',1pE23.16,'', '')',advance='NO') n, k, de_0
			if (version/=0.and.IV0==1.and.iExact/=2) then
				diff=de-delta0(n,k)
				call adjust_delta(diff)
				write (6,'(''delta'',I1,''('',I6,'') = '',1pE23.16,'' (difference ='',E13.6)',advance='NO') n, k, de, diff
				if (R_atom>0d0) then
					diff=de-delta0(n,k)-phase_corr(n)
					call adjust_delta(diff)
					write (6,'('', difference2 ='',1pE13.6)',advance='NO') diff
				end if
				write (6,'(A)') ')'
			else
				write (6,'(''delta'',I1,''('',I6,'') = '',1pE23.16)') n, k, de
			end if
		end do
		print *
	end if
	print '(A6,2(5x,A23,2x,A13,2x,A13))', 'l', 'S1', 'S1_err', 'S1_err(%)', 'S2', 'S2_err', 'S2_err(%)'
	if (iS1_lmax(k1_out,k2_out)<0) iS1_lmin(k1_out,k2_out)=2*sz
	if (iS2_lmax(k1_out,k2_out)<0) iS2_lmin(k1_out,k2_out)=2*sz
	do l=min(iS1_lmin(k1_out,k2_out),iS2_lmin(k1_out,k2_out)),max(iS1_lmax(k1_out,k2_out),iS2_lmax(k1_out,k2_out)),2
		if (l>=iS1_lmin(k1_out,k2_out).and.l<=iS1_lmax(k1_out,k2_out).and.&
		    l>=iS2_lmin(k1_out,k2_out).and.l<=iS2_lmax(k1_out,k2_out)) then
			pos=pos1(k1_out,k2_out)+(l-iS1_lmin(k1_out,k2_out))/2
			pos_2=pos2(k1_out,k2_out)+(l-iS2_lmin(k1_out,k2_out))/2
			S_out=S1(pos)
			S2_out=S2(pos_2)
			if (n_==2) then
				S_out=S1_test(pos)
				S2_out=S2_test(pos_2)
			end if
			print '(I6,2(5x,1pE23.16,2x,E13.6,2x,E13.6))', l, S_out, S1_err(pos), 1d2*S1_err(pos)/(dabs(S_out)+1d-300),&
				S2_out, S2_err(pos_2), 1d2*S2_err(pos_2)/(dabs(S2_out)+1d-300)
		else if (l>=iS1_lmin(k1_out,k2_out).and.l<=iS1_lmax(k1_out,k2_out)) then
			pos=pos1(k1_out,k2_out)+(l-iS1_lmin(k1_out,k2_out))/2
			S_out=S1(pos)
			if (n_==2) S_out=S1_test(pos)
			print '(I6,5x,1pE23.16,2x,E13.6,2x,E13.6)', l, S_out, S1_err(pos), 1d2*S1_err(pos)/(dabs(S_out)+1d-300)
		else
			pos=pos2(k1_out,k2_out)+(l-iS2_lmin(k1_out,k2_out))/2
			S_out=S2(pos)
			if (n_==2) S_out=S2_test(pos)
			print '(I6,5x,23X,2x,13X,2x,13X,5x,1pE23.16,2x,E13.6,2x,E13.6)', l, S_out, S2_err(pos), 1d2*S2_err(pos)/(dabs(S_out)+1d-300)
		end if
	end do
	print *
end if
if (create_t_file) then
	if (l_interp1>-1.and.l_interp1<lmax) then
		print '(''The S integral data file "'',A,''" cannot be created, because -1 < l_interp1 < lmax.'')',trim(fileName_t)
		print *
		stop
	end if
	if (.not.exists) then
		open(10,iostat=ier,file=fileName_t,form='UNFORMATTED',access='STREAM')
		if (ier/=0) then
			print '(''An error occurred when attempting to open the file "'',A,''".'')',trim(fileName_t)
			print *
			stop
		end if
	end if
	write(10,iostat=ier) Kmin(1),Kmax(1),isAbs_K(1),Kmin(2),Kmax(2),isAbs_K(2)
	if (ier==0.and.nk2_bp>0) then
		write(10,iostat=ier) -nk2_bp,(k2_breakpoint(i),i=1,nk2_bp)
	end if
	if (ier==0) write(10,iostat=ier) lmin_1,lmax_1,lmin_2,lmax_2
	if (ier/=0) then
		print '(''An error occurred when attempting to write the S integral data to file "'',A,''".'')',trim(fileName_t)
		print *
		stop
	end if
	if (n_<2) then
		do m=1,2
			if (isAbs_K(m)) then
				if (m==1.or.nk2_bp==0) then
					write(10) (delta(m,k)+pi05,k=-Kmax(m),-Kmin(m))
					write(10) (delta(m,k),k=Kmin(m),Kmax(m))
				else
					write(10) (delta(2,-k2_breakpoint(i))+pi05,i=nk2_bp,2,-1)
					write(10) (delta(2,k)+pi05,k=-k2_breakpoint(1),-1)
					write(10) (delta(2,k),k=1,k2_breakpoint(1))
					write(10) (delta(2,k2_breakpoint(i)),i=2,nk2_bp)
				end if
			else if (Kmin(m)*Kmax(m)<=0) then
				write(10) (delta(m,k)+pi05,k=Kmin(m),-1)
				write(10) (delta(m,k),k=1,Kmax(m))
			else if (Kmin(m)<0) then
				write(10) (delta(m,k)+pi05,k=Kmin(m),Kmax(m))
			else
				write(10) (delta(m,k),k=Kmin(m),Kmax(m))
			end if
		end do
		write(10) r, Q(1), Q(2)
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				write(10) (S1(pos),pos=pos1(k1,k2),pos1(k1,k2)+(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2)
				write(10) (S2(pos),pos=pos2(k1,k2),pos2(k1,k2)+(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2)
			end do
		end do
	else
		do m=1,2
			if (isAbs_K(m)) then
				if (m==1.or.nk2_bp==0) then
					write(10) (delta_test(m,k)+pi05,k=-Kmax(m),-Kmin(m))
					write(10) (delta_test(m,k),k=Kmin(m),Kmax(m))
				else
					write(10) (delta_test(2,-k2_breakpoint(i))+pi05,i=nk2_bp,2,-1)
					write(10) (delta_test(2,k)+pi05,k=-k2_breakpoint(1),-1)
					write(10) (delta_test(2,k),k=1,k2_breakpoint(1))
					write(10) (delta_test(2,k2_breakpoint(i)),i=2,nk2_bp)
				end if
			else if (Kmin(m)*Kmax(m)<=0) then
				write(10) (delta_test(m,k)+pi05,k=Kmin(m),-1)
				write(10) (delta_test(m,k),k=1,Kmax(m))
			else if (Kmin(m)<0) then
				write(10) (delta_test(m,k)+pi05,k=Kmin(m),Kmax(m))
			else
				write(10) (delta_test(m,k),k=Kmin(m),Kmax(m))
			end if
		end do
		write(10) r, Q(1), Q(2)
		do k1=kmin1,Kmax(1)
			if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
			do k2=kmin2,Kmax(2)
				if (.not.k2_used(k2)) cycle
				write(10) (S1_test(pos),pos=pos1(k1,k2),pos1(k1,k2)+(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2)
				write(10) (S2_test(pos),pos=pos2(k1,k2),pos2(k1,k2)+(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2)
			end do
		end do
	end if
	close(10)
end if
stop
end

subroutine adjust_delta(delta)
! Adjust delta so that it is between -pi and pi
implicit none
double precision delta
double precision :: pi=3.1415926535897932384626433832795d0
delta=DMOD(delta,2d0*pi)
if (delta>pi) then
	delta=delta-2d0*pi
else if (delta<-pi) then
	delta=delta+2d0*pi
end if
end
