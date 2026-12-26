!****************************************************************************
!
! Copyright (C) 2020 - 2026 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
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
subroutine Born_SM_appr(Z,T,Ep,IV,Z_V,ion,appr,V_parms,quad,R_atom,pr_transition2,nexp,factor,expn,factor_lo,expn_lo,theta_min,theta_max,np,nd_DCS0,nd_DCS_specified,nd_F0,nd_HG0,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,&
	Elwert,max_min_ratio_thr,relErr_tol,tol_change_HG,nTries_max_HG,err_test_int_HG,dirV_aux_bak,file_parms_bak,file_parms_lo_bak,filenamesProvided,prefix,suffix,overwrite,checkTabPos,totalTime,program_version,program_timestamp,ier)
use mpmodule
implicit none
integer IV,Z_V,appr,V_parms,quad,nexp,nexp_lo,np(2),nTries_max_HG,err_test_int_HG,nd_DCS0,nd_DCS,nd_F0,nd_F,nd_HG0,nd_HG,ndp_max,Elwert(2),Elw
logical nd_DCS_specified,checkTabPos
integer overwrite,i,j,n,ier,ftell,Z_file,nfiles,lineCount,pos,n_words0
double precision Z,ion,T(2),Ep,R_atom,pr_transition2,theta_min,theta_max(2),x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min(2),adaptThetaMin,max_min_ratio_thr,relErr_tol,tol_change_HG,totalTime,elapsed,elapsed_CPU
double precision factor(200),expn(200),factor_lo(200),expn_lo(200)
character(256) prefix,suffix,dirV_aux,dirV_aux_bak,file_parms,file_parms_bak,file_parms_lo,file_parms_lo_bak,fileName,dir
logical createFiles,filenamesProvided,numerical,exists
double precision c1,expFact1, c2,expFact2, a0, pi, alpha
data c1/0.7111d0/,c2/0.2889d0/,expFact1/0.175d0/,expFact2/1.6625d0/,ndp_max/300/
double precision DCS_prev(0:1801),screening_correction(0:1801),absErr_prev(0:1801),relErr_prev(0:1801),elapsed_prev
integer appr_bak,appr_prev,IV_prev,nEval_prev(0:1801),nd_F_prev
common /ScrCorr/ appr_prev,IV_prev,DCS_prev,screening_correction,absErr_prev,relErr_prev,nEval_prev,elapsed_prev,nd_F_prev
double precision R_1,R_2,factor_Fn
integer nuclear_model,deg_r
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model
common /rho_n_deg_r_parms/ deg_r
integer program_version
integer(8) :: program_timestamp
call SetStartTime(3)
pi=3.1415926535897932384626433832795d0
alpha=1d0/137.0359991d0
dirV_aux=dirV_aux_bak
file_parms=file_parms_bak
file_parms_lo=file_parms_lo_bak
dir=''
! Read the executable path specified on the command line:
call getarg(0,fileName)
pos=max(index(fileName,'/',.true.),index(fileName,'\',.true.))
if (pos/=0) then ! determine the path to the executable of BREMS specified on the command line
	dir=fileName
	dir(pos+1:len_trim(fileName))=' '
end if
if (dirV_aux(1:1)/='/'.and.dirV_aux(1:1)/='\'.and.index(dirV_aux,':')==0) dirV_aux=trim(dir)//dirV_aux
if (trim(file_parms)/='') file_parms=trim(dirV_aux)//file_parms
if (trim(file_parms_lo)/='') file_parms_lo=trim(dirV_aux)//file_parms_lo
nexp=0
if (IV==1) then
	if (appr<-2) appr=1
	if (appr<=0) factor(1)=1d0
else if (IV==2) then
	if (appr<-2) appr=2
	if (V_parms>3.or.V_parms<1) then
		print '(A)', 'Error: invalid value of parameter "V_parms".'
		print *
		stop
	end if
	if (V_parms==1) then
		nexp=3
		if (expn(1)>0d0.and.expn(2)<=0d0.and.expn(3)<=0d0) then
			if (factor(1)/=0d0.and.factor(1)/=1d0) then
				print '(A)', 'Error: when only one exponent of the screening function is specified, the corresponding preexponential factor must be equal to 1.'
				print *
				stop
			end if
			factor(1)=1d0
			nexp=1
		else if (expn(2)>0d0.and.expn(1)<=0d0.and.expn(3)<=0d0) then
			if (factor(2)/=0d0.and.factor(2)/=1d0) then
				print '(A)', 'Error: when only one exponent of the screening function is specified, the corresponding preexponential factor must be equal to 1.'
				print *
				stop
			end if
			factor(2)=1d0
			nexp=1
		else if (expn(3)>0d0.and.expn(1)<=0d0.and.expn(2)<=0d0) then
			if (factor(3)/=0d0.and.factor(3)/=1d0) then
				print '(A)', 'Error: when only one exponent of the function is specified, the corresponding preexponential factor must be equal to 1.'
				print *
				stop
			end if
			factor(3)=1d0
			nexp=1
		else if (expn(1)>0d0.and.expn(2)>0d0.and.expn(3)<=0d0) then
			if (factor(1)==0d0.and.factor(2)==0d0) then
				print '(A)', 'Error: when two exponents of the screening function are specified, at least one of the corresponding preexponential factors must be specified, too.'
				print *
				stop
			end if
			if (factor(1)==0d0) factor(1)=1d0-factor(2)
			if (factor(2)==0d0) factor(2)=1d0-factor(1)
			if (dabs(factor(1)+factor(2)-1d0)>1d-14) then
				print '(A)', 'Error: when only two exponents of the screening function are specified, the sum of the corresponding preexponential factors must be equal to 1.'
				print *
				stop
			end if
			nexp=2
		else if (expn(1)>0d0.and.expn(3)>0d0.and.expn(2)<=0d0) then
			if (factor(1)==0d0.and.factor(3)==0d0) then
				print '(A)', 'Error: when two exponents of the screening function are specified, at least one of the corresponding preexponential factors must be specified, too.'
				print *
				stop
			end if
			if (factor(1)==0d0) factor(1)=1d0-factor(3)
			if (factor(3)==0d0) factor(3)=1d0-factor(1)
			if (dabs(factor(1)+factor(3)-1d0)>1d-14) then
				print '(A)', 'Error: when only two exponents of the screening function are specified, the sum of the corresponding preexponential factors must be equal to 1.'
				print *
				stop
			end if
			nexp=2
		else if (expn(2)>0d0.and.expn(3)>0d0.and.expn(1)<=0d0) then
			if (factor(2)==0d0.and.factor(3)==0d0) then
				print '(A)', 'Error: when two exponents of the screening function are specified, at least one of the corresponding preexponential factors must be specified, too.'
				print *
				stop
			end if
			if (factor(2)==0d0) factor(2)=1d0-factor(3)
			if (factor(3)==0d0) factor(3)=1d0-factor(2)
			if (dabs(factor(2)+factor(3)-1d0)>1d-14) then
				print '(A)', 'Error: when only two exponents of the screening function are specified, the sum of the corresponding preexponential factors must be equal to 1.'
				print *
				stop
			end if
			nexp=2
		else if (expn(1)>0d0.and.expn(2)>0d0.and.expn(3)>0d0) then
			if (factor(1)==0d0.and.(factor(2)==0d0.or.factor(3)==0d0).or.factor(2)==0d0.and.factor(3)==0d0) then
				print '(A)', 'Error: when all three exponents of the screening function are specified, at least two of the preexponential factors must be specified, too.'
				print *
				stop
			end if
			if (factor(1)==0d0) factor(1)=1d0-factor(2)-factor(3)
			if (factor(2)==0d0) factor(2)=1d0-factor(1)-factor(3)
			if (factor(3)==0d0) factor(3)=1d0-factor(1)-factor(2)
			if (dabs(factor(1)+factor(2)+factor(3)-1d0)>1d-14) then
				print '(A)', 'Error: when all three exponents of the screening function are specified, the sum of the preexponential factors must be equal to 1.'
				print *
				stop
			end if
		else
			print '(A)', 'Error: in the case IV=2 and V_parms=1, at least one of the three exponents of the screening function must be specified explicitly.'
			print *
			stop
		end if
	else if (V_parms==2) then
		if (trim(file_parms)=='') then
			print '(A)', 'Error: parameter "file_parms" is an empty string.'
			print *
			stop
		end if
		nfiles=1
		if (quad/=0) then
			if (trim(file_parms_lo)=='') then
				print '(A)', 'Error: parameter "file_parms_lo" is an empty string.'
				print *
				stop
			end if
			nfiles=2
		end if
		factor=0d0
		expn=0d0
		factor_lo=0d0
		expn_lo=0d0
		fileName=file_parms
		do j=1,nfiles
			if (j==2) fileName=file_parms_lo
			inquire(FILE=fileName, EXIST=exists)
			if (exists) then
				open(51,file=fileName,position='APPEND')
				if (ftell(51)==0) exists=.false.
				close(51)
			end if
			if (.not.exists) then
				print '(''Error: the file "'',A,''" does not exist or is empty.'')', trim(fileName)
				print *
				stop
			end if
			open(51,file=fileName)
			ier=0
			Z_file=0
			lineCount=0
			read(51,*,iostat=ier) ! skip the header line
			do while(ier==0.and.Z_file/=Z_V)
				lineCount=lineCount+1
				read(51,*,iostat=ier) Z_file,n
			end do
			if (j==1) then
				nexp=n
			else
				nexp_lo=n
			end if
			if (ier>0.or.ier<0.and.Z_file==Z_V) then
				print '(''An input error occurred while reading the file "'',A,''".'')', trim(fileName)
				print *
				stop
			else if (Z_file/=Z_V) then
				print '(''Error: the specified value of Z (or Z_V) was not found in the file "'',A,''".'')', trim(fileName)
				print *
				stop
			else if (n<2) then
				print '(''Error: the number of the exponentials specified in the file "'',A,''" is too small.'')', trim(fileName)
				print *
				stop
			else if (n>200) then
				print '(''Error: the number of the exponentials specified in the file "'',A,''" is too large.'')', trim(fileName)
				print *
				stop
			else if (j==2.and.nexp/=nexp_lo) then
				print '(''Error: the numbers of the exponentials specified in the files "'',A,''" and "'',A,''" are different.'')', trim(file_parms),trim(file_parms_lo)
				print *
				stop
			end if
			rewind(51)
			do i=1,lineCount
				read(51,*,iostat=ier)
				if (ier/=0) then
					print '(''An input error occurred while reading the file "'',A,''".'')', trim(fileName)
					print *
					stop
				end if
			end do
			if (j==1) then
				read(51,*,iostat=ier) Z_file,n,(factor(i),expn(i),i=1,nexp)
			else
				read(51,*,iostat=ier) Z_file,n,(factor_lo(i),expn_lo(i),i=1,nexp)
			end if
			if (ier/=0) then
				print '(''An input error occurred while reading the file "'',A,''".'')', trim(fileName)
				print *
				stop
			end if
			close(51)
			if (j==1) then
				do i=1,nexp
					if (factor(i)/=0d0.and.expn(i)<=0d0) exit
				end do
				if (i<=nexp) then
					print '(''Error: at least one of the exponents specified in the file "'',A,''" is non-positive.'')', trim(fileName)
					print *
					stop
				end if
			end if
		end do
	else if (V_parms==3) then
		nexp=3
		a0=2d0*(0.75d0*pi)**(-2d0/3d0)*alpha*dble(Z_V)**(1d0/3d0)
		factor(1)=c1**2
		expn(1)=2d0*expFact1*a0
		factor(2)=2d0*c1*c2
		expn(2)=(expFact1+expFact2)*a0
		factor(3)=c2**2
		expn(3)=2d0*expFact2*a0
	end if
end if

ier=0

if (appr>0.or.IV/=1.and.IV/=2) return

call mpgetprecwords(n_words0)

if (appr==0) then
	Elw=Elwert(1)
else
	Elw=Elwert(2)
end if
if (Ep==0d0) Elw=0

if (nd_DCS0<0.or.nd_DCS0>ndp_max) then
	print '(''Error in BORN_SM_APPR: parameter "nd_DCS" cannot be negative or greater than'',I4,''.'')', ndp_max
	print *
	stop
end if
call NuclearParameters(Z,T,Ep,0)
nd_DCS=nd_DCS0
if (appr==0.or.(T(1)<T1_scrCorr_mode_thr.or.nuclear_model>0).and.appr<0) then
	if (nuclear_model>0.and.nd_DCS/=0) then
		if (nd_DCS_specified) print '(A)', 'Warning: The exact analytical expression of the Born-approximation DDCS cannot be applied in the case of a finite nucleus (parameter nd_DCS will be reset to 0).'
		nd_DCS=0
	end if
end if

appr_bak=appr
if ((IV==2.and.T(1)<T1_scrCorr_mode_thr.or.nuclear_model>0).and.appr<0.and.(appr_prev/=0.or.IV_prev/=IV)) then
	appr=0
	createFiles=.false.
else
	createFiles=.true.
end if

1 continue

! Born or Sommerfeld-Maue approximation with or without the screening correction.
! The screening correction corresponds to the case of a screening function equal to
! a linear combination of up to 200 decaying exponentials.
numerical=appr<0.or.nd_DCS==0
call SaveCurTime()
if (R_atom/=0d0) then
	if (dabs(R_atom)<1d0) then
		R_atom=0d0
	else if (nd_DCS/=0.and.(appr==0.or.appr<0.and.IV==2)) then
		print '(A)', 'Warning: The exact analytical expression of the Born-approximation DDCS cannot be applied in the case of a truncated interaction potential (parameter nd_DCS will be reset to 0).'
		nd_DCS=0
		numerical=.true.
	end if
end if		
if (nd_F0<0.or.nd_F0>ndp_max) then
	print '(''Error in BORN_SM_APPR: parameter "nd_F" cannot be negative or greater than'',I4,''.'')', ndp_max
	print *
	stop
end if
if (numerical) nd_F=nd_F0
if (nd_HG0<0.or.nd_HG0>ndp_max) then
	print '(''Error in BORN_SM_APPR: parameter "nd_HG" cannot be negative or greater than'',I4,''.'')', ndp_max
	print *
	stop
end if
nd_HG=nd_HG0
if (appr==0) then
	adaptThetaMin=adapt_theta_min(1)
else
	adaptThetaMin=adapt_theta_min(2)
end if
if (IV==2) then
	if (appr==0) then
		if (appr_bak==0) then
			if (Elw==0) then
				write(6,'(A)',advance='NO') 'The screened Born approximation will be applied.'
			else
				write(6,'(A)',advance='NO') 'The screened Born approximation with the Elwert factor will be applied.'
			end if
		else if (Elw==0) then
			write(6,'(A)',advance='NO') 'The screening correction will be calculated using the Born approximation.'
		else
			write(6,'(A)',advance='NO') 'The screening correction will be calculated using the Born approximation with the Elwert factor.'
		end if
		if (numerical) then
			print '(A)', ' The DDCS will be calculated by adaptive numerical integration of the TDCS.'
		else
			print '(A)', ' The analytical expression of the DDCS will be used.'
		end if
	else if (appr==-1) then
		if (Elw==0) then
			print '(A)', 'The leading-order Sommerfeld-Maue approximation with the screening correction will be applied.'
		else
			print '(A)', 'The leading-order Sommerfeld-Maue approximation and the screening correction with the Elwert factor will be applied.'
		end if
	else if (appr==-2) then
		if (Elw==0) then
			print '(A)', 'The Sommerfeld-Maue approximation with the next-to-leading-order correction and the screening correction will be applied.'
		else
			print '(A)', 'The Sommerfeld-Maue approximation with the next-to-leading-order correction, and the screening correction with the Elwert factor will be applied.'
		end if
	end if
else if (appr==0) then
	if (Elw==0) then
		print '(A)', 'The Born approximation for the case of unscreened Coulomb potential will be applied.'
	else
		print '(A)', 'The Born approximation with the Elwert factor for the case of unscreened Coulomb potential will be applied.'
	end if
else if (appr==-1) then
	print '(A)', 'The leading-order Sommerfeld-Maue approximation for the case of unscreened Coulomb potential will be applied.'
else if (appr==-2) then
	print '(A)', 'The Sommerfeld-Maue approximation for the case of unscreened Coulomb potential with the next-to-leading-order correction will be applied.'
end if
if (.not.numerical) then ! Evaluation of the exact analytical expression of the screened Born-approximation DDCS
	if (IV==1) then ! use double precision
		if (nd_DCS>15) print '(A)', 'Warning: Parameter nd_DCS has been reset to 15, because the exact analytical expression of the Born-approximation DDCS in the case of unscreened Coulomb potential (IV=1) is always evaluated at double precision.'
		nd_DCS=15
	else if (nd_DCS<15) then ! reset to the default precision
		nd_DCS=200
	else if (nd_DCS<22) then ! use double precision
		if (nd_DCS/=15) print '(A)', 'Values of parameter "nd_DCS" from 16 to 21 are equivalent to nd_DCS=15 (double precision).'
		nd_DCS=15
	else if (nd_DCS<37) then ! use quadruple precision
		if (nd_DCS/=30) print '(A)', 'Values of parameter "nd_DCS" from 22 to 29 and from 31 to 36 are equivalent to nd_DCS=30 (quadruple precision).'
		nd_DCS=30
	end if
	nd_F=-nd_DCS
else ! Numerical integration of the Bethe-Heitler TDCS with the atomic form factor derived from the multiple-exponential approximation of the screening function,
		! or of the Sommerfeld-Maue TDCS with the screening correction
	if (nd_F<15) then ! reset to the default precision
		nd_F=30
	else if (nd_F<22) then ! use double precision
		if (nd_F/=15) print '(A)', 'Values of parameter "nd_F" from 16 to 21 are equivalent to nd_F=15 (double precision).'
		nd_F=15
	else if (nd_F<37) then ! use quadruple precision
		if (nd_F/=30) print '(A)', 'Values of parameter "nd_F" from 22 to 29 and from 31 to 36 are equivalent to nd_F=30 (quadruple precision).'
		nd_F=30
	end if
end if
if (appr<0) then ! Numerical integration of the Sommerfeld-Maue TDCS with or without the screening correction
	if (nd_HG<=15) then ! reset to the default precision
		nd_HG=15
	else if (nd_HG<22) then ! use double precision
		print '(A)', 'Values of parameter "nd_HG" from 16 to 21 are equivalent to nd_HG=15 (double precision).'
		nd_HG=15
	else if (nd_HG<37) then ! use quadruple precision
		if (nd_HG/=30) print '(A)', 'Values of parameter "nd_HG" from 22 to 29 and from 31 to 36 are equivalent to nd_HG=30 (quadruple precision).'
		nd_HG=30
	end if
end if
call AdjustStartTime()
call Born_SM(Z,T,Ep,IV,Z_V,ion,appr,appr_bak,R_atom,pr_transition2,nexp,factor,expn,factor_lo,expn_lo,theta_min,theta_max,np,nd_F,nd_HG,ndp_max,x_HG_transform_thr,T1_scrCorr_mode_thr,adaptThetaMin,&
	Elw,max_min_ratio_thr,relErr_tol,tol_change_HG,nTries_max_HG,err_test_int_HG,createFiles,filenamesProvided,prefix,suffix,overwrite,checkTabPos,program_version,program_timestamp,ier)

if (appr/=appr_bak) then
	appr=appr_bak
	createFiles=.true.
	print *
	goto 1
end if

call mpsetprecwords(n_words0)

call GetElapsedTime(3,elapsed,elapsed_CPU)
call SaveCurTime()
print *
if (totalTime<5d-2.and.elapsed>=10d0*totalTime) then
	print '(''Subroutine BORN_SM_APPR: elapsed time ='',F10.1,'' s'')', elapsed
else
	print '(''Subroutine BORN_SM_APPR: elapsed time ='',F10.1,'' s (total time = '',F10.1,'' s)'')', elapsed, totalTime+elapsed
end if
print *
call AdjustStartTime()
totalTime=totalTime+elapsed
return
end

subroutine Born_SM(Z,T,Ep,IV,Z_V,ion,appr,appr_file,R_atom0,pr_transition2,nexp,factor,expn,factor_lo,expn_lo,theta_min_deg,theta_max_deg,np0,&
	nd_F,nd_HG,ndp_max,x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,Elwert,max_min_ratio_thr,relErr_tol,tol_change_HG,nTries_max_HG,err_test_int_HG,&
	createFiles,filenamesProvided,prefix,suffix,overwrite,checkTabPos,program_version,program_timestamp,ier)
use quadruple_precision
use mpmodule
implicit none

interface
subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
end subroutine WriteErrorMessage
end interface

external rho_n_deg_r
integer iZ,IV,Z_V,appr,appr_file,appr_,nexp,nexp_,nexp_DP,nexp_QP,nexp_MP,np0(2),np(2),nTries_max_HG,err_test_int_HG,nd_F,nd_F_,nd_HG,nd_HG_,ndp_max,Elwert,overwrite,key,nEval(0:1801),nEval_DCS_sum,npoints,i,j,n,ier,size,ftell
double precision :: Z,ion,T(2),Ep,R_atom0,pr_transition2,R_atom_min,theta_min_deg,theta_min,theta_max_deg(2),theta_max(2),d_theta(2),theta(1801),theta_deg(1801),absErr(0:1801),relErr(0:1801),q_thr_factor=5d-7
double precision x_HG_transform_thr,T1_scrCorr_mode_thr,adapt_theta_min,max_min_ratio_thr,relErr_tol,tol_change_HG,relErr_max
logical createFiles,filenamesProvided,checkTabPos,numerical,exists
double precision factor(200),expn(200),factor_lo(200),expn_lo(200),emc2,pi_,Compton,degFactor,alpha,Z_alpha_beta1,Z_alpha_beta2,Elwert_factor
double precision DCS(0:1801),DCS_integral,DDCS,relDiff,u,v,x1
character(256) fileName0,fileName_DCS,fileName_ShapeFn,prefix,suffix,buffer,apprStr,dir_DCS,FileNameRoot,fn
integer n_reg,npoints_NC,n_smallAngleFractEndpoint,pos,pos1,pos2,unlink
parameter(npoints_NC=11)
double precision DCS_int,factor_NC,coef_NC0(npoints_NC),coef_NC(npoints_NC,2),d_theta_NC(2),smallAngleFraction_final
! Coefficients of the tenth-order (eleven-point) Newton-Cotes formula:
data coef_NC0/16067d0,106300d0,-48525d0,272400d0,-260550d0,427368d0,-260550d0,272400d0,-48525d0,106300d0,16067d0/
data emc2/0.5109989461d0/pi_/3.1415926535897932384626433832795d0/Compton/386.1592679588d0/
double precision c1,expFact1, c2,expFact2
data c1/0.7111d0/,c2/0.2889d0/,expFact1/0.175d0/,expFact2/1.6625d0/
character(1) tab
double precision elapsed,elapsed_CPU,timeOfCall

double precision e1,e2,k,p1,p2,R_atom,a(0:200),b(0:200),b2(0:200),b2_inv(0:200),expRa(0:200),Z_fraction_Ra,q_thr,F2_0,upperBound_Fn,R_1_,R_2_,q_thr_n,Fn_0,sum_fact
common /ekp_DP/ e1,e2,k,p1,p2
common /Vparms/ a,b,b2,b2_inv,expRa,Z_fraction_Ra,nexp_DP
type (quad) T_QP(2),Ep_QP,emc2_QP,one_QP,e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP,ion_QP,a_QP(0:200),b_QP(0:200),b2_QP(0:200),b2_inv_QP(0:200),expRa_QP(0:200),Z_fraction_Ra_QP,R_atom_QP,q_thr_QP,F2_0_QP,R_1_QP,R_2_QP,q_thr_n_QP,Fn_0_QP
common /ekp_QP/ e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
common /Vparms_QP/ a_QP,b_QP,b2_QP,b2_inv_QP,expRa_QP,Z_fraction_Ra_QP,R_atom_QP,q_thr_QP,F2_0_QP,R_1_QP,R_2_QP,q_thr_n_QP,Fn_0_QP,nexp_QP
type (mp_real) T_MP(2),Ep_MP,emc2_MP,one_MP,e1_MP,e2_MP,k_MP,p1_MP,p2_MP,ion_MP,a_MP(0:200),b_MP(0:200),b2_MP(0:200),b2_inv_MP(0:200),expRa_MP(0:200),Z_fraction_Ra_MP,R_atom_MP,q_thr_MP,F2_0_MP,R_1_MP,R_2_MP,q_thr_n_MP,Fn_0_MP,sum_fact_MP
common /ekp_MP/ e1_MP,e2_MP,k_MP,p1_MP,p2_MP
common /Vparms_MP/ a_MP,b_MP,b2_MP,b2_inv_MP,expRa_MP,Z_fraction_Ra_MP,R_atom_MP,q_thr_MP,F2_0_MP,R_1_MP,R_2_MP,q_thr_n_MP,Fn_0_MP,nexp_MP

double precision p11,p22,p12,px1,px2,e11,e22,e12
common /pprod/ p11,p22,p12,px1,px2
common /eprod/ e11,e22,e12
type (quad) p11_QP,p22_QP,p12_QP,px1_QP,px2_QP,e11_QP,e22_QP,e12_QP
common /pprod_QP/ p11_QP,p22_QP,p12_QP,px1_QP,px2_QP
common /eprod_QP/ e11_QP,e22_QP,e12_QP
double precision d1,d2,q2,uv,Nfact,k2,kp12,kp21,m,km,a1,a2,aZ
logical nlo,ok
common /TDCS_aux/ u,v,x1,nd_F_,appr_
common /Born_SM_aux/ d1,d2,q2,uv,R_atom,q_thr,F2_0,R_1_,R_2_,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp_
common /SM_aux/ Nfact,k2,kp12,kp21,m,km,a1,a2,aZ,nlo
type (quad) Nfact_QP,k2_QP,kp12_QP,kp21_QP,m_QP,km_QP,a1_QP,a2_QP,aZ_QP,one,two,four
type (quad) VF_QP,WF_factor_QP
common /SM_aux_QP/ Nfact_QP,k2_QP,kp12_QP,kp21_QP,m_QP,km_QP,a1_QP,a2_QP,aZ_QP,VF_QP,WF_factor_QP
integer order_init,order_max,nSets,n_words0,n_words1,n_words_max,startPrec
double precision tol_term,transform_thr,tol_change_HG_,relChangeHG_max
integer nSetsMax,err_test_int_HG_,nTries_max_HG_
integer*8 counter_HG
parameter (nSetsMax=10) ! This statament must match the corresponding statements in subroutines "CHypergeom..."
logical ln,storeCoefs,init_DP(nSetsMax),init2_DP(nSetsMax),init_QP(nSetsMax),init2_QP(nSetsMax),init_MP(nSetsMax),init2_MP(nSetsMax)
common /HGcontrol1/ tol_term,order_init,order_max
common /HGcontrol2/ transform_thr,ln,storeCoefs,nSets
common /HGcontrol3/ init_DP,init2_DP,init_QP,init2_QP,init_MP,init2_MP
common /HGcontrol4/ n_words1,startPrec,tol_change_HG_,relChangeHG_max,nTries_max_HG_,err_test_int_HG_,counter_HG

double precision mass,Rn,lred_Rn_thr,Rn_max,Rc,R_1,R_2,factor_Fn
integer nuclear_model,Rn_grid,deg_r
common /nuclear_parms/ mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model
common /rho_n_deg_r_parms/ deg_r
double precision lowerBound(1),upperBound(1),res(2),abserr2(1)
integer :: maxpts=150000,nw,neval2
double precision, allocatable :: work(:)

double precision DCS_prev(0:1801),DCS_0(0:1801),DCS_integral_0,screening_correction(0:1801),absErr_prev(0:1801),relErr_prev(0:1801),elapsed_prev,Zi
integer appr_prev,IV_prev,nEval_prev(0:1801),nd_F_prev
logical scr_corr
common /ScrCorr/ appr_prev,IV_prev,DCS_prev,screening_correction,absErr_prev,relErr_prev,nEval_prev,elapsed_prev,nd_F_prev

integer :: nWriteAttempts_max=20

integer program_version
integer(8) :: program_timestamp,DCS_timestamp=0

call SetStartTime(1)
ier=0
counter_HG=0
tab=char(9)
buffer=' in BORN_SM_APPR'
call Check_Z_E_theta(Z,Z_V,T,Ep,theta_min_deg,theta_max_deg,np0,theta_min,theta_max,np,d_theta,theta,theta_deg,npoints,buffer)

! IV specifies the type of the central potential:
!	IV = 1 corresponds to the point-Coulomb (unscreened) potential,
!	IV = 2 corresponds to the screening function equal to the sum of nexp exponential terms (and optionally a constant term).
if (IV<1.or.IV>2) then
	print '(A)', 'Error in BORN_SM_APPR: invalid value of IV.'
	print *
	stop
end if
numerical=appr<0.or.nd_F>0
if (x_HG_transform_thr<0.5d0.or.x_HG_transform_thr>1d0) then
	print '(A)', 'Error in BORN_SM_APPR: "x_HG_transform_thr" cannot be less than 0.5 or greater than 1.'
	print *
	stop
end if
if (adapt_theta_min<0d0.and.npoints==0) then
	print '(A)', 'Error in BORN_SM_APPR: "adapt_theta_min" cannot be negative when only the single differential cross section is required (np1=np2=0).'
	print *
	stop
end if
if (adapt_theta_min>1d0) then
	print '(A)', 'Error in BORN_SM_APPR: "adapt_theta_min" cannot be greater than 1 (deg).'
	print *
	stop
end if
if (adapt_theta_min>0d0) adapt_theta_min=adapt_theta_min/18d1*pi_

if (Elwert<0.or.Elwert>1) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "Elwert" must be equal to 0 or 1.'
	print *
	stop
end if

if (relErr_tol<=0d0) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "relErr_tol" must be positive.'
	print *
	stop
end if
if (relErr_tol>1d-2) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "relErr_tol" cannot be greater than 0.01.'
	print *
	stop
end if

if (tol_change_HG<0d0.or.tol_change_HG>1d-1) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "tol_change_HG" cannot be less than 0 or greater than 0.1.'
	print *
	stop
end if

if (nTries_max_HG<1.or.nTries_max_HG>9) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "nTries_max_HG" cannot be less than 1 or greater than 9.'
	print *
	stop
end if

if (err_test_int_HG==0) then
	print '(A)', 'Error in BORN_SM_APPR: parameter "err_test_int_HG" cannot be zero.'
	print *
	stop
end if

R_atom=R_atom0
! R_atom is the atomic radius, i.e., V(r) = 0 for r > R_atom. If R_atom = 0, then it will not be used. If this parameter
! is negative, then it is interpreted as the opposite of the factor that must be used for multiplying the inverse minimum
! momentum transfer in order to calculate the value of R_atom.

! If pr_transition2 > 0, then it is interpreted as the minimum value of p(2)*R_atom. Otherwise, it is interpreted as
! the opposite of the minimum value of R_atom.

if (appr_file==0) then
	apprStr='Born'
else if (appr_file==-1) then
	apprStr='SM_LO'
else if (appr_file==-2) then
	apprStr='SM_NLO'
end if
if (IV==2) apprStr=trim(apprStr)//'_screened'
iZ=idnint(Z)
if (.not.filenamesProvided) then
	fileName0=' '
	if (trim(prefix)=='.') then
		if (trim(suffix)/='') then
			! If "prefix" is '.', then parameter "suffix" must be the "root" of the output file name (without the
			! output prefix). If the specified file name includes the folder name, then the output prefixes
			! "DCS_Born_" and "ShapeFn_Born_" (or other prefixes, depending on apprStr) will be added to the
			! folder name (the corresponding folders must exist), otherwise all output files will be placed in the
			! current folder.
			fileName0=suffix
			suffix=''
		end if
		prefix=''
	end if
	if (len_trim(fileName0)==0) fileName0=FileNameRoot(iZ,T(1),Ep)
	fileName_DCS=trim(prefix)//'DCS_'//trim(apprStr)//'_'//trim(fileName0)//trim(suffix)//'.txt'
	fileName_ShapeFn=trim(prefix)//'ShapeFn_'//trim(apprStr)//'_'//trim(fileName0)//trim(suffix)//'.txt'
else
	fileName_ShapeFn=prefix
	fileName_DCS=suffix
end if
dir_DCS=''
pos1=index(fileName_DCS,'\',.true.)
pos2=index(fileName_DCS,'/',.true.)
pos=max0(pos1,pos2)
if (pos>0) then
	dir_DCS=fileName_DCS
	dir_DCS(pos+1:len_trim(fileName_DCS))=' '
end if
if (npoints>0.and.overwrite==0) then
	inquire(FILE=fileName_DCS, EXIST=exists)
	if (exists) then
		open(50,file=fileName_DCS,position='APPEND')
		size=ftell(50)
		close(50)
		if (size==0) exists=.false.
	end if
	if (exists) then
		inquire(FILE=fileName_ShapeFn, EXIST=exists)
		if (exists) then
			open(50,file=fileName_ShapeFn,position='APPEND')
			size=ftell(50)
			close(50)
			if (size==0) exists=.false.
		end if
	end if
	if (exists) then
		print '(A)', 'The cross section data files already exist and they will not be overwritten. Use option "overwrite=1" to overwrite an existing file with cross section data.'
		print *
		stop
	end if
end if

alpha=1d0/137.0359991d0
aZ=Z*alpha

! Convert the energies to relativistic units (m = c = h/(2*pi) = 1):
e1=1d0+T(1)/emc2
p1=dsqrt((e1+1d0)*T(1)/emc2)
e2=1d0+T(2)/emc2
p2=dsqrt((e2+1d0)*T(2)/emc2)
k=Ep/emc2

e11=e1*e1
e22=e2*e2
e12=e1*e2

Ep_QP=quad(Ep,0d0)
T_QP(1)=quad(T(1),0d0)
T_QP(2)=T_QP(1)-Ep_QP
emc2_QP=quad(emc2,0d0)
one_QP=quad(1d0,0d0)
e1_QP=one_QP+T_QP(1)/emc2_QP
p1_QP=sqrt((e1_QP+one_QP)*T_QP(1)/emc2_QP)
e2_QP=one_QP+T_QP(2)/emc2_QP
p2_QP=sqrt((e2_QP+one_QP)*T_QP(2)/emc2_QP)
k_QP=Ep_QP/emc2_QP

e11_QP=e1_QP*e1_QP
e22_QP=e2_QP*e2_QP
e12_QP=e1_QP*e2_QP

if (numerical) then
	call Default_R_atom_pr_transition2(R_atom,IV,ion,pr_transition2,Ep,T(1),p2,.false.)
	call Ra(R_atom,R_atom_min,0d0,0d0,0,0,pr_transition2,T(1),p1,p2,k)
end if

appr_=appr
nd_F_=nd_F
nd_HG_=nd_HG
nexp_=nexp
nexp_DP=nexp
q_thr=0d0
R_1_=R_1
R_2_=R_2
relErr_max=0d0
nEval_DCS_sum=0
relChangeHG_max=0d0
DCS(0)=0d0
nEval(0)=0
absErr(0)=0d0
relErr(0)=0d0
DCS_integral=0d0
DCS_integral_0=0d0
n_words1=0
if (appr<0) then ! Auxiliary variables for Sommerfeld-Maue approximation
	if (k/=0d0) then
		p11=p1*p1
		p22=p2*p2
		k2=2d0*k
		kp12=k2*p1/p2
		kp21=k2*p2/p1
		m=2d0*(e12+p1*p2-1d0)
		km=k2**2/m
		a1=e1/p1*aZ
		a2=e2/p2*aZ
		Nfact=4d0*pi_**2*a1*a2/(dexp(2d0*pi_*a1)-1d0)/(1d0-dexp(-2d0*pi_*a2))
	else
		p11_QP=p1_QP*p1_QP
		p22_QP=p2_QP*p2_QP
		one=quad(1d0,0d0)
		two=quad(2d0,0d0)
		four=quad(4d0,0d0)
		k2_QP=two*k_QP
		kp12_QP=k2_QP*p1_QP/p2_QP
		kp21_QP=k2_QP*p2_QP/p1_QP
		m_QP=two*(e12_QP+p1_QP*p2_QP-one)
		km_QP=k2_QP**2/m_QP
		aZ_QP=quad(aZ,0d0)
		a1_QP=e1_QP/p1_QP*aZ_QP
		a2_QP=e2_QP/p2_QP*aZ_QP
		VF_QP=(exp(pi*a1_QP)-exp(-pi*a1_QP))/(two*pi*a1_QP)
		WF_factor_QP=(exp(pi*a1_QP)-exp(-pi*a1_QP))/(two*pi*aZ_QP)*p1_QP
		Nfact_QP=four*pi**2*a1_QP*a2_QP/(exp(two*pi*a1_QP)-one)/(one-exp(-two*pi*a2_QP))
	end if
	nlo=(appr==-2)
	! Initialize the parameters that control the calculation of the complex hypergeometric series:
	tol_term=1d-20
	order_init=1000
	order_max=1000000
	ln=.false.
	transform_thr=x_HG_transform_thr
	storeCoefs=.true.
	nSets=2
	init_DP=.true.
	init2_DP=.true.
	init_QP=.true.
	init2_QP=.true.
	init_MP=.true.
	init2_MP=.true.
	if (tol_change_HG==0d0.and.nTries_max_HG>1) then
		nTries_max_HG=1
		print '(A)', 'Parameter "nTries_max_HG" has been reset to 1, because tol_change_HG = 0.'
	end if
	if (nd_HG<22) then
		startPrec=1
	else if (nd_HG<37) then
		startPrec=2
	else
		startPrec=3
		call mpgetprecwords(n_words0)
		call mpsetprec(nd_HG)
		call mpgetprecwords(n_words1)
		if (nTries_max_HG>1) then
			call mpsetprec(ndp_max)
			call mpgetprecwords(n_words_max)
			if ((n_words_max-n_words1)/2+1<nTries_max_HG) then
				nTries_max_HG=(n_words_max-n_words1)/2+1
				print '(''Warning: parameter "nTries_max_HG" has been reduced to'',I2,'', because the number of significant digits cannot exceed'',I4,''.'')', nTries_max_HG,ndp_max
			end if
		end if
		call mpsetprecwords(n_words0)
	end if
	if (tol_change_HG>0d0.and.nTries_max_HG==1) then
		tol_change_HG=0d0
		print '(A)', 'Parameter "tol_change_HG" has been reset to 0, because nTries_max_HG = 1.'
	end if
	tol_change_HG_=tol_change_HG
	nTries_max_HG_=nTries_max_HG
	err_test_int_HG_=err_test_int_HG
end if
if (numerical.or.IV==2) then ! Born or Sommerfeld-Maue approximation with or without the screening correction.
! The screening correction is calculated for the case of screening function equal to a linear combination of nexp exponentials and optionally a constant term (in the case IV=1, nexp=0)
	if (abs(nd_F)<22) then ! Auxiliary variables for double-precision calculation of the atomic form factor or of the analytical DDCS
		b(0)=0d0
		b2(0)=0d0
		b2_inv(0)=0d0
		sum_fact=0d0
		F2_0=0d0
		do i=1,nexp
			a(i)=factor(i)
			b(i)=expn(i)
			b2(i)=b(i)**2
			b2_inv(i)=1d0/b2(i)
			sum_fact=sum_fact+a(i)
		end do
		if (IV==1) then ! nexp = 0, ion = 0
			a(0)=1d0 
		else
			a(0)=ion
		end if
		do i=1,nexp
			a(i)=(a(i)/sum_fact)*(1d0-ion)
		end do
		if (numerical) then
			if (R_atom>0d0) then
				Z_fraction_Ra=0d0
				do i=0,nexp
					expRa(i)=dexp(-b(i)*R_atom)
					Z_fraction_Ra=Z_fraction_Ra+a(i)*(1d0+b(i)*R_atom)*expRa(i)
				end do
				Z_fraction_Ra=Z_fraction_Ra/R_atom ! Fraction of electron charge at r > R_atom, divided by R_atom
			else
				expRa=0d0
			end if
			if (ion==0d0.or.R_atom>0d0) F2_0=a(0)*R_atom**2/6d0
			if (R_atom>0d0) then
				q_thr=1d0/R_atom
				do i=1,nexp
					F2_0=F2_0-a(i)*(R_atom**2/3d0+R_atom/b(i)+b2_inv(i))*expRa(i)
					if (b(i)<q_thr) q_thr=b(i)
				end do
				q_thr=q_thr_factor*q_thr
			end if
			if (R_1>0d0) then ! nuclear_model = 1 or 2
				if (R_2<=R_1) then
					q_thr_n=q_thr_factor/R_1
				else
					q_thr_n=q_thr_factor/R_2
				end if
				Fn_0=-0.1d0*R_1**2
				if (R_2>0d0) Fn_0=Fn_0-0.1d0*R_2**2
			else if (R_1<0d0) then ! nuclear_model = 3
				q_thr_n=q_thr_factor/Rn_max
			end if
		end if
	else if (abs(nd_F)<37) then ! Auxiliary variables for quadruple-precision calculation of the atomic form factor or of the analytical DDCS
		ion_QP=quad(ion,0d0)
		b_QP(0)=quad(0d0,0d0)
		b2_QP(0)=quad(0d0,0d0)
		b2_inv_QP(0)=quad(0d0,0d0)
		F2_0_QP=quad(0d0,0d0)
		do i=1,nexp
			a_QP(i)=quad(factor(i),factor_lo(i))
			b_QP(i)=quad(expn(i),expn_lo(i))
			b2_QP(i)=b_QP(i)**2
			b2_inv_QP(i)=one_QP/b2_QP(i)
		end do
		if (IV==1) then ! nexp = 0, ion = 0
			a_QP(0)=one_QP
		else
			a_QP(0)=ion_QP
		end if
		do i=1,nexp
			a_QP(i)=a_QP(i)*(one_QP-ion_QP)
		end do
		if (numerical) then
			R_atom_QP=quad(R_atom,0d0)
			if (R_atom>0d0) then
				Z_fraction_Ra_QP=quad(0d0,0d0)
				do i=0,nexp
					expRa_QP(i)=exp(-b_QP(i)*R_atom_QP)
					Z_fraction_Ra_QP=Z_fraction_Ra_QP+a_QP(i)*(one_QP+b_QP(i)*R_atom_QP)*expRa_QP(i)
				end do
				Z_fraction_Ra_QP=Z_fraction_Ra_QP/R_atom_QP
			else
				do i=0,nexp
					expRa_QP(i)=quad(0d0,0d0)
				end do
			end if
			if (ion==0d0.or.R_atom>0d0) F2_0_QP=a_QP(0)*R_atom_QP**2/quad(6d0,0d0)
			if (R_atom>0d0) then
				q_thr_QP=one_QP/R_atom_QP
				do i=1,nexp
					F2_0_QP=F2_0_QP-a_QP(i)*(R_atom_QP**2/quad(3d0,0d0)+R_atom_QP/b_QP(i)+b2_inv_QP(i))*expRa_QP(i)
					if (b_QP(i)<q_thr_QP) q_thr_QP=b_QP(i)
				end do
				q_thr_QP=q_thr_factor*q_thr_QP
			end if
			R_1_QP=quad(R_1,0d0)
			R_2_QP=quad(R_2,0d0)
			if (R_1>0d0) then ! nuclear_model = 1 or 2
				if (R_2<=R_1) then
					q_thr_n_QP=q_thr_factor/R_1_QP
				else
					q_thr_n_QP=q_thr_factor/R_2_QP
				end if
				Fn_0_QP=-quad(0.1d0,0d0)*R_1_QP**2
				if (R_2>0d0) Fn_0_QP=Fn_0_QP-quad(0.1d0,0d0)*R_2_QP**2
			else if (R_1<0d0) then ! nuclear_model = 3
				q_thr_n_QP=q_thr_factor/quad(Rn_max,0d0)
			end if
		end if
		nexp_QP=nexp
	else ! Auxiliary variables for multiple-precision calculation of the atomic form factor or of the analytical DDCS
		call mpsetprec(abs(nd_F)) ! this multiple-precision level is the "primary one" (i.e., it will be restored after changing)
		Ep_MP=MPREALD(Ep)
		T_MP(1)=MPREALD(T(1))
		T_MP(2)=T_MP(1)-Ep_MP
		emc2_MP=MPREALD(emc2)
		one_MP=MPREAL('1.d0')
		e1_MP=one_MP+T_MP(1)/emc2_MP
		p1_MP=sqrt((e1_MP+one_MP)*T_MP(1)/emc2_MP)
		e2_MP=one_MP+T_MP(2)/emc2_MP
		p2_MP=sqrt((e2_MP+one_MP)*T_MP(2)/emc2_MP)
		k_MP=Ep_MP/emc2_MP
		sum_fact_MP=MPREAL('0.d0')
		ion_MP=MPREALD(ion)
		b_MP(0)=MPREAL('0.d0')
		b2_MP(0)=MPREAL('0.d0')
		b2_inv_MP(0)=MPREAL('0.d0')
		F2_0_MP=MPREAL('0.d0')
		do i=1,nexp
			a_MP(i)=MPREALD(factor(i))+MPREALD(factor_lo(i))
			b_MP(i)=MPREALD(expn(i))+MPREALD(expn_lo(i))
			b2_MP(i)=b_MP(i)**2
			b2_inv_MP(i)=one_MP/b2_MP(i)
			sum_fact_MP=sum_fact_MP+a_MP(i)
		end do
		if (IV==1) then ! nexp = 0, ion = 0
			a_MP(0)=one_MP
		else
			a_MP(0)=ion_MP
		end if
		do i=1,nexp
			a_MP(i)=(a_MP(i)/sum_fact_MP)*(one_MP-ion_MP)
		end do
		if (numerical) then
			R_atom_MP=MPREALD(R_atom)
			if (R_atom>0d0) then
				Z_fraction_Ra_MP=MPREAL('0.d0')
				do i=0,nexp
					expRa_MP(i)=exp(-b_MP(i)*R_atom_MP)
					Z_fraction_Ra_MP=Z_fraction_Ra_MP+a_MP(i)*(one_MP+b_MP(i)*R_atom_MP)*expRa_MP(i)
				end do
				Z_fraction_Ra_MP=Z_fraction_Ra_MP/R_atom_MP
			else
				do i=0,nexp
					expRa_MP(i)=MPREAL('0.d0')
				end do
			end if
			if (ion==0d0.or.R_atom>0d0) F2_0_MP=a_MP(0)*R_atom_MP**2/MPREAL('6.d0')
			if (R_atom>0d0) then
				q_thr_MP=one_MP/R_atom_MP
				do i=1,nexp
					F2_0_MP=F2_0_MP-a_MP(i)*(R_atom_MP**2/MPREAL('3.d0')+R_atom_MP/b_MP(i)+b2_inv_MP(i))*expRa_MP(i)
					if (b_MP(i)<q_thr_MP) q_thr_MP=b_MP(i)
				end do
				q_thr_MP=MPREALD(q_thr_factor)*q_thr_MP
			end if
			R_1_MP=MPREALD(R_1)
			R_2_MP=MPREALD(R_2)
			if (R_1>0d0) then ! nuclear_model = 1 or 2
				if (R_2<=R_1) then
					q_thr_n_MP=MPREALD(q_thr_factor)/R_1_MP
				else
					q_thr_n_MP=MPREALD(q_thr_factor)/R_2_MP
				end if
				Fn_0_MP=-MPREAL('0.1d0')*R_1_MP**2
				if (R_2>0d0) Fn_0_MP=Fn_0_MP-MPREAL('0.1d0')*R_2_MP**2
			else if (R_1<0d0) then ! nuclear_model = 3
				q_thr_n_MP=MPREALD(q_thr_factor)/MPREALD(Rn_max)
			end if
		end if
		nexp_MP=nexp
	end if
end if
if (R_1<0d0) then ! nuclear_model = 3
	lowerBound(1)=0d0
	upperBound(1)=Rc
	upperBound_Fn=Rc
	nw=(maxpts/30+1)*5+8
	allocate(work(nw))
	deg_r=4
	call ADAPT(1,1,lowerBound,upperBound,15,maxpts,rho_n_deg_r,0d0,1d-12,2,nw,0,res,abserr2,neval2,ier,work)
	if (ier/=0) then
		print '(A)', 'An error occurred during numerical integration in subroutine Born_SM.'
		print *
		stop
	end if
	Fn_0=-res(1)/6d0
	if (nd_F>=22.and.nd_F<37) then
		Fn_0_QP=quad(Fn_0,0d0)
	else if (nd_F>=37) then
		Fn_0_MP=MPREALD(Fn_0)
	end if
end if
Z_alpha_beta1=aZ/dsqrt(1d0-1d0/(1d0+T(1)/emc2)**2)
Z_alpha_beta2=aZ/dsqrt(1d0-1d0/(1d0+T(2)/emc2)**2)
if (Elwert/=0) then
	Elwert_factor=(Z_alpha_beta2/Z_alpha_beta1)*(1d0-dexp(-2d0*pi_*Z_alpha_beta1))/(1d0-dexp(-2d0*pi_*Z_alpha_beta2))
else
	Elwert_factor=1d0
end if

if (npoints>0) then
	factor_NC=5d0/299376d0
	n_reg=1
	if (np(2)>0) n_reg=2
	do i=1,n_reg
		d_theta_NC(i)=factor_NC*d_theta(i)
		do j=1,npoints_NC
			coef_NC(j,i)=coef_NC0(j)*d_theta_NC(i)
		end do
	end do
end if

scr_corr=appr<0.and.(IV==2.or.nuclear_model>0).and.appr_prev==0.and.IV_prev==IV
if (appr<0.or.(IV/=2.and.nuclear_model==0).or.appr_prev/=0.or.IV_prev/=IV) then
	if (scr_corr) then ! switch off the screening correction of the SM TDCS (because the correction will be applied to the SM DDCS)
		nexp_=0
		nexp_DP=0
		nexp_QP=0
		R_1_=0d0
	end if
	if (numerical) then ! Numerical angular integration of the triply differential cross section (TDCS)
		key=2
		if (npoints>0) then ! Double numerical integration of the TDCS
			call DCS_num(theta,npoints,relErr_tol,key,nd_F,appr,2,adapt_theta_min,max_min_ratio_thr,DCS(1:npoints),absErr(1:npoints),relErr(1:npoints),nEval(1:npoints),.true.,ier,&
						 scr_corr,screening_correction(1:npoints),absErr_prev(1:npoints),nEval_prev(1:npoints))
			if (ier/=0) return
			relErr_max=relErr(1)
			nEval_DCS_sum=nEval(1)
			do i=2,npoints
				if (dabs(relErr(i))>relErr_max) relErr_max=relErr(i)
				nEval_DCS_sum=nEval_DCS_sum+nEval(i)
			end do
		end if
		if (adapt_theta_min>=0d0) then ! Triple numerical integration of the TDCS (the relative error tolerance is increased by a factor of 10)
			do i=npoints,1,-1
				if (DCS(i)<=0d0) exit
			end do
			if (i==0) then
				call DCS_num(theta,1,relErr_tol,key,nd_F,appr,3,adapt_theta_min,max_min_ratio_thr,DCS(0:0),absErr(0:0),relErr(0:0),nEval(0:0),.true.,ier,&
							 scr_corr,screening_correction(0:0),absErr_prev(0:0),nEval_prev(0:0))
				if (ier/=0) return
			else
				call SaveCurTime()
				print '(A)', 'The SDCS will not be calculated by adaptive numerical angular integration of the TDCS because of the errors during calculation of the DDCS (some values of the DDCS are zero or negative).'
				call AdjustStartTime()
				adapt_theta_min=-1d0
			end if
		end if
	else ! Evaluation of the analytical expression of the DDCS corresponding to Born approximation (with or without screening)
		timeOfCall=0d0
		degFactor=18d1/pi_
		do j=1,npoints
			DCS(j)=DDCS(theta(j))
			nEval(j)=0
			absErr(j)=0d0
			relErr(j)=0d0
			call GetElapsedTime(3,elapsed,elapsed_CPU)
!			call GetElapsedTime(1,elapsed,elapsed_CPU)
			if (elapsed_CPU-timeOfCall>=5d0) then
				call SaveCurTime()
				print '(F10.1,'' s: theta ='',F7.2,'',  DDCS ='',1pE25.17)',elapsed,theta(j)*degFactor,DCS(j)
				call AdjustStartTime()
				timeOfCall=elapsed_CPU
			end if
		end do
		if (adapt_theta_min>=0d0) then ! Single numerical integration of the DDCS
			key=1
			call DCS_num(theta,1,relErr_tol,key,nd_F,appr,1,adapt_theta_min,max_min_ratio_thr,DCS(0:0),absErr(0:0),relErr(0:0),nEval(0:0),.true.,ier,&
						 .false.,screening_correction(0:0),absErr_prev(0:0),nEval_prev(0:0))
			if (ier/=0) return
		end if
	end if
	if (npoints>0) DCS_integral=DCS_int(DCS(1:npoints),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
	if (adapt_theta_min<0d0) DCS(0)=DCS_integral
	if (scr_corr) then ! restore the screening correction of the SM TDCS
		nexp_=nexp
		nexp_DP=nexp
		nexp_QP=nexp
		nd_F_=nd_F_prev
		R_1_=R_1
	else if (appr==0.and.(IV==2.and.T(1)<T1_scrCorr_mode_thr.or.nuclear_model>0)) then
!		print '(A)', 'Calculating the difference of the screened and unscreened Born DDCS...'
		nexp_=0 ! switch off the screening correction of the Born TDCS in order to calculate the difference of the screened and unscreened Born DDCS (the screened DDCS is in DCS(0:npoints))
		R_1_=0d0
		if (npoints>0) then
!			if (numerical) then ! Double numerical integration of the unscreened Born TDCS
!				key=2
!				call DCS_num(theta,npoints,relErr_tol,key,nd_F,appr,2,adapt_theta_min,max_min_ratio_thr,DCS_0(1:npoints),absErr_prev(1:npoints),relErr_prev(1:npoints),nEval_prev(1:npoints),.false.,ier,&
!							 .false.,screening_correction(1:npoints),absErr_prev(1:npoints),nEval_prev(1:npoints))
!				if (ier/=0) return
!			else ! Evaluation of the analytical expression of the unscreened Born DDCS
				do j=1,npoints
					DCS_0(j)=DDCS(theta(j))
				end do
				absErr_prev(1:npoints)=0d0
				nEval_prev(1:npoints)=0
!			end if
		end if
		if (adapt_theta_min>=0d0) then ! Single numerical integration of the Born DDCS (without screening)
			key=1
			call DCS_num(theta,1,relErr_tol,key,nd_F,appr,1,adapt_theta_min,max_min_ratio_thr,DCS_0(0:0),absErr_prev(0:0),relErr_prev(0:0),nEval_prev(0:0),.false.,ier,&
						 .false.,screening_correction(0:0),absErr_prev(0:0),nEval_prev(0:0))
			nexp_=nexp ! restore the screening correction of the TDCS
			R_1_=R_1
			if (ier/=0) return
		else
			if (npoints>0) DCS_integral_0=DCS_int(DCS_0(1:npoints),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
			DCS_0(0)=DCS_integral_0
			absErr_prev(0)=0d0
			nEval_prev(0)=0
			nexp_=nexp ! restore the screening correction of the TDCS
			R_1_=R_1
		end if
		screening_correction(0:npoints)=DCS(0:npoints)-DCS_0(0:npoints)
		DCS_prev(0:npoints)=DCS(0:npoints)
		absErr_prev(0:npoints)=dsqrt(absErr(0:npoints)**2+absErr_prev(0:npoints)**2)
		relErr_prev(0:npoints)=relErr(0:npoints)
		nEval_prev(0:npoints)=nEval(0:npoints)+nEval_prev(0:npoints)
		nd_F_prev=nd_F
		appr_prev=appr
		IV_prev=IV
	end if
	call GetElapsedTime(3,elapsed,elapsed_CPU)
!	call GetElapsedTime(1,elapsed,elapsed_CPU)
	if (appr==0.and.IV==2) elapsed_prev=elapsed
else
	DCS(0:npoints)=DCS_prev(0:npoints)
	absErr(0:npoints)=absErr_prev(0:npoints) ! includes the error of numerical integration of Coulomb TDCS or DDCS (if this integration was performed)
	relErr(0:npoints)=relErr_prev(0:npoints) ! does not include the error of numerical integration of Coulomb TDCS or DDCS
	nEval(0:npoints)=nEval_prev(0:npoints) ! includes the number of evaluations of Coulomb TDCS or DDCS during its integration (if this integration was performed)
	elapsed=elapsed_prev
	nd_F_=nd_F_prev
	if (npoints>0) DCS_integral=DCS_int(DCS(1:npoints),np,n_reg,theta,d_theta,npoints_NC,coef_NC,.true.,.false.,0d0,-1d0,smallAngleFraction_final,n_smallAngleFractEndpoint)
end if

if (.not.createFiles) return

if (npoints>0) then
	call SaveCurTime()
	print *
	if (adapt_theta_min<0d0) then
		print '(''DDCS integral (10th order Newton-Cotes formula) ='',1pE25.17)',DCS_integral
	else
		print '(''DDCS integral (10th order Newton-Cotes formula) ='',1pE25.17,'' (relative deviation from the value obtained by adaptive numerical integration ='',E15.7,'')'')',DCS_integral,DCS_integral/DCS(0)-1d0
	end if
	call AdjustStartTime()
	open(64,file=fileName_DCS)
	if (.not.numerical) then
		write(64,'(A22,A1,A25)') 'theta', tab,'DCS_'//trim(apprStr)
		do n=1,npoints
			write(64,'(F22.17,A1,1pE25.17)') theta_deg(n), tab,DCS(n)
		end do
	else
		write(64,'(A22,A1,A25,A1,A15,A1,A10)') 'theta', tab,'DCS_'//trim(apprStr), tab,'relErr', tab,'nEval'
		do n=1,npoints
			write(64,'(F22.17,A1,1pE25.17,A1,E15.7,A1,I10)') theta_deg(n), tab,DCS(n), tab,relErr(n), tab,nEval(n)
		end do
	end if
	close(64)
	call file_time(fileName_DCS,len_trim(fileName_DCS),DCS_timestamp)
	! Check if the set of angles is sufficient for accurate calculation of the angular integral of the DCS:
	ok=.true.
	if (npoints>=2) then
		ok=(theta_deg(2)-theta_deg(1)<=1.000001d0.and.theta_deg(npoints)-theta_deg(npoints-1)<=1.000001d0)
	end if
	if (adapt_theta_min>=0d0.or.npoints<=180.or.theta(1)>=1d-6.or.theta(npoints)/pi_<=0.999999d0.or.ok) then
		open(65,file=fileName_ShapeFn)
		write(65,'(A22,A1,A25)') 'theta', tab,'ShapeFn_'//trim(apprStr)
		do n=1,npoints
			if (DCS(0)/=0d0) then
				write(65,'(F22.17,A1,1pE25.17)') theta_deg(n), tab,DCS(n)/DCS(0)
			else
				write(65,'(F22.17,A1,1pE25.17)') theta_deg(n), tab,0d0
			end if
		end do
		close(65)
	end if
end if

if (appr==0) then
	nd_HG_=0
else if (IV==1) then
	nd_F_=0
end if
relDiff=0d0
if (DCS_integral/=0d0.and.DCS(0)/=0d0) relDiff=DCS_integral/DCS(0)-1d0
fn=trim(dir_DCS)//'CS_Born_SM.txt'
do n=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
	open(55,file=fn,position='APPEND',iostat=ier)
	if (ier/=0) then
		call WriteErrorMessage(fn,n,nWriteAttempts_max)
		cycle
	end if
	size=ftell(55)
	if (size==0) then
		write(55,'(A10,3(A1,A25),A1,A4,A1,A10,A1,A4,A1,A21,   A1,A4,A1,A11,A1,A15,2(A1,A7),  A1,A15,A1,A10,A1,A25,  A1,A25,A1,A15,A1,A15,A1,A10,  3(A1,A15),A1,A25,A1,A13,  A1,A9,2(A1,A15),  A1,A4,  3(A1,A29,A1,A25))',iostat=ier)&
			'Z', tab,'T1(MeV)', tab,'Ep(MeV)', tab,'R_atom', tab,'IV', tab,'Zi', tab,'nucl', tab,'Rn(fm)',&
			tab,'appr', tab,'nPoints', tab,'relChangeHG_max', tab,'nDig_F', tab,'nDig_HG',&
			tab,'relErr_DCS_max', tab,'nEval_DCS', tab,'DCS_integral',&
			tab,'CS', tab,'DCS_int/CS-1', tab,'relErr_CS', tab,'nEval_CS', tab,'Z_alpha', tab,'Z_alpha_beta1', tab,'Z_alpha_beta2', tab,'Born_DCS_factor', tab,'time(s)', tab,'BREMS_ver', tab,'exe_timestamp', tab,'DCS_timestamp',&
			tab,'nexp', tab,'factor1', tab,'exp1', tab,'factor2', tab,'exp2', tab,'factor3', tab,'exp3'
		if (ier/=0) then
			close(55)
			call WriteErrorMessage(fn,n,nWriteAttempts_max)
			cycle
		end if
	end if
	if (IV==1) then
		Zi=Z
	else
		Zi=Z*ion
	end if
	write(55,'(F10.6,1p,3(A1,E25.17),A1,i4,A1,0pF10.6,A1,i4,A1,F21.15,1p,  A1,i4,A1,i11,A1,E15.7,2(A1,i7),  A1,E15.7,A1,i10,A1,E25.17,  A1,E25.17,A1,E15.7,A1,E15.7,A1,i10,  3(A1,E15.7),A1,E25.17,A1,0pF13.3,  A1,i9,2(A1,i15))',advance='NO',iostat=ier)&
			Z, tab,T(1), tab,Ep, tab,R_atom, tab,IV, tab,Zi, tab,nuclear_model, tab,Rn*Compton,&
			tab,appr, tab,npoints, tab,relChangeHG_max, tab,nd_F_, tab,nd_HG_,&
			tab,relErr_max, tab,nEval_DCS_sum, tab,DCS_integral,&
			tab,DCS(0), tab,relDiff, tab,relErr(0), tab,nEval(0), tab,aZ, tab,Z_alpha_beta1, tab,Z_alpha_beta2, tab,Elwert_factor, tab,elapsed, tab,program_version, tab,program_timestamp, tab,DCS_timestamp
	if (ier==0) then
		if (IV==2) then
			write(55,'(A1,i4,  1p,3(A1,E29.17,A1,E25.17))',iostat=ier) tab,nexp, (tab,factor(i), tab,expn(i), i=1,3)
		else
			write(55,*,iostat=ier)
		end if
		if (ier==0.and.checkTabPos) call CheckFileFormat(fn,55,1)
		close(55)
		exit
	end if
	close(55)
	call WriteErrorMessage(fn,n,nWriteAttempts_max)
end do
if (ier/=0) then
	print '(''An error occurred in BORN_SM_APPR when attempting to write to the file "'',A,''".'')', trim(fn)
	print *
	if (npoints>0) then
		ier=unlink(fileName_DCS)
		ier=unlink(fileName_ShapeFn)
	end if
	stop
end if

return
end

function DDCS(theta)
implicit none
integer nd_F,appr,nexp
double precision DDCS,DDCS_DP,DDCS_QP,DDCS_MP,theta,alpha,pi,x1,u,v,e1,e2,k,p1,p2,d1,d2,q2_,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor
double precision L,mu,Q,Q2,Delta1,eps,eps_Q,sin_theta_2
data pi/3.1415926535897932384626433832795d0/
common /TDCS_aux/ u,v,x1,nd_F,appr ! in the case IV=2, nd_F < -14
common /ekp_DP/ e1,e2,k,p1,p2
common /Born_SM_aux/ d1,d2,q2_,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp
if (nexp==0) then ! IV=1
	alpha=1d0/137.0359991d0
	L=dlog((e1*e2-1d0+p1*p2)/(e1*e2-1d0-p1*p2))
	mu=dcos(theta)
	Q2=p1*p1+k*k-2d0*p1*k*mu
	if (Q2>0d0) then
		Q=dsqrt(Q2)
	else
		Q=0d0
	end if
	Delta1=e1-p1*mu
	eps=dlog((e2+p2)/(e2-p2))
	eps_Q=dlog((Q+p2)/(Q-p2))
	sin_theta_2=1d0-mu*mu
	if (sin_theta_2<0d0) sin_theta_2=0d0
	DDCS=alpha*(3.861592676d-13*alpha)**2*1d31/(8d0*pi)*p2/p1*(&
		8d0*sin_theta_2*(2d0*e1**2+1d0)/(p1*p1*Delta1**4)-&
		2d0*(5d0*e1**2+2d0*e1*e2+3d0)/(p1*p1*Delta1**2)-&
		2d0*(p1*p1-k*k)/(Q2*Delta1**2) + 4d0*e2/(p1*p1*Delta1)+&
		L/(p1*p2)*(4d0*e1*sin_theta_2*(3d0*k-p1*p1*e2)/(p1*p1*Delta1**4)+&
			4d0*e1**2*(e1**2+e2**2)/(p1*p1*Delta1**2)+&
			(2d0-2d0*(7d0*e1**2-3d0*e1*e2+e2**2))/(p1*p1*Delta1**2)+&
			2d0*k*(e1**2+e1*e2-1d0)/(p1*p1*Delta1))-&
		4d0*eps/(p2*Delta1) + eps_Q/(p2*Q)*(&
			4d0/Delta1**2-6d0*k/Delta1-2d0*k*(p1*p1-k*k)/(Q2*Delta1)))
else if (nd_F>-22) then ! using double precision
	DDCS=DDCS_DP(theta)
else if (nd_F>-37) then ! using quadruple precision
	DDCS=DDCS_QP(theta)
else! using multiple precision
	DDCS=DDCS_MP(theta)
end if
DDCS=Elwert_factor*DDCS
return
end

subroutine DDCS2(ndim,theta,numfun,funvls)
implicit none
integer ndim,numfun
double precision theta(1),funvls(1),DDCS
funvls(1)=DDCS(theta(1))*dsin(theta(1))
return
end

subroutine DDCS_ADAPT(theta,a,b,NUM,nEval_max,relErr_tol,key,lenwrk,factor,DCS,absErr,relErr,nEval,ier,wrkstr,elapsed,timeOfCall,&
					  apply_correction,correction,absErr_prev,nEval_prev,DCS_orig)
use ieee_arithmetic
implicit none
external TDCS
integer NUM,nEval_max,key,lenwrk,nEval,ier,nEval_prev
double precision theta,a(2),b(2),relErr_tol,factor,DCS,absErr,DCS_a(1),absErr_a(1),relErr,wrkstr(lenwrk),pi,correction,absErr_prev,DCS_orig
logical apply_correction
double precision elapsed,elapsed_CPU,timeOfCall
data pi/3.1415926535897932384626433832795d0/
call ADAPT(2,1,a,b,NUM,nEval_max,TDCS,0d0,relErr_tol,key,lenwrk,0,DCS_a,absErr_a,nEval,ier,wrkstr)
DCS=DCS_a(1)
absErr=absErr_a(1)
if (ieee_is_finite(DCS).and.DCS/=0d0) then
	DCS=factor*DCS
	absErr=factor*absErr
	DCS_orig=DCS
	if (apply_correction) then
		DCS=DCS+correction
		absErr=dsqrt(absErr**2+absErr_prev**2)
	end if
	relErr=absErr/DCS
else
	DCS=0d0
	DCS_orig=0d0
	absErr=0d0
	relErr=0d0
end if
if (apply_correction) nEval=nEval+nEval_prev
call SaveCurTime()
if (ier==1) then
	print '(''Error during adaptive two-dimensional angular integration at theta ='',F7.2,''. Error code = '',i1,'' (the required accuracy was not achieved). The result is returned with estimated accuracy.'')', theta*18d1/pi,ier
else if (ier>=2) then
	print '(''Error during adaptive two-dimensional angular integration at theta ='',F7.2,''. Error code = '',i1)', theta*18d1/pi,ier
	print *
	call AdjustStartTime()
	return
end if
call AdjustStartTime()
call GetElapsedTime(3,elapsed,elapsed_CPU)
!call GetElapsedTime(1,elapsed,elapsed_CPU)
if (elapsed_CPU-timeOfCall>=5d0) then
	call SaveCurTime()
	print '(F10.1,'' s: theta ='',F7.2,'',  DDCS ='',1pE25.17,'',  relErr ='',E15.7,'',  nEval ='',i9)',elapsed,theta*18d1/pi,DCS,relErr,nEval
	call AdjustStartTime()
	timeOfCall=elapsed_CPU
end if
return
end

subroutine DCS_num(theta,npoints,relErr_tol,key,nd_F,appr,NDIM,adapt_theta_min,max_min_ratio_thr,DCS,absErr,relErr,nEval,SDCS_msg,ier,&
				   apply_correction,correction,absErr_prev,nEval_prev)
use quadruple_precision
use ieee_arithmetic
implicit none
external TDCS2,DDCS2
integer npoints,nEval_max,nEval(npoints),key,nd_F,nd_F_,appr,appr_,i,i_start,j,NDIM,NUMFUN,MAXSUB,n_infl,nAttempts,nAttempts_max
double precision theta(npoints),theta_deg(npoints),wt(npoints),relErr_tol,adapt_theta_min,max_min_ratio_thr,DCS(npoints),absErr(npoints),relErr(npoints),emc2,pi_
double precision e1,e2,k,p1,p2,alpha,re,mbFactor,factor0,a(3),b(3),relErr_tol_cur(npoints)
logical apply_correction,error
double precision correction(npoints),absErr_prev(npoints),DCS_orig(npoints)
integer nEval_prev(npoints)
type (quad) e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
double precision, allocatable :: wrkstr(:)
integer NUM,lenwrk,ier
double precision u,v,x1
data emc2/0.5109989461d0/,pi_/3.1415926535897932384626433832795d0/
double precision elapsed,elapsed_CPU,timeOfCall
type (quad) u_QP,v_QP,x1_QP
common /TDCS_aux/ u,v,x1,nd_F_,appr_
common /TDCS_aux_QP/ u_QP,v_QP,x1_QP
common /ekp_DP/ e1,e2,k,p1,p2
common /ekp_QP/ e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
logical SDCS_msg,accuracy_achieved(npoints)
integer n_accuracy_achieved,n_accuracy_achieved_prev,i_max
nAttempts_max=npoints
timeOfCall=0d0
if (NDIM>1) then ! the TDCS is used
	alpha=1d0/137.0359991d0
	re=3.861592676d-13*alpha
	mbFactor=1d31
	factor0=2d0*alpha/(2d0*pi_)**2*re*re*p2/p1*mbFactor
	! Factor 2 appears because the angular distribution of the outgoing electron is symmetric with respect to the plane formed by vectors k and p1.
	! Consequently, the upper bound of the integral with respect to the angle between the planes (k,p1) and (k,p2) may be set equal to pi (rather than 2*pi).
	! The remaining part of "factor0" is the constant factor included in the expression of the TDCS.
	nd_F_=nd_F
	appr_=appr
end if
a(1)=adapt_theta_min
a(2:3)=0d0
b=pi_
NUMFUN=1
if (NDIM==1) then
	NUM=15
else if (key<=1) then
	NUM=1+2*NDIM*(NDIM+3)+2**NDIM
else if (key==2) then
	NUM=1+4*NDIM+6*NDIM*NDIM+4*NDIM*(NDIM-1)*(NDIM-2)/3+2**NDIM
else
	NUM=1+2*NDIM*(NDIM+4)
END IF
nEval_max=NUM*100000
if (NDIM/=2) nEval_max=nEval_max*2
MAXSUB=nEval_max/(2*NUM)+1
lenwrk=MAXSUB*(2*NDIM+2*NUMFUN+2)+7*NUMFUN+NDIM
allocate(wrkstr(lenwrk))
if (NDIM==2) then ! Calculation of the DDCS by double numerical integration of the TDCS
	theta_deg(1:npoints)=theta(1:npoints)*(18d1/pi_)
	wt(1:npoints)=1d0
	accuracy_achieved(1:npoints)=.true.
	relErr_tol_cur(1:npoints)=relErr_tol
	i_start=1
	i_max=0
	n_accuracy_achieved=0
	do nAttempts=1,nAttempts_max
		if (nAttempts>1) then
			call SaveCurTime()
			print '(''Irregular shape of the calculated DCS has been detected at theta ='',F7.2,''. The relative error tolerance will be reduced by half.'')', theta_deg(n_infl)
			call AdjustStartTime()
			relErr_tol_cur(i_start:i_max)=0.5d0*relErr_tol_cur(i_start:i_max)
		end if
		do i=i_start,npoints
			if (accuracy_achieved(i)) then
				x1=dcos(theta(i))
				theta1_QP=quad(theta(i),0d0)
				x1_QP=cos(theta1_QP)
				u=p1*dsin(theta(i))
				s1_QP=sin(quad(theta(i),0d0))
				u_QP=p1_QP*s1_QP
				call DDCS_ADAPT(theta(i),a(2:3),b(2:3),NUM,nEval_max,relErr_tol_cur(i),key,lenwrk,factor0,DCS(i),absErr(i),relErr(i),nEval(i),ier,wrkstr,elapsed,timeOfCall,&
								apply_correction,correction(i),absErr_prev(i),nEval_prev(i),DCS_orig(i))
				if (ier>=2) return
				if (ier==1.and.nAttempts>1.and.(i==n_infl-2.or.i==n_infl-1)) then
					call SaveCurTime()
					print '(''Numerical integration error at theta ='',F7.2,''.'')', theta_deg(i)
					print *
					call AdjustStartTime()
					return
				end if
				if (ier==0) then
					n_accuracy_achieved=n_accuracy_achieved+1
				else ! ier = 1
					accuracy_achieved(i)=.false.
				end if
				n_infl=npoints+1
				if (DCS(i)<=0d0) exit
				if (apply_correction) then
					if (DCS_orig(i)<=0d0) then
						DCS(i)=-DCS(i)
						exit
					end if
				end if
			end if
			if (i>i_max) i_max=i
			if (i==npoints.or.nAttempts<nAttempts_max.and.i>1) then
				call InflectionCheck(DCS_orig,theta_deg,i,wt,.false.,1,1,1d2,n_infl,-relErr_tol,DCS_orig,0d0,1,2,0)
				if (n_infl<=i) exit
			end if
		end do
		if (n_infl>npoints.or.n_accuracy_achieved==0) exit
		n_accuracy_achieved_prev=n_accuracy_achieved
		i_start=max0(i-3,1)
		do j=i,i_start,-1
			if (accuracy_achieved(j)) n_accuracy_achieved=n_accuracy_achieved-1
		end do
		if (n_accuracy_achieved==n_accuracy_achieved_prev) exit
	end do
	if (n_infl<=npoints) then
		if (i_max==npoints) call InflectionCheck(DCS,theta_deg,npoints,wt,.false.,1,1,1d2,n_infl,-relErr_tol,DCS,0d0,2,3,1)
		if (n_infl<=npoints) then
			call SaveCurTime()
			write (6, '(''Irregular shape of the calculated DCS has been detected at theta ='',F7.2,''. '')',advance='NO') theta_deg(n_infl)
			if (nAttempts_max>1) then
				print *
				print '(A)', 'The attempt to correct the shape of the DCS failed.'
			end if
			call AdjustStartTime()
		end if
		i=n_infl
	else if (i<=npoints) then ! A zero or negative value of DCS(i) or DCS_orig(i)
		call SaveCurTime()
		if (apply_correction.and.DCS_orig(i)<=0d0) then
			write (6,'(''Warning: the calculated value of the point-Coulomb DCS at theta ='',F7.2,'' is zero or negative. '')',advance='NO') theta_deg(i)
		else
			write (6,'(''Warning: the calculated value of the DCS at theta ='',F7.2,'' is zero or negative. '')',advance='NO') theta_deg(i)
		end if
		call AdjustStartTime()
	end if
	if (i<=npoints) then
		call SaveCurTime()
		if (i<npoints) then
			print '(A)', 'The values of the DCS at greater angles will be set to zero.'
			DCS(i+1:npoints)=0d0
			DCS_orig(i+1:npoints)=0d0
			absErr(i+1:npoints)=0d0
			relErr(i+1:npoints)=0d0
			nEval(i+1:npoints)=0
		else
			print *
		end if
		print *
		call AdjustStartTime()
	end if
else ! Calculation of the SDCS by triple numerical integration of the TDCS or single numerical integration of the analytical expression of the DDCS
	error=.false.
	if (NDIM==3) then
		call SaveCurTime()
		if (SDCS_msg) print '(A)', 'The SDCS will be calculated by adaptive numerical angular integration of the TDCS.'
		call AdjustStartTime()
		call ADAPT(3,1,a,b,NUM,nEval_max,TDCS2,0d0,relErr_tol,key,lenwrk,0,DCS(1),absErr(1),nEval(1),ier,wrkstr)
		if (ieee_is_finite(DCS(1)).and.DCS(1)/=0d0) then
			DCS(1)=2d0*pi_*factor0*DCS(1)
			absErr(1)=2d0*pi_*factor0*absErr(1)
		else
			error=.true.
		end if
	else ! NDIM = 1
		call SaveCurTime()
		if (SDCS_msg) print '(A)', 'The SDCS will be calculated by adaptive numerical angular integration of the DDCS.'
		call AdjustStartTime()
		call ADAPT(1,1,a(1:1),b(1:1),NUM,nEval_max,DDCS2,0d0,relErr_tol,key,lenwrk,0,DCS(1),absErr(1),nEval(1),ier,wrkstr)
		if (ieee_is_finite(DCS(1)).and.DCS(1)/=0d0) then
			DCS(1)=2d0*pi_*DCS(1)
			absErr(1)=2d0*pi_*absErr(1)
		else
			error=.true.
		end if
	end if
	if (error) then
		DCS(1)=0d0
		absErr(1)=0d0
	else if (apply_correction) then
		DCS(1)=DCS(1)+correction(1)
		absErr(1)=dsqrt(absErr(1)**2+absErr_prev(1)**2)
	end if
	if (DCS(1)==0d0) then
		relErr(1)=0d0
	else
		relErr(1)=absErr(1)/DCS(1)
	end if
	if (apply_correction) nEval(1)=nEval(1)+nEval_prev(1)
	call SaveCurTime()
	if (ier==1) then
		print '(''Error during adaptive numerical angular integration. Error code = '',i1,'' (the required accuracy was not achieved). The result is returned with estimated accuracy.'')', ier
	else if (ier>=2) then
		print '(''Error during adaptive numerical angular integration. Error code = '',i1)', ier
		print *
		call AdjustStartTime()
		return
	end if
	call AdjustStartTime()
	call GetElapsedTime(3,elapsed,elapsed_CPU)
!	call GetElapsedTime(1,elapsed,elapsed_CPU)
	call SaveCurTime()
	if (SDCS_msg) print '(F10.1,'' s: SDCS ='',1pE25.17,'',  relErr ='',E15.7,'',  nEval ='',i9)',elapsed,DCS(1),relErr(1),nEval(1)
	call AdjustStartTime()
end if
ier=0
return
end

subroutine TDCS(ndim,theta,numfun,funvls)
use quadruple_precision
implicit none
integer ndim,numfun,nd_F,appr,nexp
double precision funvls(1),TDCS_Born_ScrCorr,TDCS_SM,theta(2),x1,x2,x3,u,v,uv,s,e1,e2,k,p1,p2,d1,d2,p11,p22,p12,px1,px2,q2,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor
common /TDCS_aux/ u,v,x1,nd_F,appr ! x1=cos(p1,k), u=p1*sin(p1,k)
common /ekp_DP/ e1,e2,k,p1,p2
common /pprod/ p11,p22,p12,px1,px2
common /Born_SM_aux/ d1,d2,q2,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp
type (quad) x1_QP,x2_QP,x3_QP,u_QP,v_QP,uv_QP,s2_QP,e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP,d1_QP,d2_QP,p11_QP,p22_QP,p12_QP,px1_QP,px2_QP,q2_QP,phi,phi2,theta2_QP,theta3_QP,twelve
common /TDCS_aux_QP/ u_QP,v_QP,x1_QP
common /ekp_QP/ e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
common /pprod_QP/ p11_QP,p22_QP,p12_QP,px1_QP,px2_QP
common /Born_SM_aux_QP/ d1_QP,d2_QP,q2_QP,uv_QP
x2=dcos(theta(1)) ! x2=cos(p2,k)
x3=dcos(theta(2)) ! x3=cos([p1,k],[p2,k])
s=dsin(theta(1))
v=p2*s ! v=p2*sin(p2,k)
px1=p1*x1 ! scalar product of p1 and k unit vector
px2=p2*x2 ! scalar product of p2 and k unit vector
uv=u*v*x3
p12=px1*px2+uv ! scalar product of p1 and p2
q2=p1*p1+p2*p2-2d0*p12+k*(k-2d0*px1+2d0*px2) ! momentum transfer squared
d1=e1-px1
d2=e2-px2
if (k==0d0) then
	theta2_QP=quad(theta(1),0d0)
	x2_QP=cos(theta2_QP) ! x2=cos(p2,k)
	theta3_QP=quad(theta(2),0d0)
	x3_QP=cos(theta3_QP) ! x3=cos([p1,k],[p2,k])
	s2_QP=sin(theta2_QP)
	v_QP=p2_QP*s2_QP ! v=p2*sin(p2,k)
	px1_QP=p1_QP*x1_QP ! scalar product of p1 and k unit vector
	px2_QP=p2_QP*x2_QP ! scalar product of p2 and k unit vector
	uv_QP=u_QP*v_QP*x3_QP
	p12_QP=px1_QP*px2_QP+uv_QP ! scalar product of p1 and p2
!	two=quad(2d0,0d0)
!	q2_QP=p1_QP*p1_QP+p2_QP*p2_QP-two*p12_QP+k_QP*(k_QP-two*px1_QP+two*px2_QP) ! momentum transfer squared
	phi=theta2_QP-theta1_QP
	if (phi%hi>=1d-8.or.theta(2)>=1d-8) then
		q2_QP=quad(2d0,0d0)*p11_QP*(quad(1d0,0d0)-x1_QP*x2_QP-s1_QP*s2_QP*x3_QP) ! momentum transfer squared
	else
		phi2=phi*phi
		twelve=quad(12d0,0d0)
		q2_QP=p11_QP*(phi2-phi2**2/twelve+(theta3_QP**2-theta3_QP**4/twelve)*(s1_QP+phi*x1_QP-quad(0.5d0,0d0)*phi2*s1_QP)*s1_QP)
	end if
	d1_QP=e1_QP-px1_QP
	d2_QP=e2_QP-px2_QP
	s=s2_QP%hi
end if
if (appr==0) then
	funvls(1)=Elwert_factor*TDCS_Born_ScrCorr(.false.)
else
	funvls(1)=TDCS_SM()
end if
funvls(1)=funvls(1)*s
return
end

subroutine TDCS2(ndim,theta,numfun,funvls)
use quadruple_precision
implicit none
integer ndim,numfun,nd_F,appr,nexp
double precision funvls(1),TDCS_Born_ScrCorr,TDCS_SM,theta(3),x1,x2,x3,u,v,uv,s1,s2,e1,e2,k,p1,p2,d1,d2,p11,p22,p12,px1,px2,q2,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor
common /TDCS_aux/ u,v,x1,nd_F,appr ! x1=cos(p1,k), u=p1*sin(p1,k)
common /ekp_DP/ e1,e2,k,p1,p2
common /pprod/ p11,p22,p12,px1,px2
common /Born_SM_aux/ d1,d2,q2,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp
type (quad) x1_QP,x2_QP,x3_QP,u_QP,v_QP,uv_QP,s2_QP,e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP,d1_QP,d2_QP,p11_QP,p22_QP,p12_QP,px1_QP,px2_QP,q2_QP,phi,phi2,theta2_QP,theta3_QP,twelve
common /TDCS_aux_QP/ u_QP,v_QP,x1_QP
common /ekp_QP/ e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
common /pprod_QP/ p11_QP,p22_QP,p12_QP,px1_QP,px2_QP
common /Born_SM_aux_QP/ d1_QP,d2_QP,q2_QP,uv_QP
x1=dcos(theta(1)) ! x1=cos(p1,k)
x2=dcos(theta(2)) ! x2=cos(p2,k)
x3=dcos(theta(3)) ! x3=cos([p1,k],[p2,k])
s1=dsin(theta(1))
s2=dsin(theta(2))
u=p1*s1 ! u=p1*sin(p1,k)
v=p2*s2 ! v=p2*sin(p2,k)
px1=p1*x1 ! scalar product of p1 and k unit vector
px2=p2*x2 ! scalar product of p2 and k unit vector
uv=u*v*x3
p12=px1*px2+uv ! scalar product of p1 and p2
q2=p1*p1+p2*p2-2d0*p12+k*(k-2d0*px1+2d0*px2) ! momentum transfer squared
d1=e1-px1
d2=e2-px2
if (k==0d0) then
	theta1_QP=quad(theta(1),0d0)
	x1_QP=cos(theta1_QP) ! x1=cos(p1,k)
	theta2_QP=quad(theta(2),0d0)
	x2_QP=cos(theta2_QP) ! x2=cos(p2,k)
	theta3_QP=quad(theta(3),0d0)
	x3_QP=cos(theta3_QP) ! x3=cos([p1,k],[p2,k])
	s1_QP=sin(theta1_QP)
	s2_QP=sin(theta2_QP)
	u_QP=p1_QP*s1_QP ! u=p1*sin(p1,k)
	v_QP=p2_QP*s2_QP ! v=p2*sin(p2,k)
	px1_QP=p1_QP*x1_QP ! scalar product of p1 and k unit vector
	px2_QP=p2_QP*x2_QP ! scalar product of p2 and k unit vector
	uv_QP=u_QP*v_QP*x3_QP
	p12_QP=px1_QP*px2_QP+uv_QP ! scalar product of p1 and p2
!	two=quad(2d0,0d0)
!	q2_QP=p1_QP*p1_QP+p2_QP*p2_QP-two*p12_QP+k_QP*(k_QP-two*px1_QP+two*px2_QP) ! momentum transfer squared
	phi=theta2_QP-theta1_QP
	if (phi%hi>=1d-8.or.theta(2)>=1d-8) then
		q2_QP=quad(2d0,0d0)*p11_QP*(quad(1d0,0d0)-x1_QP*x2_QP-s1_QP*s2_QP*x3_QP) ! momentum transfer squared
	else
		phi2=phi*phi
		twelve=quad(12d0,0d0)
		q2_QP=p11_QP*(phi2-phi2**2/twelve+(theta3_QP**2-theta3_QP**4/twelve)*(s1_QP+phi*x1_QP-quad(0.5d0,0d0)*phi2*s1_QP)*s1_QP)
	end if
	d1_QP=e1_QP-px1_QP
	d2_QP=e2_QP-px2_QP
	s1=s1_QP%hi
	s2=s2_QP%hi
end if
if (appr==0) then
	funvls(1)=Elwert_factor*TDCS_Born_ScrCorr(.false.)
else
	funvls(1)=TDCS_SM()
end if
funvls(1)=funvls(1)*s2*s1
return
end

function TDCS_Born_ScrCorr(scrCorrOnly) ! nd_F > 14
use quadruple_precision
use mpmodule
implicit none
external Integrand_Fn_1
double precision TDCS_Born_ScrCorr,x1,u,v,u2,v2,uv,ksi,eta,ksi2,eta2,ksi_eta
double precision e1,e2,k,p1,p2,d1,d2,e11,e22,e12,q2,a(0:200),b(0:200),b2(0:200),b2_inv(0:200),expRa(0:200),Z_fraction_Ra,&
	q,qRa,sin_qRa_q,cos_qRa,F,F1,F2,F2_0,q_thr,R_atom,R_1,R_2,q_thr_n,Fn,Fn_0,qRn,upperBound_Fn,Elwert_factor
integer nexp,nexp_DP,nexp_QP,nexp_MP,nd_F,appr,i
logical scrCorrOnly,num_Fn
common /ekp_DP/ e1,e2,k,p1,p2
common /Vparms/ a,b,b2,b2_inv,expRa,Z_fraction_Ra,nexp_DP
type (quad) a_QP(0:200),b_QP(0:200),b2_QP(0:200),b2_inv_QP(0:200),expRa_QP(0:200),Z_fraction_Ra_QP,R_atom_QP,q_thr_QP,F2_0_QP,&
	q2_QP,q_QP,qRa_QP,sin_qRa_q_QP,cos_qRa_QP,F_QP,F1_QP,F2_QP,one_QP,pi2_QP,Fn_QP,qRn_QP,R_1_QP,R_2_QP,q_thr_n_QP,Fn_0_QP
common /Vparms_QP/ a_QP,b_QP,b2_QP,b2_inv_QP,expRa_QP,Z_fraction_Ra_QP,R_atom_QP,q_thr_QP,F2_0_QP,R_1_QP,R_2_QP,q_thr_n_QP,Fn_0_QP,nexp_QP
type (mp_real) a_MP(0:200),b_MP(0:200),b2_MP(0:200),b2_inv_MP(0:200),expRa_MP(0:200),Z_fraction_Ra_MP,R_atom_MP,q_thr_MP,F2_0_MP,&
	q2_MP,q_MP,qRa_MP,sin_qRa_q_MP,cos_qRa_MP,F_MP,F1_MP,F2_MP,one_MP,Fn_MP,qRn_MP,R_1_MP,R_2_MP,q_thr_n_MP,Fn_0_MP
common /Vparms_MP/ a_MP,b_MP,b2_MP,b2_inv_MP,expRa_MP,Z_fraction_Ra_MP,R_atom_MP,q_thr_MP,F2_0_MP,R_1_MP,R_2_MP,q_thr_n_MP,Fn_0_MP,nexp_MP
common /eprod/ e11,e22,e12
common /TDCS_aux/ u,v,x1,nd_F,appr
common /Born_SM_aux/ d1,d2,q2,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp
double precision lowerBound(1),upperBound(1),res(1),abserr(1),q_
integer :: neval,ier,limit=5000,nw=20000
integer, allocatable, save :: iwork(:)
double precision, allocatable, save :: work(:)
common /Integrand_Fn_q/ q_
if (k==0d0.and.q2<=0d0) then
	TDCS_Born_ScrCorr=0d0
	return
end if
ksi=0.5d0/(e1*d1)
eta=0.5d0/(e2*d2)
ksi2=ksi*ksi
eta2=eta*eta
ksi_eta=ksi*eta
u2=u*u
v2=v*v
TDCS_Born_ScrCorr=8d0*k*k*e12*ksi_eta*(u2-2d0*uv+v2)+&
	16d0*e11*e22*(ksi2*u2-2d0*ksi_eta*uv+eta2*v2)-4d0*q2*(e11*ksi2*u2-2d0*e12*ksi_eta*uv+e22*eta2*v2)
if (TDCS_Born_ScrCorr==0d0) return
num_Fn=.false.
if (nd_F<22) then ! Calculation of the atomic form factor at double precision
	F=0d0
	do i=1,nexp
		F=F+a(i)/(q2+b2(i)) ! (1 - a(0)- Fe) / q^2
	end do
	if (R_atom>0d0.or.R_1/=0d0) then
		if (q2>0d0) then
			q=dsqrt(q2)
		else
			q=0d0
		end if
	end if
	if (R_atom>0d0) then
		if (q>q_thr) then
			qRa=q*R_atom
			if(qRa>1d-200)then
				sin_qRa_q=dsin(qRa)/q
			else
				sin_qRa_q=R_atom
			end if
			F2=a(0)-Z_fraction_Ra*sin_qRa_q ! IV=1, nexp=0 (equivalent to nexp=1, a(1)=1, b(1)=0)
			if (nexp>0) then ! IV=2
				cos_qRa=dcos(qRa)
				do i=1,nexp
					F2=F2+a(i)/(b2_inv(i)*q2+1d0)*(b(i)*sin_qRa_q+cos_qRa)*expRa(i)
				end do
			end if
			F=F+F2/q2
		else
			F=F+F2_0
		end if
	else if (nexp==0) then ! IV=1
		F=1d0/q2
	end if
	! (Fn - 1) / q^2:
	if (R_1==0d0.or.appr/=0.or.scrCorrOnly) then
		Fn=0d0
	else if (q<=q_thr_n) then
		Fn=Fn_0
	else if (R_1>0d0) then ! nuclear_model = 1 or 2
		qRn=q*R_1
		Fn=3d0*(dsin(qRn)-qRn*dcos(qRn))/qRn**3
		if (R_2>0d0) then
			qRn=q*R_2
			Fn=Fn*3d0*(dsin(qRn)-qRn*dcos(qRn))/qRn**3
		end if
		Fn=(Fn-1d0)/q2
	else ! nuclear_model = 3
		num_Fn=.true.
	end if
else if (nd_F<37) then ! Calculation of the atomic form factor at quadruple precision
	q2_QP=quad(q2,0d0)
	one_QP=quad(1d0,0d0)
	F_QP=quad(0d0,0d0)
	do i=1,nexp
		F_QP=F_QP+a_QP(i)/(q2_QP+b2_QP(i)) ! (1 - a(0) - Fe) / q^2
	end do
	if (R_atom>0d0.or.R_1/=0d0) then
		if (q2>0d0) then
			q_QP=sqrt(q2_QP)
		else
			q_QP=quad(0d0,0d0)
		end if
	end if
	if (R_atom>0d0) then
		if (q_QP>q_thr_QP) then
			qRa_QP=q_QP*R_atom_QP
			pi2_QP=quad(2d0,0d0)*pi
			qRa_QP=qRa_QP-idint(qRa_QP%hi/pi2_QP%hi)*pi2_QP
			if(qRa_QP%hi>1d-200)then
				sin_qRa_q_QP=sin(qRa_QP)/q_QP
			else
				sin_qRa_q_QP=R_atom_QP
			end if
			F2_QP=a_QP(0)-Z_fraction_Ra_QP*sin_qRa_q_QP ! IV=1, nexp=0 (equivalent to nexp=1, a(1)=1, b(1)=0)
			if (nexp>0) then ! IV=2
				cos_qRa_QP=cos(qRa_QP)
				do i=1,nexp
					F2_QP=F2_QP+a_QP(i)/(b2_inv_QP(i)*q2_QP+one_QP)*(b_QP(i)*sin_qRa_q_QP+cos_qRa_QP)*expRa_QP(i)
				end do
			end if
			F_QP=F_QP+F2_QP/q2_QP
		else
			F_QP=F_QP+F2_0_QP
		end if
	else if (nexp==0) then ! IV=1
		F_QP=one_QP/q2_QP
	end if
	F=F_QP%hi
	! (Fn - 1) / q^2:
	if (R_1==0d0.or.appr/=0.or.scrCorrOnly) then
		Fn_QP=quad(0d0,0d0)
	else if (q_QP<=q_thr_n_QP) then
		Fn_QP=Fn_0_QP
	else if (R_1>0d0) then ! nuclear_model = 1 or 2
		qRn_QP=q_QP*R_1_QP
		Fn_QP=quad(3d0,0d0)*(sin(qRn_QP)-qRn_QP*cos(qRn_QP))/qRn_QP**3
		if (R_2>0d0) then
			qRn_QP=q_QP*R_2_QP
			Fn_QP=Fn_QP*quad(3d0,0d0)*(sin(qRn_QP)-qRn_QP*cos(qRn_QP))/qRn_QP**3
		end if
		Fn_QP=(Fn_QP-one_QP)/q2_QP
	else ! nuclear_model = 3
		num_Fn=.true.
	end if
else ! Calculation of the atomic form factor at multiple precision
	q2_MP=MPREALD(q2)
	one_MP=MPREAL('1.d0')
	F_MP=MPREAL('0.d0')
	do i=1,nexp
		F_MP=F_MP+a_MP(i)/(q2_MP+b2_MP(i)) ! (1 - a(0) - Fe) / q^2
	end do
	if (R_atom>0d0.or.R_1/=0d0) then
		if (q2>0d0) then
			q_MP=sqrt(q2_MP)
		else
			q_MP=MPREAL('0.d0')
		end if
	end if
	if (R_atom>0d0) then
		if (q_MP>q_thr_MP) then
			qRa_MP=q_MP*R_atom_MP
			if(dble(qRa_MP)>1d-200)then
				sin_qRa_q_MP=sin(qRa_MP)/q_MP
			else
				sin_qRa_q_MP=R_atom_MP
			end if
			F2_MP=a_MP(0)-Z_fraction_Ra_MP*sin_qRa_q_MP ! IV=1, nexp=0 (equivalent to nexp=1, a(1)=1, b(1)=0)
			if (nexp>0) then ! IV=2
				cos_qRa_MP=cos(qRa_MP)
				do i=1,nexp
					F2_MP=F2_MP+a_MP(i)/(b2_inv_MP(i)*q2_MP+one_MP)*(b_MP(i)*sin_qRa_q_MP+cos_qRa_MP)*expRa_MP(i)
				end do
			end if
			F_MP=F_MP+F2_MP/q2_MP
		else
			F_MP=F_MP+F2_0_MP
		end if
	else if (nexp==0) then ! IV=1
		F_MP=one_MP/q2_MP
	end if
	F=dble(F_MP)
	! (Fn - 1) / q^2:
	if (R_1==0d0.or.appr/=0.or.scrCorrOnly) then
		Fn_MP=MPREAL('0.d0')
	else if (q_MP<=q_thr_n_MP) then
		Fn_MP=Fn_0_MP
	else if (R_1>0d0) then ! nuclear_model = 1 or 2
		qRn_MP=q_MP*R_1_MP
		Fn_MP=MPREAL('3.d0')*(sin(qRn_MP)-qRn_MP*cos(qRn_MP))/qRn_MP**3
		if (R_2>0d0) then
			qRn_MP=q_MP*R_2_MP
			Fn_MP=Fn_MP*MPREAL('3.d0')*(sin(qRn_MP)-qRn_MP*cos(qRn_MP))/qRn_MP**3
		end if
		Fn_MP=(Fn_MP-one_MP)/q2_MP
	else ! nuclear_model = 3
		num_Fn=.true.
	end if
end if
if (num_Fn) then ! nuclear_model = 3
	lowerBound(1)=0d0
	upperBound(1)=upperBound_Fn
	if (.not.allocated(work)) allocate(iwork(limit),work(nw))
	if (nd_F<22) then
		q_=q
	else if (nd_F<37) then
		q_=q_QP%hi
	else
		q_=dble(q_MP)
	end if
	call ADAPT(1,1,lowerBound,upperBound,15,limit,Integrand_Fn_1,0d0,1d-11,2,nw,0,res,abserr,neval,ier,work)
	Fn=(res(1)-1d0)/q2
	abserr(1)=abserr(1)/q2
	if (ier==1.and.(dabs(abserr(1)/res(1))<1d-11.or.dabs(abserr(1)/Fn)<1d-11.or.dabs(abserr(1)/(Fn+F))<1d-11)) ier=0
	if (ier/=0) then
		print '(A)', 'An error occurred during numerical integration in function TDCS_Born_ScrCorr.'
		print *
		stop
	end if
	if (nd_F>=22.and.nd_F<37) then
		Fn_QP=quad(Fn,0d0)
	else if (nd_F>=37) then
		Fn_MP=MPREALD(Fn)
	end if
end if
if (nd_F<22) then
	F1=(Fn+F)**2
	if (scrCorrOnly) F1=F1-1d0/q2**2
else if (nd_F<37) then
	F1_QP=(Fn_QP+F_QP)**2
	if (scrCorrOnly) F1_QP=F1_QP-one_QP/q2_QP**2
	F1=F1_QP%hi
else
	F1_MP=(Fn_MP+F_MP)**2
	if (scrCorrOnly) F1_MP=F1_MP-one_MP/q2_MP**2
	F1=dble(F1_MP)
end if
TDCS_Born_ScrCorr=F1*TDCS_Born_ScrCorr
return
end

function Integrand_Fn(r)
double precision Integrand_Fn,r,rho_n,q,qr,sinc_qr
common /Integrand_Fn_q/ q
qr=q*r
if (dabs(qr)<5d-7) then
	sinc_qr=1d0-qr**2/6d0
else
	sinc_qr=dsin(qr)/qr
end if
Integrand_Fn=rho_n(r)*sinc_qr*r**2
return
end

subroutine Integrand_Fn_1(ndim,r,numfun,funvls)
integer ndim,numfun
double precision r(1),funvls(1),Integrand_Fn
funvls(1)=Integrand_Fn(r(1))
return
end

function TDCS_SM()
use quadruple_precision
implicit none
double precision :: TDCS_SM,TDCS_Born_ScrCorr,p11,p22,p12,px1,px2,e11,e22,e12,Nfact,k2,kp12,kp21,m,km,a1,a2,aZ,pi_=3.1415926535897932384626433832795d0
double precision e1,e2,k,p1,p2,d1,d2,q2,uv,x,x1,a2x,Vr,Vi,Wr,Wi,Wrm,Wim,md1k,md2k,b1,b2,r,i,J1abs2,Vdr,Vdi,a2xWdr,a2xWdi,aWmr,aWmi,px12,Phi,aZqkd1d2,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor
complex*16 CHypergeom,VF,WF,J1,J1conjg,J2(3),J3(3),J2p1,J2p2,J2k,J2p1conjg,J2p2conjg,J3p1,J3p2,J3k,J3p1conjg,J3p2conjg,J3kconjg,c1,c2,c3
complex*16 prod1,prod2,prod3
double precision snorm
integer nexp,ier
logical nlo
common /ekp_DP/ e1,e2,k,p1,p2
common /pprod/ p11,p22,p12,px1,px2
common /eprod/ e11,e22,e12
common /Born_SM_aux/ d1,d2,q2,uv,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,upperBound_Fn,Elwert_factor,nexp
common /SM_aux/ Nfact,k2,kp12,kp21,m,km,a1,a2,aZ,nlo
type (quad) e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
type (quad) p11_QP,p22_QP,p12_QP,px1_QP,px2_QP
type (quad) e11_QP,e22_QP,e12_QP
type (quad) d1_QP,d2_QP,q2_QP,uv_QP
type (quad) Nfact_QP,k2_QP,kp12_QP,kp21_QP,m_QP,km_QP,a1_QP,a2_QP,aZ_QP,zero,one,two
type (quad) px12_QP,Phi_QP,b1_QP
type (quad) VF_QP,WF_factor_QP,J1_QP,J2_QP(3),J3_QP(3),J2p1_QP,J2p2_QP,J2k_QP,J3p1_QP,J3p2_QP,J3k_QP,c1_QP,c2_QP,c3_QP
type (quad) prod1_QP,prod2_QP,prod3_QP
type (quad) snorm_QP,aZqkd1d2_QP,term,TDCS_SM_QP
common /ekp_QP/ e1_QP,e2_QP,k_QP,p1_QP,p2_QP,theta1_QP,s1_QP
common /pprod_QP/ p11_QP,p22_QP,p12_QP,px1_QP,px2_QP
common /eprod_QP/ e11_QP,e22_QP,e12_QP
common /Born_SM_aux_QP/ d1_QP,d2_QP,q2_QP,uv_QP
common /SM_aux_QP/ Nfact_QP,k2_QP,kp12_QP,kp21_QP,m_QP,km_QP,a1_QP,a2_QP,aZ_QP,VF_QP,WF_factor_QP
TDCS_SM=0d0
if (k==0d0) then
	if (q2_QP%hi<=0d0) return
	zero=quad(0d0,0d0)
	one=quad(1d0,0d0)
	two=quad(2d0,0d0)
	J1_QP=two*e1_QP*(-VF_QP/d2_QP+WF_factor_QP)
	J2_QP(1)=VF_QP/d2_QP-WF_factor_QP
	J2_QP(2)=-VF_QP/d2_QP
	J2_QP(3)=zero
	J3_QP(1)=zero
	J3_QP(2)=-WF_factor_QP
	J3_QP(3)=zero
	!
	J2p1_QP=prod1_QP(J2_QP)
	J2p2_QP=prod2_QP(J2_QP)
	J2k_QP=prod3_QP(J2_QP)
	J3p1_QP=prod1_QP(J3_QP)
	J3p2_QP=prod2_QP(J3_QP)
	J3k_QP=prod3_QP(J3_QP)
	!
	px12_QP=px1_QP*px2_QP
	b1_QP=e12_QP-one-px12_QP
	c1_QP=J2k_QP*px2_QP
	c2_QP=J3k_QP*px1_QP
	c3_QP=e1_QP*(J3p2_QP-J2k_QP*px2_QP)+e2_QP*(J2p1_QP-J3k_QP*px1_QP)
	TDCS_SM_QP=b1_QP*J1_QP**2+(e12_QP+one+px12_QP)*(snorm_QP(J2_QP)+snorm_QP(J3_QP))+&
		two*((J3p1_QP-J2p1_QP)*c1_QP-(J3p2_QP-J2p2_QP)*c2_QP-(e12_QP+one+p12_QP)*J2k_QP*J3k_QP+J2p1_QP*J3p2_QP-J2p2_QP*J3p1_QP+&
		J1_QP*c3_QP+(J2_QP(1)*J3p1_QP+J2_QP(2)*J3p2_QP+J2_QP(3)*J3k_QP)*(p12_QP-px12_QP))
	if (TDCS_SM_QP%hi/=0d0.or.TDCS_SM_QP%lo/=0d0) TDCS_SM_QP=Nfact_QP/q2_QP**2*TDCS_SM_QP
	if (nlo.and.q2_QP%hi>0d0) then
		Phi_QP=a1_QP*(log(q2_QP)-log(m_QP))
		aZqkd1d2_QP=aZ_QP*(px1_QP-px2_QP)/(d1_QP*d2_QP)
		term=(b1_QP*J1_QP+c3_QP)*cos(Phi_QP)
		if (term%hi/=0d0.or.term%lo/=0d0) TDCS_SM_QP=TDCS_SM_QP+Nfact_QP*pi**2*aZqkd1d2_QP*(one/(pi*q2_QP**quad(1.5d0,0d0))*term)
	end if
	TDCS_SM=TDCS_SM_QP%hi
	if (nexp>0.or.R_atom>0d0) TDCS_SM=TDCS_SM_QP+Elwert_factor*TDCS_Born_ScrCorr(.true.)
	return
end if
!
x1=km*d1*d2/q2
x=1d0-x1
a2x=a2*x
VF=CHypergeom(dcmplx(0d0,-a1),dcmplx(0d0,a2),1d0,x,x1,1,ier)
if (ier/=0) return
Vr=dreal(VF)
Vi=dimag(VF)
WF=CHypergeom(dcmplx(1d0,-a1),dcmplx(1d0,a2),2d0,x,x1,2,ier)
if (ier/=0) return
Wr=dreal(WF)
Wi=dimag(WF)
Wrm=Wr/m
Wim=Wi/m
md1k=m/d1+k2
md2k=m/d2-k2
!
!J1:
b1=2d0*(e2/d1-e1/d2)
b2=2d0*(e1*a2*md2k-e2*a1*md1k)
r=b1*(Vr-a2x*Wi)-b2*Wim
i=b1*(Vi+a2x*Wr)+b2*Wrm
J1=dcmplx(r,i)
J1conjg=dconjg(J1)
J1abs2=r*r+i*i
!
!J2:
Vdr=Vr/d2
Vdi=Vi/d2
a2xWdr=a2x*Wr/d2
a2xWdi=a2x*Wi/d2
aWmr=a2*Wrm
aWmi=a2*Wim
b1=md2k-kp21
J2(1)=dcmplx(Vdr-a2xWdi+aWmi*b1,Vdi+a2xWdr-aWmr*b1)
b1=-md2k-k2
J2(2)=dcmplx(-Vdr+a2xWdi+aWmi*b1,-Vdi-a2xWdr-aWmr*b1)
J2(3)=dcmplx(-Vdr+a2xWdi-aWmi*md2k,-Vdi-a2xWdr+aWmr*md2k)*k
!
!J3:
Vdr=Vr/d1
Vdi=Vi/d1
a2xWdr=a2x*Wr/d1
a2xWdi=a2x*Wi/d1
aWmr=a1*Wrm
aWmi=a1*Wim
b1=md1k-k2
J3(1)=dcmplx(Vdr-a2xWdi+aWmi*b1,Vdi+a2xWdr-aWmr*b1)
b1=-md1k-kp12
J3(2)=dcmplx(-Vdr+a2xWdi+aWmi*b1,-Vdi-a2xWdr-aWmr*b1)
J3(3)=dcmplx(-Vdr+a2xWdi-aWmi*md1k,-Vdi-a2xWdr+aWmr*md1k)*k
!
J2p1=prod1(J2)
J2p2=prod2(J2)
J2k=prod3(J2)
J2p1conjg=dconjg(J2p1)
J2p2conjg=dconjg(J2p2)
J3p1=prod1(J3)
J3p2=prod2(J3)
J3k=prod3(J3)
J3p1conjg=dconjg(J3p1)
J3p2conjg=dconjg(J3p2)
J3kconjg=dconjg(J3k)
!
px12=px1*px2
b1=e12-1d0-px12
c1=J2k*px2
c2=J3k*px1
c3=e1*(J3p2-J2k*px2)+e2*(J2p1-J3k*px1)
! Haug (2008):
TDCS_SM=b1*J1abs2+(e12+1d0+px12)*(snorm(J2)+snorm(J3))+&
	2d0*dreal((J3p1conjg-J2p1conjg)*c1-(J3p2conjg-J2p2conjg)*c2-(e12+1d0+p12)*J2k*J3kconjg+J2p1*J3p2conjg-J2p2*J3p1conjg+&
	J1conjg*c3+(J2(1)*J3p1conjg+J2(2)*J3p2conjg+J2(3)*J3kconjg)*(p12-px12))
if (TDCS_SM/=0d0) TDCS_SM=Nfact/q2**2*TDCS_SM
if (nlo.and.q2>0d0) then
	Phi=a1*dlog(q2/(k2*d2))-a2*dlog(m/(k2*d2))
	aZqkd1d2=aZ*(px1-px2-k)/(d1*d2)
	TDCS_SM=TDCS_SM+Nfact*pi_**2*aZqkd1d2*(1d0/(pi_*q2**1.5d0)*dreal((b1*J1+c3)*dcmplx(dcos(Phi),dsin(Phi)))&
!	+0.25d0/q2*aZqkd1d2*b1& ! The inconsistent (NNLO) part of the original definition of the NLO correction term,
!	which was shown to cause inaccuracies at large angles (see Mangiarotti et al, Radiat. Phys. Chem. (2020))
	)
end if
if (nexp>0.or.R_atom>0d0) TDCS_SM=TDCS_SM+Elwert_factor*TDCS_Born_ScrCorr(.true.)
return
end

function prod1(v) ! scalar product of complex vector v and p1
implicit none
complex*16 prod1,v(3)
double precision p11,p22,p12,px1,px2
common /pprod/ p11,p22,p12,px1,px2
prod1=v(1)*p11+v(2)*p12+v(3)*px1
return
end

function prod2(v) ! scalar product of complex vector v and p2
implicit none
complex*16 prod2,v(3)
double precision p11,p22,p12,px1,px2
common /pprod/ p11,p22,p12,px1,px2
prod2=v(1)*p12+v(2)*p22+v(3)*px2
return
end

function prod3(v) ! scalar product of complex vector v and k unit vector
implicit none
complex*16 prod3,v(3)
double precision p11,p22,p12,px1,px2
common /pprod/ p11,p22,p12,px1,px2
prod3=v(1)*px1+v(2)*px2+v(3)
return
end

function snorm(v) ! squared norm of complex vector v
implicit none
complex*16 v(3)
double precision snorm,p11,p22,p12,px1,px2
double precision r1,i1,r2,i2,r3,i3
common /pprod/ p11,p22,p12,px1,px2
r1=dreal(v(1))
i1=dimag(v(1))
r2=dreal(v(2))
i2=dimag(v(2))
r3=dreal(v(3))
i3=dimag(v(3))
snorm=(r1**2+i1**2)*p11+(r2**2+i2**2)*p22+(r3**2+i3**2)+&
	2d0*((r2*r1+i2*i1)*p12+(r3*r1+i3*i1)*px1+(r3*r2+i3*i2)*px2)
return
end

function prod1_QP(v) ! scalar product of real vector v and p1
use quadruple_precision
implicit none
type (quad) prod1_QP,v(3)
type (quad) p11,p22,p12,px1,px2
common /pprod_QP/ p11,p22,p12,px1,px2
prod1_QP=v(1)*p11+v(2)*p12+v(3)*px1
return
end

function prod2_QP(v) ! scalar product of real vector v and p2
use quadruple_precision
implicit none
type (quad) prod2_QP,v(3)
type (quad) p11,p22,p12,px1,px2
common /pprod_QP/ p11,p22,p12,px1,px2
prod2_QP=v(1)*p12+v(2)*p22+v(3)*px2
return
end

function prod3_QP(v) ! scalar product of real vector v and k unit vector
use quadruple_precision
implicit none
type (quad) prod3_QP,v(3)
type (quad) p11,p22,p12,px1,px2
common /pprod_QP/ p11,p22,p12,px1,px2
prod3_QP=v(1)*px1+v(2)*px2+v(3)
return
end

function snorm_QP(v) ! squared norm of real vector v
use quadruple_precision
implicit none
type (quad) v(3)
type (quad) snorm_QP,p11,p22,p12,px1,px2
common /pprod_QP/ p11,p22,p12,px1,px2
snorm_QP=v(1)**2*p11+v(2)**2*p22+v(3)**2+&
	quad(2d0,0d0)*(v(2)*v(1)*p12+v(3)*v(1)*px1+v(3)*v(2)*px2)
return
end

function NC(f,npoints,npoints_NC,coef_NC)
implicit none
integer n,npoints,npoints_NC,ipoint_NC
double precision NC,f(*),coef_NC(npoints_NC),f_prev,f_cur
NC=0d0
ipoint_NC=2
f_prev=f(1)
do n=2,npoints
	f_cur=f(n)
	if (ipoint_NC==2) NC=NC+f_prev*coef_NC(1)
	NC=NC+f_cur*coef_NC(ipoint_NC)
	ipoint_NC=ipoint_NC+1
	if (ipoint_NC>npoints_NC) ipoint_NC=2
	f_prev=f_cur
end do
return
end

function DDCS_DP(theta)
implicit none
integer nexp,i,n
double precision I1(0:200),I2(0:200)
double precision theta,DDCS_DP
double precision a(0:200),b(0:200),b2(0:200),b2_inv(0:200),expRa(0:200),Z_fraction_Ra,pi
data pi/3.1415926535897932384626433832795d0/
common /Vparms/ a,b,b2,b2_inv,expRa,Z_fraction_Ra,nexp
DDCS_DP=0d0
do i=0,nexp
	if (a(i)==0d0) cycle
	call I12_DP(b2(i),theta,I1(i),I2(i))
	DDCS_DP=DDCS_DP+a(i)**2*I1(i)
end do
do i=0,nexp
	if (a(i)==0d0) cycle
	do n=i+1,nexp
		if (a(n)==0d0) cycle
		if (b2(i)/=b2(n)) then
			DDCS_DP=DDCS_DP+2d0*a(i)*a(n)/(b2(n)-b2(i))*(I2(i)-I2(n))
		else
			DDCS_DP=DDCS_DP+2d0*a(i)*a(n)*I1(i)
		end if
	end do
end do
return
end

function DDCS_QP(theta)
use quadruple_precision
implicit none
integer nexp,i,n
type (quad) DCS,I1(0:200),I2(0:200),two,zero
double precision theta,DDCS_QP
type (quad) a(0:200),b(0:200),b2(0:200),b2_inv(0:200),expRa(0:200),Z_fraction_Ra,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0
common /Vparms_QP/ a,b,b2,b2_inv,expRa,Z_fraction_Ra,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,nexp
zero=quad(0d0,0d0)
two=quad(2d0,0d0)
DCS=zero
do i=0,nexp
	if (a(i)==zero) cycle
	call I12_QP(b2(i),quad(theta,0d0),I1(i),I2(i))
	DCS=DCS+a(i)**2*I1(i)
end do
do i=0,nexp
	if (a(i)==zero) cycle
	do n=i+1,nexp
		if (a(n)==zero) cycle
		if (b2(i)%hi/=b2(n)%hi.or.b2(i)%lo/=b2(n)%lo) then
			DCS=DCS+two*a(i)*a(n)/(b2(n)-b2(i))*(I2(i)-I2(n))
		else
			DCS=DCS+two*a(i)*a(n)*I1(i)
		end if
	end do
end do
DDCS_QP=DCS%hi
return
end

function DDCS_MP(theta)
use mpmodule
implicit none
integer nexp,i,n
type (mp_real) DCS,two,zero
type (mp_real), allocatable, save :: I1(:),I2(:)
double precision theta,DDCS_MP
type (mp_real) a(0:200),b(0:200),b2(0:200),b2_inv(0:200),expRa(0:200),Z_fraction_Ra,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0
common /Vparms_MP/ a,b,b2,b2_inv,expRa,Z_fraction_Ra,R_atom,q_thr,F2_0,R_1,R_2,q_thr_n,Fn_0,nexp
if (.not.allocated(I1)) then
	allocate(I1(0:nexp))
	allocate(I2(0:nexp))
end if
zero=MPREAL('0.d0')
two=MPREAL('2.d0')
DCS=zero
do i=0,nexp
	if (a(i)==zero) cycle
	call I12_MP(b2(i),MPREALD(theta),I1(i),I2(i))
	DCS=DCS+a(i)**2*I1(i)
end do
do i=0,nexp
	if (a(i)==zero) cycle
	do n=i+1,nexp
		if (a(n)==zero) cycle
		if (b2(i)/=b2(n)) then
			DCS=DCS+two*a(i)*a(n)/(b2(n)-b2(i))*(I2(i)-I2(n))
		else
			DCS=DCS+two*a(i)*a(n)*I1(i)
		end if
	end do
end do
DDCS_MP=dble(DCS)
return
end

subroutine I12_DP(b2,theta,I1,I2)
implicit none
double precision b2,theta,I1,I2,e1,e2,k,p1,p2,zero,one,two,three,four,eight,sixteen,pi,alpha,re,mbFactor
double precision s,c,p1k,p1k2,D1,D1k,W,L1a,L1,L2
data pi/3.1415926535897932384626433832795d0/
common /ekp_DP/ e1,e2,k,p1,p2
zero=0d0
one=1d0
two=2d0
three=3d0
four=4d0
eight=8d0
sixteen=16d0
alpha=one/137.0359991d0
re=3.861592676d-13*alpha
mbFactor=1d31
c=dcos(theta)
s=dsin(theta)
p1k2=p1*p1-two*p1*k*c+k*k
p1k=dsqrt(p1k2)
D1k=two*(e1-p1*c)
D1=D1k*k
W=dsqrt((p1*D1k)**2+two*b2*(e1*D1k-two)+b2*b2)
L1a=(e1*e2-one)*D1k+e2*b2
L1=dlog((L1a+p2*W)/(L1a-p2*W))
L2=dlog(((p1k+p2)**2+b2)/((p1k-p2)**2+b2))
I1=alpha/(two*pi)*re*re/p1*mbFactor*(sixteen*p2*(four*e1*e1+b2)*(p1*s/W**2)**2&
	-two*p2/W**2*(four*e1*e1+two*e1*e2-e2*D1k+b2*(one-two*e2/D1k))&
	+two*p2/W**2*(D1+two*(e1*e2-one)+b2*(one-two*e2/D1k))/((D1+b2)**2+four*p2**2*b2)&
		*((sixteen*e1*e2-four*e1**2*b2-b2*b2)-(four*e1*e1+b2)*D1k/W**2&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	-two*p2/((D1+b2)**2+four*p2**2*b2)*(four/D1k**2*(four*e2*e2+(one-D1)*b2)&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(D1k*p1k2))&
	-four/D1k*dlog(e2+p2)+L1/W*(two*k+four/D1k*(e1*e1+p2*p2+b2)&
		+two/(W*W)*(e1-two/D1k+b2/D1k)&
			*(eight*e1*e2-D1*D1/two-b2*(two*e1*e1+two*p2*p2+D1)-b2*b2)&
		+(two*(two*e1*e1+b2)*(D1k-two*e2)+D1*D1k+two*(e1*e2-one)*D1k)/(W*W)&
		-three/(W**4)*(four*e1*e1+b2)*(e1*D1k-two+b2)&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k-two*k+k*(D1-two*e2*k)/(two*p1k2)))
I2=-alpha/(two*pi)*re*re/p1*mbFactor*(two*p2/W**2*(four*e1*e1+b2)*(e1*D1k-two+b2)&
	+L1/W*(k*(D1+two*b2)+two/D1k*(b2*b2+two*b2*(e1*e1+p2*p2)-eight*e1*e2)&
		+(four*e1*e1+b2)/(W*W)*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k*(four*e2*e2+b2*(one-D1))&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(two*p1k2))&
	-four/D1k*b2*dlog(e2+p2))
return
end

subroutine I12_QP(b2,theta,I1,I2)
use quadruple_precision
implicit none
type (quad) b2,theta,I1,I2,e1,e2,k,p1,p2,theta1,s1,zero,one,two,three,four,eight,sixteen,alpha,re,mbFactor
type (quad )s,c,p1k,p1k2,D1,D1k,W,L1a,L1,L2
common /ekp_QP/ e1,e2,k,p1,p2,theta1,s1
zero=quad(0d0,0d0)
one=quad(1d0,0d0)
two=quad(2d0,0d0)
three=quad(3d0,0d0)
four=quad(4d0,0d0)
eight=quad(8d0,0d0)
sixteen=quad(16d0,0d0)
alpha=one/quad(137.0359991d0,0d0)
re=quad(3.861592676d-13,0d0)*alpha
mbFactor=quad(1d31,0d0)
c=cos(theta)
s=sin(theta)
p1k2=p1*p1-two*p1*k*c+k*k
p1k=sqrt(p1k2)
D1k=two*(e1-p1*c)
D1=D1k*k
W=sqrt((p1*D1k)**2+two*b2*(e1*D1k-two)+b2*b2)
L1a=(e1*e2-one)*D1k+e2*b2
L1=log((L1a+p2*W)/(L1a-p2*W))
L2=log(((p1k+p2)**2+b2)/((p1k-p2)**2+b2))
I1=alpha/(two*pi)*re*re/p1*mbFactor*(sixteen*p2*(four*e1*e1+b2)*(p1*s/W**2)**2&
	-two*p2/W**2*(four*e1*e1+two*e1*e2-e2*D1k+b2*(one-two*e2/D1k))&
	+two*p2/W**2*(D1+two*(e1*e2-one)+b2*(one-two*e2/D1k))/((D1+b2)**2+four*p2**2*b2)&
		*((sixteen*e1*e2-four*e1**2*b2-b2*b2)-(four*e1*e1+b2)*D1k/W**2&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	-two*p2/((D1+b2)**2+four*p2**2*b2)*(four/D1k**2*(four*e2*e2+(one-D1)*b2)&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(D1k*p1k2))&
	-four/D1k*log(e2+p2)+L1/W*(two*k+four/D1k*(e1*e1+p2*p2+b2)&
		+two/(W*W)*(e1-two/D1k+b2/D1k)&
			*(eight*e1*e2-D1*D1/two-b2*(two*e1*e1+two*p2*p2+D1)-b2*b2)&
		+(two*(two*e1*e1+b2)*(D1k-two*e2)+D1*D1k+two*(e1*e2-one)*D1k)/(W*W)&
		-three/(W**4)*(four*e1*e1+b2)*(e1*D1k-two+b2)&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k-two*k+k*(D1-two*e2*k)/(two*p1k2)))
I2=-alpha/(two*pi)*re*re/p1*mbFactor*(two*p2/W**2*(four*e1*e1+b2)*(e1*D1k-two+b2)&
	+L1/W*(k*(D1+two*b2)+two/D1k*(b2*b2+two*b2*(e1*e1+p2*p2)-eight*e1*e2)&
		+(four*e1*e1+b2)/(W*W)*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k*(four*e2*e2+b2*(one-D1))&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(two*p1k2))&
	-four/D1k*b2*log(e2+p2))
return
end

subroutine I12_MP(b2,theta,I1,I2)
use mpmodule
implicit none
type (mp_real) b2,theta,I1,I2,e1,e2,k,p1,p2,zero,one,two,three,four,eight,sixteen,pi,alpha,re,mbFactor
type (mp_real) s,c,p1k,p1k2,D1,D1k,W,L1a,L1,L2
common /ekp_MP/ e1,e2,k,p1,p2
zero=MPREAL('0.d0')
one=MPREAL('1.d0')
two=MPREAL('2.d0')
three=MPREAL('3.d0')
four=MPREAL('4.d0')
eight=MPREAL('8.d0')
sixteen=MPREAL('16.d0')
pi=MPPI()
alpha=one/MPREAL('137.0359991d0')
re=MPREAL('3.861592676d-13')*alpha
mbFactor=MPREAL('1.d31')
c=cos(theta)
s=sin(theta)
p1k2=p1*p1-two*p1*k*c+k*k
p1k=sqrt(p1k2)
D1k=two*(e1-p1*c)
D1=D1k*k
W=sqrt((p1*D1k)**2+two*b2*(e1*D1k-two)+b2*b2)
L1a=(e1*e2-one)*D1k+e2*b2
L1=log((L1a+p2*W)/(L1a-p2*W))
L2=log(((p1k+p2)**2+b2)/((p1k-p2)**2+b2))
I1=alpha/(two*pi)*re*re/p1*mbFactor*(sixteen*p2*(four*e1*e1+b2)*(p1*s/W**2)**2&
	-two*p2/W**2*(four*e1*e1+two*e1*e2-e2*D1k+b2*(one-two*e2/D1k))&
	+two*p2/W**2*(D1+two*(e1*e2-one)+b2*(one-two*e2/D1k))/((D1+b2)**2+four*p2**2*b2)&
		*((sixteen*e1*e2-four*e1**2*b2-b2*b2)-(four*e1*e1+b2)*D1k/W**2&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	-two*p2/((D1+b2)**2+four*p2**2*b2)*(four/D1k**2*(four*e2*e2+(one-D1)*b2)&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(D1k*p1k2))&
	-four/D1k*log(e2+p2)+L1/W*(two*k+four/D1k*(e1*e1+p2*p2+b2)&
		+two/(W*W)*(e1-two/D1k+b2/D1k)&
			*(eight*e1*e2-D1*D1/two-b2*(two*e1*e1+two*p2*p2+D1)-b2*b2)&
		+(two*(two*e1*e1+b2)*(D1k-two*e2)+D1*D1k+two*(e1*e2-one)*D1k)/(W*W)&
		-three/(W**4)*(four*e1*e1+b2)*(e1*D1k-two+b2)&
			*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k-two*k+k*(D1-two*e2*k)/(two*p1k2)))
I2=-alpha/(two*pi)*re*re/p1*mbFactor*(two*p2/W**2*(four*e1*e1+b2)*(e1*D1k-two+b2)&
	+L1/W*(k*(D1+two*b2)+two/D1k*(b2*b2+two*b2*(e1*e1+p2*p2)-eight*e1*e2)&
		+(four*e1*e1+b2)/(W*W)*(D1*D1k+two*(e1*e2-one)*D1k+b2*(D1k-two*e2)))&
	+L2/(D1k*p1k)*(two/D1k*(four*e2*e2+b2*(one-D1))&
		+k*(D1*D1+two*(e1*e2-one)*D1+b2*(D1-two*e2*k))/(two*p1k2))&
	-four/D1k*b2*log(e2+p2))
return
end
