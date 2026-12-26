!****************************************************************************
!
! Copyright (C) 2022 - 2025 Andrius Poskus (e-mail: andrius.poskus@ff.vu.lt)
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
subroutine Brems_CS_interp(Z,T1,Ep,CS_int0,T1_fn,Ep_T1_fn,grid_fn_prefix,grid_fn_suffix,fn,Ep_T1_min,Ep_T1_max,Ep_T1_max_thr,relErrThr,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr,&
		T1_low_min,T1_low_max,T1_high_min,T1_high_max,exclude_large_T1_T2,fn_low,appr_low,IV_low,fn_high,appr_high,IV_high,fn_interm,appr_interm,IV_interm,&
		useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,isAbsErr,checkTabPos,T1a,T1_interm,n_T1_max,n_T1_low,n_T1_interm,n_T1,Ep_T1,n_Ep_T1_max,n_Ep_T1,CS_interp,&
		nKnots_min,nKnots_max,spline_wt_thr,np,spline_fn_prefix,spline_fn_suffix)
implicit none

interface
subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
end subroutine WriteErrorMessage
end interface

double precision Z,T1,Ep,T1_low_min,T1_low_max(2),T1_high_min(2),T1_high_max,Ep_T1_min,Ep_T1_max,Ep_T1_max_thr,Ep_T1_min_tmp,Ep_T1_max_tmp,spline_wt_thr
double precision T1_low_end,T1_high_start,T1_excl_start,T1_excl_end
integer CS_int0,CS_int,appr_low(0:1),IV_low(0:1),appr_high(0:1),IV_high(0:1),appr_interm(0:1),IV_interm(0:1),useHeaders(0:2),colNum_CS(0:2),colNum_relErr(0:2),colNum_rel_diff(0:2),isAbsErr(0:2),np
character(256) header_CS(0:2),header_relErr(0:2),header_rel_diff(0:2),T1_fn,Ep_T1_fn,fn_low(0:1),fn_high(0:1),fn_interm(0:1),grid_fn_prefix,grid_fn_suffix,grid_fn,fn,spline_fn_prefix,spline_fn_suffix,spline_fn
integer exclude_large_T1_T2,n_T1_max,n_T1_low,n_T1_interm,n_T1,n_Ep_T1_max,n_Ep_T1,n_Ep_T1_bak,nCol,size,ftell,ier,ier0,ier1,i,j,k,n,n_low,n_excl,nKnots_min,nKnots_max,nKnots,n_fitted
integer permut(n_T1_max),i_Ep_T1_min,i_Ep_T1_max,i_Ep_T1_min_tmp,i_Ep_T1_max_tmp,appr_max(0:1),colNum_CS_min(0:2),colNum_CS_max
data appr_max/2,1/,colNum_CS_min/6,4,10/,colNum_CS_max/1000/
double precision CS_knots(n_T1_max,n_Ep_T1_max),CS_knots_interm(n_T1_max,n_Ep_T1_max),relStdDev_knots(n_T1_max,n_Ep_T1_max),relStdDev_knots_interm(n_T1_max,n_Ep_T1_max)
double precision relErrThr(2),T1a(n_T1_max),T1_interm(n_T1_max),Ep_T1(n_Ep_T1_max),Ep_T1_bak(n_Ep_T1_max),CS_interp,Ep_T1_file(0:n_Ep_T1_max),T1_CS_mode_thr,T2_CS_mode_thr,tip_thr
double precision x(n_T1_max),y(n_T1_max),yerr(n_T1_max),x_excl(n_T1_max),y_excl(n_T1_max),yerr_excl(n_T1_max),x1,y1,yerr1
double precision knots(0:n_T1_max-1),s(-1:n_T1_max),err(-1:n_T1_max),y_appr(n_T1_max),SSE_wt,SSE
double precision maxRelDev,x_maxRelDev,maxRelDev_excl,x_maxRelDev_excl
double precision, allocatable :: x_spline(:),y_spline(:)
double precision Z_file,T1_file,Ep_file,CS_file,ftemp,ftemp_prev,Ep_T1_cur
logical :: checkTabPos,exists,lg_x=.true.,lg_y=.true.,fileType_used(0:2),is_relErr(0:2)
character(1) tab,ch,ch_prev
character(30) header(0:n_Ep_T1_max,2),c
integer :: nWriteAttempts_max=20
CS_int=iabs(CS_int0)
! "CS_int" is an integer number equal to 0, +/-1, +/-2, +/-3, or +/-4, which specifies the extent of the calculations, and which indicates
! if a successful spline fitting and interpolation must be followed by a "normal" run of BREMS, using the interpolated value of the CS instead
! of parameter "CS_ref_spline" The latter case corresponds to a positive value of CS_int greater than 1 (i.e., 2, 3, or 4). Then the default
! or user-specified value of CS_ref_spline is ignored (a warning is displayed). The allowed values of parameter "CS_int" are the following:
!
! 0 –    no interpolation (then this special mode of operation is not applied, and all parameters whose name starts with "CS_int_" are ignored),
!
! +/-1 – only create the list of grid points for the spline fitting and write them to the file whose name is defined by parameter "CS_int_fn_grid",
!
! +/-2 – read the spline-fitting grid data from the file whose name is defined by parameters "CS_int_grid_fn_prefix" and "CS_int_grid_fn_suffix"
!        or create the latter file (if it does not exist), then calculate the interpolated value, write it to the file whose name is defined by
!        parameter "CS_int_fn", and then either quit (when CS_int = -2) or use the interpolated value in place of CS_ref_spline (when CS_int = 2),
!
! +/-3 – read the interpolated value from the file whose name is defined by parameter "CS_int_fn" and then either use it in place of CS_ref_spline
!        (when CS_int = 3) or quit (when CS_int = -3), and if the read attempt fails, then read the spline-fitting grid data from the file whose
!        name is defined by parameters "CS_int_grid_fn_prefix" and "CS_int_grid_fn_suffix" (if it does not exist, then quit with an error message),
!        then calculate the interpolated value, write it to the file whose name is defined by parameter "CS_int_fn", and then either quit (when
!        CS_int = -3) or use the interpolated value in place of CS_ref_spline (when CS_int = 3),
!
! +/-4 – attempt to read the interpolated value from the file whose name is defined by parameter "CS_int_fn", and if the read attempt fails, then
!        quit with an error message (if the read is successful, then the behavior is the same as in the case "CS_int=+/-3").
if (CS_int>4) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int cannot be less than -4 or greater than 4.'
	print *
	stop
end if
!
! "CS_int_T1_fn" is the name of the file with the list of the grid values of T1 (in MeV). There must be one value per line (empty lines are ignored). 
!
! "CS_int_Ep_T1" is the name of the file with the list of the grid values of the ratio Ep / T1. There must be one value per line (empty lines are ignored).
! If this parameter is equal to the empty string, then the default list of values will be used.
!
! "CS_int_Ep_T1_min" and "CS_int_Ep_T1_max" are the minimum and maximum value of the ratio Ep / T1 to be used for creating the grid data file when |CS_int| <= 2.
! If CS_int_Ep_T1_min = CS_int_Ep_T1_max, then the mentioned list of values of Ep / T1 (either the default one or loaded from the file defined by parameter
! "CS_int_Ep_T1") will not be used. If CS_int_Ep_T1_min < CS_int_Ep_T1_max, then the program will use the values of Ep / T1 that simultaneously belong to
! the mentioned list and to the interval starting with CS_int_Ep_T1_min and ending with CS_int_Ep_T1_max. These two parameters may also be set equal to the
! special value -1, which indicates that they both must be replaced with the "current" value of Ep / T1, which is equal to the ratio of the two physical
! parameters "Ep" and "T1".
!
! "CS_int_Ep_T1_max_thr" is used only when CS_int_Ep_T1_max = 1. If the ratio Ep / T1 in the input file is greater than or equal to CS_int_Ep_T1_max_thr,
! then it is assumed to be equal to 1.
!
! "CS_int_grid_fn_prefix" and "CS_int_grid_fn_suffix" are, respectively, the prefix and suffix to be used in the name of the grid data file. If parameter
! "CS_int_grid_fn_prefix" is not the period ".", then these two strings will be added to the file name "root", which is the one-, two- or three-digit value
! of the atomic number (specified by parameter "Z"). The file name extension is always ".txt" (it must not be included in the mentioned suffix). Thus, the
! grid file name by default has the following format: 
!          <CS_int_grid_fn_prefix><Z><CS_int_grid_fn_suffix>.txt
! If parameter "CS_int_grid_fn_prefix" is equal to the period ".", then parameter "CS_int_grid_fn_suffix" must specify the complete name of the grid file
! (without the extension ".txt").
!
fileType_used(0:2)=.false.
do i=1,0,-1
	if (appr_low(i)>appr_max(i)) then
		print '(''Error in BREMS_CS_INTERP: CS_int_appr_low'',I1,'' cannot be greater than '',I1,''.'')', i,appr_max(i)
		print *
		stop
	end if
	if (i==1.and.Ep_T1_max>0d0.or.i==0.and.Ep_T1_min==0d0) fileType_used(2-max0(appr_low(i),0))=.true.
end do
do i=1,0,-1
	if (appr_high(i)>appr_max(i)) then
		print '(''Error in BREMS_CS_INTERP: CS_int_appr_high'',I1,'' cannot be greater than '',I1,''.'')', i,appr_max(i)
		print *
		stop
	end if
	if (i==1.and.Ep_T1_max>0d0.or.i==0.and.Ep_T1_min==0d0) fileType_used(2-max0(appr_high(i),0))=.true.
end do
do i=1,0,-1
	if (appr_interm(i)>appr_max(i)) then
		print '(''Error in BREMS_CS_INTERP: CS_int_appr_interm'',I1,'' cannot be greater than '',I1,''.'')', i,appr_max(i)
		print *
		stop
	end if
	if (i==1.and.Ep_T1_max>0d0.or.i==0.and.Ep_T1_min==0d0) fileType_used(2-max0(appr_interm(i),0))=.true.
end do
if ((Ep_T1_min>0d0.or.len_trim(fn_low(0))==0).and.len_trim(fn_low(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_low cannot be empty.'
	print *
	stop
end if
if ((Ep_T1_min>0d0.or.len_trim(fn_high(0))==0).and.len_trim(fn_high(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_high cannot be empty.'
	print *
	stop
end if
if ((Ep_T1_min>0d0.or.len_trim(fn_interm(0))==0).and.len_trim(fn_interm(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_interm cannot be empty.'
	print *
	stop
end if
if (Ep_T1_min==0d0.and.len_trim(fn_low(0))==0.and.len_trim(fn_low(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_low_0 cannot be empty.'
	print *
	stop
end if
if (Ep_T1_min==0d0.and.len_trim(fn_high(0))==0.and.len_trim(fn_high(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_high_0 cannot be empty.'
	print *
	stop
end if
if (Ep_T1_min==0d0.and.len_trim(fn_interm(0))==0.and.len_trim(fn_interm(1))==0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_fn_interm_0 cannot be empty.'
	print *
	stop
end if
do i=0,2
	is_relErr(i)=(isAbsErr(i)==0)
end do
do i=0,2
	if (.not.fileType_used(i)) cycle
	if (useHeaders(i)>0) then
		if (len_trim(header_CS(i))==0.or.colNum_relErr(i)/=0.and.len_trim(header_relErr(i))==0.or.colNum_rel_diff(i)/=0.and.len_trim(header_rel_diff(i))==0) then
			print '(A)', 'Error in BREMS_CS_INTERP: parameters "CS_int_header_..." cannot be equal to an empty string.'
			print *
			stop
		end if
	else
		if (colNum_CS(i)<colNum_CS_min(i).or.colNum_relErr(i)/=0.and.colNum_relErr(i)<colNum_CS_min(i).or.colNum_rel_diff(i)/=0.and.colNum_rel_diff(i)<colNum_CS_min(i)) then
			print '(''Error in BREMS_CS_INTERP: parameters "CS_int_colNum_..." cannot be less than'',I3,''.'')', colNum_CS_min(i)
			print *
			stop
		end if
		if (colNum_CS(i)>colNum_CS_max.or.colNum_relErr(i)>colNum_CS_max.or.colNum_rel_diff(i)>colNum_CS_max) then
			print '(''Error in BREMS_CS_INTERP: parameters "CS_int_colNum_..." cannot be greater than'',I3,''.'')', colNum_CS_max
			print *
			stop
		end if
		if (colNum_relErr(i)/=0.and.(colNum_relErr(i)==colNum_CS(i).or.colNum_relErr(i)==colNum_rel_diff(i))) then
			print '(''Error in BREMS_CS_INTERP: when CS_int_colNum_relErr'',I1,'' is non-zero, it must be different from CS_int_colNum_CS'',I1,'' and CS_int_colNum_rel_diff'',I1,''.'')', i,i,i
			print *
			stop
		end if
		if (colNum_rel_diff(i)==colNum_CS(i)) then
			print '(''Error in BREMS_CS_INTERP: CS_int_colNum_rel_diff'',I1,'' must be different from CS_int_colNum_CS'',I1,''.'')', i,i
			print *
			stop
		end if
	end if
end do
if (exclude_large_T1_T2<0.or.exclude_large_T1_T2>2) then
	print '(A)', 'Error in BREMS_CS_INTERP: parameter CS_int_exclude_large_T1_T2 must be equal to 0, 1, or 2.'
	print *
	stop
end if
if (np==1) then
	print '(A)', 'Error in BREMS_CS_INTERP: parameter CS_int_np cannot be equal to 1.'
	print *
	stop
end if
if (np>10001) then
	print '(A)', 'Error in BREMS_CS_INTERP: parameter CS_int_np cannot be greater than 10001.'
	print *
	stop
end if
if (iabs(nKnots_min)<=1.or.iabs(nKnots_max)<=1) then
	print '(A)', 'Error in BREMS_CS_INTERP: |CS_int_nKnots_min| and |CS_int_nKnots_max| must be greater than 1.'
	print *
	stop
end if
if (nKnots_min>nKnots_max) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_nKnots_min cannot be greater than CS_int_nKnots_max.'
	print *
	stop
end if
if (nKnots_min<0.and.nKnots_max>0) then
	print '(A)', 'Error in BREMS_CS_INTERP: CS_int_nKnots_min must have the same sign as CS_int_nKnots_max.'
	print *
	stop
end if
if (spline_wt_thr<0d0) then
	print '(A)', 'Error in BREMS_CS_INTERP: parameter CS_int_spline_wt_thr cannot be negative.'
	print *
	stop
end if

CS_interp=0d0
if (CS_int==0) return
if (CS_int>=2) then
	if (len_trim(fn)==0) then
		if (CS_int==4) then
			print '(A)', 'Error in BREMS_CS_INTERP: when CS_int = 4, the name of the file with values of the interpolated CS cannot be empty.'
			print *
			stop
		else if (CS_int==3) then
			CS_int=2
		end if
	else
		size=0
		inquire(FILE=fn, EXIST=exists)
		if (exists) then
			open(10,file=fn,position='APPEND')
			size=ftell(10)
			close(10)
			exists=(size>0)
		end if
		if (.not.exists) then
			if (CS_int==4) then
				print '(''Error in BREMS_CS_INTERP: file "'',A,''" does not exist or is empty.'')', trim(fn)
				print *
				stop
			else if (CS_int==3) then
				CS_int=2
			end if
		end if
	end if
end if
if (CS_int>=3) then
	open(10,file=fn)
	read(10,*,iostat=ier)
	do while(ier==0)
		read(10,*,iostat=ier) Z_file,T1_file,Ep_file,CS_file
		if (ier==0.and.dabs(Z_file-Z)<1d-12.and.dabs(T1_file-T1)<1d-12.and.dabs(Ep_file-Ep)<1d-12) CS_interp=CS_file
	end do
	close(10)
	if (ier>0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the data from file "'',A,''".'')', trim(fn)
		print *
		stop
	end if
	if (CS_interp>0d0) then
		print '(''CS_ref_spline = '',1pE18.10)', CS_interp
		return
	end if
	if (CS_int==4) then
		print '(''Error in BREMS_CS_INTERP: the required data have not been found in file "'',A,''".'')', trim(fn)
		print *
		stop
	else if (CS_int==3) then
		CS_int=2
	end if
end if

tab=char(9)

if (trim(grid_fn_prefix)=='.') then
	grid_fn=trim(grid_fn_suffix)//'.txt'
else if (idnint(Z)<10) then
	write(grid_fn,'(A,I1,A,''.txt'')') trim(grid_fn_prefix),idnint(Z),trim(grid_fn_suffix)
else if (idnint(Z)<100) then
	write(grid_fn,'(A,I2,A,''.txt'')') trim(grid_fn_prefix),idnint(Z),trim(grid_fn_suffix)
else
	write(grid_fn,'(A,I3,A,''.txt'')') trim(grid_fn_prefix),idnint(Z),trim(grid_fn_suffix)
end if
if (CS_int==2) then
	size=0
	inquire(FILE=grid_fn, EXIST=exists)
	if (exists) then
		open(10,file=grid_fn,position='APPEND')
		size=ftell(10)
		close(10)
		exists=(size>0)
	end if
	Ep_T1_cur=Ep/T1
end if

if (np>0) then
	allocate(x_spline(np),y_spline(np))
	if (trim(spline_fn_prefix)=='.') then
		if (len_trim(spline_fn_suffix)==0) then
			print '(A)', 'Error in BREMS_CS_INTERP: when parameter "spline_fn_prefix" is equal to ''.'', parameter "spline_fn_suffix" cannot be an empty string.'
			print *
			stop
		end if
		spline_fn=trim(spline_fn_suffix)//'.txt'
	else if (Ep_T1_cur>=1d-3) then
		if (idnint(Z)<10) then
			write(spline_fn,'(A,I1,''_'',F7.5,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
		else if (idnint(Z)<100) then
			write(spline_fn,'(A,I2,''_'',F7.5,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
		else
			write(spline_fn,'(A,I3,''_'',F7.5,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
		end if
	else if (idnint(Z)<10) then
		write(spline_fn,'(A,I1,''_'',1pE9.3,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
	else if (idnint(Z)<100) then
		write(spline_fn,'(A,I2,''_'',1pE9.3,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
	else
		write(spline_fn,'(A,I3,''_'',1pE9.3,A,''.txt'')') trim(spline_fn_prefix),idnint(Z),Ep_T1_cur,trim(spline_fn_suffix)
	end if
end if

if (CS_int==1.or.(.not.exists)) then
	if (iabs(CS_int0)==3) then
		print '(''Error in BREMS_CS_INTERP: the spline grid data file "'',A,''" does not exist or is empty.'')', trim(grid_fn)
		print *
		stop
	end if
	if (len_trim(T1_fn)==0) then
		print '(A)', 'Error in BREMS_CS_INTERP: if CS_int=1 or the required spline grid data file is missing, then the name of the file with the values of T1 cannot be an empty string.'
		print *
		stop
	end if
	exists=.false.
	size=0
	inquire(FILE=T1_fn, EXIST=exists)
	if (exists) then
		open(10,file=T1_fn,position='APPEND')
		size=ftell(10)
		close(10)
		exists=(size>0)
	end if
	if (.not.exists) then
		print '(''Error in BREMS_CS_INTERP: file "'',A,''" does not exist or is empty.'')', trim(T1_fn)
		print *
		stop
	end if
	open(10,file=T1_fn)
	read(10,*,iostat=ier) x1
	n_T1=0
	n_T1_low=0
	n_T1_interm=0
	do while(ier==0)
		if (x1<=0d0) then
			print '(''An error occurred in BREMS_CS_INTERP while reading the data from file "'',A,''": a zero or negative value has been found.'')', trim(T1_fn)
			print *
			stop
		end if
		if (x1<=T1_low_max(1)+1d-12.or.x1>=T1_high_min(1)-1d-12) then
			if (x1<=T1_low_max(1)+1d-12) n_T1_low=n_T1_low+1
			n_T1=n_T1+1
			T1a(n_T1)=x1
		else
			n_T1_interm=n_T1_interm+1
			T1_interm(n_T1_interm)=x1
		end if
		read(10,*,iostat=ier) x1
	end do
	close(10)
	if (ier>0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the data from file "'',A,''".'')', trim(T1_fn)
		print *
		stop
	end if

	exists=.false.
	if (Ep_T1_min<0d0.and.Ep_T1_min/=-1d0) then
		print '(A)', 'Error in BREMS_CS_INTERP: CS_int_Ep_T1_min cannot be negative, unless it is equal to the special value -1.'
		print *
		stop
	end if
	if (Ep_T1_max>1d0) then
		print '(A)', 'Error in BREMS_CS_INTERP: CS_int_Ep_T1_max cannot be greater than 1.'
		print *
		stop
	end if
	if (Ep_T1_max_thr>1d0) then
		print '(A)', 'Error in BREMS_CS_INTERP: CS_int_Ep_T1_max_thr cannot be greater than 1.'
		print *
		stop
	end if
	if (Ep_T1_max_thr<=0d0) then
		print '(A)', 'Error in BREMS_CS_INTERP: CS_int_Ep_T1_max_thr must be positive.'
		print *
		stop
	end if
	if (Ep_T1_min==Ep_T1_max) then
		n_Ep_T1=1
		if (Ep_T1_min==-1d0) then
			Ep_T1_min=Ep_T1_cur
			Ep_T1_max=Ep_T1_cur
		end if
		Ep_T1(1)=Ep_T1_min
	else
		if (Ep_T1_min>Ep_T1_max) then
			print '(A)', 'Error in BREMS_CS_INTERP: CS_int_Ep_T1_min cannot be greater than CS_int_Ep_T1_max.'
			print *
			stop
		end if
		if (Ep_T1_min<0d0) then
			print '(A)', 'Error in BREMS_CS_INTERP: when CS_int_Ep_T1_min < CS_int_Ep_T1_max, CS_int_Ep_T1_min cannot be negative.'
			print *
			stop
		end if
		if (len_trim(Ep_T1_fn)/=0) then
			size=0
			inquire(FILE=Ep_T1_fn, EXIST=exists)
			if (exists) then
				open(10,file=Ep_T1_fn,position='APPEND')
				size=ftell(10)
				close(10)
				exists=(size>0)
			end if
			if (.not.exists) then
				print '(''Error in BREMS_CS_INTERP: file "'',A,''" does not exist or is empty.'')', trim(Ep_T1_fn)
				print *
				stop
			end if
			open(10,file=Ep_T1_fn)
			n_Ep_T1=0
			read(10,*,iostat=ier) ftemp
			do while(ier==0)
				if (ftemp>=Ep_T1_min-1d-12.and.ftemp<=Ep_T1_max+1d-12) then
					n_Ep_T1=n_Ep_T1+1
					Ep_T1(n_Ep_T1)=ftemp
				end if
				read(10,*,iostat=ier) ftemp
			end do
			close(10)
			if (ier>0) then
				print '(''An error occurred in BREMS_CS_INTERP while reading the data from file "'',A,''".'')', trim(Ep_T1_fn)
				print *
				stop
			end if
			if (n_Ep_T1==0) then
				print '(''Error in BREMS_CS_INTERP: there are no values of the ratio Ep/T1 between the specified limits in file "'',A,''".'')', trim(Ep_T1_fn)
				print *
				stop
			end if
		else
			n_Ep_T1_bak=n_Ep_T1
			Ep_T1_bak(1:n_Ep_T1)=Ep_T1(1:n_Ep_T1)
			n_Ep_T1=0
			do i=1,n_Ep_T1_bak
				if (Ep_T1_bak(i)>=Ep_T1_min-1d-12.and.Ep_T1_bak(i)<=Ep_T1_max+1d-12) then
					n_Ep_T1=n_Ep_T1+1
					Ep_T1(n_Ep_T1)=Ep_T1_bak(i)
				end if
			end do
			if (n_Ep_T1==0) then
				print '(''Error in BREMS_CS_INTERP: there are no values of the ratio Ep/T1 between the specified limits in the default list of values of Ep/T1.'')'
				print *
				stop
			end if
		end if
	end if

	call quickSort(n_T1,T1a,permut)
	CS_knots=0d0
	CS_knots_interm=0d0
	relStdDev_knots=0d0
	relStdDev_knots_interm=0d0
	Ep_T1_min_tmp=2d-12
	Ep_T1_max_tmp=0d0
	if (Ep_T1_min>0d0.or.Ep_T1(1)>0d0.or.len_trim(fn_low(0))==0) then
		call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_low(1),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max,-1d300,T1_low_max(1),.true.,IV_low(1),appr_low(1),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
	else
		i_Ep_T1_max=1
		if (Ep_T1_max>0d0.and.Ep_T1(n_Ep_T1)>0d0) call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_low(1),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min_tmp,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min_tmp,i_Ep_T1_max,-1d300,T1_low_max(1),.true.,IV_low(1),appr_low(1),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
		call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_low(0),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min,Ep_T1_max_tmp,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max_tmp,-1d300,T1_low_max(1),.true.,IV_low(0),appr_low(0),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
	end if
	Ep_T1_min_tmp=2d-12
	Ep_T1_max_tmp=0d0
	if (Ep_T1_min>0d0.or.Ep_T1(1)>0d0.or.len_trim(fn_high(0))==0) then
		call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_high(1),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max,T1_high_min(1),1d300,.true.,IV_high(1),appr_high(1),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
	else
		i_Ep_T1_max=1
		if (Ep_T1_max>0d0.and.Ep_T1(n_Ep_T1)>0d0) call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_high(1),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min_tmp,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min_tmp,i_Ep_T1_max,T1_high_min(1),1d300,.true.,IV_high(1),appr_high(1),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
		call ReadFile(CS_knots,relStdDev_knots,n_T1_max,n_Ep_T1,fn_high(0),relErrThr(1),Z,T1a,n_T1,Ep_T1,Ep_T1_min,Ep_T1_max_tmp,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max_tmp,T1_high_min(1),1d300,.true.,IV_high(0),appr_high(0),&
			useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
	end if
	if (n_T1_interm/=0) then
		Ep_T1_min_tmp=2d-12
		Ep_T1_max_tmp=0d0
		if (Ep_T1_min>0d0.or.Ep_T1(1)>0d0.or.len_trim(fn_interm(0))==0) then
			call ReadFile(CS_knots_interm,relStdDev_knots_interm,n_T1_max,n_Ep_T1,fn_interm(1),relErrThr(1),Z,T1_interm,n_T1_interm,Ep_T1,Ep_T1_min,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max,T1_low_max(1),T1_high_min(1),.false.,IV_interm(1),appr_interm(1),&
				useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
		else
			i_Ep_T1_max=1
			if (Ep_T1_max>0d0.and.Ep_T1(n_Ep_T1)>0d0) call ReadFile(CS_knots_interm,relStdDev_knots_interm,n_T1_max,n_Ep_T1,fn_interm(1),relErrThr(1),Z,T1_interm,n_T1_interm,Ep_T1,Ep_T1_min_tmp,Ep_T1_max,Ep_T1_max_thr,i_Ep_T1_min_tmp,i_Ep_T1_max,T1_low_max(1),T1_high_min(1),.false.,&
				IV_interm(1),appr_interm(1),useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
			call ReadFile(CS_knots_interm,relStdDev_knots_interm,n_T1_max,n_Ep_T1,fn_interm(0),relErrThr(1),Z,T1_interm,n_T1_interm,Ep_T1,Ep_T1_min,Ep_T1_max_tmp,Ep_T1_max_thr,i_Ep_T1_min,i_Ep_T1_max_tmp,T1_low_max(1),T1_high_min(1),.false.,IV_interm(0),appr_interm(0),&
				useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
		end if
	end if
	tab=char(9)
	open(10,file=grid_fn)
	do j=i_Ep_T1_min,i_Ep_T1_max
		write(header(j,1),'(''CS[Ep/T1='',F15.13,'']'')') Ep_T1(j)
		write(header(j,2),'(''RelErr[Ep/T1='',F5.3,'']'')') Ep_T1(j)
	end do
	write(10,'(A25)',iostat=ier,advance='NO') 'T1(MeV)'
	j=i_Ep_T1_min
	do while(ier==0.and.j<=i_Ep_T1_max)
		write(10,'(A1,A25,A1,A19)',iostat=ier,advance='NO') tab,header(j,1),tab,header(j,2)
		j=j+1
	end do
	if (ier==0) write(10,*)
	i=0
	do while(ier==0.and.i<n_T1_low)
		i=i+1
		write(10,'(1pE25.17)',iostat=ier,advance='NO') T1a(i)
		j=i_Ep_T1_min
		do while(ier==0.and.j<=i_Ep_T1_max)
			write(10,'(A1,1pE25.17, A1,E19.11)',iostat=ier,advance='NO') tab,CS_knots(i,j),tab,relStdDev_knots(i,j)
			j=j+1
		end do
		if (ier==0) write(10,*)
	end do
	k=0
	do while(ier==0.and.k<n_T1_interm)
		k=k+1
		write(10,'(1pE25.17)',iostat=ier,advance='NO') T1_interm(k)
		j=i_Ep_T1_min
		do while(ier==0.and.j<=i_Ep_T1_max)
			write(10,'(A1,1pE25.17, A1,E19.11)',iostat=ier,advance='NO') tab,CS_knots_interm(k,j),tab,relStdDev_knots_interm(k,j)
			j=j+1
		end do
		if (ier==0) write(10,*)
	end do
	do while(ier==0.and.i<n_T1)
		i=i+1
		write(10,'(1pE25.17)',iostat=ier,advance='NO') T1a(i)
		j=i_Ep_T1_min
		do while(ier==0.and.j<=i_Ep_T1_max)
			write(10,'(A1,1pE25.17, A1,E19.11)',iostat=ier,advance='NO') tab,CS_knots(i,j),tab,relStdDev_knots(i,j)
			j=j+1
		end do
		if (ier==0) write(10,*)
	end do
	close(10)
	if (ier/=0) then
		print '(''An error occurred in BREMS_CS_INTERP while writing to the file "'',A,''".'')', trim(grid_fn)
		print *
		stop
	end if
	if (CS_int==1) return
end if

n_Ep_T1=-1
nCol=-1
ier=1
ch_prev=' '
open(10,file=grid_fn)
read(10,'(A1)',iostat=ier0,advance='NO')ch
do while(ier0==0)
	if (ch==' '.or.ch==tab) then
		ch_prev=ch
		read(10,'(A1)',iostat=ier0,advance='NO')ch
		cycle
	end if
	if (n_Ep_T1==-1) then
		if (ch=='T') then
			read(10,'(A6)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(c)/='1(MeV)') exit
			read(10,'(A1)',iostat=ier0,advance='NO')ch
			if (ier0/=0.or.ch/=' '.and.ch/=tab) exit
			n_Ep_T1=0
			nCol=0
		else
			exit
		end if
	else
		if (ch_prev/=' '.and.ch_prev/=tab) exit
		if (mod(nCol,2)==0) then
			read(10,'(A8)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(ch//c)/='CS[Ep/T1=') exit
			read(10,'(A15)',iostat=ier0,advance='NO')c
		else
			read(10,'(A12)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(ch//c)/='RelErr[Ep/T1=') exit
			read(10,'(A5)',iostat=ier0,advance='NO')c
		end if
		if (ier0>0) exit
		read(c,*,iostat=ier1)ftemp
		if (ier1/=0) exit
		if (mod(nCol,2)==0) then
			if (n_Ep_T1>0.and.ftemp<=Ep_T1_file(n_Ep_T1)) then
				print '(''Error in the first line of file "'',A,''": the sequence of values of the ratio Ep/T1 not increasing.'')', trim(grid_fn)
				print *
				stop
			end if
			if (ftemp<0d0.or.ftemp>=1d0) then
				print '(''Error in the first line of file "'',A,''": incorrect value of the ratio Ep/T1.'')', trim(grid_fn)
				print *
				stop
			end if
			if (n_Ep_T1==n_Ep_T1_max) then
				print '(''Error in the first line of file "'',A,''": the number of values of the ratio Ep/T1 is greater than'',I4,''.'')', trim(grid_fn),n_Ep_T1_max
				print *
				stop
			end if
			n_Ep_T1=n_Ep_T1+1
			Ep_T1_file(n_Ep_T1)=ftemp
			ftemp_prev=ftemp
		else if (dabs(ftemp-ftemp_prev)>0.002d0) then
			print '(''Error in the first line of file "'',A,''": mismatch of values of the ratio Ep/T1 in the headers of columns corresponding to the CS and to its uncertainty.'')', trim(grid_fn)
			print *
			stop
		end if
		nCol=nCol+1
		read(10,'(A1)',iostat=ier0,advance='NO')ch
		if (ier0/=0.or.ch/=']') exit
	end if
	if (ier0/=0) exit
	ch_prev=ch
	read(10,'(A1)',iostat=ier0,advance='NO')ch
end do
if (n_Ep_T1>0.and.ier0==-2.and.ch_prev==']'.and.mod(nCol,2)==0) ier=0
if (ier/=0) then
	print '(''Error in BREMS_CS_INTERP: incorrect format of the first line of file "'',A,''".'')', trim(grid_fn)
	print *
	stop
end if
Ep_T1(1:n_Ep_T1)=Ep_T1_file(1:n_Ep_T1)
		
do i=1,n_Ep_T1
	if (dabs(Ep_T1(i)-Ep_T1_cur)<1d-12) exit
end do
if (i>n_Ep_T1) then
	print '(''Error in BREMS_CS_INTERP: the required data have not been found in file "'',A,''".'')', trim(grid_fn)
	print *
	stop
end if

n=0
n_low=0
n_excl=0
if (i==1) then
	read(10,*,iostat=ier) x1,y1,yerr1
else
	read(10,*,iostat=ier) x1,(ftemp,j=1,2*i-2),y1,yerr1
end if
do while(ier==0)
	if (x1>=T1_low_min-1d-12.and.x1<=T1_high_max+1d-12.and.y1/=0d0.and.(relErrThr(2)<=0d0.or.dabs(yerr1)<=relErrThr(2))) then
		if (x1<=T1_low_max(2)+1d-12.or.x1>=T1_high_min(2)-1d-12) then
			n=n+1
			x(n)=x1
			y(n)=y1
			yerr(n)=yerr1
			if (x1<=T1_low_max(2)+1d-12) n_low=n_low+1
		else
			n_excl=n_excl+1
			x_excl(n_excl)=x1
			y_excl(n_excl)=y1
			yerr_excl(n_excl)=yerr1
		end if
	end if
	if (i==1) then
		read(10,*,iostat=ier) x1,y1,yerr1
	else
		read(10,*,iostat=ier) x1,(ftemp,j=1,2*i-2),y1,yerr1
	end if
end do
close(10)
if (ier>0) then
	print '(''An error occurred in BREMS_CS_INTERP while reading the data from file "'',A,''".'')', trim(grid_fn)
	print *
	stop
end if
if (n<8) then
	print '(A)', 'Error in BREMS_CS_INTERP: the number of grid points is too small (should be at least 8).'
	print *
	stop
end if
if (nKnots_min>n-3) then
	print '(''Error in BREMS_CS_INTERP: the difference of the number of grid points ('',I3,'') and the minimum number of spline knots ('',I3,'') is less than 3.'')', n, nKnots_min
	print *
	stop
end if
call Spline_fit(x,y,yerr,n,lg_x,lg_y,.false.,knots,nKnots_min,nKnots_max,nKnots,n_T1_max-1,spline_wt_thr,s,err,y_appr,n_fitted,SSE_wt,SSE,&
	x_excl,y_excl,n_excl,maxRelDev,x_maxRelDev,maxRelDev_excl,x_maxRelDev_excl,T1,CS_interp,np,x_spline,y_spline,ier)

print '(A)', '******* Summary of CS-interpolation results: *******'
print *, 'n =     ',n
print *, 'nKnots =',nKnots
print '(''maxRelDev =     '',1pE15.7,'' (T1 ='',E15.7,'')'')', maxRelDev,x_maxRelDev
print *, 'n_excl =',n_excl
if (n_excl>0) print '(''maxRelDev_excl ='',1pE15.7,'' (T1 ='',E15.7,'')'')', maxRelDev_excl,x_maxRelDev_excl
print *
print '(''CS_ref_spline = '',1pE18.10)', CS_interp
print '(A)', '****************************************************'

if (ier/=0) then
	print *
	print '(A)', 'Error in BREMS_CS_INTERP: spline fitting failed.'
	print *
	stop
end if

if (np>0) then
	open(10,file=spline_fn,iostat=ier)
	if (ier==0) write(10,'(A25,A1,A25)',iostat=ier) 'T1(MeV)', tab,'CS_spline'
	if (ier==0) then
		do i=1,np
			write(10,'(1pE25.17,A1,E25.17)',iostat=ier) x_spline(i), tab,y_spline(i)
			if (ier/=0) exit
		end do
	end if
	close(10)
	if (ier/=0) print '(''An error occurred in BREMS_CS_INTERP while writing the spline values to file "'',A,''".'')', trim(spline_fn)
end if

if (len_trim(fn)==0) return

do i=1,nWriteAttempts_max ! Up to nWriteAttempts_max write attempts (to deal with multiple instances of BREMS attempting to write simultaneously)
	open(10,file=fn,position='APPEND',iostat=ier)
	if (ier/=0) then
		call WriteErrorMessage(fn,i,nWriteAttempts_max)
		cycle
	end if
	size=ftell(10)
	if (size==0) then
		write(10,'(A10,2(A1,A25),A1,A25,   A1,A15,A1,A5,A1,A6,A1,A15,A1,A5,A1,A15,   6(A1,A16))',iostat=ier) 'Z',tab,'T1(MeV)',tab,'Ep(MeV)',tab,'CS_interp',&
			tab,'relErrThr',tab,'nGrid',tab,'nKnots',tab,'maxRelDev',tab,'nExcl',tab,'maxRelDev_excl',&
			tab,'T1_min(MeV)',tab,'T1_max(MeV)',tab,'T1_low_max(MeV)',tab,'T1_high_min(MeV)',tab,'T1_excl_min(MeV)',tab,'T1_excl_max(MeV)'
		if (ier/=0) then
			close(10)
			call WriteErrorMessage(fn,i,nWriteAttempts_max)
			cycle
		end if
	end if
	T1_low_end=0d0
	T1_high_start=0d0
	if (n_low>0.and.n_low<n) then
		T1_low_end=x(n_low)
		T1_high_start=x(n_low+1)
	end if
	T1_excl_start=0d0
	T1_excl_end=0d0
	if (n_excl>0) then
		T1_excl_start=x_excl(1)
		T1_excl_end=x_excl(n_excl)
	end if
	write(10,'(F10.6,1p,2(A1,E25.17),A1,E25.17,   A1,E15.7,A1,I5,A1,I6,A1,E15.7,A1,I5,A1,E15.7,   6(A1,E16.8))',iostat=ier) Z,tab,T1,tab,Ep,tab,CS_interp,&
		tab,relErrThr(2),tab,n,tab,nKnots,tab,maxRelDev,tab,n_excl,tab,maxRelDev_excl,&
		tab,x(1),tab,x(n),tab,T1_low_end,tab,T1_high_start,tab,T1_excl_start,tab,T1_excl_end
	close(10)
	if (ier==0) exit
	call WriteErrorMessage(fn,i,nWriteAttempts_max)
end do
if (ier/=0) then
	print '(''An error occurred in BREMS_CS_INTERP when attempting to write to the file "'',A,''".'')', trim(fn)
	print *
	stop
end if

return
end

subroutine ReadFile(CS_knots,relStdDev_knots,n_x_max,n_Ep_T1,fn,relErrThr,Z,x,n,Ep_T1,Ep_T1_start,Ep_T1_end,Ep_T1_max_thr,i_Ep_T1_start,i_Ep_T1_end,x_start,x_end,incl,IV,appr,&
	useHeaders,header_CS,colNum_CS,header_relErr,colNum_relErr,header_rel_diff,colNum_rel_diff,is_relErr,checkTabPos,colNum_CS_min,colNum_CS_max,exclude_large_T1_T2,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr)
implicit none
integer nCols_max,nCols,nTabs_max,nTabs
parameter (nCols_max=100,nTabs_max=100)
integer tabPos(nTabs_max)
character*256 fn,header_CS(0:2),header_relErr(0:2),header_rel_diff(0:2),headers(nCols_max)
integer n_x_max,n_Ep_T1,n,fileType,IV,IV_file,appr,appr_file,CS_col,relStdDev_col,rel_diff_col,ier,i,j,i_Ep_T1_start,i_Ep_T1_end,useHeaders(0:2),colNum_CS(0:2),colNum_relErr(0:2),colNum_rel_diff(0:2),colNum_CS_min(0:2),colNum_CS_max,exclude_large_T1_T2,nLines
double precision relErrThr,Z,Z_file,x_start,x_end,CS_knots(n_x_max,n_Ep_T1),relStdDev_knots(n_x_max,n_Ep_T1),T1,Ep,x(n_x_max),Ep_T1(n_Ep_T1),Ep_T1_start,Ep_T1_end,Ep_T1_max_thr,Ep_T1_file,CS,relStdDev,rel_diff,T1_CS_mode_thr,T2_CS_mode_thr,tip_thr
logical incl,exists,is_relErr(0:2),checkTabPos
inquire(FILE=fn,EXIST=exists)
if (.not.exists) then
	print '(''Error in BREMS_CS_INTERP: file "'',A,''" does not exist.'')', trim(fn)
	print *
	stop
end if
if (appr<=0) then
	fileType=2
else if (appr==1) then
	fileType=1
else
	fileType=0
end if
do i=1,n_Ep_T1
	if (Ep_T1(i)>Ep_T1_start-1d-12) exit
end do
if (i>n_Ep_T1) then
	print '(A)', 'Error in BREMS_CS_INTERP: the specified value of parameter "CS_int_Ep_T1_min" is greater than all elements of the list of values of the ratio Ep/T1.'
	print *
	stop
end if
Ep_T1_start=Ep_T1(i)
i_Ep_T1_start=i
do i=n_Ep_T1,1,-1
	if (Ep_T1(i)<Ep_T1_end+1d-12) exit
end do
Ep_T1_end=Ep_T1(i)
i_Ep_T1_end=i
relStdDev=0d0
rel_diff=0d0
if (fileType==0) then
	Ep=0d0
	appr_file=2
end if
open(10,file=fn)
if (useHeaders(fileType)>0) then
	nLines=useHeaders(fileType)-1
else
	nLines=-useHeaders(fileType)
end if
do i=1,nLines
	read(10,*,iostat=ier)
	if (ier/=0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''" (the specified number of initial lines that have to be skipped is probably greater than the total number of lines in the file).'')', trim(fn)
		print *
		stop
	end if
end do
nTabs=0
if (useHeaders(fileType)>0) then
	nLines=nLines+1
	if (checkTabPos) call TabPositions(fn,10,nLines,nTabs_max,nTabs,tabPos,ier,.true.)
	call ReadHeader(10,nCols_max,nCols,headers,ier)
	if (ier==1.and.nCols>nCols_max) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": the number of columns is greater than '',I3,''.'')', trim(fn),nCols_max
		print *
		stop
	else if (ier>=0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''".'')', trim(fn)
		print *
		stop
	end if
	CS_col=0
	relStdDev_col=0
	rel_diff_col=0
	do i=1,nCols
		if (trim(headers(i))==trim(header_CS(fileType))) then
			if (CS_col>0) then
				print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn),trim(header_CS(fileType))
				print *
				stop
			else if (i<colNum_CS_min(fileType)) then
				print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": sequence number of column "'',A,''" in files of type '',I1,'' cannot be less than '',I3,''.'')', trim(fn),trim(header_CS(fileType)),fileType,colNum_CS_min(fileType)
				print *
				stop
			end if
			CS_col=i
		end if
		if (colNum_relErr(fileType)/=0) then
			if (trim(headers(i))==trim(header_relErr(fileType))) then
				if (relStdDev_col>0) then
					print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn),trim(header_relErr(fileType))
					print *
					stop
				end if
				relStdDev_col=i
			end if
		end if
		if (colNum_rel_diff(fileType)/=0) then
			if (trim(headers(i))==trim(header_rel_diff(fileType))) then
				if (relStdDev_col>0) then
					print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": multiple occurrences of column header "'',A,''" have been found.'')', trim(fn),trim(header_rel_diff(fileType))
					print *
					stop
				end if
				rel_diff_col=i
			end if
		end if
	end do
	if (CS_col==0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn),trim(header_CS(fileType))
		print *
		stop
	else if (colNum_relErr(fileType)/=0.and.relStdDev_col==0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn),trim(header_relErr(fileType))
		print *
		stop
	else if (colNum_rel_diff(fileType)/=0.and.rel_diff_col==0) then
		print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''": column header "'',A,''" has not been found.'')', trim(fn),trim(header_rel_diff(fileType))
		print *
		stop
	end if
	ier=0
else
	CS_col=colNum_CS(fileType)
	relStdDev_col=colNum_relErr(fileType)
	rel_diff_col=colNum_rel_diff(fileType)
end if
if (ier==0) then
	nLines=nLines+1
	if (checkTabPos) call TabPositions(fn,10,nLines,nTabs_max,nTabs,tabPos,ier,.true.)
	call ReadLine(10,fileType,CS_col,relStdDev_col,rel_diff_col,Z_file,T1,Ep,IV_file,appr_file,CS,relStdDev,rel_diff,colNum_CS_max,ier)
end if
do while(ier==0)
	Ep_T1_file=Ep/T1
	if (.not.is_relErr(fileType)) relStdDev=relStdDev/CS
	if (dabs(Z_file-Z)<1d-12.and.(Ep_T1_file>=Ep_T1_start-1d-12.and.Ep_T1_file<=Ep_T1_end+1d-12.or.Ep_T1_end==1d0.and.Ep_T1_file>=Ep_T1_max_thr-1d-12).and.(fileType==1.or.IV_file==IV.and.appr_file==appr).and.&
		(relErrThr<=0d0.or.dabs(relStdDev)<=relErrThr).and.(incl.and.T1>=x_start-1d-12.and.T1<=x_end+1d-12.or.(.not.incl).and.T1>x_start+1d-12.and.T1<x_end-1d-12).and.&
		(fileType/=1.or.exclude_large_T1_T2==0.or.exclude_large_T1_T2==1.and.rel_diff/=0d0.or.T1<=T1_CS_mode_thr+1d-13.or.(T1-Ep)<=T2_CS_mode_thr+1d-13.or.1d0-Ep_T1_file<=tip_thr*(1d0+1d-14))) then
		do j=i_Ep_T1_start,i_Ep_T1_end
			if (dabs(Ep_T1_file-Ep_T1(j))<1d-12.or.Ep_T1(j)==1d0.and.Ep_T1_file>=Ep_T1_max_thr-1d-12) exit
		end do
		if (j<=i_Ep_T1_end) then
			do i=1,n
				if (dabs(T1-x(i))<1d-12) exit
			end do
			if (i<=n) then
				CS_knots(i,j)=CS
				relStdDev_knots(i,j)=relStdDev
			end if
		end if
	end if
	nLines=nLines+1
	if (checkTabPos) call TabPositions(fn,10,nLines,nTabs_max,nTabs,tabPos,ier,.true.)
	call ReadLine(10,fileType,CS_col,relStdDev_col,rel_diff_col,Z_file,T1,Ep,IV_file,appr_file,CS,relStdDev,rel_diff,colNum_CS_max,ier)
end do
close(10)
if (ier>0) then
	print '(''An error occurred in BREMS_CS_INTERP while reading the file "'',A,''".'')', trim(fn)
	print *
	stop
end if
return
end

subroutine ReadLine(num,fileType,CS_col,relStdDev_col,rel_diff_col,Z_file,T1,Ep,IV_file,appr_file,CS,relStdDev,rel_diff,colNum_CS_max,ier)
implicit none
integer num,fileType,CS_col,relStdDev_col,rel_diff_col,IV_file,appr_file,i,colNum_CS_max,ier,max_col
double precision Z_file,T1,Ep,CS,relStdDev,rel_diff,tmp(colNum_CS_max)
max_col=max0(CS_col,relStdDev_col,rel_diff_col)
if (fileType==2) then
	read(num,*,iostat=ier) Z_file,T1,Ep,tmp(4),IV_file,(tmp(i),i=6,8),appr_file,(tmp(i),i=10,max_col)
else if (fileType==1) then
	read(num,*,iostat=ier) Z_file,T1,Ep,(tmp(i),i=4,max_col)
else
	read(num,*,iostat=ier) Z_file,T1,(tmp(i),i=3,4),IV_file,(tmp(i),i=6,max_col)
end if
CS=tmp(CS_col)
if (relStdDev_col>0) relStdDev=tmp(relStdDev_col)
if (rel_diff_col>0) rel_diff=tmp(rel_diff_col)
return
end
	
subroutine quickSort(array_size,numbers,permut)
implicit none
integer array_size,permut(array_size),i
double precision numbers(array_size)
do i=1,array_size
	permut(i)=i
end do
call q_sort(numbers, 1, array_size, permut)
return
end

recursive subroutine q_sort(numbers,left0,right0,permut)
implicit none
double precision numbers(*),pivot_num
integer left0,right0,permut(*),pivot,l_hold,r_hold,pivot_p,left,right
left=left0
right=right0
l_hold=left
r_hold=right
pivot_num=numbers(left)
pivot_p=permut(left)
do while (left<right)
	do while (numbers(right)>=pivot_num.and.left<right)
		right=right-1
	end do
	if (left/=right) then
		numbers(left)=numbers(right)
		permut(left)=permut(right)
		left=left+1
	end if
	do while (numbers(left)<=pivot_num.and.left<right)
		left=left+1
	end do
	if (left/=right) then
		numbers(right)=numbers(left)
		permut(right)=permut(left)
		right=right-1
	end if
end do
numbers(left)=pivot_num
permut(left)=pivot_p
pivot=left
left=l_hold
right=r_hold
if (left<pivot) call q_sort(numbers,left,pivot-1,permut)
if (right>pivot) call q_sort(numbers,pivot+1,right,permut)
return
end
