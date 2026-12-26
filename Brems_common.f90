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
subroutine ReadParameter(buffer,source_name,nParms,parmNames,parmTypes,nAliases,aliases,alias_parmNum,num,d,i,c,is_comment)
implicit none
integer nParms,parmTypes(nParms),nAliases,alias_parmNum(4,nAliases),num,i,j,l,m,n
logical is_comment
character(30) parmNames(nParms),aliases(5,nAliases)
double precision d
character(256) buffer,source_name,c,string,name,val
character(1) tab
i=-1000000000
d=-1d200
c='@@@@@@@@@'
tab=char(9)
l=len_trim(buffer)
if (l==0) then
	is_comment=.true.
	return
end if
do n=1,l
	if (buffer(n:n)/=' '.and.buffer(n:n)/=tab) exit
end do
if (n>l) then
	is_comment=.true.
	return
end if
if (buffer(n:n)=='!'.or.buffer(n:n)=='/') then
	is_comment=.true.
	return
end if
is_comment=.false.
string=buffer(n:l)
l=l-(n-1)
do n=1,l
	if (string(n:n)=='=') exit
end do
if (n>l) then
	write(6, '(''Error'',A,'': parameter string "'',A,''" does not contain the equality sign ''''=''''.'')') trim(source_name),trim(string)
	print *
	stop
else if (n==1) then
	write(6, '(''Error'',A,'': there is no parameter name before the character ''''='''' in the string "'',A,''".'')') trim(source_name),trim(string)
	print *
	stop
end if
name=string(1:n-1)
do m=1,nParms
	if (trim(name)==trim(parmNames(m))) exit
end do
if (m<=nParms) then
	num=m
else
	do m=1,nAliases
		if (trim(name)==trim(aliases(1,m))) exit
	end do
	if (m<=nAliases) then
		num=-m
		m=alias_parmNum(1,m)
	else
		write(6, '(''Error'',A,'': unknown parameter "'',A,''".'')') trim(source_name),trim(name)
		print *
		stop
	end if
end if
if (parmTypes(m)/=0) then
	do j=n+1,l
		if (string(j:j)/=' '.and.string(j:j)/=tab) exit
	end do
	if (j>l) then
		write(6, '(''Error'',A,'': there is no parameter value after the character ''''='''' in the string "'',A,''".'')') trim(source_name),trim(string)
		print *
		stop
	end if
else
	j=n+1
end if
val=string(j:l)
if (parmTypes(m)==2) then
	read(val,*) d
else if (parmTypes(m)==1) then
	read(val,*) i
else
	c=string(j:l)
end if
return
end

subroutine CheckParmNames(nParms,parmNames,parmTypes,nAliases,aliases,parm_aliasNum,alias_parmNum)
implicit none
integer nParms,parmTypes(nParms),nAliases,i,j,k,m,parm_aliasNum(nParms),alias_parmNum(4,nAliases),nPrms
character(30) parmNames(nParms),aliases(5,nAliases)
parm_aliasNum=0
alias_parmNum=0
do i=2,nParms
	do j=1,i-1
		if (parmNames(i)==parmNames(j)) then
			print '(''Error: two parameters with identical name "'',A,''" have been found.'')', trim(parmNames(i))
			print *
			stop
		end if
	end do
end do
do j=1,nAliases
	if (trim(aliases(1,j))=='') then
		print '(A)', 'Error: one of the parameter name aliases is an empty string.'
		print *
		stop
	end if
	do i=1,nParms
		if (parmNames(i)==aliases(1,j)) then
			print '(''Error: alias "'',A,''" coincides with a parameter name.'')', trim(aliases(1,j))
			print *
			stop
		end if
	end do
	do i=1,j-1
		if (aliases(1,i)==aliases(1,j)) then
			print '(''Error: two identical aliases "'',A,''" have been found.'')', trim(aliases(1,j))
			print *
			stop
		end if
	end do
	do i=2,5
		if (trim(aliases(i,j))=='') exit
	end do
	if (i==2) then
		print '(''Error: there are no parameters associated with alias "'',A,''" (the first specified parameter name is an empty string).'')', trim(aliases(1,j))
		print *
		stop
	end if
	nPrms=i-2
	do i=2,nPrms+1
		do k=1,nParms
			if (aliases(i,j)==parmNames(k)) exit
		end do
		if (k>nParms) then
			print '(''Error: unknown parameter "'',A,''" associated with alias "'',A,''".'')', trim(aliases(i,j)),trim(aliases(1,j))
			print *
			stop
		end if
		if (i>2) then
			if (parmTypes(k)/=parmTypes(alias_parmNum(i-2,j))) then
				print '(''Error: parameters associated with alias "'',A,''" are of different types.'')', trim(aliases(1,j))
				print *
				stop
			end if
			do m=1,i-2
				if (k==alias_parmNum(m,j)) then
					print '(''Error: parameter "'',A,''" is listed at least twice in the list of parameters associated with alias "'',A,''".'')', trim(parmNames(k)),trim(aliases(1,j))
					print *
					stop
				end if
			end do
		end if
		parm_aliasNum(k)=j
		alias_parmNum(i-1,j)=k
	end do
end do
return
end

function FileNameRoot(Z,T1,Ep)
implicit none
character*256 FileNameRoot
integer Z
double precision T1,Ep
if (Z<10) then
	write(FileNameRoot,'(I1,''_'',1pE7.1,''_'',E9.3)') Z,T1*1.000000001d0,Ep*1.000000001d0
else if (Z<100) then
	write(FileNameRoot,'(I2,''_'',1pE7.1,''_'',E9.3)') Z,T1*1.000000001d0,Ep*1.000000001d0
else
	write(FileNameRoot,'(I3,''_'',1pE7.1,''_'',E9.3)') Z,T1*1.000000001d0,Ep*1.000000001d0
end if
return
end

function FileNameRoot_a(T1,Ep,r)
implicit none
character*256 FileNameRoot_a
double precision T1,Ep,r
write(FileNameRoot_a,'(1pE7.1,''_'',E9.3,''_'',E7.1)') T1*1.000000001d0,Ep*1.000000001d0,r
return
end

subroutine S_l(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,&
			   iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,nIntegrals1,nIntegrals2,nIntegrals,ier,errorMsg)
! Determines the limits of l for each pair of values of k1 and k2, the overall limits of l, and the total number of
! S integrals. When isAbs_K(n) is .true., kmin[n] must be equal to -Kmax(n), otherwise it must be equal to Kmin(n).
implicit none
integer sz,Kmin(2),Kmax(2),Kmax_0(2),kmin1,kmin1_0,kmin2,kmin2_0
integer lmin,lmax,lmin_1,lmax_1,lmin_2,lmax_2,ier
logical k2_used(-sz:sz)
integer nIntegrals1,nIntegrals2,nIntegrals
integer iS1_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS1_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),pos1(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer iS2_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS2_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),pos2(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer mod_lmin,mod_lmax,k1,k2,mod_ksum
logical isAbs_K(2),errorMsg
ier=0
iS1_lmin=0
iS1_lmax=-2
iS2_lmin=0
iS2_lmax=-2
pos1=0
pos2=0
mod_lmin=mod(lmin,2)
mod_lmax=mod(lmax,2)
lmin_1=lmax
lmax_1=lmin-2
lmin_2=lmax
lmax_2=lmin-2
nIntegrals1=0
nIntegrals2=0
do k1=kmin1,Kmax(1)
	if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
	do k2=kmin2,Kmax(2)
		if (.not.k2_used(k2)) cycle
		mod_ksum=mod(k1+k2,2)
		if (mod_ksum<0) mod_ksum=1
		if (k1>0.and.k2>0) then
			iS1_lmin(k1,k2)=iabs(k2-k1-1)
			iS1_lmax(k1,k2)=k2+k1-1
			iS2_lmin(k1,k2)=iabs(k2-k1+1)
			iS2_lmax(k1,k2)=k2+k1-1
		else if (k1>0.and.k2<0) then
			iS1_lmin(k1,k2)=iabs(k1+k2)
			iS1_lmax(k1,k2)=k1-k2
			iS2_lmin(k1,k2)=iabs(k1+k2)
			iS2_lmax(k1,k2)=k1-k2-2
		else if (k1<0.and.k2>0) then
			iS1_lmin(k1,k2)=iabs(k1+k2)
			iS1_lmax(k1,k2)=k2-k1-2
			iS2_lmin(k1,k2)=iabs(k1+k2)
			iS2_lmax(k1,k2)=k2-k1
		else
			iS1_lmin(k1,k2)=iabs(k1-k2+1)
			iS1_lmax(k1,k2)=-k2-k1-1
			iS2_lmin(k1,k2)=iabs(k1-k2-1)
			iS2_lmax(k1,k2)=-k2-k1-1
		end if

		if (iS1_lmin(k1,k2)<lmin) then
			iS1_lmin(k1,k2)=lmin
			if (k1*k2>0.and.mod_lmin==mod_ksum.or.k1*k2<0.and.mod_lmin/=mod_ksum) iS1_lmin(k1,k2)=iS1_lmin(k1,k2)+1
		end if
		if (iS1_lmax(k1,k2)>lmax) then
			iS1_lmax(k1,k2)=lmax
			if (k1*k2>0.and.mod_lmax==mod_ksum.or.k1*k2<0.and.mod_lmax/=mod_ksum) iS1_lmax(k1,k2)=iS1_lmax(k1,k2)-1
		end if

		if (iS2_lmin(k1,k2)<lmin) then
			iS2_lmin(k1,k2)=lmin
			if (k1*k2>0.and.mod_lmin==mod_ksum.or.k1*k2<0.and.mod_lmin/=mod_ksum) iS2_lmin(k1,k2)=iS2_lmin(k1,k2)+1
		end if
		if (iS2_lmax(k1,k2)>lmax) then
			iS2_lmax(k1,k2)=lmax
			if (k1*k2>0.and.mod_lmax==mod_ksum.or.k1*k2<0.and.mod_lmax/=mod_ksum) iS2_lmax(k1,k2)=iS2_lmax(k1,k2)-1
		end if

		if (iS1_lmin(k1,k2)<=iS1_lmax(k1,k2)) then
			pos1(k1,k2)=nIntegrals1+1
			nIntegrals1=nIntegrals1+(iS1_lmax(k1,k2)-iS1_lmin(k1,k2))/2+1
			if (iS1_lmin(k1,k2)<lmin_1) lmin_1=iS1_lmin(k1,k2)
			if (iS1_lmax(k1,k2)>lmax_1) lmax_1=iS1_lmax(k1,k2)
		else
			iS1_lmax(k1,k2)=iS1_lmin(k1,k2)-2
		end if

		if (iS2_lmin(k1,k2)<=iS2_lmax(k1,k2)) then
			pos2(k1,k2)=nIntegrals2+1
			nIntegrals2=nIntegrals2+(iS2_lmax(k1,k2)-iS2_lmin(k1,k2))/2+1
			if (iS2_lmin(k1,k2)<lmin_2) lmin_2=iS2_lmin(k1,k2)
			if (iS2_lmax(k1,k2)>lmax_2) lmax_2=iS2_lmax(k1,k2)
		else
			iS2_lmax(k1,k2)=iS2_lmin(k1,k2)-2
		end if
	end do
end do
nIntegrals=nIntegrals1+nIntegrals2
if (nIntegrals1==0.or.nIntegrals2==0) then
	if (errorMsg) then
		print '(A)', 'Error: lmin and lmax are not compatible with Kmin and Kmax.'
		print *
	end if
	ier=1
end if
return
end

function nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,k2_used,&
					iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
! Determines the number of S integrals that are not calculated by interpolation.
! When isAbs_K(n) is .true., kmin[n] must be equal to -Kmax(n), otherwise it must be equal to Kmin(n).
implicit none
integer nNonInterp,nS12(2),sz,Kmin(2),Kmax(2),Kmax_0(2),kmin1,kmin1_0,kmin2,kmin2_0
logical k2_used(-sz:sz)
integer iS1_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS1_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer iS2_lmin(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),iS2_lmax(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer l_interp1,l_step_incr,l_step_max,l_k2_thr,laa(sz+1),ibp,nbp,k1,k2
integer S12_lmin(2),S12_lmax(2),m,pos
integer(2) nla1(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2)),nla2(kmin1_0:Kmax_0(1),kmin2_0:Kmax_0(2))
integer(2), allocatable :: la1(:),la2(:)
logical isAbs_K(2),la12,is_bp(0:sz)
nNonInterp=0
nS12=0
la12=allocated(la1).and.allocated(la2)
nla1=0
nla2=0
do k1=kmin1,Kmax(1)
	if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
	do k2=kmin2,Kmax(2)
		if (.not.k2_used(k2)) cycle
		S12_lmin(1)=iS1_lmin(k1,k2)
		S12_lmin(2)=iS2_lmin(k1,k2)
		S12_lmax(1)=iS1_lmax(k1,k2)
		S12_lmax(2)=iS2_lmax(k1,k2)
		do m=1,2
			call DefineBreakpoints(sz,S12_lmin(m),S12_lmax(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp,laa,is_bp)
			pos=nS12(m)+1
			nS12(m)=nS12(m)+nbp
			if (.not.la12) cycle
			if (m==1) then
				do ibp=1,nbp
					la1(pos)=laa(ibp)
					pos=pos+1
				end do
				nla1(k1,k2)=nbp
			else
				do ibp=1,nbp
					la2(pos)=laa(ibp)
					pos=pos+1
				end do
				nla2(k1,k2)=nbp
			end if
		end do
	end do
end do
nNonInterp=nS12(1)+nS12(2)
return
end

subroutine SoftPhotonFactors(factor0,lmin,lmax,p,E,E1)
implicit none
double precision factor0(0:*),p,E,E1,HG,pi,ln_factor0,ln_factor1,x,x1,dlogam
integer l,lmin,lmax
complex*16 CHypergeom
integer nSetsMax
parameter (nSetsMax=10)

double precision tol_term,tol_term_bak
integer order_init,order_max,order_init_bak,order_max_bak
common /HGcontrol1/ tol_term,order_init,order_max

double precision transform_thr,transform_thr_bak
logical ln,storeCoefs,ln_bak,storeCoefs_bak
integer nSets,nSets_bak
common /HGcontrol2/ transform_thr,ln,storeCoefs,nSets

logical init_DP(nSetsMax),init2_DP(nSetsMax),init_QP(nSetsMax),init2_QP(nSetsMax),init_MP(nSetsMax),init2_MP(nSetsMax)
logical init_DP_bak,init2_DP_bak,init_QP_bak,init2_QP_bak,init_MP_bak,init2_MP_bak
common /HGcontrol3/ init_DP,init2_DP,init_QP,init2_QP,init_MP,init2_MP

integer n_words1,startPrec,nTries_max_HG,err_test_int_HG,ier
integer n_words1_bak,startPrec_bak,nTries_max_HG_bak,err_test_int_HG_bak
double precision tol_change_HG,relChangeHG_max,tol_change_HG_bak,relChangeHG_max_bak
integer*8 counter_HG,counter_HG_bak
common /HGcontrol4/ n_words1,startPrec,tol_change_HG,relChangeHG_max,nTries_max_HG,err_test_int_HG,counter_HG

tol_term_bak=tol_term
order_init_bak=order_init
order_max_bak=order_max

transform_thr_bak=transform_thr
ln_bak=ln
storeCoefs_bak=storeCoefs
nSets_bak=nSets

init_DP_bak=init_DP(1)
init2_DP_bak=init2_DP(1)
init_QP_bak=init_QP(1)
init2_QP_bak=init2_QP(1)
init_MP_bak=init_MP(1)
init2_MP_bak=init2_MP(1)

n_words1_bak=n_words1
startPrec_bak=startPrec
nTries_max_HG_bak=nTries_max_HG
err_test_int_HG_bak=err_test_int_HG
counter_HG_bak=counter_HG
tol_change_HG_bak=tol_change_HG
relChangeHG_max_bak=relChangeHG_max

tol_term=1d-40
order_init=1000
order_max=1000000

transform_thr=0.7d0
ln=.true.
storeCoefs=.false.
nSets=1

n_words1=4
startPrec=3
tol_change_HG=0d0
nTries_max_HG=4
err_test_int_HG=1

pi=3.1415926535897932384626433832795d0
ln_factor0=0.5d0*dlog(pi)-dlog(4d0*E)-0.5d0*dlog((E+1d0)*E1)
ln_factor1=dlog(2d0*E/p)
x1=1d0/E**2
x=1d0-x1
do l=lmin,lmax
	init_DP(1)=.true.
	init2_DP(1)=.true.
	init_QP(1)=.true.
	init2_QP(1)=.true.
	init_MP(1)=.true.
	init2_MP(1)=.true.
	relChangeHG_max=0d0
	counter_HG=0
	HG=dreal(CHypergeom(dcmplx(0.5d0*l+1d0,0d0),dcmplx(0.5d0*l+0.5d0,0d0),l+1.5d0,x,x1,1,ier))
	factor0(l)=dexp(ln_factor0-(l+1)*ln_factor1+dlogam(l+1d0)-dlogam(l+1.5d0)+HG)
end do

tol_term=tol_term_bak
order_init=order_init_bak
order_max=order_max_bak

transform_thr=transform_thr_bak
ln=ln_bak
storeCoefs=storeCoefs_bak
nSets=nSets_bak

init_DP(1)=init_DP_bak
init2_DP(1)=init2_DP_bak
init_QP(1)=init_QP_bak
init2_QP(1)=init2_QP_bak
init_MP(1)=init_MP_bak
init2_MP(1)=init2_MP_bak

n_words1=n_words1_bak
startPrec=startPrec_bak
tol_change_HG=tol_change_HG_bak
nTries_max_HG=nTries_max_HG_bak
err_test_int_HG=err_test_int_HG_bak
counter_HG=counter_HG_bak
relChangeHG_max=relChangeHG_max_bak

return
end

function CHypergeom(a,b,c,x,x1,n,ier)
!
! Calculation of the hypergeometric series when coefficients a and b are complex, whereas c and x are real.
! n is the sequence number of the set of coefficients a, b, and c to be used.
!
! The control parameters are passed via a common block.
!
! "startPrec" indicates the starting precision: 1 - double, 2 - quadruple, 3 - multiple.
!
! "init_..." are used only when the coefficients of the hypergeometric series are stored (storeCoefs=.true.).
! When init=.true., the entire set of mentioned coefficients will be recalculated (otherwise, they
! will be recalculated only after a change of a, b, or c). When storeCoefs=.false., the coefficients
! of the hypergeometric series are always recalculated.
!
! If x>transform_thr, then in the case of DP or QP the HG series will be replaced by a linear combination
! of two HG series with argument equal to x1=1-x and with factors expressed in terms of seven gamma functions.
! Before applying this transformation, the program makes sure that the arguments of the gamma functions
! are not zero or negative integers. Otherwise, the mentioned transformation is not applied.
!
! "init2_..." are used only in the case of the mentioned transformation of the HG series (x>transform_thr), in
! order to initialize the arguments of the gamma functions, which are saved between calls to CHypergeom (if
! some of the arguments have not changed, then the corresponding gamma functions will not be recalculated).
!
use mpmodule
implicit none
complex*16 CHypergeom,CHypergeom0,a,b,HG_prev
double precision c,x,x1,tol_change_HG,relChangeHG_max,relChangeHG
integer n,n_words1,startPrec,nTries_max_HG,nTries_max_HG_cur,prec,nTries,n_words,n_words0,ier
integer nSetsMax,err_test_int_HG
integer*8 counter_HG
parameter (nSetsMax=10)
integer, save :: n_words_MP_last(nSetsMax)
logical init_DP(nSetsMax),init2_DP(nSetsMax),init_QP(nSetsMax),init2_QP(nSetsMax),init_MP(nSetsMax),init2_MP(nSetsMax)
character*18 callNum_str
common /HGcontrol3/ init_DP,init2_DP,init_QP,init2_QP,init_MP,init2_MP
common /HGcontrol4/ n_words1,startPrec,tol_change_HG,relChangeHG_max,nTries_max_HG,err_test_int_HG,counter_HG
if (err_test_int_HG==0) then
	CHypergeom=DCMPLX(0d0,0d0)
	ier=1
	return
end if
ier=0
call mpgetprecwords(n_words0)
prec=startPrec
if (prec<=1) then ! double precision
	prec=1
	n_words=1
else if (prec==2) then ! quadruple precision
	n_words=3
else ! multiple precision (prec = 3) with arbitrary initial precision level (n_words1 > 3)
	n_words=n_words1
end if
if (prec>3) prec=3
nTries_max_HG_cur=max0(nTries_max_HG-1,1)
if (tol_change_HG>0d0.and.err_test_int_HG/=0) then
	if (counter_HG/err_test_int_HG*err_test_int_HG==counter_HG) nTries_max_HG_cur=nTries_max_HG
end if
counter_HG=counter_HG+1
nTries=0
HG_prev=-1d0
CHypergeom=-2d0
do while(nTries<nTries_max_HG_cur.and.cdabs(CHypergeom-HG_prev)>tol_change_HG*cdabs(HG_prev))
	if (nTries>0) then
		if (prec<3) prec=prec+1
		n_words=n_words+2
	end if
	HG_prev=CHypergeom
	if (prec==3) then
		call mpsetprecwords(n_words)
		if ((.not.init_MP(n)).and.n_words/=n_words_MP_last(n)) init_MP(n)=.true.
	end if
	CHypergeom=CHypergeom0(a,b,c,x,x1,n,prec,ier)
	if (ier/=0) then
		CHypergeom=DCMPLX(0d0,0d0)
		exit
	end if
	if (prec==3) n_words_MP_last(n)=n_words
	nTries=nTries+1
end do
if (ier==0.and.nTries>1) then
	relChangeHG=cdabs(CHypergeom/HG_prev-1d0)
	if (relChangeHG<=tol_change_HG.or.nTries==nTries_max_HG) then
		! This corresponds to all cases where it is possible to determine if precision level No. nTries_max_HG-1
		! is sufficient or not. In other cases, it is known only that precision level No. nTries_max_HG-2 is not sufficient.
		if (relChangeHG>relChangeHG_max) relChangeHG_max=relChangeHG
	end if
	if (relChangeHG>tol_change_HG.and.nTries==nTries_max_HG) then ! precision level No. nTries_max_HG-1 is not sufficient (nTries = nTries_max_HG)
		call SaveCurTime()
		write (callNum_str,'(I18)') counter_HG
		if (err_test_int_HG>0) then
			print *
			print '(''Error in BORN_SM_APPR: the accumulated rounding error of the hypergeometric series is too large (evaluation of HG series No. '',A,'').'')', callNum_str(index(trim(callNum_str),' ',.true.)+1:len_trim(callNum_str))
			CHypergeom=DCMPLX(0d0,0d0)
		else
			print '(''Warning: the accumulated rounding error of the hypergeometric series is too large (evaluation of HG series No. '',A,'').'')', callNum_str(index(trim(callNum_str),' ',.true.)+1:len_trim(callNum_str))
		end if
		call AdjustStartTime()
	end if
end if
if (prec==3) call mpsetprecwords(n_words0)
if (DREAL(CHypergeom)==0d0.and.DIMAG(CHypergeom)==0d0) then
	err_test_int_HG=0
	ier=1
end if
return
end

function CHypergeom0(a,b,c,x,x1,n,prec,ier)
implicit none
complex*16 CHypergeom0,a,b,CHypergeom2_DP,CHypergeom2_QP,CHypergeom2_MP
double precision c,x,x1
integer n,prec,ier
integer nSetsMax
parameter (nSetsMax=10)
logical init_DP(nSetsMax),init2_DP(nSetsMax),init_QP(nSetsMax),init2_QP(nSetsMax),init_MP(nSetsMax),init2_MP(nSetsMax)
common /HGcontrol3/ init_DP,init2_DP,init_QP,init2_QP,init_MP,init2_MP
if (prec<=1) then
	CHypergeom0=CHypergeom2_DP(a,b,c,x,x1,n,init_DP(n),init2_DP(n),ier)
else if (prec==2) then
	CHypergeom0=CHypergeom2_QP(a,b,c,x,x1,n,init_QP(n),init2_QP(n),ier)
else
	CHypergeom0=CHypergeom2_MP(a,b,c,x,x1,n,init_MP(n),init2_MP(n),ier)
end if
return
end

function CHypergeom2_DP(a,b,c_,x,x1,n,init,init2,ier)
implicit none
complex*16 CHypergeom2_DP,CHypergeom_DP,CLOGAM,a,b,c,HG
double precision c_,x,x1,tol,transform_thr,g_arg_real
integer nSetsMax,ier
parameter (nSetsMax=10)
integer n,order_init,order_max,nSets,i
integer, save :: order_cur,startPos(3,nSetsMax),endPos(3,nSetsMax)
logical, save :: applyTransform(nSetsMax)
logical ln,storeCoefs,init,init2,changed
complex*16, save :: g_arg(6,nSetsMax),gamma_arg(6,nSetsMax),lngamma_val(7,nSetsMax)
common /HGcontrol1/ tol,order_init,order_max
common /HGcontrol2/ transform_thr,ln,storeCoefs,nSets
ier=0
c=dcmplx(c_,0d0)
changed=.true.
if (storeCoefs) then
	if (init) then
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
		startPos(1:3,n)=0
		endPos(1:3,n)=-3*order_init*nSets
		init=.false.
	else
		changed=.false.
		if (a/=g_arg(1,n)) then
			g_arg(1,n)=a
			changed=.true.
		end if
		if (b/=g_arg(2,n)) then
			g_arg(2,n)=b
			changed=.true.
		end if
		if (c/=g_arg(3,n)) then
			g_arg(3,n)=c
			changed=.true.
		end if
		if (changed) endPos(1:3,n)=-1
	end if
else
	startPos(1:3,n)=-1
end if
if (x<=transform_thr) then
	CHypergeom2_DP=CHypergeom_DP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	return
end if
if (changed.or.init2) then
	if (.not.storeCoefs) then ! otherwise, the variables g_arg(1:3,n) are already defined
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
	end if
	g_arg(4,n)=c-a
	g_arg(5,n)=c-b
	g_arg(6,n)=c-a-b
	do i=1,6
		if (dimag(g_arg(i,n))/=0d0) cycle
		g_arg_real=dreal(g_arg(i,n))
		if (g_arg_real==0d0) exit
		if (i<6.and.g_arg_real>0d0) cycle
		if (dabs(dmod(g_arg_real,1d0)/g_arg_real)<1d-15) exit
	end do
	if (i<=6) then ! at least one of the arguments of the gamma functions is a non-positive integer
		applyTransform(n)=.false.
		CHypergeom2_DP=CHypergeom_DP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
		return
	end if
	do i=1,6
		if (g_arg(i,n)/=gamma_arg(i,n).or.init2) then
			lngamma_val(i,n)=CLOGAM(g_arg(i,n))
			if (i==6) lngamma_val(7,n)=CLOGAM(-g_arg(6,n))
			gamma_arg(i,n)=g_arg(i,n)
		end if
	end do
	applyTransform(n)=.true.
	init2=.false.
else if (.not.applyTransform(n)) then
	CHypergeom2_DP=CHypergeom_DP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	return
end if
HG=CHypergeom_DP(a,b,-g_arg(6,n)+1d0,x1,.true.,3*(n-1)+2,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_DP=0d0
	return
end if
CHypergeom2_DP=cdexp(lngamma_val(3,n)+lngamma_val(6,n)-lngamma_val(4,n)-lngamma_val(5,n)+HG)
HG=CHypergeom_DP(g_arg(4,n),g_arg(5,n),g_arg(6,n)+1d0,x1,.true.,3*(n-1)+3,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_DP=0d0
	return
end if
HG=cdexp(g_arg(6,n)*dlog(x1)+lngamma_val(3,n)+lngamma_val(7,n)-lngamma_val(1,n)-lngamma_val(2,n)+HG)
CHypergeom2_DP=CHypergeom2_DP+HG
if (cdabs(CHypergeom2_DP)<1d-8*cdabs(HG)) then ! do not apply the transform because of large cancellation errors
	CHypergeom2_DP=CHypergeom_DP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
else if (ln) then
	CHypergeom2_DP=cdlog(CHypergeom2_DP)
end if
return
end

function CHypergeom_DP(a,b,c,x,ln,setNum,order_cur,startPos,endPos,ier)
implicit none
complex*16 CHypergeom_DP,a,b,c,term
double precision x,tol
integer order_init,order_cur,order_max,setNum,startPos(*),endPos(*),pos,j,ier
logical ln
double precision term_abs,term_abs_prev
integer, save :: nSets1
complex*16, allocatable, save :: coefs(:)
common /HGcontrol1/ tol,order_init,order_max
ier=0
if (startPos(setNum)<0) then ! the coefficients of the series are not stored
	order_cur=0
	term=1d0
	term_abs=1d0
	CHypergeom_DP=term
	do j=0,order_max-1
		term_abs_prev=term_abs
		term=term*(a+j)*(b+j)/((c+j)*(j+1))*x
		CHypergeom_DP=CHypergeom_DP+term
		term_abs=cdabs(term)
		if (term_abs<tol*cdabs(CHypergeom_DP).and.term_abs<term_abs_prev) exit
	end do
else
	if (.not.allocated(coefs)) then ! on first call, endPos(setNum) must be equal to -3*order_init*nSets
		order_cur=order_init
		nSets1=-endPos(setNum)/order_init
	else if (startPos(setNum)==0) then
		startPos(setNum)=(setNum-1)*order_cur+1
		endPos(setNum)=-1
	end if
	do while(order_cur<=order_max)
		if (.not.allocated(coefs)) then
			allocate(coefs(0:nSets1*order_cur-1))
			do j=1,nSets1
				startPos(j)=(j-1)*order_cur+1
				endPos(j)=-1
			end do
		end if
		pos=startPos(setNum)
		term=1d0
		term_abs=1d0
		CHypergeom_DP=term
		do j=0,order_cur-1
			term_abs_prev=term_abs
			if (pos>endPos(setNum)) coefs(pos)=(a+j)*(b+j)/((c+j)*(j+1))
			term=term*coefs(pos)*x
			CHypergeom_DP=CHypergeom_DP+term
			term_abs=cdabs(term)
			if (term_abs<tol*cdabs(CHypergeom_DP).and.term_abs<term_abs_prev) exit
			pos=pos+1
		end do
		if (j<order_cur) exit
		order_cur=order_cur+order_init
		if (order_cur<=order_max) deallocate(coefs)
	end do
	if (pos>endPos(setNum)) endPos(setNum)=pos
end if
if (j==order_max.or.order_cur>order_max) then
	call SaveCurTime()
	print *
	print '(A)', 'Error in BORN_SM_APPR: the hypergeometric series could not be calculated to the required accuracy (using double precision).'
	call AdjustStartTime()
	ier=1
	CHypergeom_DP=0d0
	return
end if
if (ln) CHypergeom_DP=cdlog(CHypergeom_DP)
return
end

function CHypergeom2_QP(a_,b_,c_,x_,x1_,n,init,init2,ier)
use quadruple_precision
implicit none
complex*16 CHypergeom2_QP,a_,b_
double precision c_,x_,x1_,tol,transform_thr
integer nSetsMax,ier
parameter (nSetsMax=10)
type (QC) CHypergeom_QP,QCLOGAM,a,b,c,HG,HG2,one,dc(0:21),rc,const
type (quad) x,x1,d(0:21),r,zero
character(40) d_str(0:21),r_str
integer n,order_init,order_max,nSets,i,ier2
integer, save :: order_cur,startPos(3,nSetsMax),endPos(3,nSetsMax)
logical, save :: applyTransform(nSetsMax)
logical ln,storeCoefs,init,init2,changed
type (QC), save :: g_arg(6,nSetsMax),gamma_arg(6,nSetsMax),lngamma_val(7,nSetsMax)
common /HGcontrol1/ tol,order_init,order_max
common /HGcontrol2/ transform_thr,ln,storeCoefs,nSets
common /LanczosCoefs/ dc,rc,const
ier=0
zero=quad(0d0,0d0)
one=cmplx(quad(1d0,0d0),zero)
a=cmplx(quad(dreal(a_),0d0),quad(dimag(a_),0d0))
b=cmplx(quad(dreal(b_),0d0),quad(dimag(b_),0d0))
c=cmplx(quad(c_,0d0),zero)
x=quad(x_,0d0)
x1=quad(x1_,0d0)
changed=.true.
if (storeCoefs) then
	if (init) then
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
		startPos(1:3,n)=0
		endPos(1:3,n)=-3*order_init*nSets
		init=.false.
	else
		changed=.false.
		if (a%qr%hi/=g_arg(1,n)%qr%hi.or.a%qi%hi/=g_arg(1,n)%qi%hi) then
			g_arg(1,n)=a
			changed=.true.
		end if
		if (b%qr%hi/=g_arg(2,n)%qr%hi.or.b%qi%hi/=g_arg(2,n)%qi%hi) then
			g_arg(2,n)=b
			changed=.true.
		end if
		if (c%qr%hi/=g_arg(3,n)%qr%hi.or.c%qi%hi/=g_arg(3,n)%qi%hi) then
			g_arg(3,n)=c
			changed=.true.
		end if
		if (changed) endPos(1:3,n)=-1
	end if
else
	startPos(1:3,n)=-1
end if
if (x%hi<=transform_thr) then
	HG=CHypergeom_QP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	CHypergeom2_QP=dcmplx(HG%qr%hi,HG%qi%hi)
	return
end if
if (changed.or.init2) then
	if (.not.storeCoefs) then ! otherwise, the variables g_arg(1:3) are already defined
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
	end if
	g_arg(4,n)=c-a
	g_arg(5,n)=c-b
	g_arg(6,n)=c-a-b
	do i=1,6
		if (g_arg(i,n)%qi%hi/=0d0) cycle
		if (g_arg(i,n)%qr%hi==0d0) exit
		if (i<6.and.g_arg(i,n)%qr%hi>0d0) cycle
		if (dabs(dmod(g_arg(i,n)%qr%hi,1d0)/g_arg(i,n)%qr%hi)<1d-30) exit
	end do
	if (i<=6) then ! at least one of the arguments of the gamma functions is a non-positive integer
		applyTransform(n)=.false.
		HG=CHypergeom_QP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
		CHypergeom2_QP=dcmplx(HG%qr%hi,HG%qi%hi)
		return
	end if
	if (init2) then ! initialize the coefficients of the Lanczos' series, which are used in QCLOGAM
		d_str(0)='+2.0240434640140357514731512432760E-10'
		d_str(1)='+1.5333183020199267370932516012553E0'
		d_str(2)='-1.1640274608858812982567477805332E1'
		d_str(3)='+4.0053698000222503376927701573076E1'
		d_str(4)='-8.2667863469173479039227422723581E1'
		d_str(5)='+1.1414465885256804336106748692495E2'
		d_str(6)='-1.1135645608449754488425056563075E2'
		d_str(7)='+7.9037451549298877731413453151252E1'
		d_str(8)='-4.1415428804507353801947558814560E1'
		d_str(9)='+1.6094742170165161102085734210327E1'
		d_str(10)='-4.6223809979028638614212851576524E0'
		d_str(11)='+9.7030884294357827423006360746167E-1'
		d_str(12)='-1.4607332380456449418243363858893E-1'
		d_str(13)='+1.5330325530769204955496334450658E-2'
		d_str(14)='-1.0773862404547660506042948153734E-3'
		d_str(15)='+4.7911128916072940196391032755132E-5'
		d_str(16)='-1.2437781042887028450811158692678E-6'
		d_str(17)='+1.6751019107496606112103160490729E-8'
		d_str(18)='-9.7674656970897286097939311684868E-11'
		d_str(19)='+1.8326577220560509759575892664132E-13'
		d_str(20)='-6.4508377189118502115673823719605E-17'
		d_str(21)='+1.3382662604773700632782310392171E-21'
		r_str='22.618910E0'
		do i=0,21
			call STRING_QUAD(d_str(i),d(i),ier2)
		end do
		call STRING_QUAD(r_str,r,ier2)
		do i=0,21
			dc(i)=cmplx(d(i),zero)
		end do
		rc=cmplx(r,zero)
		const=cmplx(log(quad(2d0,0d0)/sqrt(pi))+quad(0.5d0,0d0),zero)
	end if
	do i=1,6
		if (g_arg(i,n)%qr%hi/=gamma_arg(i,n)%qr%hi.or.g_arg(i,n)%qi%hi/=gamma_arg(i,n)%qi%hi.or.init2) then
			lngamma_val(i,n)=QCLOGAM(g_arg(i,n))
			if (i==6) lngamma_val(7,n)=QCLOGAM(-g_arg(6,n))
			gamma_arg(i,n)=g_arg(i,n)
		end if
	end do
	applyTransform(n)=.true.
	init2=.false.
else if (.not.applyTransform(n)) then
	HG=CHypergeom_QP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	CHypergeom2_QP=dcmplx(HG%qr%hi,HG%qi%hi)
	return
end if
HG=CHypergeom_QP(a,b,-g_arg(6,n)+one,x1,.true.,3*(n-1)+2,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_QP=0d0
	return
end if
HG2=exp(lngamma_val(3,n)+lngamma_val(6,n)-lngamma_val(4,n)-lngamma_val(5,n)+HG)
HG=CHypergeom_QP(g_arg(4,n),g_arg(5,n),g_arg(6,n)+one,x1,.true.,3*(n-1)+3,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_QP=0d0
	return
end if
HG=exp(g_arg(6,n)*cmplx(log(x1),zero)+lngamma_val(3,n)+lngamma_val(7,n)-lngamma_val(1,n)-lngamma_val(2,n)+HG)
HG2=HG2+HG
if (abs(HG2)<1d-8*abs(HG)) then ! do not apply the transform because of large cancellation errors
	HG2=CHypergeom_QP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
else if (ln) then
	HG2=log(HG2)
end if
CHypergeom2_QP=dcmplx(HG2%qr%hi,HG2%qi%hi)
return
end

function CHypergeom_QP(a,b,c,x,ln,setNum,order_cur,startPos,endPos,ier)
use quadruple_precision
implicit none
double precision tol
type (QC) CHypergeom_QP,a,b,c,xc,jc,o,term
type (quad) x,zero
integer order_init,order_cur,order_max,setNum,startPos(*),endPos(*),pos,j,ier
logical ln
type (quad) term_abs,term_abs_prev
integer, save :: nSets1
type (QC), allocatable, save :: coefs(:)
common /HGcontrol1/ tol,order_init,order_max
ier=0
zero=quad(0d0,0d0)
xc=cmplx(x,zero)
if (startPos(setNum)<0) then ! the coefficients of the series are not stored
	order_cur=0
	term=cmplx(quad(1d0,0d0),zero)
	term_abs=abs(term)
	CHypergeom_QP=term
	do j=0,order_max-1
		term_abs_prev=term_abs
		jc=cmplx(quad(j,0d0),zero)
		o=cmplx(quad(j+1,0d0),zero)
		term=term*(a+jc)*(b+jc)/((c+jc)*o)*xc
		CHypergeom_QP=CHypergeom_QP+term
		term_abs=abs(term)
		if (term_abs<tol*abs(CHypergeom_QP).and.term_abs<term_abs_prev) exit
	end do
else
	if (.not.allocated(coefs)) then ! on first call, endPos(setNum) must be equal to -3*order_init*nSets
		order_cur=order_init
		nSets1=-endPos(setNum)/order_init
	else if (startPos(setNum)==0) then
		startPos(setNum)=(setNum-1)*order_cur+1
		endPos(setNum)=-1
	end if
	do while(order_cur<=order_max)
		if (.not.allocated(coefs)) then
			allocate(coefs(0:nSets1*order_cur-1))
			do j=1,nSets1
				startPos(j)=(j-1)*order_cur+1
				endPos(j)=-1
			end do
		end if
		pos=startPos(setNum)
		term=cmplx(quad(1d0,0d0),zero)
		term_abs=abs(term)
		CHypergeom_QP=term
		do j=0,order_cur-1
			term_abs_prev=term_abs
			if (pos>endPos(setNum)) then
				jc=cmplx(quad(j,0d0),zero)
				o=cmplx(quad(j+1,0d0),zero)
				coefs(pos)=(a+jc)*(b+jc)/((c+jc)*o)
			end if
			term=term*coefs(pos)*xc
			CHypergeom_QP=CHypergeom_QP+term
			term_abs=abs(term)
			if (term_abs<tol*abs(CHypergeom_QP).and.term_abs<term_abs_prev) exit
			pos=pos+1
		end do
		if (j<order_cur) exit
		order_cur=order_cur+order_init
		if (order_cur<=order_max) deallocate(coefs)
	end do
	if (pos>endPos(setNum)) endPos(setNum)=pos
end if
if (j==order_max.or.order_cur>order_max) then
	call SaveCurTime()
	print *
	print '(A)', 'Error in BORN_SM_APPR: the hypergeometric series could not be calculated to the required accuracy (using quadruple precision).'
	call AdjustStartTime()
	ier=1
	CHypergeom_QP=cmplx(zero,zero)
	return
end if
if (ln) CHypergeom_QP=log(CHypergeom_QP)
return
end

function QCLOGAM(z)
use quadruple_precision
implicit none
type (QC) dc(0:21),rc,const,z,QCLOGAM,qc_sin,s,z2,z_half,pic
type (quad) zero
integer i
common /LanczosCoefs/ dc,rc,const
zero=quad(0d0,0d0)
z2=z
if (z%qr%hi<1d-15) z2=cmplx(quad(1d0,0d0),zero)-z
s=dc(0)
do i=1,21
	s=s+dc(i)/(z2+cmplx(quad(i,0d0),zero))
end do
z_half=z2+cmplx(quad(0.5d0,0d0),zero)
QCLOGAM=const+z_half*log(z_half+rc)-z_half+log(s/z2)
if (z%qr%hi>=1d-15) return
pic=cmplx(pi,zero)
QCLOGAM=log(pic/qc_sin(pic*z))-QCLOGAM
return
end

function qc_sin(z)
use quadruple_precision
implicit none
type (QC) qc_sin,z,uiz,ui2
type (quad) zero
zero=quad(0d0,0d0)
uiz=cmplx(zero,quad(1d0,0d0))*z
ui2=cmplx(zero,quad(2d0,0d0))
qc_sin=(exp(uiz)-exp(-uiz))/ui2
return
end

function CHypergeom2_MP(a,b,c_,x,x1,n,init,init2,ier)
implicit none
complex*16 CHypergeom2_MP,CHypergeom_MP,CLOGAM,a,b,c,HG
double precision c_,x,x1,tol,transform_thr,g_arg_real
integer nSetsMax,ier
parameter (nSetsMax=10)
integer n,order_init,order_max,nSets,i
integer, save :: order_cur,startPos(3,nSetsMax),endPos(3,nSetsMax)
logical, save :: applyTransform(nSetsMax)
logical ln,storeCoefs,init,init2,changed
complex*16, save :: g_arg(6,nSetsMax),gamma_arg(6,nSetsMax),lngamma_val(7,nSetsMax)
common /HGcontrol1/ tol,order_init,order_max
common /HGcontrol2/ transform_thr,ln,storeCoefs,nSets
ier=0
c=dcmplx(c_,0d0)
changed=.true.
if (storeCoefs) then
	if (init) then
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
		startPos(1:3,n)=0
		endPos(1:3,n)=-3*order_init*nSets
		init=.false.
	else
		changed=.false.
		if (a/=g_arg(1,n)) then
			g_arg(1,n)=a
			changed=.true.
		end if
		if (b/=g_arg(2,n)) then
			g_arg(2,n)=b
			changed=.true.
		end if
		if (c/=g_arg(3,n)) then
			g_arg(3,n)=c
			changed=.true.
		end if
		if (changed) endPos(1:3,n)=-1
	end if
else
	startPos(1:3,n)=-1
end if
if (x<=transform_thr) then
	CHypergeom2_MP=CHypergeom_MP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	return
end if
if (changed.or.init2) then
	if (.not.storeCoefs) then ! otherwise, the variables g_arg(1:3,n) are already defined
		g_arg(1,n)=a
		g_arg(2,n)=b
		g_arg(3,n)=c
	end if
	g_arg(4,n)=c-a
	g_arg(5,n)=c-b
	g_arg(6,n)=c-a-b
	do i=1,6
		if (dimag(g_arg(i,n))/=0d0) cycle
		g_arg_real=dreal(g_arg(i,n))
		if (g_arg_real==0d0) exit
		if (i<6.and.g_arg_real>0d0) cycle
		if (dabs(dmod(g_arg_real,1d0)/g_arg_real)<1d-15) exit
	end do
	if (i<=6) then ! at least one of the arguments of the gamma functions is a non-positive integer
		applyTransform(n)=.false.
		CHypergeom2_MP=CHypergeom_MP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
		return
	end if
	do i=1,6
		if (g_arg(i,n)/=gamma_arg(i,n).or.init2) then
			lngamma_val(i,n)=CLOGAM(g_arg(i,n))
			if (i==6) lngamma_val(7,n)=CLOGAM(-g_arg(6,n))
			gamma_arg(i,n)=g_arg(i,n)
		end if
	end do
	applyTransform(n)=.true.
	init2=.false.
else if (.not.applyTransform(n)) then
	CHypergeom2_MP=CHypergeom_MP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
	return
end if
HG=CHypergeom_MP(a,b,-g_arg(6,n)+1d0,x1,.true.,3*(n-1)+2,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_MP=0d0
	return
end if
CHypergeom2_MP=cdexp(lngamma_val(3,n)+lngamma_val(6,n)-lngamma_val(4,n)-lngamma_val(5,n)+HG)
HG=CHypergeom_MP(g_arg(4,n),g_arg(5,n),g_arg(6,n)+1d0,x1,.true.,3*(n-1)+3,order_cur,startPos,endPos,ier)
if (ier/=0) then
	CHypergeom2_MP=0d0
	return
end if
HG=cdexp(g_arg(6,n)*dlog(x1)+lngamma_val(3,n)+lngamma_val(7,n)-lngamma_val(1,n)-lngamma_val(2,n)+HG)
CHypergeom2_MP=CHypergeom2_MP+HG
if (cdabs(CHypergeom2_MP)<1d-8*cdabs(HG)) then ! do not apply the transform because of large cancellation errors
	CHypergeom2_MP=CHypergeom_MP(a,b,c,x,ln,3*(n-1)+1,order_cur,startPos,endPos,ier)
else if (ln) then
	CHypergeom2_MP=cdlog(CHypergeom2_MP)
end if
return
end

function CHypergeom_MP(a_,b_,c_,x_,ln,setNum,order_cur,startPos,endPos,ier)
use mpmodule
implicit none
complex*16 CHypergeom_MP,a_,b_,c_
double precision x_,tol
type (mp_complex) a,b,c,j_,term,s
type (mp_real) x,zero
integer order_init,order_cur,order_max,setNum,startPos(*),endPos(*),pos,j,ier
logical ln
type (mp_real) term_abs,term_abs_prev
integer, save :: nSets1
type (mp_complex), allocatable, save :: coefs(:)
common /HGcontrol1/ tol,order_init,order_max
ier=0
a=MPCMPLX(MPREALD(DREAL(a_)),MPREALD(DIMAG(a_)))
b=MPCMPLX(MPREALD(DREAL(b_)),MPREALD(DIMAG(b_)))
c=MPCMPLX(MPREALD(DREAL(c_)),MPREALD(DIMAG(c_)))
x=MPREALD(x_)
zero=MPREAL('0.')
if (startPos(setNum)<0) then ! the coefficients of the series are not stored
	order_cur=0
	term=MPREAL('1.d0')
	term_abs=abs(term)
	s=term
	do j=0,order_max-1
		term_abs_prev=term_abs
		j_=MPCMPLX(MPREALD(dble(j)),zero)
		term=term*(a+j_)*(b+j_)/((c+j_)*MPREALD(dble(j+1)))*x
		s=s+term
		term_abs=abs(term)
		if (term_abs<MPREALD(tol)*abs(s).and.term_abs<term_abs_prev) exit
	end do
else
	if (.not.allocated(coefs)) then ! on first call, endPos(setNum) must be equal to -3*order_init*nSets
		order_cur=order_init
		nSets1=-endPos(setNum)/order_init
	else if (startPos(setNum)==0) then
		startPos(setNum)=(setNum-1)*order_cur+1
		endPos(setNum)=-1
	end if
	do while(order_cur<=order_max)
		if (.not.allocated(coefs)) then
			allocate(coefs(0:nSets1*order_cur-1))
			do j=1,nSets1
				startPos(j)=(j-1)*order_cur+1
				endPos(j)=-1
			end do
		end if
		pos=startPos(setNum)
		term=MPREAL('1.d0')
		term_abs=abs(term)
		s=term
		do j=0,order_cur-1
			term_abs_prev=term_abs
			if (pos>endPos(setNum)) then
				j_=MPCMPLX(MPREALD(dble(j)),zero)
				coefs(pos)=(a+j_)*(b+j_)/((c+j_)*MPREALD(dble(j+1)))
			end if
			term=term*coefs(pos)*x
			s=s+term
			term_abs=abs(term)
			if (term_abs<MPREALD(tol)*abs(s).and.term_abs<term_abs_prev) exit
			pos=pos+1
		end do
		if (j<order_cur) exit
		order_cur=order_cur+order_init
		if (order_cur<=order_max) deallocate(coefs)
	end do
	if (pos>endPos(setNum)) endPos(setNum)=pos
end if
if (j==order_max.or.order_cur>order_max) then
	call SaveCurTime()
	print *
	print '(A)', 'Error in BORN_SM_APPR: the hypergeometric series could not be calculated to the required accuracy (using multiple precision).'
	call AdjustStartTime()
	ier=1
	CHypergeom_MP=DCMPLX(0d0,0d0)
	return
end if
if (ln) s=log(s)
CHypergeom_MP=dcmplx(s)
return
end

subroutine LinReg(x,y,wt,use_y_err,y_err,n_all,n_start,n,m,model,EXTERN,nparms,parms,normalize,sum_fact,r,err,&
	y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,calculate_coefErr,calculate_yErr,errMsg,init_basis,init_wt,ier)
use ieee_arithmetic
implicit none
external EXTERN
integer n_all,n_start,n_end,n,n_fitted,m,model,nparms,i_abs,i_rel,i,j,k,l,ier,L_work(m),M_work(m)
double precision x(n_all),y(n_all),wt(n_all),y_err(n_all),r(m),err(m),y_appr(n_all),y_appr_err(n_all),parms(nparms),sum_fact,SSE_wt,SSE_wt2,SSE,dev,tmp,maxAbsDev,maxRelDev,d,aux(m),LegendrePolynomial
logical use_y_err,normalize,calculate_coefErr,calculate_yErr,errMsg
double precision alpha,beta,num,denom,num2,denom2,wf2
double precision, allocatable, save :: a(:),b(:,:),f(:,:)
integer, save :: model_prev,m_prev,n_prev,n_start_prev,n_end_prev
logical init_basis,init_wt
ier=0
n_end=n_start+n-1
n_fitted=n
do i=n_start,n_end
	if (wt(i)<=0d0) n_fitted=n_fitted-1
end do
if (n_fitted<=m) then
	ier=-3
	if (errMsg) print '(A)', 'Error in subroutine LinReg: the number of points is too small.'
	return
end if
if ((.not.allocated(f)).or.(.not.allocated(a)).or.(.not.allocated(b)).or.model/=model_prev.or.m/=m_prev.or.&
	n_all/=n_prev.or.n_start/=n_start_prev.or.n_end/=n_end_prev.or.model==4.and.init_wt) init_basis=.true.
if (init_basis) then ! recalculate the values of basis functions
	if (allocated(f)) deallocate(f)
	allocate(f(m,n_all))
	if (model==1) then ! polynomial of degree m-1
		do i=1,n_all
			f(1,i)=1d0
			do j=2,m
				f(j,i)=f(j-1,i)*x(i)
			end do
		end do
	else if (model==2) then ! linear combination of m exponentials
		do i=1,n_all
			do j=1,m
				f(j,i)=dexp(-parms(j)*x(i))
			end do
		end do
	else if (model==3) then ! linear combination of Legendre polynomials of degrees from 0 to m-1
		if (m>11) then
			ier=-1
			return
		end if
		do i=1,n_all
			f(1,i)=1d0
			do j=2,m
				f(j,i)=LegendrePolynomial(j-1,x(i))
			end do
		end do
	else if (model==4) then ! linear combination of orthogonal polynomials of degrees from 0 to m-1
		f(1,1:n_all)=1d0
		num=0d0
		do i=n_start,n_end
			if (wt(i)<=0d0) cycle
			num=num+wt(i)*x(i)
			denom=denom+wt(i)
		end do
		alpha=num/denom
		do i=1,n_all
			f(2,i)=x(i)-alpha
		end do
		do j=3,m
			denom2=denom
			num=0d0
			denom=0d0
			num2=0d0
			do i=n_start,n_end
				if (wt(i)<=0d0) cycle
				wf2=wt(i)*f(j-1,i)**2
				num=num+wf2*x(i)
				denom=denom+wf2
				num2=num2+wt(i)*x(i)*f(j-1,i)*f(j-2,i)
			end do
			alpha=num/denom
			beta=num2/denom2
			do i=1,n_all
				f(j,i)=(x(i)-alpha)*f(j-1,i)-beta*f(j-2,i)
			end do
		end do
	else if (model==5) then ! the "f" array is calculated by the external subroutine "EXTERN
		call EXTERN(x,f,m,n_all)
	else
		ier=-2
		return
	end if
	model_prev=model
	m_prev=m
	n_prev=n_all
	n_start_prev=n_start
	n_end_prev=n_end
	init_basis=.false.
	init_wt=.true.
end if
if (init_wt) then ! recalculate the coefficients of the system of linear equations
	if (allocated(a)) deallocate(a)
	if (allocated(b)) deallocate(b)
	allocate(a(m*(m+1)/2))
	allocate(b(m,m))
	l=1
	do j=1,m
		do k=1,j
			a(l)=0d0
			do i=n_start,n_end
				if (wt(i)>0d0) a(l)=a(l)+f(k,i)*f(j,i)*wt(i)
			end do
			b(j,k)=a(l)
			b(k,j)=a(l)
			l=l+1
		end do
	end do
	init_wt=.false.
end if
do j=1,m
	r(j)=0d0
	do i=n_start,n_end
		if (wt(i)>0d0) r(j)=r(j)+y(i)*f(j,i)*wt(i)
	end do
end do
call DGELS(r,a,m,1,1d-100,ier,aux)
if (ier/=0) then
	if (errMsg) print '(A,i4)', 'Error during the solution of the system of linear equations: error code =',ier
	return
end if
sum_fact=0d0
do j=1,m
	sum_fact=sum_fact+r(j)
end do
if (normalize) then
	do j=1,m
		r(j)=r(j)/sum_fact
	end do
end if
SSE_wt=0d0
SSE_wt2=0d0
SSE=0d0
maxAbsDev=0d0
maxRelDev=0d0
i_abs=0
i_rel=0
do i=1,n_all
	y_appr(i)=0d0
	do j=1,m
		y_appr(i)=y_appr(i)+r(j)*f(j,i)
	end do
	if (.not.ieee_is_finite(y_appr(i))) then
		ier=-6
		if (errMsg) print '(A)', 'Error in subroutine LinReg: some of the calculated y-values are not finite.'
		return
	end if
	if (i>=n_start.and.i<=n_end.and.wt(i)>0d0) then
		dev=y_appr(i)-y(i)
		if (dabs(dev)>1d100) then
			ier=-7
			if (errMsg) print '(A,i4)', 'Error in subroutine LinReg: the value of a residual is greater than 1E100.'
			return
		end if
		if (dabs(dev)>dabs(maxAbsDev)) then
			maxAbsDev=dev
			i_abs=i
		end if
		tmp=dev/y(i)
		if (dabs(tmp)>dabs(maxRelDev)) then
			maxRelDev=tmp
			i_rel=i
		end if
		tmp=dev**2
		SSE_wt=SSE_wt+wt(i)*tmp
		SSE=SSE+tmp
		if (use_y_err.and.(calculate_coefErr.or.calculate_yErr)) SSE_wt2=SSE_wt+wt(i)*y_err(i)**2
	end if
end do
if ((.not.use_y_err).or.(.not.calculate_coefErr).and.(.not.calculate_yErr)) SSE_wt2=SSE_wt
if (calculate_coefErr.or.calculate_yErr) then
	call DMINV(b,m,d,L_work,M_work)
	if (d==0d0) then
		err(1:m)=0d0
		if (calculate_yErr) y_appr_err(1:n_all)=0d0
		ier=-5
		if (errMsg) print '(A,i4)', 'Error during inversion of the matrix of second partial derivatives of the sum of squared deviations with respect to the unknown parameters: the determinant of the matrix is equal to zero.'
		return
	end if
	do j=1,m
		if (b(j,j)<0d0) then
			ier=-4
			if (errMsg) print '(A,i4)', 'Error during inversion of the matrix of second partial derivatives of the sum of squared deviations with respect to the unknown parameters: at least one diagonal element of the inverse matrix is negative.'
			return
		end if
		err(j)=dsqrt(b(j,j)*SSE_wt2/(n_fitted-m))
	end do
end if
if (calculate_yErr) then ! calculate the uncertainties of the approximate y values under the assumption that the errors of the varied parameteres are uncorrelated and distributed normally
	do i=1,n_all
		y_appr_err(i)=0d0
		do j=1,m
			y_appr_err(i)=y_appr_err(i)+(err(j)*f(j,i))**2
		end do
		y_appr_err(i)=dsqrt(y_appr_err(i))
	end do
end if
return
end

function LegendrePolynomial(m,x)
implicit none
integer m
double precision x,LegendrePolynomial
if (m==0) then
	LegendrePolynomial=1d0
else if (m==1) then
	LegendrePolynomial=x
else if (m==2) then
	LegendrePolynomial=0.5d0*(3d0*x**2-1d0)
else if (m==3) then
	LegendrePolynomial=0.5d0*(5d0*x**3-3d0*x)
else if (m==4) then
	LegendrePolynomial=0.125d0*(35d0*x**4-30d0*x**2+3d0)
else if (m==5) then
	LegendrePolynomial=0.125d0*(63d0*x**5-70d0*x**3+15d0*x)
else if (m==6) then
	LegendrePolynomial=(231d0*x**6-315d0*x**4+105d0*x**2-5d0)/16d0
else if (m==7) then
	LegendrePolynomial=(429d0*x**7-693d0*x**5+615d0*x**3-35d0*x)/16d0
else if (m==8) then
	LegendrePolynomial=(6435d0*x**8-12012d0*x**6+6930d0*x**4-1260d0*x**2+35d0)/128d0
else if (m==9) then
	LegendrePolynomial=(12155d0*x**9-25740d0*x**7+18018d0*x**5-4620d0*x**3+315d0*x)/128d0
else if (m==10) then
	LegendrePolynomial=(46189d0*x**10-109395d0*x**8+90090d0*x**6-30030d0*x**4+3465d0*x**2-63d0)/256d0
else
	print '(A)', 'Error: invalid degree of a Legendre polynomial (it must be from 0 to 10).'
	print *
	stop
end if
return
end

subroutine dummy_subroutine(x,g,m,n)
! A "dummy" subroutine to be used as an argument of LinReg when one of the standard models is used.
implicit none
integer m,n
double precision x(n),g(m,n)
g=0d0
return
end

subroutine LinReg_QP(x_DP,y_DP,wt_hi,wt_lo,use_y_err,y_err,n_all,n_start,n,m,model,EXTERN,nparms,parms_DP,normalize,sum_fact,r_hi,r_lo,err_DP,&
	y_appr_DP,y_appr_err_DP,n_fitted,SSE_wt_DP,SSE_DP,maxAbsDev,i_abs,maxRelDev,i_rel,calculate_coefErr,calculate_yErr,errMsg,init_basis,init_wt,ier)
use quadruple_precision
use ieee_arithmetic
implicit none
external EXTERN
integer n_all,n_start,n_end,n,n_fitted,m,model,nparms,i_abs,i_rel,i,j,k,l,ier,L_work(m),M_work(m)
double precision x_DP(*),y_DP(*),wt_hi(*),wt_lo(*),y_err(n_all),r_hi(*),r_lo(*),err_DP(*),y_appr_DP(*),y_appr_err_DP(*),parms_DP(nparms),sum_fact,SSE_wt_DP,SSE_DP,maxAbsDev,maxRelDev
logical use_y_err,normalize,calculate_coefErr,calculate_yErr,errMsg
type (quad) x(n_all),y(n_all),wt(n_all),r(m),d,err(m),parms(nparms),sum_f,aux(m),zero,one,SSE_wt,SSE_wt2,SSE,dev,tmp,LegendrePolynomial_QP,y_appr,y_appr_err
type (quad) alpha,beta,num,denom,num2,denom2,wf2
type (quad), allocatable, save :: a(:),b(:,:),f(:,:)
integer, save :: model_prev,m_prev,n_prev,n_start_prev,n_end_prev
logical init_basis,init_wt
zero=quad(0d0,0d0)
one=quad(1d0,0d0)
ier=0
do i=1,n_all
	x(i)=quad(x_DP(i),0d0)
	y(i)=quad(y_DP(i),0d0)
	wt(i)=quad(wt_hi(i),wt_lo(i))
end do
do i=1,nparms
	parms(i)=quad(parms_DP(i),0d0)
end do
n_end=n_start+n-1
n_fitted=n
do i=n_start,n_end
	if (wt_hi(i)<=0d0) n_fitted=n_fitted-1
end do
if (n_fitted<=m) then
	ier=-3
	if (errMsg) print '(A)', 'Error in subroutine LinReg_QP: the number of points is too small.'
	return
end if
if ((.not.allocated(f)).or.(.not.allocated(a)).or.(.not.allocated(b)).or.model/=model_prev.or.m/=m_prev.or.&
	n_all/=n_prev.or.n_start/=n_start_prev.or.n_end/=n_end_prev.or.model==4.and.init_wt) init_basis=.true.
if (init_basis) then ! recalculate the values of basis functions
	if (allocated(f)) deallocate(f)
	allocate(f(m,n_all))
	if (model==1) then ! polynomial of degree m-1
		do i=1,n_all
			f(1,i)=one
			do j=2,m
				f(j,i)=f(j-1,i)*x(i)
			end do
		end do
	else if (model==2) then ! linear combination of m exponentials
		do i=1,n_all
			do j=1,m
				f(j,i)=exp(-parms(j)*x(i))
			end do
		end do
	else if (model==3) then ! linear combination of Legendre polynomials of degrees from 0 to m-1
		if (m>11) then
			ier=-1
			return
		end if
		do i=1,n_all
			f(1,i)=one
			do j=2,m
				f(j,i)=LegendrePolynomial_QP(j-1,x(i))
			end do
		end do
	else if (model==4) then ! linear combination of orthogonal polynomials of degrees from 0 to m-1
		f(1,1:n_all)=one
		num=zero
		do i=n_start,n_end
			if (wt_hi(i)<=0d0) cycle
			num=num+wt(i)*x(i)
			denom=denom+wt(i)
		end do
		alpha=num/denom
		do i=1,n_all
			f(2,i)=x(i)-alpha
		end do
		do j=3,m
			denom2=denom
			num=zero
			denom=zero
			num2=zero
			do i=n_start,n_end
				if (wt_hi(i)<=0d0) cycle
				wf2=wt(i)*f(j-1,i)**2
				num=num+wf2*x(i)
				denom=denom+wf2
				num2=num2+wt(i)*x(i)*f(j-1,i)*f(j-2,i)
			end do
			alpha=num/denom
			beta=num2/denom2
			do i=1,n_all
				f(j,i)=(x(i)-alpha)*f(j-1,i)-beta*f(j-2,i)
			end do
		end do
	else if (model==5) then ! the "f" array is calculated by the external subroutine "EXTERN" at quadruple precision
		call EXTERN(x,f,m,n_all)
	else
		ier=-2
		return
	end if
	model_prev=model
	m_prev=m
	n_prev=n_all
	n_start_prev=n_start
	n_end_prev=n_end
	init_basis=.false.
	init_wt=.true.
end if
if (init_wt) then ! recalculate the coefficients of the system of linear equations
	if (allocated(a)) deallocate(a)
	if (allocated(b)) deallocate(b)
	allocate(a(m*(m+1)/2))
	allocate(b(m,m))
	l=1
	do j=1,m
		do k=1,j
			a(l)=zero
			do i=n_start,n_end
				if (wt_hi(i)>0d0) a(l)=a(l)+f(k,i)*f(j,i)*wt(i)
			end do
			b(j,k)=a(l)
			b(k,j)=a(l)
			l=l+1
		end do
	end do
	init_wt=.false.
end if
do j=1,m
	r(j)=zero
	do i=n_start,n_end
		if (wt_hi(i)>0d0) r(j)=r(j)+y(i)*f(j,i)*wt(i)
	end do
end do
call QGELS(r,a,m,1,1d-100,ier,aux)
if (ier/=0) then
	if (errMsg) print '(A,i4)', 'Error during the solution of the system of linear equations: error code =',ier
	return
end if
sum_f=zero
do j=1,m
	sum_f=sum_f+r(j)
end do
sum_fact=sum_f%hi
if (normalize) then
	do j=1,m
		r(j)=r(j)/sum_f
	end do
end if
do j=1,m
	r_hi(j)=r(j)%hi
	r_lo(j)=r(j)%lo
end do
SSE_wt=zero
SSE_wt2=zero
SSE=zero
maxAbsDev=0d0
maxRelDev=0d0
i_abs=0
i_rel=0
do i=1,n_all
	y_appr=zero
	do j=1,m
		y_appr=y_appr+r(j)*f(j,i)
	end do
	y_appr_DP(i)=y_appr%hi
	if (.not.ieee_is_finite(y_appr_DP(i))) then
		ier=-6
		if (errMsg) print '(A)', 'Error in subroutine LinReg_QP: some of the calculated y-values are not finite.'
		return
	end if
	if (i>=n_start.and.i<=n_end.and.wt_hi(i)>0d0) then
		dev=y_appr-y(i)
		if (abs(dev%hi)>1d100) then
			ier=-7
			if (errMsg) print '(A,i4)', 'Error in subroutine LinReg_QP: the value of a residual is greater than 1E100.'
			return
		end if
		if (abs(dev%hi)>dabs(maxAbsDev)) then
			maxAbsDev=dev%hi
			i_abs=i
		end if
		tmp=dev/y(i)
		if (abs(tmp%hi)>dabs(maxRelDev)) then
			maxRelDev=tmp%hi
			i_rel=i
		end if
		tmp=dev**2
		SSE_wt=SSE_wt+wt(i)*tmp
		SSE=SSE+tmp
		if (use_y_err.and.(calculate_coefErr.or.calculate_yErr)) SSE_wt2=SSE_wt+wt(i)*y_err(i)**2
	end if
end do
if ((.not.use_y_err).or.(.not.calculate_coefErr).and.(.not.calculate_yErr)) SSE_wt2=SSE_wt
SSE_wt_DP=SSE_wt%hi
SSE_DP=SSE%hi
if (calculate_coefErr.or.calculate_yErr) then
	call QMINV(b,m,d,L_work,M_work)
	if (d==zero) then
		err_DP(1:m)=0d0
		if (calculate_yErr) y_appr_err_DP(1:n_all)=0d0
		ier=-5
		if (errMsg) print '(A,i4)', 'Error during inversion of the matrix of second partial derivatives of the sum of squared deviations with respect to the unknown parameters: the determinant of the matrix is equal to zero.'
		return
	end if
	do j=1,m
		if (b(j,j)<zero) then
			ier=-4
			if (errMsg) print '(A,i4)', 'Error during inversion of the matrix of second partial derivatives of the sum of squared deviations with respect to the unknown parameters: at least one diagonal element of the inverse matrix is negative.'
			return
		end if
		err(j)=sqrt(b(j,j)*SSE_wt2/(n_fitted-m))
		err_DP(j)=err(j)%hi
	end do
end if
if (calculate_yErr) then ! calculate the uncertainties of the approximate y values under the assumption that the errors of the varied parameteres are uncorrelated and distributed normally
	do i=1,n_all
		y_appr_err=zero
		do j=1,m
			y_appr_err=y_appr_err+(err(j)*f(j,i))**2
		end do
		y_appr_err=sqrt(y_appr_err)
		y_appr_err_DP(i)=y_appr_err%hi
	end do
end if
return
end

function LegendrePolynomial_QP(m,x)
use quadruple_precision
implicit none
integer m
type (quad) x,LegendrePolynomial_QP
if (m==0) then
	LegendrePolynomial_QP=1d0
else if (m==1) then
	LegendrePolynomial_QP=x
else if (m==2) then
	LegendrePolynomial_QP=0.5d0*(3d0*x**2-1d0)
else if (m==3) then
	LegendrePolynomial_QP=0.5d0*(5d0*x**3-3d0*x)
else if (m==4) then
	LegendrePolynomial_QP=0.125d0*(35d0*x**4-30d0*x**2+3d0)
else if (m==5) then
	LegendrePolynomial_QP=0.125d0*(63d0*x**5-70d0*x**3+15d0*x)
else if (m==6) then
	LegendrePolynomial_QP=(231d0*x**6-315d0*x**4+105d0*x**2-5d0)/16d0
else if (m==7) then
	LegendrePolynomial_QP=(429d0*x**7-693d0*x**5+615d0*x**3-35d0*x)/16d0
else if (m==8) then
	LegendrePolynomial_QP=(6435d0*x**8-12012d0*x**6+6930d0*x**4-1260d0*x**2+35d0)/128d0
else if (m==9) then
	LegendrePolynomial_QP=(12155d0*x**9-25740d0*x**7+18018d0*x**5-4620d0*x**3+315d0*x)/128d0
else if (m==10) then
	LegendrePolynomial_QP=(46189d0*x**10-109395d0*x**8+90090d0*x**6-30030d0*x**4+3465d0*x**2-63d0)/256d0
else
	print '(A)', 'Error: invalid degree of a Legendre polynomial (it must be from 0 to 10).'
	print *
	stop
end if
return
end

subroutine dummy_subroutine_QP(x,g,m,n)
! A "dummy" subroutine to be used as an argument of LinReg_QP when one of the standard models is used.
use quadruple_precision
implicit none
integer m,n
double precision x(n)
type (quad) g(m,n),zero
integer i,j
zero=quad(0d0,0d0)
do j=1,n
	do i=1,m
		g(i,j)=zero
	end do
end do
return
end

subroutine Default_R_atom_pr_transition2(R_atom,IV,ion,pr_transition2,Ep,T1,p2,msg)
implicit none
double precision R_atom,ion,Ra_min,pr_transition2,Ep,T1,p2
integer IV
logical msg
if (R_atom/=0d0.and.dabs(R_atom)<1d0) then
	if (Ep==0d0) then
		R_atom=0d0
	else if (T1<0.99999999999d0) then
		R_atom=-20d0
	else if (T1-Ep<9.99999999999d0.or.T1<19.99999999999d0) then
		R_atom=-13d0
	else if (T1-Ep<19.99999999999d0) then
		R_atom=-7d0
	else
		R_atom=-4d0
	end if
	if (IV==1.or.ion/=0d0) then
		if (T1<=1d-4) then
			R_atom=R_atom*1d4
		else if (T1<1d0) then
			R_atom=R_atom/T1
		end if
	end if
	if (msg) print '(''R_atom =            '',1pE14.6)', R_atom
	if (pr_transition2>0d0.and.pr_transition2<1d0) then
		if (Ep==0d0) then
			pr_transition2=0d0
		else
			pr_transition2=-Ra_min(T1,p2)
			if (IV==1.or.ion/=0d0) then
				if (T1<=1d-4) then
					pr_transition2=pr_transition2*1d4
				else if (T1<1d0) then
					pr_transition2=pr_transition2/T1
				end if
			end if
		end if
		if (msg) print '(''pr_transition2 =    '',1pE14.6)', pr_transition2
	end if
else if (pr_transition2>0d0.and.pr_transition2<1d0) then
	pr_transition2=0d0
	if (msg) print '(''pr_transition2 =    '',1pE14.6)', pr_transition2
end if
return
end

subroutine Ra(R_atom,r0_min,r0_Kmax_p_min,r_tol_V,Kmax1,Kmax2,pr_transition2,T1,p1,p2,k)
! Calculates the minimum allowed cutoff radius (corresponding to the transition to analytical integration).
! The actual cutoff radius may be greater, depending on parameters "tol_A", "tol_delta", and "Q_last".
implicit none
double precision R_atom,r0_min,r0_Kmax_p_min,r_tol_V,pr_transition2,T1,p1,p2,k,q_min,Ra_min
integer Kmax1,Kmax2
if (pr_transition2>=0d0) then
	r0_min=pr_transition2/p2
else
	r0_min=-pr_transition2
end if
if (R_atom<=0d0) r0_min=dmax1(r0_min,Ra_min(T1,p2),r0_Kmax_p_min*Kmax1/p1,r0_Kmax_p_min*Kmax2/p2,r_tol_V)
if (R_atom<0d0) then
	q_min=p1-p2-k
	if (q_min>0d0) then
		R_atom=-R_atom/q_min
		if (R_atom<r0_min) then
			R_atom=r0_min
		else
			r0_min=R_atom
		end if
		print *, 'Inverse minimum momentum transfer =      ',1d0/q_min
		print *, 'Cutoff radius of the potential function =',R_atom
		print *
	else
		R_atom=0d0
	end if
else if (R_atom>0d0) then
	r0_min=R_atom
end if
if (pr_transition2<0d0) pr_transition2=r0_min*p2
return
end

function Ra_min(T1,p2)
implicit none
double precision Ra_min,T1,p2
if (T1<3d0+1d-12) then
	Ra_min=8d2
else
	Ra_min=12d2
end if
Ra_min=dmax1(Ra_min,126d0/p2)
return
end

subroutine Check_Z_E_theta(Z,Z_V,T,Ep0,theta_min_deg,theta_max_deg,np0,theta_min,theta_max,np,d_theta,theta,theta_deg,npoints,out_string)
implicit none
integer Z_V,np0(2),np(2),npoints,n
double precision Z,T(2),Ep0,theta_min_deg,theta_min,theta_max_deg(2),theta_max(2),d_theta(2),theta(1801),theta_deg(1801)
character(256) out_string
double precision :: pi=3.1415926535897932384626433832795d0
np=np0

if (Z <= 0d0) then
	print '(''Error'',A,'': Z must be positive.'')', trim(out_string)
	print *
	stop
end if

! T(1) is the initial kinetic energy of the electron in MeV.
if (T(1) <= 0d0) then
	print '(''Error'',A,'': initial kinetic energy of the electron is zero or negative.'')', trim(out_string)
	print *
	stop
end if

! T(2) is the final kinetic energy of the electron in MeV.
if (T(2) <= 0d0 .or. T(2) > T(1)) then
	print '(''Error'',A,'': the final kinetic energy of the electron T(2) must be positive and not greater than T(1).'')', trim(out_string)
	print *
	stop
end if

! Ep0 is the energy of the bremsstrahlung photon in MeV.
if (Ep0 < 0d0 .or. Ep0 > T(1)) then
	print '(''Error'',A,'': the photon energy must be non-negative and not greater than T(1).'')', trim(out_string)
	print *
	stop
end if

if (theta_min_deg<0d0.or.theta_min_deg>18d1) then
	print '(''Error'',A,'': theta_min must be non-negative and not greater than 180.'')', trim(out_string)
	print *
	stop
end if
theta_min=theta_min_deg/18d1*pi

if (theta_max_deg(1)<0d0.or.theta_max_deg(1)>18d1.or.theta_max_deg(1)<theta_min_deg) then
	print '(''Error'',A,'': theta_max1 must be non-negative, greater than or equal to theta_min and not greater than 180.'')', trim(out_string)
	print *
	stop
end if
theta_max(1)=theta_max_deg(1)/18d1*pi

if (np(1)<0.or.np(1)>1801) then
	print '(''Error'',A,'': np1 must be non-negative and less than 1802.'')', trim(out_string)
	print *
	stop
end if
if (theta_max_deg(1)==theta_min_deg.and.np(1)>0) np(1)=1

if (theta_max_deg(2)>theta_max_deg(1)) then
	theta_max(2)=theta_max_deg(2)/18d1*pi
else
	if (np(2)/=0) print '(A)', 'Warning: np2 will be set to 0, because theta_max2 is less than or equal to theta_max1.'
	np(2)=0
	theta_max(2)=theta_max(1)
end if

if (np(2)>0) then
	npoints=np(1)+np(2)
	if (theta_max_deg(2)<=theta_max_deg(1).or.theta_max_deg(2)>18d1) then
		print '(''Error'',A,'': when np2 > 0, theta_max2 must be greater than theta_max1 and not greater than 180.'')', trim(out_string)
		print *
		stop
	end if
else if (np(2)==0) then
	npoints=np(1)
else
	print '(''Error'',A,'': np2 must be non-negative.'')', trim(out_string)
	print *
	stop
end if
if (npoints>1801) then
	print '(''Error'',A,'': np1+np2 must be less than 1802.'')', trim(out_string)
	print *
	stop
end if
np(2)=np(2)+1

if (npoints==0) return

if (np(1)>1) then
	d_theta(1)=(theta_max(1)-theta_min)/(np(1)-1)
else
	d_theta(1)=0d0
end if
do n=1,np(1)
	theta(n)=theta_min+(n-1)*d_theta(1)
	theta_deg(n)=theta(n)/pi*18d1
end do
if (np(2)>1) d_theta(2)=(theta_max(2)-theta_max(1))/(np(2)-1)
do n=np(1)+1,npoints
	theta(n)=theta_max(1)+(n-np(1))*d_theta(2)
	theta_deg(n)=theta(n)/pi*18d1
end do

return
end

function DCS_int(dcs,np,n_reg,theta,d_theta,npoints_NC,coef_NC,save_sine,deg,CS,smallAngleFraction,smallAngleFraction_final,n_smallAngleFractEndpoint)
implicit none
integer n,npoints_NC,ipoint_NC,n_start,np(2),i_reg,n_reg,npoints,n_smallAngleFractEndpoint
double precision CS,smallAngleFraction,smallAngleFraction_final
double precision DCS_int,DCS_int_all(np(1)+np(2)-1),dcs(*),coef_NC(npoints_NC,2),theta(*),d_theta(2),dcs_prev,dcs_cur,pi,pi2,factor,CS_ref
data pi/3.1415926535897932384626433832795d0/
logical save_sine,deg,init
common /DCS_int_init/ init
double precision, allocatable, save :: sine(:)
if (init) then
	if (allocated(sine)) deallocate(sine)
	init=.false.
end if
if ((.not.save_sine).or.(.not.allocated(sine))) then
	if (.not.allocated(sine)) allocate(sine(1801))
	factor=1d0
	if (deg) factor=pi/180d0
	if (n_reg==1) then
		npoints=np(1)
	else
		npoints=np(1)+np(2)-1
	end if
	do n=1,npoints-1
		sine(n)=dsin(factor*theta(n))
	end do
	if (dabs(pi-factor*theta(npoints))<1d-12) then
		sine(npoints)=0d0
	else
		sine(npoints)=dsin(factor*theta(npoints))
	end if
end if
pi2=2d0*pi
DCS_int=0d0
DCS_int_all(1)=0d0
do i_reg=2-min0(1,np(1)-1),n_reg
	! Integrate the DCS:
	if (np(i_reg)>npoints_NC-1.and.d_theta(i_reg)>0d0) then ! use the npoints_NC-point Newton-Cotes formula of order npoints_NC-1
		ipoint_NC=2
	else ! use the trapezoid rule
		ipoint_NC=0
	end if
	if (i_reg==1) then
		n_start=1
	else
		n_start=np(1)
	end if
	dcs_prev=dabs(dcs(n_start))
	do n=n_start+1,n_start+np(i_reg)-1
		dcs_cur=dabs(dcs(n))
		if (ipoint_NC>0) then ! use the npoints_NC-point Newton-Cotes formula of order npoints_NC-1
			if (ipoint_NC==2) DCS_int=DCS_int+dcs_prev*pi2*sine(n-1)*coef_NC(1,i_reg)
			DCS_int=DCS_int+dcs_cur*pi2*sine(n)*coef_NC(ipoint_NC,i_reg)
			ipoint_NC=ipoint_NC+1
			if (ipoint_NC>npoints_NC) then
				if (n_start+np(i_reg)-1-n>=10) then
					ipoint_NC=2
				else
					ipoint_NC=0
				end if
				DCS_int_all(n)=DCS_int
			else
				DCS_int_all(n)=DCS_int_all(n-1)+pi*(dcs_prev*sine(n-1)+dcs_cur*sine(n))*dabs(d_theta(i_reg))
			end if
		else ! use the trapezoid rule
			DCS_int_all(n)=DCS_int_all(n-1)+pi*(dcs_prev*sine(n-1)+dcs_cur*sine(n))*dabs(d_theta(i_reg))
			DCS_int=DCS_int_all(n)
		end if
		dcs_prev=dcs_cur
	end do
end do
if (smallAngleFraction<0d0) return
if (smallAngleFraction==0d0) then
	smallAngleFraction_final=0d0
	n_smallAngleFractEndpoint=1
	return
end if
if (smallAngleFraction==1d0.and.CS<=0d0) then
	smallAngleFraction_final=1d0
	n_smallAngleFractEndpoint=np(1)+np(2)-1
	return
end if
CS_ref=smallAngleFraction*CS
if (CS<=0d0) CS_ref=smallAngleFraction*DCS_int
do n_smallAngleFractEndpoint=1,np(1)+np(2)-1
	if (DCS_int_all(n_smallAngleFractEndpoint)>=CS_ref) exit
end do
if (n_smallAngleFractEndpoint==np(1)+np(2)) n_smallAngleFractEndpoint=np(1)+np(2)-1
smallAngleFraction_final=DCS_int_all(n_smallAngleFractEndpoint)/DCS_int
return
end

subroutine ReadTheta(angles_specified,fileID,npoints,npoints_file,ipoint_file,theta,theta_max,np,d_theta,ier,vert,kmax_init)
implicit none
logical angles_specified
integer fileID,npoints,npoints_file,ipoint_file(0:1801),np(2),headerFormat,ier,ier0,ier1,i,n,iLast,log_theta
character(1) tab,ch,ch_prev
character(256) c,output
double precision theta(1801),theta_file(0:1801),theta_max(2),d_theta(2),pi,ftemp,kmax_init,theta_min,tol_theta,theta_deg,dlog10
logical vert
data pi/3.1415926535897932384626433832795d0/
kmax_init=1d0
headerFormat=0
tab=char(9)
npoints_file=-1
vert=.false.
output='line'
ier=1
ch_prev=' '
read(fileID,'(A1)',iostat=ier0,advance='NO')ch
do while(ier0==0)
	if ((.not.vert).and.(ch==' '.or.ch==tab)) then
		ch_prev=ch
		read(fileID,'(A1)',iostat=ier0,advance='NO')ch
		cycle
	end if
	if (npoints_file==-1) then
		if (ch=='k') then
			read(fileID,'(A3)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(c)/='max') exit
			read(fileID,'(A1)',iostat=ier0,advance='NO')ch
			if (ier0/=0.or.ch/=' '.and.ch/=tab) exit
			npoints_file=0
		else if (ch=='t') then
			read(fileID,'(A4)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(c)/='heta') exit
			read(fileID,'(A1)',iostat=ier0,advance='NO')ch
			if (ier0/=0.or.ch/=' '.and.ch/=tab) exit
			vert=.true.
			output='column'
			npoints_file=0
		else
			exit
		end if
	else
		if ((.not.vert).and.ch_prev/=' '.and.ch_prev/=tab) exit
		if ((.not.vert).and.headerFormat==0) then
			if (ch/='D') then
				headerFormat=2
			else
				headerFormat=1
			end if
		end if
		if (vert) then
			read(fileID,*,iostat=ier0)ftemp
			if (ier0/=0) exit
		else if (headerFormat==2) then
			c(1:1)=ch
			c(2:25)=' '
			read(fileID,'(A24)',iostat=ier0,advance='NO')c(2:25)
			if (ier0<=0) then
				do iLast=25,2,-1
					if (c(iLast:iLast)/=' '.and.c(iLast:iLast)/=tab) exit
				end do
				do i=2,iLast-1
					if (c(i:i)==' '.or.c(i:i)==tab) then
						print '(''Error: incorrect format of the first '',A,'' of the differential cross section data file.'')', trim(output)
						print *
						stop
					end if
				end do
				ch=c(25:25)
			end if
			if (ier0>0) exit
			read(c,*,iostat=ier1)ftemp
			if (ier1/=0) exit
		else
			read(fileID,'(A9)',iostat=ier0,advance='NO')c
			if (ier0/=0.or.trim(c)/='CS[theta=') exit
			read(fileID,'(A9)',iostat=ier0,advance='NO')c
			if (ier0>0) exit
			read(c,*,iostat=ier1)ftemp
			if (ier1/=0) exit
		end if
		if (npoints_file>0.and.(ftemp<theta_file(npoints_file).or.(.not.angles_specified).and.ftemp==theta_file(npoints_file))) then
			print '(''Error in the first '',A,'' of the differential cross section data file: the sequence of angles is not increasing.'')', trim(output)
			print *
			stop
		end if
		if (ftemp<0d0.or.ftemp>18d1+1d-12) then
			print '(''Error in the first '',A,'' of the differential cross section data file: incorrect value of the angle.'')', trim(output)
			print *
			stop
		end if
		if (npoints_file==1801) then
			print '(''Error in the first '',A,'' of the differential cross section data file: the number of angles is greater than 1801.'')', trim(output)
			print *
			stop
		end if
		npoints_file=npoints_file+1
		theta_file(npoints_file)=ftemp
		if (headerFormat==1) then
			read(fileID,'(A1)',iostat=ier0,advance='NO')ch
			if (ier0/=0.or.ch/=']') exit
		end if
	end if
	if (ier0/=0) exit
	ch_prev=ch
	if (vert.and.npoints_file==0) then
		do while (ier0==0.and.(ch==' '.or.ch==tab))
			read(fileID,'(A1)',iostat=ier0,advance='NO')ch
		end do
		if (ier0/=0.or.ch/='k') exit
		read(fileID,'(A4)',iostat=ier0,advance='NO')c
		if (ier0/=0.or.trim(c)/='max=') exit
		read(fileID,*,iostat=ier0)kmax_init
		if (ier0/=0) exit
	end if
	if (.not.vert) read(fileID,'(A1)',iostat=ier0,advance='NO')ch
end do
if (npoints_file>0.and.(vert.and.ier0==-1.or.(.not.vert).and.ier0==-2.and.(headerFormat==2.or.ch_prev==']'))) then
	ier=0
else
	print '(''Error: incorrect format of the first '',A,'' of the differential cross section data file.'')', trim(output)
	print *
	stop
end if
if (ier/=0) return
theta_file(1:npoints_file)=theta_file(1:npoints_file)*(pi/18d1)
ipoint_file(0)=0
if (.not.angles_specified) then
	npoints=npoints_file
	theta(1:npoints)=theta_file(1:npoints)
	theta_min=theta(1)
	theta_max(2)=pi
	np(2)=0
	d_theta(2)=0d0
	if (npoints==1) then
		d_theta(1)=0d0
		theta_max(1)=theta(1)
		np(1)=1
	else
		d_theta(1)=theta(2)-theta(1)
		theta_max(1)=theta(2)
		np(1)=2
		do n=3,npoints
			if (dabs((theta(n)-theta(n-1))/d_theta(1)-1d0)>1d-12) exit
			theta_max(1)=theta(n)
			np(1)=n
		end do
		if (n<=npoints) then
			d_theta(2)=theta(n)-theta(n-1)
			theta_max(2)=theta(n)
			np(2)=1
			do i=n+1,npoints
				if (dabs((theta(i)-theta(i-1))/d_theta(2)-1d0)>1d-12) then
					print '(''Error in the first '',A,'' of the differential cross section data file: the number of values of the angular increment is greater than 2.'')', trim(output)
					print *
					stop
				end if
				theta_max(2)=theta(i)
				np(2)=np(2)+1
			end do
		end if
	end if
	np(2)=np(2)+1
	do n=1,npoints
		ipoint_file(n)=n
	end do
else
	do n=1,npoints
		if (theta(n)>0d0) then
			theta_deg=theta(n)/pi*18d1
			log_theta=idint(dlog10(theta_deg))
			if (theta_deg<1d0-1d-15) log_theta=log_theta-1
			if (headerFormat==1) then
				tol_theta=(0.0005d0+1d-12)*1d1**log_theta/18d1*pi
			else
				tol_theta=1d-12*1d1**log_theta/18d1*pi
			end if
		else
			tol_theta=1d-12/18d1*pi
		end if
		do i=ipoint_file(n-1)+1,npoints_file
			if (dabs(theta_file(i)-theta(n))<tol_theta) exit
		end do
		if (i>npoints_file) then
			print '(''Error: at least one of the specified angles has not been found in the first '',A,'' of the differential cross section data file.'')', trim(output)
			print *
			stop
		end if
		ipoint_file(n)=i
	end do
end if
if (vert) then
	rewind(fileID)
	read(fileID,*)
end if
return
end

SUBROUTINE INITIALIZE(dirV_bak,dirV_aux_bak,fn_V,Z_V,ion_V,r_spline,file_r_spline_bak,file_Taylor_bak,rmin,rmax,nr,tol_V,r_tol_V)
use quadruple_precision
IMPLICIT NONE
double precision ion_V,E_,E1,ZA,y,gam,ds(0:200),ds_term(200,0:200),ds2(0:200),Va(0:3,4999),de1,de_1,R_a,SCREENING_FUNCTION
double precision ZA_V,ion,factor(200),expn(200),factor_lo(200),expn_lo(200),r_spline,rmin,rmax,Q_factor,pi_,e_log10,alpha
type (quad) value_QP,value2_QP,factor_QP(200),expn_QP(200),power_QP(200),factorial_inv_QP
double precision factorial_inv,power1,power2,bp_incr,Taylor_err_tol
double precision h,log_r,v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),V_deriv_1,V_deriv_n,y2(5000)
complex*16 a(1), b(1), normFact1, normFact2
integer Z_V,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nr,k,IV,nterms_max,nTaylorCoefs,nexp
logical Q_factor_calculated,exists
common/CONST0/ pi_, e_log10, alpha, nterms_max
COMMON/CONST00/ E_,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
common/V_parms_QP/ factor_QP, expn_QP
integer nbp,nbp0,nbp00,ier,i,j,j_start,j_end,j_incr,ibp,pos
character(256) dir,fileName,dirV,dirV_bak,dirV_aux,dirV_aux_bak,fn_V,file_r_spline,file_r_spline_bak,file_Taylor,file_Taylor_bak,colName
double precision r1,r(0:5000),bp(0:5000),Q_fact_terms(0:5001),V_file,V_init,V_file0,V(5000),Vp(5000),V_appr(5000),lnV(5000)
double precision slope_opt,f_opt,delta_lnr
common/const3/ ibp,nbp,bp,V,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs1/ ds
common/TaylorCoefs2/ ds_term,ds2,Va
integer size,ftell,lineCount,Z_file,lastCoef
double precision V_ref,V_test,tol_V,r_tol_V,R_V,f,x0,f0
common/fitData/ r,lnV,i
common/DE_1_parms/ f,x0,f0

double precision bp_n(5000),Vn(5000),w_avg,ratio,fact
integer nVn,offset,nNew,nNew2,nbp_new,i_old_first
common /V_scr_nuclear/ bp_n,Vn,nVn
											logical :: test_spline=.false.
											double precision bp_test_spline(0:5000),V_test_spline(5000)

if (IV==1.and.appr==1) return ! If V_scr_0 = 0, then appr > 1
dirV=dirV_bak
dirV_aux=dirV_aux_bak
file_r_spline=file_r_spline_bak
file_Taylor=file_Taylor_bak
dir=''
! Read the executable path specified on the command line:
call getarg(0,fileName)
pos=max(index(fileName,'/',.true.),index(fileName,'\',.true.))
if (pos/=0) then ! determine the path to the executable of BREMS specified on the command line
	dir=fileName
	dir(pos+1:len_trim(fileName))=' '
end if
if (dirV(1:1)/='/'.and.dirV(1:1)/='\'.and.index(dirV,':')==0) dirV=trim(dir)//dirV
if (dirV_aux(1:1)/='/'.and.dirV_aux(1:1)/='\'.and.index(dirV_aux,':')==0) dirV_aux=trim(dir)//dirV_aux
if (trim(file_r_spline)/='') file_r_spline=trim(dirV_aux)//file_r_spline
if (trim(file_Taylor)/='') file_Taylor=trim(dirV_aux)//file_Taylor
ZA_V=Z_V*alpha
nTaylorCoefs=0
ds=0d0
ds(0)=1d0
f_opt=1d0
slope_opt=0d0
bp(0)=0d0
nbp=0
if (IV==2) then
	do i=1,nexp
		expn_QP(i)=quad(expn(i),expn_lo(i))
		factor_QP(i)=quad(factor(i),factor_lo(i))
	end do
	! Calculation of the Taylor series coefficients for the case IV=2:
	do i=1,nexp
		ds_term(i,0)=factor(i)
		power_QP(i)=quad(1d0,0d0)
	end do
	factorial_inv_QP=quad(1d100,0d0)
	do j=1,nterms_max
		factorial_inv_QP=factorial_inv_QP/j
		value_QP=quad(0d0,0d0)
		do i=1,nexp
			power_QP(i)=-power_QP(i)*expn_QP(i)
			value_QP=value_QP+factor_QP(i)*power_QP(i)
			value2_QP=factor_QP(i)*power_QP(i)*factorial_inv_QP*quad(1d-100,0d0)
			ds_term(i,j)=value2_QP%hi
		end do
		value_QP=value_QP*factorial_inv_QP*quad(1d-100,0d0)
		ds(j)=value_QP%hi
	end do
	if (appr==1) return
	if (Taylor/=0) nTaylorCoefs=nterms_max
end if
if ((IV==1.or.IV==2).and.appr==2) then
	bp(1)=rmin
	delta_lnr=dlog(rmax/rmin)/(nr-1)
	do i=2,nr-1
		bp(i)=rmin*dexp((i-1)*delta_lnr)
	end do
	bp(nr)=rmax
	if (IV==2) then
		do i=1,nr
			value_QP=quad(0d0,0d0)
			do j=1,nexp
				value_QP=value_QP+factor_QP(j)*exp(-expn_QP(j)*bp(i))
			end do
			V(i)=value_QP%hi
			lnV(i)=dlog(V(i))
		end do
	else ! IV = 1
		do i=1,nr
			V(i)=1d0
			lnV(i)=0d0
		end do
	end if
	nbp=nr
else ! IV>=3.or.appr==3.or.appr==4
	! Construct the name of the file with the V(r) data:
	if (len_trim(fn_V)>0) then
		fileName=fn_V
	else
		if (Z_V<10) then
			write(fileName,'(I1,''.txt'')') Z_V
		else if (Z_V<100) then
			write(fileName,'(I2,''.txt'')') Z_V
		else
			write(fileName,'(I3,''.txt'')') Z_V
		end if
		fileName=trim(dirV)//fileName
	end if
	! Read the V(r) data:
	inquire(file=fileName,exist=exists)
	if (.not.exists) then
		print '(''Error in subroutine INITIALIZE: missing V(r) data file "'',A,''".'')',trim(fileName)
		print *
		stop
	end if
	open(10,file=fileName)
	ier=0
	V_init=0d0
	read(10,*,iostat=ier) colName
	if (ier==0.and.trim(colName)/='r'.and.trim(colName)/='R') rewind(10)
	do while(ier==0)
		if ((IV==1.or.IV==2).and.appr<4) then
			read(10,*,iostat=ier) r1
		else
			read(10,*,iostat=ier) r1, V_file
		end if
		if (ier/=0) exit
		if (r1<=0d0) then
			print '(''Error in subroutine INITIALIZE: a zero or negative value of r has been found in the V(r) data file "'',A,''".'')',trim(fileName)
			print *
			stop
		end if
		if (IV>=3.or.appr==4) then
			if (nbp==0) V_init=V_file
			if (V_init<=0d0) V_file=-V_file*r1/ZA_V
			if (ion_V/=1d0) then
				V_file=(V_file-ion_V)/(1d0-ion_V)
			else
				V_file=1d0
			end if
			if (nbp==0) then
				V_file0=V_file
			else if (V_file*V_file0<=0d0) then
				exit
			end if
		end if
		if (nbp==5000) then
			print '(''Error in subroutine INITIALIZE: the number of breakpoints in the table of V values exceeds 5000. The error detected in the V(r) data file "'',A,''".'')',trim(fileName)
			print *
			stop
		end if
		nbp=nbp+1
		bp(nbp)=r1
		if (IV==2) then
			value_QP=quad(0d0,0d0)
			do j=1,nexp
				value_QP=value_QP+factor_QP(j)*exp(-expn_QP(j)*quad(r1,0d0))
			end do
			if (appr<4) then
				V(nbp)=value_QP%hi
			else ! appr = 4
				V_appr(nbp)=value_QP%hi
			end if
		else if (IV==1) then
			if (appr<4) then
				V(nbp)=1d0
			else ! appr = 4
				V_appr(nbp)=1d0
			end if
		else
			V(nbp)=V_file
		end if
		lnV(nbp)=dlog(V(nbp))
	end do
	if ((IV>=3.or.appr==4).and.V_file*V_file0>0d0.and.ier/=-1) then
		print '(''An error occurred in subroutine INITIALIZE while reading the V(r) data file "'',A,''".'')',trim(fileName)
		print *
		stop
	end if
	if (nbp<21) then
		print '(''Error in subroutine INITIALIZE: the number of breakpoints in the table of V values is less than 21. The error detected in the V(r) data file "'',A,''".'')',trim(fileName)
		print *
		stop
	end if
	close(10)
end if
nbp00=nbp
r=bp
if (IV>=3.or.IV==2.and.appr==4) call FitLinear(nbp,f_opt,slope_opt)
if ((IV==1.or.IV==2).and.appr==4) then
	if (IV==2) then
		nbp=nbp+10
		V(1:nbp)=V_appr(1:nbp)
		do i=1,nbp
			lnV(i)=dlog(V(i))
		end do
	else ! IV = 1
		V(1:nbp)=1d0
		lnV(1:nbp)=0d0
	end if
	nbp0=nbp
	if (bp(nbp)<0.99d0*rmax) then
		nbp=nbp0+idnint((rmax/bp(nbp0)-1d0)*nbp0)
		if (nbp<nbp0) then
			print '(''Error in subroutine INITIALIZE: the number of radial breakpoints is too large.'')'
			print *
			stop
		end if
		if (nbp>5000) nbp=5000
		if (nbp>nbp0) then
			if (nbp>nbp0+100) nbp=nbp0+100
			bp_incr=(rmax-bp(nbp0))/(nbp-nbp0)
			do i=nbp0+1,nbp
				bp(i)=bp(nbp0)+(i-nbp0)*bp_incr
				r(i)=bp(i)
				if (IV==2) then
					value_QP=quad(0d0,0d0)
					do j=1,nexp
						value_QP=value_QP+factor_QP(j)*exp(-expn_QP(j)*bp(i))
					end do
					V(i)=value_QP%hi
					lnV(i)=dlog(V(i))
				else ! IV = 1
					V(i)=1d0
					lnV(i)=0d0
				end if
			end do
		end if
	end if
end if
if (IV>=3.and.Taylor/=0) then
	if (trim(file_Taylor)=='') then
		print '(''Error in subroutine INITIALIZE: parameter "file_Taylor" is equal to an empty string.'')'
		print *
		stop
	end if
	inquire(FILE=file_Taylor, EXIST=exists)
	if (exists) then
		open(11,file=file_Taylor,position='APPEND')
		size=ftell(11)
		close(11)
		if (size==0) exists=.false.
	end if
	if (.not.exists) then
		print '(''Error in subroutine INITIALIZE: the file "'',A,''" does not exist or is empty.'')', trim(file_Taylor)
		print *
		stop
	end if
	open(11,file=file_Taylor)
	ier=0
	Z_file=0
	lineCount=0
	read(11,*,iostat=ier) ! skip the header line
	do while(ier==0.and.Z_file/=Z_V)
		lineCount=lineCount+1
		read(11,*,iostat=ier) Z_file,r_spline,V_ref,nTaylorCoefs
	end do
	if (ier>0.or.ier<0.and.Z_file==Z_V) then
		print '(''An input error occurred in subroutine INITIALIZE while reading the file "'',A,''".'')', trim(file_Taylor)
		print *
		stop
	else if (Z_file/=Z_V) then
		print '(''Error in subroutine INITIALIZE: the specified value of Z (or Z_V) was not found in the file "'',A,''".'')', trim(file_Taylor)
		print *
		stop
	else if (nTaylorCoefs<nterms_max) then
		print '(''Error in subroutine INITIALIZE: the number of the Taylor coefficients specified in the file "'',A,''" is too small.'')', trim(file_Taylor)
		print *
		stop
	end if
	rewind(11)
	do i=1,lineCount
		read(11,*,iostat=ier)
		if (ier/=0) then
			print '(''An input error occurred in subroutine INITIALIZE while reading the file "'',A,''".'')', trim(file_Taylor)
			print *
			stop
		end if
	end do
	read(11,*,iostat=ier) Z_file,r_spline,V_ref,nTaylorCoefs,(ds(i),i=0,nterms_max)
	if (ier/=0) then
		print '(''An input error occurred in subroutine INITIALIZE while reading the file "'',A,''".'')', trim(file_Taylor)
		print *
		stop
	end if
	close(11)
	do i=nterms_max,1,-1
		if (ds(i)/=0d0) exit
	end do
	nTaylorCoefs=i
	if (nTaylorCoefs==0) then
		print '(''Error in subroutine INITIALIZE: the Taylor coefficients specified in the file "'',A,''" are zero.'')', trim(file_Taylor)
		print *
		stop
	end if
end if
if (((IV==1.or.IV==2).and.appr>=3.or.IV>=3.and.Taylor==0).and.r_spline<0d0) then
	if (trim(file_r_spline)=='') then
		if (trim(file_Taylor)=='') then
			print '(''Error in subroutine INITIALIZE: parameters "file_r_spline" and "file_Taylor" are equal to an empty string.'')'
			print *
			stop
		end if
		file_r_spline=file_Taylor
	end if
	inquire(FILE=file_r_spline, EXIST=exists)
	if (exists) then
		open(11,file=file_r_spline,position='APPEND')
		size=ftell(11)
		close(11)
		if (size==0) exists=.false.
	end if
	if (.not.exists) then
		print '(''Error in subroutine INITIALIZE: the file "'',A,''" does not exist or is empty.'')', trim(file_r_spline)
		print *
		stop
	end if
	open(11,file=file_r_spline)
	ier=0
	Z_file=0
	read(11,*,iostat=ier) colName
	if (ier==0) then
		if (trim(colName)/='Z'.and.trim(colName)/='z') rewind(11)
		do while(ier==0.and.Z_file/=Z_V)
			read(11,*,iostat=ier) Z_file,r_spline
		end do
	end if
	if (ier>0.or.ier<0.and.Z_file==Z_V) then
		print '(''An input error occurred in subroutine INITIALIZE while reading the file "'',A,''".'')', trim(file_r_spline)
		print *
		stop
	else if (Z_file/=Z_V) then
		print '(''Error in subroutine INITIALIZE: the specified value of Z (or Z_V) was not found in the file "'',A,''".'')', trim(file_r_spline)
		print *
		stop
	end if
	close(11)
end if
if (IV>=3.or.appr>=3) then
	if (r_spline==0d0) r_spline=bp(1)
	do i=1,nbp00
		if (r_spline/bp(i)-1d0<1d-14) exit
	end do
	j=i-1
	nbp00=nbp00-j
	nbp0=nbp0-j
	nbp=nbp-j
	if (nbp00<21) then
		print '(''Error in subroutine INITIALIZE: after removing the radial breakpoints that are less than r_spline, the number of breakpoints remaining in the table of V values is less than 21. The error detected in the V(r) data file "'',A,''".'')',trim(fileName)
		print *
		stop
	end if
	if (IV>=3.and.Taylor/=0.and.r_spline/bp(i)-1d0<-1d-14) then
		print '(''Error in subroutine INITIALIZE: the reference coordinate specified in the file "'',A,''" is not equal to any of the radial breakpoints specified in the table of V values.'')', trim(file_Taylor)
		print *
		stop
	end if
	if (j>0) then
		do i=1,nbp
			bp(i)=bp(i+j)
			V(i)=V(i+j)
			lnV(i)=lnV(i+j)
			r(i)=r(i+j)
		end do
	end if
	if (IV>=3) then
		expn(1)=-lnV(1)/bp(1)
	else if (IV==1) then
		expn(1)=0d0
	end if
end if
if (Taylor/=0) then
	if (IV==2) then
		r_spline=bp(1)
		V_ref=V(1)
		Taylor_err_tol=2d-13
	else
		Taylor_err_tol=1d-14
	end if
	V_test=ds(0)
	power1=1d0
	lastCoef=nTaylorCoefs
	do i=1,nTaylorCoefs
		power1=power1*r_spline
		V_test=V_test+ds(i)*power1
		if (dabs(V_test/V_ref-1d0)>Taylor_err_tol) lastCoef=i
	end do
	if (lastCoef==nTaylorCoefs) then
		print '(A,1pE8.1)', 'Error in subroutine INITIALIZE: the relative error of the Taylor series expansion of the screening function at the first radial breakpoint is greater than', Taylor_err_tol
		print *
		stop
	end if
	nTaylorCoefs=lastCoef+1
	if (IV>=3) then
		print '(''Relative deviation of the screening function at the first radial breakpoint from the reference value specified in the file "'',A,''":'',1pE15.7)', trim(file_Taylor), V(1)/V_ref-1d0
		print *
		ds(1)=ds(1)+(V(1)-V_ref)/bp(1)
	end if
	V_deriv_1=ds(1)
	power1=1d0
	do i=2,nterms_max
		power1=power1*r_spline
		V_deriv_1=V_deriv_1+ds(i)*power1*i
	end do
else if (IV==2) then
	value_QP=quad(0d0,0d0)
	do j=1,nexp
		value_QP=value_QP-expn_QP(j)*factor_QP(j)*exp(-expn_QP(j)*r(1))
	end do
	V_deriv_1=value_QP%hi
else if (IV==1) then
	V_deriv_1=0d0
else if (expInterp==1) then ! IV=3, exponential interpolation at r < bp(1)
	ds(0)=1d0
	factorial_inv=1d100
	power1=1d0
	do j=1,nterms_max
		factorial_inv=factorial_inv/j
		power1=-power1*expn(1)
		ds(j)=power1*factorial_inv*1d-100
	end do
	V_deriv_1=-expn(1)*V(1)
else ! IV=3, linear interpolation at r < bp(1)
	if (nVn==0) then
		ds(0)=V_scr_0
	else
		ds(0)=1d0
	end if
	ds(1)=(V(1)-ds(0))/bp(1)
	do j=2,nterms_max
		ds(j)=0d0
	end do
	V_deriv_1=ds(1)
end if
if (IV>=3.or.expExtrap/=0) then
	if (IV==2) call FitLinear(nbp,f_opt,slope_opt)
	ds2(0)=1d0
	factorial_inv=1d100
	power2=1d0
	do j=1,nterms_max
		factorial_inv=factorial_inv/j
		power2=power2*slope_opt
		ds2(j)=power2*factorial_inv*1d-100
	end do
	V_deriv_n=slope_opt*V(nbp)
else if (IV==2) then
	value_QP=quad(0d0,0d0)
	do j=1,nexp
		value_QP=value_QP-expn_QP(j)*factor_QP(j)*exp(-expn_QP(j)*r(nbp))
	end do
	V_deriv_n=value_QP%hi
else ! IV = 1
	V_deriv_n=0d0
end if

call spl(bp(1),V(1),nbp,V_deriv_1,V_deriv_n,y2)
do i=1,nbp-1
	h=bp(i+1)-bp(i)
	a1(i)=(V(i+1)-V(i))/h-(y2(i+1)+2d0*y2(i))*h/6d0
	a2(i)=0.5d0*y2(i)
	a3(i)=(y2(i+1)-y2(i))/(6d0*h)
	v0(i)=V(i)-a1(i)*bp(i)+a2(i)*bp(i)**2-a3(i)*bp(i)**3
	v1(i)=a1(i)-a2(i)*bp(i)+a3(i)*bp(i)**2
	v2(i)=0.5d0*(a2(i)-a3(i)*bp(i))
	v3(i)=a3(i)/3d0
	Va(0,i)=V(i)
	Va(1,i)=a1(i)
	Va(2,i)=a2(i)
	Va(3,i)=a3(i)
end do

if (tol_V<1d0.and.IV/=1.and.ion==0d0) r_tol_V=R_V(tol_V)

if (nVn>0.and.V_scr_0==0) then ! Insert nuclear grid points
	do i=1,nbp
		if (bp(i)>bp_n(nVn)) exit
	end do
	if (i<=nbp) then
		if (bp(i)-bp_n(nVn)<0.1d0*(bp_n(nVn)-bp_n(nVn-1))) i=i+1
	end if
	if (i>nbp) then
		print '(A)', 'Error in subroutine INITIALIZE: the endpoint of the electron radial grid is less than the endpoint of the nuclear radial grid.'
		print *
		stop
	end if
	i_old_first=i
	offset=nVn-i_old_first+1
	nNew=nVn
	nNew2=0
	if (i_old_first==1) then
		w_avg=0.5d0*(dlog(bp_n(nVn)/bp_n(nVn-1))+dlog(bp(2)/bp(1)))
		nNew2=int(dlog(bp(2)/bp_n(nVn-1))/w_avg)-3
		if (nNew2<0) nNew2=0
	end if
	nbp_new=nbp+offset+nNew2
	if (nbp_new>5000) then
		print '(A)', 'Error in subroutine INITIALIZE: the number of breakpoints in the table of V values exceeds 5000.'
		print *
		stop
	end if
	if (nNew2>0) then
		nNew=nVn+nNew2
		offset=nNew
		ratio=dlog((bp(2)/bp(1))/(bp_n(nVn)/bp_n(nVn-1)))/(2*(nNew2+2))
		fact=dlog(bp_n(nVn)/bp_n(nVn-1))
		do j=1,nNew2
			bp_n(nVn+j)=bp_n(nVn-1)*dexp((j+1)*(fact+j*ratio))
		end do
		bp_n(nNew+1)=bp_n(nVn-1)*dexp((j+1)*(fact+j*ratio))
		ratio=(bp(1)-bp_n(nVn))/(bp_n(nNew+1)-bp_n(nVn))
		if (dabs(ratio-1d0)>1d-12) then
			do j=1,nNew2
				bp_n(nVn+j)=bp_n(nVn)+ratio*(bp_n(nVn+j)-bp_n(nVn))
			end do
			bp_n(nNew+1)=bp(1)
		end if
	end if
	V_scr_0=1
	ibp=1
	do i=1,nNew
		if (ibp<=nbp) then
			do while(bp(ibp)<=bp_n(i)*(1d0-1d-14))
				ibp=ibp+1
				if (ibp>nbp) exit
			end do
		end if
		Vp(i)=(SCREENING_FUNCTION(bp_n(i))-ion)/(1d0-ion)
	end do
	V_scr_0=0
	if (offset>0) then
		j_start=nbp
		j_end=i_old_first
		j_incr=-1
	else if (offset<0) then
		j_start=i_old_first
		j_end=nbp
		j_incr=1
	end if
	if (offset/=0) then
		do j=j_start,j_end,j_incr
			bp(j+offset)=bp(j)
			V(j+offset)=V(j)
			lnV(j+offset)=lnV(j)
			a1(j+offset)=a1(j)
			a2(j+offset)=a2(j)
			a3(j+offset)=a3(j)
			v0(j+offset)=v0(j)
			v1(j+offset)=v1(j)
			v2(j+offset)=v2(j)
			v3(j+offset)=v3(j)
			Va(0:3,j+offset)=Va(0:3,j)
		end do
	end if
	nbp=nbp_new
	do i=nNew+1,nbp
		Vp(i)=V(i)
	end do
	bp(1:nNew)=bp_n(1:nNew)
	call spl(bp(1),Vp(1),nbp,(Vp(1)-1d0)/bp(1),V_deriv_n,y2)
	do i=1,nbp-1
		h=bp(i+1)-bp(i)
		a1(i)=(Vp(i+1)-Vp(i))/h-(y2(i+1)+2d0*y2(i))*h/6d0
		a2(i)=0.5d0*y2(i)
		a3(i)=(y2(i+1)-y2(i))/(6d0*h)
	end do
	call spl(bp(1),Vn(1),nVn,(Vn(1)+1d0)/bp(1),0d0,y2)
	do i=1,nbp-1
		h=bp(i+1)-bp(i)
		if (i<nVn) then
			V(i)=Vp(i)+Vn(i)/(1d0-ion)
			a1(i)=a1(i)+((Vn(i+1)-Vn(i))/h-(y2(i+1)+2d0*y2(i))*h/6d0)/(1d0-ion)
			a2(i)=a2(i)+0.5d0*y2(i)/(1d0-ion)
			a3(i)=a3(i)+(y2(i+1)-y2(i))/(6d0*h)/(1d0-ion)
		else
			V(i)=Vp(i)
		end if
		if (V(i)>0d0) then
			lnV(i)=dlog(V(i))
		else
			lnV(i)=0d0
		end if
		v0(i)=V(i)-a1(i)*bp(i)+a2(i)*bp(i)**2-a3(i)*bp(i)**3
		v1(i)=a1(i)-a2(i)*bp(i)+a3(i)*bp(i)**2
		v2(i)=0.5d0*(a2(i)-a3(i)*bp(i))
		v3(i)=a3(i)/3d0
		Va(0,i)=V(i)
		Va(1,i)=a1(i)
		Va(2,i)=a2(i)
		Va(3,i)=a3(i)
	end do
	V(nbp)=Vp(nbp)
	lnV(nbp)=dlog(V(nbp))
	ds(0)=-ion/(1d0-ion)
	ds(1)=(V(1)-ds(0))/bp(1)
											if (test_spline) then
												bp_test_spline(1)=1d-5
												delta_lnr=dlog(1d10)/(nbp-1)
												do i=2,nbp-1
													bp_test_spline(i)=1d-5*dexp((i-1)*delta_lnr)
												end do
												bp_test_spline(nbp)=1d5
												ibp=1
												do i=1,nbp
													if (ibp<=nbp) then
														do while(bp(ibp)<=bp_test_spline(i)*(1d0-1d-14))
															ibp=ibp+1
															if (ibp>nbp) exit
														end do
													end if
													V_test_spline(i)=SCREENING_FUNCTION(bp_test_spline(i))
												end do
											end if
end if

Q_fact_terms=0d0
if (IV==2.and.expExtrap==0) then
	value_QP=quad(0d0,0d0)
	do j=1,nexp
		value2_QP=expn_QP(j)*bp(nbp)
		if (factor(j)/=0d0) value_QP=value_QP+factor_QP(j)*de1(value2_QP%hi)
	end do
	Q_fact_terms(nbp)=value_QP%hi
else if (slope_opt<0d0) then
	f=f_opt
	x0=-slope_opt*bp(nbp)
	f0=V(nbp)
	Q_fact_terms(nbp)=de_1(x0) ! Q(bp(nbp))/(-y)
else
	Q_fact_terms(nbp)=-f_opt*dlog(bp(nbp))
end if
log_r=dlog(bp(nbp))
do i=nbp-1,1,-1
	h=bp(i+1)-bp(i)
	Q_fact_terms(i+1)=Q_fact_terms(i+1)+v0(i)*log_r+v1(i)*h+v2(i)*h*h+v3(i)*h**3
	log_r=dlog(bp(i))
	Q_fact_terms(i)=Q_fact_terms(i+1)-v0(i)*log_r ! Q(bp(i))/(-y)
end do
if (IV==2.and.V_scr_0==1) then
	value_QP=quad(Q_fact_terms(1),0d0)
	do j=1,nexp
		value2_QP=expn_QP(j)*bp(1)
		if (factor(j)/=0d0) value_QP=value_QP-factor_QP(j)*de1(value2_QP%hi)
	end do
	Q_fact_terms(1)=value_QP%hi
else if (expInterp==1.and.V_scr_0==1) then ! exponential interpolation near r = 0
	if (expn(1)>0d0) then
		Q_fact_terms(1)=Q_fact_terms(1)-de1(expn(1)*bp(1))
	else
		Q_fact_terms(1)=Q_fact_terms(1)+dlog(bp(1))
	end if
else ! linear interpolation near r = 0
	Q_fact_terms(1)=Q_fact_terms(1)+ds(0)*dlog(bp(1))+ds(1)*bp(1)
end if
return
end

subroutine FitLinear(nbp,f_opt,slope_opt)
implicit none
double precision f_opt,slope_opt,r(0:5000),lnV(5000),sumXY,sumX2,slope,SSE,SSE_min
integer nbp,i,j,i_opt
common/fitData/ r,lnV,i
SSE_min=0d0
do i=nbp-10,nbp-20,-1
	sumXY=0d0
	sumX2=0d0
	do j=i+1,i+10
		sumXY=sumXY+(r(j)-r(i))*(lnV(j)-lnV(i))
		sumX2=sumX2+(r(j)-r(i))**2
	end do
	slope=sumXY/sumX2
	SSE=0d0
	do j=i+1,i+10
		SSE=SSE+(lnV(i)+slope*(r(j)-r(i))-lnV(j))**2
	end do
	if (SSE_min==0d0.or.SSE<SSE_min) then
		SSE_min=SSE
		i_opt=i
		slope_opt=slope
	end if
end do
nbp=i_opt
f_opt=dexp(lnV(nbp)-slope_opt*r(nbp))
return
end

FUNCTION SCREENING_FUNCTION(R)
use quadruple_precision
IMPLICIT NONE
double precision R, E_,E1,ZA,y,gam,SCREENING_FUNCTION
complex*16 a(1), b(1), normFact1, normFact2
double precision ion, factor(200), expn(200), factor_lo(200), expn_lo(200), Q_factor, power, exp_fact(200), R_a
type (quad) factor_QP(200),expn_QP(200),exp_fact_QP,value_QP
logical Q_factor_calculated
integer V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,k,IV,i,j,nTaylorCoefs,nexp
COMMON/CONST00/ E_,E1,k, IV, ZA, a,b, y,gam, normFact1,normFact2, R_a
common/const2/ ion,factor,expn,factor_lo,expn_lo,Q_factor,Q_factor_calculated,V_scr_0,V_parms,Taylor,expInterp,expExtrap,appr,nTaylorCoefs,nexp
common/V_parms_QP/ factor_QP, expn_QP
integer ibp,nbp
double precision bp(0:5000),V(5000),v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt,Q_fact_terms(0:5001),x,ds(0:200)
common/const3/ ibp,nbp,bp,V,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
common/TaylorCoefs1/ ds
common/exp_fact_power_series2/exp_fact
if (R_a>0d0.and.R>(1d0+1d-14)*R_a) then
	SCREENING_FUNCTION=0d0
	return
end if
if (IV==1.and.appr==1) then
	SCREENING_FUNCTION=1d0
else if (IV==2.and.appr==1) then ! exact interaction potential
	value_QP=quad(0d0,0d0)
	do j=1,nexp
		exp_fact_QP=exp(-expn_QP(j)*R)
		value_QP=value_QP+factor_QP(j)*exp_fact_QP
		exp_fact(j)=exp_fact_QP%hi
	end do
	SCREENING_FUNCTION=value_QP%hi
else
	i=ibp
	do while(i>1.and.R<bp(i-1))
		i=i-1
	end do
	if (i==1) then
		if (V_scr_0==0) then ! linear interpolation near r = 0
			SCREENING_FUNCTION=ds(0)+ds(1)*R
		else if (Taylor/=0) then ! Taylor series expansion near r = 0
			SCREENING_FUNCTION=ds(0)
			power=1d0
			do j=1,nTaylorCoefs
				power=power*R
				SCREENING_FUNCTION=SCREENING_FUNCTION+ds(j)*power
			end do
		else if (IV==2) then ! appr = 2, 3, or 4
			value_QP=quad(0d0,0d0)
			do j=1,nexp
				exp_fact_QP=exp(-expn_QP(j)*R)
				value_QP=value_QP+factor_QP(j)*exp_fact_QP
				exp_fact(j)=exp_fact_QP%hi
			end do
			SCREENING_FUNCTION=value_QP%hi
		else if (expInterp==1) then ! exponential interpolation near r = 0
			SCREENING_FUNCTION=dexp(-expn(1)*R)
		else ! linear interpolation near r = 0
			SCREENING_FUNCTION=ds(0)+ds(1)*R
		end if
	else if (i<=nbp) then ! cubic spline interpolation range
		i=i-1
		x=R-bp(i)
		SCREENING_FUNCTION=V(i)+a1(i)*x+a2(i)*x*x+a3(i)*x**3
	else if (IV==1) then
		SCREENING_FUNCTION=1d0
	else if (IV==2.and.expExtrap==0) then ! appr = 2, 3, or 4
		value_QP=quad(0d0,0d0)
		do j=1,nexp
			exp_fact_QP=exp(-expn_QP(j)*R)
			value_QP=value_QP+factor_QP(j)*exp_fact_QP
			exp_fact(j)=exp_fact_QP%hi
		end do
		SCREENING_FUNCTION=value_QP%hi
	else ! exponential extrapolation to large r
		SCREENING_FUNCTION=V(nbp)*dexp(slope_opt*(R-bp(nbp)))
!		SCREENING_FUNCTION=f_opt*dexp(slope_opt*R)
	end if
end if
if (IV/=1.and.ion/=0d0) SCREENING_FUNCTION=SCREENING_FUNCTION*(1d0-ion)+ion
return
END

function R_V(V)
implicit none
double precision R_V,V,r1,r2,SCREENING_FUNCTION
integer ibp,nbp
double precision bp(0:5000),V_array(5000),v0(4999),v1(4999),v2(4999),v3(4999),a1(4999),a2(4999),a3(4999),slope_opt,f_opt,Q_fact_terms(0:5001)
common/const3/ ibp,nbp,bp,V_array,v0,v1,v2,v3,a1,a2,a3,slope_opt,f_opt,Q_fact_terms
R_V=0d0
if (V>=1d0) return
r1=0d0
r2=1d0
ibp=nbp+1
do while (SCREENING_FUNCTION(r2)>V)
	r1=r2
	r2=2d0*r2
	ibp=nbp+1
end do
do while (r2/r1-1d0>1d-12)
	R_V=0.5d0*(r1+r2)
	ibp=nbp+1
	if (SCREENING_FUNCTION(R_V)>V) then
		r1=R_V
	else
		r2=R_V
	end if
end do
return
end

function DE_1(x)
implicit none
external DEint
double precision DE_1,x,x0,f,f0,DE1,DEint,abserr
integer :: neval,ier,last,limit=10000,lenw=40000
integer, allocatable, save :: iwork(:)
double precision, allocatable, save :: work(:)
common/DE_1_parms/f,x0,f0
if (x<x0.or.dexp(-x)/x>1d-200) then
	DE_1=DE1(x)
	if (DE_1/=0d0) DE_1=f*DE_1
	return
end if
if (.not.allocated(iwork)) allocate(iwork(limit),work(lenw))
call dqagi(DEint,x-x0,1,0d0,1d-13,DE_1,abserr,neval,ier,limit,lenw,last,iwork,work)
if (ier/=0) then
	print '(''Error during calculation of the exponential integral (subroutine DQAGI returned error code '',I2,'').'')', ier
	print *
	stop
end if
if (DE_1/=0d0) DE_1=f0*DE_1
return
end

function DEint(x)
implicit none
double precision DEint,x,f,x0,f0
common/DE_1_parms/f,x0,f0
DEint=dexp(-x)/(x+x0)
return
end

subroutine Read_S_int(program_version_n,program_timestamp_n,program_version_a,program_timestamp_a,S_int_timestamp,Z,E,Ep,IV,ion,nuclear_model,Rn,Kmin,Kmax,isAbs_K,k2_used,kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,maxRelErr,&
	delta,delta_test,delta_range,A,A_test,A_range,r_original,r,Q,S1,S2,defined1,defined2,nIntegrals_missing,R_atom_prev,R_atom_delta_prev,ver,testRun,asymp,numericalIntegralsOnly,errorsAvailable,S1_test,S2_test,S1_err,S2_err,prefix,suffix,mode,&
	first,last,iS1_lmin,iS1_lmax,pos1,iS2_lmin,iS2_lmax,pos2,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS1,nS2,nIntegrals,index_min_max,S_min_max,error_min_max,n_,sz,&
	nFiles,kmax1_file_all,kmax2_file_all,lmax_file_all,tm_n,tm_a,tm_t,ier,err_Z,err_E,err_Ep,err_IV,err_R,err_ion,err_nucl,err_Rn,init,&
	Z_file,T,Ep0,IV0,ion_file,nterms_max,nterms_max_J,Jtest_interval,Jtest_period,nmult_ratio,nterms3_max,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints,method,pr_Bessel,&
	tol_A_init,tol_delta_max,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,j_QP,Q_last_init,iTestRun,ndp,n_digits,tol_test_a,maxRelErr_a,&
	version,Kmin_file,Kmax_file,isAbs_K_file,k2_breakpoint_file,nk2_bp_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
	l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,&
	V_parms,appr,nexp,factor,expn,nbp,rmin,rmax,V_scr_0,nuclear_model_file,mass,Rn_file,lred_Rn_thr,Rn_max,Rc,Rn_grid)
! Reads the values of the phase shifts and the S integrals from files.
! When isAbs_K(n) is .true., kmin[n] must be equal to -Kmax(n), otherwise it must be equal to Kmin(n).
! If nIntegrals = 0, then only the phase shifts will be read.
! If maxRelErr > 0, then all S integrals with relative uncertainties greater than maxRelErr will be set to zero.
! If mode = 1, then the files with '+' appended to the end of the file name will be loaded in addition to the files with original names (without '+').
! If mode = 2, then only the files with '+' appended to the end of the original file name will be loaded.
! If mode = 0, then only the files with the original filenames (without '+' at the end) will be loaded.
! In the case of multiple input files, the returned value of "ver" is the minimum version number (non-negative),
! "testRun" is .true. only when all the files contain the test numerical integrals,
! "asymp" is .true. only when the wave functions attained the asymptotic form in all the files,
! "numericalIntegralsOnly" is .false. only when all the files contain the total integrals (from 0 to infinity),
! "errorsAvailable" is .true. only when all the files contain the data needed for estimating the uncertainties of the S integrals.
implicit none
integer program_version_n,program_version_a
integer(8) program_timestamp_n,program_timestamp_a,S_int_timestamp
integer sz, nFormats, nEntriesMin
integer mode,plus,i,j,iZ,k,l,n,size_correct00,size_correct0,size_correct(4),size,m,k1,k2,ftell,iFormat,first,last,nFiles,icalc,icalc_max,nHalfPi0,nHalfPi
character(256) prefix,suffix,suffix2,fileName0,FileNameRoot
character(512) fileName
double precision Z,E(2),Ep,R_atom_prev,R_atom_delta_prev,ion,Rn,maxRelErr,delta(2,-sz:sz),delta_test(2,-sz:sz),delta_range(2,-sz:sz),A(2,-sz:sz),A_test(2,-sz:sz),A_range(2,-sz:sz)
double precision factor0(0:2*sz),factor02(3),delta1(3),delta2(3),diff_abs,S,signFactor
double precision r_original,r,Q(2),val(4),val_abs,error,relErr,tol_delta_max,tm_n,tm_a,tm_t,tm_n_cur,tm_a_cur,tm_t_cur,emc2,E1,p,pi
integer nuclear_model,Kmin(2),Kmax(2),kmin1,kmin2,lmin_1,lmax_1,lmin_2,lmax_2,ibp,&
	l_interp1,l_step_incr,l_step_max,l_k2_thr,laa(sz+1),nbp_l,S12_lmin(2),S12_lmax(2),pos12_start(2),&
	nS1,nS2,nIntegrals,nIntegrals_missing,ier,ier1,ier2,ier3,ier4,ier5,ier6,version_abs,n_
logical k2_used(-sz:sz),is_bp(0:sz)
integer Kmin_file(2),Kmax_file(2),Kmax_file_0(2),kmin1_file,kmin1_file_0,kmin2_file,kmin2_file_0,lmin_file,lmax_file,lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file,&
	l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,laa_file(sz+1),nbp_l_file,nS1_file,nS2_file,nIntegrals_file,ier_file,k2_breakpoint_file(sz),nk2_bp_file,ik2_bp_file
logical k2_used_file(-sz:sz),is_bp_file(0:sz)
logical factorsCalculated,init
integer nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min,pos
double precision S1(nS1), S2(nS2), S1_envelope(0:sz), S2_envelope(0:sz)
double precision S1_test(nS1), S2_test(nS2)
double precision S1_err(nS1), S2_err(nS2)
double precision S_min_max(2,2) ! first index - S1 or S2, second index - min or max
integer index_min_max(2,2,3) ! first index - S1 or S2, second index - min or max, third index - k1, k2 or l
double precision error_min_max(2,2) ! errors of the minimum and maximum integrals (first index - S1 or S2, second index - min or max)
integer iS1_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS1_lmax(kmin1:Kmax(1),kmin2:Kmax(2)),pos1(kmin1:Kmax(1),kmin2:Kmax(2))
integer iS2_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS2_lmax(kmin1:Kmax(1),kmin2:Kmax(2)),pos2(kmin1:Kmax(1),kmin2:Kmax(2))
logical isAbs_K(2),isAbs_K_file(2),exists,op,r_available,testRun,asymp,versionDefined,numericalIntegralsOnly,errorsAvailable,found
integer, allocatable :: iS1_lmin_file(:,:),iS2_lmin_file(:,:),iS1_lmax_file(:,:),iS2_lmax_file(:,:),pos1_file(:,:),pos2_file(:,:)
integer(1) defined1(*),defined2(*)
integer(2) version_max,ver,version,nEntries,startEntry
double precision Z_file,err_Z,T(2),err_E,Ep0,ion_file,err_Ep,err_R,err_ion,err_Rn,nmult_ratio,pr_transition,step_init,pr_incr_init,r_incr_max_init,pr_Bessel,&
	tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init,R_atom,R_atom_delta,r0_Kmax_p_min,tol_V,delta_V_max_init,Q_last_init,tol_test_a,maxRelErr_a,&
	factor(200),expn(200),rmin,rmax,mass,Rn_file,lred_Rn_thr,Rn_max,Rc
integer IV,IV0,err_IV,err_nucl,nterms_max,nterms_max_J,nterms3_max,Jtest_interval,Jtest_period,iExact,ndp,n_digits,nPoints,method,j_QP,iTestRun,la,nAsymp_remaining,&
	kmax1_file_all,kmax2_file_all,lmax_file_all,V_parms,appr,nexp,nbp,V_scr_0,nuclear_model_file,Rn_grid
data emc2/0.5109989461d0/
data pi/3.1415926535897932384626433832795d0/
double precision alpha,a0,  c1,expFact1, c2,expFact2,  Z_prev
data c1/0.7111d0/,c2/0.2889d0/,expFact1/0.175d0/,expFact2/1.6625d0/
if (init) then
	if (nIntegrals>0) then
		S1=0d0
		S2=0d0
		S1_test=0d0
		S2_test=0d0
		S1_err=0d0
		S2_err=0d0
	end if
	S_min_max(1,1)=1d300
	S_min_max(1,2)=0d0
	S_min_max(2,1)=1d300
	S_min_max(2,2)=0d0
	testRun=.true.
	asymp=.true.
	numericalIntegralsOnly=.false.
	errorsAvailable=.true.
end if
n=0
iZ=idnint(Z)
if (trim(prefix)/='.') then
	fileName=FileNameRoot(iZ,E(1),Ep)
	fileName0=trim(prefix)//'S_integrals_'//trim(fileName)//trim(suffix)
else
	fileName0=suffix
end if
versionDefined=.false.
kmax1_file_all=-sz
kmax2_file_all=-sz
lmax_file_all=0
ier=0
err_Z=-1d0
err_E=-1d0
err_Ep=-1d0
err_IV=-1
err_R=-1d0
err_ion=-1d0
err_nucl=-1
err_Rn=-1d0
r=0d0
Q=0d0
tol_delta_max=0d0
tm_n=0d0
tm_a=0d0
tm_t=0d0
tm_n_cur=0d0
tm_a_cur=0d0
tm_t_cur=0d0
program_version_n=0
program_timestamp_n=0
nFiles=0
version_max=version
factorsCalculated=.false.
Z_prev=-1d0
alpha=1d0/137.0359991d0
do plus=max0(0,mode-1),min0(1,mode)
do i=first,last
	if (i==0) then
		if (plus==0) then
			fileName=trim(fileName0)//'.dat'
		else
			fileName=trim(fileName0)//'+'//'.dat'
		end if
	else
		if (i<10) then
			write(suffix2,'(''_'',I1)') i
		else if (i<100) then
			write(suffix2,'(''_'',I2)') i
		else
			write(suffix2,'(''_'',I3)') i
		end if
		if (plus==0) then
			fileName=trim(fileName0)//trim(suffix2)//'.dat'
		else
			fileName=trim(fileName0)//'+'//trim(suffix2)//'.dat'
		end if
	end if
	inquire(FILE=fileName, EXIST=exists, OPENED=op)
	if ((.not.exists).or.op) cycle
	call file_time(fileName,len_trim(fileName),S_int_timestamp)
	open(11,file=fileName,form='UNFORMATTED',access='STREAM')
	call fseek(11,0,2,ier)
	size=ftell(11)
	if (size==0) then
		close(11)
		cycle
	end if
	nFiles=nFiles+1
	n=n+1
	rewind(11)
	nexp=0
	if (mod(size,2)==1) then
		print '(''Error in subroutine READ_S_INT: incorrect size of the file "'',A,''".'')',trim(fileName)
		print *
		ier=3
		close(11)
		return
	end if
	if (mod(size,4)==2) then ! new format (version 1 and later)
		read(11) version
		version_abs=iabs(int(version))
		if (version_abs>version_max) then
			print '(''Error in subroutine READ_S_INT: unsupported file version number specified in the file "'',A,''".'')',trim(fileName)
			print *
			ier=8
			close(11)
			return
		else if (version_abs<3) then
			read(11) Z_file,T(1),Ep0,IV0,pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,pr_Bessel,&
				tol_A_init,tol_delta_init,pr_transition2_init,Q_last_init
			size_correct00=2+12*8+2*4
		else
			if (version_abs>22) read(11) program_version_n,program_timestamp_n
			if (version>25) read(11) program_version_a,program_timestamp_a
			read(11) Z_file,T(1)
			if (version_abs>8) read(11) T(2)
			read(11) Ep0,IV0
			if (version_abs>17) read(11) ion_file
			if (version_abs>9) read(11) nterms_max
			if (version_abs>14) read(11) nterms_max_J,Jtest_interval,Jtest_period
			if (version_abs>21) read(11) nmult_ratio
			if (version_abs>20) read(11) nterms3_max
			read(11) pr_transition,iExact,step_init,pr_incr_init,r_incr_max_init,nPoints
			if (version_abs>8) read(11) method
			read(11) pr_Bessel,tol_A_init,tol_delta_init,pr_transition2_init,R_atom_init
			size_correct00=2+12*8+3*4
			if (version_abs>22) size_correct00=size_correct00+4+8
			if (version>25) size_correct00=size_correct00+4+8
			if (version_abs>8) size_correct00=size_correct00+8+4
			if (version_abs>17) size_correct00=size_correct00+8
			if (version_abs>9) size_correct00=size_correct00+4
			if (version_abs>14) size_correct00=size_correct00+3*4
			if (version_abs>21) size_correct00=size_correct00+8
			if (version_abs>20) size_correct00=size_correct00+4
			if (version_abs<8) then
				R_atom=R_atom_init
			else
				read(11) R_atom
				size_correct00=size_correct00+8
				if (version_abs>18) then
					read(11) R_atom_delta
					size_correct00=size_correct00+8
				end if
			end if
			if (version_abs<19) R_atom_delta=R_atom
			if (R_atom_prev<0d0) R_atom_prev=R_atom
			if (R_atom_delta_prev<0d0) R_atom_delta_prev=R_atom_delta
			if (err_R<0d0.and.R_atom/=0d0.and.R_atom_prev/=0d0.and.dabs(R_atom-R_atom_prev)>5d-13*dabs(R_atom+R_atom_prev)) err_R=R_atom
			if (err_R<0d0.and.R_atom_delta/=0d0.and.R_atom_delta_prev/=0d0.and.dabs(R_atom_delta-R_atom_delta_prev)>5d-13*dabs(R_atom_delta+R_atom_delta_prev).and.R_atom_delta>R_atom*(1d0+1d-13)) err_R=R_atom_delta
			if (version_abs<6) then
				read(11) Q_last_init
				size_correct00=size_correct00+8
			else
				if (version_abs>16) read(11) r0_Kmax_p_min,tol_V
				read(11) delta_V_max_init
				if (version_abs>11) then
					read(11) j_QP
					size_correct00=size_correct00+4
				end if
				read(11) Q_last_init,iTestRun
				size_correct00=size_correct00+2*8+4
			end if
			if (version_abs>12) then
				read(11) V_parms,appr
				if (version_abs>13) then
					read(11) nexp
					size_correct00=size_correct00+4
				end if
				read(11) (factor(j),expn(j),j=1,max(3,nexp)),nbp,rmin,rmax
				size_correct00=size_correct00+2*4+2*max(3,nexp)*8+4+2*8
				if (version_abs>19) then
					read(11) V_scr_0,nuclear_model_file,mass,Rn_file,lred_Rn_thr,Rn_max,Rc,Rn_grid
					if (version_abs==20) lred_Rn_thr=0d0 ! in older version, a different criterion was used to determine if the point-nucleus approximation is acceptable
					size_correct00=size_correct00+3*4+5*8
				end if
			else
				nbp=0
				rmin=0d0
				rmax=0d0
				nuclear_model=0
			end if
			if (version_abs>6) then
				read(11) tm_n_cur
				size_correct00=size_correct00+8
			end if
		end if
		if (Z_file<0d0.or.T(1)<0d0.or.Ep0<0d0.or.IV0<0.or.nuclear_model_file<0.or.nuclear_model_file>0.and.Rn_file<0d0) then
			print '(''Error in subroutine READ_S_INT: incorrect values of the physical parameters in file "'',A,''".'')',trim(fileName)
			print *
			ier=-1
			close(11)
			return
		end if
		if (version_abs>12) then
			Z_prev=-1d0
		else if (IV0==2.and.Z_file/=Z_prev) then
			V_parms=3
			appr=1
			a0=2d0*(0.75d0*pi)**(-2d0/3d0)*alpha*Z_file**(1d0/3d0)
			factor(1)=c1**2
			expn(1)=2d0*expFact1*a0
			factor(2)=2d0*c1*c2
			expn(2)=(expFact1+expFact2)*a0
			factor(3)=c2**2
			expn(3)=2d0*expFact2*a0
			Z_prev=Z_file
		end if
		if (version_abs<14.and.IV0==2) nexp=3
		if (dabs(tol_delta_init)>dabs(tol_delta_max)) tol_delta_max=tol_delta_init
		if (err_Z<0d0.and.dabs(Z_file-Z)>5d-14*(Z_file+Z)) err_Z=Z_file
		if (err_E<0d0.and.dabs(T(1)-E(1))>5d-14*(T(1)+E(1))) err_E=T(1)
		if (err_Ep<0d0.and.dabs(Ep0-Ep)>5d-14*(Ep0+Ep)) err_Ep=Ep0
		if (err_IV<0.and.IV0/=IV) err_IV=IV0
		if (err_ion<0d0.and.dabs(ion_file-ion)>5d-14*(ion_file+ion)) err_ion=dabs(ion_file)
		if (err_nucl<0.and.nuclear_model_file/=nuclear_model) err_nucl=nuclear_model_file
		if (nuclear_model>0.and.err_Rn<0d0.and.dabs(Rn_file-Rn)>5d-14*(Rn_file+Rn)) err_Rn=Rn_file
		if (version>0) then ! The complete file (both the total integrals and the numerical integrals), or the case Ep = 0
			if (version_abs>6) then
				read(11) tm_a_cur,tm_t_cur
				size_correct00=size_correct00+2*8
			end if
			read(11) ndp,n_digits
			size_correct00=size_correct00+2*4
			if (version>23) then
				read(11) tol_test_a
				size_correct00=size_correct00+8
			end if
			if (version>24) then
				read(11) maxRelErr_a
				size_correct00=size_correct00+8
			end if
		end if ! else the numerical integrals only
	else ! old format (version 0). In this case, the 2-byte version number is not specified in the file.
		print '(''Warning (subroutine READ_S_INT): the size of file "'',A,''" is a multiple of 4 bytes.'')',trim(fileName)
		print '(A)','File version 0 will be assumed (newer versions include a two-byte version number at the beginning of the file).'
		print *
		Ep0=-1d0
		version=0
		version_abs=0
		size_correct00=0
	end if
	if (.not.versionDefined) then
		ver=version_abs
		versionDefined=.true.
	else if (version_abs<ver) then
		ver=version_abs
	end if
	if ((.not.numericalIntegralsOnly).and.version<0) numericalIntegralsOnly=.true.

	read(11) Kmin_file(1),Kmax_file(1),isAbs_K_file(1),Kmin_file(2),Kmax_file(2),isAbs_K_file(2)
	if (version_abs>3) then
		read(11) nk2_bp_file
		if (nk2_bp_file>0) read(11) (k2_breakpoint_file(ik2_bp_file),ik2_bp_file=1,nk2_bp_file)
		read(11) lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file
	else if (version/=0) then
		nk2_bp_file=0
		k2_breakpoint_file(1)=Kmax_file(2)
		read(11) lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file
	else
		read(11) lmin_1_file
		if (lmin_1_file<0) then
			nk2_bp_file=-lmin_1_file
			read(11) (k2_breakpoint_file(ik2_bp_file),ik2_bp_file=1,nk2_bp_file)
			read(11) lmin_1_file,lmax_1_file,lmin_2_file,lmax_2_file
		else
			nk2_bp_file=0
			read(11) lmax_1_file,lmin_2_file,lmax_2_file
		end if
	end if
	l_interp1_file=-1
	if (version_abs>12) then
		read(11) l_interp1_file,l_step_incr_file,l_step_max_file
		size_correct00=size_correct00+3*4
	end if
	if (version_abs>24) then
		read(11) l_k2_thr_file
		size_correct00=size_correct00+4
	end if
	k2_used_file=.false.
	if (nk2_bp_file>0) then
		do k2=Kmin_file(2),k2_breakpoint_file(1)
			k2_used_file(k2)=.true.
			k2_used_file(-k2)=.true.
		end do
		do ik2_bp_file=2,nk2_bp_file
			if (k2_breakpoint_file(ik2_bp_file)<Kmin_file(2)) cycle
			k2_used_file(k2_breakpoint_file(ik2_bp_file))=.true.
			k2_used_file(-k2_breakpoint_file(ik2_bp_file))=.true.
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
	kmin1_file=Kmin_file(1)
	if (isAbs_K_file(1)) kmin1_file=-Kmax_file(1)
	kmin2_file=Kmin_file(2)
	if (isAbs_K_file(2)) kmin2_file=-Kmax_file(2)
	if (Kmax_file(1)>kmax1_file_all) kmax1_file_all=Kmax_file(1)
	if (Kmax_file(2)>kmax2_file_all) kmax2_file_all=Kmax_file(2)

	lmin_file=min0(lmin_1_file,lmin_2_file)
	lmax_file=max0(lmax_1_file,lmax_2_file)
	if (lmax_file>lmax_file_all) lmax_file_all=lmax_file

	allocate(iS1_lmin_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier1)
	allocate(iS2_lmin_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier2)
	allocate(iS1_lmax_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier3)
	allocate(iS2_lmax_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier4)
	allocate(pos1_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier5)
	allocate(pos2_file(kmin1_file:Kmax_file(1),kmin2_file:Kmax_file(2)), stat=ier6)
	if (ier1/=0.or.ier2/=0.or.ier3/=0.or.ier4/=0.or.ier5/=0.or.ier6/=0) then
		print '(A)', 'Memory allocation error in subroutine READ_S_INT'
		print *
		ier=1
		close(11)
		return
	end if

	Kmax_file_0=Kmax_file
	kmin1_file_0=kmin1_file
	kmin2_file_0=kmin2_file
	call S_l(sz,Kmin_file,Kmax_file,Kmax_file_0,isAbs_K_file,kmin1_file,kmin1_file_0,kmin2_file,kmin2_file_0,k2_used_file,lmin_file,lmax_file,lmin_1_file,lmax_1_file,&
		    lmin_2_file,lmax_2_file,iS1_lmin_file,iS1_lmax_file,pos1_file,iS2_lmin_file,iS2_lmax_file,pos2_file,nS1_file,nS2_file,nIntegrals_file,ier_file,.true.)
	if (ier_file/=0) then
		print '(''Error in file "'',A,''".'')',trim(fileName)
		print *
		ier=2
		close(11)
		return
	end if
	size_correct00=size_correct00+(2*3+4)*4+nk2_bp_file*4 ! The size of the limits of k and l and of the list of breakpoints of k2
	if (version/=0) then
		if (version_abs>3) size_correct00=size_correct00+4 ! The size of the number of breakpoints of k2
		call fileSize(sz,version,Ep0,nexp,kmin1_file,kmin2_file,Kmin_file,Kmax_file,isAbs_K_file,nk2_bp_file,k2_used_file,&
					iS1_lmin_file,iS1_lmax_file,iS2_lmin_file,iS2_lmax_file,l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,&
				    size_correct,nFormats,nEntriesMin)
		r_available=.true.
		do iFormat=1,nFormats
			if (size==size_correct(iFormat)) exit
		end do
	else
		if (nk2_bp_file>0) size_correct00=size_correct00+4 ! The size of the number of breakpoints of k2
		nFormats=4
		nEntriesMin=1
		size_correct0=size_correct00
		do m=1,2 ! Calculate the size of the phase shift data
			if (m==2.and.nk2_bp_file>0) then
				size_correct0=size_correct0+2*(k2_breakpoint_file(1)+nk2_bp_file-1)*8
			else if (isAbs_K_file(m)) then
				size_correct0=size_correct0+2*(Kmax_file(m)-Kmin_file(m)+1)*8
			else if (Kmin_file(m)*Kmax_file(m)>0) then
				size_correct0=size_correct0+(Kmax_file(m)-Kmin_file(m)+1)*8
			else
				size_correct0=size_correct0+(Kmax_file(m)-Kmin_file(m))*8
			end if
		end do
		size_correct0=size_correct0+8 ! The size of the r value corresponding to the transition to analytical integration
		size_correct0=size_correct0+2*8 ! The size of the phase correction integrals Q(1), Q(2)
		size_correct(1)=0
		do k1=kmin1_file,Kmax_file(1) ! Calculate the size of the S integral data
			if (k1==0.or.isAbs_K_file(1).and.iabs(k1)<Kmin_file(1)) cycle
			do k2=kmin2_file,Kmax_file(2)
				if (.not.k2_used_file(k2)) cycle
				size_correct(1)=size_correct(1)+((iS1_lmax_file(k1,k2)-iS1_lmin_file(k1,k2))/2+1)*8
				size_correct(1)=size_correct(1)+((iS2_lmax_file(k1,k2)-iS2_lmin_file(k1,k2))/2+1)*8
			end do
		end do
		! The total size of the file:
		size_correct(2)=size_correct0+2*size_correct(1) ! The case of two entries for each set of indices (total and numerical integrals)
		size_correct(3)=size_correct0+3*size_correct(1) ! The case of three entries for each set of indices (total and numerical integrals and the maximum error due to uncertainty of delta)
		size_correct(4)=size_correct0+4*size_correct(1) ! The case of four entries for each set of indices (total integral, numerical integral, test numerical integral and the maximum error due to uncertainty of delta)
		size_correct(1)=size_correct0+size_correct(1) ! The case of one entry for each set of indices (the total integral)
		r_available=.true.
		do iFormat=1,nFormats
			if (size==size_correct(iFormat)) exit
			if (size==size_correct(iFormat)-8) then
				r_available=.false.
				r=-1d0
				exit
			end if
		end do
	end if
	if (iFormat>nFormats.or.Ep0/=0d0.and.(version>0.and.iFormat<3.or.version<0.and.iFormat>2)) then
		print '(''Error in subroutine READ_S_INT: incorrect size of the file "'',A,''".'')',trim(fileName)
		print *
		ier=3
		close(11)
		return
	end if
	if (Ep0/=0d0.and.(iFormat<2.or.iFormat==2.and.version==0.or.iFormat==3)) errorsAvailable=.false.

	if (n_==0) then
		nEntries=1
		startEntry=1
	else if (version>0.or.(version==0.and.iFormat>=3)) then
		nEntries=iFormat-2
		startEntry=2
	else if (version<0) then
		nEntries=iFormat
		startEntry=1
	else if (iFormat==2) then
		nEntries=1
		startEntry=2
	else ! version=0 and iFormat=1
		print '(''Error in subroutine READ_S_INT: there are no numerical integrals in the file "'',A,''".'')',trim(fileName)
		print *
		ier=4
		close(11)
		return
	end if

	if (testRun.and.(version_abs>5.and.iTestRun<=0.or.version_abs<6.and.(version>=0.and.iFormat/=4.or.version<0.and.iFormat==1))) testRun=.false.

	do k=kmin1_file,Kmax_file(1) ! Read the phase shifts and normalization factors corresponding to energy No. 1
		if (k==0.or.isAbs_K_file(1).and.iabs(k)<Kmin_file(1)) cycle
		read(11) val(1)
		if (version_abs>4) read(11) val(2),val(3),val(4)
		if (k<kmin1.or.k>Kmax(1).or.isAbs_K(1).and.iabs(k)<Kmin(1)) cycle
		delta(1,k)=val(1)
		if (k<0.and.version_abs<=15) then
			delta(1,k)=delta(1,k)-0.5d0*pi
			call adjust_delta(delta(1,k))
		end if
		if (version_abs>4) then
			delta_range(1,k)=val(2)
			A(1,k)=val(3)
			A_range(1,k)=val(4)
		end if
	end do
	do k=kmin2_file,Kmax_file(2) ! Read the phase shifts and normalization factors corresponding to energy No. 2
		if (.not.k2_used_file(k)) cycle
		read(11) val(1)
		if (version_abs>4) read(11) val(2),val(3),val(4)
		if (k<kmin2.or.k>Kmax(2).or.(.not.k2_used(k))) cycle
		delta(2,k)=val(1)
		if (k<0.and.version_abs<=15) then
			delta(2,k)=delta(2,k)-0.5d0*pi
			call adjust_delta(delta(2,k))
		end if
		if (version_abs>4) then
			delta_range(2,k)=val(2)
			A(2,k)=val(3)
			A_range(2,k)=val(4)
		end if
	end do
	val(1:2)=0d0
	do k=kmin1_file,Kmax_file(1) ! Read the "test" phase shifts and normalization factors corresponding to energy No. 1
		if (k==0.or.isAbs_K_file(1).and.iabs(k)<Kmin_file(1)) cycle
		if (version_abs>26) read(11) val(1),val(2)
		if (k<kmin1.or.k>Kmax(1).or.isAbs_K(1).and.iabs(k)<Kmin(1)) cycle
		delta_test(1,k)=val(1)
		A_test(1,k)=val(2)
	end do
	do k=kmin2_file,Kmax_file(2) ! Read the "test" phase shifts and normalization factors corresponding to energy No. 2
		if (.not.k2_used_file(k)) cycle
		if (version_abs>26) read(11) val(1),val(2)
		if (k<kmin2.or.k>Kmax(2).or.(.not.k2_used(k))) cycle
		delta_test(2,k)=val(1)
		A_test(2,k)=val(2)
	end do
	if (version_abs>4) read(11) r_original ! Read the original (non-extended) r value corresponding to the transition to analytical integration
	if (r_available) read(11) r ! Read the r value corresponding to the transition to analytical integration
	read(11) Q(1), Q(2) ! Read the phase correction integrals
	if (version_abs>1) then
		read(11) nAsymp_remaining ! Read the number of wave functions that have not attained the asymptotic form (i.e., have not been normalized)
		if (nAsymp_remaining/=0) asymp=.false.
	end if
	if (nIntegrals>0) then
		if (Ep==0d0.and.(.not.factorsCalculated)) then
			E1=E(1)/emc2
			p=dsqrt((E1+2d0)*E1)
			call SoftPhotonFactors(factor0,lmin_1,lmax_1,p,E1+1d0,E1)
			factorsCalculated=.true.
		end if
		found=.false.
		do k1=kmin1_file,Kmax_file(1)
			if (k1==0.or.isAbs_K_file(1).and.iabs(k1)<Kmin_file(1)) cycle
			do k2=kmin2_file,Kmax_file(2)
				if (.not.k2_used_file(k2)) cycle
				if (Ep==0d0) then
					if (version_abs>4) then
						icalc_max=3
					else
						icalc_max=1
					end if
					delta1(1)=delta(1,k1)
					delta2(1)=delta(2,k2)
					delta1(2)=delta1(1)+delta_range(1,k1)
					delta2(2)=delta2(1)
					delta1(3)=delta1(1)
					delta2(3)=delta2(1)-delta_range(2,k2)
					nHalfPi0=k2-k1
					if (k1<0) nHalfPi0=nHalfPi0+1
					if (k2<0) nHalfPi0=nHalfPi0-1
					nHalfPi=mod(nHalfPi0+iS1_lmin_file(k1,k2),4)
					if (nHalfPi<0) nHalfPi=nHalfPi+4
					if (nHalfPi==0) then
						do icalc=1,icalc_max
							factor02(icalc)=dcos(delta1(icalc)-delta2(icalc))
						end do
					else if (nHalfPi==1) then
						do icalc=1,icalc_max
							factor02(icalc)=-dsin(delta1(icalc)-delta2(icalc))
						end do
					else if (nHalfPi==2) then
						do icalc=1,icalc_max
							factor02(icalc)=-dcos(delta1(icalc)-delta2(icalc))
						end do
					else
						do icalc=1,icalc_max
							factor02(icalc)=dsin(delta1(icalc)-delta2(icalc))
						end do
					end if
				end if
				call DefineBreakpoints(sz,iS1_lmin_file(k1,k2),iS1_lmax_file(k1,k2),l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,k2,nbp_l_file,laa_file,is_bp_file)
				if (k1>=kmin1.and.k1<=Kmax(1).and.((.not.isAbs_K(1)).or.iabs(k1)>=Kmin(1)).and.k2_used(k2)) then
					call DefineBreakpoints(sz,iS1_lmin(k1,k2),iS1_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				end if
				do ibp=1,nbp_l_file
					if (Ep/=0d0) read(11) (val(j),j=1,iFormat+nEntriesMin-1) ! Read the S integrals
					if (k1<kmin1.or.k1>Kmax(1).or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
					if (.not.k2_used(k2)) cycle
					l=iS1_lmin_file(k1,k2)+2*laa_file(ibp)
					if (l<iS1_lmin(k1,k2).or.l>iS1_lmax(k1,k2)) cycle
					la=(l-iS1_lmin(k1,k2))/2
					if (.not.is_bp(la)) cycle
					found=.true.
					pos=pos1(k1,k2)+la
!					if (defined1(pos)/=0) cycle ! do not replace the data that were loaded previously
					if (Ep/=0d0) then
						S=val(startEntry)
						S1(pos)=S
						if (nEntries==2) then
							S1_test(pos)=val(startEntry+1)
							error=dabs(S1_test(pos)-S)
						else if (iFormat<2.or.iFormat==2.and.version==0) then
							error=0d0
						else if (iFormat==3) then
							error=val(3)
						else if (iFormat==4) then
							error=dsqrt((val(2)-val(3))**2+val(4)**2)
						else
							error=0d0
						end if
					else ! Calculate the limit Ep*S[1] when Ep->0
						if (mod(laa_file(ibp),2)==0) then
							signFactor=1d0
						else
							signFactor=-1d0
						end if
						S=factor0(l)*signFactor*factor02(1)
						S1(pos)=S
						S1_test(pos)=S
						error=0d0
						do icalc=2,icalc_max
							diff_abs=dabs(factor0(l)*signFactor*factor02(icalc)-S)
							if (diff_abs>error) error=diff_abs
						end do
					end if
					S1_err(pos)=error
					if (nEntries==2.and.n_==2) S=S1_test(pos)
					val_abs=dabs(S)
					if (S_min_max(1,1)==1d300) then
						S_min_max(1,1)=S
						index_min_max(1,1,1)=k1
						index_min_max(1,1,2)=k2
						index_min_max(1,1,3)=la
						error_min_max(1,1)=error
						S_min_max(1,2)=S
						index_min_max(1,2,1)=k1
						index_min_max(1,2,2)=k2
						index_min_max(1,2,3)=la
						error_min_max(1,2)=error
					else if (val_abs<dabs(S_min_max(1,1))) then
						S_min_max(1,1)=S
						index_min_max(1,1,1)=k1
						index_min_max(1,1,2)=k2
						index_min_max(1,1,3)=la
						error_min_max(1,1)=error
					else if (val_abs>dabs(S_min_max(1,2))) then
						S_min_max(1,2)=S
						index_min_max(1,2,1)=k1
						index_min_max(1,2,2)=k2
						index_min_max(1,2,3)=la
						error_min_max(1,2)=error
					end if
					if (maxRelErr>0d0.and.S/=0d0.and.error/=0d0) then
						relErr=dabs(error/S)
						if (relErr>maxRelErr) then
							S1(pos)=0d0
							S1_test(pos)=0d0
							S1_err(pos)=0d0
						end if
					end if
					if (defined1(pos)/=0) cycle
					defined1(pos)=1
					nIntegrals_missing=nIntegrals_missing-1
				end do
				if (Ep==0d0) then
					nHalfPi=mod(nHalfPi0+iS2_lmin_file(k1,k2),4)
					if (nHalfPi<0) nHalfPi=nHalfPi+4
					if (nHalfPi==0) then
						do icalc=1,icalc_max
							factor02(icalc)=dcos(delta1(icalc)-delta2(icalc))
						end do
					else if (nHalfPi==1) then
						do icalc=1,icalc_max
							factor02(icalc)=-dsin(delta1(icalc)-delta2(icalc))
						end do
					else if (nHalfPi==2) then
						do icalc=1,icalc_max
							factor02(icalc)=-dcos(delta1(icalc)-delta2(icalc))
						end do
					else
						do icalc=1,icalc_max
							factor02(icalc)=dsin(delta1(icalc)-delta2(icalc))
						end do
					end if
				end if
				call DefineBreakpoints(sz,iS2_lmin_file(k1,k2),iS2_lmax_file(k1,k2),l_interp1_file,l_step_incr_file,l_step_max_file,l_k2_thr_file,k2,nbp_l_file,laa_file,is_bp_file)
				if (k1>=kmin1.and.k1<=Kmax(1).and.((.not.isAbs_K(1)).or.iabs(k1)>=Kmin(1)).and.k2_used(k2)) then
					call DefineBreakpoints(sz,iS2_lmin(k1,k2),iS2_lmax(k1,k2),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp_l,laa,is_bp)
				end if
				do ibp=1,nbp_l_file
					if (Ep/=0d0) read(11) (val(j),j=1,iFormat+nEntriesMin-1) ! Read the S integrals
					if (k1<kmin1.or.k1>Kmax(1).or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
					if (.not.k2_used(k2)) cycle
					l=iS2_lmin_file(k1,k2)+2*laa_file(ibp)
					if (l<iS2_lmin(k1,k2).or.l>iS2_lmax(k1,k2)) cycle
					la=(l-iS2_lmin(k1,k2))/2
					if (.not.is_bp(la)) cycle
					found=.true.
					pos=pos2(k1,k2)+la
!					if (defined2(pos)/=0) cycle ! do not replace the data that were loaded previously
					if (Ep/=0d0) then
						S=val(startEntry)
						S2(pos)=S
						if (nEntries==2) then
							S2_test(pos)=val(startEntry+1)
							error=dabs(S2_test(pos)-S)
						else if (iFormat<2.or.iFormat==2.and.version==0) then
							error=0d0
						else if (iFormat==3) then
							error=val(3)
						else if (iFormat==4) then
							error=dsqrt((val(2)-val(3))**2+val(4)**2)
						else
							error=0d0
						end if
					else ! Calculate the limit Ep*S[2] when Ep->0
						if (mod(laa_file(ibp),2)==0) then
							signFactor=-1d0
						else
							signFactor=1d0
						end if
						S=factor0(l)*signFactor*factor02(1)
						S2(pos)=S
						S2_test(pos)=S
						error=0d0
						do icalc=2,icalc_max
							diff_abs=dabs(factor0(l)*signFactor*factor02(icalc)-S)
							if (diff_abs>error) error=diff_abs
						end do
					end if
					S2_err(pos)=error
					if (nEntries==2.and.n_==2) S=S2_test(pos)
					val_abs=dabs(S)
					if (S_min_max(2,1)==1d300) then
						S_min_max(2,1)=S
						index_min_max(2,1,1)=k1
						index_min_max(2,1,2)=k2
						index_min_max(2,1,3)=la
						error_min_max(2,1)=error
						S_min_max(2,2)=S
						index_min_max(2,2,1)=k1
						index_min_max(2,2,2)=k2
						index_min_max(2,2,3)=la
						error_min_max(2,2)=error
					else if (val_abs<dabs(S_min_max(2,1))) then
						S_min_max(2,1)=S
						index_min_max(2,1,1)=k1
						index_min_max(2,1,2)=k2
						index_min_max(2,1,3)=la
						error_min_max(2,1)=error
					else if (val_abs>dabs(S_min_max(2,2))) then
						S_min_max(2,2)=S
						index_min_max(2,2,1)=k1
						index_min_max(2,2,2)=k2
						index_min_max(2,2,3)=la
						error_min_max(2,2)=error
					end if
					if (maxRelErr>0d0.and.S/=0d0.and.error/=0d0) then
						relErr=dabs(error/S)
						if (relErr>maxRelErr) then
							S2(pos)=0d0
							S2_test(pos)=0d0
							S2_err(pos)=0d0
						end if
					end if
					if (defined2(pos)/=0) cycle
					defined2(pos)=1
					nIntegrals_missing=nIntegrals_missing-1
				end do
			end do
		end do
	end if
	deallocate(iS1_lmin_file)
	deallocate(iS2_lmin_file)
	deallocate(iS1_lmax_file)
	deallocate(iS2_lmax_file)
	deallocate(pos1_file)
	deallocate(pos2_file)
	if (found.or.nIntegrals<=0) then
		tm_n=tm_n_cur
		tm_a=tm_a_cur
		tm_t=tm_t_cur
	end if
	close(11)
end do
end do
nLinear=0
k1abs_linear_min=0
k2abs_linear_min=0
l_linear_min=-1
k1_linear=0
k2_linear=0
l_linear=-1
k1k2l_sum_min=0
if (n==0) then
!	print '(A)', 'Error in subroutine READ_S_INT: the data files do not exist.'
!	print *
	ier=5
	return
end if
if (nIntegrals_missing<0) then
	print '(A)', 'Error in subroutine READ_S_INT when calculating the number of S integrals.'
	print *
	ier=6
	return
else if (nIntegrals_missing>0) then
	ier=7
	return
else if (l_interp1>-1.and.l_interp1<max(lmax_1,lmax_2)) then ! Interpolate the S integrals and their absolute errors
	do k1=kmin1,Kmax(1)
		if (k1==0.or.isAbs_K(1).and.iabs(k1)<Kmin(1)) cycle
		do k2=kmin2,Kmax(2)
			if (.not.k2_used(k2)) cycle
			S12_lmin(1)=iS1_lmin(k1,k2)
			S12_lmin(2)=iS2_lmin(k1,k2)
			S12_lmax(1)=iS1_lmax(k1,k2)
			S12_lmax(2)=iS2_lmax(k1,k2)
			pos12_start(1)=pos1(k1,k2)
			pos12_start(2)=pos2(k1,k2)
			call Interp_S_int(sz,k1,k2,S1,S2,S1_err,S2_err,S1_envelope,S2_envelope,S12_lmin,S12_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,pos12_start,&
				nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min)
		end do
	end do
end if
ier=0
end

subroutine Interp_S_int(sz,k1,k2,S1,S2,S1_err,S2_err,S1_envelope,S2_envelope,S12_lmin,S12_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,pos12_start,&
	nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min)
implicit none
integer sz,k1,k2,S12_lmin(2),S12_lmax(2),l_interp1,l_step_incr,l_step_max,l_k2_thr,pos12_start(2),la
double precision S1(*),S2(*),S1_err(*),S2_err(*),S1_envelope(0:*),S2_envelope(0:*),error,error_prev,S_err_l_coef
double precision S_bp(sz+1),S_bp_env(sz+1),S_bp_log(sz+1),x(sz+1),x_test(3),S_test(3),y2(sz+1),S_envelope(0:sz)
integer m,la_bp,pos0,na,laa(sz+1),nbp,ibp,la_diff,sig
integer nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min
logical is_bp(0:sz),linear,sign_change(sz-1),sgn,sig0,sig1,sig2
integer i,j,pair_type(0:sz),la0,la1,la2,la3,nSpl,spl_type(sz),spl_start(sz+1),np
double precision S(0:sz),Se(0:sz),z0,z1,z2,z3,dev1,dev2,FirstDeriv,LastDeriv,deriv(2,sz),initialDeriv,finalDeriv,deriv_init,deriv_final
logical hasInflection(0:sz),linearInterp(0:sz),allowLinearInterp
double precision S_env_lin(0:sz),incr,max1,max2,max_positive,max_negative,offset
integer nExc
pair_type(0)=0
do m=1,2
	pos0=pos12_start(m)
	call DefineBreakpoints(sz,S12_lmin(m),S12_lmax(m),l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp,laa,is_bp)
	na=(S12_lmax(m)-S12_lmin(m))/2
	if (nbp==na+1.or.nbp==0) cycle
	if (m==1) then
		S(0:na)=S1(pos0:pos0+na)
		Se(0:na)=S1_err(pos0:pos0+na)
	else
		S(0:na)=S2(pos0:pos0+na)
		Se(0:na)=S2_err(pos0:pos0+na)
	end if
	sig=1
	max1=0d0
	max2=0d0
	do la=0,na
		S_envelope(la)=sig*S(la)
		if (la>=1.and.dabs(S(la))>max1) max1=dabs(S(la))
		if (la>=2.and.dabs(S(la))>max2) max2=dabs(S(la))
		sig=-sig
	end do
	nExc=0
	if (is_bp(0).and.is_bp(1)) then
		if (S_envelope(1)<=dmin1(S_envelope(0),S_envelope(2)).or.S_envelope(1)>=dmax1(S_envelope(0),S_envelope(2))) then
			nExc=1
		else if (dabs(S_envelope(0))>5d0*max1) then
			nExc=1
		end if
	end if
!	if (nExc==1.and.is_bp(2)) then
!		if (S_envelope(2)<=dmin1(S_envelope(1),S_envelope(3)).or.S_envelope(2)>=dmax1(S_envelope(1),S_envelope(3))) then
!			nExc=2
!		else if (dabs(S_envelope(1))>5d0*max2) then
!			nExc=2
!		end if
!	end if
	ibp=nExc
	la_bp=nExc ! the position of the next breakpoint
	S_bp(nExc+1)=S(nExc)
	S_bp_env(nExc+1)=S_envelope(nExc)
	error=Se(nExc)
	do la=nExc,na
		if (la==la_bp) then
			ibp=ibp+1 ! the sequence number of the current breakpoint
            if (ibp==nbp) exit
			la_diff=laa(ibp+1)-la_bp ! the distance to the next breakpoint
			la_bp=laa(ibp+1) ! the position of the next breakpoint
			error_prev=error
			! Values of the S integral and its error at the next breakpoint:
			S_bp(ibp+1)=S(la_bp)
			S_bp_env(ibp+1)=S_envelope(la_bp)
			error=Se(la_bp)
			S_err_l_coef=(error-error_prev)/la_diff
			la_diff=1
			cycle
		end if
		Se(la)=-(error_prev+S_err_l_coef*la_diff)
		if (Se(la)==0d0) Se(la)=-1d0
		la_diff=la_diff+1 ! the distance to the previous breakpoint
    end do
	max_positive=0d0
	max_negative=0d0
	do la=nExc,na
		if (S_envelope(la)>max_positive) then
			max_positive=S_envelope(la)
		else if (S_envelope(la)<max_negative) then
			max_negative=S_envelope(la)
		end if
	end do
	if (S_bp_env(nExc+2)<=dmin1(S_bp_env(nExc+1),S_bp_env(nExc+3)).or.S_bp_env(nExc+2)>=dmax1(S_bp_env(nExc+1),S_bp_env(nExc+3))) then
		offset=0d0
	else if (dmin1(max_positive,-max_negative)/dmax1(max_positive,-max_negative)>0.2d0) then
		offset=0d0
	else if (max_positive>-max_negative) then
		offset=-2d0*max_negative
	else
		offset=-2d0*max_positive
	end if
	sgn=.false.
	sign_change(1:nbp-1)=.false.
	if (offset/=0d0) then
		S_bp_env(nExc+1:nbp)=S_bp_env(nExc+1:nbp)+offset
		S_envelope(nExc:na)=S_envelope(nExc:na)+offset
	else
		do ibp=nExc+1,nbp-1 ! Mark the pairs of points bracketing a (possible) change of sign
			if (ibp>nExc+1) then
				la0=laa(ibp-1)
				z0=S_bp_env(ibp-1)
			end if
			la1=laa(ibp)
			z1=S_bp_env(ibp)
			la2=laa(ibp+1)
			z2=S_bp_env(ibp+1)
			if (ibp<nbp-1) then
				la3=laa(ibp+2)
				z3=S_bp_env(ibp+2)
			end if
			if (z1*z2<=0d0) then
				sign_change(ibp)=.true.
				sgn=.true.
			else if (ibp>nExc+1.and.z0*z1>0d0.and.dabs(z1)<=dmin1(dabs(z0),dabs(z2))) then
				sign_change(ibp)=.true.
			else if (ibp<nbp-1.and.z2*z3>0d0.and.dabs(z2)<=dmin1(dabs(z1),dabs(z3))) then
				sign_change(ibp)=.true.
			end if
	!		if (ibp>nExc+1.and.ibp<nbp-1) then
	!			deriv0=(z1-z0)/(la1-la0)
	!			deriv1=(z2-z1)/(la2-la1)
	!			deriv2=(z3-z2)/(la3-la2)
	!			if ((deriv1-deriv0)*(deriv2-deriv1)<=0) then ! inflection point between la1 and la2
	!				sign_change(ibp)=.true.
	!				sign_change(ibp-1)=.true.
	!				sign_change(ibp+1)=.true.
	!			end if
	!		end if
		end do
	end if
	do ibp=nExc+1,nbp-2
		if (ibp>nExc+1) then
			la0=laa(ibp-1)
			z0=S_bp_env(ibp-1)
			sig0=sign_change(ibp-1)
		end if
		la1=laa(ibp)
		z1=S_bp_env(ibp)
		sig1=sign_change(ibp)
		la2=laa(ibp+1)
		z2=S_bp_env(ibp+1)
		sig2=sign_change(ibp+1)
		la3=laa(ibp+2)
		z3=S_bp_env(ibp+2)
		if (sig1.or.sig2.and.(ibp==nExc+1.or.sig0)) then
			pair_type(ibp)=1
		else
			if (ibp>nExc+1) then
				x_test(1)=la0
				x_test(2)=la1
				x_test(3)=la3
				S_test(1)=z0
				S_test(2)=z1
				S_test(3)=z3
				call spl(x_test,S_test,3,1d40,1d40,y2)
				call splint(x_test,S_test,0d0,y2,3,dble(la2),S_envelope(la2))
				dev1=S_envelope(la2)/z2-1d0
			else
				dev1=((z1*(la3-la2)+z3*(la2-la1))/(la3-la1))/z2-1d0
			end if
			if (ibp>nExc+1.and.(.not.sig0).and.(.not.sig2)) then
				S_test(1)=dlog(dabs(z0))
				S_test(2)=dlog(dabs(z1))
				S_test(3)=dlog(dabs(z3))
				call spl(x_test,S_test,3,1d40,1d40,y2)
				call splint(x_test,S_test,0d0,y2,3,dble(la2),S_envelope(la2))
				S_envelope(la2)=dexp(S_envelope(la2))
				dev2=S_envelope(la2)/dabs(z2)-1d0
			else if (.not.sig2) then
				dev2=dexp((dlog(dabs(z1))*(la3-la2)+dlog(dabs(z3))*(la2-la1))/(la3-la1))/dabs(z2)-1d0
			else ! (ibp > nExc+1)
				x_test(2)=la2
				S_test(2)=z2
				call spl(x_test,S_test,3,1d40,1d40,y2)
				call splint(x_test,S_test,0d0,y2,3,dble(la1),S_envelope(la1))
				dev1=S_envelope(la1)/z1-1d0
				dev2=dexp((dlog(dabs(z0))*(la2-la1)+dlog(dabs(z2))*(la1-la0))/(la2-la0))/dabs(z1)-1d0
			end if
			if (dabs(dev1)>dabs(dev2)) then
				pair_type(ibp)=2
			else
				pair_type(ibp)=1
			end if
		end if			
	end do
	if (sign_change(nbp-1)) then
		pair_type(nbp-1)=1
	else
		pair_type(nbp-1)=pair_type(nbp-2)
	end if
							if (offset/=0d0) pair_type(1:nbp)=2
							if (.not.sgn) pair_type(1:nbp)=2
	nSpl=1
	spl_type(1)=pair_type(nExc+1)
	spl_start(1)=nExc+1
	do ibp=nExc+2,nbp-1
		if (pair_type(ibp)/=pair_type(ibp-1)) then
			nSpl=nSpl+1
			spl_type(nSpl)=pair_type(ibp)
			spl_start(nSpl)=ibp
		end if
	end do
	spl_start(nSpl+1)=nbp
	x(1:nbp)=laa(1:nbp)
	do i=1,nSpl
		np=spl_start(i+1)-spl_start(i)+1
		if (spl_type(i)==1) then
			call spl(x(spl_start(i)),S_bp_env(spl_start(i)),np,1d40,1d40,y2)
			deriv(1,i)=FirstDeriv(x(spl_start(i)),S_bp_env(spl_start(i)),y2(1))
			deriv(2,i)=LastDeriv(x(spl_start(i+1)-1),S_bp_env(spl_start(i+1)-1),y2(np-1))
		else
			do ibp=spl_start(i),spl_start(i+1)
				S_bp_log(ibp)=dlog(dabs(S_bp_env(ibp)))
			end do
			call spl(x(spl_start(i)),S_bp_log(spl_start(i)),np,1d40,1d40,y2)
			deriv(1,i)=FirstDeriv(x(spl_start(i)),S_bp_log(spl_start(i)),y2(1))*S_bp_env(spl_start(i))
			deriv(2,i)=LastDeriv(x(spl_start(i+1)-1),S_bp_log(spl_start(i+1)-1),y2(np-1))*S_bp_env(spl_start(i+1))
		end if
	end do
	finalDeriv=1d40
!						if (nSpl==1) finalDeriv=-1d40
	S_envelope(nExc)=S_bp_env(nExc+1)
	sig=1
	linear=.false.
	allowLinearInterp=.true.
!						if (nSpl==1) allowLinearInterp=.false.
!						if (offset/=0d0) allowLinearInterp=.false.
	hasInflection(nExc:nbp-1)=.false.
	linearInterp(nExc:nbp-1)=.false.
	do i=1,nSpl
		np=spl_start(i+1)-spl_start(i)+1
		initialDeriv=finalDeriv
		finalDeriv=1d40
!						if (nSpl==1) finalDeriv=-1d40
		if (spl_type(i)==1) then
			if (i<nSpl) finalDeriv=deriv(1,i+1)
			call spl(x(spl_start(i)),S_bp_env(spl_start(i)),np,initialDeriv,finalDeriv,y2(spl_start(i)))
			do j=spl_start(i),spl_start(i+1)-1
				if (allowLinearInterp.and.y2(j)*y2(j+1)<0d0) then
					hasInflection(j)=.true.
					incr=(S_bp_env(j+1)-S_bp_env(j))/(laa(j+1)-laa(j))
					if (hasInflection(j-1).and.pair_type(j-1)==1) then
						linearInterp(j)=.true.
						if (.not.linearInterp(j-1)) then
							do la=laa(j-1)+1,laa(j)
								if (.not.is_bp(la)) S_envelope(la)=S_env_lin(la)
							end do
							linearInterp(j-1)=.true.
						end if
					else
						if (pair_type(j-1)==2) then
							if (spl_start(i)-spl_start(i-1)==1) then
								linearInterp(j)=.true.
							else
								hasInflection(j)=.false.
							end if
						end if
						if ((.not.linearInterp(j)).and.i<nSpl) then
							if (pair_type(j+1)==2) then
								if (spl_start(i+2)-spl_start(i+1)==1) then
									linearInterp(j)=.true.
								else
									hasInflection(j)=.false.
								end if
							end if
						end if
					end if
				end if
				do la=laa(j)+1,laa(j+1)
					if (hasInflection(j).or.linearInterp(j)) S_env_lin(la)=S_bp_env(j)+(la-laa(j))*incr
					call splint(x(spl_start(i)),S_bp_env(spl_start(i)),0d0,y2(spl_start(i)),np,dble(la),S_envelope(la))
					sig=-sig
					if (.not.is_bp(la)) then
						if (linearInterp(j)) S_envelope(la)=S_env_lin(la)
						if (.not.linear) then
							linear=.true.
							call k1k2l_linear(k1,k2,S12_lmin(m)+2*la,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min)
						end if
						nLinear=nLinear+1
					end if
				end do
			end do
		else
			if (i<nSpl) finalDeriv=deriv(2,i)
			deriv_init=initialDeriv
			deriv_final=finalDeriv
			if (dabs(initialDeriv)<=0.99d30) deriv_init=initialDeriv/S_bp_env(spl_start(i))
			if (dabs(finalDeriv)<=0.99d30) deriv_final=finalDeriv/S_bp_env(spl_start(i+1))
			call spl(x(spl_start(i)),S_bp_log(spl_start(i)),np,deriv_init,deriv_final,y2(spl_start(i)))
			do j=spl_start(i),spl_start(i+1)-1
				if (allowLinearInterp.and.y2(j)*y2(j+1)<0d0) then
					hasInflection(j)=.true.
					incr=(S_bp_log(j+1)-S_bp_log(j))/(laa(j+1)-laa(j))
					if (hasInflection(j-1).and.pair_type(j-1)==2) then
						linearInterp(j)=.true.
						if (.not.linearInterp(j-1)) then
							do la=laa(j-1)+1,laa(j)
								if (.not.is_bp(la)) S_envelope(la)=S_env_lin(la)
							end do
							linearInterp(j-1)=.true.
						end if
					end if
				end if
				do la=laa(j)+1,laa(j+1)
					if (hasInflection(j)) then
						S_env_lin(la)=S_bp_log(j)+(la-laa(j))*incr
						S_env_lin(la)=dsign(dexp(S_env_lin(la)),S_envelope(laa(spl_start(i))))
					end if
					call splint(x(spl_start(i)),S_bp_log(spl_start(i)),0d0,y2(spl_start(i)),np,dble(la),S_envelope(la))
					S_envelope(la)=dsign(dexp(S_envelope(la)),S_envelope(laa(spl_start(i))))
					sig=-sig
					if (.not.is_bp(la)) then
						if (linearInterp(j)) S_envelope(la)=S_env_lin(la)
					end if
				end do
			end do
		end if
	end do
	if (offset/=0d0) S_envelope(nExc:na)=S_envelope(nExc:na)-offset
	sig=1
	do la=0,na
		S(la)=sig*S_envelope(la)
		sig=-sig
	end do
	if (m==1) then
		S1(pos0:pos0+na)=S(0:na)
		S1_err(pos0:pos0+na)=Se(0:na)
		S1_envelope(0:na)=S_envelope(0:na)
	else
		S2(pos0:pos0+na)=S(0:na)
		S2_err(pos0:pos0+na)=Se(0:na)
		S2_envelope(0:na)=S_envelope(0:na)
	end if
end do
return
end

subroutine DefineBreakpoints(sz,lmin,lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp,laa,is_bp)
implicit none
integer sz,lmin,lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,k2,nbp,laa(sz+1),la_step_incr,la_step_max
integer l_interp,la_step,la_step_prev,i,na,la1,la2,la
double precision center,diff
logical is_bp(0:sz)
la_step_incr=l_step_incr/2
la_step_max=l_step_max/2
nbp=0
if (lmin>lmax) return
na=(lmax-lmin)/2
is_bp(0:na)=.true.
l_interp=l_interp1
if (mod(lmin,2)/=0) l_interp=l_interp+1
if (l_interp1<0.or.na<=5.or.iabs(k2)<=l_k2_thr) then
	do la=0,na
		laa(la+1)=la
	end do
	nbp=na+1
	return
end if
la1=max((l_interp-lmin)/2-2,0)
center=0.5d0*(la1+na)-1d-12
la2=na
is_bp(la1:na)=.false.
do i=1,2
	is_bp(la1)=.true.
	is_bp(la2)=.true.
	la1=la1+1
	la2=la2-1
end do
diff=center-la1
la_step_prev=1
la_step=1+la_step_incr
do while(diff>0.5d0*la_step)
	is_bp(la1)=.true.
	is_bp(la2)=.true.
	la1=la1+la_step
	la2=la2-la_step
	diff=diff-la_step
	la_step_prev=la_step
	if (la_step<la_step_max) then
		la_step=la_step+la_step_incr
		if (la_step>la_step_max) la_step=la_step_max
	end if
end do
la_step=la_step_prev
la1=la1-la_step
la2=la2+la_step
diff=diff+la_step
if (diff>la_step) then
	la2=la1+idnint(4d0*diff/3d0)
	la1=la1+idnint(2d0*diff/3d0)
	is_bp(la1)=.true.
	is_bp(la2)=.true.
else if (diff>0.5d0*la_step) then
	la1=la1+idnint(diff)
	is_bp(la1)=.true.
end if
nbp=0
do la=0,na
	if (is_bp(la)) then
		nbp=nbp+1
		laa(nbp)=la
	end if
end do
return
end

function FirstDeriv(x,y,y2)
implicit none
double precision FirstDeriv,x(2),y(2),y2(2),h
h=x(2)-x(1)
FirstDeriv=(y(2)-y(1))/h-(y2(2)+2d0*y2(1))*h/6d0
return
end

function LastDeriv(x,y,y2)
implicit none
double precision LastDeriv,x(2),y(2),y2(2),h,a1,a2,a3
h=x(2)-x(1)
a1=(y(2)-y(1))/h-(y2(2)+2d0*y2(1))*h/6d0
a2=0.5d0*y2(1)
a3=(y2(2)-y2(1))/(6d0*h)
LastDeriv=a1+2d0*a2*h+3d0*a3*h**2
return
end

subroutine k1k2l_linear(k1,k2,l_linear0,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min)
integer k1,k2,l_linear0,nLinear,k1abs_linear_min,k2abs_linear_min,l_linear_min,k1_linear,k2_linear,l_linear,k1k2l_sum_min
integer k1_abs,k2_abs,k1k2l_sum
k1_abs=iabs(k1)
k2_abs=iabs(k2)
k1k2l_sum=k1_abs+k2_abs+l_start
if (nLinear==0) then
	k1abs_linear_min=k1_abs
	k2abs_linear_min=k2_abs
	l_linear_min=l_linear0
	k1_linear=k1
	k2_linear=k2
	l_linear=l_linear0
	k1k2l_sum_min=k1k2l_sum
else
	if (k1_abs<k1abs_linear_min) k1abs_linear_min=k1_abs
	if (k2_abs<k2abs_linear_min) k2abs_linear_min=k2_abs
	if (l_linear<l_linear_min) l_linear_min=l_linear0
	if (k1k2l_sum<k1k2l_sum_min) then
		k1_linear=k1
		k2_linear=k2
		l_linear=l_linear0
		k1k2l_sum_min=k1k2l_sum
	end if
end if
return
end

subroutine fileSize(sz,version,Ep,nexp,kmin1,kmin2,Kmin,Kmax,isAbs_K,nk2_bp,k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,size,nFormats,nEntriesMin)
! Calculates the possible sizes of the file with the S integral data, depending on the supplied version number
! (|version|>0) and on whether the photon energy (Ep) is zero or not. The minimum number of 8-byte entries
! corresponding to each S integral in the data file is returned in nEntriesMin. It is assumed that each
! possible size of the data file (given by the elements of array size(i), where i = 1, 2, ..., nFormats)
! corresponds to one additional entry for each S integral, excluding the case nEntriesMin=0, which indicates absence of S integral data.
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

integer(2) version
double precision Ep
integer sz,nexp,Kmin(2),Kmax(2),Kmax_0(2),kmin1,kmin1_0,kmin2,kmin2_0,k2,nk2_bp,version_abs
logical k2_used(-sz:sz)
integer iS1_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS1_lmax(kmin1:Kmax(1),kmin2:Kmax(2))
integer iS2_lmin(kmin1:Kmax(1),kmin2:Kmax(2)),iS2_lmax(kmin1:Kmax(1),kmin2:Kmax(2))
logical isAbs_K(2)
integer s,size0,size(4),nFormats,nEntriesMin,nBytes,l_interp1,l_step_incr,l_step_max,l_k2_thr,nIntegrals_nonInterp
integer nS12(2)
integer(2) nla1(kmin1:Kmax(1),kmin2:Kmax(2)),nla2(kmin1:Kmax(1),kmin2:Kmax(2))
integer(2),allocatable :: la1(:),la2(:)
Kmax_0=Kmax
kmin1_0=kmin1
kmin2_0=kmin2
version_abs=iabs(int(version))
size0=2+12*8+4*4
size0=size0+(2*3+4)*4
! Calculate the size of the phase shift data
if (version_abs>4) then ! average delta, range of delta, average A, and range of A
	nBytes=32
else ! average delta only
	nBytes=8
end if
if (isAbs_K(1)) then
	size0=size0+2*(Kmax(1)-Kmin(1)+1)*nBytes
else if (Kmin(1)*Kmax(1)>0) then
	size0=size0+(Kmax(1)-Kmin(1)+1)*nBytes
else
	size0=size0+(Kmax(1)-Kmin(1))*nBytes
end if
do k2=kmin2,Kmax(2)
	if (k2_used(k2)) size0=size0+nBytes
end do
if (version_abs>26) then ! average delta and average A for the "test" data
	nBytes=16
	if (isAbs_K(1)) then
		size0=size0+2*(Kmax(1)-Kmin(1)+1)*nBytes
	else if (Kmin(1)*Kmax(1)>0) then
		size0=size0+(Kmax(1)-Kmin(1)+1)*nBytes
	else
		size0=size0+(Kmax(1)-Kmin(1))*nBytes
	end if
	do k2=kmin2,Kmax(2)
		if (k2_used(k2)) size0=size0+nBytes
	end do
end if
size0=size0+8 ! The size of the r value corresponding to the transition to analytical integration (including the possible extension of the numerical integration interval)
size0=size0+2*8 ! The size of the phase correction integrals Q(1), Q(2)
if (version_abs>1) size0=size0+4 ! The size of the integer equal to the number of wave functions that have not attained the asymptotic form
if (version_abs>2) size0=size0+8+4 ! The size of the value of the atomic radius and the maximum number of integration steps
if (version_abs>3) size0=size0+4+nk2_bp*4 ! The size of the number and values of the breakpoints of k2
if (version_abs>4) size0=size0+8 ! The size of the original (non-extended) r value corresponding to the transition to analytical integration
if (version_abs>5) size0=size0+8+4 ! The size of the maximum relative change of V(r) over one integration step and the switch "iTestRun"
if (version_abs>6) size0=size0+3*8 ! The times of the numerical and analytical integration, and the total time
if (version_abs>7) size0=size0+8 ! The final value of R_atom
if (version_abs>8) size0=size0+8+4 ! The values of parameters T(2) and method
if (version_abs>9) size0=size0+4 ! The value of parameter nterms_max
if (version_abs>11) size0=size0+4 ! The value of parameter j_QP
if (version_abs>12) size0=size0+6*4+8*8 ! The values of parameters l_interp1, l_step_incr, l_step_max,
									! nbp, bp(1), bp(ndp), and 8 parameters related to the case IV=2
									! (V_parms, appr, 3 exponents, and 3 preexponential factors) 
if (version_abs>13) then
	size0=size0+4 ! The number of exponential terms in the expression of the screening function
	if (nexp>3) size0=size0+(nexp-3)*2*8 ! The values of the remaining exponents and preexponential factors (when IV=2)
end if
if (version_abs>14) size0=size0+3*4 ! The values of parameters nterms_max_J, Jtest_interval, Jtest_period
! Version 16 differs from version 15 only in the values of phase shifts corresponding to negative values of kappa.
if (version_abs>16) size0=size0+2*8 ! The values of parameters r0_Kmax_p_min and tol_V
if (version_abs>17) size0=size0+8 ! The value of variable ion (i.e., the ratio of parameters Zi and Z)
if (version_abs>18) size0=size0+8 ! The value of parameter R_atom_delta
if (version_abs>19) size0=size0+5*8+3*4 ! The six nuclear charge distribution parameters, parameter "V_scr_0", and internal variable "Rc"
if (version_abs>20) size0=size0+4 ! The value of parameter nterms3_max
if (version_abs>21) size0=size0+8 ! The value of parameter nmult_ratio
if (version_abs>22) size0=size0+4+8 ! The values of variables program_version_n and program_timestamp_n
if (version>23) size0=size0+8 ! The value of variable tol_test_a
if (version>24) size0=size0+8 ! The value of variable maxRelErr_a
if (version_abs>24) size0=size0+4 ! The value of variable l_k2_thr
if (version>25) size0=size0+4+8 ! The values of variables program_version_a and program_timestamp_a
if (version_abs<11.or.Ep/=0d0) then ! Calculate the size of the S integral data
	nIntegrals_nonInterp=nNonInterp(sz,Kmin,Kmax,Kmax_0,isAbs_K,kmin1,kmin1_0,kmin2,kmin2_0,&
									k2_used,iS1_lmin,iS1_lmax,iS2_lmin,iS2_lmax,l_interp1,l_step_incr,l_step_max,l_k2_thr,nS12,la1,la2,nla1,nla2)
	s=nIntegrals_nonInterp*8
end if
! The total size of the file:
if (Ep/=0d0) then
	nFormats=4
	nEntriesMin=1
	size(1)=size0+s-2*4 ! The case of one entry for each set of indices (the numerical integral). There are no values of the initial and final precision levels.
	if (version_abs>6) size(1)=size(1)-2*8 ! There are no values of the time of analytical integration and the total time.
	size(2)=size(1)+s ! The case of two entries for each set of indices (the numerical integrals corresponding to two different sets of integration parameters)
	size(3)=size0+3*s ! The case of three entries for each set of indices (total and numerical integrals and the maximum error due to uncertainty of delta)
	size(4)=size(3)+s ! The case of four entries for each set of indices (total integral, numerical integral, test numerical integral and the maximum error due to uncertainty of delta)
else if (version_abs<=10) then
	nFormats=1
	nEntriesMin=2
	size(1)=size0+2*s ! Two entries for each set of indices (the integral and its uncertainty)
else ! No S integral data stored
	nFormats=1
	nEntriesMin=0
	size(1)=size0
end if
return
end

function ElapsedTime(startTime)
implicit none
double precision ElapsedTime,startTime
integer(8) cur,count_rate
call SYSTEM_CLOCK(cur,count_rate)
ElapsedTime=dble(cur)/count_rate-startTime
return
end

subroutine SetStartTime(num)
implicit none
integer num
double precision startTime(4),startTime_CPU(4),ElapsedTime
logical show_CPU_time
common/showCPUtime/ show_CPU_time
common/start_time/ startTime,startTime_CPU
call CPU_TIME(startTime_CPU(num))
if (show_CPU_time) then
	startTime(num)=startTime_CPU(num)
else
	startTime(num)=ElapsedTime(0d0)
end if
return
end

subroutine GetElapsedTime(num,elapsed,elapsed_CPU)
implicit none
integer num
double precision elapsed,elapsed_CPU,startTime(4),startTime_CPU(4),ElapsedTime
logical show_CPU_time
common/showCPUtime/ show_CPU_time
common/start_time/ startTime,startTime_CPU
call CPU_TIME(elapsed_CPU)
elapsed_CPU=elapsed_CPU-startTime_CPU(num)
if (show_CPU_time) then
	elapsed=elapsed_CPU
else
	elapsed=ElapsedTime(startTime(num))
end if
return
end

subroutine SaveCurTime()
implicit none
double precision curTime,curTime_CPU
logical show_CPU_time
common/showCPUtime/ show_CPU_time
common/current_time/ curTime,curTime_CPU
integer(8) cur,count_rate
if (show_CPU_time) return
call SYSTEM_CLOCK(cur,count_rate)
curTime=dble(cur)/count_rate
call CPU_TIME(curTime_CPU)
return
end

subroutine AdjustStartTime()
implicit none
integer num
double precision curTime,curTime_CPU,elapsed,elapsed_CPU,correction,startTime(4),startTime_CPU(4)
logical show_CPU_time
common/showCPUtime/ show_CPU_time
common/current_time/ curTime,curTime_CPU
common/start_time/ startTime,startTime_CPU
integer(8) cur,count_rate
if (show_CPU_time) return
call SYSTEM_CLOCK(cur,count_rate)
elapsed=dble(cur)/count_rate-curTime
call CPU_TIME(elapsed_CPU)
elapsed_CPU=elapsed_CPU-curTime_CPU
correction=elapsed-elapsed_CPU
do num=1,4
	startTime(num)=startTime(num)+correction
end do
return
end

subroutine InflectionCheck(dcs,theta,npoints,wt,use_wt,n_start,n_start2,theta_incr_max,n_infl,tol,dcs_ref,max_min_ratio_thr,nExtr_max,nInfl1_max,nInfl2_max)
!
! Finds the first point where the direction and magnitude of change of the DCS is not
!	consistent with the expected angular dependence (for example, an extra inflection).
!
! n_start is the sequence number of the first point in the angular range to be checked.
! n_start2 (>= n_start) is the sequence number of the first point in the angular range where
!	a check for an inflection is performed.
! theta_incr_max is the endpoint of the angular range where an increase of the DCS is allowed
!	if the ratio of the maximum and minimum values is greater than max_min_ratio_thr (if the
!	mentioned ratio <= max_min_ratio_thr, or if max_min_ratio_thr < 1, then an increase is always allowed).
! nExtr_max is the maximum number of extrema allowed (a minimum is not allowed if max_min_ratio_thr >= 1 and
!	the ratio of the maximum and minimum values is greater than max_min_ratio_thr), 
! nInfl1_max is the maximum number of inflections corresponding to a change from sublinear decrease to superlinear decrease
!	or to a change from superlinear increase to sublinear increase,
! nInfl2_max is the maximum number of inflections corresponding to a change from superlinear decrease to sublinear decrease
!	or to a change from sublinear increase to superlinear increase.
!
! n_infl is the sequence number of the point where the first irregularity was detected.
!
implicit none
integer npoints,n_start,n_start_new,n_start2,n_infl,nExtr_max,nInfl1_max,nInfl2_max,n,nExtr,nInfl1,nInfl2,stage
double precision dcs(npoints),theta(npoints),wt(npoints),theta_incr_max,tol,dcs_ref(npoints),max_min_ratio_thr,dcs_prev,dcs_ref_prev,theta_prev,dcs_min,dcs_max,max_min_ratio
double precision deriv,deriv_prev,deriv_min,deriv_max,deriv_incr,deriv_test1,deriv_test2
logical use_wt
n_infl=npoints+1
if (n_start>=npoints-1.or.n_start<1.or.n_start2<1) return
n_start_new=n_start
n=1
if (use_wt) then
	do while(wt(n_start_new)==0d0)
		n_start_new=n_start_new+1
		if (n_start_new>=npoints) exit
	end do
	if (n_start_new>=npoints-1) return
	do n=1,npoints
		if (wt(n)/=0d0) exit
	end do
end if
max_min_ratio=0d0
if (max_min_ratio_thr>=1d0) then
	dcs_min=dcs(n)
	dcs_max=dcs(n)
	do n=n+1,npoints
		if (use_wt.and.wt(n)==0d0) cycle
		if (dcs(n)<dcs_min) then
			dcs_min=dcs(n)
		else if (dcs(n)>dcs_max) then
			dcs_max=dcs(n)
		end if
	end do
	max_min_ratio=dcs_max/dcs_min
end if
nExtr=0
nInfl1=0
nInfl2=0
stage=0
deriv_prev=0d0
deriv_min=0d0
deriv_max=0d0
theta_prev=theta(n_start_new)
dcs_prev=dcs(n_start_new)
dcs_ref_prev=dcs_ref(n_start_new)
do n=n_start_new+1,npoints
	if (use_wt.and.wt(n)==0d0) cycle
	deriv=(dcs(n)-dcs_prev)/(theta(n)-theta_prev)
	if (tol<0d0) then
		deriv_incr=-tol*dmax1(dabs(dcs_ref(n)),dabs(dcs_ref_prev))/(theta(n)-theta_prev)
	else
		deriv_incr=tol/(theta(n)-theta_prev)
	end if
	deriv_test1=deriv-deriv_incr
	deriv_test2=deriv+deriv_incr
	if (deriv_test2<0d0) then ! a decrease
		if (deriv_prev>0d0) then ! a maximum
			if (nExtr==nExtr_max) exit
			nExtr=nExtr+1
			deriv_max=-deriv_test2 ! a sublinear decrease
			deriv_min=0d0
			stage=2
		else if (n>=n_start2) then
			if (deriv_prev==0d0) then
				deriv_max=-deriv_test2
				deriv_min=-deriv_test1
				stage=1
			else if (stage==1) then ! the curvature has not been determined yet
				if (-deriv_test2>deriv_max) then ! a sublinear decrease
					deriv_max=-deriv_test2
					deriv_min=0d0
					stage=2
				else if (-deriv_test1<deriv_min) then ! a superlinear decrease
					deriv_max=0d0
					deriv_min=-deriv_test1
					stage=2
				end if
			else if (deriv_min==0d0) then
				if (-deriv_test2>deriv_max) then ! continuation of a sublinear decrease
					deriv_max=-deriv_test2
				else if (-deriv_test1<deriv_max) then ! an inflection
					if (nInfl1==nInfl1_max) exit
					deriv_min=-deriv_test1
					deriv_max=0d0
					nInfl1=nInfl1+1
				end if
			else if (deriv_max==0d0) then
				if (-deriv_test1<deriv_min) then ! continuation of a superlinear decrease
					deriv_min=-deriv_test1
				else if (-deriv_test2>deriv_min) then ! an inflection
					if (nInfl2==nInfl2_max) exit
					deriv_max=-deriv_test2
					deriv_min=0d0
					nInfl2=nInfl2+1
				end if
			end if
		end if
	else if (deriv_test1>0d0) then ! an increase
		if (max_min_ratio_thr>=1d0.and.max_min_ratio>max_min_ratio_thr.and.theta(n)>theta_incr_max) exit ! in this case, an increase is not allowed
		if (deriv_prev<0d0) then ! a minimum
			if (nExtr==nExtr_max) exit
			if (max_min_ratio_thr>=1d0.and.max_min_ratio>max_min_ratio_thr) exit ! in this case, a minimum is not allowed
			nExtr=nExtr+1
			deriv_max=deriv_test1 ! a superlinear increase
			deriv_min=0d0
			stage=2
		else if (n>=n_start2) then
			if (deriv_prev==0d0) then
				deriv_max=deriv_test1
				deriv_min=deriv_test2
				stage=1
			else if (stage==1) then ! the curvature has not been determined yet
				if (deriv_test1>deriv_max) then ! a superlinear increase
					deriv_max=deriv_test1
					deriv_min=0d0
					stage=2
				else if (deriv_test2<deriv_min) then ! a sublinear increase
					deriv_max=0d0
					deriv_min=deriv_test2
					stage=2
				end if
			else if (deriv_min==0d0) then
				if (deriv_test1>deriv_max) then ! continuation of a superlinear increase
					deriv_max=deriv_test1
				else if (deriv_test2<deriv_max) then ! an inflection
					if (nInfl1==nInfl1_max) exit
					deriv_min=deriv_test2
					deriv_max=0d0
					nInfl1=nInfl1+1
				end if
			else if (deriv_max==0d0) then
				if (deriv_test2<deriv_min) then ! continuation of a sublinear increase
					deriv_min=deriv_test2
				else if (deriv_test1>deriv_min) then ! an inflection
					if (nInfl2==nInfl2_max) exit
					deriv_max=deriv_test1
					deriv_min=0d0
					nInfl2=nInfl2+1
				end if
			end if
		end if
	else
		deriv=0d0
	end if
	if (deriv/=0d0) then
		theta_prev=theta(n)
		dcs_prev=dcs(n)
		dcs_ref_prev=dcs_ref(n)
		deriv_prev=deriv
	end if
end do
if (n<=npoints) n_infl=n ! The DCS has an irregular shape
return
end

subroutine Spline_fit(x,y,yerr,n,lg_x,lg_y,rel,knots,nKnots_min,nKnots_max,nKnots,nInt_max,spline_wt_thr,s,err,y_appr,n_fitted,SSE_wt,SSE,&
	x_excl,y_excl,n_excl,maxRelDev,x_maxRelDev,maxRelDev_excl,x_maxRelDev_excl,z,res,np,x_spline,y_spline,ier)
implicit none
integer n,m,nKnots_min,nKnots_max,nKnots,nInt_max,nInt,n_fitted,ier,n_excl,i,np
double precision x(n),y(n),yerr(n),spline_wt_thr,wt(n),knots(0:nInt_max),s(-1:nInt_max+1),err(-1:nInt_max+1),y_appr(n),SSE_wt,SSE
double precision x_excl(n),y_excl(n),maxRelDev,x_maxRelDev,maxRelDev_excl,x_maxRelDev_excl,z,res
double precision x2(n),y2(n),der2(nInt_max+1),argVal,splineVal,relDev,delta_nKnots
double precision delta_x,x_start,x_spline(*),y_spline(*)
logical lg_x,lg_y,rel
if (n<8) then
	print '(A)', 'Error in subroutine SPLINE_FIT: the number of grid points is too small (should be at least 8).'
		print *
	stop
end if
if (lg_x) then
	x2(1:n)=dlog10(x(1:n))
else
	x2(1:n)=x(1:n)
end if
if (lg_y) then
	if (rel) then
		print '(A)', 'Error in subroutine SPLINE_FIT: the option "rel=.TRUE." is incompatible with the option "lg_y=.TRUE.".'
		print *
		stop
	end if
	y2(1:n)=dlog10(y(1:n))
else
	y2(1:n)=y(1:n)
end if
do i=1,n
	wt(i)=1d0
	if (rel) wt(i)=1d0/y(i)**2
	if (spline_wt_thr/=0d0.and.dabs(yerr(i))>dabs(spline_wt_thr)) wt(i)=wt(i)*(spline_wt_thr/yerr(i))**2
end do
do m=nKnots_max,nKnots_min,-1
	nKnots=m
	if (m<0) nKnots=(n-1)/(-m)+1
	if (nKnots<2) then
		print '(A)', 'Error in subroutine SPLINE_FIT: the number of spline knots is too small (should be at least 2).'
		print *
		stop
	end if
	if (nKnots>n-3) cycle
	nInt=nKnots-1
	delta_nKnots=dble(n-1)/nInt
	do i=0,nInt
		knots(i)=x2(idnint(1d0+i*delta_nKnots))
	end do
	call SplineFit0(x2,y2,wt,n,1,n,nInt,knots,s,err,y_appr,n_fitted,SSE_wt,SSE,ier)
	if (ier==0) exit
end do
if (nKnots>n-3) then
	print '(A)', 'Error in subroutine SPLINE_FIT: the difference of the number of grid points and the number of spline knots is too small (should be at least 3).'
	print *
	stop
end if
maxRelDev=0d0
x_maxRelDev=0d0
do i=1,n
	if (lg_y) y_appr(i)=1d1**y_appr(i)
	relDev=y_appr(i)/y(i)-1d0
	if (dabs(relDev)>maxRelDev) then
		maxRelDev=relDev
		x_maxRelDev=x(i)
	end if
end do
call spl(knots(0:nInt),s(0:nInt),nKnots,s(-1),s(nKnots),der2)
argVal=z
if (lg_x) argVal=dlog10(argVal)
call splint(knots(0:nInt),s(0:nInt),s(-1),der2,nKnots,argVal,res)
if (lg_y) res=1d1**res
maxRelDev_excl=0d0
x_maxRelDev_excl=0d0
do i=1,n_excl
	argVal=x_excl(i)
	if (lg_x) argVal=dlog10(argVal)
	call splint(knots(0:nInt),s(0:nInt),s(-1),der2,nKnots,argVal,splineVal)
	if (lg_y) splineVal=1d1**splineVal
	relDev=splineVal/y_excl(i)-1d0
	if (dabs(relDev)>dabs(maxRelDev_excl)) then
		maxRelDev_excl=relDev
		x_maxRelDev_excl=x_excl(i)
	end if
end do
if (np>=1) then
	delta_x=0d0
	if (lg_x) then
		x_start=dlog10(x(1))
		if (np>=2) delta_x=dlog10(x(n)/x(1))/(np-1)
	else
		x_start=x(1)
		if (np>=2) delta_x=(x(n)-x(1))/(np-1)
	end if
	do i=1,np
		x_spline(i)=x_start+(i-1)*delta_x
		call splint(knots(0:nInt),s(0:nInt),s(-1),der2,nKnots,x_spline(i),y_spline(i))
		if (lg_y) y_spline(i)=1d1**y_spline(i)
	end do
	if (lg_x) x_spline(1:np)=1d1**x_spline(1:np)
end if
if (lg_x) knots(0:nInt)=1d1**knots(0:nInt)
return
end

subroutine SplineFit0(x,y,wt,n_all,n_start,n,nInt,knots,s,err,y_appr,n_fitted,SSE_wt,SSE,ier)
implicit none
external BasisFunctions0,BasisFunctions0_QP
integer n_all,n_start,n_end,n,nInt,n_fitted,i,j,m,ier
integer nKnots,start_knot,end_knot,nVars,start_var,end_var
double precision x(n_all),y(*),wt(*),y_err(n_all),wt_lo(n_all),knots(0:nInt),s(-1:nInt+1),s_lo(-1:nInt+1),err(-1:nInt+1),y_appr(*),y_appr_err(n_all)
double precision tx(1801),h(-1:451),der(-1:452,-1:452),dummy(1),sum_fact,SSE_wt,SSE,maxAbsDev,maxRelDev
integer jx(1801),i_abs,i_rel
common /basis/ h,der,tx,jx,start_knot,start_var
logical init_LinReg,init_wt
wt_lo=0d0
ier=0
n_end=n_start+n-1
m=nInt+1
j=0
jx(n_start)=0
do i=n_start+1,n_end
	if (j<nInt-1) then
		if (x(n_start+1)>x(n_start)) then
			do while(x(i)>knots(j+1)+1d-12*dabs(knots(j+1)))
				j=j+1
			end do
		else
			do while(x(i)<knots(j+1)-1d-12*dabs(knots(j+1)))
				j=j+1
			end do
		end if
	end if
	jx(i)=j
end do
start_knot=0
end_knot=nInt
nKnots=m
if (n_start>1) jx(1:n_start-1)=0
if (n_end<n_all) jx(n_end+1:n_all)=nInt-1
do i=0,end_knot-1
	h(i)=knots(i+1)-knots(i)
end do
do i=1,n_all
	tx(i)=(x(i)-knots(jx(i)))/h(jx(i))
end do
start_var=-1 ! corresponds to the first derivative at x = knots(0)
end_var=m ! corresponds to the first derivative at x = knots(nInt)
nVars=m+2 ! values of the spline at the m knots and the values of the first derivative at the two endpoints
call Derivatives0(h,start_knot,end_knot,start_var,end_var,der)
init_LinReg=.true.
!call LinReg(x,y,wt,.false.,y_err,n_all,n_start,n,nVars,5,BasisFunctions0,1,dummy,.false.,sum_fact,s(start_var:end_var),err(start_var:end_var),&
!	y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.false.,.false.,.true.,init_LinReg,init_wt,ier)
call LinReg_QP(x,y,wt,wt_lo,.false.,y_err,n_all,n_start,n,nVars,5,BasisFunctions0_QP,1,dummy,.false.,sum_fact,s(start_var:end_var),s_lo(start_var:end_var),err(start_var:end_var),&
	y_appr,y_appr_err,n_fitted,SSE_wt,SSE,maxAbsDev,i_abs,maxRelDev,i_rel,.false.,.false.,.true.,init_LinReg,init_wt,ier)
return
end

subroutine Tridiag(a,b,c,d,n,x)
implicit none
integer n,i
double precision a(n),b(n),c(n),d(n),x(n),c2(n),d2(n)
if (n<=0) return
d2(1)=d(1)/b(1)
if (n==1) then
	x(1)=d2(1)
	return
end if
c2(1)=c(1)/b(1)
do i=2,n-1
	c2(i)=c(i)/(b(i)-a(i)*c2(i-1))
	d2(i)=(d(i)-a(i)*d2(i-1))/(b(i)-a(i)*c2(i-1))
end do
x(n)=(d(n)-a(n)*d2(n-1))/(b(n)-a(n)*c2(n-1))
do i=n-1,1,-1
	x(i)=d2(i)-c2(i)*x(i+1)
end do
return
end

subroutine Derivatives0(h,start_knot,end_knot,start_var,end_var,der)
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
implicit none
double precision h(-1:451),a(-1:452),b(-1:452),c(-1:452),d(-1:452),der(-1:452,-1:452)
integer start_knot,end_knot,nKnots,start_var,end_var,i,j
nKnots=end_knot-start_knot+1
b(start_knot)=2d0*h(start_knot)
c(start_knot)=h(start_knot)
do j=start_knot+1,end_knot-1
	a(j)=h(j-1)
	b(j)=2d0*(h(j-1)+h(j))
	c(j)=h(j)
end do
if (start_knot+1<=end_knot) then
	a(end_knot)=h(end_knot-1)
	b(end_knot)=2d0*h(end_knot-1)
end if
do i=start_var,end_var
	d(start_knot:end_knot)=0d0
	if (i<start_knot) then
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

subroutine BasisFunctions0(dummy_x,g,m,n_used) ! m = end_var-start_var+1, n_used=n_end-n_start+1
implicit none
integer m,n_used,jx(1801),start_knot,start_var,end_var,i,i2,j,n
double precision dummy_x(n_used),g(0:m-1,n_used),h(-1:451),der(-1:452,-1:452),tx(1801),t,t1,c,d,h2
common /basis/ h,der,tx,jx,start_knot,start_var
end_var=start_var+m-1
do n=1,n_used
	j=jx(n)
	h2=h(j)**2
	t=tx(n)
	t1=1d0-t
	c=(t1**3-t1)/6d0
	d=(t**3-t)/6d0
	do i=start_var,end_var
		i2=i-start_var
		g(i2,n)=h2*(c*der(j,i)+d*der(j+1,i))
		if (i==j) then
			g(i2,n)=g(i2,n)+t1
		else if (i==j+1) then
			g(i2,n)=g(i2,n)+t
		end if
	end do
end do
return
end

subroutine BasisFunctions0_QP(dummy_x,g,m,n_used) ! m = end_var-start_var+1, n_used=n_end-n_start+1
use quadruple_precision
implicit none
integer m,n_used,jx(1801),start_knot,start_var,end_var,i,i2,j,n
double precision dummy_x(n_used),h(-1:451),der(-1:452,-1:452),tx(1801)
common /basis/ h,der,tx,jx,start_knot,start_var
type (quad) g(0:m-1,n_used),t,t1,c,d,h2,one,six
one=quad(1d0,0d0)
six=quad(6d0,0d0)
end_var=start_var+m-1
do n=1,n_used
	j=jx(n)
	h2=h(j)**2
	t=tx(n)
	t1=one-t
	c=(t1**3-t1)/six
	d=(t**3-t)/six
	do i=start_var,end_var
		i2=i-start_var
		g(i2,n)=h2*(c*der(j,i)+d*der(j+1,i))
		if (i==j) then
			g(i2,n)=g(i2,n)+t1
		else if (i==j+1) then
			g(i2,n)=g(i2,n)+t
		end if
	end do
end do
return
end

subroutine spl(x,y,n,yp1,ypn,y2)
implicit none
INTEGER n,NMAX,j
double precision yp1,ypn,x(n),y(n),y2(n),a(n-1),b(n-1),c(n-1),d(n-1),hm,hp,h2,dm,dp,hm_1,hp_1,h2_1,dm_1,hm_n,hp_n,h2_n,dp_n
PARAMETER (NMAX=6000)
if (n<=3) then
	if (n<=1) then
		return
	else if (n==2) then
		if (yp1<-0.99d30.or.ypn<-0.99d30) return
	else if (yp1<-0.99d30.and.ypn<-0.99d30) then
		return
	end if
end if
if (n>=NMAX) then
	print '(''Error in subroutine SPL: the value of n (='',I5,'') is too large. It must be less than '',I4''.'')', n, NMAX
	print *
	stop
end if

hp=x(2)-x(1)
if (n==2) then
	dp=(y(2)-y(1))/hp
	if (yp1<=0.99d30.and.ypn<=0.99d30) then
		y2(1)=(2d0/hp)*(3d0*dp-2d0*yp1-ypn)
		y2(2)=(2d0/hp)*(yp1+2d0*ypn-3d0*dp)
	else if (yp1>0.99d30.and.ypn<=0.99d30) then
		y2(1)=0d0
		y2(2)=(3d0/hp)*(ypn-dp)
	else if (yp1<=0.99d30.and.ypn>0.99d30) then
		y2(1)=(3d0/hp)*(dp-yp1)
		y2(2)=0d0
	else ! yp1>0.99d30.and.ypn>0.99d30
		y2(1)=0d0
		y2(2)=0d0
	end if
	return
end if

do j=2,n-1
	hm=hp
	hp=x(j+1)-x(j)
	h2=x(j+1)-x(j-1)
	if (j>2) a(j)=hm/6d0
	b(j)=h2/3d0
	if (j<n-1) c(j)=hp/6d0
	dp=(y(j+1)-y(j))/hp
	dm=(y(j)-y(j-1))/hm
	d(j)=dp-dm
end do

if (yp1<-0.99d30) then ! "not-a-knot" boundary condition (continuity of the third derivative at the second knot)
	hm_1=x(2)-x(1)
	hp_1=x(3)-x(2)
	h2_1=hm_1/hp_1
	b(2)=b(2)+hm_1*(1d0+h2_1)/6d0
	c(2)=c(2)-hm_1**2/(hp_1*6d0)
else if (yp1<=0.99d30) then ! specified first derivative at the first knot
	hm_1=x(2)-x(1)
	b(2)=b(2)-hm_1/12d0
	dm_1=(y(2)-y(1))/hm_1
	d(2)=d(2)+0.5d0*(yp1-dm_1)
else ! "natural" spline (zero second derivative at the first knot)
	! no modifications required
end if
if (ypn<-0.99d30) then ! "not-a-knot" boundary condition (continuity of the third derivative at the next-to-last knot)
	hm_n=x(n-1)-x(n-2)
	hp_n=x(n)-x(n-1)
	h2_n=hp_n/hm_n
	b(n-1)=b(n-1)+hp_n*(1d0+h2_n)/6d0
	a(n-1)=a(n-1)-hp_n**2/(hm_n*6d0)
else if (ypn<=0.99d30) then ! specified first derivative at the last knot
	hp_n=x(n)-x(n-1)
	b(n-1)=b(n-1)-hp_n/12d0
	dp_n=(y(n)-y(n-1))/hp_n
	d(n-1)=d(n-1)+0.5d0*(dp_n-ypn)
else ! "natural" spline (zero second derivative at the last knot)
	! no modifications required
end if

call Tridiag(a(2:n-1),b(2:n-1),c(2:n-1),d(2:n-1),n-2,y2(2:n-1))

if (yp1<-0.99d30) then ! "not-a-knot" boundary condition (continuity of the third derivative at the second knot)
	y2(1)=y2(2)*(1d0+h2_1)-y2(3)*h2_1
else if (yp1<=0.99d30) then ! specified first derivative at the first knot
	y2(1)=(3d0/hm_1)*(dm_1-y2(2)*hm_1/6d0-yp1)
else ! "natural" spline (zero second derivative at the first knot)
	y2(1)=0d0
end if
if (ypn<-0.99d30) then ! "not-a-knot" boundary condition (continuity of the third derivative at the next-to-last knot)
	y2(n)=y2(n-1)*(1d0+h2_n)-y2(n-2)*h2_n
else if (ypn<=0.99d30) then ! specified first derivative at the last knot
	y2(n)=(3d0/hp_n)*(ypn-dp_n-y2(n-1)*hp_n/6d0)
else ! "natural" spline (zero second derivative at the last knot)
	y2(n)=0d0
end if

return
end

SUBROUTINE splint(xa,ya,yp1,y2a,n,x,y)
! Based on the subroutine from "Numerical Recipes in Fortran 77: The Art of Scientific Computing. Second Edition"
! by William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery (1997)]. The changes in
! comparison with the original code include the use of double precision, Fortran 90 style, and an additional code.
implicit none
INTEGER n
double precision x,y,xa(*),y2a(*),ya(*),yp1
! Given the arrays xa(1:n) and ya(1:n) of length n, which tabulate a function (with the
! xai 's in order), and given the array y2a(1:n), which is the output from spline above,
! and given a value of x, this routine returns a cubic-spline interpolated value y.
INTEGER k,khi,klo
double precision a,b,h
! *** The following part is an addition to the original subroutine "splint" ***
if (n==1) then ! linear extrapolation from the interval preceding x=xa(1)
	y=ya(1)+yp1*(x-xa(1))
	return
else if (x>=xa(n)) then ! extrapolate from the last interval
	klo=n-1
	khi=n
! *****************************************************************************
else ! This is where the body of the original subroutine from "Numerical Recipes" starts.
	klo=1				! We will find the right place in the table by means of bisection.
	khi=n				! This is optimal if sequential calls to this routine are at random
	1 if (khi-klo>1) then	!	values of x. If sequential calls are in order, and closely
		k=(khi+klo)/2		!	spaced, one would do better to store previous values of
		if(xa(k)>x)then	!	klo and khi and test if they remain appropriate on the
			khi=k		!	next call.
		else
			klo=k
		endif
	goto 1
	endif				! klo and khi now bracket the input value of x.
end if
h=xa(khi)-xa(klo)
if (h==0d0) stop 'bad xa input in splint' ! The xa's must be distinct.
a=(xa(khi)-x)/h		! Cubic spline polynomial is now evaluated.
b=(x-xa(klo))/h
y=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**2)/6d0
return
END

subroutine NuclearParameters(Z,T,Ep,msg_mode)
implicit none
external rho_n_deg_r
double precision Z,T(2),Ep,atomic_mass(100),electron_mass,emc2,Compton,E,k,p(2)
integer msg_mode,n,atomic_number
data atomic_mass/&
1.008d0,	4.0026d0,	6.94d0,		9.0122d0,	10.81d0,	12.011d0,	14.007d0,	15.999d0,	18.998d0,	20.18d0,&
22.99d0,	24.305d0,	26.982d0,	28.085d0,	30.974d0,	32.06d0,	35.45d0,	39.95d0,	39.098d0,	40.078d0,&
44.956d0,	47.867d0,	50.942d0,	51.996d0,	54.938d0,	55.845d0,	58.933d0,	58.693d0,	63.546d0,	65.38d0,&
69.723d0,	72.63d0,	74.922d0,	78.971d0,	79.904d0,	83.798d0,	85.468d0,	87.62d0,	88.906d0,	91.224d0,&
92.906d0,	95.95d0,	97d0,		101.07d0,	102.91d0,	106.42d0,	107.87d0,	112.41d0,	114.82d0,	118.71d0,&
121.76d0,	127.6d0,	126.9d0,	131.29d0,	132.91d0,	137.33d0,	138.91d0,	140.12d0,	140.91d0,	144.24d0,&
145d0,		150.36d0,	151.96d0,	157.25d0,	158.93d0,	162.5d0,	164.93d0,	167.26d0,	168.93d0,	173.05d0,&
174.97d0,	178.49d0,	180.95d0,	183.84d0,	186.21d0,	190.23d0,	192.22d0,	195.08d0,	196.97d0,	200.59d0,&
204.38d0,	207.2d0,	208.98d0,	209d0,		210d0,		222d0,		223d0,		226d0,		227d0,		232.04d0,&
231.04d0,	238.03d0,	237d0,		244d0,		243d0,		247d0,		247d0,		251d0,		252d0,		257d0/
data electron_mass/5.48579909065d-4/,emc2/0.5109989461d0/,Compton/386.1592679588d0/
double precision mass,Rn,lred_Rn_thr,Rn_max,Rc,R_1,R_2,factor_Fn,bp_n(5000),Vn(5000)
integer nuclear_model,Rn_grid,deg_r,nVn
common /nuclear_parms/ mass,Rn,lred_Rn_thr,Rn_max,Rc,Rn_grid
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model
common /rho_n_deg_r_parms/ deg_r
common /V_scr_nuclear/ bp_n,Vn,nVn
double precision a(1),b(1),epsabs,epsrel,res(2),abserr(1)
integer :: maxpts=150000,nw,neval,ier
double precision, allocatable :: work(:)
character*40 nuclear_model_name(3)
data nuclear_model_name/'Uniform','Helm''s uniform-uniform','Fermi'/
if (Rc/=0d0) return
nVn=0
Rn=Rn/Compton
Rn_max=Rn_max/Compton
Rc=0d0
R_1=0d0
R_2=0d0
if (nuclear_model==0) then
	lred_Rn_thr=0d0
	Rc=-1d0 ! in order to skip any processing in a subsequent call to this subroutine
	return
end if
if (iabs(nuclear_model)>3) then
	print '(A)', 'Error: |nuclear_model| cannot be greater than 3.'
	print *
	stop
end if
if (Rn<0d0) then
	print '(A)', 'Error: parameter "Rn" cannot be negative.'
	print *
	stop
end if
if (Rn_grid<10.or.Rn_grid>5000) then
	print '(A)', 'Error: illegal value of parameter "Rn_grid" (it must belong to the interval 10 <= Rn_grid <= 5000).'
	print *
	stop
end if
if (Rn==0d0) then
	if (mass<0d0) then
		print '(A)', 'Error: parameter "A" cannot be negative.'
		print *
		stop
	end if
	if (mass==0d0) then
		atomic_number=idnint(Z)
		if (atomic_number>=1.and.atomic_number<=100.and.dabs(atomic_number-Z)<1d-10) then
			mass=atomic_mass(atomic_number)
!			mass=atomic_mass(atomic_number)-atomic_number*electron_mass
		else
			print '(A)', 'Error: if neither the nuclear radius nor the mass number is specified explicitly, then parameter "Z" must be an integer number from 1 to 100.'
			print *
			stop
		end if
	end if
	Rn=1.07d0*mass**(1d0/3d0)
	Rn=Rn/Compton
end if
if (nuclear_model<0) then
	k=Ep/emc2
	do n=1,2
		E=T(n)/emc2
		p(n)=dsqrt((E+2d0)*E)
	end do
	if (1d0/(p(1)*Rn)>lred_Rn_thr) then
		nuclear_model=0
		Rc=-1d0 ! in order to skip any processing in a subsequent call to this subroutine
		return
	else
		nuclear_model=-nuclear_model 
	end if
else
	lred_Rn_thr=0d0
end if
if (nuclear_model==1) then ! uniform distribution
	R_2=2d0/Compton
	R_1=Rn*dsqrt((1d0+(5d0*R_2**2)/(2d0*Rn**2))/(1d0+(3d0*R_2**2)/(4d0*Rn**2)))
	R_2=0d0
	Rc=R_1
	if (Rn_max<Rc) then
		print '(A)', 'Error: parameter "Rn_max" (the radial endpoint of the nuclear grid) cannot be less than the cutoff radius of the nuclear charge distribution.'
		print *
		stop
	end if
else if (nuclear_model==2) then ! Helm's uniform-uniform distribution
	R_1=0.962d0*Rn+(0.435d0/Compton)
	R_2=2d0/Compton
	Rc=R_1+R_2
	if (Rn_max<Rc) then
		print '(A)', 'Error: parameter "Rn_max" (the radial endpoint of the nuclear grid) cannot be less than the cutoff radius of the nuclear charge distribution.'
		print *
		stop
	end if
else ! Fermi distribution
	if (Rn_max<Rn) then
		print '(A)', 'Error: parameter "Rn_max" (the cutoff radius of the nuclear charge distribution) cannot be less than the mean nuclear radius.'
		print *
		stop
	end if
	Rc=Rn_max
	R_1=-Rn
	R_2=2.4d0/(4d0*dlog(3d0))/Compton
end if
if (msg_mode>=0) then
	if (msg_mode==0) call SaveCurTime()
	print '(A,'' distribution of nuclear charge will be used.'')', trim(nuclear_model_name(nuclear_model)) 
	if (msg_mode==0) call AdjustStartTime()
end if
deg_r=2
a(1)=0d0
b(1)=Rc
nw=(maxpts/30+1)*5+8
allocate(work(nw))
factor_Fn=1d0
if (nuclear_model>1) then
	call ADAPT(1,1,a,b,15,maxpts,rho_n_deg_r,0d0,1d-12,2,nw,0,res,absErr,nEval,ier,work)
	if (ier/=0) then
		print '(A)', 'An error occurred during numerical integration of the nuclear charge distribution.'
		print *
		stop
	end if
	factor_Fn=1d0/res(1)
end if
do n=1,Rn_grid
	bp_n(n)=(Rn_max/Rn_grid)*n
	if (bp_n(n)>=Rc*(1d0-1d-12)) then
		if (n<3) then
			print '(A)', 'Error: the number of grid points inside the nuclear charge distribution is too small.'
			print *
			stop
		end if
		bp_n(n)=Rc
		bp_n(n-1)=0.5d0*(bp_n(n-2)+bp_n(n))
		nVn=n
		exit
	end if
end do
do n=1,nVn
	if (bp_n(n)>=Rc*(1d0-1d-12)) then
		Vn(n)=0d0
		cycle
	end if
	if (nuclear_model==1) then
		Vn(n)=0.5d0*(bp_n(n)/Rc)*(3d0-(bp_n(n)/Rc)**2)-1d0
	else
		deg_r=2
		a(1)=0d0
		b(1)=bp_n(n)
		epsabs=0d0
		epsrel=1d-12
		call ADAPT(1,1,a,b,15,maxpts,rho_n_deg_r,epsabs,epsrel,2,nw,0,res(2),absErr,nEval,ier,work)
		if (ier==0) then
			deg_r=1
			a(1)=bp_n(n)
			b(1)=Rc
			if (res(2)>=0.5d0) then
				epsabs=dmax1(epsrel*dabs(res(2)),abserr(1))/bp_n(n)
				epsrel=0d0
			end if
			call ADAPT(1,1,a,b,15,maxpts,rho_n_deg_r,epsabs,epsrel,2,nw,0,res(1),absErr,nEval,ier,work)
			Vn(n)=res(2)+bp_n(n)*res(1)-1d0
		end if
		if (ier/=0) then
			print '(A)', 'An error occurred during numerical integration of the nuclear charge distribution.'
			print *
			stop
		end if
	end if
end do
return
end

subroutine rho_n_deg_r(ndim,r,numfun,funvls)
implicit none
integer ndim,numfun,deg_r
double precision r(1),funvls(1),rho_n
common /rho_n_deg_r_parms/ deg_r
if (deg_r==1) then
	funvls(1)=rho_n(r(1))*r(1)
else if (deg_r==2) then
	funvls(1)=rho_n(r(1))*r(1)**2
else ! deg_r = 4
	funvls(1)=rho_n(r(1))*r(1)**4
end if
return
end

function rho_n(r)
implicit none
integer nuclear_model,nucl
double precision rho_n,r,R_1,R_2,factor_Fn,rho,pi,R1_2,R2_2,rpR1,rmR1,rpR2,rmR2
data pi/3.1415926535897932384626433832795d0/
common /rho_n_parms/ R_1,R_2,factor_Fn,nuclear_model
nucl=iabs(nuclear_model)
if (nucl==1) then ! uniform distribution
	if (r<=R_1) then
		rho=3d0/(4d0*pi*R_1**3)
	else
		rho=0d0
	end if
else if (nucl==2) then ! Helm's uniform-uniform distribution
	if (r<R_1-R_2) then
		rho=1d0
	else if (r<R_1+R_2) then
		R2_2=R_2**2
		rpR1=(r+R_1)**2-R2_2+2*r*R_1
		rmR1=((r-R_1)**2-R2_2)**2
		R1_2=R_1**2
		rpR2=(r+R_2)**2-R1_2+2*r*R_2
		rmR2=((r-R_2)**2-R1_2)**2
		rho=(rpR1*rmR1+rpR2*rmR2)/(32d0*r**3*R_2**3)
	else
		rho=0d0
	end if
else if (nucl==3) then ! Fermi distribution
	rho=1d0/(dexp((r+R_1)/R_2)+1d0)
else
	print '(''Error in subroutine rho_n: illegal value of variable "nuclear_model" ('',I2,'').'')', nuclear_model
	print *
	stop
end if
rho_n=factor_Fn*rho
return
end

subroutine ReadHeader(fileID,nCols_max,nCols,headers,ier)
implicit none
integer fileID,nCols_max,nCols,ier,length
character(256) headers(nCols_max)
character(1) tab,ch,ch_prev
tab=char(9)
nCols=0
ch_prev=tab
read(fileID,'(A1)',iostat=ier,advance='NO')ch
do while(ier==0)
	if (ch==' '.or.ch==tab) then
		ch_prev=ch
		read(fileID,'(A1)',iostat=ier,advance='NO')ch
		cycle
	end if
	if (ch_prev==' '.or.ch_prev==tab) then
		nCols=nCols+1
		if (nCols>nCols_max) then
			ier=1
			return
		end if
		length=0
		headers(nCols)(1:256)=' '
	end if
	length=length+1
	headers(nCols)(length:length)=ch
	ch_prev=ch
	read(fileID,'(A1)',iostat=ier,advance='NO')ch
end do
!read(fileID,*,iostat=ier)
return
end

subroutine TabPositions(fn,fileID,lineNum,nTabs_max,nTabs,tabPos,ier,stoponError)
implicit none
character*256 fn
integer fileID,lineNum,nTabs_max,nTabs,tabPos(nTabs_max),n,pos,ier0,ier
character(1) tab,ch
logical stoponError,tabAtEnd
ier=0
tab=char(9)
n=0
pos=0
read(fileID,'(A1)',iostat=ier0,advance='NO')ch
do while(ier0==0)
	pos=pos+1
	if (ch==tab) then
		n=n+1
		if (n>nTabs) then
			nTabs=n
			if (nTabs>nTabs_max) then
				ier=1
				exit
			end if
			tabPos(nTabs)=pos
		else if (pos/=tabPos(n)) then
			ier=2
			exit
		end if
	end if
	read(fileID,'(A1)',iostat=ier0,advance='NO')ch
end do
if (ier==0) then
	tabAtEnd=.false.
	if (n>0) then
		if (pos==tabPos(n)) tabAtEnd=.true.
	end if
	if (.not.tabAtEnd) then ! if the line does not end with a tab, then the end-of-line character is treated as a tab
		if (n==nTabs) then
			nTabs=nTabs+1
			if (nTabs>nTabs_max) then
				ier=1
			else
				tabPos(nTabs)=pos+1
			end if
		else if (pos+1/=tabPos(n+1)) then
			ier0=0
			if (pos==0) then ! check if this is the last line of the file
				read(fileID,*,iostat=ier0)
				if (ier0==0) backspace(fileID)
			end if
			if (ier0==0) ier=2 ! empty lines are not allowed, except at the end of the file
		end if
	end if
	backspace(fileID)
end if
if (ier/=0) then
	if (stopOnError) then
		if (ier==1) then
			print '(''An error occurred while reading line No.'',I7,'' of file "'',A,''": the number of tabs is too large.'')', lineNum,trim(fn)
		else ! ier = 2 
			print '(''An error occurred while reading line No.'',I7,'' of file "'',A,''": tab positions or length of this line are not consistent with format of the previous lines.'')', lineNum,trim(fn)
		end if
		print *
		stop
	else 
		print *
		if (ier==1) then
			print '(''Warning: the number of tabs in line No.'',I7,'' of file "'',A,''" is too large.'')', lineNum,trim(fn)
		else if (lineNum<=1) then
			print '(''Warning: tab positions or length of the first line of file "'',A,''" are not consistent with format of the last line.'')', trim(fn)
		else
			print '(''Warning: tab positions or length of line No.'',I7,'' of file "'',A,''" are not consistent with format of the previous lines.'')', lineNum,trim(fn)
		end if
		print *
	end if
end if
return
end

subroutine CheckFileFormat(fn,fileID,nLines_max)
implicit none
character*256 fn
integer fileID,nLines,nLines_max,nTabs,nTabs_max
parameter (nTabs_max=100)
integer tabPos(nTabs_max),ier
! The current position must be at the end of the file
backspace(fileID)
nTabs=0
call TabPositions(fn,fileID,0,nTabs_max,nTabs,tabPos,ier,.false.)
if (ier==0) then
	rewind(fileID)
	nLines=1
	do while(ier==0.and.nLines<=nLines_max)
		call TabPositions(fn,fileID,nLines,nTabs_max,nTabs,tabPos,ier,.false.)
		if (ier==0) then
			nLines=nLines+1
			read(fileID,*,iostat=ier)
		end if
	end do
end if
return
end

subroutine WriteErrorMessage(fn,n,nWriteAttempts_max,create)
implicit none
character*256 fn
integer n,nWriteAttempts_max
logical, optional :: create
logical cr
if (present(create)) then
	cr=create
else
	cr=.false.
end if
call SaveCurTime()
if (cr) then
	print '(''An attempt to open file "'',A,''" failed (attempt No.'',I3,'' of'',I3,'').'')', trim(fn),n,nWriteAttempts_max
else
	print '(''An attempt to write to file "'',A,''" failed (attempt No.'',I3,'' of'',I3,''). Close the file if it is open in another program.'')', trim(fn),n,nWriteAttempts_max
end if
print *
call AdjustStartTime()
if (n<nWriteAttempts_max) call sleep(2)
return
end

subroutine Delete_S_int(Z,E,Ep,prefix,suffix)
! Deletes the S integral data files with the names defined by the formal parameters
implicit none
integer i,Z,ier,unlink
character(256) prefix,suffix,suffix2,fileName0,FileNameRoot
character(512) fileName
logical exists
double precision E(2),Ep
if (trim(prefix)/='.') then
	fileName=FileNameRoot(Z,E(1),Ep)
	fileName0=trim(prefix)//'S_integrals_'//trim(fileName)//trim(suffix)
else
	fileName0=suffix
end if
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
	if (exists) ier=unlink(fileName)
end do
end

subroutine mpgetprecwords(nw)
implicit none
integer nw, mpnw
common /curprec/ mpnw
nw=mpnw
return
end

subroutine mpgetprec(nd)
use mpmodule
implicit none
integer nd, mpnw
common /curprec/ mpnw
if (mpnw<=2) then ! double precision (15 to 21 digits)
	nd=15
else if (mpnw==3) then ! quadruple precision (22 to 36 digits)
	nd=30
else ! multiple precision (>= 37 digits)
	nd=max0(37,int((mpnw-2)*mpdpw))
end if
return
end

subroutine mpsetprecwords(nw)
use mpmodule
implicit none
integer nw, mpnw
common /curprec/ mpnw
if (nw>294) then
	print '(''Error: precision level cannot exceed 294 words, or'',I5,'' digits.'')', int(293*mpdpw)
	stop
end if
mpnw=nw
return
end

subroutine mpsetprec(nd)
use mpmodule
implicit none
integer nd, mpnw
common /curprec/ mpnw
if (nd<=21) then ! double precision
	mpnw=2
else if (nd<=36) then ! quadruple precision
	mpnw=3
else ! multiple precision
	mpnw=nd/mpdpw+2
	if (mpnw>294) then
		print '(''Error: precision level cannot exceed 294 words, or'',I5,'' digits.'')', int(293*mpdpw)
		stop
	end if
end if
return
end
