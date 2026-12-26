	function dlogam(xx)
C Returns the value ln[Gamma(xx)] for xx > 0. [From "Numerical Recipes in C: The Art of Scientific Computing.
C Second Edition" by William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery (1992)]
	implicit double precision(a-h,o-z)
	dimension cof(0:5)
	data cof/76.18009172947146d0,-86.50532032941677d0,
	1	24.01409824083091d0,-1.231739572450155d0,
	1	0.1208650973866179d-2,-0.5395239384953d-5/
	y=xx
	x=xx
	tmp=x+5.5d0
	tmp=tmp-(x+0.5d0)*dlog(tmp)
	ser=1.000000000190015d0
	do j=0,5
		y=y+1d0
		ser=ser+cof(j)/y
	end do
	dlogam=-tmp+dlog(2.5066282746310005d0*ser/x)
	end
