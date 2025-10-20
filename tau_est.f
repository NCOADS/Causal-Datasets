

	subroutine tau_est(tau21, dH1_star, dH1_noise, 
     &		x1, x2, nm, np, dx1, dx2)
c
c	estimation of the normalized information flow series x2 to x1;
c	dt is taken to be 1 (i.e., the resulting T21 should be divided
c	by the real dt).
c
c	on input, 
c	   x1(nm), x2(nm): 1D vectors of size nm, the time series
c	   np: integer >=1, time advance in performing Euler forward 
c	       differencing, e.g., 1, 2. Unless the series are generated
c	       with a highly chaotic deterministic system, np=1 should be
c	       used. 
c	   dx1(nm), dx2(nm): temporally declared 1D arrays
c
c	On output:
c	   tau21:  relative info flow from X2 to X1	(Note: Not X1 -> X2!)
c	   dH1_star: relative contribution from X1 to itself
c		 	(Lyapunov exponent)
c	   dH1_noise: relative noise contribution
c			(noise-to-signal ratio)
c
c Citations: 
c    X. San Liang, 2014: Unraveling the cause-effect relation between time series. Phys. Rev. E 90, 052150.
c    X. San Liang, 2015: Normalizing the causality between time series. Phys. Rev. E 92, 022126.
c    X.S. Liang, 2016: Information flow and causality as rigorous notions ab initio. Phys. Rev. E, 94, 052201.

	integer nm, np
	real x1(nm), x2(nm)
	real T21, err90, err95, err99, dt
	real tau21, dH1_star, dH1_noise, Z
	real C(2,2), dC(2,2)
	real R1(nm), tmp(nm), NI(4,4), invNI(4,4)
	real dx1(nm), dx2(nm)


	dt = 1;	

	nmp = nm-np;

	do n = 1, nmp
	   dx1(n) = (x1(n+np) - x1(n)) / (np * dt)
	   dx2(n) = (x2(n+np) - x2(n)) / (np * dt)
	enddo

	call covariance(C, x1, x2, nmp)

	call mean(x1bar, x1, nmp)
	call mean(x2bar, x2, nmp)
	call mean(dx1bar, dx1, nmp)
	call mean(dx2bar, dx2, nmp)

	do i = 1, 2
	do j = 1, 2
	   dC(i,j) = 0.
	enddo
	enddo

	do n = 1, nmp
	   dC(1,1) = dC(1,1) + (x1(n) - x1bar) * (dx1(n) - dx1bar)
	   dC(1,2) = dC(1,2) + (x1(n) - x1bar) * (dx2(n) - dx2bar)
	   dC(2,1) = dC(2,1) + (x2(n) - x2bar) * (dx1(n) - dx1bar)
	   dC(2,2) = dC(2,2) + (x2(n) - x2bar) * (dx2(n) - dx2bar)
	enddo
	do i = 1, 2
	do j = 1, 2
	   dC(i,j) = dC(i,j) / (nmp-1.)
	enddo
	enddo

	detc = C(1,1) * C(2,2) - C(1,2) * C(2,1)


	a11 = C(2,2) * dC(1,1) - C(1,2) * dC(2,1)
	a12 = -C(1,2) * dC(1,1) + C(1,1) * dC(2,1)
	! a21 = -C(1,2) * dC(1,2) + C(1,1) * dC(2,2)
	! a22 = C(2,2) * dC(1,2) - C(1,2) * dC(2,2)

	a11 = a11 / detc
	a12 = a12 / detc
	! a21 = a21 / detc
	! a22 = a22 / detc

	f1 = dx1bar - a11 * x1bar - a12 * x2bar
	! f2 = dx2bar - a21 * x1bar - a22 * x2bar

	do n = 1, nmp
	R1(n) = dx1(n) - (f1 + a11*x1(n) + a12*x2(n))
	! R2 = dx2 - (f2 + a21*x1 + a22*x2)
	enddo


	call sum2(Q1, R1, R1, nmp)
	! Q1 = sum(R1 .* R1);

	b1 = sqrt(Q1 * dt / nmp)

c
c%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
c covariance matrix of the estimation of (f1, a11, a12, b1)
c%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
c

	NI(1,1) = nmp * dt / b1/b1;
	   call sum2(x11, x1, x1, nmp)
	NI(2,2) = dt/b1/b1 * x11
	   call sum2(x22, x2, x2, nmp)
	NI(3,3) = dt/b1/b1 * x22
	   call sum2(R11, R1, R1, nmp)
	NI(4,4) = 3*dt/b1**4 * R11 - nmp/b1/b1;
	NI(1,2) = dt/b1/b1 * x1bar * nmp
	NI(1,3) = dt/b1/b1 * x2bar * nmp
	   call mean(R1bar, R1, nmp)
	NI(1,4) = 2*dt/b1**3 * R1bar * nmp
	   call sum2(x12, x1, x2, nmp)
	NI(2,3) = dt/b1/b1 * x12
	   call sum2(Rx11, R1, x1, nmp)
	NI(2,4) = 2*dt/b1**3 * Rx11
	   call sum2(Rx12, R1, x2, nmp)
	NI(3,4) = 2*dt/b1**3 * Rx12

	NI(2,1) = NI(1,2)
	NI(3,1) = NI(1,3)    
	NI(3,2) = NI(2,3)
	NI(4,1) = NI(1,4)    
	NI(4,2) = NI(2,4)   
	NI(4,3) = NI(3,4)
c%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

	call inv4(invNI, NI)

	var_a12 = invNI(3,3);		
c
c approx. variance of a12, corr. to variance of T21
c

c
c Information transfer: T21 = C12/C11 * a12
c			T12 = C21/C22 * a21
c

 	T21 = C(1,2)/C(1,1) * (-C(2,1)*dC(1,1) + C(1,1)*dC(2,1)) / detc
c
c T12 = C_infty(2,1)/C_infty(2,2) * (-C(1,2)*dC(2,2) + C(2,2)*dC(1,2)) / detc;
c

	var_T21 = (C(1,2)/C(1,1))**2 * var_a12


c
c From the standard normal distribution table, 
c confidence level alpha=95%, z=1.96
c		           99%, z=2.56
c			   90%, z=1.65
c
	z99 = 2.56
	z95 = 1.96
	z90 = 1.65

	err90 = sqrt(var_T21) * z90
	err95 = sqrt(var_T21) * z95
	err99 = sqrt(var_T21) * z99


	dH1_star = a11
	dH1_noise = b1*b1 / (2. * C(1,1))

	Z = abs(T21) + abs(dH1_star) + abs(dH1_noise)

	tau21 = T21 / Z
	dH1_star = dH1_star / Z
	dH1_noise = dH1_noise / Z
	

	return
	end




	subroutine sum2(sum, x1, x2, nm)
c
c	find sum (x1 .* x2), output to sum
c
	real x1(nm), x2(nm)
	sum = 0.
	do n = 1, nm
	sum = sum + x1(n) * x2(n)
	enddo
	return
	end


	subroutine mean(xbar, x, nm)
c
c	find the mean of series x(nm), xbar
c
	integer nm
	real xbar
	real x(nm)

	xbar = 0.
	do n = 1, nm
	xbar = xbar + x(n)
	enddo

	xbar = xbar / real(nm)

	return
	end

	
	subroutine covariance(cov, x1, x2, nm)
c
c	find the covariance matrix of series x1(nm) and x2(nm)
c
c	on input,
c	   x1(nm), x2(nm): the two time series
c	on output,
c	   cov(2,2): the covariance matrix
c
	integer nm, n
	real cov(2,2), x1(nm), x2(nm)
	real x1bar, x2bar

	call mean(x1bar, x1, nm)
	call mean(x2bar, x2, nm)

	   cov(1,1) = 0.
	   cov(1,2) = 0.
	   cov(2,2) = 0.
	do n = 1, nm
	   cov(1,1) = cov(1,1) + (x1(n) - x1bar) **2
	   cov(1,2) = cov(1,2) + (x1(n) - x1bar) * (x2(n) - x2bar)
	   cov(2,2) = cov(2,2) + (x2(n) - x2bar) **2
	enddo
	   cov(1,1) = cov(1,1) / (nm - 1.)
	   cov(1,2) = cov(1,2) / (nm - 1.)
	   cov(2,2) = cov(2,2) / (nm - 1.)
	   cov(2,1) = cov(1,2)

	return
	end



	subroutine det3(det, A)
c
c	find the determinant of a 3x3 matrix A
c	output the result as det
c
	real A(3,3), det

	det = A(1,1) * A(2,2) * A(3,3) 
     &	    + A(2,1) * A(3,2) * A(1,3)
     &	    + A(3,1) * A(2,3) * A(1,2)
     &	    - A(1,3) * A(2,2) * A(3,1)
     &	    - A(2,3) * A(3,2) * A(1,1)
     &	    - A(3,3) * A(2,1) * A(1,2)
	return
	end


	subroutine cofactor(det, A, i0, j0)
c
c	find the cofactor or signed minor of a 4x4 matrix A
c	with the i0th row and j0th column taken out
c	(i.e., the signed determinant of the minor matrix A)
c
	real A(4,4), det
	real Aminor(3,3)
	integer i0, j0, i, j

	do i = 1, i0-1
	do j = 1, j0-1
	   Aminor(i,j) = A(i,j)
	enddo
	do j = j0+1, 4
	   Aminor(i,j-1) = A(i,j)
	enddo
	enddo

	do i = i0+1, 4
	do j = 1, j0-1
	   Aminor(i-1,j) = A(i,j)
	enddo
	do j = j0+1, 4
	   Aminor(i-1,j-1) = A(i,j)
	enddo
	enddo


	call det3(det, Aminor)

	det = det * (-1)**(i0+j0)

	return
	end


	subroutine inv2(invA, A)
c	
c	invert a 2x2 matrix A and output the result as invA
c
	real A(2,2), invA(2,2)
	det = A(1,1) * A(2,2) - A(1,2) * A(2,1)
	if (det .eq. 0.) then
	   stop 'Error: the 2x2 matrix is singular'
	   return
 	endif
	
	invA(1,1) = A(2,2) / det
	invA(1,2) = -A(1,2) / det
	invA(2,1) = -A(2,1) / det
	invA(2,2) = A(1,1) / det

	return
	end


	subroutine inv4(invA, A)
c	
c	invert a 4x4 matrix A and output the result as invA
c
	real A(4,4), invA(4,4)
	real tmp

	
	det = 0.
	do j = 1, 4
	call cofactor(tmp, A, 1, j)
	det = det + A(1,j) * tmp
	enddo

	if (det .eq. 0.) then
	   stop 'Error: the 4x4 matrix is singular'
	   return
 	endif

	do i = 1, 4
	do j = 1, 4
	   call cofactor(tmp, A, j, i)
	   invA(i,j) = tmp
	   invA(i,j) = invA(i,j) / det
	enddo
	enddo
	
	return
	end



