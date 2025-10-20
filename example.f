c	include 'causality_est.f'
	include 'tau_est.f'


	parameter(nm=100000, nm5000=nm-5000)

	real x1(nm5000), x2(nm5000)
	real dx1(nm5000), dx2(nm5000)

	dt = 0.001

	
	open(1, file='PRE2014.dat')
	do n = 1, 5000
	read(1,*) 
	enddo

	do n = 1, nm5000
 	read(1,*) t, x1(n), x2(n)
	enddo
	close(1)

c	call causality_est(T21, err90, err95, err99, 
c     &		x1, x2, nm5000, 1, dx1, dx2)
c
c	call causality_est(T12, err90_12, err95_12, err99_12, 
c     &		x2, x1, nm5000, 1, dx2, dx1)
c
c	write(*,*) 'T21=', T21/dt, '  err90=', err90
c	write(*,*) 'T12=', T12/dt, '  err90=', err90_12


	call tau_est(tau21, dH1_star, dH1_noise, 
     &		x1, x2, nm5000, 1, dx1, dx2)

	call tau_est(tau12, dH2_star, dH2_noise, 
     &		x2, x1, nm5000, 1, dx2, dx1)

	write(*,*) 'tau21=', tau21, '  dH1_noise=', dH1_noise
	write(*,*) 'tau12=', tau12, '  dH2_noise=', dH2_noise

	end
