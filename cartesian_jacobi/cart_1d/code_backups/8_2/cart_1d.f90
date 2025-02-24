program cart_1d
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
 use cart_1d_mod
 implicit none

 integer:: i, max_iterations,it
 double precision :: dx , dt, Tmax, diff_coef, alpha 
 integer, parameter:: ncells = 10
 double precision:: x(ncells)
 double precision:: U(ncells)  !array of U
 double precision:: rho(2:ncells-1)
 double precision:: global_time = 0.d0
 

 !> Initialisation of parameters
 dx = 1.d-2
 dt = 1.d0
 Tmax = 10.d0
 diff_coef = 1.d0
 alpha = 0.5d0 !cfl condiition
 max_iterations = 5  !maximum alowed iterations

 !> Initialize x array 
 x = [( (i-1) * dx, i = 1, ncells )]

 !print*, dx , dt ,x                                          !debug

 !> Setting initial condition
 U(:) = 2000.1d0
 U(1) = 2.d0
 U(ncells)=3.d0

 !> starting the time integration
! since Fortran is case sensitive U and u should be the same array irrespective of the case
 it = 0
 open(unit=100, file='x.dat', action='write', status='unknown')
 write(100, '(1000F12.6)') x
 close(100)
 open(unit=20, file='main_loop.dat', action='write', status='unknown')
 open(unit=10, file='Jacobi_loop.dat', action='write', status='unknown') 
 do  while (global_time .le. Tmax .and. it .le. max_iterations)
  print*, '------------------------------------------------------------------------------------------'
  it = it + 1
  global_time = global_time + dt
  print*,  'iteration number = ',it , '.                           .', 'golbal time=' , global_time 
  rho(2:ncells-1) = u(2:ncells-1)/dt     
  
  !print*, 'rho:', rho            !debug
  print*, u                    !debug
  write(20, '(1000F12.6)') u
  call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,x) !module Jacobi_relaxation

  u(1) = 2.d0
  u(ncells) = 3.d0
  !print*, u                   !debug
  !exit                  !debug:     exit loop after one iteration 
 end do
 close(20)
  close(10)

end program cart_1d
