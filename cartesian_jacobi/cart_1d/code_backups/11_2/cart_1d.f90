program cart_1d
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
 use cart_1d_mod
 implicit none

 integer:: i, max_iterations,it_main
 double precision :: dx , dt, Tmax, diff_coef, alpha, global_time, bl, br, domain_lenth
 integer, parameter:: ncells = 101
 double precision:: x(ncells), U(ncells),rho(2:ncells-1)

 print*, '-----------------------------------------------------------------------------------------------------------------'
 print*, 'Starting the simulation'
 !> Initialisation of parameters
 !dx = 1.d-4        !dx too big creates unphysical results
 dt = 1.d-8
 Tmax = 1.d0
 diff_coef = 1.d0
 alpha = 1.d-1 !relaxation factor for jacobi
 max_iterations = 50  !maximum alowed iterations
 domain_lenth = 1.d-3
 dx = domain_lenth/(ncells-1)

 !> Initialize x array 
 x = [( (i-1) * dx, i = 1, ncells )]
 
 !print*, x                                          !debug

 !> Setting initial condition
 bl = 4.d0 !left boundary 
 br = 5.d0 !right boundary
 U(:) = 100.d0 !initial guess

 U(1) = bl
 U(ncells)=br

 !> starting the time integration
! since Fortran is case sensitive U and u should be the same array irrespective of the case
 it_main = 1
 global_time = 0.d0
 open(unit=100, file='x.dat', action='write', status='unknown')
 write(100, '(1000F12.6)') x
 close(100)
 open(unit=20, file='main_loop.dat', action='write', status='unknown')
 open(unit=10, file='Jacobi_loop.dat', action='write', status='unknown') 
 write(20, '(1000F12.6)') u
 
 print*, 'Sarting the loop'
 do  while (it_main .le. max_iterations) !.and. global_time .le. Tmax) 
  !print*, '------------------------------------------------------------------------------------------'
  
  print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , global_time 
  it_main = it_main + 1
  global_time = global_time + dt
  
  rho(2:ncells-1) = u(2:ncells-1)     
  
  !print*, 'rho:', rho            !debug
  !print*, u                    !debug
 
  call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,x,it_main) !module Jacobi_relaxation

  u(1) = bl
  u(ncells) = br
  !print*, u                   !debug
  write(20, '(1000F12.6)') u
  !exit                  !debug:     exit loop after one iteration 
 end do
 close(20)
  close(10)
 
 print*, 'Simulation succesfully completed'
end program cart_1d
