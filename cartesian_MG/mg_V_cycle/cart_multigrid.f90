program cart_3d_multigrid
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cart_3d_multigrid_mod
use modules

implicit none

integer:: i, max_iterations,it_main
double precision :: dx , dy, dz, dt, Tmax, diff_coef, alpha, global_time, BC, domain_lenth 
real:: start, finish


!> to change the resolution in the simulation
integer, parameter:: n = (2)**(8) + 2  ! 66 in each axis
integer :: ii, jj, kk
double precision:: x(n),y(n), z(n), u(n,n,n),rho(2:n-1,2:n-1,2:n-1)

open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='errormap.dat', action='write')

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'

!> Initialisation of parameters
dt = 1.d-1
Tmax = 1.d0
diff_coef = 1.d0
alpha = 0.600d0 !relaxation factor for jacobi
alpha = 1.d0 !debug
max_iterations = 5  !maximum alowed iterations
domain_lenth = 2.d0  !have to also change dx values in subroutines if changed
dx = domain_lenth/(n-2)
dy = domain_lenth/(n-2)
dz = domain_lenth/(n-2)

!> Initialize x array 
x = [( (i-2) * dx, i = 1, n )] - domain_lenth/2 + dx/2
y = x
z = x

!> Setting initial condition
BC = 3.d0
U(:,:,:) = 3.d0
U(:,:,:) = 100.d0 !initial guess

! do ii = 0,n
! do jj = 0,n
! do kk = 0,n
! U(ii,jj,kk) = 1.d0 + 10*dexp(-(x(ii)**2 + y(jj)**2 + z(kk)**2)/16)
! end do
! end do
! end do

U(1 , : , :)      = BC  ! X-min
U(n , : , :) = BC  ! X-max 
U(: , 1 , :)      = BC  ! Y-min
U(: , n , :) = BC  ! Y-max
U(: , : , 1)      = BC  ! Z-min
U(: , : , n) = BC  ! Z-max

!> starting the time integration
it_main = 1    !iteration number
global_time = 0.d0


print*, 'Sarting the loop'
call cpu_time(start)
do  while (it_main .le. max_iterations) !.and. global_time .le. Tmax) 

    !print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , global_time 
    print '(A, I2,A, A, g12.6)', 'iteration number = ', it_main,'        ', ' global time = ', global_time

    
    
    global_time = global_time + dt

    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     
    
    ! print*, rho        !debug
    ! print*, rho(2:n-1,2:n-1,2:n-1)         !debug
    
    call V_cycle(u,dx,diff_coef,rho,alpha,n,dt,BC) !module Jacobi_relaxation
    
    write(1,*) u(2:n-1,n/2,n/2)
    
    it_main = it_main + 1
    print '(A, G10.3)', 'Best alpha is', alpha
    !print*, u(2:n-1,2:n-1,2:n-1) !debug
    ! exit !debug

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',n*3
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'
close(1)
close(2)
end program cart_3d_multigrid
