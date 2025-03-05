program cart_3d_multigrid
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cart_3d_multigrid_mod

implicit none

integer:: i, max_iterations,it_main, unit_u
double precision :: dx , dy, dz, dt, Tmax, diff_coef, alpha, global_time, BC, domain_lenth 
real:: start, finish


!> to change the resolution in the simulation
integer, parameter:: ncells = (2)**6 + 2  ! 66 in each axis

double precision:: x(ncells),y(ncells), z(ncells), u(ncells,ncells,ncells),rho(2:ncells-1,2:ncells-1,2:ncells-1)

open(unit=unit_u, file='output_u.dat', action='write')

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'

!> Initialisation of parameters
dt = 1.d-1
Tmax = 1.d0
diff_coef = 1.d0
alpha = 1.d-1 !relaxation factor for jacobi
max_iterations = 5  !maximum alowed iterations
domain_lenth = 1.d0  !have to also change dx values in subroutines if changed
dx = domain_lenth/(ncells-1)
dy = domain_lenth/(ncells-1)
dz = domain_lenth/(ncells-1)

!> Initialize x array 
x = [( (i-1) * dx, i = 1, ncells )]
y = [( (i-1) * dy, i = 1, ncells )]
z = [( (i-1) * dy, i = 1, ncells )]

!> Setting initial condition
BC = 3.d0
U(:,:,:) = 100.d0 !initial guess

U(1 , : , :)      = BC  ! X-min
U(ncells , : , :) = BC  ! X-max 
U(: , 1 , :)      = BC  ! Y-min
U(: , ncells , :) = BC  ! Y-max
U(: , : , 1)      = BC  ! Z-min
U(: , : , ncells) = BC  ! Z-max

!> starting the time integration
it_main = 1    !iteration number
global_time = 0.d0


print*, 'Sarting the loop'
call cpu_time(start)
do  while (it_main .le. max_iterations) !.and. global_time .le. Tmax) 

    !print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , global_time 
    print '(A, I2,A, A, g12.6)', 'iteration number = ', it_main,'        ', ' global time = ', global_time

    
    
    global_time = global_time + dt

    rho(2:ncells-1,2:ncells-1,2:ncells-1) = u(2:ncells-1,2:ncells-1,2:ncells-1)     
    
    ! print*, rho        !debug
    ! print*, rho(2:ncells-1,2:ncells-1,2:ncells-1)         !debug
    
    call Multigrid(u,dx,diff_coef,rho,alpha,ncells,dt,BC) !module Jacobi_relaxation
    
    !write(unit_u, '(1000F12.6)') reshape(u, shape=[ncells*ncells*ncells])   !debug
    write(unit_u, '(1000F12.6)') u(:,ncells/2,ncells/2)
    
    it_main = it_main + 1
    
    
    !print*, u(2:ncells-1,2:ncells-1,2:ncells-1) !debug
    !exit !debug

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',ncells*3
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'
close(unit_u)
end program cart_3d_multigrid
