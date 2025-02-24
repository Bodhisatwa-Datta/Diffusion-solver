program cart_1d
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cart_1d_mod
implicit none

integer:: i, max_iterations,it_main, unit_u
double precision :: dx , dy, dt, Tmax, diff_coef, alpha, global_time, BC, domain_lenth 
integer, parameter:: ncells = 3 !in each axis
double precision:: x(ncells),y(ncells), u(ncells,ncells),rho(2:ncells-1,2:ncells-1)

open(unit=unit_u, file='output_u.dat', action='write', status='unknown')

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'

!> Initialisation of parameters
dt = 1.d-1
Tmax = 1.d0
diff_coef = 1.d0
alpha = 1.d-1 !relaxation factor for jacobi
max_iterations = 5  !maximum alowed iterations
domain_lenth = 1.d0
dx = domain_lenth/(ncells-1)
dy = domain_lenth/(ncells-1)

!> Initialize x array 
x = [( (i-1) * dx, i = 1, ncells )]
y = [( (i-1) * dy, i = 1, ncells )]

!> Setting initial condition
BC = 3.d0
U(:,:) = 100.d0 !initial guess

U(1 , :)      = BC !first row
U(ncells , :) = BC !last row
U(: , 1)      = BC !first column
U(: , ncells) = BC !last column

!> starting the time integration
it_main = 1    !iteration number
global_time = 0.d0


print*, 'Sarting the loop'
do  while (it_main .le. max_iterations) !.and. global_time .le. Tmax) 

    print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , global_time 
    
    global_time = global_time + dt

    rho(2:ncells-1,2:ncells-1) = u(2:ncells-1,2:ncells-1)     

    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,it_main) !module Jacobi_relaxation
    
    write(unit_u, '(1000F12.6)') reshape(u, shape=[ncells*ncells])
    
    it_main = it_main + 1

    !exit !debug
end do

print*, 'Simulation succesfully completed'
print*, '-----------------------------------------------------------------------------------------------------------------'
close(unit_u)
end program cart_1d
