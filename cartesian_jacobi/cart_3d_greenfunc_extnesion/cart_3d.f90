program cart_3d
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cart_3d_mod
implicit none

integer:: i,j,k, max_iterations,it_main, unit_u
double precision :: dx , dy, dz, dt, Tmax, diff_coef, alpha, t, BC, domain_lenth, pi
real:: start, finish


!> to change the resolution in the simulation
integer, parameter:: ncells = 51  !in each axis

double precision:: x(ncells),y(ncells), z(ncells), u(ncells,ncells,ncells),rho(2:ncells-1,2:ncells-1,2:ncells-1)
double precision:: r_square(ncells,ncells,ncells), u_anlyt(ncells,ncells,ncells)
open(unit=1, file='output_u.dat', action='write', status='unknown')

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'

!> Initialisation of parameters
dt = 0.01d0
t = 0.5d0
Tmax = 1.d0
diff_coef = 1.d0
alpha = 1.d-1 !relaxation factor for jacobi
max_iterations = 10000  !maximum alowed iterations
domain_lenth = 2.d0 * 7.d0
dx = domain_lenth/(ncells-1)
dy = domain_lenth/(ncells-1)
dz = domain_lenth/(ncells-1)
pi = 4.D0*DATAN(1.D0)

!> Initialize x array 
x = [( (i-1) * dx, i = 1, ncells )] - domain_lenth/2
y = [( (i-1) * dy, i = 1, ncells )] - domain_lenth/2
z = [( (i-1) * dy, i = 1, ncells )] - domain_lenth/2


!> Setting initial condition
do k = 1,ncells
do j = 1,ncells
do i = 1,ncells
u(i,j,k) = 100 * (1/((4.d0 * pi * diff_coef * t)**(1.5d0))) * exp(-(x(i)**2 + x(j)**2 + z(k)**2)/(4*diff_coef*t))

u_anlyt(i,j,k) =  100 * (1/((4.d0 * pi * diff_coef * Tmax)**(1.5d0))) &
            * exp(-(x(i)**2 + x(j)**2 + z(k)**2)/(4*diff_coef*Tmax))
end do
end do
end do


!> Analytic function


! print*, x(14),y((ncells+1)/2),z((ncells+1)/2)  !debug
! print*, u(14,(ncells+1)/2,(ncells+1)/2)  !debug
! stop                                     !debug


!> starting the time integration
it_main = 0    !iteration number

    print '(A, I5,A, A, g12.6)', 'iteration number = ', it_main,'        ', ' global time = ', t
    
    print*, u((ncells+1)/2,(ncells+1)/2,(ncells+1)/2)  !debug

print*, 'Sarting the loop'
call cpu_time(start)

do  while (it_main .le. max_iterations .and.  abs(t-Tmax-0.d0*dt) .gt. 1.d-3)

    !print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , t 
  
    rho(2:ncells-1,2:ncells-1,2:ncells-1) = u(2:ncells-1,2:ncells-1,2:ncells-1)     

    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,it_main) !module Jacobi_relaxation
    
     t = t + dt
    it_main = it_main + 1
    
    print '(A, I5,A, A, g12.6)', 'iteration number = ', it_main,'        ', ' global time = ', t
    
    print*, u((ncells+1)/2,(ncells+1)/2,(ncells+1)/2)  !debug
    !write(unit_u, '(1000F12.6)') reshape(u, shape=[ncells*ncells*ncells]) 
    ! write(unit_u, '(1000F12.6)') u(:,ncells/2,ncells/2)
    
    
    
    
    !print*, u(2:ncells-1,2:ncells-1,2:ncells-1) !debug
    
    ! if (t .ge. Tmax) then
        ! exit
    ! end if
    
end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',ncells*3
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'

! print*, x((ncells+1)/2),y((ncells+1)/2),z((ncells+1)/2)  !debug
! print*, u((ncells+1)/2,(ncells+1)/2,(ncells+1)/2)  !debug

print*, 'diffrence', maxval(abs(u_anlyt-u))
print*, u_anlyt((ncells+1)/2,(ncells+1)/2,(ncells+1)/2), u((ncells+1)/2,(ncells+1)/2,(ncells+1)/2)

write(1,*) x(:)
write(1,*) u_anlyt(:,(ncells+1)/2,(ncells+1)/2)
write(1,*) u(:,(ncells+1)/2,(ncells+1)/2)

close(1)
end program cart_3d
