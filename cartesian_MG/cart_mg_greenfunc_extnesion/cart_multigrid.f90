program cart_3d_multigrid
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cart_3d_multigrid_mod
use modules


implicit none

integer:: i, max_iterations,it_main, j, k
double precision :: dx , dy, dz, dt, Tmax, diff_coef, alpha, time, BC, domain_length
double precision :: pi, T_init
real:: start, finish


!> to change the resolution in the simulation
integer, parameter:: n = (2)**(7) + 2  ! 66 in each axis
double precision:: x(n),y(n),z(n), u(n,n,n),rho(2:n-1,2:n-1,2:n-1), u_anlyt(n,n,n)

open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='testmg.dat', action='write')

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'

!> Initialisation of parameters
T_init = 0.5d0
Tmax = 1.d0
max_iterations = 1
dt = (Tmax - T_init) / max_iterations
diff_coef = 1.d0
alpha = 1.d0 !relaxation factor for jacobi
domain_length = 2.d0 * 2.d0
dx = domain_length/(n-3)
pi = 4.D0*DATAN(1.D0)



!> Initialize coordinate arrays
do i = 2, n-1 !rest
    x(i) = (i -2) * dx - domain_length / 2.d0
end do
x(1) = x(2) - dx / 2.d0
x(n) = x(n - 1) + dx / 2.d0


y = x
z = x


!> Setting initial condition   !also have to change in subroutine BC_assign
do k = 1,n
do j = 1,n
do i = 1,n
u(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * T_init)**(1.5d0)))&
        * exp(-(x(i)**2.d0 + y(j)**2.d0 + z(k)**2.d0)/(4.d0*diff_coef*T_init))

u_anlyt(i,j,k) =  100.d0 * (1.d0/((4.d0 * pi * diff_coef * Tmax)**(1.5d0))) &
            * exp(-(x(i)**2.d0 + y(j)**2.d0 + z(k)**2.d0)/(4.d0*diff_coef*Tmax))
end do
end do
end do



! print*, u_anlyt(:,n/2,n/2), 'analytic'   !debug


  
write(1,*) x(:)        ! x array        debug
write(1,*) u(:,n/2,n/2)  !  u initial       debug
write(1,*) u_anlyt(:,n/2,n/2)  !u analytic   debug



!> starting the time integration
it_main = 0    !iteration number
time = T_init


print*, 'Sarting the loop'
call cpu_time(start)
do  while (it_main .lt. max_iterations) !.and. time .le. Tmax) 

    time = time + dt
    !print*,  'iteration number = ',it_main , '.                           .', 'golbal time=' , time 
   
    call BC_assign(n,x,u,time,diff_coef)
    
    
    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     
    
    ! print*, rho        !debug
    ! print*, rho(2:n-1,2:n-1,2:n-1)         !debug
    
    call V_cycle(u,x,dx,diff_coef,rho,alpha,n,dt,time) !module Jacobi_relaxation
    
    it_main = it_main + 1
    print '(A, I3,A, A, g12.6,A,g12.6,A,g8.4)', 'time iterations  = ', it_main,' ', ' global time = ', time &
    ,'maximum diffrerence is ', maxval(abs(u_anlyt-u))

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',n*3
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print '(A, G10.3)', 'Best alpha is', alpha
print*, '-----------------------------------------------------------------------------------------------------------------'
    
          
    write(1,*) u(:,n/2,n/2)        !u simulated     
    


close(1)
close(2)
end program cart_3d_multigrid
