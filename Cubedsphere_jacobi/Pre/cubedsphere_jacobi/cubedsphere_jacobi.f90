program cubedsphere_jacobi
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cubedsphere_jacobi_mod
use modules

implicit none

integer:: i, max_iterations,it_main, it, j, K
! the coordinates are r for the radii, xi and eta for the angular coordinates
double precision :: dr , d_xi, d_eta, dt, Tmax, diff_coef, alpha, global_time, BC 
real:: start, finish


!> to change the resolution in the simulation
integer:: n, n_dom !  in each axis ! for now taking the grid points same in all directions, including the ghost cells

! integer:: n_dom = n - 2  !array size of the actual domain excluding ghost cells
! double precision:: u(n,n,n),rho(2:n-1,2:n-1,2:n-1) ! the coordinates of U and rho are (r,xi,eta)
! double precision:: r(n),xi(n),eta(n),X(n),Y(n),C(n),D(n)
double precision, allocatable :: u(:,:,:), rho(:,:,:)
double precision, allocatable :: r(:), xi(:), eta(:), X(:), Y(:), C(:), D(:)
double precision:: r_min,r_max,xi_min,xi_max,eta_min,eta_max


open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='errormap.dat', action='write')
open(unit=3, file='EOC.dat', action= 'write')


n_dom =  11  !total grid points in each axises
n = n_dom + 2
   
allocate(u(n,n,n))
allocate(rho(2:n-1,2:n-1,2:n-1))
allocate(r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n))


print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'


!> Initialisation of parameters
dt = 1.d-1
! dt = 1.d100 !debug
Tmax = 1.d0
diff_coef = 1.d0
alpha = 1.d0 !relaxation factor for jacobi, to tune accordingly
! alpha = 0.59d0 !debug
max_iterations = 5  !maximum alowed iterations


!> Initialize coordinate arrays 
r_min = 1.0
r_max = 3.0
xi_min = -acos(-1.0)/4.0  ! -pi/4
xi_max = acos(-1.0)/4.0   !  pi/4
eta_min = xi_min
eta_max = xi_max
dr    = (r_max - r_min)     / (n_dom - 1)
d_xi  = (xi_max - xi_min)   / (n_dom - 1)
d_eta = (eta_max - eta_min) / (n_dom - 1)
r     = [(r_min + (i-2)*dr , i=1,n)]
xi    = [(xi_min + (i-2)*d_xi , i=1,n)]
eta   = [(eta_min + (i-2)*d_eta , i=1,n)]
X     = tan(xi)
Y     = tan(eta)
! delta has  xi as well as eta so putting it in the array directly for good indexing
C     = sqrt(1 + X**2)
D     = sqrt(1 + Y**2)
dr    = (r_max - r_min)     / (n_dom - 1)
d_xi  = (xi_max - xi_min)   / (n_dom - 1)
d_eta = (eta_max - eta_min) / (n_dom - 1)


 

!> Setting initial condition
do k = 1, n !do loop to set u in the testing function
do j = 1, n
do i = 1, n
u(i,j,k) = 1000 * 2**(-(r(i)-2)**2)
end do 
end do
end do

! BC = 10.d0
! U(:,:,:) = 3.d0
! ! U(:,:,:) = 10.d0 !initial guess
! U(1 , : , :)      = BC  ! X-min  !> decomment when implementing jacobi
! U(n , : , :) = BC  ! X-max 
! U(: , 1 , :)      = BC  ! Y-min
! U(: , n , :) = BC  ! Y-max
! U(: , : , 1)      = BC  ! Z-min
! U(: , : , n) = BC  ! Z-max

!> starting the time integration
it_main = 1    !iteration number
global_time = 0.d0



! call Test_nabla_accuracy(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,n)
! stop

print*, 'Sarting the loop'
call cpu_time(start)
do  while (it_main .le. max_iterations) !.and. global_time .le. Tmax) 

    

    
    
    global_time = global_time + dt

    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     
    
    ! print*, rho        !debug
    ! print*, rho(2:n-1,2:n-1,2:n-1)         !debug
    
    
    call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,n_dom,dt,BC,it) !module Jacobi_relaxation
    
    print*, 'global time =',  it_main, '------------------------------'
    
    it_main = it_main + 1
    
    print '(A, G10.3)', 'Best alpha is', alpha
    ! print*, X(2:n-1)
    print*, 'along r'    !debug
    print*, u(2:n-1,(n+1)/2,(n+1)/2) !debug
    print*, 'along xi'    !debug
    print*, u((n+1)/2,2:n-1,(n+1)/2) !debug
    print*, 'along eta'   !debug
    print*, u((n+1)/2,(n+1)/2,2:n-1) !debug
    ! print*, u((n+1)/2,(n+1)/2,(n+1)/2) !debug
    ! exit !debug

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',n*3
! print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'


close(1)
close(2)
close(3)
end program cubedsphere_jacobi
