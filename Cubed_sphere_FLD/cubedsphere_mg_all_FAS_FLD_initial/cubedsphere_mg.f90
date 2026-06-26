program cubedsphere_jacobi
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cubedsphere_jacobi_mod
use modules

implicit none

integer :: i, j, k, max_iterations, it_main, it, slv, total_cycle, lvl
! the coordinates are r for the radii, xi and eta for the angular coordinates
double precision :: dr , d_xi, d_eta, dt, T_max, diff_coef_ref, alpha, time, T_init, tol, err, prev_err

real(8):: start, finish, elapsed, cumulative_time, cycle_start, cycle_finish


!> to change the resolution in the simulation
integer:: n, n_dom !  in each axis ! for now taking the grid points same in all directions, including the ghost cells
double precision, allocatable :: u(:,:,:), rho(:,:,:), diff_coef(:,:,:)
double precision, allocatable :: r(:), xi(:), eta(:), X(:), Y(:), C(:), D(:)
double precision:: r_min,r_max,xi_min,xi_max,eta_min,eta_max
double precision, allocatable :: u_anlyt(:,:,:)
double precision :: l2_error




open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='test_mg.dat', action='write')
open(unit=3, file="run_history.txt", status="old", action="write", position="append")


n = 2**(7) + 1 
n_dom =  n - 2  !total grid points in each axises
slv = 2 ! 0 for Jacobi, 1 for Vcycle, 2 for Fcycle, 3 for Wcycle
total_cycle = 0
   
allocate(u(n,n,n))
allocate(rho(2:n-1,2:n-1,2:n-1))
allocate(diff_coef(n,n,n))
allocate(r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n))
allocate(u_anlyt(n,n,n))

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'


!> Initialisation of parameters
T_init = 0.5d0
T_max = 1.d0
max_iterations = 1
dt = 1 !(T_max - T_init) / max_iterations
diff_coef_ref = 1.d0
diff_coef = diff_coef_ref
alpha = 1.d0 !relaxation factor for jacobi, to tune accordingly
it = 0




!> Initialize coordinate arrays 
r_min = 1.d0
r_max = 2.d0
xi_min = -acos(-1.0)/4.0  ! -pi/4
xi_max = acos(-1.0)/4.0   !  pi/4
eta_min = xi_min
eta_max = xi_max
dr    = (r_max - r_min)     / (n_dom - 1)
d_xi  = (xi_max - xi_min)   / (n_dom - 1)
d_eta = (eta_max - eta_min) / (n_dom - 1)

r    = [(r_min + (i-2)*dr , i=1,n)]
xi    = [(xi_min + (i-2)*d_xi , i=1,n)]
eta   = [(eta_min + (i-2)*d_eta , i=1,n)]
X     = tan(xi)
Y     = tan(eta)
! delta has  xi as well as eta so putting it in the array directly for good indexing
C     = sqrt(1 + X**2)
D     = sqrt(1 + Y**2)
!> Setting initial condition
do k = 1, n !do loop to set u in the testing function
do j = 1, n
do i = 1, n
            u(i,j,k) = analytic_solution(r(i), X(j), Y(k), r(1), r(n), T_init, diff_coef_ref)
            u_anlyt(i,j,k) = analytic_solution(r(i), X(j), Y(k), r(1), r(n), T_max, diff_coef_ref)
end do 
end do
end do

write(1,*) r(:)                 !writing r
write(1,*) u(:,(n+1)/2,(n+1)/2) ! writing u initial
write(1,*) u_anlyt(:,(n+1)/2,(n+1)/2) ! writing u analytic

!> starting the time integration
it_main = 0    !iteration number
time = T_init

print*, 'Sarting time iterations'
cumulative_time = 0.d0
call cpu_time(start)
do  while (it_main .lt. max_iterations)! .and. abs(time-T_max-0.d0*dt) .gt. 1.d-7)

    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     

    time = time + dt  
    
    call BC_assign(n,r,X,Y,u,T_max,diff_coef_ref)
    
    tol =  1.d-2 !* abs(minval(u))
    print'(A, G10.3)', 'tolerance =',  tol
    
    

    select case(slv)
    case(0)
    call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,99999999,it)
    print*, 'total iterations =', it
    print*, 'grid size =', n
    case default
    err = 1.d100
    prev_err = 1.d99
    lvl = 80 ! percenatge of correction 
    do while(err .gt.  tol)  ! i=1,900 !         
        call cpu_time(cycle_start)
        call Solver(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,slv,it,lvl)
        call cpu_time(cycle_finish)
        total_cycle = total_cycle + 1
        
        call error(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err) 
       

        
        Print'(A, I3,A, I6,A, G10.5,A, G10.3,A,F5.3)', 'Total cycles = ', total_cycle  &
               ,'   Total iterations =',it,'   error =', err &
               ,'   percentage completed =' ,  min(100.d0, 100.0d0 * tol / err) , ' Rate =', err/prev_err

        
        prev_err = err
        
        
        
        elapsed = cycle_finish - cycle_start
        cumulative_time = cumulative_time + elapsed
        write(2,*) err, it,  cumulative_time  !debug

    end do        
    end select
    it_main = it_main + 1
    print'(A, G10.3)', 'global time =',  time

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'

l2_error = 0.d0
do k = 2,n-1
    do j = 2,n-1
        do i = 2,n-1

            l2_error = l2_error + &
                (u(i,j,k)-u_anlyt(i,j,k))**2

        end do
    end do
end do

l2_error = sqrt( l2_error / real((n-2)**3,8) )

print*, 'dt       = ', dt
print*, 'Tinitial = ', T_init
print*, 'Tmax     = ', T_max
print*, 'timesteps= ', max_iterations
print*, 'L2 error = ', l2_error






write(1,*) u(:,(n+1)/2,(n+1)/2) ! writing u simulated

if (slv == 0) then
    print*, 'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Jacobi    ',' it =' &
                        , it , 'time difference',  dt  !saving stats
else if(slv == 1) then
    print*,  'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Vcycle    ',' it =' &
                         , it , 'time difference',  dt  !saving stats
else if(slv == 2) then
    print*,  'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Fcycle    ',' it =' &
                         , it , 'time difference',  dt  !saving stats
else if(slv == 3) then
    print*,  'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Wcycle    ',' it =' &
                         , it , 'time difference',  dt  !saving stats
                        
end if

close(1)
close(2)
close(3)

deallocate(u, rho, diff_coef, r, xi, eta, X, Y, C, D, u_anlyt)


end program cubedsphere_jacobi
