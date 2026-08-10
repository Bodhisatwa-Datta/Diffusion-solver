! Driver for one implicit diffusion time step on a single cubed-sphere patch.
! The same nonlinear operator is used by Jacobi and all FAS multigrid cycles.
program cubedsphere_jacobi
use cubedsphere_jacobi_mod
use modules

implicit none

! i,j,k index r,xi,eta. it counts smoother iterations; total_cycle counts
! complete multigrid cycles; lvl controls the percentage of coarse correction.
integer :: i, j, k, max_iterations, it_main, it, slv, total_cycle, lvl, max_cycles
! the coordinates are r for the radii, xi and eta for the angular coordinates
double precision :: dr , d_xi, d_eta, dt, T_max, diff_coef_ref, alpha, time, T_init, tol, err, prev_err

real(8):: start, finish, elapsed, cumulative_time, cycle_start, cycle_finish


!> to change the resolution in the simulation
integer:: n, n_dom !  in each axis ! for now taking the grid points same in all directions, including the ghost cells
! u is the current solution; rho is the implicit/FAS right-hand side;
! diff_coef is nodal diffusivity; u_cycle_old supports cycle rejection.
double precision, allocatable :: u(:,:,:), rho(:,:,:), diff_coef(:,:,:), u_cycle_old(:,:,:)
! Coordinate arrays: X=tan(xi), Y=tan(eta), C=sqrt(1+X^2), D=sqrt(1+Y^2).
! Here D is a metric factor; diff_coef is the actual diffusion coefficient.
double precision, allocatable :: r(:), xi(:), eta(:), X(:), Y(:), C(:), D(:)
double precision:: r_min,r_max,xi_min,xi_max,eta_min,eta_max
double precision, allocatable :: u_anlyt(:,:,:)
double precision :: l2_error




! Unit 1 stores radial center-line profiles, unit 2 convergence history,
! and unit 3 appends a compact history across program runs.
open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='test_mg.dat', action='write')
open(unit=3, file="run_history.txt", status="old", action="write", position="append")


! A multigrid-compatible grid has n=2^p+1 points including the two boundaries.
n = 2**(6) + 1 
n_dom =  n - 2  !total grid points in each axises
slv = 2 ! 0=Jacobi, 1=V-cycle, 2=F-cycle, 3=W-cycle
total_cycle = 0
max_cycles = 200
   
allocate(u(n,n,n))
allocate(rho(2:n-1,2:n-1,2:n-1))
allocate(diff_coef(n,n,n))
allocate(u_cycle_old(n,n,n))
allocate(r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n))
allocate(u_anlyt(n,n,n))

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'


!> Initialisation of parameters
T_init = 0.5d0
T_max =  1.d0
max_iterations = 1
dt = (T_max - T_init) / max_iterations
diff_coef_ref = 1.d0
! diff_coef is an array even in this constant-D validation case. Replace this
! assignment with any nonnegative field to exercise variable-coefficient diffusion.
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

! Index 2 is the first physical point; indices 1 and n are boundary points.
r    = [(r_min + (i-2)*dr , i=1,n)]
xi    = [(xi_min + (i-2)*d_xi , i=1,n)]
eta   = [(eta_min + (i-2)*d_eta , i=1,n)]
! Equiangular cubed-sphere coordinates and reusable metric factors.
X     = tan(xi)
Y     = tan(eta)
! Store the one-coordinate metric factors used repeatedly by the operator.
C     = sqrt(1 + X**2)
D     = sqrt(1 + Y**2)


! Initialize u at T_init and retain the exact constant-D solution at T_max
! for output and optional error measurement.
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

    ! Backward Euler uses the old solution as the new nonlinear RHS:
    ! u_new - dt*div(D*grad(u_new)) = u_old.
    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     

    time = time + dt  
    
    ! Hold exact Dirichlet boundary values at the new physical time.
    call BC_assign(n,r,X,Y,u,T_max,diff_coef_ref)
    
    tol =  1.d-2 !* abs(minval(u))
    print'(A, G10.3)', 'tolerance =',  tol
    
    

    select case(slv)
    case(0)
    ! Solve the implicit equation only with fine-grid relaxation.
    call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,99999999,it)
    print*, 'total iterations =', it
    print*, 'grid size =', n
    case default
    ! Measure the residual before the first cycle so even cycle 1 must improve it.
    call error(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err)
    prev_err = err
    print '(A, G12.5)', 'Initial residual = ', err
    ! V-cycles tolerate a larger coarse correction than the deeper F/W cycles.
    if (slv == 1) then
        lvl = 80
    else
        lvl = 80
    end if
    do while(err .gt. tol .and. total_cycle .lt. max_cycles)         
        ! Save the accepted state so a divergent whole cycle can be rejected.
        u_cycle_old = u
        call cpu_time(cycle_start)
        call Solver(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,slv,it,lvl)
        call cpu_time(cycle_finish)
        total_cycle = total_cycle + 1
        
        call error(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err) 

        ! Reject only the failed trial. Retry from the last accepted state with
        ! a smaller coarse-grid correction; never loop forever at the minimum.
        if (err .gt. prev_err) then
            u = u_cycle_old
            err = prev_err
            if (lvl > 1) then
                lvl = max(1, lvl / 2)
                print*, 'Rejected cycle; reducing correction percentage to ', lvl
            else
                print*, 'WARNING: cycle failed with minimum correction percentage'
                exit
            end if
        else
            Print'(A, I3,A, I6,A, G10.5,A, G10.3,A,F5.3)', 'Total cycles = ', total_cycle  &
                   ,'   Total iterations =',it,'   error =', err &
                   ,'   percentage completed =' ,  min(100.d0, 100.0d0 * tol / err) , ' Rate =', err/prev_err
            prev_err = err
        end if
        
        
        
        elapsed = cycle_finish - cycle_start
        cumulative_time = cumulative_time + elapsed
        write(2,*) err, it,  cumulative_time  !debug

    end do
    if (err .gt. tol) print*, 'WARNING: maximum cycles reached before convergence'
    end select
    it_main = it_main + 1
    print'(A, G10.3)', 'global time =',  time

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'

! Optional constant-D validation metric. Uncomment this block together with
! the L2 print below when comparing against u_anlyt.
! l2_error = 0.d0
! do k = 2,n-1
    ! do j = 2,n-1
        ! do i = 2,n-1

            ! l2_error = l2_error + &
                ! (u(i,j,k)-u_anlyt(i,j,k))**2

        ! end do
    ! end do
! end do

! l2_error = sqrt( l2_error / real((n-2)**3,8) )

print*, 'dt       = ', dt
print*, 'Tinitial = ', T_init
print*, 'Tmax     = ', T_max
print*, 'timesteps= ', max_iterations
! print*, 'L2 error = ', l2_error






! Write the numerical radial center-line after the solve.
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

! Release all allocatable simulation storage before normal termination.
deallocate(u, rho, diff_coef, u_cycle_old, r, xi, eta, X, Y, C, D, u_anlyt)


end program cubedsphere_jacobi
