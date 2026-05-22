program cubedsphere_jacobi
!> We use 1D cartesian, Iplicitly solving with Jacobi relaxation
use cubedsphere_jacobi_mod
use modules

implicit none

integer:: i, max_iterations,it_main, it, j, K, slv, ni,total_iteration, total_cycle,ii,jj, lvl, it_jac
! the coordinates are r for the radii, xi and eta for the angular coordinates
double precision :: dr , d_xi, d_eta, dt, T_max, diff_coef, alpha, time, pi, T_init, tol, err, lamda, prev_err
real:: start, finish


!> to change the resolution in the simulation
integer:: n, n_dom !  in each axis ! for now taking the grid points same in all directions, including the ghost cells

! integer:: n_dom = n - 2  !array size of the actual domain excluding ghost cells
! double precision:: u(n,n,n),rho(2:n-1,2:n-1,2:n-1) ! the coordinates of U and rho are (r,xi,eta)
! double precision:: r(n),xi(n),eta(n),X(n),Y(n),C(n),D(n)
double precision, allocatable :: u(:,:,:), rho(:,:,:), uold(:,:,:)
double precision, allocatable :: r(:), xi(:), eta(:), X(:), Y(:), C(:), D(:)
double precision:: r_min,r_max,xi_min,xi_max,eta_min,eta_max
double precision, allocatable :: u_anlyt(:,:,:)




open(unit=1, file='output_u.dat', action='write')
open(unit=2, file='test_mg.dat', action='write')
open(unit=3, file="run_history.txt", status="old", action="write", position="append")


n = 2**(4) + 1 
n_dom =  n - 2  !total grid points in each axises
slv = 2 ! 0 for Jacobi, 1 for Vcycle, 2 for Fcycle, 3 for Wcycle
total_cycle = 0
   
allocate(u(n,n,n))
allocate(uold(n,n,n))
allocate(rho(2:n-1,2:n-1,2:n-1))
allocate(r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n))
allocate(u_anlyt(n,n,n))

print*, '-----------------------------------------------------------------------------------------------------------------'
print*, 'Starting the simulation'


!> Initialisation of parameters
T_init = 0.5d0
T_max = 2.d0
max_iterations = 1
dt = (T_max - T_init) / max_iterations
diff_coef = 1.d0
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
pi = 4.D0*DATAN(1.D0)

!>cartesian to cubed sphere
!x_cart = r(i) / sqrt(1 + X(j)**2 + Y(k)**2)
!y_cart = (r(i) * X(j)) / sqrt(1 + X(j)**2 + Y(k)**2)
!z_cart = (r(i) * Y(k)) / sqrt(1 + X(j)**2 + Y(k)**2)

!> Setting initial condition
do k = 1, n !do loop to set u in the testing function
do j = 1, n
do i = 1, n
u(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * T_init)**(1.5d0))) & 
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)+r(1))/2    )**2.d0  & 
                + ((r(i) * X(j)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  & 
                + ((r(i) * Y(k)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  &
              )/(4.d0*diff_coef*T_init))

u_anlyt(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * T_max)**(1.5d0))) & 
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)+r(1))/2    )**2.d0  & 
                + ((r(i) * X(j)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  & 
                + ((r(i) * Y(k)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  &
              )/(4.d0*diff_coef*T_max))              
end do 
end do
end do

write(1,*) r(:)                 !writing r
write(1,*) u(:,(n+1)/2,(n+1)/2) ! writing u initial
write(1,*) u_anlyt(:,(n+1)/2,(n+1)/2) ! writing u analytic


! call Test_nabla_accuracy(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,n)
! stop

!> starting the time integration
it_main = 0    !iteration number
time = T_init

print*, 'Sarting time iterations'
call cpu_time(start)
do  while (it_main .lt. max_iterations)! .and. abs(time-T_max-0.d0*dt) .gt. 1.d-7)

    rho(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)     
    
    ! print*, rho        !debug
    ! print*, rho(2:n-1,2:n-1,2:n-1)         !debug

    time = time + dt  
    
    call BC_assign(n,r,X,Y,u,time,diff_coef)
    
    tol =  1.d-2 !* abs(minval(u))
    print'(A, G10.3)', 'tolerance =',  tol
    
    

    select case(slv)
    case(0)
    total_iteration = it
    call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,99999999,it)
    print*, 'total iterations =', it
    print*, 'grid size =', n
    case default
    uold = 1.d-100
    err = 1.d100
    prev_err = 1.d99
    lamda = 1.d0
    lvl = 90 ! percenatge of correction 
    do while(err .gt.  tol)  ! i=1,900 ! 
    

        uold = u
        call Solver(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it,lvl)
        total_cycle = total_cycle + 1
        call error(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err) 
       

        
        Print'(A, I3,A, I6,A, G10.5,A, G10.3,A,F5.3)', 'Total cycles = ', total_cycle  &
               ,'   Total iterations =',it,'   error =', err &
               ,'   percentage completed =' ,  min(100.d0, 100.0d0 * tol / err) , ' Rate =', err/prev_err
                    
                    
                    
        
        ! if( abs(err - prev_err) .lt. 1.d-3 ) then
            ! lvl = lvl * 2
            ! print*, 'changing post smoothing steps to', lvl
            ! u = uold
            ! Cycle
        ! end if

        
        prev_err = err
        

    end do
        
        ! print*, 'Starting jacobi post-smmothning till tolerance'
        ! call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,99999999,it_jac)
        ! print*, '- - - -  - - - - - -  - - - - - -  - - - - - - - - - - - - - - - - -'
        ! print*, 'Cycle iterations = ', it
        ! print*, 'Post cycle jacobi iterations = ', it_jac
        ! it = it + it_jac
        ! print*, 'Total iterations =', it
        
    end select
    it_main = it_main + 1
    ! call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,99999999,it)
    print'(A, G10.3)', 'global time =',  time
    
    ! print*, u((n+1)/2,(n+1)/2,(n+1)/2)    !debug
    ! print*, it_main, max_iterations  !debug

end do
call cpu_time(finish)

print*, 'Simulation succesfully completed'
!print '(" Number of cells = ",f6.3," seconds.")',n*3
print '(" Simulation time = ",g12.6," seconds.")',finish-start
print*, '-----------------------------------------------------------------------------------------------------------------'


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

! if (slv == 0) then
! write(3,*) 'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Jacobi    ',' it =' &
                        ! , it , 'time difference',  dt  !saving stats
! else if(slv == 1) then
! write(3,*) 'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Vcycle    ',' it =' &
                        ! , it , 'time difference',  dt  !saving stats
! else if(slv == 2) then
! write(3,*) 'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Fcycle    ',' it =' &
                        ! , it , 'time difference',  dt  !saving stats
! else if(slv == 3) then
! write(3,*) 'time =', finish-start, 'dom(N^3) =',(n-2)**3, n-2,'Wcycle    ',' it =' &
                        ! , it , 'time difference',  dt  !saving stats
                        
! end if

close(1)
close(2)
close(3)

deallocate(u, rho, r, xi, eta, X, Y, C, D, u_anlyt,uold)


end program cubedsphere_jacobi
