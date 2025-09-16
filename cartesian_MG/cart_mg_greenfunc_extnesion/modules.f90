module modules
use functions

implicit none
contains 

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,it)

integer, intent(in):: n, max_iterations
double precision , intent(inout):: u(n,n,n),alpha
double precision , intent(in)::dx, diff_coef, rho(2:n-1,2:n-1,2:n-1), dt
double precision:: residuals(2:n-1,2:n-1,2:n-1),u_new1(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err, u_new2(2:n-1,2:n-1,2:n-1)
double precision, intent(out) :: err
double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer, intent(out) :: it 

delta_tau =  alpha* (dx**2)/(6*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d0
err = 1.d5
prev_err = 1.d70
it = 1      !iteration number

! print*, u(1,n/2,n/2),'nummer'


do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.
    
    ! print*, u(2:n-1,n/2,n/2) !debug
 
         ! print*, it      !debug
    SELECT CASE(n)   !itroduced case to collapse the section 
    case default
    !> nabla treatment for the boundaries !have to change when changing the boundary condition
    ! for the 8 corners corners
    ! corner u(2,2,2) #1
    nabla(2,2,2)= (2*u(1,2,2) + u(3,2,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! x-direction
                 +(2*u(2,1,2) + u(2,3,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! y-direction
                 +(2*u(2,2,1) + u(2,2,3) - 3*u(2,2,2)) /(3*dx**2/4)   ! z-direction
    ! corner u(n-1,2,2) #2
    nabla(n-1,2,2)= (2*u(n,2,2)   + u(n-2,2,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*u(n-1,1,2) + u(n-1,3,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*u(n-1,2,1) + u(n-1,2,3) - 3*u(n-1,2,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,n-1,2) #3
    nabla(2,n-1,2)= (2*u(1,n-1,2) + u(3,n-1,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*u(2,n,2)   + u(2,n-2,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*u(2,n-1,1) + u(2,n-1,3) - 3*u(2,n-1,2)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,n-1,2) #4
    nabla(n-1,n-1,2)= (2*u(n,n-1,2)   + u(n-2,n-1,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! x-direction
                     +(2*u(n-1,n,2)   + u(n-1,n-2,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! y-direction
                     +(2*u(n-1,n-1,1) + u(n-1,n-1,3) - 3*u(n-1,n-1,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,2,n-1) #5
    nabla(2,2,n-1)= (2*u(1,2,n-1) + u(3,2,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! x-direction
                   +(2*u(2,1,n-1) + u(2,3,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! y-direction
                   +(2*u(2,2,n)   + u(2,2,n-2) - 3*u(2,2,n-1)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,2,n-1) #6
    nabla(n-1,2,n-1)= (2*u(n,2,n-1)   + u(n-2,2,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*u(n-1,1,n-1) + u(n-1,3,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*u(n-1,2,n)   + u(n-1,2,n-2) - 3*u(n-1,2,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(2,n-1,n-1) #7
    nabla(2,n-1,n-1)= (2*u(1,n-1,n-1) + u(3,n-1,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*u(2,n,n-1)   + u(2,n-2,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*u(2,n-1,n)   + u(2,n-1,n-2) - 3*u(2,n-1,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(n-1,n-1,n-1) #8
    nabla(n-1,n-1,n-1)= (2*u(n,n-1,n-1) + u(n-2,n-1,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                       +(2*u(n-1,n,n-1) + u(n-1,n-2,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                       +(2*u(n-1,n-1,n) + u(n-1,n-1,n-2) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4)    ! z-direction   
    
    !>for the 12 edges
    ! edge (2,3:n-2,2) #1
    nabla(2,3:n-2,2)= (2*u(1,3:n-2,2)  + u(3,3:n-2,2) - 3*u(2,3:n-2,2)) /(3*dx**2/4)&  ! x-direction
                     +(  u(2,2:n-3,2)  + u(2,4:n-1,2) - 2*u(2,3:n-2,2)) /(dx**2) &     ! y-direction
                     +(2*u(2,3:n-2,1)  + u(2,3:n-2,3) - 3*u(2,3:n-2,2)) /(3*dx**2/4)   ! z-direction
    ! edge (3:n-2,2,2) #2
    nabla(3:n-2,2,2)= (u(2:n-3,2,2)  + u(4:n-1,2,2) - 2*u(3:n-2,2,2))/(dx**2)       &  ! x-direction
                     +(2*u(3:n-2,1,2) + u(3:n-2,3,2) - 3*u(3:n-2,2,2)) /(3*dx**2/4) &  ! y-direction
                     +(2*u(3:n-2,2,1) + u(3:n-2,2,3) - 3*u(3:n-2,2,2)) /(3*dx**2/4)    ! z-direction
    ! edge (n-1,3:n-2,2) #3
    nabla(n-1,3:n-2,2)= (2*u(n,3:n-2,2)   + u(n-2,3:n-2,2) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)&  ! x-direction
                       +(  u(n-1,2:n-3,2) + u(n-1,4:n-1,2) - 2*u(n-1,3:n-2,2))/(dx**2) &      !y-direction
                       +(2*u(n-1,3:n-2,1) + u(n-1,3:n-2,3) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)   ! z-direction
    ! edge (3:n-2,n-1,2) #4
    nabla(3:n-2,n-1,2)= (  u(2:n-3,n-1,2) + u(4:n-1,n-1,2) - 2*u(3:n-2,n-1,2))/(dx**2)     &  ! x-direction
                       +(2*u(3:n-2,n,2)   + u(3:n-2,n-2,2) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)&  ! y-direction
                       +(2*u(3:n-2,n-1,1) + u(3:n-2,n-1,3) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)   ! z-direction
    ! edge (n-1,2,3:n-2) #5
    nabla(n-1,2,3:n-2)= (2*u(n,2,3:n-2)   + u(n-2,2,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)&  ! x-direction
                       +(2*u(n-1,1,3:n-2) + u(n-1,3,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)&  ! y-direction
                       +(  u(n-1,2,2:n-3) + u(n-1,2,4:n-1) - 2*u(n-1,2,3:n-2))/(dx**2)        ! z-direction
    ! edge (2,2,3:n-2) #6
    nabla(2,2,3:n-2)= (2*u(1,2,3:n-2) + u(3,2,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)&  ! x-direction
                     +(2*u(2,1,3:n-2) + u(2,3,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)&  ! y-direction
                     +(  u(2,2,2:n-3) + u(2,2,4:n-1) - 2*u(2,2,3:n-2)) /(dx**2)       ! z-direction 
    ! edge (2,n-1,3:n-2) #7
    nabla(2,n-1,3:n-2)= (2*u(1,n-1,3:n-2) + u(3,n-1,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)&  ! x-direction
                       +(2*u(2,n,3:n-2)   + u(2,n-2,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)&  ! y-direction
                       +(  u(2,n-1,2:n-3) + u(2,n-1,4:n-1) - 2*u(2,n-1,3:n-2))/(dx**2)        ! z-direction
    ! edge (n-1,n-1,3:n-2) #8
    nabla(n-1,n-1,3:n-2)= (2*u(n,n-1,3:n-2)   + u(n-2,n-1,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)&  ! x-direction
                         +(2*u(n-1,n,3:n-2)   + u(n-1,n-2,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)&  ! y-direction
                         +(  u(n-1,n-1,2:n-3) + u(n-1,n-1,4:n-1) - 2*u(n-1,n-1,3:n-2))/(dx**2)        ! z-direction
    ! edge (2,3:n-2,n-1) #9
    nabla(2,3:n-2,n-1)= (2*u(1,3:n-2,n-1) + u(3,3:n-2,n-1) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)&  ! x-direction
                       +(  u(2,2:n-3,n-1) + u(2,4:n-1,n-1) - 2*u(2,3:n-2,n-1))/(dx**2) &      ! y-direction
                       +(2*u(2,3:n-2,n)   + u(2,3:n-2,n-2) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)   ! z-direction
    ! edge (3:n-2,2,n-1) #10
    nabla(3:n-2,2,n-1)= (  u(2:n-3,2,n-1) + u(4:n-1,2,n-1) - 2*u(3:n-2,2,n-1))/(dx**2)     &  ! x-direction
                       +(2*u(3:n-2,1,n-1) + u(3:n-2,3,n-1) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)&  ! y-direction
                       +(2*u(3:n-2,2,n)   + u(3:n-2,2,n-2) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)   ! z-direction
    ! edge (n-1,3:n-2,n-1) #11
    nabla(n-1,3:n-2,n-1)= (2*u(n,3:n-2,n-1)   + u(n-2,3:n-2,n-1) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)&  ! x-direction
                         +(  u(n-1,2:n-3,n-1) + u(n-1,4:n-1,n-1) - 2*u(n-1,3:n-2,n-1))/(dx**2)    &   ! y-direction
                         +(2*u(n-1,3:n-2,n)   + u(n-1,3:n-2,n-2) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)   ! z-direction
    ! edge (3:n-2,n-1,n-1) #12
    nabla(3:n-2,n-1,n-1)= (  u(2:n-3,n-1,n-1) + u(4:n-1,n-1,n-1) - 2*u(3:n-2,n-1,n-1))/(dx**2)   &  ! x-direction
                         +(2*u(3:n-2,n,n-1) + u(3:n-2,n-2,n-1) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)&  ! y-direction
                         +(2*u(3:n-2,n-1,n) + u(3:n-2,n-1,n-2) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)   ! z-direction 
    !> for the 6 surfaces
    ! surface(3:n-2,3:n-2,2) #1
    nabla(3:n-2,3:n-2,2)= (  u(2:n-3,3:n-2,2) + u(4:n-1,3:n-2,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &    ! x-direction
                         +(  u(3:n-2,2:n-3,2) + u(3:n-2,4:n-1,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &    ! y-direction
                         +(2*u(3:n-2,3:n-2,1) + u(3:n-2,3:n-2,3) - 3*u(3:n-2,3:n-2,2)) /(3*dx**2/4) ! z-direction
    ! surface(n-1,3:n-2,3:n-2) #2
    nabla(n-1,3:n-2,3:n-2)= (2*u(n,3:n-2,3:n-2) + u(n-2,3:n-2,3:n-2) - 3*u(n-1,3:n-2,3:n-2)) /(3*dx**2/4)&  ! x-direction
                             +(u(n-1,2:n-3,3:n-2) + u(n-1,4:n-1,3:n-2) - 2*u(n-1,3:n-2,3:n-2))/(dx**2)   &  ! y-direction
                             +(u(n-1,3:n-2,2:n-3) + u(n-1,3:n-2,4:n-1) - 2*u(n-1,3:n-2,3:n-2))/(dx**2)      ! z-direction
    ! surface(3:n-2,2,3:n-2) #3
    nabla(3:n-2,2,3:n-2)= (u(2:n-3,2,3:n-2) + u(4:n-1,2,3:n-2) - 2*u(3:n-2,2,3:n-2))/(dx**2)     &  ! x-direction
                       +(2*u(3:n-2,1,3:n-2) + u(3:n-2,3,3:n-2) - 3*u(3:n-2,2,3:n-2)) /(3*dx**2/4)&  ! y-direction
                         +(u(3:n-2,2,2:n-3) + u(3:n-2,2,4:n-1) - 2*u(3:n-2,2,3:n-2))/(dx**2)        ! z-direction
    ! surface(2,3:n-2,3:n-2) #4
    nabla(2,3:n-2,3:n-2)= (2*u(1,3:n-2,3:n-2) + u(3,3:n-2,3:n-2) - 3*u(2,3:n-2,3:n-2)) /(3*dx**2/4)&  ! x-direction
                           +(u(2,2:n-3,3:n-2) + u(2,4:n-1,3:n-2) - 2*u(2,3:n-2,3:n-2))/(dx**2)     &  ! y-direction
                           +(u(2,3:n-2,2:n-3) + u(2,3:n-2,4:n-1) - 2*u(2,3:n-2,3:n-2))/(dx**2)        ! z-direction
    ! surface(3:n-2,n-1,3:n-2) #5
    nabla(3:n-2,n-1,3:n-2)=(u(2:n-3,n-1,3:n-2) + u(4:n-1,n-1,3:n-2) - 2*u(3:n-2,n-1,3:n-2))/(dx**2)   &  ! x-direction
                        +(2*u(3:n-2,n,3:n-2) + u(3:n-2,n-2,3:n-2) - 3*u(3:n-2,n-1,3:n-2)) /(3*dx**2/4)&  ! y-direction
                          +(u(3:n-2,n-1,2:n-3) + u(3:n-2,n-1,4:n-1) - 2*u(3:n-2,n-1,3:n-2))/(dx**2)   ! z-direction
    ! surface(3:n-2,3:n-2,n-1) #6
    nabla(3:n-2,3:n-2,n-1)= (u(2:n-3,3:n-2,n-1) + u(4:n-1,3:n-2,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! x-direction
                           +(u(3:n-2,2:n-3,n-1) + u(3:n-2,4:n-1,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! y-direction
                           +(2*u(2:n-3,3:n-2,n) + u(2:n-3,3:n-2,n-2) - 3*u(3:n-2,3:n-2,n-1)) /(3*dx**2/4)             ! z-direction    
        
    !> the inner grid (3:n-2,3:n-2,3:n-2)
    nabla(3:n-2,3:n-2,3:n-2) =(u(2:n-3,3:n-2,3:n-2) + u(4:n-1,3:n-2,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! x-direction
                             +(u(3:n-2,2:n-3,3:n-2) + u(3:n-2,4:n-1,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                             +(u(3:n-2,3:n-2,2:n-3) + u(3:n-2,3:n-2,4:n-1) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2)    ! z-direction
    end SELECT 
    
    Lu(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &
        - (diff_coef * nabla(2:n-1,2:n-1,2:n-1) * dt)  

    u_new1(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &  
        - delta_tau * ( Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1) ) !the final expression for u
    
    residuals(2:n-1,2:n-1,2:n-1) = Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1)
    
    SELECT CASE(0) ! '0' for direct error, '1' for fractional error !fractional is faster as it is considering the significant digits.
    CASE(0)
    err =  maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))
    case(1)
    err = delta_tau * maxval(abs(residuals(2:n-1,2:n-1,2:n-1)/u_new1(2:n-1,2:n-1,2:n-1)))
    end SELECT
    
    
    !> condition to revert back to best solution if diverges and relax more
    if (err .gt. prev_err) then
    ! print*, it !debug
    prev_err = 1.d70
    err = 1.d5
    alpha = 0.9 * alpha
    delta_tau =  alpha* (dx**2)/(6*diff_coef*dt)
    u(2:n-1,2:n-1,2:n-1)  = u_new2(2:n-1,2:n-1,2:n-1)
    it = it - 1
    print '(A, G10.3)', 'Jacobi relaxation is diverging, decreasing alpha to', alpha    
    Cycle
    end if
    
    u_new2(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)
    u(2:n-1,2:n-1,2:n-1) = u_new1(2:n-1,2:n-1,2:n-1)
    
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)/u_new1(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) u(2:n-1,n/2,n/2)  !debug
    
    ! print*, it , err!debug
    
    it = it + 1
       !print*, 'fine grid' ,it , err  !debug
    prev_err = err

end do

it = it - 1
!print*, 'fine grid' ,it ! err   !debug


end subroutine Jacobi_relaxation


subroutine c1_restriction(n,nc,u,rho,x,uc,rho_c1,xc,time,diff_coef) 

integer, intent(in):: n, nc
double precision, intent(in) :: u(n,n,n), rho(2:n -1,2:n -1,2:n -1),x(n), time, diff_coef
double precision, intent(inout):: uc(nc,nc,nc), xc(nc)
double precision, intent(inout):: rho_c1(2:nc-1,2:nc-1,2:nc-1)

!> restricting the axis coordinates
xc(1) = x(1)
xc(nc) = x(n)
xc(2:nc-1) = (x(2:n-2:2) + x(3:n-1:2))/2.d0

!> restricting domain(only the domain points)
uc(2:nc-1, 2:nc-1, 2:nc-1) = 0.125d0 * ( &   
    u(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    u(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    u(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    u(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    u(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    u(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    u(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    u(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)
    
!> restricting boundary
call BC_assign(nc,xc,uc,time,diff_coef)
    
!> restricting rho
rho_c1(2:nc-1, 2:nc-1, 2:nc-1) = 0.125d0 * ( &   
    rho(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    rho(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    rho(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    rho(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    rho(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    rho(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    rho(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    rho(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)

end subroutine c1_restriction


subroutine c1_prolongation(n,nc,u,uc)

integer, intent(in):: n, nc
double precision, intent(in) :: uc(nc,nc,nc)
double precision, intent(inout):: u(n,n,n)


SELECT CASE (1) !> '0' for basic, '1' for linear
    CASE (0)
    !> basic interpolation
    u(2:n-2:2, 2:n-2:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(2:n-2:2, 2:n-2:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1) 
    u(2:n-2:2, 3:n-1:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(2:n-2:2, 3:n-1:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 2:n-2:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 2:n-2:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 3:n-1:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 3:n-1:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    CASE (1)
    !> tri-linear interpolation
    u(2:n-2:2,2:n-2:2,2:n-2:2) =  ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,1:nc-2,1:nc-2)    & 
    + 3 * (uc(2:nc-1,1:nc-2,1:nc-2) + uc(1:nc-2,2:nc-1,1:nc-2) + uc(1:nc-2,1:nc-2,2:nc-1))   & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(2:nc-1,2:nc-1,1:nc-2)))/64

    u(3:n-1:2,2:n-2:2,2:n-2:2) =  ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,1:nc-2,1:nc-2)   & 
    + 3 * (uc(2:nc-1,1:nc-2,1:nc-2) + uc(3:nc,2:nc-1,1:nc-2)   + uc(3:nc,1:nc-2,2:nc-1))  & 
    + 9 * (uc(2:nc-1,2:nc-1,1:nc-2) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(3:nc,2:nc-1,2:nc-1)))/64

    u(2:n-2:2,3:n-1:2,2:n-2:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,3:nc,1:nc-2)   & 
    + 3 * (uc(1:nc-2,2:nc-1,1:nc-2) + uc(2:nc-1,3:nc,1:nc-2)   + uc(1:nc-2,3:nc,2:nc-1))  & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,2:nc-1,1:nc-2) + uc(2:nc-1,3:nc,2:nc-1)))/64

    u(3:n-1:2,3:n-1:2,2:n-2:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,3:nc,1:nc-2)      & 
    + 3 * (uc(2:nc-1,3:nc,1:nc-2) + uc(3:nc,2:nc-1,1:nc-2)   + uc(3:nc,3:nc,2:nc-1))     & 
    + 9 * (uc(3:nc,2:nc-1,2:nc-1) + uc(2:nc-1,3:nc,2:nc-1)   + uc(2:nc-1,2:nc-1,1:nc-2)))/64

    u(2:n-2:2,2:n-2:2,3:n-1:2) =   ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,1:nc-2,3:nc)     & 
    + 3 * (uc(2:nc-1,1:nc-2,3:nc)   + uc(1:nc-2,2:nc-1,3:nc)   + uc(1:nc-2,1:nc-2,2:nc-1))  & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(2:nc-1,2:nc-1,3:nc)))/64

    u(3:n-1:2,2:n-2:2,3:n-1:2) =( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,1:nc-2,3:nc)     & 
    + 3 * (uc(2:nc-1,1:nc-2,3:nc) + uc(3:nc,2:nc-1,3:nc)     + uc(3:nc,1:nc-2,2:nc-1))  & 
    + 9 * (uc(2:nc-1,2:nc-1,3:nc) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(3:nc,2:nc-1,2:nc-1)))/64

    u(2:n-2:2,3:n-1:2,3:n-1:2) =   ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,3:nc,3:nc)    & 
    + 3 * (uc(1:nc-2,2:nc-1,3:nc)   + uc(2:nc-1,3:nc,3:nc)     + uc(1:nc-2,3:nc,2:nc-1)) & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,2:nc-1,3:nc)   + uc(2:nc-1,3:nc,2:nc-1)))/64

    u(3:n-1:2,3:n-1:2,3:n-1:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,3:nc,3:nc)      & 
    + 3 * (uc(2:nc-1,3:nc,3:nc)   + uc(3:nc,2:nc-1,3:nc)     + uc(3:nc,3:nc,2:nc-1))   & 
    + 9 * (uc(3:nc,2:nc-1,2:nc-1) + uc(2:nc-1,3:nc,2:nc-1)   + uc(2:nc-1,2:nc-1,3:nc)))/64

END SELECT

    
end subroutine c1_prolongation

subroutine Post_smoothning(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it)

integer, intent(in):: n, max_iterations
double precision , intent(inout):: u(n,n,n)
double precision , intent(in)::dx, diff_coef, rho(2:n-1,2:n-1,2:n-1), alpha, dt, bc
double precision:: residuals(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err
double precision, intent(out) :: err
double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer, intent(out) :: it 

delta_tau =  alpha* (dx**2)/(6*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-2
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number


do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

    it = it + 1   
         
         ! print*, it      !debug
    
    !> nabla treatment for the boundaries !have to change when changing the boundary condition
    ! for the 8 corners corners
    ! corner u(2,2,2) #1
    nabla(2,2,2)= (2*bc + u(3,2,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! x-direction
                 +(2*bc + u(2,3,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! y-direction
                 +(2*bc + u(2,2,3) - 3*u(2,2,2)) /(3*dx**2/4)   ! z-direction
    ! corner u(n-1,2,2) #2
    nabla(n-1,2,2)= (2*bc + u(n-2,2,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(n-1,3,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(n-1,2,3) - 3*u(n-1,2,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,n-1,2) #3
    nabla(2,n-1,2)= (2*bc + u(3,n-1,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(2,n-2,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(2,n-1,3) - 3*u(2,n-1,2)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,n-1,2) #4
    nabla(n-1,n-1,2)= (2*bc + u(n-2,n-1,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(n-1,n-2,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(n-1,n-1,3) - 3*u(n-1,n-1,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,2,n-1) #5
    nabla(2,2,n-1)= (2*bc + u(3,2,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(2,3,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(2,2,n-2) - 3*u(2,2,n-1)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,2,n-1) #6
    nabla(n-1,2,n-1)= (2*bc + u(n-2,2,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(n-1,3,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(n-1,2,n-2) - 3*u(n-1,2,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(2,n-1,n-1) #7
    nabla(2,n-1,n-1)= (2*bc + u(3,n-1,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(2,n-2,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(2,n-1,n-2) - 3*u(2,n-1,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(n-1,n-1,n-1) #8
    nabla(n-1,n-1,n-1)= (2*bc + u(n-2,n-1,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                       +(2*bc + u(n-1,n-2,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                       +(2*bc + u(n-1,n-1,n-2) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4)    ! z-direction   
    
    !>for the 12 edges
    ! edge (2,3:n-2,2) #1
    nabla(2,3:n-2,2)= (2*bc + u(3,3:n-2,2) - 3*u(2,3:n-2,2)) /(3*dx**2/4)    & ! x-direction
                     +(u(2,2:n-3,2) + u(2,4:n-1,2) - 2*u(2,3:n-2,2))/(dx**2) & ! y-direction
                     +(2*bc + u(2,3:n-2,3) - 3*u(2,3:n-2,2)) /(3*dx**2/4)      ! z-direction
    ! edge (3:n-2,2,2) #2
    nabla(3:n-2,2,2)= (u(2:n-3,2,2) + u(4:n-1,2,2) - 2*u(3:n-2,2,2))/(dx**2)   & ! x-direction
                     +(2*bc + u(3:n-2,3,2) - 3*u(3:n-2,2,2)) /(3*dx**2/4)      &  ! y-direction
                     +(2*bc + u(3:n-2,2,3) - 3*u(3:n-2,2,2)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,3:n-2,2) #3
    nabla(n-1,3:n-2,2)= (2*bc + u(n-2,3:n-2,2) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(n-1,2:n-3,2) + u(n-1,4:n-1,2) - 2*u(n-1,3:n-2,2))/(dx**2) &  !y-direction
                       +(2*bc + u(n-1,3:n-2,3) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)         ! z-direction
    ! edge (3:n-2,n-1,2) #4
    nabla(3:n-2,n-1,2)= (u(2:n-3,n-1,2) + u(4:n-1,n-1,2) - 2*u(3:n-2,n-1,2))/(dx**2) &  ! x-direction
                       +(2*bc + u(3:n-2,n-2,2) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)      &  ! y-direction
                       +(2*bc + u(3:n-2,n-1,3) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,2,3:n-2) #5
    nabla(n-1,2,3:n-2)= (2*bc + u(n-2,2,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(2*bc + u(n-1,3,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                       +(u(n-1,2,2:n-3) + u(n-1,2,4:n-1) - 2*u(n-1,2,3:n-2))/(dx**2)    ! z-direction
    ! edge (2,2,3:n-2) #6
    nabla(2,2,3:n-2)= (2*bc + u(3,2,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                     +(2*bc + u(2,3,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                     +(u(2,2,2:n-3) + u(2,2,4:n-1) - 2*u(2,2,3:n-2))/(dx**2)      ! z-direction 
    ! edge (2,n-1,3:n-2) #7
    nabla(2,n-1,3:n-2)= (2*bc + u(3,n-1,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(2*bc + u(2,n-2,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                       +(u(2,n-1,2:n-3) + u(2,n-1,4:n-1) - 2*u(2,n-1,3:n-2))/(dx**2)    ! z-direction
    ! edge (n-1,n-1,3:n-2) #8
    nabla(n-1,n-1,3:n-2)= (2*bc + u(n-2,n-1,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)        &  ! x-direction
                         +(2*bc + u(n-1,n-2,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)        &  ! y-direction
                         +(u(n-1,n-1,2:n-3) + u(n-1,n-1,4:n-1) - 2*u(n-1,n-1,3:n-2))/(dx**2)    ! z-direction
    ! edge (2,3:n-2,n-1) #9
    nabla(2,3:n-2,n-1)= (2*bc + u(3,3:n-2,n-1) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)      &  ! x-direction
                       +(u(2,2:n-3,n-1) + u(2,4:n-1,n-1) - 2*u(2,3:n-2,n-1))/(dx**2) &  ! y-direction
                       +(2*bc + u(2,3:n-2,n-2) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)         ! z-direction
    ! edge (3:n-2,2,n-1) #10
    nabla(3:n-2,2,n-1)= (u(2:n-3,2,n-1) + u(4:n-1,2,n-1) - 2*u(3:n-2,2,n-1))/(dx**2) &  ! x-direction
                       +(2*bc + u(3:n-2,3,n-1) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)      &  ! y-direction
                       +(2*bc + u(3:n-2,2,n-2) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,3:n-2,n-1) #11
    nabla(n-1,3:n-2,n-1)= (2*bc + u(n-2,3:n-2,n-1) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)        &  ! x-direction
                         +(u(n-1,2:n-3,n-1) + u(n-1,4:n-1,n-1) - 2*u(n-1,3:n-2,n-1))/(dx**2) &  ! y-direction
                         +(2*bc + u(n-1,3:n-2,n-2) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)           ! z-direction
    ! edge (3:n-2,n-1,n-1) #12
    nabla(3:n-2,n-1,n-1)= (u(2:n-3,n-1,n-1) + u(4:n-1,n-1,n-1) - 2*u(3:n-2,n-1,n-1))/(dx**2) &  ! x-direction
                         +(2*bc + u(3:n-2,n-2,n-1) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)        &  ! y-direction
                         +(2*bc + u(3:n-2,n-1,n-2) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)           ! z-direction 
    !> for the 6 surfaces
    ! surface(3:n-2,3:n-2,2) #1
    nabla(3:n-2,3:n-2,2)= (u(2:n-3,3:n-2,2) + u(4:n-1,3:n-2,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &  ! x-direction
                         +(u(3:n-2,2:n-3,2) + u(3:n-2,4:n-1,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &  ! y-direction
                         +(2*bc + u(3:n-2,3:n-2,3) - 3*u(3:n-2,3:n-2,2)) /(3*dx**2/4)           ! z-direction
    ! surface(n-1,3:n-2,3:n-2n-1,3:n-2,3:n-2) #2
    nabla(n-1,3:n-2,3:n-2)= (2*bc + u(n-2,3:n-2,3:n-2) - 3*u(n-1,3:n-2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(n-1,2:n-3,3:n-2) + u(n-1,4:n-1,3:n-2) - 2*u(n-1,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                       +(u(n-1,3:n-2,2:n-3) + u(n-1,3:n-2,4:n-1) - 2*u(n-1,3:n-2,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,2,3:n-2) #3
    nabla(3:n-2,2,3:n-2)= (u(2:n-3,2,3:n-2) + u(4:n-1,2,3:n-2) - 2*u(3:n-2,2,3:n-2))/(dx**2) &  ! x-direction
                           +(2*bc + u(3:n-2,3,3:n-2) - 3*u(3:n-2,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                         +(u(3:n-2,2,2:n-3) + u(3:n-2,2,4:n-1) - 2*u(3:n-2,2,3:n-2))/(dx**2)    ! z-direction
    ! surface(2,3:n-2,3:n-2) #4
    nabla(2,3:n-2,3:n-2)= (2*bc + u(3,3:n-2,3:n-2) - 3*u(2,3:n-2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(2,2:n-3,3:n-2) + u(2,4:n-1,3:n-2) - 2*u(2,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                       +(u(2,3:n-2,2:n-3) + u(2,3:n-2,4:n-1) - 2*u(2,3:n-2,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,n-1,3:n-2) #5
    nabla(3:n-2,n-1,3:n-2)=(u(2:n-3,n-1,3:n-2) + u(4:n-1,n-1,3:n-2) - 2*u(3:n-2,n-1,3:n-2))/(dx**2) &  ! x-direction
                          +(2*bc + u(3:n-2,n-2,3:n-2) - 3*u(3:n-2,n-1,3:n-2)) /(3*dx**2/4)          &  ! y-direction
                          +(u(3:n-2,n-1,2:n-3) + u(3:n-2,n-1,4:n-1) - 2*u(3:n-2,n-1,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,3:n-2,n-1) #6
    nabla(3:n-2,3:n-2,n-1)= (u(2:n-3,3:n-2,n-1) + u(4:n-1,3:n-2,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! x-direction
                           +(u(3:n-2,2:n-3,n-1) + u(3:n-2,4:n-1,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! y-direction
                           +(2*bc + u(3:n-2,3:n-2,n-2) - 3*u(3:n-2,3:n-2,n-1)) /(3*dx**2/4)             ! z-direction    
        
    !> the inner grid (3:n-2,3:n-2,3:n-2)
    nabla(3:n-2,3:n-2,3:n-2) =(u(2:n-3,3:n-2,3:n-2) + u(4:n-1,3:n-2,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! x-direction
                             +(u(3:n-2,2:n-3,3:n-2) + u(3:n-2,4:n-1,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                             +(u(3:n-2,3:n-2,2:n-3) + u(3:n-2,3:n-2,4:n-1) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2)    ! z-direction

    Lu(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &
        - (diff_coef * nabla(2:n-1,2:n-1,2:n-1) * dt)  

    u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &  
        - delta_tau * ( Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1) ) !the final expression for u
    
    residuals = Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1)
    
    err = delta_tau * maxval(abs(residuals))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop  
    end if
    
       !print*, 'fine grid' ,it , err  !debug
    prev_err = err
     print*, err !debug
     write(2, '(1000F12.6)') abs(delta_tau * (residuals(2:n-1,n/2,n/2))) !debug
    
end do

it = it - 1
!print*, 'fine grid' ,it ! err   !debug

!> updating boundaries
U(1 , : , :)      = BC  ! X-min
U(n , : , :) = BC  ! X-max 
U(: , 1 , :)      = BC  ! Y-min
U(: , n , :) = BC  ! Y-max
U(: , : , 1)      = BC  ! Z-min
U(: , : , n) = BC  ! Z-max

end subroutine Post_smoothning

subroutine BC_assign(n,x,u,time,diff_coef)
integer,intent(in):: n
double precision,intent(in):: x(n), time, diff_coef
double precision,intent(inout):: u(n,n,n)
double precision:: pi, ulal(n,n,n)
integer:: i, j, k

pi = 4.D0*DATAN(1.D0)

ulal(n,n,n) = u(n,n,n)
 
do k = 1, n  ! Apply BC on i = 1 and i = n planes 
do j = 1, n

    u(1, j, k) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(1)**2 + x(j)**2 + x(k)**2) / (4.d0 * diff_coef * time))

    u(n, j, k) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(n)**2 + x(j)**2 + x(k)**2) / (4.d0 * diff_coef * time))
end do
end do

do k = 1, n     ! Apply BC on j = 1 and j = n planes
do i = 1, n

    u(i, 1, k) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(i)**2 + x(1)**2 + x(k)**2) / (4.d0 * diff_coef * time))

    u(i, n, k) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(i)**2 + x(n)**2 + x(k)**2) / (4.d0 * diff_coef * time))
end do
end do

do j = 1, n    ! Apply BC on k = 1 and k = n planes
do i = 1, n
    u(i, j, 1) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(i)**2 + x(j)**2 + x(1)**2) / (4.d0 * diff_coef * time))

    u(i, j, n) = 100.d0 * (1.d0 / ((4.d0 * pi * diff_coef * time)**1.5d0)) &
          * exp(-(x(i)**2 + x(j)**2 + x(n)**2) / (4.d0 * diff_coef * time))
end do
end do


! print*, u(:,n/2,n/2), 'after bc assign' !debug

end subroutine BC_assign


end module  modules