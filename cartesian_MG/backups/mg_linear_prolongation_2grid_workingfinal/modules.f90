module modules
implicit none
contains 

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC)

integer, intent(in):: n, max_iterations
double precision , intent(inout):: u(n,n,n)
double precision , intent(in)::dx, diff_coef, rho(2:n-1,2:n-1,2:n-1), alpha, dt, bc
double precision:: residuals(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err
double precision, intent(out) :: err
double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer :: it !, max_iterations

delta_tau =  alpha* (dx**2)/(8*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-3
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number

do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

    it = it + 1   
         
         !print*, it      !debug
    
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

end do

!print*, 'fine grid' ,it ! err   !debug

end subroutine Jacobi_relaxation


subroutine c1_restriction(n,n_c1,u,rho,u_c1,rho_c1,BC)

integer, intent(in):: n, n_c1

double precision, intent(in) :: u(n,n,n), rho(2:n -1,2:n -1,2:n -1)
double precision, intent(in) :: BC
double precision, intent(inout):: u_c1(n_c1,n_c1,n_c1)
double precision, intent(inout):: rho_c1(2:n_c1-1,2:n_c1-1,2:n_c1-1)

!print*, u(:,3,3)                !debug 
!print*, rho(:,:,:)                !debug 
!print*,  u(1, :, :)             !debug 

u_c1 = BC     !alllocating all the elements to zero
!print*, u_c1(:, :, :)                !debug 

!> setting the boundaries in u_c1, have to modify if we have dynamic boundary
!u_c1(1, :, :) = u(1, :, :)                ! First x-boundary (x=1)
!u_c1(n_c1, :, :) = u(n, :, :)    ! Last x-boundary (x=n)
!u_c1(:, 1, :) = u(:, 1, :)                ! First y-boundary (y=1)
!u_c1(:, n_c1, :) = u(:, n, :)    ! Last y-boundary (y=n)
!u_c1(:, :, 1) = u(:, :, 1)                ! First z-boundary (z=1)
!u_c1(:, :, n_c1) = u(:, :, n)   ! Last z-boundary (z=n)


!print*, u_c1(:, :, :)              !debug 
!print*, u_c1(2,:,2)                !debug 
!print*, u_c1(2,2,:)                !debug 

!> restricting u
    ! restiction for 1d is  u_c1(2:n_c1-1) =  0.5 * (u(2:n-1:2) + u(3:n-1:2))
   
u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1) = 0.125d0 * ( &   
    u(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    u(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    u(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    u(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    u(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    u(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    u(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    u(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)
    
!> restricting rho
rho_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1) = 0.125d0 * ( &   
    rho(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    rho(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    rho(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    rho(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    rho(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    rho(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    rho(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    rho(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)


!print*, u_c1(:,2,2)                !debug 
!print*, rho_c1(:,2,2)                !debug 



!print*, u_c1(:,2,2)                !debug 
!print*, u_c1(2,:,2)                !debug 
!print*, u_c1(2,2,:)                !debug 

! print*, u(:, n/2, n/2)                !debug 
! print*, u_c1(:, n_c1/2, n_c1/2)                !debug 

end subroutine c1_restriction


subroutine c1_prolongation(n,n_c1,u,u_c1,bc)

integer, intent(in):: n, n_c1
double precision, intent(in) :: u_c1(n_c1,n_c1,n_c1), bc
double precision, intent(inout):: u(n,n,n)


u(2:n-2:2, 2:n-2:2, 2:n-2:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)

u(2:n-2:2, 2:n-2:2, 3:n-1:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1) 
u(2:n-2:2, 3:n-1:2, 2:n-2:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)
u(2:n-2:2, 3:n-1:2, 3:n-1:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)
u(3:n-1:2, 2:n-2:2, 2:n-2:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)
u(3:n-1:2, 2:n-2:2, 3:n-1:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)
u(3:n-1:2, 3:n-1:2, 2:n-2:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)
u(3:n-1:2, 3:n-1:2, 3:n-1:2) = u_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1)



end subroutine c1_prolongation


end module modules