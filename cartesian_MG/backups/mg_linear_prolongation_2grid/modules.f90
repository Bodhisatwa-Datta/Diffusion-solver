module modules
implicit none
contains 

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,max_iterations,err)

integer, intent(in):: ncells, max_iterations
double precision , intent(inout):: u(ncells,ncells,ncells)
double precision , intent(in)::dx, diff_coef, rho(2:ncells-1,2:ncells-1,2:ncells-1), alpha, dt
double precision:: residuals(2:ncells-1,2:ncells-1,2:ncells-1)
double precision :: tol, delta_tau, prev_err
double precision, intent(out) :: err
double precision :: Lu(2:ncells-1,2:ncells-1,2:ncells-1), nabla(2:ncells-1,2:ncells-1,2:ncells-1)
integer :: it !, max_iterations

delta_tau =  alpha* (dx**2)/(8*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-5
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number

do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

   
         
         !print*, it      !debug
         
    it = it + 1   
    nabla(2:ncells-1,2:ncells-1,2:ncells-1) = &
        ( U(1:ncells-2,2:ncells-1,2:ncells-1) + U(3:ncells,2:ncells-1,2:ncells-1) & ! x-direction
        + U(2:ncells-1,1:ncells-2,2:ncells-1) + U(2:ncells-1,3:ncells,2:ncells-1) & ! y-direction
        + U(2:ncells-1,2:ncells-1,1:ncells-2) + U(2:ncells-1,2:ncells-1,3:ncells) & ! z-direction
        - 6 * U(2:ncells-1,2:ncells-1,2:ncells-1) ) / (dx**2)

    Lu(2:ncells-1,2:ncells-1,2:ncells-1) = u(2:ncells-1,2:ncells-1,2:ncells-1) &
        - (diff_coef * nabla(2:ncells-1,2:ncells-1,2:ncells-1) * dt)  

    u(2:ncells-1,2:ncells-1,2:ncells-1) = u(2:ncells-1,2:ncells-1,2:ncells-1) &  
        - delta_tau * ( Lu(2:ncells-1,2:ncells-1,2:ncells-1) - rho(2:ncells-1,2:ncells-1,2:ncells-1) ) !the final expression for u
    
    residuals = Lu(2:ncells-1,2:ncells-1,2:ncells-1) - rho(2:ncells-1,2:ncells-1,2:ncells-1)
    
    err = delta_tau * maxval(abs(residuals))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop  
    end if
    
       print*, 'fine grid' ,it , err  !debug
    prev_err = err

end do

print*, 'fine grid' ,it ! err

end subroutine Jacobi_relaxation


subroutine c1_restriction(ncells,ncells_c1,u,rho,u_c1,rho_c1,BC)

integer, intent(in):: ncells, ncells_c1

double precision, intent(in) :: u(ncells,ncells,ncells), rho(2:ncells -1,2:ncells -1,2:ncells -1)
double precision, intent(in) :: BC
double precision, intent(inout):: u_c1(ncells_c1,ncells_c1,ncells_c1)
double precision, intent(inout):: rho_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1)

!print*, u(:,3,3)                !debug 
!print*, rho(:,:,:)                !debug 
!print*,  u(1, :, :)             !debug 

u_c1 = BC     !alllocating all the elements to zero
!print*, u_c1(:, :, :)                !debug 

!> setting the boundaries in u_c1, have to modify if we have dynamic boundary
!u_c1(1, :, :) = u(1, :, :)                ! First x-boundary (x=1)
!u_c1(ncells_c1, :, :) = u(ncells, :, :)    ! Last x-boundary (x=ncells)
!u_c1(:, 1, :) = u(:, 1, :)                ! First y-boundary (y=1)
!u_c1(:, ncells_c1, :) = u(:, ncells, :)    ! Last y-boundary (y=ncells)
!u_c1(:, :, 1) = u(:, :, 1)                ! First z-boundary (z=1)
!u_c1(:, :, ncells_c1) = u(:, :, ncells)   ! Last z-boundary (z=ncells)


!print*, u_c1(:, :, :)              !debug 
!print*, u_c1(2,:,2)                !debug 
!print*, u_c1(2,2,:)                !debug 

!> restricting u
    ! restiction for 1d is  u_c1(2:n_c1-1) =  0.5 * (u(2:n-1:2) + u(3:n-1:2))
   
u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1) = 0.125d0 * ( &   
    u(2:ncells-2:2, 2:ncells-2:2, 2:ncells-2:2) + &     ! 1st corner (x,y,z)
    u(2:ncells-2:2, 2:ncells-2:2, 3:ncells-1:2) + &       ! 2nd corner (x,y,z+1)
    u(2:ncells-2:2, 3:ncells-1:2, 2:ncells-2:2) + &       ! 3rd corner (x+1,y,z)
    u(2:ncells-2:2, 3:ncells-1:2, 3:ncells-1:2)   + &         ! 4th corner (x+1,y,z+1)
    u(3:ncells-1:2, 2:ncells-2:2, 2:ncells-2:2) + &       ! 5th corner (x,y+1,z)
    u(3:ncells-1:2, 2:ncells-2:2, 3:ncells-1:2)   + &         ! 6th corner (x,y+1,z+1)
    u(3:ncells-1:2, 3:ncells-1:2, 2:ncells-2:2)   + &         ! 7th corner (x+1,y+1,z)
    u(3:ncells-1:2, 3:ncells-1:2, 3:ncells-1:2) )            ! 8th corner (x+1,y+1,z+1)
    
!> restricting rho
rho_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1) = 0.125d0 * ( &   
    rho(2:ncells-2:2, 2:ncells-2:2, 2:ncells-2:2) + &     ! 1st corner (x,y,z)
    rho(2:ncells-2:2, 2:ncells-2:2, 3:ncells-1:2) + &       ! 2nd corner (x,y,z+1)
    rho(2:ncells-2:2, 3:ncells-1:2, 2:ncells-2:2) + &       ! 3rd corner (x+1,y,z)
    rho(2:ncells-2:2, 3:ncells-1:2, 3:ncells-1:2)   + &         ! 4th corner (x+1,y,z+1)
    rho(3:ncells-1:2, 2:ncells-2:2, 2:ncells-2:2) + &       ! 5th corner (x,y+1,z)
    rho(3:ncells-1:2, 2:ncells-2:2, 3:ncells-1:2)   + &         ! 6th corner (x,y+1,z+1)
    rho(3:ncells-1:2, 3:ncells-1:2, 2:ncells-2:2)   + &         ! 7th corner (x+1,y+1,z)
    rho(3:ncells-1:2, 3:ncells-1:2, 3:ncells-1:2) )            ! 8th corner (x+1,y+1,z+1)


!print*, u_c1(:,2,2)                !debug 
!print*, rho_c1(:,2,2)                !debug 



!print*, u_c1(:,2,2)                !debug 
!print*, u_c1(2,:,2)                !debug 
!print*, u_c1(2,2,:)                !debug 

! print*, u(:, ncells/2, ncells/2)                !debug 
! print*, u_c1(:, ncells_c1/2, ncells_c1/2)                !debug 

end subroutine c1_restriction


subroutine c1_solver(u_c1,dx_c1,diff_coef,rho_c1,alpha,ncells_c1,dt,max_iterations)

integer, intent(in):: ncells_c1, max_iterations
double precision , intent(inout):: u_c1(ncells_c1,ncells_c1,ncells_c1)
double precision , intent(in)::dx_c1, diff_coef, rho_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1), alpha, dt
double precision:: residuals(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1)
double precision :: tol,err, delta_tau, prev_err
double precision :: Lu(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1), nabla(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1)
integer :: it !, max_iterations

delta_tau =  alpha* (dx_c1**2)/(8*diff_coef*dt) !to chnaged to max of dx_c1 and dy if they are different
tol = 1.d-5
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number

do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

   
         
         !print*, it      !debug
         
    it = it + 1   
    nabla(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) = &
        ( u_c1(1:ncells_c1-2,2:ncells_c1-1,2:ncells_c1-1) + u_c1(3:ncells_c1,2:ncells_c1-1,2:ncells_c1-1) & ! x-direction
        + u_c1(2:ncells_c1-1,1:ncells_c1-2,2:ncells_c1-1) + u_c1(2:ncells_c1-1,3:ncells_c1,2:ncells_c1-1) & ! y-direction
        + u_c1(2:ncells_c1-1,2:ncells_c1-1,1:ncells_c1-2) + u_c1(2:ncells_c1-1,2:ncells_c1-1,3:ncells_c1) & ! z-direction
        - 6 * u_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) ) / (dx_c1**2)

    Lu(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) = u_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) &
        - (diff_coef * nabla(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) * dt)  

    u_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) = u_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) &  
        - delta_tau * ( Lu(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) - rho_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) ) !the final expression for u_c1
    
    residuals = Lu(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) - rho_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1)
    
    err = delta_tau * maxval(abs(residuals))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop  
    end if
       
    prev_err = err
    
   ! print*,    it !debug
    
end do

!print*, err  !debug
print*, 'coarse grid', it

end subroutine c1_solver


subroutine c1_prolongation(ncells,ncells_c1,u,u_c1,BC)

integer, intent(in):: ncells, ncells_c1
double precision, intent(in) :: u_c1(ncells_c1,ncells_c1,ncells_c1)
double precision, intent(in) :: BC
double precision, intent(inout):: u(ncells,ncells,ncells)


u(2:ncells-2:2, 2:ncells-2:2, 2:ncells-2:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)


u(2:ncells-2:2, 2:ncells-2:2, 3:ncells-1:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1) 
u(2:ncells-2:2, 3:ncells-1:2, 2:ncells-2:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)
u(2:ncells-2:2, 3:ncells-1:2, 3:ncells-1:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)
u(3:ncells-1:2, 2:ncells-2:2, 2:ncells-2:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)
u(3:ncells-1:2, 2:ncells-2:2, 3:ncells-1:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)
u(3:ncells-1:2, 3:ncells-1:2, 2:ncells-2:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)
u(3:ncells-1:2, 3:ncells-1:2, 3:ncells-1:2) = u_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1)


end subroutine c1_prolongation


end module modules