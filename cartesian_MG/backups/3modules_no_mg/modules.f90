module modules
implicit none
contains 

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,max_iterations)

integer, intent(in):: ncells, max_iterations
double precision , intent(inout):: u(ncells,ncells,ncells)
double precision , intent(in)::dx, diff_coef, rho(2:ncells-1,2:ncells-1,2:ncells-1), alpha, dt
double precision:: residuals(2:ncells-1,2:ncells-1,2:ncells-1)
double precision :: tol,err, delta_tau, prev_err
double precision :: Lu(2:ncells-1,2:ncells-1,2:ncells-1), nabla(2:ncells-1,2:ncells-1,2:ncells-1)
integer :: it !, max_iterations

delta_tau =  alpha* (dx**2)/(8*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-9
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number

do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

   
         
         print*, it      !debug
         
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
       
    prev_err = err

end do

end subroutine Jacobi_relaxation


subroutine First_restriction(ncells,ncells_c1,u,rho)

integer, intent(in):: ncells, ncells_c1

double precision, intent(in):: u(ncells,ncells,ncells), rho(2:ncells-1,2:ncells-1,2:ncells-1)
!double precision, intent(out):: u_c1(ncells_c1,ncells_c1,ncells_c1), rho_c1()


end subroutine First_restriction







end module modules