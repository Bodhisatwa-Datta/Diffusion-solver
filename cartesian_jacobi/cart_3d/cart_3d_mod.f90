module cart_3d_mod
implicit none
contains

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,it_main)

integer, intent(in):: ncells, it_main
double precision , intent(inout):: u(ncells,ncells,ncells)
double precision , intent(in)::dx, diff_coef, rho(2:ncells-1,2:ncells-1,2:ncells-1), alpha, dt
double precision :: tol,err, delta_tau, prev_err
double precision :: Lu(2:ncells-1,2:ncells-1,2:ncells-1), nabla(2:ncells-1,2:ncells-1,2:ncells-1)
integer :: it, max_iterations

delta_tau =  alpha* (dx**2)/(8*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-9
err = 1.d5
prev_err = 1.d50
max_iterations = 2       !maximum number of iterations allowed
it = 0      !iteration number


do while ( err .gt. tol ) !it .le. max_iterations !err .gt. tol .and.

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

    err = delta_tau * maxval(abs(Lu(2:ncells-1,2:ncells-1,2:ncells-1) - rho(2:ncells-1,2:ncells-1,2:ncells-1)))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop  
    end if
       
    prev_err = err

end do

end subroutine Jacobi_relaxation

end module cart_3d_mod

