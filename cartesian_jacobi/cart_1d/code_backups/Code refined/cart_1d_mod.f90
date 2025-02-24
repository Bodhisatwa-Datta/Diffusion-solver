module cart_1d_mod
implicit none
contains

subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,it_main)

integer, intent(in):: ncells, it_main
double precision , intent(inout):: u(ncells)
double precision , intent(in)::dx, diff_coef, rho(2:ncells-1), alpha, dt
double precision :: tol,err, delta_tau, Lu(2:ncells-1), nabla(2:ncells-1), prev_err
integer :: it, max_iterations

delta_tau =  alpha* (dx**2)/(2*diff_coef*dt) !first this is the initial then we adapth to the residual
tol = 1.d-9
err = 1.d5
prev_err = 1.d50
max_iterations = 101       !maximum number of iterations allowed
it = 0                                                                        !iteration

do while(err .gt. tol )

    it = it + 1   

    if (it_main == 1) then
    write(10, '(1000F12.6)') u
    end if

    nabla(2:ncells-1) = (u(1:ncells-2) + u(3:ncells) - 2.d0 * u(2:ncells-1)) / (dx**2)

    Lu(2:ncells-1) = u(2:ncells-1) - (diff_coef * nabla * dt)  

    u(2:ncells-1) = u(2:ncells-1) - delta_tau* ( Lu(2:ncells-1) - rho(2:ncells-1) )

    err = delta_tau * maxval(abs(Lu(2:ncells-1) - rho(2:ncells-1)))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop
    end if

    prev_err = err

end do

end subroutine Jacobi_relaxation

end module cart_1d_mod

