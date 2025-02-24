module cart_1d_mod
implicit none
 contains

 subroutine Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,x,it_main)
  integer, intent(in):: ncells, it_main
  double precision , intent(inout):: u(ncells)
  double precision , intent(in)::dx, diff_coef, rho(2:ncells-1), alpha, dt,x(ncells)
  double precision :: tol,err, delta_tau, Lu(2:ncells-1), nabla(2:ncells-1), prev_err
  integer :: it, max_iterations, i

  delta_tau =  alpha* (dx**2)/(2*diff_coef*dt) !first this is the initial then we adapth to the residual
  tol = 1.d-9
  err = 1.d5
  prev_err = 1.d50
  max_iterations = 100       !maximum number of iterations allowed
  it = 0                                                                         !debug
  
  !print*,'u' ,u ,'delta_tau',delta_tau             !debug
  
   
  do while(err .gt. tol ) !.and. it .le. max_iterations) !put max iteration if tolerance is unstable
   it = it + 1                                            
   if (it_main == 1) then
   write(10, '(1000F12.6)') u
   end if
   
   !dt =  0.1d0               !debug: remove later when code is working!
   
   !print*, '---------------------------------------------------------------------------------------'!debug   
   !print*, 'iteration=', it       !debug
   nabla(2:ncells-1) = (u(1:ncells-2) + u(3:ncells) - 2.d0 * u(2:ncells-1)) / (dx**2)

   Lu(2:ncells-1) = u(2:ncells-1) - (diff_coef * nabla * dt)  !changes: added dt to only the nabla term

   u(2:ncells-1) = u(2:ncells-1) - delta_tau* ( Lu(2:ncells-1) - rho(2:ncells-1) )  !original expression 
   
   
   !u(2:ncells-1) = u(2:ncells-1) -  delta_tau* (Lu(2:ncells-1) - rho(2:ncells-1)) !debug with sign change, everthing just goes verly lo wwhich is unsphysical(so decreasing error is misleading)
   
   !u(2:ncells-1) = (u(2:ncells-1) + delta_tau * (diff_coef * nabla + rho(2:ncells-1))) / (1 + delta_tau / delta_tau)     !given as debug, working but expression is incorrect

    
   err = delta_tau * maxval(abs(Lu(2:ncells-1) - rho(2:ncells-1)))
   
   if (err .gt. prev_err) then
    print*, 'Jacobi relalxation is diverging decrease alpha'
	Stop
   end if
   
   prev_err = err
   !delta_tau = 1.d-1 / maxval(abs(Lu(2:ncells-1) - rho(2:ncells-1))) !this is such that the contribution factor never exceeds the residual so can never diverge
   
   
   !print*,    'main iteration=', it_main ,'.     .','jacobi iteration=',it,'.          .', 'err=' , err   
   !print*, maxval(abs(Lu(2:ncells-1) - rho(2:ncells-1)))
   !print*,      u !debug
   !print*,     'modifying term:', delta_tau* (Lu(2:ncells-1) - rho(2:ncells-1)), 'u:', u(2:ncells-1)  !debug
   !print*,     'Lu:', delta_tau* Lu(2:ncells-1), 'u:', u  !debug   
  !print*,    Lu , '-------------------------'                  !debug
   !print*,    rho                                                !debug
   !exit                                                         !debug
   
   end do
  !print*,    'err in jacobi=' , err   !debug
   
 end subroutine Jacobi_relaxation




 end module cart_1d_mod

