module cart_3d_multigrid_mod
use modules
use functions

implicit none
contains


recursive subroutine V_cycle(u,x,dx,diff_coef,rho,alpha,n,dt,time)

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n), alpha
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt,  dx, x(n), time

integer :: max_iterations, it, nc, lowest_grid, total_iteration
double precision :: err, alpha_old
double precision ::  uc(n / 2 + 1,n / 2 + 1,n / 2 + 1), xc(n/2 + 1)
double precision::rho_c1(2:n/2,2:n/2,2:n/2)
total_iteration = 0

Select case(1)!> '0' for jacobi, '1' for v_cycle
    case(0)
    max_iterations = 1000000
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,it)
    print*, 'total iterations =', it
    print*, 'grid size =', n
   
    case(1)
    !> starting cycle of multigrid
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
        
        !> Pre smoothning
        print*, 'pre smoothning'
        max_iterations = 3 !maximum iterations allowed when calling jacobi
        alpha_old = alpha
        call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,it) 
        total_iteration = total_iteration + it
        !> Coarse grid
        nc = n / 2 + 1
        
            !> Restriction
            print*, 'Restriction'
            call c1_restriction(n,nc,u,rho,x,uc,rho_c1,xc,time,diff_coef)       
           
            !> grid level changing statement
            lowest_grid = (2)** 4 + 2
            if (nc .ge. 2*lowest_grid-2) then
                print*, 'calling v cycle'
                call V_cycle(uc,xc,2.d0*dx,diff_coef,rho_c1,alpha,nc,dt,time)
                else
                !> coarse grid solver
                print*, 'grid level = ', nc-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
                print*, 'Lowest grid solving'
                max_iterations = 1000000
                call Jacobi_relaxation(uc,2*dx,diff_coef,rho_c1,alpha,nc,dt,max_iterations,err,it)
                alpha = alpha_old
                print*, 'Changing alpha back to', alpha
                total_iteration = total_iteration + it
                print*, 'iterations =', it
            end if
           
        !> Prolongation
        print*, 'Prolongation'
        call c1_prolongation(n,nc,u,uc)
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
         write(2,*) x                !debug
         write(2,*) u(:,n/2,n/2)     !debug
         ! write(2,*) xc               !debug
         ! write(2,*) uc(:,nc/2,nc/2)  !debug      
        !> Post smoothning
        print*, 'Post smoothning'
        max_iterations = 1000000
        call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,it)
         write(2,*) x                !debug
         write(2,*) u(:,n/2,n/2)     !debug
        total_iteration = total_iteration + it
        print*, 'iterations =', it
        ! print*, err !debug
print*, 'total number of iterationsiterations =', total_iteration


end Select        



end subroutine V_cycle 
end module cart_3d_multigrid_mod

