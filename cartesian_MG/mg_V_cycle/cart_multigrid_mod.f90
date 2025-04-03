module cart_3d_multigrid_mod
use modules

implicit none
contains


recursive subroutine V_cycle(u,dx,diff_coef,rho,alpha,n,dt,BC)

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n), alpha
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, BC, dx

integer :: max_iterations, it, nc, lowest_grid
double precision :: err
double precision ::  uc(n / 2 + 1,n / 2 + 1,n / 2 + 1) 
double precision::rho_c1(2:n/2,2:n/2,2:n/2)

Select case(1)!> '0' for jacobi, '1' for v_cycle
    case(0)
    max_iterations = 1000000
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it)
    print*, 'total iterations =', it
    case(1)
    !> starting cycle of multigrid
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
        
        !> Pre smoothning
        print*, 'pre smoothning'
        max_iterations = 5 !maximum iterations allowed when calling jacobi
        call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it) 
        
        !> Coarse grid
        nc = n / 2 + 1
        
            !> Restriction
            print*, 'Restriction'
            call c1_restriction(n,nc,u,rho,uc,rho_c1,BC)       
            
            !> grid level changing statement
            lowest_grid = (2)**3 + 2
            if (nc .ge. 2*lowest_grid-2) then
                ! print*, 'calling v cycle'
                call V_cycle(uc,2*dx,diff_coef,rho_c1,alpha,nc,dt,BC)
                else
                !> coarse grid solver
                print*, 'grid level = ', nc-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
                print*, 'Lowest grid solving'
                max_iterations = 1000000
                call Jacobi_relaxation(uc,2*dx,diff_coef,rho_c1,alpha,nc,dt,max_iterations,err,BC,it)
                print*, 'total iterations =', it
            end if
           
        !> Prolongation
        print*, 'Prolongation'
        call c1_prolongation(n,nc,u,uc,BC)
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
              
        !> Post smoothning
        print*, 'Post smoothning'
        max_iterations = 1000000
        call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,bc,it)
        print*, 'total iterations =', it
        ! print*, err !debug

end Select        

end subroutine V_cycle 
end module cart_3d_multigrid_mod

