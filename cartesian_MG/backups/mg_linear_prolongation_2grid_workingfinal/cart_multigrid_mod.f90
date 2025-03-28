module cart_3d_multigrid_mod
use modules

implicit none
contains


subroutine Multigrid(u,dx,diff_coef,rho,alpha,n,dt,BC)

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n)
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), alpha, dt, BC, dx

integer :: max_iterations
integer :: n_c1
double precision :: err
double precision ::  u_c1(n / 2 + 1,n / 2 + 1,n / 2 + 1) 
double precision, allocatable  ::rho_c1(:,:,:)

    !print*, u(:,3,3)                          !debug
    
!> starting cycle of multigrid

    max_iterations = 10 !maximum iterations allowed when calling jacobi

    !> Pre smoothning
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC)    
    ! print*, u(2:n-1,n/2,n/2)                                !debug
    ! write(1, '(1000F12.6)')  u(2:n-1,n/2,n/2)  !debug
    !print*, u(2:n-1,2:n-1,2:n-1) !debug
    !print*, err  !debug
    
    !> First Coarse grid
        n_c1 = n / 2 + 1
        allocate(rho_c1(2:n_c1-1, 2:n_c1-1, 2:n_c1-1))
        
        !> first restriction
        print*, 'restriction'
        call c1_restriction(n,n_c1,u,rho,u_c1,rho_c1,BC)
        
        !print*, u_c1(:,n_c1/2,n_c1/2) !debug
        !> first coarse grid solver
        print*, 'Coarse grid solving'
        max_iterations = 1000000
        
        call Jacobi_relaxation(u_c1,2*dx,diff_coef,rho_c1,alpha,n_c1,dt,max_iterations,err,BC)
        
        print*, u_c1(2:n_c1-1,n_c1/2,n_c1/2) !debug
        write(1, '(1000F12.6)') u_c1(2:n_c1-1,n_c1/2,n_c1/2) !debug
        !print*, err  !debug
        !print*, u_c1(2:n_c1-1,2:n_c1-1,2:n_c1-1) !debug
        
        !> first prolongation
        print*, 'prolongation'
        call c1_prolongation(n,n_c1,u,u_c1,BC)
        
        !print*, u(:,n/2,n/2)                                !debug
        ! print*, u(2:n-1,2:n-1,2:n-1)  !debug
        
        
        
    !> Post smoothning
    print*, 'fine grid solving'
    max_iterations = 1000000
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,bc)
    
    print*, u(2:n-1,n/2,n/2)                                !debug
    write(1, '(1000F12.6)')  u(2:n-1,n/2,n/2)  !debug    
    !print*, u(:,n/2,n/2)                                !debug
    !print*, err
end subroutine Multigrid



end module cart_3d_multigrid_mod

