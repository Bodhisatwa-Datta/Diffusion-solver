module cart_3d_multigrid_mod
use modules

implicit none
contains


subroutine Multigrid(u,dx,diff_coef,rho,alpha,ncells,dt,BC)

integer, intent(in):: ncells
double precision , intent(inout):: u(ncells,ncells,ncells)
double precision , intent(in):: diff_coef, rho(2:ncells-1,2:ncells-1,2:ncells-1), alpha, dt, BC, dx

integer :: max_iterations
integer :: ncells_c1
double precision :: err, dx_c1
double precision, allocatable ::  u_c1(:,:,:), rho_c1(:,:,:)

    !print*, u(:,3,3)                          !debug
    
!> starting cycle of multigrid

    max_iterations = 99999999 !maximum iterations allowed when calling jacobi

    !> Pre smoothning
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,max_iterations,err)
    
    print*, u(:,ncells/2,ncells/2)                                !debug
    !print*, u(2:ncells-1,2:ncells-1,2:ncells-1) !debug
    
    !> First Coarse grid
        ncells_c1 = ncells / 2 + 1
        allocate(u_c1(ncells_c1, ncells_c1, ncells_c1))
        allocate(rho_c1(2:ncells_c1-1, 2:ncells_c1-1, 2:ncells_c1-1))
        
        !> first restriction
        call c1_restriction(ncells,ncells_c1,u,rho,u_c1,rho_c1,BC)
        
        !print*, u_c1(:,ncells_c1/2,ncells_c1/2) !debug
        !> first coarse grid solver       
        max_iterations = 1000000      
        dx_c1 = 1.d0 / (ncells_c1 -2.d0)
        call c1_solver(u_c1,dx_c1,diff_coef,rho_c1,alpha,ncells_c1,dt,max_iterations)
        
        print*, u_c1(:,ncells_c1/2,ncells_c1/2) !debug
        !print*, u_c1(2:ncells_c1-1,2:ncells_c1-1,2:ncells_c1-1) !debug
        
        !> first prolongation
        call c1_prolongation(ncells,ncells_c1,u,u_c1,BC)
        print*, u(:,ncells/2,ncells/2)                                !debug
        ! print*, u(2:ncells-1,2:ncells-1,2:ncells-1)  !debug
        
        
        
    !> Post smoothning
    max_iterations = 1000000
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,max_iterations,err)
    print*, u(:,ncells/2,ncells/2)                                !debug
    print*, err
end subroutine Multigrid



end module cart_3d_multigrid_mod

