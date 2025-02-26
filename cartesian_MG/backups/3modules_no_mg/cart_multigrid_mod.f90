module cart_3d_multigrid_mod
use modules

implicit none
contains


subroutine Multigrid(u,dx,diff_coef,rho,alpha,ncells,dt)

integer, intent(in):: ncells
double precision , intent(inout):: u(ncells,ncells,ncells)
double precision , intent(in)::dx, diff_coef, rho(2:ncells-1,2:ncells-1,2:ncells-1), alpha, dt

integer :: max_iterations
integer :: ncells_c1


!> starting cycle of multigrid

    max_iterations = 5 !maximum iterations allowed when calling jacobi

    !> Pre smoothning
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,ncells,dt,max_iterations)
    
    !> First Restriction
    ncells_c1 = ncells/2 + 1

  

end subroutine Multigrid



end module cart_3d_multigrid_mod

