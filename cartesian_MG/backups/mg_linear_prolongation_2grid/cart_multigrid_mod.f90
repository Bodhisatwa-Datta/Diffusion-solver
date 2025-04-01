module cart_3d_multigrid_mod
use modules

implicit none
contains


subroutine Multigrid(u,dx,diff_coef,rho,alpha,n,dt,BC)

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n)
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), alpha, dt, BC, dx

integer :: max_iterations, it
integer :: nc
double precision :: err
double precision ::  uc(n / 2 + 1,n / 2 + 1,n / 2 + 1) 
double precision, allocatable  ::rho_c1(:,:,:)

    !print*, u(:,3,3)                          !debug
    
!> starting cycle of multigrid

    max_iterations = 5 !maximum iterations allowed when calling jacobi

    !> Pre smoothning
    print*, 'pre smoothning'
    call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it) 
    
    ! print*, u(2:n-1,n/2,n/2)                                !debug
    print*, 'iterations =', it !debug
    write(1, '(1000F12.6)')  u(2:n-1,n/2,n/2)  !debug
    !print*, u(2:n-1,2:n-1,2:n-1) !debug
    !print*, err  !debug
    
    !> First Coarse grid
        nc = n / 2 + 1
        allocate(rho_c1(2:nc-1, 2:nc-1, 2:nc-1))
            
            !> first restriction
            print*, 'restriction'
            call c1_restriction(n,nc,u,rho,uc,rho_c1,BC)
            
            ! print*, uc(2:nc-1,nc/2,nc/2) !debug
            write(1, '(1000F12.6)') uc(2:nc-1,nc/2,nc/2) !debug
            
            
            !> first coarse grid solver
            print*, 'Coarse grid solving'
            max_iterations = 1000000
            
            call Jacobi_relaxation(uc,2*dx,diff_coef,rho_c1,alpha,nc,dt,max_iterations,err,BC,it)
            
            ! print*, uc(2:nc-1,nc/2,nc/2) !debug
            print*, 'iterations =', it !debug
            write(1, '(1000F12.6)') uc(2:nc-1,nc/2,nc/2) !debug
        
        
        !> first prolongation
        print*, 'prolongation'
        call c1_prolongation(n,nc,u,uc,BC)

        ! print*, u(2:n-1,n/2,n/2)                                !debug
        write(1, '(1000F12.6)')  u(2:n-1,n/2,n/2)  !debug          
        !print*, u(:,n/2,n/2)                                !debug
        ! print*, u(2:n-1,2:n-1,2:n-1)  !debug
        
        
        
    !> Post smoothning
    print*, 'fine grid solving'
    max_iterations = 1000000
    ! call Jacobi_relaxation(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,bc,it)
    call Post_smoothning(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it) !debug
    
    ! print*, u(2:n-1,n/2,n/2)                                !debug
    print*, 'iterations =', it !debug
    write(1, '(1000F12.6)')  u(2:n-1,n/2,n/2)  !debug    
    !print*, u(:,n/2,n/2)                                !debug
    !print*, err
end subroutine Multigrid



end module cart_3d_multigrid_mod

