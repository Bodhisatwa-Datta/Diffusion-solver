module cubedsphere_jacobi_mod
use modules

implicit none
contains

recursive subroutine V_cycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time)

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n), alpha
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations, it, nc, lowest_grid, total_iteration,j,k,i
double precision :: err, alpha_old
double precision ::  uc((n+1)/2,(n+1)/2,(n+1)/2), rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2), dr_c, d_xi_c, d_eta_c
double precision:: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2), X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
total_iteration = 0

Select case(1)!> '0' for jacobi, '1' for v_cycle
    case(0)
    max_iterations = 1000000
    call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)  
    print*, 'total iterations =', it
    print*, 'grid size =', n
    ! print*, u(:,(n+1)/2,(n+1)/2), '-0-0-0-0-0-0-0-'
    ! print*, r(:)

    case(1)
    !> starting cycle of multigrid
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'

        !> Pre smoothning
        print*, 'pre smoothning'
        max_iterations = 3 !maximum iterations allowed when calling jacobi        
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
        alpha_old = alpha
        total_iteration = total_iteration + it
        !> Coarse grid
        nc = (n+1)/2
        dr_c = 2.d0* dr
        d_xi_c = 2.d0* d_xi
        d_eta_c = 2.d0* d_eta
        
            !> Restriction
            print*, 'Restriction'
            call c1_restriction(n,nc,u,uc,rho,rho_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c,time,diff_coef)        
           
           
            !> grid level changing statement
            lowest_grid = 2**(4) + 1
            if (nc .gt. lowest_grid) then
                print*, 'calling v cycle'
                call V_cycle(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef,rho_c,alpha,nc,dt,time)
                else
                !> coarse grid solver
                print*, 'grid level = ', nc-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
                print*, 'Lowest grid solving'
                max_iterations = 1000000       
                 
               
                call Jacobi_relaxation(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,&
                                       diff_coef,rho_c,alpha,nc,dt,max_iterations,it)
                 ! print*, uc(:,(nc+1)/2,(nc+1)/2), '-0-0-0-0-0-0-0-' 
                 ! print*, rc(:)
                  ! stop
                 ! print*, u(:,(n+1)/2,(n+1)/2), '-0-0-0-0-0-0-0-'
               
                total_iteration = total_iteration + it

                ! print*, 'iterations =', it
            end if
            
        alpha = alpha_old 
        print*, 'Changing alpha back to', alpha
        
        !> Prolongation
        print*, 'Prolongation'
        call c1_prolongation(n,nc,u,uc)
        print*, 'grid level = ', n-2, '_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _'
        
        ! do i = 1,n
        ! print*, i
        ! do j = 1,n
        ! print*,u(i,:,j)
        ! end do
        ! end do
        
        ! do i = 1,nc
        ! print*, i
        ! do j = 1,nc
        ! print*,uc(i,:,j)
        ! end do
        ! end do
        ! print*, uc(:,(nc+1)/2,(nc+1)/2)  !debug
        ! print*, u(:,(n+1)/2,(n+1)/2)  !debug
         ! write(2,*) rc               !debug
         ! write(2,*) uc(:,(nc+1)/2,(nc+1)/2)  !debug  
         
         ! write(2,*) r                !debug
         ! write(2,*) u(:,(n+1)/2,(n+1)/2)     !debug      
                 
        !> Post smoothning
        print*, 'Post smoothning'
        max_iterations = 1000000
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
        ! print*, u(:,(n+1)/2,(n+1)/2), '-0-0-0-0-0-0-0-'
        
         write(2,*) r                !debug
         write(2,*) u(:,(n+1)/2,(n+1)/2)     !debug       
                 
        ! total_iteration = total_iteration + it
        ! print*, 'iterations =', it
        ! ! print*, err !debug
! print*, 'total number of iterationsiterations =', total_iteration


end Select        



end subroutine V_cycle 


end module cubedsphere_jacobi_mod

