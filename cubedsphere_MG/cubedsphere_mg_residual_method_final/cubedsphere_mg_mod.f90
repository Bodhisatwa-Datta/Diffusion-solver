module cubedsphere_jacobi_mod
use modules

implicit none
contains




recursive subroutine rsd_Vcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

integer, intent(in):: n, slv
double precision , intent(inout):: u(n,n,n), alpha
integer, intent(inout):: it
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations, nc, lowest_grid,j,k,i, aa, bb, cc, nn, aac, bbc, ccc
integer:: total_iteration, total_cycle, it_jac
double precision :: err, alpha_old
double precision :: dr_c, d_xi_c, d_eta_c
double precision:: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2), X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
double precision, allocatable :: corr(:,:,:), residuals(:,:,:), corr_c(:,:,:), residuals_c(:,:,:)



nc = ((n+1)/2)
dr_c = 2.d0* dr
d_xi_c = 2.d0* d_xi
d_eta_c = 2.d0* d_eta

allocate( corr(n,n,n) )
allocate( residuals(2:n-1,2:n-1,2:n-1) )

allocate( corr_c(nc,nc,nc) )
allocate( residuals_c(2:nc-1,2:nc-1,2:nc-1) )



! !print*,'Pre-smothning', n
max_iterations = 5 !maximum iterations allowed when calling jacobi        
call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
it = it + it_jac



!> calculating residuals
call compute_residual(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err,residuals)  

    !> restricting residuals
    call c1_restriction(n,nc,residuals,residuals_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c)
    
    corr_c = 0.d0
    
    !> solving a few steps and getting lower(calling recursive) or lowest grid solving
     !> grid level changing statement
            lowest_grid = 2**(3) + 1
            alpha_old = alpha
            if (nc .le. lowest_grid) then

                !> coarse grid solver
                ! !print*, 'coarsest grid solving', nc
                max_iterations = 100

                call Jacobi_relaxation(corr_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,&
                                       diff_coef,residuals_c,alpha_old,nc,dt,max_iterations,it_jac)
                
                it = it + it_jac
                
                else
                
                call rsd_Vcycle(corr_c, rc, xi_c, eta_c, X_c, Y_c, C_c, D_c,   &
                                    dr_c, d_xi_c, d_eta_c, diff_coef, residuals_c, &
                                    alpha_old, nc, dt, time, slv, it)
              end if

!> Prolongation    
call c1_prolongation(n,nc,corr,corr_c)



!> correction to u
u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)  + 0.99d0  * corr(2:n-1,2:n-1,2:n-1) 



!> Post smoothning
! !print*,'Post-smothning', n
max_iterations = 15
call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
it = it + it_jac

deallocate(corr, residuals, corr_c, residuals_c)


end subroutine rsd_Vcycle

recursive subroutine rsd_Fcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

integer, intent(in):: n, slv
double precision , intent(inout):: u(n,n,n), alpha
integer, intent(inout):: it
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations, nc, lowest_grid,j,k,i, aa, bb, cc, nn, aac, bbc, ccc
integer:: total_iteration, total_cycle, it_jac
double precision :: err, alpha_old
double precision ::  uc((n+1)/2,(n+1)/2,(n+1)/2), rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2), dr_c, d_xi_c, d_eta_c
double precision ::  uc_old((n+1)/2,(n+1)/2,(n+1)/2), u_old(n,n,n)
double precision:: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2), X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
double precision, allocatable :: corr(:,:,:), residuals(:,:,:), corr_c(:,:,:), residuals_c(:,:,:)
total_iteration = 0
total_cycle = 0


aa = (n+1)/2
bb = (n+1)/2
cc = (n+1)/2
nn = 2**(6) + 1 

aac = (((n+1)/2)+1)/2
bbc = (((n+1)/2)+1)/2
ccc = (((n+1)/2)+1)/2
u_old = 1.d-100



    !> Pre smoothning
        !print*,'Pre-smothning', n
        max_iterations = 2 !maximum iterations allowed when calling jacobi        
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
        it = it + it_jac
        
        !> Coarse grid
        nc = ((n+1)/2)
        dr_c = 2.d0* dr
        d_xi_c = 2.d0* d_xi
        d_eta_c = 2.d0* d_eta

        allocate( corr(n,n,n) )
        allocate( residuals(2:n-1,2:n-1,2:n-1) )

        allocate( corr_c(nc,nc,nc) )
        allocate( residuals_c(2:nc-1,2:nc-1,2:nc-1) )        


    !> calculating residuals
        call compute_residual(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err,residuals)
        
            !> restricting residuals
            call c1_restriction(n,nc,residuals,residuals_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c)
            corr_c = 0.d0        

           

            
    !> solving a few steps and getting lower(calling recursive) or lowest grid solving
     !> grid level changing statement
            lowest_grid = 2**(3) + 1
            alpha_old = alpha
            if (nc .le. lowest_grid) then

                !> coarse grid solver
                !print*, 'coarsest grid solving', nc
                max_iterations = 100

                call Jacobi_relaxation(corr_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,&
                                       diff_coef,residuals_c,alpha_old,nc,dt,max_iterations,it_jac)
                
                it = it + it_jac
                
                else
                
                call rsd_Fcycle(corr_c, rc, xi_c, eta_c, X_c, Y_c, C_c, D_c,   &
                                    dr_c, d_xi_c, d_eta_c, diff_coef, residuals_c, &
                                    alpha_old, nc, dt, time, slv, it)
              end if

                
           !> Prolongation    
            call c1_prolongation(n,nc,corr,corr_c)
            




            !> correction to u
            u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)  + 0.99d0  * corr(2:n-1,2:n-1,2:n-1)  

 

            !> Post smoothning
            !print*,'Post-smothning', n
            max_iterations = 15
            call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
            it = it + it_jac
            ! print*, err        !debug

            ! print*, 'vcycle', n    
            call rsd_Vcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)
            
            deallocate(corr, residuals, corr_c, residuals_c) 



end subroutine rsd_Fcycle 

recursive subroutine rsd_Wcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

integer, intent(in):: n, slv
double precision , intent(inout):: u(n,n,n), alpha
integer, intent(inout):: it
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations, nc, lowest_grid,j,k,i, aa, bb, cc, nn, aac, bbc, ccc
integer:: total_iteration, total_cycle, it_jac
double precision :: err, alpha_old
double precision ::  uc((n+1)/2,(n+1)/2,(n+1)/2), rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2), dr_c, d_xi_c, d_eta_c
double precision ::  uc_old((n+1)/2,(n+1)/2,(n+1)/2), u_old(n,n,n)
double precision:: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2), X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
double precision, allocatable :: corr(:,:,:), residuals(:,:,:), corr_c(:,:,:), residuals_c(:,:,:)
total_iteration = 0
total_cycle = 0


aa = (n+1)/2
bb = (n+1)/2
cc = (n+1)/2
nn = 2**(6) + 1 

aac = (((n+1)/2)+1)/2
bbc = (((n+1)/2)+1)/2
ccc = (((n+1)/2)+1)/2
u_old = 1.d-100



        !> Pre smoothning
        !print*,'Pre-smothning', n
        max_iterations = 2 !maximum iterations allowed when calling jacobi        
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
        it = it + it_jac
        
        !> Coarse grid
        nc = ((n+1)/2)
        dr_c = 2.d0* dr
        d_xi_c = 2.d0* d_xi
        d_eta_c = 2.d0* d_eta

        allocate( corr(n,n,n) )
        allocate( residuals(2:n-1,2:n-1,2:n-1) )

        allocate( corr_c(nc,nc,nc) )
        allocate( residuals_c(2:nc-1,2:nc-1,2:nc-1) )        


        !> calculating residuals
        call compute_residual(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err,residuals)
        
            !> restricting residuals
            call c1_restriction(n,nc,residuals,residuals_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c)
            corr_c = 0.d0        


    !> solving a few steps and getting lower(calling recursive) or lowest grid solving
     !> grid level changing statement
            lowest_grid = 2**(3) + 1
            alpha_old = alpha
            if (nc .le. lowest_grid) then

                !> coarse grid solver
                !print*, 'coarsest grid solving', nc
                max_iterations = 100

                call Jacobi_relaxation(corr_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,&
                                       diff_coef,residuals_c,alpha_old,nc,dt,max_iterations,it_jac)
                
                it = it + it_jac
                
                else
                
                call rsd_Wcycle(corr_c, rc, xi_c, eta_c, X_c, Y_c, C_c, D_c,   &
                                    dr_c, d_xi_c, d_eta_c, diff_coef, residuals_c, &
                                    alpha_old, nc, dt, time, slv, it)
                                    
                call rsd_Wcycle(corr_c, rc, xi_c, eta_c, X_c, Y_c, C_c, D_c,   &
                                    dr_c, d_xi_c, d_eta_c, diff_coef, residuals_c, &
                                    alpha_old, nc, dt, time, slv, it)
                                    
              end if

           !> Prolongation    
            call c1_prolongation(n,nc,corr,corr_c)            

            !> correction to u
            u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)  + 0.99d0  * corr(2:n-1,2:n-1,2:n-1)  
 
            !> Post smoothning
            !print*,'Post-smothning', n
            max_iterations = 15
            call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it_jac)
            it = it + it_jac
            ! print*, err        !debug
            
            deallocate(corr, residuals, corr_c, residuals_c)



end subroutine rsd_Wcycle 

recursive subroutine Solver(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

integer, intent(in):: n, slv
double precision , intent(inout):: u(n,n,n), alpha
integer, intent(inout):: it
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations,j,k,i, aa, bb, cc, nn, aac, bbc, ccc
integer:: total_iteration
total_iteration = 0



aa = (n+1)/2
bb = (n+1)/2
cc = (n+1)/2
nn = 2**(6) + 1 

aac = (((n+1)/2)+1)/2
bbc = (((n+1)/2)+1)/2
ccc = (((n+1)/2)+1)/2


Select case(slv)!> '0' for jacobi, '1' for v_cycle, , '2' for f_cycle
    case(0) !Case Jacobi
    max_iterations = 1d9
    print*, 'just jacobi'
    call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
    total_iteration = it    
    print*, 'total iterations =', it
    print*, 'grid size =', n
    ! print*, u(:,(n+1)/2,(n+1)/2), '-0-0-0-0-0-0-0-'
    ! print*, r(:)

    case(1) !Case Vcycle
    
            call rsd_Vcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

    case(2) !Case old Fcycle(my cycle)

            call rsd_Fcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)

    case(3) !case Wcycle

            call rsd_Wcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv,it)
             

    case default
            print*, 'Solver type is incorrect'

end Select        
 

end subroutine Solver 


end module cubedsphere_jacobi_mod

