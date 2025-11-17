module cubedsphere_jacobi_mod
use modules

implicit none
contains

recursive subroutine V_cycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,time,slv)

integer, intent(in):: n, slv
double precision , intent(inout):: u(n,n,n), alpha
double precision , intent(in):: diff_coef, rho(2:n-1,2:n-1,2:n-1), dt, dr,d_eta,d_xi, time
double precision , intent(in):: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
integer :: max_iterations, it, nc, lowest_grid,j,k,i, aa, bb, cc, nn, aac, bbc, ccc
integer:: total_iteration, total_cycle
double precision :: err, alpha_old
double precision ::  uc((n+1)/2,(n+1)/2,(n+1)/2), rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2), dr_c, d_xi_c, d_eta_c
double precision ::  uc_old((n+1)/2,(n+1)/2,(n+1)/2), u_old(n,n,n)
double precision:: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2), X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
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

Select case(slv)!> '0' for jacobi, '1' for v_cycle
    case(0)
    max_iterations = 1d9
    call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
    total_iteration = it    
    print*, 'total iterations =', it
    print*, 'grid size =', n
    ! print*, u(:,(n+1)/2,(n+1)/2), '-0-0-0-0-0-0-0-'
    ! print*, r(:)

    case(1)
    total_iteration = 18
    
    do while(maxval(abs(u_old-u)) .gt. 0.01d0)
    
    
    !> starting cycle of multigrid

        !> Pre smoothning
        max_iterations = 3 !maximum iterations allowed when calling jacobi        
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
        !> Coarse grid
        nc = ((n+1)/2)
        dr_c = 2.d0* dr
        d_xi_c = 2.d0* d_xi
        d_eta_c = 2.d0* d_eta
        
            !> Restriction
            call c1_restriction(n,nc,u,uc,rho,rho_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c,time,diff_coef)        
            
            !> saving coase grid uc and u
            uc_old = uc
            u_old = u
           
            !> grid level changing statement
            lowest_grid = 2**(4) + 1
            if (nc .gt. lowest_grid) then
                call V_cycle(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef,rho_c &
                            ,alpha,nc,dt,time,slv)
                else
                !> coarse grid solver
                max_iterations = 10       
                call Jacobi_relaxation(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,&
                                       diff_coef,rho_c,alpha,nc,dt,max_iterations,it)
            end if
            
        !> Prolongation
        call c1_prolongation(n,nc,u,uc,uc_old,r,rc)

          
        !> Post smoothning
        max_iterations = 5
        call Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)

        total_cycle = total_cycle + 1

end do


   ! print*, 'total number of iterationsiterations =', total_cycle * total_iteration

end Select        



end subroutine V_cycle 


end module cubedsphere_jacobi_mod

