! Full Approximation Scheme (FAS) multigrid cycles for the nonlinear operator.
!
! All levels retain one ghost cell on each side and have n=2^p+1 total points.
! Injection restriction transfers the full approximation; trilinear prolongation
! returns only the coarse-grid change. The same nonlinear operator and patch
! exchange callback are used on fine and coarse levels.
module fas_multigrid
use diffusion_kernels

implicit none
private
public :: Solver

! Cycle controls. Grids at or below LOWEST_GRID are solved only by smoothing.
integer, parameter :: LOWEST_GRID = 2**3 + 1
integer, parameter :: PRE_SMOOTH_STEPS = 2
integer, parameter :: POST_SMOOTH_STEPS = 15
integer, parameter :: AGGRESSIVE_POST_SMOOTH_STEPS = 50
integer, parameter :: COARSE_GRID_STEPS = 150

contains

recursive subroutine Vcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,it,lvl)
    ! Perform one nonlinear FAS V-cycle: pre-smooth, descend once, correct,
    ! and post-smooth. u is updated in place and it accumulates smoother steps.
    integer, intent(in) :: n, lvl
    double precision, intent(inout) :: u(n,n,n), alpha
    integer, intent(inout) :: it
    double precision, intent(in) :: diff_coef(n,n,n), rho(2:n-1,2:n-1,2:n-1)
    double precision, intent(in) :: dt, dr, d_eta, d_xi
    double precision, intent(in) :: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)

    ! nc and the *_c arrays describe the next coarser grid. uc_old is the
    ! restricted starting approximation used to form the prolongated FAS correction.
    integer :: nc, it_jac
    double precision :: dr_c, d_xi_c, d_eta_c
    double precision :: uc((n+1)/2,(n+1)/2,(n+1)/2)
    double precision :: uc_old((n+1)/2,(n+1)/2,(n+1)/2)
    double precision :: rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)
    double precision :: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2)
    double precision :: X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
    double precision :: diff_coef_c((n+1)/2,(n+1)/2,(n+1)/2)

    ! Remove high-frequency error before transferring information to a coarse grid.
    call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,PRE_SMOOTH_STEPS,it_jac)
    it = it + it_jac

    ! Construct the nonlinear coarse equation and save its initial approximation.
    call build_fas_coarse_problem(u,rho,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt, &
        nc,uc,rho_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,diff_coef_c,dr_c,d_xi_c,d_eta_c)
    uc_old = uc

    ! Stop recursion on the smallest supported grid and smooth it strongly.
    if (nc .le. LOWEST_GRID) then
        call Jacobi_relaxation(uc,rc,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c, &
            diff_coef_c,rho_c,alpha,nc,dt,COARSE_GRID_STEPS,it_jac)
        it = it + it_jac
    else
        call Vcycle(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,rho_c,alpha,nc,dt,it,lvl)
    end if

    ! Prolong only the coarse-grid change, then damp remaining fine-grid error.
    call c1_prolongation(n,nc,u,uc,uc_old,lvl)

    call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,POST_SMOOTH_STEPS,it_jac)
    it = it + it_jac
end subroutine Vcycle

recursive subroutine Solver(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,slv,it,lvl)
    ! Dispatch solver type: 0=Jacobi, 1=V-cycle, 2=F-cycle, 3=W-cycle.
    integer, intent(in) :: n, slv, lvl
    double precision, intent(inout) :: u(n,n,n), alpha
    integer, intent(inout) :: it
    double precision, intent(in) :: diff_coef(n,n,n), rho(2:n-1,2:n-1,2:n-1)
    double precision, intent(in) :: dt, dr, d_eta, d_xi
    double precision, intent(in) :: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)

    integer :: nc, it_jac
    double precision :: dr_c, d_xi_c, d_eta_c
    double precision :: uc((n+1)/2,(n+1)/2,(n+1)/2)
    double precision :: uc_old((n+1)/2,(n+1)/2,(n+1)/2)
    double precision :: rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)
    double precision :: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2)
    double precision :: X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
    double precision :: diff_coef_c((n+1)/2,(n+1)/2,(n+1)/2)

    select case(slv)
    case(0)
        ! Plain relaxation provides a baseline without coarse-grid correction.
        call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,1000000000,it)
        print*, 'total iterations =', it
        print*, 'grid size =', n

    case(1)
        ! A V-cycle visits each successively coarser level once.
        call Vcycle(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,it,lvl)

    case(2)
        ! An F-cycle recursively descends, then performs an extra V-cycle while
        ! returning upward. Strong post-smoothing stabilizes nonlinear correction.
        call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,PRE_SMOOTH_STEPS,it_jac)
        it = it + it_jac

        call build_fas_coarse_problem(u,rho,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt, &
            nc,uc,rho_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,diff_coef_c,dr_c,d_xi_c,d_eta_c)
        uc_old = uc

        if (nc .le. LOWEST_GRID) then
            call Jacobi_relaxation(uc,rc,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c, &
                diff_coef_c,rho_c,alpha,nc,dt,COARSE_GRID_STEPS,it_jac)
            it = it + it_jac
        else
            call Solver(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,rho_c,alpha,nc,dt,slv,it,lvl)
            call Vcycle(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,rho_c,alpha,nc,dt,it,lvl)
        end if

        call c1_prolongation(n,nc,u,uc,uc_old,lvl)
        call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,AGGRESSIVE_POST_SMOOTH_STEPS,it_jac)
        it = it + it_jac

    case(3)
        ! A W-cycle solves each nonterminal coarse problem twice before returning.
        call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,PRE_SMOOTH_STEPS,it_jac)
        it = it + it_jac

        call build_fas_coarse_problem(u,rho,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt, &
            nc,uc,rho_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,diff_coef_c,dr_c,d_xi_c,d_eta_c)
        uc_old = uc

        if (nc .gt. LOWEST_GRID) then
            call Solver(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,rho_c,alpha,nc,dt,slv,it,lvl)
            call Solver(uc,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,rho_c,alpha,nc,dt,slv,it,lvl)
        else
            call Jacobi_relaxation(uc,rc,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c, &
                diff_coef_c,rho_c,alpha,nc,dt,COARSE_GRID_STEPS,it_jac)
            it = it + it_jac
        end if

        call c1_prolongation(n,nc,u,uc,uc_old,lvl)
        call Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,AGGRESSIVE_POST_SMOOTH_STEPS,it_jac)
        it = it + it_jac

    case default
        print*, 'Solver type is incorrect'
    end select
end subroutine Solver

! Build N_c(uc)=rho_c using the FAS tau correction. Unlike correction
! multigrid, FAS transfers the full approximation and supports nonlinear N.
subroutine build_fas_coarse_problem(u,rho,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt, &
        nc,uc,rho_c,rc,xi_c,eta_c,X_c,Y_c,C_c,D_c,diff_coef_c,dr_c,d_xi_c,d_eta_c)
    integer, intent(in) :: n
    integer, intent(out) :: nc
    double precision, intent(inout) :: u(n,n,n)
    double precision, intent(in) :: rho(2:n-1,2:n-1,2:n-1)
    double precision, intent(in) :: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta, dt
    double precision, intent(out) :: uc((n+1)/2,(n+1)/2,(n+1)/2)
    double precision, intent(out) :: rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)
    double precision, intent(out) :: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2)
    double precision, intent(out) :: X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
    double precision, intent(out) :: diff_coef_c((n+1)/2,(n+1)/2,(n+1)/2)
    double precision, intent(out) :: dr_c, d_xi_c, d_eta_c
    double precision :: Lu_uc(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)
    double precision :: Lu(2:n-1,2:n-1,2:n-1)
    double precision :: Lu_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)

    ! Coarsening retains both boundaries and doubles every coordinate spacing.
    nc = (n + 1) / 2
    dr_c = 2.d0 * dr
    d_xi_c = 2.d0 * d_xi
    d_eta_c = 2.d0 * d_eta

    call c1_restriction(n,nc,u,uc,rho,rho_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c)
    ! Restrict D on the same coincident nodes used for u.
    diff_coef_c = diff_coef(1:n:2,1:n:2,1:n:2)
    if (associated(patch_exchange_callback)) then
        call patch_exchange_callback(diff_coef_c,xi_c,eta_c,1)
    end if
    call refresh_angular_ghosts(uc,X_c,Y_c,nc)
    call nonlinear_op(uc,rc,X_c,Y_c,C_c,D_c,dr_c,d_xi_c,d_eta_c,diff_coef_c,nc,dt,Lu_uc)
    call refresh_angular_ghosts(u,X,Y,n)
    call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)

    ! FAS right-hand side:
    ! rho_c = I(rho) + N_c(I(u)) - I(N_f(u)).
    Lu_c = Lu(3:n-2:2,3:n-2:2,3:n-2:2)
    rho_c = rho_c + Lu_uc - Lu_c
end subroutine build_fas_coarse_problem

end module fas_multigrid
