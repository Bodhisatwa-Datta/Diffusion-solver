! Numerical kernels shared by the time integrator and multigrid solver.
!
! Array-index convention used throughout this file:
!   i -> radial coordinate r
!   j -> cubed-sphere angular coordinate xi, with X = tan(xi)
!   k -> cubed-sphere angular coordinate eta, with Y = tan(eta)
! The physical domain is indexed by 2:n-1. Indices 1 and n hold boundary values.
! Important: the argument D is sqrt(1+Y^2), an eta metric factor. The physical
! diffusion coefficient is always named diff_coef or Dfld.
module modules
implicit none

! Positive floors prevent division by zero in the nonlinear relaxation and FLD model.
double precision, parameter :: FLD_U_FLOOR = 1.d-30
double precision, parameter :: FLD_EPS = 1.d-30
! Keep the limiter disabled while validating variable-coefficient diffusion itself.
logical, parameter :: USE_FLD_LIMITER = .false.

! Select the spatial discretization used inside the common implicit/FAS operator.
integer, parameter :: FLUX_FORM = 1
integer, parameter :: PRODUCT_RULE_FORM = 2
integer, parameter :: DIFFUSION_METHOD = PRODUCT_RULE_FORM

contains

subroutine Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
    ! Approximately solve N(u) = rho by damped pseudo-time/Jacobi iterations,
    ! where N(u) = u - dt*div(D_eff*grad(u)). Boundary entries are not updated.
    integer, intent(in) :: n, max_iterations
    double precision, intent(inout) :: u(n,n,n)
    double precision, intent(in) :: alpha
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: dr, d_xi, d_eta, rho(2:n-1,2:n-1,2:n-1), dt
    double precision, intent(in) :: diff_coef(n,n,n)
    integer, intent(out) :: it

    ! Interior work arrays: operator value, residual magnitude, proposed state,
    ! and last accepted state.
    double precision :: Lu(2:n-1,2:n-1,2:n-1)
    double precision :: residuals(2:n-1,2:n-1,2:n-1)
    double precision :: u_new(2:n-1,2:n-1,2:n-1)
    double precision :: u_previous(2:n-1,2:n-1,2:n-1)
    double precision :: tol, delta_tau, prev_err, err, relax_alpha
    integer :: backtracks
    integer :: count, count_rate, count_max
    real(8) :: time_now, time_last_print, time_start

    ! Wall-clock values are used only for periodic progress reporting.
    call system_clock(count, count_rate, count_max)
    time_last_print = real(count) / real(count_rate)
    time_start = time_last_print

    ! Scale pseudo-time with the smallest spacing and largest D.
    ! This relaxation step is distinct from the physical time step dt.
    relax_alpha = alpha
    delta_tau = relax_alpha * min(dr**2, d_xi**2, d_eta**2) / max(maxval(diff_coef) * dt, FLD_EPS)
    tol = 1.d-2
    err = 1.d5
    prev_err = 1.d70
    it = 1
    ! Save the last accepted interior state for step rejection.
    u_previous = u(2:n-1,2:n-1,2:n-1)
    backtracks = 0

    do while (err .gt. tol .and. it .lt. max_iterations)
        call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)

        ! Form the implicit residual and a positivity-preserving update.
        residuals = abs(Lu - rho)
        u_new = max(FLD_U_FLOOR, u(2:n-1,2:n-1,2:n-1) - delta_tau * (Lu - rho))
        err = maxval(residuals)

        ! Reject a residual-increasing update and retry with half the damping.
        if (err .gt. prev_err) then
            backtracks = backtracks + 1
            relax_alpha = 0.5d0 * relax_alpha
            delta_tau = relax_alpha * min(dr**2, d_xi**2, d_eta**2) / max(maxval(diff_coef) * dt, FLD_EPS)
            u(2:n-1,2:n-1,2:n-1) = u_previous
            err = prev_err
            if (backtracks >= 12 .or. relax_alpha < 1.d-12) exit
            cycle
        end if

        call system_clock(count)
        time_now = real(count) / real(count_rate)
        if (time_now - time_last_print >= 10.d0) then
            print '(A, I9, A, F11.8, A, F11.8)', 'Iteration: ', it, ' error = ', err, &
                ', Percentage completed: ', min(100.0d0, max(0.0d0, 100.0d0 * tol / err))
            time_last_print = time_now
            write(2,*) err, it, time_now - time_start
        end if

        u_previous = u(2:n-1,2:n-1,2:n-1)
        u(2:n-1,2:n-1,2:n-1) = u_new
        prev_err = err
        backtracks = 0
        it = it + 1
        ! print*, err  !debug
    end do

    ! The loop applies an update at its end, so max_iterations may be reached
    ! before that final candidate is checked at the top of another iteration.
    ! Validate it here and restore the last accepted state if it increased the residual.
    call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)
    err = maxval(abs(Lu - rho))
    if (err .gt. prev_err) then
        u(2:n-1,2:n-1,2:n-1) = u_previous
    end if
end subroutine Jacobi_relaxation

subroutine BC_assign(n,r,X,Y,u,time,diff_coef)
    ! Apply analytic Dirichlet data on all six boundary faces.
    ! Edges and corners are assigned repeatedly but always receive the same value.
    integer, intent(in) :: n
    double precision, intent(in) :: r(n), X(n), Y(n), time, diff_coef
    double precision, intent(inout) :: u(n,n,n)
    integer :: i, j, k

    do k = 1, n
        do j = 1, n
            do i = 1, n, n-1
                u(i,j,k) = analytic_solution(r(i), X(j), Y(k), r(1), r(n), time, diff_coef)
            end do
        end do
    end do

    do k = 1, n
        do j = 1, n, n-1
            do i = 1, n
                u(i,j,k) = analytic_solution(r(i), X(j), Y(k), r(1), r(n), time, diff_coef)
            end do
        end do
    end do

    do k = 1, n, n-1
        do j = 1, n
            do i = 1, n
                u(i,j,k) = analytic_solution(r(i), X(j), Y(k), r(1), r(n), time, diff_coef)
            end do
        end do
    end do
end subroutine BC_assign

subroutine Test_nabla_accuracy(u,r,X,Y,C,D,dr,d_xi,d_eta,n)
    ! Diagnostic for the legacy Laplacian stencil using a field with nabla^2 u = 2.
    integer, intent(in) :: n
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: u(n,n,n)
    double precision :: true_nabla(2:n-1,2:n-1,2:n-1)
    double precision :: nabla(2:n-1,2:n-1,2:n-1)
    double precision :: Lu(2:n-1,2:n-1,2:n-1)

    call laplacian(u,r,X,Y,C,D,dr,d_xi,d_eta,n,nabla)
    true_nabla = 2.d0
    Lu = abs(nabla - true_nabla)

    print*, 'linear domain length =', n - 2
    print*, 'spacing h = ', 1.d0 / dble(n)
    print*, maxval(Lu), 'laplacian - error'
end subroutine Test_nabla_accuracy

subroutine c1_restriction(n,nc,u,uc,rho,rho_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c)
    ! Injection restriction to nc=(n+1)/2; every second fine point is retained.
    integer, intent(in) :: n, nc
    double precision, intent(in) :: u(n,n,n), rho(2:n-1,2:n-1,2:n-1)
    double precision, intent(in) :: r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
    double precision, intent(inout) :: uc(nc,nc,nc), rho_c(2:nc-1,2:nc-1,2:nc-1)
    double precision, intent(inout) :: rc(nc), xi_c(nc), eta_c(nc), X_c(nc), Y_c(nc), C_c(nc), D_c(nc)
    integer :: i

    do i = 1, nc
        rc(i) = r(2*i - 1)
        xi_c(i) = xi(2*i - 1)
        eta_c(i) = eta(2*i - 1)
        X_c(i) = X(2*i - 1)
        Y_c(i) = Y(2*i - 1)
        C_c(i) = C(2*i - 1)
        D_c(i) = D(2*i - 1)
    end do

    ! Restrict the state including boundaries; fine index 3 maps to coarse index 2.
    uc = u(1:n:2,1:n:2,1:n:2)
    rho_c = rho(3:n-2:2,3:n-2:2,3:n-2:2)
end subroutine c1_restriction

subroutine c1_prolongation(n,nc,u,uc,uc_old,lvl)
    ! Trilinearly prolong the FAS correction uc-uc_old.
    ! lvl is a percentage: lvl=100 applies the entire coarse correction.
    integer, intent(in) :: n, nc, lvl
    double precision, intent(in) :: uc(nc,nc,nc), uc_old(nc,nc,nc)
    double precision, intent(inout) :: u(n,n,n)
    double precision :: corrc(nc,nc,nc), corr(n,n,n)

    corrc = 0.d0
    corr = 0.d0
    ! FAS transfers the change in the coarse approximation, not uc itself.
    corrc(2:nc-1,2:nc-1,2:nc-1) = uc(2:nc-1,2:nc-1,2:nc-1) - uc_old(2:nc-1,2:nc-1,2:nc-1)

    ! Copy coincident points, then interpolate in eta, xi, and r below.
    corr(3:n-2:2,3:n-2:2,3:n-2:2) = corrc(2:nc-1,2:nc-1,2:nc-1)
    corr(3:n-2:2,3:n-2:2,2:n-1:2) = (corr(3:n-2:2,3:n-2:2,1:n-2:2) + corr(3:n-2:2,3:n-2:2,3:n:2))/2.d0
    corr(3:n-2:2,2:n-1:2,3:n-2:2) = (corr(3:n-2:2,1:n-2:2,3:n-2:2) + corr(3:n-2:2,3:n:2,3:n-2:2))/2.d0
    corr(3:n-2:2,2:n-1:2,2:n-1:2) = (corr(3:n-2:2,2:n-1:2,1:n-2:2) + corr(3:n-2:2,2:n-1:2,3:n:2))/2.d0
    corr(2:n-1:2,2:n-1,2:n-1) = (corr(1:n-2:2,2:n-1,2:n-1) + corr(3:n:2,2:n-1,2:n-1))/2.d0

    ! Boundary corrections remain zero for Dirichlet data. The interpolation
    ! above therefore tapers the coarse correction toward every boundary.

    ! Apply the requested fraction of the interpolated correction.
    u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) + lvl * 1.d-2 * corr(2:n-1,2:n-1,2:n-1)
end subroutine c1_prolongation

subroutine error(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err)
    ! Return the infinity norm of the nonlinear residual N(u)-rho.
    integer, intent(in) :: n
    double precision, intent(inout) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: dr, d_xi, d_eta, rho(2:n-1,2:n-1,2:n-1), dt
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(out) :: err
    double precision :: Lu(2:n-1,2:n-1,2:n-1)

    call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)
    err = maxval(abs(Lu - rho))
end subroutine error

subroutine linop(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)
    ! Compatibility wrapper for the former linear name; it now evaluates N(u).
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta, dt
    double precision, intent(out) :: Lu(2:n-1,2:n-1,2:n-1)

    call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)
end subroutine linop

subroutine nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Nu)
    ! Backward Euler: N(u) = u - dt*div(D_eff*grad(u)).
    ! Solving N(u_new)=u_old advances the equation by one physical time step.
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta, dt
    double precision, intent(out) :: Nu(2:n-1,2:n-1,2:n-1)
    double precision :: diffusion(2:n-1,2:n-1,2:n-1)

    select case (DIFFUSION_METHOD)
    case (FLUX_FORM)
        call fld_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    case (PRODUCT_RULE_FORM)
        call product_rule_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    case default
        error stop 'Unknown DIFFUSION_METHOD'
    end select

    Nu = u(2:n-1,2:n-1,2:n-1) - dt * diffusion
end subroutine nonlinear_op

subroutine effective_diffusion_coefficient(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,D_eff)
    ! Construct the coefficient used by either spatial discretization. With the
    ! limiter disabled this is simply diff_coef; otherwise both methods use the
    ! same FLD-limited coefficient.
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(out) :: D_eff(n,n,n)

    double precision :: ur, uxi, ueta, grad2, grad_mag, Rfld, lambda
    integer :: i, j, k

    D_eff = diff_coef

    if (USE_FLD_LIMITER) then
        do k = 2, n-1
            do j = 2, n-1
                do i = 2, n-1
                    ur = (u(i+1,j,k) - u(i-1,j,k)) / (2.d0 * dr)
                    uxi = (u(i,j+1,k) - u(i,j-1,k)) / (2.d0 * d_xi)
                    ueta = (u(i,j,k+1) - u(i,j,k-1)) / (2.d0 * d_eta)

                    grad2 = grad_squared(ur,uxi,ueta,r(i),X(j),Y(k),C(j),D(k))
                    grad_mag = sqrt(max(0.d0, grad2))
                    Rfld = diff_coef(i,j,k) * grad_mag / max(u(i,j,k), FLD_U_FLOOR)
                    lambda = fld_limiter(Rfld)
                    D_eff(i,j,k) = diff_coef(i,j,k) * lambda
                end do
            end do
        end do

        ! Boundary-adjacent derivatives require the limited coefficient there.
        D_eff(1,:,:) = D_eff(2,:,:)
        D_eff(n,:,:) = D_eff(n-1,:,:)
        D_eff(:,1,:) = D_eff(:,2,:)
        D_eff(:,n,:) = D_eff(:,n-1,:)
        D_eff(:,:,1) = D_eff(:,:,2)
        D_eff(:,:,n) = D_eff(:,:,n-1)
    end if
end subroutine effective_diffusion_coefficient

subroutine product_rule_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    ! Alternative discretization based on the vector product rule:
    !   div(D_eff*grad(u)) = D_eff*laplacian(u) + grad(D_eff).grad(u).
    ! Centered derivatives make this second order for smooth u and D_eff, but the
    ! resulting discrete operator is not exactly face-by-face conservative.
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(out) :: diffusion(2:n-1,2:n-1,2:n-1)

    double precision, allocatable :: D_eff(:,:,:)
    double precision, allocatable :: lap_u(:,:,:)
    double precision :: ur, uxi, ueta, kappa_r, kappa_xi, kappa_eta
    integer :: i, j, k

    allocate(D_eff(n,n,n))
    allocate(lap_u(2:n-1,2:n-1,2:n-1))

    call effective_diffusion_coefficient(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,D_eff)
    call laplacian(u,r,X,Y,C,D,dr,d_xi,d_eta,n,lap_u)

    do k = 2, n-1
        do j = 2, n-1
            do i = 2, n-1
                ur = (u(i+1,j,k) - u(i-1,j,k)) / (2.d0 * dr)
                uxi = (u(i,j+1,k) - u(i,j-1,k)) / (2.d0 * d_xi)
                ueta = (u(i,j,k+1) - u(i,j,k-1)) / (2.d0 * d_eta)

                kappa_r = (D_eff(i+1,j,k) - D_eff(i-1,j,k)) / (2.d0 * dr)
                kappa_xi = (D_eff(i,j+1,k) - D_eff(i,j-1,k)) / (2.d0 * d_xi)
                kappa_eta = (D_eff(i,j,k+1) - D_eff(i,j,k-1)) / (2.d0 * d_eta)

                diffusion(i,j,k) = D_eff(i,j,k) * lap_u(i,j,k) &
                    + gradient_dot_product(ur,uxi,ueta,kappa_r,kappa_xi,kappa_eta, &
                        r(i),X(j),Y(k),C(j),D(k))
            end do
        end do
    end do

    deallocate(D_eff, lap_u)
end subroutine product_rule_diffusion_operator

subroutine fld_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    ! Conservative second-order discretization of div(D_eff*grad(u)).
    ! Face fluxes are differenced as div(F)=[d_r F^r+d_xi F^xi+d_eta F^eta]/J.
    ! With the limiter disabled, D_eff is exactly the supplied coefficient array.
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(out) :: diffusion(2:n-1,2:n-1,2:n-1)

    ! Dfld is the effective nodal diffusivity; the scalars hold the six
    ! surrounding face fluxes and the cell-centered Jacobian.
    double precision, allocatable :: Dfld(:,:,:)
    double precision :: flux_r_plus, flux_r_minus, flux_xi_plus, flux_xi_minus
    double precision :: flux_eta_plus, flux_eta_minus, jac_cell
    integer :: i, j, k

    allocate(Dfld(n,n,n))
    call effective_diffusion_coefficient(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,Dfld)

    ! Shared face data makes flux leaving one cell enter its neighbor.
    do k = 2, n-1
        do j = 2, n-1
            do i = 2, n-1
                call r_conservative_flux(u,Dfld,r,X,Y,C,D,dr,n,i,j,k,1,flux_r_plus)
                call r_conservative_flux(u,Dfld,r,X,Y,C,D,dr,n,i,j,k,-1,flux_r_minus)
                call xi_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,1,flux_xi_plus)
                call xi_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,-1,flux_xi_minus)
                call eta_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,1,flux_eta_plus)
                call eta_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,-1,flux_eta_minus)

                ! Divide the coordinate-space flux difference by the local Jacobian.
                jac_cell = cubed_sphere_jacobian(r(i),X(j),Y(k),C(j),D(k))
                diffusion(i,j,k) = ((flux_r_plus - flux_r_minus) / dr &
                    + (flux_xi_plus - flux_xi_minus) / d_xi &
                    + (flux_eta_plus - flux_eta_minus) / d_eta) / jac_cell
            end do
        end do
    end do

    deallocate(Dfld)
end subroutine fld_diffusion_operator

subroutine r_conservative_flux(u,Dfld,r,X,Y,C,D,dr,n,i,j,k,side,flux)
    ! Evaluate F^r=J*D_face*du/dr at the radial face selected by side.
    integer, intent(in) :: n, i, j, k, side
    double precision, intent(in) :: u(n,n,n), Dfld(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n), dr
    double precision, intent(out) :: flux
    integer :: il, ir
    double precision :: r_face, D_face, jac_face, ur_face

    ! side=+1 selects face i+1/2; side=-1 selects face i-1/2.
    if (side > 0) then
        il = i
        ir = i + 1
    else
        il = i - 1
        ir = i
    end if

    ! Center geometry on the face and harmonically average its coefficient.
    r_face = 0.5d0 * (r(il) + r(ir))
    D_face = harmonic_face_coef(Dfld(il,j,k),Dfld(ir,j,k))
    jac_face = cubed_sphere_jacobian(r_face,X(j),Y(k),C(j),D(k))
    ur_face = (u(ir,j,k) - u(il,j,k)) / dr
    flux = jac_face * D_face * ur_face
end subroutine r_conservative_flux

subroutine xi_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,side,flux)
    ! Evaluate F^xi=J*D_face*(g^xi,xi*u_xi+g^xi,eta*u_eta).
    ! The mixed derivative is averaged from the two nodes sharing the xi face.
    integer, intent(in) :: n, i, j, k, side
    double precision, intent(in) :: u(n,n,n), Dfld(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n), d_xi, d_eta
    double precision, intent(out) :: flux
    integer :: jl, jr
    double precision :: X_face, C_face, D_face, jac_face, g_xixi, g_xieta, g_etaeta
    double precision :: uxi_face, ueta_face

    if (side > 0) then
        jl = j
        jr = j + 1
    else
        jl = j - 1
        jr = j
    end if

    ! Recompute all metric factors at the angular face midpoint.
    X_face = 0.5d0 * (X(jl) + X(jr))
    C_face = sqrt(1.d0 + X_face**2)
    D_face = harmonic_face_coef(Dfld(i,jl,k),Dfld(i,jr,k))
    jac_face = cubed_sphere_jacobian(r(i),X_face,Y(k),C_face,D(k))
    call angular_metric_inverse(r(i),X_face,Y(k),C_face,D(k),g_xixi,g_xieta,g_etaeta)

    ! Normal derivative uses the two face nodes; the transverse derivative is
    ! centered at each node and then averaged, preserving second-order accuracy.
    uxi_face = (u(i,jr,k) - u(i,jl,k)) / d_xi
    ueta_face = (u(i,jl,k+1) - u(i,jl,k-1) + u(i,jr,k+1) - u(i,jr,k-1)) / (4.d0 * d_eta)

    flux = jac_face * D_face * (g_xixi * uxi_face + g_xieta * ueta_face)
end subroutine xi_conservative_flux

subroutine eta_conservative_flux(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,side,flux)
    ! Evaluate F^eta=J*D_face*(g^eta,xi*u_xi+g^eta,eta*u_eta).
    ! This is the eta-direction counterpart of xi_conservative_flux.
    integer, intent(in) :: n, i, j, k, side
    double precision, intent(in) :: u(n,n,n), Dfld(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n), d_xi, d_eta
    double precision, intent(out) :: flux
    integer :: kl, kr
    double precision :: Y_face, D_metric_face, D_face, jac_face, g_xixi, g_xieta, g_etaeta
    double precision :: uxi_face, ueta_face

    if (side > 0) then
        kl = k
        kr = k + 1
    else
        kl = k - 1
        kr = k
    end if

    ! Recompute all metric factors at the angular face midpoint.
    Y_face = 0.5d0 * (Y(kl) + Y(kr))
    D_metric_face = sqrt(1.d0 + Y_face**2)
    D_face = harmonic_face_coef(Dfld(i,j,kl),Dfld(i,j,kr))
    jac_face = cubed_sphere_jacobian(r(i),X(j),Y_face,C(j),D_metric_face)
    call angular_metric_inverse(r(i),X(j),Y_face,C(j),D_metric_face,g_xixi,g_xieta,g_etaeta)

    ! Average the centered transverse xi derivative from both eta-face nodes.
    uxi_face = (u(i,j+1,kl) - u(i,j-1,kl) + u(i,j+1,kr) - u(i,j-1,kr)) / (4.d0 * d_xi)
    ueta_face = (u(i,j,kr) - u(i,j,kl)) / d_eta

    flux = jac_face * D_face * (g_xieta * uxi_face + g_etaeta * ueta_face)
end subroutine eta_conservative_flux

double precision function cubed_sphere_jacobian(r_val,X_val,Y_val,C_val,D_val)
    ! Volume Jacobian J=sqrt(g)=r^2*C^2*D^2/delta^3 for one cube face.
    double precision, intent(in) :: r_val, X_val, Y_val, C_val, D_val
    double precision :: delta

    delta = sqrt(1.d0 + X_val**2 + Y_val**2)
    cubed_sphere_jacobian = r_val**2 * C_val**2 * D_val**2 / delta**3
end function cubed_sphere_jacobian

subroutine angular_metric_inverse(r_val,X_val,Y_val,C_val,D_val,g_xixi,g_xieta,g_etaeta)
    ! Return the angular block of the inverse cubed-sphere metric.
    ! The nonzero mixed term is why angular fluxes contain transverse derivatives.
    double precision, intent(in) :: r_val, X_val, Y_val, C_val, D_val
    double precision, intent(out) :: g_xixi, g_xieta, g_etaeta
    double precision :: delta2

    delta2 = 1.d0 + X_val**2 + Y_val**2
    g_xixi = delta2 / (r_val**2 * C_val**2)
    g_xieta = delta2 * X_val * Y_val / (r_val**2 * C_val**2 * D_val**2)
    g_etaeta = delta2 / (r_val**2 * D_val**2)
end subroutine angular_metric_inverse

double precision function harmonic_face_coef(a,b)
    ! Harmonic averaging is appropriate for diffusion conductivities in series.
    ! It preserves flux across jumps and returns zero if a face is blocked by D=0.
    double precision, intent(in) :: a, b

    if (a + b .gt. FLD_EPS) then
        harmonic_face_coef = 2.d0 * a * b / (a + b)
    else
        harmonic_face_coef = 0.d0
    end if
end function harmonic_face_coef

double precision function gradient_dot_product(ar,axi,aeta,br,bxi,beta, &
        r_val,X_val,Y_val,C_val,D_val)
    ! Metric-aware dot product grad(a).grad(b) in cubed-sphere coordinates.
    double precision, intent(in) :: ar, axi, aeta, br, bxi, beta
    double precision, intent(in) :: r_val, X_val, Y_val, C_val, D_val
    double precision :: g_xixi, g_xieta, g_etaeta

    call angular_metric_inverse(r_val,X_val,Y_val,C_val,D_val,g_xixi,g_xieta,g_etaeta)
    gradient_dot_product = ar * br + g_xixi * axi * bxi &
        + g_xieta * (axi * beta + aeta * bxi) + g_etaeta * aeta * beta
end function gradient_dot_product

double precision function grad_squared(ur,uxi,ueta,r_val,X_val,Y_val,C_val,D_val)
    ! Compute |grad(u)|^2=g^ab*u_a*u_b, including the xi-eta metric cross term.
    double precision, intent(in) :: ur, uxi, ueta, r_val, X_val, Y_val, C_val, D_val
    double precision :: metric, cross_metric

    metric = (1.d0 + X_val**2 + Y_val**2) / r_val**2
    cross_metric = X_val * Y_val / (C_val**2 * D_val**2)
    grad_squared = ur**2 + metric * (uxi**2 / C_val**2 + ueta**2 / D_val**2 &
        + 2.d0 * cross_metric * uxi * ueta)
end function grad_squared

double precision function fld_limiter(Rfld)
    ! Simple positive flux limiter: lambda -> 1/3 in the diffusion limit R -> 0.
    double precision, intent(in) :: Rfld

    fld_limiter = 1.d0 / (3.d0 + max(0.d0, Rfld))
end function fld_limiter

subroutine laplacian(u,r,X,Y,C,D,dr,d_xi,d_eta,n,nabla)
    ! Legacy direct finite-difference cubed-sphere Laplacian.
    ! It remains for stencil diagnostics; production solves use the flux operator.
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(out) :: nabla(2:n-1,2:n-1,2:n-1)
    integer :: i, j, k

    do k = 2, n-1
        do j = 2, n-1
            do i = 2, n-1
                nabla(i,j,k) = 2.d0/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2.d0*dr) &
                    + (u(i+1,j,k) + u(i-1,j,k) - 2.d0*u(i,j,k))/dr**2 &
                    + (1.d0 + X(j)**2 + Y(k)**2)/r(i)**2 &
                    * ((u(i,j+1,k) + u(i,j-1,k) - 2.d0*u(i,j,k))/(C(j)**2*d_xi**2) &
                    + (u(i,j,k+1) + u(i,j,k-1) - 2.d0*u(i,j,k))/(D(k)**2*d_eta**2) &
                    + (2.d0*X(j)*Y(k))/(C(j)**2*D(k)**2) &
                    * (u(i,j+1,k+1) + u(i,j-1,k-1) - u(i,j-1,k+1) - u(i,j+1,k-1))/(4.d0*d_xi*d_eta))
            end do
        end do
    end do
end subroutine laplacian

double precision function analytic_solution(r_val, X_val, Y_val, r_min, r_max, time, diff_coef)
    ! Three-dimensional Gaussian heat kernel plus a constant background.
    ! This is an exact benchmark only when diff_coef is spatially constant.
    double precision, intent(in) :: r_val, X_val, Y_val, r_min, r_max, time, diff_coef
    double precision :: denom, pi, radius_center

    pi = 4.d0*datan(1.d0)
    ! Convert the cubed-sphere coordinates on this face to Cartesian components:
    ! x=r/denom, y=r*X/denom, z=r*Y/denom.
    denom = sqrt(1.d0 + X_val**2 + Y_val**2)
    radius_center = 0.5d0 * (r_min + r_max)

    analytic_solution = 1.d0 + 100.d0 / ((4.d0*pi*diff_coef*time)**1.5d0) &
        * exp(-((r_val/denom - radius_center)**2 &
        + (r_val*X_val/denom)**2 &
        + (r_val*Y_val/denom)**2)/(4.d0*diff_coef*time))
end function analytic_solution

end module modules
