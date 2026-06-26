module modules
implicit none

double precision, parameter :: FLD_U_FLOOR = 1.d-30
double precision, parameter :: FLD_EPS = 1.d-30

contains

subroutine Jacobi_relaxation(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it)
    integer, intent(in) :: n, max_iterations
    double precision, intent(inout) :: u(n,n,n), alpha
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: dr, d_xi, d_eta, rho(2:n-1,2:n-1,2:n-1), dt
    double precision, intent(in) :: diff_coef(n,n,n)
    integer, intent(out) :: it

    double precision :: Lu(2:n-1,2:n-1,2:n-1)
    double precision :: residuals(2:n-1,2:n-1,2:n-1)
    double precision :: u_new(2:n-1,2:n-1,2:n-1)
    double precision :: u_previous(2:n-1,2:n-1,2:n-1)
    double precision :: tol, delta_tau, prev_err, err
    integer :: count, count_rate, count_max
    real(8) :: time_now, time_last_print, time_start

    call system_clock(count, count_rate, count_max)
    time_last_print = real(count) / real(count_rate)
    time_start = time_last_print

    delta_tau = alpha * min(dr**2, d_xi**2, d_eta**2) / max(maxval(diff_coef) * dt, FLD_EPS)
    tol = 1.d-2
    err = 1.d5
    prev_err = 1.d70
    it = 1
    u_previous = u(2:n-1,2:n-1,2:n-1)

    do while (err .gt. tol .and. it .lt. max_iterations)
        call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)

        residuals = abs(Lu - rho)
        u_new = max(FLD_U_FLOOR, u(2:n-1,2:n-1,2:n-1) - delta_tau * (Lu - rho))
        err = maxval(residuals)

        if (err .gt. prev_err) then
            prev_err = 1.d70
            err = 1.d5
            alpha = 0.9d0 * alpha
            delta_tau = alpha * min(dr**2, d_xi**2, d_eta**2) / max(maxval(diff_coef) * dt, FLD_EPS)
            u(2:n-1,2:n-1,2:n-1) = u_previous
            it = it - 1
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
        it = it + 1
    end do
end subroutine Jacobi_relaxation

subroutine BC_assign(n,r,X,Y,u,time,diff_coef)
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

    uc = u(1:n:2,1:n:2,1:n:2)
    rho_c = rho(3:n-2:2,3:n-2:2,3:n-2:2)
end subroutine c1_restriction

subroutine c1_prolongation(n,nc,u,uc,uc_old,lvl)
    integer, intent(in) :: n, nc, lvl
    double precision, intent(in) :: uc(nc,nc,nc), uc_old(nc,nc,nc)
    double precision, intent(inout) :: u(n,n,n)
    double precision :: corrc(nc,nc,nc), corr(n,n,n)

    corrc = 0.d0
    corr = 0.d0
    corrc(2:nc-1,2:nc-1,2:nc-1) = uc(2:nc-1,2:nc-1,2:nc-1) - uc_old(2:nc-1,2:nc-1,2:nc-1)

    corr(3:n-2:2,3:n-2:2,3:n-2:2) = corrc(2:nc-1,2:nc-1,2:nc-1)
    corr(3:n-2:2,3:n-2:2,2:n-1:2) = (corr(3:n-2:2,3:n-2:2,1:n-2:2) + corr(3:n-2:2,3:n-2:2,3:n:2))/2.d0
    corr(3:n-2:2,2:n-1:2,3:n-2:2) = (corr(3:n-2:2,1:n-2:2,3:n-2:2) + corr(3:n-2:2,3:n:2,3:n-2:2))/2.d0
    corr(3:n-2:2,2:n-1:2,2:n-1:2) = (corr(3:n-2:2,2:n-1:2,1:n-2:2) + corr(3:n-2:2,2:n-1:2,3:n:2))/2.d0
    corr(2:n-1:2,2:n-1,2:n-1) = (corr(1:n-2:2,2:n-1,2:n-1) + corr(3:n:2,2:n-1,2:n-1))/2.d0

    corr(2,:,:) = corr(3,:,:)
    corr(n-1,:,:) = corr(n-2,:,:)
    corr(:,2,:) = corr(:,3,:)
    corr(:,n-1,:) = corr(:,n-2,:)
    corr(:,:,2) = corr(:,:,3)
    corr(:,:,n-1) = corr(:,:,n-2)

    u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) + lvl * 1.d-2 * corr(2:n-1,2:n-1,2:n-1)
end subroutine c1_prolongation

subroutine error(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err)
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
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta, dt
    double precision, intent(out) :: Lu(2:n-1,2:n-1,2:n-1)

    call nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Lu)
end subroutine linop

subroutine nonlinear_op(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,dt,Nu)
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta, dt
    double precision, intent(out) :: Nu(2:n-1,2:n-1,2:n-1)
    double precision :: diffusion(2:n-1,2:n-1,2:n-1)

    call fld_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    Nu = u(2:n-1,2:n-1,2:n-1) - dt * diffusion
end subroutine nonlinear_op

subroutine fld_diffusion_operator(u,r,X,Y,C,D,dr,d_xi,d_eta,diff_coef,n,diffusion)
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n)
    double precision, intent(in) :: diff_coef(n,n,n)
    double precision, intent(in) :: dr, d_xi, d_eta
    double precision, intent(out) :: diffusion(2:n-1,2:n-1,2:n-1)

    double precision, allocatable :: Dfld(:,:,:)
    double precision :: ur, uxi, ueta, grad2, grad_mag, Rfld
    double precision :: a_metric, cross_metric, lambda
    double precision :: flux_r_plus, flux_r_minus, r_plus, r_minus
    double precision :: flux_xi_plus, flux_xi_minus
    double precision :: flux_eta_plus, flux_eta_minus
    integer :: i, j, k

    allocate(Dfld(n,n,n))
    Dfld = diff_coef / 3.d0

    do k = 2, n-1
        do j = 2, n-1
            do i = 2, n-1
                ur = (u(i+1,j,k) - u(i-1,j,k)) / (2.d0 * dr)
                uxi = (u(i,j+1,k) - u(i,j-1,k)) / (2.d0 * d_xi)
                ueta = (u(i,j,k+1) - u(i,j,k-1)) / (2.d0 * d_eta)

                a_metric = (1.d0 + X(j)**2 + Y(k)**2) / r(i)**2
                cross_metric = X(j) * Y(k) / (C(j)**2 * D(k)**2)
                grad2 = ur**2 + a_metric * (uxi**2 / C(j)**2 + ueta**2 / D(k)**2 &
                    + 2.d0 * cross_metric * uxi * ueta)
                grad_mag = sqrt(max(0.d0, grad2))
                Rfld = diff_coef(i,j,k) * grad_mag / max(u(i,j,k), FLD_U_FLOOR)
                lambda = fld_limiter(Rfld)
                Dfld(i,j,k) = diff_coef(i,j,k) * lambda
            end do
        end do
    end do

    Dfld(1,:,:) = Dfld(2,:,:)
    Dfld(n,:,:) = Dfld(n-1,:,:)
    Dfld(:,1,:) = Dfld(:,2,:)
    Dfld(:,n,:) = Dfld(:,n-1,:)
    Dfld(:,:,1) = Dfld(:,:,2)
    Dfld(:,:,n) = Dfld(:,:,n-1)

    do k = 2, n-1
        do j = 2, n-1
            do i = 2, n-1
                r_plus = 0.5d0 * (r(i) + r(i+1))
                r_minus = 0.5d0 * (r(i) + r(i-1))
                flux_r_plus = 0.5d0 * (Dfld(i,j,k) + Dfld(i+1,j,k)) &
                    * (u(i+1,j,k) - u(i,j,k)) / dr
                flux_r_minus = 0.5d0 * (Dfld(i,j,k) + Dfld(i-1,j,k)) &
                    * (u(i,j,k) - u(i-1,j,k)) / dr

                call xi_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,1,flux_xi_plus)
                call xi_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,-1,flux_xi_minus)
                call eta_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,1,flux_eta_plus)
                call eta_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,-1,flux_eta_minus)

                diffusion(i,j,k) = (r_plus**2 * flux_r_plus - r_minus**2 * flux_r_minus) &
                    / (r(i)**2 * dr) &
                    + (flux_xi_plus - flux_xi_minus) / d_xi &
                    + (flux_eta_plus - flux_eta_minus) / d_eta
            end do
        end do
    end do
    deallocate(Dfld)
end subroutine fld_diffusion_operator

subroutine xi_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,side,flux)
    integer, intent(in) :: n, i, j, k, side
    double precision, intent(in) :: u(n,n,n), Dfld(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n), d_xi, d_eta
    double precision, intent(out) :: flux
    integer :: jl, jr
    double precision :: D_face, X_face, C_face, metric, cross_metric
    double precision :: uxi_face, ueta_face

    if (side > 0) then
        jl = j
        jr = j + 1
    else
        jl = j - 1
        jr = j
    end if

    D_face = 0.5d0 * (Dfld(i,jl,k) + Dfld(i,jr,k))
    X_face = 0.5d0 * (X(jl) + X(jr))
    C_face = sqrt(1.d0 + X_face**2)
    metric = (1.d0 + X_face**2 + Y(k)**2) / r(i)**2
    cross_metric = X_face * Y(k) / (C_face**2 * D(k)**2)

    uxi_face = (u(i,jr,k) - u(i,jl,k)) / d_xi
    ueta_face = (u(i,jl,k+1) - u(i,jl,k-1) + u(i,jr,k+1) - u(i,jr,k-1)) / (4.d0 * d_eta)

    flux = D_face * metric * (uxi_face / C_face**2 + cross_metric * ueta_face)
end subroutine xi_flux_at_face

subroutine eta_flux_at_face(u,Dfld,r,X,Y,C,D,d_xi,d_eta,n,i,j,k,side,flux)
    integer, intent(in) :: n, i, j, k, side
    double precision, intent(in) :: u(n,n,n), Dfld(n,n,n)
    double precision, intent(in) :: r(n), X(n), Y(n), C(n), D(n), d_xi, d_eta
    double precision, intent(out) :: flux
    integer :: kl, kr
    double precision :: D_face, Y_face, D_metric_face, metric, cross_metric
    double precision :: uxi_face, ueta_face

    if (side > 0) then
        kl = k
        kr = k + 1
    else
        kl = k - 1
        kr = k
    end if

    D_face = 0.5d0 * (Dfld(i,j,kl) + Dfld(i,j,kr))
    Y_face = 0.5d0 * (Y(kl) + Y(kr))
    D_metric_face = sqrt(1.d0 + Y_face**2)
    metric = (1.d0 + X(j)**2 + Y_face**2) / r(i)**2
    cross_metric = X(j) * Y_face / (C(j)**2 * D_metric_face**2)

    uxi_face = (u(i,j+1,kl) - u(i,j-1,kl) + u(i,j+1,kr) - u(i,j-1,kr)) / (4.d0 * d_xi)
    ueta_face = (u(i,j,kr) - u(i,j,kl)) / d_eta

    flux = D_face * metric * (cross_metric * uxi_face + ueta_face / D_metric_face**2)
end subroutine eta_flux_at_face

double precision function fld_limiter(Rfld)
    double precision, intent(in) :: Rfld

    fld_limiter = 1.d0 / (3.d0 + max(0.d0, Rfld))
end function fld_limiter

subroutine laplacian(u,r,X,Y,C,D,dr,d_xi,d_eta,n,nabla)
    integer, intent(in) :: n
    double precision, intent(in) :: u(n,n,n)
    double precision, intent(in) :: r(2:n-1), X(2:n-1), Y(2:n-1), C(2:n-1), D(2:n-1)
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
    double precision, intent(in) :: r_val, X_val, Y_val, r_min, r_max, time, diff_coef
    double precision :: denom, pi, radius_center

    pi = 4.d0*datan(1.d0)
    denom = sqrt(1.d0 + X_val**2 + Y_val**2)
    radius_center = 0.5d0 * (r_min + r_max)

    analytic_solution = 1.d0 + 100.d0 / ((4.d0*pi*diff_coef*time)**1.5d0) &
        * exp(-((r_val/denom - radius_center)**2 &
        + (r_val*X_val/denom)**2 &
        + (r_val*Y_val/denom)**2)/(4.d0*diff_coef*time))
end function analytic_solution

end module modules
