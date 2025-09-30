module modules
implicit none
contains 

subroutine Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,max_iterations,it) 

integer, intent(in):: n, max_iterations
double precision , intent(inout):: u(n,n,n),alpha
double precision , intent(in)::dr, d_xi, d_eta, diff_coef, rho(2:n-1,2:n-1,2:n-1), dt
double precision , intent(in)::r(2:n-1),xi(2:n-1),eta(2:n-1),X(2:n-1),Y(2:n-1),C(2:n-1),D(2:n-1)
double precision :: residuals(2:n-1,2:n-1,2:n-1),u_new1(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err, u_new2(2:n-1,2:n-1,2:n-1), err

double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer:: i,j,k
integer, intent(out):: it

integer :: count, count_rate, count_max
real(8) :: time_now, time_last_print

! Initialize timer
call system_clock(count, count_rate, count_max)
time_last_print = real(count) / real(count_rate)
delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = min(minval(u)*1.d-1, 1.d-1)
err = 1.d5
prev_err = 1.d70
it = 1      !iteration number


do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.
    
    
    
    ! print*, u(2:n-1,n/2,n/2) !debug
 
         ! print*, it      !debug
    ! have to calculate nabla       1:n-2   2:n-1  3:n u(i,j,k)
    
    do k = 2, n-1 !do loop to calculate nabla, nabla was checked to be correclt discretized
    do j = 2, n-1
    do i = 2, n-1
    
    ! if (i == 2) then
    ! nabla_r =  2/r(i) * (u(i+1,j,k) + 3*u(i,j,k) - 4*u(i-1,j,k) )/(3*dr)      &! r term
                     ! + ( 2*u(i-1,j,k) + u(i+1,j,k) - 3*u(i,j,k) )/ (0.75d0 * dr**2)  ! r term
    ! else if (i == n-1) then
    ! nabla_r =  2/r(i) * (-u(i-1,j,k) - 3*u(i,j,k) + 4*u(i+1,j,k) )/(3*dr)      &! r term
                     ! + (2*u(i+1,j,k) + u(i-1,j,k) - 3*u(i,j,k))/ (0.75d0 * dr**2) ! r term
    ! else
    ! nabla_r =  2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr)             &! r term
                     ! + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2  ! r term    
    ! end if
 
    nabla(i,j,k) = 2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr) &! r term
         + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2     &!r terms
         + (1 + X(j)**2 + Y(k)**2) /r(i)**2 &!delta
         *( (1/C(j)**2 * (u(i,j+1,k) + u(i,j-1,k) - 2*u(i,j,k)) /d_xi**2 )  &! xi term
         +  (1/D(k)**2 * (u(i,j,k+1) + u(i,j,k-1) - 2*u(i,j,k)) /d_eta**2 )  &! eta term
         + (2*X(j)*Y(k))/(C(j)**2 * D(k)**2)                                             &! mixed term
         * (u(i,j+1,k+1) + u(i,j-1,k-1) - u(i,j-1,k+1) - u(i,j+1,k-1)) /(4*d_xi*d_eta))  ! mixed term
    end do 
    end do
    end do
   
   
    Lu(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &
        - (diff_coef * nabla(2:n-1,2:n-1,2:n-1) * dt)  

    u_new1(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &  
        - delta_tau * ( Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1) ) !the final expression for u
    
    residuals(2:n-1,2:n-1,2:n-1) = Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1)
    
    SELECT CASE(0) ! '0' for direct error, '1' for fractional error !fractional is faster as it is considering the significant digits.
    CASE(0)
    err = maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))
    case(1)
    err = delta_tau * maxval(abs(residuals(2:n-1,2:n-1,2:n-1)/u_new1(2:n-1,2:n-1,2:n-1)))
    end SELECT
    
    
    !> condition to revert back to best solution if diverges and relax more
    if (err .gt. prev_err) then
    ! print*, it !debug
    prev_err = 1.d70
    err = 1.d5
    alpha = 0.9d0 * alpha
    delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1*diff_coef*dt)
    u(2:n-1,2:n-1,2:n-1)  = u_new2(2:n-1,2:n-1,2:n-1)
    it = it - 1
    print '( A, G10.3)',': decreasing alpha to ', alpha
    Cycle
    end if
    
   ! ! Every 100 iterations, try increasing alpha a bit if error improved
    ! if (mod(it, 100) == 0) then
            ! alpha = 1.05d0 * alpha
            ! print '(A, I5, A, G10.3, A, G10.3)', 'Iteration ', it, ': increasing alpha to ', alpha, 'error', err
    ! end if
    
    call system_clock(count)
    time_now = real(count) / real(count_rate)

    if (time_now - time_last_print >= 10.0d0) then
        print '(A, I9, A, ES12.5)', 'Iteration: ', it, ', Error: ', err
        time_last_print = time_now
    end if
    u_new2(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)
    u(2:n-1,2:n-1,2:n-1) = u_new1(2:n-1,2:n-1,2:n-1)
    
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)/u_new1(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) u_new1(2:n-1,n/2,n/2)  !debug
    ! if (it .gt. 1000) then
    ! print*, it , err !debug
    ! end if
    it = it + 1
       !print*, 'fine grid' ,it , err  !debug
    prev_err = err

end do

! it = it - 1
!print*, 'fine grid' ,it ! err   !debug
! print*, 'tolarence is', tol


end subroutine Jacobi_relaxation

subroutine BC_assign(n,r,X,Y,u,time,diff_coef)
integer,intent(in):: n
double precision,intent(in):: r(n), X(n),Y(n), time, diff_coef
double precision,intent(inout):: u(n,n,n)
double precision:: pi
integer:: i, j, k

pi = 4.D0*DATAN(1.D0)


do k = 1, n  ! Apply BC on i = 1 and i = n planes 
do j = 1, n
do i = 1, n, n-1
    u(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)+r(1))/2    )**2.d0  & 
                + ((r(i) * X(j)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  & 
                + ((r(i) * Y(k)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  &
              )/(4.d0*diff_coef*time))
end do
end do
end do

do k = 1, n     ! Apply BC on j = 1 and j = n planes
do j = 1, n, n-1
do i = 1, n
    u(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)+r(1))/2    )**2.d0  & 
                + ((r(i) * X(j)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  & 
                + ((r(i) * Y(k)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  &
              )/(4.d0*diff_coef*time))
end do
end do
end do

do k = 1, n, n-1    ! Apply BC on k = 1 and k = n planes
do j = 1, n
do i = 1, n
    u(i,j,k) = 100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)+r(1))/2   )**2.d0  & 
                + ((r(i) * X(j)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  & 
                + ((r(i) * Y(k)) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0)   )**2.d0  &
              )/(4.d0*diff_coef*time))
end do
end do
end do


end subroutine BC_assign


subroutine Test_nabla_accuracy(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,n)

integer, intent(in):: n
double precision , intent(in)::dr, d_xi, d_eta
double precision , intent(in)::r(n),xi(n),eta(n),X(n),Y(n),C(n),D(n)
double precision :: u(n,n,n), true_nabla(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer:: i,j,k
double precision ::squarert(2:n-1,2:n-1,2:n-1),nabla_moreefficient(2:n-1,2:n-1,2:n-1)

!>cartesian to cubed sphere
!x_cart = r(i) / sqrt(1 + X(j)**2 + Y(k)**2)
!y_cart = (r(i) * X(j)) / sqrt(1 + X(j)**2 + Y(k)**2)
!z_cart = (r(i) * Y(k)) / sqrt(1 + X(j)**2 + Y(k)**2)
! lets say we want to text the funcion e^x so the laplacian is e^x, so now to to set u = e^x and calculate nabla and check if it is equal to e^x


!> testing function e^x
! u(:,:,:) = 10 

! do k = 1, n !do loop to set u in the cartesian testing function
! ! print*, k
! do j = 1, n
! do i = 1, n
! u(i,j,k) = ((r(i) * X(j)) / sqrt(1 + X(j)**2 + Y(k)**2))**2 !exp(r(i) / sqrt(1 + X(j)**2 + Y(k)**2))
! end do 
! end do
! end do

do k = 2, n-1 !do loop to calculate nabla
! print*, k
do j = 2, n-1
do i = 2, n-1 
true_nabla(i,j,k) = 2 !analytic derivative

nabla(i,j,k) = 2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr)      &! r term
             + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2  &! r term
             + (1 + X(j)**2 + Y(k)**2) /r(i)**2 & !delta
             *( (1/C(j)**2 * (u(i,j+1,k) + u(i,j-1,k) - 2*u(i,j,k)) /d_xi**2 )  &! xi term
             +  (1/D(k)**2 * (u(i,j,k+1) + u(i,j,k-1) - 2*u(i,j,k)) /d_eta**2 )  &! eta term
             + (2*X(j)*Y(k))/(C(j)**2 * D(k)**2)                                             &! mixed term
             * (u(i,j+1,k+1) + u(i,j-1,k-1) - u(i,j-1,k+1) - u(i,j+1,k-1)) /(4*d_xi*d_eta))  ! mixed term
             
   nabla_moreefficient(i,j,k) = 2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr)      &! r term
             + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2               &! r term
             + (1 + X(j)**2 + Y(k)**2) /r(i)**2 &                             !delta
             *( (1/C(j)**2 * (u(i,j+1,k) + u(i,j-1,k) - 2*u(i,j,k)) /d_xi**2 )  &! xi term
             +  (1/D(k)**2 * (u(i,j,k+1) + u(i,j,k-1) - 2*u(i,j,k)) /d_eta**2 )  &! eta term
             + (2*X(j)*Y(k))/(C(j)**2 * D(k)**2)                                      &! mixed term
             * (u(i,j+1,k+1) + u(i,j-1,k-1)  +  2*u(i,j,k) -  u(i,j+1,k) - u(i,j,k+1) &! mixed term
             - u(i,j-1,k) - u(i,j,k-1)) /(2*d_xi*d_eta))                               ! mixed term
end do 
end do
end do



! do i = 2, n-1 
! do j = 2, n-1
! do k = 2, n-1
! print*,  true_nabla(i, j, k), nabla(i, j, k)
! end do 
! end do
! end do

! write(3,*) 1.d0 / n,  maxval(abs(nabla - true_nabla)), maxval(abs(nabla_moreefficient - true_nabla))
select CASE(0) ! 1 to print stats
case(1)
print*, 'linear domain length =', n - 2 
print*, 'spacing h = ', 1.d0 / n
print*, maxval(abs(nabla - true_nabla)) , 'laplacian - error'
print*, maxval(abs(nabla_moreefficient - true_nabla)) , 'more efficient laplacian - error '
end SELECT


!>debug for the square root thing
! do j = 2, n-1
! do k = 2, n-1
! ! squarert(i,j,k) = 1 / sqrt(1 + X(j)**2 + Y(k)**2)
! print*, j,k, '--',  exp(r(4) / sqrt(1 + X(j)**2 + Y(k)**2))
! end do 
! end do


! print*, 'along r'    !debug
! ! print*, true_nabla(2:n-1,(n+1)/2,(n+1)/2) !debug
! print*, nabla(2:n-1,(n+1)/2,(n+1)/2) !debug
! print*, 'along xi'    !debug
! ! print*, true_nabla((n+1)/2,2:n-1,(n+1)/2) !debug
! print*, nabla((n+1)/2,2:n-1,(n+1)/2) !debug
! print*, 'along eta'    !debug
! ! print*, true_nabla((n+1)/2,(n+1)/2,2:n-1) !debug
! print*, nabla((n+1)/2,(n+1)/2,2:n-1) !debug
    
    
end subroutine Test_nabla_accuracy

subroutine c1_restriction(n,nc,u,uc,rho,rho_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c,time,diff_coef) 

integer, intent(in):: n, nc
double precision, intent(in) :: u(n,n,n), rho(2:n -1,2:n -1,2:n -1), time, diff_coef
double precision, intent(in) ::r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
double precision, intent(inout):: uc((n+1)/2,(n+1)/2,(n+1)/2), rho_c(2:(n-1)/2,2:(n-1)/2,2:(n-1)/2)
double precision, intent(inout):: rc((n+1)/2), xi_c((n+1)/2), eta_c((n+1)/2)
double precision, intent(inout):: X_c((n+1)/2), Y_c((n+1)/2), C_c((n+1)/2), D_c((n+1)/2)
integer:: i

!> restricting the axis coordinates
do i = 1,nc
rc(i) =  r(2*i -1)
xi_c(i) =  xi(2*i -1)
eta_c(i) =  eta(2*i -1)
X_c(i) =  X(2*i -1)
Y_c(i) =  Y(2*i -1)
C_c(i) =  C(2*i -1)
D_c(i) =  D(2*i -1)
end do


!> restricting U
uc(1:nc,1:nc,1:nc) = u(1:n:2,1:n:2,1:n:2)


!> restricting rho
rho_c(2:nc-1,2:nc-1,2:nc-1) = rho(3:n-2:2,3:n-2:2,3:n-2:2)

   

end subroutine c1_restriction


subroutine c1_prolongation(n,nc,u,uc)

integer, intent(in):: n, nc
double precision, intent(in) :: uc(nc,nc,nc)
double precision, intent(inout):: u(n,n,n)
! print*, u(3,3,3), uc(2,2,2)  !debug

u(3:n-2:2,3:n-2:2,3:n-2:2) = uc(2:nc-1,2:nc-1,2:nc-1) !direct structure
u(3:n-2:2,3:n-2:2,2:n-1:2) = (u(3:n-2:2,3:n-2:2,1:n-2:2) + u(3:n-2:2,3:n-2:2,3:n:2))/2.d0 !points A
u(3:n-2:2,2:n-1:2,3:n-2:2) = (u(3:n-2:2,1:n-2:2,3:n-2:2) + u(3:n-2:2,3:n:2,3:n-2:2))/2.d0 !points B 
u(3:n-2:2,2:n-1:2,2:n-1:2) = (u(3:n-2:2,2:n-1:2,1:n-2:2) + u(3:n-2:2,2:n-1:2,3:n:2))/2.d0 !points C 
u(2:n-1:2,2:n-1,2:n-1)       = (u(1:n-2:2,2:n-1,2:n-1) + u(3:n:2,2:n-1,2:n-1))/2.d0 !points D

    
end subroutine c1_prolongation


end module modules