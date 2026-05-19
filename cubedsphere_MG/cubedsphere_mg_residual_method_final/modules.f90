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

integer :: count, count_rate, count_max, seconds
character(len=50) :: filename   ! must be declared before 'open'
real(8) :: time_now, time_last_print

! Initialize timer
call system_clock(count, count_rate, count_max)
time_last_print = real(count) / real(count_rate)
seconds = 0

delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1.d0*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol =  1.d-2!0 * abs(minval(u))
err = 1.d5
prev_err = 1.d70
it = 0      !iteration number


main_iter : do while ( err .gt. tol .and. it .lt. max_iterations) !it .le. max_iterations !err .gt. tol .and.
    
    
    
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
        
    ! if(n == 2**(7) + 1 ) then
    ! Lu(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &
        ! - (diff_coef * nabla(2:n-1,2:n-1,2:n-1) * dt)
            ! else
    ! Lu(2:n-1,2:n-1,2:n-1) = - diff_coef * nabla(2:n-1,2:n-1,2:n-1)
    ! end if

    u_new1(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &  
        - delta_tau * ( Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1) ) !the final expression for u
    
    residuals(2:n-1,2:n-1,2:n-1) = abs(Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1))
    
    SELECT CASE(0) ! '0' for direct error, '1' for fractional error !fractional is faster as it is considering the significant digits.
    CASE(0)
    err = maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))
    case(1)
    err = delta_tau * maxval(abs(residuals(2:n-1,2:n-1,2:n-1)/u_new1(2:n-1,2:n-1,2:n-1)))
    case(3)
    err = maxval(abs(u_new1-u))
    end SELECT
    ! print*, maxval(abs(u_new1-u)), tol
    
    !> condition to revert back to best solution if diverges and relax more
    if (err .gt. prev_err) then
    ! print*, it !debug
    prev_err = 1.d70
    err = 1.d5
    alpha = 0.9d0 * alpha
    delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1*diff_coef*dt)
    u(2:n-1,2:n-1,2:n-1)  = u_new2(2:n-1,2:n-1,2:n-1)
    it = it - 1
    ! print '( A, F4.2)',': decreasing alpha to ', alpha
    Cycle main_iter
    end if
    
    ! print*, 'hallo'      !debug
    
    ! if (n == 2**(6) + 1 ) then
    ! ! Every 2000 iterations, write residuals to file named by iteration number
    ! if (it == 1 .or. mod(it, 300) == 0) then
       
        ! ! Create filename like "residuals_2000.dat"
        ! write(filename, '(A,I0,A)') 'residuals_', it/300, '.dat'

        ! ! Open the file (overwrite if it already exists)
        ! open(unit=99, file=filename, status='replace', action='write')

        ! ! Choose the middle k-plane
        ! k = (n + 1) / 2

        ! ! Write residuals slice for all j and i
        ! do j = 2, n - 1
            ! write(99,*) (residuals(i,j,k), i=2,n-1)
        ! end do

        ! close(99)
        ! print *, 'writing residuals'
    ! end if
    ! end if
    
   ! ! Every 100 iterations, try increasing alpha a bit if error improved
    ! if (mod(it, 100) == 0) then
            ! alpha = 1.05d0 * alpha
            ! print '(A, I5, A, G10.3, A, G10.3)', 'Iteration ', it, ': increasing alpha to ', alpha, 'error', err
    ! end if
    
    call system_clock(count)
    time_now = real(count) / real(count_rate)

    if (time_now - time_last_print >= 1.d1) then
        seconds = seconds + 10
        print '(A, I9, A, F11.8, A, I3, A, G11.2,A, F5.3)', 'Itr: ', it, ', Compl %: ' &
                , min(100.0d0, max(0.0d0, 100.0d0 * tol / err)), &
                        '  time elapsed:  ', seconds, ' err = ', err, ' rate = ', err/prev_err
        ! print*, 'err = ', err, 'time', time_now
        time_last_print = time_now
    end if
    u_new2(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)
    u(2:n-1,2:n-1,2:n-1) = u_new1(2:n-1,2:n-1,2:n-1)
    
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)/u_new1(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) u_new1(2:n-1,n/2,n/2)  !debug
    ! if (it .gt. 1000) then

    ! end if
    it = it + 1
       ! print*, 'loop' ,it , err  !debug
    prev_err = err
     

end do main_iter

! it = it - 1
! print*, 'iteration, error' ,it, err   !debug
! print*, 'tolarence is', tol, 'err reached is', err

        ! print*, 'error' , err, ' n = ',n, ' alpha =', alpha !debug 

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
    u(i,j,k) =1.d0 +  100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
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
    u(i,j,k) =1.d0 +  100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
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
    u(i,j,k) =1.d0 +  100.d0 * (1.d0/((4.d0 * pi * diff_coef * time)**(1.5d0))) & 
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

subroutine c1_restriction(n,nc,residuals,residuals_c,r,rc,eta,eta_c,xi,xi_c,X,X_c,Y,Y_c,C,C_c,D,D_c) 

integer, intent(in):: n, nc
double precision, intent(in) :: residuals(2:n-1,2:n-1,2:n-1)
double precision, intent(in) ::r(n), xi(n), eta(n), X(n), Y(n), C(n), D(n)
double precision, intent(inout):: residuals_c(2:nc-1,2:nc-1,2:nc-1)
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
residuals_c(2:nc-1, 2:nc-1, 2:nc-1) = residuals(3:n-2:2, 3:n-2:2, 3:n-2:2)

   

end subroutine c1_restriction





subroutine c1_prolongation(n,nc,corr,corr_c)

integer, intent(in):: n, nc
double precision, intent(in) :: corr_c(nc,nc,nc)
double precision, intent(inout):: corr(n,n,n)
integer :: i,j,k

corr = 0.d0

corr(3:n-2:2,3:n-2:2,3:n-2:2) = corr_c(2:nc-1,2:nc-1,2:nc-1) !direct structure
corr(3:n-2:2,3:n-2:2,2:n-1:2) = (corr(3:n-2:2,3:n-2:2,1:n-2:2) + corr(3:n-2:2,3:n-2:2,3:n:2))/2.d0 !points A
corr(3:n-2:2,2:n-1:2,3:n-2:2) = (corr(3:n-2:2,1:n-2:2,3:n-2:2) + corr(3:n-2:2,3:n:2,3:n-2:2))/2.d0 !points B 
corr(3:n-2:2,2:n-1:2,2:n-1:2) = (corr(3:n-2:2,2:n-1:2,1:n-2:2) + corr(3:n-2:2,2:n-1:2,3:n:2))/2.d0 !points C 
corr(2:n-1:2,2:n-1,2:n-1)       = (corr(1:n-2:2,2:n-1,2:n-1) + corr(3:n:2,2:n-1,2:n-1))/2.d0 !points D

! corr(2,:,:)   = corr(3,:,:)
! corr(n-1,:,:)   = corr(n-2,:,:)
! corr(:,2,:)   = corr(:,3,:)
! corr(:,n-1,:)   = corr(:,n-2,:)
! corr(:,:,2)   = corr(:,:,3)
! corr(:,:,n-1)   = corr(:,:,n-2)



         ! if (n == 2**5 + 1) then 
         ! print*,  'zz'       
         ! write(2,*) r                !debug
         ! write(2,*) corr(:,(n+1)/2,(n+1)/2)     !debug 
         ! write(2,*) rc                !debug
         ! write(2,*) corrc(:,(nc+1)/2 ,(nc+1)/2 )     !debug    
         ! end if



! print*, corrc(:,nc/2,nc/2)   !debug
! print*, corr(:,n/2,n/2)    !debug
! print*, u(:,n/2,n/2)   !debug

! stop
    
end subroutine c1_prolongation

subroutine error(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err) 
integer, intent(in):: n
double precision , intent(inout):: u(n,n,n)
double precision , intent(in)::dr, d_xi, d_eta, diff_coef, rho(2:n-1,2:n-1,2:n-1), dt
double precision , intent(in)::r(2:n-1),xi(2:n-1),eta(2:n-1),X(2:n-1),Y(2:n-1),C(2:n-1),D(2:n-1)
double precision :: residuals(2:n-1,2:n-1,2:n-1)


double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer:: i,j,k
double precision, intent(inout):: err

    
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
    
    residuals(2:n-1,2:n-1,2:n-1) =   rho(2:n-1,2:n-1,2:n-1) - Lu(2:n-1,2:n-1,2:n-1)
    

    err = maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))

    
end subroutine error

subroutine compute_residual(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,n,dt,err,residuals) 
integer, intent(in):: n
double precision , intent(in):: u(n,n,n)
double precision , intent(in)::dr, d_xi, d_eta, diff_coef, rho(2:n-1,2:n-1,2:n-1), dt
double precision , intent(in)::r(2:n-1),xi(2:n-1),eta(2:n-1),X(2:n-1),Y(2:n-1),C(2:n-1),D(2:n-1)
double precision , intent(out):: residuals(2:n-1,2:n-1,2:n-1)


double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer:: i,j,k
double precision, intent(inout):: err

    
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
    
    residuals(2:n-1,2:n-1,2:n-1) =   rho(2:n-1,2:n-1,2:n-1) - Lu(2:n-1,2:n-1,2:n-1)
    

    err = maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))

    
end subroutine compute_residual


end module modules