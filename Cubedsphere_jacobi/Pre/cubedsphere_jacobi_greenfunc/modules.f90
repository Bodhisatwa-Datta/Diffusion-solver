module modules
implicit none
contains 

subroutine Jacobi_relaxation(u,r,xi,eta,X,Y,C,D,dr,d_xi,d_eta,diff_coef,rho,alpha,n,dt,it) 

integer, intent(in):: n
double precision , intent(inout):: u(n,n,n),alpha
double precision , intent(in)::dr, d_xi, d_eta, diff_coef, rho(2:n-1,2:n-1,2:n-1), dt
double precision , intent(in)::r(2:n-1),xi(2:n-1),eta(2:n-1),X(2:n-1),Y(2:n-1),C(2:n-1),D(2:n-1)
double precision :: residuals(2:n-1,2:n-1,2:n-1),u_new1(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err, u_new2(2:n-1,2:n-1,2:n-1), max_iterations, err

double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer, intent(out) :: it 
integer:: i,j,k

delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-9
err = 1.d5
prev_err = 1.d70
it = 1      !iteration number


max_iterations = 1000
do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.
    
    ! print*, u(2:n-1,n/2,n/2) !debug
 
         ! print*, it      !debug
    ! have to calculate nabla       1:n-2   2:n-1  3:n u(i,j,k)
    
    do k = 2, n-1 !do loop to calculate nabla, nabla was checked to be correclt discretized
    do j = 2, n-1
    do i = 2, n-1
    SELECT CASE(0) ! 1 for more efficient laplacian
    case default
    nabla(i,j,k) = 2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr)      &! r term
         + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2  &! r term
         + (1 + X(j)**2 + Y(k)**2) /r(i)**2 & !delta
         *( (1/C(j)**2 * (u(i,j+1,k) + u(i,j-1,k) - 2*u(i,j,k)) /d_xi**2 )  &! xi term
         +  (1/D(k)**2 * (u(i,j,k+1) + u(i,j,k-1) - 2*u(i,j,k)) /d_eta**2 )  &! eta term
         + (2*X(j)*Y(k))/(C(j)**2 * D(k)**2)                                             &! mixed term
         * (u(i,j+1,k+1) + u(i,j-1,k-1) - u(i,j-1,k+1) - u(i,j+1,k-1)) /(4*d_xi*d_eta))  ! mixed term
    CASE(1) ! more efficient laplacian for the mixed term
    nabla(i,j,k) = 2/r(i) * (u(i+1,j,k) - u(i-1,j,k))/(2*dr)      &! r term
             + (u(i+1,j,k) + u(i-1,j,k) - 2*u(i,j,k))/ dr**2               &! r term
             + (1 + X(j)**2 + Y(k)**2) /r(i)**2 &                             !delta
             *( (1/C(j)**2 * (u(i,j+1,k) + u(i,j-1,k) - 2*u(i,j,k)) /d_xi**2 )  &! xi term
             +  (1/D(k)**2 * (u(i,j,k+1) + u(i,j,k-1) - 2*u(i,j,k)) /d_eta**2 )  &! eta term
             + (2*X(j)*Y(k))/(C(j)**2 * D(k)**2)                                      &! mixed term
             * (u(i,j+1,k+1) + u(i,j-1,k-1)  +  2*u(i,j,k) -  u(i,j+1,k) - u(i,j,k+1) &! mixed term
             - u(i,j-1,k) - u(i,j,k-1)) /(2*d_xi*d_eta))                               ! mixed term     
    end SELECT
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
    err = delta_tau * maxval(abs(residuals(2:n-1,2:n-1,2:n-1)))
    case(1)
    err = delta_tau * maxval(abs(residuals(2:n-1,2:n-1,2:n-1)/u_new1(2:n-1,2:n-1,2:n-1)))
    end SELECT
    
    
    !> condition to revert back to best solution if diverges and relax more
    if (err .gt. prev_err) then
    ! print*, it !debug
    prev_err = 1.d70
    err = 1.d5
    alpha = 0.5 * alpha
    delta_tau =  alpha * min(dr**2,d_xi**2,d_eta**2)/(1*diff_coef*dt)
    u(2:n-1,2:n-1,2:n-1)  = u_new2(2:n-1,2:n-1,2:n-1)
    it = it - 1
    print '(A, G10.3)', 'Jacobi relaxation is diverging, decreasing alpha to', alpha    
    Cycle
    end if
    
    u_new2(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1)
    u(2:n-1,2:n-1,2:n-1) = u_new1(2:n-1,2:n-1,2:n-1)
    
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)/u_new1(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) delta_tau * (abs(residuals(2:n-1,n/2,n/2)))  !debug
    ! write(2,*) u_new1(2:n-1,n/2,n/2)  !debug
    
    ! print*, it , err !debug
    it = it + 1
       !print*, 'fine grid' ,it , err  !debug
    prev_err = err

end do

! it = it - 1
!print*, 'fine grid' ,it ! err   !debug



END subroutine Jacobi_relaxation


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
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)-r(1))/2    )**2.d0  & 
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
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)-r(1))/2    )**2.d0  & 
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
        * exp(-(  (r(i) / sqrt(1.d0 + X(j)**2.d0 + Y(k)**2.d0) - (r(n)-r(1))/2   )**2.d0  & 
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





subroutine c1_restriction(n,nc,u,rho,uc,rho_c1,BC)

integer, intent(in):: n, nc

double precision, intent(in) :: u(n,n,n), rho(2:n -1,2:n -1,2:n -1)
double precision, intent(in) :: BC
double precision, intent(inout):: uc(nc,nc,nc)
double precision, intent(inout):: rho_c1(2:nc-1,2:nc-1,2:nc-1)

!print*, u(:,3,3)                !debug 
!print*, rho(:,:,:)                !debug 
!print*,  u(1, :, :)             !debug 

uc = BC     !alllocating all the elements to zero
!print*, uc(:, :, :)                !debug 

!> setting the boundaries in uc, have to modify if we have dynamic boundary
!uc(1, :, :) = u(1, :, :)                ! First x-boundary (x=1)
!uc(nc, :, :) = u(n, :, :)    ! Last x-boundary (x=n)
!uc(:, 1, :) = u(:, 1, :)                ! First y-boundary (y=1)
!uc(:, nc, :) = u(:, n, :)    ! Last y-boundary (y=n)
!uc(:, :, 1) = u(:, :, 1)                ! First z-boundary (z=1)
!uc(:, :, nc) = u(:, :, n)   ! Last z-boundary (z=n)


!print*, uc(:, :, :)              !debug 
!print*, uc(2,:,2)                !debug 
!print*, uc(2,2,:)                !debug 

!> restricting u
    ! restiction for 1d is  uc(2:nc-1) =  0.5 * (u(2:n-1:2) + u(3:n-1:2))
   
uc(2:nc-1, 2:nc-1, 2:nc-1) = 0.125d0 * ( &   
    u(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    u(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    u(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    u(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    u(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    u(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    u(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    u(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)
    
!> restricting rho
rho_c1(2:nc-1, 2:nc-1, 2:nc-1) = 0.125d0 * ( &   
    rho(2:n-2:2, 2:n-2:2, 2:n-2:2) + &     ! 1st corner (x,y,z)
    rho(2:n-2:2, 2:n-2:2, 3:n-1:2) + &       ! 2nd corner (x,y,z+1)
    rho(2:n-2:2, 3:n-1:2, 2:n-2:2) + &       ! 3rd corner (x+1,y,z)
    rho(2:n-2:2, 3:n-1:2, 3:n-1:2) + &         ! 4th corner (x+1,y,z+1)
    rho(3:n-1:2, 2:n-2:2, 2:n-2:2) + &       ! 5th corner (x,y+1,z)
    rho(3:n-1:2, 2:n-2:2, 3:n-1:2) + &         ! 6th corner (x,y+1,z+1)
    rho(3:n-1:2, 3:n-1:2, 2:n-2:2) + &         ! 7th corner (x+1,y+1,z)
    rho(3:n-1:2, 3:n-1:2, 3:n-1:2) )            ! 8th corner (x+1,y+1,z+1)


!print*, uc(:,2,2)                !debug 
!print*, rho_c1(:,2,2)                !debug 



!print*, uc(:,2,2)                !debug 
!print*, uc(2,:,2)                !debug 
!print*, uc(2,2,:)                !debug 

! print*, u(:, n/2, n/2)                !debug 
! print*, uc(:, nc/2, nc/2)                !debug 

end subroutine c1_restriction


subroutine c1_prolongation(n,nc,u,uc,bc)

integer, intent(in):: n, nc
double precision, intent(in) :: uc(nc,nc,nc), bc
double precision, intent(inout):: u(n,n,n)


SELECT CASE (1) !> '0' for basic, '1' for linear
    CASE (0)
    !> basic interpolation
    u(2:n-2:2, 2:n-2:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(2:n-2:2, 2:n-2:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1) 
    u(2:n-2:2, 3:n-1:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(2:n-2:2, 3:n-1:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 2:n-2:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 2:n-2:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 3:n-1:2, 2:n-2:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    u(3:n-1:2, 3:n-1:2, 3:n-1:2) = uc(2:nc-1, 2:nc-1, 2:nc-1)
    CASE (1)
    !> tri-linear interpolation
    u(2:n-2:2,2:n-2:2,2:n-2:2) =  ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,1:nc-2,1:nc-2)    & 
    + 3 * (uc(2:nc-1,1:nc-2,1:nc-2) + uc(1:nc-2,2:nc-1,1:nc-2) + uc(1:nc-2,1:nc-2,2:nc-1))   & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(2:nc-1,2:nc-1,1:nc-2)))/64

    u(3:n-1:2,2:n-2:2,2:n-2:2) =  ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,1:nc-2,1:nc-2)   & 
    + 3 * (uc(2:nc-1,1:nc-2,1:nc-2) + uc(3:nc,2:nc-1,1:nc-2)   + uc(3:nc,1:nc-2,2:nc-1))  & 
    + 9 * (uc(2:nc-1,2:nc-1,1:nc-2) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(3:nc,2:nc-1,2:nc-1)))/64

    u(2:n-2:2,3:n-1:2,2:n-2:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,3:nc,1:nc-2)   & 
    + 3 * (uc(1:nc-2,2:nc-1,1:nc-2) + uc(2:nc-1,3:nc,1:nc-2)   + uc(1:nc-2,3:nc,2:nc-1))  & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,2:nc-1,1:nc-2) + uc(2:nc-1,3:nc,2:nc-1)))/64

    u(3:n-1:2,3:n-1:2,2:n-2:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,3:nc,1:nc-2)      & 
    + 3 * (uc(2:nc-1,3:nc,1:nc-2) + uc(3:nc,2:nc-1,1:nc-2)   + uc(3:nc,3:nc,2:nc-1))     & 
    + 9 * (uc(3:nc,2:nc-1,2:nc-1) + uc(2:nc-1,3:nc,2:nc-1)   + uc(2:nc-1,2:nc-1,1:nc-2)))/64

    u(2:n-2:2,2:n-2:2,3:n-1:2) =   ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,1:nc-2,3:nc)     & 
    + 3 * (uc(2:nc-1,1:nc-2,3:nc)   + uc(1:nc-2,2:nc-1,3:nc)   + uc(1:nc-2,1:nc-2,2:nc-1))  & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(2:nc-1,2:nc-1,3:nc)))/64

    u(3:n-1:2,2:n-2:2,3:n-1:2) =( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,1:nc-2,3:nc)     & 
    + 3 * (uc(2:nc-1,1:nc-2,3:nc) + uc(3:nc,2:nc-1,3:nc)     + uc(3:nc,1:nc-2,2:nc-1))  & 
    + 9 * (uc(2:nc-1,2:nc-1,3:nc) + uc(2:nc-1,1:nc-2,2:nc-1) + uc(3:nc,2:nc-1,2:nc-1)))/64

    u(2:n-2:2,3:n-1:2,3:n-1:2) =   ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(1:nc-2,3:nc,3:nc)    & 
    + 3 * (uc(1:nc-2,2:nc-1,3:nc)   + uc(2:nc-1,3:nc,3:nc)     + uc(1:nc-2,3:nc,2:nc-1)) & 
    + 9 * (uc(1:nc-2,2:nc-1,2:nc-1) + uc(2:nc-1,2:nc-1,3:nc)   + uc(2:nc-1,3:nc,2:nc-1)))/64

    u(3:n-1:2,3:n-1:2,3:n-1:2) = ( 27 * uc(2:nc-1,2:nc-1,2:nc-1) + uc(3:nc,3:nc,3:nc)      & 
    + 3 * (uc(2:nc-1,3:nc,3:nc)   + uc(3:nc,2:nc-1,3:nc)     + uc(3:nc,3:nc,2:nc-1))   & 
    + 9 * (uc(3:nc,2:nc-1,2:nc-1) + uc(2:nc-1,3:nc,2:nc-1)   + uc(2:nc-1,2:nc-1,3:nc)))/64

END SELECT

    
end subroutine c1_prolongation

subroutine Post_smoothning(u,dx,diff_coef,rho,alpha,n,dt,max_iterations,err,BC,it)

integer, intent(in):: n, max_iterations
double precision , intent(inout):: u(n,n,n)
double precision , intent(in)::dx, diff_coef, rho(2:n-1,2:n-1,2:n-1), alpha, dt, bc
double precision:: residuals(2:n-1,2:n-1,2:n-1)
double precision :: tol, delta_tau, prev_err
double precision, intent(out) :: err
double precision :: Lu(2:n-1,2:n-1,2:n-1), nabla(2:n-1,2:n-1,2:n-1)
integer, intent(out) :: it 

delta_tau =  alpha* (dx**2)/(6*diff_coef*dt) !to chnaged to max of dx and dy if they are different
tol = 1.d-2
err = 1.d5
prev_err = 1.d50
it = 1      !iteration number


do while ( err .gt. tol .and. it .le. max_iterations) !it .le. max_iterations !err .gt. tol .and.

    it = it + 1   
         
         ! print*, it      !debug
    
    !> nabla treatment for the boundaries !have to change when changing the boundary condition
    ! for the 8 corners corners
    ! corner u(2,2,2) #1
    nabla(2,2,2)= (2*bc + u(3,2,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! x-direction
                 +(2*bc + u(2,3,2) - 3*u(2,2,2)) /(3*dx**2/4) & ! y-direction
                 +(2*bc + u(2,2,3) - 3*u(2,2,2)) /(3*dx**2/4)   ! z-direction
    ! corner u(n-1,2,2) #2
    nabla(n-1,2,2)= (2*bc + u(n-2,2,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(n-1,3,2) - 3*u(n-1,2,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(n-1,2,3) - 3*u(n-1,2,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,n-1,2) #3
    nabla(2,n-1,2)= (2*bc + u(3,n-1,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(2,n-2,2) - 3*u(2,n-1,2)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(2,n-1,3) - 3*u(2,n-1,2)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,n-1,2) #4
    nabla(n-1,n-1,2)= (2*bc + u(n-2,n-1,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(n-1,n-2,2) - 3*u(n-1,n-1,2)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(n-1,n-1,3) - 3*u(n-1,n-1,2)) /(3*dx**2/4)    ! z-direction                   
    ! corner u(2,2,n-1) #5
    nabla(2,2,n-1)= (2*bc + u(3,2,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! x-direction
                   +(2*bc + u(2,3,n-1) - 3*u(2,2,n-1)) /(3*dx**2/4) &  ! y-direction
                   +(2*bc + u(2,2,n-2) - 3*u(2,2,n-1)) /(3*dx**2/4)    ! z-direction
    ! corner u(n-1,2,n-1) #6
    nabla(n-1,2,n-1)= (2*bc + u(n-2,2,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(n-1,3,n-1) - 3*u(n-1,2,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(n-1,2,n-2) - 3*u(n-1,2,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(2,n-1,n-1) #7
    nabla(2,n-1,n-1)= (2*bc + u(3,n-1,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                     +(2*bc + u(2,n-2,n-1) - 3*u(2,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                     +(2*bc + u(2,n-1,n-2) - 3*u(2,n-1,n-1)) /(3*dx**2/4)    ! z-direction    
    ! corner u(n-1,n-1,n-1) #8
    nabla(n-1,n-1,n-1)= (2*bc + u(n-2,n-1,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! x-direction
                       +(2*bc + u(n-1,n-2,n-1) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4) &  ! y-direction
                       +(2*bc + u(n-1,n-1,n-2) - 3*u(n-1,n-1,n-1)) /(3*dx**2/4)    ! z-direction   
    
    !>for the 12 edges
    ! edge (2,3:n-2,2) #1
    nabla(2,3:n-2,2)= (2*bc + u(3,3:n-2,2) - 3*u(2,3:n-2,2)) /(3*dx**2/4)    & ! x-direction
                     +(u(2,2:n-3,2) + u(2,4:n-1,2) - 2*u(2,3:n-2,2))/(dx**2) & ! y-direction
                     +(2*bc + u(2,3:n-2,3) - 3*u(2,3:n-2,2)) /(3*dx**2/4)      ! z-direction
    ! edge (3:n-2,2,2) #2
    nabla(3:n-2,2,2)= (u(2:n-3,2,2) + u(4:n-1,2,2) - 2*u(3:n-2,2,2))/(dx**2)   & ! x-direction
                     +(2*bc + u(3:n-2,3,2) - 3*u(3:n-2,2,2)) /(3*dx**2/4)      &  ! y-direction
                     +(2*bc + u(3:n-2,2,3) - 3*u(3:n-2,2,2)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,3:n-2,2) #3
    nabla(n-1,3:n-2,2)= (2*bc + u(n-2,3:n-2,2) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(n-1,2:n-3,2) + u(n-1,4:n-1,2) - 2*u(n-1,3:n-2,2))/(dx**2) &  !y-direction
                       +(2*bc + u(n-1,3:n-2,3) - 3*u(n-1,3:n-2,2)) /(3*dx**2/4)         ! z-direction
    ! edge (3:n-2,n-1,2) #4
    nabla(3:n-2,n-1,2)= (u(2:n-3,n-1,2) + u(4:n-1,n-1,2) - 2*u(3:n-2,n-1,2))/(dx**2) &  ! x-direction
                       +(2*bc + u(3:n-2,n-2,2) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)      &  ! y-direction
                       +(2*bc + u(3:n-2,n-1,3) - 3*u(3:n-2,n-1,2)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,2,3:n-2) #5
    nabla(n-1,2,3:n-2)= (2*bc + u(n-2,2,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(2*bc + u(n-1,3,3:n-2) - 3*u(n-1,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                       +(u(n-1,2,2:n-3) + u(n-1,2,4:n-1) - 2*u(n-1,2,3:n-2))/(dx**2)    ! z-direction
    ! edge (2,2,3:n-2) #6
    nabla(2,2,3:n-2)= (2*bc + u(3,2,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                     +(2*bc + u(2,3,3:n-2) - 3*u(2,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                     +(u(2,2,2:n-3) + u(2,2,4:n-1) - 2*u(2,2,3:n-2))/(dx**2)      ! z-direction 
    ! edge (2,n-1,3:n-2) #7
    nabla(2,n-1,3:n-2)= (2*bc + u(3,n-1,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(2*bc + u(2,n-2,3:n-2) - 3*u(2,n-1,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                       +(u(2,n-1,2:n-3) + u(2,n-1,4:n-1) - 2*u(2,n-1,3:n-2))/(dx**2)    ! z-direction
    ! edge (n-1,n-1,3:n-2) #8
    nabla(n-1,n-1,3:n-2)= (2*bc + u(n-2,n-1,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)        &  ! x-direction
                         +(2*bc + u(n-1,n-2,3:n-2) - 3*u(n-1,n-1,3:n-2)) /(3*dx**2/4)        &  ! y-direction
                         +(u(n-1,n-1,2:n-3) + u(n-1,n-1,4:n-1) - 2*u(n-1,n-1,3:n-2))/(dx**2)    ! z-direction
    ! edge (2,3:n-2,n-1) #9
    nabla(2,3:n-2,n-1)= (2*bc + u(3,3:n-2,n-1) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)      &  ! x-direction
                       +(u(2,2:n-3,n-1) + u(2,4:n-1,n-1) - 2*u(2,3:n-2,n-1))/(dx**2) &  ! y-direction
                       +(2*bc + u(2,3:n-2,n-2) - 3*u(2,3:n-2,n-1)) /(3*dx**2/4)         ! z-direction
    ! edge (3:n-2,2,n-1) #10
    nabla(3:n-2,2,n-1)= (u(2:n-3,2,n-1) + u(4:n-1,2,n-1) - 2*u(3:n-2,2,n-1))/(dx**2) &  ! x-direction
                       +(2*bc + u(3:n-2,3,n-1) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)      &  ! y-direction
                       +(2*bc + u(3:n-2,2,n-2) - 3*u(3:n-2,2,n-1)) /(3*dx**2/4)         ! z-direction
    ! edge (n-1,3:n-2,n-1) #11
    nabla(n-1,3:n-2,n-1)= (2*bc + u(n-2,3:n-2,n-1) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)        &  ! x-direction
                         +(u(n-1,2:n-3,n-1) + u(n-1,4:n-1,n-1) - 2*u(n-1,3:n-2,n-1))/(dx**2) &  ! y-direction
                         +(2*bc + u(n-1,3:n-2,n-2) - 3*u(n-1,3:n-2,n-1)) /(3*dx**2/4)           ! z-direction
    ! edge (3:n-2,n-1,n-1) #12
    nabla(3:n-2,n-1,n-1)= (u(2:n-3,n-1,n-1) + u(4:n-1,n-1,n-1) - 2*u(3:n-2,n-1,n-1))/(dx**2) &  ! x-direction
                         +(2*bc + u(3:n-2,n-2,n-1) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)        &  ! y-direction
                         +(2*bc + u(3:n-2,n-1,n-2) - 3*u(3:n-2,n-1,n-1)) /(3*dx**2/4)           ! z-direction 
    !> for the 6 surfaces
    ! surface(3:n-2,3:n-2,2) #1
    nabla(3:n-2,3:n-2,2)= (u(2:n-3,3:n-2,2) + u(4:n-1,3:n-2,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &  ! x-direction
                         +(u(3:n-2,2:n-3,2) + u(3:n-2,4:n-1,2) - 2*u(3:n-2,3:n-2,2))/(dx**2) &  ! y-direction
                         +(2*bc + u(3:n-2,3:n-2,3) - 3*u(3:n-2,3:n-2,2)) /(3*dx**2/4)           ! z-direction
    ! surface(n-1,3:n-2,3:n-2n-1,3:n-2,3:n-2) #2
    nabla(n-1,3:n-2,3:n-2)= (2*bc + u(n-2,3:n-2,3:n-2) - 3*u(n-1,3:n-2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(n-1,2:n-3,3:n-2) + u(n-1,4:n-1,3:n-2) - 2*u(n-1,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                       +(u(n-1,3:n-2,2:n-3) + u(n-1,3:n-2,4:n-1) - 2*u(n-1,3:n-2,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,2,3:n-2) #3
    nabla(3:n-2,2,3:n-2)= (u(2:n-3,2,3:n-2) + u(4:n-1,2,3:n-2) - 2*u(3:n-2,2,3:n-2))/(dx**2) &  ! x-direction
                           +(2*bc + u(3:n-2,3,3:n-2) - 3*u(3:n-2,2,3:n-2)) /(3*dx**2/4)      &  ! y-direction
                         +(u(3:n-2,2,2:n-3) + u(3:n-2,2,4:n-1) - 2*u(3:n-2,2,3:n-2))/(dx**2)    ! z-direction
    ! surface(2,3:n-2,3:n-2) #4
    nabla(2,3:n-2,3:n-2)= (2*bc + u(3,3:n-2,3:n-2) - 3*u(2,3:n-2,3:n-2)) /(3*dx**2/4)      &  ! x-direction
                       +(u(2,2:n-3,3:n-2) + u(2,4:n-1,3:n-2) - 2*u(2,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                       +(u(2,3:n-2,2:n-3) + u(2,3:n-2,4:n-1) - 2*u(2,3:n-2,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,n-1,3:n-2) #5
    nabla(3:n-2,n-1,3:n-2)=(u(2:n-3,n-1,3:n-2) + u(4:n-1,n-1,3:n-2) - 2*u(3:n-2,n-1,3:n-2))/(dx**2) &  ! x-direction
                          +(2*bc + u(3:n-2,n-2,3:n-2) - 3*u(3:n-2,n-1,3:n-2)) /(3*dx**2/4)          &  ! y-direction
                          +(u(3:n-2,n-1,2:n-3) + u(3:n-2,n-1,4:n-1) - 2*u(3:n-2,n-1,3:n-2))/(dx**2)    ! z-direction
    ! surface(3:n-2,3:n-2,n-1) #6
    nabla(3:n-2,3:n-2,n-1)= (u(2:n-3,3:n-2,n-1) + u(4:n-1,3:n-2,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! x-direction
                           +(u(3:n-2,2:n-3,n-1) + u(3:n-2,4:n-1,n-1) - 2*u(3:n-2,3:n-2,n-1))/(dx**2) &  ! y-direction
                           +(2*bc + u(3:n-2,3:n-2,n-2) - 3*u(3:n-2,3:n-2,n-1)) /(3*dx**2/4)             ! z-direction    
        
    !> the inner grid (3:n-2,3:n-2,3:n-2)
    nabla(3:n-2,3:n-2,3:n-2) =(u(2:n-3,3:n-2,3:n-2) + u(4:n-1,3:n-2,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! x-direction
                             +(u(3:n-2,2:n-3,3:n-2) + u(3:n-2,4:n-1,3:n-2) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2) &  ! y-direction
                             +(u(3:n-2,3:n-2,2:n-3) + u(3:n-2,3:n-2,4:n-1) - 2*u(3:n-2,3:n-2,3:n-2))/(dx**2)    ! z-direction

    Lu(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &
        - (diff_coef * nabla(2:n-1,2:n-1,2:n-1) * dt)  

    u(2:n-1,2:n-1,2:n-1) = u(2:n-1,2:n-1,2:n-1) &  
        - delta_tau * ( Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1) ) !the final expression for u
    
    residuals = Lu(2:n-1,2:n-1,2:n-1) - rho(2:n-1,2:n-1,2:n-1)
    
    err = delta_tau * maxval(abs(residuals))

    if (err .gt. prev_err) then
        print*, 'Jacobi relalxation is diverging decrease alpha'
        Stop  
    end if
    
       !print*, 'fine grid' ,it , err  !debug
    prev_err = err
     print*, err !debug
     ! write(2, '(1000F12.6)') abs(delta_tau * (residuals(2:n-1,n/2,n/2))) !debug
    
end do

it = it - 1
!print*, 'fine grid' ,it ! err   !debug

!> updating boundaries
U(1 , : , :)      = BC  ! X-min
U(n , : , :) = BC  ! X-max 
U(: , 1 , :)      = BC  ! Y-min
U(: , n , :) = BC  ! Y-max
U(: , : , 1)      = BC  ! Z-min
U(: , : , n) = BC  ! Z-max

end subroutine Post_smoothning


end module modules