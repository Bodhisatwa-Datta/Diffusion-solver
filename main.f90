! Standalone MPI driver for implicit diffusion on a cubed-sphere shell.
!
! Parallel layout:
!   - exactly six MPI ranks are used; rank q owns patch q+1;
!   - arrays include one ghost layer on every side; physical indices are 2:n-1;
!   - radial ghosts hold Dirichlet data, while angular ghosts come from MPI.
!
! Each timestep solves N(u_new)=u_old with nonlinear FAS, where
! N(u)=u-dt*div(D_eff*grad(u)).
program standalone_mpi_diffusion
  use mpi_f08
  use standalone_parameters
  use patch_communication
  use diffusion_kernels, only: patch_exchange_callback, error, DIFFUSION_METHOD, &
    FLUX_FORM, PRODUCT_RULE_FORM
  use fas_multigrid, only: Solver
  implicit none

  integer :: n, n_phys, i, j, k, step, solver_kind
  integer :: total_cycles, smoother_iterations, current_correction
  double precision :: dr, dxi, deta, alpha, err, initial_err, previous_err, trial_err
  double precision :: time_value, local_min, local_max, global_min, global_max
  double precision, allocatable :: u(:,:,:), rhs(:,:,:), diff_coef(:,:,:)
  double precision, allocatable :: accepted_u(:,:,:)
  double precision, allocatable :: radius(:), xi(:), eta(:), X(:), Y(:), C(:), Dmetric(:)

  ! Establish the fixed one-rank-per-patch MPI topology.
  call MPI_INIT(ierror)
  call MPI_COMM_RANK(MPI_COMM_WORLD,myrank,ierror)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,mysize,ierror)
  if (mysize /= 6) then
    if (myrank == 0) write(*,"(A)") "This solver requires exactly six MPI ranks."
    call MPI_ABORT(MPI_COMM_WORLD,1,ierror)
  end if
  my_patch = myrank + 1


  ! Build a cell-centered hierarchy-compatible grid: n=2^p+1. The first and
  ! last entries are ghosts, leaving n-2 physical cells in each direction.
  call read_configuration("input.nml")
  n = 2**grid_power + 1
  n_phys = n - 2
  dr = (r_max-r_min)/dble(n_phys)
  dxi = (0.5d0*acos(-1.d0))/dble(n_phys)
  deta = dxi


  ! u and diff_coef include ghosts; rhs is defined only on physical cells.
  allocate(u(n,n,n),rhs(2:n-1,2:n-1,2:n-1),diff_coef(n,n,n))
  allocate(accepted_u(n,n,n))
  allocate(radius(n),xi(n),eta(n),X(n),Y(n),C(n),Dmetric(n))


  ! Physical angular cell centers cover [-pi/4,pi/4] on every patch.
  ! Ghost centers extend the same uniform mesh by half a cell at each edge.
  do i = 1, n
    radius(i) = r_min + (dble(i)-1.5d0)*dr
    xi(i) = -0.25d0*acos(-1.d0) + (dble(i)-1.5d0)*dxi
    eta(i) = -0.25d0*acos(-1.d0) + (dble(i)-1.5d0)*deta
  end do
  X = dtan(xi)
  Y = dtan(eta)
  C = dsqrt(1.d0+X**2)
  Dmetric = dsqrt(1.d0+Y**2)


  ! Convert human-readable namelist choices to the integer kernel selectors.
  select case (trim(adjustl(operator_form)))
  case ("flux")
    DIFFUSION_METHOD = FLUX_FORM
  case ("product_rule")
    DIFFUSION_METHOD = PRODUCT_RULE_FORM
  end select
  select case (trim(adjustl(cycle_type)))
  case ("V")
    solver_kind = 1
  case ("F")
    solver_kind = 2
  case ("W")
    solver_kind = 3
  end select


  ! Register patch exchange as a callback so every smoother level can refresh
  ! angular ghosts without depending directly on the communication module.
  patch_exchange_callback => exchange_ghost_cells

  ! Initialize a globally defined Cartesian profile independently on each patch.
  ! This produces matching physical data along patch interfaces.
  diff_coef = diffusion_coefficient
  do k = 1, n
    do j = 1, n
      do i = 1, n
        u(i,j,k) = initial_profile(radius(i),xi(j),eta(k))
      end do
    end do
  end do
  call apply_radial_dirichlet(u,n)
  call exchange_ghost_cells(u,xi,eta,1)
  call exchange_ghost_cells(diff_coef,xi,eta,1)

  if (myrank == 0) then
    write(*,"(A)") "Standalone six-patch MPI diffusion solver"
    write(*,"(A,I0,A,I0)") "  grid power = ",grid_power,", total points/direction = ",n
    write(*,"(A,A,A,A)") "  cycle = ",trim(cycle_type),", operator = ",trim(operator_form)
    write(*,"(A,L1,A,ES11.4)") "  flux limiter = ",use_flux_limiter, &
      ", R scale = ",flux_limiter_scale
  end if


  ! Write the initial state before advancing in time.
  time_value = 0.d0
  call report_range(0,time_value,u,n)
  call write_patch_vtk(0,time_value,u,diff_coef,radius,xi,eta,n)


  ! Backward Euler: freeze u_old as the right-hand side, then solve for u_new.
  do step = 1, n_steps
    rhs = u(2:n-1,2:n-1,2:n-1)
    call apply_radial_dirichlet(u,n)
    call exchange_ghost_cells(u,xi,eta,1)
    call exchange_ghost_cells(diff_coef,xi,eta,1)

    call error(u,radius,X,Y,C,Dmetric,dr,dxi,deta,diff_coef,rhs,n,dt,err)
    initial_err = err
    previous_err = err
    total_cycles = 0
    smoother_iterations = 0
    current_correction = correction_percent
    alpha = 1.d0

    if (myrank == 0) then
      write(*,"(A)") ""
      write(*,"(A,I0,A,ES11.4,A,ES11.4)") "Timestep ",step,": t = ",time_value," -> ",time_value+dt
      write(*,"(A,ES12.4)") "  initial residual = ",err
    end if


    ! Apply complete multigrid cycles until the global infinity norm converges.
    ! A cycle that raises the residual is rejected and retried with a smaller
    ! prolongation correction; this protects nonlinear F and W cycles.
    do while (err > tolerance .and. total_cycles < max_cycles)
      accepted_u = u
      call Solver(u,radius,xi,eta,X,Y,C,Dmetric,dr,dxi,deta,diff_coef, &
        rhs,alpha,n,dt,solver_kind,smoother_iterations,current_correction)
      total_cycles = total_cycles + 1
      call error(u,radius,X,Y,C,Dmetric,dr,dxi,deta,diff_coef,rhs,n,dt,err)

      if (err > previous_err) then
        trial_err = err
        u = accepted_u
        err = previous_err
        if (current_correction > 1) then
          current_correction = max(1,current_correction/2)
          if (myrank == 0) write(*,"(A,I0,A,ES12.4,A,I0,A)") &
            "  cycle ",total_cycles," rejected at residual ",trial_err, &
            "; retry correction = ",current_correction,"%"
        else
          exit
        end if
      else
        previous_err = err
        if (myrank == 0) write(*,"(A,I0,A,ES12.4,A,ES10.3)") &
          "  cycle ",total_cycles,": residual = ",err,", relative = ", &
          err/max(1.d-300,initial_err)
      end if
    end do

    call apply_radial_dirichlet(u,n)
    call exchange_ghost_cells(u,xi,eta,1)
    time_value = time_value + dt
    if (myrank == 0) then
      if (err <= tolerance) then
        write(*,"(A,I0,A,ES12.4)") "  converged after ",total_cycles, &
          " cycle(s), residual = ",err
      else
        write(*,"(A,ES12.4)") "  WARNING: stopped above tolerance: ",err
      end if
    end if
    call report_range(step,time_value,u,n)
    if (mod(step,output_every) == 0) then
      call write_patch_vtk(step,time_value,u,diff_coef,radius,xi,eta,n)
    end if
  end do

  deallocate(u,rhs,diff_coef,accepted_u,radius,xi,eta,X,Y,C,Dmetric)
  call MPI_FINALIZE(ierror)

contains

subroutine apply_radial_dirichlet(field,n_local)
  ! Set inner and outer radial ghost planes to the configured Dirichlet value.
  ! Angular ghost planes are deliberately left to exchange_ghost_cells.
  integer, intent(in) :: n_local
  double precision, intent(inout) :: field(n_local,n_local,n_local)

  field(1,:,:) = rho_bound
  field(n_local,:,:) = rho_bound
end subroutine apply_radial_dirichlet


double precision function initial_profile(r_value,xi_value,eta_value)
  ! Evaluate the selected test profile in global Cartesian coordinates so the
  ! same mathematical field is represented on all six oriented patches.
  double precision, intent(in) :: r_value, xi_value, eta_value
  double precision :: x_unit, y_unit, z_unit, x, y, z

  call patch_local_to_cartesian(my_patch,xi_value,eta_value,x_unit,y_unit,z_unit)
  x = r_value*x_unit
  y = r_value*y_unit
  z = r_value*z_unit
  initial_profile = rho_bound
  select case (trim(adjustl(initial_condition)))
  case ("single_gaussian")
    initial_profile = initial_profile + gaussian_amplitude* &
      gaussian_shape(x,y,z,gaussian_radius,0.d0,0.d0)
  case ("six_gaussians")
    initial_profile = initial_profile + gaussian_amplitude*( &
      gaussian_shape(x,y,z, gaussian_radius,0.d0,0.d0) + &
      gaussian_shape(x,y,z,-gaussian_radius,0.d0,0.d0) + &
      gaussian_shape(x,y,z,0.d0, gaussian_radius,0.d0) + &
      gaussian_shape(x,y,z,0.d0,-gaussian_radius,0.d0) + &
      gaussian_shape(x,y,z,0.d0,0.d0, gaussian_radius) + &
      gaussian_shape(x,y,z,0.d0,0.d0,-gaussian_radius))
  end select
end function initial_profile


double precision function gaussian_shape(x,y,z,xc,yc,zc)
  ! Isotropic three-dimensional Gaussian centered at (xc,yc,zc).
  double precision, intent(in) :: x, y, z, xc, yc, zc
  gaussian_shape = dexp(-((x-xc)**2+(y-yc)**2+(z-zc)**2) / &
    (2.d0*gaussian_width**2))
end function gaussian_shape


subroutine report_range(step_number,time_now,field,n_local)
  ! Reduce the physical-cell extrema over all patches and print on rank zero.
  integer, intent(in) :: step_number, n_local
  double precision, intent(in) :: time_now, field(n_local,n_local,n_local)

  local_min = minval(field(2:n_local-1,2:n_local-1,2:n_local-1))
  local_max = maxval(field(2:n_local-1,2:n_local-1,2:n_local-1))
  call MPI_ALLREDUCE(local_min,global_min,1,MPI_DOUBLE_PRECISION,MPI_MIN, &
    MPI_COMM_WORLD,ierror)
  call MPI_ALLREDUCE(local_max,global_max,1,MPI_DOUBLE_PRECISION,MPI_MAX, &
    MPI_COMM_WORLD,ierror)
  if (myrank == 0) write(*,"(A,I0,A,ES11.4,A,2ES12.4)") "Output step ", &
    step_number,", time = ",time_now,", global min/max = ",global_min,global_max
end subroutine report_range


subroutine write_patch_vtk(step_number,time_now,field,coefficient,r_axis,u_axis,v_axis,n_local)
  ! Write one legacy VTK structured grid per patch. Ghost cells are excluded;
  ! ParaView can load the six files together and color them by u or D.
  integer, intent(in) :: step_number, n_local
  double precision, intent(in) :: time_now
  double precision, intent(in) :: field(n_local,n_local,n_local)
  double precision, intent(in) :: coefficient(n_local,n_local,n_local)
  double precision, intent(in) :: r_axis(n_local), u_axis(n_local), v_axis(n_local)
  character(len=128) :: file_name
  integer :: output_unit, ir, iu, iv, point_count
  double precision :: xu, yu, zu

  point_count = (n_local-2)**3
  write(file_name,"(A,I1,A,I4.4,A)") "output/patch",my_patch,"_",step_number,".vtk"
  open(newunit=output_unit,file=trim(file_name),status="replace",action="write")
  write(output_unit,"(A)") "# vtk DataFile Version 3.0"
  write(output_unit,"(A,I0,A,ES16.8)") "standalone cubed-sphere patch ",my_patch,", time ",time_now
  write(output_unit,"(A)") "ASCII"
  write(output_unit,"(A)") "DATASET STRUCTURED_GRID"
  write(output_unit,"(A,3(1X,I0))") "DIMENSIONS",n_local-2,n_local-2,n_local-2
  write(output_unit,"(A,I0,A)") "POINTS ",point_count," double"
  do iv = 2, n_local-1
    do iu = 2, n_local-1
      do ir = 2, n_local-1
        call patch_local_to_cartesian(my_patch,u_axis(iu),v_axis(iv),xu,yu,zu)
        write(output_unit,"(3ES24.15)") r_axis(ir)*xu,r_axis(ir)*yu,r_axis(ir)*zu
      end do
    end do
  end do
  write(output_unit,"(A,I0)") "POINT_DATA ",point_count
  write(output_unit,"(A)") "SCALARS u double 1"
  write(output_unit,"(A)") "LOOKUP_TABLE default"
  do iv = 2, n_local-1
    do iu = 2, n_local-1
      do ir = 2, n_local-1
        write(output_unit,"(ES24.15)") field(ir,iu,iv)
      end do
    end do
  end do
  write(output_unit,"(A)") "SCALARS D double 1"
  write(output_unit,"(A)") "LOOKUP_TABLE default"
  do iv = 2, n_local-1
    do iu = 2, n_local-1
      do ir = 2, n_local-1
        write(output_unit,"(ES24.15)") coefficient(ir,iu,iv)
      end do
    end do
  end do
  close(output_unit)
end subroutine write_patch_vtk

end program standalone_mpi_diffusion
