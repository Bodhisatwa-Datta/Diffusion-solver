! Runtime configuration and MPI ownership shared by the standalone solver.
!
! Each MPI rank owns exactly one cubed-sphere patch. Numerical parameters are
! initialized with conservative defaults and may be overridden through input.nml.
module standalone_parameters
  implicit none

  ! MPI topology: rank q owns cubed-sphere patch q+1.
  integer :: myrank = 0, mysize = 1, my_patch = 1, ierror = 0

  ! Discretization and nonlinear solve controls.
  integer :: grid_power = 4, n_steps = 5, output_every = 1
  integer :: max_cycles = 20, correction_percent = 80

  ! Physical domain and backward-Euler timestep.
  double precision :: r_min = 1.d0, r_max = 5.d0
  double precision :: dt = 0.2d0, tolerance = 1.d-2

  ! Diffusion model and Dirichlet background value.
  double precision :: diffusion_coefficient = 1.d0
  double precision :: rho_bound = 1.d0

  ! Initial-condition controls; distances are measured in Cartesian space.
  double precision :: gaussian_amplitude = 10.d0
  double precision :: gaussian_width = 0.30d0
  double precision :: gaussian_radius = 2.5d0

  ! Optional limiter controls. The limiter is disabled in the baseline problem.
  logical :: use_flux_limiter = .false.
  double precision :: flux_limiter_scale = 1.d0
  character(len=24) :: cycle_type = "F"
  character(len=24) :: operator_form = "flux"
  character(len=32) :: initial_condition = "six_gaussians"

contains

subroutine read_configuration(file_path)
  ! Read and validate the Fortran namelist. Invalid values fail before any
  ! allocations or collective solver calls, avoiding rank-to-rank divergence.
  character(len=*), intent(in) :: file_path
  integer :: unit_number, io_status
  namelist /solver/ grid_power, n_steps, output_every, max_cycles, &
    correction_percent, r_min, r_max, dt, tolerance, &
    diffusion_coefficient, rho_bound, gaussian_amplitude, gaussian_width, &
    gaussian_radius, use_flux_limiter, flux_limiter_scale, cycle_type, &
    operator_form, initial_condition

  open(newunit=unit_number,file=file_path,status="old",action="read",iostat=io_status)
  if (io_status /= 0) error stop "Unable to open input.nml"
  read(unit_number,nml=solver,iostat=io_status)
  close(unit_number)
  if (io_status /= 0) error stop "Unable to read &solver from input.nml"

  if (grid_power < 3 .or. grid_power > 7) error stop "grid_power must be between 3 and 7"
  if (n_steps < 0) error stop "n_steps must be nonnegative"
  if (output_every < 1) error stop "output_every must be positive"
  if (max_cycles < 1) error stop "max_cycles must be positive"
  if (correction_percent < 1 .or. correction_percent > 100) then
    error stop "correction_percent must be between 1 and 100"
  end if
  if (r_max <= r_min) error stop "r_max must exceed r_min"
  if (dt <= 0.d0) error stop "dt must be positive"
  if (tolerance <= 0.d0) error stop "tolerance must be positive"
  if (diffusion_coefficient < 0.d0) error stop "diffusion_coefficient must be nonnegative"
  if (gaussian_width <= 0.d0) error stop "gaussian_width must be positive"
  if (flux_limiter_scale < 0.d0) error stop "flux_limiter_scale must be nonnegative"

  select case (trim(adjustl(cycle_type)))
  case ("V","F","W")
  case default
    error stop "cycle_type must be V, F, or W"
  end select
  select case (trim(adjustl(operator_form)))
  case ("flux","product_rule")
  case default
    error stop "operator_form must be flux or product_rule"
  end select
  select case (trim(adjustl(initial_condition)))
  case ("single_gaussian","six_gaussians")
  case default
    error stop "initial_condition must be single_gaussian or six_gaussians"
  end select
end subroutine read_configuration

end module standalone_parameters
