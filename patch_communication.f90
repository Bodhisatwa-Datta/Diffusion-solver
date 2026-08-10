! MPI ghost exchange for the six equiangular cubed-sphere patches.
!
! field is ordered (radial,xi,eta) and contains n_ghost angular ghost
! layers. Each rank contributes a narrow band from all four physical edges to
! MPI_ALLGATHER. Ghost centers are mapped through Cartesian space to remove any
! dependence on a hand-coded neighbor/orientation table. Bilinear interpolation
! then supplies edge and corner values in the neighboring patch coordinates.
module patch_communication
  use mpi_f08
  use standalone_parameters, only: my_patch, myrank, mysize, ierror
  implicit none
  private
  public :: exchange_ghost_cells, patch_local_to_cartesian

contains

subroutine exchange_ghost_cells(field, u_axis, v_axis, n_ghost)
  ! Fill scalar angular ghost cells on all six patches. Each ghost-cell center is
  ! mapped to Cartesian space, assigned to its owning patch, transformed to that
  ! patch's local coordinates, and bilinearly interpolated from physical cells.
  double precision, intent(inout) :: field(:,:,:)
  double precision, intent(in) :: u_axis(:), v_axis(:)
  integer, intent(in) :: n_ghost

  integer, parameter :: EDGE_UMIN = 1
  integer, parameter :: EDGE_UMAX = 2
  integer, parameter :: EDGE_VMIN = 3
  integer, parameter :: EDGE_VMAX = 4

  double precision, allocatable :: send_edges(:,:,:,:)
  double precision, allocatable :: all_edges(:,:,:,:,:)
  double precision :: x, y, z, u_neigh, v_neigh
  double precision :: su, sv, wu, wv
  double precision :: f00, f10, f01, f11
  double precision :: du_local, dv_local
  integer :: nr_all, nu_all, nv_all, n_phys, band, send_count
  integer :: iu_lo, iu_hi, iv_lo, iv_hi
  integer :: i_r, i_u, i_v, iu0, iu1, iv0, iv1
  integer :: i_layer, i_tan, neighbour_patch

  if (mysize /= 6) then
    error stop 'exchange_ghost_cells requires six MPI ranks and six patches'
  end if
  if (my_patch /= myrank + 1) then
    error stop 'exchange_ghost_cells expects patch number = MPI rank + 1'
  end if
  if (n_ghost < 1) return
  if (size(u_axis) /= size(field,2) .or. size(v_axis) /= size(field,3)) then
    error stop 'coordinate and field sizes disagree in exchange_ghost_cells'
  end if

  nr_all = size(field,1)
  nu_all = size(field,2)
  nv_all = size(field,3)

  iu_lo = 1 + n_ghost
  iu_hi = nu_all - n_ghost
  iv_lo = 1 + n_ghost
  iv_hi = nv_all - n_ghost
  n_phys = iu_hi - iu_lo + 1

  if (n_phys < 2 .or. iv_hi-iv_lo+1 /= n_phys) then
    error stop 'exchange_ghost_cells expects equal u and v patch dimensions'
  end if

  ! A mapped ghost lies close to one neighbour edge. Two extra physical layers
  ! guarantee that both points required by linear interpolation are available.
  band = min(n_phys, n_ghost + 2)
  allocate(send_edges(nr_all,band,n_phys,4))
  allocate(all_edges(nr_all,band,n_phys,4,mysize))

  do i_tan = 1, n_phys
    do i_layer = 1, band
      send_edges(:,i_layer,i_tan,EDGE_UMIN) = &
        field(:,iu_lo+i_layer-1,iv_lo+i_tan-1)
      send_edges(:,i_layer,i_tan,EDGE_UMAX) = &
        field(:,iu_hi-i_layer+1,iv_lo+i_tan-1)
      send_edges(:,i_layer,i_tan,EDGE_VMIN) = &
        field(:,iu_lo+i_tan-1,iv_lo+i_layer-1)
      send_edges(:,i_layer,i_tan,EDGE_VMAX) = &
        field(:,iu_lo+i_tan-1,iv_hi-i_layer+1)
    end do
  end do

  ! All ranks receive every edge band. This simple collective is appropriate for
  ! the fixed six-patch topology and also makes corner ownership deterministic.
  send_count = size(send_edges)
  call MPI_ALLGATHER(send_edges,send_count,MPI_DOUBLE_PRECISION, &
    all_edges,send_count,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ierror)

  du_local = u_axis(iu_lo+1) - u_axis(iu_lo)
  dv_local = v_axis(iv_lo+1) - v_axis(iv_lo)

  do i_v = 1, nv_all
    do i_u = 1, nu_all
      ! Physical cells are owned locally and must never be overwritten.
      if (i_u >= iu_lo .and. i_u <= iu_hi .and. &
          i_v >= iv_lo .and. i_v <= iv_hi) cycle

      call patch_local_to_cartesian(my_patch,u_axis(i_u),v_axis(i_v),x,y,z)
      call patch_from_cartesian(x,y,z,neighbour_patch)
      call cartesian_to_patch_local(neighbour_patch,x,y,z,u_neigh,v_neigh)

      ! Continuous neighbour indices. Keeping the unclamped fractional coordinate
      ! permits linear extrapolation over the half-cell next to a patch edge.
      su = dble(iu_lo) + (u_neigh-u_axis(iu_lo))/du_local
      sv = dble(iv_lo) + (v_neigh-v_axis(iv_lo))/dv_local

      iu0 = max(iu_lo,min(iu_hi-1,floor(su)))
      iv0 = max(iv_lo,min(iv_hi-1,floor(sv)))
      iu1 = iu0 + 1
      iv1 = iv0 + 1
      wu = su - dble(iu0)
      wv = sv - dble(iv0)

      do i_r = 1, nr_all
        f00 = boundary_band_value(all_edges,neighbour_patch,i_r,iu0,iv0, &
          iu_lo,iu_hi,iv_lo,iv_hi,band)
        f10 = boundary_band_value(all_edges,neighbour_patch,i_r,iu1,iv0, &
          iu_lo,iu_hi,iv_lo,iv_hi,band)
        f01 = boundary_band_value(all_edges,neighbour_patch,i_r,iu0,iv1, &
          iu_lo,iu_hi,iv_lo,iv_hi,band)
        f11 = boundary_band_value(all_edges,neighbour_patch,i_r,iu1,iv1, &
          iu_lo,iu_hi,iv_lo,iv_hi,band)

        field(i_r,i_u,i_v) = (1.d0-wu)*(1.d0-wv)*f00 &
          + wu*(1.d0-wv)*f10 + (1.d0-wu)*wv*f01 + wu*wv*f11
      end do
    end do
  end do

  deallocate(send_edges,all_edges)
end subroutine exchange_ghost_cells


double precision function boundary_band_value(edges,patch,i_r,i_u,i_v, &
    iu_lo,iu_hi,iv_lo,iv_hi,band)
  ! Retrieve one physical neighbour value from the gathered edge-band storage.
  double precision, intent(in) :: edges(:,:,:,:,:)
  integer, intent(in) :: patch, i_r, i_u, i_v
  integer, intent(in) :: iu_lo, iu_hi, iv_lo, iv_hi, band

  integer, parameter :: EDGE_UMIN = 1
  integer, parameter :: EDGE_UMAX = 2
  integer, parameter :: EDGE_VMIN = 3
  integer, parameter :: EDGE_VMAX = 4
  integer :: layer, tangent

  if (i_u <= iu_lo+band-1) then
    layer = i_u-iu_lo+1
    tangent = i_v-iv_lo+1
    boundary_band_value = edges(i_r,layer,tangent,EDGE_UMIN,patch)
  elseif (i_u >= iu_hi-band+1) then
    layer = iu_hi-i_u+1
    tangent = i_v-iv_lo+1
    boundary_band_value = edges(i_r,layer,tangent,EDGE_UMAX,patch)
  elseif (i_v <= iv_lo+band-1) then
    layer = i_v-iv_lo+1
    tangent = i_u-iu_lo+1
    boundary_band_value = edges(i_r,layer,tangent,EDGE_VMIN,patch)
  elseif (i_v >= iv_hi-band+1) then
    layer = iv_hi-i_v+1
    tangent = i_u-iu_lo+1
    boundary_band_value = edges(i_r,layer,tangent,EDGE_VMAX,patch)
  else
    error stop 'mapped ghost point lies outside communicated boundary band'
  end if
end function boundary_band_value


subroutine patch_local_to_cartesian(patch,u_local,v_local,x,y,z)
  ! Cubed-sphere convention used by this solver: local c1 is the outward patch coordinate,
  ! c2/c1=tan(u), and c3/c1=tan(v).
  integer, intent(in) :: patch
  double precision, intent(in) :: u_local, v_local
  double precision, intent(out) :: x, y, z

  double precision :: c1, c2, c3

  c1 = 1.d0/dsqrt(1.d0+dtan(u_local)**2+dtan(v_local)**2)
  c2 = c1*dtan(u_local)
  c3 = c1*dtan(v_local)

  select case (patch)
  case (1)
    x = c1;  y = c3;  z = c2
  case (2)
    x = -c2; y = c3;  z = c1
  case (3)
    x = -c1; y = c3;  z = -c2
  case (4)
    x = c2;  y = c3;  z = -c1
  case (5)
    x = -c3; y = c1;  z = c2
  case (6)
    x = c3;  y = -c1; z = c2
  case default
    error stop 'invalid patch in patch_local_to_cartesian'
  end select
end subroutine patch_local_to_cartesian


subroutine cartesian_to_patch_local(patch,x,y,z,u_local,v_local)
  ! Inverse of patch_local_to_cartesian for the convention defined above.
  integer, intent(in) :: patch
  double precision, intent(in) :: x, y, z
  double precision, intent(out) :: u_local, v_local

  double precision :: c1, c2, c3

  select case (patch)
  case (1)
    c1 = x;  c2 = z;  c3 = y
  case (2)
    c1 = z;  c2 = -x; c3 = y
  case (3)
    c1 = -x; c2 = -z; c3 = y
  case (4)
    c1 = -z; c2 = x;  c3 = y
  case (5)
    c1 = y;  c2 = z;  c3 = -x
  case (6)
    c1 = -y; c2 = z;  c3 = x
  case default
    error stop 'invalid patch in cartesian_to_patch_local'
  end select

  u_local = datan2(c2,c1)
  v_local = datan2(c3,c1)
end subroutine cartesian_to_patch_local


subroutine patch_from_cartesian(x,y,z,patch)
  ! Patch numbering used consistently throughout this standalone solver:
  !   1=+x, 2=+z, 3=-x, 4=-z, 5=+y, 6=-y.
  double precision, intent(in) :: x, y, z
  integer, intent(out) :: patch

  if (x >= dabs(y) .and. x >= dabs(z)) then
    patch = 1
  elseif (x <= -dabs(y) .and. x <= -dabs(z)) then
    patch = 3
  elseif (y >= dabs(x) .and. y >= dabs(z)) then
    patch = 5
  elseif (y <= -dabs(x) .and. y <= -dabs(z)) then
    patch = 6
  elseif (z >= dabs(x) .and. z >= dabs(y)) then
    patch = 2
  elseif (z <= -dabs(x) .and. z <= -dabs(y)) then
    patch = 4
  else
    error stop 'unable to determine cubed-sphere patch'
  end if
end subroutine patch_from_cartesian


end module patch_communication
