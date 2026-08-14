program fdm_2dpsv

  use m_psv
  implicit none

  integer,  parameter :: nx = 400
  integer,  parameter :: nz = 400
  integer,  parameter :: nt = 600
  real(wp), parameter :: dx = 0.1_wp
  real(wp), parameter :: dz = 0.1_wp
  real(wp), parameter :: dt = 0.005_wp
  integer,  parameter :: ntdec = 100
  integer,  parameter :: Lg = 25 
  real(wp), allocatable :: rho(:,:), lambda(:,:), mu(:,:)
  real(wp), allocatable :: Vx(:,:), Vz(:,:)
  real(wp), allocatable :: Sxx(:,:), Szz(:,:), Sxz(:,:)
  integer :: n
  !! --

  call psv__initialize(nx, nz, dx, dz, dt)
  call psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
  call psv__set_medium(rho, lambda, mu)
  call psv__init_cond(Lg, rho, Vx, Vz)
  call psv__chk_stability(rho, lambda, mu)

  do n=1, nt
    call psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    call psv__update_vel   (rho,        Vx, Vz, Sxx, Szz, Sxz)
    if (mod(n, ntdec)==0) then
      call psv__snapshot(n, Vx, Vz)
    end if
  end do

end program fdm_2dpsv
