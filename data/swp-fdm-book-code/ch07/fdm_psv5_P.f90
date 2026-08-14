program fdm_2dpsv

  use m_psv
  implicit none

  integer,  parameter :: nx = 400
  integer,  parameter :: nz = 400
  integer,  parameter :: nt = 1200
  real(wp), parameter :: dx = 0.1_wp
  real(wp), parameter :: dz = 0.1_wp
  real(wp), parameter :: dt = 0.01_wp
  integer,  parameter :: ntdec = 50
  integer,  parameter :: isrc = nx/2
  integer,  parameter :: ksrc = nz/2
  real(wp), parameter :: F0 = 1e15
  real(wp), parameter :: tb = 0.0_wp
  real(wp), parameter :: tr = 1.0_wp
  real(wp), parameter :: UC = 1e-12
  real(wp), allocatable :: rho(:,:), lambda(:,:), mu(:,:)
  real(wp), allocatable :: Vx(:,:), Vz(:,:)
  real(wp), allocatable :: Sxx(:,:), Szz(:,:), Sxz(:,:)
  integer :: n
  !! --

  call psv__initialize(nx, nz, dx, dz, dt)
  call psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
  call psv__set_medium(rho, lambda, mu)
  call psv__set_absorber(rho, lambda, mu)
  call psv__chk_stability(rho, lambda, mu)

  do n=1, nt
    call psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    call psv__pml_update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    call psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    call psv__pml_update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
!    call psv__one_way_abc(rho, lambda, mu, Sxx, Szz, Sxz, Vx, Vz)
    call psv__explosive_source((n-0.5)*dt, isrc, ksrc, tb, tr, &
                               rho, Vx, Vz)
    if (mod(n, ntdec)==0) then
      call psv__snapshot(n, F0 * UC * Vx, F0 * UC * Vz)
    end if
  end do

end program fdm_2dpsv
