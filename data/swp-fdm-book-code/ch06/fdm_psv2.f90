program fdm_2dpsv

  use m_psv
  implicit none

  integer,  parameter :: nx = 2000
  integer,  parameter :: nz = 2000
  integer,  parameter :: nt = 2000
  real(wp), parameter :: dx = 0.1_wp
  real(wp), parameter :: dz = 0.1_wp
  real(wp), parameter :: dt = 0.01_wp
  integer,  parameter :: ntdec = 100
  integer,  parameter :: isrc = nx/2
  integer,  parameter :: ksrc = nz/2
  real(wp), parameter :: M0 = 1e15
  real(wp), parameter :: Mxx = 0.0_wp
  real(wp), parameter :: Mzz = 0.0_wp
  real(wp), parameter :: Mxz = 1.0_wp / sqrt(2.0_wp)
  real(wp), parameter :: tb = 0.0_wp
  real(wp), parameter :: tr = 1.0_wp
  real(wp), parameter :: UC = 1e-12
  integer,  parameter :: LL = 3
  real(wp)            :: tau_sigma(1:LL)
  real(wp), parameter :: f0 = 1.0
  real(wp), parameter :: fa = 0.1_wp
  real(wp), parameter :: fb = 10._wp
  real(wp), allocatable :: rho(:,:), lambda(:,:), mu(:,:)
  real(wp), allocatable :: Vx(:,:), Vz(:,:)
  real(wp), allocatable :: Sxx(:,:), Szz(:,:), Sxz(:,:)
  real(wp), allocatable :: tau_P(:,:), tau_S(:,:)
  real(wp), allocatable :: Rxx(:,:,:), Rzz(:,:,:), Rxz(:,:,:)
  integer :: n
  !! --

  call psv__set_relaxation_time(tau_sigma, fa, fb)
  call psv__initialize(nx, nz, dx, dz, dt, tau_sigma)
  call psv__array_allocation(rho, lambda, mu, tau_P, tau_S, &
                             Vx, Vz, Sxx, Szz, Sxz, Rxx, Rzz, Rxz)
  call psv__set_medium(rho, lambda, mu, tau_P, tau_S, tau_sigma, f0, fa, fb)
  call psv__chk_stability(rho, lambda, mu)

  do n=1, nt
    call psv__update_stress(lambda, mu, tau_P, tau_S, &
                            Vx, Vz, Sxx, Szz, Sxz, Rxx, Rzz, Rxz)
    call psv__stress_glut((n-1)*dt, isrc, ksrc, tb, tr, &
                          Mxx, Mzz, Mxz, Sxx, Szz, Sxz)
    call psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    if (mod(n, ntdec)==0) then
      call psv__snapshot(n, M0 * UC * Vx, M0 * UC * Vz)
    end if
  end do

end program fdm_2dpsv
