program fdm_2dpsv

  use m_psv
  implicit none

  integer,  parameter :: nx = 1200
  integer,  parameter :: nz = 800
  integer,  parameter :: nt = 3500
  real(wp), parameter :: dx = 0.1_wp
  real(wp), parameter :: dz = 0.1_wp
  real(wp), parameter :: dt = 0.005_wp
  integer,  parameter :: ntdec = 100
  integer,  parameter :: kfs = 50
  integer,  parameter :: kob = 90
  integer,  parameter :: isrc = 600
  integer,  parameter :: ksrc = kob+10
  real(wp), parameter :: M0 = 1e15
  real(wp), parameter :: Mxx = 0.0_wp
  real(wp), parameter :: Mzz = 0.0_wp
  real(wp), parameter :: Mxz = 1.0_wp / sqrt(2.0_wp)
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
  call psv__set_medium(rho, lambda, mu, kfs, kob, dz)
  call psv__set_absorber(rho, lambda, mu)
  call psv__chk_stability(rho, lambda, mu)

  do n=1, nt
    call psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz, kfs, kob)

    call psv__stress_glut((n-1)*dt, isrc, ksrc, tb, tr, &
                          Mxx, Mzz, Mxz, Sxx, Szz, Sxz)

    call psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz, kfs, kob)
    
    call psv__one_way_abc(rho, lambda, mu, Sxx, Szz, Sxz, Vx, Vz)

    if (mod(n, ntdec)==0) then
      call psv__snapshot(n, M0 * UC * Vx, M0 * UC * Vz)
    end if
  end do

end program fdm_2dpsv
