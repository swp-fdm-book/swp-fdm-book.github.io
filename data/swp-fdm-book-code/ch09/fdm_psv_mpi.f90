program fdm_2dpsv

  use m_psv
  implicit none

  integer,  parameter :: nx = 2100
  integer,  parameter :: nz = 2100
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
  real(wp), parameter :: tr = 4.0_wp
  real(wp), parameter :: UC = 1e-12
  real(wp), allocatable :: rho(:,:), lambda(:,:), mu(:,:)
  real(wp), allocatable :: Vx(:,:), Vz(:,:)
  real(wp), allocatable :: Sxx(:,:), Szz(:,:), Sxz(:,:)
  integer :: n, ierr
  !! --

  call mpi_init(ierr)
  call psv__initialize(nx, nz, dx, dz, dt)
  call psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
  call psv__set_medium(rho, lambda, mu)
  call psv__chk_stability(rho, lambda, mu)

  do n=1, nt
    call psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    call psv__stress_glut((n-1)*dt, isrc, ksrc, tb, tr, &
                          Mxx, Mzz, Mxz, Sxx, Szz, Sxz)
    call psv__comm_stress(Sxx, Sxz)
    call psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    call psv__comm_vel(Vx, Vz)
    
    if (mod(n, ntdec)==0) then
      call psv__snapshot(n, M0 * UC * Vx, M0 * UC * Vz)
    end if
  end do
  call mpi_finalize(ierr)

end program fdm_2dpsv
