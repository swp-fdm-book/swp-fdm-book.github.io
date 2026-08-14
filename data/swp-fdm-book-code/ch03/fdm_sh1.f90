program fdm_sh

  use m_sh
  implicit none

  integer,  parameter :: nx = 4000
  integer,  parameter :: nz = 4000
  integer,  parameter :: nt = 5000
  real(wp), parameter :: dx = 0.01_wp
  real(wp), parameter :: dz = 0.01_wp
  real(wp), parameter :: dt = 0.001_wp
  integer,  parameter :: ntdec = 1000
  integer,  parameter :: Lg = 30
  real(wp), allocatable :: rho(:,:), mu(:,:)
  real(wp), allocatable :: Vy(:,:)
  real(wp), allocatable :: Sxy(:,:), Syz(:,:)
  integer :: n
  !! --

  call sh__initialize(nx, nz, dx, dz, dt)
  call sh__array_allocation(rho, mu, Vy, Sxy, Syz)
  call sh__set_medium(rho, mu)
  call sh__init_cond(Lg, rho, Vy)

  do n=1, nt
    call sh__update_vel   (rho, Vy, Sxy, Syz)
    call sh__update_stress(mu,  Vy, Sxy, Syz)
    if (mod(n, ntdec)==0) then
      call sh__snapshot(n, Vy)
    end if
  end do

end program fdm_sh
