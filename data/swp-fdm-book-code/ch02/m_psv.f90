module m_psv

  use iso_fortran_env, only: real32, error_unit
  implicit none
  public

  integer,  parameter, public :: wp = real32
  integer,  private :: nx, nz
  real(wp), private :: dx, dz, dt
  real(wp), private :: r40x, r41x, r40z, r41z

contains

  !! --------------------------------------------------------------------- !!
  subroutine psv__initialize(nx0, nz0, dx0, dz0, dt0)

    integer,  intent(in) :: nx0, nz0
    real(wp), intent(in):: dx0, dz0, dt0 
    !! ----

    nx = nx0
    nz = nz0 
    dx = dx0
    dz = dz0
    dt = dt0

    r40x = 9.0_wp /  8.0_wp / dx
    r41x = 1.0_wp / 24.0_wp / dx
    r40z = 9.0_wp /  8.0_wp / dz
    r41z = 1.0_wp / 24.0_wp / dz        
 
  end subroutine psv__initialize

  !! --------------------------------------------------------------------- !!
  subroutine psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), allocatable, intent(inout) :: rho(:,:), lambda(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: Vx(:,:), Vz(:,:)
    real(wp), allocatable, intent(inout) :: Sxx(:,:), Szz(:,:), Sxz(:,:)
    !! ----

    allocate(          rho(nx,nz), source = 0.0_wp)
    allocate(       lambda(nx,nz), source = 0.0_wp)
    allocate(           mu(nx,nz), source = 0.0_wp)
    allocate( Vx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate( Vz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Szz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxz(-1:nx+2,-1:nz+2), source = 0.0_wp)
   
  end subroutine psv__array_allocation

  !! --------------------------------------------------------------------- !!
  subroutine psv__set_medium(rho, lambda, mu)

    real(wp), intent(inout) :: rho(:,:), lambda(:,:), mu(:,:)
    !! --
    real(wp) :: vp, vs
    !! ----

    rho(:,:)    = 2.7
    vp          = 5.0
    vs          = vp / sqrt(3.0)               
    mu(:,:)     = rho(:,:) * vs * vs           
    lambda(:,:) = rho(:,:) * vp * vp - 2 * mu 

  end subroutine psv__set_medium

  !! --------------------------------------------------------------------- !!
  subroutine psv__init_cond(Lg, rho, Vx, Vz)

    integer,  intent(in)    :: Lg
    real(wp), intent(in)    :: rho(nx,nz)
    real(wp), intent(inout) :: Vx(-1:nx+2,-1:nz+2), Vz(-1:nx+2,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: fx
    real(wp), parameter :: pi = atan(1.0_wp) * 4
    !! ----

    do k=nz/2-Lg, nz/2+Lg
      do i=nx/2-Lg, nx/2+Lg

        fx = cos( pi / (2.0 * Lg) * (i - nx / 2) )**2 &
           * cos( pi / (2.0 * Lg) * (k - nz / 2) )**2 &
           / (Lg**2 * dx * dz)

        Vx(i,k) = fx / rho(i,k) * dt
        Vz(i,k) = 0.0_wp
      end do
    end do    

  end subroutine psv__init_cond

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), intent(in)    :: rho(nx,nz)
    real(wp), intent(inout) :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxz(-1:nx+2,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: dxSxx, dzSzz, dxSxz, dzSxz
    !! ----

    do k = 1, nz
      do i = 1, nx

        dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r40x &
              - (Sxx(i+2,k  ) - Sxx(i-1,k  )) * r41x
        dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r40x &
              - (Sxz(i+1,k  ) - Sxz(i-2,k  )) * r41x
        dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r40z &
              - (Szz(i  ,k+2) - Szz(i  ,k-1)) * r41z
        dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r40z &
              - (Sxz(i  ,k+1) - Sxz(i  ,k-2)) * r41z

        Vx(i,k) = Vx(i,k) + (dxSxx + dzSxz) / rho(i,k) * dt 
        Vz(i,k) = Vz(i,k) + (dxSxz + dzSzz) / rho(i,k) * dt 

      end do
    end do

  end subroutine psv__update_vel

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)

    real(wp), intent(in)    :: lambda(nx,nz)
    real(wp), intent(in)    :: mu(nx,nz)
    real(wp), intent(in)    :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxz(-1:nx+2,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: dxVx, dzVx, dxVz, dzVz
    !! ----

    do k = 1, nz
      do i = 1, nx

        dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r40x &
             - (Vx(i+1,k  ) - Vx(i-2,k  )) * r41x
        dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r40x &
             - (Vz(i+2,k  ) - Vz(i-1,k  )) * r41x
        dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r40z &
             - (Vx(i  ,k+2) - Vx(i  ,k-1)) * r41z
        dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r40z &
             - (Vz(i  ,k+1) - Vz(i  ,k-2)) * r41z

        Sxx(i,k) = Sxx(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dxVx &
                 + lambda(i,k) * dzVz) * dt
        Szz(i,k) = Szz(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dzVz &
                 + lambda(i,k) * dxVx) * dt
        Sxz(i,k) = Sxz(i,k) + mu(i,k) * (dxVz + dzVx) * dt

      end do
    end do

  end subroutine psv__update_stress

  !! --------------------------------------------------------------------- !!
  subroutine psv__snapshot(n, Vx, Vz)

    integer,  intent(in) :: n
    real(wp), intent(in) :: Vx(-1:nx+2,-1:nz+2)
    real(wp), intent(in) :: Vz(-1:nx+2,-1:nz+2)
    !! --
    integer :: io
    real(wp) :: dxVx, dxVz, dzVx, dzVz
    real(wp) :: div, rot
    character(80) :: fn_out
    integer :: i, k
    !! ----

    write(fn_out,'(A,I4.4,A)') 'psv.', n, '.out'
    open(newunit=io, file=fn_out, action='write', status='unknown')

    do k=1, nz
      do i=1, nx
        dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) / dx
        dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) / dx
        dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) / dz
        dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) / dz      
        div = dxVx + dzVz
        rot = dzVx - dxVz
        write(io,'(2F9.3,4ES12.3E3)') &
             (i-1)*dx, (k-1)*dz, Vx(i,k), Vz(i,k), div, rot
      end do
      write(io,*) 
    end do
    close(io)

  end subroutine psv__snapshot

end module m_psv