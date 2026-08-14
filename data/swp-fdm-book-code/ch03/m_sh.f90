module m_sh

  use iso_fortran_env, only: real32, error_unit
  implicit none
  public

  integer,  parameter, public :: wp = real32
  integer,  private :: nx, nz
  real(wp), private :: dx, dz, dt
  real(wp), private :: r20x, r20z

contains

  !! --------------------------------------------------------------------- !!
  subroutine sh__initialize(nx0, nz0, dx0, dz0, dt0)

    integer,  intent(in) :: nx0, nz0
    real(wp), intent(in):: dx0, dz0, dt0 
    !! ----

    nx = nx0
    nz = nz0 
    dx = dx0
    dz = dz0
    dt = dt0

    r20x = 1.0_wp / dx
    r20z = 1.0_wp / dz
 
  end subroutine sh__initialize

  !! --------------------------------------------------------------------- !!
  subroutine sh__array_allocation(rho, mu, Vy, Sxy, Syz)
    
    real(wp), allocatable, intent(inout) :: rho(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: Vy(:,:)
    real(wp), allocatable, intent(inout) :: Sxy(:,:), Syz(:,:)
    !! ----

    allocate(        rho(nx,nz), source = 0.0_wp)
    allocate(         mu(nx,nz), source = 0.0_wp)
    allocate( Vy(0:nx+1,0:nz+1), source = 0.0_wp)
    allocate(Sxy(0:nx+1,0:nz+1), source = 0.0_wp)
    allocate(Syz(0:nx+1,0:nz+1), source = 0.0_wp)
   
  end subroutine sh__array_allocation

  !! --------------------------------------------------------------------- !!
  subroutine sh__set_medium(rho, mu)

    real(wp), intent(inout) :: rho(nx,nz), mu(nx,nz)
    !! --
    real(wp) :: vs
    !! ----

    rho(:,:)    = 2.7                          ! [g/cm^3]
    vs          = 3.0                          ! [km/s]          
    mu(:,:)     = rho(:,:) * vs * vs           

  end subroutine sh__set_medium

  !! --------------------------------------------------------------------- !!
  subroutine sh__dispersion(rho, mu)

    real(wp), intent(in) :: rho(nx,nz), mu(nx,nz)
    !! --
    real(wp) :: dtmax, L
    real(wp) :: vsmax, vs, wvlength
    integer :: i, k
    character(80) :: msg
    !! ----

    !! maximum velocity
    vsmax = -1.0
    do k=1, nz
      do i=1, nx
        vs = sqrt((mu(k,i)) / rho(k,i))
        if (vsmax < vs) vsmax = vs
      end do
    end do

    dtmax = 1.0_wp / (vsmax * sqrt(r20x**2 + r20z**2))
        
    if ( dt >= dtmax ) then
      write(msg,'(A,F8.4,A)') &
            "stability condition is violated. dtmax = ", dtmax, " s."
      error stop msg
    end if

    wvlength = 25 * dx
    L = wvlength / min(dx, dz)
    write(error_unit, '(A, F10.3)') "stability condition: ", dt / dtmax
    write(error_unit, '(A, F10.3)') "wavelength condition: ", L

  end subroutine sh__dispersion

  !! --------------------------------------------------------------------- !!
  subroutine sh__init_cond(Lg, rho, Vy)

    integer,  intent(in)    :: Lg
    real(wp), intent(in)    :: rho(nx,nz)
    real(wp), intent(inout) :: Vy(0:nx+1,0:nz+1)
    !! --
    integer :: i, k
    real(wp) :: fy
    real(wp), parameter :: pi = atan(1.0_wp) * 4
    !! ----

    do k=nz/2-Lg, nz/2+Lg
      do i=nx/2-Lg, nx/2+Lg
        fy = cos( pi / (2.0 * Lg) * (i - nx / 2) )**2 &
           * cos( pi / (2.0 * Lg) * (k - nz / 2) )**2 &
           / (Lg**2 * dx * dz)
        Vy(i,k) = fy / rho(i,k) * dt
      end do
    end do    

  end subroutine sh__init_cond

  !! --------------------------------------------------------------------- !!
  subroutine sh__update_vel(rho, Vy, Sxy, Syz)
    
    real(wp), intent(in)    :: rho(nx,nz)
    real(wp), intent(inout) :: Vy (0:nx+1,0:nz+1)
    real(wp), intent(inout) :: Sxy(0:nx+1,0:nz+1)
    real(wp), intent(inout) :: Syz(0:nx+1,0:nz+1)
    !! --
    integer :: i, k
    real(wp) :: dxSxy, dzSyz
    !! ----

    !$omp parallel do private(i,k, dxSxy,dzSyz)
    do k = 1, nz
      do i = 1, nx
        !! 空間差分
        dxSxy = (Sxy(i,  k  ) - Sxy(i-1,k  )) * r20x
        dzSyz = (Syz(i  ,k  ) - Syz(i  ,k-1)) * r20z

        !! 運動方程式の時間発展
        Vy(i,k) = Vy(i,k) + (dxSxy + dzSyz) / rho(i,k) * dt 
      end do
    end do
    !$omp end parallel do

  end subroutine sh__update_vel

  !! --------------------------------------------------------------------- !!
  subroutine sh__update_stress(mu, Vy, Sxy, Syz)

    real(wp), intent(in)  :: mu(nx,nz)
    real(wp), intent(in)  :: Vy (0:nx+1,0:nz+1)
    real(wp), intent(out) :: Sxy(0:nx+1,0:nz+1)
    real(wp), intent(out) :: Syz(0:nx+1,0:nz+1)
    !! --
    integer :: i, k
    real(wp) :: dxVy, dzVy
    !! ----

    !$omp parallel do private(i,k,dxVy,dzVy)
    do k = 1, nz
      do i = 1, nx
        !! 空間差分
        dxVy = (Vy(i+1,k  ) - Vy(i  ,k  )) * r20x
        dzVy = (Vy(i  ,k+1) - Vy(i  ,k  )) * r20x

        !! 構成関係式の時間発展
        Sxy(i,k) = Sxy(i,k) + mu(i,k) * dxVy * dt
        Syz(i,k) = Syz(i,k) + mu(i,k) * dzVy * dt
      end do
    end do
    !$omp end parallel do

  end subroutine sh__update_stress

  !! --------------------------------------------------------------------- !!
  subroutine sh__snapshot(n, Vy)

    integer :: n
    real(wp), intent(in) :: Vy(0:nx+1,0:nz+1)
    !! --
    integer :: io
    character(80) :: fn_out
    integer :: i, k
    !! ----

    write(fn_out,'(A,I4.4,A)') 'sh.', n, '.out'
    open(newunit=io, file=fn_out, action='write', status='unknown')

    do k=1, nz
      do i=1, nx

        write(io,'(2F9.3,ES12.3E3)') &
             (i-1)*dx, (k-1)*dz, Vy(i,k)
      end do
      write(io,*) 
    end do
    close(io)

  end subroutine sh__snapshot

end module m_sh
