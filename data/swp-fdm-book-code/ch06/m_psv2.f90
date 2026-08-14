module m_psv

  use iso_fortran_env, only: real32, error_unit
  implicit none
  public

  integer,  parameter, public :: wp = real32
  integer,  private :: nx, nz
  real(wp), private :: dx, dz, dt
  real(wp), private :: r40x, r41x, r40z, r41z
  real(wp), private :: dtxz 
  integer,  private :: LL
  real(wp), private, allocatable :: C1(:), C2(:), C3(:)
  real(wp), private :: C0

contains

  !! --------------------------------------------------------------------- !!
  subroutine psv__initialize(nx0, nz0, dx0, dz0, dt0, tau_sigma)

    integer,  intent(in) :: nx0, nz0
    real(wp), intent(in):: dx0, dz0, dt0 
    real(wp), intent(in) :: tau_sigma(:)
    !! --
    integer :: l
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
 
    dtxz = dt / (dx * dz)

    LL = size(tau_sigma)
    allocate(C1(LL), C2(LL), C3(LL))
    C0 = 0.0_wp
    do l=1, LL
        C0 = C0 + dt / (2 * tau_sigma(l) + dt)
        C1(l) = 2 * tau_sigma(l) / (2 * tau_sigma(l) + dt)
        C2(l) = (2 * tau_sigma(l) - dt) / (2 * tau_sigma(l) + dt)
        C3(l) = 2 / (2 * tau_sigma(l) + dt) / real(LL)
    end do
    C0 = C0 / LL

  end subroutine psv__initialize

  !! --------------------------------------------------------------------- !!
  subroutine psv__array_allocation(rho, lambda, mu, tau_P, tau_S, &
                                   Vx, Vz, Sxx, Szz, Sxz, Rxx, Rzz, Rxz)
    
    real(wp), allocatable, intent(inout) :: rho(:,:)
    real(wp), allocatable, intent(inout) :: lambda(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: tau_P(:,:), tau_S(:,:)
    real(wp), allocatable, intent(inout) :: Vx(:,:), Vz(:,:)
    real(wp), allocatable, intent(inout) :: Sxx(:,:), Szz(:,:), Sxz(:,:)
    real(wp), allocatable, intent(inout) :: Rxx(:,:,:), Rzz(:,:,:), Rxz(:,:,:)
    !! ----

    allocate(      rho(nx+1,nz+1), source = 0.0_wp)
    allocate(   lambda(nx+1,nz+1), source = 0.0_wp)
    allocate(       mu(nx+1,nz+1), source = 0.0_wp)
    allocate(        tau_P(nx,nz), source = 0.0_wp)
    allocate(        tau_S(nx,nz), source = 0.0_wp)
    allocate( Vx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate( Vz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Szz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(       Rxx(LL,nx,nz), source = 0.0_wp)
    allocate(       Rzz(LL,nx,nz), source = 0.0_wp)
    allocate(       Rxz(LL,nx,nz), source = 0.0_wp)
   
  end subroutine psv__array_allocation

  !! --------------------------------------------------------------------- !!
  subroutine psv__set_medium(rho, lambda, mu, tau_P, tau_S, &
                             tau_sigma, f0, fa, fb)

    real(wp), intent(inout) :: rho(:,:)
    real(wp), allocatable, intent(inout) :: lambda(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: tau_P(:,:), tau_S(:,:)
    real(wp), intent(in) :: tau_sigma(:)
    real(wp), intent(in) :: f0
    real(wp), intent(in) :: fa, fb
    !! --
    real(wp) :: vp, vs, Qp, Qs
    integer  :: i, k
    real(wp) :: zeta0
    integer  :: LL 
    real(wp) :: Cp, Cs
    !! ----

    LL = size(tau_sigma)
    zeta0 = zeta(tau_sigma, fa, fb)

    do i=1, nx+1
      do k=1, nz+1
        rho(i,k) = 2.7
        vp = 5.0
        vs = vp / sqrt(3.0)
        if (i <= nx/2) then
            Qp = 10
            Qs = 10000
        else
            Qp = 10000
            Qs = 10
        end if

        tau_P(i,k) = LL * zeta0 / Qp
        tau_S(i,k) = LL * zeta0 / Qs
        Cp = (1 + tau_P(i,k)) / chi(tau_sigma, tau_P(i,k), f0)**2
        Cs = (1 + tau_S(i,k)) / chi(tau_sigma, tau_S(i,k), f0)**2
        mu    (i,k) = rho(i,k) * vs**2 * Cs
        lambda(i,k) = rho(i,k) * vp**2 * Cp - 2 * mu(i,k)
        
      end do
    end do
    
  end subroutine psv__set_medium

  !! --------------------------------------------------------------------- !!
  subroutine psv__chk_stability(rho, lambda, mu)

    real(wp), intent(in) :: rho(:,:), lambda(:,:), mu(:,:)
    !! --
    integer :: i, k
    real(wp) :: vmax, vp
    real(wp) :: dtmax
    !! ----

    vmax = 0.0
    do k=1, nz
      do i=1, nx
        vp = sqrt( (lambda(i,k) + 2*mu(i,k))/rho(i,k) )
        if( vp > vmax ) vmax = vp
      end do
    end do

    dtmax = 1.0_wp &
          / ( vmax * (9.0_wp/8.0_wp + 1.0_wp/24.0_wp) &
             * sqrt( 1.0_wp/dx**2 + 1.0_wp / dz**2 ))
    
    write(*,'(a,F8.4)') 'stability condition = ', dt / dtmax
    if ( dt > dtmax ) error stop "stability condition is violated"

  end subroutine psv__chk_stability

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), intent(in)    :: rho(nx+1,nz+1)
    real(wp), intent(inout) :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxz(-1:nx+2,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: dxSxx, dzSzz, dxSxz, dzSxz
    real(wp) :: rho_x, rho_z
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

        rho_x = (rho(i,k) + rho(i+1,k)) / 2.0
        rho_z = (rho(i,k) + rho(i,k+1)) / 2.0

        Vx(i,k) = Vx(i,k) + (dxSxx + dzSxz) / rho_x * dt 
        Vz(i,k) = Vz(i,k) + (dxSxz + dzSzz) / rho_z * dt 
      end do
    end do

  end subroutine psv__update_vel

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_stress(lambda, mu, tau_P, tau_S, &
                                Vx, Vz, Sxx, Szz, Sxz, Rxx, Rzz, Rxz)

    real(wp), intent(in)    :: lambda(nx+1,nz+1)
    real(wp), intent(in)    :: mu(nx+1,nz+1)
    real(wp), intent(in)    :: tau_P(nx,nz)
    real(wp), intent(in)    :: tau_S(nx,nz)
    real(wp), intent(in)    :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Rxx(LL,nx,nz)
    real(wp), intent(inout) :: Rzz(LL,nx,nz)
    real(wp), intent(inout) :: Rxz(LL,nx,nz)
    !! --
    integer :: i, k
    real(wp) :: dxVx, dzVx, dxVz, dzVz
    real(wp) :: mu_xz
    real(wp) :: Tp, Ts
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

        mu_xz = 4 * mu(i,k) * mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) / &
             ( mu(i,k)   * mu(i+1,k) * mu(i,k+1)   + &
               mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i+1,k) * mu(i+1,k+1) + epsilon(1.0_wp))
        
        Tp = tau_P(i,k) / (1.0_wp + tau_P(i,k))
        Ts = tau_S(i,k) / (1.0_wp + tau_S(i,k))

        Sxx(i,k) = Sxx(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k))  &
                 * (1.0 - Tp * C0) * (dxVx + dzVz) &
                 - 2 * mu(i,k) * (1.0_wp - Ts * C0) * dzVz) * dt &
                 + sum(C1(1:LL) * Rxx(1:LL,i,k)) * dt

        Szz(i,k) = Szz(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k))  &
                 * (1.0 - Tp * C0) * (dxVx + dzVz) &
                 - 2 * mu(i,k) * (1.0_wp - Ts * C0) * dxVx) * dt &
                 + sum(C1(1:LL) * Rzz(1:LL,i,k)) * dt

        Sxz(i,k) = Sxz(i,k) &
                 + mu_xz * ( 1.0_wp - Ts * C0) * (dxVz + dzVx) * dt &
                 + sum(C1(1:LL) * Rxz(1:LL,i,k)) * dt

        Rxx(1:LL,i,k) = C2(1:LL) * Rxx(1:LL,i,k) &
                      - C3(1:LL) * ( &
                      (lambda(i,k) + 2 * mu(i,k)) * Tp * (dxVx + dzVz) &
                                   - 2 * mu(i,k)  * Ts *         dzVz) * dt

        Rzz(1:LL,i,k) = C2(1:LL) * Rzz(1:LL,i,k) &
                      - C3(1:LL) * ( &
                      (lambda(i,k) + 2 * mu(i,k)) * Tp * (dxVx + dzVz) &
                                   - 2 * mu(i,k)  * Ts *         dxVx) * dt

        Rxz(1:LL,i,k) = C2(1:LL) * Rxz(1:LL,i,k) &
                      - C3(1:LL) * Ts * mu_xz * (dxVz + dzVx) * dt

      end do
    end do

  end subroutine psv__update_stress

  !! --------------------------------------------------------------------- !!
  subroutine psv__stress_glut(t, isrc, ksrc, tb, tr, Mxx, Mzz, Mxz, &
                              Sxx, Szz, Sxz)
    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: Mxx, Mzz, Mxz
    real(wp), intent(inout) :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxz(-1:nx+2,-1:nz+2)
    !! --
    real(wp) :: stf0

    stf0 = stf(t-tb, tr)

    Sxx(isrc  ,ksrc  ) = Sxx(isrc  ,ksrc  ) - Mxx * stf0 * dtxz
    Szz(isrc  ,ksrc  ) = Szz(isrc  ,ksrc  ) - Mzz * stf0 * dtxz
    Sxz(isrc  ,ksrc  ) = Sxz(isrc  ,ksrc  ) - Mxz * stf0 * dtxz / 4
    Sxz(isrc-1,ksrc  ) = Sxz(isrc-1,ksrc  ) - Mxz * stf0 * dtxz / 4
    Sxz(isrc  ,ksrc-1) = Sxz(isrc  ,ksrc-1) - Mxz * stf0 * dtxz / 4
    Sxz(isrc-1,ksrc-1) = Sxz(isrc-1,ksrc-1) - Mxz * stf0 * dtxz / 4

  end subroutine psv__stress_glut

  !! --------------------------------------------------------------------- !!
  subroutine psv__explosive_source(t, isrc, ksrc, tb, tr, rho, Vx, Vz)

    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: rho(1:nx+1,1:nz+1)
    real(wp), intent(inout) :: Vx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz(-1:nx+2,-1:nz+2)
    !! --
    real(wp) :: stf0
    real(wp) :: Cdt

    stf0 = stf(t-tb, tr)
    Cdt = stf0 / 2 * dt
    
    Vx(isrc  ,ksrc  ) = Vx(isrc  ,ksrc  ) + Cdt / rho(isrc  ,ksrc  ) 
    Vx(isrc-1,ksrc  ) = Vx(isrc-1,ksrc  ) - Cdt / rho(isrc-1,ksrc  ) 
    Vz(isrc  ,ksrc  ) = Vz(isrc  ,ksrc  ) + Cdt / rho(isrc  ,ksrc  ) 
    Vz(isrc  ,ksrc-1) = Vz(isrc  ,ksrc-1) - Cdt / rho(isrc  ,ksrc-1) 

  end subroutine psv__explosive_source
  
  !! --------------------------------------------------------------------- !!
  subroutine psv__torque_source(t, isrc, ksrc, tb, tr, rho, Vx, Vz)

    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: rho(1:nx+1,1:nz+1)
    real(wp), intent(inout) :: Vx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz(-1:nx+2,-1:nz+2)
    !! --
    real(wp) :: stf0
    real(wp) :: Cdt

    stf0 = stf(t-tb, tr)
    Cdt = stf0 / 4 * dt
    
    Vx(isrc-1,ksrc-1) = Vx(isrc-1,ksrc-1) - Cdt / rho(isrc-1,ksrc-1) 
    Vx(isrc  ,ksrc-1) = Vx(isrc  ,ksrc-1) - Cdt / rho(isrc  ,ksrc-1) 
    Vx(isrc-1,ksrc+1) = Vx(isrc-1,ksrc+1) + Cdt / rho(isrc-1,ksrc+1) 
    Vx(isrc  ,ksrc+1) = Vx(isrc  ,ksrc+1) + Cdt / rho(isrc  ,ksrc+1) 
    Vz(isrc-1,ksrc  ) = Vz(isrc-1,ksrc  ) + Cdt / rho(isrc-1,ksrc  ) 
    Vz(isrc-1,ksrc-1) = Vz(isrc-1,ksrc-1) + Cdt / rho(isrc-1,ksrc-1) 
    Vz(isrc+1,ksrc  ) = Vz(isrc+1,ksrc  ) - Cdt / rho(isrc+1,ksrc  ) 
    Vz(isrc+1,ksrc-1) = Vz(isrc+1,ksrc-1) - Cdt / rho(isrc+1,ksrc-1) 

  end subroutine psv__torque_source

  !! --------------------------------------------------------------------- !!
  function stf(t, tr)

    real(wp)             :: stf
    real(wp), intent(in) :: t
    real(wp), intent(in) :: tr
    !! --
    real(wp), parameter  :: pi = atan(1.0_wp) * 4
    !! ----

    if(0 <= t .and. t <= tr) then 
        stf = 3 * pi / (4 * tr) * sin(pi * t / tr)**3
    else 
        stf = 0.0_wp
    end if

  end function stf    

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

  !! --------------------------------------------------------------------- !!
  function chi(tau_sigma, tau, f)

    real(wp)             :: chi
    real(wp), intent(in) :: tau_sigma(:)
    real(wp), intent(in) :: tau
    real(wp), intent(in) :: f
    !! --
    complex(wp), parameter :: iz = (0.0_wp, 1.0_wp)
    real(wp),    parameter :: pi = atan(1.0_wp) * 4 
    real(wp) :: omega
    integer  :: LL, l
    complex(wp) :: wk
    !! ----

    LL = size(tau_sigma)

    wk = (0.0_wp, 0.0_wp)
    omega = 2 * pi * f
    do l=1, LL
      wk = wk + ( 1.0_wp - iz * omega * tau_sigma(l) * ( 1.0_wp + tau )) &
              / ( 1.0_wp - iz * omega * tau_sigma(l) )
    end do
    wk = (wk / LL)**(-0.5)
    chi = 1.0_wp / (real(wk))

  end function chi

  !! --------------------------------------------------------------------- !!
  function zeta(tau_sigma, fa, fb)

    real(wp) :: zeta 
    real(wp), intent(in) :: tau_sigma(:)
    real(wp), intent(in) :: fa, fb
    real(wp),    parameter :: pi = atan(1.0_wp) * 4 
    real(wp) :: omega_a, omega_b
    real(wp) :: I0, I1, I2
    integer :: LL
    integer :: l, k 
    real(wp) :: wk1_a, wk2_a, wk1_b, wk2_b
    !! ----

    LL = size(tau_sigma)

    omega_a = 2 * pi * fa
    omega_b = 2 * pi * fb

    I0 = 0.0_wp
    I1 = 0.0_wp
    do l=1, LL
      wk1_a = omega_a * tau_sigma(l)
      wk1_b = omega_b * tau_sigma(l)
      wk2_a = 1.0 + wk1_a**2
      wk2_b = 1.0 + wk1_b**2

      I0 = I0 + ( log(wk2_b) - log(wk2_a) ) / (2 * tau_sigma(l))
      
      I1 = I1 + ( (atan(wk1_b) - wk1_b/wk2_b) &
                - (atan(wk1_a) - wk1_b/wk2_a) ) / (2 * tau_sigma(l))
    end do

    I2 = 0.0_wp
    do l=1, LL-1
      do k=l+1, LL
        I2 = I2 &
           + ( ( atan(omega_b * tau_sigma(l)) / tau_sigma(l) &
               - atan(omega_b * tau_sigma(k)) / tau_sigma(k) ) &
             - ( atan(omega_a * tau_sigma(l)) / tau_sigma(l) &
               - atan(omega_a * tau_sigma(k)) / tau_sigma(k) ) ) &
             * ( tau_sigma(l) * tau_sigma(k) ) &
             / ( tau_sigma(k)**2 - tau_sigma(l)**2 )
      end do
    end do

    zeta = I0 / (I1 + 2 * I2)

  end function zeta

  !! --------------------------------------------------------------------- !!
  subroutine psv__set_relaxation_time(tau_sigma, fa, fb) 

    real(wp), intent(inout) :: tau_sigma(:)
    real(wp), intent(in) :: fa, fb
    !! --
    integer :: LL
    integer :: i
    real :: fl
    real, parameter :: pi = atan(1.0_wp) * 4
    !! ----

    LL = size(tau_sigma)
    do i=1, LL
      fl = fa * (fb / fa) ** (real(i-1)/real(LL-1))
      tau_sigma(i) = 1.0 / (2 * pi * fl)
    end do

  end subroutine psv__set_relaxation_time

end module m_psv