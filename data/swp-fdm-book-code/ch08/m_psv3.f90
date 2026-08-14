module m_psv

  use iso_fortran_env, only: real32, error_unit
  implicit none
  public

  integer,  parameter, public :: wp = real32
  integer,  private :: nx, nz
  real(wp), private :: dx, dz, dt
  real(wp), private :: r40x, r41x, r40z, r41z
  real(wp), private :: r20x, r20z
  real(wp), private :: dtxz 
  integer,  private, parameter   :: na = 20
  real(wp), private, allocatable :: Txx(:,:), Tzz(:,:), Txz(:,:)
  real(wp), private, allocatable :: Wx(:,:),  Wz(:,:)
  real(wp), private, allocatable :: Ax1(:), Ax2(:), Az1(:), Az2(:)
  real(wp), private, allocatable :: Bx1(:), Bx2(:), Bz1(:), Bz2(:)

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
    r20x = 1.0 / dx
    r20z = 1.0 / dz

    dtxz = dt / (dx * dz)

  end subroutine psv__initialize

  !! --------------------------------------------------------------------- !!
  subroutine psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), allocatable, intent(inout) :: rho(:,:), lambda(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: Vx(:,:), Vz(:,:)
    real(wp), allocatable, intent(inout) :: Sxx(:,:), Szz(:,:), Sxz(:,:)
    !! ----

    allocate(      rho(nx+1,nz+1), source = 0.0_wp)
    allocate(   lambda(nx+1,nz+1), source = 0.0_wp)
    allocate(       mu(nx+1,nz+1), source = 0.0_wp)
    allocate( Vx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate( Vz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxx(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Szz(-1:nx+2,-1:nz+2), source = 0.0_wp)
    allocate(Sxz(-1:nx+2,-1:nz+2), source = 0.0_wp)
   
  end subroutine psv__array_allocation

  !! --------------------------------------------------------------------- !!
  subroutine psv__set_absorber(rho, lambda, mu)

    real(wp), intent(in)    :: rho   (nx+1,nz+1)
    real(wp), intent(in)    :: lambda(nx+1,nz+1)
    real(wp), intent(in)    :: mu    (nx+1,nz+1)

    integer :: i
    real(wp) :: V
    real(wp), parameter :: R0 = 0.001_wp
    real(wp) :: dx0, dz0, dx1, dz1, d2x, dz2
    !! ----

    allocate(Txx(nx,nz), source = 0.0_wp)
    allocate(Tzz(nx,nz), source = 0.0_wp)
    allocate(Txz(nx,nz), source = 0.0_wp)
    allocate(Wx (nx,nz), source = 0.0_wp)
    allocate(Wz (nx,nz), source = 0.0_wp)
    allocate(Ax1(nx),    source = 1.0_wp)
    allocate(Ax2(nx),    source = 1.0_wp)
    allocate(Az1(nx),    source = 1.0_wp)
    allocate(Az2(nx),    source = 1.0_wp)
    allocate(Bx1(nz),    source = 1.0_wp)
    allocate(Bx2(nz),    source = 1.0_wp)
    allocate(Bz1(nz),    source = 1.0_wp)
    allocate(Bz2(nz),    source = 1.0_wp)

    V = maxval(sqrt( (lambda(:,:) + 2 * mu(:,:)) / rho(:,:) ))
    dx0 = - (1 + 2) * V / ( 2 * na * dx) * log(R0)
    dz0 = - (1 + 2) * V / ( 2 * na * dz) * log(R0)
    do i=1, na
      dx1 = dx0 * (real(na-i+1  )/real(na))**2
      d2x = dx0 * (real(na-i+0.5)/real(na))**2
      dz1 = dz0 * (real(na-i+1  )/real(na))**2
      dz2 = dz0 * (real(na-i+0.5)/real(na))**2
      Ax1(i) = (1.0_wp - dx1 * dt / 2) / (1.0_wp + dx1 * dt / 2)
      Ax2(i) = (1.0_wp - d2x * dt / 2) / (1.0_wp + d2x * dt / 2)
      Bx1(i) =  1.0_wp                 / (1.0_wp + dx1 * dt / 2)
      Bx2(i) =  1.0_wp                 / (1.0_wp + d2x * dt / 2)
      Az1(i) = (1.0_wp - dz1 * dt / 2) / (1.0_wp + dz1 * dt / 2)
      Az2(i) = (1.0_wp - dz2 * dt / 2) / (1.0_wp + dz2 * dt / 2)
      Bz1(i) =  1.0_wp                 / (1.0_wp + dz1 * dt / 2)
      Bz2(i) =  1.0_wp                 / (1.0_wp + dz2 * dt / 2)
      Ax1(nx-i+1) = Ax2(i)
      Ax2(nx-i+1) = Ax1(i)
      Bx1(nx-i+1) = Bx2(i)
      Bx2(nx-i+1) = Bx1(i)
      Az1(nz-i+1) = Az2(i)
      Az2(nz-i+1) = Az1(i)
      Bz1(nz-i+1) = Bz2(i)
      Bz2(nz-i+1) = Bz1(i)
    end do

  end subroutine psv__set_absorber
  !! --------------------------------------------------------------------- !!
  subroutine psv__set_medium(rho, lambda, mu, kfs, kob, dz)

    real(wp), intent(inout) :: rho(:,:), lambda(:,:), mu(:,:)
    integer,  intent(in) :: kfs, kob
    real(wp), intent(in) :: dz
    !! --
    real(wp) :: vp, vs
    integer :: k
    !! ----

    do k=1, kfs
      rho(:,k)    = 0.001  ! 0.0 にはしない
      mu(:,k)     = 0.0
      lambda(:,k) = 0.0
    end do

    do k=kfs+1, kob
      rho(:,k) = 1.0
      mu(:,k) = 0.0
      lambda(:,k) = 1.0 * 1.5 * 1.5
    end do

    do k=kob+1, nz+1
      vs = 3.0 + (k-kfs-1) * dz / 30.0
      vp = vs * sqrt(3.0)
      rho(:,k) = 2.7
      mu(:,k)     = rho(:,k) * vs * vs           
      lambda(:,k) = rho(:,k) * vp * vp - 2 * mu(:,k)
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
  !! 1D velocity model by Kubo et al. (2002)
  subroutine vmodel(z, vp, vs, rho)
    
    real(wp), intent(in) :: z
    real(wp), intent(out) :: vp, vs, rho

    if      ( z <   0.0 ) then; vp = 0.00; vs = 0.00; rho = 0.001
    else if ( z <   3.0 ) then; vp = 5.55; vs = 3.14; rho = 2.3
    else if ( z <  18.0 ) then; vp = 6.00; vs = 3.55; rho = 2.4
    else if ( z <  33.0 ) then; vp = 6.70; vs = 3.83; rho = 2.8
    else if ( z < 100.0 ) then; vp = 7.80; vs = 4.46; rho = 3.2
    else;                       vp = 8.40; vs = 4.57; rho = 3.3
    end if 

  end subroutine vmodel

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz, kfs, kob)
    
    real(wp), intent(in)    :: rho(nx+1,nz+1)
    real(wp), intent(inout) :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxz(-1:nx+2,-1:nz+2)
    integer,  intent(in)    :: kfs, kob
    !! --
    integer :: i, k
    real(wp) :: dxSxx, dzSzz, dxSxz, dzSxz
    real(wp) :: rho_x, rho_z
    !! ----

    do k = 2, nz-1
      do i = 2, nx-1

        if( i == 2 .or. i==nx-1 ) then
          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r20x
          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r20x
        else
          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r40x &
                - (Sxz(i+1,k  ) - Sxz(i-2,k  )) * r41x
          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r40x &
                - (Sxx(i+2,k  ) - Sxx(i-1,k  )) * r41x
        end if

        if( k == 2 .or. k==nz-1 ) then
          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r20z 
          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r20z
        else if ( kfs - 1 <= k .and. k <= kfs + 1 ) then
          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r20z 
          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r20z
          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r20x
          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r20x
        else if ( kob - 1 <= k .and. k <= kob + 1 ) then
          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r20z 
          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r20z
          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r20x
          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r20x
        else
          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r40z &
                - (Sxz(i  ,k+1) - Sxz(i  ,k-2)) * r41z
          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r40z &
                - (Szz(i  ,k+2) - Szz(i  ,k-1)) * r41z
        end if

        rho_x = (rho(i,k) + rho(i+1,k)) / 2.0
        rho_z = (rho(i,k) + rho(i,k+1)) / 2.0

        Vx(i,k) = Vx(i,k) + (dxSxx + dzSxz) / rho_x * dt 
        Vz(i,k) = Vz(i,k) + (dxSxz + dzSzz) / rho_z * dt 
      end do
    end do

  end subroutine psv__update_vel

  !! --------------------------------------------------------------------- !!
  subroutine psv__one_way_abc(rho, lambda, mu, Sxx, Szz, Sxz, Vx, Vz)

    real(wp), intent(in)    :: rho(nx+1,nz+1)
    real(wp), intent(in)    :: lambda(nx+1,nz+1)
    real(wp), intent(in)    :: mu(nx+1,nz+1)
    real(wp), intent(in)    :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Sxz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Vz (-1:nx+2,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: vp1, vp2, vs1, vs2
    !! ----

    do k=1, nz

      vp1 = sqrt( (lambda(1 ,k) + 2 * mu(1 ,k)) / rho(1 ,k) )
      vp2 = sqrt( (lambda(nx,k) + 2 * mu(nx,k)) / rho(nx,k) )
      vs1 = sqrt( mu(1 ,k) / rho(1 ,k) )
      vs2 = sqrt( mu(nx,k) / rho(nx,k) )

      Vx(1, k) = - (vp1 * dt - dx) / (vp1 * dt + dx ) * Vx(1 ,k)  &
                   + 2 * vp1 * dt  / (vp1 * dt + dx ) * Vx(2, k) &
                 - ( Sxx(3,k) - Sxx(2,k) ) / dx / rho(2,k) * dt
      Vz(1, k) = - (vs1 * dt - dx) / (vs1 * dt + dx ) * Vz(1 ,k) &
                   + 2 * vs1 * dt  / (vs1 * dt + dx ) * Vz(2, k) &
                 - ( Sxz(2,k) - Sxz(1,k) ) / dx / rho(2,k) * dt

      Vx(nx,k) = - (vp2 * dt - dx) / (vp2 * dt + dx ) * Vx(nx   ,k) &
                   + 2 * vp2 * dt  / (vp2 * dt + dx ) * Vx(nx-1, k) &
                 - ( Sxx(nx,k) - Sxx(nx-1,k) ) / dx / rho(nx,k) * dt
      Vz(nx,k) = - (vs2 * dt - dx) / (vs2 * dt + dx ) * Vz(nx   ,k) &
                   + 2 * vs2 * dt  / (vs2 * dt + dx ) * Vz(nx-1, k) &
                 - ( Sxz(nx-1,k) - Sxz(nx-2,k) ) / dx / rho(nx-1,k) * dt

    end do

    do i=2, nx-1

      vp1 = sqrt( (lambda(i ,1) + 2 * mu(i, 1)) / rho(i,1) )
      vp2 = sqrt( (lambda(i,nz) + 2 * mu(i,nz)) / rho(i,nz) )
      vs1 = sqrt( mu(i,1) / rho(i,1) )
      vs2 = sqrt( mu(i,nz) / rho(i,nz) )

      Vx(i,1)  = - (vs1 * dt - dz) / (vs1 * dt + dz ) * Vx(i,1)  &
                   + 2 * vs1 * dt  / (vs1 * dt + dz ) * Vx(i,2) &
                  - ( Sxz(i,2) - Sxz(i,1) ) / dz / rho(i,1) * dt
      Vz(i,1)  = - (vp1 * dt - dz) / (vp1 * dt + dz ) * Vz(i,1) &
                   + 2 * vp1 * dt  / (vp1 * dt + dz ) * Vz(i,2) &
                  - ( Szz(i,3) - Szz(i,2) ) / dz / rho(i,1) * dt
      Vx(i,nz) = - (vs2 * dt - dz) / (vs2 * dt + dz ) * Vx(i,nz)  &
                   + 2 * vs2 * dt  / (vs2 * dt + dz ) * Vx(i,nz-1) &
                  - ( Sxz(i,nz-1) - Sxz(i,nz-2) ) / dz / rho(i,nz) * dt
      Vz(i,nz) = - (vp2 * dt - dz) / (vp2 * dt + dz ) * Vz(i,nz) &
                   + 2 * vp2 * dt  / (vp2 * dt + dz ) * Vz(i,nz-1) &
                 - ( Szz(i,nz) - Szz(i,nz-1) ) / dz / rho(i,nz) * dt

    end do

  end subroutine psv__one_way_abc

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz, kfs, kob)

    real(wp), intent(in)    :: lambda(nx+1,nz+1)
    real(wp), intent(in)    :: mu(nx+1,nz+1)
    real(wp), intent(in)    :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxz(-1:nx+2,-1:nz+2)
    integer, intent(in) :: kfs, kob
    !! --
    integer :: i, k
    real(wp) :: dxVx, dzVx, dxVz, dzVz
    real(wp) :: mu_xz
    !! ----

    do k = 1, nz
      do i = 1, nx

        if( i <= 2 .or. nx-1 <= i ) then
          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r20x
          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r20x
        else
          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r40x &
               - (Vx(i+1,k  ) - Vx(i-2,k  )) * r41x
          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r40x &
               - (Vz(i+2,k  ) - Vz(i-1,k  )) * r41x
        end if
    
        if( k <= 2 .or. nz-1 <= k ) then
          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r20z
          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r20z
        else if ( kfs - 1 <= k .and. k <= kfs + 1 ) then
          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r20z
          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r20z
          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r20x
          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r20x
        else if ( kob - 1 <= k .and. k <= kob + 1 ) then
          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r20z
          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r20z
          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r20x
          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r20x
        else
          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r40z &
               - (Vx(i  ,k+2) - Vx(i  ,k-1)) * r41z
          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r40z &
               - (Vz(i  ,k+1) - Vz(i  ,k-2)) * r41z            
        end if

        mu_xz = 4 * mu(i,k) * mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) / &
             ( mu(i,k)   * mu(i+1,k) * mu(i,k+1)   + &
               mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i+1,k) * mu(i+1,k+1) + epsilon(1.0_wp))

        Sxx(i,k) = Sxx(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dxVx &
                 + lambda(i,k) * dzVz) * dt
        Szz(i,k) = Szz(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dzVz &
                 + lambda(i,k) * dxVx) * dt
        Sxz(i,k) = Sxz(i,k) + mu_xz * (dxVz + dzVx) * dt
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

  subroutine psv__pml_update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)

    real(wp), intent(in)    :: lambda(nx+1,nz+1)
    real(wp), intent(in)    :: mu(nx+1,nz+1)
    real(wp), intent(in)    :: Vx (-1:nx+2,-1:nz+2)
    real(wp), intent(in)    :: Vz (-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxx(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Szz(-1:nx+2,-1:nz+2)
    real(wp), intent(inout) :: Sxz(-1:nx+2,-1:nz+2)
    integer :: i, k
    real(wp) :: dxVx, dxVz, dzVx, dzVz
    real(wp) :: mu_xz
    !! ----

    do k=1, nz
      do i=1, nx

        if( na < i .and. i < nx-na+1 .and. &
            na < k .and. k < nz-na+1       ) cycle

!        if( i <= 2 .or. nx-1 <= i ) then
          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r20x
          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r20x
!        else
!          dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r40x &
!               - (Vx(i+1,k  ) - Vx(i-2,k  )) * r41x
!          dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r40x &
!               - (Vz(i+2,k  ) - Vz(i-1,k  )) * r41x
!        end if
    
!        if( k <= 2 .or. nz-1 <= k ) then
          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r20z
          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r20z
!        else
!          dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r40z &
!               - (Vx(i  ,k+2) - Vx(i  ,k-1)) * r41z
!          dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r40z &
!               - (Vz(i  ,k+1) - Vz(i  ,k-2)) * r41z            
!        end if

        mu_xz = 4 * mu(i,k)   * mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) / &
                  ( mu(i,k)   * mu(i+1,k) * mu(i,k+1)   + &
                    mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) + &
                    mu(i,k)   * mu(i,k+1) * mu(i+1,k+1) + &
                    mu(i,k)   * mu(i+1,k) * mu(i+1,k+1) + epsilon(1.0_wp))
  
        Sxx(i,k) = Az1(k) * Sxx(i,k) & 
                 + 2 * (Bx1(i) - Bz1(k)) * Txx(i,k) & 
                 + ((lambda(i,k) + 2*mu(i,k)) * Bx1(i) * dxVx &
                   + lambda(i,k)              * Bz1(k) * dzVz) * dt
  
        Szz(i,k) = Az1(k) * Szz(i,k) &
                 + 2 * (Bx1(i) - Bz1(k)) * Tzz(i,k) & 
                 + (  lambda(i,k)              * Bx1(i) * dxVx &
                   + (lambda(i,k) + 2*mu(i,k)) * Bz1(k) * dzVz ) * dt
   
        Sxz(i,k) = Az2(k) * Sxz(i,k) &
                 + 2 * ( Bx2(i) - Bz2(k) ) * Txz(i,k) &
                 + mu_xz * ( Bx2(i) * dxVz + Bz2(k) * dzVx ) * dt
  
        Txx(i,k) = Ax1(i) * Txx(i,k) &
                 + (lambda(i,k) + 2 * mu(i,k)) * Bx1(i) * dxVx * dt
  
        Tzz(i,k) = Ax1(i) * Tzz(i,k) &
                 + lambda(i,k) * Bx1(i) * dxVx * dt
          
        Txz(i,k) = Ax2(i) * Txz(i,k) + mu_xz * Bx2(i) * dxVz * dt
  
      end do
    end do

  end subroutine psv__pml_update_stress

  !! --------------------------------------------------------------------- !!
  subroutine psv__pml_update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    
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
    
    do k=1, nz
      do i=1, nx
  
        if( na < i .and. i < nx-na+1 .and. &
            na < k .and. k < nz-na+1       ) cycle

!        if( i <= 2 .or. nx-1 <= i ) then
          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r20x
          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r20x
!        else
!          dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r40x &
!                - (Sxz(i+1,k  ) - Sxz(i-2,k  )) * r41x
!          dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r40x &
!                - (Sxx(i+2,k  ) - Sxx(i-1,k  )) * r41x
!        end if
      
!        if( k <= 2 .or. k>=nz-1 ) then
          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r20z 
          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r20z
!        else
!          dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r40z &
!               - (Sxz(i  ,k+1) - Sxz(i  ,k-2)) * r41z
!          dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r40z &
!                - (Szz(i  ,k+2) - Szz(i  ,k-1)) * r41z
!        end if
      
        rho_x = (rho(i,k) + rho(i+1,k)) / 2.0
        rho_z = (rho(i,k) + rho(i,k+1)) / 2.0

        Vx(i,k) = Az1(k) * Vx(i,k) &
                + 2 * (Bx2(i) - Bz1(k)) * Wx(i,k) &
                + (Bx2(i) * dxSxx + Bz1(k) * dzSxz) / rho_x * dt 

        Vz(i,k) = Az2(k) * Vz(i,k) &
                + 2 * (Bx1(i) - Bz2(k)) * Wz(i,k) &
                + (Bx1(i) * dxSxz + Bz2(k) * dzSzz) / rho_z * dt 

        Wx(i,k) = Ax2(i) * Wx(i,k) + Bx2(i) * dxSxx / rho_x * dt

        Wz(i,k) = Ax1(i) * Wz(i,k) + Bx1(i) * dxSxz / rho_z * dt

      end do
    end do

  end subroutine psv__pml_update_vel

end module m_psv