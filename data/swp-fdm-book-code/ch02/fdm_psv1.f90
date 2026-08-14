program fdm_2dpsv

  use iso_fortran_env, only: real32
  implicit none

  integer,  parameter   :: wp = real32
  integer,  parameter   :: nx = 400
  integer,  parameter   :: nz = 400
  integer,  parameter   :: nt = 300
  real(wp), parameter   :: dx = 0.1_wp
  real(wp), parameter   :: dz = 0.1_wp
  real(wp), parameter   :: dt = 0.01_wp
  integer,  parameter   :: ntdec = 100
  integer,  parameter   :: Lg = 25
  real(wp), allocatable :: rho(:,:), lambda(:,:), mu(:,:)
  real(wp), allocatable :: Vx(:,:), Vz(:,:)
  real(wp), allocatable :: Sxx(:,:), Szz(:,:), Sxz(:,:)
  real(wp), parameter   :: pi = atan(1.0_wp) * 4
  !! --
  integer       :: i, k, n
  real(wp)      :: vp, vs
  real(wp)      :: fx
  real(wp)      :: dxSxx, dzSzz, dxSxz, dzSxz
  real(wp)      :: dxVx, dzVx, dxVz, dzVz
  integer       :: io
  real(wp)      :: div, rot
  character(80) :: fn_out
  !! ----

  !! 配列の確保と初期化
  allocate(        rho(nx,nz), source = 0.0_wp)
  allocate(     lambda(nx,nz), source = 0.0_wp)
  allocate(         mu(nx,nz), source = 0.0_wp)
  allocate( Vx(0:nx+1,0:nz+1), source = 0.0_wp)
  allocate( Vz(0:nx+1,0:nz+1), source = 0.0_wp)
  allocate(Sxx(0:nx+1,0:nz+1), source = 0.0_wp)
  allocate(Szz(0:nx+1,0:nz+1), source = 0.0_wp)
  allocate(Sxz(0:nx+1,0:nz+1), source = 0.0_wp)

  !! 媒質の設定
  rho(:,:)    = 2.7                          ! [g/cm^3]
  vp          = 5.0                          ! [km/s]
  vs          = vp / sqrt(3.0)               
  mu(:,:)     = rho(:,:) * vs * vs           
  lambda(:,:) = rho(:,:) * vp * vp - 2 * mu 

  !! 初期条件
  do k=nz/2-25, nz/2+25
    do i=nx/2-25, nx/2+25
      fx = cos( pi/(2.0*Lg)*(i-nx/2) )**2 &
         * cos( pi/(2.0*Lg)*(k-nz/2) )**2 &
         * (Lg**2 * dx*dz)      
      Vx(i,k) = fx / rho(i,k) * dt
    end do
  end do

  !! 時間発展
  do n = 1, nt

    !! 構成関係式
    do k=1, nz
      do i=1, nx

        !! 変位速度の空間差分
        dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) / dx
        dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) / dx
        dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) / dz
        dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) / dz
        
        !! 構成関係式の時間発展
        Sxx(i,k) = Sxx(i,k) &
             + ((lambda(i,k) + 2*mu(i,k)) * dxVx + lambda(i,k) * dzVz) * dt
        Szz(i,k) = Szz(i,k) &
             + ((lambda(i,k) + 2*mu(i,k)) * dzVz + lambda(i,k) * dxVx) * dt
        Sxz(i,k) = Sxz(i,k) + mu(i,k) * (dxVz + dzVx) * dt
      end do
    end do

    !! 運動方程式
    do k = 1, nz
      do i = 1, nx

        !! 応力テンソル成分の空間差分
        dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) / dx
        dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) / dx
        dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) / dz
        dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) / dz
    
        !! 運動方程式の時間発展
        Vx(i,k) = Vx(i,k) + (dxSxx + dzSxz) / rho(i,k) * dt 
        Vz(i,k) = Vz(i,k) + (dxSxz + dzSzz) / rho(i,k) * dt 
      end do
    end do

    !! スナップショット出力
    if( mod(n, ntdec) == 0 ) then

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
    
    end if
  end do


end program fdm_2dpsv