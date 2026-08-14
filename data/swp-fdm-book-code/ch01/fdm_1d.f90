program fdm_1d

  implicit none !! 暗黙の型宣言の禁止

  real,    parameter :: pi = atan(1.0)*4  !! 円周率
  real,    parameter :: dx = 0.2          !! 空間グリッドサイズ (km)
  real,    parameter :: dt = 0.05         !! 時間ステップサイズ (s)
  integer, parameter :: nx = 1001         !! 空間グリッド数
  integer, parameter :: nt = 401          !! 時間ステップ数
  real,    parameter :: L  = 8.0          !! 初期条件の波長 (km)

  real               :: V(0:nx)           !! 変位速度
  real               :: S(1:nx+1)         !! 応力
  real               :: rho(1:nx)         !! 質量密度
  real               :: G(1:nx)           !! 弾性係数

  real               :: c                 !! 地震波速度
  real               :: dxV, dxS          !! V, Sの空間微分量
  integer            :: hw                !! 半波長のグリッド数
  integer            :: i, n, io
  !! ----

  !! 媒質の設定：地震波速度を密度を仮定し剛性率を求める
  do i=1, nx
    c      = 4.0
    rho(i) = 2.7
    G(i)   = rho(i) * c * c
  end do

  !! 初期条件：Vに初期値を与える
  V(:) = 0.0
  S(:) = 0.0
  hw = int(L/2/dx+0.5)
  do i=-hw, hw
      V((nx-1)/2+1 + i) = cos(pi/2.0*real(i)/real(hw))**2
  end do

  !! 結果出力ファイルの準備と初期状態の出力
  open(newunit=io, file='out.dat', action='write', status='unknown')
  n = 0
  do i=1, nx
    write(io,'(4es12.4)') (i-1)*dx, n*dt, V(i), S(i)
  end do

  !! 時間発展
  do n=1, nt

    !! 構成関係式
    do i=1, nx
      dxV = ( V(i) - V(i-1) ) / dx         !! 変位速度の空間差分計算
      S(i) = S(i) + G(i) * dxV * dt        !! 応力の時間発展
    end do

    !! 運動方程式
    do i=1, nx
      dxS = ( S(i+1) - S(i) ) / dx         !! 応力の空間差分計算
      V(i) = V(i) + dxS / rho(i) * dt      !! 変位速度の時間発展
    end do

    !! 計算結果出力
    do i=1, nx
      write(io,'(4es12.4)') (i-1)*dx, n*dt, V(i), S(i)
    end do

  end do
  
  close(io)

end program fdm_1d