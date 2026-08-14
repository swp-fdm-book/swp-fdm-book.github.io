import numpy as np

dx = 0.2               # 空間グリッドサイズ (km)
dt = 0.05              # 時間ステップサイズ (s)
nx = 1001              # 空間グリッド数
nt = 401               # 時間ステップ数
L  = 8.0               # 初期条件の波長 (km)

V   = np.zeros(nx+1)   # 変位速度
S   = np.zeros(nx+2)   # 応力
rho = np.zeros(nx+1)   # 質量密度
G   = np.zeros(nx+1)   # 弾性係数

# 媒質の設定
c      = 4.0 
rho[:] = 2.7
G[:]   = rho * c * c

# 初期条件
hw = int(L/2/dx + 0.5)
for i in range(-hw, hw+1):
    V[int((nx - 1)/2)+1+i] = np.cos(np.pi/2.0*i/hw)**2

# 結果出力ファイルの準備と初期状態の出力
n = 0
fp = open('out_py.dat', 'w')
for i in range(1, nx+1):
    print(f"{(i-1)*dx:12.4e} {n*dt:12.4e} {V[i]:12.4e} {S[i]:12.4e}", 
          file=fp)

# 時間発展
for n in range(1, nt+1):
   
    # 構成関係式
    for i in range(1, nx+1):
        dxV = ( V[i] - V[i-1] ) / dx
        S[i] += G[i] * dxV * dt

    # 運動方程式
    for i in range(1, nx+1):
        dxS = ( S[i+1] - S[i] ) / dx
        V[i] += dxS / rho[i] * dt

    # データ出力
    for i in range(1, nx+1):
        print(f"{(i-1)*dx:12.4e} {n*dt:12.4e} {V[i]:12.4e} {S[i]:12.4e}", 
              file=fp)
    
fp.close()
