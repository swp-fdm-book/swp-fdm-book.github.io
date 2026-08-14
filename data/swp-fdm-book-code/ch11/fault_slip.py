L  = 28.0  # km
W  = 18.0  # km
vr =  1.9  # km/s
dl =  0.4  # km
dw =  0.4  # km
Mw =  6.6
Tr =  2.0  # s  

strike = 212.0
dip    = 47.0
rake   = 93.0
z_S    = 5.0

phi_S     = np.deg2rad(strike)
delta_S   = np.deg2rad(dip)
lambda_S  = np.deg2rad(rake)

phi       = np.deg2rad(155.0)

M0 = 10.0 ** (1.5 * Mw + 9.05)  # N.m

ss = np.arange(0, L+dl, dl)
dd = np.arange(0, W+dw, dw)
NL = len(ss)
NW = len(dd)
M0g = M0 / (NL * NW)

for s in ss:
    for d in dd:

        x =  s * np.cos(phi - phi_S) \
          +  d * np.sin(phi - phi_S) * np.cos(delta_S) 
        y = -s * np.sin(phi - phi_S) \
          +  d * np.cos(phi - phi_S) * np.cos(delta_S) 
        z =  z_S + d * np.sin(delta_S)

        # rupture start time
        t0 = s / vr

        print(f"{x:10.3e} {y:10.3e} {z:10.3e} {t0:6.3f} {Tr:4.1f} ", end="")
        print(f"{M0g:10.3e} {strike:6.1f} {dip:5.1f} {rake:5.1f}")