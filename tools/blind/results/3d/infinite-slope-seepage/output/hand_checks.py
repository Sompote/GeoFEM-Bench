# Analytical checks for the infinite slope (beta=20, H=3 m vertical, slope-parallel seepage, WT at surface)
import math
from scipy.optimize import brentq
b=math.radians(20); c=10; phi=math.radians(32); g=20; gw=9.81; H=3
tau=g*H*math.cos(b)*math.sin(b)
for name,u in [('dry',0),('seepage',gw*H*math.cos(b)**2)]:
    s=g*H*math.cos(b)**2-u
    fs_le=(c+s*math.tan(phi))/tau                      # Mohr-Coulomb on the slip plane (LE / associated)
    f=lambda F:(c/F)*math.cos(math.atan(math.tan(phi)/F))+s*math.sin(math.atan(math.tan(phi)/F))-tau
    print(f"{name}: u_base={u:.2f} kPa  sigma'n={s:.2f}  tau={tau:.2f}  FS_LE={fs_le:.3f}  FS_psi0(Davis)={brentq(f,0.5,5):.3f}")
