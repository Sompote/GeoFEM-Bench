import math, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# Tellus3D sigma_zz at nodes below centre (mesh h=0.333 m, 10x10x10 m quarter model)
fe=[(-0.484,92.58),(-0.806,79.23),(-0.968,71.76),(-1.129,63.86),(-1.452,50.32),(-1.774,39.65),
    (-1.935,35.10),(-2.097,31.58),(-3.065,17.44),(-4.032,10.90),(-5.968,5.60)]
def I(m,n):
    a=m*m+n*n+1;b=math.sqrt(a)
    return (2*m*n*b/(a+m*m*n*n)*(a+1)/a+math.atan2(2*m*n*b,a-m*m*n*n))/(4*math.pi)
zs=[0.05*i for i in range(1,121)]
plt.figure(figsize=(4.5,5))
plt.plot([400*I(1/z,1/z) for z in zs],[-z for z in zs],color="#4a6fa5",label="Boussinesq (closed form, check)")
plt.plot([v for _,v in fe],[z for z,_ in fe],"o",color="#c0504d",label="Tellus3D, h = 0.33 m")
plt.xlabel("vertical stress increase below centre (kPa)");plt.ylabel("z (m)")
plt.grid(alpha=.3);plt.legend(frameon=False);plt.tight_layout();plt.savefig("sigma_z_profile.png",dpi=130)
