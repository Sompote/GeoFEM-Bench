import numpy as np, math
cu=50.;G=5000.;p0=200.;aeq=0.0508882
pts=[(0.4,0,0),(0.49375,0,0),(0,0,0.4),(0,0,0.4957),(0.295,0.26167,0),(0.36667,0.36667,0)]
rs=np.array([math.sqrt(x*x+y*y+z*z) for x,y,z in pts])
q={400:[1.8978,1.2968,1.0430,0.3298,2.1409,1.0452],500:[7.4878,4.0867,6.7588,3.4163,8.1692,3.4013],
560:[17.7039,9.4633,17.4036,9.1494,19.2704,7.9507],580:[23.5074,12.6220,23.6394,12.5170,25.7605,10.6503],
600:[31.3376,16.8688,31.8656,16.9735,34.4331,14.2462]}
P=[];C=[]
for p,qq in q.items():
  c=np.mean(rs*(np.array(qq)/100)**(1/3)); P.append(p); C.append(c)
  print(p, round(c,4), round(aeq*math.exp((p-p0-4*cu/3)/(4*cu)),4))
B,A=np.polyfit(np.log(np.array(C)/aeq),P,1)
print("coarse fit",A,B,"p_lim",A+B*math.log((G/cu)**(1/3)))
# fine run using same subset of phases for like-for-like
