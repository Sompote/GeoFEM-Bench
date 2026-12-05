import json, math, sys
R=float(sys.argv[1]); n=int(sys.argv[2]); zc=float(sys.argv[3])
plan=[[0,0]]+[[round(R*math.cos(math.pi/2*i/n),5),round(R*math.sin(math.pi/2*i/n),5)] for i in range(n+1)]
top=[[0,0,zc+R]]; bot=[[0,0,zc-R]]
for j in range(1,n+1):
    phi=math.pi/2*j/n; r=R*math.sin(phi); h=R*math.cos(phi)
    for i in range(n+1):
        th=math.pi/2*i/n; x=round(r*math.cos(th),5); y=round(r*math.sin(th),5)
        top.append([x,y,round(zc+h,5)]); bot.append([x,y,round(zc-h,5)])
print(json.dumps({"plan":plan,"top":{"points":top},"bottom":{"points":bot}}))
