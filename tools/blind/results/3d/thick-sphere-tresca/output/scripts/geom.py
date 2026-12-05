import json, math, sys
na=int(sys.argv[1]) if len(sys.argv)>1 else 12
nr=int(sys.argv[2]) if len(sys.argv)>2 else 10
# points grid in polar coords for top (outer sphere) and bottom (inner sphere / z=0)
top=[];bot=[]
rs=[2*math.sin(math.pi/2*i/nr) for i in range(nr+1)]
rs_in=sorted(set([1*math.sin(math.pi/2*i/nr) for i in range(nr+1)]+rs))
for r in rs_in:
  for j in range(na+1):
    t=math.pi/2*j/na
    x,y=r*math.cos(t),r*math.sin(t)
    top.append([round(x,6),round(y,6),round(math.sqrt(max(4-r*r,0)),6)])
    bot.append([round(x,6),round(y,6),round(math.sqrt(max(1-r*r,0)),6)])
plan=[[0,0]]+[[2*math.cos(math.pi/2*j/na*1),2*math.sin(math.pi/2*j/na)] for j in range(na+1)]
json.dump({"plan":plan,"top":{"points":top},"bottom":{"points":bot}},open('geom.json','w'))
print(len(top))
