import math, json, sys
a=0.05; N=int(sys.argv[1]) if len(sys.argv)>1 else 5
d=a/N
h={}
for i in range(N):
  for j in range(N):
    k=0
    while k<N and ((i+.5)**2+(j+.5)**2+(k+.5)**2)<=N*N: k+=1
    if k>0: h[(i,j)]=k
V=sum(h.values())*d**3
aeq=(6*V/math.pi)**(1/3)
print("N",N,"columns",len(h),"cells",sum(h.values()),"aeq",aeq, "ratio",aeq/a)
print(h)
