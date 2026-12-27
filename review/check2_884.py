import sys,re,math
def factor(n):
    f={};p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def divs(n):
    d=[1]
    for p,e in factor(n).items(): d=[x*p**k for x in d for k in range(e+1)]
    return sorted(d)
prev=0;bad=0;cnt=0
for line in open(sys.argv[1]):
    m=re.match(r'record n=(\d+) R=([\d.]+) tau=(\d+)',line)
    if not m: continue
    n=int(m[1]); d=divs(n); t=len(d)
    S=math.fsum(1/(d[i+1]-d[i]) for i in range(t-1))
    T=math.fsum(1/(d[j]-d[i]) for i in range(t) for j in range(i+1,t))
    R=T/(1+S); H=math.fsum(1/k for k in range(1,t))
    ok= t==int(m[3]) and abs(R-float(m[2]))<1e-8 and R>prev and T<=S*H
    cnt+=1; bad+= not ok; prev=R
print('records',cnt,'mismatches',bad,'last',n,'%.9f'%R)
# brute-force record search for small n, no pruning
N=int(sys.argv[2]); best=0; rec=[]
dl=[[] for _ in range(N+1)]
for a in range(1,N+1):
    for b in range(a,N+1,a): dl[b].append(a)
for n in range(2,N+1):
    d=dl[n]; t=len(d)
    if t<3: continue
    S=sum(1/(d[i+1]-d[i]) for i in range(t-1))
    if S*sum(1/k for k in range(1,t))/(1+S) <= best: continue  # only skips n that provably cannot beat best (AM-HM bound, re-derived)
    T=sum(1/(d[j]-d[i]) for i in range(t) for j in range(i+1,t)); R=T/(1+S)
    if R>best: best=R; rec.append(n)
print('records in [2,%d]:'%N, [r for r in rec if r>=55440])
