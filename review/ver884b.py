import sys,re
SC=10**30
def divs(n):
    d=[];i=1
    while i*i<=n:
        if n%i==0:
            d.append(i)
            if i*i!=n: d.append(n//i)
        i+=1
    return sorted(d)
prev=0
for line in open(sys.argv[1]):
    m=re.match(r'record n=(\d+) R=([\d.]+) tau=(\d+)',line)
    n=int(m.group(1)); d=divs(n); assert len(d)==int(m.group(3))
    S=sum(SC//(d[i+1]-d[i]) for i in range(len(d)-1))
    T=sum(SC//(d[j]-d[i]) for i in range(len(d)) for j in range(i+1,len(d)))
    R=T*SC//(SC+S)   # scaled; error <= tau^2 * 1e-30
    assert abs(R/SC-float(m.group(2)))<1e-8,(n,R/SC); assert R>prev; prev=R
print('all',sys.argv[1],'records exact-checked; last',n,R/SC)
