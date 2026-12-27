# exact verification of record values (Fractions) + brute-force check of bound T<=S*H_{tau-1} for n<=20000
import sys,re
from fractions import Fraction
def divs(n):
    d=[];i=1
    while i*i<=n:
        if n%i==0:
            d.append(i)
            if i*i!=n: d.append(n//i)
        i+=1
    return sorted(d)
def ST(n):
    d=divs(n); S=sum(Fraction(1,d[i+1]-d[i]) for i in range(len(d)-1))
    T=sum(Fraction(1,d[j]-d[i]) for i in range(len(d)) for j in range(i+1,len(d)))
    return d,S,T
# bound check
worst=0
import math
for n in range(2,20001):
    d=[];
    d=divs(n); t=len(d)
    if t<3: continue
    S=sum(1.0/(d[i+1]-d[i]) for i in range(t-1)); T=sum(1.0/(d[j]-d[i]) for i in range(t) for j in range(i+1,t))
    H=sum(1.0/k for k in range(1,t)); assert T<=S*H*(1+1e-12),n
print('bound T<=S*H_{tau-1} holds for all 2<=n<=20000')
prev=0;ok=True
for line in open(sys.argv[1]):
    m=re.match(r'record n=(\d+) R=([\d.]+) tau=(\d+)',line)
    if not m: continue
    n=int(m.group(1)); d,S,T=ST(n); R=T/(1+S); assert len(d)==int(m.group(3))
    err=abs(float(R)-float(m.group(2))); assert err<1e-8,(n,float(R))
    assert R>prev; prev=R
    print(n,'tau',len(d),'R=%.9f'%float(R),'S=%.9f'%float(S),'T=%.9f'%float(T))
