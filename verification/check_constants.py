"""Run inside the verification directory with Python 3.10+ and assertions enabled."""
from fractions import Fraction as Q
import re
from pathlib import Path
assert __debug__
home=Path(__file__).resolve().parent
g=[0]*10000
for n in range(3,len(g)):
    a,b,c=[(n+i)//3 for i in range(3)]
    g[n]=a*b*c+g[a]+g[b]+g[c]
def P(n): return Q(n**3-n,24)
def T(n): return (n**3-(4 if n%2==0 else 1)*n)//24
for n in range(449,4000):
    m=Q(n-1,2)
    assert Q(3*g[n-1],n-1)>=(Q('.5')-Q('.000031'))*m*m
    assert P(n)-g[n]<=Q('.004')*m*m
v,k=max(((P(n)-g[n])/n**2,n) for n in range(1000,10000))
assert k==1094 and v<Q('.000534')
B=Q('0.000534')
d,q,h,t=map(Q,['.015','.009','.0026','.0545'])
l=d+h
j=q+h
A=Q('.25')+d/2
assert min((Q('.110')-l)*(t-j)-(Q('.110')+l)**2/8,(t-l)*(2*t-j)-A*j)>B+Q('.000008')
assert 2*B/(1000*d*d)<Q('.00475')
assert 3*B/(1000*h)<Q('.000617')
assert (B/(1000*d*(2*q-d)))**2<Q('.000141')
assert B/2000<Q('.000517')**2
assert ((Q('.312')-Q('.221')+Q('1.221')/1000)/2)**2<Q('.00214')
assert Q('.202')/Q('3.8')<Q('.053158')
assert Q('.004010')+B<Q('.0049')
x=A+h-t
f0=2*j*((t-l)*(2*t-j)-(B+Q('.000008')))-x*j*j
f1=2*j*(3*t-l-j)+j*j
f2=2*j+x
assert f0>0 and f2>0 and 4*f0*f2>f1**2
from math import isqrt
# Small orders, parity, finite verification of numerical prerequisites.
assert [i for i in range(1,10) if g[i]!=T(i)]==[5,7]
assert all(T(i)==g[i]+1 for i in (5,7))
assert max(T(i)-g[i]-1 for i in range(10,449))==218
for n in range(10,449):
    m=n-1
    B=T(n)-g[n]-1
    assert 8*(g[n]+1-g[n-1])>m*m and B!=0
    if B<=0:continue
    z=isqrt(8*B+1)
    mu=1230 if n>=176 else 1221
    xmin=(m-z)//4+1
    smin=mu*m//2000+1
    assert n-2*xmin<=244 and n-smin<=244 and z<=41
assert Q('.308')-Q('.2746')>2*Q('.016')
for n in (300,449):
    mu,tau,dev,maxend,minimum=map(Q,
        ('.615','.114','.049','.388','.220') if n==300
        else ('.6105','.1102','.045','.391','.218'))
    assert (mu-Q('.5'))*(n-1)/n>tau
    assert 1-mu*(n-1)/n<maxend and 1-2*maxend>=minimum
    assert Q(n-1,4*n)-dev/2-Q('.0001')>Q('.223')
for n in range(300,449): assert (223*n//1000)*1000>=220*n
assert (home/'unified.log').read_text().strip()=='Checked n=10..448. 4168199 candidates, 17 refined.'
# Verify the coverage by class-size tests.
omit={303,305,307,309,313,317,319,329,331,335,339,341,343,349,353,357,359,363,385,389}
cls={n for n in range(300,449) if n not in omit and
     P(n)-g[n]-1<=Q('.00119')*n*n and T(n)>=g[n]+2}
assert len(cls)==100
log=(home/'class_sizes.log').read_text().strip().splitlines()
assert log.pop()=='misses=0'
assert len(log)==len(cls)+551
for n,line in zip(sorted(cls|set(range(449,1000))),log):
    B=P(n)-g[n]-int(n<449)
    Kmax=T(n)-g[n]-int(n<449)
    assert line==f'n={n} B8={int(8*B)} success {Kmax+1} / {Kmax+1}'
    assert 8*B==int(8*B)
    assert 2*B <= (Q('.049') if n<449 else Q('.045'))**2*n*n
    assert Q(Kmax,n*n)+Q('.000008') <= (Q('.0012') if n<449 else Q('.00101'))
# Verify all other orders and the syntax and terminal status of the local tests.
orders=sorted(set(range(10,449))-cls)
rows=(home/'boxes.log').read_text().strip().splitlines()
assert len(rows)==len(orders)==339
direct=linear=0
groups=refinements=tests=0
for n,line in zip(orders,rows):
    if T(n)<=g[n] or n*(g[n]+1-g[n-1])>3*(g[n]+1):
        assert line==f'{n} direct'
        direct+=1
        continue
    result=re.fullmatch(r'(\d+) (\d+) (\d+) (\d+) (\d+) (\d+) (\d+) cells (\d+) grid (\d+) nfails (\d+) seen (\d+) failures 0',line)
    assert result,(line,n)
    r,h,x,y,t,lam,m,cells,grid,refined,seen=map(int,result.groups())
    assert m==n and min(r,h,x,y,t,grid,cells)>0 and 0<=lam<=100 and grid<=seen and refined<=grid
    assert T(n)>g[n]+1
    groups+=grid
    refinements+=refined
    tests+=seen
    linear+=1
assert (direct,linear)==(35,304)
assert (groups,refinements,tests)==(1373839, 24041, 1871963)
print('Constants and coverage checked.')
print('Orders 1-9 covered by Lemma 2.4. Orders 10-448:',len(cls),'class-size checks,',direct,'direct,',linear,'vertex inequality.')
print('Orders 449-999: 551 class-size checks. Orders 1000 and up: uniform estimates.')
print('Uncovered orders: 0.')
