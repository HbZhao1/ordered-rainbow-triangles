"""Exact checks for the endpoint estimates and the two quadratic minima in Section 5.1 (Lemma 5.2).
No subdivision or floating-point arithmetic is used. Run with assertions enabled.
"""
from fractions import Fraction as Q
assert __debug__
eps, R0, c, rho = map(Q, ['.000031', '.008', '2.25', '.09'])
lo, hi = -2*eps, Q('.221')
assert rho**2 > R0
for p,loss in [(lo,Q('.0041')),(Q('.2'),Q('.0001'))]:
    assert (p+2*loss)**2 >= p*p+2*eps and p+2*loss > 0
assert (1+rho)/2+Q('.0041') <= Q('.55')
assert Q('.229')*Q('.55') >= Q('.125')
assert hi**2/2+eps < Q('.02446') < Q('.125')/4
assert Q('.32')*hi <= Q('.0936')
assert 2*eps*eps+eps < Q('.000032')
assert Q('.000032')/(Q('.6')*Q('.229')) < Q('.00024')
for p in (lo, Q(0), hi):
    u = Q(2,3)*max(0,p)+Q('.00024')
    v = rho-2*max(0,u*Q(3,5)-p)
    assert v>0 and v*v>R0
    v = rho+p-u/c
    assert v>0 and v*v>p*p+R0
assert Q('.4')*Q('.229') > rho
assert 2*eps+4*eps**2 < Q('.008')**2
assert Q('.504')+Q('.0041') < Q('.509')
assert (1-Q(13,9)*Q('.509')-Q('.000032')/Q('.229'))**2 > hi**2+R0
assert 2*hi <= (1-rho)/2 and 4*hi < 1
assert 1/(2*Q('.55')) > Q('.9') and eps/Q('.229') < Q('.00014')
assert Q(4,9)+Q('.9') > Q('1.3')
assert Q('.00014')+Q(4,9)*2*eps < Q('.0002')
assert rho/hi+Q('2.6')*rho < Q(13,18)
gap=1-hi-(R0-rho*rho)/(2*hi)-Q(13,18)*(1+rho)+Q('1.3')*rho*rho-Q('.0002')
assert gap > Q('.0023')
print("Lower bound for d-U(0)-X/c when alpha >= 0:",gap)
def C(p):
    return Q(1,2)-eps-(1+p)**2/4
rows=[
    (lo,Q('.2'),Q(5,2),'.505','.25','.2499','0','.0116',Q(111,4),Q(5627,124320),Q(-331,7770),'.00385'),
    (Q('.2'),hi,Q(5,3),'.5001','.233','.1399','.4','.0086',Q(409,36),Q(104941,11452000),Q(-18321,409000),'.00009')]
for left,p,lam,v0,d0,A,b,target,det,alpha,r,lower in rows:
    v0,d0,A,b,target,lower=map(Q,(v0,d0,A,b,target,lower))
    V=v0+rho/2
    assert 2-(1+p)/(2*(v0-rho/2)) > 0
    assert C(p)/V >= d0
    for v in (v0-rho/2,V):
        assert C(left)+2*left*v >= A+b*v
    assert A/V+b-2*V/lam>0
    assert 2*rho-d0*(A/(2*V**2)+1/lam)<0
    end=rho*rho+d0*(A/V+b-2*V/lam)
    assert end>target
    assert Q('.229')-2*lam*Q('.0041')>0
    def G(a,r):
        X=(1+r)/2-a
        Y=1-p-X
        M=2*a*(p-a)-r*r/2+eps
        return X*Y-X*X/2+X*r-X/224-lam*M-c*(R0-r*r)/2-r*r/2
    g=G(alpha,r)
    aa=G(alpha+1,r)+G(alpha-1,r)-2*g
    rr=G(alpha,r+1)+G(alpha,r-1)-2*g
    ar=G(alpha+1,r+1)-G(alpha+1,r)-G(alpha,r+1)+g
    assert aa>0 and aa*rr-ar*ar==det>0
    assert G(alpha+1,r)==G(alpha-1,r) and G(alpha,r+1)==G(alpha,r-1)
    assert g>lower
    print('lambda =',lam,'endpoint lower bound =',end,'minimum of G =',g)

