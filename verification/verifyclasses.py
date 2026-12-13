"""Integer interval verification for the class-size lemma, n>=1000."""
from math import isqrt
M=10**6
def up(x,y):
    return -(-x//y)
def root(A,B,C):
    # Upper bound for nonnegative H satisfying A*H^2+B*H<=C.
    D=B*B+4*A*C
    if D<0:return 0
    return max(0,up(isqrt(D)+1-B,2*A))
def check(h=1000,count=20,verbose=True):
    J=2140
    R=202000
    best=[M]*5
    arg=[0]*5
    def take(i,gap,*args):
        if gap<best[i]:
            best[i]=gap;arg[i]=args
    for lo in range(count):
        v=count-lo
        r=up(4750*v,count)
        e=up(617*(lo+1)*count+141*v*v,count**2)
        sig=isqrt(517**2*v//count)+1
        P=304500+r
        F=e+up(sig,2)
        W=312000*e+5874000 # W scaled by M^2
        def cap(m,o,jmax,c):
            # Here m,o are upper bounds for a,b or b,a, respectively.
            k=399000-o-r
            def limit(j):
                return root(95*M,100*k*m+90*j*M,100*m*(W+(53158-k)*j))
            return min(up(m*max(0,P-c),M)+F,max(limit(0),limit(jmax)))
        for c in range(219000,318000,h):
            C=min(318000,c+h)
            for a in range(c,(M-c)//2+1,h):
                A=min((M-c)//2,a+h)
                b=max(a,M-A-C)
                B=M-a-c
                G=(a*(b-C)-2*391000*r)//(2*M)-e-sig
                Z=up(C*max(0,P-a),M)+F
                flow=up((M-c)*max(0,P-c)+C*max(0,P-a),M)+2*e+up(3*sig,2)
                if G>flow+50:
                    take(3,G-flow,c,a,lo)
                    continue
                if b<=391000:
                    take(0,G-J-Z-cap(B,A,J+Z,c),c,a,lo)
                    take(2,G-min(J,Z)-cap(A,B,J,c)-cap(B,A,J,c),c,a,lo)

                take(1,G-J-cap(A,B,J+F,c),c,a,lo)
        # The total mass t of each special set satisfies (0.318-P)t <= e + sig sqrt(t).
        vcap=root(318000-P,-sig*M,e*M**2)
        t=up(vcap**2,M)
        E=up(682000*r,M)+e+up(2*t*t,3*M)
        take(4,4010-E,lo,E)
    if verbose:print('gaps in millionths',best,'args',arg)
    if h==1000 and count==20:
        assert min(best[:3])>=800 and best[3]>50 and best[4]>=2
    return min(best)
if __name__=='__main__':
    assert check()>0
