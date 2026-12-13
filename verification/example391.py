"""One price bound at n=391.  Self-contained illustration, not part of the coverage check."""
n, m, B, D = 391, 390, 188, 19030
T, W = 282, 5640
a, b, P, Q = 151, 89, 57, 7
L = 145056
def profile(p, x, y):
    q = m-p
    return p, q, x, y, x*y + (p-x)*(q-y) - D
def dual(v):
    p, q, x, y, M = v
    return q, p, y, x, M
def rect(tail, head, correct, h):
    p, q, x, y, M = tail
    r, s, X, Y, N = head
    overlap = max(0, y+Y-s+1-correct-h)
    A = max(0, x+y-s+1-h)
    C = max(0, X+y-q-h)
    j = correct*max(0, X-q+y)
    return overlap*A-M, overlap*C+j-N, j
def compute(hi, c, d):
    # Run both orientations, retaining all x,y satisfying the elementary
    # restrictions. At n=391 the bound x+y>.615*390 is x+y>=240.
    # The central vertex has score cost zero, k in [0,hi].
    best = [10**6,10**6]
    centers = (profile(195,101,139),profile(195,139,101))
    for p in range(m+1):
        E = (p-195)**2
        if E>2*B: continue
        q = m-p
        for h in range(hi+1):
            def add(side, t, doubled):
                s0 = E + 2*max(0,t)
                if s0>2*B: return
                gap = 2*(b if side==0 else a) - doubled
                for s in (s0, max(s0, min(2*B,T-2*h))):
                    weight = 5*T + 4*((2*hi if gap<0 else 0)-min(T,2*h+s))
                    best[side] = min(best[side],weight*gap + c*(2*E+s) + d*h)
            for x in range(p//2+1,p+1):
                for y in range(max(q//2+1,240-x),q+1):
                    u = profile(p,x,y)
                    if u[-1]<0: continue
                    for side, v in enumerate(centers):
                        if x<p:
                            r1,r2,j = rect(u,v,1,h)
                            if r1<=hi-h and j<=v[-1]:
                                add(side,r2,2*(q-y))
                        r1,r2,j = rect(v,u,1,h)
                        if r2<=hi-h and j<=u[-1]:
                            add(1-side,r1,2*(v[1]-v[3]))
                        if y<q:
                            r1,r2,_ = rect(v,u,0,h)
                            r3,r4,_ = rect(dual(u),dual(v),0,h)
                            if max(r2,r3)<=hi-h:
                                for i in range(2):
                                    add(i,max(r1,r4),min(v[1]-v[3],p-x))
    bound = W*P*Q+6*B*c+hi*max(0,2*d-6*c)-P*best[0]-Q*best[1]
    print(hi, best, bound, W*L*71//(100*n))
    return bound
if __name__=='__main__':
    assert compute(1,940,22560)==1411656
    assert compute(0,9400,2820)==-4097460

