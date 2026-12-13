"""Check class_intervals.csv independently of the parameter search, Python 3.10+.

A mass of dimension d is multiplied by (n*10**6)**d. Vertex counts and
rectangle parameters are then exact. Upper bounds involving division or
square roots are rounded outwards. The CSV contains no computed bounds.
"""
import csv
from math import isqrt
from pathlib import Path

M = 10**6
OMIT = {303,305,307,309,313,317,319,329,331,335,
        339,341,343,349,353,357,359,363,385,389}


def upper_root(a, b, c):
    """Upper bound on a nonnegative INTEGER x with a*x*x + b*x <= c."""
    assert a > 0
    disc = b*b + 4*a*c
    return 0 if disc < 0 else max(0, (isqrt(disc) - b) // (2*a))


def check(n, budget8, lo, hi, theta, m2, q, H0):
    small = n < 449
    N = n*M
    xi = int(n % 2 == 0)
    mu, tau, bmax, cmin = ((615000,114000,388000,220000) if small else
                           (610500,110000,391000,218000))
    assert (mu-M//2)*(n-1) > tau*n
    assert N-mu*(n-1) <= bmax*n and cmin <= min(M-2*bmax,223000)
    assert budget8*M <= 8*(1190 if small else 1000)*n*n
    rho = (49000 if small else 45000)*n
    assert budget8*M*M <= 4*rho*rho and (N-M)//4-rho//2-100*n >= 223000*n

    # Exact rectangle tests. The second polynomial is positive even
    # after its nonnegative cubic term has been dropped.
    assert m2 > 2 and m2 % 2 == xi and 2*q > m2-2 and H0 >= 0
    assert theta in (range(52000,58000,1000) if small else (55000,))
    t, tau = theta*n, tau*n
    d, h, j = (m2-2)*M//2, H0*M, (q-1+2*H0)*M//2
    ell, A, D = d+h, N//4+d//2, hi*M*M+8*n*N
    assert d <= (24000 if small else 23000)*n and h <= 14000*n
    assert ell <= 30000*n and h <= j <= 20000*n and j > 0
    assert D <= (1200 if small else 1010)*n*N and 2*t <= tau
    assert 8*(tau-ell)*(t-j) - (tau+ell)**2 > 8*D
    x = A+h-t
    const = 2*j*((t-ell)*(2*t-j)-D) - x*j*j
    linear = -2*j*(3*t-ell-j) - j*j
    quad = 2*j+x
    assert quad > 0 and linear**2 < 4*const*quad

    p0 = N//4+t
    Y, R = p0+d//2, p0+d//2-tau
    J = (N+Y-2*mu*(n-1))**2//4
    assert 14*R*3 >= 5*N  # R+c <= 3.8R for all c <= N/3
    free8 = budget8-8*lo
    imax = (free8-xi*n)//(m2*m2-xi)
    assert 0 <= imax <= n
    sizes = by_energy = by_flow = by_cuts = 0
    for i in range(imax+1):
        V8 = free8-i*m2*m2   # eight times the ordinary score budget
        assert V8 >= xi*(n-i)
        r, P = i*M, p0+i*M
        ss = min(free8,4*V8)*n*M**4//16
        sigma = isqrt(ss-1)+1 if ss else 0
        half = (sigma+1)//2
        prod8 = 2*(m2-2)*(2*q-m2+2)
        e0 = (V8**2//prod8**2)*M*M
        e = e0+(3*hi*M*M+H0)//(H0+1)
        e1, e2 = (e+2*e0+2)//3, (2*e+e0+2)//3
        F0 = e+half
        W = R*e+(8*hi+10*V8)*M**3//8

        def cap(a, b, z, low):
            # Multiply the cut inequality by 380*a before solving for H.
            # Since it is affine in j, one endpoint of [0,z] must work.
            # a,b are upper bounds and low is a lower bound on the
            # first mass. For H >= 0 we can decrease k and increase
            # the denominator a. Thus ka is a lower bound on k times
            # this enlarged denominator. H+j is nonnegative.
            ka = a*(N//2-b-r-R//2)-(a*e+low-1)//low
            def bound(j):
                return upper_root(361, 380*ka+342*j, 380*a*W+(100*a*R-380*ka)*j)
            limit = bound(0)
            # If the coefficient of j is nonnegative for every H >= 0,
            # choosing j=0 already gives the weakest restriction.
            if 380*ka < 100*a*R:
                limit = max(limit,bound(z))
            return min(a*max(0,P-c)+F0, limit)

        for nc in range((cmin*n+M-1)//M, n//3+1):
            c = nc*M
            end = (n-nc)//2
            sizes += end-nc+1
            if c >= 308000*n and c > P:
                # u is the integer number of vertices in T or U.
                # (c-P)*M*u <= e + (M**2/4)*sqrt(V8*u).
                # Squaring after subtracting e still gives an upper
                # root at least e/A, covering the case A*u <= e too.
                A = (c-P)*M
                u = upper_root(A*A, -2*A*e-V8*M**4//16, -e*e)
                if 3*((N-c)*r+e+budget8*M*M//8)+2*(u*M)**2 <= 3*7500*n*N:
                    by_energy += end-nc+1
                    continue

            base = 2*e+sigma
            first = (N-c)*max(0,p0-c)+base
            second = (N-c)*max(0,P-c)+base
            def flow_gap(a):
                lhs = a*(N-a-2*c)//2
                return lhs-max(first+max(a,N//2-c)*r+c*max(0,P-a),
                               second+c*max(0,p0-a))
            def lower(a):
                return a*(N-a-2*c)//2-max(a,N//2-c)*r-e1-sigma

            # At fixed c both flow_gap and lower are concave in a.
            # Use their endpoint minima on each block. For the table
            # use upper bounds throughout, bisecting until conclusive.
            stack = [(nc,end)]
            while stack:
                left,right = stack.pop()
                count = right-left+1
                a,A = left*M,right*M
                b,B = N-c-A,N-c-a
                if flow_gap(a)>0 and flow_gap(A)>0:
                    by_flow += count
                    continue
                G = min(lower(a),lower(A))
                Z = c*max(0,P-a)+e2+half
                Zp = c*max(0,P-b)+F0
                if (G > J+cap(A,B,J+Zp,a) and
                    (b > bmax*n or
                     (G > J+Z+cap(B,A,J+Z,b) and
                      G > min(J,Z)+cap(A,B,J,a)+cap(B,A,J,b)))):
                    by_cuts += count
                    continue
                assert left < right, (n,lo,i,nc,left)
                mid = (left+right)//2
                stack.extend(((left,mid),(mid+1,right)))
    assert sizes == by_energy+by_flow+by_cuts
    return imax+1, sizes, by_energy, by_flow, by_cuts


def verify(rows):
    assert next(rows) == ['n','K0','K1','theta_millionths','m2','q','H0']
    totals = [0]*5
    orders = intervals = counts = 0
    g = [0,0,0]
    for n in range(3,1000):
        a,b,c = (n//3,(n+1)//3,(n+2)//3)
        g.append(a*b*c+g[a]+g[b]+g[c])
        if n < 300:
            continue
        B8 = (n**3-n)//3-8*(g[n]+int(n<449))
        parity = n if n%2 == 0 else 0
        if n < 449 and (n in OMIT or B8*M > 8*1190*n*n or B8 < parity+8):
            continue
        assert B8 >= parity and (B8-parity)%8 == 0
        last = (B8-parity)//8
        k = 0
        while k <= last:
            order,lo,hi,theta,m2,q,h = map(int,next(rows))
            assert order == n and lo == k <= hi <= last, (n,k)
            result = check(n,B8,lo,hi,theta,m2,q,h)
            totals = [s+x for s,x in zip(totals,result)]
            k = hi+1
            intervals += 1
        counts += k
        orders += 1
    assert next(rows,None) is None and orders == 651
    print(f'{orders} orders, {intervals} intervals, {counts} integer K values.')
    i,sizes,energy,flow,cuts = totals
    print(f'{i} choices of i, {sizes} class-size triples.')
    print(f'{energy} pass the energy bound, {flow} excluded by flow, {cuts} excluded by cuts.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run Python with assertions enabled.')
    with Path(__file__).with_name('class_intervals.csv').open(newline='') as f:
        verify(csv.reader(f))
