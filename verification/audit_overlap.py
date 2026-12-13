from sympy import *
a,b,c,d,x,y,z,w,k,p,q,t,h,j,L,f,g,n,R,m=symbols('a b c d x y z w k p q t h j L f g n R m',real=True)
Q=Rational
def num(s):
    return Q(s,10000)
def exact(u,v=0):
 assert expand(u-v)==0, simplify(u-v)
assert Q(299,600)>num(4983)
assert Q(1,4)+num(1)==num(2501)
assert num(2501)+num(490)/2==num(2746)
assert num(2501)-num(490)/2>=num(2250)
assert 1-num(6105)==num(3895)
assert num(1100)*num(1)>num(4)/100
assert num(1105)*Q(448,449)>num(1100)
assert num(1150)*Q(299,300)>num(1140)
assert num(490)**2>2*Q(119,100000)
assert Q(45,1000)**2>2*Q(1,1000)
assert num(3080)-num(2746)-2*num(160)==num(14)>0
D1=num(2501)+d/2
D2=num(2501)-d/2
r=x+z
s=y+w
T=x+y
S=r+s
F=f+g
P=r+f
Q0=s+g
tot=S+F
Fp=f*(c-s)+g*(b-r)-f*g
u=num(4983)-b+d+r-s
v=num(4983)-c-d+s-r
L=d**2/2+Fp+z*u+w*v+x*(num(5000)-a-r+x/2-f)+y*(num(5000)-a-s+y/2-g)
L1=L+x*(u-D1+y+f)+y*(v-D2+x+g)
L2=d**2/2+(c-num(2518)+d/2)*x+(b-num(2518)-d/2)*y+(x*x+y*y)/2+z*(a-num(34)-T)+k*(num(4983)-c-d+y-2*x)+k*k
exact((L1-Fp-L2).subs({a:1-b-c,w:z+k}))
kopt=x-(num(4483)-c-d)/2
R0=d*d/4+(c-num(3018)+d/2)*x+x*x/2
exact(L2-num(500)*(T+k)-y*y/4-z*(num(3046)-T),R0+(a-num(3080))*z+(b-num(3018))*y+(d-y)**2/4+k*y+k**2-2*k*kopt)
exact(R0,(d+x)**2/4+x*x/4+(c-num(3018))*x)
exact((R0-kopt**2).subs(x,D2),d*d/8+num(2501)**2/2+(c-num(3018))*D2-(c+num(519))**2/4)
for ci in [num(3080),num(3840)]:
 rho=num(2501)**2/2+(ci-num(3018))*num(2250)-(ci+num(519))**2/4
 print('D endpoint lower bound',float(rho))
 assert rho>0
assert num(4483)-num(3840)-num(490)>0
exact(num(500)*t+(t-num(2746))**2/4-(num(6920)-t)*(t-num(3046))/2,num(7500)*(t-num(3904))**2+Q(993377,10**8))
assert num(75)/num(500)==num(1500)
assert Q(993377,10**8)>num(75)
assert num(3046)-num(1500)>num(1000)
assert num(3080)-num(1500)-num(3895)/4>=num(500)
G=(num(5000)-a)*T+(num(4983)-b)*z+(num(4983)-c)*w
H=(d+z-w)**2/2+z*w-S*S/2+r*s+(z-w)*(r-s)
exact(L,G+H+f*(c-s-x)+g*(b-r-y)-f*g)
exact(f*(c-s-x)+g*(b-r-y)-f*g,(num(3080)-S)*F-F**2/4+(c-num(3080)+z)*f+(b-num(3080)+w)*g+(f-g)**2/4)
exact(G,num(1903)*S+num(17)*T-(a-num(3080))*T-(b-num(3080))*z-(c-num(3080))*w)
assert 1-3*num(3080)==num(760)
assert num(1903)-num(760)==num(1143)
exact(r*s+(z-w)*(r-s),s*s+(s+z-w)*(r-s))
exact(r*s+(z-w)*(r-s),r*r+(r-z+w)*(s-r))
exact(num(1143)*S-S*S/2+(num(3080)-S)*F-F**2/4,num(1143)*tot-tot*tot/2+num(1937)*F+F*F/4)
exact(num(760)*j+j*j,num(1100)*j-num(170)**2+(j-num(170))**2)
exact(p*(q-y)+q*(p-x)-p*q+2*x*y,(p-x)*(q-y)+x*y)
exact(t*h/3+t*t/9-h*(t-h),(h-t/3)**2)
assert 4*num(160)==num(640) and 3*num(160)==num(480)
assert num(180)*(1-num(180)/num(1500))<num(160)
assert 3*(num(480)-num(180))==num(900)
for qi in map(num,(640,900,1500)):
 gq=num(1143)*qi-qi*qi/2+num(1100)*max(num(180),num(480)-qi/3)-num(170)**2
 print('Q endpoint lower bound',float(gq))
 assert gq>=Q(7586,10**6)>num(75)
print('All exact symbolic and rational tests passed.')
