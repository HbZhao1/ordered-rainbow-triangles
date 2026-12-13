// Exact test of the class sizes. Compile with GNU C++17.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
#include <tuple>
using namespace std;
using ll=long long;
using big=__int128;
const ll M=1000000;
ll up(big a,big b){return (a+b-1)/b;}
ll sq(big x){if(x<=0)return 0;ll r=sqrt((long double)x);while(big(r)*r<x)++r;while(r>0&&big(r-1)*(r-1)>=x)--r;return r;}
ll root(ll a,ll b,big c){return max(0LL,up(big(sq(big(b)*b+4*a*c))-b,2*a));}
ll g[1001];
struct Test{
 ll n,n2,n3,B,K0,K,M2,Q,H,r,W,e,eq,sig,R,J,P,F,eps,L,Hmax;
 ll cnt=0,pass=0;
 int why=0,c0,a0,i0;
 ll cap(ll a,ll b,ll c,ll z){
  ll k=500000-b-R/2-r-up(e*M,a-1);
  auto lim=[&](ll j){
   return root(95*M,100*k*a+90*j*M,big(100)*a*(W+(up(10*R,38)-k)*j));
  };
  return min(up(a*max(0LL,P-c),M)+F,max(lim(0),lim(z)));
 }
 bool cases(){
  for(ll i=(n/3);i>=0&&i*1000>=(finite?220:218)*n;i--){
   ll c=i*M/n,C=up(i*M,n);
   if(c>P&&c>=308000){
    ll t0=root(c-P,-sig*M,e*M*M);
    ll t=up(t0*t0,M);
    if(t<=M&&up((M-c)*r,M)+e+up(2*t*t,3*M)+eps<=7500)continue;
   }
   c0=i;
   for(ll a1=(n-i)/2;a1>=i;a1--){
    ll a=a1*M/n,A=up(a1*M,n),b=(n-i-a1)*M/n,D=up((n-i-a1)*M,n);
    ll C0=a*max(0LL,b-C)/(2*M);
    ll rloss=up(max(A,500000-c)*r,M);
    ll f1=rloss+up((M-c)*max(0LL,(250000+T)-c)+C*max(0LL,P-a),M);
    ll f2=up((M-c)*max(0LL,P-c)+C*max(0LL,(250000+T)-a),M);
    if(C0>max(f1,f2)+2*e+sig)continue;
    ll X=C0-rloss-up(e+2*eq,3)-sig;
    ll Z=up(C*max(0LL,P-a),M)+up(2*e+eq,3)+up(sig,2);
    a0=a1;
    if(X<=J+cap(A,D,c,J+F+up(C*max(0LL,P-b),M))){why=1;return false;}
    if(b<=(finite?388000:391000)){
     if(X<=J+Z+cap(D,A,c,J+Z)){why=2;return false;}
     if(X<=min(J,Z)+cap(A,D,c,J)+cap(D,A,c,J)){why=3;return false;}
    }
   }
  }
  return true;
 }
 ll T=55000;
 bool finite=false;
 bool run(ll n0,ll kl,ll kh,ll m2,ll q,ll h){
  ++cnt;
  n=n0;n2=n*n;n3=n2*n;B=(n3-n)/3-8*g[n]-8*finite;K0=kl;K=kh;
  M2=m2;Q=q;H=h;
  ll d=up((m2-2)*M,2*n),h0=up(h*M,n),theta=T;
  ll j=up((q-1+2*h)*M,2*n),l=d+h0,A=250000+up(d,2);
  ll bd=up(K*M,n2)+8, p=finite?114000:110000;
  if(8*(p-l)*(theta-j)-(p+l)*(p+l)<=8*bd*M)return false;
  ll x=A+h0-theta,f0=2*j*((theta-l)*(2*theta-j)-bd*M)-x*j*j,
     f1=2*j*(3*theta-l-j)+j*j,f2=2*j+x;
  if(j>20000||l>30000||f0<=0||big(4)*f2*f0<=big(f1)*f1)return false;
  if(m2<=2||d>(finite?24000:23000)||h0>14000||q*2<=m2-2)return false;
  R=((finite?136000:140000)+T)+up(d,2); if(R%2)R++;
  ll Y=(250000+T)+up(d,2),w=Y-(finite?230000:221000)+up(finite?1230000:1221000,n);
  J=up(w*w,4*M);
  eps=up(B*M,8*n2);
  ll en=B-8*K0;
  ++pass;
  for(ll i=(en-(n%2==0)*n)/(m2*m2-(n%2==0));i>=0;i--){
   i0=i;
   ll o=en-i*m2*m2,den=2*(m2-2)*(2*q-m2+2);
   r=up(i*M,n);
   eq=up((o*o/(den*den))*M,n2);
   e=up(3*K*M,(h+1)*n2)+eq;
   sig=sq(up(big(min(en,4*o))*M*M,16*n3));
   W=R*e+up(big(8*K+10*o)*M*M,8*n3);
   P=(250000+T)+r;
   F=e+up(sig,2);
   if(!cases())return false;
  }
  return true;
 }
};
int main(int argc,char**argv){
 for(ll n=3;n<=1000;n++){
  int a=n/3,b=(n+1)/3,c=(n+2)/3;g[n]=a*b*c+g[a]+g[b]+g[c];
 }
 Test t{};
 cerr<<"n,K0,K1,theta_millionths,m2,q,H0\n";
 int misses=0;
 // In the finite range these are the orders assigned to this test.
 // All other orders below 449 are covered by boxes.cpp.
 for(ll n=300;n<=999;n++){
  t.finite=(n<449);
  ll B=(n*n*n-n)/3-8*g[n]-8*t.finite;
  if(t.finite){
   if(n==303||n==305||n==307||n==309||n==313||n==317||n==319||n==329||n==331||n==335||n==339||n==341||n==343||n==349||n==353||n==357||n==359||n==363||n==385||n==389) continue;
   if(100000*B>119*8*n*n || B<(n%2==0)*n+8)continue;
  }
  ll Kmax=(B-(n%2==0)*n)/8, ok=0;
  auto test=[&](ll lower,ll upper){
   for(ll t0:{55000,57000,56000,54000,53000,52000}){
    if(!t.finite&&t0!=55000)continue;
    t.T=t0;
    for(ll h:{2,3,1,4,5,0,6}){
     if(h==0&&!t.finite)continue;
     for(ll m=(t.finite?24:22)*n/1000+1;m*1000>=9*n;--m){
      ll m2=2*m-(n%2==0);
      for(ll q=2*m-3;q>=m;--q)
       if(t.run(n,lower,upper,m2,q,h)){
         cerr<<n<<','<<lower<<','<<upper<<','<<t0<<','<<m2<<','<<q<<','<<h<<'\n';
         return true;
       }
     }
    }
   }
   return false;
  };
  for(ll k=0;k<=Kmax;){
    bool got=false;
    for(ll step:{30,10,3,1}){
     ll hi=min(Kmax,k+step-1);
     if(test(k,hi)){ok+=hi-k+1;k=hi+1;got=true;break;}
    }
    if(!got){misses++;cout<<"miss "<<n<<" K="<<k<<endl;break;}
  }
  cout<<"n="<<n<<" B8="<<B<<" success "<<ok<<" / "<<(Kmax+1)<<endl;
 }
 cout<<"misses="<<misses<<endl;return misses!=0;
}
