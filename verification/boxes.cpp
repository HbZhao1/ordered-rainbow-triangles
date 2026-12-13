// Grouped local tests with an additional grouping of the principal wings.
// Compile with g++ -std=c++17 -O3 -march=native boxes.cpp -o boxes
// Usage: ./boxes 1 1 3 3 1 53 201 202 203
// First six integers are the two refinements, two wing widths,
// initial k grouping coefficient, and lambda in percent.
// Further arguments are proposed least counterexample orders.
// Requires the separately verified incidence bound in Appendix A.
// A nonzero exit code means an inconclusive result or invalid input.
#include <algorithm>
#include <vector>
#include <cmath>
#include <climits>
#include <iostream>
#include <cassert>
#include <cstdlib>
#include <map>
#include <tuple>
using namespace std;
using ll=long long;
constexpr int LIM=448, MAXC=1400, INF=1000000;
int failures=0,KHi=0,Hblock,step;
int xh,yh,cutoff;
int penalty[LIM+3][LIM+3],future[LIM+3][LIM+3];
int widX,widY,divK;

int G[LIM+1],n,m,delta,B,T,W,low,high,maxnp[LIM+1][MAXC];
struct V{
 int p,q,x,y,M,z,E;
 V(int p,int x,int y):p(p),q(m-p),x(x),y(y),M(x*y+(p-x)*(q-y)-delta),z(2*p-m),E((z*z-(n%2==0))/4){}
 V dual()const{V a(q,y,x);a.M=M;return a;}
};
vector<V> states;
int top[LIM+1][MAXC/6+1][LIM+1];
// The final check of the square root is exact.
int isq(ll a) {
 if(a<=0)return 0;
 int t=sqrt(a);
 while(ll(t)*t>a)--t;
 while(ll(t+1)*(t+1)<=a)++t;
 return t;
}
void filltop(){ // Upper bound on sum of 2*score deviations over a chosen subset.
 for(int p=0;p<=m;p++){
  V v(p,0,0);int z=v.z;
  for(int k=0;2*k+v.E<=2*B;k++){
   int f=2*B-v.E-2*k;
   int L=m*(4*f+(n%2==0)*m)-z*z;
   for(int a=0;a<=m;a++){
    int h=(isq(ll(a)*(m-a)*L)-a*z)/m;
    if(n%2)h=min(h,f-z/2);else h=min({h,(m+f-z)/2,a+f,m-a+f-z});
    top[p][k][a]=h;
   }
  }
 }
}
bool allowed(const V&v,int k){
 int p=v.p,q=v.q,z=v.z;
 if(m*(m+2)+2*z-z*z-4*top[q][k][p]>8*(delta+v.M+k))return false;
 if(m*(m+2)+2*z-z*z-8*k+4*top[p][k][p]<8*delta)return false;
 auto check=[&](int a,int b,int P){return a*(a+1-(2*P-m))-top[m-P][k][a]<=2*(a*b+k);};
 return check(v.x,v.y,p)&&check(v.y,v.x,q)&&check(p-v.x,q-v.y,p)&&check(q-v.y,p-v.x,q);
}
struct Row {int y,l,r;};
struct Wing {int p,q,E; vector<Row> rows;};
vector<Wing> wings;
// A direction list, with C the neighbour cost, M the row charge, cap twice
// the capacity, and tp=0 when the fixed vertex uses its principal role.
struct Item{
 int h,C,M,w,cap,tp;
 bool dom(const Item&b)const{return tp==b.tp&&h<=b.h&&C<=b.C&&M<=b.M&&w*(2*low-cap)<=b.w*(2*low-b.cap)&&w*(2*high-cap)<=b.w*(2*high-b.cap);}
};
struct Items{
 vector<Item> c;
 void add(Item e){
  for(auto&i:c)if(i.dom(e))return;
  int t=0;for(auto&i:c)if(!e.dom(i))c[t++]=i;c.resize(t);c.push_back(e);
 }
 void init(const V&v,int k,const Wing&u, Items&other){
  int vu=v.E+2*k, R=2*B-vu-u.E; // u.E = score cost
  int a=v.p-v.x,b=v.q-v.y;
  for(int h=0,h0=0;h0<=KHi;h0=h+1){
   h=min(KHi,h0+h0/Hblock);

   auto insert=[&](Items&target,int t,int tp,int cap,int j){
    t=max(0,t);if(2*t>R||j>v.M)return false;
    int z=2*h+u.E+2*t;
    int w=5*T+4*(min(T,vu)-min(T,z));
    int C=3*u.E+2*t;
    target.add({h0,C,j,w,cap,tp});
    if(cap>2*low){
     int wh=5*T+4*(min(T,v.E+2*KHi)-min(T,2*h0+u.E+2*t));
     if(wh!=w)target.add({h0,C,j,wh,cap,tp});
    }
    if(z<T){
     int mx=min(T,2*B-vu+2*h);
     if(mx>z)target.add({h0,C+mx-z,j,w-4*(mx-z),cap,tp});
    }
    return true;
   };
   bool need1=true,need2=a>0,need3=a>0;
   for(auto [y,l,r]:u.rows){
    // u->v, u wrong; v true
    if(need1){
     int s=max(0,v.y+y-v.q-h);
     auto good=[&](int x){return s*(x+y-v.q+1-h)<=x*y+(u.p-x)*(u.q-y)-delta+KHi-h0;};
     int j=max(0,v.x-u.q+y),t=s*max(0,v.x-u.q+y-h)+j-v.M;
     if(j>v.M||2*t>R)need1=false;
     else if(l<u.p&&(good(l)||good(min(r,u.p-1)))){
      insert(*this,t,0,2*(u.q-y),j);need1=false;
     }
    }
    // v->u, v wrong and u correct.
    auto tail=[&](){
     int s=max(0,v.y+y-u.q-h);
     int t=s*max(0,v.x+v.y-u.q+1-h)-v.M;
     if(2*t>R)return true;
     auto good=[&](int x){
      int M=x*y+(u.p-x)*(u.q-y)-delta;
      int j=max(0,x-v.q+v.y);
      return j<=M&&s*max(0,x-v.q+v.y-h)+j<=M+KHi-h0;
     };
     int w=v.q-v.y;
     if(!(good(l)||good(r)||good(clamp(w,l,r))||good(clamp(w+h,l,r)))){
      int d=2*y-u.q-1,slack=l-w-(l*y+(u.p-l)*(u.q-y)-delta);
      if(d<=0||slack<=0)return false;
      int xx=l+(slack+d-1)/d;
      if(xx>r||!good(xx))return false;
     }
     insert(other,t,1,2*b,0);
     return true;
    };
    if(need3&&tail())need3=false;
    // v->u with both ends wrong. Impose both rectangle tests.
    if(need2){
      int s=max(0,v.y+y-u.q-h+1);
      int t=s*max(0,v.x+v.y-u.q+1-h)-v.M;
      if(2*t>R||y==u.q)need2=false;
      else{
       int t1=max(0,l+v.x-v.p+1-h)*max(0,v.y+l-u.p-h)-v.M;
       if(2*t1<=R)for(int x=l;x<=r;x++){
        int t2=max(0,x+v.x-v.p+1-h)*max(0,v.y+x-u.p-h)-v.M;
        if(2*t2>R)break;
        int M=x*y+(u.p-x)*(u.q-y)-delta;
        if(s*(x+v.y-v.q-h)>M+KHi-h0||max(0,x+v.x-v.p+1-h)*(x+y-v.p+1-h)>M+KHi-h0)continue;
        insert(*this,max(t,t2),1,min(b,u.p-x),0);
        insert(other,max(t,t2),1,min(b,u.p-x),0);
        break;
       }
      }
    }
    if(!need1&&!need2&&!need3)break;
   }
  }
 }
};
struct Price{int e,h,m,l;};
vector<Price> prices;
struct Combo{int a,b,c,L; };
vector<Combo>combos;
// For each profile, cache the directional minima for each price and opposite size.
ll serial=0;
int ready[LIM+1][LIM+1];
int bnext[LIM+1][LIM+2], last[LIM+1];



// Price rows in contiguous order to permit SIMD, no special intrinsics.
constexpr int Rows=32;
alignas(64) int ce[Rows],ch[Rows],cm[Rows],cl[Rows],bud[Rows];
struct alignas(64) CachedSide{
 int px[Rows],py[Rows]; ll last=0;
 void get(int a,const Items&q,const int*cp){
  if(last==serial)return;
  last=serial;
  fill(px,px+Rows,INF);fill(py,py+Rows,INF);
  for(auto&i:q.c){
   int* out=i.tp?py:px;
   int b=i.w*(2*a-i.cap);
   for(int j=0;j<Rows;j++)
    out[j]=min(out[j],i.C*ce[j]+i.h*ch[j]+i.M*cp[j]+b);
  }
  for(int j=0;j<Rows;j++)px[j]=min(px[j],py[j]);
 }
};
CachedSide lcache[LIM+1],rcache[LIM+1];
// Cheap resource tests, followed by bounds on X and Y.
struct Limits{
 vector<pair<int,int>> ls;int maxp=0,maxq=0; int maxnx,maxny;
 void make(const V&v,int k,const Items&p,const Items&q){
  int R=3*(2*B-v.E-2*k),H=2*KHi;
  int Q[LIM+1]; fill(Q,Q+high+1,high);
  int P=high;
  for(int ce:{0,1,4})for(int ch:{0,1,2,4}){
   if(ce+ch==0)continue;
   int x=INF,y=INF;
   for(auto&i:p.c)x=min(x,i.C*ce+i.h*ch);
   for(auto&i:q.c)y=min(y,i.C*ce+i.h*ch);
   int budget=R*ce+H*ch;
   if(x)P=min(P,budget/x);
   if(y)for(int i=0;i<=P;i++)Q[i]=min(Q[i],(budget-i*x)/y);
  }
  maxp=P;maxq=Q[0];ls.clear();
  maxnx=xh;maxny=yh;
  while(maxnx>0&&maxnx*v.y-maxnp[maxnx][R/3]>v.M)--maxnx;
  while(maxny>0&&maxny*v.x-maxnp[maxny][R/3]>v.M)--maxny;
  for(int i=0;i<=P;i++)for(int j=0;j<=Q[i];j++)if(i+j)ls.emplace_back(i,j);
 }
};

// Compute an upper bound for R_v, truncated below at zero.
// At fixed P,Q the price bound is nonincreasing in each class size.
bool between(const V&v,int k,Items&first,Items&second,Limits&lim){
 int e=2*B-v.E-2*k,M=v.M;
 ++serial;
 for(int i=0;i<Rows;i++){
  bud[i]=3*e*ce[i]+2*k*ch[i]+max(0,(KHi-k)*(2*ch[i]-6*ce[i]))+(cm[i]+cl[i])*M;
 }
 int maxny[LIM+1],mny[LIM+1];
 for(int x=0;x<=lim.maxnx;x++){
   int y=lim.maxny;
   while(y>0&&x*v.y+y*v.x-x*y-maxnp[x+y][e]>M)--y;
   maxny[x]=y;mny[x]=x?max(y,mny[x-1]):y;
 }
 for(auto[p,q]:lim.ls){
  int minA=max({low,p,v.x+p-lim.maxnx,n-high-high}), minB=max({low,q,v.y+q-lim.maxny,n-high-high});
  int maxA=min(high,xh+p),maxB=min(high,yh+q);
  minA=max(minA,n-high-maxB);
  minB=max(minB,n-high-maxA);
  if(maxA<minA||maxB<minB||minA+minB>n-low)continue;
  minB=max(minB,v.y+q-mny[max(0,v.x+p-minA)]);
  if(maxB<minB)continue;
  int loss=p*q*W;
  auto estimate=[&](int a,int b,int u,int w,int best){
   int val=INT_MAX;
   auto&x=lcache[b];auto&y=rcache[a];
   if(p)x.get(b,first,cm);
   if(q)y.get(a,second,cl);
   for(int i=0;i<Rows;i++){
    int s=bud[i]+loss-x.py[i]*(p-u)-x.px[i]*u-y.py[i]*(q-w)-y.px[i]*w;
    val=min(val,s);
   }
   return max(best,val);
  };
  int u=min(p,yh-minB+q), w=min(q,xh-minA+p);
  if(p+q-u-w>m-v.x-v.y)continue;
  if(estimate(minA,minB,u,w,0)<=future[minA][minB])continue;
  for(int a=minA;a<=maxA;a++){
   int nx=max(0,v.x-a+p);
   if(nx*v.y-maxnp[nx][e]>M)continue;
   int t=min(q,xh-a+p);
   int lo=max(max(minB,n-high-a),v.y+q-maxny[nx]),hi=min(min(maxB,n-low-a),last[a]);
   if(lo>hi)continue;
   int bm=max(minB,v.y+q-mny[nx]);
   if(estimate(a,bm,min(p,yh-bm+q),t,0)<=future[a][bm])break;
   for(int b=bnext[a][lo];b<=hi;b=bnext[a][b+1]){
    int ny=max(0,v.y-b+q);
    if(ny*v.x-maxnp[ny][e]>M||nx*v.y+ny*v.x-nx*ny-maxnp[nx+ny][e]>M)continue;
    int r=min(p,yh-b+q);
    if(p+q-r-t>m-v.x-v.y)continue;
    int best=estimate(a,b,r,t,0);
    if(best>penalty[a][b])return false;
    if(best<=future[a][b])break;
   }
  }
 }
 return true;
}
void run(int num){
 if(num<10||num>448){cerr<<"Order outside range"<<endl;exit(2);}
 n=num;m=n-1;
 int U=n*(n*n-(n%2?1:4))/24;
 B=U-G[n]-1;delta=G[n]+1-G[n-1];assert(8*delta>m*m);
 if(B<0||n*delta>3*(G[n]+1)){cout<<n<<" direct"<<endl;return;}
 assert(B>0 && 6*B+1<=MAXC);
 T=3*B/2;W=20*T;
 prices.clear();
 auto add=[&](int e,int h,int j=0,int l=0){prices.push_back({e*W/12,h*W/4,j*W/4,l*W/4});};
 add(0,0);for(int i:{4,10,20,2,1})for(int j:{2,4,8,16,1})add(i,j);
 add(0,8);add(4,2,1,1);add(4,2,4,0);add(4,2,0,4);add(20,16,2,2);add(10,8,4,4);
 assert(prices.size()==Rows);
 for(int i=0;i<Rows;i++){
  ce[i]=prices[i].e;ch[i]=prices[i].h;cm[i]=prices[i].m;cl[i]=prices[i].l;
 }

 filltop();states.clear();wings.clear();combos.clear();
 int minx=n,minsum=n;
 vector<int>caps(2*B+1,-100000);
 for(int p=1;p<m;p++){
  Wing u{p,m-p,V(p,0,0).E,{}};
  if(u.E>2*B)continue;
  for(int y=(m-p)/2+1;y<=m-p;y++){
   Row r{y,n,0};
   for(int x=p/2+1;x<=p;x++){
    V v(p,x,y);
    if(v.M<0||2000*(x+y)<=(n>=176?1230:1221)*m)continue;
    bool ok=false;for(int k=0;2*k+v.E<=2*B;k++)if(allowed(v,k)){ok=true;break;}
    if(!ok)continue;
    states.push_back(v);minx=min(minx,min(x,y));minsum=min(minsum,x+y);
    r.l=min(r.l,x);r.r=max(r.r,x);
    caps[v.E]=max(caps[v.E],p-x);
   }
   if(r.l<=r.r)u.rows.push_back(r);
  }
  if(!u.rows.empty())wings.push_back(u);
 }
 if(states.empty()){cout<<n<<" empty"<<endl;return;}
 // Feasible sorted class sizes.
 low=min(minx,2*minsum-n);high=max(n-2*minx,n-minsum);assert(low>0);
 for(int a=low;a<=n/3;a++)for(int b=max(a,minx);b<=(n-a)/2;b++){
  int c=n-a-b;
  if(c>high||b>n-minsum||(c>n-minsum&&a<minx))continue;
  int L=G[n]-G[a]-G[b]-G[c]-a*b*c; assert(L>=0);combos.push_back({a,b,c,L});
 }
for(int i=0;i<=high;i++)fill(ready[i],ready[i]+high+1,0);
 for(auto&cc:combos){
  int sz[3]{cc.a,cc.b,cc.c};
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){
    ready[sz[i]][sz[j]]=1;
  }
 }
 for(int a=low;a<=high;++a){
  last[a]=0; bnext[a][high+1]=high+1;
  for(int b=high;b>=low;--b){
   bnext[a][b]=ready[a][b]?b:bnext[a][b+1];
   if(ready[a][b])last[a]=max(last[a],b);
  }
 }
 // N(i,j), the maximum sum of nonprincipal wings under budget j.
 for(int i=1;i<=m;i++)for(int j=0;j<=2*B;j++){
  int z=0;for(int h=0;h<=j;h++)z=max(z,maxnp[i-1][j-h]+caps[h]);maxnp[i][j]=z;
 }
 Limits lim;Items first,second;
 int seen=0,failcnt=0;
 static int base[LIM+3][LIM+3],parent[LIM+3][LIM+3];
 constexpr int Huge=INT_MAX/3;
 for(int i=low;i<=high+1;i++)for(int j=low;j<=high+1;j++)base[i][j]=parent[i][j]=Huge;
 for(auto&cc:combos){
  int sz[3]{cc.a,cc.b,cc.c};
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j)base[sz[i]][sz[j]]=cc.L;
 }
 for(int i=high;i>=low;i--)for(int j=high;j>=low;j--)parent[i][j]=min({base[i][j],parent[i+1][j],parent[i][j+1]});
 int grid=0,nfails=0;
 struct cell{int x1=INT_MAX,x2=0,y1=INT_MAX,y2=0,mx=0;};
 using key=tuple<int,int,int>;
 map<key,cell>cells;
 for(auto v:states)if(v.x<=v.y){
  auto&c=cells[{v.p,v.x/widX,v.y/widY}];
  c.x1=min(c.x1,v.x);c.x2=max(c.x2,v.x);c.y1=min(c.y1,v.y);c.y2=max(c.y2,v.y);c.mx=max(c.mx,v.M);
 }
 int oldEn=-1;
 for(auto [idx,c]:cells){
  int p=get<0>(idx);
  for(int kl=0,kh=0;kl<=(2*B-V(p,0,0).E)/2;kl=kh+1){
   kh=min((2*B-V(p,0,0).E)/2,kl+divK*(kl+1));
   int k0=INT_MAX,k1=-1;
   for(int x=c.x1;x<=c.x2;x++)for(int y=max(x,c.y1);y<=c.y2;y++){
    V v(p,x,y);if(v.M<0||2000*(x+y)<=(n>=176?1230:1221)*m)continue;
    for(int k=kl;k<=kh;k++)if(allowed(v,k)){k0=min(k0,k);k1=max(k1,k);}
   }
   if(k1<0)continue;
   grid++;
   V vv(p,c.x1,c.y1);vv.M=c.mx;
   auto trial=[&](V v,int k,int hi,int xx,int yy){
    ++seen;KHi=hi;xh=xx;yh=yy;
    int En=3*v.E+2*k;
    if(En!=oldEn){
     oldEn=En;
     for(int i=low;i<=high;i++)for(int j=low;j<=high;j++){
      auto g=[&](int l){return l==Huge?Huge:int(min(1LL*Huge,1LL*l*W*(cutoff*6*B+(100-cutoff)*En*n)/(600LL*B*n)));};
      penalty[i][j]=g(base[i][j]);future[i][j]=g(parent[i][j]);
     }
    }
    first.c.clear();second.c.clear();
    for(auto&u:wings)if(2*k+v.E+u.E<=2*B){
     first.init(v,k,u,second);second.init(v.dual(),k,u,first);
    }
    lim.make(v,k,first,second);
    bool ok=lim.ls.empty()||between(v,k,first,second,lim);
    return ok;
   };
   if(trial(vv,k0,k1,c.x2,c.y2))continue;
   nfails++;
   for(int x=c.x1;x<=c.x2;x++)for(int y=max(x,c.y1);y<=c.y2;y++){
    V v(p,x,y);if(v.M<0||2000*(x+y)<=(n>=176?1230:1221)*m)continue;
    for(int l=k0,h=k0;l<=k1;l=h+1){
     h=min(k1,l+(l+1)/step);while(l<=h&&!allowed(v,l))l++;
     if(l>h)continue;while(!allowed(v,h))h--;
     if(!trial(v,l,h,v.x,v.y))failcnt++;
    }
   }
  }
 }
 cout<<step<<" "<<Hblock<<" "<<widX<<" "<<widY<<" "<<divK<<" "<<cutoff<<" "<<n<<" cells "<<cells.size()
     <<" grid "<<grid<<" nfails "<<nfails<<" seen "<<seen<<" failures "<<failcnt<<endl;
 failures+=failcnt;
}
int main(int argc,char**argv){
 for(int i=3;i<=LIM;i++)
  G[i]=(i/3)*((i+1)/3)*((i+2)/3)+G[i/3]+G[(i+1)/3]+G[(i+2)/3];
 if(argc<8)return 2;
 step=atoi(argv[1]);Hblock=atoi(argv[2]);widX=atoi(argv[3]);widY=atoi(argv[4]);divK=atoi(argv[5]);cutoff=atoi(argv[6]);
 if(step<1||Hblock<1||widX<1||widY<1||divK<1||divK>400||cutoff<0||cutoff>100)return 2;
 for(int i=7;i<argc;i++)run(atoi(argv[i]));
 return failures?1:0;
}
