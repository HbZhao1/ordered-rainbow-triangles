#include <algorithm>
#include <cstdint>
#include <iostream>
using namespace std;
using Int = int64_t;
Int g[449]{}, checked=0, refined=0;

struct Local {
    Int N,d,s,t,X,Y,M,B,C,r; // r = d - ceil(N/2)
    Int high(Int T,Int F) const {
        Int H=max<Int>(0,-2*(T-X+r)-1);
        while((H+1)*(2*(T-X+r)+H+2)<=2*F) ++H;
        return min(H,Y);
    }
    // Verify the linear test with P=5(C-L-z)-pF.
    // If joint is false, only E(H,T)<=F is used to cap H.
    bool bound(Int W,Int h,Int R,Int F,Int P,Int p,bool joint) const {
        if(P<=0)return false;
        for(Int i=0;i<=min(t,R);++i){
            Int T=t-i;
            if(5*R*(h-i)<P*i)break;
            Int H=high(T,F),H2=high(T-1,F);
            auto charge=[&](Int k,Int j,Int H){
                if(T<k||j<k)return Int(0);
                Int L=Y-(R-i)/(j-k+1);
                if(k==1)L=max(L,W+1);
                Int b=k*(L-H)+(k-1)*(j-Y-i-r-N%2);
                if(joint)while(H>=0 && max<Int>(0,H*(2*(T+1-k-X+r)+H+1))+2*b>2*F){
                    --H;
                    b+=k;
                }
                return H<0?F+1:b;
            };
            for(Int j=1;j<=h;){
                Int a=charge(1,j,H),b=charge(2,j,H2);
                Int J=max<Int>({0,a,b});
                if(J>F)break;
                // Strict inequality for i>0. When R=0 we have i=0.
                Int limit=i+(p*J+(i?(P*i-1)/R:0))/5;
                if(limit<j)return false;
                j=limit+1; // J is nondecreasing in j
            }
        }
        return true;
    }
    Int L(Int h,Int W) const {
        return (X-h)*W+h*(X-r)-h*(h-1)/2;
    }
    bool exclude()const{
        // First maximize L and relax h,R to X,M in all path bounds.
        for(Int w:{3,4,2,1,5,6}){
            Int W=max(M/X,w*Y/10),h0=X-M/(Y-W);
            if(h0<=0)continue;
            Int h=clamp(X-r-W,h0,X);
            if(bound(W,X,M,B,5*(C-L(h,W)-B),5,false))return true;
        }
        // Then use the actual h and R. For p=5 we can first try
        // z=0 as a relaxation, since the linear margin is constant.
        ++refined;
        for(Int W=M/X;X*(Y-W)>M;++W){
            bool ok=true;
            for(Int h=X;ok&&h>=X-M/(Y-W);--h){
                Int R=M-(X-h)*(Y-W),A=C-L(h,W);
                if(bound(W,h,R,B,5*(A-B),5,true))continue;
                Int G=C+s*t+R+d*(d-1)/2-d*((N+1)/2);
                Int Z=(N%2?(B+G+d-h)/2:B+G+r);
                for(Int z=0;ok&&z<=max<Int>(0,min(Z,B));++z){
                    ok=false;
                    for(Int p=5;p>=0;--p)if(bound(W,h,R,B-z,5*(A-z)-p*(B-z),p,true)){
                        ok=true;
                        break;
                    }
                }
            }
            if(ok)return true;
        }
        return false;
    }
};

int main(){
    for(Int n=3;n<=448;++n){
        Int a=n/3,b=(n+1)/3,c=(n+2)/3;
        g[n]=a*b*c+g[a]+g[b]+g[c];
        if(n<10)continue;
        Int N=n-1,Q=g[n]-g[n-1]+1,T=(n*n*n-(1+3*(N%2))*n)/24;
        if(8*Q<=N*N){cerr<<"Degree check failed"<<endl;return 1;}
        for(Int d=0;d<=N;++d){
            Int r=d-(N+1)/2,B=T-g[n]-1-r*(r+1)/2;
            if(B<0)continue;
            for(Int s=d/2+1;s<=d;++s)for(Int t=(N-d)/2+1;t<=N-d&&2000*(s+t)<=(n<176?1221:1230)*N;++t){
                Int X=d-s,Y=N-d-t,C=Q-s*t,M=X*Y-C;
                if(M<0)continue;
                ++checked;
                if(X<=0||Y<=0||2*M>=X*Y||!Local{N,d,s,t,X,Y,M,B,C,r}.exclude()){
                    cerr<<"Unresolved "<<n<<" "<<d<<" "<<s<<" "<<t<<endl;
                    return 1;
                }
            }
        }
    }
    cout<<"Checked n=10..448. "<<checked<<" candidates, "<<refined<<" refined."<<endl;
}
