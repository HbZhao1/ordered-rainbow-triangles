"""Optional Appendix B check of the class-size pruning on n=10,...,50.

In each centre trial compare the fast decision against an exhaustive loop
over admissible a,b,P,Q.  Any accepted trial must also pass this direct test.
Profile generation, the local price inequalities and the neighbour lists
are shared with boxes.cpp.  The direct test uses no class-size suffix minima.
Place this script next to boxes.cpp, boxes.log and replay.py and run
python3 audit_ranges.py.  The build directory is temporary.
"""
from pathlib import Path
import subprocess, tempfile, sys

base=Path(__file__).resolve().parent
auxiliary=r"""
// No search over suffix minima or early stopping on a class-size range.
// This intentionally retains the same grouped neighbour lists and prices.
bool direct(const V&v, int k,const Items& first,const Items& second) {
  int f=2*B-v.E-2*k;
  vector<vector<CachedSide>> costs(2, vector<CachedSide>(high+1));
  ++serial;
  for(int a=low;a<=high;a++) {
   costs[0][a].get(a,first,cm);
   costs[1][a].get(a,second,cl);
  }
  vector<tuple<int,int,int>> resource;
  for(int i:{0,1,4})for(int j:{0,1,2,4})if(i+j) {
    auto mn=[&](const Items&li) {
      int y=INF;
      for(auto e:li.c)y=min(y,i*e.C+j*e.h);
      return y;
    };
    resource.emplace_back(mn(first),mn(second),3*f*i+2*KHi*j);
  }
  for(int a=low;a<=high;a++)for(int b=low;b<=high;b++)if(ready[a][b]){
   for(int P=0;P<=a;P++)for(int Q=0;Q<=b;Q++) {
    if(P+Q==0)continue;
    int X=xh-a+P, Y=yh-b+Q;
    if(X<0||Y<0)continue;
    int r1=min(P,Y), r2=min(Q,X);
    if(P+Q-r1-r2>m-v.x-v.y)continue;
    int i=max(0,v.x-a+P),j=max(0,v.y-b+Q);
    auto line=[&](int i,int j){ return i*v.y+j*v.x-i*j<=v.M+maxnp[i+j][f];};
    if(!line(i,0)||!line(0,j)||!line(i,j))continue;
    bool ok=false;
    for(auto [x,y,c]:resource)if(x*P+y*Q>c){ok=true;break;}
    if(ok)continue;
    auto&one=costs[0][b];auto&two=costs[1][a];
    for(int z=0;z<Rows;z++) {
     long long rhs=1ll*W*P*Q+max(3*f*ce[z]+2*k*ch[z],3*(f-2*(KHi-k))*ce[z]+2*KHi*ch[z]) + v.M*(cm[z]+cl[z]);
     rhs-=1ll*(P-r1)*one.py[z]+1ll*r1*one.px[z]+1ll*(Q-r2)*two.py[z]+1ll*r2*two.px[z];
     if(rhs<=penalty[a][b]){ok=true;break;}
    }
    if(!ok)return false;
   }
  }
  return true;
}
"""
code=(base/'boxes.cpp').read_text()
def insert(marker, replacement):
    global code
    if code.count(marker)!=1: raise RuntimeError('Unexpected boxes.cpp version')
    code=code.replace(marker,replacement)
insert('void run(int num){',auxiliary+'\nvoid run(int num){')
insert('    return ok;', '''
    if(ok && !direct(v,k,first,second)){
        cerr<<"Class size omission at order "<<n<<" p="<<v.p<<" x="<<v.x
            <<" y="<<v.y<<" k="<<k<<endl;
        exit(3);
    }
    return ok;''')
with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp)
    (out/'audit.cpp').write_text(code)
    subprocess.run(['g++','-O3','-std=c++17',str(out/'audit.cpp'),'-o',str(out/'audit')],check=True)
    subprocess.run([sys.executable,'replay.py','--exe',str(out/'audit'),
                    '--output',str(out/'logs'),'--orders',*map(str,range(10,51))],cwd=base,check=True)
