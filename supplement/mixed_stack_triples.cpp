// Exact interval-cover certificate for four-saturation of arbitrary
// stacks of m=3,4 full thick gaps followed by one thin shifted gap.
// Coordinates are (a+b sqrt3,c+d sqrt3,e sqrt2+f sqrt(sqrt3-1))/4.
#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <iostream>
#include <cstdint>
#include <cassert>
#include <tuple>
using namespace std;
using I=int64_t;using J=__int128_t;using P=array<int,6>;using X=array<I,3>;
constexpr I Q=1<<20,S=4*Q,S2=S*S,RT2=1482910,RT3=1816186;
static_assert(RT2*RT2<2*Q*Q&&(RT2+1)*(RT2+1)>2*Q*Q);
static_assert(RT3*RT3<3*Q*Q&&(RT3+1)*(RT3+1)>3*Q*Q);
I tfloor(){I a=0,b=2*Q;auto below=[](I x){J u=J(x)*x+J(Q)*Q;return u*u<3*J(Q)*Q*Q*Q;};while(b-a>1){I m=(a+b)/2;if(below(m))a=m;else b=m;}assert(below(a)&&!below(a+1));return a;}
const I RTT=tfloor();
const P Z={0,0,0,0,0,0},H={0,0,0,0,4,0},D={2,0,4,-2,0,4},A={8,2,2,0,0,0},B={2,0,-8,-2,0,0};
P add(P a,P b){for(int i=0;i<6;i++)a[i]+=b[i];return a;}P sub(P a,P b){for(int i=0;i<6;i++)a[i]-=b[i];return a;}P mul(P a,int n){for(auto&x:a)x*=n;return a;}
struct Box{X l,u;int depth=0;};
Box enc(P p){auto f=[](I x,I a){return array<I,2>{min(x*a,x*(a+1)),max(x*a,x*(a+1))};};auto x=f(p[1],RT3),y=f(p[3],RT3),z=f(p[4],RT2),w=f(p[5],RTT);return {{p[0]*Q+x[0],p[2]*Q+y[0],z[0]+w[0]},{p[0]*Q+x[1],p[2]*Q+y[1],z[1]+w[1]}};}
I mind(Box a,Box b){I r=0;for(int k=0;k<3;k++){I x=max({I(0),a.l[k]-b.u[k],b.l[k]-a.u[k]});r+=x*x;}return r;}
I maxd(Box a,Box b){I r=0;for(int k=0;k<3;k++){I x=max(abs(a.l[k]-b.u[k]),abs(a.u[k]-b.l[k]));r+=x*x;}return r;}
I norm(P p){return mind(enc(p),enc(Z));}
long long nodes=0;int maxboxes=0;
bool cover(const vector<P>&D0,const vector<P>&A0,int mesh,vector<Box>&leaves){vector<Box>D,balls,stack;for(auto a:D0)D.push_back(enc(a));for(auto a:A0)balls.push_back(enc(a));for(auto b:D){for(int k=0;k<3;k++){b.l[k]-=S;b.u[k]+=S;}stack.push_back(b);}while(!stack.empty()){Box a=stack.back();stack.pop_back();nodes++;bool outside=true,small=false;for(auto b:D){if(mind(a,b)<S2)outside=false;if(!mesh&&J(10000)*maxd(a,b)<J(2401)*S2)small=true;}if(outside||small)continue;bool block=false;for(auto b:balls)if(maxd(a,b)<S2){block=true;break;}if(block)continue;if(mesh&&J(maxd(a,a))*mesh*mesh<=S2){leaves.push_back(a);continue;}if(a.depth>=(mesh?54:29))return false;int k=0;for(int j=1;j<3;j++)if(a.u[j]-a.l[j]>a.u[k]-a.l[k])k=j;I m=(a.l[k]+a.u[k])/2;if(m==a.l[k]||m==a.u[k])return false;Box b=a;a.u[k]=m;b.l[k]=m;a.depth++;b.depth++;stack.push_back(a);stack.push_back(b);}return true;}
bool noclique(vector<Box>&L,int target){sort(L.begin(),L.end(),[](Box a,Box b){return tie(a.l,a.u)<tie(b.l,b.u);});L.erase(unique(L.begin(),L.end(),[](Box a,Box b){return a.l==b.l&&a.u==b.u;}),L.end());int n=L.size(),m=(n+63)/64;if(n>15000)return false;vector<vector<uint64_t>> G(n,vector<uint64_t>(m));for(int i=0;i<n;i++){if(maxd(L[i],L[i])>=S2)return false;for(int j=0;j<i;j++)if(maxd(L[i],L[j])>=S2)G[i][j/64]|=1ull<<(j%64);}auto go=[&](auto&&go,const vector<uint64_t>&c,int k)->bool{int n=0;for(auto x:c)n+=__builtin_popcountll(x);if(n<k)return false;if(k==1)return true;vector<uint64_t>d(m);for(int j=0;j<m;j++){auto z=c[j];while(z){int i=64*j+__builtin_ctzll(z);z&=z-1;for(int t=0;t<m;t++)d[t]=G[i][t]&c[t];if(go(go,d,k-1))return true;}}return false;};for(auto&c:G)if(go(go,c,target-1))return false;return true;}
vector<P> motif(int m){vector<P>p;for(int k=0;k<=m;k++){for(int i=0;i<3;i++)for(int j=0;j<3;j++)p.push_back({4*i,0,-4*j,0,4*k,0});if(k<m){for(int i=0;i<2;i++)for(int j=0;j<2;j++)p.push_back({4*i+2,0,-4*j-2,0,4*k+2,0});p.push_back({9,1,-7,-1,4*k+2,0});}}return p;}
bool certify(const vector<P>&D,const vector<P>&C,long long&fast,long long&graph){vector<Box>L;if(cover(D,C,0,L)){fast++;return true;}for(int mesh:{8,16,32,64}){L.clear();if(cover(D,C,mesh,L)&&noclique(L,D.size()+1)){graph++;maxboxes=max(maxboxes,(int)L.size());return true;}}cout<<"UNRESOLVED deleted:";for(auto p:D){cout<<" [";for(int x:p)cout<<x<<",";cout<<"]";}cout<<" blockers "<<C.size()<<" boxes "<<L.size()<<endl;return false;}

// Every connected triple has a vertex adjacent to both others. Use that
// vertex as root, and enumerate its unordered neighbor pairs. Connected
// smaller deletion sets extend to triples by restoring the extra deleted
// sites, so no independent one- or two-deletion run is required.
int main(){
 cout<<"radical floor t "<<RTT<<"; central-root triples"<<endl;
 set<vector<P>> seen,cloudseen;long long fast=0,graph=0,gen=0;
 for(int word=0;word<8;word++){
  int ms[3];for(int i=0;i<3;i++)ms[i]=3+((word>>i)&1);
  P start[3]={mul(add(mul(H,ms[0]),D),-1),Z,add(mul(H,ms[1]),D)};
  vector<P> cloud;
  for(int k=0;k<3;k++)for(auto p:motif(ms[k]))for(int i=-2;i<=2;i++)for(int j=-2;j<=2;j++)
   cloud.push_back(add(add(p,start[k]),add(mul(A,i),mul(B,j))));
  for(auto root:motif(ms[1])){
   vector<P>C,neighbors;
   for(auto p:cloud){P q=sub(p,root);if(q!=Z&&norm(q)<16*S2)C.push_back(q);}
   sort(C.begin(),C.end());assert(adjacent_find(C.begin(),C.end())==C.end());
   if(!cloudseen.insert(C).second)continue;
   for(auto q:C)if(norm(q)<4*S2)neighbors.push_back(q);
   for(size_t i=0;i<neighbors.size();i++)for(size_t j=0;j<i;j++){
    P q=neighbors[i],r=neighbors[j];gen++;
    vector<P>deleted={Z,q,r},blockers;
    for(auto p:C)if(p!=q&&p!=r&&(norm(p)<4*S2||norm(sub(p,q))<4*S2||norm(sub(p,r))<4*S2))blockers.push_back(p);
    // Canonical translation for deduplication; no geometric test depends on
    // which of the three sites was chosen as the central root.
    P base=*min_element(deleted.begin(),deleted.end());
    for(auto &p:deleted)p=sub(p,base);for(auto &p:blockers)p=sub(p,base);
    sort(deleted.begin(),deleted.end());sort(blockers.begin(),blockers.end());
    vector<P>key=deleted;key.insert(key.end(),blockers.begin(),blockers.end());
    if(!seen.insert(key).second)continue;
    if(!certify(deleted,blockers,fast,graph))return 3;
   }
  }
  cout<<"word "<<word<<" clouds "<<cloudseen.size()<<" unique "<<seen.size()<<" fast "<<fast<<" graph "<<graph<<" nodes "<<nodes<<endl;
 }
 cout<<"PASS connected triples: unique "<<seen.size()<<" generated "<<gen<<" fast "<<fast<<" graph "<<graph<<" nodes "<<nodes<<endl;
}
