/* Rule 99 depth five supplement, 2026-12-22. AI research draft for
human review. No novelty claim. Separate from X6 and tractor experiments.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes:
mod-5 relation, minimal period witnesses and eight-bin CRT reduction.
Iris (AI): checks on absolute residues. Athena (AI): integer lift,
full scans and cross-check by quartic discriminants.
Run g++ -O3 -std=c++17 rule99_mod5_20261222.cpp -o check5 && ./check5

For w=0(01)^m, m>=4, count labelled rings mapping to k copies of w.
The length-11 overlap graph gives trace(M(w)^k) by closed walks.
At m=4 there are 892 zero rows and four distinct other rows.
Write M=UV with U their class indicators (zero rows get four zeros).
Appending 01 updates only V by right multiplication. Thus Q=VU
preserves traces of positive powers and gives order <=4 by Cayley-Hamilton.
init verifies the monic degree-13 relation with lower coefficients f
on all four full integer rows. By linearity it persists for all shifts.
scan verifies return of 13 consecutive Q matrices, proving periodicity.
For p=5, P=97656248=8*12207031. The pairs (6,48828130) and (4,12)
give residues (0,4) and (0,2). These exclude P/2 and P/12207031
even for the nonzero pattern, hence both least periods equal P.

H is det of the 4x4 Hankel matrix of traces starting at power 1.
Nonzero mod any prime certifies order four. With L23=28986360,
gcd(L23,P)=8. Each pair of absolute residues agreeing mod 8 gives
one class modulo lcm. Columns U,V count prior misses and mod-5 hits.
Expected mod-5 histogram 38122503 11367265 19541385 10292665 18332430.
Extra 115084739264295, total 280142548383911 / 353837395097160.
Remaining classes are undecided by these tests. The README question
needs m>=6: at m=4,5 the characteristic polynomials have a factor x
and cubic factors with coefficients (1,-24,18,13) and (1,-66,-14,19).
The 3x3 Hankel determinants are -10094409 and -437393471, so order 3.
Order four for every m>=6 remains open.
*/
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;
using Row=array<int,1024>;
using Mat=array<int,16>;
int E[2048],f[]={1,-1,-3,-3,-1,10,13,12,3,-4,-6,-3,-1};
Row step(Row v,int b){
 Row y{};
 for(int i=0;i<2048;i++)if(E[i]==b)y[i%1024]+=v[i/2];
 return y;
}
Mat seed[13];
void init(){
 for(int i=0;i<2048;i++){
  int x=i;
  for(int j=0;j<5;j++)x=(~(x>>2)&~(x>>1))|((x>>2)&((x>>1)^x));
  E[i]=x&1;
 }
 vector<Row> t(1);
 int g[1024],count[5]={};
 for(int i=0;i<1024;i++){
  Row v{};v[i]=1;
  for(char b:array<int,9>{0,0,1,0,1,0,1,0,1})v=step(v,b);
  int j=0;
  while(j<int(t.size())&&t[j]!=v)j++;
  if(j==int(t.size()))t.push_back(v);
  assert(j<=4);g[i]=j;count[j]++;
 }
 assert(t.size()==5&&count[0]==892);
 for(int i=1;i<=4;i++){
  Row v=t[i],s{};
  for(int n=0;n<13;n++){
   for(int j=0;j<1024;j++){
    s[j]+=f[n]*v[j];
    if(g[j])seed[n][4*(i-1)+g[j]-1]+=v[j];
   }
   v=step(step(v,0),1);
  }
  for(int j=0;j<1024;j++)assert(s[j]+v[j]==0);
 }
}
template<int p> int H(Mat a){
 Mat b=a;
 int h[7];
 for(int k=0;k<7;k++){
  h[k]=(b[0]+b[5]+b[10]+b[15])%p;
  Mat c{};
  for(int i=0;i<16;i++)
   for(int j=0;j<4;j++)c[i]+=b[(i&12)+j]*a[4*j+i%4];
  for(int i=0;i<16;i++)b[i]=c[i]%p;
 }
 int d=0;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j){
  int k=0;while(k==i||k==j)k++;
  int l=6-i-j-k;
  int sign=(i+j-(j>i))%2?-1:1;
  d+=sign*h[i]*h[j+1]*(h[k+2]*h[l+3]-h[l+2]*h[k+3]);
 }
 return (d%p+p)%p;
}
template<int p> vector<unsigned char> scan(int P){
 Mat q[13];
 for(int i=0;i<13;i++)for(int j=0;j<16;j++)q[i][j]=seed[i][j]%p;
 vector<unsigned char> h(P);
 for(int n=0;n<P;n++){
  h[(4+n)%P]=H<p>(q[n%13]);
  Mat y{};
  for(int i=0;i<13;i++)for(int j=0;j<16;j++)y[j]-=f[i]*q[(n+i)%13][j];
  for(int j=0;j<16;j++)q[n%13][j]=(y[j]+100*p)%p;
 }
 for(int i=0;i<13;i++)for(int j=0;j<16;j++)
  assert(q[(P+i)%13][j]==seed[i][j]%p);
 return h;
}
int main(){
 init();
 auto a=scan<2>(2040),b=scan<3>(85254),c=scan<5>(97656248);
 assert(!c[6]&&c[48828130]==4&&!c[4]&&c[12]==2);
 for(int i=2;i*i<=12207031;i++)assert(12207031%i);
 long long U[8]={},V[8]={},D=0,F[5]={};
 for(int i=0;i<28986360;i++)
  if(!a[i%2040]&&!b[i%85254])U[i%8]++;
 for(int i=0;i<97656248;i++){
  F[c[i]]++;
  if(c[i])V[i%8]++;
 }
 for(int i=0;i<8;i++){
  printf("%lld %lld\n",U[i],V[i]);D+=U[i]*V[i];
 }
 long long missed=0;
 for(auto x:U)missed+=x;
 assert(missed==15464824&&D==115084739264295LL);
 for(auto x:F)printf("%lld ",x);
 printf("\n%lld %lld\n",D,D+13521536LL*12207031);
}
