/* Rule 99 depth five supplement, 2026-12-23. Draft for human review.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes,
derived the mod-7 period and five support witnesses. Athena (AI) checked
them, computed the histogram and combined count, and cross-checked by
quartic discriminants. No novelty claim. Separate from X6 and tractor.
Run from the repository root with assertions on (GCC, about 400 MB)
g++ -O3 -march=native -std=c++17 rule99_mod7_20261223.cpp -o check7 && ./check7
The included previous driver is renamed and never called. GCC can warn
about its implicit return. Only init, scan and their helpers are reused.

Use w=0(01)^m, m>=4, Q and H=det[tr(Q^(i+j+1))] (0<=i,j<4)
as in the included file. That file verifies the integer recurrence
of degree 13. Returning 13 consecutive matrices proves periodicity.
For P=282475248 and each distinct prime divisor q the first five lines
give q,m,H(m+P/q) mod 7 with H(m)=0 mod 7. A proper least period
dividing P would divide some P/q. Thus even the nonzero pattern has
least period P, and so do the determinant and projected state.
The histogram has 79772075 zeros and 202703173 nonzeros.
A separate check used H=det(Q)*disc(charpoly(Q)) by Vandermonde
factorization, valid also for repeated roots by polynomial identity.

Let A=lcm(2040,85254)=28986360, B=97656248, C=lcm(A,B).
gcd(A,B)=8 and gcd(C,P)=gcd(A,P)=24. For absolute m mod 24,
U counts simultaneous zeros mod 2 and 3 over A, V zeros mod 5
over B at m mod 8, W zeros mod 7 over P at m mod 24.
Each compatible pair from U,V gives one class mod C, retaining
its U residue mod 24 since 24 divides A. Each compatible W then
gives one class mod lcm(C,P). The 24 rows count zeros throughout.
Subtracting sum(U*V*W) certifies order four for
3919647971479089503925 / 4164596080489343962320 classes.
The rest are undecided by this test. Orders at m=4,5 are three.
Whether order four holds for every m>=6 remains open.
*/
#define main unused_mod5_main
#include "rule99_mod5_20261222.cpp"
#undef main
#include <numeric>
using Wide=__int128;
void show(Wide n){
 if(n>=10)show(n/10);
 putchar('0'+int(n%10));
}
int main(){
 init();
 const int P=282475248;
 auto h=scan<7>(P);
 int rest=P;
 for(int q:{2,3,11,191,2801}){
  for(int j=2;j*j<=q;j++)assert(q%j);
  assert(rest%q==0);
  while(rest%q==0)rest/=q;
  int m=(q==2||q==191)?5:4;
  assert(h[m]==0&&h[m+P/q]!=0);
  printf("%d %d %d\n",q,m,h[m+P/q]);
 }
 assert(rest==1);
 auto a=scan<2>(2040),b=scan<3>(85254),c=scan<5>(97656248);
 long long U[24]={},V[8]={},W[24]={},F[7]={};
 for(int m=0;m<28986360;m++)
  if(!a[m%2040]&&!b[m%85254])U[m%24]++;
 for(int m=0;m<97656248;m++)if(!c[m])V[m%8]++;
 for(int m=0;m<P;m++){
  F[h[m]]++;
  if(!h[m])W[m%24]++;
 }
 Wide missed=0;
 for(int i=0;i<24;i++){
  printf("%lld %lld %lld\n",U[i],V[i%8],W[i]);
  missed+=Wide(U[i])*V[i%8]*W[i];
 }
 for(auto x:F)printf("%lld ",x);
 puts("");
 Wide L=Wide(353837395097160LL)*(P/24);
 show(L-missed);putchar('/');show(L);puts("");
}
