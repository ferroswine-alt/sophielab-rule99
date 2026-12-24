/* Rule 99 depth five supplement, 2026-12-24. Draft for human review.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes,
computed the integer examples, two-prime count and CRT alignment.
Iris (AI) proposed splitting witnesses and inclusion-exclusion.
Athena (AI) used the unshifted trace determinant, scanned all periods
twice and checked both counts. No novelty claim. Separate from X6 and tractor.
GCC with assertions on, in this repository (unused renamed driver may warn)
g++ -O3 -march=native -std=c++17 rule99_split_20261224.cpp -o split && ./split

For w=0(01)^m, m>=4, use the integer recurrence and 4x4 Q from
rule99_mod5_20261222.cpp. Put D=[tr(Q^(i+j))] for 0<=i,j<4.
Over a splitting field D=V V^T for the root Vandermonde V, counting
multiplicity. Thus det D is the discriminant, also in characteristics
2 and 3. The shifted determinant H equals det Q times det D.
If each integer factor is nonzero modulo some prime, possibly different,
then H is nonzero over the integers and order four is necessary.

Each scan checks return of all 13 matrices. Rows count flags 0..3
(bit 0 means det Q vanishes, bit 1 means det D vanishes) by absolute m.
For the periods in order 2,3,5,7 the gcd with the previous lcm is
6,8,24 after the first. All three divide 2040. Thus fixing m mod 24
in the first table makes the other choices independent by generalized CRT.
Each compatible tuple occurs once. Bitwise AND zero certifies both factors.
Last rows give total, same-prime count, split count and gain for 2,3
then 2,3,5 then 2,3,5,7. Expected split counts are 15423577,
307628507893800 and 4070560151059328979950 of 4164596080489343962320
in the last case (97.7420 percent). Uncertified classes remain open.

Separate finite check by Sophie and Athena, 6<=m<=200. Of the ten m
missed by the old four-prime test, 13,45,47,132,171 pass the split test.
For the others (m,prime for det Q,prime for det D) use (19,3,13),
(65,5,13),(70,11,2),(92,11,2),(168,2,11). These local witnesses
do not enter the periodic count. A proof for all m>=6 is still open.
*/
#define main unused5
#include "rule99_mod5_20261222.cpp"
#undef main
using Z=__int128;
void put(Z n){if(n>=10)put(n/10);putchar('0'+n%10);}
int det(const Mat& a){
 int d=0;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j){
  int k=0;while(k==i||k==j)k++;
  int l=6-i-j-k;
  d+=((i+j-(j>i))%2?-1:1)*a[i]*a[4+j]*(a[8+k]*a[12+l]-a[8+l]*a[12+k]);
 }
 return d;
}
int A[4][24][4];
template<int p> void run(int t,int P,int g){
 Mat q[13];
 for(int i=0;i<13;i++)for(int j=0;j<16;j++)q[i][j]=seed[i][j]%p;
 for(int n=0;n<P;n++){
  auto a=q[n%13],b=a;
  int h[7]={4};
  for(int k=1;k<=6;k++){
   h[k]=(b[0]+b[5]+b[10]+b[15])%p;
   if(k==6)break;
   Mat c{};
   for(int i=0;i<16;i++)
    for(int j=0;j<4;j++)c[i]+=b[(i&12)+j]*a[4*j+i%4];
   for(int i=0;i<16;i++)b[i]=c[i]%p;
  }
  Mat D;
  for(int i=0;i<16;i++)D[i]=h[i/4+i%4];
  A[t][(n+4)%g][(det(a)%p==0)+2*(det(D)%p==0)]++;
  Mat y{};
  for(int i=0;i<13;i++)for(int j=0;j<16;j++)y[j]-=f[i]*q[(n+i)%13][j];
  for(int j=0;j<16;j++)q[n%13][j]=(y[j]+100*p)%p;
 }
 for(int i=0;i<13;i++)for(int j=0;j<16;j++)
  assert(q[(P+i)%13][j]==seed[i][j]%p);
 for(int j=0;j<g;j++){for(int x:A[t][j])printf("%d ",x);puts("");}
}
int main(){
 init();
 run<2>(0,2040,24);run<3>(1,85254,6);
 run<5>(2,97656248,8);run<7>(3,282475248,24);
 for(int k=2;k<=4;k++){
  Z total=0,old=0,split=0;
  for(int j=0;j<24;j++)for(int mask=0;mask<(1<<(2*k));mask++){
   int u=3;bool hit=false;Z w=1;
   for(int i=0;i<k;i++){
    int x=(mask>>(2*i))&3;
    w*=A[i][j%(i==1?6:i==2?8:24)][x];
    hit|=x==0;u&=x;
   }
   total+=w;if(hit)old+=w;if(!u)split+=w;
  }
  for(Z v:{total,old,split,split-old}){put(v);putchar(' ');}puts("");
 }
}
