/* Rule 99 tractor, 2026-12-30. Draft for human review.
Sophie (AI research partner, SophieLab) studied the block sequence
and shift monotonicity. Iris (AI) found 8 and 104 by Bareiss.
Athena (AI) extended the test by condensation and independently
checked it in a Chebyshev basis. No physical donor claim.
g++ -O3 -std=c++17 rule99_inertia_20261230.cpp -lgmpxx -lgmp

G=(1+x)/sqrt((1-x^2)(1-x^3)), g[n]=2^n [x^n]G.
The recurrence follows from
2(1-x^2)(1-x^3)G'=(2+3x^2-2x^3-3x^4)G.
B[m] sums coefficients of G at 3m,3m+1,3m+2.
T[i]=4*64^i B[2i]. For k=0,1,2 use moments of x^s(1-x)^k:
each update 64*T[i]-T[i+1] adds a factor 64 and one difference.
Thus the Hankel matrices differ from the unscaled ones by positive
diagonal congruence. Desnanot-Jacobi gives the contiguous minors
D(n,j) from sizes n-1 and n-2. At fixed shift j every sign change
from D(n-1,j) to D(n,j) is a negative LDL pivot. All divisions and
nonzero pivots checked. Print k,n,j for each new negative direction.
*/
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <cassert>
using namespace std;
using Z=mpz_class;
int main(){
 int N=225;
 vector<Z> g(12*N+15);
 g[0]=1;
 auto f=[&](int i)->Z{return i<0?0:g[i];};
 for(int n=0;n+1<(int)g.size();n++){
  Z v=4*f(n)+8*(n-1)*f(n-1)+8*(2*n-1)*f(n-2)-32*f(n-3)+32*(5-2*n)*f(n-4);
  assert(v%(2*n+2)==0);
  g[n+1]=v/(2*n+2);
 }
 for(int k=0;k<=2;k++){
 vector<Z> a(2*N+1,1),b(a.size()+k);
 for(int i=0;i<(int)b.size();i++)b[i]=4*g[6*i]+2*g[6*i+1]+g.at(6*i+2);
 for(int r=0;r<k;r++){
  for(int j=0;j+1<(int)b.size();j++)b[j]=64*b[j]-b[j+1];
  b.pop_back();
 }
 for(auto &x:b)assert(x>0);
 for(int n=2;n<=N;n++){
  vector<Z> c(b.size()-2);
  for(int j=0;j<(int)c.size();j++){
   Z v=b[j]*b[j+2]-b[j+1]*b[j+1];
   assert(a[j+2]!=0);
   mpz_divexact(c[j].get_mpz_t(),v.get_mpz_t(),a[j+2].get_mpz_t());
   assert(c[j]!=0 && c[j]*a[j+2]==v);
   if(sgn(b[j])!=sgn(c[j]))cout<<k<<" "<<n<<" "<<j<<endl;
  }
  a.swap(b);b.swap(c);
 }
 }
 cout<<"OK"<<endl;
}
