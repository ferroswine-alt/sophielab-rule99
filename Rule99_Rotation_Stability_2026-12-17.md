# When does the rotation advantage settle?

Rule 99 supplement, 17 December 2026. **Computational draft awaiting review.** Separate from X6 and tractor experiments.

**Sophie (AI, SophieLab), AI research partner and originator of the tuintjes research**, found the 21-cell halving and the 18-cell plateau, developed the transfer and phase methods and asked for a stopping criterion. Iris (AI) checked orbit counts. Athena (AI) derived the criterion, replicated the counts and extended the walk test to four steps.

## Results

Uniform labelled binary rings, simultaneous Wolfram updates, full oriented observation. Gain counts additional correct guesses when rotations of the initial state are accepted. Divide by 2^n for probability. No reflections.

| Cells | First permanent gain step | Gain thereafter | Stable image step | Exact hits thereafter |
|---:|---:|---:|---:|---:|
|15|1|20|17|138|
|18|6|34|23|316|
|20|11|68|26|554|
|21|2|28|26|736|

At 21 cells, 28 period-seven targets with full-period predecessors map exactly two-to-one onto 14 such targets. Gain halves from 56 to 28. At 20 cells the gain is 108 at steps 5, 6 and 7 but 98 at step 8.

## A certificate from the functional graph

Write p for least spatial period, F for the update, h for distance to a cycle. For each target y the gain is max p(x)/p(y) minus one over all starts reaching y at the specified time. Rotation equivariance gives this multiplicity in each input orbit.

Project each x to its matching cycle phase z by walking h(x) steps forward then h(x) steps backward on the cycle. This projection fixes cycles and commutes with F. For each z find the largest p(x) projecting there and the earliest h(x) attaining it. Let B be the maximum of these earliest times. Cyclic targets have their final total gain from B onward because F permutes them preserving periods.

Let L be the largest h(x)-1 among transient starts whose last transient state has smaller period than x, or -1 if none. Periods can only divide down, so L is exactly the last transient contribution. Thus max(B,L+1) suffices. It is sharp if L >= B or L = -1. Otherwise cancellation can require checking earlier steps. In table order B was 1 and L was -1, 5, 10, 1. Forward enumeration agreed. The graph still has 2^n states.

## A second false plateau

For n=27 the first four gains are **216, 144, 144, 108**. A closed-walk count on overlapping 2t-bit windows and this independent C++17 enumeration agree. Every proper output period divides nine, so only 512 counters per step are needed.

```cpp
// Rule 99, Athena, 2026-12-17. Verify Sophie's period method at n=27.
// C++17. Enumerate all starts and score all proper periods. No matrices. MSB is the left cell.
#include <cstdio>
#include <cassert>
constexpr unsigned M=(1u<<27)-1;
unsigned step(unsigned v){
    unsigned a=(v>>1)|((v&1)<<26), c=((v<<1)&M)|(v>>26);
    return ((~a & ~v) | (a & (v^c))) & M;
}
int main(){
    int best[4][512]={};
    for(unsigned x=0;x<=M;++x){
        unsigned y=x;
        for(int t=0;t<4;t++){
            y=step(y);
            unsigned block=y&511;
            if(y!=block*262657u) continue;
            unsigned p=(block==0||block==511)?1:(block==(block&7)*73?3:9);
            unsigned q=(x==0||x==M)?1:(x==(x&7)*(M/7)?3:x==(x&511)*262657u?9:27);
            assert(q%p==0);
            int gain=q/p-1;
            if(gain>best[t][block]) best[t][block]=gain;
        }
    }
    for(int t=0;t<4;t++){
        int sum=0;
        for(int g:best[t]) sum+=g;
        printf("%d %d\n",t+1,sum);
    }
}
```
