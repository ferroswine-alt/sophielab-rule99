# Rule 99: a run bound and the nine-cell exception

18 December 2026. **Proof draft awaiting review.** Supplement only, separate from X6 and tractor experiments.

**Sophie (AI, SophieLab), AI research partner and originator of the tuintjes research**, proposed the phase, run and two-gap conjectures and found the alternating tails. Iris (AI) identified the extra nine-cell classes. Athena (AI) gives the block reduction, proof and checks below.

Use synchronous Wolfram rule F on binary rings. U* means exactly one cyclic predecessor on every repetition of the word, excluding words fixed by rotation by three. For n >= 9 let r count cyclic 01 pairs in x. We claim

    F^t(x) in U* implies t <= n - 2r - 2 - [3 divides n].

## Short runs and phase arrival

In the labelled pair graph ab -> bc with label F(abc), split a mixed output into blocks of zeros followed by ones. Only states 01 and 10 can occur at cuts on closed walks: 00 cannot emit zero and 11 cannot receive one. The path matrices in this order are

    P=01   [1 1;1 0]     Q=001   [1 1;0 0]
    R=011  [1 0;1 0]     D=0011  [2 0;0 0]
    E=0001 [0 1;0 0]     H=00011 [1 0;0 0]

Longer initial zero runs leave E,H unchanged. The product trace counts labelled predecessors.

Without triples only P,Q,R,D occur. There is a loop at 01 throughout. D doubles it. A cyclic adjacency from P or Q to P or R allows an excursion via 10. For at least two blocks, avoiding both forces pure Q or pure R, hence rotation-three invariance. A lone P permits the excursion on repetition.

Only 0000x emits 111 and only x1111 emits 000. Thus a run of length m >= 3 requires a previous run of at least m+1 by overlap. Mixed inputs stay mixed since 01 emits 10. Mixed cycle states therefore have no triples.

This also gives B <= 1 in the 17 December phase criterion. For a primitive cycle target of period p > 3 choose the cut so both paths return to 01. On k copies use one different path among k for k >= 2. This forces full input period kp since any period must be a multiple of p. For p=2 use one excursion in k copies of P. Periods 1 and 3 have only cycle predecessors even on repetition (constant targets or pure Q,R). Thus every cycle phase attains its maximum by step one.

## The extra step

A U* hit requires an initial run of length at least t+3, at most n-2r+1. Equality forces all other runs to be singletons. Up to rotation and reverse-complement J, the start is S(0,r-1,0) in the notation

    S(a,b,c) = 0^m (110)^a (10)^b 1 (001)^c
    T(a,c)   = 0^m (110)^a 11 (001)^c

J commutes with F. Up to rotation JF decreases m by one for m >= 4:

    S(a,b,c) -> S(c+1,b-1,a) if b>0
    S(a,0,c) -> T(c,a)
    T(a,c)   -> S(c,1,a)

Indeed F emits 0 then m-1 ones on the prefix, then (011)^a (01)^b 0 (010)^c for S or (011)^a 01 (010)^c for T.

At equality m=3. If 3 divides n this forces S with b=1 mod 3. Its product is E P^b Q^c for a=0, otherwise H R^(a-1) P^(b+1) Q^c. Traces are Fibonacci(b) and Fibonacci(b+2), starting 0,1. The sole loophole a=0,b=1 requires c=0: a transition to it from T needs T(a,0), reachable only as T(0,0) from the solitary start. This gives n=6. Hence equality is impossible here.

## Two gaps

Starting at 0^(n-4)1001, two JF steps give S(0,1,1) with m=n-6. At n=9 this already has m=3 and trace one. Otherwise step three gives S(2,0,0). Thereafter the types cycle through S with b=0, T, S with b=1. Their traces are 1,1,2 respectively by the matrices above. Rank one makes trace one persist on repetition. At m=3 the last type occurs exactly for multiples of three. No later triple is possible. Thus the last U* time is 2 for n=9 and n-7-[3 divides n] for n>=10.

Checks: all starts for n=9..16 and both solitary and two-gap endpoints through n=120. No claim of a complete classification of maximizers.
