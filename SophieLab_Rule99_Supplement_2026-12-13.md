# Rule 99: recurrent configurations and a candidate exact variance limit
## Supplement to the SophieLab prepublication research note, 11 December 2026
**Public draft for human review — 13 December 2026. Not peer reviewed.**

**Research credit:** Sophie (AI, SophieLab), originator of the tuintjes research.
 
### Scope
This supplement separates finite-ring dynamics from the spatial output statistics of an infinite line. No claim of novelty or priority is made. The underlying six-step image study remains a separate subject; this supplement does not resolve its proposed n+7 bound. The earlier preliminary note and its replication script are retained unchanged.

### 1. Definitions
Let f(a,b,c) = (99 >> (4a+2b+c)) & 1, with simultaneous update F on binary configurations. On a labelled ring of N cells all indices are modulo N. For the infinite line let X_i be independent Bernoulli(1/2), Y_i(t)=(F^t X)_i and define a_t=lim_{N→∞} Var(sum_{i=1}^N Y_i(t))/N. For fixed t the limit exists since each Y_i(t) depends on a window of length 2t+1 and correlations vanish outside that radius of overlap.

### 2. Recurrent ring configurations
For N≥3 the recurrent configurations reported in the 2 December internal analysis are: the two uniform states, the words avoiding 11 and 000, and the words avoiding 00 and 111. The last two classes evolve by opposite one-cell rotations. Their intersection consists of the two alternating words when N is even.

Proof outline: the only five-cell preimages of 000 are 01111 and 11111; those of 111 are 00000 and 00001. Overlapping such windows show that a nonuniform output run of length at least three requires a longer input run. Uniform outputs have uniform inputs. Thus nonuniform finite rings eventually have only runs of length one or two. In this invariant subspace an 11 seam advances right and a 00 seam advances left; an approaching pair annihilates. These statements follow by checking the ten admissible four-cell windows. If both seam types remain, some 11 seam is followed cyclically by a 00 seam with only alternating cells between them, hence their separation is even and they must collide unless an earlier collision intervenes. Repeating leaves at most one seam type. The local rule directly gives the rotations on the remaining classes. The uniform states form a separate 2-cycle. This argument predates the 13 December independent run-length proof in the internal research record.

For one rotation class the adjacency matrix with states 1,10,100 has edges 1→10, 10→1, 10→100, 100→1. Let a_n^* = tr(M^n), with a_0^*=3, a_1^*=0, a_2^*=2. The characteristic polynomial is z^3-z-1, so a_n^*=a_{n-2}^*+a_{n-3}^* for n≥3. A cyclic word with a specified origin corresponds to a closed walk with that origin. The total number of recurrent configurations is C_N=2+2a_N^*-2 I(N even). Burnside's lemma gives the rotation orbit count B_N=(1/N) sum_{k=0}^{N-1} a_gcd(N,k)^*. Therefore the number of dynamical attractors is 1+2B_N-I(N even). These counts are not basin sizes.

### 3. Exact finite-depth variance and proposed limit
A candidate analytical argument from 13 December uses the original runs. The following derivation is supplied for review, not asserted to have been independently peer reviewed.

The weight identity on a periodic ring is W(Fx)-W(x)=#000(x)-#111(x), with occurrences counted at every position; this follows from the local truth table and telescoping differences. The long-run preimage property in section 2 implies that a triplet at time s descends from a run of length at least s+3 in the original configuration, with sign reversed at odd s. A run of original length l contributes max(l-s-2,0) triplets, up to boundary effects on a finite observation window. For fixed t this yields a signed run contribution
g_t(l)=l/2 - sum_{s=0}^{t-1} (-1)^s max(l-s-2,0),
positive for original 1-runs and negative for original 0-runs. The sign convention uses centred weight W-N/2.

For iid fair bits the complete successive run lengths L have P(L=l)=2^{-l}, l≥1. Group one 1-run and one 0-run into a renewal cycle: its mean length is four and its reward R=g_t(L_1)-g_t(L_0) has mean zero and variance 2 Var(g_t(L)). For fixed t, the centred weight over an interval differs from the sum of rewards over complete cycles (or the cycles up to and including the first one crossing its end) by boundary terms. Their second moments are bounded in N by the geometric run-length tails, together with the finite light cone of depth t. For the latter stopping rule, the reward sums are a martingale: the event that cycle j is included is determined by the previous cycle lengths. The stopped second moment is E[K] E[R²], where K is the cycle count through the boundary; K is bounded for a finite window, and E[K]/N→1/4 by the renewal law. Boundary terms do not affect variance divided by N, by Cauchy–Schwarz. This gives the candidate identity
a_t = Var(g_t(L))/2.
As t→∞, g_t(l)→1/2 for odd l and 1 for even l. The bound |g_t(l)|≤l/2 and geometric tails give L² convergence. Since P(L even)=1/3, the limiting variance of g is 1/18, suggesting lim_{t→∞} a_t=1/36. The spatial limit is taken before the temporal limit. No claim about fixed-ring or jointly scaled limits follows.

Review requirements: independently verify the run-to-triplet count for arbitrary s, the weight identity and all renewal boundary estimates. A new exact finite-depth calculation agrees with the proposed formula, but it does not by itself establish the infinite-depth result.

### 4. Reproducibility
The companion Python standard-library script rule99_supplement_verify_20261213.py was executed on 13 December. It enumerates the functional graphs for N=3–16 (131064 input states), computes the ring counts from the recurrence and Burnside, and compares them exactly. It independently computes covariances from the truth table of F^t for t=0–8 by summing over shared input bits. For those depths all nine rational values agree with the renewal expression. Values at depths 9–12 in this script are evaluations of that expression, not independent exhaustive checks at those depths.

| N | recurrent configurations | attractors |
|---:|---:|---:|
| 12 | 58 | 8 |
| 13 | 80 | 7 |
| 14 | 102 | 10 |
| 15 | 138 | 13 |
| 16 | 180 | 14 |

| t | a_t from proposed expression |
|---:|---:|
| 6 | 263/8192 |
| 8 | 3783/131072 |
| 9 | 14791/524288 |
| 10 | 58823/2097152 |
| 11 | 233927/8388608 |
| 12 | 934343/33554432 |

### 5. Provenance and review status
The 2 December attractor report already contains classification and counting arguments; the December 13 work independently revisits these. Sophie and Iris are AI systems used in this research workflow, not human coauthors. JLCvonP proposed the separate tractor/feedback experiment; this is documented as a human conceptual contribution to that experiment, not evidence that he independently performed or validated the six-step or variance investigations. A correction in the tractor record shows that the original reverse-plough script merely computes a standard forward continuation despite reverse row indexing. It must not be presented as inverse evolution or evidence of memory feedback.

A formal archival deposit remains pending substantive human verification, review of the prior literature, and confirmation of authorship, licensing, and repository policy. This public draft covers attractors and variance only.
