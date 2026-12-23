# Optimal Square-Root Refutations of Parallel Quantum Composition for Total Boolean Functions

**Qian Peng** ([ORCID](https://orcid.org/0009-0009-2486-2485)) and **Peiwei Wu** ([ORCID](https://orcid.org/0009-0008-3096-1669))  
December 24, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source with both figures](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## The question

Let $Q_s(u)$ be the minimum number of rounds of up to $s$ simultaneous bit queries needed to compute $u$ with error at most $1/3$ on every input. For disjoint-block composition, set

$$
S_p(f,g)=\min_{1\le q\le p} Q_q(f)Q_{\lceil p/q\rceil}(g),
\qquad T_p(f,g)=Q_p(f\circ g).
$$

Carolan, Gilani and Vempati ask whether these quantities always agree within constant factors. The question appears under *Parallel composition theorem* in [ITCS 2025, §3, p. 31:12](https://doi.org/10.4230/LIPIcs.ITCS.2025.31) and [§1.2 of the full paper](https://arxiv.org/abs/2410.02665). The upper bound $T_p=O(S_p)$ holds even with promises. The converse fails for total Boolean functions. The separate simulation question in Conjecture 7 is outside the result.

## Results

Over nonconstant total Boolean pairs of unrestricted arity and depth, the largest ratio $S_p/T_p$ has order $\sqrt p$. The two bounds hold even for Boolean promise problems.

$$
\frac{S_p}{C\sqrt p}\le T_p\le C S_p.
$$

**Scope.** A profile estimate uses only $p$ and the two lists of integer depths at widths $1,\ldots,p$ with fixed error threshold $1/3$. The optimal worst-case multiplicative error is $\Theta(p^{1/4})$, even given both arities and the entire inner function. For the sharp pair, we make no claim of equality at larger widths or other thresholds. The common outer arity counts the dummy variables of $F_-$, which ignores a selector bit and all inputs of one path.

The separate dense-table construction uses at most $p$ inner bits. Its ratio is $\Theta(\sqrt p/\log p)$ simultaneously for deterministic, randomized, exact quantum and bounded-error quantum queries. The monotone examples retain this logarithmic loss.

The table gives orders of growth with $L=\log_2(2p)$. The ordinary binary family uses $p$ parity inputs and a path of height $\lceil\sqrt p\rceil$. The Walsh family changes the encoding, parity length and height.

| Outer construction | Inner function | Fixed split $S_p$ | True depth $T_p$ | Ratio |
| --- | --- | --- | --- | --- |
| Binary path and parity | $\mathrm{OR}_p$ | $p^{3/4}$ | $\sqrt{pL}$ | $p^{1/4}/\sqrt L$ |
| Validated Walsh path and parity | $\mathrm{OR}_p$ | $p^{3/4}L$ | $\sqrt p\,L$ | $p^{1/4}$ |
| Binary path and parity | Dense tables $G$ | $p$ | $\sqrt p\,L$ | $\sqrt p/L$ |
| Validated Walsh path and parity | Verified path $J$ | $pL$ | $\sqrt p\,L$ | $\sqrt p$ |

- **Sections 2 and 9** give a family defined at every positive integer width and prove the sharp asymptotic ratio for binary addresses. The one-row upper bound follows from [Higuchi's Theorem 4](https://doi.org/10.5281/zenodo.25408825). Section 9 gives a shorter geometric-sum proof and a lower bound for the full dependent path.
- **Sections 3 and 4** prove the joint-mask characterization, the linear inner speedup case and a universal upper bound of order $\sqrt{p\min\{Q_p(f),Q_p(g)\}}$ on $S_p/T_p$. The last row attains the square-root bound for bounded inner depth for every $p\ge 2^{30}$. Evaluating $J$ takes at most 61 deterministic width-$p$ rounds, or 122 rounds for a clean coherent call.
- **Sections 5 and 6** bound address prediction under uneven batches. The two outer functions have identical integer depths through width $p$. Composing each with the same $J$ gives depths of orders $\sqrt p\log p$ and $p\log p$.
- **Sections 7 and 8** prove the third row for every $p\ge2^{56}$. Section 8 also gives a pair with identical profiles through width $p$ for this smaller inner function.
- **Section 10** bounds the gap for every outer function with inner OR or AND of length $m$ by $O(\min\{m,p\}^{1/4})$. This is tight at $m=p$.
- **Section 11** makes the two functions in the dense-table separation monotone for $p\ge2^{60}$. It also proves a universal deterministic square-root ceiling and a quantum product bound for nonnegative outer adversaries supported on nearby input pairs.
- **Section 12** proves the upper bound without a logarithm and extends the [sequential direct sum](https://arxiv.org/pdf/1011.3020#page=11) to all widths. Recovering all $t$ answers with joint error at most $1/3$, computing their parity, and evaluating an outer function of linear sequential quantum query complexity each take $\Theta(\max\{1,t/p\}Q_{\lceil p/t\rceil}(g))$ rounds. Serialization already gives the matching lower bound when $t\ge p$.
- **Section 13** proves $T_p\ge c Q_r(f)Q_r(g)/\sqrt p$ for $r=\lceil\sqrt p\rceil$. The resulting universal comparison and the identical-profile examples show that $S_p/p^{1/4}$ is an optimal profile estimate up to constants. Its worst-case multiplicative error has order $p^{1/4}$ even without a cap on either depth.
- **Section 14** sums the nested prefix projections $E_j$ to obtain a second lower bound for the binary path. The increments $D_j=E_j-E_{j-1}$, with $E_{-1}=0$, are mutually orthogonal.

## Reproduction

Run both commands in this directory. Tectonic compiles the self-contained source, including the bibliography and the two TikZ figures. The verifier uses Python 3.8 or newer and only the standard library.

```sh
tectonic main.tex
python3 -I -B -W error verify.py
```

Appendix A describes the checks. A successful run exits with status 0 and includes the following counts.

| Finite check | Passing cases |
| --- | ---: |
| Adversary matrices and query masks | 796 |
| Random-length Grover trials over all weights for lengths 1–100 | 5,150 |
| Elementary lower bound over individual splits | 221,426 |
| Reversible pairs of small tables | 4,096 |
| Incoming word pairs in the Fourier norm test | 16 |
| Fourier cut transitions | 41,301 |
| Rational interference probe calculations | 5,658 |
| Complex rational resolvent calculations | 2,320 |
| Dyadic triples in the scale bounds | 2,197 |
| Prefix matrices with query masks | 938 |

The program also checks hidden rows conditional on exposed prefixes, rounded parameters on selected grids, small Walsh transforms, parity traces, selector budgets, star identities and the descending search invariant. All test decisions use integers or rational numbers. Decimal ratios are for display.

The Fourier example checks degree for one unbalanced sign separately from permutations and retained mass. At $L=6$ it uses the cutoff $|E|\le1$, giving a maximum singleton hit fraction of $1/2$. The cutoff $L/256$ of Lemma 7.1 would admit only the empty set.

These are finite consistency checks. The probe tests concern Section 9. The resolvent and scale checks test scalar identities and inequalities in Section 13. The final row uses integer Schur complements to certify filtered matrix norms on the grid of step $1/16$ for seven small paths in Section 14. The phase correction, general matrix estimates, direct sums, universal bounds and equality of optimal query depths are proved analytically.

## Citation and license

Use [CITATION.cff](CITATION.cff) for citation metadata. The files are provided under the [MIT License](LICENSE).
