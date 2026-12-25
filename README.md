# A Tight Θ(√p) Gap for Fixed-Split Parallel Quantum Composition

**Qian Peng** ([ORCID](https://orcid.org/0009-0009-2486-2485)) and **Peiwei Wu** ([ORCID](https://orcid.org/0009-0008-3096-1669))  
December 24, 2026; expanded December 25, 2026  
[Correspondence](mailto:qianpeng@student.unimelb.edu.au) · [Manuscript](main.pdf) · [Source](main.tex) · [Finite checks](verify.py)

The [original deposit](https://doi.org/10.5281/zenodo.25574269) is catalogued as *Optimal Square-Root Refutations of Parallel Quantum Composition for Total Boolean Functions*. The manuscript in this directory includes further results on deterministic depth, fixed inner functions and exact profiles.

## Model and answer

At width $s$, $Q_s$ counts worst-case rounds of at most $s$ simultaneous XOR bit queries with error at most $1/3$ on every legal input. The query registers may be entangled. Input-independent operations are free. $D_s$ denotes deterministic depth. A depth bound $T$ permits at most $sT$ query slots and gives no bound on gate count, memory or the time to find a code or an adversary matrix.

For fresh disjoint blocks define

$$
S_p(f,g)=\min_{1\le q\le p} Q_q(f)Q_{\lceil p/q\rceil}(g),
\qquad T_p(f,g)=Q_p(f\circ g).
$$

The minimum is over integers. The [ITCS question of Carolan, Gilani and Vempati](https://doi.org/10.4230/LIPIcs.ITCS.2025.31) appears on p. 31:12 and in [§1.2 of the full text](https://arxiv.org/abs/2410.02665). Theorems 5.1 and 6.1 give

$$
\frac{S_p}{C\sqrt p}\le T_p\le C S_p.
$$

The inequalities include Boolean promise problems on the domain of legal blocks with a legal outer answer vector. Total functions attain a gap of order $\sqrt p$. This answers the composition question. The separate classical simulation conjecture in the ITCS paper is outside the result.

## Reading the paper

- **Sections 2–6** start with a binary path and parity. They prove the uniform comparison using joint masks, phase correction and a balanced product bound at width $\lceil\sqrt p\rceil$. Theorem 5.4 gives the depth for recovering all $t$ answers with bounded joint error, or just their parity, as $\Theta(\max\{1,t/p\}Q_{\lceil p/t\rceil}(g))$.
- **Sections 7–9** give the sharp examples for $p\ge2^{30}$. The verified path $J$ takes at most 61 deterministic rounds at width $p$. The coded path has matching upper and lower bounds under the window hypothesis of Theorem 8.2. Two outer functions have the same integer profile through $p$ at error $1/3$. Their depths after composition with $J$ differ by a factor of order $\sqrt p$. Theorem 14.3 gives a separate pair of equal arity with every outer variable relevant. Even with the arities and the full inner function, the optimal worst-case multiplicative error of profile estimation is $\Theta(p^{1/4})$.
- **Sections 10–13** analyze dense tables, binary addresses over OR, and monotone examples. At most $p$ inner bits suffice for a simultaneous gap of order $\sqrt p/\log(2p)$ for deterministic, randomized, exact quantum and bounded-error quantum queries. Theorem 13.3 proves the matching deterministic ceiling when $D_p(g)=1$. The estimate applies to the inner-width convention of [Conjecture 68 in the full text](https://arxiv.org/pdf/2410.02665#page=47) via the rounding comparison following the theorem.
- **Section 14** optimizes over nonconstant total outer functions. Set $b=Q_p(g)$, $a=\min\{p,Q_1(g)\}$ and $x=\lceil Q_1(g)/b\rceil$. The supremum of $S_p/T_p$ lies between $cQ_x(g)/b$ and $CQ_a(g)$. These bounds match up to constants for bounded $b$. A counterexample in the section explains why simply dividing the upper bound by $b$ fails for growing $b$.

| Class of inner functions | Worst gap | Optimal multiplicative error from profiles |
| --- | --- | --- |
| Nonconstant total Boolean | $\Theta(\sqrt p)$ | $\Theta(p^{1/4})$ |
| OR or AND on $m$ bits, $u=\min\{m,p\}$ | $\Theta(u^{1/4})$ | $\Theta(u^{1/8})$ |
| At most $p$ bits and $D_1(g)\le KQ_1(g)$, fixed $K\ge32$ | $\Theta_K(\sqrt{p/\log(2p)})$ | $\Theta_K((p/\log(2p))^{1/4})$ |

The table uses bounded-error quantum depth throughout. Without the sequential comparison in the last row, Corollary 14.6 reduces the gap and profile error to $\Theta(M(p))$ and $\Theta(\sqrt{M(p)})$, respectively. Here $M(p)$ is the maximum of $Q_{Q_1(g)}(g)$ over nonconstant total inner functions on at most $p$ bits. Its proved bounds are $\Omega(\sqrt{p/\log(2p)})$ and $O(\sqrt p)$.

## Reproduction

Run the following commands in this directory. The bibliography and both figures are in the LaTeX source. A first Tectonic run may need to fetch TeX resources. The verifier needs Python 3.8 or newer and only the standard library.

```sh
tectonic main.tex
python3 -I -B -W error verify.py
```

The verifier returns status zero on success. All decisions use integers or fractions. Decimal ratios are for display. The checks cover small filtered matrices, hidden rows, search trials, Walsh words, selector budgets, Fourier examples and algebraic identities. They also cover window charges by dynamic programming, the centered probe via binomial moments through degree ten, and width rounding for search blocks on both sides of $m=p$. The toy Fourier cutoff and the scalar scope of the resolvent calculations are explained in Appendix B. Finite checks do not establish the asymptotic results.

A separate Lean 4 development establishes unboundedness with a different binary-path family in a finite real Gram model. It does not prove the sharp gap, the general comparison, exact-profile examples or the further extremal theorems. No Lean files or external certificates are required to compile the paper or run the verifier.

## License

The material is provided under the [MIT License](LICENSE).
