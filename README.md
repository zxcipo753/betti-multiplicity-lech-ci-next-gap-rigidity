# Individual Betti–Multiplicity Inequalities, Betti- and Type-Strengthened Lech's Conjecture with Complete-Intersection Equality Rigidity, and Next-Gap $2^d + 2$ Rigidity Across All Characteristics

**Peiwei Wu and Qian Peng**  
December 15, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify/verify.py)

A tiny complex over a Noetherian local ring of dimension $d$ is a finite free complex in degrees $0,\ldots,d$ with nonzero homology of finite length. Its alternating tails $r_i=\sum_{j=i}^d(-1)^{j-i}b_j$ record the ranks of the differentials off the closed point.

## Results

- **Theorem A.** Over a complete local ring, $\binom{d-1}{i-1}\chi_\infty(P)\ge r_i e(R)$ and $\binom dj\chi_\infty(P)\ge b_j e(R)$ for minimal tiny complexes. The general estimate allows a prescribed primary ideal $J$ and separate differential orders. Completed pure resolutions attain the bounds for their degree gaps with $J=\mathfrak m$. For parameters $w$, the Koszul complex on $w_1^s,\ldots,w_d^s$ attains them with $J=(w)$ and all orders $s$.
- **Theorem B and Corollary B.1.** Replacing $\chi_\infty(P)/e(R)$ by $\ell_R H_0(P)$ gives bounds over arbitrary local rings. For complete domains the improvement factor is $e(R)/e_{\mathrm{HK}}(R)$ in positive characteristic and $e(R)/\eta_C(R)$ for the chosen normalizations in mixed characteristic. If $H_0(P)$ is the residue field, the ring is regular and the minimal summand is Koszul.
- **Theorem C.** For a flat local map $R\to S$ with Cohen–Macaulay closed fiber $F$ of codimension $h$, the multiplicity ratio is at least both $\operatorname{type}(F)$ and $\beta(F)/2^h$. The type bound follows from the degree-zero estimate on the reversed dual. The full tail and term estimates give the total Betti bound and force a complete intersection at equality. A ratio below two forces a Gorenstein fiber. For $h\le4$ a non-complete-intersection fiber gives a ratio of at least $3/2$. For arbitrary fibers the rigidity conclusions hold at the top-dimensional minimal primes of the completed fiber.
- **Theorem D.** No minimal tiny complex of total rank $2^d+2$ exists in dimensions three or four. In every dimension $d\ge3$, existence at this fixed total is equivalent to existence of a Buchsbaum–Eisenbud–Horrocks counterexample at the same total. Existence for general $d\ge5$ remains open.

The proofs build on the [total rank bound in mixed characteristic](https://doi.org/10.5281/zenodo.25218053) and the [equality theorem and blowup estimate](https://doi.org/10.5281/zenodo.25223652). Retaining the excess in the earlier tensor-square argument gives a quantitative bound. The paper identifies the exact image contribution and a family with deficit one. It also treats graded Koszul rigidity and gives a minimal rank-eight free flag whose complete-intersection homology has length eight. The flag is not isomorphic to a folded Koszul complex.

## Build and verify

From the repository root, run

```sh
tectonic main.tex
python3 -O -I -W error -B verify/verify.py
```

The bibliography is embedded in `main.tex`. The program uses the Python 3.8+ standard library. Each failed check raises `RuntimeError` even under `-O`.

## Scope of the computations

The seven suites use exact arithmetic. The general theorems are proved in the paper.

1. **Shifts and diagrams.** Integer and rational calculations check uniform shifts, selected Vandermonde cancellations and 1,117 tail identities on 311 primitive integral pure diagrams. Realization of a diagram may require scaling. For example, shifts $(0,1,3,4)$ give primitive ranks $(1,2,2,1)$ with $r_2=1$, below the necessary bound of two.
2. **Length examples.** Monomial counts and rational comparisons test selected colength and multiplicity formulas. Corollary B.1 is proved separately in the text.
3. **Closed fibers.** The tests convolve supplied Betti tuples, compare normalized tails and small-codimension ratios, and count monomials for the non-Cohen–Macaulay fiber example. They assume the geometric data of the flat maps.
4. **Fixed total.** Given the proved rank obstructions, the program enumerates numerical candidates at $2^d+2$ through dimension four and the two excess indices allowed by the individual bounds in dimensions three through twelve.
5. **Tate and alternating differentials.** For $d=2,3,4$ the original Koszul-boundary tests check $\partial^2=0$ over $\mathbb Z,\mathbb F_2,\mathbb F_3$. Over $\mathbb F_2,\mathbb F_3,\mathbb F_5$ the model $C=k[x_1,\ldots,x_d,y]/(y^2)$ uses $K=K(x_1,\ldots,x_d,y;C)$ and $w=ye_y$. The program checks $\partial^2=0$, tests that $w$ is a cycle outside the boundaries and compares homology before and after adjoining $T$ in weights zero through eight. Variables and exterior generators have weight one and $T^{(a)}$ has weight $2a$. Only $k$ in degree zero survives in these weights. One alternating matrix is tested for its integral Pfaffian identities and its rank over $\mathbb Q,\mathbb F_2$.
6. **Tensor square.** For $N_0=k[x,y]/(x^n,xy,y^n)$ and $n=2,3,5,10$, exact column reduction over $\mathbb Q,\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$ gives $\operatorname{rank}_k(\partial_2\otimes N_0)=2n-2=L-1$. The deficit is one.
7. **Graded and folded examples.** Rational linear algebra checks the graded coefficient obstructions. Both matrix products vanish over $\mathbb Z[x,y,z]$. The free-flag homology is computed through weight 16 over $\mathbb Q,\mathbb F_2,\mathbb F_3$, with variables of weight two and exterior generators of weight one. The entry ideal has colength seven. Section 9 proves the full homology calculation.
