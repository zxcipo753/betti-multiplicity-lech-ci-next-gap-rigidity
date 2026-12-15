# Individual Betti–Multiplicity Inequalities, Betti- and Type-Strengthened Lech's Conjecture with Complete-Intersection Equality Rigidity, and Next-Gap $2^d + 2$ Rigidity Across All Characteristics

**Peiwei Wu and Qian Peng**  
December 15, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify/verify.py)

A tiny complex over a Noetherian local ring of dimension $d$ is a finite free complex in degrees $0,\ldots,d$ with nonzero homology of finite length. Its alternating tails $r_i=\sum_{j=i}^d(-1)^{j-i}b_j$ record the ranks of the differentials off the closed point.

## Results

- **Theorem A.** Over a complete local ring, $\binom{d-1}{i-1}\chi_\infty(P)\ge r_i e(R)$ and $\binom dj\chi_\infty(P)\ge b_j e(R)$ for minimal tiny complexes. The primary-ideal estimate allows different orders for every differential and is sharp on pure resolutions.
- **Theorem B and Corollary B.1.** The corresponding bounds with $\ell_R H_0(P)$ in place of $\chi_\infty(P)/e(R)$ hold over arbitrary local rings. The paper gives a Hilbert–Kunz refinement in positive residue characteristic. If $H_0(P)$ is the residue field, the ring is regular and the minimal complex is Koszul.
- **Theorem C.** For a flat local map $R\to S$ with Cohen–Macaulay closed fiber $F$ of codimension $h$, the multiplicity ratio is at least both $\operatorname{type}(F)$ and $\beta(F)/2^h$. Equality in Lech's inequality forces a complete intersection. A ratio below two forces a Gorenstein fiber. For arbitrary fibers these conclusions hold at the top-dimensional minimal primes of the completed fiber.
- **Theorem D.** At total rank $2^d+2$, no minimal tiny complex exists in dimensions three or four. In every dimension $d\ge3$, existence at this total would contradict an individual Buchsbaum–Eisenbud–Horrocks bound. The paper also gives a tensor-square estimate and studies Koszul rigidity for graded complexes and differential modules.

The proof builds on the [total rank bound in mixed characteristic](https://doi.org/10.5281/zenodo.25218053) and the [equality theorem and blowup estimate](https://doi.org/10.5281/zenodo.25223652). Existence at the next total in dimensions $d\ge5$ is left open.

## Build and verify

From the repository root, run

```sh
tectonic main.tex
python3 -O -I -W error -B verify/verify.py
```

The bibliography is embedded in `main.tex`. The program uses the Python 3.8+ standard library. Each failed check raises `RuntimeError` even under `-O`.

## Scope of the computations

The seven suites check rational shift identities, including 1,117 pure-diagram tails, length and monomial counts, closed-fiber Betti convolutions, rank exclusions through dimension four and BEH excess patterns through dimension twelve. They also test divided-power differentials, a Pfaffian identity, and four examples of tensor-square image lengths.

The graded tests compare entry ideals and multiply both polynomial differential matrices. For the folded example they compute homology in weights 0 through 16 over the rationals and in characteristics two and three. The entry ideal has colength seven. The proof in Section 9 computes the full even homology, of length eight, and proves that the odd homology vanishes. The general theorems use no computational cutoff.
