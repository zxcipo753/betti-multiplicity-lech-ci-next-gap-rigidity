#!/usr/bin/env python3
"""Seven finite checks for the Betti and multiplicity inequalities.

All computations use integer, rational or finite-field arithmetic. Collections
of numerical Betti diagrams are tests of formulas, not existence assertions.
"""

import math
from fractions import Fraction
from itertools import combinations, product


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def column_rank(columns, prime=0):
    """Sparse column reduction over Q or a prime field. Rows may have arbitrary keys."""
    pivots = {}

    def scalar(x):
        return x % prime if prime else Fraction(x)

    for col in columns:
        v = {row: scalar(x) for row, x in col.items() if scalar(x)}
        while v:
            r = min(v)
            c = v[r]
            if r not in pivots:
                inv = pow(c, -1, prime) if prime else 1 / c
                pivots[r] = {i: scalar(t * inv) for i, t in v.items()}
                break
            for i, t in pivots[r].items():
                b = scalar(v.get(i, 0) - c * t)
                if b:
                    v[i] = b
                else:
                    v.pop(i, None)
    return len(pivots)


def compute_D_i(a, i):
    """Exact D_i(a_0,...,a_d) = sum_{j=i}^d prod_{m != j} 1/(a_m - a_j)."""
    d = len(a) - 1
    total = Fraction(0)
    for j in range(i, d + 1):
        denom = 1
        for m in range(d + 1):
            if m != j:
                denom *= a[m] - a[j]
        total += Fraction(1, denom)
    return total


def hk_pure_diagram(a):
    """Primitive integral Herzog-Kuhl diagram, its tails and formal length C/d!.

    A resolution may require a positive multiple of the primitive diagram.
    The moment and tail identities alone do not establish realizability.
    """
    d = len(a) - 1
    raw = []
    for j in range(d + 1):
        prod = 1
        for m in range(d + 1):
            if m != j:
                prod *= abs(a[m] - a[j])
        raw.append(Fraction(1, prod))
    lcm_den = 1
    for v in raw:
        lcm_den = lcm_den // math.gcd(lcm_den, v.denominator) * v.denominator
    ints = [int(v * lcm_den) for v in raw]
    g = 0
    for x in ints:
        g = math.gcd(g, x)
    b = [x // g for x in ints]
    C = Fraction(b[0], raw[0])  # b_j = C / prod_{m!=j} |a_m - a_j|
    # The Euler relation and higher moment conditions for a pure diagram.
    check(
        sum((-1) ** j * b[j] for j in range(d + 1)) == 0,
        "Failed condition: sum((-1) ** j * b[j] for j in range(d + 1)) == 0",
    )
    for v in range(1, d + 1):
        moment = sum((-1) ** j * a[j] ** v * b[j] for j in range(d + 1))
        check(moment == (0 if v < d else (-1) ** d * C), f"pure moment {v} for {a}")
    # Tails r_i = sum_{j=i}^d (-1)^{j-i} b_j
    r = [sum((-1) ** (j - i) * b[j] for j in range(i, d + 1)) for i in range(1, d + 1)]
    L = C / math.factorial(d)
    return b, r, L


def test_theorem_A_proposition_C_exactness():
    print("[1/7] Theorem A. Shift signs, interpolation and pure diagrams")
    # 1a. Uniform shifts a_j = j*s: verify D_i = (-1)^i / (d! s^d) * C(d-1, i-1)
    for d in range(1, 7):
        for s in [1, 2, 3, 5]:
            a = [j * s for j in range(d + 1)]
            for i in range(1, d + 1):
                Di = compute_D_i(a, i)
                expected = Fraction(
                    (-1) ** i * math.comb(d - 1, i - 1), math.factorial(d) * (s**d)
                )
                check(
                    Di == expected,
                    f"Mismatch at d={d}, s={s}, i={i}: {Di} != {expected}",
                )
                check(((-1) ** i) * Di > 0, "Failed condition: ((-1) ** i) * Di > 0")

    # 1b. Unequal shifts and numerical equalities on integral pure diagrams.
    # The primitive diagram below fails the necessary r_2 >= d-1 in dimension 3.
    b, r, _ = hk_pure_diagram((0, 1, 3, 4))
    check(b == [1, 2, 2, 1] and r[1] == 1, "primitive diagram obstruction")
    diagrams = 0
    checked = 0
    for d in range(1, 6):
        max_val = 9 if d <= 4 else 8
        for rest in combinations(range(1, max_val + 1), d):
            a = (0,) + rest
            _b, r, L = hk_pure_diagram(a)
            diagrams += 1
            for i in range(1, d + 1):
                Di = compute_D_i(a, i)
                check(((-1) ** i) * Di > 0, "Failed condition: ((-1) ** i) * Di > 0")
                bound = Fraction(r[i - 1], math.factorial(d)) / abs(Di)
                check(
                    bound == L, f"Pure diagram at a={a}, i={i}: bound={bound}, L={L}"
                )
                checked += 1

    check(diagrams == 311 and checked == 1117, f"pure counts {diagrams}, {checked}")

    # 1c. Verify Vandermonde exact averaging identities for unequal shifts (d=1..5)
    for d in range(1, 6):
        a = tuple(sum(range(1, j + 1)) for j in range(d + 1))  # e.g. (0, 1, 3, 6, ...)
        blocks = [list(range(-a[l], -a[l - 1])) for l in range(1, d + 1)]
        for i in range(1, d + 1):
            occ_blocks = [blocks[l - 1] for l in range(1, d + 1) if l != i]
            # Sum over u in product of occupied blocks with Vandermonde weight Delta(u) > 0
            # u_1 > u_2 > ... > u_{d-1} since blocks are ordered from rightmost to leftmost
            denom_w = 0
            block_sums = {l: 0 for l in range(1, d + 1)}
            for u in product(*occ_blocks):
                check(
                    all(u[k] > u[k + 1] for k in range(len(u) - 1)),
                    "Failed condition: all(u[k] > u[k + 1] for k in range(len(u) - 1))",
                )
                delta_u = 1
                for h in range(len(u)):
                    for k in range(h + 1, len(u)):
                        delta_u *= u[h] - u[k]
                check(delta_u > 0, "Failed condition: delta_u > 0")
                denom_w += delta_u
                for l in range(1, d + 1):
                    for t in blocks[l - 1]:
                        pu = 1
                        for uh in u:
                            pu *= t - uh
                        block_sums[l] += delta_u * pu
            for l in range(1, d + 1):
                if l != i:
                    check(
                        block_sums[l] == 0,
                        f"Block {l} failed to cancel for omitted block {i}",
                    )
                else:
                    c_val = -Fraction(d * block_sums[i], denom_w)
                    Di = compute_D_i(a, i)
                    check(c_val * Di == 1, f"Interpolation c*D_i != 1: {c_val} * {Di}")
    print(
        f"    PASSED ({checked} pure-diagram tail identities + Vandermonde exact averaging verified)."
    )


def test_theorem_B_length_examples():
    print("[2/7] Theorem B. Colengths and a non-Cohen-Macaulay example")
    # Example 1: R/(x^2, xy, y^2) over k[[x,y]]: d=2, b=(1,3,2), r=(1,2), a=(0,2,3), L=3
    a = (0, 2, 3)
    r = (1, 2)
    L = Fraction(3)
    for i in [1, 2]:
        Di = compute_D_i(a, i)
        bound = Fraction(r[i - 1], 2) / abs(Di)
        check(L >= bound and bound == 3, "Failed condition: L >= bound and bound == 3")

    # In R = k + (x,y)^2 k[[x,y]], the generators of m have degrees 2 and 3.
    def standard_monomials(gens, bound):
        def in_R(a, b):
            return min(a, b) >= 0 and a + b != 1

        return {
            (a, b)
            for a, b in product(range(bound), repeat=2)
            if in_R(a, b) and not any(in_R(a - i, b - j) for i, j in gens)
        }

    lengths = []
    for n in [5, 10, 15, 20]:
        count = sum(
            1
            for a, b in product(range(2 * n), repeat=2)
            if a + b < 2 * n and a + b != 1
        )
        check(count == 2 * n * n + n - 2, f"Hilbert function at {n}")
        lengths.append(count)
    # The second forward difference at 5 (step 5) uses 5,10,15.
    e_R = Fraction(lengths[2] - 2 * lengths[1] + lengths[0], 25)
    check(e_R == 4, "multiplicity of k+(x,y)^2")
    for q in [2, 3, 4, 5, 8, 9]:
        gens = [(i * q, (t - i) * q) for t in (2, 3) for i in range(t + 1)]
        count = len(standard_monomials(gens, 2 * q + 2))
        check(count == 3 * q * q + 4, f"Frobenius colength at {q}")
    e_HK_R = Fraction(count - 4, q * q)
    basis = standard_monomials([(2, 0), (0, 2)], 4)
    check(
        basis == {(0, 0), (1, 1), (3, 0), (2, 1), (1, 2), (0, 3)},
        "parameter quotient basis",
    )
    L_H0 = len(basis)
    check(L_H0 >= e_R / e_HK_R == Fraction(4, 3), "Hilbert-Kunz factor")
    check(L_H0 * e_HK_R >= 4 >= e_R, "parameter comparison")

    # Example 3: R/m^2 over k[[x_1,...,x_d]] (d=2..6): L = d+1, b_1 = C(d+1, 2), a = (0, 2, 3, ..., d+1)
    for d in range(2, 7):
        a = (0,) + tuple(range(2, d + 2))
        b, r, L = hk_pure_diagram(a)
        # Compare the diagram with the known numbers for R/m^2.
        check(
            b[0] == 1 and b[1] == math.comb(d + 1, 2) and L == d + 1,
            "Failed condition: b[0] == 1 and b[1] == math.comb(d + 1, 2) and L == d + 1",
        )
        for i in range(1, d + 1):
            check(
                L == Fraction(r[i - 1], math.factorial(d)) / abs(compute_D_i(a, i)),
                "Failed condition: L == Fraction(r[i - 1], math.factorial(d)) / abs(compute_D_i(a, i))",
            )
        # Uniform bound: C(d, j) * L >= b_j
        for j in range(d + 1):
            check(
                math.comb(d, j) * L >= b[j],
                "Failed condition: math.comb(d, j) * L >= b[j]",
            )
    print("    PASSED (powers of the maximal ideal and counts in k+(x,y)^2).")


def convolve_koszul(beta_P, m):
    """Betti numbers of K_m tensor P, where K_m has Betti numbers C(m, a)."""
    h = len(beta_P) - 1
    d = m + h
    b = [0] * (d + 1)
    for a in range(m + 1):
        ca = math.comb(m, a)
        for k in range(h + 1):
            b[a + k] += ca * beta_P[k]
    r = [sum((-1) ** (j - i) * b[j] for j in range(i, d + 1)) for i in range(1, d + 1)]
    return b, r


def test_theorem_C_lech_strengthening():
    print("[3/7] Theorem C. Fiber ranks, multiplicities and type")
    # 3a. Verify Pascal averaging property: adding a redundant regular variable to Q
    # preserves beta/2^h and type, and weakens (never strengthens) max_i r_i / C(d-1, i-1)
    test_bettis = [
        (1, 3, 2),  # codim 2 non-CI (type 2)
        (1, 5, 5, 1),  # codim 3 Gorenstein non-CI (type 1)
        (1, 4, 5, 2),  # codim 3 non-Gorenstein (type 2)
        (1, 6, 10, 6, 1),  # symmetric numerical pattern in codimension 4
        (1, 5, 10, 10, 4),  # numerical pattern in codimension 4
    ]
    for beta_P in test_bettis:
        h = len(beta_P) - 1
        beta_P_ext, _ = convolve_koszul(beta_P, 1)  # add 1 extra regular variable to Q
        check(
            Fraction(sum(beta_P), 2**h) == Fraction(sum(beta_P_ext), 2 ** (h + 1)),
            "Failed condition: Fraction(sum(beta_P), 2 ** h) == Fraction(sum(beta_P_ext), 2 ** (h + 1))",
        )
        check(
            beta_P[-1] == beta_P_ext[-1],
            "Failed condition: beta_P[-1] == beta_P_ext[-1]",
        )
        for m in [0, 1, 2, 3]:
            b1, r1 = convolve_koszul(beta_P, m)
            b2, r2 = convolve_koszul(beta_P_ext, m)
            check(
                b2 == [x + y for x, y in zip([0] + b1, b1 + [0])], "Pascal convolution"
            )
            d1 = m + h
            d2 = m + h + 1
            max1 = max(
                Fraction(r1[i - 1], math.comb(d1 - 1, i - 1)) for i in range(1, d1 + 1)
            )
            max2 = max(
                Fraction(r2[i - 1], math.comb(d2 - 1, i - 1)) for i in range(1, d2 + 1)
            )
            check(
                max1 >= max2,
                f"Expected minimal Q to be >= non-minimal Q: {max1} < {max2}",
            )
            # Verify r_d = type(S/mS) and average = beta(P) / 2^h
            check(r1[-1] == beta_P[-1], "Failed condition: r1[-1] == beta_P[-1]")
            avg = Fraction(sum(b1), 2**d1)
            check(
                avg == Fraction(sum(beta_P), 2**h),
                "Failed condition: avg == Fraction(sum(beta_P), 2 ** h)",
            )
            check(max1 >= avg, "Failed condition: max1 >= avg")
            check(max1 >= beta_P[-1], "Failed condition: max1 >= beta_P[-1]")
            for j, bj in enumerate(b1):
                check(
                    max1 * math.comb(d1, j) >= bj,
                    f"term estimate for {beta_P}, {m}, {j}",
                )

    # 3b. Numerical data of flat local maps. The tuples and multiplicities
    # of the first three examples are inputs to the convolution checks.
    # (i) R = k[[t]] -> S = k[[t,x]]/(x^2 - t) = k[[x]]: e(R)=1, e(S)=1, fiber k[x]/(x^2) CI (1,1)
    check(convolve_koszul((1, 1), 1) == ([1, 2, 1], [1, 1]), "ramified regular example")
    # (ii) R = k[[t]] -> S = k[[t,x,y]]/(x^2, xy, y^2): e(R)=1, e(S)=3, fiber (1,3,2), type=2, beta/4=3/2
    b_ii, r_ii = convolve_koszul((1, 3, 2), 1)
    check(
        b_ii == [1, 4, 5, 2] and r_ii == [1, 3, 2],
        "Failed condition: b_ii == [1, 4, 5, 2] and r_ii == [1, 3, 2]",
    )
    check(
        3 >= max(Fraction(r_ii[i - 1], math.comb(2, i - 1)) for i in range(1, 4)),
        "Failed condition: 3 >= max(Fraction(r_ii[i - 1], math.comb(2, i - 1)) for i in range(1, 4))",
    )
    # (iii) Deformation of the twisted cubic cone: R = k[[t]] -> S = k[[t,x,y,z,w]]/I_2([[x,y,z],[y,z+t,w]])
    # dim S = 3, closed fiber is twisted cubic cone (dim 2, CM, codim 2, beta=(1,3,2), type=2), e(S)=3, e(R)=1
    b_iii, r_iii = convolve_koszul((1, 3, 2), 3)
    check(
        b_iii == [1, 6, 14, 16, 9, 2] and r_iii[-1] == 2,
        "Failed condition: b_iii == [1, 6, 14, 16, 9, 2] and r_iii[-1] == 2",
    )
    check(
        3 >= max(Fraction(r_iii[i - 1], math.comb(4, i - 1)) for i in range(1, 6)),
        "Failed condition: 3 >= max(Fraction(r_iii[i - 1], math.comb(4, i - 1)) for i in range(1, 6))",
    )
    # (iv) Sharp non-CM closed fiber counterexample: R = k[[t]] -> S = k[[t,x,y]]/(x^2, xy)
    # Verify the Hilbert function of S / n^N for N=1..11.
    # Monomials in k[t,x,y]/(x^2, xy) of degree k:
    # k=0: 1 (count 1)
    # k>=1: t^a y^b with a+b=k (count k+1), PLUS t^{k-1} x (count 1) => total k+2.
    # sum_{k=0}^{N-1} dim_k = 1 + sum_{k=1}^{N-1} (k+2) = 1 + (N-1)(N+4)/2 = N^2/2 + (3/2)N - 1
    # Leading term is (1/2) N^2 = e(S) * N^2 / 2! => e(S) = 1 = e(R).
    for N in range(1, 12):
        # Count monomials t^a x^b y^c with a+b+c < N, NOT divisible by x^2 or xy
        cnt = 0
        for a in range(N):
            for b in range(N - a):
                for c in range(N - a - b):
                    if b >= 2 or (b >= 1 and c >= 1):
                        continue
                    cnt += 1
        expected = (N * N + 3 * N - 2) // 2
        check(
            cnt == expected, f"Hilbert function mismatch at N={N}: {cnt} != {expected}"
        )
    # And in closed fiber S/tS = k[[x,y]]/(x^2, xy): x is killed by (x, y) = maximal ideal.
    # So depth(S/tS) = 0 < 1 = dim(S/tS), hence NOT CM and NOT CI.
    # At minimal prime q = (t, x): (S/tS)_{(x)} = k((y))[x]/(x) = k((y)) is regular (CI).

    # 3c. Verify codim <= 4 non-CI gap e(S) >= (3/2) e(R)
    # Non-Gorenstein => type >= 2 => e(S) >= 2 e(R) >= (3/2) e(R).
    # Gorenstein (b_0 = b_h = 1, b_j = b_{h-j}):
    #   h=1: always CI
    #   h=2: b_1 = 2 => CI
    #   h=3: b_1 odd, >3 => b_1 >= 5 => beta = 2+2*b_1 >= 12 = (3/2)*2^3
    #   h=4: b_1 != 4 (non-CI), b_1 != 5 (Kunz) => b_1 = b_3 >= 6 => r_2 = r_3 = b_1 - 1 >= 5 => sum(r) >= 12 => beta >= 24 = (3/2)*2^4
    for beta in [(1, 5, 5, 1), (1, 6, 10, 6, 1)]:
        check(
            Fraction(sum(beta), 2 ** (len(beta) - 1)) == Fraction(3, 2),
            "low-codimension ratio",
        )
    print(
        "    PASSED (fiber Betti convolutions, Pascal comparison, numerical examples and monomial counts)."
    )


def test_theorem_D_next_gap_and_beh_equivalence():
    print("[4/7] Theorem D. Next-total rank tuples and BEH exclusions")

    # 4a. Exhaustive enumeration of ALL integer tail vectors r=(r_1,...,r_d) with sum(b)=2^d+2 for d=1..4
    # obeying ONLY Eagon-Northcott (r_1>=1, r_d>=1, r_2>=d-1, r_{d-1}>=d-1),
    # Koszul end-rigidity ((b_0,b_1)!=(1,d), (b_d,b_{d-1})!=(1,d)),
    # and Balanced Big CM Buchsbaum-Eisenbud / Kunz (no (1, d+1, ..., 1))
    def alive_2d_plus_2(d):
        target_r_sum = 2 ** (d - 1) + 1
        lbs = [1] * d
        if d >= 2:
            lbs[1] = max(lbs[1], d - 1)
            lbs[d - 2] = max(lbs[d - 2], d - 1)
        rem = target_r_sum - sum(lbs)
        check(rem >= 0, "Failed condition: rem >= 0")
        survivors = []

        def rec(idx, left, cur):
            if idx == d - 1:
                r = tuple(cur + [lbs[idx] + left])
                b = tuple([r[0]] + [r[k] + r[k + 1] for k in range(d - 1)] + [r[-1]])
                if (b[0] == 1 and b[1] == d) or (b[-1] == 1 and b[-2] == d):
                    return
                if (
                    d >= 2
                    and b[0] == 1
                    and b[-1] == 1
                    and (b[1] == d + 1 or b[-2] == d + 1)
                ):
                    return
                survivors.append((r, b))
                return
            for add in range(left + 1):
                rec(idx + 1, left - add, cur + [lbs[idx] + add])

        rec(0, rem, [])
        return survivors

    check(
        alive_2d_plus_2(1) == [((2,), (2, 2))],
        "Failed condition: alive_2d_plus_2(1) == [((2,), (2, 2))]",
    )
    check(
        alive_2d_plus_2(2) == [((1, 2), (1, 3, 2)), ((2, 1), (2, 3, 1))],
        "Failed condition: alive_2d_plus_2(2) == [((1, 2), (1, 3, 2)), ((2, 1), (2, 3, 1))]",
    )
    check(alive_2d_plus_2(3) == [], "Failed condition: alive_2d_plus_2(3) == []")
    check(alive_2d_plus_2(4) == [], "Failed condition: alive_2d_plus_2(4) == []")

    # 4b. BEH exclusion at 2^d + 2 for d=3..12:
    # Check ALL nonnegative c=(c_0,...,c_d) with sum(c)=2, sum((-1)^j c_j)=0
    for d in range(3, 13):
        evens = [j for j in range(d + 1) if j % 2 == 0]
        odds = [j for j in range(d + 1) if j % 2 == 1]
        for je in evens:
            for jo in odds:
                b = [
                    math.comb(d, j) + (1 if j == je else 0) + (1 if j == jo else 0)
                    for j in range(d + 1)
                ]
                check(sum(b) == 2**d + 2, "Failed condition: sum(b) == 2 ** d + 2")
                check(
                    sum((-1) ** j * b[j] for j in range(d + 1)) == 0,
                    "Failed condition: sum((-1) ** j * b[j] for j in range(d + 1)) == 0",
                )
                r = [
                    sum((-1) ** (j - i) * b[j] for j in range(i, d + 1))
                    for i in range(1, d + 1)
                ]
                killed = (
                    (b[0] == 1 and b[1] == d)
                    or (b[-1] == 1 and b[-2] == d)
                    or (r[1] < d - 1)
                    or (r[d - 2] < d - 1)
                    or (b[0] == 1 and b[1] == d + 1 and b[-1] == 1)
                )
                check(killed, f"BEH tuple survived at d={d}: b={b}, r={r}")
    print(
        "    PASSED (d=1,2 classification, d=3,4 empty, BEH patterns excluded for d=3..12)."
    )


def check_tate_homology(d, max_weight=8):
    """Full weight slices over k[x_1,...,x_d,y]/(y^2), with w = y e_y.

    Monomials have ordinary degree, each exterior generator has weight 1,
    and T^(a) has weight 2a. Both parts of the differential preserve weight.
    A basis key is (exponent tuple ending in the y exponent, wedge mask, a).
    """
    y_bit = 1 << d
    zero = (0,) * (d + 1)
    y = (0,) * d + (1,)

    def monomials(degree, xs_left):
        if xs_left == 0:
            if degree <= 1:
                yield (degree,)
            return
        for i in range(degree + 1):
            for tail in monomials(degree - i, xs_left - 1):
                yield (i,) + tail

    def differential(exps, mask, a):
        col = {}
        sign = 1
        for i in range(d + 1):
            bit = 1 << i
            if mask & bit:
                if bit != y_bit or not exps[-1]:  # y^2 = 0
                    target = exps[:i] + (exps[i] + 1,) + exps[i + 1:]
                    col[target, mask ^ bit, a] = sign
                sign = -sign
        # e_y is last, so right exterior multiplication needs no reordering.
        if a and not mask & y_bit and not exps[-1]:
            col[exps[:-1] + (1,), mask | y_bit, a - 1] = sign
        return col

    mons = [list(monomials(t, d)) for t in range(max_weight + 1)]
    for weight in range(max_weight + 1):
        by_degree = [[] for _ in range(weight + 1)]
        for mask in range(2 * y_bit):
            wedge = bin(mask).count("1")
            for a in range((weight - wedge) // 2 + 1):
                degree = wedge + 2 * a
                for exps in mons[weight - degree]:
                    by_degree[degree].append((exps, mask, a))
        columns = {key: differential(*key) for part in by_degree for key in part}
        for degree, part in enumerate(by_degree):
            targets = set(by_degree[degree - 1]) if degree else set()
            for key in part:
                square = {}
                for mid, c in columns[key].items():
                    check(mid in targets, f"Tate degree or weight at {key}")
                    for row, v in columns[mid].items():
                        square[row] = square.get(row, 0) + c * v
                # Integer coefficients give the square over all three fields.
                check(not any(square.values()), f"Tate square at d={d}, {key}")

        if weight and weight % 2 == 0:
            a = weight // 2
            check(columns[zero, 0, a] == {(y, y_bit, a - 1): 1}, f"d(T^({a}))")

        for prime in (2, 3, 5):
            context = f"d={d}, p={prime}, weight={weight}"
            for koszul_only in (True, False):
                parts = [[columns[key] for key in part if not koszul_only or key[2] == 0]
                         for part in by_degree]
                ranks = [column_rank(cols, prime) for cols in parts] + [0]
                if koszul_only and weight == 2:
                    # Confirm the actual cycle killed by d(T) is not a boundary.
                    w = (y, y_bit, 0)
                    check(not columns[w], f"w is not a cycle: {context}")
                    check(column_rank(parts[2] + [{w: 1}], prime) == ranks[2] + 1,
                          f"w is a Koszul boundary: {context}")
                for degree, part in enumerate(parts):
                    hom = len(part) - ranks[degree] - ranks[degree + 1]
                    expected = int((weight, degree) == (0, 0) or
                                   (koszul_only and (weight, degree) == (2, 1)))
                    check(hom == expected,
                          f"{context}, K only={koszul_only}, H_{degree} has dimension {hom}")


def test_tate_and_be_algebra():
    print("[5/7] Theorem D. Tate differentials, homology and an alternating matrix")

    # 5a. These cycles are Koszul boundaries. They test signs and d^2 only.
    # Basis of K_k: subsets S of {0..d} of size k (represented as bitmask)
    def check_tate(d, mod):
        n = d + 1

        def red(val):
            return val % mod if mod else val

        # Pick g_0,...,g_d and w_0,...,w_d with sum g_a w_a = 0
        g = [2, 3, 5, 7, 11][:n]
        w = [0] * n
        w[0] = g[1]
        w[1] = -g[0]
        if n >= 4:
            w[2] = g[3]
            w[3] = -g[2]
        if n == 5:
            w[0] += g[4]
            w[4] = -g[0]
        check(
            sum(g[a] * w[a] for a in range(n)) == 0,
            "Failed condition: sum(g[a] * w[a] for a in range(n)) == 0",
        )

        # Represent element of K<T> as dict (mask, p_T) -> coeff
        def diff_K(mask):
            res = {}
            pos = 0
            for a in range(n):
                if mask & (1 << a):
                    sign = -1 if (pos % 2 == 1) else 1
                    new_mask = mask ^ (1 << a)
                    res[new_mask] = red(res.get(new_mask, 0) + sign * g[a])
                    pos += 1
            return {k: v for k, v in res.items() if v != 0}

        def wedge_with_w(mask):
            # omega ^ w = sum_a w_a * (omega ^ e_a)
            res = {}
            for a in range(n):
                if w[a] == 0 or (mask & (1 << a)):
                    continue
                # count bits > a in mask for sign of moving e_a past them
                higher = bin(mask >> (a + 1)).count("1")
                sign = -1 if (higher % 2 == 1) else 1
                new_mask = mask | (1 << a)
                res[new_mask] = red(res.get(new_mask, 0) + sign * w[a])
            return {k: v for k, v in res.items() if v != 0}

        def diff_KT(elem):
            out = {}
            for (mask, pT), coeff in elem.items():
                if coeff == 0:
                    continue
                deg_omega = bin(mask).count("1")
                for nm, c2 in diff_K(mask).items():
                    key = (nm, pT)
                    out[key] = red(out.get(key, 0) + coeff * c2)
                if pT > 0:
                    sgn = -1 if (deg_omega % 2 == 1) else 1
                    for nm, c2 in wedge_with_w(mask).items():
                        key = (nm, pT - 1)
                        out[key] = red(out.get(key, 0) + coeff * sgn * c2)
            return {k: v for k, v in out.items() if v != 0}

        # Check d^2 = 0 on every basis element (mask, pT) for pT in 0..3
        for mask in range(1 << n):
            for pT in range(4):
                d2 = diff_KT(diff_KT({(mask, pT): 1}))
                check(
                    d2 == {},
                    f"d^2 != 0 at d={d}, mod={mod}, mask={mask}, pT={pT}: {d2}",
                )

    for d, mod in product((2, 3, 4), (0, 2, 3)):
        check_tate(d, mod)

    # 5b. Test the nonzero H_1 class and its cancellation after adjoining T.
    for d in (2, 3, 4):
        check_tate_homology(d)

    # 5c. Alternation, Pfaffian kernel and rank for one matrix over Q and F_2.
    # Take one 5x5 skew-symmetric matrix M over Z with Pfaffians p_1..p_5
    # Verify M * p = 0, p^T * M = 0, and rank(M) = 4 (even!) over both Q and F_2
    M = [
        [0, 1, 2, 3, 5],
        [-1, 0, 7, 11, 13],
        [-2, -7, 0, 17, 19],
        [-3, -11, -17, 0, 23],
        [-5, -13, -19, -23, 0],
    ]

    def pf4(mat):
        return mat[0][1] * mat[2][3] - mat[0][2] * mat[1][3] + mat[0][3] * mat[1][2]

    pf = []
    for i in range(5):
        sub = [[M[r][c] for c in range(5) if c != i] for r in range(5) if r != i]
        pf.append(((-1) ** i) * pf4(sub))
    # Check M * pf = 0
    for r in range(5):
        check(
            sum(M[r][c] * pf[c] for c in range(5)) == 0,
            "Failed condition: sum(M[r][c] * pf[c] for c in range(5)) == 0",
        )
    # A nonzero submaximal Pfaffian survives modulo two.
    check(any(x % 2 != 0 for x in pf), "Failed condition: any(x % 2 != 0 for x in pf)")
    for j in range(5):
        check(sum(pf[i] * M[i][j] for i in range(5)) == 0, "left Pfaffian kernel")
        check(
            M[j][j] == 0 and all(M[i][j] == -M[j][i] for i in range(5)), "alternation"
        )
    for prime in (0, 2):
        check(
            column_rank([dict(enumerate(col)) for col in zip(*M)], prime) == 4,
            "alternating rank",
        )
    print(
        "    PASSED (Tate squares, H_1 cancellation through weight 8 over F_2, F_3, F_5 "
        "for d=2..4, Pfaffian kernels and ranks)."
    )


def test_tensor_square_stability():
    print("[6/7] Theorem D. Images in the tensor square")

    # Test on M = k[x, y] / (x^n, xy, y^n) for n=2, 3, 5, 10:
    # Resolution: 0 -> R^2 --d2--> R^3 --d1--> R -> M -> 0
    # d1 = (x^n, xy, y^n), d2 = [[-y, 0], [x^{n-1}, -y^{n-1}], [0, x]]
    # d=2, b=(1,3,2), sum=6=2^2+2 => delta=1
    def check_image(n):
        # Basis of M before flat base change: 1, x, ..., x^{n-1}, y, ..., y^{n-1} => L = 2n - 1
        L = 2 * n - 1
        # Map basis elements of N_0 to indices 0..L-1
        basis = [(0, 0)] + [(k, 0) for k in range(1, n)] + [(0, k) for k in range(1, n)]
        idx = {m: i for i, m in enumerate(basis)}

        def mul_mon(m1, m2):
            a, b = m1[0] + m2[0], m1[1] + m2[1]
            if a >= n or b >= n or (a >= 1 and b >= 1):
                return None
            return idx[(a, b)]

        # Build integral columns of d2 tensor N_0 : M^2 -> M^3 once for all fields.
        # Rows: 3*L, Cols: 2*L
        # d2 cols: col 0 is (-y, x^{n-1}, 0), col 1 is (0, -y^{n-1}, x)
        entries = [
            (0, 0, (0, 1), -1),
            (1, 0, (n - 1, 0), 1),
            (1, 1, (0, n - 1), -1),
            (2, 1, (1, 0), 1),
        ]
        columns = [{} for _ in range(2 * L)]
        for r_blk, c_blk, mon, coeff in entries:
            for bi, bm in enumerate(basis):
                res = mul_mon(bm, mon)
                if res is not None:
                    columns[c_blk * L + bi][r_blk, res] = coeff

        for prime in (0, 2, 3, 5, 7):
            rank = column_rank(columns, prime)
            check(rank == 2 * n - 2 == L - 1,
                  f"tensor image rank {rank} at n={n}, characteristic={prime}")
            # d1 is zero on M. Add the three homology dimensions.
            h_T = L + (3 * L - rank) + (2 * L - rank)
            check(h_T == 4 * L + 2, f"tensor length at n={n}, characteristic={prime}")

    for n in (2, 3, 5, 10):
        check_image(n)

    print(
        "    PASSED (rank L-1 over Q, F_2, F_3, F_5, F_7 for n=2,3,5,10, deficit one)."
    )


def test_graded_and_dg_dichotomy():
    print("[7/7] Theorem D. Graded columns and a folded Koszul differential")
    # 7a,b. Use two rational coordinates (real/imaginary or two branches).
    # Compare the degree-two span of the first row with its twisted copy.
    for unit, twist in [((1, 0), (0, 1)), ((1, 1), (1, 2))]:

        def coeff(mon, pair):
            return {(mon, i): c for i, c in enumerate(pair) if c}

        x, y = (2, 0), (0, 2)
        row = [coeff(x, unit), coeff(y, unit)]
        check(
            column_rank(row) == 2 and column_rank(row + [coeff(x, twist)]) == 3,
            "twisted coefficient in degree-two span",
        )
        terms = {}
        for (a, b), (c, d), sign in [(x, y, -1), (y, x, 1)]:
            for j, r in enumerate(twist):
                key = (a + c, b + d, j)
                terms[key] = terms.get(key, 0) + sign * r
        check(not any(terms.values()), "graded syzygy identity")

    # 7c. Folded three-variable Koszul complex with a cubic perturbation.
    # Basis: even = [1, e_12, e_13, e_23], odd = [e_1, e_2, e_3, e_123]
    # d_odd_to_even (4x4 matrix of polynomials):
    #   col e_1:   [x^2, 0, 0, 0]
    #   col e_2:   [y^2, 0, 0, 0]
    #   col e_3:   [z^2, 0, 0, 0]
    #   col e_123: [xyz, z^2, -y^2, x^2]   (check Koszul sign: d(e_123) = x^2 e_23 - y^2 e_13 + z^2 e_12)
    # d_even_to_odd (4x4 matrix of polynomials):
    #   col 1:    [0, 0, 0, 0]
    #   col e_12: [-y^2, x^2, 0, 0]   (d(e_12) = x^2 e_2 - y^2 e_1)
    #   col e_13: [-z^2, 0, x^2, 0]   (d(e_13) = x^2 e_3 - z^2 e_1)
    #   col e_23: [0, -z^2, y^2, 0]   (d(e_23) = y^2 e_3 - z^2 e_2)
    # Represent polynomial as dict (a,b,c) -> int coeff
    def poly_add(p, q):
        r = dict(p)
        for k, v in q.items():
            r[k] = r.get(k, 0) + v
        return {k: v for k, v in r.items() if v != 0}

    def poly_mul(p, q):
        r = {}
        for (a1, b1, c1), v1 in p.items():
            for (a2, b2, c2), v2 in q.items():
                k = (a1 + a2, b1 + b2, c1 + c2)
                r[k] = r.get(k, 0) + v1 * v2
        return {k: v for k, v in r.items() if v != 0}

    Z = {}
    X2 = {(2, 0, 0): 1}
    Y2 = {(0, 2, 0): 1}
    Z2 = {(0, 0, 2): 1}
    XYZ = {(1, 1, 1): 1}
    mY2 = {(0, 2, 0): -1}
    mZ2 = {(0, 0, 2): -1}

    D_oe = [
        [X2, Y2, Z2, XYZ],
        [Z, Z, Z, Z2],
        [Z, Z, Z, mY2],
        [Z, Z, Z, X2],
    ]
    D_eo = [
        [Z, mY2, mZ2, Z],
        [Z, X2, Z, mZ2],
        [Z, Z, X2, Y2],
        [Z, Z, Z, Z],
    ]

    # Verify D_eo * D_oe == 0 and D_oe * D_eo == 0 identically over Z[x,y,z].
    for A, B in [(D_eo, D_oe), (D_oe, D_eo)]:
        for r in range(4):
            for c in range(4):
                s = {}
                for k in range(4):
                    s = poly_add(s, poly_mul(A[r][k], B[k][c]))
                check(s == {}, f"d'^2 != 0 at ({r},{c}): {s}")

    # Weighted slices. Give each variable weight 2 and a wedge of size j
    # weight j. Both differential components increase weight by 3.
    # Thus kernels and images below use full, untruncated target slices.
    def slice_columns(n):
        if n < 0:
            return
        shifts, mat = ((1, 1, 1, 3), D_oe) if n % 2 else ((0, 2, 2, 2), D_eo)
        for j, shift in enumerate(shifts):
            t = (n - shift) // 2
            for a in range(t + 1):
                for b in range(t - a + 1):
                    c = t - a - b
                    yield {
                        (i, a + u, b + v, c + w): r
                        for i, row in enumerate(mat)
                        for (u, v, w), r in row[j].items()
                    }

    for prime in (0, 2, 3):
        ranks = {}
        total = 0
        for n in range(17):
            cols = list(slice_columns(n))
            ranks[n] = column_rank(cols, prime)
            hom = len(cols) - ranks[n] - ranks.get(n - 3, 0)
            want = {0: 1, 2: 3, 4: 3, 6: 1}.get(n, 0)
            check(
                hom == want,
                f"folded homology at weight {n} in characteristic {prime}: {hom}",
            )
            total += hom
        check(total == 8, "sum of tested homology dimensions")
    # The entry ideal has four minimal generators. Its colength is distinct
    # from the length of the homology of the differential module.
    gens = {e for mat in [D_oe, D_eo] for row in mat for poly in row for e in poly}

    def divides(g, m):
        return all(x <= y for x, y in zip(g, m))

    check(
        len(gens) == 4 and all(not divides(u, v) for u in gens for v in gens if u != v),
        "minimal entry generators",
    )
    mon_basis = [
        m for m in product(range(2), repeat=3) if not any(divides(g, m) for g in gens)
    ]
    check(len(mon_basis) == 7, "entry ideal colength")
    print(
        "    PASSED (graded twists, polynomial identities, folded homology slices and entry ideal)."
    )


def main():
    print("=" * 74)
    print("BETTI NUMBERS AND MULTIPLICITIES: THEOREMS A-D")
    print("=" * 74)
    test_theorem_A_proposition_C_exactness()
    test_theorem_B_length_examples()
    test_theorem_C_lech_strengthening()
    test_theorem_D_next_gap_and_beh_equivalence()
    test_tate_and_be_algebra()
    test_tensor_square_stability()
    test_graded_and_dg_dichotomy()
    print("=" * 74)
    print("ALL 7 VERIFICATION SUITES PASSED.")
    print("=" * 74)


if __name__ == "__main__":
    main()
