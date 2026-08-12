# Verification programs

Exhaustive verification of the assertions of Section 8 of

> M. F. Marashdeh, *An upper bound for the type of a numerical semigroup, and a
> reduction of Wilf's conjecture*.

**No proof in the paper depends on a computation.** Every theorem, proposition,
lemma and corollary is established by a self-contained argument, and the examples are
verified by hand in the text. The programs here serve as an independent check of
those results and as the evidence for the three conjectures.

## Quick start

```
make            # builds verify (genus <= 31) and conjcheck (genus <= 35)
make check      # runs both
```

`verify` takes about 4 minutes, `conjcheck` about 90 seconds, on one core. For a
fast smoke test:

```
make clean && make MAXG=22 CONJG=26 check     # a few seconds
```

Captured output from the full runs is in [`results/`](results).

## What is computed

Numerical semigroups are enumerated by genus over the Bras‑Amorós tree: the children
of `S` are the semigroups `S \ {x}` with `x` a minimal generator of `S` satisfying
`x > F(S)`; the root `ℕ` is handled separately, its unique child being `ℕ \ {1}`. The
enumeration is validated against [OEIS A007323](https://oeis.org/A007323) at every
genus, and the program reports whether the counts match.

For each semigroup the programs compute the multiplicity `m`, Frobenius number `F`,
conductor `c = F+1`, genus `g`, the set `L = S ∩ [0,c)` and `n = |L|`, the primitive
elements `P` and `e = |P|`, the pseudo‑Frobenius numbers `PF(S)` and `t = |PF(S)|`,
the Apéry sets `Ap(S,s)` and the order relations of the posets `Q_s(S)`, the functions
`λ(y) = |S ∩ [0,y]|` and `ν(x) = #{f ∈ PF : f−x ∈ S}`, and

```
Λ = Σ_{f ∈ PF} λ(f)      σ = t·n − Λ      Θ = Λ − g      W = e·n − c
Ξ = Σ_{w ∈ Ap(S,m)\{0}} ⌊w/m⌋ (ν(w−m) − 1)              d = t + 1 − e
```

## The assertions checked

`verify.c` checks the following over all **23,663,125** numerical semigroups `S ≠ ℕ`
of genus at most 31, and prints one line per assertion.

| | assertion | in the paper |
|---|---|---|
| V1 | `W(S) ≥ 0` | Conjecture 1.1 (Wilf) |
| V2 | `W = (e−t−1)n + σ + Θ` | Proposition 3.2 |
| V3a | the bound (4.2), for every base point `s ∈ L\{0}` | Proposition 4.2 |
| V3b | `Min Q_s` and `Max Q_s`, as equalities of **sets** | Lemma 4.1 |
| V4 | `t ≤ Σ ν(p−m) ≤ e−1+Ξ ≤ e−1+Θ` | Theorem 4.4 |
| V5 | `g + σ ≤ e−1 + t(n−1)` | Corollary 4.8 |
| V6 | `t ≤ e−1 + σ` | **Conjecture 4.9** |
| V7 | `Θ ≥ Σ_{i≤d} λ(f_i)` when `t ≥ e` | Proposition 5.1, **Conjecture 5.2** |
| V8 | `m ≥ K+1`, `[ℓ+1,F] ⊆ PF`, `σ=0 ⟺ t=K` | Lemma 6.1 |
| V9 | `c=(t+1)n ⟺ S` symmetric or `S = T_{m,k}` | Theorem 6.3 |
| V10 | the equality case on `e ≥ t+1` and on `c ≤ 2m` | Theorems 6.4 and 7.3 |
| V11 | `W=0 ⟺ e=2` or `S = T_{m,k}`, unconditionally | **Conjecture 7.6** |

V3b is cubic in `F`, so by default it runs only up to genus 22 (258,581 semigroups);
raise the bound with `make V3G=...` if you want it further. Everything else runs over
the full range.

`conjcheck.c` isolates Conjectures 4.9 and 5.2, which need neither the Apéry poset nor
`Ξ`, and pushes them to **genus 35** — all **171,202,689** numerical semigroups
`S ≠ ℕ`, of which **9,559,659** satisfy `t ≥ e`.

## Results

Zero failures throughout. The statistics quoted in the paper are reproduced by
`verify`:

```
semigroups with t >= e            : 1304374
semigroups with t  = e            :  854639
semigroups with Theta = 0         :   23612
semigroups with Xi < Theta        : 23639031   (Xi = Theta in 24094)
min W over t >= e                 : 2   (least genus attaining it: 10)
min slack in Conjecture 4.9       : 0   (the conjecture is sharp)
min slack in Conjecture 5.2       : 2   (the conjecture is not tight)
```

## Files

```
verify.c      assertions (V1)-(V11), genus <= 31
conjcheck.c   Conjectures 4.9 and 5.2 only, genus <= 35
Makefile      build and run
results/      captured output of the full runs
```

Portable C99, no dependencies beyond a C compiler. Memory use is a few kilobytes; the
enumeration is a depth‑first walk holding one bit array.

## Licence

MIT, see [LICENSE](LICENSE). If you use this code please cite the paper; see
[CITATION.cff](CITATION.cff).
