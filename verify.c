/*  verify.c -- exhaustive verification of the assertions (V1)-(V11) of
 *
 *    M. F. Marashdeh, "An upper bound for the type of a numerical semigroup,
 *    and a reduction of Wilf's conjecture", Section 8.
 *
 *  Numerical semigroups are enumerated by genus over the Bras-Amoros tree: the
 *  children of S are the semigroups S \ {x} with x a minimal generator of S
 *  satisfying x > F(S).  The root N is handled separately, its unique child
 *  being N \ {1}.  The enumeration is validated against OEIS A007323.
 *
 *  Notation follows the paper:
 *    m  multiplicity          F  Frobenius number      c = F+1  conductor
 *    g  genus                 L = S cap [0,c)          n = |L| = c-g
 *    P  primitive elements    e = |P|                  PF(S), t = |PF(S)|
 *    lam(y) = |S cap [0,y]|   nu(x) = #{f in PF : f-x in S}
 *    Lam   = sum_{f in PF} lam(f)
 *    sigma = t*n - Lam        Theta = Lam - g          W = e*n - c
 *    Xi    = sum_{w in Ap(S,m)\{0}} floor(w/m) * (nu(w-m)-1)
 *    d     = t+1-e            (deficiency; d >= 1 exactly outside the FGH range)
 *
 *  Build:  cc -O3 -DMAXG=31 -o verify verify.c
 *  Run:    ./verify
 *
 *  MAXG=31 reproduces the ranges quoted in the paper (about 4 minutes).
 *  MAXG=24 is a fast smoke test (a few seconds).
 */
#include <stdio.h>
#include <string.h>

#ifndef MAXG
#define MAXG 31
#endif
#ifndef V3G
#define V3G 22          /* genus bound for the O(F^3) set-equality scan of (V3b) */
#endif
#define BND (5*MAXG+16)   /* Ap(S,s) reaches F+s <= 2F, so allow room */

static unsigned char in_[BND+2];
static long long cnt_genus[MAXG+1];

/* failure counters, one per assertion of Section 8 */
static long long f1,f2,f3a,f3b,f4,f5,f6,f7,f8,f9,f10,f11;
static long long n_total, n_tge, n_teq;
static long long n_theta0, n_xi_strict;
static int  minW_tge = 1<<30, minW_genus = 0;
static long long minslack_sigma = 1LL<<60, minslack_R = 1LL<<60;

/* is S = {0,m,...,(k-1)m} u [km,oo) ?  (the family T_{m,k} of the paper) */
static int is_family(int F, int m)
{
    int x, c = F + 1;
    if (m < 2 || c % m) return 0;
    for (x = 1; x < c; x++)
        if (in_[x] != (x % m == 0)) return 0;
    return 1;
}

static void process(int F, int m, int g)
{
    int c = F+1, n = c-g, e = 0, t = 0, x, a, i, d, W, ell = 0, K;
    static int P[BND+2], PF[BND+2], pre[BND+2], nu[BND+2], ap[BND+2];
    int np = 0, npf = 0, nap = 0;
    long long Lam = 0, sig, Th, Xi = 0, sumnu = 0, sumlam = 0;

    n_total++; cnt_genus[g]++;
    if (g == 0) return;

    for (x = m; x <= F+m; x++) {                    /* primitive elements */
        int dec = 0;
        if (!in_[x]) continue;
        for (a = m; a+a <= x; a++) if (in_[a] && in_[x-a]) { dec = 1; break; }
        if (!dec) P[np++] = x;
    }
    e = np;
    for (x = 0; x <= F; x++) if (in_[x]) ell = x;   /* ell = max L */
    K = F - ell;

    pre[0] = in_[0] ? 1 : 0;                        /* pre[y] = lam(y) */
    for (x = 1; x <= F; x++) pre[x] = pre[x-1] + (in_[x] ? 1 : 0);

    for (x = 1; x <= F; x++) {                      /* pseudo-Frobenius numbers */
        int ok = 1;
        if (in_[x]) continue;
        for (a = m; a <= F-x; a++) if (in_[a] && !in_[x+a]) { ok = 0; break; }
        if (ok) { PF[npf++] = x; Lam += pre[x]; }
    }
    t = npf; d = t+1-e;
    sig = (long long)t*n - Lam;  Th = Lam - g;  W = e*n - c;

    for (x = 1; x <= F; x++) {                      /* nu on the gaps */
        nu[x] = 0;
        if (in_[x]) continue;
        for (i = 0; i < npf; i++) if (PF[i] >= x && in_[PF[i]-x]) nu[x]++;
    }
    for (x = 0; x <= F+m; x++) {                    /* Apery set Ap(S,m) */
        if (!in_[x]) continue;
        if (x >= m && in_[x-m]) continue;
        ap[nap++] = x;
    }
    for (i = 0; i < nap; i++) {                     /* Xi */
        int w = ap[i];
        if (w == 0) continue;
        if (w-m >= 1 && !in_[w-m]) Xi += (long long)(w/m) * (nu[w-m]-1);
    }
    if (Th == 0) n_theta0++;
    if (Xi < Th) n_xi_strict++;

    /* ---- (V1)  Wilf's inequality ---------------------------------------- */
    if (W < 0) f1++;

    /* ---- (V2)  the defect identity -------------------------------------- */
    if (W != (long long)(e-t-1)*n + sig + Th) f2++;

    /* ---- (V3a) the bound (4.2) for every base point s in L \ {0} -------- */
    for (x = 1; x <= F; x++) {
        int s = x, j, k;
        long long B = 0;
        if (!in_[s]) continue;
        for (i = 0; i < np; i++) {                  /* Min Q_s = {p in P : p!=s, p-s notin S} */
            int p = P[i], y = p - s;
            if (p == s) continue;
            if (y >= 0 && (y >= c || in_[y])) continue;
            for (j = 0; j < npf; j++) {
                int z = PF[j] + s - p;
                if (z >= c || (z >= 0 && in_[z])) B++;
            }
        }
        if (t > B) f3a++;
        (void)k;
    }

    /* ---- (V3b) Lemma 4.1 as equalities of sets, every s, small genus ----- */
    if (g <= V3G) {
        for (x = 1; x <= F; x++) {
            int s = x, j, nmin = 0, nmax = 0, ok = 1;
            if (!in_[s]) continue;
            for (i = 1; i <= F+s; i++) {            /* w ranges over Ap(S,s)\{0} */
                int w = i, ismin = 1, ismax = 1, isprim = 0, ispf = 0, kk;
                if (!in_[w]) continue;
                if (w >= s && in_[w-s]) continue;   /* w not in Ap(S,s) */
                for (j = 1; j <= F+s; j++) {
                    int z = j;
                    if (!in_[z] || z == w) continue;
                    if (z >= s && in_[z-s]) continue;
                    if (z < w && in_[w-z]) ismin = 0;
                    if (z > w && in_[z-w]) ismax = 0;
                }
                if (ismin) {
                    nmin++;
                    for (kk = 0; kk < np; kk++) if (P[kk] == w) isprim = 1;
                    if (!isprim || w == s || (w >= s && in_[w-s])) ok = 0;
                }
                if (ismax) {
                    nmax++;
                    for (kk = 0; kk < npf; kk++) if (PF[kk] + s == w) ispf = 1;
                    if (!ispf) ok = 0;
                }
            }
            if (!ok || nmax != t) f3b++;
            if (s == m && nmin != e-1) f3b++;
        }
    }

    /* ---- (V4)  Theorem 4.4, the full four-term chain --------------------- */
    for (i = 0; i < np; i++) {
        int p = P[i];
        if (p == m) continue;
        if (p-m < 1 || p-m > F) { f4++; continue; }
        sumnu += nu[p-m];
    }
    if (!(t <= sumnu && sumnu <= (long long)(e-1)+Xi && Xi <= Th)) f4++;

    /* ---- (V5)  Corollary 4.8 -------------------------------------------- */
    if ((long long)g + sig > (long long)(e-1) + (long long)t*(n-1)) f5++;

    /* ---- (V6)  Conjecture 4.9 ------------------------------------------- */
    if (t > (long long)(e-1) + sig) f6++;
    else if (d >= 1 && sig - d < minslack_sigma) minslack_sigma = sig - d;

    /* ---- (V7)  Conjecture 5.2 (and Proposition 5.1) ---------------------- */
    if (d >= 1) {
        n_tge++;
        for (i = 0; i < d && i < npf; i++) sumlam += pre[PF[i]];
        if (W < Th - sumlam) f7++;                  /* Proposition 5.1 */
        if (Th < sumlam) f7++;                      /* Conjecture 5.2 */
        else if (Th - sumlam < minslack_R) minslack_R = Th - sumlam;
        if (W < minW_tge) { minW_tge = W; minW_genus = g; }
        else if (W == minW_tge && g < minW_genus) minW_genus = g;
        if (d == 1) n_teq++;
    }

    /* ---- (V8)  Lemma 6.1 ------------------------------------------------ */
    if (m < K+1) f8++;
    for (x = ell+1; x <= F; x++) {
        int isp = 0;
        for (i = 0; i < npf; i++) if (PF[i] == x) isp = 1;
        if (!isp) f8++;
    }
    if ((sig == 0) != (t == K)) f8++;

    /* ---- (V9)  Theorem 6.3 ---------------------------------------------- */
    if ((((long long)(t+1)*n == c)) != ((t == 1) || is_family(F,m))) f9++;

    /* ---- (V10) Theorem 6.4 and Theorem 7.3 ------------------------------ */
    if (e >= t+1 && ((W == 0) != ((e == 2) || is_family(F,m)))) f10++;
    if (c <= 2*m) {
        int listed = (is_family(F,m) && (c == m || c == 2*m))
                     || (m == 3 && c == 6 && in_[4]);
        if ((W == 0) != listed) f10++;
    }

    /* ---- (V11) Conjecture 7.6 ------------------------------------------- */
    if ((W == 0) != ((e == 2) || is_family(F,m))) f11++;
    if (W == 0 && e != t+1) f11++;
}

static void rec(int F, int m, int g)
{
    int x, a;
    process(F, m, g);
    if (g == MAXG) return;
    for (x = F+1; x <= F+m; x++) {
        int dec = 0;
        if (x > BND) break;
        if (!in_[x]) continue;
        for (a = m; a+a <= x; a++) if (in_[a] && in_[x-a]) { dec = 1; break; }
        if (dec) continue;
        in_[x] = 0; rec(x, (x == m) ? m+1 : m, g+1); in_[x] = 1;
    }
}

int main(void)
{
    int i; long long tot = 0;
    static const long long A007323[] = {1,1,2,4,7,12,23,39,67,118,204,343,592,
        1001,1693,2857,4806,8045,13467,22464,37396,62194,103246,170963,282828,
        467224,770832,1270267,2091030,3437839,5646773,9266788};
    int okseq = 1;

    memset(in_, 1, sizeof(in_));
    process(-1, 1, 0);
    in_[1] = 0; rec(1, 2, 1); in_[1] = 1;
    for (i = 1; i <= MAXG; i++) tot += cnt_genus[i];

    for (i = 0; i <= MAXG && i < 32; i++) if (cnt_genus[i] != A007323[i]) okseq = 0;

    printf("Verification of Section 8 of\n");
    printf("  M. F. Marashdeh, \"An upper bound for the type of a numerical\n");
    printf("  semigroup, and a reduction of Wilf's conjecture\"\n\n");
    printf("genus range          : 1 <= g <= %d\n", MAXG);
    printf("semigroups S != N    : %lld\n", tot);
    printf("counts vs A007323    : %s\n\n", okseq ? "match" : "MISMATCH");

    printf("assertion                                            failures\n");
    printf("-------------------------------------------------------------\n");
    printf("(V1)  W(S) >= 0                                      %8lld\n", f1);
    printf("(V2)  W = (e-t-1)n + sigma + Theta                   %8lld\n", f2);
    printf("(V3a) the bound (4.2), every s in L\\{0}              %8lld\n", f3a);
    printf("(V3b) Min/Max Q_s as sets, every s, genus <= %-3d     %8lld\n", V3G, f3b);
    printf("(V4)  t <= sum nu <= e-1+Xi <= e-1+Theta             %8lld\n", f4);
    printf("(V5)  g + sigma <= e-1 + t(n-1)                      %8lld\n", f5);
    printf("(V6)  t <= e-1 + sigma            [Conjecture 4.9]   %8lld\n", f6);
    printf("(V7)  Theta >= sum_{i<=d} lam(f_i) [Conjecture 5.2]  %8lld\n", f7);
    printf("(V8)  m >= K+1, [l+1,F] in PF, sigma=0 <=> t=K       %8lld\n", f8);
    printf("(V9)  c=(t+1)n <=> symmetric or T_{m,k}              %8lld\n", f9);
    printf("(V10) equality case on e>=t+1 and on c<=2m           %8lld\n", f10);
    printf("(V11) W=0 <=> e=2 or T_{m,k}       [Conjecture 7.6]  %8lld\n", f11);
    printf("-------------------------------------------------------------\n\n");

    printf("statistics quoted in the paper\n");
    printf("  semigroups with t >= e            : %lld\n", n_tge);
    printf("  semigroups with t  = e            : %lld\n", n_teq);
    printf("  semigroups with Theta = 0         : %lld\n", n_theta0);
    printf("  semigroups with Xi < Theta        : %lld  (Xi = Theta in %lld)\n",
           n_xi_strict, tot - n_xi_strict);
    printf("  min W over t >= e                 : %d  (least genus attaining it: %d)\n",
           minW_tge, minW_genus);
    printf("  min slack in Conjecture 4.9       : %lld\n", minslack_sigma);
    printf("  min slack in Conjecture 5.2       : %lld\n", minslack_R);
    return 0;
}
