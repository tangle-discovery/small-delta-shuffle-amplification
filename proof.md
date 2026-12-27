# Proof: sharp small-δ shuffle amplification with constant J*

Status: Claims 1 and 2 are proved as stated (Claim 2 with the background made explicit). Claim 3 is proved with its error term stated precisely; as literally worded (a uniform `1+o(1)` up to δ = c/√n) it is false, and §6 proves that too. Everything is proved here except one classical theorem (Cramér's large-deviation theorem), cited in §5. The sanity checks, most in exact rational arithmetic, are in [src/verify.py](src/verify.py).

Notation: e = exp(ε0) > 1 (for ε0 = 0 all laws coincide and there is nothing to prove), E = Euler's number, J = J*(e) = (e−1)²·max{1/e, 2/(e+2)}, κ = 12e²(e²−1)(e−1), c'' = 2e(e−1)/(3J), c' = κ/J + c''. A *compatible family* is a set of probability laws on a countable set whose pointwise ratios all lie in [1/e, e]; the rows R(x) of an ε0-DP randomizer form one, and so do their mixtures. By ε0-DP all rows have the same support, to which we restrict. For x real, x₊ = max(x,0).

Facts used repeatedly:

- (F0) κ/J = 12e²(e+1)·min{e, (e+2)/2} ≥ 24. So u ≤ J/κ implies u ≤ 1/24.
- (F1) (e−1)²/J = min{e, (e+2)/2}, and (e−1)²/e ≤ J.

## 1. Lemma 1 (J* is the largest one-user information)

**Lemma 1.** If {p0, p1, q} is a compatible family then Σ_y (p0(y) − p1(y))²/q(y) ≤ J, with equality for binary randomized response (p0 = (e,1)/(e+1), p1 = q = (1,e)/(e+1)) when e ≤ 2 and for ternary randomized response (p0 = (e,1,1)/(e+2), p1 = (1,e,1)/(e+2), q = (1,1,e)/(e+2)) when e ≥ 2. Also χ²(p‖q) = Var_q(p/q) ≤ (e−1)²/e ≤ J for compatible p, q.

*Proof.* Put a = p0/q, b = p1/q. Pointwise (a,b) lies in the hexagon Hx = {1/e ≤ a,b ≤ e, a ≤ eb, b ≤ ea}, with vertices (1/e,1/e), (e,e), (1,1/e), (1/e,1), (e,1), (1,e). Let f(a,b) = ((e−1)²/e)(a+b−1) if e ≤ 2 and f(a,b) = ((e−1)/(e+2))(e(a+b) − 2) if e ≥ 2. The function (a−b)² − f is convex, so its maximum over Hx is at a vertex. For e ≤ 2 the vertex values of (a−b)² and f are: 0 ≤ ((e−1)²/e)(2/e − 1) (true as e ≤ 2); 0 ≤ ((e−1)²/e)(2e−1); (e−1)²/e² = (e−1)²/e² at (1,1/e), (1/e,1); (e−1)² = (e−1)² at (e,1), (1,e). For e ≥ 2: 0 = 0; 0 ≤ 2(e−1)²(e+1)/(e+2); (e−1)²/e² ≤ (e−1)²/(e+2) (true as e² ≥ e+2); (e−1)² = (e−1)². Hence (a−b)² ≤ f on Hx. Since Σ q = Σ qa = Σ qb = 1, Σ q(a−b)² ≤ Σ q f(a,b) = f(1,1) = J. The equality cases are direct substitutions. For the last statement, r = p/q ∈ [1/e, e] has mean 1 under q, so Var_q(r) ≤ (e−1)(1−1/e) by (e − r)(r − 1/e) ≥ 0. ∎

## 2. Lemma 2 (swap-weight representation, any dataset)

Fix the dataset. Write p_b = R(x^b), q_k = R(x_k) for k = 2..n, and for 0 < u < e−1

  g = p0 − (1+u)p1,  X_1 = g/p1,  X_i = g/q_i (i ≥ 2),  β_k = p1/q_k (k ≥ 2).

Let W = (W_1,…,W_n) have independent coordinates W_1 ~ p1, W_k ~ q_k (this is the unshuffled output law under x^1; call it F). Put

  N_1 = N_0 := 1 + Σ_{k≥2} β_k(W_k),  N_i := N_0 − β_i(W_i) + β_i(W_1) (i ≥ 2).

**Lemma 2.** H_{1+u}(P_0‖P_1) ≤ E_F[(Σ_{i=1}^n X_i(W_i)/N_i(W))₊].

*Proof.* A set S of histograms is a symmetric function φ = 1_S of the n reports. For symmetric φ with values in [0,1],

  T(φ) := P_0(φ) − (1+u)P_1(φ) = Σ_{z,y_2..y_n} g(z) Π_{k≥2} q_k(y_k) φ(z,y_2,…,y_n)

(absolutely convergent). Insert 1 = Σ_i α_i with α_1 = 1/S(y), α_i = β_i(y_i)/S(y), S(y) = 1 + Σ_{k≥2} β_k(y_k) > 0. In the term i = 1 rename z = w_1, y_k = w_k: it equals Σ_w F(w)·X_1(w_1)·φ(w)/N_0(w). In the term i ≥ 2 rename z = w_i, y_i = w_1, y_k = w_k (k ≠ 1, i). Symmetry of φ gives φ(z,y) = φ(w); the weight becomes g(w_i)·q_i(w_1)·Π_{k≠1,i} q_k(w_k)·[p1(w_1)/q_i(w_1)]/N_i(w) = F(w)·X_i(w_i)/N_i(w), because S(y) = 1 + β_i(w_1) + Σ_{k≠1,i} β_k(w_k) = N_i(w). Hence T(φ) = E_F[φ(W)·Σ_i X_i(W_i)/N_i(W)] ≤ E_F[(Σ_i X_i/N_i)₊]. Take the supremum over S. ∎

When all other users hold x^1 the lemma is the exact identity H = E[(mean of n i.i.d. copies of p0/p1 − 1 − u)₊]. The script checks the inequality in exact rational arithmetic on 60 random heterogeneous instances.

**Properties (P).** For every i and under F:

1. E X_i = Σ g = −u.
2. Var X_i ≤ J(1+u)². Indeed X_i = (r0 − r1) − u·r1 with r_b = p_b/q (q = p1 or q_i); sd(r0 − r1) ≤ √J and sd(r1) ≤ (e−1)/√e ≤ √J by Lemma 1.
3. X_i + u ≤ e−1, the range of X_i has half-width h = (e−1)(1+u/2), and |X_i| ≤ x_max := (e−1) + ue. Indeed X = r0 − (1+u)r1 is linear on Hx; its vertex values are e−1−u, 1−(1+u)e, −u·e, −u/e, 1−(1+u)/e, 1/e−1−u, and 1+u < e.
4. β_k ∈ [1/e, e], E β_k = 1, Var β_k ≤ (e−1)²/e (Lemma 1), and N_i ≥ n/e for all i (each N_i is a sum of n terms, each ≥ 1/e).

## 3. Claim 1 (upper bound) — statement and proof

**Theorem 1.** For every ε0-DP randomizer with countable outputs, every n ≥ 2, every dataset pair differing in user 1, both directions, and 0 < u ≤ J/κ:

  H_{1+u}(P_0‖P_1) ≤ (1/n)·[2J(1 + c''u)/(E·u) + 5κ]·exp(−(n u²/(2J))·(1 − c'u)) =: B(n,u).

In fact for n > 4κ the proof gives the stronger H ≤ (1.61·J/(E·n·u))·exp(−(n u²/(2J))(1 − c'u)).

*Proof.* The two directions differ by exchanging the names x^0, x^1, so we treat H_{1+u}(P_0‖P_1).

**Step 0 (trivial cases).** If u ≥ e−1 then p0 ≤ e·p1 ≤ (1+u)p1 pointwise, so P_0(S) ≤ (1+u)P_1(S) and H = 0. If n ≤ 4κ: B ≥ (5κ/n)·exp(−n u²/(2J)) ≥ (5/4)·exp(−4κ(J/κ)²/(2J)) = (5/4)exp(−2J/κ) ≥ (5/4)e^{−1/12} > 1 ≥ H. (If 1 − c'u < 0 the exponential is ≥ 1; otherwise it is ≥ exp(−n u²/(2J)).) So assume 0 < u < e−1, u ≤ J/κ and n > 4κ.

**Step 1 (parameters).** Let λ = u/J and ρ = λ(e−1). From u ≤ J/κ: ρ ≤ (e−1)/κ = 1/(12e²(e²−1)). From u < e−1 and (F1): ρ < min{e,(e+2)/2} ≤ e. Hence:

- if e ≤ 1.04: ρ < 1.04 and ρ(e−1) < 0.0416;
- if e > 1.04: ρ ≤ 1/(12·1.04²·(1.04²−1)) < 0.945 and ρ(e−1) ≤ 1/(12e²(e+1)) < 0.0378.

So always ρ < 1.04 and ρ(e−1) < 0.0416.

**Step 2 (one denominator).** For i ≥ 2, 1/N_i − 1/N_0 = (β_i(W_i) − β_i(W_1))/(N_i N_0), and |β_i(W_i) − β_i(W_1)| ≤ e − 1/e, N_i ≥ n/e, |X_i| ≤ x_max. So with S_X := Σ_{i=1}^n X_i(W_i) and C_0 := (e²−1)·x_max,

  Σ_i X_i/N_i ≤ (S_X + C_0)/N_0, hence (Σ_i X_i/N_i)₊ ≤ (S_X + C_0)₊/N_0.

**Step 3 (remove the random denominator).** With x = N_0/n ≥ 1/e: 1/x = 1 + (1−x) + (1−x)²/x ≤ ψ := 1 + (1−x) + e(1−x)², and ψ > 0. So by Lemma 2, H ≤ (1/n)·E_F[(S_X + C_0)₊·ψ].

**Step 4 (Chernoff with a tilt).** For v real and λ > 0, v₊ ≤ e^{λv}/(Eλ) (maximise v·e^{−λv}). Hence

  H ≤ (1/n)·(e^{λC_0}/(Eλ))·M(λ)·E^λ[ψ],  M(λ) = E_F e^{λS_X} = Π_i E e^{λX_i},

where E^λ is expectation under the product law with each coordinate tilted by e^{λX_i(W_i)}/E e^{λX_i}.

**Step 5 (Bernstein).** Bernstein's moment-generating-function inequality (one-sided): if Y ≤ b, E Y = 0, E Y² = σ², then E e^{λY} ≤ exp(λ²σ²/(2(1 − λb/3))) for 0 ≤ λ < 3/b. (Proof: ϕ(v) = (e^v − 1 − v)/v² is increasing on the real line, so e^{λY} ≤ 1 + λY + λ²Y²·ϕ(λb); take expectations, use 1 + a ≤ e^a, and e^v − 1 − v = Σ_{k≥2} v^k/k! ≤ (v²/2)·Σ_{k≥0}(v/3)^k = v²/(2(1 − v/3)) for 0 ≤ v < 3, since k! ≥ 2·3^{k−2}.) Apply it to Y = X_i + u with b = e−1, σ² ≤ J(1+u)² (properties P1–P3). Here a_B := λb/3 = ρ/3 < 0.347. So

  M(λ) ≤ exp(−λ·u·n + n·λ²·J(1+u)²/(2(1−a_B))) = exp(−(n u²/(2J))·[2 − (1+u)²/(1−a_B)]).

Now (1+u)² ≤ 1 + (49/24)u ≤ 1 + (κ/J)u by (F0), and (1+u)²·a_B/(1−a_B) ≤ (25/24)²·a_B/0.653 < 1.67·a_B ≤ 2e·a_B = c''u. Therefore (1+u)²/(1−a_B) = (1+u)² + (1+u)²a_B/(1−a_B) ≤ 1 + c'u, and

  M(λ) ≤ exp(−(n u²/(2J))·(1 − c'u)).

**Step 6 (the constant K := e^{λC_0}·E^λ[ψ] is at most 1.61).**

(a) λC_0 = ρ(e+1)·x_max ≤ ρ(e−1)(e+1)² (as u < e−1). If e ≤ 1.04 this is < 0.0416·4.17 < 0.174; if e > 1.04 it is ≤ (e+1)/(12e²) < 0.158. So e^{λC_0} < 1.191.

(b) Let Z_k = 1 − β_k(W_k) (k ≥ 2), so 1 − x = (1/n)Σ_k Z_k, E_F Z_k = 0, |Z_k| ≤ e−1, Var^λ(Z_k) ≤ ((e−1/e)/2)² ≤ (e−1)². Let m_k = E^λ Z_k and m = max_k |m_k|. Then E^λ(1−x) ≤ m and E^λ(1−x)² ≤ (e−1)²/n + m², so E^λ[ψ] ≤ 1 + m + e·m² + e(e−1)²/n, and e(e−1)²/n < e(e−1)²/(4κ) = 1/(48e(e+1)) ≤ 1/96.

(c) Bound on m. Let c be the midpoint of the range of X_k and r = λh ≤ (49/48)ρ. Since E_F Z_k = 0, m_k = E[Z_k·(e^{λ(X_k−c)} − cosh r)]/E[e^{λ(X_k−c)}], and |e^{λ(X_k−c)} − cosh r| ≤ sinh r, E e^{λ(X_k−c)} ≥ e^{−r}. So |m_k| ≤ sd(Z_k)·e^r·sinh r ≤ ((e−1)/√e)·(e^{2r} − 1)/2.
 - If e ≤ 1.04: 2r < 2.124, so m < 0.04·(e^{2.124} − 1)/2 < 0.148 and e·m² < 0.023.
 - If e > 1.04: (e^{2r}−1)/2 ≤ r·e^{2r} < (49/48)ρ·e^{1.93} < 7.04ρ, so m < 7.04·ρ(e−1)/√e < 0.262 and e·m² ≤ (7.04·ρ(e−1))² < 0.071.

So K < 1.191·(1 + 0.262 + 0.071 + 0.0105) < 1.61. (A grid evaluation of the same expressions gives max K ≈ 1.36.)

**Step 7 (assemble).** H ≤ (J/(E·n·u))·K·exp(−(n u²/(2J))(1 − c'u)) ≤ (2J/(E·n·u))·exp(−(n u²/(2J))(1 − c'u)) ≤ B(n,u). ∎

## 4. Homogeneous backgrounds: an exact formula

If all other users hold the same input, with q = R(x), then dP_b/dq^{⊗n} = (1/n)Σ_j r_b(y_j), r_b = p_b/q, so with A = r0 − r1, B = r1 and bars denoting means of n i.i.d. copies under q:

  H_{1+u}(P_0‖P_1) = E[(Ā − u·B̄)₊].  (4.1)

Here E A = 0, Var A = Σ(p0−p1)²/q, A ≤ e−1, B ∈ [1/e, e], E B = 1.

## 5. Claim 2 (lower bound) — statement and proof

**Theorem 2.** Let e ≤ 2, R = binary randomized response, all other users holding x^1; or e ≥ 2, R = ternary randomized response with x^0 = symbol 1, x^1 = symbol 2 and all other users holding symbol 3. Let σ = √(J/n). There are c_0, c_1 > 0 depending only on ε0 such that for all n ≥ 2 and 1 ≤ t ≤ c_0·n^{1/6}: H_{1+tσ}(P_0‖P_1) ≥ c_1·σ·t^{−2}·exp(−t²/2).

("Identical other users" must be read this way for ternary RR. If the others hold x^1, then by (4.1) H is the expected positive part of the mean of n i.i.d. copies of p0/p1 − 1 − u, whose variance is J' = (e−1)²(e+1)/(e(e+2)) < J; the Chernoff–Bernstein argument of §3 then gives an exponent (t²/2)(J/J')(1 − O(u)), so the stated lower bound fails as t grows.)

*Cited theorem (Cramér's theorem on large deviations; V. V. Petrov, Sums of Independent Random Variables, Springer 1975, Chapter VIII, Theorem 1).* Let A_1, A_2, … be i.i.d., E A = 0, Var A = s² > 0, E e^{θ|A|} < ∞ for some θ > 0, and Z_n = (A_1+…+A_n)/(s√n). Then for x ≥ 0, x = o(√n): P(Z_n > x)/(1 − Φ(x)) = exp((x³/√n)·Λ(x/√n))·(1 + O((x+1)/√n)), where Λ is a power series converging near 0 (Cramér's series). No constant is quoted because the theorem has none; the O-term and Λ depend only on the law of A, which here depends only on ε0. The book was not opened in this run: the statement and its label were cross-checked against arXiv:1904.04607 (which reproduces it as "Petrov, Ch. VIII, Thm 1") and the Encyclopedia of Mathematics entry "Cramér theorem" (https://encyclopediaofmath.org/wiki/Cram%C3%A9r_theorem).

*Consequence (C).* There are a_0 > 0 and n_1 (depending on ε0) such that P(Z_n > x) ≥ (1/2)(1 − Φ(x)) for n ≥ n_1, 0 ≤ x ≤ a_0·n^{1/6}: then x³/√n ≤ a_0³ and x/√n → 0, so the ratio is at least exp(−a_0³·sup|Λ|)(1 − C(x+1)/√n) ≥ 1/2 for small a_0 and large n.

*Proof of Theorem 2.* In both cases A has variance J (Lemma 1's equality cases): binary, q = p1: A ∈ {e−1, 1/e−1} with probabilities 1/(e+1), e/(e+1), B ≡ 1; ternary: A ∈ {e−1, 1−e, 0} with probabilities 1/(e+2), 1/(e+2), e/(e+2). Let u = tσ, η = n^{−1/3}, G = {B̄ ≤ 1+η}, t' = t(1+η), Z_n = Ā/σ. On G, Ā − uB̄ ≥ Ā − u(1+η), and Ā ≤ e−1, so by (4.1)

  H ≥ σ·E(Z_n − t')₊ − (e−1)·P(G^c),  P(G^c) ≤ exp(−2n^{1/3}/(e−1/e)²) (Hoeffding; P(G^c) = 0 for binary).

Choose c_0 ≤ min{a_0/4, 1/2, 1/(e−1/e)}. Then y := t' + 1/t' ≤ 3t ≤ a_0·n^{1/6}, and by (C) for n ≥ n_1:

  E(Z_n − t')₊ = ∫_{t'}^∞ P(Z_n > x)dx ≥ (1/2)∫_{t'}^{y}(1 − Φ(x))dx ≥ (1 − Φ(y))/(2t').

By the Mills bound 1 − Φ(y) ≥ φ(y)·y/(1+y²) ≥ φ(y)/(1.25y) (y ≥ 2), φ(y) = φ(t')·exp(−1 − 1/(2t'²)) ≥ φ(t')e^{−3/2}, and φ(t') ≥ φ(t)·exp(−(3/2)t²η) ≥ φ(t)·e^{−3c_0²/2}. With t' ≤ 2t, y ≤ 3t: E(Z_n − t')₊ ≥ 2c_2·t^{−2}e^{−t²/2}, c_2 := e^{−3/2−3c_0²/2}/(30√(2π)). The subtracted term is at most c_2·σ·t^{−2}e^{−t²/2} once n ≥ n_2, because σ·t^{−2}e^{−t²/2} ≥ √J·c_0^{−2}·n^{−5/6}·exp(−c_0²n^{1/3}/2) and c_0² ≤ 1/(e−1/e)² makes the ratio decay like a power of n times exp(−n^{1/3}/(e−1/e)²). So H ≥ c_2·σ·t^{−2}e^{−t²/2} for n ≥ n_0 := max(n_1,n_2).

For n < n_0 the set {(n,t): 1 ≤ t ≤ c_0 n^{1/6}} is a finite union of compact intervals (if it is empty, take c_1 = c_2). On it tσ ≤ c_0√J < e−1, and the all-"x^0-symbol" output has positive probability and likelihood ratio e, so H_{1+tσ} > 0; H is continuous in t. Let c_3 > 0 be the minimum of H·t²e^{t²/2}/σ there and c_1 = min(c_2,c_3). ∎

## 6. Claim 3 (consequence) — corrected statement and proof

Let ε*(n,δ) be the infimum of ε ≥ 0 such that H_{e^ε}(P_0‖P_1) ≤ δ for every ε0-DP randomizer, every dataset pair and both directions. Write L = ln(1/(δ√n)) and ε_F = √(2J·L/n).

**Theorem 3.** There are constants c, C, L_0 > 0 depending only on ε0 such that for exp(−c·n^{1/3}) ≤ δ ≤ e^{−L_0}/√n:

  1 − C·ln(L)/L − C·√(L/n) ≤ ε*(n,δ)/ε_F ≤ 1 + C/L + C·√(L/n).

So ε* = ε_F·(1 + o(1)) **as L = ln(1/(δ√n)) → ∞** (note √(L/n) ≤ √c·n^{−1/3}). **What changed:** the original statement asserts 1 + o(1) on the whole range δ ≤ c/√n. That is false at the top of the range: for fixed δ√n = d ∈ (0, exp(−2J/E²)) there is θ(d) < 1 with limsup_n ε*/ε_F ≤ θ(d).

*Proof, upper bound.* Let C_1 = 4√J/E + 5κ and u = tσ with σ = √(J/n). For t ≥ 1 and c''u ≤ 1 the bracket of Theorem 1 is at most 4J/(E·u) + 5κ, so √n·H ≤ (4√J/(E·t) + 5κ/√n)·exp(−(t²/2)(1 − c'u)) ≤ C_1·exp(−(t²/2)(1 − c'u)). Take t² = 2(L + ln C_1)/(1 − ξ) with ξ := 2c'·√(2J(L + ln C_1)/n). For L ≤ c·n^{1/3} and c small, ξ ≤ 1/2, c'u ≤ ξ, u ≤ J/κ, and t ≥ 1 once L ≥ L_0. Then H ≤ δ, and H_a is non-increasing in a, so ε* ≤ ln(1+u) ≤ u = ε_F·√((1 + ln C_1/L)/(1 − ξ)).

*Lower bound.* Use the dataset of Theorem 2. Let t² = 2L − 2ln(2L) − C_2 with C_2 > −2ln(c_1√J), C_2 ≥ 0. For L ≥ L_0, t ≥ 1; for L ≤ c·n^{1/3} with c ≤ c_0²/2, t ≤ c_0·n^{1/6}. Then t²/2 + ln(t²) ≤ L − C_2/2 < L + ln(c_1√J), i.e. c_1·σ·t^{−2}e^{−t²/2} > δ, so H_{1+tσ} > δ and every ε with e^ε − 1 ≤ tσ fails. Hence ε* ≥ ln(1 + tσ) ≥ tσ(1 − tσ/2) = ε_F·√(1 − (ln(2L) + C_2/2)/L)·(1 − O(√(L/n))).

*Failure of the uniform version.* Fix d < exp(−2J/E²), δ = d/√n, L = ln(1/d), so √(2L) > 2√J/E. For fixed t, √n·B(n,tσ) → (2√J/(E·t))·e^{−t²/2} as n → ∞. At t = √(2L) this limit is d·2√J/(E√(2L)) < d, so by continuity there is θ < 1 with the limit at t = θ√(2L) still < d. Theorem 1 then gives H_{1+θ√(2L)σ} ≤ δ for all large n, for every randomizer and dataset, i.e. ε* ≤ ln(1 + θ√(2L)σ) ≤ θ·ε_F. Every range "δ ≤ c/√n" contains such δ = d/√n, so no choice of c rescues the uniform statement. ∎

## 7. What the checks cover

`python3 verify.py` (the file in [src/verify.py](src/verify.py); exact rationals where stated) prints six lines and `ALL CHECKS PASSED`:

- Lemma 2 on 60 random heterogeneous instances, exact: never violated; equality in the homogeneous case; reproduces the value 5/32 of the heterogeneous example in arXiv:2603.21197.
- Lemma 1 on 200,000 random compatible triples: max J/J* = 0.999.
- The Step 6 constant on a grid of e in (1, 61] and u: max K = 1.356, max a_B = 0.346.
- Theorem 1 on small exact instances, both directions: max H/B = 0.097.
- The chain of Steps 2–3 on 25 exact heterogeneous instances.
- Theorem 1 in floating point for heterogeneous backgrounds up to n = 3000 (binary randomized response, others half x^0 and half x^1; ternary randomized response, others split over three symbols): max H/B = 0.155, and max H over the stronger bound = 0.222.

These are sanity checks of the algebra, not part of the proof.
