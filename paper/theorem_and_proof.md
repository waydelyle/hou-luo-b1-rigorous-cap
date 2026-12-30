# A Smooth Self-Similar Blow-Up Profile of the 1D Hou-Luo Model Near c_1 = 2.447674694067243

**Abstract.** We give a whole-line computer-assisted proof of the existence, `C^inf(R)` smoothness, positivity, local uniqueness, and 15-digit scaling exponent `c_1` for the `B1` self-similar blow-up profile (numerically identified as the first unstable branch) of the one-dimensional Hou-Luo model on the entire real line `R`. The proof uses a Newton-Kantorovich / radii-polynomial contraction argument in a weighted `L^inf(R)` space with explicit whole-line bounds for the nonlocal Hilbert-transform kernel, origin singularity, and far-field algebraic decay, with all finite inequalities verified in rigorous `flint.arb` ball arithmetic. We also prove strict separation from the ground state `B0` (via `c_1`) and from the monotone smooth profiles of Huang, Qin, Wang, and Wei (`arXiv:2308.01528`) via non-monotonicity of `W(X)/X`.

**Conventions.** `X = e^s > 0`, a prime on functions of `s` denotes `d/ds`, `k = 2/pi`, and `(K*W)(s) = int_R K(r) W(s+r) dr` (a correlation).

## 1. Statement

The 1D Hou-Luo model on `R` is

```text
omega_t + u omega_x = theta_x,   theta_t + u theta_x = 0,   u_x = H(omega),   u(0,t) = 0,
H(f)(x) = (1/pi) PV int_R f(y)/(x-y) dy.
```

**Theorem 1.** There exists a scaling exponent

```text
c_1 in [2.44767469406724250878136, 2.44767469406724327917807]     (width <= 7.7040e-16)
```

and functions `W, Theta` in `C^inf(R)`, with `W` odd and `Theta` even, such that:

1. **Profile equations.** With `U(X) = int_0^X H(W)(Y) dY`,
   ```text
   W + (c_1 X + U) W_X = Theta_X,    (c_1 X + U) Theta_X = (c_1 - 2) Theta   on R.
   ```
2. **Origin behavior.** `Theta(X) = X^2 + O(X^4)`, `W_X(0) = 4/c_1`, and `H(W)(0) = -(1 + c_1/2)`.
3. **Positivity.** `W(X) > 0`, `Theta(X) > 0`, `Theta_X(X) > 0`, and `c_1 + U(X)/X >= 0.16713057 > 0` for all `X > 0`.
4. **Far field.** `X^(1/c_1) W(X)` has a finite positive limit as `X -> +inf`.
5. **Local uniqueness.** `W` is the unique zero of the fixed-point map `F` of Section 3 in the closed ball `B(Wbar, 1e-6)` of radius `r* = 1e-6` about the explicit piecewise-polynomial center `Wbar`, in the weighted norm of Section 2. Furthermore, `||W - Wbar|| <= r_0 = 1.3e-16`.

**Corollary 2.** For every `T > 0`, with `tau = T - t`,

```text
omega(x,t) = tau^(-1) W(x/tau^c_1),   theta(x,t) = tau^(c_1-2) Theta(x/tau^c_1),   u(x,t) = tau^(c_1-1) U(x/tau^c_1)
```

solves the 1D Hou-Luo model on `R x [0,T)`, is `C^inf` smooth there, and blows up at `t = T` with `sup_x |omega(x,t)| = tau^(-1) sup W -> +inf`.

*Proof.* Direct substitution using `d tau/dt = -1` and the scale invariance of `H`. By item 4, `W` is bounded and `W/(1+|X|)` is integrable on `R`, so `H(W)` is well defined classically. QED

**Scope and explicit caveats (what is not claimed).**

| Statement | Status |
|---|---|
| Morse index 1 and unstable eigenvalue `lambda_1 ~= 0.37384686` | Not proved in this work; a companion follow-up (`waydelyle/hou-luo-unstable-hierarchy-cap`, `doi:10.5281/zenodo.25765631`, v1.0.1 `doi:10.5281/zenodo.25797578`) certifies `lambda_1 in [0.373846860274966, 0.373846860278541]` (Morse index `>= 1`), while exact Morse index 1 remains open |
| Stability or instability theorem | Not proved |
| Global uniqueness outside `B(Wbar, 1e-6)` | Not proved; uniqueness is strictly local in the ball of radius `r* = 1e-6` |
| Branch label `B1` | Numerical identification via the center `Wbar` and scaling exponent `c_1` |
| Finite energy or compactly supported data | Does not hold: `omega` decays like `|x|^(-1/c_1)` and `theta` grows like `|x|^(1-2/c_1)` |

## 2. Kernel constants and moduli

For `x = e^r` put

```text
K(r) = -(x/pi) log|(1+x)/(1-x)|,   D = K + k,   E = K + 2k,
Ak(r) = -[(1+x) log(1+x) + (1-x) log|1-x|]/pi,   G_D(x) = x - ((x^2-1)/2) log|(1+x)/(1-x)|.
```

Clearly `K < 0`. It strictly decreases on `r < 0` from `0` to `-inf` and strictly increases on `r > 0` from `-inf` to `-k`. The latter follows from `-pi K(r) = x log((x+1)/(x-1)) = 2 sum_{i>=0} x^(-2i)/(2i+1)`, whose derivative in `x > 1` is strictly negative. Also `Ak' = K` and `int_{-inf}^r D(t) e^t dt = G_D(e^r)/pi`, with `G_D(0) = G_D(inf) = 0`.

With `beta = 1/4`, define the weight and Banach space

```text
omega(s) = X (1+4X^2)^(-5/8),   rho = 1/omega,   X_rho = L^inf_rho(R),   ||h|| = ess sup_{s in R} rho(s) |h(s)|.
```

The weight satisfies `omega <= min(X, 2^(-5/4) X^(-beta))` and

```text
(log omega)' = 1 - (5/4) 4X^2/(1+4X^2)  in (-beta, 1).                                        (2.1)
```

Hence `omega` is unimodal, with maximum `sup omega = 5^(-5/8)` attained at `X = 1`.

**Lemma 1.** Let `||h|| <= 1`, `ell = (4/pi) int_R h(s) ds`, `v = E*h`, `z = D*h`, so `v = ell/2 + z`.

- (a) `int_R |K(r)| e^(-beta r) dr = cot(pi beta/2)/(1-beta) =: kappa`.
- (b) `|z(s)| <= C_D e^s`, `C_D = 2/(pi x*)`, where `x* artanh(x*) = 1`.
- (c) `|ell| <= ell_hat = Gamma(beta/2) / (sqrt(pi) Gamma((1+beta)/2))`.
- (d) `|v| <= a_hat = ell_hat + 2 eps_E sup omega`, `eps_E = int_R E^-`.
- (e) `|z(s)| <= ell_hat/2 + eps_D sup omega`, `eps_D = int_R D^-`.
- (f) `|v(s_2) - v(s_1)| <= sup omega * M_K(eta)`, `eta = s_2 - s_1 > 0`, where `M_K(eta) = 2[Ak(r_c - eta) - Ak(r_c)] - k eta`.
- (g) `|v(s_2) - v(s_1)| <= e^(s_1) M_{K,1}(eta)`, where `M_{K,1}(eta) = k[e^eta G_D(e^(r_c-eta)) - G_D(e^(r_c))]`.

Here `r_c in (0,eta)` is the unique solution of `K(r_c - eta) = K(r_c)`. Both moduli `M_K` and `M_{K,1}` strictly increase in `eta > 0`, and `M_K` is strictly concave on `(0, inf)`.

*Proof.*

(a) Expand `log coth(|r|/2) = 2 sum_{n odd} e^(-n|r|)/n`, integrate against `e^(ar)` with `a = 1 - beta`, and apply `sum_{n odd} 4/(n^2-a^2) = (pi/a) tan(pi a/2)`.

(b) `D` is positive precisely for `r < log x*`, and `int_R D(r) e^r dr = 0`. Thus `int_R |D(r)| e^r dr = (2/pi) G_D(x*)`. Since `log((1+x*)/(1-x*)) = 2/x*`, we have `G_D(x*) = x* - (x*^2-1)/x* = 1/x*`.

(c) Substitute `u = 4X^2` to reduce `(4/pi) int_R omega(s) ds` to a beta integral.

(d) `|v| <= int |E| omega = int (E + 2E^-) omega = ell_hat + K*omega + 2 int E^- omega`, and `K*omega <= 0`.

(e) `|D| <= k 1_{r<0} + D^-`, because `D <= 0` for `r > log x*` and `D <= k`. Also `k int omega = ell_hat/2`.

(f), (g) On `(0,eta)` the difference `K(r-eta) - K(r)` decreases strictly from `+inf` to `-inf`, and outside `(0,eta)` it is positive on `r < 0` and negative on `r > eta`. Hence it changes sign once, at the unique root `r_c in (0,eta)`. Its integral is `k eta` in (f), and `0` against `e^r` in (g), so the absolute integral equals twice the positive part minus that value. In (g), `|h(s_1+r)| <= e^(s_1+r)`.

To prove monotonicity and strict concavity of `M_K`, put `A = -K'(r_c - eta) > 0` and `B = K'(r_c) > 0` (using that `K` strictly decreases on `r < 0` and strictly increases on `r > 0`). Implicitly differentiating the crossing identity `K(r_c - eta) = K(r_c)` with respect to `eta` gives

```text
K'(r_c - eta)(r_c' - 1) = K'(r_c) r_c'   ==>   r_c' = A / (A + B) in (0, 1).
```

Differentiating `M_K(eta)` and cancelling the `r_c'` terms via `K(r_c - eta) = K(r_c)` gives

```text
M_K'(eta)  = 2[K(r_c - eta)(r_c' - 1) - K(r_c) r_c'] - k = -2 K(r_c) - k > k > 0,
M_K''(eta) = -2 K'(r_c) r_c' = -2 A B / (A + B) < 0,
```

since `K(r_c) < -k` and `A, B > 0`. Thus `M_K` is strictly increasing and strictly concave on `(0, inf)`. Similarly, differentiating `M_{K,1}` cancels the moving boundary terms and gives

```text
M_{K,1}'(eta) = k e^eta G_D(e^(r_c-eta)) - 2 e^(r_c) D(r_c) > 0,
```

since `G_D > 0` on `(0, inf)` and `D(r_c) = K(r_c) + k < 0`. QED

## 3. The fixed-point equation

For `W in X_rho` set

```text
c = -2 + (4/pi) int_R W,   lam = c - 2,   V = c + K*W = lam/2 + Z,   Z = D*W,
U_0 = { W in X_rho : lam > 0,  inf_R V > 0,  beta < 1/c }        (open, by Lemma 1(c),(d)),
P(s) = exp( s + int_{-inf}^s (lam/V - 2) ),   Q = lam P/V,
G(W)(s) = int_{-inf}^s exp(-int_t^s 1/V) Q(t)/V(t) dt,   F(W) = W - G(W).
```

The first integral converges at `-inf` because `lam/V - 2 = -2Z/V = O(e^s)`. `G = G(W)` is the unique solution of `V G' + G = Q` that is `O(e^s)` as `s -> -inf`. As `s -> +inf`, `V -> c`, `P = O(e^(-(2/c) s))`, and `1/c > beta`, so `G in X_rho`.

**Lemma 2 (equivalence and regularity).** Let `W in U_0` satisfy `F(W) = 0`. Then `W > 0`. The odd extension of `W` and the even function `Theta = X P` belong to `C^inf(R)` and satisfy items 1 to 4 of Theorem 1.

*Proof.*

*Equations.* `W + V W' = Q` and `P' = (lam/V - 1)P`. For odd `W`, integrating the Hilbert kernel gives `U = X (K*W)`, so `V = c + U/X`. Then `Theta_X = P + P' = Q` and `(cX+U) Theta_X = X V Q = lam Theta`. Also `X V W_X = V W' = Q - W`. Positivity holds because `Q/V > 0`, and `H(W)(0) = -(2/pi) int_R W ds = -(1+c/2)`.

*Base regularity.* `|W'| = |Q-W|/V <= C e^s` near `-inf`, so `W_X` is bounded near `0` and the odd extension `W` is locally Lipschitz on `R`.

*Bootstrap.* Assume `W in C^{j,g}_loc(R)` with integer `j >= 0` and `0 < g < 1`. Split `W = chi W + (1-chi) W` using a smooth compactly supported cutoff `chi`. Then `H(chi W) in C^{j,g}` by classical Holder boundedness of the Hilbert transform, while `H((1-chi)W)` is `C^inf` where `chi = 1` since `W = O(|X|^(-beta))`. Hence `V(X) = c + int_0^1 H(W)(tX) dt` lies in `C^{j,g}_loc`, is even and strictly positive, and satisfies `V(0) = lam/2`. For any `f in C^{j,g}_loc` with `f(0) = 0`, the averaging operator `J f(X) = int_0^1 f(tX) dt/t` preserves `C^{j,g}_loc`, because its `i`-th derivative carries `t^(i-1)`, and for `i = 0` the Holder bound supplies `t^(g-1)`. Consequently

```text
Psi = exp J(lam/V - 2),   N = J(1/V - 2/lam),   q = lam Psi/V
```

belong to `C^{j,g}_loc`, with `P = X Psi` and `Theta = X^2 Psi`. Writing `W = X w`, the equation becomes `V X w_X + (1+V) w = q`, and the solution selected by `G` is

```text
w(X) = e^(-N(X)) int_0^1 t^(2/lam) e^(N(tX)) q(tX)/V(tX) dt  in C^{j,g}_loc.
```

For `X != 0`, `W_X = w + X w_X = w + (q - (1+V)w)/V`. The right-hand side lies in `C^{j,g}_loc` and extends continuously across `0` with value `w(0) = 2/(1+lam/2) = 4/c`. By the mean value theorem, `W in C^{j+1,g}_loc`. Inducting on `j` yields `W, Theta in C^inf(R)`. Since `Psi` is even and smooth with `Psi(0) = 1`, item 2 follows.

*Far field.* Since `V - c = K*W = O(e^(-beta s))` is integrable at `+inf`, `exp(int_0^s 1/V)` equals `e^(s/c)` times a factor with a finite positive limit, and `P e^(2s/c)` is bounded. Therefore `e^(s/c) W(s)` equals a convergent positive factor times `int_{-inf}^s exp(int_0^t 1/V) Q(t)/V(t) dt`, whose integrand is positive and `O(e^(-t/c))`, proving item 4. QED

## 4. Derivatives

Fix `W in U_0`. For `h in X_rho`, define `m = int_{-inf}^s (ell/V - lam v/V^2)`. Then

```text
m' = (ell Z - lam z)/V^2,                                                                      (4.1)
f = DG(W)[h] solves   V f' + f = Q (m + ell/lam - v/V) - G' v.                                 (4.2)
```

**Lemma 3.** Let `B* = { W in X_rho : ||W - Wbar|| <= r* }` be contained in `U_0`. If `|D^2G(W)[h, h~]| <= N(s) omega(s)` for all `W in B*` and unit `h, h~`, with `N` bounded on `R`, then `G` is `C^1` on `B*` and `DG` is Lipschitz with constant `sup_R N`.

*Proof.* At each fixed `s`, `V` is affine in `W` and bounded strictly below on `B*`. All integrands are smooth in the segment parameter with integrable majorants: `O(e^s)` as `s -> -inf` by the cancelled form (4.1), and a polynomial times a decaying exponential as `s -> +inf`. Differentiating under the integral sign and applying Taylor's formula at each `s` yields a uniform bound after dividing by `omega`. QED

**Lemma 4 (second-variation majorants).** On `B*`, let `a >= |v|`, `b >= |m'|`, `mb = int b`, `m2 = int 2ab/V`, and `cc >= mb + sup|ell/lam - 2v/V|`. Positive upper solutions `gg, ff, nn` of `y' + (1/V + (log omega)') y = S` with sources

```text
S_g = (Q/omega)/V,
S_f = gg a/V^2 + (Q/omega) cc/V,
S_n = 2 ff a/V^2 + 2 gg a^2/V^3 + (Q/omega)(cc^2 + ell_hat^2/lam^2 + 2a^2/V^2 + m2)/V
```

bound `G/omega`, `|DG[h]|/omega`, and `|D^2G[h, h~]|/omega` respectively.

*Proof.* Differentiate `G' + G/V = Q/V` once and twice, using `D log(Q/V) = ell/lam + m - 2v/V`. In `D^2 log(Q/V)`, differentiating `m'` gives `-(v~ m'_h + v m'_h~)/V`, bounded by `2ab/V`, while the remaining terms give `-ell ell~/lam^2 + 2 v v~/V^2`. QED

On `B*` we use the uniform enclosures

```text
|V - Vbar| <= a_hat r*,   |lam - lambar| <= ell_hat r*,   |Z - Zbar| <= C_D r* X,
P <= Pbar exp(r* mb),
b <= min( (ell_hat |Z| + lam C_D X)/V^2,  ell_hat/V + lam a/V^2 ).
```

The first form of `b` is `O(X)`, ensuring convergence of `mb` and `m2` at `-inf`.

## 5. Approximate inverse and contraction

Let `0 = X_0 < X_1 < ... < X_N`. Define the projection `Pi` by affine interpolation in physical `X` on `[0, X_N]` with `(Pi f)(0) = 0`, extended by `0` on `(X_N, +inf)`. Let `T_0 = DG(Wbar)`, `M = Pi T_0` restricted to `ran Pi`, `B` a finite matrix on `ran Pi`, `R = I - B(I - M)`, and

```text
A = I + B Pi T_0.
```

**Lemma 5.** `I - A(I - T_0) = R Pi T_0 + A (I - Pi) T_0`. If `||I - A(I - T_0)|| < 1`, then `A` is a bijection on `X_rho`.

*Proof.* Expanding directly and substituting `B(I - M) = I - R` gives the identity. If its norm is below `1`, then `A(I - T_0)` is invertible, so `A` is surjective. Since `A` is the identity plus a finite-rank operator, it is Fredholm of index `0`, hence also injective. Compactness of `T_0` is not required. QED

**Lemma 6 (radii-polynomial contraction).** Suppose `B* subset U_0`, `||A F(Wbar)|| <= Y_0`, `||R Pi T_0|| <= Z_0`, `||A(I - Pi)T_0|| <= Z_1`, and `||A D^2G(W)|| <= Z_2` on `B*`. If `0 < r <= r*` satisfies

```text
p_cons(r) = Y_0 + (Z_0 + Z_1 - 1) r + Z_2 r^2 < 0,
```

then `F` has a unique zero in the closed ball `B(Wbar, r)`.

*Proof.* Let `T(W) = W - A F(W)`. For `W in B(Wbar, r)`, `||DT(W)|| <= Z_0 + Z_1 + Z_2 r < 1` (which follows automatically from `p_cons(r) < 0` with `Y_0 >= 0, r > 0`), and `||T(W) - Wbar|| <= Y_0 + (Z_0 + Z_1) r + (Z_2/2) r^2 <= Y_0 + (Z_0 + Z_1) r + Z_2 r^2 < r`. By Banach's contraction mapping theorem, `T` has a unique fixed point in `B(Wbar, r)`. By Lemma 5, `A` is injective, so `A F(W) = 0` is equivalent to `F(W) = 0`. QED

**Lifting nodal vectors.** If `|u(X_i)| <= omega_i n_i` for `u in ran Pi`, then

```text
||u|| <= max( n_1,  max_i max(omega_i n_i, omega_{i+1} n_{i+1}) / min(omega_i, omega_{i+1}) ) =: emb(n).   (5.1)
```

On `(0, X_1]` this uses `omega_1 (X/X_1)/omega(X) = ((1+4X^2)/(1+4X_1^2))^(5/8) <= 1`. On interior panels, `min omega` occurs at an endpoint because `omega` is unimodal.

## 6. Interpolation error bounds

Write `q = Q/X`, `g = G/X`, `g_1 = G'/X = (q-g)/V` at `Wbar`, and `d = f - G m = X delta`.

**Lemma 7 (triangular form).**

```text
d' = -d/V + (Q/lam - G) ell/V + ((1+lam)G - 2Q) v/V^2,
delta = D_0 ell + dz,   m = M ell + mz,
M' = Z/V^2,             D_0' = -(1+1/V) D_0 + (q/lam - g)/V + b_1/2,
mz' = -lam z/V^2,       dz' = -(1+1/V) dz + b_1 z,          b_1 = ((1+lam)g - 2q)/V^2.
```

*Proof.* Substitute (4.1) and (4.2). The coefficient of `m` is `(Q - G - V G')/V = 0`. QED

**Lemma 8 (paired-difference interior panel bound).** On a physical panel `[a, b]` of width `DX = b - a` and log-width `H = log(b/a)`, let `mean = min(H, (e^H - 1)/2)`. Then

```text
f_X = g_1 m + q ell/(lam V) - delta/V - B_0 v,     B_0 = (2q-g)/V^2,
|f - Pi f| <= (DX/4) { mean sup|S| + (sup|B_0| + H sup|B_0'|)
               min( sup omega M_K(mean),  X_right M_{K,1}(H),  2 C_D X_right ) },
```

where `S = cm m + cd delta + cl ell + cz z` with

```text
cm = g_1',                  cd = (1+1/V)/V + V'/V^2,
cl = g_1 Z/V^2 + (q' - q V'/V)/(lam V) - [(q/lam - g)/V + b_1/2]/V - B_0'/2,
cz = -g_1 lam/V^2 - b_1/V - B_0'.
```

*Proof.* For any `y in [a, b]`, pair `u_t = a + t(y - a)` and `v_t = y + t(b - y)` for `t in [0, 1]`. Integrating the derivative over `[a, y]` and `[y, b]` gives the exact representation

```text
f(y) - Pi f(y) = [(y - a)(b - y)/(b - a)] int_0^1 ( f_X(u_t) - f_X(v_t) ) dt,
```

with prefactor `(y - a)(b - y)/(b - a) <= DX/4`. For any pair `s_1 < s_2` in the panel with log separation `eta = s_2 - s_1 <= H`, freezing `v` at `s_2` and integrating the smooth terms yields

```text
f_X(s_2) - f_X(s_1) = int_{s_1}^{s_2} S(s) ds - B_0(s_1)[v(s_2) - v(s_1)] - int_{s_1}^{s_2} B_0'(s) [v(s_2) - v(s)] ds,
```

where `S` is the `s`-derivative of all terms in `f_X` except `-B_0 v`, minus `B_0' v`, computed via Lemma 7. No derivative of `v` appears, so `h in L^inf` suffices. Letting `eta_t = log(v_t/u_t)`, we have `eta_t <= (v_t - u_t)/a` and `int_0^1 (v_t - u_t) dt = (b - a)/2`, whence the average log separation satisfies

```text
int_0^1 eta_t dt <= min(H, (e^H - 1)/2) = mean.
```

Therefore the smooth contribution integrates to at most `mean * sup|S|`. For the logarithmic term, each pair `(u_t, v_t)` satisfies `|v(v_t) - v(u_t)| <= sup omega M_K(eta_t)` by Lemma 1(f), and also `<= min(X_right M_{K,1}(H), 2 C_D X_right)` uniformly by Lemma 1(g), (b). Because `M_K` is strictly concave and increasing on `(0, inf)` (Lemma 1), Jensen's inequality gives

```text
int_0^1 M_K(eta_t) dt <= M_K( int_0^1 eta_t dt ) <= M_K(mean).
```

Taking the minimum over the three valid averaged bounds yields the claimed inequality. QED

**Lemma 9 (origin panel).** Let `X <= a = 1e-5`, `zeta = C_D(||Wbar|| + r*)`, `V >= v_0 = 0.22`, `0.44 < lam < 0.45`, and `qq = 2 zeta/v_0`. Then

```text
|q - 2| <= (qq + (2 + qq a) qq e^(qq a)) X <= 106 X,
|g - 4/c| <= 95 X,    |g_1 - 4/c| <= 943 X,    |m| <= 245 X,
|f/X + 4 ell/c^2| <= 5000 X,    ||f - Pi f|| <= 2 * 5000 * X_1^2/omega_1   on (0, X_1].
```

*Proof.*

- *`q`:* with `theta = int_{-inf}^s (lam/V - 2)` and `e_1 = lam/V - 2`, we have `q = (2 + e_1) e^theta`, so `q - 2 = (2 + e_1)(e^theta - 1) + e_1`, where `|e_1|, |theta| <= qq X`.
- *`g`:* use `V(g - 4/c)' + (1 + V)(g - 4/c) = (q - 2) - 4Z/c`.
- *`g_1`:* use `V(g_1 - 4/c) = (q - 2) - (g - 4/c) - 4Z/c`.
- *`m`:* integrate (4.1).
- *`f`:* `y = f + (4 ell/c^2)X` satisfies `V y' + y = Q m + Q(ell Z - lam z)/(lam V) - G' v + (4 ell/c^2)(1+V)X`. The order `X` terms cancel because `1 + lam/2 = c/2`, leaving a forcing bounded by `5000 X^2`.
- *Interpolation:* `Pi` reproduces linear functions of `X`, and `X/omega` is increasing. QED

The same estimates supply the initial conditions at `s = -24`:

```text
|M| <= 100X,   |mz| <= 20X,   |D_0 + 4/c^2| <= 5000X,   |dz| <= 200X,
```

as well as the initial data for Lemma 4 (`mb <= 500X`, `m2 <= 10000X`, `(G, Fb, Nb)/omega <= (3, 500, 50000)`), all verified in `cap/margins.py`.

**Lemma 10 (right ray).** For `s = s_N + t`, `t >= 0`, let `2.4 <= V <= 2.45` and `lam < 0.45` on `B*`. The lower bound on `V` follows from Lemma 1(a) via `|K*W| <= kappa ||W|| 2^(-5/4) e^(-beta s)`. Then

```text
Q/omega <= (2.45/2.4) (Q/omega)(s_N) e^(-0.55 t),   1/V - beta > 0.15,   b <= 2,   m2' <= 5,
cc <= mb(s_N) + 10 + 2t.
```

Using `t e^(-0.55t) <= 1` and `t^2 e^(-0.55t) <= 2`, the stationary values of Lemma 4 bound `|DG[h]|/omega` and `|D^2G|/omega` on the infinite ray. Because `Pi = 0` on `(X_N, +inf)`, the first bound is directly the right-tail interpolation error.

*Proof.* `(log(P/omega))' <= 0.45/2.4 - 1 + beta < -0.55`. The factor `2.45/2.4` accounts for `V(s_N)/V(s)` in `Q = lam P/V`. QED

## 7. Composition with A

**Lemma 11.** Let `|h| <= u_j omega` on panel `j` (`j = 0..N`, both tails included), and let `L >= |ell|` and `zeta_p >= sup |z|` on target panel `p`. Put

```text
El_i = (G_i M_i + X_i D_0i)/omega_i,   C_ip = G_i/omega_i 1_{p<=i},
T_ip = (X_i/omega_i) exp(-int_{s_p}^{s_i} (1+1/V)) 1_{p<=i},
```

where `s_p` is the right endpoint of panel `p`. Let `Jm_p`, `Jd_p` bound the endpoint responses of `mz`, `dz` at `s_p` to `|z| <= 1` on panel `p` with zero initial state. In coordinates scaled by `omega_i`,

```text
|B Pi T_0 h| <= |B El| L + |B C| (Jm zeta) + |B T| (Jd zeta) + (starting state),
||A h|| <= max_j u_j + emb(right side).
```

*Proof.* The increment of `mz` on panel `p` is a single scalar common to all nodes `i >= p`, while the increment of `dz` propagates to node `i` through the homogeneous decay `T_ip`. Hence `B` is applied with signs before taking absolute values. QED

For `zeta_p`, we use `|D| <= k 1_{r<0} + D^-` and the unimodality of `D^-` around `0`: the integral of `D^-(t - s)` over a disjoint source panel is maximized at the target endpoint nearest to it. Intersecting with `C_D X_right max u` gives `zeta_p`.

Applying Lemma 11 to the corresponding panel profiles yields:
- `||A||`, from `u = 1`;
- the components of `Z_1`, from the interpolation and tail profiles of Lemmas 8 to 10;
- `Z_2`, from the second-variation profile of Lemma 4;
- `Y_0`, from the panelwise residual envelope of `|F(Wbar)|/omega` (using the pre-ramp interior bound on panels `0..N-1` and the full whole-line bound on panel `N`, taking the smaller of this local bound and `||A|| ||F(Wbar)||`).

**Finite defect.** With the computed matrix midpoint `Mt` and radius `|M - Mt| <= dM`,

```text
||R Pi T_0|| <= ( ||I - B(I - Mt)|| + || |B| dM || ) ||Pi T_0||,      all norms lifted by (5.1).
```

The entries of `M` are enclosed from Lemma 7 applied to `h = omega_j phi_j`, where `K*phi_j` is evaluated analytically via the primitives

```text
C0 = (u+y)log(u+y) + (u-y)log|u-y| - 2u log u,
C1 = ((y^2-u^2)/2) log|(u+y)/(u-y)| + u y.
```

## 8. Center construction, velocity, and residual

The explicit center `Wbar` is continuous on `R`: linear in `X` on `[0, e^(-64)]`, a polynomial of degree at most `d = 28` in `X` on each of the `J = 6080` geometric cells of log-width `1/20` covering `s in [-64, 240]`, a linear ramp to `0` on the final cell `[239.95, 240]`, and identically `0` for `s >= 240`. The auxiliary `Phat` is continuous and positive, piecewise polynomial of degree `28`, and equals `X` on `[0, e^(-64)]`.

**Lemma 12 (velocity enclosure via degree-28 DCT-I Lobatto norm).** Let `Vhat` be the degree-28 piecewise polynomial velocity approximation, `e_node` the maximal error at the `n = 29` Chebyshev-Lobatto nodes of each cell, and `J_knot` the maximal mismatch across any knot `Y` between the two adjacent polynomials continued to `|X/Y - 1| <= (q-1)/(q+1)`, `q = e^(1/20)`. Then

```text
|Vbar - Vhat| <= 35.989 e_node + 36.989 J_knot k (304 + 2).
```

*Proof.* For any fixed ratio `u > 0`, the scaled cell `[u X_0, u q X_0]` has log-length equal to the cell spacing `1/20`, so it contains at most one interior knot `Y`, whose shorter side has relative length at most `(q-1)/(q+1)`. Continuing the polynomial from the longer side shows that `X -> Wbar(uX)` lies uniformly within `J_knot` of a degree-28 polynomial on the cell.

Let `I_d` be polynomial interpolation at the `n = d + 1 = 29` Chebyshev-Lobatto nodes (`d = 28`). With DCT-I endpoint weights `w_0 = w_d = 1/2` and interior weights `w_i = 1` (`0 < i < d`), the interpolant is `I_d f = sum_{i=0}^d w_i c_i T_i` where `c_i = (2/d) sum_{j=0}^d w_j f(x_j) cos(pi i j / d)`. Since `|T_i| <= 1` on `[-1, 1]`, the uniform operator norm satisfies

```text
||I_d|| <= (2/d) sum_{i=0}^d sum_{j=0}^d w_i w_j |cos(pi i j / d)| = 35.9883395... < 35.989,
```

verified directly in Arb (`cap/center.py`). Commuting `I - I_d` with the convolution integral `K*Wbar` and noting that shifts `u > e^(240 - (-64)) = e^304` contribute zero while the remaining kernel mass satisfies `int |K| dr <= k(304 + 2)` yields the stated uniform bound. QED

**Lemma 13 (weighted residual).** Let `pe(s) >= int_{-inf}^s |lam/Vbar - 1 - Phat'/Phat|`, `Qhat = lam Phat/Vbar`, and

```text
R = |Wbar + Vbar Wbar' - Qhat| + Qhat (e^pe - 1).
```

Then `y = |F(Wbar)|/omega` satisfies

```text
y' <= -(1/Vbar + (log omega)') y + R/(omega Vbar) <= -(1/Vbar - beta) y + R/(omega Vbar).
```

*Proof.* `log(P/Phat)` equals the same integral without absolute values because `Phat = X` on the first panel. Since `F = W - G` satisfies `V F' + F = W + V W' - Q`, comparison with (2.1) gives the differential inequality for both signs of `s` (for `s < 0`, `(log omega)' > 0` so replacing `(log omega)'` by `-beta` only discards decay). QED

Beyond `U = 240`, `Wbar = 0`, `F = -G`, and `Q/omega` has a decreasing upper envelope since `lam/Vbar - 1 + beta < 0`. Because `Vbar <= c`,

```text
y <= max( y(U),  sup_{s >= U} (Q/omega) / (1 - beta c) ).
```

Finally, weak differentiation gives `V' = K*W'`, and Lemma 1(f) converts `|Vbar - Vhat| <= e` into the secant derivative enclosure (with `h = 1e-10`)

```text
|Vbar' - Vhat'| <= 2e/h + sup|W'| M_K(h) + h sup|Vhat''|.
```

## 9. Computer-verified inequalities

All inequalities below are rigorously verified in `flint.arb` ball arithmetic by running `cap/run_cap.py` (which executes `constants.py`, `center.py`, `margins.py`, `matrix.py`, `bounds.py`, `radius.py`, and `verification/verify_certificate.py`) with `r_0 = 1.3e-16`, `r* = 1e-6`, center domain `[-64, 240]` (`J = 6080` cells, degree `28`), and `N = 877` projection nodes from `s = -16` to `s = 100.966`. Exported certificate: `cap/b1_cap_certificate.json`.

| Quantity | Certified bound |
|---|---|
| Projection nodes `N` | 877, spanning `s in [-16, 100.966]` |
| `cbar` | `2.447674694067242893979715710216978 +/- 1.17e-34` |
| `||Wbar||` | `< 4.543449` (required `< 5`) |
| `||I_28||` (DCT-I Lobatto norm) | `<= 35.98834 < 35.989` |
| `|Vbar - Vhat|` (global sup) | `<= 2.8748e-22` |
| `inf Vbar` (cells / origin panel / right ray) | `> 0.16713355 / 0.22383734 / 2.44767469` |
| `inf_R V` on `B*` | `>= 0.16713057` (`0.167130574722694302434`) |
| `c - 2` (`lam`) on `B*` | `>= 0.44767173` (`0.447671731003091623645`) |
| `1/c - beta` on `B*` | `>= 0.15855052` (`0.158550528328950973771`) |
| `||F(Wbar)||` (interior / whole line) | `<= 9.5007e-19 / <= 4.2462e-17` |
| `||A||` | `<= 45.8751` |
| Origin constants: `q, g, g_1, m` | `< 94.67, 91.54, 939.42, 219.54` |
| Origin constants: `f, D_0, dz, dhat, Nleft` | `< 2115.46, 1276.51, 22.14, 6.10, 8096.0` |
| `Y_0` (panelwise composition) | `<= 1.0356e-16` (`1.035587190311271672e-16`) |
| `Z_0` (finite inverse defect) | `<= 1.6304e-36` (`1.630348907384e-36`) |
| `Z_1` finite matrix uncertainty | `<= 3.1156e-4` (`0.000311553355699800385580`) |
| `Z_1` smooth interpolation | `<= 0.09218681` (`0.092186804068408318612357`) |
| `Z_1` nonlocal Hilbert / logarithmic | `<= 0.07664170` (`0.076641698756479938081402`) |
| `Z_1` exterior / two tails | `<= 0.00113905` (`0.001139045879672091952065`) |
| `Z_0 + Z_1` total | `<= 0.1702792` (`0.1702791020602601490316`) |
| `Z_2` on `B*` (`r* = 1e-6`) | `<= 161268.69` (`161268.681947829632907`) |
| `p_cons(r_0)` at `r_0 = 1.3e-16` | `<= -4.3049e-18 < 0` (contraction `<= 0.170280`) |
| `p_cons(r*)` at `r* = 1e-6` | `<= -6.6845e-7 < 0` (contraction `<= 0.331548`) |
| Certified root window `[r_min, r_max]` | `[1.2482e-16, 5.1449e-6]` |
| Certified exponent `c_1` | `[2.44767469406724250878136, 2.44767469406724327917807]` |

## 10. Proof of Theorem 1

By the Section 9 lower bounds `inf_R V >= 0.16713057 > 0`, `c - 2 >= 0.44767173 > 0`, and `1/c - beta >= 0.15855052 > 0`, the closed ball `B* = B(Wbar, 1e-6)` is contained in the open domain `U_0`. By Lemmas 3 and 4, `F` is `C^1` on `B*` with `||A D^2G(W)|| <= Z_2 <= 161268.69`. By Lemmas 7 to 13 and the Section 9 bounds on `Y_0`, `Z_0`, `Z_1`, and `Z_2`, the radii polynomial satisfies `p_cons(r_0) <= -4.3049e-18 < 0` at `r_0 = 1.3e-16` and `p_cons(r*) <= -6.6845e-7 < 0` at `r* = 1e-6`. Applying Lemma 6 at `r_0` yields a zero `W` of `F` with `||W - Wbar|| <= 1.3e-16`, and applying Lemma 6 at `r*` proves that `W` is the unique zero of `F` in `B(Wbar, 1e-6)`.

By Lemma 1(c), the scaling exponent satisfies

```text
|c_1 - cbar| <= ell_hat * 1.3e-16 < 3.8520e-16,
```

which rigorously encloses `c_1 in [2.44767469406724250878136, 2.44767469406724327917807]` (interval width `<= 7.7040e-16`). Finally, Lemma 2 establishes `W, Theta in C^inf(R)` and items 1 to 4 of Theorem 1. QED

## 11. Remarks and references

1. **Strict separation from the ground state `B0` and from monotone smooth profiles.**
   - *Ground state `B0` (`arXiv:2106.05422`):* J. Chen, T. Y. Hou, and D. Huang (*Asymptotically self-similar blowup of the Hou-Luo model for the 3D Euler equations*, `arXiv:2106.05422`) rigorously constructed the stable ground state `B0` of the 1D Hou-Luo model via a computer-assisted proof, with scaling exponent `c_0 = 2.99870 +/- 0.00006`. Our certified interval for `c_1` is strictly disjoint from `c_0` (separated by more than `0.55`), proving that `W` is distinct from `B0`.
   - *Analytic smooth-profile existence (`arXiv:2308.01528`):* D. Huang, X. Qin, X. Wang, and D. Wei (*Exact self-similar finite-time blowup of the Hou-Luo model with smooth profiles*, `arXiv:2308.01528`) gave an earlier analytic proof of existence of a smooth exact self-similar profile of the 1D Hou-Luo model with scaling exponent `c_l in (2, 4.53)`. Because `(2, 4.53)` contains our `c_1` interval, the exponent enclosure alone does not separate `B1` from their profile. However, their construction yields a profile for which `W(X)/X` is non-increasing for all `X >= 0`. By Theorem 1, our certified `B1` profile satisfies `lim_{X -> 0+} W(X)/X = W_X(0) = 4/c_1 in (1.6342040, 1.6342041)` (`~= 1.6342`), whereas at `X = 0.3668` (near its maximum `~3.3027` at `X ~= 0.3712`) the explicit center satisfies `Wbar(X)/X ~= 3.3008` and `|W(X) - Wbar(X)| <= r_0 omega(X) <= 1.3e-16 * X`, forcing `W(X)/X > 3.30 > 1.64 > W_X(0)`. Because `W(X)/X` rises from `1.6342` to `3.3008` instead of being non-increasing, the certified `B1` profile is rigorously distinct from the monotone profiles of `arXiv:2308.01528`.
2. **Unstable blow-up hierarchy.** Y. Wang et al. (*Discovery of unstable singularities*, `arXiv:2509.14185`) conducted a numerical exploration of unstable self-similar blow-up profiles for other PDE models (their study does not treat the 1D Hou-Luo model). A high-precision numerical hierarchy of unstable 1D Hou-Luo profiles (`B1` through `B8`) is documented in our numerical precursor at `https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy` (`doi:10.5281/zenodo.25756826`). The present work provides a whole-line computer-assisted proof for the first unstable branch `B1`.
3. **Unstable eigenvalue and Morse index.** Linearizing in self-similar time `sigma = -log tau` with perturbations `e^(mu sigma)` yields
   ```text
   mu w + w + (cX+U) w_X + u W_X = th_X,
   mu th - (c-2) th + (cX+U) th_X + u Theta_X = 0,     u_X = H(w), u(0) = 0.
   ```
   Two symmetry modes are explicit: `mu = 1` from time translation, and `mu = 0` from spatial dilation. Numerically, `B1` exhibits a single genuine unstable eigenvalue near `lambda_1 ~= 0.37384686` (Morse index 1). Certifying this eigenvalue requires a separate spectral enclosure argument, since the spectrum of `DG(Wbar)` is distinct from the fixed-`c` linearized operator above. In our follow-up repository `https://github.com/waydelyle/hou-luo-unstable-hierarchy-cap` (`doi:10.5281/zenodo.25765631`, v1.0.1 `doi:10.5281/zenodo.25797578`, concept `doi:10.5281/zenodo.25765630`), this certified `B1` profile is imported to certify `lambda_1 in [0.373846860274966, 0.373846860278541]` (establishing Morse index `>= 1`); excluding additional unstable spectrum in `Re mu >= 0` (exact Morse index 1) remains open.
4. **Reproducibility and independent audit.** Running `cap/run_cap.py` regenerates all proof stages from `cap/b1_highprec.json` and `cap/mesh.json` and validates `cap/b1_cap_certificate.json` via the standalone arithmetic verifier `verification/verify_certificate.py`. An independent zero-trust audit (`verification/independent_audit.py`) checks `python-flint` ball-arithmetic primitives, re-evaluates the radii polynomial and `c_1` enclosure, and directly evaluates the canonical physical-space 1D Hou-Luo ODE residuals at 20 fixed off-node points across `X in [2.08e-20, 6.86e+59]`, confirming relative residuals `<= 2.2e-34`.
