# Exact Martingale Variance Decomposition and Non-Concentration of Forward-Time Charge Observables in $U(1)$-Conserving Local Random Circuits

*Partial rigorous result on PC-005034 ("Efficiently sampleable quantum simulation ensembles with average-case super-quadratic quantum speedup").*

## 0. Scope, Honest Status, and Relation to PC-005034

This note does **not** solve PC-005034. Specifically, it establishes **no** classical complexity lower bound and **no** super-quadratic quantum speedup. It also does **not** apply to time-independent disordered Hamiltonians (such as the open 1D random-field XXX chain studied numerically in the problem workspace, where the disorder is static across time).

Instead, it proves three exact, self-contained theorems for the **time-dependent** $U(1)$-conserving local random circuit analogue (including an explicit finite 6-gate XXZ/Dzyaloshinskii–Moriya ensemble with zero measure-theoretic subtleties):

1. **Theorem 1 (Exact Doob martingale variance identity):** For *any* finite graph $G=(V,E)$, *any* edge schedule $(e_1,\dots,e_M)$, *any* initial state $\rho_0$, and *any* linear charge observable $O = \sum_{v \in V} c_v Z_v$, the ensemble mean obeys the exact discrete heat equation, the variance (and covariance of any two linear charge observables) admits an exact finite-sum martingale decomposition in terms of the classical backward differences and expected two-site neutral-block Bloch vectors, and the variance satisfies the sharp universal upper bound $\frac{2}{3}(\|c\|_2^2 - \|w_0\|_2^2)$ as well as an explicit deterministic Jensen lower bound.
2. **Theorem 2 (Explicit forward-time fluctuation survival at every depth):** Unlike time-reversal OTOC bounds in non-conserving random circuits (Mele et al., arXiv:2609.37890, which give an existential depth $d_\star$ and explicitly note that their Pauli-right-multiplication proof does not apply unchanged to $U(1)$-symmetric circuits), forward-time charge observables *provably avoid concentration* at **every** explicit depth:
   - **(a) 1D domain wall:** Exact finite-$L$ spectral formula $g_{2r}(j_0) = \frac{4}{L}\sum_{1\le k\le L-1,\,k\text{ odd}}\cos^{2r}(k\pi/L)$ yields $\mathrm{Var}_U[\langle Z_{L/2}\rangle] \ge \frac{1}{948(r+1)}$ for all even $L\ge 4$ and $0 \le r \le L^2/4$, and $\mathrm{Var}_U[\langle Z_{L/2}\rangle] \ge \frac{16}{3L^2}\cos^{4r}(\pi/L)$ for all $r\ge 0$ (exceeding the $S^z=0$ Haar floor $\frac{1}{\binom{L}{L/2}+1}$ up to $r = \Omega(L^3)$).
   - **(b) $d$-dimensional domain wall ($n=L^d$ qubits):** Exact transverse invariance reduces the mean profile identically to 1D, giving the same $\Omega(1/(r+1))$ lower bound for every fixed $d \ge 1$.
   - **(c) 1D uniform half-filling basis state $|z\rangle$ and weighted imbalance $I_z = \frac{1}{L}\sum_{i=0}^{L-1} z_i Z_i$:** Using an exact finite-$L$ DCT-II identity and an exact infinite-chain odd-Catalan identity $\|K_r[2m]-K_r[2m+1]\|_2^2 = \frac{C_{2r-1}}{4^{2r-1}}$, we prove $\mathbb{E}_{z,U}[I_z] = \frac{\mathrm{Tr}(K_T)-1}{L-1}$, $\mathbb{E}_z\,\mathrm{Var}_U[I_z] \ge \frac{1}{136\,L(T-1)^{3/2}}$, and $\mathbb{E}_z\,\mathrm{Var}_U[\langle z|U^\dagger Z_{2m_0} U|z\rangle] \ge \frac{1}{68\,(T-1)^{3/2}}$ for all even $L \ge 8$, $2 \le T \le L/8 + 1$, and interior sites $m_0 \in [T-1, L/2-T]$.
   - **(d) 1D domain-wall global imbalance $I_{\mathrm{DW}}$:** $\mathrm{Var}_U[\langle \mathrm{DW}|U^\dagger I_{\mathrm{DW}} U|\mathrm{DW}\rangle] \ge \frac{1}{3L^2} g_{2r}(j_0)^2 \ge \frac{1}{237\,L^2(r+1)}$ for all even $L \ge 4$ and $0 \le r \le L^2/4$.
3. **Theorem 3 (Marginal-matching truncation residual lower bound):** Any estimator $\widehat{f}_S(U) = \mathrm{Tr}(\sigma_S U_{>S}^\dagger O U_{>S})$ that replaces the evolved state $\rho_S$ at cut $S$ by *any* fixed density matrix $\sigma_S$ independent of $U_{>S}$ matching the single-site charge marginals $\mu_S$ (covering both the classical heat-equation product state and $\overline{\rho}_S = \mathbb{E}_{U_{\le S}}[\rho_S]$; for **diagonal** initial states such as $|\mathrm{DW}\rangle$ under inversion-symmetric admissible ensembles such as Haar, Clifford, and $\mathcal{D}_6$, $\overline{\rho}_S$ equals the classical symmetric simple exclusion process (SSEP) distribution, while for arbitrary coherent inputs off-diagonal neutral coherences need not vanish, though the computational-basis diagonal obeys SSEP unconditionally and both $\overline{\rho}_S$ and $\sum_x p_{\mathrm{SSEP}}(x)|x\rangle\langle x|$ match $\mu_S$) satisfies $\mathbb{E}_U[(f(U)-\widehat{f}_S(U))^2] \ge \mathrm{Var}_U(M_S)$. For the 1D domain wall in the infinite-chain regime ($L \ge 4T+2$, $1 \le r \le T/40$), keeping the final $r$ full layers ($2r$ sublayers) leaves residual MSE $\ge \frac{e^{-4}}{450\,T\sqrt{r}} > \frac{1}{25000\,T\sqrt{r}}$, i.e., **ensemble root-mean-square error (RMSE)** $\ge \frac{e^{-2}}{15\sqrt{2}\,T^{1/2} r^{1/4}} > \frac{1}{157\,T^{1/2} r^{1/4}}$. Thus achieving ensemble RMSE $\le \epsilon$ forces $r \ge \min\!\bigl(\frac{T}{40},\, \frac{c_1^2}{T^2\epsilon^4}\bigr)$ for all $r \ge 1$ (and for $r = 0$ as well whenever $\epsilon < \sqrt{c_1}\,T^{-1/2}$, via Theorem 2(a)), where $c_1 = \frac{e^{-4}}{450}$ and $c_1^2 = \frac{e^{-8}}{202500} > \frac{1}{625{,}000{,}000}$. In particular, ensemble RMSE $\epsilon = O(T^{-3/4})$ (or $O(T^{-1})$) forces $r = \Omega(T)$ (no sub-linear depth marginal-matching truncation), while the coarser **RMSE** target $\epsilon = \delta T^{-1/2}$ forces $r \ge c_1^2 \delta^{-4} = \Omega(\delta^{-4})$ within the bound's regime $1 \le r \le T/40$ (and $r \ge \min(T/40, c_1^2\delta^{-4})$ overall for $r \ge 1$, excluding $r=0$ when $0 < \delta < \sqrt{c_1}$; constant RMSE $\epsilon = \delta$ is unconstrained once $T > c_1/\delta^2$). Theorem 3 bounds ensemble RMSE, **not** a circuit-specific fixed ($T$-independent) failure probability on typical instances (reverse Markov yields only $\Omega(T^{-1} r^{-1/2})$ failure probability).

All identities, finite-size assertions, and decimal bounds (rigorously rounded via `ROUND_FLOOR` / `ROUND_CEILING` with `flint.arb` and exact `fractions.Fraction` arithmetic) are verified deterministically by `verify.py`, with captured output in `check_output.txt`.

---

## 1. Setup and Admissible Gate Ensembles

Let $G = (V, E)$ be a finite simple graph on $n = |V| \ge 2$ qubits, and let $\mathbf{e} = (e_1, \dots, e_M)$ be any finite ordered sequence of edges $e_k = (a_k, b_k) \in E$ ($a_k \ne b_k$). A random circuit is $U = u_M \cdots u_1$, where $u_1, \dots, u_M$ are mutually independent two-qubit unitaries, with $u_k$ acting on qubits $(a_k, b_k)$ and as the identity on $V \setminus \{a_k, b_k\}$.

For any pair of distinct qubits $(a, b)$, decompose the two-qubit space by total $Z$-charge into $\mathbb{C}|00\rangle \oplus \mathcal{H}_{ab,1} \oplus \mathbb{C}|11\rangle$, where $\mathcal{H}_{ab,1} = \mathrm{span}\{|01\rangle, |10\rangle\}$. Using the computational-basis convention $Z|0\rangle = +|0\rangle$, $Z|1\rangle = -|1\rangle$, $X|0\rangle = |1\rangle$, $Y|0\rangle = i|1\rangle$, define the three Hermitian operators
$$\Sigma_x^{(ab)} := \frac{1}{2}(X_a X_b + Y_a Y_b), \qquad \Sigma_y^{(ab)} := \frac{1}{2}(Y_a X_b - X_a Y_b), \qquad \Sigma_z^{(ab)} := \frac{1}{2}(Z_a - Z_b).$$
Direct evaluation on $\{|00\rangle, |01\rangle, |10\rangle, |11\rangle\}$ shows that all three vanish on $|00\rangle$ and $|11\rangle$, and on the ordered basis $(|01\rangle, |10\rangle)$ of $\mathcal{H}_{ab,1}$ they coincide with the standard Pauli matrices:
$$\Sigma_x^{(ab)}\big|_{\mathcal{H}_{ab,1}} = \sigma_x = \begin{pmatrix}0&1\\1&0\end{pmatrix}, \qquad \Sigma_y^{(ab)}\big|_{\mathcal{H}_{ab,1}} = \sigma_y = \begin{pmatrix}0&-i\\i&0\end{pmatrix}, \qquad \Sigma_z^{(ab)}\big|_{\mathcal{H}_{ab,1}} = \sigma_z = \begin{pmatrix}1&0\\0&-1\end{pmatrix}.$$

**Definition 1 ($U(1)$ neutral-block spherical 2-design).** A distribution $\mathcal{D}$ on two-qubit unitaries is *admissible* if every $u \in \mathrm{supp}(\mathcal{D})$ commutes with $Z_a + Z_b$ (so $u = e^{i\phi_0}|00\rangle\langle 00| \oplus v \oplus e^{i\phi_2}|11\rangle\langle 11|$ with $v \in \mathrm{U}(2)$ acting on $\mathcal{H}_{ab,1}$) and the neutral block $v$ satisfies
$$\mathbb{E}_v[v^\dagger \sigma_z v] = 0, \qquad \mathbb{E}_v\!\left[(v^\dagger \sigma_z v)^{\otimes 2}\right] = \frac{1}{3}\bigl(\sigma_x^{\otimes 2} + \sigma_y^{\otimes 2} + \sigma_z^{\otimes 2}\bigr). \tag{1}$$
Equivalently, writing $v^\dagger \sigma_z v = \mathbf{n}(v) \cdot \boldsymbol{\sigma}$ with $\mathbf{n}(v) \in S^2 \subset \mathbb{R}^3$, we require $\mathbb{E}[\mathbf{n}] = 0$ and $\mathbb{E}[n_\alpha n_\beta] = \frac{1}{3}\delta_{\alpha\beta}$ for all $\alpha, \beta \in \{x, y, z\}$. The phases $\phi_0, \phi_2$ are arbitrary (random or deterministic).

Three concrete admissible ensembles are:
1. **Haar-random $U(1)$-conserving gates:** $v$ Haar-random in $\mathrm{U}(2)$ (or $\mathrm{SU}(2)$) and $\phi_0, \phi_2$ arbitrary (e.g., independent uniform in $[0, 2\pi)$). Then $\mathbf{n}(v)$ is uniform on $S^2$, so (1) holds.
2. **Any neutral-block unitary 2-design** (e.g., the 24-element single-qubit Clifford group on $\mathcal{H}_{ab,1}$).
3. **Explicit finite 6-gate ensemble $\mathcal{D}_6$:** uniform over $\{g_1, \dots, g_6\}$, each acting as $I$ on $|00\rangle, |11\rangle$ and on $\mathcal{H}_{ab,1}$ as
   $$g_1 = I,\quad g_2 = \sigma_x,\quad g_3 = e^{-i\frac{\pi}{4}\sigma_x},\quad g_4 = e^{+i\frac{\pi}{4}\sigma_x},\quad g_5 = e^{-i\frac{\pi}{4}\sigma_y},\quad g_6 = e^{+i\frac{\pi}{4}\sigma_y}.$$
   Their conjugations $g_j^\dagger \sigma_z g_j$ are $\{+\sigma_z, -\sigma_z, +\sigma_y, -\sigma_y, -\sigma_x, +\sigma_x\}$, i.e., the six vertices of the regular octahedron on $S^2$, which satisfies (1) exactly (verified in exact Gaussian-rational arithmetic by `verify.py`). Note that every $g_j$ is generated by two-site $U(1)$-conserving spin terms $X_a X_b + Y_a Y_b$, $Y_a X_b - X_a Y_b$, $Z_a - Z_b$, and $Z_a Z_b$.

---

## 2. Theorem 1: Exact Doob Martingale Variance Identity

For each $k \in \{1, \dots, M\}$ with $e_k = (a_k, b_k)$, let $P_k \in \mathbb{R}^{V \times V}$ be the symmetric doubly stochastic orthogonal projector replacing $(x_{a_k}, x_{b_k})$ by $\bigl(\frac{x_{a_k}+x_{b_k}}{2}, \frac{x_{a_k}+x_{b_k}}{2}\bigr)$ and leaving all other coordinates fixed.

Fix any initial density matrix $\rho_0$ and any linear charge observable $O = \sum_{v \in V} c_v Z_v$ ($c \in \mathbb{R}^V$). Define:
- $f(U) := \mathrm{Tr}(\rho_0 U^\dagger O U)$,
- $\rho_k := u_k \cdots u_1 \rho_0 u_1^\dagger \cdots u_k^\dagger$ (with $\rho_0$ at $k=0$),
- $\mu_k := P_k \cdots P_1 \mu_0$ where $\mu_0(v) := \mathrm{Tr}(\rho_0 Z_v)$,
- $w_k := P_{k+1} \cdots P_M c$ for $k = 0, \dots, M-1$, and $w_M := c$,
- $\mathbf{r}_k(\rho) := \bigl(\mathrm{Tr}(\rho \Sigma_x^{(e_k)}),\, \mathrm{Tr}(\rho \Sigma_y^{(e_k)}),\, \mathrm{Tr}(\rho \Sigma_z^{(e_k)})\bigr) \in \mathbb{R}^3$.

**Theorem 1.** Suppose $U = u_M \cdots u_1$ with independent $u_k \sim \mathcal{D}_k$, where each $\mathcal{D}_k$ is admissible (Definition 1). Write $\mathcal{F}_k = \sigma(u_1, \dots, u_k)$ and $M_k = \mathbb{E}[f(U) \mid \mathcal{F}_k]$. Then:
1. **(Exact conditional and unconditional mean):** For every $0 \le k \le M$,
   $$M_k = \sum_{v \in V} w_k(v)\,\mathrm{Tr}(\rho_k Z_v), \qquad \mathbb{E}_U[f(U)] = M_0 = \mu_0^\top w_0 = c^\top \mu_M,$$
   and $\mathbb{E}_{U_{\le k}}[\mathrm{Tr}(\rho_k Z_v)] = \mu_k(v)$ for every $v \in V$.
2. **(Exact variance and covariance polarization):** For any two linear charge observables $O^{(1)} = \sum_v c^{(1)}_v Z_v$ and $O^{(2)} = \sum_v c^{(2)}_v Z_v$ with backward weights $w_k^{(1)}, w_k^{(2)}$,
   $$\mathrm{Cov}_U\bigl(f^{(1)}(U), f^{(2)}(U)\bigr) = \frac{1}{3} \sum_{k=1}^M \bigl(w_k^{(1)}(a_k) - w_k^{(1)}(b_k)\bigr)\bigl(w_k^{(2)}(a_k) - w_k^{(2)}(b_k)\bigr)\,\mathbb{E}_{U_{<k}}\!\bigl[\|\mathbf{r}_k(\rho_{k-1})\|_2^2\bigr]. \tag{2}$$
   In particular, for $O^{(1)} = O^{(2)} = O$,
   $$\mathrm{Var}_U[f(U)] = \frac{1}{3} \sum_{k=1}^M \bigl(w_k(a_k) - w_k(b_k)\bigr)^2\,\mathbb{E}_{U_{<k}}\!\bigl[\|\mathbf{r}_k(\rho_{k-1})\|_2^2\bigr]. \tag{3}$$
   Moreover, if $\rho_{k,1}$ denotes the $2 \times 2$ block of the two-site reduced density matrix $\mathrm{Tr}_{V \setminus \{a_k, b_k\}}(\rho_{k-1})$ on $\mathcal{H}_{e_k,1}$, then $\|\mathbf{r}_k(\rho_{k-1})\|_2^2 = 2\,\mathrm{Tr}(\rho_{k,1}^2) - (\mathrm{Tr}\,\rho_{k,1})^2 \le (\mathrm{Tr}\,\rho_{k,1})^2 \le 1$.
3. **(Exact $L^2$ telescoping and sharp universal upper bound):**
   $$\sum_{k=1}^M \bigl(w_k(a_k) - w_k(b_k)\bigr)^2 = 2\bigl(\|c\|_2^2 - \|w_0\|_2^2\bigr), \tag{4}$$
   and consequently
   $$\mathrm{Var}_U[f(U)] \le \frac{2}{3}\bigl(\|c\|_2^2 - \|w_0\|_2^2\bigr). \tag{5}$$
   Equality in (5) is attained at $n=2, M=1, e_1=(0,1), \rho_0 = |01\rangle\langle 01|, O = Z_0$, where both sides equal $1/3$.
4. **(Deterministic Jensen lower bound):**
   $$\mathrm{Var}_U[f(U)] \ge \frac{1}{12} \sum_{k=1}^M \bigl(w_k(a_k) - w_k(b_k)\bigr)^2 \bigl(\mu_{k-1}(a_k) - \mu_{k-1}(b_k)\bigr)^2. \tag{6}$$

*Proof.*
(1) For any single admissible gate $u$ on edge $(a, b)$, $Z_a + Z_b$ commutes with $u$, while $Z_a - Z_b = 2\Sigma_z^{(ab)}$ satisfies $\mathbb{E}_u[u^\dagger \Sigma_z^{(ab)} u] = 0$ by (1). Writing $Z_a = \frac{1}{2}(Z_a+Z_b) + \Sigma_z^{(ab)}$ and $Z_b = \frac{1}{2}(Z_a+Z_b) - \Sigma_z^{(ab)}$ gives
$$\mathbb{E}_u[u^\dagger Z_a u] = \mathbb{E}_u[u^\dagger Z_b u] = \frac{1}{2}(Z_a + Z_b),$$
and $\mathbb{E}_u[u^\dagger Z_v u] = Z_v$ for $v \notin \{a, b\}$. By independence of $u_1,\dots,u_M$ and backward induction on $k$, $\mathbb{E}_{U_{>k}}[U_{>k}^\dagger O U_{>k}] = \sum_{v \in V} w_k(v) Z_v$, giving $M_k = \sum_v w_k(v)\,\mathrm{Tr}(\rho_k Z_v)$. Forward induction on $k$ similarly gives $\mathbb{E}_{U_{\le k}}[\mathrm{Tr}(\rho_k Z_v)] = \mu_k(v)$, and $M_0 = \mu_0^\top w_0 = c^\top (P_M\cdots P_1)\mu_0 = c^\top \mu_M$ by symmetry of each $P_k$.

(2) For $k \in \{1, \dots, M\}$, decompose $\sum_v w_k(v) Z_v$ on $e_k = (a_k, b_k)$ as
$$\frac{w_k(a_k)+w_k(b_k)}{2}(Z_{a_k}+Z_{b_k}) + \bigl(w_k(a_k) - w_k(b_k)\bigr)\Sigma_z^{(e_k)} + \sum_{v \notin e_k} w_k(v) Z_v.$$
The first and third terms commute with $u_k$ and equal $\sum_v w_{k-1}(v) Z_v$. Hence the martingale increment $D_k := M_k - M_{k-1}$ is
$$D_k = \bigl(w_k(a_k) - w_k(b_k)\bigr)\,\mathrm{Tr}\!\bigl(\rho_{k-1}\,u_k^\dagger \Sigma_z^{(e_k)} u_k\bigr) = \bigl(w_k(a_k) - w_k(b_k)\bigr)\,\mathbf{n}(v_k) \cdot \mathbf{r}_k(\rho_{k-1}).$$
Conditioned on $\mathcal{F}_{k-1}$, $\mathbf{r}_k(\rho_{k-1})$ is fixed and $v_k$ is independent of $\mathcal{F}_{k-1}$. By (1), for any two observables $O^{(1)}, O^{(2)}$,
$$\mathbb{E}_{u_k}[D_k^{(1)} D_k^{(2)} \mid \mathcal{F}_{k-1}] = \bigl(w_k^{(1)}(a_k)-w_k^{(1)}(b_k)\bigr)\bigl(w_k^{(2)}(a_k)-w_k^{(2)}(b_k)\bigr)\,\sum_{\alpha,\beta} \frac{\delta_{\alpha\beta}}{3}\, r_{k,\alpha}(\rho_{k-1}) r_{k,\beta}(\rho_{k-1}).$$
Since martingale increments are orthogonal in $L^2$ ($\mathbb{E}[D_j^{(1)} D_k^{(2)}] = 0$ for $j < k$ because $\mathbb{E}[D_k^{(2)} \mid \mathcal{F}_{k-1}] = 0$), summing over $k = 1, \dots, M$ gives (2) and (3).

For the norm bound, write the positive semidefinite $2\times 2$ block $\rho_{k,1} = \begin{pmatrix} p & q \\ q^* & s \end{pmatrix} \succeq 0$. Then $r_{k,x} = 2\,\mathrm{Re}\,q$, $r_{k,y} = -2\,\mathrm{Im}\,q$, $r_{k,z} = p - s$, so
$$\|\mathbf{r}_k(\rho_{k-1})\|_2^2 = (p - s)^2 + 4|q|^2 = (p + s)^2 - 4(ps - |q|^2) \le (p + s)^2 = (\mathrm{Tr}\,\rho_{k,1})^2 \le 1,$$
and $\mathrm{Tr}(\rho_{k,1}^2) = p^2 + s^2 + 2|q|^2 = \frac{1}{2}\bigl((p+s)^2 + (p-s)^2 + 4|q|^2\bigr)$, yielding $\|\mathbf{r}_k\|_2^2 = 2\,\mathrm{Tr}(\rho_{k,1}^2) - (\mathrm{Tr}\,\rho_{k,1})^2$.

(3) Since $w_{k-1} = P_k w_k$ replaces $(x, y) := (w_k(a_k), w_k(b_k))$ by $\bigl(\frac{x+y}{2}, \frac{x+y}{2}\bigr)$ and leaves all other entries unchanged,
$$\|w_k\|_2^2 - \|w_{k-1}\|_2^2 = x^2 + y^2 - 2\left(\frac{x+y}{2}\right)^2 = \frac{(x - y)^2}{2}.$$
Summing from $k = 1$ to $M$ gives (4). Combining (3), (4), and $\|\mathbf{r}_k\|_2^2 \le 1$ gives (5). For $n=2, M=1, \rho_0 = |01\rangle\langle 01|, O = Z_0$, we have $c = (1, 0)$, $w_0 = (\frac{1}{2}, \frac{1}{2})$, $\|c\|_2^2 - \|w_0\|_2^2 = \frac{1}{2}$, $\mathbf{r}_1 = (0, 0, 1)$, so both sides equal $\frac{1}{3}$.

(4) Retain only the $z$-component in (3) and apply Jensen's inequality:
$$\mathbb{E}_{U_{<k}}\bigl[\|\mathbf{r}_k(\rho_{k-1})\|_2^2\bigr] \ge \mathbb{E}_{U_{<k}}\bigl[r_{k,z}(\rho_{k-1})^2\bigr] \ge \bigl(\mathbb{E}_{U_{<k}}[r_{k,z}(\rho_{k-1})]\bigr)^2 = \frac{1}{4}\bigl(\mu_{k-1}(a_k) - \mu_{k-1}(b_k)\bigr)^2,$$
using part (1) for $\mathbb{E}_{U_{<k}}[\mathrm{Tr}(\rho_{k-1}(Z_{a_k}-Z_{b_k}))] = \mu_{k-1}(a_k) - \mu_{k-1}(b_k)$. Multiplying by $\frac{1}{3}$ gives (6). $\square$

*Remark (Exact check of the Haar-$U(1)$ 2-copy transfer matrix).* For the Haar-random $\mathrm{U}(1)\oplus\mathrm{U}(2)\oplus\mathrm{U}(1)$ ensemble, the two-copy gate twirl $\mathcal{M}(A) = \mathbb{E}_u[(u^\dagger \otimes u^\dagger) A (u \otimes u)]$ preserves the 6-dimensional local phase-invariant basis $\{|0\rangle\langle 0|^{\otimes 2}, |1\rangle\langle 1|^{\otimes 2}, |0\rangle\langle 0|\otimes|1\rangle\langle 1|, |1\rangle\langle 1|\otimes|0\rangle\langle 0|, |0\rangle\langle 1|\otimes|1\rangle\langle 0|, |1\rangle\langle 0|\otimes|0\rangle\langle 1|\}$ per site. On two sites, `verify.py` constructs the exact rational $36 \times 36$ matrix $\mathcal{M}$ via $\mathrm{U}(2)$ Weingarten calculus and verifies $\mathcal{M} = \mathcal{M}^\top$, $\mathcal{M}^2 = \mathcal{M}$, $\mathrm{rank}(\mathcal{M}) = 16$, exact preservation of $I^{\otimes 2}$ and $(Z_a+Z_b)^{\otimes 2}$, and exact rational variance agreement with the 6-gate ensemble (`13/54` at $L=4, M=4$, domain wall).

---

## 3. Theorem 2: Explicit Forward-Time Non-Concentration

For any even $L \ge 2$, index sites by $\{0, \dots, L-1\}$ and define the two commuting-pair sublayer projectors $P_{\mathrm{even}}$ (edges $(2j, 2j+1)$ for $0 \le 2j \le L-2$) and $P_{\mathrm{odd}}$ (edges $(2j+1, 2j+2)$ for $1 \le 2j+1 \le L-3$). Let $j_0 := L/2 - 1$ be the central bond joining $(j_0, j_0+1) = (L/2-1, L/2)$, and write $P_0 := P_{\mathrm{even}}, P_1 := P_{\mathrm{odd}}$ if $j_0$ is even ($L \equiv 2 \pmod 4$), or $P_0 := P_{\mathrm{odd}}, P_1 := P_{\mathrm{even}}$ if $j_0$ is odd ($L \equiv 0 \pmod 4$), so that $P_0$ always acts on the central bond $(j_0, j_0+1)$.

Notice that on the fixed half-filling sector $\sum_{v} Z_v = 0$ of dimension $D_L = \binom{L}{L/2}$, a Haar-random state $|\psi\rangle$ satisfies $\mathbb{E}_{\mathrm{Haar}}[\langle\psi|Z_v|\psi\rangle^2] = \frac{\mathrm{Tr}(Z_v)^2 + \mathrm{Tr}(Z_v^2)}{D_L(D_L+1)} = \frac{1}{\binom{L}{L/2}+1}$ (since $\mathrm{Tr}(Z_v)=0$ and $Z_v^2=I$).

### Lemma 1 (Exact finite-$L$ domain-wall gradient and elementary bounds)
For even $L \ge 2$ and $\mu_0 = (+1^{L/2}, -1^{L/2})$ (the domain wall $|\mathrm{DW}\rangle = |0^{L/2} 1^{L/2}\rangle$), let $\mu^{(r)} := (P_1 P_0)^r \mu_0$ for any integer $r \ge 0$. Then:
1. **(Exact spectral identity):**
   $$g_{2r}(j_0) := \mu^{(r)}(j_0) - \mu^{(r)}(j_0 + 1) = \frac{4}{L} \sum_{\substack{1 \le k \le L-1 \\ k\text{ odd}}} \cos^{2r}\!\left(\frac{k\pi}{L}\right). \tag{7}$$
2. **(Exact infinite-chain identity):** Whenever $0 \le r \le (L-2)/4$,
   $$g_{2r}(j_0) = 2^{1-2r} \binom{2r}{r}. \tag{8}$$
3. **(Uniform lower bounds):** For all even $L \ge 4$ and all $r \ge 0$,
   $$g_{2r}(j_0) \ge \frac{8}{L} \cos^{2r}\!\left(\frac{\pi}{L}\right). \tag{9}$$
   Moreover, for all even $L \ge 4$ and all $0 \le r \le L^2/4$,
   $$g_{2r}(j_0) \ge \frac{1}{2\sqrt{2}\,\pi\sqrt{r+1}}. \tag{10}$$
   *(Edge case $L=2$: $g_0(0)=2$, while $g_{2r}(0)=0$ for all $r\ge 1$ because $\cos(\pi/2)=0$.)*

*Proof.*
(1) For any vector $\mu \in \mathbb{R}^L$, set $g(j) := \mu(j) - \mu(j+1)$ for $j \in \{0,\dots,L-2\}$, with convention $g(-1) = g(L-1) = 0$. Partition $\{0,\dots,L-2\} = E_0 \sqcup E_1$, where $E_0$ contains indices of parity $j_0 \bmod 2$ and $E_1$ contains indices of parity $1 - (j_0 \bmod 2)$. Whenever $g$ is supported on $E_0$, applying $P_0$ sets $g'(j) = 0$ for $j \in E_0$ and, for every $j \in E_1$,
$$g'(j) = \frac{\mu(j-1)+\mu(j)}{2} - \frac{\mu(j+1)+\mu(j+2)}{2} = \frac{1}{2}\bigl(g(j-1) + g(j+1)\bigr)$$
(since $g(j)=0$; at a boundary site $j=0$ or $j=L-2$ belonging to $E_1$, the outer qubit is untouched by $P_0$, so e.g. $g'(0) = \mu(0) - \frac{\mu(1)+\mu(2)}{2} = g(0) + \frac{1}{2}g(1) = \frac{1}{2}g(1) = \frac{1}{2}(g(-1)+g(1))$ under $g(-1)=0$). Symmetrically, whenever $g$ is supported on $E_1$, applying $P_1$ gives $g' = A g$ where $A \in \mathbb{R}^{(L-1)\times(L-1)}$ is the normalized path adjacency matrix $(Av)(j) = \frac{1}{2}(v(j-1)+v(j+1))$ with $v(-1)=v(L-1)=0$. Since $g_0 = 2\delta_{j_0}$ is supported on $E_0$, induction gives $g_{2r} = 2 A^{2r} \delta_{j_0}$.

The orthonormal eigenbasis of $A$ is $\phi_k(j) = \sqrt{\frac{2}{L}}\sin\!\left(\frac{k\pi(j+1)}{L}\right)$ ($k=1,\dots,L-1$) with eigenvalues $\cos\!\left(\frac{k\pi}{L}\right)$, because $\frac{1}{2}\bigl[\sin\frac{k\pi m}{L} + \sin\frac{k\pi(m+2)}{L}\bigr] = \cos\frac{k\pi}{L}\sin\frac{k\pi(m+1)}{L}$, $\sin(0)=\sin(k\pi)=0$, and $\sum_{m=1}^{L-1}\sin^2\frac{k\pi m}{L} = \frac{L}{2}$. Since $j_0 + 1 = L/2$, $\phi_k(j_0)^2 = \frac{2}{L}\sin^2(k\pi/2) = \frac{2}{L}$ for odd $k$ and $0$ for even $k$. Expanding $2\langle \delta_{j_0}, A^{2r} \delta_{j_0}\rangle$ yields (7).

(2) For $r \le (L-2)/4$, the support of $A^{2r}\delta_{j_0}$ lies in $[j_0 - 2r, j_0 + 2r] \subseteq [0, L-2]$, so it equals the $2r$-step transition probability of an unrestricted simple symmetric random walk on $\mathbb{Z}$, namely $2^{-2r}\binom{2r}{r}$. Multiplying by $2$ gives (8).

(3) Every term in (7) is nonnegative. For even $L \ge 4$, $k=1$ and $k=L-1$ are distinct odd integers with $\cos^{2r}((L-1)\pi/L) = \cos^{2r}(\pi/L)$, giving (9). For (10), $r=0$ gives $g_0(j_0)=2 > \frac{1}{2\sqrt{2}\,\pi}$. For $1 \le r \le L^2/4$:
- *Case 1: $r \le L^2/(2\pi^2)$.* For $x \in [0,1]$, $\cos x \ge 1 - x^2/2 \ge e^{-x^2}$ (for $h(x) = 1 - x^2/2 - e^{-x^2}$, $h'(x) = x(2e^{-x^2}-1)$ changes sign from $+$ to $-$ at $x=\sqrt{\ln 2}\in(0,1)$, and $h(0)=0$, $h(1)=1/2 - e^{-1} > 0$). Put $K := \lfloor L/(\pi\sqrt{2r}) \rfloor \ge 1$. Since $K \le L/(\pi\sqrt{2}) < L/2$, the odd integers $k \in \{1, \dots, K\}$ and their reflections $L-k$ are disjoint in $\{1,\dots,L-1\}$, giving $2\lceil K/2\rceil \ge K > \frac{L}{2\pi\sqrt{2r}}$ terms (using $\lfloor y \rfloor > y/2$ for all $y \ge 1$). Each satisfies $x = k\pi/L \le 1/\sqrt{2r} < 1$ and $2rx^2 \le 1$, so $\cos^{2r}(k\pi/L) \ge e^{-1}$. Hence $g_{2r}(j_0) \ge \frac{4}{L}\cdot\frac{L}{2\pi\sqrt{2r}}\cdot e^{-1} = \frac{\sqrt{2}}{\pi e \sqrt{r}} > \frac{1}{2\sqrt{2}\,\pi\sqrt{r+1}}$ (since $4 > e$).
- *Case 2: $L^2/(2\pi^2) < r \le L^2/4$.* Consider $q(x) = \frac{\ln\cos x}{x^2}$ on $(0, \pi/2)$. Its numerator in $q'(x) = \frac{p(x)}{x^3}$ satisfies $p(0)=0$ and $p'(x) = \tan x - x\sec^2 x = \frac{\sin(2x)-2x}{2\cos^2 x} < 0$ on $(0,\pi/2)$, so $q$ is strictly decreasing. Thus for all $x \in [0, \pi/4]$, $\cos x \ge e^{-\alpha x^2}$ with $\alpha := \frac{8\ln 2}{\pi^2}$ (verified in `verify.py`: $\alpha < 0.561843942182$). Since $L \ge 4$ implies $\pi/L \le \pi/4$ and $r \le L^2/4$, (9) yields
  $$g_{2r}(j_0) \ge \frac{8}{L}\exp\!\left(-\frac{16 r \ln 2}{L^2}\right) \ge \frac{8}{L}\cdot \frac{1}{16} = \frac{1}{2L} > \frac{1}{2\sqrt{2}\,\pi\sqrt{r}} > \frac{1}{2\sqrt{2}\,\pi\sqrt{r+1}},$$
  using $r > L^2/(2\pi^2) \implies L < \pi\sqrt{2r}$. $\square$

### Theorem 2 (Non-concentration of forward-time charge observables)
Let the gates be drawn independently from any admissible $U(1)$ ensembles (Definition 1).

**(a) 1D domain wall, single-site charge.** For even $L \ge 4$, $\rho_0 = |\mathrm{DW}\rangle\langle\mathrm{DW}|$, schedule $(P_0, P_1)^r P_0$ ($2r+1$ sublayers, $r \ge 0$), and $O = Z_{L/2}$,
$$\mathrm{Var}_U[f(U)] \ge \frac{1}{12}\,g_{2r}(j_0)^2 = \frac{1}{12}\left(\frac{4}{L}\sum_{\substack{1\le k\le L-1\\k\text{ odd}}}\cos^{2r}\!\left(\frac{k\pi}{L}\right)\right)^2. \tag{11}$$
Consequently, for all $0 \le r \le L^2/4$,
$$\mathrm{Var}_U[f(U)] \ge \frac{1}{96\pi^2(r+1)} > \frac{1}{948\,(r+1)}, \tag{12}$$
and for all $r \ge 0$, $\mathrm{Var}_U[f(U)] \ge \frac{16}{3L^2}\cos^{4r}(\pi/L)$, which exceeds the $S^z=0$ Haar floor $\frac{1}{\binom{L}{L/2}+1}$ up to cubic depth $r = \Omega(L^3)$ (in particular, for every $L \ge 12$ and all $r \le \lfloor \frac{\ln 2}{8\pi^2} L^3\rfloor$, certified in `verify.py`).

*Proof.* Keep only the single gate $k^\star$ on the central bond $(j_0, j_0+1)$ in the final sublayer $P_0$ in (6). Because $k^\star$ lies in the final sublayer, $w_{k^\star} = c = \delta_{j_0+1}$, so $(w_{k^\star}(j_0) - w_{k^\star}(j_0+1))^2 = 1$, and $\mu_{k^\star-1}(j_0) - \mu_{k^\star-1}(j_0+1) = g_{2r}(j_0)$. Substituting into (6) gives (11), and (9)–(10) give (12) and the all-$r$ bound. (Certified check: $\frac{1}{96\pi^2} \ge 0.001055428996 > 1/948$.) For cubic-depth dominance over the Haar floor, $\binom{L}{L/2} \ge \frac{2^L}{L+1}$ and $\cos^{4r}(\pi/L) \ge 2^{-32 r/L^2}$ (from $\cos x \ge e^{-\alpha x^2}$ on $[0,\pi/4]$) yield $\frac{16}{3L^2} 2^{-32r/L^2} > \frac{L+1}{2^L}$ whenever $r < \frac{L^3}{32} - \frac{3L^2}{32}\log_2 L - O(L^2)$. $\square$

**(b) $d$-dimensional domain wall ($n = L^d$ qubits).** On the open grid $\{0,\dots,L-1\}^d$ ($L \ge 4$ even, any $d \ge 1$), initialize $|\mathrm{DW}_d\rangle$ with qubit $x = (x_1,\dots,x_d)$ in $|0\rangle$ if $x_1 < L/2$ and $|1\rangle$ if $x_1 \ge L/2$. In each round apply axis-1 sublayers $(P_0^{(1)}, P_1^{(1)})$ followed by even/odd sublayers along axes $2,\dots,d$, ending with a final axis-1 sublayer $P_0^{(1)}$ ($r \ge 0$ full rounds plus final $P_0^{(1)}$). Let $O = Z_{x^\star}$ for any interface site $x^\star$ with $x_1^\star = L/2$. Then (11) and (12) hold **verbatim** for every dimension $d \ge 1$.

*Proof.* The initial mean profile $\mu_0(x) = +1$ for $x_1 < L/2$ and $-1$ for $x_1 \ge L/2$ is independent of $(x_2,\dots,x_d)$. Every transverse edge connects two sites with equal $x_1$ and therefore equal mean, leaving $\mu$ identically unchanged; each axis-1 sublayer acts identically to the 1D chain on every transverse fiber. Thus right before the final $P_0^{(1)}$ gate on $((j_0, x_2^\star,\dots,x_d^\star), x^\star)$, the mean difference equals $g_{2r}(j_0)$ and the backward weight difference equals $1$. Applying (6) gives (11)–(12). $\square$

**(c) 1D uniform half-filling basis states $|z\rangle$ and weighted imbalance $I_z$.** For even $L \ge 4$, let $z \in \{\pm 1\}^L$ be uniform on the half-filling sector $\mathcal{Z}_L := \{z \in \{\pm 1\}^L : \sum_{j=0}^{L-1} z_j = 0\}$ (so $|\mathcal{Z}_L| = \binom{L}{L/2}$), take $\rho_0 = |z\rangle\langle z|$, schedule $(P_{\mathrm{even}}, P_{\mathrm{odd}})^{T-1} P_{\mathrm{even}}$ ($2T-1$ sublayers, $T \ge 2$), and set $r := T - 1 \ge 1$, $K_r := (P_{\mathrm{odd}} P_{\mathrm{even}})^r$, $K_T := P_{\mathrm{even}} K_r$, and $I_z := \frac{1}{L}\sum_{j=0}^{L-1} z_j Z_j$. Then:
1. **(Exact ensemble mean):** $K_T$ is symmetric and
   $$\mathbb{E}_{z, U}\bigl[\langle z | U^\dagger I_z U | z \rangle\bigr] = \frac{\mathrm{Tr}(K_T) - 1}{L - 1}. \tag{13}$$
2. **(Exact finite-$L$ DCT-II gradient norm):** For every $m_0 \in \{0,\dots,M-1\}$ ($M := L/2$), letting $d^{(m_0)} := K_r^\top(e_{2m_0} - e_{2m_0+1}) = (P_{\mathrm{even}} P_{\mathrm{odd}})^r (e_{2m_0} - e_{2m_0+1})$,
   $$\|d^{(m_0)}\|_2^2 = \frac{2}{L} \sum_{k=1}^{M-1} \sin^2\!\left(\frac{2k\pi(m_0+\tfrac{1}{2})}{L}\right)\sin^2\!\left(\frac{2k\pi}{L}\right)\cos^{4r-4}\!\left(\frac{k\pi}{L}\right), \tag{14}$$
   $$\sum_{m_0=0}^{M-1} \|d^{(m_0)}\|_2^2 = 2\sum_{k=1}^{M-1} \sin^2\!\left(\frac{k\pi}{L}\right)\cos^{4r-2}\!\left(\frac{k\pi}{L}\right). \tag{15}$$
3. **(Exact odd-Catalan identity on interior bonds):** Whenever $r \le m_0 \le M - 1 - r$, we have $d^{(m_0)}_{2m_0} = d^{(m_0)}_{2m_0+1} = 0$ and
   $$\|d^{(m_0)}\|_2^2 = \frac{C_{2r-1}}{4^{2r-1}} = \frac{1}{2r \cdot 4^{2r-1}}\binom{4r-2}{2r-1} \ge \frac{1}{4\sqrt{2}\,r^{3/2}}, \tag{16}$$
   where $C_m = \frac{1}{m+1}\binom{2m}{m}$ is the $m$-th Catalan number.
4. **(Certified inverse-polynomial fluctuation bounds):** For all even $L \ge 8$ and all $2 \le T \le L/8 + 1$ (so $1 \le r \le L/8$ and there are $M - 2r \ge L/4$ interior bonds),
   $$\mathbb{E}_z\,\mathrm{Var}_U\bigl[\langle z | U^\dagger I_z U | z \rangle\bigr] \ge \frac{1}{96\sqrt{2}\,L\,(T-1)^{3/2}} > \frac{1}{136\,L\,(T-1)^{3/2}}, \tag{17}$$
   and for every interior even site $2m_0$ with $T-1 \le m_0 \le L/2 - T$,
   $$\mathbb{E}_z\,\mathrm{Var}_U\bigl[\langle z | U^\dagger Z_{2m_0} U | z \rangle\bigr] \ge \frac{1}{48\sqrt{2}\,(T-1)^{3/2}} > \frac{1}{68\,(T-1)^{3/2}}. \tag{18}$$

*Proof.*
(1) By Theorem 1(1), $\mathbb{E}_U[\langle z|U^\dagger I_z U|z\rangle] = \frac{1}{L} z^\top K_T z$. Since $P_{\mathrm{even}}, P_{\mathrm{odd}}$ are symmetric, $K_T^\top = K_T$. For uniform $z \in \mathcal{Z}_L$, $\mathbb{E}_z[z_i^2] = 1$ and $\mathbb{E}_z[z_i z_j] = -\frac{1}{L-1}$ for $i \ne j$ (since $0 = \mathbb{E}[(\sum_j z_j)^2] = L + L(L-1)\mathbb{E}[z_0 z_1]$). Because each row of $K_T$ sums to $1$, $\sum_{i \ne j} (K_T)_{ij} = L - \mathrm{Tr}(K_T)$, giving $\frac{1}{L}\bigl[\mathrm{Tr}(K_T) - \frac{L - \mathrm{Tr}(K_T)}{L-1}\bigr] = \frac{\mathrm{Tr}(K_T)-1}{L-1}$.

(2) Because $P_{\mathrm{even}}$ acts last in $(P_{\mathrm{even}} P_{\mathrm{odd}})^r$, the vector $v_t := (P_{\mathrm{even}} P_{\mathrm{odd}})^t(e_{2m_0}-e_{2m_0+1})$ satisfies $v_t(2m) = v_t(2m+1) =: u_t(m)$ for all $t \ge 1$ and $m \in \{0,\dots,M-1\}$, so $\|v_r\|_2^2 = 2\|u_r\|_2^2$. One step of $P_{\mathrm{even}} P_{\mathrm{odd}}$ maps $u_t$ to $u_{t+1} = W u_t$, where $W \in \mathbb{R}^{M \times M}$ is the reflecting lazy random walk $(Wu)(m) = \frac{1}{4}u(m-1) + \frac{1}{2}u(m) + \frac{1}{4}u(m+1)$ with reflecting boundaries $u(-1) := u(0)$ and $u(M) := u(M-1)$. Direct substitution verifies that the DCT-II vectors $\psi_k(m) = \sqrt{\frac{2}{M}}\cos\!\left(\frac{k\pi(m+1/2)}{M}\right)$ ($k=1,\dots,M-1$) and $\psi_0(m) = M^{-1/2}$ are orthonormal eigenvectors of $W$ with eigenvalues $\frac{1}{2} + \frac{1}{2}\cos\frac{k\pi}{M} = \cos^2\frac{k\pi}{L}$. At $t = 1$, direct evaluation gives $u_1 = \frac{1}{4}(\delta_{m_0-1} - \delta_{m_0+1})$ under the same boundary identification ($-1 \equiv 0$, $M \equiv M-1$), so $\langle \psi_0, u_1\rangle = 0$ and for $k \ge 1$:
$$\langle \psi_k, u_1\rangle = \frac{1}{4}\sqrt{\frac{2}{M}}\left[\cos\frac{k\pi(m_0-\tfrac{1}{2})}{M} - \cos\frac{k\pi(m_0+\tfrac{3}{2})}{M}\right] = \frac{1}{2}\sqrt{\frac{2}{M}}\sin\frac{k\pi(m_0+\tfrac{1}{2})}{M}\sin\frac{k\pi}{M}.$$
Applying Parseval to $2\|W^{r-1}u_1\|_2^2$ with $M=L/2$ gives (14). Summing over $m_0 = 0,\dots,M-1$ uses $\sum_{m_0=0}^{M-1}\sin^2\frac{k\pi(m_0+1/2)}{M} = \frac{M}{2}$ (for $1\le k\le M-1$) and $\sin^2\frac{2k\pi}{L} = 4\sin^2\frac{k\pi}{L}\cos^2\frac{k\pi}{L}$ to yield (15).

(3) After $r$ rounds of $P_{\mathrm{even}} P_{\mathrm{odd}}$, the support of $d^{(m_0)}$ lies in $[2m_0 - 2r, 2m_0 + 2r + 1] \subseteq [0, L-1]$ whenever $r \le m_0 \le M - 1 - r$, so the walk is identical to that on $\mathbb{Z}$. Reflection $x \mapsto 4m_0 + 1 - x$ preserves both even and odd bond partitions and negates $e_{2m_0}-e_{2m_0+1}$, forcing $d^{(m_0)}_{2m_0} = -d^{(m_0)}_{2m_0+1}$; since $P_{\mathrm{even}}$ acted last, $d^{(m_0)}_{2m_0} = d^{(m_0)}_{2m_0+1}$, hence both equal $0$. On $\mathbb{Z}$, $u_1 = \frac{1}{4}(\delta_{-1}-\delta_1)$ has Fourier transform $\widehat{u}_1(\theta) = \frac{i}{2}\sin\theta$, and $W$ multiplies by $\cos^2(\theta/2)$, so by Parseval:
$$2\|u_r\|_2^2 = \frac{1}{\pi}\int_{-\pi}^{\pi} \frac{1}{4}\sin^2\theta\,\cos^{4r-4}(\theta/2)\,d\theta = \frac{2}{\pi}\int_{-\pi/2}^{\pi/2}\bigl(\cos^{4r-2}\phi - \cos^{4r}\phi\bigr)\,d\phi.$$
Using the Wallis integral $\frac{2}{\pi}\int_{-\pi/2}^{\pi/2}\cos^{2n}\phi\,d\phi = 2\cdot 4^{-n}\binom{2n}{n}$ and $\binom{4r}{2r} = \frac{4r-1}{r}\binom{4r-2}{2r-1}$ yields
$$2\|u_r\|_2^2 = 2\cdot 4^{-(2r-1)}\binom{4r-2}{2r-1}\left(1 - \frac{4r-1}{4r}\right) = \frac{1}{2r\cdot 4^{2r-1}}\binom{4r-2}{2r-1} = \frac{C_{2r-1}}{4^{2r-1}}.$$
The elementary inequality $4^{-n}\binom{2n}{n} \ge \frac{1}{2\sqrt{n}}$ holds for all $n \ge 1$ by induction: base $n=1$ is $\frac{1}{2} \ge \frac{1}{2}$; inductive step follows from $\bigl(\frac{2n+1}{2n+2}\bigr)^2(n+1) - n = \frac{n+1}{(2n+2)^2} > 0$. Setting $n = 2r-1 \ge 1$ gives $\frac{1}{2r\sqrt{4(2r-1)}} \ge \frac{1}{4\sqrt{2}\,r^{3/2}}$.

(4) Retain only the final sublayer $P_{\mathrm{even}}$ in (6). For $O = I_z$, each bond $(2m, 2m+1)$ has backward weight difference $\frac{z_{2m}-z_{2m+1}}{L}$ and forward mean difference $(d^{(m)})^\top z$. Thus
$$\mathbb{E}_z\,\mathrm{Var}_U[I_z] \ge \frac{1}{12 L^2} \sum_{m=0}^{M-1} \mathbb{E}_z\!\left[(z_{2m}-z_{2m+1})^2\bigl((d^{(m)})^\top z\bigr)^2\right].$$
For any fixed bond $(a, b) = (2m, 2m+1)$, $\Pr_z(z_a = -z_b) = \frac{L}{2(L-1)}$, and on this event $(z_a - z_b)^2 = 4$. By flip symmetry $z \mapsto -z$, we may condition on $z_a = +1, z_b = -1$, under which the remaining $L-2$ coordinates $z_R$ are uniform in $\mathcal{Z}_{L-2}$, satisfying $\mathbb{E}[z_i^2]=1$ and $\mathbb{E}[z_i z_j] = -\frac{1}{L-3}$ for $i \ne j$ (for $L \ge 4$). Hence
$$\mathbb{E}_z\bigl[((d^{(m)})^\top z)^2 \mid z_a=1, z_b=-1\bigr] = (d^{(m)}_a - d^{(m)}_b)^2 + \frac{L-2}{L-3}\|d^{(m)}_R\|_2^2 - \frac{1}{L-3}\left(\sum_{j\in R} d^{(m)}_j\right)^2.$$
Since every row of $K_r$ sums to $1$, $\sum_{j} d^{(m)}_j = 0$, so $\sum_{j\in R} d^{(m)}_j = -(d^{(m)}_a + d^{(m)}_b)$. For every interior bond $m \in [r, M-1-r]$, $d^{(m)}_a = d^{(m)}_b = 0$, reducing the expectation exactly to $\frac{L-2}{L-3}\|d^{(m)}\|_2^2 \ge \|d^{(m)}\|_2^2 \ge \frac{1}{4\sqrt{2}\,r^{3/2}}$. Multiplying by $\frac{1}{12 L^2}\cdot\frac{L}{2(L-1)}\cdot 4 = \frac{1}{6L(L-1)} > \frac{1}{6L^2}$ and summing over the $M - 2r \ge L/4$ interior bonds (for $r \le L/8$) yields (17). *(Note: for the edge case $L=4, T=2$, there are no interior bonds and the entire last-layer expectation vanishes identically, as verified in `verify.py`.)*

For single-site $O = Z_{2m_0}$ at an interior bond, keeping only the final gate on $(2m_0, 2m_0+1)$ gives $(w(2m_0)-w(2m_0+1))^2 = 1$, and $\mathbb{E}_z[((d^{(m_0)})^\top z)^2] = \frac{L}{L-1}\|d^{(m_0)}\|_2^2 > \frac{1}{4\sqrt{2}\,r^{3/2}}$ (since $\sum_j d^{(m_0)}_j = 0$). Multiplying by $\frac{1}{12}$ gives (18). (Certified checks: $\frac{1}{96\sqrt{2}} \ge 0.007365695637 > 1/136$ and $\frac{1}{48\sqrt{2}} \ge 0.014731391274 > 1/68$.) $\square$

**(d) 1D domain-wall global imbalance.** Under the setup of Theorem 2(a) with $O = I_{\mathrm{DW}} := \frac{1}{L}\bigl(\sum_{j=0}^{L/2-1} Z_j - \sum_{j=L/2}^{L-1} Z_j\bigr)$, the central gate in the final sublayer $P_0$ has $(w(j_0)-w(j_0+1))^2 = (2/L)^2 = 4/L^2$, giving
$$\mathrm{Var}_U[\langle\mathrm{DW}|U^\dagger I_{\mathrm{DW}} U|\mathrm{DW}\rangle] \ge \frac{1}{3L^2}\,g_{2r}(j_0)^2 \ge \frac{1}{237\,L^2(r+1)} \qquad (L\ge 4\text{ even},\; 0 \le r \le L^2/4). \tag{19}$$
*(Note: $\frac{1}{24\pi^2} = 4 \cdot \frac{1}{96\pi^2} > 4/948 = 1/237$.)*

---

## 4. Theorem 3: Residual Error Lower Bound for Marginal-Matching Truncation

Let $S \in \{1, \dots, M-1\}$ be any cut index. Write $U_{\le S} = u_S \cdots u_1$ and $U_{>S} = u_M \cdots u_{S+1}$. Call an estimator $\widehat{f}_S(U) := \mathrm{Tr}(\sigma_S\, U_{>S}^\dagger O U_{>S})$ *marginal-matching at cut $S$* if $\sigma_S$ is any fixed density matrix independent of $U_{>S}$ satisfying $\mathrm{Tr}(\sigma_S Z_v) = \mu_S(v)$ for all $v \in V$. (This includes both the classical heat-equation product state $\sigma_S = \bigotimes_{v\in V}\frac{I + \mu_S(v) Z_v}{2}$ and $\overline{\rho}_S = \mathbb{E}_{U_{\le S}}[\rho_S]$, which equals the classical SSEP distribution for **diagonal** initial states under inversion-symmetric admissible ensembles such as Haar, Clifford, and $\mathcal{D}_6$ — whereas coherent initial states such as $(|01\rangle+|10\rangle)/\sqrt{2}$ retain mean off-diagonal $1/3$ — as well as the computational-basis SSEP diagonal state $\sum_x p_{\mathrm{SSEP}}(x)|x\rangle\langle x|$ unconditionally.)

**Theorem 3.** Under the hypotheses of Theorem 1:
1. For any cut $S \in \{1,\dots,M-1\}$ and any marginal-matching estimator $\widehat{f}_S$,
   $$\mathbb{E}_U\!\left[\bigl(f(U) - \widehat{f}_S(U)\bigr)^2\right] \ge \mathrm{Var}_U(M_S) = \frac{1}{3}\sum_{k=1}^S \bigl(w_k(a_k)-w_k(b_k)\bigr)^2 \mathbb{E}_{U_{<k}}\!\bigl[\|\mathbf{r}_k(\rho_{k-1})\|_2^2\bigr] \ge \frac{1}{12}\sum_{k=1}^S \bigl(w_k(a_k)-w_k(b_k)\bigr)^2 \bigl(\mu_{k-1}(a_k)-\mu_{k-1}(b_k)\bigr)^2. \tag{20}$$
2. Consider the 1D domain wall ($|\mathrm{DW}\rangle = |0^{L/2}1^{L/2}\rangle$, $O = Z_{L/2}$) with schedule $(P_0, P_1)^T P_0$ ($2T+1$ sublayers) in the infinite-chain regime $L \ge 4T+2$. For any integer $r$ with $1 \le r \le T/40$, let $S$ be the cut leaving the final $2r$ sublayers ($r$ full layers) after the cut. Setting $c_1 := \frac{e^{-4}}{450}$, the residual mean-square error (MSE) and **ensemble root-mean-square error (RMSE)** satisfy
   $$\mathrm{MSE} := \mathbb{E}_U\!\left[\bigl(f(U) - \widehat{f}_S(U)\bigr)^2\right] \ge \frac{c_1}{T\sqrt{r}} > \frac{1}{25000\,T\sqrt{r}}, \tag{21}$$
   $$\mathrm{RMSE} := \sqrt{\mathbb{E}_U\!\left[\bigl(f(U) - \widehat{f}_S(U)\bigr)^2\right]} \ge \frac{\sqrt{c_1}}{T^{1/2} r^{1/4}} = \frac{e^{-2}}{15\sqrt{2}\,T^{1/2} r^{1/4}} > \frac{1}{157\,T^{1/2} r^{1/4}}. \tag{21'}$$

*Proof.*
(1) By Theorem 1(1) and the independence of $\sigma_S$ from $U_{>S}$,
$$\mathbb{E}_{U_{>S}}[f(U) - \widehat{f}_S(U) \mid \mathcal{F}_S] = \sum_{v\in V} w_S(v)\,\mathrm{Tr}(\rho_S Z_v) - \sum_{v\in V} w_S(v)\,\mathrm{Tr}(\sigma_S Z_v) = M_S - \mu_S^\top w_S = M_S - \mathbb{E}_U[f(U)].$$
Conditional Jensen's inequality gives $\mathbb{E}_U[(f - \widehat{f}_S)^2] \ge \mathbb{E}_U[(M_S - \mathbb{E}_U[f])^2] = \mathrm{Var}_U(M_S)$. Orthogonality of martingale increments $D_1,\dots,D_S$ and the Jensen step of Theorem 1(4) yield (20).

(2) Keep in (20) only those sublayers of parity $j_0 \bmod 2$ that have $m \in \{r, \dots, T-1\}$ full pairs $(P_1, P_0)$ (ending in the final $P_0$ sublayer; $2m$ following sublayers) following them and $t := T - m$ full pairs preceding them. Since $L \ge 4T+2$, neither forward nor backward waves reach the boundary sites $\{0, L-1\}$. Index bonds of parity $j_0 \bmod 2$ by $j_0 + 2q$ ($q \in \mathbb{Z}$).
- *Forward gradient:* Exactly as in Lemma 1(2), $g_{2t}(j_0 + 2q) = 2\cdot 4^{-t}\binom{2t}{t+q}$.
- *Backward weight difference:* After the final $P_0$ sublayer acts backward on $\delta_{j_0+1}$, the weight is constant on each $P_0$-pair $(j_0+2q, j_0+2q+1)$ with value $a_0(q) = \frac{1}{2}\delta_{q,0}$. Each backward pair $(P_1, P_0)$ updates $a_{s}(q)$ to $a_{s+1}(q) = \frac{1}{4}a_s(q-1) + \frac{1}{2}a_s(q) + \frac{1}{4}a_s(q+1)$, so $a_{m-1}(q) = \frac{1}{2\cdot 4^{m-1}}\binom{2m-2}{m-1+q}$. Applying the remaining $P_1$ sublayer gives $w_k(j_0+2q) = \frac{1}{2}(a_{m-1}(q-1)+a_{m-1}(q))$, and hence by Pascal's identity (with convention $\binom{N}{\ell}=0$ for $\ell \notin [0,N]$),
  $$\Delta_m(q) := w_k(j_0+2q) - w_k(j_0+2q+1) = \frac{1}{4^m}\left[\binom{2m-2}{m+q-2} - \binom{2m-2}{m+q}\right] = \frac{1}{4^m}\left[\binom{2m-1}{m+q-1} - \binom{2m-1}{m+q}\right].$$
By odd symmetry $\Delta_m(-q) = -\Delta_m(q)$ and even symmetry $g_{2t}(j_0-2q) = g_{2t}(j_0+2q)$, (20) implies
$$\mathrm{Var}_U(M_S) \ge \frac{1}{6}\sum_{m=r}^{\lfloor T/10\rfloor}\sum_{q=1}^{Q_m} \Delta_m(q)^2\,g_{2t}(j_0+2q)^2, \qquad Q_m := \lceil 2\sqrt{m}\rceil.$$
For every $m \in \{r, \dots, \lfloor T/10\rfloor\}$ we have $t = T - m \ge 9m \ge 9$ and $Q_m = \lceil 2\sqrt{m}\rceil \le 2\sqrt{m} + 1 \le 3\sqrt{m} \le \sqrt{t}$, hence $Q_m \le \lfloor \sqrt{t}\rfloor$ since $Q_m$ is an integer.

*Lower bound on $g_{2t}(j_0+2q)$:* For $1 \le q \le Q' := \lfloor \sqrt{t}\rfloor$ and $t \ge 9$,
$$\frac{\binom{2t}{t+q}}{\binom{2t}{t}} \ge \frac{\binom{2t}{t+Q'}}{\binom{2t}{t}} = \prod_{j=0}^{Q'-1}\left(1 - \frac{2j+1}{t+j+1}\right) \ge \exp\!\left(-\frac{2}{t}\sum_{j=0}^{Q'-1}(2j+1)\right) = \exp\!\left(-\frac{2(Q')^2}{t}\right) \ge e^{-2},$$
using $1 - u \ge e^{-2u}$ on $[0, 2/3]$ (since $\frac{2j+1}{t+j+1} \le \frac{2}{\sqrt{t}} \le \frac{2}{3}$ for $t \ge 9$; at the endpoint $u=2/3$, $1/3 > e^{-4/3}$ and the derivative of $1-u-e^{-2u}$ changes sign from $+$ to $-$ at $u = \frac{\ln 2}{2} \in (0, 2/3)$). Combined with $4^{-t}\binom{2t}{t} \ge \frac{1}{2\sqrt{t}}$, this gives $g_{2t}(j_0+2q)^2 \ge \frac{e^{-4}}{t} \ge \frac{e^{-4}}{T}$.

*Lower bound on $\sum_{q=1}^{Q_m}\Delta_m(q)^2$:* By Cauchy–Schwarz and telescoping,
$$\sum_{q=1}^{Q_m} \Delta_m(q)^2 \ge \frac{1}{Q_m}\left(\frac{1}{4^m}\left[\binom{2m-1}{m} - \binom{2m-1}{m+Q_m}\right]\right)^2.$$
If $Q_m \ge m$, then $\binom{2m-1}{m+Q_m} = 0$. If $Q_m < m$, then using $\frac{m-j}{m+j} = 1 - \frac{2j}{m+j} \le 1 - \frac{j}{m} \le e^{-j/m}$ for $1 \le j \le m$,
$$\frac{\binom{2m-1}{m+Q_m}}{\binom{2m-1}{m}} = \prod_{j=1}^{Q_m}\frac{m-j}{m+j} \le \exp\!\left(-\frac{Q_m(Q_m+1)}{2m}\right) \le e^{-2} < \frac{1}{5}$$
(since $Q_m \ge 2\sqrt{m}$ and $1 - e^{-2} > 4/5$). Since $\binom{2m-1}{m} = \frac{1}{2}\binom{2m}{m}$, $Q_m \le 3\sqrt{m}$, and $4^{-m}\binom{2m}{m} \ge \frac{1}{2\sqrt{m}}$, we obtain
$$\sum_{q=1}^{Q_m}\Delta_m(q)^2 \ge \frac{1}{3\sqrt{m}}\left(\frac{2}{5}\cdot \frac{1}{2\sqrt{m}}\right)^2 = \frac{1}{75\,m^{3/2}}.$$

*Sum over $m$:* Since $1 \le r \le T/40$, we have $\lfloor T/10\rfloor + 1 > T/10 \ge 4r$, so
$$\sum_{m=r}^{\lfloor T/10\rfloor} m^{-3/2} \ge \int_r^{\lfloor T/10\rfloor + 1} x^{-3/2}\,dx = 2\left(\frac{1}{\sqrt{r}} - \frac{1}{\sqrt{\lfloor T/10\rfloor + 1}}\right) \ge \frac{1}{\sqrt{r}}.$$
Combining factors yields $\frac{1}{6}\cdot \frac{e^{-4}}{T}\cdot \frac{1}{75}\cdot \frac{1}{\sqrt{r}} = \frac{e^{-4}}{450\,T\sqrt{r}}$. Taking square roots gives (21'). Certified checks: $c_1 = \frac{e^{-4}}{450} \ge 0.000040701419 > \frac{1}{25000}$, $\sqrt{c_1} = \frac{e^{-2}}{15\sqrt{2}} \ge 0.006379766434 > \frac{1}{157}$, and $c_1^2 = \frac{e^{-8}}{202500} \ge 1.656605569 \times 10^{-9} > \frac{1}{625{,}000{,}000} = (1/25000)^2$. $\square$

*Computational implication (ensemble RMSE depth obstruction and scope caveat).* Suppose a classical causal-cone truncation algorithm replaces $\rho_S$ at cut $S$ (leaving the final $r$ full layers, $2r$ sublayers) with a fixed marginal-matching state $\sigma_S$ independent of $U_{>S}$ and achieves **ensemble RMSE** $\mathrm{RMSE} \le \epsilon$ (equivalently, $\mathrm{MSE} \le \epsilon^2$) for the 1D domain wall with even $L \ge 4T+2$ ($T \ge 1$). Within Theorem 3(2)'s regime $1 \le r \le T/40$, inequality (21)–(21') requires
$$\frac{c_1}{T\sqrt{r}} \le \epsilon^2 \iff \sqrt{r} \ge \frac{c_1}{T\epsilon^2} \iff r \ge \frac{c_1^2}{T^2 \epsilon^4} > \frac{1}{625{,}000{,}000\,T^2 \epsilon^4}. \tag{22}$$
Combining the two branches ($1 \le r \le T/40$ and $r > T/40$), every integer $r \ge 1$ achieving ensemble RMSE $\le \epsilon$ must satisfy
$$r \ge \min\!\left(\frac{T}{40},\; \frac{c_1^2}{T^2 \epsilon^4}\right). \tag{23}$$
For $r = 0$ (no quantum layers after cut $S = M$, predicting the mean $\mu_M^\top c = \mathbb{E}_U[f(U)]$), note that $T \le (L-2)/4 < L^2/4$ and $L \ge 6$, so Theorem 2(a) gives $\mathrm{MSE}(r=0) = \mathrm{Var}_U[f(U)] \ge \frac{1}{96\pi^2(T+1)} \ge \frac{1}{192\pi^2 T} > \frac{c_1}{T}$ (certified check: $\frac{1}{192\pi^2} \ge 0.000527714498 > c_1$). Hence $r = 0$ is excluded whenever $\epsilon < \sqrt{c_1}\,T^{-1/2}$, and (23) then holds for all integers $r \ge 0$. Specializing to representative ensemble RMSE targets:

- **Inverse-polynomial RMSE $\epsilon \le c\,T^{-3/4}$ (including $\epsilon = O(T^{-1})$):** $T^2\epsilon^4 \le c^4 T^{-1}$, so (22) gives $r \ge (c_1^2/c^4)\,T$ within $1 \le r \le T/40$, and (23) yields $r \ge \min\!\bigl(\frac{T}{40},\, \frac{c_1^2}{c^4} T\bigr) = \Omega(T)$ for all $r \ge 0$ once $T > (c/\sqrt{c_1})^4$. No sub-linear depth ($r = o(T)$) marginal-matching truncation reaches ensemble RMSE $O(T^{-3/4})$ (or $O(T^{-1})$). (More generally, for $\epsilon = c\,T^{-\gamma}$ with $1/2 < \gamma < 3/4$, (23) forces $r \ge \min\!\bigl(\frac{T}{40},\, \frac{c_1^2}{c^4} T^{4\gamma - 2}\bigr) = \Omega(T^{4\gamma - 2})$.)
- **Coarser RMSE target $\epsilon = \delta T^{-1/2}$ ($\delta > 0$):** Substituting $\epsilon^2 = \delta^2/T$ into (22) gives the necessary condition
  $$r \ge \frac{c_1^2}{\delta^4} > \frac{1}{625{,}000{,}000\,\delta^4} = \Omega(\delta^{-4})$$
  within the bound's regime $1 \le r \le T/40$ (and $r \ge \min\!\bigl(\frac{T}{40},\, c_1^2 \delta^{-4}\bigr)$ for all $r \ge 1$; when $0 < \delta < \sqrt{c_1}$, $r = 0$ is also excluded and $c_1^2\delta^{-4} > 1$, so $r \ge c_1^2\delta^{-4}$ for all $T \ge 40 c_1^2\delta^{-4}$ and $r > T/40$ otherwise). *(Correction from revision 0: an earlier draft wrote $r = \Theta(\delta^{-2})$ here, conflating MSE with RMSE and writing $\Theta$ rather than the lower bound $\Omega$.)* For fixed $\delta > 0$, this lower bound is $T$-independent and therefore does not rule out $O_\delta(1)$-depth truncation as $T \to \infty$, nor does Theorem 3 supply a matching upper bound on $r$.
- **Constant RMSE target $\epsilon = \delta > 0$:** Once $T > c_1/\delta^2$, we have $\frac{c_1^2}{T^2\delta^4} < 1$, so Theorem 3 yields no nontrivial lower bound on $r$.

*Remark (Ensemble RMSE vs. fixed failure probability on typical instances).* Theorem 3 bounds the **ensemble RMSE** (and MSE), and does **not** by itself establish a circuit-specific, $T$-independent failure probability $\Pr_U(|f(U) - \widehat{f}_S(U)| > \epsilon) \ge p_0$ on typical instances. Since $f(U), \widehat{f}_S(U) \in [-1, 1]$ implies $X := (f(U) - \widehat{f}_S(U))^2 \in [0, 4]$, reverse Markov ($X \le \epsilon^2 + (4 - \epsilon^2)\mathbf{1}_{X > \epsilon^2}$) gives only
$$\Pr_U\!\bigl(|f(U) - \widehat{f}_S(U)| > \epsilon\bigr) \ge \frac{\mathrm{MSE} - \epsilon^2}{4 - \epsilon^2} \qquad (0 \le \epsilon < 2).$$
When $1 \le r \le T/40$ and $\epsilon^2 \le \frac{c_1}{2T\sqrt{r}}$, this yields $\Pr_U(|f(U) - \widehat{f}_S(U)| > \epsilon) \ge \frac{c_1}{8T\sqrt{r}} > \frac{1}{200000\,T\sqrt{r}}$, which vanishes as $T \to \infty$. Obtaining a fixed ($T$-independent) failure probability would require an additional concentration or anti-concentration estimate (such as a fourth-moment bound for Paley–Zygmund), which is not proved here.

---

## 5. Independent Verification Summary

The script `verify.py` (deterministic, relative paths only, exact `fractions.Fraction`, exact $\mathbb{Q}(i,\sqrt{2})$ arithmetic, and `flint.arb` ball arithmetic with explicit `ROUND_FLOOR`/`ROUND_CEILING` formatting) checks all theorems and produces `check_output.txt`. Key verified outputs:

- **6-gate ensemble $\mathcal{D}_6$:** Unitarity, charge conservation, exact Pauli conjugation table, and exact moments (1) verified in $\mathbb{Q}[i]$.
- **Brute-force enumeration over all $6^M$ circuits (Theorems 1 & 3):** Exact equality for mean, covariance polarization, variance, $L^2$ telescoping, and inequalities $0 \le \text{Jensen LB} \le \mathrm{Var} \le \text{UB}$ and $\mathrm{MSE}_{\mathrm{prod}}, \mathrm{MSE}_{\mathrm{SSEP}} \ge \mathrm{Var}(M_S) \ge \text{Jensen}(M_S)$ on:
  - $n=2, M=1, |01\rangle, O_1=Z_0, O_2=Z_1$: $\mathrm{Var} = \mathrm{UB} = 1/3$ (sharp), $\mathrm{Cov} = -1/3$;
  - $n=4, M=3$, DW $|0011\rangle$, cut $S=1$: $\mathrm{Var} = 7/36$, $\mathrm{MSE}_{\mathrm{prod}} = \mathrm{MSE}_{\mathrm{SSEP}} = 1/9 \ge \mathrm{Var}(M_1) = 1/12$;
  - $n=4, M=4$, DW $|0011\rangle$, cut $S=2$: $\mathrm{Var} = 13/54$, $\mathrm{MSE}_{\mathrm{prod}} = \mathrm{MSE}_{\mathrm{SSEP}} = 7/54 \ge \mathrm{Var}(M_2) = 1/36 \ge 1/48$;
  - $n=4, M=4$, $|0101\rangle$, $O_1=I_z$, cut $S=2$: $\mathrm{Var} = 11/108$, $\mathrm{MSE}_{\mathrm{prod}} = \mathrm{MSE}_{\mathrm{SSEP}} = 11/108 \ge \mathrm{Var}(M_2) = 5/96$.
- **Exact $36\times 36$ Haar-$U(1)$ 2-copy matrix:** $\mathcal{M}=\mathcal{M}^\top=\mathcal{M}^2$, $\mathrm{rank}=16$, exact match with $\mathcal{D}_6$ on $L=4, M=4$ (`13/54`), and exact $L=6$ DW variances (`1/3`, `13/54`, `13051/69984` for $r=0,1,2$; all $\ge$ Theorem 2(a) lower bounds `1/3`, `1/12`, `3/64` and Haar floor `1/21`). Theorem 2(d) $I_{\mathrm{DW}}$ verified on $L=6$ (`1/27`, `35/972`, `43031/1259712` $\ge$ `1/27`, `1/108`, `1/192`).
- **Theorem 2(a) certified sample bounds (104 $(L,r)$ pairs checked with 0 mismatch to 60 digits):**
  - $L=12, r=6$: $\mathrm{Var} \ge 0.016889651616$ vs Haar floor $\le 0.001081081082$ ($\log_{10}\text{ratio} \ge 1.1937$);
  - $L=20, r=100$: $\mathrm{Var} \ge 0.000093952764$ vs Haar floor $\le 0.000005412515$ ($\log_{10}\text{ratio} \ge 1.2395$);
  - $L=40, r=400$: $\mathrm{Var} \ge 0.000023851429$ vs Haar floor $\le 7.254445\times 10^{-12}$ ($\log_{10}\text{ratio} \ge 6.5169$);
  - $L=64, r=1024$: $\mathrm{Var} \ge 0.000009345879$ vs Haar floor $\le 5.456657\times 10^{-19}$ ($\log_{10}\text{ratio} \ge 13.2336$).
- **Theorem 2(b):** Exact 1D reduction verified in `Fraction` arithmetic for 2D ($4\times 4$, $n=16$) and 3D ($4\times 4\times 4$, $n=64$) across 5 rounds.
- **Theorem 2(c):** Odd-Catalan identity verified exactly for $r=1,\dots,6$; DCT-II identities (14)–(15) verified for $L\in\{4,6,8,10,12,16\}$; exact mean (13) and last-layer 4-spin formula verified by brute-force enumeration over all $\binom{L}{L/2}$ states for $L=4,6,8,10$.
- **Theorem 3:** Backward difference $\Delta_m(q)$ and forward gradient $g_{2t}(j_0+2q)$ verified exactly for $m,t \le 8$; elementary sub-inequalities checked for $m,t \le 200$; full Jensen sum exceeds $\frac{e^{-4}}{450\,T\sqrt{r}}$ on all tested $(T,r)$ pairs with $1 \le r \le T/40$ (by factors $> 431\times$).

---

## 6. Relation to Prior Literature and Explicit Open Problems

- **Babbush et al. (2025),** *The Grand Challenge of Quantum Applications*, `https://arxiv.org/abs/2511.09124`, and **Kammerlander et al. (2026),** *The Compendium of Super-Quadratic Computational Quantum Advantages*, `https://arxiv.org/abs/2610.32595` (Sec. 5 and Sec. 6.4): pose the problem of finding verifiable non-OTOC quantum simulation ensembles with average-case super-quadratic speedup, noting that OTOCs (Sec. 5.1) remain the only Stage II quantum simulation ensemble while local observables in chaotic dynamics typically concentrate.
- **Quek (2025),** *Quantum advantage from random geometrically-two-local Hamiltonian dynamics*, `https://arxiv.org/abs/2510.06321`: establishes average-case hardness for unverifiable output sampling of random geometrically 2-local Hamiltonians, not inverse-polynomial observable estimation.
- **Angrisani, Schmidhuber, Rudolph, Cerezo, Holmes, Huang (2025),** *Classically estimating observables of noiseless quantum circuits*, `https://arxiv.org/abs/2409.01706` (*Phys. Rev. Lett.* **135**, 170602): proves classical simulability of observables via truncated Pauli propagation for locally scrambling (non-conserving) random circuits. $U(1)$ charge conservation breaks single-qubit local scrambling and yields the exact non-concentration proved here.
- **Mele, Mele, McClean, O'Brien (2026),** *Towards verifiable quantum advantage with random circuits: Observables that survive concentration*, `https://arxiv.org/abs/2609.37890`: proves inverse-polynomial fluctuations of fixed-order OTOCs in non-conserving local random circuits at an existential depth $d_\star$, explicitly noting that its Pauli-multiplication proof does not apply unchanged to $U(1)$-symmetric circuits. Theorems 1–2 establish exact forward-time fluctuation survival for $U(1)$-conserving local random circuits at every explicit depth with certified finite-size constants.
- **von Keyserlingk, Pollmann, Rakovszky (2022),** *Operator backflow and the classical simulation of quantum transport*, `https://arxiv.org/abs/2111.09904`: analyzes operator backflow in charge-conserving transport and its impact on classical operator-truncation methods.
- **Additional closely related prior work (noted in review `#4481`):** Suchsland et al. (`arXiv:2611.23207`, Appendix D.4: forward domain-wall interface $Z$ expectation and circuit variance in conserving Haar brickwork), Rakovszky, von Keyserlingk, and Pollmann (`arXiv:1907.00869`), and Khemani, Vishwanath, and Huse (`arXiv:1710.09835`, Appendix C: pair averaging and fluctuation analysis for conserved amplitudes).

**Remaining open for PC-005034:** (i) proving a super-quadratic classical runtime lower bound (or conversely an efficient classical algorithm) for forward-time charge observables in $U(1)$-conserving local random circuits at $\epsilon = 1/\mathrm{poly}(n)$; (ii) extending exact non-concentration and complexity analysis from independent-gate random circuits to time-independent disordered Hamiltonians such as random-field XXZ chains; (iii) finding *any* succinct forward-time observable ensemble with a rigorous super-quadratic average-case quantum speedup.
