# Research Log — PC-005034

## 1. Problem Inspection and Duplicate/Literature Check
- Read PC-005034 problem specification (non-OTOC verifiable quantum simulation ensembles with forward-time or spectral observables, inverse-polynomial additive accuracy, average-case super-quadratic speedup).
- Checked live issue tracker (`OpenRSI-Foundation/physics-commons`, state all) for `5034` (0 matches), `sampleable` (0 matches), and `quantum simulation super-quadratic` (4 unrelated issues: #3035, #3693, #3840, #2928). Checked local accepted archive and live `commons_contributions.json` for `5034` (0 matches).
- Inspected the six primary arXiv references directly via their arXiv pages:
  - `2511.09124` (Babbush et al., 2025) and `2610.32595` (Kammerlander et al., 2026, Secs. 5, 6.4, 6.5): confirmed OTOCs (Sec. 5.1) are the only Stage II quantum simulation ensemble listed.
  - `2510.06321` (Quek, 2025): average-case output sampling hardness for random geometrically 2-local Hamiltonians, not inverse-polynomial observables.
  - `2409.01706` (Angrisani et al., 2025, PRL 135:170602): classical estimation of observables for locally scrambling (non-conserving) random circuits.
  - `2609.37890` (Mele et al., 2026): inverse-polynomial fluctuations of fixed-order OTOCs in non-conserving local random circuits at an existential depth $d_\star$; explicitly notes that its Pauli-right-multiplication argument does not apply unchanged to $U(1)$-symmetric circuits.
  - `2111.09904` (von Keyserlingk, Pollmann, Rakovszky, 2022): operator backflow in charge-conserving transport.
- Inspected existing finite-size data in the problem workspace (static 1D random-field XXX chain, $h_i \in [-1,1]$, half-filling, $t=L/2$, $L=10,\dots,20$): confirmed no asymptotic proof or classical lower bound is present, and `mean(I_z(L/2))` shrinks roughly like $0.2/\sqrt{L}$.

## 2. Candidate Directions Tested and Ruled Out
1. **Worst-to-average-case polynomial extrapolation around a BQP Hamiltonian:** Extrapolating a degree-$d$ trigonometric polynomial from $[\delta, 1]$ to $0$ via Remez/Chebyshev has blowup $\exp(O(d\sqrt{\delta}))$; keeping blowup $\mathrm{poly}(n)$ forces $\delta = O((\log n)^2/d^2)$, reducing to a trivial $o(1)$ perturbation of a worst-case instance. Ruled out.
2. **BosonSampling $k$-mode vacuum marginal $\Pr(N_S = 0) = \mathrm{perm}(I_n - B^\dagger B)$ ($m=2n$, $k = c\log n$):** Tested numerically on $n=8,\dots,14$, $k=2,3,4$. Observed `corr` of `0.98–0.996` against the classical Gaussian/thermal value $1/\det(I_k + B B^\dagger)$, with residual $O(k/n)$ captured by perturbative cumulant expansion via MacMahon's Master Theorem. Appears classically easy (no super-quadratic speedup). Ruled out.
3. **Static 1D random-field XXX lower bound:** No known complexity lower bound or rigorous diffusion theorem exists for the static model at $h_i \in [-1,1]$. Kept explicitly outside our claims.

## 3. Core Discovery and Proofs
- **Time-dependent $U(1)$-conserving local random circuits:** Formulated the exact Doob martingale increment for any linear charge observable $O = \sum_v c_v Z_v$ under any admissible $U(1)$ neutral-block spherical 2-design (including Haar $\mathrm{U}(1)\oplus\mathrm{U}(2)\oplus\mathrm{U}(1)$ and an explicit finite 6-gate XXZ/DM ensemble $\mathcal{D}_6$).
- Proved **Theorem 1** (exact mean, exact variance/covariance polarization, exact $L^2$-telescoping $\sum (dw_k)^2 = 2(\|c\|_2^2 - \|w_0\|_2^2)$, sharp universal upper bound $\frac{2}{3}(\|c\|_2^2 - \|w_0\|_2^2)$, deterministic Jensen lower bound).
- Derived **Theorem 2**:
  - (a) Exact finite-$L$ 1D domain-wall gradient formula $g_{2r}(j_0) = \frac{4}{L}\sum_{k\text{ odd}}\cos^{2r}(k\pi/L)$ via normalized path-graph sine eigenbasis; uniform lower bound $\frac{1}{948(r+1)}$ for $L\ge 4, 0\le r\le L^2/4$; all-$r$ bound exceeding the $S^z=0$ Haar floor up to $r=\Omega(L^3)$.
  - (b) Exact 1D reduction on open $L^d$ grids for all $d \ge 1$.
  - (c) Exact DCT-II formula for $\|K_r[2m]-K_r[2m+1]\|_2^2$ and exact interior odd-Catalan identity $C_{2r-1}/4^{2r-1}$; exact 4-spin half-filling expectation giving $\mathbb{E}_z\,\mathrm{Var}_U[I_z] > \frac{1}{136 L (T-1)^{3/2}}$ and $\mathbb{E}_z\,\mathrm{Var}_U[Z_{2m_0}] > \frac{1}{68 (T-1)^{3/2}}$.
  - (d) Exact domain-wall global imbalance lower bound $\frac{1}{237 L^2 (r+1)}$.
- Derived **Theorem 3**: Conditional Jensen lower bound $\mathbb{E}_U[(f - \widehat{f}_S)^2] \ge \mathrm{Var}_U(M_S)$ for any marginal-matching truncation at cut $S$, and explicit 1D domain-wall binomial telescoping proof giving $\frac{e^{-4}}{450 T \sqrt{r}} > \frac{1}{25000 T \sqrt{r}}$ for $L \ge 4T+2$, $1 \le r \le T/40$.

## 4. Bugs Caught and Corrected During Verification
1. **Density-matrix right multiplication in exploratory script:** Caught `u^T` used in place of `u^\dagger` in exploratory causal-cone test (`apply_gate_rho`), fixed and cross-checked with `assert np.allclose(r1, np.outer(p1, p1.conj()))`.
2. **Normalization factor in Bloch vector:** Clarified $\Sigma_\alpha$ ($\|\mathbf{r}\|_2^2 \le 1$, prefactor $1/3$) vs unnormalized $Z_a - Z_b$ (prefactor $1/12$), and fixed sign of $\Sigma_y = (YX - XY)/2$ to match standard $\sigma_y$.
3. **Edge cases caught explicitly:**
   - $L = 2, r \ge 1$ in Lemma 1: $g_{2r}(0) = 0$ because $\cos(\pi/2)=0$; restricted uniform bound to even $L \ge 4$.
   - $L = 4, T = 2$ in Theorem 2(c): zero interior bonds and last-layer $I_z$ expectation vanishes identically; restricted uniform bound to $L \ge 8, 2 \le T \le L/8 + 1$.
   - Parity of $j_0 = L/2 - 1$ when $L \equiv 0$ vs $2 \pmod 4$: unified schedule $(P_0, P_1)^r P_0$ so $P_0$ always contains the central bond.
   - Inequality direction in Lemma 1 Case 2: verified $r > L^2/(2\pi^2) \implies L < \pi\sqrt{2r} \implies 1/(2L) > 1/(2\sqrt{2}\pi\sqrt{r})$.
   - Inequality range for $1 - u \ge e^{-2u}$: verified on $[0, 2/3]$, covering all $t \ge 9$.
4. **Bugs in initial `verify.py` draft fixed and verified:**
   - Divided `sum_r2[k]` and `sum_rz[k]` by $6^k$ (prefix count) rather than $6^M$.
   - Accumulated per-circuit moments in exact $\mathbb{Q}(\sqrt{2})$ instead of asserting vanishing $\sqrt{2}$-part on individual circuits.
   - Filtered trace-zero off-diagonal states (digits $4,5$) on non-measured sites in the $36\times 36$ Haar 2-copy readout, recovering exact trace norm $1$ and exact agreement `13/54` with the 6-gate brute-force result on $L=4, M=4$.
   - Replaced `flint.arb` API mismatches (`arb(a,b)` -> `arb(a)/b`, `.log10()` -> `.log()/arb(10).log()`, integer conversion via verified `arb_floor_int`/`arb_ceil_int`).

## 5. Final Checks
- Executed `python3 -B verify.py > check_output.txt 2>&1` (exit code `0`, `status: "PASS"`, `all_exact_assertions_passed: true`).
- Next: audit all files inside the work directory for forbidden paths, identifiers, or walltime values.

## 6. Revision 1 (Addressing Issue #4110 Review Feedback)
- **Reviewer feedback (`comment-7917790197`):** State the depth obstruction for marginal-matching truncation in the issue and `proof.md` (Sections 0 and 4) explicitly for an ensemble root-mean-square error (RMSE) target, including the necessary `r = Omega(delta^(-4))` within the bound's regime if the coarser RMSE target `delta T^(-1/2)` is retained (rather than claiming a fixed typical-instance failure-probability bound).
- **Exact error caught and fixed:** Revision 0's Section 4 parenthetical wrote `r = Theta(delta^(-2))` at `epsilon = delta T^(-1/2)`, conflating MSE with RMSE and writing `Theta` rather than the lower bound `Omega`. From `MSE >= c1/(T*sqrt(r))` (`c1 = exp(-4)/450 > 1/25000`), taking square roots gives `RMSE >= sqrt(c1)/(T^(1/2)*r^(1/4)) > 1/(157*T^(1/2)*r^(1/4))` (`sqrt(c1) = exp(-2)/(15*sqrt(2)) >= 0.006379766434`). Setting `RMSE <= epsilon` (`MSE <= epsilon^2`) forces `r >= c1^2/(T^2*epsilon^4)` (`c1^2 = exp(-8)/202500 > 1/625000000`) within `1 <= r <= T/40`, and hence `r >= min(T/40, c1^2/(T^2*epsilon^4))` for all integers `r >= 1` (and for `r = 0` as well whenever `epsilon < sqrt(c1)*T^(-1/2)`, since Theorem 2(a) gives `MSE(r=0) >= 1/(96*pi^2*(T+1)) >= 1/(192*pi^2*T) > c1/T`).
  - `epsilon <= c*T^(-3/4)` (including `O(T^(-1))`) forces `r >= min(T/40, (c1^2/c^4)*T) = Omega(T)` once `T > (c/sqrt(c1))^4`.
  - Coarser RMSE `epsilon = delta*T^(-1/2)` forces `r >= c1^2*delta^(-4) = Omega(delta^(-4))` within `1 <= r <= T/40` (and `r >= min(T/40, c1^2*delta^(-4))` for all `r >= 1`, excluding `r = 0` when `0 < delta < sqrt(c1)`; `T`-independent for fixed `delta > 0`, and no matching upper bound).
  - Constant RMSE `epsilon = delta` yields `c1^2/(T^2*delta^4) < 1` once `T > c1/delta^2` (no nontrivial obstruction).
  - Reverse Markov (`|f - f_hat| <= 2`) gives only `Pr(|f - f_hat| > epsilon) >= (MSE - epsilon^2)/(4 - epsilon^2)` (`>= c1/(8*T*sqrt(r)) > 1/(200000*T*sqrt(r))` when `epsilon^2 <= c1/(2*T*sqrt(r))`), vanishing with `T`; Theorem 3 does not establish a circuit-specific fixed (`T`-independent) failure probability on typical instances.
- **Files updated:** `proof.md` (Sections 0 and 4; also added the minor parenthetical precision from revision-0 notes clarifying inversion symmetry for `rho_bar_S = SSEP`), `README.md`, `candidate.json`, `verify.py` (added certified checks for `sqrt(c1)`, `c1^2`, `1/(192*pi^2) > c1`, `c1/8 > 1/200000`, `r=0` exclusion, and sample RMSE-to-depth exponent inversions), `check_output.txt`, and `log.md`. Preserved `trace/events.jsonl` untouched and exported redacted UTC `trace/revision_1_events.jsonl`.
- **Re-verification:** `sh verify.sh` re-run cleanly (exit `0`, `"status": "PASS"`, byte-identical to `check_output.txt`).

## 7. Post-Decision Archival Erratum (Addressing Remaining Minor Notes in `#4110` / `#4481`)
1. **Diagonal vs. coherent initial states (`proof.md` §§0, 4):** Clarified that inversion symmetry propagates *diagonal* initial states (including $|\mathrm{DW}\rangle$) diagonally to the classical SSEP distribution $\overline{\rho}_S$, whereas coherent initial states such as $(|01\rangle+|10\rangle)/\sqrt{2}$ retain mean neutral off-diagonal coherence $1/3$. Both $\overline{\rho}_S$ and the computational-basis SSEP diagonal state $\sum_x p_{\mathrm{SSEP}}(x)|x\rangle\langle x|$ match $\mu_S$ and satisfy Theorem 3(1) unconditionally.
2. **Two historical audit-note errata (original `trace/events.jsonl` preserved untouched):**
   - In historical trace event `A-5b246b-32-02`, `mus_before_P0.append(mu)` aliased a single mutable list across in-place updates; copying (`mu.copy()`) gives at $L=162, T=40, r=1$ the exact $P_0$-parity subtotal `0.000639466432...`, $P_1$-parity subtotal `0.000419385246...`, and full deterministic sum `0.001058851678...` (note `verify.py` itself already computes the correct $P_0$ subtotal).
   - For the $n=4, M=4$ domain-wall cut after $(1,2),(0,1)$ with $\mu_2 = (1/2, 1/2, 0, -1)$, the earlier 3:1 mixture of `0011` and `1100` in the issue Notes matched $\mu_3 = (1/2, 1/2, -1/2, -1/2)$ rather than $\mu_2$. A valid correlated diagonal alternative matching $\mu_2$ exactly is $\frac{1}{2}|0001\rangle\langle 0001| + \frac{1}{4}|0011\rangle\langle 0011| + \frac{1}{4}|1111\rangle\langle 1111|$, whose exact MSE over all $6^4$ circuits is $7/54 \ge \mathrm{Var}(M_2) = 1/36$.
3. **Minor proof/checker/literature cleanups (`proof.md` §§4, 6; `verify.py`):** Fixed double-counting phrasing of the final $P_0$ sublayer in Theorem 3(2); inserted $Q_m = \lceil 2\sqrt{m}\rceil \le 2\sqrt{m}+1 \le 3\sqrt{m} \le \sqrt{t} \implies Q_m \le \lfloor\sqrt{t}\rfloor$; fixed `verify.py` docstrings (`M=3, 4, 4`; `L=4,6,8,10`) and ball-comparison guard on `max_abs_err`; and added pointers to closely related prior work (`arXiv:2611.23207`, `arXiv:1907.00869`, `arXiv:1710.09835`). All displayed theorems and verified constants remain unchanged.
