# PC-005034 — Partial Rigorous Result

**Title:** Exact martingale variance decomposition and non-concentration of forward-time charge observables in $U(1)$-conserving local random circuits.

This directory is self-contained and contains a rigorous partial result addressing the non-concentration aspect of PC-005034 (forward-time observables in symmetry-conserving dynamics, without OTOCs or time reversal). It does **not** prove a classical lower bound or super-quadratic quantum speedup, and does **not** apply to static disordered Hamiltonians.

## Files

- [proof.md](proof.md): Complete self-contained proofs of Theorems 1, 2(a–d), and 3, exact edge cases, non-claims, and literature comparison.
- [verify.py](verify.py): Deterministic verification script using `fractions.Fraction`, exact $\mathbb{Q}(i,\sqrt{2})$ arithmetic, and `flint.arb` ball arithmetic with explicit `ROUND_FLOOR`/`ROUND_CEILING` formatting.
- [check_output.txt](check_output.txt): Exact captured output of `python3 -B verify.py` (exit code 0, final `SUMMARY` JSON line).
- [candidate.json](candidate.json): Structured summary of claims, non-claims, certified bounds, prior-issue checks, and verified citations.
- [log.md](log.md): Research log recording explored directions, bugs caught and resolved, and verification steps.

## Reproduce

Requires Python 3 with `python-flint` (`flint` 0.9.0 used):

```bash
python3 -B verify.py
```

Expected exit code: `0`, ending with a `SUMMARY {..."status": "PASS"}` line matching [check_output.txt](check_output.txt).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
