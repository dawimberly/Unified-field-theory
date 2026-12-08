# How we run physics tests (methods, PHY-120, adopted 2026-12-07)

This page records the standard way research in this notebook is done. It's short on purpose.

## A. Standard procedure

Modeled on how Anthropic's quasi-polynomial quantum lattice-algorithm ("galactic") result was reported: first show that it's possible, then get an independent review, then improve it.

1. **Pick one sharp question.** One question per test, phrased so it can come out yes or no.
2. **Show possibility first.** Write a pass/fail rule **before** any computation. Then get a clean yes or no. An inefficient or coarse method is fine. Don't add machinery or polish before the yes/no is in.
3. **Independent review and honest reporting.** Have an outside reviewer (for example Claude) check it. Report negatives as plainly as positives, and correct labels when a reviewer shows we overstated.
4. **Only then refine** what passed.

## B. Ground rules

- **Long tests end cleanly:** in a clear result, or in a genuinely new avenue. Never in "inconclusive, needs more."
- **Simplicity is a guide:** physics is usually simple and elegant. When complications pile up, treat that as a sign the approach is wrong.
- **Constants emerge:** constants should come out of the model, not be set by hand.
- **Real anchors:** prefer real measured or computed anchors over assumed ones.
- **Fetched sources only:** every input value comes from a source fetched in the same session and is cited with its URL. Never use recalled values. Drop any value that can't be verified.
- **Labels:** DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED.
- **Early results:** mark them PRELIMINARY.
- **Lean runs:** one question per run. Do a coarse pass first, and use fine grids only if the result looks promising.
- **No tuning:** never tune the model to hit a target.

## C. Lessons so far (honest)

The magnet hopfion runs (PHY-111 to PHY-118) drifted. We kept adding machinery (non-Newtonian vacuum media, full 3D rings, demagnetization, thicker slabs) before any step gave a decisive yes/no. What came out was a reasonable micromagnetics result, but it had moved away from the core question. The later independent review (PHY-118) downgraded several labels and confirmed the low novelty. PHY-119 (knots vs glueballs, [phase 1](knot-glueball-phase1-2026-12-07.md)) is the first test run under this procedure. Its identification rule and pass/fail criterion were fixed in phase 1, before any phase-2 computation. The phase-1 literature check already flagged an expected FAIL (extra predicted 2++ states the SU(2) lattice lacks). That's an honest result in itself, not a reason to adjust the rule.
