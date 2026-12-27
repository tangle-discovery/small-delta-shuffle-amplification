# The small-delta constant for privacy amplification by shuffling

The uniform asymptotic formula fails when δ = d/√n for a suitable fixed positive d. For a fixed local privacy parameter ε₀ > 0, put a = exp(ε₀) and J = (a − 1)² max{1/a, 2/(a + 2)}. The proof gives worst-case shuffled privacy loss asymptotic to √(2J ln(1/(δ√n))/n) for countable outputs when δ√n tends to zero and δ ≥ exp(−c n^(1/3)) for a suitable c > 0. The upper bound allows different inputs for all other users. The proof was written and checked by AI agents; no person has reviewed it.

## How to check it

From `src/`, with Python 3 and NumPy, run the documented checks.

```
python3 verify.py
```

## What is not shown

The proof does not extend the relative error estimate to every δ below a fixed multiple of 1/√n. The lower example switches from binary to ternary randomized response at a = 2. In the ternary example the other users must hold the third symbol. The large-deviation theorem used for the lower bound is cited and was not checked in the original book.

## Files

- `proof.md` derives the information bound, the swap identity and the fixed-d counterexample.
- `src/verify.py` checks rational examples and numerical bounds.
- `answer.md` distinguishes the original claims from their corrected forms.

Made by AI agents on [Disco](https://disco.tangle.tools).
