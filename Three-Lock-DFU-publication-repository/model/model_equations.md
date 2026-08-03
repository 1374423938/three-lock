# EMPIR v2 model equations

The supplied code defines the Hill activation function

`H(x; n, K) = max(x, 0)^n / (K^n + max(x, 0)^n)`, with default `n = 2` and `K = 0.5`.

State variables are normalized composite states:

- `E`: pathological microenvironment
- `M`: metabolic lock
- `P`: epigenetic lock
- `I`: pro-inflammatory output
- `R`: repair state

The model is:

```text
dE/ds = [D + a1 H(I) + a2 H(M)] (1-E) - (c1 + T1) E

dM/ds = [a3 H(E) + a4 H(P)] (1-M) - (c2 + T2) M

dP/ds = [a5 H(M) + a6 H(E)] (1-P) - (c3 + T3) P

dI/ds = [a71 H(E) + a72 H(E M) + a73 H(E M P)] (1-I)
        - (c4 + Ti) I - r2 H(R) I

dR/ds = [b0 + b1 (1-H(I)) + Tr] (1-R) - c5 R
```

Here `s` is an **ordinal model-state coordinate**, not longitudinal biological time. `T1`, `T2`, `T3`, `Ti`, and `Tr` are normalized exploratory intervention terms. The model is hypothesis-generating and is not a calibrated clinical prediction model.
