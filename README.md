# Strict nonsharpness of the optimal-transport lower bound for mirror camouflaging

The exact transport lower bound in [Plakhov and Roshchina, *The Problem of Optimal Camouflaging*](https://doi.org/10.1137/24M1636976), Theorem 5 in the [author preprint](https://arxiv.org/abs/2401.08928v2), lies strictly below the geometric visibility infimum for every dimension d ≥ 2 and volume fraction 0 < a < 1. The gap is uniform on compact subintervals of (0,1). The theorem does not compute the exact geometric infimum or the numerical size of the gap.

- [English proof](camouflaging_nonsharpness.pdf) and [LaTeX source](camouflaging_nonsharpness.tex)
- [Chinese proof](camouflaging_nonsharpness_zh.md)

## Verification

Run the auxiliary scalar and symbolic checks with Python 3.12:

```sh
python -m pip install -r requirements.txt
python verification.py
```

The script should exit with status 0 and report `"status": "passed"` in `verification_results.json`. The proof is analytic; these checks are not proof inputs and do not certify the geometric theorem.

Build the manuscript with XeLaTeX:

```sh
xelatex -interaction=nonstopmode -halt-on-error camouflaging_nonsharpness.tex
xelatex -interaction=nonstopmode -halt-on-error camouflaging_nonsharpness.tex
```

AI-assisted research manuscript. Not peer reviewed or formally verified.
