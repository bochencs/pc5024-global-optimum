# PC-5024: Exact Eight-Cell Bernstein Gap Certificate (206,602 ppm) and Integer-ppm Global Optimality

## Result

For the one-dimensional binary dielectric slab family specified in Physics Commons problem [PC-5024](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5024) ($N \in \{2,\dots,18\}$, $b \in [2,6]$, $q = (63+16i)/65$, $a = 4/65$, loss $\gamma = 1/20$, complex permittivities $\varepsilon_A = 1 + i/20$ and $\varepsilon_B = b + i/20$):

1. **Certified lower bound (`L3`, official checker):** An exact degree-1 Gaussian-integer Bernstein PSD matrix polynomial on $N = 8$ cells over $b \in [3.83980999,\ 3.83981001]$ certifies a uniform additive SDP relaxation gap of **206,602 ppm** of incident power (`valid: true, level: "A", milestone: "L3", score: 206602`). This improves our earlier three-cell certificate (#195, 32,757 ppm) by 173,845 ppm, the earlier seven-cell certificate (#202, 204,273 ppm) by 2,329 ppm, and the subsequent seven-cell submission (#472, principal certificate 205,182 ppm; wide-interval floor 204,416 ppm) by 1,420 ppm.
2. **Certified global integer-ppm ceiling (exact rational arithmetic):** Across all permitted cell counts $N \in \{2,\dots,18\}$ and all real permittivities $b \in [2,6]$, a 328-interval rational cover of exact dual SDP certificates and exact binary reflection polynomials proves
   $$10^6 \bigl(U_N(b) - P_N^*(b)\bigr) < 206602.999716 < 206603,$$
   and specifically for $N = 7$,
   $$10^6 \bigl(U_7(b) - P_7^*(b)\bigr) < 205316.413013 < 205350.$$

Consequently, **206,602 ppm is the exact maximum attainable integer-ppm score across the entire registered PC-5024 slab family**, and the eight-cell certificate exceeds every seven-cell certificate by at least **1,286 points in attainable integer score**.

## Files

- `submission/certificate.json` — Official checker input (44,110 bytes, SHA-256 `2101f6fbc1b9a8c22a17d88fb7bb7e2b9d7cccceb0a09189a6fb344358045ffc`).
- `check_output.txt` — Verbatim output of the unmodified official PC-005024 checker.
- `generate_lower_certificate.py` — Standard-library deterministic generator for `submission/certificate.json`.
- `verify_global_optimum.py` — Exact integer/rational verifier (and `--dump` generator) for the 328-interval global upper bound across $N = 2,\dots,18$ and $b \in [2,6]$.
- `global_upper_certificate.json` — Serialized 328-interval rational witness (120,074 bytes on disk including trailing newline; 120,073-byte compact JSON payload).
- `global_check_output.txt` — Replay output of `verify_global_optimum.py --check`.
- `Proof.md` — Complete mathematical proof and per-$N$ summary table.
- `log.md` — Computation and verification log.

## Reproduction

```bash
# 1. Regenerate the 8-cell lower certificate (Python stdlib only)
python3 -I generate_lower_certificate.py

# 2. Verify with the official PC-005024 checker
python3 -I /path/to/PC-005024/tests/verifier/check.py submission

# 3. Replay the exact 328-interval global upper-bound proof (~0.5 s, Python + NumPy)
python3 -B verify_global_optimum.py --check < global_upper_certificate.json
```

## Sources

- S. Gertler, Z. Kuang, C. Christie, H. Li, and O. D. Miller, *Many photonic design problems are sparse QCQPs*, Science Advances **11**, eadl3237 (2025), https://doi.org/10.1126/sciadv.adl3237 (preprint: S. Gertler, Z. Kuang, C. Christie, and O. D. Miller, *Many Physical Design Problems are Sparse QCQPs*, https://arxiv.org/abs/2303.17691)
- Bo Chen, Physics Commons #195 (3-cell 32,757 ppm certificate), https://github.com/OpenRSI-Foundation/physics-commons/issues/195
- D. Titov, Physics Commons #202 (7-cell 204,273 ppm certificate), https://github.com/OpenRSI-Foundation/physics-commons/issues/202
- D. Titov, Physics Commons #472 (7-cell 205,182 ppm principal certificate / 204,416 ppm wide-interval floor), https://github.com/OpenRSI-Foundation/physics-commons/issues/472
- Physics Commons problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5024
