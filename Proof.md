# Mathematical Proof: Exact 206,602 ppm Certificate and Global Integer-ppm Optimality for PC-5024

## 1. Registered Discrete Maxwell Family

In the PC-5024 binary dielectric slab model, $N \in \{2,\dots,18\}$ cells of equal geometrical mesh spacing sit between outgoing leads with propagation factor $q = (63 + 16i)/65$, grid parameter $a = 4/65$, and material loss $\gamma = 1/20$. Each cell chooses material $A$ ($\varepsilon_A = 1 + i/20$) or material $B$ ($\varepsilon_B = b + i/20$) with $b \in [2,6]$. Eliminating the binary choices gives the homogenized Maxwell constraints on the column vector $x = (E_1,\dots,E_N,1)^\top \in \mathbb{C}^{N+1}$:
$$A = \frac{1}{325}\bigl(A_{\mathrm{re}} + i A_{\mathrm{im}}\bigr) \in \mathbb{C}^{N \times (N+1)}, \qquad B(b) = A - \kappa(b) E, \qquad \kappa(b) = \frac{4(b-1)}{65},$$
where $E = [I_N \mid 0]$, $e_* = (0,\dots,0,1)^\top$, and $f = (1,0,\dots,0,-1)^\top \in \mathbb{C}^{N+1}$. The reflected power is $|f^\dagger x|^2 = x^\dagger f f^\dagger x$. Lifting $X = x x^\dagger \succeq 0$ with $X_{N+1,N+1} = 1$ and the $N$ local quadratic Maxwell constraints
$$A_j X B_j(b)^\dagger = 0 \qquad (j = 1,\dots,N),$$
where $A_j, B_j(b)$ are the $j$-th rows of $A, B(b)$, defines the unregularized SDP upper bound $U_N(b)$ and the binary physical maximum $P_N^*(b)$.

---

## 2. Certified Eight-Cell Lower Bound: 206,602 ppm

Take $N = 8$ and $[b_-, b_+] = [383980999/10^8,\ 383981001/10^8]$. A degree-1 Bernstein matrix polynomial
$$X(t) = (1 - t) X_0 + t X_1, \qquad t \in [0, 1], \qquad b(t) = b_- + t(b_+ - b_-),$$
is PSD throughout $[0,1]$ whenever $X_0 \succeq 0$ and $X_1 \succeq 0$. Because $B_j(b(t)) = (1 - t) B_j(b_-) + t B_j(b_+)$ is affine in $t$, the lifted residual $A_j X(t) B_j(b(t))^\dagger$ is a degree-2 Bernstein polynomial in $t$ with three coefficients:
- endpoint $t = 0$: $A_j X_0 B_j(b_-)^\dagger = 0$,
- endpoint $t = 1$: $A_j X_1 B_j(b_+)^\dagger = 0$,
- mixed term $t(1-t)$: $A_j X_0 B_j(b_+)^\dagger + A_j X_1 B_j(b_-)^\dagger = 0$.

Vanishing of all three degree-2 Bernstein coefficients for every $j = 1,\dots,8$, together with $X_0, X_1 \succeq 0$ and $(X_0)_{9,9} = (X_1)_{9,9} = 1$, guarantees feasibility of $X(t)$ for every real $b \in [b_-, b_+]$, hence $U_8(b) \ge \min_{t \in [0,1]} \operatorname{Tr}(f f^\dagger X(t)) = \min(\operatorname{Tr}(f f^\dagger X_0), \operatorname{Tr}(f f^\dagger X_1))$.

To stay within the checker's 256-digit integer and 2 MiB size limits, `generate_lower_certificate.py` constructs $X_0$ and $X_1$ backwards from the outgoing lead via an exact rational Gram-vector recurrence with 9 positive-weighted Gaussian-integer vectors per endpoint (44,110 bytes total, SHA-256 `2101f6fbc1b9a8c22a17d88fb7bb7e2b9d7cccceb0a09189a6fb344358045ffc`).

Running the unmodified official PC-005024 checker (`python3 -I check.py submission`) returns `valid: true, level: "A", milestone: "L3", score: 206602`. Independently evaluating the checker's exact intermediate quantities gives:
- Certified relaxed reflectance lower bound: $L = 0.5534045043859687229\ldots > 0.5534045043859687$,
- Midpoint binary physical maximum at $b_0 = 3.83981$: $P_8^*(b_0) \approx 0.3468021292825223$,
- Checker Lipschitz interval penalty: $2 \times 10^{-7}$,
- Pre-floor certified uniform gap: $206602.175103\ldots\ \mathrm{ppm}$, flooring to **206,602 ppm** across all $b \in [3.83980999,\ 3.83981001]$.

---

## 3. Global Upper Bound Across All $N \in \{2,\dots,18\}$ and $b \in [2,6]$

### 3.1 Exact Interval Dual SDP Bound

Fix $N \in \{2,\dots,18\}$ and a rational subinterval $[\ell, h] \subseteq [2,6]$. Suppose we have a rational scalar $u > 0$ and Gaussian-rational multipliers $\lambda_1,\dots,\lambda_N \in \mathbb{Q}(i)$ with $\operatorname{Re}\lambda_j > 0$ such that the Hermitian matrix
$$D(h) = u e_* e_*^\dagger - f f^\dagger + \operatorname{Herm}\!\bigl(A^\dagger \operatorname{diag}(\lambda) B(h)\bigr) \succ 0,$$
where $\operatorname{Herm}(M) = \frac{1}{2}(M + M^\dagger)$.

For every $b \in [\ell, h]$, set $\lambda(b) = \frac{\kappa(h)}{\kappa(b)}\lambda$. Since $2 \le \ell \le b \le h$ implies $\kappa(h)/\kappa(b) \ge 1$ and $\frac{\kappa(h)}{\kappa(b)} B(b) - B(h) = \bigl(\frac{\kappa(h)}{\kappa(b)} - 1\bigr) A$, we have the exact identity
$$D(b) - D(h) = \left(\frac{\kappa(h)}{\kappa(b)} - 1\right) A^\dagger \operatorname{diag}(\operatorname{Re}\lambda) A \succeq 0.$$
Hence $D(b) \succ 0$ for every $b \in [\ell, h]$. For any feasible SDP matrix $X \succeq 0$ with $X_{N+1,N+1} = 1$, the lifted equalities $A_j X B_j(b)^\dagger = 0$ force $\operatorname{Tr}\!\bigl(\operatorname{Herm}(A^\dagger \operatorname{diag}(\lambda(b)) B(b)) X\bigr) = 0$. Therefore
$$0 < \operatorname{Tr}(D(b) X) = u - \operatorname{Tr}(f f^\dagger X) \implies U_N(b) \le u \qquad \forall b \in [\ell, h].$$

In `verify_global_optimum.py`, $D(h)$ is scaled to an exact integer Hermitian matrix and certified positive definite by fraction-free Hermitian Bareiss elimination: every leading principal determinant is strictly positive and every exact division has zero remainder.

### 3.2 Exact Interval Physical Lower Bound

On the same subinterval $[\ell, h]$, fix a single binary word $w \in \{0,1\}^N$ and parametrize $b(t) = \ell + (h - \ell)t$ for $t \in [0,1]$. Clearing the common denominator $d = \operatorname{lcm}(\operatorname{den}\ell, \operatorname{den}h)$ turns the tridiagonal Maxwell matrix into a polynomial matrix with Gaussian-integer coefficients in $t$. Its trailing determinants satisfy the exact recurrence
$$Q_j(t) = d_j(t) Q_{j+1}(t) - (325 d)^2 Q_{j+2}(t), \qquad Q_{N+1}(t) = 1,\quad Q_{N+2}(t) = 0.$$
Because the passive Maxwell matrix has strictly negative-definite imaginary part (material loss and outgoing leads), $Q_1(t) \neq 0$ for all $t \in [0,1]$. Cramer's rule gives the exact rational reflectance $|P(t)|^2 / |Q(t)|^2$ for the binary design $w$.

For a candidate gap ceiling $g$, form the integer polynomial
$$C(t) = 10^{12} |P(t)|^2 - (10^{12} u - 10^{12} g) |Q(t)|^2 = \sum_{i \ge 0} c_i t^i.$$
Since $0 \le t^i \le 1$ on $[0,1]$,
$$C(t) \ge c_0 + \sum_{i \ge 1} \min(0, c_i).$$
Verifying $c_0 + \sum_{i \ge 1} \min(0, c_i) > 0$ in exact Python integer arithmetic proves $P_N^*(b(t)) \ge |P(t)|^2/|Q(t)|^2 > u - g$ for every $t \in [0,1]$, hence
$$U_N(b) - P_N^*(b) < g \qquad \forall b \in [\ell, h].$$

### 3.3 Complete Per-$N$ Exact Ceiling Table

Replaying `global_upper_certificate.json` (328 contiguous rational subintervals covering $[2,6]$ for each $N = 2,\dots,18$) completes in 0.46 seconds and certifies:

| $N$ | Subintervals | Certified strict upper bound (ppm) |
|---:|---:|---:|
| 2 | 4 | 132068.432147 |
| 3 | 4 | 167714.618202 |
| 4 | 4 | 187309.294998 |
| 5 | 5 | 199263.567642 |
| 6 | 8 | 200693.258666 |
| **7** | **43** | **205316.413013** |
| **8** | **107** | **206602.999716** |
| 9 | 14 | 201074.149569 |
| 10 | 10 | 203420.813673 |
| 11 | 9 | 184643.303746 |
| 12 | 9 | 171792.044067 |
| 13 | 8 | 184265.070512 |
| 14 | 9 | 197365.330965 |
| 15 | 9 | 198887.709751 |
| 16 | 15 | 204716.894170 |
| 17 | 23 | 203023.263201 |
| 18 | 47 | 206474.820758 |
| **Total** | **328** | **206602.999716** |

The tightest intervals are $[21215/4096,\ 663/128]$ (word `1100011`) at $N=7$ and $[8052665/2097152,\ 32210661/8388608]$ (word `11100000`) at $N=8$.

Because no point $(N, b) \in \{2,\dots,18\} \times [2,6]$ reaches 206,603 ppm, no nonzero interval can attain an integer score of 206,603 ppm. Combined with the 206,602 ppm lower certificate, **206,602 ppm is the exact global maximum attainable integer-ppm score across the registered PC-5024 family**.
