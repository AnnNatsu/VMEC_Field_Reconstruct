# VMEC Field Reconstruction: Two Representations of the Coefficients, with Divergence and Curl Checks

> Chinese version: [README_CHINESE_VER.md](README_CHINESE_VER.md)

Starting from a VMEC `wout.nc`, the same set of Fourier coefficients is reconstructed into a magnetic field through two analytic representations, and the resulting field is checked for divergence and curl by finite differences. The question is concrete: **the contravariant and covariant coefficients stored by VMEC are not strictly self-consistent, and the choice of coefficients and of the expansion determines how large the `∇·B` and `J^s` you compute will be.**

The example is the quasi-symmetric stellarator `QA_nfp4` from the QUASR database (`nfp = 4`, `ns = 101`, `signgs = -1`).

---

## 1. Background: combining the coefficients that VMEC writes out

VMEC solves the three-dimensional MHD equilibrium and writes every quantity on each flux surface as a Fourier series. The field-related variables in `wout.nc` are

| Variable | Meaning |
|---|---|
| `rmnc` / `zmns` | surface geometry $R(s,u,v)$, $Z(s,u,v)$ |
| `lmns` | angle shift $\lambda(s,u,v)$ |
| `iotas` / `phips` | rotational transform $\iota(s)$, poloidal-flux derivative $\Phi'(s)$ |
| `gmnc` | Fourier coefficients of the Jacobian $\sqrt{g}$ |
| `bmnc` | field strength $\left\lvert B\right\rvert$ |
| `bsupumnc` / `bsupvmnc` | **contravariant** components $B^u$, $B^v$ (stored) |
| `bsubumnc` / `bsubvmnc` / `bsubsmns` | **covariant** components $B_u$, $B_v$, $B_s$ (stored) |

The key point: **the contravariant and covariant sets are two independent truncated series for the same physical field.** VMEC does not guarantee that they are exactly related by the metric, so

- a field rebuilt from the stored contravariant components has a non-zero $\nabla\cdot B$;
- a curl computed from the stored covariant components has a non-zero radial part $J^s$ (which should vanish identically).

This is what we call a **redundant (over-complete) representation**. The project does not modify VMEC; it chooses, at the **post-processing stage**, which coefficients to use and how to expand them, and packages that choice as reusable code:

- divergence scenario (care about $\nabla\cdot B$): use $\Phi'(\iota-\lambda_v)/\sqrt{g}$ and $\Phi'(1+\lambda_u)/\sqrt{g}$;
- curl scenario (care about the current): use the covariant form $(1+\lambda_u)I+(G+\iota I)\nu_u$, etc.

The code applies to any downstream analysis that needs $B(R,Z,\varphi)$ or $B(s,u,v)$: divergence/curl self-checks, particle tracing, Poincaré sections, preprocessing before a Boozer transform, field input to stability codes.

---

## 2. The contravariant and covariant components

Notation: $u=\theta$ (poloidal angle), $v=\varphi$ (toroidal angle), $s$ the normalised flux; $\lambda$ from `lmns`, $\iota$ from `iotas`, $\Phi'$ from `phips`, $\sqrt{g}$ from `gmnc`; $I=\langle B_u\rangle$ and $G=\langle B_v\rangle$ are the $(0,0)$ modes of `bsubumnc` and `bsubvmnc`; $\nu$ is the second angle function of the Boozer transform.

### 2.1 Contravariant components

Starting from the Boozer contravariant form $B=\nabla\Psi\times\nabla\theta^*+\iota\nabla\zeta\times\nabla\Psi$ and inserting the VMEC conventions $\Psi=\Phi(s)/2\pi$, $\theta^*=2\pi(u+\lambda)$, $\zeta=2\pi v$, one obtains

$$
B^u=\frac{\Phi'}{\sqrt{g}}\left(\iota-\lambda_v\right),\qquad
B^v=\frac{\Phi'}{\sqrt{g}}\left(1+\lambda_u\right),\qquad
B^s=0 .
$$

The divergence follows from the metric identity ($u$ and $v$ derivatives are periodic fourth-order central differences):

$$
\nabla\cdot B=\frac{1}{\sqrt{g}}\Bigl[\partial_u\bigl(\sqrt{g}B^u\bigr)+\partial_v\bigl(\sqrt{g}B^v\bigr)\Bigr].
$$

Note that $\sqrt{g}B^u=\Phi'(\iota-\lambda_v)$ is **strictly analytic**, so in this representation $\nabla\cdot B\equiv 0$; numerically only the finite-difference truncation is left.

### 2.2 Covariant components

From the Boozer covariant form (the $2\pi$ factors are temporarily omitted; they do not affect the ratios below)

$$
B=G\nabla\zeta_0+(\nabla\theta_0+\nabla\lambda)I+(G+\iota I)\nabla\nu+\Bigl(\beta+I\nu\frac{\mathrm d\iota}{\mathrm d\psi}\Bigr)\nabla\psi
$$

one reads off

$$
\begin{aligned}
B_u&=\left(1+\lambda_u\right)I+(G+\iota I)\,\nu_u,\\
B_v&=G+I\lambda_v+(G+\iota I)\,\nu_v,\\
B_s&=\beta+I\nu\,\iota_s+I\lambda_s+(G+\iota I)\,\nu_s .
\end{aligned}
$$

Here $\nu=\bigl(w-I\lambda\bigr)/(G+\iota I)$, where the scalar $w$ is built from the non-zero modes of the stored covariant coefficients,

$$
w_{mn}=\frac{B^{c}_{u,mn}}{m}\ (m\neq0),\qquad
w_{mn}=-\frac{B^{c}_{v,mn}}{n}\ (m=0,\ n\neq0),
$$

so that equivalently $B_u=I+\partial_u w$ and $B_v=G+\partial_v w$. The $s$ component $B_s$ would require $\beta$, which VMEC does not write out; fortunately $J^s$ only involves $B_u$ and $B_v$, and $B_s$ is not constructed here.

The curl is taken in its $s$ component only, since that is the one protected by an algebraic identity:

$$
\mu_0J^s=\frac{\partial_uB_v-\partial_vB_u}{\sqrt{g}} .
$$

### 2.3 The two representations side by side

| | Contravariant (divergence) | Covariant (curl) |
|---|---|---|
| $s$ component | $B^s=0$ | $B_s=\beta+I\nu\iota_s+I\lambda_s+(G+\iota I)\nu_s$ |
| $u$ component | $\Phi'(\iota-\lambda_v)/\sqrt{g}$ | $(1+\lambda_u)I+(G+\iota I)\nu_u$ |
| $v$ component | $\Phi'(1+\lambda_u)/\sqrt{g}$ | $G+I\lambda_v+(G+\iota I)\nu_v$ |
| Depends on | $\lambda,\iota,\Phi',\sqrt{g}$ | $I,G,\lambda,\nu,\beta$ |
| wout variables | `bsupumnc`, `bsupvmnc` | `bsubumnc`, `bsubvmnc`, `bsubsmns` |
| Identity | $\nabla\cdot B\equiv0$ | $J^s\equiv0$ ($\lambda,\nu$ mixed derivatives cancel) |

The two are related by the metric, $B_i=g_{ij}B^j$, with

$$
g_{ss}=R_s^2+Z_s^2,\quad g_{uu}=R_u^2+Z_u^2,\quad g_{vv}=R_v^2+R^2+Z_v^2,
$$
$$
g_{su}=R_sR_u+Z_sZ_u,\quad g_{sv}=R_sR_v+Z_sZ_v,\quad g_{uv}=R_uR_v+Z_uZ_v .
$$

**What "reconstruction" really means:** replacing the stored coefficients by the analytic expressions makes the identities for $\nabla\cdot B$ and $J^s$ hold automatically; what is discarded is precisely the mutual inconsistency of the stored coefficients (relative size $10^{-3}$–$10^{-2}$ at the component level, see the example below). The code does not "remove the divergence"; it selects a self-consistent representation and quantifies the price.

---

## 3. Files and usage

### 3.1 Layout

```
VMEC_Field_Reconstruct/
├── vmec_field.py                 # reads wout.nc + Fourier series + half-mesh geometry (numpy only)
├── plot_utils.py                 # symmetric-log colour panels for signed quantities (matplotlib)
├── contravariant_reconstruct.py  # contravariant reconstruction + FD divergence + R-Z/u-v plots
├── covariant_reconstruct.py      # covariant reconstruction + FD J^s + u-v plot
├── wout_final.nc                 # example: QA_nfp4 from the QUASR database
└── results/                      # outputs (PNG + CSV)
```

| File | Purpose | Main interface |
|---|---|---|
| `vmec_field.py` | wout reader (scipy preferred, with a pure-Python NetCDF-3 fallback; the two give bit-identical arrays on the example case, verified), half-mesh $R,Z$ coefficients, $\cos/\sin$ series with spectral $u,v$ derivatives, $\sqrt{g}$ | `load(path)`, `prepare(W)`, `surface(W,jj,u,v)`, `cos/sin(...)`; `python vmec_field.py` prints a file summary as a self-test |
| `plot_utils.py` | `SymLogNorm` panels, colour bars, saving | `panel()`, `colorbar()`, `vlim()`, `save()` |
| `contravariant_reconstruct.py` | reconstructs with the expressions of §2.1, computes $\nabla\cdot B$ by fourth-order differences, and compares with the stored `bsupumnc/bsupvmnc` | CLI below |
| `covariant_reconstruct.py` | reconstructs with the expressions of §2.2, computes $\mu_0J^s$ by fourth-order differences, and compares with the stored `bsubumnc/bsubvmnc` | CLI below |

**Conventions** (checked against the wout file): phases are $\cos(mu-nv)$ or $\sin(mu-nv)$, `xn` already contains `nfp`, $v$ is the geometric toroidal angle (one field period is $2\pi/nfp$); the half mesh is $j=1\ldots ns-1$ with $s_j=(j-\tfrac12)/(ns-1)$; $\sqrt{g}=R(R_uZ_s-R_sZ_u)$ is negative in VMEC (`signgs=-1`), and the divergence is insensitive to the overall sign.

### 3.2 Dependencies and running

```bash
pip install numpy matplotlib      # scipy optional (only for faster NetCDF reading); Python >= 3.8
```

```bash
# contravariant: finite-difference divergence (defaults nu=512, nv=256, phi=0.471/0.942, s=0.495)
python contravariant_reconstruct.py

# covariant: finite-difference J^s
python covariant_reconstruct.py

# another case / finer grid / another surface
python contravariant_reconstruct.py --wout other_wout.nc --nu 1024 --nv 512
python covariant_reconstruct.py     --wout other_wout.nc --s 0.7 --nu 1024 --nv 512
```

| Option | Default | Meaning |
|---|---|---|
| `--wout` | `wout_final.nc` | path to the wout file; any VMEC `wout*.nc`, `nfp`/`ns` are read automatically |
| `--nu` / `--nv` | 512 / 256 | number of grid points in $u$ and $v$ ($v$ covers one field period) |
| `--planes` | `0.471 0.942` | toroidal angles of the R-Z cross-sections (contravariant script only) |
| `--s` | 0.495 | flux surface for the u-v plot and for $J^s$ (nearest half-mesh surface) |
| `--outdir` | `results/` | output directory |

### 3.3 What is in `results/`

| File | Content |
|---|---|
| `contravariant_div_rz.png` | $\nabla\cdot B$ on the $R$–$Z$ cross-section ($\varphi=0.471$, $0.942$). Top row: the field reconstructed from the analytic expressions; bottom row: the stored `bsupumnc/bsupvmnc`. Each panel has its own colour scale |
| `contravariant_div_uv.png` | $\nabla\cdot B$ on the $u$–$v$ plane (one field period, $s=0.495$): reconstructed on the left, stored on the right |
| `contravariant_stats.csv` | statistics of the two figures: `field` (model/stored), `where` (cross-section), `rms`, `max`, `min`, `npts`; units $\mathrm{m^{-1}}$ |
| `covariant_js_uv.png` | $\mu_0J^s$ on the $u$–$v$ plane: reconstructed on the left, stored on the right |
| `covariant_js_stats.csv` | statistics of $J^s$: `rms`, `median`, `max`; units $\mathrm{T\,m^{-1}}$ |

**How to read the figures:** the colour map is `SymLogNorm` (blue negative / white zero / red positive), linear for $\lvert\text{value}\rvert<\mathrm{lim}\times10^{-2}$ so that the neighbourhood of zero is visible. The two sides differ by three to six orders of magnitude, so **every panel has its own colour scale** — do not compare colours across panels; compare the `rms`/`max` printed in the titles.

**Preview** (left: $\nabla\cdot B$ on the $R$–$Z$ cross-section; right: $\mu_0J^s$ on the $u$–$v$ plane):

![contravariant divergence on R-Z](results/contravariant_div_rz.png)

![covariant J^s on u-v](results/covariant_js_uv.png)

**Numbers for the example case (QA_nfp4, $512\times256$)**:

| Quantity | Reconstructed | Stored |
|---|---|---|
| $\lVert\nabla\cdot B\rVert_{\rm rms}$, R-Z, $\varphi=0.471$ | $1.0\times10^{-5}$ | $4.8\times10^{-2}$ |
| $\lVert\nabla\cdot B\rVert_{\rm rms}$, R-Z, $\varphi=0.942$ | $8.6\times10^{-6}$ | $1.9\times10^{-2}$ |
| $\lVert\nabla\cdot B\rVert_{\rm rms}$, u-v, $s=0.495$ | $2.2\times10^{-8}$ | $3.1\times10^{-2}$ |
| $\lVert\mu_0J^s\rVert_{\rm rms}$, u-v, $s=0.495$ | $4.2\times10^{-7}$ | $2.2\times10^{-5}$ |

Two remarks:

1. **The numbers on the reconstructed side are not a physical residual but finite-difference truncation.** They converge as $h^4$: refining the grid to $1024\times512$ brings $J^s$ from $4.2\times10^{-7}$ down to $2.6\times10^{-8}$, while the stored value stays at $2.2\times10^{-5}$ — the latter is the genuine representation inconsistency.
2. **On the stored side the divergence appears as vertical stripes on the u-v plane**, i.e. it winds toroidally around the surface; this is consistent with two truncated series that are mismatched in angle. The reconstructed side leaves only a smooth truncation residual.

---

## 4. Open questions and next steps

### 4.1 Coupling to single-particle tracing

- Run guiding-centre / full-orbit tracing in the **reconstructed** field and compare loss fractions, orbit drifts and phase-space structure; this project only checks the field itself, not the particle dynamics.
- The accuracy of the $\nabla B$ tensor is not yet verified numerically (trace ↔ divergence, antisymmetric part ↔ curl, which gives an independent check). Symplectic integrators are particularly sensitive to the divergence-free property of $B$; a dedicated convergence study is worthwhile.
- Inverse question: how sensitive are particle losses to the choice of coefficients? If the difference is below the orbit error, the choice does not matter; if it is larger, the representation must be fixed.

### 4.2 Corrections from first principles (VMEC)

- **Origin of the inconsistency:** `bsup*` and `bsub*` are two independently truncated Fourier series (different Nyquist cut-offs), and the output does not satisfy $g_{ij}B^j=B_i$ exactly. The respective computation paths inside VMEC (or VMEC++) should be confirmed in the source, and the effect of the truncation order quantified.
- Is a **self-consistent projection** at the wout level possible (e.g. rebuild $B^u,B^v$ from $B_u,B_v$, or the reverse), and what is its least-squares meaning and error bound?
- Recovering $\beta$: the covariant $B_s$ needs $\beta$, which the wout file does not contain; it can be inferred from $J\times B=\nabla p$ together with profiles such as `presf`, which would complete $B_s$ and allow $J^u,J^v$ to be checked.
- Compare the $\nu$ construction term by term with `booz_xform` / VMEC++, to confirm that the $w$ assembly here matches the official Boozer transform.

### 4.3 A diagnostic for the inconsistency

Compress "how much the two representations differ" into a single scannable quantity, for example

$$
\varepsilon_{\rm rep}(s)=\frac{\mathrm{rms}\left(g_{ij}B^j-B_i\right)}{\mathrm{rms}\,\lvert B\rvert},
$$

and plot it against $s$, against $nfp$ and against `mnmax`. This is far more convincing than "the divergence of some configuration is non-zero", and answers directly when the problem matters.

### 4.4 More configurations and scans

- So far only one surface ($s=0.495$) of `QA_nfp4` and two toroidal planes are checked. An $s$ scan (away from the axis $s\to0$ and the edge $s\to1$) and the configurations `QA_nfp1…7`, `0107534` should be added.
- Near the axis $\sqrt{g}\to0$ and $B^u$ diverges; the extrapolated coefficients for $s>1$ are unreliable. Both are currently avoided; dedicated near-axis and edge treatments are needed.
- Resolution and differencing scheme: the fourth-order central differences assume periodicity in $u$ and $v$ (true here), while the $s$ direction uses Lagrange interpolation; the truncation error for high-$m$ modes should be assessed systematically, ideally point by point against spectral derivatives.

### 4.5 Engineering

- Split `vmec_field.py` into a standalone reader library, decoupled from the two driver scripts;
- add analytic tests (e.g. $B=\nabla\phi$ must give $J^s=0$ exactly) and CI;
- support NetCDF-4 / HDF5 variants of `wout` (both current read paths handle only the classic format, CDF-1/2).

---

## Data and references

- The example `wout_final.nc` comes from **QUASR** (quasisymmetric stellarator repository), generated with simsopt; cite: A. Giuliani, *J. Plasma Phys.* **90**, 905900303 (2024), DOI: 10.1017/S0022377824000412.
- The contravariant reconstruction follows S. A. Lazerson's matlabVMEC wiki (<https://github.com/lazersos/matlabVMEC/wiki>); the VMEC and Boozer-coordinate conventions follow S. P. Hirshman & J. C. Whitson, *Phys. Fluids* **26**, 3553 (1983) and S. P. Hirshman, "Transformation from VMEC to Boozer coordinates" (1995).
- The full derivation and discussion are in the companion course report (in Chinese, `../项目汇总/物理学综合实践报告.tex`) and in the English manuscript `Improved Reconstruction of VMEC Magnetic Fields`.
