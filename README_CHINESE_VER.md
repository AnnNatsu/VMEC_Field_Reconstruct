# VMEC 磁场重构：系数的两套表示与散度/旋度检验

> English version: [README.md](README.md)

从 VMEC 的 `wout.nc` 出发，把**同一组傅里叶系数**按两种解析表示重构为磁场，并用差分方法检查重构场的散度与旋度。项目回答的问题很具体：**VMEC 存的逆变分量和协变分量并不严格自洽，选哪一套、用哪种展开，直接决定你算出来的 `∇·B` 和 `J^s` 有多大。**

示例算例为 QUASR 数据库中的准对称仿星器 `QA_nfp4`（`nfp = 4`，`ns = 101`，`signgs = -1`）。

---

## 1. 项目背景：作为 VMEC 输出系数的组合应用

VMEC 求解三维 MHD 平衡，把每个磁面上的量写成傅里叶级数。`wout.nc` 里与磁场直接相关的量有

| 变量 | 含义 |
|---|---|
| `rmnc` / `zmns` | 磁面几何 $R(s,u,v)$、$Z(s,u,v)$ |
| `lmns` | 角偏移 $\lambda(s,u,v)$ |
| `iotas` / `phips` | 旋转变换 $\iota(s)$、极向磁通导数 $\Phi'(s)$ |
| `gmnc` | 雅可比 $\sqrt{g}$ 的傅里叶系数 |
| `bmnc` | 场强 $\left\lvert B\right\rvert$ |
| `bsupumnc` / `bsupvmnc` | **逆变**分量 $B^u$、$B^v$（存储值） |
| `bsubumnc` / `bsubvmnc` / `bsubsmns` | **协变**分量 $B_u$、$B_v$、$B_s$（存储值） |

关键在于：**逆变与协变是同一物理场的两套独立截断级数**。VMEC 并不保证二者经度规互换后严格相等，于是

- 用存储的逆变分量重构，$\nabla\cdot B$ 在数值上不为零；
- 用存储的协变分量算旋度，径向分量 $J^s$ 也不为零（而它本应恒为零）。

这就是所谓的**表示冗余（超完备）**。本项目不改 VMEC，而是在**后处理阶段**选择"用哪组系数、按哪种解析式展开"，并把这套选择做成可复用的代码：

- 逆变场景（关心 $\nabla\cdot B$）：用 $\Phi'(\iota-\lambda_v)/\sqrt{g}$、$\Phi'(1+\lambda_u)/\sqrt{g}$；
- 旋度场景（关心电流）：用协变形式 $(1+\lambda_u)I+(G+\iota I)\nu_u$ 等。

适用面是所有需要 $B(R,Z,\varphi)$ 或 $B(s,u,v)$ 的下游分析：散度/旋度自检、粒子追踪、Poincaré 截面、Boozer 变换前的预处理、稳定性代码的场输入。

---

## 2. 协变 / 逆变分量的表达式

记号：$u=\theta$（极向角）、$v=\varphi$（环向角）、$s$ 为归一化磁通；$\lambda$ 取 `lmns`，$\iota$ 取 `iotas`，$\Phi'$ 取 `phips`，$\sqrt{g}$ 取 `gmnc`，$I=\langle B_u\rangle$、$G=\langle B_v\rangle$（`bsubumnc`、`bsubvmnc` 的 $(0,0)$ 模），$\nu$ 为 Boozer 变换的第二个角函数。

### 2.1 逆变分量

由 Boozer 逆变形式 $B=\nabla\Psi\times\nabla\theta^*+\iota\nabla\zeta\times\nabla\Psi$，代入 VMEC 约定 $\Psi=\Phi(s)/2\pi$、$\theta^*=2\pi(u+\lambda)$、$\zeta=2\pi v$，得

$$
B^u=\frac{\Phi'}{\sqrt{g}}\left(\iota-\lambda_v\right),\qquad
B^v=\frac{\Phi'}{\sqrt{g}}\left(1+\lambda_u\right),\qquad
B^s=0 .
$$

散度用度规恒等式（$u$、$v$ 两个方向都是周期 4 阶中心差分）：

$$
\nabla\cdot B=\frac{1}{\sqrt{g}}\Bigl[\partial_u\bigl(\sqrt{g}B^u\bigr)+\partial_v\bigl(\sqrt{g}B^v\bigr)\Bigr].
$$

注意 $\sqrt{g}B^u=\Phi'(\iota-\lambda_v)$ 是**严格解析**的，所以这组表示下 $\nabla\cdot B\equiv 0$；数值上剩下的只是差分截断。

### 2.2 协变分量

由 Boozer 协变形式（暂略 $2\pi$ 系数，不影响各部分比例）

$$
B=G\nabla\zeta_0+(\nabla\theta_0+\nabla\lambda)I+(G+\iota I)\nabla\nu+\Bigl(\beta+I\nu\frac{\mathrm d\iota}{\mathrm d\psi}\Bigr)\nabla\psi
$$

读出

$$
\begin{aligned}
B_u&=\left(1+\lambda_u\right)I+(G+\iota I)\,\nu_u,\\
B_v&=G+I\lambda_v+(G+\iota I)\,\nu_v,\\
B_s&=\beta+I\nu\,\iota_s+I\lambda_s+(G+\iota I)\,\nu_s .
\end{aligned}
$$

其中 $\nu=\bigl(w-I\lambda\bigr)/(G+\iota I)$，标量 $w$ 由存储协变系数的非零模给出

$$
w_{mn}=\frac{B^{c}_{u,mn}}{m}\ (m\neq0),\qquad
w_{mn}=-\frac{B^{c}_{v,mn}}{n}\ (m=0,\ n\neq0),
$$

于是等价地有 $B_u=I+\partial_u w$、$B_v=G+\partial_v w$。$B_s$ 需要 $\beta$，而 VMEC 不输出 $\beta$；好在 $J^s$ 只用 $B_u,B_v$，本项目不构造 $B_s$。

旋度（只取 s 分量，因为只有它有代数恒等式）

$$
\mu_0J^s=\frac{\partial_uB_v-\partial_vB_u}{\sqrt{g}} .
$$

### 2.3 两套表示的对照

| | 逆变（散度场景） | 协变（旋度场景） |
|---|---|---|
| s 分量 | $B^s=0$ | $B_s=\beta+I\nu\iota_s+I\lambda_s+(G+\iota I)\nu_s$ |
| u 分量 | $\Phi'(\iota-\lambda_v)/\sqrt{g}$ | $(1+\lambda_u)I+(G+\iota I)\nu_u$ |
| v 分量 | $\Phi'(1+\lambda_u)/\sqrt{g}$ | $G+I\lambda_v+(G+\iota I)\nu_v$ |
| 依赖 | $\lambda,\iota,\Phi',\sqrt{g}$ | $I,G,\lambda,\nu,\beta$ |
| wout 变量 | `bsupumnc`、`bsupvmnc` | `bsubumnc`、`bsubvmnc`、`bsubsmns` |
| 恒等式 | $\nabla\cdot B\equiv0$ | $J^s\equiv0$（$\lambda,\nu$ 混合偏导对消） |

三者通过度规互换：$B_i=g_{ij}B^j$，其中

$$
g_{ss}=R_s^2+Z_s^2,\quad g_{uu}=R_u^2+Z_u^2,\quad g_{vv}=R_v^2+R^2+Z_v^2,
$$
$$
g_{su}=R_sR_u+Z_sZ_u,\quad g_{sv}=R_sR_v+Z_sZ_v,\quad g_{uv}=R_uR_v+Z_uZ_v .
$$

**"重构"的本质**：把存储系数替换为解析表达式后，$\nabla\cdot B$ 和 $J^s$ 的恒等式自动成立；被丢掉的，正是存储系数之间那部分不自洽（分量层面相对量约 $10^{-3}$–$10^{-2}$，见下节示例）。所以本项目不是"消除散度"，而是"选择一种自洽的表示，并量出它的代价"。

---

## 3. 文件说明与使用方法

### 3.1 目录结构

```
VMEC_Field_Reconstruct/
├── vmec_field.py                 # 读 wout.nc + 傅里叶级数 + 半网格几何（唯一依赖 numpy）
├── plot_utils.py                 # 带符号量的对称对数色标面板（依赖 matplotlib）
├── contravariant_reconstruct.py  # 逆变分量重构 + 差分散度 + R-Z/u-v 出图
├── covariant_reconstruct.py      # 协变分量重构 + 差分 J^s + u-v 出图
├── wout_final.nc                 # 示例算例 QA_nfp4（QUASR 数据库）
└── results/                      # 运行输出（PNG + CSV）
```

| 文件 | 作用 | 关键接口 |
|---|---|---|
| `vmec_field.py` | wout 读取（优先 scipy，缺失时用内置纯 Python NetCDF-3 解析器；两者读出的数组逐位一致，示例算例上已核对）、$R,Z$ 半网格系数、$\cos/\sin$ 级数及其 $u,v$ 谱导、$\sqrt{g}$ | `load(path)`、`prepare(W)`、`surface(W,jj,u,v)`、`cos/sin(...)`；直接 `python vmec_field.py` 可打印文件摘要自检 |
| `plot_utils.py` | `SymLogNorm` 面板、色标、存图 | `panel()`、`colorbar()`、`vlim()`、`save()` |
| `contravariant_reconstruct.py` | 用 §2.1 的表达式重构，4 阶差分求 $\nabla\cdot B$；同时用存储的 `bsupumnc/bsupvmnc` 做对照 | CLI 见下 |
| `covariant_reconstruct.py` | 用 §2.2 的表达式重构，4 阶差分求 $\mu_0J^s$；同时与存储的 `bsubumnc/bsubvmnc` 对照 | CLI 见下 |

**约定**（与 wout 核对过）：相位取 $\cos(mu-nv)$ 或 $\sin(mu-nv)$，`xn` 已含 `nfp`，$v$ 为几何环向角（一个场周期 $2\pi/nfp$）；半网格 $j=1\ldots ns-1$，$s_j=(j-\tfrac12)/(ns-1)$；$\sqrt{g}=R(R_uZ_s-R_sZ_u)$ 在 VMEC 中为负（`signgs=-1`），散度对整体符号不敏感。

### 3.2 依赖与运行

```bash
pip install numpy matplotlib      # scipy 可选（仅用于更快的 NetCDF 读取）；Python ≥ 3.8
```

```bash
# 逆变：差分散度（默认 nu=512, nv=256, phi=0.471/0.942, s=0.495）
python contravariant_reconstruct.py

# 协变：差分 J^s
python covariant_reconstruct.py

# 换算例 / 换分辨率 / 换磁面
python contravariant_reconstruct.py --wout other_wout.nc --nu 1024 --nv 512
python covariant_reconstruct.py     --wout other_wout.nc --s 0.7 --nu 1024 --nv 512
```

| 参数 | 默认 | 说明 |
|---|---|---|
| `--wout` | `wout_final.nc` | wout 路径；任意 VMEC 输出的 `wout*.nc` 均可，`nfp`/`ns` 自动读取 |
| `--nu` / `--nv` | 512 / 256 | $u$、$v$ 网格点数（$v$ 覆盖一个场周期） |
| `--planes` | `0.471 0.942` | R-Z 截面所在的环向角（仅逆变脚本） |
| `--s` | 0.495 | u-v 图与 J^s 所在的磁面，取最近的半网格面 |
| `--outdir` | `results/` | 输出目录 |

### 3.3 results/ 里各文件是什么意思

| 文件 | 内容 |
|---|---|
| `contravariant_div_rz.png` | $\nabla\cdot B$ 在 $R$–$Z$ 截面（$\varphi=0.471$、$0.942$）。上排是用解析式重构的场，下排是存储的 `bsupumnc/bsupvmnc`；每个面板独立色标 |
| `contravariant_div_uv.png` | $\nabla\cdot B$ 在 $u$–$v$ 平面（一个场周期，$s=0.495$），左重构、右存储 |
| `contravariant_stats.csv` | 上两图的统计：`field`（model/stored）、`where`（截面）、`rms`、`max`、`min`、`npts`，单位为 $\mathrm{m^{-1}}$ |
| `covariant_js_uv.png` | $\mu_0J^s$ 在 $u$–$v$ 平面，左重构、右存储 |
| `covariant_js_stats.csv` | `J^s` 的统计：`rms`、`median`、`max`，单位为 $\mathrm{T\,m^{-1}}$ |

**怎么读这些图**：颜色是 `SymLogNorm`（蓝负 / 白零 / 红正），$\lvert\text{值}\rvert<\mathrm{lim}\times10^{-2}$ 区间用线性以便看清零附近。两侧量级差 3–6 个数量级，因此**每个面板各有自己的色标**——不要横向比较颜色深浅，要比标题里的 `rms`/`max`。

**结果预览**（左：$R$–$Z$ 截面的 $\nabla\cdot B$；右：$u$–$v$ 平面的 $\mu_0J^s$）：

![contravariant divergence on R-Z](results/contravariant_div_rz.png)

![covariant J^s on u-v](results/covariant_js_uv.png)

**示例算例（QA_nfp4，$512\times256$）的读数**：

| 量 | 重构场 | 存储场 |
|---|---|---|
| $\lVert\nabla\cdot B\rVert_{\rm rms}$，R-Z，$\varphi=0.471$ | $1.0\times10^{-5}$ | $4.8\times10^{-2}$ |
| $\lVert\nabla\cdot B\rVert_{\rm rms}$，R-Z，$\varphi=0.942$ | $8.6\times10^{-6}$ | $1.9\times10^{-2}$ |
| $\lVert\nabla\cdot B\rVert_{\rm rms}$，u-v，$s=0.495$ | $2.2\times10^{-8}$ | $3.1\times10^{-2}$ |
| $\lVert\mu_0J^s\rVert_{\rm rms}$，u-v，$s=0.495$ | $4.2\times10^{-7}$ | $2.2\times10^{-5}$ |

两点解读：

1. **重构侧的数字不是"物理残差"，而是差分截断。** 它随步长按 $h^4$ 收敛：把网格加密到 $1024\times512$，$J^s$ 从 $4.2\times10^{-7}$ 降到 $2.6\times10^{-8}$，而存储侧稳定在 $2.2\times10^{-5}$——后者才是真正的表示不一致。
2. **存储侧的散度在 u-v 平面上是"竖直条纹"**，即沿环向缠绕在磁面上；这与"两套截断级数在角向失配"的机制一致。重构侧则只剩平滑的截断残差。

---

## 4. 尚未发掘的问题与下一步

### 4.1 与单粒子轨道模拟配合

- 用**重构场**跑 guiding-center / full-orbit，比较损失率、轨道漂移与相空间结构；本项目只做了场层面的检验，尚未接到粒子追踪上。
- $\nabla B$ 张量的计算精度尚未数值验证（迹对应散度、反对称部分对应旋度，可作为独立校验）。辛积分器对 $B$ 的无散性尤其敏感，这里值得单独做一组收敛测试。
- 反问题：粒子损失对"用哪套系数"的敏感度有多大？如果差异小于轨道误差，选择哪套就无所谓；如果更大，就必须固定表示。

### 4.2 从 VMEC 基本原理出发的修正

- **不自洽的根源**：`bsup*` 与 `bsub*` 是两套独立截断的傅里叶级数（Nyquist 截断不同），从输出看二者并不严格满足 $g_{ij}B^j=B_i$。需要在 VMEC（或 VMEC++）源码层面确认各自的计算路径，并量化截断阶数的影响。
- 能否在 wout 后处理中**作一次自洽投影**（例如以 $B_u,B_v$ 为基准重建 $B^u,B^v$，或反之），并给出投影的最小二乘意义与误差界。
- $\beta$ 的还原：协变 $B_s$ 需要 $\beta$，而 wout 不输出；可由 $J\times B=\nabla p$ 与 `presf` 等剖面反推，从而补全 $B_s$ 并检验 $J^u,J^v$。
- 与 `booz_xform` / VMEC++ 的 $\nu$ 构造逐项对比，确认本项目的 $w$ 组装与官方 Boozer 变换一致。

### 4.3 表示不一致的诊断量

把"两套表示差多少"压缩成一个可扫描的量，例如

$$
\varepsilon_{\rm rep}(s)=\frac{\mathrm{rms}\left(g_{ij}B^j-B_i\right)}{\mathrm{rms}\,\lvert B\rvert},
$$

画出它随 $s$、随 $nfp$、随 `mnmax` 的曲线。这比"某构型的散度不为零"更有说服力，也能直接回答"什么位形、什么分辨率下需要担心"。

### 4.4 多构型与参数扫描

- 目前只验了 `QA_nfp4` 的一个磁面（$s=0.495$）、两个环向面。应补 $s$ 扫描（避开轴 $s\to0$ 与边界 $s\to1$）和 `QA_nfp1…7`、`0107534` 等构型。
- 轴附近 $\sqrt{g}\to0$、$B^u$ 发散；$s>1$ 的系数外推不可信。这两处的处理目前是"避开"，需要专门的近轴/边界处理。
- 分辨率与差分格式：4 阶中心差分假设 $u,v$ 周期（成立），$s$ 方向用 Lagrange；对高 $m$ 模的截断误差应有系统评估，最好与谱导结果逐点对比。

### 4.5 工程化

- 把 `vmec_field.py` 拆成独立的读库，与两个驱动脚本解耦；
- 加解析算例测试（例如取 $B=\nabla\phi$，应严格给出 $J^s=0$）与 CI；
- 支持 `wout` 的 NetCDF-4 / HDF5 变体（当前两条读取路径都只处理 classic，即 CDF-1/2）。

---

## 数据与引用

- 示例算例 `wout_final.nc` 来自 **QUASR**（quasisymmetric stellarator repository），生成于 simsopt；引用：A. Giuliani, *J. Plasma Phys.* **90**, 905900303 (2024), DOI: 10.1017/S0022377824000412。
- 逆变重构的理论来源：S. A. Lazerson, matlabVMEC wiki（<https://github.com/lazersos/matlabVMEC/wiki>）；VMEC 与 Boozer 坐标的约定见 S. P. Hirshman & J. C. Whitson, *Phys. Fluids* **26**, 3553 (1983) 与 S. P. Hirshman, "Transformation from VMEC to Boozer coordinates" (1995)。
- 对应的完整推导与讨论见课程报告“[Improved_Reconstruction_of_VMEC_Magnetic_Fields](Paper/Improved_Reconstruction_of_VMEC_Magnetic_Fields.pdf)”
