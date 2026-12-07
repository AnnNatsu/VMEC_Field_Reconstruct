"""plot_utils.py — 带符号量的作图小工具（对称对数色标）。

散度、电流在磁面附近跨好几个量级、且正负都要看清，所以统一用
``SymLogNorm``：``|值| < linthresh`` 区间线性、之外对数，颜色以 0 为中点
（蓝负 / 白零 / 红正）。
"""
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt          # noqa: E402  (backend 必须先设)
import numpy as np
from matplotlib.colors import SymLogNorm


def vlim(a, q=99.5, floor=1e-30):
    """取 ``|a|`` 的 q 分位数作为对称色标上限；退化时回退到 floor。"""
    x = np.abs(np.asarray(a, dtype=float))
    x = x[np.isfinite(x)]
    if x.size == 0:
        return floor
    v = float(np.percentile(x, q))
    return v if v > floor else floor


def panel(ax, X, Y, C, title, lim, uv=False, cmap='RdBu_r'):
    """在一个 axes 上画 ``C(X, Y)``；uv=True 时按 (u, v) 坐标标注。"""
    lt = max(lim * 1e-2, 1e-32)
    norm = SymLogNorm(linthresh=lt, vmin=-lim, vmax=lim, base=10)
    with warnings.catch_warnings():                 # 曲线网格非单调属预期
        warnings.simplefilter('ignore')
        im = ax.pcolormesh(X, Y, C, shading='auto', norm=norm, cmap=cmap,
                           rasterized=True)
    if uv:
        ax.set_xlabel('u  (poloidal)', fontsize=8)
        ax.set_ylabel('v  (toroidal)', fontsize=8)
        ax.set_yticks(np.arange(4) * (np.pi / 8.0))
        ax.set_yticklabels(['0', r'$\pi/8$', r'$\pi/4$', r'$3\pi/8$'])
    else:
        ax.set_aspect('equal')
        ax.set_xlabel('R [m]', fontsize=8)
        ax.set_ylabel('Z [m]', fontsize=8)
    ax.tick_params(labelsize=7)
    ax.set_title(title, fontsize=8)
    return im


def colorbar(fig, ax, im, lim, label):
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    lt = max(lim * 1e-2, 1e-32)
    ticks = sorted({0.0, lim, -lim, lt, -lt})
    cb.set_ticks(ticks)
    cb.set_ticklabels(['0' if t == 0 else '%.1e' % t for t in ticks])
    cb.set_label(label, fontsize=7)
    cb.ax.tick_params(labelsize=6)
    return cb


def save(fig, path):
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return path
