"""covariant_reconstruct.py — 用展开的协变分量重构磁场，差分求 J^s 并作图。

协变分量（报告 §3.3.1，Boozer 协变形式在 VMEC 角约定下展开）

.. math::

    B_u = (1+\\lambda_u)\\,I + (G+\\iota I)\\,\\nu_u

    B_v = G + I\\lambda_v + (G+\\iota I)\\,\\nu_v

    B_s = \\beta + I\\nu\\,\\iota_s + I\\lambda_s + (G+\\iota I)\\,\\nu_s

其中 ``I = B^c_{u,0,0}``、``G = B^c_{v,0,0}``（``bsubumnc/bsubvmnc`` 的 (0,0) 模），
``ν = (w − Iλ)/(G+ιI)``，标量 ``w`` 由存储协变系数的非零模给出

.. math::

    w_{mn} = B^{c}_{u,mn}/m \\;(m\\neq 0), \\qquad
    w_{mn} = -B^{c}_{v,mn}/n \\;(m=0,\\,n\\neq 0)

于是 ``B_u = I + ∂_u w``、``B_v = G + ∂_v w``。``B_s`` 需要 ``β``，而 VMEC 不输出
``β``（报告 §3.3.1 已说明），且 ``J^s`` 只用到 ``B_u, B_v``，故这里不构造 ``B_s``。
注意 ``ν`` 的两项在 ``∂_uB_v − ∂_vB_u`` 中严格相消，所以 ``J^s`` 的结果与是否
显式写出 ``ν`` 无关——这里仍按 §3.3.1 的原式代入，便于与报告逐项对照。

旋度只用 s 分量（有代数恒等式保证为零）

.. math::

    \\mu_0 J^s = \\frac{\\partial_u B_v-\\partial_v B_u}{\\sqrt{g}}

u、v 用周期 4 阶中心差分，``√g`` 取 ``gmnc``。重构场的 ``J^s`` 只剩差分截断残余，
随网格按 h⁴ 收敛（512×256 时 rms 4.2e-7，1024×512 时 2.6e-8），而存储场收敛到
2.2e-5——两者的比值就是“表示的差别”。

用法
----
    python covariant_reconstruct.py --wout wout_final.nc
    python covariant_reconstruct.py --s 0.7 --nu 1024 --nv 512
"""
import argparse
import csv
import os

import numpy as np

import plot_utils as pu
import vmec_field as vf

HERE = os.path.dirname(os.path.abspath(__file__))


def fd4(f, h, axis):
    """周期网格上的 4 阶中心差分。"""
    return (-np.roll(f, -2, axis=axis) + 8.0 * np.roll(f, -1, axis=axis)
            - 8.0 * np.roll(f, 1, axis=axis) + np.roll(f, 2, axis=axis)) / (12.0 * h)


def reconstruct(W, jj, u, v):
    """半网格面 jj 上按 §3.3.1 组装 ``(B_u, B_v, I, G)``。"""
    cBu = np.asarray(W['bsubu'][jj], dtype=float)
    cBv = np.asarray(W['bsubv'][jj], dtype=float)
    I = float(cBu[0])                      # (m,n) = (0,0) 模 = 磁面平均
    G = float(cBv[0])
    iot = float(W['iotas'][jj])
    den = G + iot * I
    if abs(den) < 1e-12:
        raise ZeroDivisionError('G + iota*I 接近 0，ν 无法定义（s=%.3f）' % W['sh'][jj - 1])

    # ---- 标量 w：B_u = I + ∂_u w,  B_v = G + ∂_v w ----
    cw = np.zeros_like(cBu)
    for k, (m, n) in enumerate(zip(W['xmn'], W['xnn'])):
        if m != 0:
            cw[k] = cBu[k] / m
        elif n != 0:
            cw[k] = -cBv[k] / n
    w_u = vf.sin(cw, W['xmn'], W['xnn'], u, v, du=1)
    w_v = vf.sin(cw, W['xmn'], W['xnn'], u, v, dv=1)

    # ---- λ 及其导数 ----
    lam = W['lmns'][jj]
    xm, xn = W['xm'], W['xn']
    lam_u = vf.cos(lam * xm, xm, xn, u, v)
    lam_v = vf.cos(-lam * xn, xm, xn, u, v)

    # ---- ν = (w − Iλ)/(G+ιI)，再代回 §3.3.1 两式 ----
    nu_u = (w_u - I * lam_u) / den
    nu_v = (w_v - I * lam_v) / den
    Bu = (1.0 + lam_u) * I + den * nu_u
    Bv = G + I * lam_v + den * nu_v
    return Bu, Bv, I, G


def stored(W, jj, u, v):
    """wout 里存储的协变分量 ``(B_u, B_v)``。"""
    Bu = vf.cos(W['bsubu'][jj], W['xmn'], W['xnn'], u, v)
    Bv = vf.cos(W['bsubv'][jj], W['xmn'], W['xnn'], u, v)
    return Bu, Bv


def jstats(a):
    a = np.asarray(a, dtype=float)
    a = a[np.isfinite(a)]
    return dict(rms=float(np.sqrt(np.mean(a ** 2))), mx=float(np.abs(a).max()),
                md=float(np.median(a)), n=int(a.size))


def main(argv=None):
    vf.safe_stdout()
    ap = argparse.ArgumentParser(description='协变分量重构 + 差分 J^s')
    ap.add_argument('--wout', default=vf.DEFAULT, help='wout.nc 路径')
    ap.add_argument('--s', type=float, default=0.495, help='磁面 s（取最近的半网格面）')
    ap.add_argument('--nu', type=int, default=512, help='u 网格点数')
    ap.add_argument('--nv', type=int, default=256, help='v 网格点数（一个场周期）')
    ap.add_argument('--outdir', default=os.path.join(HERE, 'results'))
    args = ap.parse_args(argv)

    W = vf.prepare(vf.load(args.wout))
    os.makedirs(args.outdir, exist_ok=True)
    i = int(np.argmin([abs(s - args.s) for s in W['sh']]))
    jj = i + 1
    u = 2.0 * np.pi * np.arange(args.nu) / args.nu
    v = W['dphi'] * np.arange(args.nv) / args.nv
    du, dv = float(u[1] - u[0]), float(v[1] - v[0])

    Bu_r, Bv_r, I, G = reconstruct(W, jj, u, v)
    Bu_s, Bv_s = stored(W, jj, u, v)
    Gg = vf.cos(W['gmnc'][jj], W['xmn'], W['xnn'], u, v)

    Js_r = (fd4(Bv_r, du, 0) - fd4(Bu_r, dv, 1)) / Gg
    Js_s = (fd4(Bv_s, du, 0) - fd4(Bu_s, dv, 1)) / Gg

    d_u = np.sqrt(np.mean((Bu_r - Bu_s) ** 2))
    d_v = np.sqrt(np.mean((Bv_r - Bv_s) ** 2))
    print('wout = %s' % W['path'])
    print('s = %.4f (half-mesh surface %d), I = %.6e, G = %.6f, G+iota*I = %.6f'
          % (W['sh'][i], jj, I, G, G + float(W['iotas'][jj]) * I))
    print('  |B_u^recon - B_u^stored| rms = %.3e   (m=0 modes of B_u are not represented in w)' % d_u)
    print('  |B_v^recon - B_v^stored| rms = %.3e   (difference comes from the inconsistent m!=0 modes)' % d_v)
    print('  J^s  reconstructed: rms=%.3e  median=%.3e  max=%.3e'
          % (jstats(Js_r)['rms'], jstats(Js_r)['md'], jstats(Js_r)['mx']))
    print('  J^s  stored       : rms=%.3e  median=%.3e  max=%.3e'
          % (jstats(Js_s)['rms'], jstats(Js_s)['md'], jstats(Js_s)['mx']))

    csv_path = os.path.join(args.outdir, 'covariant_js_stats.csv')
    with open(csv_path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['s', 'field', 'rms', 'median', 'max', 'npts'])
        for name, d in (('reconstructed', Js_r), ('stored', Js_s)):
            st = jstats(d)
            w.writerow(['%.4f' % W['sh'][i], name, '%.6e' % st['rms'],
                        '%.6e' % st['md'], '%.6e' % st['mx'], st['n']])

    # ---------------- 作图 ----------------
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.3),
                             gridspec_kw=dict(wspace=0.42))
    items = ((Js_r, 'reconstructed'), (Js_s, 'stored'))
    for ax, (d, name) in zip(axes, items):
        st = jstats(d)
        lim = pu.vlim(d)
        im = pu.panel(ax, u, v, d.T, '%s, s=%.3f\nrms %.2e, max %.2e'
                      % (name, W['sh'][i], st['rms'], st['mx']), lim, uv=True)
        pu.colorbar(fig, ax, im, lim, r'$\mu_0J^s$  [T m$^{-1}$]')
    fig.suptitle(r'$\mu_0J^s=(\partial_uB_v-\partial_vB_u)/\sqrt{g}$ on the u-v plane, '
                 'one field period, 4th-order finite differences', fontsize=9, y=1.02)
    png = pu.save(fig, os.path.join(args.outdir, 'covariant_js_uv.png'))

    print('written: %s' % os.path.relpath(png, HERE))
    print('written: %s' % os.path.relpath(csv_path, HERE))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
