"""contravariant_reconstruct.py — 用展开的逆变分量重构磁场，差分求散度并作图。

重构表达式（报告 §3.2.2，由 Boozer 逆变形式 + VMEC 角约定展开）

.. math::

    B^u = \\frac{\\Phi'}{\\sqrt{g}}\\,(\\iota-\\lambda_v),\\qquad
    B^v = \\frac{\\Phi'}{\\sqrt{g}}\\,(1+\\lambda_u),\\qquad
    B^s = 0

其中 ``Φ' = phips``、``ι = iotas``、``λ = lmns``、``√g = gmnc``，均取半网格面；
``λ_u = Σ m λ_mn cos(m u − n v)``、``λ_v = Σ(−n) λ_mn cos(m u − n v)``。

散度用度规恒等式，u、v 方向都是周期 4 阶中心差分

.. math::

    \\nabla\\cdot B = \\frac{\\partial_u(\\sqrt{g}B^u)+\\partial_v(\\sqrt{g}B^v)}{\\sqrt{g}}

作图
----
``results/contravariant_div_rz.png``  固定 φ 的 R-Z 截面（网格贴磁面）
``results/contravariant_div_uv.png``  固定 s 的 u-v 平面（一个场周期）

两图都与 wout 里存储的逆变分量（``bsupumnc/bsupvmnc``）并排对照：重构场的
散度只到差分截断量级（rms 1e-5 / 2e-8），存储场则明显不为零（rms 1e-2）
——这正是“表示不一致”的量度。

用法
----
    python contravariant_reconstruct.py --wout wout_final.nc
    python contravariant_reconstruct.py --nu 1024 --nv 512 --planes 0.471 0.942

``nu``、``nv`` 同时决定差分截断：残差随步长按 h⁴ 收敛，加密一倍约降 16 倍。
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


def component_fields(W, jj, u, v, which='model'):
    """半网格面 jj 上的 ``(√g, B^u, B^v)``。

    which='model' —— 用展开式重构；which='stored' —— 用 wout 存的系数。
    """
    G = vf.cos(W['gmnc'][jj], W['xmn'], W['xnn'], u, v)
    if which == 'model':
        lam = W['lmns'][jj]
        iot = float(W['iotas'][jj])
        phip = float(W['phips'][jj])
        lam_u = vf.cos(lam * W['xm'], W['xm'], W['xn'], u, v)
        lam_v = vf.cos(-lam * W['xn'], W['xm'], W['xn'], u, v)
        Bu = phip * (iot - lam_v) / G
        Bv = phip * (1.0 + lam_u) / G
    else:
        Bu = vf.cos(W['bsupu'][jj], W['xmn'], W['xnn'], u, v)
        Bv = vf.cos(W['bsupv'][jj], W['xmn'], W['xnn'], u, v)
    return G, Bu, Bv


def div_rz(W, u, phi, which, h):
    """固定 φ 的散度：返回 ``(div[nring, nu], R, Z)``。

    ∂_u 用 u 网格上的 4 阶差分；∂_v 用 φ±h、φ±2h 五个平面上的 4 阶差分。
    """
    n = W['nh']
    du = float(u[1] - u[0])
    G0 = np.empty((n, u.size))
    Fu0 = np.empty((n, u.size))
    Fv = {k: np.empty((n, u.size)) for k in (-2, -1, 0, 1, 2)}
    R = np.empty((n, u.size))
    Z = np.empty((n, u.size))

    for i in range(n):
        jj = i + 1
        for k in (-2, -1, 0, 1, 2):
            G, Bu, Bv = component_fields(W, jj, u, np.array([phi + k * h]), which)
            Fv[k][i] = (G * Bv)[:, 0]
            if k == 0:
                G0[i] = G[:, 0]
                Fu0[i] = (G * Bu)[:, 0]
        sR, sZ = vf.surface(W, jj, u, np.array([phi]))[:2]
        R[i], Z[i] = sR[:, 0], sZ[:, 0]

    dFu = fd4(Fu0, du, axis=1)
    dFv = (Fv[-2] - 8.0 * Fv[-1] + 8.0 * Fv[1] - Fv[2]) / (12.0 * h)
    return (dFu + dFv) / G0, R, Z


def div_uv(W, jj, u, v, which):
    """固定 s 的 u-v 平面散度 ``[nu, nv]``，u、v 都用 4 阶周期差分。"""
    du, dv = float(u[1] - u[0]), float(v[1] - v[0])
    G, Bu, Bv = component_fields(W, jj, u, v, which)
    return (fd4(G * Bu, du, axis=0) + fd4(G * Bv, dv, axis=1)) / G


def stats(a):
    a = np.asarray(a, dtype=float)
    a = a[np.isfinite(a)]
    return dict(rms=float(np.sqrt(np.mean(a ** 2))), mx=float(np.abs(a).max()),
                mn=float(a.min()), n=int(a.size))


def main(argv=None):
    vf.safe_stdout()
    ap = argparse.ArgumentParser(description='逆变分量重构 + 差分散度')
    ap.add_argument('--wout', default=vf.DEFAULT, help='wout.nc 路径')
    ap.add_argument('--nu', type=int, default=512, help='u 网格点数')
    ap.add_argument('--nv', type=int, default=256, help='v 网格点数（一个场周期）')
    ap.add_argument('--planes', type=float, nargs='+', default=[0.471, 0.942],
                    help='R-Z 截面的环向角 φ [rad]')
    ap.add_argument('--s', type=float, default=0.495, help='u-v 图所在的磁面')
    ap.add_argument('--outdir', default=os.path.join(HERE, 'results'))
    args = ap.parse_args(argv)

    W = vf.prepare(vf.load(args.wout))
    os.makedirs(args.outdir, exist_ok=True)
    u = 2.0 * np.pi * np.arange(args.nu) / args.nu
    v = W['dphi'] * np.arange(args.nv) / args.nv
    h = W['dphi'] / 64.0
    i_uv = int(np.argmin([abs(s - args.s) for s in W['sh']]))
    jj_uv = i_uv + 1

    print('wout = %s' % W['path'])
    print('ns = %d, nfp = %d, signgs = %+g, %d half-mesh surfaces'
          % (W['ns'], W['nfp'], W['signgs'], W['nh']))
    print('u-v slice at s = %.4f (half-mesh surface %d)' % (W['sh'][i_uv], jj_uv))

    rows, rz, st_map = [], {}, {}
    for which in ('model', 'stored'):
        for phi in args.planes:
            d, R, Z = div_rz(W, u, phi, which, h)
            st = stats(d)
            rows.append(dict(field=which, where='R-Z phi=%.3f' % phi, **st))
            rz[(which, phi)] = (d, R, Z)
            st_map[(which, phi)] = st
            print('  [%-9s] R-Z  phi=%.3f : rms=%9.3e  max=%9.3e'
                  % (which, phi, st['rms'], st['mx']))
        d = div_uv(W, jj_uv, u, v, which)
        st = stats(d)
        rows.append(dict(field=which, where='u-v s=%.3f' % W['sh'][i_uv], **st))
        rz[(which, 'uv')] = d
        st_map[(which, 'uv')] = st
        print('  [%-9s] u-v  s=%.3f : rms=%9.3e  max=%9.3e'
              % (which, W['sh'][i_uv], st['rms'], st['mx']))

    csv_path = os.path.join(args.outdir, 'contravariant_stats.csv')
    with open(csv_path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['field', 'where', 'rms', 'max', 'min', 'npts'])
        for r in rows:
            w.writerow([r['field'], r['where'], '%.6e' % r['rms'],
                        '%.6e' % r['mx'], '%.6e' % r['mn'], r['n']])

    # ---------------- R-Z 图 ----------------
    import matplotlib.pyplot as plt
    ncol = len(args.planes)
    fig, axes = plt.subplots(2, ncol, figsize=(5.4 * ncol, 9.2),
                             squeeze=False, gridspec_kw=dict(hspace=0.42, wspace=0.45))
    for row, which in enumerate(('model', 'stored')):
        name = 'reconstructed' if which == 'model' else 'stored'
        for col, phi in enumerate(args.planes):
            ax = axes[row, col]
            d, R, Z = rz[(which, phi)]
            st = st_map[(which, phi)]
            X = np.hstack([R, R[:, :1]])
            Y = np.hstack([Z, Z[:, :1]])
            C = np.hstack([d, d[:, :1]])
            lim = pu.vlim(C)
            im = pu.panel(ax, X, Y, C,
                          '%s, ' % name + r'$\varphi$=%.3f' % phi
                          + '\nrms %.1e, max %.1e' % (st['rms'], st['mx']), lim)
            pu.colorbar(fig, ax, im, lim, r'$\nabla\cdot B$  [m$^{-1}$]')
    fig.suptitle(r'$\nabla\cdot B$ by finite differences: reconstructed '
                 r'$B^u,B^v=\Phi\prime(\iota-\lambda_v)/\sqrt{g},\ \Phi\prime(1+\lambda_u)/\sqrt{g}$'
                 ' (top) vs stored (bottom)', fontsize=9)
    png_rz = pu.save(fig, os.path.join(args.outdir, 'contravariant_div_rz.png'))

    # ---------------- u-v 图 ----------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.3),
                             gridspec_kw=dict(wspace=0.42))
    for ax, which in zip(axes, ('model', 'stored')):
        d = rz[(which, 'uv')]
        st = st_map[(which, 'uv')]
        name = 'reconstructed' if which == 'model' else 'stored'
        lim = pu.vlim(d)
        im = pu.panel(ax, u, v, d.T, '%s, s=%.3f\nrms %.1e, max %.1e'
                      % (name, W['sh'][i_uv], st['rms'], st['mx']), lim, uv=True)
        pu.colorbar(fig, ax, im, lim, r'$\nabla\cdot B$  [m$^{-1}$]')
    fig.suptitle(r'$\nabla\cdot B$ on the u-v plane (one field period), '
                 'finite differences in u and v', fontsize=9, y=1.02)
    png_uv = pu.save(fig, os.path.join(args.outdir, 'contravariant_div_uv.png'))

    print('written: %s' % os.path.relpath(png_rz, HERE))
    print('written: %s' % os.path.relpath(png_uv, HERE))
    print('written: %s' % os.path.relpath(csv_path, HERE))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
