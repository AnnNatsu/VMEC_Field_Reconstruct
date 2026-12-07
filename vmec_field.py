"""vmec_field.py — 读取 VMEC ``wout.nc``，提供傅里叶级数与半网格几何量。

从 ``QA_nfp4/divb_study`` 的 ``nc3.py`` / ``wout.py`` / ``series.py`` /
``geometry.py`` 抽出的最小集合，去掉了算例相关的路径；只依赖 numpy
（scipy 可选，仅用于更快的 NetCDF 读取）。

约定
----
* ``u = θ``（极向角），``v = φ``（环向角）；相位取 ``cos|sin(m u − n v)``，
  其中 ``xn`` 已含 ``nfp``，``v`` 是几何环向角（一个场周期为 ``2π/nfp``）。
* 系数数组形状 ``[ns, mn]``；半网格 ``j = 1..ns−1``，``s_j = (j − 1/2)/(ns − 1)``。
* ``√g = R (R_u Z_s − R_s Z_u)``，VMEC 中为负（``signgs = −1``）。

主要接口
--------
``load(path)``            读文件，返回 dict（标量、系数矩阵、网格）
``prepare(W)``            算好半网格 R、Z 系数与 s 步长，挂到 W 上
``cos / sin``             傅里叶级数及其 u、v 导数（解析谱导）
``surface(W, jj, u, v)``  一个半网格面的 R、Z 及其一阶导
"""
import os
import struct
import sys

import numpy as np

DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wout_final.nc')


def safe_stdout():
    """在非 UTF-8 控制台（如 Windows cp1252）下打印含中文的路径时不崩溃。"""
    try:
        sys.stdout.reconfigure(errors='replace')
    except Exception:                       # 旧版 Python 或非 TextIOWrapper
        pass

_TYPES = {1: ('b', 1), 2: ('c', 1), 3: ('h', 2), 4: ('i', 4), 5: ('f', 4), 6: ('d', 8)}


class NCFile:
    """极简 NetCDF-3 classic（CDF-1/CDF-2）读取器，scipy 缺失时的回退。"""

    def __init__(self, path):
        with open(path, 'rb') as fh:
            self.raw = fh.read()
        if self.raw[:3] != b'CDF':
            raise ValueError('%s 不是 NetCDF classic 文件' % path)
        self.version = self.raw[3]
        self._i8 = self.version == 2
        self.p = 4
        self.numrecs = self._i4()

        self.dims = []
        tag, n = self._i4(), self._i4()
        if tag == 10:
            for _ in range(n):
                nm = self._name()
                self.dims.append((nm, self._i4()))
        elif n != 0:
            raise ValueError('维度表格式异常')

        tag, n = self._i4(), self._i4()          # 全局属性（本题用不到，跳过）
        if n:
            self._skip_attrs(n)

        tag, n = self._i4(), self._i4()
        assert tag == 11, '变量表 tag 异常'
        self.vars = []
        for _ in range(n):
            nm = self._name()
            nd = self._i4()
            dimids = [self._i4() for _ in range(nd)]
            tag_att, natt = self._i4(), self._i4()
            if natt:
                self._skip_attrs(natt)
            nctype = self._i4()
            vsize = self._i4()
            begin = self._i8s() if self._i8 else self._i4()
            self.vars.append(dict(name=nm, dimids=dimids, nctype=nctype,
                                  vsize=vsize, begin=begin))

    # ---- 文件游标 ----
    def _i4(self):
        v = struct.unpack_from('>i', self.raw, self.p)[0]
        self.p += 4
        return v

    def _i8s(self):
        v = struct.unpack_from('>q', self.raw, self.p)[0]
        self.p += 8
        return v

    def _name(self):
        n = self._i4()
        s = self.raw[self.p:self.p + n].decode('utf-8', 'replace')
        self.p += n + (-n) % 4
        return s

    def _skip_attrs(self, natt):
        for _ in range(natt):
            self._name()
            nctype = self._i4()
            n = self._i4()
            fmt, size = _TYPES[nctype]
            self.p += n * size + (-n * size) % 4

    def __getitem__(self, name):
        for v in self.vars:
            if v['name'] == name:
                shape = tuple(self.dims[d][1] for d in v['dimids'])
                n = int(np.prod(shape)) if shape else 1
                fmt, size = _TYPES[v['nctype']]
                raw = self.raw[v['begin']:v['begin'] + n * size]
                arr = np.frombuffer(raw, dtype='>' + fmt, count=n)
                if v['nctype'] == 2:
                    return arr.tobytes().decode('utf-8', 'replace')
                caster = {1: np.int8, 3: np.int16, 4: np.int32,
                          5: np.float32}.get(v['nctype'], np.float64)
                return arr.astype(caster).reshape(shape)
        raise KeyError(name)


def _reader(path):
    """返回 ``k -> ndarray`` 的读取函数；优先 scipy，失败则用内置 NCFile。"""
    try:
        from scipy.io import netcdf_file
        fh = netcdf_file(path, 'r', mmap=False)
        fh.variables['ns']                         # 触发一次真实访问
        return lambda k: np.array(fh.variables[k].data, dtype=float)
    except Exception:
        fh = NCFile(path)
        return lambda k: np.asarray(fh[k], dtype=float)


def load(path=DEFAULT):
    """读 wout，返回统一 dict（标量、系数矩阵、网格）。"""
    g = _reader(path)
    ns, nfp = int(g('ns')), int(g('nfp'))
    W = dict(path=path, ns=ns, nfp=nfp)

    W['xm'], W['xn'] = np.ravel(g('xm')), np.ravel(g('xn'))
    W['xmn'], W['xnn'] = np.ravel(g('xm_nyq')), np.ravel(g('xn_nyq'))
    for k, name in (('rmnc', 'rmnc'), ('zmns', 'zmns'), ('lmns', 'lmns'),
                    ('gmnc', 'gmnc'), ('bmnc', 'bmnc'),
                    ('bsupu', 'bsupumnc'), ('bsupv', 'bsupvmnc'),
                    ('bsubu', 'bsubumnc'), ('bsubv', 'bsubvmnc'),
                    ('bsubs', 'bsubsmns')):
        W[k] = g(name)
    W['iotas'], W['phips'] = np.ravel(g('iotas')), np.ravel(g('phips'))
    W['aminor'] = float(g('Aminor_p'))
    W['rmajor'] = float(g('Rmajor_p'))
    W['signgs'] = float(g('signgs'))
    try:
        W['lasym'] = int(g('lasym__logical__'))
    except KeyError:
        W['lasym'] = 0
    if W['lasym'] != 0:
        raise ValueError('本代码只处理 stellarator-symmetric 位形（lasym = 0）')

    W['sf'] = np.arange(ns) / (ns - 1)                 # full mesh
    W['sh'] = (np.arange(1, ns) - 0.5) / (ns - 1)      # half mesh
    W['nh'] = ns - 1
    W['dphi'] = 2.0 * np.pi / nfp                      # 一个场周期
    return W


# ---------------------------------------------------------------- 傅里叶级数
def _trig(u, v, m, n):
    return (np.cos(np.outer(u, m)), np.sin(np.outer(u, m)),
            np.cos(np.outer(v, n)), np.sin(np.outer(v, n)))


def cos(c, m, n, u, v, du=0, dv=0):
    """``f(u,v) = Σ c_k cos(m_k u − n_k v)``，可对 u / v 求一阶导。"""
    Cu, Su, Cv, Sv = _trig(u, v, m, n)
    c = np.asarray(c, dtype=float)
    if du == 0 and dv == 0:
        return (Cu * c) @ Cv.T + (Su * c) @ Sv.T
    if (du, dv) == (1, 0):
        w = c * m
        return -(Su * w) @ Cv.T + (Cu * w) @ Sv.T
    if (du, dv) == (0, 1):
        w = c * n
        return (Su * w) @ Cv.T - (Cu * w) @ Sv.T
    raise ValueError('只支持一阶导 (du, dv) = (0,0)/(1,0)/(0,1)')


def sin(c, m, n, u, v, du=0, dv=0):
    """``f(u,v) = Σ c_k sin(m_k u − n_k v)``，可对 u / v 求一阶导。"""
    Cu, Su, Cv, Sv = _trig(u, v, m, n)
    c = np.asarray(c, dtype=float)
    if du == 0 and dv == 0:
        return (Su * c) @ Cv.T - (Cu * c) @ Sv.T
    if (du, dv) == (1, 0):
        w = c * m
        return (Cu * w) @ Cv.T + (Su * w) @ Sv.T
    if (du, dv) == (0, 1):
        w = c * n
        return -(Cu * w) @ Cv.T - (Su * w) @ Sv.T
    raise ValueError('只支持一阶导 (du, dv) = (0,0)/(1,0)/(0,1)')


# ---------------------------------------------------------------- 半网格几何
def half_coeff(c, m, jj, sf, sh):
    """full-mesh 系数 c[ns, mn] → 半网格面 jj（1..ns−1）。

    偶数 m 取算术平均；奇数 m 按 √s 加权（VMEC 的 to_half 约定）。
    """
    odd = np.mod(m, 2) == 1
    even = 0.5 * (c[jj] + c[jj - 1])
    if jj == 1:
        oddv = np.sqrt(sh[0]) * c[1] / np.sqrt(sf[1])
    else:
        oddv = np.sqrt(sh[jj - 1]) * 0.5 * (c[jj] / np.sqrt(sf[jj])
                                            + c[jj - 1] / np.sqrt(sf[jj - 1]))
    return np.where(odd, oddv, even)


def half_coeff_all(c, m, sf, sh):
    """所有半网格面的系数，返回 ``[nh, mn]``。"""
    return np.stack([half_coeff(c, m, jj, sf, sh) for jj in range(1, len(sf))])


def prepare(W):
    """算好半网格 R、Z 系数与 s 步长，挂到 W 上。"""
    W['cR_half'] = half_coeff_all(W['rmnc'], W['xm'], W['sf'], W['sh'])
    W['cZ_half'] = half_coeff_all(W['zmns'], W['xm'], W['sf'], W['sh'])
    W['ds'] = 1.0 / (W['ns'] - 1)
    return W


def surface(W, jj, u, v):
    """半网格面 jj 上的 ``(R, Z, R_u, R_v, Z_u, Z_v)``。"""
    cR, cZ = W['cR_half'][jj - 1], W['cZ_half'][jj - 1]
    xm, xn = W['xm'], W['xn']
    return (cos(cR, xm, xn, u, v), sin(cZ, xm, xn, u, v),
            cos(cR, xm, xn, u, v, du=1), cos(cR, xm, xn, u, v, dv=1),
            sin(cZ, xm, xn, u, v, du=1), sin(cZ, xm, xn, u, v, dv=1))


def sqrtg(R, Ru, Z, Zu, Rs, Zs):
    """``√g = R (R_u Z_s − R_s Z_u)``（VMEC 中为负）。"""
    return R * (Ru * Zs - Rs * Zu)


if __name__ == '__main__':
    safe_stdout()
    W = prepare(load())
    print('file     :', W['path'])
    print('ns, nfp  :', W['ns'], W['nfp'])
    print('mn, mnq  :', W['xm'].size, W['xmn'].size)
    print('signgs   :', W['signgs'], '  R0 =', W['rmajor'], 'm  a =', W['aminor'], 'm')
    print('s (half) :', W['sh'][0], '...', W['sh'][-1])
