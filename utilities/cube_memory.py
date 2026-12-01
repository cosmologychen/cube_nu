#!/usr/bin/env python3
"""估算 CUBE main.x 的单 image 显式内存；只用 Python 标准库。

默认配置：/home/cbh/cube_nu 的 parameters.f90、Makefile 与新版 kick.f90。
--defaults 输出完整配置，--config 可读取 JSON 对象或对象数组；参数覆盖见 --help。
--format json 给出字节级分项、生命周期和批容量。浏览器版另见 cube_memory.html。
这里是容量估算，不执行 CUBE，不读取检查点文件，不预测运行库或实际 RSS。
"""

# %% 参数与容量口径
import argparse
from dataclasses import asdict, dataclass, replace
import json
import math
from pathlib import Path
import struct
import sys


GIB = 1 << 30
STRATEGIES = ('现有', '优化一', '优化二', '优化三')
CHART_GROUPS = ('粒子与索引', 'PM / PP', 'FFT', 'Green / tf', '其他')


@dataclass(frozen=True)
class Config:
    name: str = ''
    ng: int = 128
    ratio_cs: int = 4
    ratio_sf: tuple = (2, 4, 6, 8)  # 已启用的 PM3 档位，不含 ratio_sf(1) 与未分配档位
    nnt: int = 4
    nns: int = 4
    nteam: int = 4
    nnest: int = 2
    zipx: int = 2  # 正值是压缩字节数；-1/0 为 REAL(4)，-2 为 REAL(8)
    zipv: int = -1
    image_buffer: float = 2.0
    ncb: int = 4
    neutrinos: bool = True
    direct_green: bool = False  # 仅无中微子：使用 Gk，不再复制到 tf
    # 基准构建配置，nn 不作为常规扫描参数。
    nn: int = 2
    ngb: int = 16
    tile_buffer: float = 6.0
    pid_bytes: int = 8
    body_centered_cubic: bool = False
    istep_max: int = 100000
    nmax_redshift: int = 1000
    calculate_pk: int = 2
    read_gks: bool = False
    # 可选负载。按档位提供 subtile 数和 PP 三种计数的每 subtile 上界，见 --help。
    workload: dict = None
    pp_density: float = None  # 情景：每个粗格粒子数相对均匀参考值的倍数，不是上界


@dataclass(frozen=True)
class Array:
    group: int
    name: str
    dims: tuple
    item_bytes: int
    source: str
    copies: int = 1

    @property
    def nbytes(self):
        return self.copies * self.item_bytes * math.prod(self.dims)

    def repeat(self, copies):
        return replace(self, copies=copies * self.copies)


def total(arrays):
    return sum(a.nbytes for a in arrays)


def f32(value):
    return struct.unpack('f', struct.pack('f', value))[0]


def capacity(population, nt, nte, factor):
    # variables.f90: INTEGER(8) 的容量来自默认 REAL 表达式，最后向零截断。
    q = f32(f32(nte) / f32(nt))
    q3 = f32(f32(q * q) * q)
    return int(f32(f32(f32(population) * q3) * f32(factor)))


def particle_word(zip_code):
    return {-2: 8, -1: 4, 0: 4}.get(zip_code, zip_code)


def load_config(values):
    c = Config(**values)
    for name in ('ng', 'ratio_cs', 'nnt', 'nns', 'nteam', 'nnest', 'nn', 'istep_max', 'nmax_redshift'):
        if type(getattr(c, name)) is not int or getattr(c, name) < 1:
            raise ValueError(f'{name} 必须是正整数')
    if not isinstance(c.ratio_sf, (tuple, list)) or not 1 <= len(c.ratio_sf) <= 4:
        raise ValueError('ratio_sf 填 1–4 个启用档位，例如 [2,4,6,8]')
    if any(type(r) is not int or r < 1 for r in c.ratio_sf) or sorted(set(c.ratio_sf)) != list(c.ratio_sf):
        raise ValueError('ratio_sf 的启用档位须为严格递增的正整数')
    # Pencil 要求 nc 为偶数且可被 nn 整除；npen 不要求为偶数。
    nc = c.ng // c.ratio_cs
    if c.ng % (c.ratio_cs * c.nnt * c.nns) or nc % 2 or nc % c.nn:
        raise ValueError('ng 须能被 ratio_cs*nnt*nns 整除，且 nc 必须为偶数并能被固定 nn 整除')
    nt = c.ng // (c.ratio_cs * c.nnt)
    if type(c.ncb) is not int or not 1 <= c.ncb <= nt:
        raise ValueError('ncb 必须在 1..nt 之间')
    if type(c.ngb) is not int or c.ngb < 3 or (c.ng // c.nnt + 2 * c.ngb) % 2:
        raise ValueError('PM2 要求 ngb >= 3 且 ngt 为偶数')
    if any(c.ratio_cs * r < 3 or (c.ng // (c.nnt * c.nns) * r) % 2 for r in c.ratio_sf):
        raise ValueError('PM3 要求每档的 nfb >= 3，且 FFT 网格为偶数')
    for name in ('zipx', 'zipv', 'pid_bytes'):
        is_pid = name == 'pid_bytes'
        codes = (0, 1, 2, 4, 8) if is_pid else (-2, -1, 0, 1, 2, 4)
        if type(getattr(c, name)) is not int or getattr(c, name) not in codes:
            hint = '0 表示不开启' if is_pid else '-2 为 REAL(8)，-1/0 为 REAL(4)，正值为压缩字节数'
            raise ValueError(f'{name} 只接受 {codes}；{hint}')
    for name in ('image_buffer', 'tile_buffer', 'pp_density'):
        value = getattr(c, name)
        if name == 'pp_density' and value is None:
            continue
        if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} 必须是有限正数')
    for name in ('body_centered_cubic', 'neutrinos', 'read_gks', 'direct_green'):
        if type(getattr(c, name)) is not bool:
            raise ValueError(f'{name} 必须是布尔值')
    if type(c.calculate_pk) is not int or c.calculate_pk not in (-1, 0, 1, 2):
        raise ValueError('calculate_pk 必须为 -1、0、1 或 2')
    if c.direct_green and c.neutrinos:
        raise ValueError('direct_green 只用于关闭中微子的场景')
    if not isinstance(c.name, str):
        raise ValueError('name 必须是字符串')
    return replace(c, ratio_sf=tuple(c.ratio_sf))


def workload(c, ns3, ntt, npmax):
    supplied = c.workload
    if supplied is not None:
        if not isinstance(supplied, dict) or set(supplied) - {str(r) for r in c.ratio_sf}:
            raise ValueError('workload 的键必须是启用的 r_sf（JSON 字符串）')
    result = {}
    for r in c.ratio_sf:
        if supplied is None:
            row = {'tasks': ns3}  # 没有 napm：各档为独立上界，不表示同时有这么多任务
        else:
            row = supplied.get(str(r), {'tasks': 0})
        if not isinstance(row, dict) or set(row) not in ({'tasks'}, {'tasks', 'scanned', 'physical', 'extended'}):
            raise ValueError(f'档位 {r}：提供 tasks，或同时提供 scanned、physical、extended')
        if any(type(v) is not int or v < 0 for v in row.values()):
            raise ValueError(f'档位 {r}：计数必须是非负整数')
        tasks = row['tasks']
        if 'scanned' in row:
            counts = (row['scanned'], row['physical'], row['extended'])
            kind = '输入上界'
        elif not tasks:
            counts, kind = (0, 0, 0), '无任务'
        elif c.pp_density is not None:
            per_cell = c.ratio_cs**3 * (1 + c.body_centered_cubic) * c.pp_density
            counts = (math.ceil(per_cell * (ntt + 2)**3),
                      math.ceil(per_cell * ntt**3),
                      math.ceil(per_cell * (ntt + 2 / r)**3))
            kind = '密度情景，非上界'
        else:
            counts, kind = None, '未知'
        if counts is not None:
            n, p, e = counts
            if not 0 <= p <= e <= n <= npmax or (tasks == 0 and n != 0):
                raise ValueError(f'档位 {r}：要求 0 <= physical <= extended <= scanned <= np_image_max，无任务时须全零')
        result[r] = (tasks, counts, kind)
    if supplied is not None and sum(row[0] for row in result.values()) != ns3:
        raise ValueError(f'workload 的 tasks 总数必须等于 subtile 数 {ns3}')
    return result


def snapshot(name, arrays, moment='运行'):
    sizes = dict.fromkeys(CHART_GROUPS, 0)
    for a in arrays:
        sizes[CHART_GROUPS[a.group]] += a.nbytes
    size = sum(sizes.values())
    return {'stage': name, 'period': moment, 'bytes': size, 'gib': size / GIB,
            'groups': sizes, 'percent': {k: v * 100 / size if size else 0 for k, v in sizes.items()},
            'arrays': [dict(asdict(a), group=CHART_GROUPS[a.group], bytes=a.nbytes) for a in arrays]}


def pencil(n, nn, power=False):
    src = 'neutrinos/pencil_fft_global.f90' if power else 'pencil_fft.f90'
    pen = n // nn
    z, h, w = n * nn, n // 2, n // 2 + 1
    resident = [Array(2, 'rho1k_global' if power else 'rho1_copy / rho1k', (h, n, n) if power else (n, n, n),
                      8 if power else 4, f'{src}:301–304' if power else f'{src}:9–19'),
                Array(2, 'cxyz_global' if power else 'rxyz / cxyz', (z // 2 + 1, n, pen), 8, src),
                Array(2, 'cyyxz', (n, nn, w, pen), 8, src),
                Array(2, 'czzzxy', (pen, nn, nn, w, pen), 8, src)]
    transfers = []
    stages = [('c2x', (h, n, nn), (h, n)), ('x2y', (n, w, nn), (n, w)),
              ('y2z', (pen, pen, nn, nn), (pen, pen))]
    if not power:  # 功率谱只做正变换；基准主程序做正、逆变换。
        stages += [('z2y', (pen, pen, nn, nn), (pen, pen)), ('y2x', (w, n, nn), (w, n))]
    for stage, send, receive in stages:
        resident.append(Array(2, f'{stage}.recv_block (SAVE)', receive, 8, src))
        transfers.append((stage, Array(2, f'{stage}.ctransfer', send, 8, src)))
    if not power:
        transfers.append(('x2c', Array(2, 'x2c.rtransfer', (n, n, nn), 4, f'{src}:296–313')))
    return resident, transfers


def pp_arrays(ntt, r, counts):
    """新版 PP 三次重排扫描中，第一次释放前的同时分配量；计算阶段是其子集。"""
    if counts is None or counts[0] == 0:
        return []
    scanned, phys, extended = counts
    g, p, e = ntt * r + 2, max(1, phys), max(1, extended)
    specs = [('cell_start/count/offset', (g, g, g), 4, 3), ('p_cell', (3, scanned), 4, 1),
             ('xf_tmp', (3, scanned), 4, 1), ('ip_tmp', (scanned,), 8, 1),
             ('active_ijk', (3, p), 4, 1), ('active_ext_ijk', (3, e), 4, 1),
             ('xf / af', (3, e), 4, 2), ('ip_local', (p,), 8, 1)]
    return [Array(1, name, dims, word, '/home/cbh/cube_nu/kick.f90:394–513', copies)
            for name, dims, word, copies in specs]


def concurrent(by_r, demand, limit):
    """有档位计数时取可能同时在途的最重一组，不假装还原动态调度。"""
    for r in sorted(by_r, key=lambda r: demand[r], reverse=True):
        count = min(limit, by_r[r][0])
        if count:
            yield r, count
        limit -= count
        if not limit:
            break


# %% 主程序阶段、共享块和估算结果
class Model:
    def __init__(self, c):
        self.c = c
        ng, nn, nnt = c.ng, c.nn, c.nnt
        nc = self.nc = ng // c.ratio_cs
        nt = nc // nnt
        ntt = self.ntt = nt // c.nns
        ngp = self.ngp = ng // nnt
        nte, ngt = nt + 2 * c.ncb, ngp + 2 * c.ngb
        self.ngt, self.nt, self.nte = ngt, nt, nte
        self.tiles, self.subtiles = nnt**3, (nnt * c.nns)**3
        self.teams2, self.teams3 = min(c.nteam, self.tiles), min(c.nteam, self.subtiles)
        self.nfp = {r: ngp // c.nns * r for r in c.ratio_sf}
        self.nft = {r: self.nfp[r] + 2 * c.ratio_cs * r for r in c.ratio_sf}
        np = ng**3 * (1 + c.body_centered_cubic)
        self.npmax = capacity(np, nt, nte, c.image_buffer)
        self.ntmax = capacity(np // self.tiles, nt, nte, c.tile_buffer)
        if self.npmax < np or self.ntmax < np // self.tiles:
            raise ValueError('粒子容量小于均匀初始分布下的物理粒子数')
        self.loads = workload(c, self.subtiles, ntt, self.npmax)
        self.pp = {r: pp_arrays(ntt, r, row[1]) for r, row in self.loads.items()}
        self.particle = [Array(0, name, (dim, cap), size, 'particle_initialization.f90:47–54')
                         for key, dim, size in [('xp', 3, particle_word(c.zipx)),
                                                ('vp', 3, particle_word(c.zipv)), ('pid', 1, c.pid_bytes)]
                         if size for name, cap in [(key, self.npmax), (key + '_new', self.ntmax)]]
        self.particle.append(Array(0, 'rhoc', (nte, nte, nte, self.tiles), 4, 'particle_initialization.f90:50'))
        self.index = [Array(0, 'idx_b_l / idx_b_r', (nte, nte, self.tiles), 8, 'variables.f90:91', 2),
                      Array(0, 'ppl0/pplr/pprl/ppr0/ppl/ppr', (nt, nt, self.tiles), 8, 'variables.f90:92', 6)]
        self.exchange = Array(0, 'buffer_np: sbuf (逐方向)', (c.ncb, nte, nte, nnt, nnt), 4, 'buffer_grid.f90:21–85')
        self.exchange_saved = [replace(self.exchange, name='buffer_np: rbuf_x/y/z (SAVE)', copies=3),
                               Array(0, 'buffer_xvp: myzl/myzr, mzl/mzr, ml/mr (SAVE)',
                                     ((nt*nt + nte + 1) * nnt**2,), 8, 'buffer_particle.f90:33–38', 2)]
        e = nt + 4 * c.ncb
        self.drift = [Array(0, 'rhoce / rholocal', (e, e, e), 4, 'drift.f90:19–20', 2),
                      Array(0, 'idx_ex_r', (e, e), 8, 'drift.f90:7'),
                      Array(0, 'pp_l/pp_r/ppe_l/ppe_r', (nt, nt), 8, 'drift.f90:10', 4)]
        self.fft, self.transfers = pencil(nc, nn)
        self.rho1 = Array(1, 'rho1', (nc, nc, nc), 4, 'pencil_fft.f90:9')
        self.phi = Array(1, 'phi (含 buffer)', (nc+6, nc+6, nc+6), 4, 'particle_mesh.f90:136–142')
        self.phi_exchange = [Array(2, '势场 send1/2 + recv1/2', (3, nc+6, nc+6), 4,
                                   'variables.f90:115–174', 4)] if nn > 1 else []
        self.deposit1 = Array(1, 'rho_ex', (nt+4, nt+4, nt+4), 4, 'particle_mesh.f90:16–110')
        self.field2 = self.field('rho2 / rho2k', ngt)
        self.field3 = {r: self.field(f'PM3 r={r}: rho3 / rho3k', self.nft[r]) for r in c.ratio_sf}
        self.spectra = [(1, (nc*nn//2+1, nc, nc//nn)), (2, (ngt//2+1, ngt, ngt))]
        self.spectra += [(f'3/r={r}', (m//2+1, m, m)) for r, m in self.nft.items()]
        self.kernels = [Array(3, f'Gk{layer}', dims, 4, 'initialize.f90:211–216') for layer, dims in self.spectra]
        self.tf = [Array(3, f'tf{layer}', dims, 4, 'variables.f90:21–22') for layer, dims in self.spectra]
        # k_smooth >= ng_global*pi/box，且 ng 是 nc 的整数倍，因此 min 后 nfg=ng。
        bins = self.bins = int((ng * nn // 2) * f32(math.sqrt(3.0))) + 22
        steps = c.istep_max
        self.other = [Array(4, 'tcat / tictoc / tps', (100 * 10001 + 202 + 500,), 4, 'parameters.f90:149–153'),
                      Array(4, '红移表', (c.nmax_redshift,), 4, 'parameters.f90:144–159', 3),
                      Array(4, 'a_step / tau_step', (steps+1,), 4, 'variables.f90:18; timestep.f90:103–104', 2),
                      # 这三个谱表在 initialize 中无条件清零，关闭中微子也不自动省掉。
                      Array(4, 'sPk_step', (bins, steps+1), 4, 'initialize.f90:108; variables.f90:14'),
                      Array(4, 'Pk_cb_check / Pk_nu_check', (bins, c.nmax_redshift), 4,
                            'initialize.f90:109–110; variables.f90:14', 2)]
        if c.neutrinos:
            self.other += [Array(4, 'sf_step', (steps+1,), 4, 'variables.f90:18'),
                           Array(4, '中微子谱 / k / xi 表', (14*bins + 12*(bins+1),), 4,
                                 'variables.f90:14–20; neutrinos/cicpower_global.f90:12'),
                           Array(4, 'k_mnu_2d', (bins, 3), 8, 'variables.f90:16')]

    @staticmethod
    def field(name, n):
        return Array(1, name, (n+2, n, n), 4, 'variables.f90:67–86')

    @staticmethod
    def force(n, source):
        return Array(1, 'force / force_th', (3, n+2, n+2, n+2), 4, source)

    def estimate(self, strategy, store, direct_green):
        c = self.c
        partial = any(row[0] and row[1] is None for row in self.loads.values())
        pm1_force = [self.force(self.nc, 'particle_mesh.f90:140')] if store else []
        pm1_stages = [('PM1 沉积', [self.deposit1], []),
                      *[(f'PM1 FFT {name}', [], [array]) for name, array in self.transfers],
                      ('PM1 势场 buffer', [self.phi], self.phi_exchange),
                      ('PM1 差分 / 插值', [self.phi, *pm1_force], [])]
        work2 = [Array(1, 'rho_th', (self.ngt+2,)*3, 4, 'kick.f90:59–63')]
        if store:
            work2.append(self.force(self.ngp, 'kick.f90:60'))
        work3 = {r: [Array(1, f'PM3 r={r}: rho_th', (m+2,)*3, 4, 'kick.f90:220–234')]
                 + ([self.force(self.nfp[r], 'kick.f90:221')] if store else []) for r, m in self.nft.items()}
        d2 = total([self.field2, *work2])
        d3 = {r: total([self.field3[r], *work]) for r, work in work3.items()}
        pp_demand = {r: total(work) for r, work in self.pp.items()}
        # 基准档位同时常驻；动态临时数组只加最多同时在途的任务。
        pm2_fields = [self.field2.repeat(c.nteam)]
        pm3_fields = [a.repeat(c.nteam) for a in self.field3.values()]
        heaviest_pm3 = list(concurrent(self.loads, {r: total(a) for r, a in work3.items()}, self.teams3))
        pm3_scratch = [a.repeat(k) for r, k in heaviest_pm3 for a in work3[r]]
        ref = (self.rho1.nbytes + max(total(a) for _, a, _ in pm1_stages),
               total(pm2_fields) + self.teams2 * total(work2),
               total(pm3_fields + pm3_scratch))
        pool_bytes = (0, max(ref), max(ref[:2]), ref[0])[strategy]
        if strategy:
            # 方案假定共享块支持 rho1 / phi 所需的 Coarray 视图，并为不同 FFT 槽位正确绑定 plan。
            fields = [Array(1, 'PM / PP 共享块', (pool_bytes,), 1, '方案估计：按本力场模式定容')]
        else:
            fields = [self.rho1, *pm2_fields, *pm3_fields]
        used = {r: self.loads[r][0] for r in c.ratio_sf}
        batches = []
        bad = []

        def batch(stage, r, count, need, limit, pool=None):
            fit = None if need is None or pool is None or need == 0 else pool // need
            parallel = (0 if count == 0 or need == 0 else
                        None if need is None else min(limit, count, limit if fit is None else fit))
            if count and parallel == 0 and need:
                bad.append(stage if r is None else f'{stage} r={r}')
            batches.append(dict(stage=stage, ratio_sf=r, tasks=count, bytes_per_task=need,
                                pool_slots=fit, concurrent=parallel))
            return parallel

        batch('PM2', None, self.tiles, d2, self.teams2, pool_bytes if strategy else None)
        for r in c.ratio_sf:
            # 优化一保留异档并行，不按这一列推断不同 r 的总并发；优化二/三为同档批。
            batch('PM3', r, used[r], d3[r], self.teams3, pool_bytes if strategy else None)
            count = used[r]
            need = None if self.loads[r][1] is None else pp_demand[r]
            batch('PP', r, count, need, self.teams3, pool_bytes if strategy else None)

        base = self.index + self.exchange_saved + self.fft + self.other + fields
        init_kernel = self.kernels + ([] if direct_green else self.tf)
        run_kernel = self.kernels if direct_green else self.kernels + self.tf if c.neutrinos else self.tf
        run = base + run_kernel + self.particle
        init = [snapshot('初始化 Green / tf', base + init_kernel + ([] if c.read_gks else
                         [Array(3, 'Green fftspace', (max(self.nc*c.nn, self.ngt, *self.nft.values()),),
                                8, 'Green/Green.f90:8')]), '初始化'),
                snapshot('初始化 FFT plan', base + run_kernel, '初始化'),
                snapshot('读取粒子与检查点', run, '初始化'),
                snapshot('初始网格 buffer', run + [self.exchange], '初始化')]
        phases = [snapshot('漂移', run + self.drift), snapshot('网格 buffer', run + [self.exchange]),
                  snapshot('粒子 buffer / 检查点', run)]
        stats = Array(4, 'ptotal / ttotal', (self.subtiles,), 8, 'kick.f90:206 / 283', 2)
        kick = [Array(4, 'isort / ires / npc_max', (self.subtiles,), 4, 'kick.f90:13–17', 3)]
        # kick 的局部排序/密度统计数组也与 PM1 各子阶段同时存在。
        phases.extend(snapshot(name, run + kick + extra + ([] if strategy else block))
                      for name, block, extra in pm1_stages)
        if not strategy and store:
            phases.append(snapshot('PM1 f2max', run + kick + pm1_force))
        phases.append(snapshot('PM2', run + kick + [replace(stats, dims=(self.tiles,))]
                               + ([] if strategy else [a.repeat(self.teams2) for a in work2])))
        if strategy:
            phases += [snapshot('PM3', run + kick + [stats]), snapshot('PP', run + kick + [stats])]
        else:
            phases.append(snapshot('PM3', run + kick + [stats] + pm3_scratch))
            combined = [replace(a.repeat(k), name=f'r={r}: {a.name}')
                        for r, k in concurrent(self.loads, pp_demand, self.teams3) for a in self.pp[r]]
            phases.append(snapshot('PP（已知部分）' if partial else 'PP 重排', run + kick + [stats] + combined))
        if c.neutrinos:
            bins = self.bins
            nu_tmp = [Array(4, 'get_tf_cb2matter: sqrt_pk / Lx', (bins, 3), 4,
                            'neutrinos/power_nu.f90:353–354', 8)]
            phases.append(snapshot('中微子更新', run + kick + nu_tmp))
            if c.calculate_pk > 0:
                n = c.ng
                fg, trans = pencil(n, c.nn, power=True)
                rho = Array(2, 'rho1_global', (n,n,n), 4, 'neutrinos/cicpower_global.f90:208')
                grid = Array(2, 'rho_grid', (n+2,)*3, 4, 'neutrinos/cicpower_global.f90:208–330')
                faces = Array(2, '功率谱 buffer: rbuf_x/y/z + sbuf', (n+2,n+2), 4,
                              'neutrinos/cicpower_global.f90:278–321', 4)
                power_layouts = [('功率谱沉积', [rho, grid, faces])]
                power_layouts += [(f'功率谱 FFT {name}', [rho, *fg, array]) for name, array in trans]
                for name, arrays in power_layouts:
                    phases.append(snapshot(name, run + kick + nu_tmp + arrays))
                    init.append(snapshot('启动' + name, run + arrays, '初始化'))
        ipk = max(init, key=lambda row: row['bytes'])
        rpk = max(phases, key=lambda row: row['bytes'])
        peak = max((ipk, rpk), key=lambda row: row['bytes'])
        status = ('不可行' if any(not stage.startswith('PP ') for stage in bad) else
                  'PP 超过所给预算' if bad else 'PP 待判定' if partial else
                  '按情景可放下' if any(row[2] == '密度情景，非上界' for row in self.loads.values()) else '按输入估算')
        return dict(strategy=STRATEGIES[strategy], store_force=store, pool_bytes=pool_bytes,
                    sizing_bytes=dict(zip(('PM1','PM2','PM3'), ref)), status=status,
                    blocked=bad, pp_complete=not partial, batches=batches, initialization_peak=ipk,
                    run_peak=rpk, peak=peak, stages=init + phases,
                    kind='源码估算' if not strategy and store and not direct_green else '方案估算')


def evaluate(c):
    model = Model(c)
    reference = model.estimate(0, True, False)
    results = [model.estimate(strategy, store, c.direct_green) for store in (True, False) for strategy in range(4)]
    for row in results:
        # 未知 PP 时不声称完整节省；不可行的方案也不计算节省。
        for key in ('peak', 'initialization_peak', 'run_peak'):
            base, value = reference[key]['bytes'], row[key]['bytes']
            known = key == 'initialization_peak' or row['pp_complete']
            row[key + '_saving_percent'] = (base - value) * 100 / base if known and not row['blocked'] else None
    return dict(config=dict(asdict(c), ncore=c.nteam*c.nnest),
                derived=dict(nc=model.nc, nt=model.nt, ntt=model.ntt, ngt=model.ngt,
                             nfp=model.nfp, nft=model.nft, np_image_max=model.npmax, np_tile_max=model.ntmax),
                workload={r: dict(tasks=tasks, pp_counts=counts, kind=kind) for r,(tasks,counts,kind) in model.loads.items()},
                workload_counts_are_independent_bounds=c.workload is None,
                reference_peak_bytes=reference['peak']['bytes'], results=results,
                limitations=[
                    '显式数组容量估计，不是 RSS；不含 FFT 库内部、CAF/MPI/OMP、I/O runtime、编译器隐式数组临时量、线程栈和分配器对齐。',
                    '排除正常路径未使用的调试数组 rho0、rho_std、rho_fin、speed*；sPk_step/Pk_*_check 无条件初始化，关闭中微子也计入。',
                    'ncore=nteam*nnest；rho_th/force_th 每个外层 team 一份，不能再乘 nnest。',
                    '共享块假设固定在初始化分配、按力场模式重定容，PM1/2/3/PP 顺序覆盖；PM1 的 rho1/phi 需要可用的 Coarray 视图，FFT 通信缓冲不进入池。',
                    '共享块只计一次；同一时刻相加。优化一 PM3 可混合档位，批容量列指同档容量；PP 亦按同档槽位报容量。',
                    '未输入档位任务数时取各档独立可达 nteam 的保守并发；已输入时按任务数取最重组合，不等同于动态调度实测。',
                    '粒子容量按默认 REAL 的单精度运算估计；临界截断可因 Fortran 编译优化略有差异。',
                    '基准 nfg=ng；启用中微子且 calculate_pk>0 时包含主程序可能触发的功率谱阶段。',
                    'PP 的 pp_counts 顺序为 scanned/physical/extended。缺少输入时仅报已知峰值；密度情景不是实测或上界。',
                    '关闭力网格不会改变 PP 的 af，也不证明粒子扫描得到的 f2max 与全物理网格最大值相同。'])


# %% 显示与命令行
def label(report):
    c = report['config']
    return c['name'] or f"ng={c['ng']} · team={c['nteam']}×{c['nnest']} · 中微子{'开' if c['neutrinos'] else '关'}"


def batch_text(row):
    def tasks(b):
        v = b['concurrent']
        return '?' if v is None else str(v)

    p2 = tasks(row['batches'][0])
    parts = []
    for stage in ('PM3', 'PP'):
        slots = '/'.join(tasks(b) for b in row['batches'] if b['stage'] == stage)
        parts.append(f'{stage} {slots}')
    return f"共享块 {row['pool_bytes']/(1 << 20):.1f} MiB · 并发 PM2 {p2}；" + '；'.join(parts)


def render_text(reports):
    lines = ['CUBE 单 image 显式内存估计（GiB/image，不是实测 RSS）']
    for report in reports:
        c, d = report['config'], report['derived']
        lines += ['', f'{label(report)} · ncore={c["ncore"]} · ratio_cs={c["ratio_cs"]} · r_sf={c["ratio_sf"]}',
                  f'粒子容量：image={d["np_image_max"]:,} / tile={d["np_tile_max"]:,}',
                  '策略     力场   初始化峰值  运行峰值    全程峰值  阶段 / 状态']
        for r in report['results']:
            pk = r['peak']
            saving = r['peak_saving_percent']
            gain = '' if saving is None else f' · 节省 {saving:.1f}%'
            blocked = '' if not r['blocked'] else ' · 放不下 ' + ', '.join(r['blocked'])
            split = ' / '.join(f'{k} {v:.1f}%' for k,v in pk['percent'].items() if v)
            lines += [f'{r["strategy"]}    {"存" if r["store_force"] else "不存"}     '
                      f'{r["initialization_peak"]["gib"]:10.3f} {r["run_peak"]["gib"]:10.3f} {pk["gib"]:11.3f}'
                      f'  {pk["stage"]} / {r["status"]}{gain}{blocked}',
                      f'  {split}', '  ' + batch_text(r)]
        if not report['results'][0]['pp_complete']:
            lines.append('注：未提供 PP 粒子数；运行/全程仅显示已知部分，不是完整峰值。')
        lines.append('并发各列按 r_sf 顺序；? 表示未知。逐数组明细请用 --format json。')
    return '\n'.join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
例：
  %(prog)s --ng 512 --nns 8 --neutrinos off --pp-density 4
  %(prog)s --ng 128 512
  %(prog)s --config cases.json --format json
workload 示例（默认共 4096 个 subtile；没出现的档位表示无任务）：
  {"workload":{"2":{"tasks":4096,"scanned":1200,"physical":500,"extended":650}}}
三个粒子数是同档单 subtile 上界，不是该档总粒子数。只填 tasks 也可以；
没有粒子数时 PP 待判定，也可显式给 --pp-density 做情景计算（不是上界）。''')
    parser.add_argument('--config', type=Path, help='JSON 配置对象或对象数组（从 --defaults 导出）；- 读标准输入')
    parser.add_argument('--defaults', action='store_true', help='输出默认 JSON 配置并退出')
    parser.add_argument('--format', choices=('text','json'), default='text')
    parser.add_argument('--ng', nargs='+', type=int, help='单 image 单边网格，可列出多个值扫描')
    parser.add_argument('--ratio-sf', nargs='+', type=int, help='实际启用的 PM3 档位；例如 2 4 6 8')
    for name in ('ratio_cs','nnt','nns','nteam','nnest','ncb'):
        parser.add_argument('--' + name.replace('_','-'), type=int)
    for name in ('zipx', 'zipv'):
        parser.add_argument('--' + name, type=int, help='-2：REAL(8)；-1/0：REAL(4)；正值：压缩字节数')
    parser.add_argument('--image-buffer', type=float)
    parser.add_argument('--pp-density', type=float, help='PP 局部密度情景，相对均匀粗格粒子数的倍率')
    parser.add_argument('--neutrinos', choices=('on','off'))
    parser.add_argument('--direct-green', action='store_true', default=None, help='无中微子：直接使用 Gk，省掉 tf 副本')
    args = parser.parse_args(argv)
    if args.defaults:
        print(json.dumps(asdict(Config()), ensure_ascii=False, indent=2))
        return
    try:
        configs = (json.load(sys.stdin) if args.config == Path('-') else
                   json.loads(args.config.read_text(encoding='utf-8')) if args.config else [{}])
        if isinstance(configs, dict):
            configs = [configs]
        if not isinstance(configs, list) or not configs or not all(isinstance(c, dict) for c in configs):
            raise ValueError('配置必须是 JSON 对象或非空对象数组')
        overrides = {k:v for k,v in vars(args).items() if k in Config.__dataclass_fields__ and v is not None and k != 'ng'}
        if args.neutrinos is not None:
            overrides['neutrinos'] = args.neutrinos == 'on'
        configs = [load_config({**c, **overrides, **({'ng': ng} if ng is not None else {})})
                   for c in configs for ng in (args.ng or [None])]
        reports = [evaluate(c) for c in configs]
        if args.format == 'json':
            print(json.dumps(reports, ensure_ascii=False, indent=2))
        else:
            print(render_text(reports))
    except (ValueError, OverflowError, TypeError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
