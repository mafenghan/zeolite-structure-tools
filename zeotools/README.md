# zeotools

> 中文在前，英文在后（English version below）。

一个扁平的、numpy 风格的沸石结构工具包。它把以下代码整合成一个可导入的包：

| 来源 | 提供的能力 |
| --- | --- |
| `zeolite-structure-tools`（mafenghan, GitHub） | 带电荷的 `.arc` 读写、分子模版、吸附质放置、PBC 几何工具 |
| `Tring_symmetry.py` / `0-getTring.py` | spglib 对称性、T 位点 `getTring` 环搜索 |
| `TilingUnits.py` | 强环、自然平铺、SBU/CBU 分类 |
| `StructIO.py` | 多格式读取（arc/car/POSCAR/XDATCAR/cif/mol2/mol/TrainStr） |
| `PoreGeometry.py` | 内置网格孔隙几何 |
| `zeopp.py` | Zeo++ `network` 二进制封装（已内置） |
| `zeolite-ring-table` | 窗环表、IZA 特征环孔径 |
| 新增：`zeotools.topology` | 骨架类型识别（指纹级联） |

每个功能都有可运行示例的完整手册：[USAGE.md](USAGE.md)（中文在上、英文在下）。

## 快速开始

```python
import zeotools as zt

st = zt.read('ABW.arc')            # 任意支持格式，只读取一次
st.arc.head()                      # type/number/x/y/z/charge
st.abc, st.en

st2 = zt.read('traj/XDATCAR', frame=3)

# --- 拓扑识别：直接对 Structure 操作 -------------------------------------
res = st.identify()                # zt.identify(st) 也支持
print(res['code'], res['confidence'], res['candidates'])
print(zt.report(res))
fp = st.fingerprint()

# --- 环、对称性、平铺、窗环 -----------------------------------------------
prim, info = st.primitive()                 # spglib 平移，仅骨架
ds, sites, note = prim.inequivalent_T_sites()
sizes, complete = prim.ring_sizes(sites[0]['rep'])
tiles = st.tiling()                         # 平铺 / CBU / SBU
windows = st.window_rings(sizes=(4, 6, 8))  # 强窗环 + O 平面孔径

# --- 孔隙几何 -------------------------------------------------------------
zt.pore_diameters(st)                       # Zeo++ -res -> Di/Df/Dif
st.zeopp(['-res'])                          # 原始 Zeo++ 输出
st.pore(features='res,vol')                 # 内置网格实现

# --- 吸附质 ---------------------------------------------------------------
# 66 个内置模板合并于 data/templates.json：zt.list_templates()；自定义传 template_dir/template_path
host = st.add_proton(int(st.arc.index[st.arc['type'] == 'O'][0]))
random_complex = host.add_molecule('nh3', prefer_heteroatom=False, seed=1)
hetero_complex = host.add_molecule('pyridine',
                                   prefer_heteroatom=True, seed=2)
acid_complex = host.add_molecule('nh3', mode='acid')   # 旧酸位放置
```

## 拓扑识别级联

`zt.identify(structure)` 在**原胞**上计算指纹（spglib 对称性、仅骨架原子、
所有 T 原子统一视为同种——拓扑对称），然后与
`zeotools/data/topology_db.json`（由 233 个 IZA 全硅骨架模型构建）匹配。
原胞化使用 spglib 找到的纯平移子群，但坐标按原样折叠（不做理想化），
因此指纹对输入胞（单胞、扩胞）和原子顺序不变。级联依次比较：

1. 原胞空间群号；
2. 非等价 T 位点数；
3. 原胞内 T 原子数；
4. 环签名多重集——每个非等价 T 的六个邻居对环尺寸
   （"T 位点周围 6 个环是几元环"），对剩余 T 位点逐个比较；
5. 每个 T 的环普查——经过每个非等价 T 的不同 4/6/8 元环数量
   （区分 EAB/ERI 这类堆垛变体）；
6. 仍并列的候选一起报告，按环重叠度排序。

退化或非沸石输入（单原子、纯 O、金刚石、空结构、退化晶胞）不会被强行指认：
返回 `code=None`、`confidence='no_match'`，原因见 `res['notes']`。

重建数据库：

```bash
python -m zeotools db /path/to/iza_arc_files --workers 8
```

## 命令行

```bash
python -m zeotools identify FAU.arc
python -m zeotools fingerprint FAU.arc
python -m zeotools rings FAU.arc
python -m zeotools tiling ABW.arc
python -m zeotools pore LTA.arc --probe 1.2
```

## 注意事项

* `zeotools/bin/zeopp/network.exe` 是 Zeo++ 0.3 的 Windows 二进制
  （zeoplusplus.org，按其自身许可分发），由 `zeotools.zeopp` 使用。
  其他平台请自行编译 Zeo++ 并用 `ZEOPP_NETWORK` 指向 `network` 可执行文件。
* `.arc` 的笛卡尔坐标按 `zt.abc2latt` 的标准晶格取向解释（a 沿 x，
  b 在 xy 面内）。spglib 输出的结构由 `zt.symmetry.cell_to_structure`
  重新表达为该取向。

---
---

# zeotools (English)

Zeolite structure toolkit with a flat, numpy-style API. It integrates the
following code bases into one importable package:

| source | what it brings |
| --- | --- |
| `zeolite-structure-tools` (mafenghan, GitHub) | `.arc` I/O with charges, molecule templates, adsorbate placement, PBC geometry helpers |
| `Tring_symmetry.py` / `0-getTring.py` | spglib symmetry, `getTring` ring search around T sites |
| `TilingUnits.py` | strong rings, natural tiles, SBU/CBU classification |
| `StructIO.py` | multi-format reader (arc/car/POSCAR/XDATCAR/cif/mol2/mol/TrainStr) |
| `PoreGeometry.py` | built-in grid-based pore geometry |
| `zeopp.py` | wrapper around the Zeo++ `network` binary (bundled) |
| `zeolite-ring-table` | window-ring tables, IZA essential-ring apertures |
| new: `zeotools.topology` | framework-type identification (fingerprint cascade) |

Full manual with a runnable example for every feature: [USAGE.md](USAGE.md)
(Chinese first, English below).

## Quick start

```python
import zeotools as zt

st = zt.read('ABW.arc')            # any supported format; read once
st.arc.head()                      # type/number/x/y/z/charge
st.abc, st.en

st2 = zt.read('traj/XDATCAR', frame=3)

# --- topology identification directly on the Structure -------------------
res = st.identify()                # zt.identify(st) also works
print(res['code'], res['confidence'], res['candidates'])
print(zt.report(res))
fp = st.fingerprint()

# --- rings, symmetry, tiling, window rings -------------------------------
prim, info = st.primitive()                 # spglib translations, framework only
ds, sites, note = prim.inequivalent_T_sites()
sizes, complete = prim.ring_sizes(sites[0]['rep'])
tiles = st.tiling()                         # tiles / CBUs / SBUs
windows = st.window_rings(sizes=(4, 6, 8))  # strong window rings + apertures

# --- pore geometry -------------------------------------------------------
zt.pore_diameters(st)                       # Zeo++ -res -> Di/Df/Dif
st.zeopp(['-res'])                          # raw Zeo++ outputs
st.pore(features='res,vol')                 # built-in grid implementation

# --- adsorbates ----------------------------------------------------------
# 66 built-in templates in data/templates.json: zt.list_templates(); custom: template_dir/path.
host = st.add_proton(int(st.arc.index[st.arc['type'] == 'O'][0]))
random_complex = host.add_molecule('nh3', prefer_heteroatom=False, seed=1)
hetero_complex = host.add_molecule('pyridine',
                                   prefer_heteroatom=True, seed=2)
acid_complex = host.add_molecule('nh3', mode='acid')   # legacy acid-site mode
```

## Topology identification cascade

`zt.identify(structure)` computes a fingerprint on the **primitive cell**
(spglib symmetry, framework atoms only, all T atoms unified — the
topological symmetry) and matches it against
`zeotools/data/topology_db.json` (built from the 233 IZA all-silica
framework models).  The reduction to the primitive cell uses the pure
translation subgroup found by spglib but folds the original coordinates
as-is (no idealization), so the fingerprint is invariant to the input
cell (unit cell, supercell) and to atom ordering.  The cascade compares:

1. space-group number of the primitive cell,
2. number of inequivalent T sites,
3. number of T atoms in the primitive cell,
4. the multiset of ring signatures — per inequivalent T, the six
   neighbour-pair ring sizes ("how many-membered are the 6 rings around
   a T site"), site by site for the remaining T sites,
5. the per-T ring census — how many distinct 4-/6-/8-rings run through
   each inequivalent T (separates stacking variants such as EAB vs ERI),
6. anything still tied is reported together, ranked by ring overlap.

Degenerate or non-zeolite inputs (single atom, pure O, diamond, empty structure,
degenerate cell) are not forced onto a code: they return `code=None`,
`confidence='no_match'`, with the reason in `res['notes']`.

Rebuild the database with:

```bash
python -m zeotools db /path/to/iza_arc_files --workers 8
```

## Command line

```bash
python -m zeotools identify FAU.arc
python -m zeotools fingerprint FAU.arc
python -m zeotools rings FAU.arc
python -m zeotools tiling ABW.arc
python -m zeotools pore LTA.arc --probe 1.2
```

## Notes

* `zeotools/bin/zeopp/network.exe` is the Zeo++ 0.3 Windows binary
  (zeoplusplus.org, distributed under its own license); it is used by
  `zeotools.zeopp`. On other platforms, build Zeo++ and point
  `ZEOPP_NETWORK` at the `network` executable.
* `.arc` cartesian coordinates are interpreted in the canonical lattice
  frame of `zt.abc2latt` (a along x, b in the xy plane). Structures coming
  out of spglib are re-expressed in that frame by
  `zt.symmetry.cell_to_structure`.
