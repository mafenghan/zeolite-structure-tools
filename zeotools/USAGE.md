# zeotools 使用手册 / User Manual

一个 numpy 风格的沸石结构工具包：一条 `import`，所有功能都是 `zt.xxx` 一个属性。

> 中文在前，英文在后（English manual below the Chinese one）。

```python
import zeotools as zt
import numpy as np
```

包代码位于仓库根目录下的 `zeotools/`。在仓库根目录运行
（或先 `pip install -e .`）即可导入。下游示例假设 IZA 模型 `.arc`
文件放在你自己指定的目录中，把下面路径换成该目录：

```python
from pathlib import Path
IZA = Path('iza_frameworks')   # 改成你的 IZA .arc 所在文件夹
```

---

## 目录

0. [快速开始](#0-快速开始)
1. [结构容器 `Structure` 与文件读写](#1-结构容器-structure-与文件读写)
2. [晶胞几何与周期表](#2-晶胞几何与周期表)
3. [距离、邻接、超胞与旋转](#3-距离邻接超胞与旋转)
4. [对称性：空间群、原胞、非等价 T 位点](#4-对称性空间群原胞非等价-t-位点)
5. [环分析](#5-环分析)
6. [拓扑识别（IZA 骨架代码）](#6-拓扑识别iza-骨架代码)
7. [孔隙几何：Zeo++ 封装](#7-孔隙几何zeo-封装)
8. [内置孔隙计算（不依赖 Zeo++）](#8-内置孔隙计算不依赖-zeo)
9. [平铺单元 / SBU / CBU（tiling）](#9-平铺单元--sbu--cbutiling)
10. [窗环表（ringtable）](#10-窗环表ringtable)
11. [分子模版与吸附质放置](#11-分子模版与吸附质放置)
12. [并行工具](#12-并行工具)
13. [命令行接口](#13-命令行接口)
14. [基准测试结果](#14-基准测试结果)
15. [功能清单总表](#15-功能清单总表)

---

## 0. 快速开始

```python
import zeotools as zt

st = zt.read('ABW.arc')                 # 任意支持格式 -> Structure
print(st)                               # <Structure O=8 Si=4  a=...>
print(st.arc.head())                    # type/number/x/y/z 每行一个原子

res = st.identify()                     # 识别拓扑结构（等价于 zt.identify(st)）
print(res['code'], res['ambiguous'])    # ABW False
print(zt.report(res))                   # 人类可读的识别报告

sizes, complete = st.ring_sizes(0)      # T 位点（第 0 行）周围的环
print(sizes, complete)                  # [4, 4, 6, 6, 6, 8] True

zt.pore_diameters(st)                   # Zeo++: {'Di': ..., 'Df': ..., 'Dif': ...}
```

所有分析入口既可以写成模块函数，也可以写成 `Structure` 方法；读文件只需要一次：

```python
st.fingerprint()
st.primitive()
st.inequivalent_T_sites()
st.tiling()
st.window_rings()
st.pore()
st.zeopp(['-res'])
st.add_proton(o_row)
st.add_molecule('nh3', prefer_heteroatom=False, seed=1)
st.add_molecule('pyridine', prefer_heteroatom=True, seed=2)
st.write('ABW_out.arc')
```

---

## 1. 结构容器 `Structure` 与文件读写

`zt.read()` 返回 `Structure`，它是所有函数的通用输入。

```python
st = zt.read('ABW.arc')            # 或 zt.read_structure('ABW.arc')
st.arc                             # pandas DataFrame: type/number/x/y/z [, charge]
st.abc                             # [a, b, c, alpha, beta, gamma]（角度制）
st.en                              # 能量（文件里有则读入，否则 None）
st.source_format                   # 'arc' / 'poscar' / 'cif' / ...
st.nframes, st.frame               # 多帧文件（XDATCAR）的帧信息
st.atominfo()                      # -> st（计算元素统计）
st.atomtype, st.atomnumber         # ['O', 'Si'], [8, 4]
st.lattice()                       # 3x3 晶格矩阵（= zt.abc2latt(st.abc)）
st2 = st.copy()                    # 深拷贝
```

分析类方法直接挂在 `Structure` 上，后续功能都围绕同一个对象进行：

```python
st.framework()                     # 仅保留 T + O 骨架
st.identify(); st.fingerprint()    # 拓扑识别
st.primitive()                     # spglib 原胞 -> (Structure, info)
st.inequivalent_T_sites()          # 非等价 T 位点
st.ring_sizes(0)                   # T 位点周围环尺寸
st.shortest_ring_sizes(0)
st.ring_census(0)
st.find_T_rings(0)
st.find_all_rings()
st.tiling()                        # 强环 + 自然平铺 + SBU/CBU
st.window_rings()                  # 强窗环 + 孔径
st.pore()                          # 内置网格孔隙（不是 Zeo++）
st.zeopp(['-res'])                 # 原始 Zeo++ 调用
st.add_proton(o_row)               # Brønsted 酸位
st.add_molecule('nh3', prefer_heteroatom=False, seed=1)
st.add_molecule('pyridine', prefer_heteroatom=True, seed=2)
st.add_molecule('nh3', mode='acid')     # 旧酸位放置
st.add_co()                        # CO 探针放置（仅 Mn/Al/P 中心；纯硅返回 []）
st.supercell(2, 1, 1)              # 标准 2x1x1 重复
st.write('ABW_out.arc')            # 使用原 Structure 的晶胞写文件
```

### 1.1 `zt.read` / `zt.read_structure` —— 多格式读取

支持 `.arc`、`.car`、`POSCAR/CONTCAR`、`XDATCAR`、`.cif`、`.mol2`、`.mol`、
`.TrainStr`/`.str`。多帧文件用 `frame` 选帧：

```python
st = zt.read('traj/XDATCAR', frame=3)      # 第 4 帧
st = zt.read('input.cif')
st = zt.read('POSCAR', fmt='poscar')       # fmt 可强制指定格式
```

读取容错与报错：文本一律按 UTF-8 读取并对非法字节 `errors='replace'`（不再因
个别坏字节崩溃）；`frame` 为负抛 `ValueError`；缺少晶胞/PBC 信息时给出明确报错，
而不是静默返回无周期结构；POSCAR 负缩放因子按"目标体积"解释；CIF 的不确定度后缀
（如 `(4)`）会被剥离；`.mol2` 缺 `@<TRIPOS>MOLECULE` 头时自动扫描到下一个
`@<TRIPOS>` 段。CLI 出错只打印一行 `error: ...`，不再抛完整 Python 堆栈。

### 1.2 `zt.detect_format` / `zt.supported_formats`

```python
lines = open('ABW.arc', encoding='utf-8').read().splitlines()
zt.detect_format('ABW.arc', lines)   # 'arc'
zt.supported_formats()               # dict: {'arc': <reader>, 'car': ..., ...}
list(zt.supported_formats())         # ['arc', 'car', 'poscar', 'xdatcar', 'cif', 'mol2', 'mol', 'trainstr']
```

### 1.3 `zt.write_arc` / `zt.arcformat` / `zt.arcread`

```python
zt.write_arc('abw_out.arc', st)                 # 写 Structure
zt.write_arc('abw_out.arc', st.arc, st.abc)     # 也可写 DataFrame + abc

text = zt.arcformat(st.arc, st.abc, en=0.0)     # arc 文本（字符串）

rd = zt.arcread(lines)                          # 按行解析 arc 文本
rd.arc, rd.abc, rd.en                           # -> DataFrame / 晶胞 / 能量
```

### 1.4 `zt.concat` / `zt.deepcopy` / `zt.replace_atoms`

```python
fe = st.arc
both = zt.concat(fe, fe)                        # 两个原子表纵向拼接
cp = zt.deepcopy(fe)                            # 深拷贝 DataFrame
al = zt.replace_atoms(fe, [0, 1], 'Al')         # 第 0、1 行改为 Al（造酸位）
```

---

## 2. 晶胞几何与周期表

```python
zt.PT.loc['Si']            # 周期表行：number / radius / mass ...
'Si' in zt.T_ELEMENTS      # True —— T 原子集合（Si/Al/P/Ga/Ge/B/...）

latt = zt.abc2latt(st.abc)         # (a,b,c,α,β,γ) -> 3x3 行向量晶格
abc = zt.latt2abc(latt)            # 逆变换
frac = zt.car2dir(latt, st.arc[['x', 'y', 'z']].to_numpy(float))
cart = zt.dir2car(latt, frac)      # 分数坐标 <-> 笛卡尔
```

约定：`cart = frac @ latt`（行向量）；`.arc` 的笛卡尔坐标按 `abc2latt` 的
标准取向解释（a 沿 x，b 在 xy 面内）。

---

## 3. 距离、邻接、超胞与旋转

### 3.1 距离矩阵

```python
O = st.arc[st.arc['type'] == 'O']
T = st.arc[st.arc['type'] == 'Si']
d = zt.distanceMat(O, T)                       # 普通距离, shape (len(O), len(T))
d2 = zt.distance_matrix(O, T)                  # 同上（另一个入口）

latt = zt.abc2latt(st.abc)
dp = zt.distance_matrix_pbc(T, O, latt)        # PBC 最小镜像距离, shape (len(T), len(O))
dp = zt.distance_matrix_pbc(T, O, latt, coords='cart')  # 指定坐标类型
```

### 3.2 `zt.find_neighbors` —— 取邻居

注意语义：`find_neighbors(distances, i, cutoff)` 返回**第 i 列**对应的原子
在**行**里的邻居（距离在 `(0.5, cutoff)` 之间）。

```python
T = st.arc[st.arc['type'] == 'Si']
O = st.arc[st.arc['type'] == 'O']
dp = zt.distance_matrix_pbc(T, O, zt.abc2latt(st.abc))   # 行 T / 列 O
nb = zt.find_neighbors(dp, 0, 2.0)      # 与 O#0 成键的 T 行号（Si-O ~1.6 Å）
print(nb)                                # 2 个 Si
```

### 3.3 `zt.bondConnectionMat` —— 0/1 成键矩阵

```python
b_sio = zt.bondConnectionMat(O, T, factor=1.28)   # 0.4 < d < (r_i+r_j)*1.28
b_tt = zt.bondConnectionMat(T, T, factor=1.57)    # T-T 键判据
```

### 3.4 `zt.supercell` —— 周期镜像超胞

`xyz=(n,n,n)` 生成 (2n+1)³ 个镜像，附加 `relation` 列指回父行：

```python
big = zt.supercell(st.arc, st.abc, xyz=(1, 1, 1))   # 27 个镜像
len(big), big.columns                               # 27*12, [..., 'relation']
```

真正的 `nx×ny×nz` 扩胞使用 `Structure.supercell` / `zt.repeat_structure`，返回晶胞同步
放大的新 `Structure`：

```python
big2 = st.supercell(2, 1, 1)
big2.abc[0] == 2 * st.abc[0]                        # True
len(big2.arc) == 2 * len(st.arc)                    # True
```

### 3.5 旋转工具

```python
v = np.array([0.0, 0.0, 1.0])
r, s, f = zt.xyz_to_rsf(v)                 # 极坐标 (r, θ, φ)
R = zt.rotation_matrix(s, f)               # 把 +z 转到 v 的旋转
Rback = zt.rotation_back_matrix(s, f)      # 逆旋转

rot = zt.rotate(st.arc, R)                 # 旋转整个原子表
rot = zt.rotate_to_vector(st.arc, v)       # 一步转到 v
rot = zt.rotate_axis(st.arc, v, 45)        # 绕 v 轴转 45°
Rz = zt.rotation_matrix_axis(v, 45)        # 只要矩阵
```

`find_non_collision_rotation`：分子绕轴试转，返回第一个不撞骨架的位姿
（坐标已换成分数坐标并平移到锚点）：

```python
mol = zt.read_template_molecule('nh3')
latt = zt.abc2latt(st.abc)
env = st.arc.copy()
env[['x', 'y', 'z']] = zt.car2dir(latt, env[['x', 'y', 'z']].to_numpy(float))
got = zt.find_non_collision_rotation(
    mol, env, latt, [0, 0, 1], [0, 45, 90, 135],   # 轴、尝试角度
    [0.5, 0.3, 0.2], 1.4)                          # 锚点（分数坐标）、碰撞阈值
print(got is None or len(got))                     # DataFrame 或 None
```

---

## 4. 对称性：空间群、原胞、非等价 T 位点

### 4.1 `zt.spacegroup` / `zt.symget`

```python
ds = st.spacegroup(threshold=1.0)       # 骨架晶胞（T+O，T 统一为 Si）
ds = zt.spacegroup(st, threshold=1.0)   # 同上，接受 Structure 或路径
zt.symget(ds, 'number')          # 74
zt.symget(ds, 'international')   # 'Imma'
zt.symget(ds, 'wyckoffs')        # Wyckoff 字母表（每个原子一个）
zt.symget(ds, 'equivalent_atoms')

# 旧式三参数（任意 spglib 晶胞）仍兼容：
latt = zt.abc2latt(st.abc)
frac = zt.car2dir(latt, st.arc[['x', 'y', 'z']].to_numpy(float))
nums = st.arc['number'].to_numpy(int)
ds = zt.spacegroup(latt, frac, nums, threshold=1.0)
```

### 4.2 `zt.framework_atoms` / `zt.framework_cell`

骨架 = T 阳离子 + O；客分子/模板剂/H 自动剔除。

```python
mask = zt.framework_atoms(st)          # 布尔掩码（传 Structure）
fw = st.framework()                    # 仅保留 T + O 的新 Structure
latt, frac, nums, sub = zt.framework_cell(st)   # 4 元组
len(frac) == len(sub)                  # 骨架原子数
```

### 4.3 `zt.primitive_cell` —— 原胞（平移折叠，不做几何理想化）

```python
prim, info = st.primitive()            # 等价于 zt.primitive_cell(st)
print(info)   # {'ok': True, 'symprec': 1.0, 'method': 'translations', 'n_T': 4}
```

IZA 模型本身已是原胞；对扩胞输入会折叠回原胞，而且保留原始几何：

```python
big = st.supercell(3, 3, 3)             # 标准 3x3x3 重复，晶胞同步放大
prim2, info2 = big.primitive()         # 3x3x3 -> 原胞
len(prim2.arc) == len(st.arc)          # True
```

这是拓扑指纹对胞大小/形状/原子顺序不变的根本原因。

### 4.4 `zt.inequivalent_T_sites` —— 非等价 T 位点

```python
ds, sites, note = prim.inequivalent_T_sites(unify_T=True)
for s in sites:
    print(s['rep'], s['wyckoff'], s['count'])
    # s = {'eq': int, 'rep': df.arc 行号, 'members': [行号...],
    #      'wyckoff': 'h', 'count': 轨道大小}
```

`unify_T=True` 把所有 T 元素当作同一种（拓扑对称）；`False` 按元素区分。

### 4.5 `zt.cell_to_structure`

```python
st3 = zt.cell_to_structure(latt, frac, nums)   # spglib 胞 -> Structure
```

---

## 5. 环分析

两套互补的算法：

- **经典 getTring**（`ring_sizes` / `find_T_rings` / `getRingInfo`）：逐对邻居
  找环，按角度规则筛选，必要时自动放大超胞；
- **确定性最短环**（`shortest_ring_sizes`）：在无限周期 T 图上做 BFS，每个
  邻居对取最短环——指纹识别用的就是它，结果与胞形状无关。

### 5.1 `zt.ring_sizes` —— T 位点周围 6 个环分别是几元环

```python
sizes, complete = st.ring_sizes(0)   # 第 0 行是 T 原子；等价于 zt.ring_sizes(st, 0)
print(sizes, complete)               # ABW: [4, 4, 6, 6, 6, 8] True
```

### 5.2 `zt.shortest_ring_sizes` / `zt.ring_census`

```python
ss, comp, level = st.shortest_ring_sizes(0)
print(ss, comp, level)               # [4, 4, 6, 6, 6, 8] True 0

cen = st.ring_census(0)              # 经过该 T 的不同环的数量（≤8 元）
print(cen)                           # ABW: {3:0, 4:2, 5:0, 6:6, 7:0, 8:32}
```

注意：两套算法对同一结构可能给出不同的环尺寸多重集（经典法每个邻居对只
保留一个"最像孔道"的环，最短环法每个邻居对取最短的环）。CHA 的对比：
`ring_sizes -> [4,4,4,6,8,8]`，`shortest_ring_sizes -> [4,4,4,6,6,8]`。

### 5.3 `zt.find_T_rings` / `zt.rings_for_site`

```python
rings, superT, t_arc_index, level, complete = st.find_T_rings(0)
# rings: [{'pair': (T_i,T_j), 'size': 8, 'ring': [superT 行...],
#          'angle': ..., 'dist': ..., 'T_bond_center': ...}, ...]
for r in rings:
    print(r['size'])
```

`rings_for_site` 是同一函数（显式别名）；超胞级别从 0 开始，环数不足
`need=6` 时自动升到 level 1（27 镜像）、level 2（125 镜像）。

### 5.4 经典栈：`getT_T` + `centre_row` + `getRingInfo` + `find_cycles`

```python
T_T, disMatT_T, superT, t_arc_index = zt.getT_T(st, level=1)  # (2+1)³ 超胞
xyz = st.arc.loc[0, ['x', 'y', 'z']].to_numpy(float)
sT = zt.centre_row(superT, t_arc_index.index(0), 0, xyz)      # 中心 T 行号
data = zt.getRingInfo(sT, T_T, disMatT_T, superT)
print(len(data), [r['size'] for r in data])   # 5 [4,4,6,6,6]（8 元环需更大超胞）

cycles = zt.find_cycles(T_T, disMatT_T, sT, 4)   # 长为 4 的所有 T 环
```

### 5.5 `zt.find_all_rings` —— 结构中所有不同环

```python
allrings, superT, t_arc_index, report = st.find_all_rings()
print(len(allrings), {r['size'] for r in allrings})   # 18 {4, 6, 8}
print(zt.fmt_ring_line(allrings[0]))                  # 一行可读描述
site0 = [r for r in allrings if 0 in r['ring_arc']]
zt.write_ring_arcs('ABW', 0, site0, st, 'rings_out')  # 写成 arc 可视化文件
```

---

## 6. 拓扑识别（IZA 骨架代码）

### 6.1 `zt.identify` / `zt.report`

输入可以是文件路径或 `Structure`。返回：

```python
st = zt.read('ABW.arc')
res = st.identify()             # 等价于 zt.identify(st)
res['code']          # 'ABW'
res['confidence']    # 决定层：'spacegroup' / 'n_asym_T' / 'n_T_primitive' /
                     #         'rings' / 'ring_census'；多候选并列时为 'ambiguous'
res['ambiguous']     # 是否多个候选并列
# 退化/非沸石输入（单原子、纯 O、金刚石、空结构、退化晶胞）不会被强行指认：
# 返回 code=None、confidence='no_match'，原因写在 res['notes']。
res['candidates']    # [{code, ring_score, crystal_system, essential_rings_iza, ...}]
res['fingerprint']   # 完整指纹（见 6.2）
res['stages']        # 每级级联保留了多少候选
res['notes']         # 跳级说明
print(zt.report(res))
```

`zt.report(res)` 输出示例：

```
framework : ABW   [confidence: n_asym_T]
primitive : sg #74 Imma, 4 T atoms, 1 inequivalent T
  T site wyckoff h  x4   rings [4, 4, 6, 6, 6, 8]
  candidate ABW  rings-IZA=8^1·6^1·4^1  t-kdq
```

### 6.2 `zt.framework_fingerprint` —— 指纹

```python
cha = zt.read('CHA.arc')
fp = cha.fingerprint()               # 等价于 zt.framework_fingerprint(cha)
fp['spacegroup']          # {'number': 166, 'symbol': 'R-3m', 'symprec': 1.0}
fp['n_asym_T']            # 1
fp['n_T_primitive']       # 12
fp['sites'][0]
# {'wyckoff': 'i', 'count': 12, 'rings': [4,4,4,6,6,8],
#  'ring_complete': True, 'census': {3:0,4:3,5:0,6:7,7:0,8:40}, 'level': 0}
fp['primitive_abc'], fp['primitive_from_input']
```

级联顺序：空间群号 → 非等价 T 数 → 原胞 T 数 → 6 环签名多重集 →
环普查（区分 EAB/ERI 这类堆垛变体）→ 剩余并列则一起报告。

### 6.3 数据库：`load_database` / `build_database` / `list_frameworks` / `iza_metadata`

```python
db = zt.load_database()                # 内置 233 个 IZA 骨架的指纹库
res = cha.identify(db=db)             # 显式传入可省一次磁盘加载
zt.list_frameworks(db)[:5]             # ['ABW', 'ACO', 'AEI', 'AEL', 'AEN']

meta = zt.iza_metadata()               # IZA 参考表（晶体系/空间群/特征环...）
meta['CHA']['essential_rings_iza']     # '8^1·6^1·4^2'

# 重新构建数据库（可断点续跑；依赖 multiprocessing）
zt.build_database(IZA, out='my_db.json', workers=8)   # IZA 文件夹里放 <CODE>.arc
```

---

## 7. 孔隙几何：Zeo++ 封装

底层是包内自带的 Zeo++ 0.3 Windows 二进制 `network.exe`
（`zeotools/bin/zeopp/`）；其他平台请编译 Zeo++ 并用环境变量
`ZEOPP_NETWORK` 指向 `network` 可执行文件。若该变量指向的文件不存在，
会直接抛 `FileNotFoundError`，不再静默回退到内置二进制。

```python
st = zt.read('CHA.arc')              # 同一个 Structure 可直接传给下面的函数
zt.zeopp.network_binary()            # 二进制完整路径（找不到会抛错）

zt.pore_diameters(st)                # -res  -> {'Di': 7.05, 'Df': 3.38, 'Dif': 7.0}
zt.surface_area(st, probe=1.2)       # -sa   -> {'ASA_A2', 'ASA_m2_cm3', 'ASA_m2_g',
                                     #          'NASA_A2', ...}
zt.volumes(st, probe=1.2)            # -vol  -> {'AV_A3', 'AV_fraction', 'AV_cm3_g',
                                     #          'NAV_A3', 'POAV_A3', 'PONAV_A3', ...}
zt.channels(st, probe=1.2)           # -chan -> {'n_channels', 'dimensionality',
                                     #          'channels': [...], 'raw'}
zt.psd(st, samples=2000)             # -psd  -> {'bin_size', 'bins': [(r,count,...)]}
```

直接跑任意 Zeo++ 参数并拿原始输出：

```python
out = st.zeopp(['-res'])             # 等价于 zt.zeopp.run(st, ['-res'])
out['.res']                          # .res 文本（returncode 在 Windows 上可能非 0，
                                     #  以输出文件为准）

zt.zeopp.write_cssr(st, 'CHA.cssr')  # 转成 Zeo++ 可读的 CSSR
zt.zeopp.write_radfile('rad.rad')    # 用内置周期表生成半径覆盖文件
zt.pore_diameters(st, radfile='rad.rad')
```

---

## 8. 内置孔隙计算（不依赖 Zeo++）

包内有一套自己的网格实现（与 Zeo++ 口径一致），命令行：

```bash
python -m zeotools.pore FAU.arc --features res,chan,sa,vol,psd --grid 0.25
```

作为库调用，推荐直接使用 `Structure` 方法：

```python
st = zt.read('CHA.arc')
res = st.pore(features='res,chan,sa,vol,psd', grid=0.25, probe=1.2)
# res['pore_diameters'] -> {'Di', 'Df', 'Dif', 'rf'}
# res['channels']       -> {'n_channels', 'n_pockets', 'dimensionality', ...}
# res['surface_area']   -> {'ASA_A2', 'ASA_m2_cm3', 'ASA_m2_g', 'NASA_A2', ...}
# res['volumes']        -> {'void', 'void_fraction', 'AV', 'NAV', 'POAV', ...}
# res['psd']            -> {'bins': [(lo, hi, count, fraction), ...]}

zt.pore.analyse(st, features='res')   # 模块函数入口（路径也可以）
```

低层网格接口仍然可用，适合自定义距离场或复用半径表：

```python
from zeotools import pore as ztp
import numpy as np

st = zt.read('CHA.arc')
latt = zt.abc2latt(st.abc)

cart, types, n_dropped = ztp.framework_atoms(st)      # 骨架原子（剔除客体）
radii = ztp.load_radii('vdwradius')                   # 元素 -> 半径表
atom_rad = np.array([radii[t] for t in types])

n = tuple(max(int(np.ceil(st.abc[i] / 0.25)), 4) for i in range(3))  # 网格点数
grid_dV = abs(np.linalg.det(latt)) / (n[0]*n[1]*n[2])                # 单格体积
D = ztp.distance_field(latt, n, cart, atom_rad)   # 到最近原子表面的距离场

res = ztp.pore_diameters(D, grid_dV)              # {'Di','Df','Dif','rf'}
vol = ztp.volumes(D, latt, n, 1.2, grid_dV)       # {'AV','NAV','POAV','PONAV','void'}
comps, labels, mask = ztp.level_set(D, 1.2)       # 阈值面 {D>=r} 的连通分析
chans, pocks, n_noise = ztp.find_channels(D, 1.2, grid_dV)
asa, nasa = ztp.surface_area(D, latt, n, cart, atom_rad, 1.2, grid_dV,
                             n_samples=2000)      # 可及/不可及表面积
hist, edges = ztp.psd(D, n_bins=60)               # 孔径分布直方图
```

⚠️ 同名注意：`zt.pore_diameters`（顶层）= **Zeo++**；`zt.pore.pore_diameters(D, ...)`
= **内置网格版**，输入是距离场 `D`。

---

## 9. 平铺单元 / SBU / CBU（tiling）

强环 → 自然平铺（tile）→ CBU/SBU 基元。

```python
st = zt.read('ABW.arc')
res = st.tiling()                    # 等价于 zt.tiling.compute(st)
res['n_T']                           # T 原子数
res['strong_counts']                 # {环大小: 强环个数}
res['tiles']                         # [{label, cbu, V, E, F, face_symbol, count}, ...]
# ABW: [{'label': 't-kdq', 'V': 14, 'E': 18, 'F': 6, 'face_symbol': '[42.62.82]', ...}]
res['sbus']                          # {'4': 2, '6': 2, '8': 2, '4-1': 16, '6-2': 8, ...}
```

`label` 与 IZA 自然平铺签名表匹配（ABW → `t-kdq`，SOD → `t-toc`，
CHA → `t-cha` + `t-hpr`，FAU → `t-fau` + `t-toc` + `t-hpr`）；未匹配时为 `None`。
VFI 会给出 5 种瓦片共 94 个实例，但只有 `[63]` 匹配到 `t-kah`（×18），
其余 4 种（`[65]`×4、`[4.63]`×24、`[42.62]`×12、`[4.62]`×36）签名表尚未覆盖，
`label` 为 `None`——统计瓦片种类时请按 `face_symbol` 而非 `label` 分组，
否则多个 `None` 会互相覆盖。

默认 `ring_max=12` 只枚举到 12 元环——覆盖常见 IZA 自然瓦片的面和 SBU；
`tile_ring_max=12` 进一步把参与瓦片组装的面限制在 ≤12 元，避免 16/18 元大环
干扰笼生长。注意：面大于 12 元的瓦片会被排除（可能漏瓦片，`label` 为 `None`
或缺失），IZA 签名表也未覆盖全部瓦片（如 VFI 的 5 种瓦片中有 4 种）。实测 ABW ≈2 s、
SOD ≈5 s、CHA ≈15 s、VFI ≈115 s、FAU ≈83 s。若需要完整 GF(2) 强环集合（含 14/16/18 元环），
显式传 `ring_max=18`，但 MFI 这类 96 T 大常规胞会显著变慢并占用更多内存；
枚举环数超过 20000 时会发出性能警告。`verbose=True`（或 CLI `--detail`）打印进度。

算法边界：环枚举在 3×3×3（±1 镜像）T 超胞上进行，绕行 ≥3 个胞的环不会被捕获；
瓦片种子沿环法向尝试 0.9–8.5 Å 多个距离以兼顾薄瓦片与大笼；`bends_inward` 是
宽松的二面角启发式（任一已接受邻面满足即可），最终由闭合面 + 欧拉校验剔除非法组装。
这里用 `any` 而非 `all` 是有意的：自然瓦片可以非凸，要求全部邻面内折会误拒合法组装
（实测改成 `all` 后 VFI 的 `[4.62]` 实例从 36 掉到 24，总数 94→82，其余骨架不变）。

打印版报告：

```python
zt.tiling.analyse(st)                              # 默认 ring_max=12
zt.tiling.analyse(st, ring_max=18, verbose=True)   # 完整强环 + 进度
```

报告里的 `rings enumerated` 是枚举到的全部循环数（并非强环数），
`strong rings` 才是 GF(2) 强环总数；两者口径不同，不要混淆。

低层接口（T 超胞图）：

```python
superT, adj, rel, t_arc_index, images = zt.tiling.build_t_graph(st, level=1)
# superT: 超胞行（带 relation），adj: 邻接表，images: 每个超胞行的镜像 (i,j,k)
```

---

## 10. 窗环表（ringtable）

IZA 特征环参考表 + 强窗环几何。

```python
st = zt.read('CHA.arc')
rs = st.window_rings(sizes=(4, 6, 8))    # 等价于 zt.ringtable.window_rings(st, ...)
for r in rs:
    print(r['size'], r['ring_serial'], round(r['aperture'], 3))
# 每个 dict 包含：
#   size          环元数（T 原子数）
#   ring_arc      环上 T 原子在原 st.arc 中的 0-based 行号
#   ring_serial   同一组原子的 1-based serial，便于和 .arc 对照
#   images        每个环原子的周期镜像 (i, j, k)
#   xyz           未折叠的环坐标，用于作图和角度计算
#   center        环心
#   normal        环平面法向
#   aperture      O 平面孔径（Å）
```

`window_rings` 复用 `tiling` 的周期 T 图和强环筛选，按平移不等价环输出；
`level=1` 默认检查中心原胞的 3×3×3 邻域。默认环大小为 `(6, 8, 10, 12)`，
`ring_max` 由所选最大尺寸决定。ABW/CHA/FAU/BEA 这类骨架通常在秒级完成，
非常大的常规胞或 12/14 元环筛选仍需注意耗时。

IZA 特征环参考表：

```python
iza = zt.ringtable.load_iza()          # 226 个 IZA 骨架的特征环
iza['CHA']
# {'iza_code': 'CHA', 'sizes': [4, 6, 8], 'max': 8,
#  'counts': {'4': 2, '6': 1, '8': 1}}
```

参考表文件缺失或 JSON 损坏会直接报错；`process` 遇到某个骨架没有 IZA 记录时
改用 `FALLBACK_SIZES = [6, 8, 10, 12]` 并发出 `UserWarning`，不再静默降级。

低层接口（原始 arc 解析 + 经典窗环枚举）仍然可用：

```python
pbc, atoms = zt.ringtable.parse_arc('CHA.arc')   # (PBC 行, [(id, 元素, x, y, z)...])
L = zt.ringtable.lattice(pbc)                    # 3x3 晶格
d = zt.ringtable.mic(L, np.array([1.02, 0.0, 0.0]))   # 最小镜像矢量

types = [a[1] for a in atoms]
xyz_all = np.array([a[2:] for a in atoms])
t_idx = [i for i, t in enumerate(types) if t in zt.T_ELEMENTS]
o_idx = [i for i, t in enumerate(types) if t == 'O']
T_xyz = xyz_all[t_idx]
D = np.linalg.norm(zt.ringtable.mic(
    L, T_xyz[:, None, :] - T_xyz[None, :, :]), axis=2)
adj = [list(np.where((D[i] < 3.4) & (D[i] > 0.1))[0]) for i in range(len(T_xyz))]

finder = zt.ringtable.RingFinder(T_xyz, adj, L, max_len=8)
finder.run(min_len=6)                            # 6..8 元 T 环
for path, coords in finder.cycles:
    got = zt.ringtable.classify(path, coords, T_xyz, o_idx, xyz_all, L)
    if got is not None:                          # 强窗环
        center, normal, aperture = got           # 环心、法向、O 平面孔径
        break
```

批量生成整张窗环表（专家接口，第一参数是 `<CODE>/<CODE>.arc` 的目录）：

```python
# zt.ringtable.process(code='CHA', src_dir=IZA, super_root=None, iza=iza)
```

---

## 11. 分子模版与吸附质放置

内置 66 个小分子模板合并存放在单文件 `zeotools/data/templates.json`
（每个模板一条记录：`abc`、`en` 和 `atoms` 行 `[type, number, x, y, z, charge]`，
坐标与原始 `.arc` 逐位一致；可选 `anchor` 指明结合原子的行号，默认 0）。
用 `zt.list_templates()` 可以查看完整列表：

```text
acetaldehyde, acetic_acid, acetone, acetonitrile, acetylene, acrolein, allene,
ammonia, argon, benzene, butadiene_1_3, carbon_dioxide, carbon_monoxide,
carbonyl_sulfide, dimethyl_ether, dimethyl_sulfide, dimethylamine, ethane,
ethanol, ethyl_acetate, ethyl_formate, ethyl_methyl_ether, ethylamine, ethylene,
ethylene_oxide, ethylmethylamine, formaldehyde, formic_acid, helium, hydrogen,
hydrogen_cyanide, hydrogen_sulfide, isobutane, isopropanol, isopropylamine,
krypton, methane, methanethiol, methanol, methyl_acetate, methyl_formate,
methylamine, n_butane, n_propanol, n_propylamine, neon, nitric_oxide, nitrogen,
nitrogen_dioxide, oxygen, propanal, propane, propionic_acid, propionitrile,
propylene, propylene_oxide, propyne, pyridine, sulfur_dioxide, toluene,
trimethylamine, water, xenon, xylene_m, xylene_o, xylene_p
```

旧名称 `h2o`、`co`、`nh3`、`c2h4`、`c2h4o`、`c3h6` 仍保留为别名，
分别指向 `water`、`carbon_monoxide`、`ammonia`、`ethylene`、
`acetaldehyde`、`propylene`；常见分子式如 `co2`、`ch4`、`c2h5oh`
也可以直接使用。注意旧 `c2h4o` 模板的几何是 **乙醛**，不是环氧乙烷；
要环氧乙烷请显式写 `ethylene_oxide`。乙醚是 C4H10O，不在当前 66 个模板内。
旧的 `c2h5n` 模板已随旧模板一起移除：它的组成是 N1C2H5，中间碳上缺 2 个 H，
是个不完整的乙胺骨架，用 `ethylamine`（C2H7N，NH2–CH2–CH3）即可替代。
若确实需要 C2H5N 这一组成的物种（如氮丙啶 aziridine），当前 66 个模板里没有，
请自备 `.arc` 并传 `template_path`。

内置模板直接按名字调用。自己的小分子 `.arc` 不在内置集合里，需要传
`template_dir`（存放 `.arc` 的目录）或 `template_path`（单个文件）。

```python
zt.list_templates()                     # 66 个内置模板名

# 模板名优先查内置；内置没有时可去 template_dir 找同名 .arc
mol = zt.read_template_molecule('nh3')
mol = zt.read_template_molecule('ammonia')
mol = zt.read_template_molecule('co2')  # 别名 -> carbon_dioxide
mol = zt.read_template_molecule('mysmallmol',
                                template_dir='templates',
                                anchor_index=0)
```

`anchor_index` 指定模板中要放到摆放锚点上的原子行号。不传（默认 `None`）时：
内置模板用记录里声明的 `anchor`（缺省第 0 行），自定义文件用第 0 行。
`carbon_monoxide` 声明 `anchor=1`，即 **C 端**朝向结合位点——原子顺序仍是
LASP 核验过的 O、C，只是锚点由元数据决定，`add_molecule('co')` 与 `place_co`
取向一致。实际生效的行号见 `info['template_anchor']`。
`anchor_neighbors` 可指定归一化朝向时使用的最近邻个数；不传时自定义模板会按共价半径估算。

### 11.1 `zt.add_h` / `zt.add_mol` —— 沿方向放原子/分子

```python
h = zt.add_h(np.array([1.0, 0.0, 0.0]), distance=0.98)   # 单个 H
nh3 = zt.add_mol(np.array([0.0, 1.0, 0.0]), mol, distance=1.9)  # 模版沿 +y 放 1.9 Å
```

### 11.2 `Structure.add_proton` —— 构造 Brønsted 酸位

```python
o_rows = st.arc.index[st.arc['type'] == 'O']
host = st.add_proton(int(o_rows[0]))     # 在 O 上沿 T-O-T 角平分线加 H
(host.arc['type'] == 'H').sum()          # 1
host.write('host.arc')                   # 等价于 zt.write_arc('host.arc', host)
```

### 11.3 `Structure.add_molecule` —— 随机摆放或靠近骨架杂原子

`st.add_molecule(...)` 默认使用随机摆放；`prefer_heteroatom=True` 时只检查**骨架原子**，
若骨架中含有非 Si/O 原子，就在这些杂原子附近搜索无碰撞位置。若骨架没有杂原子，
会退回随机摆放。所有模式都会用 `collision_threshold` 做周期性最小镜像碰撞检查。

```python
# 随机无碰撞放置
complex = host.add_molecule(
    'nh3',
    prefer_heteroatom=False,
    collision_threshold=1.4,
    seed=1)

# 靠近骨架杂原子放置；pyridine 已是内置模板
complex = host.add_molecule(
    'pyridine',
    prefer_heteroatom=True,
    collision_threshold=1.4,
    placement_length=3.0,
    seed=2)

# 旧酸位放置：仍可用 mode='acid'
acid_complex = host.add_molecule('nh3', mode='acid')
```

想同时查看放置信息，传 `return_info=True`：

```python
complex, info = host.add_molecule('nh3', prefer_heteroatom=True,
                                  seed=2, return_info=True)
info['mode']                       # 'random' / 'heteroatom' / 'acid'
info['template_path']              # 模板来源：内置 'builtin:<规范名>'，自定义为 .arc 路径
info['guest_heteroatom_distance']  # 杂原子模式下吸附质到骨架杂原子的最近距离
info['o_index'] / info['t_index']  # 酸位模式：O/T 的全结构行号（st.arc 行）
info['target_index']               # 杂原子模式：目标杂原子的全结构行号
info['idH']                        # 输出中第一个 H 的全结构行号
```

索引一律为全结构行号（不再是 O/T 子集内序号）。放置会保留宿主的 `charge` 列
（客体原子补 0），派生 Structure 也保留 `nframes`/`frame`。失败提示约定：模块函数
`place_adsorbed_molecule` 与批处理 `add_adsorbed_molecule` 发 `UserWarning`（文案
不会建议刚刚失败的模式），`Structure.add_molecule` 则抛 `ValueError`。

模块函数 `zt.place_adsorbed_molecule(st, ...)` 默认保留 `mode='acid'`，
找不到无碰撞位点时返回 `None`，并发出 `UserWarning` 说明失败原因（纯硅骨架
没有酸位，建议改 `mode='random'` / `'heteroatom'`，或传 `return_info=True`
查看诊断；传了 `return_info=True` 时不再重复警告）。
`st.add_molecule(...)` 默认随机/heteroatom 并抛错。

```python
out = zt.place_adsorbed_molecule(host, 'nh3', mode='acid')
out, info = zt.place_adsorbed_molecule(host, 'nh3', mode='random',
                                       seed=1, return_info=True)
```

文件批处理仍保留，默认酸位模式；新放置模式可显式传 `mode` 或
`prefer_heteroatom`：

```python
res = zt.add_adsorbed_molecule(
    'host', input_dir='.', output_dir='ads_out',
    molecule_name='nh3',
    collision_threshold=1.4, placement_length=2.7)

res = zt.add_adsorbed_molecule(
    'host', input_dir='.', output_dir='ads_out',
    molecule_name='pyridine',
    prefer_heteroatom=True, seed=3)
res['success'], res['output']
```

### 11.4 `zt.batch_add_adsorbed_molecule` —— 整目录批处理

```python
results = zt.batch_add_adsorbed_molecule(
    'acid_sites', output_dir='ads_out', molecule_name='h2o', Ncore=4)
[ r['success'] for r in results ]
```

`seed` 按文件名排序后逐文件偏移（第 k 个文件用 `seed+k`），因此结果可复现
且各结构的随机放置互不相关；`seed=None` 时每个文件独立随机。

### 11.5 `Structure.add_co` —— 给每个 Mn/Al/P 中心尝试放 CO

仅对骨架含 Mn/Al/P 的结构有意义；纯硅 ABW/CHA 等没有这类中心，返回空列表 `[]`
（此时不要直接取 `placements[0]`，会 IndexError）。

```python
placements = st.add_co()              # [(T 行号, 新 Structure), ...]
len(placements)
if placements:                        # 纯硅骨架为空，先判断再取
    placements[0][1].arc.tail()
```

模块函数 `zt.place_co(st)` 接受路径或 `Structure`，返回的 `T_arc_row` 是全结构行号；
`centers` 默认 `('Mn','Al','P')`（有意只取这些中心，而非全部 `T_ELEMENTS`），可自定义。
旧的 `zt.add_co(input_dir=..., output_dir=...)` 仍保留为批处理写文件接口（读取 MnO.arc）。

---

## 12. 并行工具

```python
def area(x):
    return x * x

zt.pararun(area, [(1,), (2,), (3,)], Ncore=2)   # [1, 4, 9]
```

`Ncore<=1` 直接在当前进程串行执行，不起子进程，因此调用脚本**不需要**
`if __name__ == '__main__'` 守卫（`batch_add_adsorbed_molecule(..., Ncore=1)`
同理）。`Ncore>1` 时 Windows/macOS 用 spawn：被调函数必须在模块顶层定义
（不能是 lambda/闭包），调用处必须放在 `if __name__ == '__main__'` 内，
否则子进程会重新执行整个脚本；此时 `pararun` 会抛出一句明确提示而不是无限递归。

---

## 13. 命令行接口

在仓库根目录（含 `pyproject.toml` 的目录）运行；如果执行过
`pip install -e .`，也可以从其他目录运行：

```bash
python -m zeotools identify ABW.arc           # 拓扑识别报告
python -m zeotools fingerprint CHA.arc        # 完整指纹（JSON）
python -m zeotools info ABW.arc               # 结构信息（元素/晶胞/能量）
python -m zeotools rings CHA.arc              # 每个非等价 T 位点的环
python -m zeotools tiling ABW.arc             # 强环 + 平铺 + SBU/CBU
python -m zeotools tiling CHA.arc --detail    # 打印各阶段进度
python -m zeotools tiling FAU.arc --ring-max 18  # 完整 GF(2) 强环（较慢）
python -m zeotools pore FAU.arc --probe 1.2   # Zeo++ res/vol/sa/chan
python -m zeotools db <IZA文件夹> --workers 8  # 重建拓扑指纹库
```

`identify` / `fingerprint` / `info` / `rings` / `tiling` / `pore` 均支持
`--frame N`（多帧文件取第 N 帧，默认 0）。出错时只向 stderr 打印一行
`error: ...` 并以退出码 1 结束（文件不存在、格式识别失败等不再抛完整堆栈）。
`pore` 子命令只打印解析后的数值，自动滤掉 Zeo++ 的 `raw*` 原文，避免刷屏。
用 `subprocess` 捕获 CLI 输出时请显式写 `encoding='utf-8'`：CLI 始终输出 UTF-8，
而 `text=True` 默认按系统 locale（中文 Windows 上是 GBK）解码，遇到中文路径会
抛 `UnicodeDecodeError`。

内置孔隙计算（非 Zeo++）：

```bash
python -m zeotools.pore FAU.arc --features res,chan,sa,vol,psd --grid 0.25
```

---

## 14. 基准测试结果

基准测试在开发工作区完成（生成脚本、结构与结果未随包分发）：

| 轮次 | 测试集 | 原胞 | 随机扩胞 | 合计准确率 |
| --- | --- | --- | --- | --- |
| 第 1 轮（seed 20261130） | 699 个结构 | 233/233 | 2×/骨架，倍数 2–18，466 个 | **100%** |
| 第 2 轮（seed 410244） | 1165 个结构 | 233/233 | 4×/骨架，倍数 2–20 全档，932 个 | **100%** |

- 覆盖全部 233 个 IZA 骨架；所有结果唯一识别（无 ambiguous、无报错）；
- 第 2 轮扩胞方向更宽：单轴长条（如 1×1×13）、扁平（4×5×1）、均衡
  （2×2×5）共 149 种不同的 (m,n,k) 组合，体积倍数覆盖 2–20 每个整数；
- 复现说明：基准脚本留在开发工作区，未随包分发。

---

## 15. 功能清单总表

| 模块 | 函数 / 对象 | 一句话 |
| --- | --- | --- |
| **结构** | `Structure` | 通用结构容器（`.arc/.abc/.en`） |
| | `Structure` 方法 | 识别 / 环 / 平铺 / 窗环 / 孔隙 / 吸附 / 写出 |
| | `read` / `read_structure` | 多格式读取（arc/car/POSCAR/XDATCAR/cif/mol2/mol/str） |
| | `as_structure` / `repeat_structure` | 统一转 Structure / 标准 nx×ny×nz 重复 |
| | `detect_format` / `supported_formats` | 格式探测 / 支持格式映射（dict） |
| | `write_arc` / `arcformat` / `arcread` | arc 写出 / 文本化 / 按行解析 |
| | `concat` / `deepcopy` / `replace_atoms` | 拼接 / 深拷贝 / 改元素 |
| **周期表** | `PT` / `T_ELEMENTS` | 周期表 / T 元素集合 |
| | `abc2latt` / `latt2abc` | 晶胞参数 ↔ 晶格矩阵 |
| | `dir2car` / `car2dir` | 分数 ↔ 笛卡尔坐标 |
| **几何** | `distanceMat` / `distance_matrix` | 普通距离矩阵 |
| | `distance_matrix_pbc` | PBC 最小镜像距离 |
| | `find_neighbors` | 按距离矩阵取邻居（列索引） |
| | `bondConnectionMat` | 0/1 成键矩阵 |
| | `supercell` | (2n+1)³ 周期镜像 |
| | `xyz_to_rsf` / `rotation_matrix` / `rotation_back_matrix` | 向量的极坐标 / 旋转矩阵 |
| | `rotate` / `rotate_to_vector` / `rotation_matrix_axis` / `rotate_axis` | 旋转原子表 |
| | `find_non_collision_rotation` | 分子避撞旋转 |
| **对称性** | `spacegroup` / `symget` | spglib 数据集 / 字段读取 |
| | `framework_atoms` / `framework_cell` | 骨架掩码 / 骨架胞 |
| | `primitive_cell` | 平移折叠原胞（保几何） |
| | `inequivalent_T_sites` | 非等价 T 位点 |
| | `cell_to_structure` | spglib 胞 → Structure |
| **环** | `ring_sizes` | T 位点周围环尺寸（经典 getTring） |
| | `shortest_ring_sizes` | 每个邻居对的最短环（确定性） |
| | `ring_census` | 经过 T 的不同环计数（≤8 元） |
| | `find_T_rings` / `rings_for_site` | 一位点全部环（自动升超胞） |
| | `getT_T` / `centre_row` / `getRingInfo` / `find_cycles` | 经典 getTring 栈 |
| | `find_all_rings` / `fmt_ring_line` / `write_ring_arcs` | 全结构环 / 打印 / 导出 |
| **拓扑** | `identify` / `report` | 识别 IZA 代码 / 报告 |
| | `framework_fingerprint` | 拓扑指纹 |
| | `load_database` / `build_database` / `list_frameworks` / `iza_metadata` | 指纹库 |
| **Zeo++** | `pore_diameters` / `surface_area` / `volumes` / `channels` / `psd` | 顶层（Zeo++） |
| | `zeopp.network_binary` / `zeopp.run` | 二进制 / 原始调用 |
| | `zeopp.write_cssr` / `zeopp.write_radfile` | CSSR / 半径文件 |
| **内置孔隙** | `pore.analyse` / `st.pore` | Structure 级孔容、孔径、比表面、孔道、PSD |
| | `pore.load_radii` / `pore.framework_atoms` / `pore.distance_field` | 半径 / 骨架 / 距离场 |
| | `pore.pore_diameters` / `pore.volumes` / `pore.surface_area` | Di/Df、孔容、比表面 |
| | `pore.level_set` / `pore.find_channels` / `pore.psd` | 连通面 / 孔道 / 孔径分布 |
| **平铺** | `tiling.compute` / `tiling.analyse` | 强环 + 平铺 + SBU/CBU（dict / 打印） |
| | `tiling.build_t_graph` | T 超胞图 |
| **窗环表** | `ringtable.window_rings` / `st.window_rings` | Structure 级强窗环 + O 平面孔径 |
| | `ringtable.load_iza` | IZA 特征环参考表 |
| | `ringtable.parse_arc` / `lattice` / `mic` | arc 解析 / 晶格 / 最小镜像 |
| | `ringtable.RingFinder` / `classify` / `process` | 环枚举 / 强窗环判定 / 批量建表 |
| **分子/吸附** | `place_adsorbed_molecule` / `st.add_molecule` | Structure 级吸附质放置：酸位、随机、杂原子附近 |
| | `place_co` / `st.add_co` | Structure 级 CO 放置 |
| | `read_template_molecule` / `normalize_molecule` | 内置 / 自定义模板读取、归一 |
| | `add_h` / `add_mol` | 沿方向放 H / 分子 |
| | `add_proton` | Brønsted 酸位 |
| | `add_adsorbed_molecule` / `batch_add_adsorbed_molecule` | 单点 / 批量吸附 |
| **并行** | `pararun` | N 进程执行 `f(*args)` |

---
---

# zeotools User Manual (English)

A numpy-style toolkit for zeolite structures: one `import`, every feature is a `zt.xxx` attribute.

> This English half mirrors the Chinese manual above; section numbers are identical.

```python
import zeotools as zt
import numpy as np
```

The package code is in `zeotools/` under the repository root. Run from the
repository root (or install with `pip install -e .`). Examples below assume the
IZA `.arc` models are in a directory you provide; replace the path below:

```python
from pathlib import Path
IZA = Path('iza_frameworks')   # replace with your IZA .arc folder
```

---

## Contents

0. [Quick start](#0-quick-start)
1. [The `Structure` container and file I/O](#1-the-structure-container-and-file-io)
2. [Cell geometry and the periodic table](#2-cell-geometry-and-the-periodic-table)
3. [Distances, bonds, supercells and rotations](#3-distances-bonds-supercells-and-rotations)
4. [Symmetry: space groups, primitive cell, inequivalent T sites](#4-symmetry-space-groups-primitive-cell-inequivalent-t-sites)
5. [Ring analysis](#5-ring-analysis)
6. [Topology identification (IZA framework codes)](#6-topology-identification-iza-framework-codes)
7. [Pore geometry: Zeo++ wrapper](#7-pore-geometry-zeo-wrapper)
8. [Built-in pore calculations (no Zeo++ required)](#8-built-in-pore-calculations-no-zeo-required)
9. [Natural tiles / SBU / CBU (tiling)](#9-natural-tiles--sbu--cbu-tiling)
10. [Window-ring tables (ringtable)](#10-window-ring-tables-ringtable)
11. [Molecular templates and adsorbate placement](#11-molecular-templates-and-adsorbate-placement)
12. [Parallel helper](#12-parallel-helper)
13. [Command-line interface](#13-command-line-interface)
14. [Benchmark results](#14-benchmark-results)
15. [Function inventory](#15-function-inventory)

---

## 0. Quick start

```python
import zeotools as zt

st = zt.read('ABW.arc')                 # any supported format -> Structure
print(st)                               # <Structure O=8 Si=4  a=...>
print(st.arc.head())                    # one atom per row: type/number/x/y/z

res = st.identify()                     # (= zt.identify(st))
print(res['code'], res['ambiguous'])    # ABW False
print(zt.report(res))                   # human-readable identification report

sizes, complete = st.ring_sizes(0)      # rings around T row 0
print(sizes, complete)                  # [4, 4, 6, 6, 6, 8] True

zt.pore_diameters(st)                   # Zeo++: {'Di': ..., 'Df': ..., 'Dif': ...}
```

Every analysis entry point is available both as a module function and as a
`Structure` method; a file only needs to be read once:

```python
st.fingerprint()
st.primitive()
st.inequivalent_T_sites()
st.tiling()
st.window_rings()
st.pore()
st.zeopp(['-res'])
st.add_proton(o_row)
st.add_molecule('nh3', prefer_heteroatom=False, seed=1)
st.add_molecule('pyridine', prefer_heteroatom=True, seed=2)
st.write('ABW_out.arc')
```

---

## 1. The `Structure` container and file I/O

`zt.read()` returns a `Structure`, the universal input of every function.

```python
st = zt.read('ABW.arc')            # or zt.read_structure('ABW.arc')
st.arc                             # pandas DataFrame: type/number/x/y/z [, charge]
st.abc                             # [a, b, c, alpha, beta, gamma] (degrees)
st.en                              # energy (None if absent in the file)
st.source_format                   # 'arc' / 'poscar' / 'cif' / ...
st.nframes, st.frame               # frame info for multi-frame files (XDATCAR)
st.atominfo()                      # -> st (computes element statistics)
st.atomtype, st.atomnumber         # ['O', 'Si'], [8, 4]
st.lattice()                       # 3x3 lattice matrix (= zt.abc2latt(st.abc))
st2 = st.copy()                    # deep copy
```

The analysis methods live on the `Structure` object, so later features operate
on the same in-memory object:

```python
st.framework()                     # keep only the T + O framework
st.identify(); st.fingerprint()    # topology identification
st.primitive()                     # spglib primitive cell -> (Structure, info)
st.inequivalent_T_sites()          # inequivalent T sites
st.ring_sizes(0)                   # ring sizes around a T site
st.shortest_ring_sizes(0)
st.ring_census(0)
st.find_T_rings(0)
st.find_all_rings()
st.tiling()                        # strong rings + natural tiles + SBU/CBU
st.window_rings()                  # strong window rings + apertures
st.pore()                          # built-in grid pore (not Zeo++)
st.zeopp(['-res'])                 # raw Zeo++ invocation
st.add_proton(o_row)               # Bronsted acid site
st.add_molecule('nh3', prefer_heteroatom=False, seed=1)
st.add_molecule('pyridine', prefer_heteroatom=True, seed=2)
st.add_molecule('nh3', mode='acid')     # legacy acid-site placement
st.add_co()                        # CO probe (Mn/Al/P centers only; [] on pure silica)
st.supercell(2, 1, 1)              # standard 2x1x1 repetition
st.write('ABW_out.arc')            # write using the Structure's own cell
```

### 1.1 `zt.read` / `zt.read_structure` — multi-format reader

Supported: `.arc`, `.car`, `POSCAR/CONTCAR`, `XDATCAR`, `.cif`, `.mol2`, `.mol`,
`.TrainStr`/`.str`. Pick a frame with `frame` for multi-frame files:

```python
st = zt.read('traj/XDATCAR', frame=3)      # 4th frame
st = zt.read('input.cif')
st = zt.read('POSCAR', fmt='poscar')       # fmt forces the format
```

Reading tolerance and errors: text is always read as UTF-8 with
`errors='replace'` (a stray bad byte no longer crashes the reader); a negative
`frame` raises `ValueError`; missing cell/PBC information produces a clear error
instead of silently returning a non-periodic structure; a negative POSCAR scale
factor is interpreted as a target volume; CIF uncertainty suffixes such as `(4)`
are stripped; a `.mol2` without an `@<TRIPOS>MOLECULE` header is scanned forward to
the next `@<TRIPOS>` block. On failure the CLI prints a single `error: ...` line
rather than a full Python traceback.

### 1.2 `zt.detect_format` / `zt.supported_formats`

```python
lines = open('ABW.arc', encoding='utf-8').read().splitlines()
zt.detect_format('ABW.arc', lines)   # 'arc'
zt.supported_formats()               # dict: {'arc': <reader>, 'car': ..., ...}
list(zt.supported_formats())         # ['arc', 'car', 'poscar', 'xdatcar', 'cif', 'mol2', 'mol', 'trainstr']
```

### 1.3 `zt.write_arc` / `zt.arcformat` / `zt.arcread`

```python
zt.write_arc('abw_out.arc', st)                 # write a Structure
zt.write_arc('abw_out.arc', st.arc, st.abc)     # or DataFrame + abc

text = zt.arcformat(st.arc, st.abc, en=0.0)     # arc text (string)

rd = zt.arcread(lines)                          # parse arc text lines
rd.arc, rd.abc, rd.en                           # -> DataFrame / cell / energy
```

### 1.4 `zt.concat` / `zt.deepcopy` / `zt.replace_atoms`

```python
fe = st.arc
both = zt.concat(fe, fe)                        # vertical concatenation
cp = zt.deepcopy(fe)                            # deep-copy DataFrame
al = zt.replace_atoms(fe, [0, 1], 'Al')         # rows 0,1 -> Al (make acid sites)
```

---

## 2. Cell geometry and the periodic table

```python
zt.PT.loc['Si']            # periodic-table row: number / radius / mass ...
'Si' in zt.T_ELEMENTS      # True -- the set of T atoms (Si/Al/P/Ga/Ge/B/...)

latt = zt.abc2latt(st.abc)         # (a,b,c,alpha,beta,gamma) -> 3x3 row-vector lattice
abc = zt.latt2abc(latt)            # inverse
frac = zt.car2dir(latt, st.arc[['x', 'y', 'z']].to_numpy(float))
cart = zt.dir2car(latt, frac)      # fractional <-> cartesian
```

Convention: `cart = frac @ latt` (row vectors); cartesian coordinates in `.arc` are
interpreted in the standard orientation of `abc2latt` (a along x, b in the xy-plane).

---

## 3. Distances, bonds, supercells and rotations

### 3.1 Distance matrices

```python
O = st.arc[st.arc['type'] == 'O']
T = st.arc[st.arc['type'] == 'Si']
d = zt.distanceMat(O, T)                       # plain distances, shape (len(O), len(T))
d2 = zt.distance_matrix(O, T)                  # same (another entry point)

latt = zt.abc2latt(st.abc)
dp = zt.distance_matrix_pbc(T, O, latt)        # PBC minimum-image distance, shape (len(T), len(O))
dp = zt.distance_matrix_pbc(T, O, latt, coords='cart')  # explicit coordinate type
```

### 3.2 `zt.find_neighbors` — neighbor lookup

Mind the semantics: `find_neighbors(distances, i, cutoff)` returns the **rows** bonded
to the atom of **column i** (distance within `(0.5, cutoff)`).

```python
T = st.arc[st.arc['type'] == 'Si']
O = st.arc[st.arc['type'] == 'O']
dp = zt.distance_matrix_pbc(T, O, zt.abc2latt(st.abc))   # rows T / cols O
nb = zt.find_neighbors(dp, 0, 2.0)      # T rows bonded to O#0 (Si-O ~1.6 A)
print(nb)                                # 2 Si
```

### 3.3 `zt.bondConnectionMat` — 0/1 bond matrix

```python
b_sio = zt.bondConnectionMat(O, T, factor=1.28)   # 0.4 < d < (r_i+r_j)*1.28
b_tt = zt.bondConnectionMat(T, T, factor=1.57)    # T-T bond criterion
```

### 3.4 `zt.supercell` — periodic-image supercell

`xyz=(n,n,n)` generates (2n+1)^3 images and adds a `relation` column pointing back
to the parent row:

```python
big = zt.supercell(st.arc, st.abc, xyz=(1, 1, 1))   # 27 images
len(big), big.columns                               # 27*12, [..., 'relation']
```

For a true `nx×ny×nz` expansion, use `Structure.supercell` / `zt.repeat_structure`,
which returns a new `Structure` with a correspondingly enlarged cell:

```python
big2 = st.supercell(2, 1, 1)
big2.abc[0] == 2 * st.abc[0]                        # True
len(big2.arc) == 2 * len(st.arc)                    # True
```

### 3.5 Rotation utilities

```python
v = np.array([0.0, 0.0, 1.0])
r, s, f = zt.xyz_to_rsf(v)                 # polar coordinates (r, theta, phi)
R = zt.rotation_matrix(s, f)               # rotation mapping +z to v
Rback = zt.rotation_back_matrix(s, f)      # inverse rotation

rot = zt.rotate(st.arc, R)                 # rotate the whole atom table
rot = zt.rotate_to_vector(st.arc, v)       # rotate onto v in one call
rot = zt.rotate_axis(st.arc, v, 45)        # rotate 45 deg about v
Rz = zt.rotation_matrix_axis(v, 45)        # matrix only
```

`find_non_collision_rotation`: try rotations about an axis and return the first pose
that does not collide with the framework (coordinates converted to fractional and
shifted to the anchor):

```python
mol = zt.read_template_molecule('nh3')
latt = zt.abc2latt(st.abc)
env = st.arc.copy()
env[['x', 'y', 'z']] = zt.car2dir(latt, env[['x', 'y', 'z']].to_numpy(float))
got = zt.find_non_collision_rotation(
    mol, env, latt, [0, 0, 1], [0, 45, 90, 135],   # axis, trial angles
    [0.5, 0.3, 0.2], 1.4)                          # anchor (fractional), collision threshold
print(got is None or len(got))                     # DataFrame or None
```

---

## 4. Symmetry: space groups, primitive cell, inequivalent T sites

### 4.1 `zt.spacegroup` / `zt.symget`

```python
ds = st.spacegroup(threshold=1.0)       # framework cell (T+O, unified T)
ds = zt.spacegroup(st, threshold=1.0)   # same; accepts a Structure or path
zt.symget(ds, 'number')          # 74
zt.symget(ds, 'international')   # 'Imma'
zt.symget(ds, 'wyckoffs')        # Wyckoff letters (one per atom)
zt.symget(ds, 'equivalent_atoms')

# The legacy three-argument call (any raw spglib cell) still works:
latt = zt.abc2latt(st.abc)
frac = zt.car2dir(latt, st.arc[['x', 'y', 'z']].to_numpy(float))
nums = st.arc['number'].to_numpy(int)
ds = zt.spacegroup(latt, frac, nums, threshold=1.0)
```

### 4.2 `zt.framework_atoms` / `zt.framework_cell`

Framework = T cations + O; guests/templates/H are dropped automatically.

```python
mask = zt.framework_atoms(st)          # boolean mask (pass a Structure)
fw = st.framework()                    # new Structure with only T + O
latt, frac, nums, sub = zt.framework_cell(st)   # 4-tuple
len(frac) == len(sub)                  # number of framework atoms
```

### 4.3 `zt.primitive_cell` — primitive cell (translation folding, no geometric idealization)

```python
prim, info = st.primitive()            # equivalent to zt.primitive_cell(st)
print(info)   # {'ok': True, 'symprec': 1.0, 'method': 'translations', 'n_T': 4}
```

IZA models are already primitive; a supercell input is folded back while keeping the
original geometry:

```python
big = st.supercell(3, 3, 3)            # standard 3x3x3 repetition with enlarged cell
prim2, info2 = big.primitive()         # 3x3x3 -> primitive cell
len(prim2.arc) == len(st.arc)          # True
```

This is why the topology fingerprint is invariant to cell size, shape and atom order.

### 4.4 `zt.inequivalent_T_sites` — inequivalent T sites

```python
ds, sites, note = prim.inequivalent_T_sites(unify_T=True)
for s in sites:
    print(s['rep'], s['wyckoff'], s['count'])
    # s = {'eq': int, 'rep': df.arc row, 'members': [rows...],
    #      'wyckoff': 'h', 'count': orbit size}
```

`unify_T=True` treats all T elements as one species (topological symmetry); `False`
distinguishes them by element.

### 4.5 `zt.cell_to_structure`

```python
st3 = zt.cell_to_structure(latt, frac, nums)   # spglib cell -> Structure
```

---

## 5. Ring analysis

Two complementary algorithms:

- **Classic getTring** (`ring_sizes` / `find_T_rings` / `getRingInfo`): finds rings per
  neighbor pair, filters by angle rules, and enlarges the supercell automatically
  when needed;
- **Deterministic shortest rings** (`shortest_ring_sizes`): BFS on the infinite
  periodic T graph, taking the shortest ring for each neighbor pair — this is what
  the fingerprint uses, and the result is independent of the cell shape.

### 5.1 `zt.ring_sizes` — sizes of the 6 rings around a T site

```python
sizes, complete = st.ring_sizes(0)   # row 0 is a T atom (= zt.ring_sizes(st, 0))
print(sizes, complete)               # ABW: [4, 4, 6, 6, 6, 8] True
```

### 5.2 `zt.shortest_ring_sizes` / `zt.ring_census`

```python
ss, comp, level = st.shortest_ring_sizes(0)
print(ss, comp, level)               # [4, 4, 6, 6, 6, 8] True 0

cen = st.ring_census(0)              # distinct rings through that T (<= 8-membered)
print(cen)                           # ABW: {3:0, 4:2, 5:0, 6:6, 7:0, 8:32}
```

Note: the two algorithms can give different ring-size multisets for the same
structure (the classic one keeps one "most pore-like" ring per neighbor pair, the
shortest-ring one takes the shortest). CHA comparison: `ring_sizes -> [4,4,4,6,8,8]`,
`shortest_ring_sizes -> [4,4,4,6,6,8]`.

### 5.3 `zt.find_T_rings` / `zt.rings_for_site`

```python
rings, superT, t_arc_index, level, complete = st.find_T_rings(0)
# rings: [{'pair': (T_i,T_j), 'size': 8, 'ring': [superT rows...],
#          'angle': ..., 'dist': ..., 'T_bond_center': ...}, ...]
for r in rings:
    print(r['size'])
```

`rings_for_site` is the same function (explicit alias); the supercell level starts at
0 and is raised to level 1 (27 images) / level 2 (125 images) when fewer than
`need=6` rings are found.

### 5.4 Classic stack: `getT_T` + `centre_row` + `getRingInfo` + `find_cycles`

```python
T_T, disMatT_T, superT, t_arc_index = zt.getT_T(st, level=1)  # (2+1)^3 supercell
xyz = st.arc.loc[0, ['x', 'y', 'z']].to_numpy(float)
sT = zt.centre_row(superT, t_arc_index.index(0), 0, xyz)      # central T row index
data = zt.getRingInfo(sT, T_T, disMatT_T, superT)
print(len(data), [r['size'] for r in data])   # 5 [4,4,6,6,6] (8-rings need a larger supercell)

cycles = zt.find_cycles(T_T, disMatT_T, sT, 4)   # all 4-membered T rings
```

### 5.5 `zt.find_all_rings` — all distinct rings in the structure

```python
allrings, superT, t_arc_index, report = st.find_all_rings()
print(len(allrings), {r['size'] for r in allrings})   # 18 {4, 6, 8}
print(zt.fmt_ring_line(allrings[0]))                  # one-line readable description
site0 = [r for r in allrings if 0 in r['ring_arc']]
zt.write_ring_arcs('ABW', 0, site0, st, 'rings_out')  # write arc files for visualization
```

---

## 6. Topology identification (IZA framework codes)

### 6.1 `zt.identify` / `zt.report`

Input may be a file path or a `Structure`. Returns:

```python
st = zt.read('ABW.arc')
res = st.identify()             # equivalent to zt.identify(st)
res['code']          # 'ABW'
res['confidence']    # deciding stage: 'spacegroup' / 'n_asym_T' / 'n_T_primitive' /
                     #                 'rings' / 'ring_census'; 'ambiguous' when tied
res['ambiguous']     # whether several candidates remain tied
# Degenerate / non-zeolite inputs (single atom, pure O, diamond, empty structure,
# degenerate cell) are not forced onto a code: code=None, confidence='no_match',
# with the reason in res['notes'].
res['candidates']    # [{code, ring_score, crystal_system, essential_rings_iza, ...}]
res['fingerprint']   # full fingerprint (see 6.2)
res['stages']        # how many candidates survive each stage
res['notes']         # stage-skipping notes
print(zt.report(res))
```

Sample `zt.report(res)` output:

```
framework : ABW   [confidence: n_asym_T]
primitive : sg #74 Imma, 4 T atoms, 1 inequivalent T
  T site wyckoff h  x4   rings [4, 4, 6, 6, 6, 8]
  candidate ABW  rings-IZA=8^1·6^1·4^1  t-kdq
```

### 6.2 `zt.framework_fingerprint` — fingerprint

```python
cha = zt.read('CHA.arc')
fp = cha.fingerprint()               # equivalent to zt.framework_fingerprint(cha)
fp['spacegroup']          # {'number': 166, 'symbol': 'R-3m', 'symprec': 1.0}
fp['n_asym_T']            # 1
fp['n_T_primitive']       # 12
fp['sites'][0]
# {'wyckoff': 'i', 'count': 12, 'rings': [4,4,4,6,6,8],
#  'ring_complete': True, 'census': {3:0,4:3,5:0,6:7,7:0,8:40}, 'level': 0}
fp['primitive_abc'], fp['primitive_from_input']
```

Cascade order: space-group number -> number of inequivalent T sites -> number of T
atoms in the primitive cell -> multiset of 6-ring signatures -> ring census
(separates stacking variants such as EAB/ERI) -> report remaining ties together.

### 6.3 Database: `load_database` / `build_database` / `list_frameworks` / `iza_metadata`

```python
db = zt.load_database()                # built-in fingerprints of the 233 IZA frameworks
res = cha.identify(db=db)             # passing db explicitly skips a disk load
zt.list_frameworks(db)[:5]             # ['ABW', 'ACO', 'AEI', 'AEL', 'AEN']

meta = zt.iza_metadata()               # IZA reference table (crystal system/space group/rings...)
meta['CHA']['essential_rings_iza']     # '8^1·6^1·4^2'

# Rebuild the database (resumable; uses multiprocessing)
zt.build_database(IZA, out='my_db.json', workers=8)   # IZA folder must contain <CODE>.arc files
```

---

## 7. Pore geometry: Zeo++ wrapper

Backed by the bundled Zeo++ 0.3 Windows binary `network.exe`
(`zeotools/bin/zeopp/`); on other platforms, build Zeo++ and point the
`ZEOPP_NETWORK` environment variable at the `network` executable. If that
variable points to a missing file, a `FileNotFoundError` is raised instead of
silently falling back to the bundled binary.

```python
st = zt.read('CHA.arc')              # the same Structure feeds the calls below
zt.zeopp.network_binary()            # full binary path (raises if not found)

zt.pore_diameters(st)                # -res  -> {'Di': 7.05, 'Df': 3.38, 'Dif': 7.0}
zt.surface_area(st, probe=1.2)       # -sa   -> {'ASA_A2', 'ASA_m2_cm3', 'ASA_m2_g',
                                     #          'NASA_A2', ...}
zt.volumes(st, probe=1.2)            # -vol  -> {'AV_A3', 'AV_fraction', 'AV_cm3_g',
                                     #          'NAV_A3', 'POAV_A3', 'PONAV_A3', ...}
zt.channels(st, probe=1.2)           # -chan -> {'n_channels', 'dimensionality',
                                     #          'channels': [...], 'raw'}
zt.psd(st, samples=2000)             # -psd  -> {'bin_size', 'bins': [(r,count,...)]}
```

Run raw Zeo++ arguments and get the output files:

```python
out = st.zeopp(['-res'])             # equivalent to zt.zeopp.run(st, ['-res'])
out['.res']                          # .res text (returncode may be non-zero on Windows;
                                     #  trust the output files, not the returncode)

zt.zeopp.write_cssr(st, 'CHA.cssr')  # convert to CSSR readable by Zeo++
zt.zeopp.write_radfile('rad.rad')    # radius-override file from the periodic table
zt.pore_diameters(st, radfile='rad.rad')
```

---

## 8. Built-in pore calculations (no Zeo++ required)

The package has its own grid implementation (consistent with Zeo++ conventions). CLI:

```bash
python -m zeotools.pore FAU.arc --features res,chan,sa,vol,psd --grid 0.25
```

As a library, the `Structure` method is the recommended entry point:

```python
st = zt.read('CHA.arc')
res = st.pore(features='res,chan,sa,vol,psd', grid=0.25, probe=1.2)
# res['pore_diameters'] -> {'Di', 'Df', 'Dif', 'rf'}
# res['channels']       -> {'n_channels', 'n_pockets', 'dimensionality', ...}
# res['surface_area']   -> {'ASA_A2', 'ASA_m2_cm3', 'ASA_m2_g', 'NASA_A2', ...}
# res['volumes']        -> {'void', 'void_fraction', 'AV', 'NAV', 'POAV', ...}
# res['psd']            -> {'bins': [(lo, hi, count, fraction), ...]}

zt.pore.analyse(st, features='res')   # module-level entry point (paths also work)
```

The low-level grid interface remains available for custom distance fields or
reusable radius tables:

```python
from zeotools import pore as ztp
import numpy as np

st = zt.read('CHA.arc')
latt = zt.abc2latt(st.abc)

cart, types, n_dropped = ztp.framework_atoms(st)      # framework atoms (guests dropped)
radii = ztp.load_radii('vdwradius')                   # element -> radius table
atom_rad = np.array([radii[t] for t in types])

n = tuple(max(int(np.ceil(st.abc[i] / 0.25)), 4) for i in range(3))  # grid size
grid_dV = abs(np.linalg.det(latt)) / (n[0]*n[1]*n[2])                # voxel volume
D = ztp.distance_field(latt, n, cart, atom_rad)   # distance to the nearest atom surface

res = ztp.pore_diameters(D, grid_dV)              # {'Di','Df','Dif','rf'}
vol = ztp.volumes(D, latt, n, 1.2, grid_dV)       # {'AV','NAV','POAV','PONAV','void'}
comps, labels, mask = ztp.level_set(D, 1.2)       # connectivity of the {D>=r} surface
chans, pocks, n_noise = ztp.find_channels(D, 1.2, grid_dV)
asa, nasa = ztp.surface_area(D, latt, n, cart, atom_rad, 1.2, grid_dV,
                             n_samples=2000)      # accessible / non-accessible area
hist, edges = ztp.psd(D, n_bins=60)               # pore-size distribution histogram
```

Warning — name clash: `zt.pore_diameters` (top level) = **Zeo++**;
`zt.pore.pore_diameters(D, ...)` = **built-in grid version**, taking a distance
field `D`.

---

## 9. Natural tiles / SBU / CBU (tiling)

Strong rings -> natural tiles -> CBU/SBU units.

```python
st = zt.read('ABW.arc')
res = st.tiling()                    # equivalent to zt.tiling.compute(st)
res['n_T']                           # number of T atoms
res['strong_counts']                 # {ring size: number of strong rings}
res['tiles']                         # [{label, cbu, V, E, F, face_symbol, count}, ...]
# ABW: [{'label': 't-kdq', 'V': 14, 'E': 18, 'F': 6, 'face_symbol': '[42.62.82]', ...}]
res['sbus']                          # {'4': 2, '6': 2, '8': 2, '4-1': 16, '6-2': 8, ...}
```

`label` is matched against the IZA natural-tiling signature table (ABW → `t-kdq`,
SOD → `t-toc`, CHA → `t-cha` + `t-hpr`, FAU → `t-fau` + `t-toc` + `t-hpr`);
`None` if unmatched. VFI yields 5 tile kinds / 94 instances, but only `[63]`
matches `t-kah` (×18); the other four (`[65]`×4, `[4.63]`×24, `[42.62]`×12,
`[4.62]`×36) are not in the signature table yet and carry `label=None`. Group
tiles by `face_symbol`, not `label`, when counting kinds — several `None`
entries would otherwise collapse into one.

The default `ring_max=12` enumerates cycles only up to size 12 — covering the
common IZA natural-tile faces and SBUs. `tile_ring_max=12` additionally restricts
the faces used for tile assembly to size ≤12 so 16/18-rings cannot interfere with
cage growth. Caveat: tiles whose faces exceed 12 are excluded (they may be missed,
with `label=None` or absent), and the IZA signature table does not cover every tile
(e.g. 4 of VFI's 5 tile kinds). Measured: ABW ≈2 s, SOD ≈5 s, CHA ≈15 s,
VFI ≈115 s, FAU ≈83 s. For the
full GF(2) strong-ring set (including 14/16/18-rings) pass `ring_max=18` explicitly,
but large conventional cells such as MFI (96 T) become much slower and
memory-hungry; a performance warning is emitted when more than 20000 cycles are
enumerated. `verbose=True` (or CLI `--detail`) prints per-stage progress.

Algorithm boundaries: ring enumeration runs on a 3x3x3 (±1 image) T supercell, so
cycles wrapping around three or more cells are not captured; tile seeding tries
several distances along each ring normal (0.9-8.5 A) to catch both thin tiles and
large cages; `bends_inward` is a permissive dihedral heuristic (any accepted
neighbour suffices), with the final closed-surface + Euler check rejecting bad
assemblies. `any` rather than `all` is deliberate: natural tiles need not be
convex, so requiring every neighbour to bend inwards rejects valid assemblies
(measured: switching to `all` drops VFI's `[4.62]` instances from 36 to 24,
94→82 overall, with the other frameworks unchanged).

Printed report:

```python
zt.tiling.analyse(st)                              # default ring_max=12
zt.tiling.analyse(st, ring_max=18, verbose=True)   # full strong rings + progress
```

In the report, `rings enumerated` counts ALL enumerated cycles (not strong rings);
`strong rings` is the GF(2) strong-ring total. The two numbers use different
definitions — do not confuse them.

Low-level interface (T supercell graph):

```python
superT, adj, rel, t_arc_index, images = zt.tiling.build_t_graph(st, level=1)
# superT: supercell rows (with relation), adj: adjacency lists, images: image (i,j,k) of each row
```

---

## 10. Window-ring tables (ringtable)

IZA characteristic-ring reference table plus strong-window-ring geometry.

```python
st = zt.read('CHA.arc')
rs = st.window_rings(sizes=(4, 6, 8))    # (= zt.ringtable.window_rings(st, ...))
for r in rs:
    print(r['size'], r['ring_serial'], round(r['aperture'], 3))
# Each dict contains:
#   size          ring size (number of T atoms)
#   ring_arc      0-based rows of the T atoms in the original st.arc
#   ring_serial   1-based serial numbers for comparison with .arc
#   images        periodic image (i, j, k) of each ring atom
#   xyz           unwrapped ring coordinates for drawing / angle analysis
#   center        ring center
#   normal        ring-plane normal
#   aperture      O-plane aperture (A)
```

`window_rings` reuses the periodic T-graph and strong-ring filter from
`tiling` and returns translation-distinct ring kinds.  With the default
`level=1`, a 3x3x3 neighborhood of the central cell is checked.  The default
sizes are `(6, 8, 10, 12)`; ABW/CHA/FAU/BEA normally finish in seconds, while
very large conventional cells or 12/14-ring filtering can still be expensive.

IZA characteristic-ring table:

```python
iza = zt.ringtable.load_iza()          # characteristic rings of 226 IZA frameworks
iza['CHA']
# {'iza_code': 'CHA', 'sizes': [4, 6, 8], 'max': 8,
#  'counts': {'4': 2, '6': 1, '8': 1}}
```

A missing reference file or corrupted JSON raises immediately; when `process`
finds no IZA record for a framework it falls back to
`FALLBACK_SIZES = [6, 8, 10, 12]` and emits a `UserWarning` instead of
degrading silently.

The low-level interface (legacy arc parsing + classic window-ring enumeration)
remains available:

```python
pbc, atoms = zt.ringtable.parse_arc('CHA.arc')   # (PBC lines, [(id, element, x, y, z)...])
L = zt.ringtable.lattice(pbc)                    # 3x3 lattice
d = zt.ringtable.mic(L, np.array([1.02, 0.0, 0.0]))   # minimum-image vector

types = [a[1] for a in atoms]
xyz_all = np.array([a[2:] for a in atoms])
t_idx = [i for i, t in enumerate(types) if t in zt.T_ELEMENTS]
o_idx = [i for i, t in enumerate(types) if t == 'O']
T_xyz = xyz_all[t_idx]
D = np.linalg.norm(zt.ringtable.mic(
    L, T_xyz[:, None, :] - T_xyz[None, :, :]), axis=2)
adj = [list(np.where((D[i] < 3.4) & (D[i] > 0.1))[0]) for i in range(len(T_xyz))]

finder = zt.ringtable.RingFinder(T_xyz, adj, L, max_len=8)
finder.run(min_len=6)                            # 6..8-membered T rings
for path, coords in finder.cycles:
    got = zt.ringtable.classify(path, coords, T_xyz, o_idx, xyz_all, L)
    if got is not None:                          # strong window ring
        center, normal, aperture = got           # ring center, normal, O-plane aperture
        break
```

Batch generation of the whole window-ring table (expert interface; the first
argument is a directory of `<CODE>/<CODE>.arc`):

```python
# zt.ringtable.process(code='CHA', src_dir=IZA, super_root=None, iza=iza)
```

---

## 11. Molecular templates and adsorbate placement

The package ships all 66 built-in templates in a single file,
`zeotools/data/templates.json` (one record per template: `abc`, `en` and
`atoms` rows `[type, number, x, y, z, charge]`, with coordinates copied
verbatim from the original `.arc` files, plus an optional `anchor` giving the
row index of the binding atom, default 0). Call
`zt.list_templates()` for the full catalogue:

```text
acetaldehyde, acetic_acid, acetone, acetonitrile, acetylene, acrolein, allene,
ammonia, argon, benzene, butadiene_1_3, carbon_dioxide, carbon_monoxide,
carbonyl_sulfide, dimethyl_ether, dimethyl_sulfide, dimethylamine, ethane,
ethanol, ethyl_acetate, ethyl_formate, ethyl_methyl_ether, ethylamine, ethylene,
ethylene_oxide, ethylmethylamine, formaldehyde, formic_acid, helium, hydrogen,
hydrogen_cyanide, hydrogen_sulfide, isobutane, isopropanol, isopropylamine,
krypton, methane, methanethiol, methanol, methyl_acetate, methyl_formate,
methylamine, n_butane, n_propanol, n_propylamine, neon, nitric_oxide, nitrogen,
nitrogen_dioxide, oxygen, propanal, propane, propionic_acid, propionitrile,
propylene, propylene_oxide, propyne, pyridine, sulfur_dioxide, toluene,
trimethylamine, water, xenon, xylene_m, xylene_o, xylene_p
```

Legacy names `h2o`, `co`, `nh3`, `c2h4`, `c2h4o`, `c3h6` remain as aliases for
`water`, `carbon_monoxide`, `ammonia`, `ethylene`, `acetaldehyde`, and
`propylene`. Common formula aliases such as `co2`, `ch4`, and `c2h5oh` are also
accepted. Note that the old `c2h4o` template is **acetaldehyde**, not ethylene
oxide; use `ethylene_oxide` explicitly for the epoxide. Diethyl ether is C4H10O
and is not in the current 66-template set. The old `c2h5n` template was removed
with the other legacy files: its composition was N1C2H5 with two hydrogens
missing on the middle carbon, i.e. an incomplete ethylamine skeleton, so use
`ethylamine` (C2H7N, NH2-CH2-CH3) instead. A genuine C2H5N species such as
aziridine is not in the set; supply your own `.arc` via `template_path`.

If the requested molecule is already built in, use its name directly. If it is
not built in, point the code at a directory of user `.arc` templates or at one
file.

```python
zt.list_templates()                     # 66 built-in names

# Built-in lookup first; for missing names, search template_dir for *.arc.
mol = zt.read_template_molecule('nh3')
mol = zt.read_template_molecule('ammonia')
mol = zt.read_template_molecule('co2')  # alias for carbon_dioxide
mol = zt.read_template_molecule('mysmallmol',
                                template_dir='templates',
                                anchor_index=0)
```

`anchor_index` selects the template atom placed at the anchor point. Left unset
(`None`, the default) it comes from the built-in record's `anchor` (row 0 when
absent), or row 0 for a custom file. `carbon_monoxide` declares `anchor=1`, so
the **C end** points at the binding site: the atom order stays the LASP-validated
O, C and only the anchor metadata changed, which makes `add_molecule('co')` and
`place_co` agree. The row actually used is reported as `info['template_anchor']`.
`anchor_neighbors` controls how many nearest template atoms define the
orientation; for custom templates it is inferred from covalent radii unless set.

### 11.1 `zt.add_h` / `zt.add_mol` — place atoms/molecules along a direction

```python
h = zt.add_h(np.array([1.0, 0.0, 0.0]), distance=0.98)   # single H
nh3 = zt.add_mol(np.array([0.0, 1.0, 0.0]), mol, distance=1.9)  # template along +y at 1.9 A
```

### 11.2 `Structure.add_proton` — build a Bronsted acid site

```python
o_rows = st.arc.index[st.arc['type'] == 'O']
host = st.add_proton(int(o_rows[0]))     # add H on O along the T-O-T bisector
(host.arc['type'] == 'H').sum()          # 1
host.write('host.arc')                   # (= zt.write_arc('host.arc', host))
```

### 11.3 `Structure.add_molecule` — random placement or heteroatom-directed placement

`st.add_molecule(...)` defaults to collision-free random placement. With
`prefer_heteroatom=True`, only **framework atoms** are inspected; if the
framework contains atoms other than Si/O, the guest is placed as close as
practical to those heteroatoms. If the framework has no heteroatoms, the method
falls back to random placement. All modes use periodic minimum-image collision
checks with `collision_threshold`.

```python
# Random collision-free placement.
complex = host.add_molecule(
    'nh3',
    prefer_heteroatom=False,
    collision_threshold=1.4,
    seed=1)

# Heteroatom-directed placement; pyridine is built in.
complex = host.add_molecule(
    'pyridine',
    prefer_heteroatom=True,
    collision_threshold=1.4,
    placement_length=3.0,
    seed=2)

# Legacy acid-site placement.
acid_complex = host.add_molecule('nh3', mode='acid')
```

Pass `return_info=True` to inspect placement diagnostics:

```python
complex, info = host.add_molecule('nh3', prefer_heteroatom=True,
                                  seed=2, return_info=True)
info['mode']                       # 'random' / 'heteroatom' / 'acid'
info['template_path']              # 'builtin:<name>', or the custom .arc path
info['guest_heteroatom_distance']  # nearest guest-heteroatom distance
info['o_index'] / info['t_index']  # acid mode: full-structure rows of O/T
info['target_index']               # heteroatom mode: full-structure row of target
info['idH']                        # full-structure row of the first H in the output
```

All indices are full-structure rows (no longer O/T subset positions). Placement
preserves the host `charge` column (guest atoms get 0), and derived Structures keep
`nframes`/`frame`. Failure convention: the module function `place_adsorbed_molecule`
and the batch `add_adsorbed_molecule` emit a `UserWarning` (whose text never
suggests the mode that just failed), while `Structure.add_molecule` raises
`ValueError`.

`zt.place_adsorbed_molecule(st, ...)` keeps the module-level default as
`mode='acid'` and returns `None` when no collision-free placement fits, emitting a
`UserWarning` that explains why (pure-silica hosts have no acid site; try
`mode='random'` / `'heteroatom'`, or pass `return_info=True` for diagnostics — the
warning is suppressed when `return_info=True` is already set). The `Structure`
method defaults to the new random/heteroatom switch and raises if it fails.

```python
out = zt.place_adsorbed_molecule(host, 'nh3', mode='acid')
out, info = zt.place_adsorbed_molecule(host, 'nh3', mode='random',
                                       seed=1, return_info=True)
```

The file workflow remains available. It defaults to acid-site placement, but the
new modes can be requested explicitly:

```python
res = zt.add_adsorbed_molecule(
    'host', input_dir='.', output_dir='ads_out',
    molecule_name='nh3',
    collision_threshold=1.4, placement_length=2.7)

res = zt.add_adsorbed_molecule(
    'host', input_dir='.', output_dir='ads_out',
    molecule_name='pyridine',
    prefer_heteroatom=True, seed=3)
res['success'], res['output']
```

### 11.4 `zt.batch_add_adsorbed_molecule` — batch over a directory

```python
results = zt.batch_add_adsorbed_molecule(
    'acid_sites', output_dir='ads_out', molecule_name='h2o', Ncore=4)
[ r['success'] for r in results ]
```

`seed` is offset per file (sorted by name; the k-th file uses `seed+k`), so
runs are reproducible while placements stay independent across structures;
with `seed=None` each file draws its own randomness.

### 11.5 `Structure.add_co` — try CO placement at each Mn/Al/P center

Only meaningful for frameworks containing Mn/Al/P. Pure-silica ABW/CHA have no
such centers and return an empty list `[]` (do not index `placements[0]` directly
— that raises IndexError).

```python
placements = st.add_co()              # [(T arc row, new Structure), ...]
len(placements)
if placements:                        # empty on pure silica; guard before indexing
    placements[0][1].arc.tail()
```

`zt.place_co(st)` accepts a path or a `Structure`; the returned `T_arc_row` is a
full-structure row. `centers` defaults to `('Mn','Al','P')` (deliberately these
centers, not all `T_ELEMENTS`) and can be overridden. The legacy
`zt.add_co(input_dir=..., output_dir=...)` file-writing workflow (reads MnO.arc)
remains available.

---

## 12. Parallel helper

```python
def area(x):
    return x * x

zt.pararun(area, [(1,), (2,), (3,)], Ncore=2)   # [1, 4, 9]
```

`Ncore<=1` runs serially in the current process and spawns nothing, so the calling
script needs **no** `if __name__ == '__main__'` guard (same for
`batch_add_adsorbed_molecule(..., Ncore=1)`). With `Ncore>1`, Windows/macOS use
spawn: the target function must be defined at module top level (not a
lambda/closure) and the call must be inside `if __name__ == '__main__'`, otherwise
every child re-runs the whole script; `pararun` then raises one clear message
instead of recursing endlessly.

---

## 13. Command-line interface

Run from the repository root (the directory containing `pyproject.toml`); after
`pip install -e .` it can be run from any directory:

```bash
python -m zeotools identify ABW.arc           # topology identification report
python -m zeotools fingerprint CHA.arc        # full fingerprint (JSON)
python -m zeotools info ABW.arc               # structure info (elements/cell/energy)
python -m zeotools rings CHA.arc              # rings around each inequivalent T site
python -m zeotools tiling ABW.arc             # strong rings + tiles + SBU/CBU
python -m zeotools tiling CHA.arc --detail    # print per-stage progress
python -m zeotools tiling FAU.arc --ring-max 18  # full GF(2) strong rings (slower)
python -m zeotools pore FAU.arc --probe 1.2   # Zeo++ res/vol/sa/chan
python -m zeotools db <IZA folder> --workers 8  # rebuild the topology fingerprint database
```

`identify` / `fingerprint` / `info` / `rings` / `tiling` / `pore` all accept
`--frame N` (pick frame N of a multi-frame file; default 0). On failure the CLI
prints a single `error: ...` line to stderr and exits with code 1 (missing files,
unrecognised formats, etc. no longer dump a full traceback). The `pore` subcommand
prints only parsed numbers and strips Zeo++ `raw*` text to avoid flooding stdout.
When capturing CLI output with `subprocess`, pass `encoding='utf-8'` explicitly:
the CLI always writes UTF-8, while `text=True` decodes with the system locale
(GBK on Chinese Windows) and raises `UnicodeDecodeError` on non-ASCII paths.

Built-in pore calculations (not Zeo++):

```bash
python -m zeotools.pore FAU.arc --features res,chan,sa,vol,psd --grid 0.25
```

---

## 14. Benchmark results

Benchmark suites were run in the development workspace (generator scripts,
structures and results are not shipped with the package):

| Round | Test set | Primitive cells | Random supercells | Overall accuracy |
| --- | --- | --- | --- | --- |
| 1 (seed 20261130) | 699 structures | 233/233 | 2 per framework, multipliers 2-18, 466 | **100%** |
| 2 (seed 410244) | 1165 structures | 233/233 | 4 per framework, every multiplier 2-20, 932 | **100%** |

- All 233 IZA frameworks covered; every result is a unique identification (no
  ambiguous, no errors);
- Round 2 widened the supercell directions: elongated (e.g. 1x1x13), flat (4x5x1)
  and balanced (2x2x5) — 149 distinct (m,n,k) shapes, and every integer volume
  multiplier 2-20 is represented;
- Reproduction notes: the benchmark scripts stayed in the development workspace
  and are not shipped with the package.

---

## 15. Function inventory

| Module | Functions / objects | One-liner |
| --- | --- | --- |
| **Structure** | `Structure` | universal structure container (`.arc/.abc/.en`) |
| | `Structure` methods | identification / rings / tiling / window rings / pores / adsorbates / writing |
| | `read` / `read_structure` | multi-format reader (arc/car/POSCAR/XDATCAR/cif/mol2/mol/str) |
| | `as_structure` / `repeat_structure` | normalize to Structure / standard nx×ny×nz repetition |
| | `detect_format` / `supported_formats` | format detection / supported-format map (dict) |
| | `write_arc` / `arcformat` / `arcread` | arc writer / text serializer / line parser |
| | `concat` / `deepcopy` / `replace_atoms` | concatenate / deep-copy / change elements |
| **Periodic table** | `PT` / `T_ELEMENTS` | periodic table / T-element set |
| | `abc2latt` / `latt2abc` | cell parameters <-> lattice matrix |
| | `dir2car` / `car2dir` | fractional <-> cartesian |
| **Geometry** | `distanceMat` / `distance_matrix` | plain distance matrix |
| | `distance_matrix_pbc` | PBC minimum-image distance |
| | `find_neighbors` | neighbor lookup from a distance matrix (column index) |
| | `bondConnectionMat` | 0/1 bond matrix |
| | `supercell` | (2n+1)^3 periodic images |
| | `xyz_to_rsf` / `rotation_matrix` / `rotation_back_matrix` | polar coordinates / rotation matrices |
| | `rotate` / `rotate_to_vector` / `rotation_matrix_axis` / `rotate_axis` | rotate atom tables |
| | `find_non_collision_rotation` | collision-free rotation of a molecule |
| **Symmetry** | `spacegroup` / `symget` | spglib dataset / field access |
| | `framework_atoms` / `framework_cell` | framework mask / framework cell |
| | `primitive_cell` | translation-folded primitive cell (geometry-preserving) |
| | `inequivalent_T_sites` | inequivalent T sites |
| | `cell_to_structure` | spglib cell -> Structure |
| **Rings** | `ring_sizes` | ring sizes around a T site (classic getTring) |
| | `shortest_ring_sizes` | shortest ring per neighbor pair (deterministic) |
| | `ring_census` | distinct rings through a T (<= 8-membered) |
| | `find_T_rings` / `rings_for_site` | all rings of one site (auto supercell) |
| | `getT_T` / `centre_row` / `getRingInfo` / `find_cycles` | classic getTring stack |
| | `find_all_rings` / `fmt_ring_line` / `write_ring_arcs` | all rings / print / export |
| **Topology** | `identify` / `report` | identify IZA code / report |
| | `framework_fingerprint` | topology fingerprint |
| | `load_database` / `build_database` / `list_frameworks` / `iza_metadata` | fingerprint database |
| **Zeo++** | `pore_diameters` / `surface_area` / `volumes` / `channels` / `psd` | top level (Zeo++) |
| | `zeopp.network_binary` / `zeopp.run` | binary / raw invocation |
| | `zeopp.write_cssr` / `zeopp.write_radfile` | CSSR / radius file |
| **Built-in pore** | `pore.analyse` / `st.pore` | Structure-level pore size, volume, surface, channels, PSD |
| | `pore.load_radii` / `pore.framework_atoms` / `pore.distance_field` | radii / framework / distance field |
| | `pore.pore_diameters` / `pore.volumes` / `pore.surface_area` | Di/Df, pore volume, surface area |
| | `pore.level_set` / `pore.find_channels` / `pore.psd` | connectivity / channels / PSD |
| **Tiling** | `tiling.compute` / `tiling.analyse` | strong rings + tiles + SBU/CBU (dict / print) |
| | `tiling.build_t_graph` | T supercell graph |
| **Ring tables** | `ringtable.window_rings` / `st.window_rings` | Structure-level strong window rings + O-plane apertures |
| | `ringtable.load_iza` | IZA characteristic-ring table |
| | `ringtable.parse_arc` / `lattice` / `mic` | arc parser / lattice / minimum image |
| | `ringtable.RingFinder` / `classify` / `process` | ring enumeration / strong-ring test / batch build |
| **Molecules/adsorption** | `place_adsorbed_molecule` / `st.add_molecule` | acid-site, random, or heteroatom-directed adsorbate placement |
| | `place_co` / `st.add_co` | Structure-level CO placement |
| | `read_template_molecule` / `normalize_molecule` | read / normalize built-in or custom templates |
| | `add_h` / `add_mol` | place H / molecule along a direction |
| | `add_proton` | Bronsted acid site |
| | `add_adsorbed_molecule` / `batch_add_adsorbed_molecule` | single / batch adsorption |
| **Parallel** | `pararun` | run `f(*args)` in N processes |
