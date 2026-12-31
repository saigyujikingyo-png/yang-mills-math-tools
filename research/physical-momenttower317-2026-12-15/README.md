# 第 317 轮　纵整数的全部固定阶矩与高重数剪切谱的消元

2026-12-31。工作日沿用同一物理系列的登记路径。起点是[第 316 轮](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md)的完整二阶矩。主问题是普通 S1 无界支的全零标记近零堆积。用同一历史、同一基本 SU(2) Wilson 原场、全 Gauss 迹、共同体积减法及原相选取。对固定精度、阶数、短时和有限布局，先充分晚外盒再充分细原格，先在实表上闭合再变物理长边。未把辅助扩散时间当传递时间。

## 1　结果和量词

热时归一为一，长空间边 \(Y\)，其余两边为一，普通热指数和该长向真整数为 \((\mu_i(Y),k_i)\)。交换长轴为时间后，单位紧截面首指数是 \(a\ge0\)，平台是 \(h\)。写
\[
 Z=\sum_i e^{\mu_i},\quad M_{2p}=\sum_i |k_i|^{2p}e^{\mu_i},\quad
 H=2+h,\quad B=\log H/\log(2+\log H).
\]
每个**先固定**的整数 \(p\ge1\) 都有
\[
 \frac{M_{2p}}Z\le C_pY^{3p},\qquad
 \frac1Z\sum_{|k_i|\ge\eta Y^2}|k_i|^{2p}e^{\mu_i}\le C_{p,\eta}e^{-c_\eta Y},
 \qquad \eta>0 .
\]
这两式允许任意平台高度。更细的未归一结果是
\[
 \log M_{2p}\le aY+C_p\{Y^{3/4}+B\log(2+Y/B)\}
\]
（零矩按负无穷取值）。故在 \(\log H=o(Y\log Y)\) 下，对任意固定 \(D\)，
\[
            \sup_{\mu_i\ge-DY}\log(2+|k_i|)=o(Y).
\]
包括原峰及两侧全部 \(\log H=O(Y)\) 的长边。所需的定性结论中，\(H\) 还可换成 \(2+ah\)，见 [Filter 第 3.2 节](math_tools/handoffs/2026-12-15/physical-momenttower317/Filter.md) 和 [Axis 递推](math_tools/handoffs/2026-12-15/physical-momenttower317/Axis.md)。未给随层数增长的矩阶数或矩母函数。

## 2　证明路线和反查

1. [Rough](math_tools/handoffs/2026-12-15/physical-momenttower317/Rough.md) 先扣平台，保留分子前两项，控制二差以后的整函数。普通点的二次因子没有内盘零点。在分子取实时间差商，避开对剪切谱支逐根求导。给混导任意小幂损失。
2. [Axis](math_tools/handoffs/2026-12-15/physical-momenttower317/Axis.md) 用阶乘衰减和实导数上端取小，分离长轴 Taylor 系数的真正最高矩。低阶先从整数补回全部实长边，再用于更高阶。半时删尾、原格换轴和第 314 轮的格点尾界共同给归一化结论。
3. [Filter](math_tools/handoffs/2026-12-15/physical-momenttower317/Filter.md) 给分散极小角度的有限检验、单簇极点阶数及 \(2+ah\) 改进。[Boundary](math_tools/handoffs/2026-12-15/physical-momenttower317/Boundary.md) 独立检验有标记深根情形。这些标量族缺少完整几何，不作 Wilson 反例。
4. [Prune](math_tools/handoffs/2026-12-15/physical-momenttower317/Prune.md) 给高重数的独立排除。对任一有理角度，先对每个不同深根用一个时间差分，不管重数。前移恒等式 (P6) 和倒序还原 (P7) 只用有限个时间点。若未归一线性能窗真有指数大整数，沿某整数序列，分散的指数小角度中必有角度需要线性多个可分开的谱值。分辨率见 P9，另有直接计近聚簇残差的 P4。只凭几个谱值各自重数极大，不能制造这种例外。
5. [Sector](math_tools/handoffs/2026-12-15/physical-momenttower317/Sector.md) 只须一个滤子幂。若低次多项式把除去指数小余项外的谱值送到同一窄扇区，配合中心差即给所需实导数界。异常时在几乎整段对数倾角上，相位按 \(1/N\) 分辨率还需至少对数多个方向。
6. [Balance](math_tools/handoffs/2026-12-15/physical-momenttower317/Balance.md) 以周期四腿张量格实证，普通偶步正性与镜像不能一般地把 Mirror 的余段费用直接去掉。保留两轴交换、\(s=2\) 与任意小斜率的加强问题仍在。

## 3　与物理目标的距离

这里削掉的是原峰上靠少量极端动量根躲过低阶检验的分支。所有根 \(k_i=0\) 仍满足这些上端。单靠矩上端既不迫使非零动量出现，也不限制全零部分的重数。第 117 轮的配对块测试仍要求对峰的匹配等式单独验证体带宽度。未取 \(O(1/t_*)\) 作 \(o(1/t_*)\)。

* 紧致 U(1) 及三色 Maxwell 不能由这些上端排除。自由纵模 \(2\pi/x\) 在 \(x=Y\) 时乘 \(Y\) 得 \(2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则归零，两种次序不通用。
* 未加入能区分 Banks–Zaks 或热边界 \(\mathcal N=4\) 的动力学下端。高斯尺度的动量上端也允许共形热响应。
* 固定 \(Z_c=1/T_c\) 的三维 Ising 临界盒需另验同相、同限序的严格启动条件。没有声称跨越该临界点或给出 \(Y e_*\ge32\)、\(X_nJ_n=O(1)\) 及 \(b_n\to0\)。

## 4　复算

在当前目录运行

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
```

八个入口依次为 `roughcheck.py`、`axis.py`、`filtercheck.py`、`boundarycheck.py`、`certify.py`、`primitive.py`、`sectorcheck.py`、`prunecheck.py`。最后一项含 7,951 项精确检查，含时间前移、复根重数和倒序恢复。`Audit.lean` 用 Lean 4.32.0 及原只读 Mathlib 检查 37 条代数、有限和、余项及标量声明，审计公理列表。未形式化同史提取、解析延拓、热谱或 Wilson 结论。未开新生产链，未更改三座封箱库。

外部源检查沿用[上一轮来源记录](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md)，同日同一批次。此轮没有新增外部定理输入。下一步检验 \(k/Y^{3/2}\) 的极限及与能量共同变化时的真实简并结构。
