# 第 74 轮　基本 SU(2) 的三支真谱与四阶跨态读数

考虑三条等周期 \(L\ge4\) 的原 Wilson 空间格和中心中性转移。写 \(\alpha=(4/\beta)^{1/3}\)，\(\delta\) 为相对真空的一步负对数。
本目录给出 \(L\delta\) 的完整四阶系数，包括固定 \(L\) 时的混合回返。
扣除 \(\alpha^4\) 项中的 \(11\Delta e\log L/(36\pi^2)\) 后，令 \(L\to\infty\)，得到

| 真谱方向 | 四阶有限部分 |
|---|---|
| 首隙 \(E\) | (.0267848217,.0267848226) |
| \(T_2\) | (.0708762784,.0708762793) |
| 自旋二重数平均 | (.0532396957,.0532396966) |
| 次标量 \(0'\) | (−.0050829477,−.0050829329) |

同格真隙除以次标量隙后，动能与非交换势的共同系数在每个 \(L\) 都消去。
以四个裸耦合的原环读数可提取该比值的三阶系数。单个格值上的慢谱余项仍按第 73 轮的原核谱簇定理，适用固定 \(L\) 或 \(L=\beta^{o(1)}\)。不推出固定物理长度的质量隙。

## 证明顺序

1. [HERMITE](HERMITE.md) 说明高斯正交基、整数列还原及精确算子作用。
2. [RADIAL](RADIAL.md) 证明三次径向回返，保留负谱与真投影误差。
3. [EXTRA](EXTRA.md) 用附加波加强区间，给出真实有限盒的非对角配对。
4. [CROSS](CROSS.md) 从谱簇定理拼合系数，给出有限 \(L\)、大盒极限和三态比值。
5. [SOURCE](SOURCE.md) 证明整轴原环和对次标量的真实投影占比在 \((.3058770919974,.3058770919983)\)，并给出两相邻时距的提取误差。

## 复算

从本目录执行，要求 Python 3.10 或更新版，验证只用标准库，保留相邻的第 72、73 轮目录。一次冷运行约一分多钟。

~~~sh
python3 -B check.py
~~~

可选的快速路径如下。

~~~sh
python3 -B check.py --basic
python3 -B check.py --tables
~~~

第一条用主波及前两份辅助波重放 [RADIAL](RADIAL.md) 约十秒。第二条只验证以印出区间作输入的四阶代数、三种有限周期格和与比值，不单独证明输入区间。完整入口包含两者以及全部附加列。严谨输入还包括先前的 [谱计数与隔离](../small-numeric72/MOMENTS.md)、[加权下界](../small-valley71/SPECTRUM.md)、[旋转压缩](../small-numeric73/ALGEBRA.md)、[原格约化](../small-shape73/BLOCK.md)、[形状常数](../small-shape72/CERTIFICATE.md) 与 [本轮逐格动能和磁能的有限项](../small-coulomb74/FINITE.md)。复算不重复证明这些上游输入。

## 文件和可重建性

- [chaos.py](chaos.py) 负责精确 Hermite 算术。[radial.py](radial.py)、[extra.py](extra.py)、[source.py](source.py) 依次读取 [waves.txt](waves.txt)、[probes.txt](probes.txt)、[transition.txt](transition.txt) 的整数列。
- [tables.py](tables.py) 做有理区间组合，[lattice.py](lattice.py) 用根式认证 \(L=4,6,8\)。[check.py](check.py) 为总入口。
- [search.py](search.py)、[propose.py](propose.py) 只参与可选的候选搜索，需要 NumPy 和 SciPy。搜索结果的最后几位可能因平台而异，不把数值线性代数作为证明。下面的命令把候选输出到标准输出。附加两份搜索默认读取本目录原有主波。

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B propose.py ground 68 20 --emit
python3 -B propose.py tensor 80 20 --emit
python3 -B propose.py scalar 108 22 --emit
python3 -B extra.py --emit
python3 -B source.py --emit
~~~

本目录未使用连续理论的匹配小数、拟合出的谱缺口或蒙特卡洛读数。原环公式中的相关为精确真空相关，不给带噪采样的成本上界。
