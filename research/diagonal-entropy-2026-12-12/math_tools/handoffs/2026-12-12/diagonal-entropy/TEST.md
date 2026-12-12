# 反查、复算和来源

[README](README.md) 列出复算命令。以下有限例检查具体失误模式，均不代替原群极限证明。本包新增项未作 Lean 核验。

## 1. 普通方盒、无扭斜圆和矩形三者都不同

[torus.py](torus.py) 取二维最近邻自旋，每根同号键权 2，异号键权 1，保留全部自旋。对长宽均为 4 的普通周期，其整数配分是 48002415106。把斜向半周期缝去掉得到 51347048962。再把这一个斜圆改写为沿 \(y\) 的移位迹，删去移位得到 92367178114。三个数严格递增。矩形配分还不超过同宽半长配分的平方。带一对镜像插入时，独立以斜带卷积和 \(2\times 8\) 移位迹逐项核对。

这个对照也可看作 \(Z_2\) Wilson 中令 \(x,t\) 两周期各缩到单站点的有限图。\(x,t\) 自环各形成一层最近邻自旋，\(xt\) 面恒定。其余 \(yz\) 面的 \(Z_2\) 链接积只受全体面乘积为一的约束，每种面标签的原像数相同。三种二维回绕有相同的面数，故这些项在上述比值中消去。给定局部迹归一的一面权，同号和异号的比为 \(e^{2\beta}=2\)。此例只核查回绕与分解，测试的单站点方向不满足物理提取的周期条件。

宽八格的第二个测试用普通行转移、斜转移和两墙条件概率三种独立读法重算 (11)。每份为两个位置，符号强度取四档，直接枚举全部符号。结果见 [TORUS.txt](TORUS.txt)。此例未放空间双差，不用于核 (4)。另核验 144 组整数周期、81456 个镜像位置和绕回间隔。宽四为 Python 整数，宽八为浮点比较。

## 2. 两个容易误用的条件

取 \(X_{ij}=a_i b_j \xi_{ij}\)。\(a,b\) 均为独立公平符号，所有 \(\xi\) 独立，均值 \(1/2\)。此律有完全支撑。沿普通轴作站点反射时，两个半边给定共享标签后是相同分布的独立副本，故普通轴反射正。沿 \(i=j\) 取正边词
\(F=X_{31}X_{32}, G=X_{10}X_{20}\)，反射 Gram 为
\[
        \begin{pmatrix}0&1/16\\1/16&0\end{pmatrix}.
\]
[torus.py](torus.py) 枚举全体 256 个潜在符号。此例无 Wilson 结构，不可把普通轴正性当成斜带分解。

另一张对照表 \(F(y,z)=\log[(1+x^y)(1+x^z)]\)，\(x=9/10\)。每轴分别有对数凸性和迹范数单调性，在 \(R=4\) 时矩形配分减方盒配分却等于 \(-1535215599/10^{10}\)。因此 (5) 的非负性需要额外几何输入。两个测试分别针对斜反射和矩形代价的符号，不是原理论的反例。

## 3. 多变量位移、凸性与互信息

[check.py](check.py) 取实正对称转移、可正可负的带核及可选置换缝。对 36 张表，先把差完全展开，再以各自两侧预留一步或两步的方式原地改变该段核。用 Python 整数与分数核到最终分子相同、混合项非零且满足 (4)。此处所有位移只移动空隙，不能把 \(m\) 个单导数换成一个变量的 \(m\) 次导数。

648 组两向独立交叉的链用 \(F(y,z)=Cyz+z f(y)+y f(z)\)，\(f\) 是归一有限热迹的对数，允许正负体积项。另有 36 个单轴空段延长、72 张四端片的真实有限分布、252 个符号前缀。结果见 [RESULTS.txt](RESULTS.txt)。这些凸性、密度比及相对熵的浮点测试用于定位归一错误。3300 项幂次比较使用分数。

对 (20) 的前一独立程序逐一计算了 270 个端点位置和 420 个相邻转移，含两组 Gauss–Hermite 阶数对照，见 [entropy-innovation](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/check.py)。本包不重复收录该程序，也不把它记作新的独立样本。

## 4. 形状条件和短圆条件区分的例子

对每个四整除的整数 \(R\ge4\) 取 \(q_R=2^{\lfloor R^{3/2}\rfloor}\) 色的最近邻模型。同色键权一，异色键权 \(2^{-R^7}\)。色数和耦合都随 \(R\) 变，各轴正转移且全部键权严格正。任一所用的连通周期图至多 \(R^4\) 站，常值场给 \(q_R\)，其余场总和至多 \(q_R^{R^4}2^{-R^7}\)。沿时间转移最大本征值至少一，至多 \((1+q_R 2^{-R^7})^{R^3}\)，由单个常值对角项和电键行和得到。故 \(1\le t\le R/2\) 的整数时长均有
\[
 L(t)=\log q_R+o(1),\quad S_2(t)=\log q_R+o(1),\quad
              \mathcal H(R)=o(1).
\]
这里两个矩形的主要标签数相同，短圆热熵却超过线性。此例表明额外测形状差可能有用。它既不固定群和局部状态数，也没有所需的连续 Lorentz 轨道，不能外推到 Yang–Mills。程序只核 24 组数量级比较。

## 5. 方法来源与使用界限

- 原几何与极限次序取自 [十月构造的 Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L83)。本文在 [第 54 轮有界代理](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)成立的前提下讨论热熵。未复核全套构造。
- [项目斜圆复位移](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-return/DIAGONAL.md)保留了半周期移位。[项目斜向谱稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/46aea603187b0430ede0b40428b01c5db8a96037/research/tilted-spectrum-2026-12-03/math_tools/handoffs/2026-12-03/tilted-spectrum/WILSON.md)区分指定态和有限热圆。此处直接在原有限积分上作斜带分解。
- [Kazakov 与 Zheng 第 3 节](https://arxiv.org/pdf/2404.16925#page=20)讨论格点规范场斜反射。[Biskup 的棋盘估计](https://arxiv.org/pdf/math-ph/0610025#page=44)提供复制思路。二者均不直接提供普通斜圆的等体积费用或本包的热熵指数。
- 寄存器用 [Lieb–Ruskai 强次可加性](https://doi.org/10.1063/1.1666274) 和其[数据处理推论](https://arxiv.org/abs/1209.5545)。有限次独立条件更新的实现可参考 [Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014)，不把数值降噪当成物理正下端。
