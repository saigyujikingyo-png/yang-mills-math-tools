# 原稿依据与有限格复算

本轮按 [十月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 Wilson 概率取正边概率 Haar 和每几何面一次的作用。[YM/Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 记录原能量、先验、裸密度与归一配分。本地固定副本该文件 SHA-256 为 8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c。四条不同周期用于有限体积估计，仍用相同面价及每边测度。此处没有声称上游 Lean 文件已包含本轮结论。

## 证明依赖

* [FOURIER (8)–(16)](../variance62/FOURIER.md) 给去常值横向空间和固定图的逆核。[ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 只用固定比例形状的代数和几何比较。[VOLUME (29)](../variance62/VOLUME.md) 的行消元与局部行估计在 [FP](FP.md) 中重新核对了域。共同中心化子的真实末列取自 [LOW (F3)](../current-audit67/LOW.md) 的商坐标。
* [OUTPUT (1)–(4)](../spatial-pressure68/OUTPUT.md) 给三次速度顶点、方差与矩阵分部积分。[ORDER (7)](../spatial-third69/ORDER.md) 的共轭动量排序使条件速度行列式也只剩组对角，文件 SHA-256 为 b256d59896fb96e57236560ad5587d00c5081a8d958ce3b97b1316971e3e2b2a。[TRIAL §2](../spatial-pressure68/TRIAL.md) 给标准 Gaussian 集中及截断延拓的推导。
* 零低频基点使用 [SQUARE (1)](../pressure-ghost68/SQUARE.md)、[LINEAR (G2)](../pressure-ghost69/LINEAR.md)、[CHAOS (G6)–(G7)](../pressure-ghost69/CHAOS.md)、[GHOST (G12)](../pressure-ghost69/GHOST.md) 的矩和循环迹计算。[CONDITIONAL §1](CONDITIONAL.md) 单独给出本轮放宽截断域和固定低频的步骤。[RATE (G13)](../pressure-ghost69/RATE.md) 的原密度误差为 \(O(\log(2m)/m)\)。这三份旧稿 CHAOS、GHOST、RATE 的 SHA-256 依次为 76b4f3ac749626598457f06b562e1174580f7676374924ddbd4470b967aea883、c376834133cdfbcba1a834713b0c533695aa6d2251fd5d050fc21790a13f8381、84d9b7d9316b278455701824474ff899aae5056ee22963340ad17767c90befab。
* 同轮 [JACOBIAN (975)–(981)](../bulk-ten70/JACOBIAN.md) 也有自伴分块与第四 Schatten 界。这里 (F2) 保留 \(B_i-I\) 的一阶误差并利用后续偶次项已有的 \(G_b\)。(F19)–(F24) 估计实际对数的混合微分，无须增加另一个趋大低频截点。

## 标准库复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/pressure-ghost70/check.py

文件 SHA-256 为 771be778f25d07e2b172730bc8e9a119ee3d67fb1ebff45b4d4c9912652594c6。脚本的所有有限输入都在代码中给定，仅读标准库，不写文件，不联网，显式异常在优化模式下也有效。

| 核查对象 | 本地读数与范围 |
|---|---|
| (F2) 逐边指数微分 | 实 \(\mathfrak{su}(2)\) 取叉积基，以三维旋转直接计算 \(J_y^{-1}\mathcal A_{e^y e^b}-G_b\)。120 组固定输入与线性加偶次公式的最大差约 \(6.94\cdot10^{-16}\)。 |
| (F2) 扭转与反例 | \(8^4\) 盒在一条缝上用 \((-1,-1,1)\) 的颜色旋转。以格差旋度取横向边表，自伴性误差约 \(5.33\cdot10^{-15}\)。两端 \(\kappa<0.9\)，边场 \(\kappa>2.7\)，双低配对为零且单低输出非零。保留扭转和相同高频支撑，去掉横向条件后，反自伴差的一个配对为 \(5.04377\)，等于 \(2\operatorname{ad}(G_0^*y)\) 的对应配对。故只凭频率分割无法保证自伴。 |
| (F9)、(F20) | 在 \(4^4\) 普通无零频格上分别用 \(\Lambda^{-2}\) 的物理核与傅里叶卷积算同一第四 Schatten 范数的四次幂，均约 \(1.30463682\)，行和上端约 \(1.45261521\)。同时验证倒平方卷积的 Cauchy 界。 |
| (F14) | 用有理 Gaussian 矩核对四次以下的低坐标置零评价核 \((15-10z^2+z^4)/8\)。全部五个单项式等式精确。 |
| (F17) | 有限层次的实四变量二次速度保留或删去双低输入，逐项核三次剩余，再用中心差分及外推核带二次扣除的完整 Hessian，32 个数值的最大差约 \(1.88\cdot10^{-11}\)。此项是链式法则对照模型。 |
| (F22) | 在 \(7^4\) 反号对称的普通网格上，用四个不共线的 \(\mathfrak{su}(2)\) 常值边核对两个矩阵乘积的非零分量，\(M_1M_2,M_1^3\) 各自对动量反号求和为零。 |

这些有限计算检验结构、符号、量纲和负对照。任意格尺寸和极限估计使用正文证明。
