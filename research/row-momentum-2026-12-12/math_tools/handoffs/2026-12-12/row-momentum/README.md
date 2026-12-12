# 第 54 轮分析侧补篇　整行的动量与短圆热熵

**本版把上一版的额外矩形条件去掉。** 沿用[第 54 轮的低窗代理和支撑相输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)。若某支撑相在 \((0,g)\) 有谱，在同一群、同一裸参数和原 \(R^3\) 空间上，原完整短圆热迹按真空归一后满足
\[
               \log Z(t)\ge c_g\min(R^2,R^3e^{-gt}),
                          \qquad 0<t\le R/2.
\]
因此 \(t_R\sim C\log R\) 时，若 \(S_2(t_R)=2\log Z(t_R)-\log Z(2t_R)\) 的二重下极限增长幂 \(\delta<2\)，则原支撑相共同
\[
                      \Delta_\xi\ge(3-\delta)/C .
\]
例如 \(\delta=3/2,\ C=6\) 时给 \(1/4\)。只要 \(S_2(t_R)=o(R^2)\) 也给 \(1/C\)。所有界均保留先固定物理盒细化、再扩大物理盒的次序。实际弱裸耦合的热熵上端仍未取得。

## 为什么改进

[上一版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12)对镜像行的任意子集收一次等体积矩形对数差 \(H\)。本版在相距半圆时估计整行的横向频带，再用同一正谱拉回固定距离。每行只收 \(O(H/R)\)。一行有固定比例的 \(R\) 个位置，分摊后是 \(O(H/R^2)\)。因 \(H\le2\log Z(s)\)，与跨面的原费用同阶。

| 步骤 | 可审阅稿 | 首要核查 |
|---|---|---|
| 远行 | [MOMENTUM (1)–(6)](MOMENTUM.md) | 频带非负。仅在 \((R/2,0)\) 附近分别沿轴和斜向复移。按频带改格步防止混叠 |
| 近行 | [MOMENTUM (7)](MOMENTUM.md) | 每个能差可正可负，频带总权仍对镜距对数凸。用同一整行，不能拆成逐点插值 |
| 真实错位 | [CROSSING (8)–(10)](CROSSING.md) | \(2k\) 个隔开的真实格点差。Schatten 指数倒数和为一。按格取整后 \(pl\) 稍短，须支付原热迹误差 |
| 返回零位移 | [CROSSING §2](CROSSING.md) | 只用 \(k\) 个离零足够近的非零实格点。Lagrange 系数收 \(24^k\)，余项按小圆积分 |
| 联合热计数 | [ENTROPY (11)–(15)](ENTROPY.md) | 每面取自身边际，旧面互信息单付。两端预测的真联合律、实代理和高能秩尾沿用此前固定证明 |

**还可以怎样测。** [entropy-forces 的四片读法](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12/math_tools/handoffs/2026-12-12/entropy-forces/FOUR.md)以长圆为外层，直接上控同一时长的 \(S_2\)。[两片读法](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12/math_tools/handoffs/2026-12-12/entropy-forces/HEAT.md)只需一张短圆。若无法控制 \(t\) 的面积级，还可单独找一个 \(s\)，见 (15)。

## 有限检查与原档

从包根执行。Python 3.10 以上和 NumPy 足够。第一项脚本离线，第二项可取本地原件或从固定公开提交读取，不生成新的 Wilson 构型。

~~~sh
sha256sum -c SHA256SUMS
cd math_tools/handoffs/2026-12-12/row-momentum
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -B check.py
python3 -I -B fields.py --published
~~~

若已有原件，将最后一行替换为 `python3 -I -B fields.py --fields /path/to/mixed_paired_cover_probe_data`。压缩包不含原场副本。

- [check.py](check.py) 与 [RESULTS.txt](RESULTS.txt) 从 31160 个整数系数检查 (5)，另作 26565 个频率点、416 次分数插值和 540 组取整核验。4、6、8 三种宽度的有限 Ising 转移给 486 次 Fourier 对照。有限频点和矩阵用浮点，插值系数与整数消元用精确算术。
- [fields.py](fields.py) 与 [FIELDS.txt](FIELDS.txt) 读取[原 16 份 SU(2) 场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data)。\(12^3\times6,\beta=2.299188\)，\(U=(1-\tau_z)p_{xz}/2\)。另取 \(U\tau_z^4 U\)。对法向 \(y\) 的七个间隔、横向五个步长和两种差阶，2240 次直接配对与 Fourier 公式绝对差小于 \(10^{-13}\)。八条链各两份先作链内平均，括号为一整链标准误。正负频率不合并，单差的零模严格为零。最高频在 \(b=2\) 完全漏掉，\(b=1\) 乘子为一。\(y=6\) 的单差最高频读数 \((-113.275\pm101.408)10^{-6}\)，没有验出正号。保留负样本，不裁剪成正谱。
- 旧档只测试位置、归一与混叠。其盒形、真实低窗代理和间隔均不满足本稿的大周期假设。脚本不是对无限场定理的形式验证。

## 参考与反驳入口

[斜向切口实格对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-return/DIAGONAL.md)提供半周期缝和整组实移的思路。[Kazakov–Zheng](https://arxiv.org/pdf/2404.16925#page=20)讨论局部斜反射，[Biskup](https://arxiv.org/pdf/math-ph/0610025#page=44)讨论棋盘估计。二者不能替代普通有限方盒的移位缝。斜圆、正支撑符号和相对熵反例见[前版测试](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/diagonal-entropy/TEST.md)。两端寄存器需要[强次可加性](https://doi.org/10.1063/1.1666274)。本版不声称这些文献已经给出 (11)。

若发现一般有限格上 (4) 的空段不能同原斜切口匹配，或某组原始反射中 (3) 不能在两个固定端点上取同一个正权表，都将切断 (6) 到 (7) 的推导。若在原族上所有允许的 \(s\) 都有 \(L(s)>c_0R^2\)，依靠 (14) 的这条正向证明会失去检出力。单凭这一点不能推出无隙。
