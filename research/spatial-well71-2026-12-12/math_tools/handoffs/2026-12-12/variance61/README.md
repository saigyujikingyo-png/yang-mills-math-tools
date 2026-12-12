# 第 61 轮　弱裸耦合的 Wilson 压力与三圆增量

这组稿件在四维原 Wilson 周期格上工作，固定正维紧矩阵群、忠实酉表示、各向同性裸耦合 \(\beta\)，包含完整 Gauss 投影。最强的全空间结论使用 [HARDY (64)、(71)](HARDY.md) 与 [PRESSURE (41)–(48)](PRESSURE.md) 的轴延伸。三圆结果见 [EXCESS (49)–(53)](EXCESS.md) 和 [NEUTRAL (73)–(76)](NEUTRAL.md)。

## 1　结果和单位

令 \(g=\dim G\)，空间周期为 \(X_i\) 格，\(V=X_1X_2X_3\)，\(T\) 为原转移除以其真实最大值，\(S(n)=\log\operatorname{Tr}T^n\)。设
\[
  M=2\lfloor c_G\beta^{1/4}\rfloor,\qquad
  \zeta=\beta^{-3/4}\log(2+\beta).
\]
当 \(\beta\) 充分大，\(c_G>0\) 充分小，全部 \(X_i\ge M\) 时，所有整数 \(n\ge3\) 共同满足
\[
   \left|\frac{S(n)}V-2g J_n\right|\le C_G\zeta,\qquad
   J_n=\int_{[-\pi,\pi]^3}
   -\log\!\left(1-e^{-2n\operatorname{arsinh}
                   \sqrt{\sum_{j=1}^3\sin^2(p_j/2)}}\right)
                   \frac{d^3p}{(2\pi)^3}.
\]
于是 \(n\to\infty,\ n=o(\beta^{1/4}/\log(2+\beta)^{1/3})\) 时，
\(n^3 S(n)/V\to g\pi^2/45\)。[NEUTRAL 第 1 节](NEUTRAL.md) 区分全空间、完全不变中性类型和指定中性类型的适用条件。

对 \(L>n\) 另取 \(K\) 为正整数，记 \(J=L+K(L-n)\)。用同一有限格的三条未归一时间圆，
\[
 \Xi_K(n,L)=\frac1K\log\frac{Z^{\rm raw}(n)^K Z^{\rm raw}(J)}
                                     {Z^{\rm raw}(L)^{K+1}} .
\]
当 \(L\ge M\) 时有 \(0\le S(n)-S(L)-\Xi_K\le C_G V\zeta/K\)。取 \(K=V\) 得绝对 \(o(1)\) 余项，同时消去共同简并和真空线性项。对 \(n\ge 2M\)，[NEUTRAL 第 2 节](NEUTRAL.md) 给同一有限荷压缩后的三圆估计，所需对数秩至多 \(C_G V\zeta\)，绝对误差仍至多 \(C_G\zeta\)。

**边界。** \(n\) 是格步，物理时间为 \(na\)。沿十月细化族，在固定 \(R\) 上 \(V=(R/a)^3,\ \beta\asymp\log(1/a)\)，故 \(V\zeta\) 仍发散。现有估计没有证明物理 \(t=C\log R\) 上的三圆增量上端，也没有证出正质量隙。[EXCESS 第 4 节](EXCESS.md) 的正核反例说明只用有限段倍数压力曲率支配真实三片信息会遇到障碍。

## 2　复核路线

| 稿件 | 任务 |
|---|---|
| [HODGE (1)–(9)](HODGE.md) | 右端点协变导数、方向对角相消、标量行列式和 Sobolev |
| [CHART (10)–(14)](CHART.md) | 真实代表、规范速度方程和余面积体积 |
| [FIBRE (15)–(22)](FIBRE.md) | 固定低模的极小点、面坐标旋转、逆微分 |
| [JACOBIAN (23)–(27)](JACOBIAN.md) | 同一实际连接上的体积商、球内热积分、上端 |
| [ANISO (28)–(37)](ANISO.md) | 三条长轴与一条任意短轴，含各行二范数 |
| [LOWER (38)–(40)](LOWER.md) | 单位连接的固定根注射、单色根余子式、三次相消 |
| [PRESSURE (41)–(48)](PRESSURE.md) | 原轴延伸和真空归一。先证明较小盒版本 |
| [EXCESS (49)–(53)](EXCESS.md) | 三个原圆、共同常数抵消、有符号积分、长尾反例 |
| [MOMENT (54)–(57)](MOMENT.md) | 删面正测度与中心正定序，单面及同一步指数矩 |
| [LIFT (58)–(63)](LIFT.md) | 八次矩好场、提升盒轴树、短轴常值转移与拼接 |
| [HARDY (64)–(71)](HARDY.md) | 三维 Hardy、压缩逆的乘积输入，扩大辅助盒至 \(c_G\beta^{1/4}\) |
| [NEUTRAL (72)–(76)](NEUTRAL.md) | 第 56 轮空间类型费用及三圆共同有限压缩 |
| [AUDIT](AUDIT.md) | 固定根单射、\(N\) 次数、短轴和真实真空差逐项核对 |

前 (48) 式给不需要八次矩拼接及 Hardy 的独立版本，使用 \(\zeta=\beta^{-3/4}\log(2+\beta)^{5/2}\)。改用 (71) 时，主证明中各处需要更换的步骤列在 HARDY。两个版本的好场和轴树取序不同，应整套使用。

## 3　有限复算

在本目录运行

    python3 -B check.py

需要 Python 3、NumPy 和 SciPy。脚本只读，固定随机种子。它在 \(3^4\) 格检验 \(SU(2)\) 的协变导数、根余子式和投影体积，另检验短轴 Green 行、标量 Fourier 余项、周期延伸、三圆与有限谱压缩、子集正核的三片条件信息、非交换球卷积及提升盒短轴转移。数值算例检查符号和次幂，不能代替对任意体积、群和裸耦合的证明。早期工作的本地链接需在研究工作区中复核。

