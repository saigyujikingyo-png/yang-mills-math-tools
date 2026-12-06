# OpenAI family 381 原文补查

## 时间与范围

公开版本固定为 [openai/math 231fff3d84657fd4e36282e32c099d048bbe6b68](https://github.com/openai/math/commit/231fff3d84657fd4e36282e32c099d048bbe6b68)。官方 `history.md` 标签为 2026-12-04，原始添加提交 `14ea6cac63e09eabec378c78c21b8c106640cc33` 的提交时间为 2026-12-05 00:56:16 UTC，合并时间为 01:03:54 UTC。目录总数从 730/375 增至 736/376，381 是有间隔的家族编号。

项目在 [2cf0bc228cd628e93e958390f31fe7f0933288a5 的 M90–M95](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2cf0bc228cd628e93e958390f31fe7f0933288a5/research/frontier-method-distillation-2026-12-03/family381-holonomy-frame-1205/METHOD-CARDS-M90-M95.md) 已经蒸馏了六份稿件。F381-01 已证明普通有限 Wilson 后验中关于**隐藏**信号三环 holonomy frame 的条件逆矩。此处的增量在于核查 F 的同一系数和跨切口条件，D 的明确差分预算，以及 E 的退化恢复序列。原文是六份官方 README 和下表列出的配套 LaTeX 窗口。公开 `reasoning_traces` 目录有十份 PDF 以及一份 TeX，未出现 family 381 过程文件。[正式化范围说明](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/381.md) 的目标是四维光滑 Poincaré 猜想的否定。说明所列 Lean 路线用环面填充与非阿贝尔 monopole 计数直接排除微分同胚，未计算 Yamabe 不变量。这里核查正式化说明与发布范围，未运行 Lean 或 Comparator，也未逐步复核六份论文。

## 连通和高阶差分与物理时间

对实际正自伴收缩 \(P\)，令 \(c_f(n)=\langle f,P^n f\rangle\)，令 \(\Delta c_f(n)=c_f(n+1)-c_f(n)\)。直接展开算子二项式得到

\[
 (-1)^r\Delta^r c_f(n)=\langle f,P^n(I-P)^r f\rangle.
\]

在 \(n=0\)，对 \(r\ge1\) 该式等于 \(\|(I-P)^{r/2}f\|^2\)。一次高阶差分恰为零就使 \(P f=f\)。对于 \(f\ne0\)，对其归一化谱测度用 Jensen 得

\[
 \frac{d_1(f)}{\|f\|^2}\le
 \left(\frac{(-1)^r\Delta^r c_f(0)}{\|f\|^2}\right)^{1/r},
 \qquad d_1(f)=\langle f,(I-P)f\rangle .
\]

因此 D-app 的精确多项式截断可用在独立验证了荷预算的重数组合中。若直接把它施于普通 Wilson 的物理时间自相关，零差分只可能留在不变空间。高阶差分可以很小而物理质量仍趋零。例如，两态均匀链 \(P=(1-a^2)I+a^2 E_{\mathrm{const}}\) 的单位中心源有 \(d_1/a=a\)，而 \(r\) 阶差分是 \(a^{2r}\)。这个模型是负例检验，普通 Wilson 的 \(d_1/a\) 需要使用实际相互作用给出下界。

## 原文、可移植条件与边界

源文件链接均固定在同一发布提交。README 的短摘要全部阅读。

| 稿件 | 实读证明窗口和可检验结构 | Wilson 导入条件 |
|---|---|---|
| **X** Exotic four-spheres detected by Khovanov homology | [X-head 33–210](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/build/X-head.tex#L33-L210) 中核读 33–94、95–145、145–210。[X-positive 531–610](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/build/X-positive.tex#L531-L610) 给出首 jet 定位后的标量注入和正 seam-volume sector。成对环面读出 \(t=\operatorname{tr}(G)^2/\det G\)，非平凡变化叠加保留真空的缝合注入才使幂独立。形式切线可变性与有理参数族存在是两条独立条件。圆孔复形在连通和上是张量积，得到零维或无限维的手柄障碍。 | 若使用这一思路，需证明实际 Wilson 缝合算子在目标 span 上的定量下奇异界，按所需中心扇区核查。平方迹对 \(G\mapsto-G\) 不变，因而同一观测接口还须证明对所需中心奇扇区的覆盖或相应物理排除。原论文保留任意连通和后的手柄与嵌入障碍。环面幂的独立性在任意连通和后仍待证明。 |
| **F** Gluing, sweep operators and skein width | [F-intro 35–80、118–192](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-intro.tex#L35-L192)、[F-sweep 337–429](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-sweep.tex#L337-L429)、[F-local 20–113、221–273](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-local.tex#L20-L273)、[F-surgery 1–60](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-surgery.tex#L1-L60)、[F-pack 1–95](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-pack.tex#L1-L95) 。配对 \(P_g=T_gT_{g^{-1}}\) 保持 lift。系数可交换，Hom 两端作用之差逐元素幂零。简单环、分离权重、各色平衡的 plain wires 上，正宽度 \(m_i\) 的最高极点系数在低宽度 Verdier 商上可逆（带次数移位），降低一个颜色的宽度时保留其他宽度上界。证明量使用同一个系数。手术矩阵先在域上使 undotted sweeps 消失，再在整数上得到余核和 \(\lvert\det A\rvert\)。 | 补充证明见 `F381-sweep-leakage-PROOF.md`。实际 Hilbert 商必须控制同一作用的压缩奇异值和**反复离开再进入**保留子空间的项。原稿的导出配对和逐元素幂零没有给 Wilson 的统一深度、逆范数、表示宽度或源加权尾。有限宽度计数和面积上界也没有给规范场概率。 |
| **K** A smoothly knotted two-sphere with infinite cyclic knot group | [K-introduction 20–43、85–174](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/A-smoothly-knotted-two-sphere-with-infinite-cyclic-knot-group-December-4-2026/build/K-introduction.tex#L20-L174)。同一个有限第 \(n\) 重覆盖有同一个函数 \(\Phi_n\)，把第 \(j\) 个 collar 的 \(m_j\) 对环面映到 \(\prod_j(u_j+u_j^{-1})^{2m_j}\)，所有 \(u_j\) 代数独立。包含进球会让相同函数的单对值退化成常数。两个 collar 则在同一函数下给不同值。 | 一次共同标定比逐个选择不同观测强。实际 Wilson 须把所有候选来源映入同一 Gram 和正规化，且能在该共同空间证明下界。逐覆盖存在的代数函数没有提供随 \(n\) 一致的算子范数或 COL98 解扭转桥接。 |
| **D** Polynomial monopole degrees | [D-thm 1–112](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-thm.tex#L1-L112)、[D-app 137–230](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-app.tex#L137-L230)。对于一阶整同调奇数阶的定向闭有理同调四球面，clean endpoint 要求目标荷的模空间紧、有效 stabilizers 平凡，低荷无解。论文证明有理延期及对同一有限元组连通和重数多项式性，未证明所有点上唯一。凡总荷 \(q_*=(-1,-1,-1,0)\) 的分解，最多四个位置足以保 tags。若单因子总荷下界 \(-L\)，每个未选差分因子必须贡献至少 1，非零项满足 \(-3\ge-5L+(r-4)\)。所以 \(r>5L+1\) 的混合差分可在同一有限问题图中消失。 | 带符号的展开必须先证明单因子荷的统一下界、可忘标记的精确 Ward/局部无关性、保留标记的有限个数，以及无标记差分的正次数门槛。最后才有高阶截断。普通 Wilson 还没有这些条件下的 polymer/dynamics 标记公式，也没有 \(L\) 对尺度一致的上界。 |
| **E** The exact Yamabe invariant of an exotic four-sphere | [E-introduction 85–140](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/build/E-introduction.tex#L85-L140)、[E-curvature 1–142](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/build/E-curvature.tex#L1-L142)、[E-degeneration 1–128](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/build/E-degeneration.tex#L1-L128)。缺陷恒等式见下。等号需三个平行独立分量，联合 holonomy 各投影满射后，Haar 字符 Hölder 给平行张量维数至多 2。恢复序列的截面曲率统一有界，外部体积塌缩，曲率泛函严格下界仍可逼近。 | 把等号排除用于 COL96 时，需要归一化源族对同一实际条件量的紧性或统一观测加权下尾，并证明保留量的极限连续性。即使每个 finite-cutoff 界严格且辅助局部能量有界，仍缺对失去体积或源质量的防护。 |
| **M** The connected-sum monoid | [M-intro 52–153](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-connected-sum-monoid-of-smooth-homotopy-four-spheres-December-4-2026/build/M-intro.tex#L52-L153)、[M-conseq 113–143](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-connected-sum-monoid-of-smooth-homotopy-four-spheres-December-4-2026/build/M-conseq.tex#L113-L143)。\(\nu(mX)\) 多项式且 \(\nu(0)\ne\nu(X)\)。若 \(mX=nX\)，则沿 \(m+k(n-m)\) 永久相等，矛盾。正负取向可以通过 \(m^2X=n^2X\) 归约。对互异支持的和，\(g+1\) 个表达式在 \(g\) 生成元下有有理线性关系，给出不可能的 disjoint-support 等式。 | 有限重数解析延拓只在实际精确半群恒等式和非恒定响应已证后可用。相交支持没有消去律。相同观测在单步能分离并不足以在所有迭代时间分离。 |

E 的公式值得做成“假设、缺陷、恢复序列”三项审计。取 \(s=R_g^-\)、\(u=|\psi|^2\)、\(d=\sum_i(q_{*,i}-q_i)\)，在指定普通 monopole 解下，

\[
\frac{3}{32}\int_Xs^2-12\pi^2
=4\pi^2 d+\|F^-\|_2^2+\tfrac12\|\nabla_A\psi\|_2^2
+\int_X(|\mu(\psi)|^2-u^2/24)
+\tfrac18\int_XR_g^+u+\tfrac1{24}\int_X(u-3s/2)^2.
\]

右侧逐项非负。\(\int_Xs^2<512\pi^2/3\) 立即强制 \(q=q_*\)。遇到 Wilson 的近等号序列时，先从非负分解推出每种缺陷在同一个实际源范数下变小，再跟踪最容易在极限丢失的量。E 中这个丢失是真实的。\(\operatorname{Ric}=-g\) 的开 Kähler–Einstein 核在耗尽区保留，体积趋于 \(8\pi^2\)，其上 \(R=-4\)。余部体积趋于零，使 \(128\pi^2\) 成为不取到的下确界。统一局部曲率界也未给闭空间的所需紧性。此处的算子移植只依赖随附的独立 Hilbert 空间证明。
