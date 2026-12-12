# 第 79 轮　从单连通群到真实中心商

本轮研究小物理盒中的原 Wilson 转移和带电通量。取 \(h=\beta^{-1/2}\to0,\ 4\le L_i\le L=h^{-o(1)}\)，体积 \(V=\prod L_i\)，\(\kappa=(h^2/V)^{1/3}\)。以格步计能，\(O_*\) 可乘 \(L,1+|\log h|\) 的固定多项式。全过程保留空间周期与站点 Gauss 投影。

## 主要结论

**所有紧连通简单型的共同公式。** [ENERGY (E1)](math_tools/handoffs/2026-12-12/spatial-centre79/ENERGY.md) 对每个非平凡中心特征 \(\chi\) 给出带电首能
\[
 \delta_\chi=-\log(\lambda_\chi/\lambda_0),\qquad
 -h\log\delta_\chi
    =\min_{\chi_i(z_J)\ne1}\{q_J J_i-\kappa(E_{\mathfrak g}
              -E_{\mathfrak k_J})T_i^*\}+O_*(h^{7/10}).
\]
候选来自[覆盖根系的余权表](math_tools/handoffs/2026-12-12/small-bridge79/ORBITS.md)。\(q_J\) 是取非零值的根数，\(\mathfrak k_J\) 是中心化子的半单部分。能量用母群限制的原度量。\(D_l\) 型有两类不同作用，可以在同一个特征中同时出现。中心平凡的群没有这一份带电能量。所有群的**中性**首隙在此范围均为 \(\kappa(E_1-E_0+o(1))\)。

**定量换群与换表示。** [COVER (Q1)–(Q5)](math_tools/handoffs/2026-12-12/spatial-centre79/COVER.md) 对 \(L\le C h^{-1/50}\) 给有限覆盖的路径重数及分裂比例。再把时间从 \(h^{-7/4}\) 缩到 \(P(L)/h\)，用 [CENSOR (P1)–(P10)](math_tools/handoffs/2026-12-12/spatial-centre79/CENSOR.md) 在每个谱阈值各自消去井外，用 [SHORT (Q6)–(Q10)](math_tools/handoffs/2026-12-12/spatial-centre79/SHORT.md) 在同一真实正积分中控制最大格步价格。两份作用在共同覆盖近单位相差距离的 \(2r\) 次方时，沿上述慢增尺寸有
\[
      \left|\log(\widehat\delta_{\widehat\chi}/\delta_\chi)\right|
                   =O_*(h^{2r-3}).
\]
仅配平 Hessian 即可取 \(r=2\)。[LIFT](math_tools/handoffs/2026-12-12/small-bridge79/LIFT.md) 更给每一根非单位单轴中心缝与其所有提升之和的相对比较，包含非本原中心元。

**两轴同时扭转。** 若非平凡 \(\chi,\sigma\) 的空间轴支撑不交，则 [COUPLED (J1)](math_tools/handoffs/2026-12-12/small-bridge79/COUPLED.md) 给
\[
 e^{-(S_\chi+S_\sigma-c L^{-3/2})/h}
       \le \delta_\chi+\delta_\sigma-\delta_{\chi\sigma}
       \le e^{-(\sqrt{S_\chi^2+S_\sigma^2}-C h^{3/50})/h}.
\]
\(S_\chi\) 是首项的最小作用。两轴一起走能严格降低作用，联合修正比两份分裂的乘积大一个指数因子。单独把两份分裂相加能读到领先阶，却抹掉这一信号。

**什么时候局域词能分辨首态。** [OBSERVE (V1)–(V5)](math_tools/handoffs/2026-12-12/spatial-centre79/OBSERVE.md) 对任意真实正转移保持的有限中心作用，令 \(\gamma\) 为中性转移隙、\(\theta=(1-e^{-\delta_\chi})/\gamma\ll1\)。对 \(t\delta_\chi\le1\)，带电首态与真空在任意幅度至多一的 \(t\) 步路径词上的读数差至多
\[
             C_m[t\delta_\chi+\theta(1+\log(1/\theta))],
\]
其中 \(m\) 为特征的阶。证明用真空变换、根相位截断和中性消元。双井链展示只用这些假设时对数项确有必要。带电首态插入的读数允许为复数。

## 证明依赖和复核

1. [内域](math_tools/handoffs/2026-12-12/small-shape79/ENTRY.md) 用未破缺群的真核，含[环面与有限中心](math_tools/handoffs/2026-12-12/small-shape79/FLUX.md)。[SECTOR](math_tools/handoffs/2026-12-12/small-shape79/SECTOR.md) 与 [HEAT](math_tools/handoffs/2026-12-12/small-shape79/HEAT.md) 另给紧连通剩余群的真实环面电量及无上限热时的迹。在半单部分为空时，连续电量与有限中心分裂要分开计。
2. [CONE](math_tools/handoffs/2026-12-12/small-coulomb79/CONE.md)、[SLOPES](math_tools/handoffs/2026-12-12/small-coulomb79/SLOPES.md)、[OUTER](math_tools/handoffs/2026-12-12/small-coulomb79/OUTER.md)、[RETURN](math_tools/handoffs/2026-12-12/small-coulomb79/RETURN.md) 先完成单连通群上的一向。另一向沿用 [第 78 轮直路](math_tools/handoffs/2026-12-12/small-bridge78/SPLIT.md)。直接比较覆盖积分只需本轮 (Q1)，无需先假设短时间的精确度。
3. [MARKS](math_tools/handoffs/2026-12-12/small-bridge79/MARKS.md) 与 [CONTOUR](math_tools/handoffs/2026-12-12/small-bridge79/CONTOUR.md) 逐根恢复中心 Fourier 读数。[SPIN](math_tools/handoffs/2026-12-12/small-bridge79/SPIN.md) 分辨两个旋量缝。[THERMAL](math_tools/handoffs/2026-12-12/small-bridge79/THERMAL.md) 和 [PATH](math_tools/handoffs/2026-12-12/small-bridge79/PATH.md) 追踪长圆上有限中心的跳转。
4. 离线包根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py`。本目录 [check.py](math_tools/handoffs/2026-12-12/spatial-centre79/check.py) 核验 100 组覆盖次数、80 段含零奇异值的条件高斯桥、414 组有重数及非实相位的谱配对、1806 组截后斜率和 105 组双井链读数。另三目录各有独立复算。算例用于审查恒等式和极限方向，未将全稿形式化。

## 来源与界限

沿用 [十月固定源的三处定义](math_tools/handoffs/2026-12-12/bulk-eight68/SOURCE.md) 与[上一轮固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/9da4fe99750cc8141f191ddf7db62a0fe2fb98a3/research/spatial-block78-2026-12-12)。12 月 12 日复核公开源及 [PR 1 的最后一份可见更新](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)，接口共返回 133 条评论。小体积量子势垒的物理对照见 [van Baal 与 Koller，Annals of Physics 174 (1987)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf)。对照用于核对中心电通量与局域中性谱的不同读法。本文在离散 Wilson 转移上独立估计井外、覆盖重数及正扭转尾。

这些结论仍限在随裸耦合趋弱而缩小的物理盒。没有得到原提取上固定物理格、无界体积和各支撑相的中性谱共同正下界。
