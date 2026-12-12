# 第 78 轮　中心化子慢能量与短圆时间

这组结果研究原 Wilson 转移，保留站点 Gauss 投影。取 \(h=\beta^{-1/2}\to0,\ 4\le L_i\le L=h^{-o(1)}\)，\(V=\prod L_i,\ \kappa=(h^2/V)^{1/3}\)。允许长宽比变化。\(O_*\) 可乘 \(L,1+|\log h|\) 的固定多项式。所有谱能均以原来的一格时间为单位。

**特殊酉群。** 固定 \(SU(N)\) 及忠实酉表示。任一非平凡中心特征的带电格隙 \(\delta_\chi\) 满足
\[
              -h\log\delta_\chi
       = S_{i_*}-\kappa(E_G-E_H)T_{i_*}^*+O_*(h^{7/10}).
\]
\(i_*\) 是最长被检测轴，\(E_H\) 取 \(SU(N-1)\) 在原度量下的慢基态能量。\(E_G-E_H>0\)，并有半直线振子下端。[ENERGY (E1)–(E2)](math_tools/handoffs/2026-12-12/spatial-block78/ENERGY.md) 给各系数和立方热交叉。如果省略中心化子内能，\(N>2\) 时连对数第二项也会变。

**\(SU(2)\) 的可测时间。** 用基本度量。取 \(n\ge2\) 不超过 \(1/h\) 的固定多项式，\(Z_\chi/Z_0\) 表平凡与指定中心扇区的热迹差除以平凡扇区迹。[ROUND (R1)–(R4)](math_tools/handoffs/2026-12-12/spatial-block78/ROUND.md) 给
\[
   -h\log(Z_\chi/Z_0)=
     \min_{q\ge \kappa E_G}
          \{S_{i_*}(q)+(q-\kappa E_G)nh\}+O_*(h^{7/10}).
\]
\(T_0=-S_{i_*}'(0+)\)。在 \(nh\ge(1+h^\varepsilon)T_0,\ 0<\varepsilon<1/30\) 时，\(Z_\chi/(n Z_0)\) 与 \(\delta_\chi\) 之比趋一，差小于任何固定正幂。在 \(nh\le(1-h^\gamma)T_0,\ 0<\gamma<7/20\) 时，该比快于任何固定逆幂增长。两界之间还未给出相对误差。基本 \(4^3\) 的角积分读数 \(T_0\simeq7.65876,\ T_b\simeq6.90221\)，后者是转折点合并的时间。它们用来检查弱耦合公式，未推作固定生产参数的数值界。

## 推导顺序

1. [原场的分裂下界](math_tools/handoffs/2026-12-12/small-bridge78/SPLIT.md) 用沿程高斯桥保留未破缺变量及其四次势。[能量序](math_tools/handoffs/2026-12-12/small-bridge78/ORDER.md) 用径向体积和 Fourier 取模给出半单能量差。[内域分解](math_tools/handoffs/2026-12-12/small-shape78/ENTRY.md) 在相反方向把非对角色积分到同一个真实分块核。[有限中心商与圆](math_tools/handoffs/2026-12-12/spatial-block78/FACTOR.md) 追踪局部测度，完成内域估计。
2. [跨根权](math_tools/handoffs/2026-12-12/small-coulomb78/WEIGHT.md)、[补空间](math_tools/handoffs/2026-12-12/small-coulomb78/OUTSIDE.md)、[拼接](math_tools/handoffs/2026-12-12/small-coulomb78/PATCH.md) 和 [指数核验](math_tools/handoffs/2026-12-12/small-coulomb78/SCALE.md) 将两端合拢。后一页给增强参数 \(h_0=h^{1/15}\) 的所有计费。
3. [扭角凸性](math_tools/handoffs/2026-12-12/small-coulomb78/CONVEX.md) 与 [独立推导](math_tools/handoffs/2026-12-12/small-shape78/ACTION.md) 检查角势形状。[逐项谱配对](math_tools/handoffs/2026-12-12/small-coulomb78/CLOCK.md) 对整个低能子空间取界。反向沿能量 \(q\) 的两转折点之间走，较长路径以真实首函数回收。

## 来源与复核

* 上一轮 [固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a06ca0bfb913abffb6b6ee1cd4cb6b7c88714d8a/research/spatial-clock77-2026-12-12) 给 \(SU(2)\) 两项式和更长的充分时间。十月固定源与格族沿用 [SOURCE](math_tools/handoffs/2026-12-12/bulk-eight68/SOURCE.md)。12 月 12 日复阅 [PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)，接口返回 133 条评论。
* 物理文献中 van Baal 与 Koller 曾在 [PRL 57, 2783 (1986)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.57.2783) 对 \(SU(3)\) 的电通量能相对于标量胶球质量作半经典分析。比对表示归一时应注意 [作者文目第 19 项](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/publ.html) 对应的 [勘误](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/errata.html)，式 (4a–c) 中系数应读作 \(\sqrt{2N}\)。这里从原价格 Hessian 和根重数独立推导。
* 在离线包根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py`。[本组核验](math_tools/handoffs/2026-12-12/spatial-block78/check.py) 含 496 组覆盖恒等式、62 个圆 Schur 参数、两种有限中心的平坦差表和 12 个空间轴向的变分检查。另三份入口独立检查导数、归一、作用和离散慢桥。数值试验用于检查符号和系数，未将全篇形式化。

这些结果没有给出无限物理体积中性谱的正下界。扩盒到固定物理长度时必须另证误差一致，且要追踪所选相的局域谱。
