# 第 77 轮　中心通量的第二个指数尺度与等度量作用的比较

在三个周期至少为 4 的空间盒，保留所有 Gauss 约束与全部中心特征。令 \(\lambda_0\) 是时间真空，\(\lambda_\chi\) 是非平凡中心特征 \(\chi\) 的首值，\(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)。本轮研究这种电通量的格能量和原作用之间的相对误差。所有作用均是给定紧群及固定忠实酉表示的 Wilson 作用。

## 主要结果

* **次指数。** \(SU(2)\) 基本度量，\(h=1/\sqrt\beta,\ V=\prod_i L_i,\ L=\max_i L_i=h^{-o(1)}\)，\(\kappa=h^{2/3}V^{-1/3}\)。这包括一切固定盒。由 [CLOCK (1)–(8)](math_tools/handoffs/2026-12-12/spatial-clock77/CLOCK.md) 和 [PAIR (20)](math_tools/handoffs/2026-12-12/spatial-clock77/PAIR.md)，
  \[
     -h\log\delta_\chi
        =\min_{i:\chi_i\ne1}\{S_i-\kappa E_0 T_i\}
                          +O_*(h^{7/10}).
  \]
  \(S_i,T_i\) 分别是无偏轴势的整段作用和整段时间，\(E_0\) 是原度量的三份李代数慢算子真空。\(O_*\) 只允许乘空间尺寸与对数的固定多项式。第二项有严格负号，来源是真空归一。
* **立方可读系数。** 对 \(L\to\infty,\ L=h^{-o(1)}\)，以基本表示裸耦合 \(g_0=2h\)，有
  \[
  16.13059589081 <
   \lim g_0^{1/3}\{\log\delta_\chi+2S(L)/g_0\}
                             <16.13059589098 .
  \]
  [CUBE (26)–(27)](math_tools/handoffs/2026-12-12/spatial-clock77/CUBE.md) 与 [1987 年原刊 (8.51)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=53) 的数值逐项对照。此处 \(S(L)\) 必须保留为该格值。
* **相对比较。** 紧连通群具有简单李代数，固定同群两份忠实表示，将实迹的 Hessian 配平。对 \(4\le L_i\le C_0 h^{-1/50}\)，[TWIST (9)–(18)](math_tools/handoffs/2026-12-12/spatial-clock77/TWIST.md) 给真格隙之比 \(1+O(h^{3/25})\)。证明同时控制了扭转圆完整路径律的全变差，不要求提前知道次项或乘子。若价格更高阶一致，幂次随之提高。对上述 \(SU(2)\) 较小尺寸，[PAIR (19)–(25)](math_tools/handoffs/2026-12-12/spatial-clock77/PAIR.md) 加强为 \(1+O_*(h)\)。这两份结论比较同一中心群上的同一个特征。
* **有限时间。** 对 \(SU(2)\)，\(nh\ge(2+\epsilon)\max_{i:\chi_i\ne1}T_i\)，且格步数 \(n\) 至多为 \(1/h\) 的固定多项式，真实扭转圆的非负加权积分相对中性积分等于 \(n\delta_\chi(1+O_M(h^M))\)，每个固定 \(M\) 都成立。证明将两扇区的激发谱按次序配对，使用整张谱子空间的上界。未把同量级的两份热背景分别舍弃。
* **更高秩。** [RESULT (R1)](math_tools/handoffs/2026-12-12/small-coulomb77/RESULT.md) 给 \(SU(N)\) 任一固定忠实表示的原分裂上端。闭室中高重根的非阿贝尔慢能量在本上端中按零计，\(N>2\) 暂不由此指定精确次指数。

## 证明入口和复算

1. [整圈角定位](math_tools/handoffs/2026-12-12/small-coulomb77/FRAME.md) 和 [正权 Schur 检验](math_tools/handoffs/2026-12-12/small-coulomb77/SCHUR.md) 控制变号区域。另一套 [非平坦真弦算法](math_tools/handoffs/2026-12-12/small-coulomb77/CURVATURE.md)、[协变谱计数](math_tools/handoffs/2026-12-12/small-coulomb77/LOW.md)、[闭室过壁](math_tools/handoffs/2026-12-12/small-coulomb77/ALCOVE.md) 给高秩单向结果。
2. [变频桥](math_tools/handoffs/2026-12-12/small-bridge77/PIN.md)、[全程真核](math_tools/handoffs/2026-12-12/small-bridge77/KERNEL.md) 保留所有边方向，端帽也可用 [另一种原点拼合](math_tools/handoffs/2026-12-12/small-shape77/JOIN.md)。[动作导数](math_tools/handoffs/2026-12-12/small-shape77/ACTION.md) 和 [时间形状](math_tools/handoffs/2026-12-12/small-shape77/TIME.md) 独立分析角几何。几何的二阶项没有被当成已分辨的谱项。
3. 在发行包解压根目录运行

   `OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py`

   [本组检查](math_tools/handoffs/2026-12-12/spatial-clock77/check.py) 用有理数核幂次与区间，在四种空间形状逐轴验角势及正部估计，有限模型枚举 65536 份带共同规投影的路径求和项，复核扭转号、态配对、两向 Jensen 与换权全变差。另三组核验包括真实面字微分、精确代数、离散振子矩阵及轴势导数。程序没有形式化全部谱证明。
4. [第 76 轮固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/28a0bb443f3319b2f711e24fbd75a008fb553110/research/spatial-flux76-2026-12-12) 的 [轴向下端](math_tools/handoffs/2026-12-12/spatial-flux76/AXIS.md) 及 [长宽比误差](math_tools/handoffs/2026-12-12/spatial-flux76/LONG.md) 沿用。十月规范和价格的公开固定源见 [SOURCE](math_tools/handoffs/2026-12-12/bulk-eight68/SOURCE.md)。2026 年 12 月 12 日复阅 [PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)，现有 133 条评论，未从讨论引入未核的动力学前提。

## 仍缺的估计

电通量是非平凡中心特征，可收缩的局域规范场词只读中性扇区。本轮没有控制超过所列尺寸的中性低位，也未证明指定细化、扩盒和真空相下共同的物理质量界。局域谱和中心分裂需要各自的估计。
