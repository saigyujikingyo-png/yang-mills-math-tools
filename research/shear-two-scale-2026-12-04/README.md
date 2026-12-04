# 第 42 轮工具卡　磁剪切的倍距损失与固定空间段的应力检验

普通各向同性 SU(2) Wilson 的有限偶立方空间盒先取时间真空。沿用同一零动量磁剪切、系数 \((1/256,-11/64,1)\) 和两个已付的原矩。两个布局 \(\{1,2,3\},\{2,4,6\}\) 的绝对损失之和乘 \(\beta^2\)，在全部 \(\beta\ge2,\ L\ge4,\ m\ge1\) 上至少为 **\(2.49311714\,10^{-14}\)**。只用这两项矩，在 \(m=1\) 有等号模型。它把原下端提高逾 \(1.18386\,10^9\) 倍。固定物理插入间距后的统一损失仍须额外的原动力学输入。[支撑直线、原分母及等号模型](math_tools/handoffs/2026-12-04/shear-two-scale/MOMENTS.md)

**分母有了可累加的原场检验。** 取 \(P_k\) 为同一三时间剪切在 \(d=2^k\) 格的插入间距和损失半步上的正损失。原真空 \(\sup\beta^2 W_2^{MM}<\infty\) 等价于 \(\sup_{\beta,L,K}\beta^2\sum_{k<K}P_k<\infty\)。每档只读七个原时距，保留全部交叉。一次补入 \(6(W_1-W_3)/25\) 后，累加量至少覆盖 \(31W_2/250\)。有限截断另付自己的长时尾。这给下一轮原作用估计或反例搜索同一个可比较目标。正二态乘积模型说明逐层 \(O(1/k)\) 仍可累积发散。[有限截断式 (3)、最优边界系数与反例](math_tools/handoffs/2026-12-04/shear-two-scale/MOMENTS.md)

**连续横向点应力在固定空间段上可加密。** 同一物理时间步 \(h\)，只读 \(0,R/J,\ldots,R\)，显式差分按 Loewner 次序从下方估计纵向动量二阶矩。\(R=h=1,\ J=8\) 时，曲率误差小于 \(5.691\,10^{-8}\) 倍同一早时母波 Gram，对所有有限时间准备表和最弱方向共同成立。真 Maxwell 的一例在相同乘子下，端点检验整张正定，加一个中点便出现严格负方向。该例和近似定理针对已经匹配的点应力。[曲率余项及有理反证](math_tools/handoffs/2026-12-04/shear-two-scale/APERTURE.md)

**四个 Wilson 热圆重读了 \(2h\) 位移。** 全部 64 条原链在两个编译目录分别重放，旧 20,480 个数和新 10,240 个数逐位复现。四盒四条候选行中七条有正的回溯工作下端，直接空间修正的四个区间全含零。请用同一母波和物理距离测量倍距损失及尚余的 \(W_{2^{K+1}}\)，并给单个指定相的各固定连续行支付裸点匹配误差。[四盒全部结果与风险](math_tools/handoffs/2026-12-04/shear-two-scale/THERMAL.md) · [原第 42 轮固定包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/e4a2da2135494bc82785c3c13855247bdd137a62/research/cone-shear-2026-12-04)

在项目根或独立包的根运行。首式读取已附原包、完整增量观测和有理证书，在临时目录复算。次式另重建全部原种子。需 Python 3、NumPy、SciPy、SymPy、Lean 4.32.0，种子回放另用 C++17。13 条 Lean 命题覆盖标量代数，测度、连续极限和统计前提在两篇正文中说明。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/shear-two-scale/verify.py --lean --upstream
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/shear-two-scale/verify.py --seeds --jobs 4
~~~

本轮使用项目近 48 小时方法扫描，定向核读正矩对偶、中心差分和应力谱原文。两矩的锐常数、同源倍距分解、固定段的母波相对误差及同帧三位置检验均可由本卡独立重算。[正矩方法](https://web.mit.edu/~dbertsim/www/papers/ioana/Optimal-inequalities-in-probability-theory-A-convex-optimization-approach-SIAM15.pdf) · [中心差分](https://doi.org/10.1090/S0025-5718-1988-0935077-0) · [应力谱分解](https://arxiv.org/abs/2012.08538) · [Maxwell 应力点核](https://arxiv.org/abs/hep-th/9307010)
