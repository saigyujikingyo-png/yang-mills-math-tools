# 第 312 轮　大纵动量下方的每个位置都要出现两种余类

2026-12-30。普通 S1 的条件推导。取同一物理层、同一普通长边 \(T\)，两根旁观边在正紧段。以 \(w_i\) 记归首能量，\(k_i\) 是真实纵整数。沿 [#310](math_tools/handoffs/2026-12-15/physical-longangle310/README.md)，先固定 \(D,\delta>0\)。若有一份
\[
          |k_i|=K\ge e^{2\delta T},\qquad w_i\le DT ,
\]
则对每个预先指定的 \(0<\eta<1\)、正整数 \(j\)，在充分晚层及充分大的 \(T\)，有以下后果。

1. **逐中心覆盖。** 每个 \(e^{\delta T}\le L\le K\)，半宽 \(C_jT^3\sqrt L\) 的纵整数窗都有两个不同整数，\(\sin(\pi k/Q_j)\) 一正一负。这里 \(Q_j=2^{2j-1}\lceil T/\tau\rceil\)，\(\tau>0\) 固定充分小。每个整数在 \(cT\le w_i\le C_*2^{6j}T\) 内各至少有 \(K^{2j-1-\eta}\) 份真根，甚至可在各自内部固定横整数对。上下能窗系数 \(c,C_*\) 不依赖 \(j\)。能量的正负次序只在缩回**之前**使用。见[带符号累计公式 (6)](math_tools/handoffs/2026-12-15/physical-angleshift312/Threshold.md) 及[回读 (8)–(13)](math_tools/handoffs/2026-12-15/physical-angleshift312/Return.md)。
2. **共用能窗和精确横整数。** 任给 \(1/2<\lambda\le1,\ 0<\nu<\lambda-1/2,\ 0<\beta<\lambda-1/2-\nu,\ 0<\zeta<1/(3\log2)\)。对充分大的固定 \(R\)，在 \([K/2,K]\) 内任意长 \(K^\lambda/8\) 的区间，可选 \(\ge K^\nu\) 个彼此相距至少 \(\sqrt K\) 的纵整数 \(m\)，每个在**同一对横标记和同一只宽 \(K^{-\beta}\) 的能窗**内有 \(\ge |m|^{\zeta\log R}\) 份根。窗在 \([cT,RT]\)，可预选末步一种正弦符号。此处 \(\beta\) 为能窗指数。见 [Return 第四节](math_tools/handoffs/2026-12-15/physical-angleshift312/Return.md)。[S1–7](math_tools/handoffs/2026-12-15/physical-angleshift312/Coincidence.md) 在 \(4^j k_i\) 附近以移动均方独立得一版，窗中心和不同整数的范围不同。
3. **检查门槛。** 若存在固定 \(p>0,\ 0<\rho<1/2\)，使每个线性能窗、每个 \(\delta'>0\) 下，充分晚层和充分大的 \(T\) 上，所有 \(M\ge e^{\delta'T}\) 的 \([M,2M]\) 内均有一段长 \(M^{1/2+\rho}\) 无任何精确三整数计重达到 \(M^p\)，则所有固定阶纵动量矩共用一个指数率。反向也成立。另有 [S2 的单箱门槛](math_tools/handoffs/2026-12-15/physical-angleshift312/Coincidence.md) 及[按上窗增长的对数门槛](math_tools/handoffs/2026-12-15/physical-angleshift312/Rate.md)。这里没有证明这些门槛在原场成立。

## 推导次序与反查

* [两次换向](math_tools/handoffs/2026-12-15/physical-angleshift312/Tilt.md) 读同一角而改变热时，每步传播整窗。线性减法保留每行实际四体积。[Rate](math_tools/handoffs/2026-12-15/physical-angleshift312/Rate.md) 让热时逐步减半，最后只缩回一次。[Geometry](math_tools/handoffs/2026-12-15/physical-angleshift312/Geometry.md) 算出把长轴动量变成短轴读数时隐藏的真实闭合周期。
* [移动高斯](math_tools/handoffs/2026-12-15/physical-angleshift312/Dense.md) 数出不同整数，允许同标记任意重数。[Dual](math_tools/handoffs/2026-12-15/physical-angleshift312/Dual.md) 给互补间距下两切口的计数乘积。[共同能箱](math_tools/handoffs/2026-12-15/physical-angleshift312/Coincidence.md) 先筛热重再按格取均方，分开支付互异数和重数两次损失。
* [Threshold](math_tools/handoffs/2026-12-15/physical-angleshift312/Threshold.md) 另固定目标长边，把局部热权改成单侧累计。主值的半留数、同一条能量分界和正弦符号均需保留。[Envelope](math_tools/handoffs/2026-12-15/physical-angleshift312/Envelope.md) 的正项对照满足任意短时、任意次数的增员，却仍可有指数大整数。完整复相位判据排除此模型。它不满足原作用的真实换基。

## 前提和物理边界

沿 [#107 第一节](math_tools/handoffs/2026-12-14/physical-mark107/README.md) 的 \(X_nJ_n=O(1)\) 及 [#310 A1–5](math_tools/handoffs/2026-12-15/physical-longangle310/Axis.md)、[L1–8](math_tools/handoffs/2026-12-15/physical-longangle310/Pressure.md)、[L9–12](math_tools/handoffs/2026-12-15/physical-longangle310/Shear.md) 的同史实表、短时与解析输入。四维各向同性纯基本表示 \(SU(2)\) Wilson，正向边概率 Haar，负向边取逆，面权 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\)，保留时间键、完整 Gauss 迹、通量、整数重数、指定支撑相。先定有限批所需的物理形状、有理分母、精度和余量，再沿原提取在外盒内加细并扩盒。对角切口保留真实偶步、同奇偶层和半面正核。只有取限后的实表才用数值连续参数、积分与移线。每个 \(R,j\) 固定后才要求层号和长边充分大。没有要求一只有限格同时分辨无限个标记，未用复角的微观正性。

这里排掉了只有零散高重标记的反例，未排除与全部换基相容的指数密集谱，也未反证全零三维动量的近零堆积。紧致 \(U(1)\) 保留平坦角和通量，三色 Maxwell 的纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 给零。这些低模与 S1 的高整数假设不同。Banks–Zaks 或热边界 \(\mathcal N=4\) 若紧形状热迹有界，就没有原峰发散前提。固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界路径不满足四轴同比紧形状假设。未得低温费用上端、单尺度 32 或指定相质量隙。

## 离线复算

本目录执行 `python3 -IB check.py --lean`。标准库脚本不启动生产链，Lean 4.32 用已封箱的 mathlib 缓存，读取 37 条标量的公理表。没有将无限维解析或物理前件形式化。

* `tilt.py` 有 89,334 项换基、相位和热时检查。`dense.py` 内含 `dual_checks.py` 与 `stationary_checks.py`，共核 15,120 项移线、36,480 项递推、8,640 项互补变换、8,584 项驻相恒等式等。高斯与 Parseval 浮点对照绝对误差不超过 \(1.8\,10^{-15}\)，Fresnel 有限截断误差约 \(0.00468\)。
* `threshold.py` 核 4,674 组换基、378 组递推、2,122 组抽象谱、240 个有符号高斯和 100 个单侧积分。高斯闭式最大浮点差低于 \(2.24\,10^{-14}\)，弯曲相位的误差趋势见 [Return](math_tools/handoffs/2026-12-15/physical-angleshift312/Return.md)。
* `shift.py` 以有理算术复算 11,076 项轮数和能量、605 组合并带权格、198 组递推、1,536 组共同分箱、1,332 个累计阈值。

本次查 [OpenAI 数学仓最近合并](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，仍为 12 月 25 日稿和配套 Lean 文件。本轮结论只用上述项目原件与本地推导。
