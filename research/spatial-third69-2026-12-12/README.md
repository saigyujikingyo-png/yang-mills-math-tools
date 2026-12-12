# 第 69 轮　四条边与 \(\sqrt\beta\) 同阶时的原 Wilson 配分

四维各向同性普通周期 Wilson 作用，保留 Gauss 投影及全部中心扇区。固定紧连通矩阵群 \(G\) 与忠实酉表示，\(d=\dim G>0\)，每条边使用概率 Haar。四周期 \(l_i\) 用格步计，\(N=\prod l_i\)。对 \(b=\sqrt\beta\to\infty\)，若 \(l_i/b\) 保持在任意固定正紧区间，含奇周期，原对数配分满足
\[
 \log Z^{\rm raw}(l)=Nf_\beta^*+H_\beta+C_G+
              \Phi(l_0/b,l_1/b,l_2/b,l_3/b)+o(1).
\]
[THIRD (14)](math_tools/handoffs/2026-12-12/spatial-third69/THIRD.md) 给每格多项式到 \(c_G^{(2)}/\beta^2\)，[ANALYTIC (17)](math_tools/handoffs/2026-12-12/spatial-third69/ANALYTIC.md) 给完整形状函数。\(H_\beta\) 是上轮保留的 \((d/2+\dim Z(\mathfrak g))\log\beta+u_{\mathfrak g}\log\log\beta\)，其中 \(u_{\mathfrak g}\) 数 \(\mathfrak{su}(2)\) 简单理想。该结果在真实有限体积成立，尚未由此辨认无限体积的第三项。

## 两个直接读数

设 \(A_i=l_i/b\) 为三空间比值，\(K=t/b\)，\(E_q=2\pi(\sum q_i^2/A_i^2)^{1/2}\)，\(q\in\mathbb Z^3\setminus\{0\}\)。同盒时间正谱可取实幂。写 \(F(t)\) 为原对数配分。

* 取 \(0<v<K\) 固定。中心在 \(t\) 的三圆差 \(F(t-bv)+F(t+bv)-2F(t)\) 等于
\(\Phi(K-v,A)+\Phi(K+v,A)-2\Phi(K,A)+o(1)\)。
按 [ANALYTIC §3](math_tools/handoffs/2026-12-12/spatial-third69/ANALYTIC.md) 同一解析收敛，在热权 \(\lambda^t/\operatorname{Tr}T_0^t\) 下
\[
  b^2\operatorname{Var}_t(\log\lambda)
      =\frac{3d}{2K^2}+2d\sum_{q\ne0}
                 \frac{E_q^2 e^{-K E_q}}{(1-e^{-K E_q})^2}+o(1).
\]
* 对同一原空间 \(F(t)-\frac12 F(2t)\) 的两倍，即 \(-\log[Z^{\rm raw}(2t)/Z^{\rm raw}(t)^2]\)，得到 \(H_\beta+C_G+2\Phi(K,A)-\Phi(2K,A)+o(1)\)。线性真空项消失，常值模截距仍在。

## 哪些步骤决定精度

1. [输出次序](math_tools/handoffs/2026-12-12/spatial-third69/ORDER.md)把速度导数写成块下三角矩阵。[局部极限](math_tools/handoffs/2026-12-12/spatial-third69/LOCAL.md)、[五六次项](math_tools/handoffs/2026-12-12/spatial-third69/FIFTH.md)与[中心极限定理](math_tools/handoffs/2026-12-12/spatial-third69/FLUCTUATIONS.md)分别处理新项的均值和方差。[实际规范体积](math_tools/handoffs/2026-12-12/pressure-ghost69/README.md)保留非正规矩阵的循环乘积。[指数权](math_tools/handoffs/2026-12-12/spatial-third69/CONTIGUITY.md)用真实高模律的浓集控制变换后的大权尾。所有正指数结论都先在截断域论证。
2. [离散背景](math_tools/handoffs/2026-12-12/bulk-nine69/README.md)控制高斯行列式与首修正里可能留下的形状项。特别是固定截面在变动的平坦背景下需要额外的常值括号项。[小比例盒](math_tools/handoffs/2026-12-12/spatial-third69/THIRD.md)中对所有图计费，再以中心管积分确定常数。
3. 一条轴先取真空首值，再沿其他轴用每格单调性。[单轴延拓](math_tools/handoffs/2026-12-12/spatial-third69/ANALYTIC.md)由此有共同上界，一次松开一个整数周期。没有使用同时对四个周期作复幂的模型。
4. [圆群](math_tools/handoffs/2026-12-12/spatial-third69/ABELIAN.md)给不依赖规范体积的检验和一个谱极端值反例。[来源](math_tools/handoffs/2026-12-12/spatial-third69/SOURCES.md)区分微扰系数比较、固定形状的实际渐近和物理低温要求。

## 范围与复算

中心化的有限窗计数只给真空斜率的一个方向。即使所有正时间的紧区间及其导数上都有极限，一个相对权趋零的本征值仍能改变首值。基本 \(SU(2)\) 在指定对数裸轨迹下，\(\sqrt\beta\) 格步对应的物理厚度趋零。未得固定物理尺度下的低温指数或共同正质量隙。

从项目根执行，需 Python 3、NumPy。发行包另有离线总入口。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-third69/check.py
~~~

本轮为纸面推导、有限算例和程序核验。无新增生产链，未把这些推导整体形式化。
