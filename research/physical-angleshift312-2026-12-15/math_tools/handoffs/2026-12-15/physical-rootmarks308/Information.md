# 三维动量的熵与热谱的条件重数

沿 [CH1–2](Chirp.md)、[#307 R4–5](../physical-axialband307/Transverse.md) 及 [L369.3–4](Moments.md)。设 \(T\) 是原长轴，\(x\) 在一的固定小邻域内，\(A_n(x)\ge a_*>0\)，两条旁观边为一，\(\log(2+h_n)=O_m(T)\)。在同一普通正谱中抽一份按整数重数编号的根 \(i\)，概率 \(p_x(i)=e^{x\mu_i}/Z(T,x)\)。记 \(P=(k,\ell_1,\ell_2)\)。熵以自然对数计。

## 1　熵和小阶 Rényi 熵

有与具体峰和 \(x\) 无关的常数
\[
 \boxed{\qquad H(P)\le 3\log T+C_m,\qquad
          \sum_v p_x(P=v)^\alpha\le C_{m,\alpha} T^{3(1-\alpha)}
                \quad(2/3<\alpha<1). \qquad}                      \tag{I1}
\]
下面证明的实际范围为 \(2/3<\alpha<1\)。不使用坐标独立性，不对微观网格作截断。

先把 \(T^2,\sqrt T\) 作两个尺度。对于 \(j\ge0\)，CH1 给
\(p_x\{|k|\ge 2^jT^2\}\le C2^{-j}\)。对任意固定 \(0<d<2\)，有
\[
          p_x\{|\ell|_\infty\ge 2^j\sqrt T\}\le C_d 2^{-dj}.       \tag{I2}
\]
确实 [R5](../physical-axialband307/Transverse.md) 给 \(C(2^{-2j}+e^{-\kappa T})\)。
当 \(j\le \kappa T/(2\log2)\) 时即可。余下的 \(j\) 用 [共同指数率的矩估计](Moments.md) 给
\[
 p_x\{|\ell|_\infty\ge 2^j\sqrt T\}
      \le C_r e^{B T}2^{-2rj}T^{-r},
\]
其中 \(B\) 不依赖 \(r\)，因 \(Z\ge1\) 可如此写。取 \(r\) 为使
\((2r-d)\kappa/2>B\) 的固定整数即可。事实上此处 \(d=2\) 也成立。

令 \(R=\max(1, |k|/T^2,|\ell|_\infty^2/T)\)。由 (I2) 的端点及 CH1，
\(p_x\{R\ge2^j\}\le C 2^{-j}\)。在 \(2^j\le R<2^{j+1}\) 中至多有
\(C 2^{2j}T^3\) 个三元组。凹性使这层对 (I1) 的和贡献至多
\(C_\alpha T^{3(1-\alpha)}2^{(2-3\alpha)j}\)。求和即证。熵上端由
\((1-\alpha)H(P)\le\log E p_x(P)^{\alpha-1}\) 得到。这里的符号 \(p_x(P)\) 指所抽三元组的边缘概率。

## 2　指数漏量下的可见标记与重数

不只平均预算小。给定任何 \(u\ge0\)，
\[
  p_x\{-\log p_x(P)> 3\log T+u\}
                  \le C_{m,\alpha}e^{-(1-\alpha)u}.               \tag{I3}
\]
对任意非负整数标号的分箱 \(J\) 也有 \(H(P\mid J)\le H(P)\)。若能窗在
\([-DT,-dT]\) 内，固定 \(D>d>0\)，把宽一格编号或任意一组不交区间编号记为 \(J\)，窗外另编一类，合计 \(N\) 类。联合版 (I3) 把阈值改为
\(3\log T+\log N+u\)，因为每个 \(P\) 按箱再拆时 \(\alpha\) 和最多放大 \(N^{1-\alpha}\)。
因此除去至多 \(C_{m,\alpha}e^{-(1-\alpha)u}\) 的**总热概率**，凡抽到第 \(j\) 格且 \(P=v\)，该同格同整数下的重数至少
\[
       \frac{Z(T,x)\exp(-x\sup J_j-u)}{N T^3}.                    \tag{I4}
\]
即便把格子细到 \(e^{-\gamma T}\)，仍只需在对数下端减去 \(\gamma T+O(\log T)\)。这条结论给的是随机抽到的根所处的组。只要所分析的带质量下端为 \(p>0\)，就可按 \(u\) 令异常量低于 \(p/2\)。若带质量本身很小，必须为之增大 \(u\)。不主张每个整数都满足 (I4)。

另有不需分箱的同向热碰撞。对 \(x\) 如上，定义 \(Z_0(T,x)=\sum_{P=0}e^{x\mu_i}\)。
用 [Ky Fan 前缀式](KyFan.md) 也可控制别的横向读数。对三维全零，直接由真实正迹的 Fourier 系数不超过第零项，
\[
       \frac{Z_0(T,x)}{Z(T,x)}
            =\max_v p_x(P=v)
            \ge \sum_v p_x(P=v)^2
            \ge e^{-H(P)}\ge c_m T^{-3}.                         \tag{I5}
\]
与 [CH2](Chirp.md) 的直接证明一致。前三项即使 \(x\) 在峰外或不用 R5 也成立。中间的平方和是两张**独立**同形状原热表的精确整数相同率。不能据此把任何能带筛后的第零项还认作最大项。

最后，令 \(w_i=\max\mu-\mu_i,\ K_x=\sum_i e^{-x w_i}\)。则
\[
 H(i\mid P)=\log K_x+xE w_i-H(P).
\]
特别在 [#302 的原峰](../physical-peakturn302/Heat.md) \(x=1\)，
\(H(i)\ge(7/6-o(1))\log X,\ \log X\sim T/m\)，有
\(H(i\mid P)\ge (7/6-o(1))\log X\)。原峰中三维整数只解释了次阶熵。
这只约束按真实热律抽到的动量，未由此否定高能带之外存在很多极小热权的不同整数。
