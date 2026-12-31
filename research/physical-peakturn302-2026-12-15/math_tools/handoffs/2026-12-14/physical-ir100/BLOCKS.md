# 有整数重数和任意剪切换基的三种正谱

下文全用自然对数。长度单位已固定。构造只用收敛级数，名称「光子」和「有质量振子」标明所用频率。不需把任何抽象表鉴定为某个格场论的极限。

## 1　公共几何

令 \(B\) 的四列为实欧氏空间中的一组格基，\(v=|\det B|\)。
固定一列为时间，把另外三列放在空间超平面内，可写为
\[
 B=\begin{pmatrix}t&0\\ Aw&A\end{pmatrix},\qquad
 t>0,\quad a=|\det A|,\qquad v=ta .
\]
取空间取向使 \(\det A>0\)。\(w\) 是以空间周期为单位的平移。记
\[
 H_{B,h}(u)=\sum_{k\in\mathbb Z^4}
    \exp(-4\pi^2u|B^{-T}(k+h)|^2),\qquad H_B=H_{B,0}.
\]
在零及无穷两端使用同一个高斯的两种求和
\[
 H_{B,h}(u)=\frac{v}{(4\pi u)^2}
       \sum_{d\in\mathbb Z^4} e^{-|Bd|^2/(4u)}e^{2\pi i h\cdot d}.
\]
这是将平移高斯的周期和作 Fourier 级数。下文的零位减法保证每个积分在零处收敛。

定义
\[
\begin{split}
 J(t)&=\int_0^\infty
 \left[\frac{t}{\sqrt{4\pi u}}\sum_{j\ne0}e^{-j^2t^2/(4u)}
                    -1+e^{-u}\right]\frac{du}{u},\\
 G_1(B)&=\tfrac12\log v-J(1)+
      \int_0^\infty
        [H_B(u)-v/(4\pi u)^2-1+e^{-u}]\frac{du}{u}.
\end{split}                                                        \tag{1}
\]
\(J\) 在无穷端用一维求和后余量 \(O_t(u^{-1/2})\)。
\(u=t^2s\) 给 \(J(t)-J(1)=-2\log t\)。同理 \(G_1(\lambda B)=G_1(B)\)。
左乘正交阵、右乘 \(U\in GL(4,\mathbb Z)\) 都保持 \(G_1\)。

记
\[
 b_\gamma(A)=\frac a{\pi^2}\sum_{d\in\mathbb Z^3\setminus\{0\}}|Ad|^{-4},
 \qquad \omega_k=2\pi|A^{-T}k|.
\]
则
\[
 G_1(B)=\tfrac12\log a-\tfrac32\log t+t b_\gamma(A)
      -2\sum_{k\ne0}\log|1-e^{-t\omega_k+2\pi i k\cdot w}| .          \tag{2}
\]
证明是只在时间波数上用高斯求和，得到
\[
 H_B(u)=\frac{t}{\sqrt{4\pi u}}
   \sum_{j\in\mathbb Z}e^{-j^2t^2/(4u)}
   \sum_{k\in\mathbb Z^3} e^{-u\omega_k^2+2\pi i j k\cdot w}.
\]
\(j=0\) 项减去体积项后按空间格求和，积分用
\(\int_0^\infty u^{-3}e^{-r^2/(4u)}du=16/r^4\)，给 \(t b_\gamma\)。
\(j\ne0,k=0\) 给 \(J(t)\) 中的第一项。其余积分逐项为
\(e^{-t|j|\omega_k+2\pi i j k\cdot w}/|j|\)，绝对可和。配对 \(j,-j\) 给 (2)。
在正矩形上 \(D G_1\) 恰为 [第 91 轮 (E1)](../../2026-12-13/physical-renorm91/RECTANGULAR.md) 中的 \(G\)。

## 2　带六个背景周期的一色光子

取 \(g>0\)，\(\eta\) 是六个 \(\mathbb R/\mathbb Z\) 数组成的反对称矩阵。对实反对称矩阵 \(N\) 用
\(|N|_\wedge^2=\sum_{i<j}N_{ij}^2\)。定义
\[
 M_g(B;\eta)=e^{G_1(B)}g^{-3}
 \sum_{N\in\mathbb Z^6+\eta}
  \exp[-\pi v g^{-2}|B^{-T}NB^{-1}|_\wedge^2].                       \tag{3}
\]
实数代表元任意。该数严格正，保持共同缩放。
同时作 \(B\mapsto BU,\ \eta\mapsto U^T\eta U\)，换指标 \(N\mapsto U^TNU\)，数值不变。
所以包含真几何换基给出的每条有理位置接缝，分母无上限。
这也是一个只依赖二周期的抽象背景。它没有给出带边界、支撑在局部曲面上的原 Wilson 扭曲算子。

按 \(0i\) 与 \(23,31,12\) 把 \(\eta\) 写作 \(\xi,\zeta\)。
取 \(m=(N_{23},N_{31},N_{12})\)，\(N_{0i}=\alpha_i\)。
空间面积部分的物理向量为 \(Am/a\)。若 \(\ell_i=m\cdot(w\times e_i)\)，此处 \(e_i\) 为标准基，
混合部分的物理向量为 \(t^{-1}A^{-T}(\alpha-\ell)\)。故在 \(\alpha\) 上再作三维高斯求和，
取对偶指标符号使相位为 \(e^{2\pi i e\cdot(\ell-\xi)}\)，前因子为
\(g^3t^{3/2}a^{-1/2}\)。它精确消去 (2) 的两项对数及 (3) 的 \(g^{-3}\)。所得为
\[
\begin{split}
 M_g(B;\eta)
 &= e^{t b_\gamma(A)}
 \prod_{k\ne0}(1-e^{-t\omega_k+2\pi i k\cdot w})^{-2}\\
 &\quad\times\sum_{\substack{m\in\mathbb Z^3+\zeta\\e\in\mathbb Z^3}}
 \exp\!\left[-\frac{\pi t}a(g^2|Ae|^2+g^{-2}|Am|^2)
        +2\pi i\big(w\cdot(e\times m)-e\cdot\xi\big)\right].
\end{split}                                                        \tag{4}
\]
在乘积中 \(k,-k\) 同时存在，故无相位时每个非零波数有两个振子。
给各振子选非负整数占数，再给出 \(e,m\)，每项的重数就是一。
无背景时首指数 \(b_\gamma\) 单重。能量都以这个首指数为零。
动量由占数与 \(e\times m\) 相加再左乘 \(2\pi A^{-T}\)。
因 \(A^{-T}(e\times m)= (Ae\times Am)/a\)，由几何平均和三角不等式得 \(|p|\le E\)。
普通圈上总标记为整数，磁背景下可以有分数平移相位。切换时间方向只需在新基重做 (4)。

特别把 \(\eta\) 限于 \((q^{-1}\mathbb Z/\mathbb Z)^6\)，即取六个 \(j/q\bmod1\)。
沿三个电周期的 Fourier 投影恰为 \(e\) 的某个模 \(q\) 余类
（采用 (4) 时角色为 \(-e\bmod q\)）。
每个余类都有整数正谱。\(w=0\) 时，\(\mathcal Z(m,\xi)\) 的非负性由 (3) 保证，
去掉电缝增大配分由 (4) 保证。对 \(\xi\) 作平均得到 \(e=0\bmod q\)，
此时移走空间余类 \(\zeta\) 增大高斯和，因其 Fourier 系数非负。
对其余电余类同样用移格高斯，故满足
[第 86 轮 (27)–(28)](../../2026-12-13/physical-confinement86/DUAL.md) 中的上端。
这里的普通表取单连通标号 \(A_{\rm ker}=0\)，不主张实现每种中心商的额外局域来源。

## 3　有质量的正谱底座

取固定 \(m_0>0\)。令
\[
 \begin{split}
 L_h(B)&=-\tfrac12\int_0^\infty e^{-m_0^2u}
            [H_{B,h}(u)-v/(4\pi u)^2]\,\frac{du}{u},\\
 F(B)&=\tfrac12\sum_{h\in\{0,1/2\}^4}\exp L_h(B).
 \end{split}                                                       \tag{5}
\]
右乘 \(U\) 时 \(h\mapsto U^T h\bmod1\) 给置换。各项均为实正数。
和式前除二只在时间方向执行一次。按 (2) 的时间求和，这次保留所有空间波数，有
\[
\begin{split}
 e^{L_h(B)}
 &=e^{t b_h(A)}
   \prod_{k\in\mathbb Z^3}
       \big(1-e^{-t\sqrt{m_0^2+\omega_{k+h_s}^2}
                       +2\pi i[(k+h_s)\cdot w-h_0]}\big),\\
 b_h(A)&=-\frac{a}{32\pi^2}
        \sum_{d\ne0}\cos(2\pi h_s\cdot d)
          \int_0^\infty u^{-3}
            e^{-m_0^2u-|Ad|^2/(4u)}du .
 \end{split}                                                       \tag{6}
\]
这里 \(h_s\) 为后三个分量。配对 \(k+h_s\) 与其负消去虚部，
亦可直接按对数级数逐项检查。\(h_0=0,1/2\) 两项平均后只留下偶数占用，
系数全为正整数。每个波数最多占用一份。
因总占数偶，平移标记全为整数。每份占用的能量支配物理动量，
统一按最大 \(b_h\) 作首指数归一只会增加能量。由 (6) 还有
\[
                     |b_h(A)|\le b_\gamma(A)/2 .                    \tag{7}
\]

正矩形 \(A\) 上，\(b_h\) 最大者为空间三分量全为 \(1/2\)，记作 \(b_F\)。
在 (6) 的积分内部补回零项再分轴，每个轴的交错高斯和严格正（由高斯求和），
小于无交错和，且小于一（相邻两项配对）。因此三轴全交错给唯一极小积，
也给 \(b_F>0\)。同理，四轴全交错在 (5) 中给最大项。

## 4　无穷方向

对于至少一根无穷边、其余边长为 \(\ell_i>0\) 的正矩形，以 \(k\le3\) 记有限边数。
按每四体积取对数极限，有
\[
 \begin{split}
 p_\gamma(\ell)&=\frac1{\pi^2}\sum_{d\in\mathbb Z^k\setminus\{0\}}
                          |\ell d|^{-4},\\
 p_F(\ell)&=-\frac1{32\pi^2}\sum_{d\in\mathbb Z^k\setminus\{0\}}
        (-1)^{\sum_i d_i}\int_0^\infty
                  u^{-3}e^{-m_0^2u-|\ell d|^2/(4u)}du,\\
             &\hspace{12mm}0\le p_F(\ell)\le p_\gamma(\ell)/2 .
 \end{split}                                                       \tag{8}
\]
先放开一根轴，在 (4)、(6) 读首指数，再用可和级数放开其余轴。
多根同时趋于无穷也有此极限，因正整数热迹使单位体积对数配分在每轴非增，
用共同下截断与逐轴下确界夹逼。对无穷方向结论只需普通圈。
三根空间轴都无穷、时间为 \(t\) 时，
\[
 p_\gamma(t)=\frac{\pi^2}{45t^4},\qquad
 t p_F(t)=\int_{\mathbb R^3}\frac{d^3p}{(2\pi)^3}
              \log(1+e^{-t\sqrt{m_0^2+|p|^2}}).
\]
末式用 (6) 的最大项作 Riemann 和。它具有指数率 \(m_0\)，下界可限 \(|p|\le t^{-1/2}\)，
上界可先取出 \(e^{-m_0(t-1)}\)。在四边均缩为固定正形状的 \(X\) 倍时，
\(F(XB)=O_B(1)\) 在正紧集上一致。确实在 (5) 令 \(u=X^2s\)，
小 \(s\) 的被积函数由格和的指数尾控制，\(s\ge1\) 时丢掉非正的热核项即可。
