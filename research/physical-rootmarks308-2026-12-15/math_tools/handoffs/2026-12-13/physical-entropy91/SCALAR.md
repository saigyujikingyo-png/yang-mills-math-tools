# 矩形和谱速度约束有一个显式可行点

这一页检验 [SHAPES](SHAPES.md)、[FLUX](FLUX.md) 的适用极限。
即使把这两页的形状同时取遍所有正实长宽比、把时间取遍所有正实数，
也不能仅从这些条件推出 \(\lambda^{-1}>0.837537\)。
这里构造的是尺度平均后的放宽问题的解。它没有 \(b\to0\) 的 Wilson 原谱，
也没有原相、逐层整数编号或任何特定的紧单群。

## 51　显式形状函数

记四体积 \(V_4=\prod_i\ell_i\) 和
\[
 \Theta_\ell(z)=\sum_{n\in\mathbb Z^4}
       \exp(-4\pi^2 z\sum_i n_i^2/\ell_i^2),\qquad
 D(\ell)=\tfrac12\int_0^\infty
       [\Theta_\ell(z)-V_4/(4\pi z)^2-1+e^{-z}]\,\frac{dz}z .
\]
小 \(z\) 用高斯的 Poisson 求和，大 \(z\) 直接看非零项，积分都收敛。
由改变变量，\(D(c\ell)=D(\ell)-\log c\)。对任一轴取 \(t=\ell_0\)，
空间为 \(L\)，\(p_n=2\pi(\sum_{i=1}^3 n_i^2/L_i^2)^{1/2}\)。则
\[
 \begin{split}
 H(L)&=\frac{\prod L_i}{2\pi^2}\sum_{k\in\mathbb Z^3\setminus\{0\}}
                     \left(\sum_i k_i^2L_i^2\right)^{-2},\\
 \partial_t D&=H(L)-1/t-\sum_{n\ne0}\frac{p_n}{\exp(tp_n)-1}.
 \end{split}                                                        \tag{68}
\]
为核对第二式，先仅在时间上用 Poisson 变换。
零绕数项减去四维体积项，余下三维再作 Poisson 变换，积分得 \(t H(L)\)。
非零时间绕数中的空间零项，连同 \(-1+e^{-z}\)，改变变量 \(z=t^2v\)
给出常数减 \(\log t\)。其余项用
\[
 \int_0^\infty z^{-3/2}\exp(-p^2 z-n^2t^2/(4z))\,dz
                =\frac{2\sqrt\pi}{|n|t}\exp(-p|n|t)
\]
即得 \(-\sum_{n\ne0}\log(1-e^{-tp_n})\)。
这些恒等式在正紧形状上逐项可微。

令 \(b_0=H(1,1,1)\)，\(G=(D-D(\mathbf1)+\frac12\log V_4)/b_0\)，
\(h=H/b_0,\ \lambda=1/b_0\)。于是
\[
 J_*=\tfrac43(D-D(\mathbf1)+\log V_4),\qquad
 m_L=\tfrac43\sum_{n\ne0,k\ge1}p_n\delta_{kp_n},\qquad
 d\nu_L=\tfrac\lambda2 dE+\tfrac{3\lambda}4\,dm_L.
\]
\(H(L)/\prod L_i\) 逐坐标不增。(42)、(43)、(45)、(55)–(56) 恒成立。
每个标记的能量对 \(\log L_i\) 的相对速度为
\(u_i=-4\pi^2 n_i^2/(L_i^2 p_n^2)\)，每个都在 \([-1,0]\) 且总和为 \(-1\)。
以份额 \((1+u_i)/2\) 作空间分解可直接代回 (61)，
其中 \(4/3\) 来自 \(J_*\) 中在空间轴上微分的对数项，
真空项 \(tH(L)\) 经过相减消掉。每个标记在 \(dm_L/E\) 中的质量为 \(4/(3k)\)，
所以 (46)、(57) 也成立。

## 52　立方体上的确切窗口

对 \(J_*\) 在单位立方体轮换四个方向，得
\[
 b_0=\frac34+\sum_{n\in\mathbb Z^3\setminus\{0\}}
                 \frac{2\pi|n|}{e^{2\pi|n|}-1}.
\]
[scalar_relax.py](scalar_relax.py) 用 Machin 公式的交错和界住 \(\pi\)，
整数平方根和指数函数的向外交错展开计算 \(\max|n_i|\le8\) 的 115 个平方长度。
第 \(j\ge9\) 方壳至多 \(26j^2\) 点，每项至多 \(6j/(400^j-1)\)，
上端公比小于 \(1/100\)。结果为
\[
                0.837536910696081<b_0<0.837536910696082 .           \tag{69}
\]
因此要越过 (69) 或直接推出无流量，需要增加没有出现在此放宽中的原始信息。
例如有序根的整数穿越量、空间标记、或关于群和作用的长时估计。
没有仅因这个数值接近某个特定模型的压力就做普适性推断。
