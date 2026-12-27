# 原普通热压的自由玻色下界

在 [UV](UV.md) 同样的指定极限与纸面输入下，还有
\[
 \boxed{\qquad
       \frac{D\pi^2}{45}\ \le\,
       \liminf_{t\downarrow0}t^4p_0(t)
       \ \le\ \limsup_{t\downarrow0}t^4p_0(t)\ \le C ,
                           \qquad D=\dim G .\qquad}                \tag{F1}
\]
左边是每色两个实横向极化的自由玻色压强系数。本页只证下界。等号的两种证明见 [SHORT](SHORT.md) 和 [THERMODYNAMICS](THERMODYNAMICS.md)。以下直接从实际中间层的无旗区域读出有限个横向模式，再用 [COLLISION](COLLISION.md) 比较**同一原转移**的短时迹。没有在矩形上假设另一条 RG 轨道。

## 1　主质量只在伴随作用平凡的图中

取原正位移 \(h\)，在 [SLICE (L2)](SLICE.md) 中 \(n=(\log h)^{A+o(1)},\ \epsilon\asymp h^{-1/2}\)。若某图 \(k=D\)，则 \(g_i\in\ker(\operatorname{Ad}:G\to O(D))\)。此核为有限群，因为 Lie 中心为零，群紧。对全部此类交换四元组按同时共轭取一个代表。可先给它们取足够小的图，使在 (L2) 的表示下各图两两不交，再补其他图覆盖余下的紧集。有限个不同空间三元组轨道之间也可取互不相交的小邻域。下面把 \(k=D\) 的图称为主图。

由 [VOLUME §3](VOLUME.md)，其余图在 (L9) 归一后质量 \(o(1)\)。当 \(D>3\) 时严格幂次差保证此事，\(D=3\) 时真子代数至多一维而少了一个对数。主图内，对每个固定 \(C>0\)，
\[
                        n^C|Y|\longrightarrow0
                                   \quad\text{依概率}.             \tag{F2}
\]
具体地，由 VOLUME §1–2 环带计算，\(D>3\) 时半径 \(\rho\gg\sqrt\epsilon\) 的环带占比至多 \(C'\sqrt\epsilon/\rho\)，指数积分按该文第 3 节处理。若 \(D=3\)，每条二进环带占比至多 \(C'/(1+|\log\epsilon|)\)。从 \(n^{-C}\) 以上求和分别至多 \(O(n^C\sqrt\epsilon)\) 和 \(O_C(\log n/(1+|\log\epsilon|))\)，都趋零。图外场丢弃的质量由 (L1) 处理。

在每个主图内对完整 (L2) 域积分，按 (L3)、(L5)，给定 \(Y\) 后的 \(Z\) 律与
\({\cal N}_{\mathcal D}(0,\epsilon^2 K_Y^{-1})\) 的全变差为 \(o(1)\)，并可另取独立点 Haar。确实指数余项和 Jacobian 比的误差一致趋零，截断外的高斯尾趋零。此处只需对主图使用全域，故不受图重叠分配的影响。由 (F2)，\(K_Y\) 可进一步换成 \(K_0\)。精度的差至多 \(n^{C'}|Y|\)，两个逆矩阵及维数为 \(n^{O(1)}\)，用高斯 KL 公式及 Pinsker，先在固定足够大 \(C\) 的 \(n^C|Y|\le1\) 上比较，再去掉例外。主图的 \(K_0\) 都是相同的无扭转符号。

## 2　每张空间片的横向模式是局部读数

固定有限个非零 \(k\in\mathbb Z^3\)，在每对 \(\{k,-k\}\) 中只选一个。此处 \(k\) 表空间波数。对 \(n\) 足够大，记
\(d_s(k)=(e^{2\pi\mathrm i k_i/n}-1)_{i=1}^3\)，取其 Hermite 正交补的单位正交基 \(e_{k,1},e_{k,2}\)，可令其趋于 \(k^\perp\) 的固定实基。对主图中的 \(Z\)，取格点时间 \(j\)，记每个极化的复颜色向量
\[
  X_{k,a}(j)=\frac n\epsilon\,
     \frac1{n^3}\sum_{\mathbf x}e^{-2\pi\mathrm i k\cdot\mathbf x/n}
                           e_{k,a}^\dagger Z^{\rm sp}(\mathbf x,j).
                                                                    \tag{F3}
\]
对任意两张片，允许每片单独作一个同时作用于全部颜色向量的实正交变换。所有这种不变量的有界连续检验，都能由对应两张实际粗空间片各自读到，期望误差 \(o(1)\)。

为证明这一点，在每张实际空间片上使用 [ORBIT §3](ORBIT.md) 的表示选择，允许从全部主空间图中选第一个可行者。取 \(\delta\) 统一小于空间轨道分离阈值，\(\|W\|\) 界允许各图所需的固定最大幂。主图真实代表总可行。不同空间扭转轨道不混淆，同一轨道的不同代表可先作一次常值共轭。于是两组可行表示的相对规变是 \(\exp\phi_{\mathbf x}\,w\)，\(\|\phi\|\le\epsilon n^{C'}\)，\(|\operatorname{Ad}w\,Y_i-z_i|\le\epsilon n^{C'}\)，如 (O4) 的证明。此处空间扭转的 Ad 全为恒等，因此
\[
 W_i(\mathbf x)
   =\operatorname{Ad}w\, Z_i^{\rm sp}(\mathbf x)
      +c_i+\phi_{\mathbf x}-\phi_{\mathbf x+e_i}
                 +O((\epsilon+|Y|)\epsilon n^{C''}),
\]
\(c_i\) 为空间常数。把 \(W\) 代入 (F3)，常数与梯度项都消失，余项按 (F2) 依概率趋零，旋转 \(\operatorname{Ad}w\) 可依赖整张片。对检验函数先限制到高斯读数的一组紧集，再用一致连续性即可。这一估计量仅用于有界检验，未假设任一固定规变选择在全空间连续。

## 3　二维极化的时间协方差

记片间时间差除以 \(n\) 趋于 \(v\in[0,1]\)。无扭转的 \(K_0\) 在非零频率的横向空间上为 \(d^\dagger M d\)。固定空间 \(k\ne0\) 和整数时间波数 \(l\)，令 \(p=(2\pi k,2\pi l)/n\)，则 \(M(p)\to I\) 由 (L4) 的导数上界给出。向量 \((e_{k,a},0)\) 属于这个四维横向空间。按单位 Fourier 规范，(F3) 等于各时频分量投影再乘 \(1/(n\epsilon)\) 并求和。故每个颜色、每个极化的极限复协方差为
\[
 G_k(v)=\sum_{l\in\mathbb Z}
           \frac{e^{2\pi\mathrm i l v}}{4\pi^2(|k|^2+l^2)}
      =\frac{\cosh(2\pi|k|(1/2-v))}{4\pi|k|\sinh(\pi|k|)} .        \tag{F4}
\]
求和极限用 (O5) 之前的逆阵界。低频由 \(C/(|k|^2+l^2)\) 支配，高频附加总量 \(C y^C/n\to0\)。末式可由 \(-\partial_v^2+(2\pi|k|)^2\) 的周期 Green 函数验证，端点导数跳跃为 \(-1\)。不同选取的 \(k\)、极化、颜色在极限独立。实场的负频率为共轭，已只取一半，故复向量的实部和虚部相互独立，各方差为 \(G_k(0)/2\)。用 \(\sqrt{2/G_k(0)}\) 同时归一两实分量。对两片，这些标准实高斯的同号相关系数为
\[
                     \rho_k(v)=G_k(v)/G_k(0).
\]
协方差的陈述针对主图的 \(Z\)，实际测试只施于第 2 节说明的旋转不变量。

## 4　同一圆上的短时迹必有自由项

固定整数 \(m\ge3\) 表示长短圆比，与截取层号无关。固定 \(0<\alpha<\Lambda<\infty\)，取波数环带 \(\alpha m\le|k|\le\Lambda m\)。设 \(q\) 是第 3 节所有实变量的数目，则
\[
             q=2D\,\#\{k\in\mathbb Z^3:\alpha m\le|k|\le\Lambda m\}.
\]
因每对波数有两个极化、各有实部和虚部，按完整频格计数系数为 \(2D\)。以下取 \(m\) 足够大使 \(q>0\)。近距取 \(v=1/(2m)\)，对径取 \(v=1/2\)。于是
\[
      \rho_k=\frac{e^{-\pi |k|/m}+e^{-2\pi |k|+\pi |k|/m}}
                           {1+e^{-2\pi|k|}},\qquad
      \theta_k=1/\cosh(\pi |k|).
\]
前者有统一上端 \(\rho_*<1\) 可只依赖 \(\alpha\)，后者至多 \(2e^{-\pi\alpha m}\)。

实际读数用 [COLLISION §3](COLLISION.md) 的 \(f\)，代入归一化的 (F3) 单片估计量。取能覆盖读锥的原路径段，长度 \(a=o(1)\) 为中间格距的偶数倍，段中心对齐中间格，种子各侧独立。令 \(s=a+\lceil (R/(2m))d_{\rm mid}\rceil/d_{\rm mid}\)，其中 \(d_{\rm mid}\) 为中间格距的倒数。则 \(s\le R/2-a\) 对充分大 \(h\) 成立，\(2g=2(s-a)\ge R/m\)。由于两个段的粗片在其各自中心且间距对齐，满足 (C1)。真 \(S(R/m)\ge S(2g)\)。

先固定 \(m,\alpha,\Lambda\)。按 (R1) 取 \(h=a_p+c_G\log(R/X)\)。先令 \(N\to\infty\)，再令 \(X\downarrow0\)。由 (U7) 的能量上端或 [SMALL §3](SMALL.md) 使用的 (N1) 与时间凸性，
\(S(R-2a)-S(R)=o(1)\)，故 (C1) 的 \(\eta\to0\)。前者具体可写成
\[
 0\le S(R-2a)-S(R)
        \le \frac{4a}{R}[S(R/2)-S(R)] .
\]
第 1–3 节的高斯近似误差一致于 \(N\ge j(h)\)，而 \(f\) 的有界常数只需对固定 \(m\) 使用。即使粗层读数在固定 \(h\) 下没有单独极限，也可以在 (C1) 中用一致误差及极限的上、下界。由 (C5)，
\[
 \begin{split}
 \liminf_{X\downarrow0}\,[S(X/m;X^3)-S_\square(X)]
   &\ge 2D\!\!\!\sum_{\alpha m\le|k|\le\Lambda m}
                     -\log(1-\rho_k^2)\\
   &\hspace{5mm}-C_{\alpha,\Lambda}(1+\log m+m^3e^{-\pi\alpha m}).
 \end{split}                                                        \tag{F5}
\]
在先取小盒极限后，才令 \(m\) 增长。未对随 \(h\) 增长的高斯检验使用无界一致性。

## 5　扣掉有限空间的共同项

置 \(t=X/m\)。由 [第 85 轮 PRESSURE (P5)](../../2026-12-12/physical-thermal85/PRESSURE.md) 的轴交换恒等式，
\[
       S(t;X^3)
           \le X^3 t P(t,\infty,X,X)+S(X;t,X,X).
\]
在已有一条无限轴时，依次将两根 \(X\) 轴放开。每根的压强差由同文 (P3) 把 \(X\) 缩至 \(t\)，再用 (U6)，至多 \(C/(X^2 t^2)\)。故第一项至多 \(m^3 t^4 p_0(t)+Cm\)。第二项由 (U7) 至多 \(L_0(t)+Cm^2\)，而 \(S_\square(X)\ge L_0(X)-C\)。固定 \(m\) 后 \(L_0(t)-L_0(X)\to0\)。所以
\[
 \liminf_{t\downarrow0} t^4p_0(t)
 \ \ge\ m^{-3}\liminf_{X\downarrow0}
             [S(X/m;X^3)-S_\square(X)]-C/m .
\]
这里的 \(C\) 独立于 \(m\)。

代入 (F5)，令 \(m\to\infty\) 得环带积分
\(2D\int_{\alpha\le|x|\le\Lambda}-\log(1-e^{-2\pi|x|})\,dx\)。
放开环带，用正项级数得
\[
  2D\int_{\mathbb R^3}-\log(1-e^{-2\pi|x|})\,dx
         =\frac{2D}{\pi^2}\sum_{j\ge1}j^{-4}
         =\frac{D\pi^2}{45}.
\]
末个级数也可由 \([-\pi,\pi]\) 上 \(x^2\) 的 Fourier 系数 \(4(-1)^j/j^2\) 和 Parseval 得出。于是 (F1) 成立。由 (R2)，任一固定实裸位移的短圆上下端相同。

