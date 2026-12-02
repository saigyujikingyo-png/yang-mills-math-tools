# 四维有质量自由场的整球面交换阈值

取 \(\mathbb R^4\) 上协方差为 \((-\Delta+M^2)^{-1}\) 的一个实高斯场，固定 \(M>0\)。独立抽取两份场，各自观测半径 \(r\) 和 \(R=r+h\) 的球面，再交换两份外球面，记交换前后联合律的 Hellinger 亲和度为 \(A(r,h)\)。记 \(L=\log(r/r_0)\)，其中参考长度 \(r_0>0\) 固定。定义

\[
 h_*(r)=\frac{3}{2M}L-\frac{3}{4M}\log L,\qquad
 C_0=\frac{\sqrt\pi}{8}\left(\frac23\right)^{3/2}.
\]

**对任意正厚度路径 \(h(r)\)，当 \(r\to\infty\) 时，\(A\to1\) 当且仅当 \(h-h_*\to+\infty\)，\(A\to0\) 当且仅当 \(h-h_*\to-\infty\)。** 若 \(h-h_*\to s\in\mathbb R\)，则

\[
 A(r,h)\longrightarrow
 \exp\!\left[-C_0(Mr_0)^3 e^{-2Ms}\right].
 \tag{1}
\]

反向也成立，每个 \(0<a<1\) 对应唯一的厚度偏移 \(s\)。在 \(h=h_0+cL\) 内，等号 \(2Mc=3\) 已使亲和度趋于一。减去 \((3/4M)\log L\) 才出现可调的中间极限。以下给出球面全部角动量的一致估计、固定厚度的面积密度及有限半径误差。模型中的质量 \(M\) 是输入参数。把这种球面亲和度接入相互作用 Wilson 圆周的谱，仍需独立的联合律比较。[原球壳模型及交换定义](radial_shell_pilot.md)

完整球面的读数可定义为球谐坐标的联合随机分布。按单位三球的正交基，固定 \(r\) 时每个未标准化模的方差为 \(I_\nu(Mr)K_\nu(Mr)/r^2\sim1/(2r^2\nu)\)。其在 \(H^{-s}(S^3)\) 的均方范数有限当 \(s>1\)，也可以直接在标准化实模的可数乘积空间上取两个联合律。以下交换比较在这种意义下成立。[固定参数的大阶渐近](https://dlmf.nist.gov/10.41)

## 全角动量的径向界

令 \(\nu=j+1\)，其中 \(j=0,1,\ldots\) 是 \(S^3\) 球谐次数。相应实模的重数为 \(\nu^2\)。每个角模的两端标准化相关系数 \(\rho_\nu>0\) 满足

\[
 q_\nu=\rho_\nu^2=\frac{I_\nu(Mr)K_\nu(MR)}{K_\nu(Mr)I_\nu(MR)},\qquad
 -\log A=\frac12\sum_{\nu=1}^\infty \nu^2[-\log(1-q_\nu)].
 \tag{2}
\]

这里的 \(1/2\) 来自单实模的两副本亲和度 \(\sqrt{1-\rho_\nu^2}\)。同一个二维高斯模的互信息恰为 \(-\frac12\log(1-\rho_\nu^2)\)。因此此模型中两张球面的互信息等于 \(-\log A\)。由径向 Green 函数的变分比较，\(\rho_\nu\le\min(e^{-Mh},(r/R)^\nu)\)。特别地，固定 \(r,h>0\) 时乘积收敛。式 (2) 还表明固定 \(r\) 时 \(A\) 随 \(h\) 严格递增。可先在任意紧的正 \(h\) 区间截断求和，再用几何尾作一致极限，得到连续性。两端分别有 \(A(r,0+)=0,\ A(r,+\infty)=1\)。[径向变分与角模乘积](radial_shell_pilot.md) · [Bessel Wronskian](https://dlmf.nist.gov/10.28.E2)

设 \(\mathcal I_\nu=\int_r^R \sqrt{M^2+\nu^2/s^2}\,ds\)。对每个 \(\nu\ge1,\ 0<r<R\)，

\[
 \boxed{\quad |-\log\rho_\nu-\mathcal I_\nu|
 \le\frac12\int_r^R\frac{ds}{s\sqrt{\nu^2+M^2s^2}}
 \le\frac{1}{2M}\left(\frac1r-\frac1R\right).\quad}
 \tag{3}
\]

令 \(x=Ms\)，\(t=\log x\)，以下撇号对 \(t\) 求导。令
\(p=(\nu^2+x^2)^{1/2}\)，\(a=p'/(2p)=x^2/(2p^2)\)。
修正 Bessel 方程给出

\[
 u=(\log I_\nu(e^t))',\qquad v=-(\log K_\nu(e^t))',
 \qquad u'+u^2=p^2,\quad -v'+v^2=p^2 .
\]

两组上下比较函数分别为 \(p-a\pm1/(2p)\) 与 \(p+a\pm1/(2p)\)。代入前向方程所得残差为 \(a^2-a'\pm(1-2a/p)+1/(4p^2)\)。代入后向方程所得残差为 \(a^2-a'\pm(1+2a/p)+1/(4p^2)\)。注意 \(0\le a\le1/2\)，\(0\le a'=x^2\nu^2/p^4\le1/4\)，且

\[
 \frac{4a}{p}=\frac{2(p^2-\nu^2)}{p^3}\le\frac{4}{3\sqrt3\,\nu}<1.
\]

故两组加号给非负残差，减号给非正残差。在 \(t\to-\infty\)，\(u\to\nu\)，严格落在前向两界之间。对每个固定阶，在 \(x\to\infty\)，\(v-(p+a)=-1/(8x)+O_\nu(x^{-2})\)，故在所有充分大的 \(t\) 上落入后向两界。分别向前、向后传播标量常微分比较，于全实轴得到这些界。此处起比较作用的端点可以依赖 \(\nu\)，传播后所得的界对 \(\nu\) 同时有效。于是 \(|(u+v)/2-p|\le1/(2p)\)。对 \(t\) 积分即得 (3)。此证明中的固定阶展开只用于在无穷远判定比较函数的次序。[Bessel 方程与原点级数](https://dlmf.nist.gov/10.25) · [无穷远函数和导数展开](https://dlmf.nist.gov/10.40) · [Segura 的 Riccati 比较及 \(I_\nu K_\nu\) 乘积研究](https://arxiv.org/abs/2105.02524)

## 固定厚度的每面积极限

对每个固定 \(h>0\)，按内球面面积 \(2\pi^2r^3\) 归一有

\[
 \lim_{r\to\infty}\frac{-\log A(r,h)}{2\pi^2r^3}
 =\frac{1}{4\pi^2}\int_0^\infty k^2
   [-\log(1-e^{-2h\sqrt{M^2+k^2}})]\,dk
 =\frac{M^2}{8\pi^2 h}\sum_{\ell=1}^\infty\frac{K_2(2\ell Mh)}{\ell^2}.
 \tag{4}
\]

由 (3)，在 \(\nu/r\) 的任意紧区间内，\(-\log\rho_\nu=h\sqrt{M^2+(\nu/r)^2}+o(1)\)，误差一致。令 \(k=\nu/r\)。当 \(r\ge h\)，几何尾给 \(q_\nu\le e^{-hk}\)；又有 \(q_\nu\le e^{-2Mh}<1\)。故乘积的尾部 Riemann 和由常数倍 \(k^2 e^{-hk}\) 控制。展开对数的非负级数，利用
\(\int_0^\infty k^2e^{-t\sqrt{M^2+k^2}}dk=M^2 K_2(tM)/t\)
即得第二个等号。后一恒等式可由 \(k=M\sinh u\) 和 \(K_3(z)-K_1(z)=4K_2(z)/z\) 推出。作为独立物理对照，(4) 恰好等于平行 Dirichlet 平板自由实标量 Casimir 能量密度的绝对值。它在 \(M\downarrow0\) 时趋于 \(\pi^2/(1440h^3)\)。[Barone、Cavalcanti、Farina，式 (1)、(3) 和 (5)](https://arxiv.org/pdf/hep-th/0306011)

## 联合大半径、厚壳极限与有限参数界

设
\[
 d=\frac{rR}{h},\qquad \kappa=\sqrt{Md},\qquad \delta=\kappa^{-1},
 \qquad \epsilon_r=\frac{\kappa}{Mr},\qquad \epsilon_R=\frac{\kappa}{MR}.
\]
则 \(\epsilon_r^2=1/(Mh)+1/(Mr)\)，\(\epsilon_R^2=1/(Mh)-1/(MR)\)。对任意 \(r,h\to\infty\)，允许 \(h/r\) 无界，

\[
 -\log A(r,h)\sim Q(r,h),\qquad
 Q(r,h)=\frac{\sqrt\pi}{8}
 \left(\frac{Mr(r+h)}{h}\right)^{3/2}e^{-2Mh}.
 \tag{5}
\]

证明中有可用于有限半径的界。当 \(\epsilon_r\le1\)，

\[
\begin{aligned}
 \frac{-\log A}{Q}\ &\ge
 e^{-\delta^2}\max\!\left\{0,\ 1-\frac{8\delta}{e\sqrt\pi},\
             1+\frac{15\epsilon_R^2}{16}-\frac{32\delta}{\sqrt\pi}\right\},\\
 \frac{-\log A}{Q}\ &\le
 \frac{e^{\delta^2}}{1-e^{-2Mh}}
 \left(1+\frac{15\epsilon_r^2}{16}
          +\frac{105\epsilon_r^4}{512}+\frac{32\delta}{\sqrt\pi}\right).
\end{aligned}
\tag{6}
\]

令 \(z=\nu/\kappa\)，把根式有理化并用 \(\int_r^R s^{-2}ds=d^{-1}\)，得

\[
 w_{\epsilon_r}(z)\ \le\ 2(\mathcal I_\nu-Mh)\ \le\ w_{\epsilon_R}(z)
 \ \le z^2,\qquad
 w_\epsilon(z)=\frac{2z^2}{1+\sqrt{1+\epsilon^2 z^2}}.
 \tag{7}
\]

具体地，中间项为 \((2\nu^2/M)\int_r^R ds/[s^2(1+\sqrt{1+(\nu/Ms)^2})]\)。由 (3)，把 \(e^{-2\mathcal I_\nu}\) 换为 \(q_\nu\)，只需相乘 \(e^{\pm\delta^2}\)。将 \(q_\nu\) 换为 \(-\log(1-q_\nu)\) 时，商介于 \(1\) 和 \(1/(1-e^{-2Mh})\) 之间。剩下的是网格宽度 \(\delta\) 上 \(f_\epsilon(z)=z^2e^{-w_\epsilon(z)}\) 的 Riemann 和。

对 \(0\le\epsilon\le1\)，\(f_\epsilon\) 单峰，因为导数的符号由 \(\sqrt{1+\epsilon^2z^2}-z^2\) 决定。其上确界至多 4，在 \(z\le2\) 直接可见，在 \(z\ge2\) 用 \(w_\epsilon(z)\ge2z^2/(2+z)\ge z\)。当 \(\epsilon=0\) 上确界为 \(1/e\)。非负单峰函数的网格求和误差由其总变差乘以 \(\delta\) 控制，故这里至多为 \(2\delta\sup f_\epsilon\)。以 \(w=w_\epsilon(z)\) 换元，\(z^2=w(1+\epsilon^2 w/4)\)，分部积分给出

\[
 \int_0^\infty f_\epsilon(z)dz
 =\frac13\int_0^\infty w^{3/2}e^{-w}
         (1+\epsilon^2w/4)^{3/2}\,dw .
\]

以 \(\sqrt\pi/4\) 归一后，利用 \(1+3u/2\le(1+u)^{3/2}\le1+3u/2+3u^2/8\) 和 Gamma 积分，结果在 \(1+15\epsilon^2/16\) 与 \(1+15\epsilon^2/16+105\epsilon^4/512\) 之间。将这些结果分别用于 (7) 的两端即得 (6)，其中 \(\sqrt\pi/8\) 包括了式 (2) 的交换因子。由于 \(d\ge r\)，当 \(r,h\to\infty\) 时 \(\delta,\epsilon_r\to0\)，(5) 随即成立。进一步，在上面的极限中，各阶对交换亏量的相对贡献按 \(z=\nu/\kappa\) 构成概率测度，弱收敛至 \((4/\sqrt\pi)z^2 e^{-z^2}dz\)。这由 (7) 在紧集的一致收敛和 \(z\ge2\) 的可积尾同样得到。故在对数厚度上，决定整面极限的是 \(\nu\) 在 \(r\sqrt{M/h}\) 量级的角模。

## 临界窗及指定亲和度的厚度

若 \(h=h_0+cL,\ c>0\)，由 (5) 有

\[
 -\log A\sim \frac{\sqrt\pi}{8}
 \left(\frac Mc\right)^{3/2}r_0^3 e^{-2Mh_0}
 L^{-3/2}\exp[(3-2Mc)L].
 \tag{8}
\]

在 \(2Mc<3\) 时 \(A\to0\)。在 \(2Mc\ge3\) 时 \(A\to1\)，且等号处 \(1-A\) 的首项就是 (8) 右侧的常数乘 \(L^{-3/2}\)。把 \(h=h_*+s\) 代入 (5) 得 (1)。极限函数对 \(s\) 严格递增，值域是 \((0,1)\)。对任意 \(h(r)>0\)，若 \(h-h_*\) 有振荡，将其沿子列同任意两个固定偏移比较，再用 \(A(r,h)\) 对 \(h\) 的单调性，即得开头三个极限的充要条件，包含 \(\pm\infty\)。

对固定目标 \(0<a<1\)，定义 \(h_a(r)\) 为 \(A(r,h)=a\) 的唯一解，令
\(D_a=\tfrac12\log[C_0(Mr_0)^3/(-\log a)]\)。还有下一阶的位置公式

\[
 M h_a(r)=\frac32L-\frac34\log L+D_a+
 \frac{\tfrac38\log L-\tfrac12D_a+\tfrac5{16}}{L}
 +O_a\!\left(\frac{(\log L)^2}{L^2}\right).
 \tag{9}
\]

固定 \(M,r_0\)。初步极限已定位 \(x=Mh_a=\frac32L+O(\log L)\)。在这一窗口 \(\delta\)、\(h/r\)、\(e^{-2x}\) 比 \(x^{-2}\) 小，由 (6) 可得

\[
 -\log A=\frac{\sqrt\pi}{8}(Mr)^3 x^{-3/2}e^{-2x}
          \left(1+\frac{15}{16x}+O(x^{-2})\right).
\]

取对数，等于固定值 \(\log(-\log a)\)，将右端的 \(x\) 展开到 \(1/L\) 即得 (9)。具体地，主导函数 \(-2x-\frac32\log x+15/(16x)\) 的导数在该窗口绝对值至少 \(2\)，故展开后剩下的 \(O_a((\log L)^2/L^2)\) 也是位置误差。

同一个估计也适用于正实幂 \(p\)，包括 \(p\) 随半径变化。设 \(\kappa_p=\sqrt{Md/p}\)，若 \(pMh\to\infty,\ \kappa_p\to\infty,\ \kappa_p/(Mr)\to0\)，则

\[
 \sum_{\nu\ge1}\nu^2[-\log(1-q_\nu^p)]
 \sim\frac{\sqrt\pi}{4}\kappa_p^3e^{-2pMh}.
 \tag{10}
\]

在 (7) 把 \(2(\mathcal I_\nu-Mh)\) 乘 \(p\)，取 \(z=\nu/\kappa_p\)，即在 (6) 中得到 \(\delta=\kappa_p^{-1}\)、两端 \(\epsilon=\kappa_p/(Ms)\)、指数 \(pMh\)。式 (10) 没有 (2) 的 \(1/2\)。例如固定 \(h>0\)，若 \(p=(3L/2-3\log L/4)/(Mh)+s+o(1)\)，则 (10) 左侧趋于 \(2C_0(Mr_0)^3e^{-2Mhs}\)。若 \(p\) 必须是整数，其有界舍入偏移会保留在该常数里。

## 数值复核

在项目根目录运行 \(\texttt{python3 -B scalar/radial_shell_threshold.py}\)。程序从指数缩放的 \(I_\nu,K_\nu\) 直接算 (2)。算至阶数 \(N\) 时用 \(s=(r/R)^2\) 的 \(\sum_{\nu>N}\nu^2 s^\nu/[2(1-e^{-2Mh})]\) 夹住剩余对数亏量。以下小数使用双精度；截断与渐近误差来自解析不等式。[复算程序](radial_shell_threshold.py) · [Amos 特殊函数原始实现](https://netlib.org/amos/) · [SciPy 特殊函数源码](https://github.com/scipy/xsf) · [项目有限角模工具，固定提交第 377 行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c09d06afc76790c41b21e0ec421830864ae20b0b/math_tools/tool.py#L377)

- 在 \(Mr=0.5,2,8,32,128\)，\(h/r=0.02,0.3,2\)，\(\nu=1,2,5,12,32,64\) 的 90 组比对中，(3) 最右界的最大实测使用比例为 \(0.249964\)。
- \(M=h=1\) 时，(4) 的积分与独立的前 40 个 \(K_2\) 项同得 \(0.00327154233084\)。\(r=8,16,32\) 时，按内面积的 Bessel 乘积依次落在 \([0.00390462,0.00390492]\)、\([0.00358311,0.00358331]\)、\([0.00342603,0.00342620]\)。
- \(M=r_0=1,\ h=h_*\) 时，\(r=8,24,64,128\) 的全乘积约为 \(0.70982331,\ 0.77390628,\ 0.80766883,\ 0.82226601\)。每组截断的亲和度区间宽度小于 \(6\times10^{-11}\)。在 \(L=100,300\)，(6) 给出区间 \([0.88188913,0.88189019]\) 和 \([0.88461919,0.88461931]\)。极限 (1) 为 \(0.8863882587\)。
- \(M=r_0=1,\ a=0.9\) 时，在 \(L=40\) 由 (6) 夹出的所需厚度在 \([57.34296,57.34300]\)，由 (9) 截至 \(1/L\) 得 \(57.34244\)。在 \(L=300\) 两个结果分别为 \([445.7977966,445.7977972]\) 和 \(445.7977685\)。
- 在远超对数厚度的对照 \(M=1,\ h=8r\)，先除去指数 \(e^{-2Mh}\) 再直接算 Bessel 乘积。\(r=24,96,384\) 的 \((-\log A)/Q\) 依次为 \(1.024251,\ 1.006330,\ 1.001601\)。在 \(\nu/\kappa\ge26\) 以 (7) 的 \(e^{-\nu/\kappa}\) 控制剩余项，以上三组归一化区间宽度均小于 \(9\times10^{-9}\)。
