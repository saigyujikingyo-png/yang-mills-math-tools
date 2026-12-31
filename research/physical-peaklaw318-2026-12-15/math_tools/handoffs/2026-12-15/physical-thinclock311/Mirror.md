# E17 的轴上镜像及反向配对

2026-12-30。按 #306 Second 的 E5–17 和 E23，\(x\) 是时间，\(y\) 是固定借道方向。下面给出满足小面和绕圈上端的平坦联络，在该联络上 E17 的非零镜像收缩确实有 \(1/(s n^4)\) 主项。这个例子只检验代数，不能反驳原场条件期望中的进一步平均。

## 1　平坦轴向例

令 \(y\) 周期为 \(n\to\infty\)，另外两个横周和时间周期均大于 \(20R\)，\(R/n\to\infty,\ s/n\to\infty\)。取单位虚四元数 \(a\)，所有正 \(y\) 边为 \(\exp(a/s)\)，其余边为一。则每面精确平坦，
\[
 H_y=\exp(an/s),\quad \|\operatorname{Ad}H_y-I\|_{\rm op}
                 =2|\sin(n/s)|\le2n/s .
\]
只有 \(u=kn\hat y\) 的移格能进入固定面读数。该场上所有 \(V_g=1\)，且 \(P_{z,u}=\operatorname{Ad}\exp(-akn/s)\) 与 \(z\) 无关，E16 换框误差逐项为零。记 \(\operatorname{skew}M=(M-M^{\mathsf T})/2\)，\([a]_\times b=a\times b\)。E23 的固定面收缩矩阵满足
\[
 \lim s n^4\,\operatorname{skew}
          \sum_p\rho_0(p)(d A_1)_p
   =-\frac{8hh'(h+h')}{\pi^2}
      \left(\sum_{k=1}^\infty k^{-4}\right)[a]_\times .            \tag{M1}
\]
取 \(xy\) 正面方向，\(\rho_0(j)=1\) 于 \(-h\le j<0\)，\(\rho_B(j)=-1\) 于 \(0\le j<h'\)，其余为零，\(\rho_1=\rho_B+(h'/h)\rho_0\)。若两带同时改号，M1 不变。E23 的叉积读数对 \([a]_\times\) 为 \(\sum_\gamma(a\times e_\gamma)\times e_\gamma=-2a\)，故 M1 的项存活。

## 2　证明

定义正一维离散 Laplace 为 \(\Delta_i=2-S_i-S_i^{-1}\)，令
\[
 D(j)=((\Delta_x+\Delta_y)G_4)(j\hat y),\qquad
 K_R(j)=\sum_p\rho_0(p)(du_1)_{xy}(p+j\hat y).
\]
若 \(|j|\le R/2\)，由 \(u_1=\mathrm d^*(\chi(\cdot/R)(G_4*\rho_1))\) 及 \(xy\) 面上 \(\mathrm d\mathrm d^*=\Delta_x+\Delta_y\) 的该方向分量，
\[
 K_R(j)=\sum_{p,q}\rho_0(p)\rho_1(q)\,D(j+p-q).
\]
这里 \(p,q\) 在和内只写其 \(y\) 坐标。对 \(j\ne0\)，因 \(\Delta_4 G_4\) 在原点外为零，有 \(D(j)=-((\Delta_z+\Delta_t)G_4)(j\hat y)\)，\(z,t\) 为两旁观轴。在 \(x,z,t\) 上作 Fourier，置 \(\lambda_i=2-2\cos\xi_i\)，
\(\cosh\omega=1+(\lambda_x+\lambda_z+\lambda_t)/2\)。一维差分方程在剩余 \(y\) 方向的格林函数为 \(e^{-|j|\omega}/(2\sinh\omega)\)，由代入三项递推及零点跳跃直接得。故
\[
 D(j)=-\int_{[-\pi,\pi]^3}
     \frac{\lambda_z+\lambda_t}{2\sinh\omega}
           e^{-|j|\omega}\,\frac{d^3\xi}{(2\pi)^3}.
\]
按此式把 \(D\) 延到非零实数。正半轴上 \(D'(v)>0\)，\(D''(v)=O(v^{-6})\) 于 \(v\ge1\)。令 \(\eta=v\xi\)，用 \(\omega\asymp|\xi|\) 和支配收敛，
\[
 \lim_{v\to\infty}v^5D'(v)
 =\int_{\mathbb R^3}\tfrac12(\eta_z^2+\eta_t^2)e^{-|\eta|}
                            \,\frac{d^3\eta}{(2\pi)^3}
 =\frac{4}{\pi^2}.
\]
最后用球平均和 \(\int_0^\infty r^4 e^{-r}dr=24\)。因 \(\sum_q\rho_1(q)=0\)、\(\sum_q q\rho_1(q)=-h'(h+h')/2\)，Taylor 给
\[
 K_R(j)=\tfrac12 hh'(h+h') D'(j)+O(|j|^{-6})
                              \qquad (1\ll |j|\le R/2).
\]
因此每个固定非零 \(k\) 上有
\(n^5 K_R(kn)\to 2hh'(h+h')\,\operatorname{sgn}(k)/(\pi^2|k|^5)\)。
E6 还给全支撑上的 \(|K_R(kn)|\le C|kn|^{-5}\)。M1 左侧是
\[
 -s n^4\sum_{k\ne0} K_R(kn)\sin(2kn/s)[a]_\times .
\]
乘开后各项由 \(C|k|^{-4}\) 支配。逐项取限得到 M1。特别地，主项中的奇旋度和反向伴随旋转的奇部相乘为偶，正、负绕数同号。


## 3　借道轴绕数为零的镜像确可配掉

取 #305 的截断 \(\chi\) 关于两个旁观坐标同时反向时为偶。固定 \(\rho_0\) 支撑内的 \(xy\) 面 \(p\)，其旁观坐标都是零。写 \(M_y\) 为借道轴周期，\(n\) 为三横周共同下界，\(u=(0,kM_y,lM_z,mM_t)\)。若 \(k=0\)，则
\((du_1)_{xy}(p+u)=(du_1)_{xy}(p-u)\)，由 \(\mathrm d\mathrm d^*\) 该分量的差分方向和标量格林函数对称性精确成立，含截断环带。两条旁观轴的后缀是两段完整绕圈，其乘积记为 \(A B\)。在原格上有共同前缀 \(T_p\)，故
\[
 P_{p,u}^{-1}=\operatorname{Ad}(T_p A B T_p^{-1}),\qquad
 P_{p,-u}=\operatorname{Ad}(T_p B A T_p^{-1}).
\]
切勿直接把两项当逆矩阵。以 \(|lM_z|\,|mM_t|\) 张基本面交换两段，单面矩和三角给
\(\|P_{p,-u}-P_{p,u}^{-1}\|_{L^q}\le C_q\varepsilon |u|^2\)。
正交矩阵与其逆之和为对称阵。因而所有 \(k=0\) 非零镜像反对称部分的总费用至多
\[
 C_q\varepsilon\sum_{\substack{u\ne0\\ k=0}}|u|^{-3}
          \le C_q'\varepsilon n^{-3}.                        \tag{M2}
\]
此处只在二维移格求和。E16 的固定面换框误差另计，仍为 \(O_q(\varepsilon n^{-3}\log(2R))\)，只对 \(k=0\) 的项求和时可去对数。M2 不需要绕圈集中。

对 \(k\ne0\) 的项若有 E12，可保留实际轴长，
\[
 \frac{C_q}{s}\sum_{u:\,k\ne0}|u|^{-4}
             \le \frac{C_q'}{s\,M_y^2 n^2}.                 \tag{M3}
\]
固定 \(k\ne0\)，令 \(t=|k|M_y\ge n\)，旁观轴在距离 \(t\) 内的标签至多 \(C(t/n)^2\)，其余二幂环同理，故该层和至多 \(C/(n^2t^2)\)，再对 \(k\) 求和。若 \(M_y>5R+10\)，M3 项根本不出现。这两式只针对 E23 所需的反对称部分；不能据此忽略单独一个镜像的对称部分。M1 说明在借道轴为唯一短轴时，单凭相反绕数配对与逐列伴随上端不能统一改进 M3 的阶。


**复算。** 执行 `python3 -IB mirror.py`。以有理数复算面带一阶矩、叉积读数和单 Fourier 模两侧的符号。M1 的极限用上述积分证明，脚本只作有限代数对照。
