# 一格时间损失与同一对时间端点

在周期空间四格立方盒上先取时间真空，$P$ 为真空变换后的正自伴单格转移，$\pi$ 是中央片的平稳律。沿半步 $Q=P$ 取 $X,Y,Z$ 三片。令 $f=\sum_{j=1}^3c_jP^jM$，$c=(1/256,-11/64,1)$，$A=\|f\|^2$，$B=\|Pf\|^2$。对一个中央片读者 $g$ 定义

\[
 J_g=\langle g,(1-P^2)g\rangle,\qquad
 L_g=\langle g,(1-P^2)f\rangle=\sum_{j=1}^3c_j(W^{gM}_j-W^{gM}_{j+2}).
\]

这里 $j=1,2,3$ 均有一格或以上的正缓冲。写 $h_g=g(Y)-Pg(X)$，就有 $E[h_gf(Y)]=L_g$ 和 $E|h_g|^2=J_g$。于是 $A-B=E\operatorname{Var}(f(Y)\mid X)\ge |L_g|^2/J_g$。这直接给每个预定读者在原时间损失中可以支付的平方。令 $\Pi_D$ 表示相应读者在半内积 $\langle u,(I-P^2)v\rangle$ 中生成的正交投影，在平方为零的方向取商。因 $\operatorname{span}(g,k)$ 包含 $g$，

\[
 \|\Pi_{D,\{g,k\}}f\|_D^2-\|\Pi_{D,\{k\}}f\|_D^2
 \ge |L_g|^2/J_g-|L_k|^2/J_k .
\]

右侧用受保护的 $|L_g|$ 下端、$J_g$ 上端、$|L_k|$ 上端和 $J_k$ 下端计算。验收所需的是每个真实带符号二点行、相同源的分母及两个读者各自的时间成本。左式覆盖在这两把指定读者中先拟合立方体，再加入绕圈后的增量。

## 借原一步核在两个相同端点上中心化

固定空间片 $y,z$，设 $\mathcal K(y,z)$ 是将所有时间链接作 Gauss 积分的纯电 Wilson 核。磁半权为 $m$，真空波函数为 $\Omega>0$，令 $\nu(dz)=m(z)\Omega(z)dz/\int m\Omega$。真空转移为

\[
 P_y(dz)=\frac{\mathcal K(y,z)\nu(dz)}{\int\mathcal K(y,u)\nu(du)}.
\]

在这一盒和耦合上，原 Gauss 积分的逐点上下端满足 $U/L_0<C=4942143838170504840726240111553979019236822602469005564$。此数来自白点两两共邻的有理矩及逐点下多项式。原证书随压缩包保存，复算会重做相关有理不等式。取 $\epsilon=1/C$，则每个 $P_y\ge\epsilon\nu$。[原核证明及源码](gauss-kernel.zip)

在真实三片路径上取权 $w(Y,Z)=\epsilon(d\nu/dP_Y)(Z)\in[0,1]$，取试词 $s=w(Y,Z)h_g(X,Y)$。乘权后联合测度中最后一段成为 $\epsilon\nu(dz)$，依次积分即得

\[
 E[s\mid X,Z]=0,\qquad E[sf(Y)]=\epsilon L_g,\qquad
 E|s|^2\le E[w |h_g|^2]=\epsilon J_g .
\]

因此在与单端实验同一半步的一对真实时间端点上，

\[
 E\operatorname{Var}(f(Y)\mid X,Z)
 \ \ge\ \epsilon |L_g|^2/J_g.
\]

也可以直接用 $P_Y\ge\epsilon\nu$ 对任意 $|f(Y)-H(X,Z)|^2$ 积分，再对 $H$ 取下确界，得到 $E\operatorname{Var}(f\mid X,Z)\ge\epsilon(A-B)$。上面的有符号试词辨认了这个界中由本轮哪条实测行支付的部分。对非均匀二态转移，离线检查以有理数逐端点验零，并验证真实负交叉及成本上端。[精确反查](upstream.py)

权 $w$ 可依赖整张中央片，$Pg(X)$ 也是整端片函数。若要求同时给定旧空间前缀 $\mathcal A$，并且试词只读端点与新增空间带 $\mathcal J$，则需要其在这两个条件域之间的投影和相应真实交叉。本实验给完整双端桥方差，空间带的 Schur 增量仍留作独立问题。原 Gauss 常数属于固定四格空间，与体积一致的物理短桥亦另需估计。

## 从 288 层热圆回同一空间盒时间真空

写 $S_n=\operatorname{Tr}P^n-1$。$L=4$ 八层原梯给热纯度 $(1+S_{16})/(1+S_8)^2\ge.583473007$。由最大热概率至少为纯度，有 $S_8<1$。再用 $S_{16}\le S_8^2$ 得 $S_8<.420$，各非真空谱值 $\lambda<.898$。故 $S_n\le s_n=.420^{\lfloor n/8\rfloor}.898^{n\bmod8}$，$n\ge8$。

热圆两个有界乘子 $a,b$ 相距 $j$ 的二点是 $\operatorname{Tr}(P^{N-j}aP^jb)/(1+S_N)$。把长弧上的真空投影展开，余项的迹算子范数估计给绝对误差 $\|a\|_\infty\|b\|_\infty(s_{N-j}+s_N)$。对原体积磁差用 $\|M\|_\infty\le2\sqrt{L^3}=16$。零模绕圈差 $\|g\|_\infty\le3L=12$。两面亏量分别落在 $[0,2]$，两乘积的差落在 $[-4,4]$，故 $\|k\|_\infty\le4L=16$。先按各时距逐坐标付热误差，再带绝对系数组合。数值工作垫另按原 $Q,h,P,M_{\rm plane}$ 坐标各付 $10^{-9}$。

令 $D_N=\sum\bar c_i c_j W_{i+j,N}^{MM}$。从热圆转移本征基选出真空始态，可见

\[
(1+S_N)D_N=\sum_{a,b}|M_{ab}|^2\lambda_a^{N-6}
  \left|\sum_jc_j\lambda_a^{3-j}\lambda_b^j\right|^2\ \ge\ A .
\]

所以在直接同壁双臂平方 $D_N$ 的工作上端乘 $1+s_N$，就能给原真空分母上端。式中所有求和都保留晚时和逆向热跃迁。既有短梯的整个统计事件只计一次。[原 16 条短梯](purity-ladders.zip) · [独立读回](upstream.py)
