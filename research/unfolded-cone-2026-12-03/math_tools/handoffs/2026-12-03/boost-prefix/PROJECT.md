# 旧半侧的正交投影上界

## 原格先做时间对称

使用[上一轮的原格约定](../quarter-plane/PROJECTION.md)。同一普通各向同性 Wilson 偶周期原圆，Y 为两张对跖时间墙上的全部空间链接，A 为两墙上闭负 x 半盒内的链接或其子信息。源表 O 在开正时间半盒，F 是它给定 Y 的条件均值，\(D=F^*F=K_t(O)\)，\(P_A\) 为旧信息条件期望。V 是补齐另一半所加的平方。几何反射 \(\theta_t,\theta_x\) 线性作用在支架、取向和标签上，复共轭写在内积第一项。两轴切面均含各自的全部切向链接。

证明组提出的关键一步是，\(\theta_t\) 逐点固定 A，故 \(P_A G=P_A G_e,\ G_e=(G+\theta_tG)/2\)。取任意在两个开正半盒交集中的辅助表 G，\(G_e\) 仍在 x 正侧。于是逐方向
\[
 \boxed{\ \|P_A F\|\le \sqrt{K_t(O-G)}+\sqrt{K_x(G_e)}\ }.       \tag{1}
\]
第一项先向 Y 投影。第二项给定 x 两墙，利用两侧独立和反射同律。有限格上只需普通分离矩。取 \(b>0\) 可将右平方上控成 \((1+b)K_t(O-G)+(1+1/b)K_x(G_e)\)，逐项保留表的交叉。上轮用的 \(K_x(G)\) 多付了时间奇部的整个范数。这里的 G 只是计算旧预测上端的校正器。

另有不依赖连续极限的简式。若 \(\theta_x O=-O\)，则 \(\theta_x F=-F\)。对每个 A 读数 g，空间反射正性给 \(\langle g,\theta_xg\rangle\ge0\)，故
\[
 2|\langle g,F\rangle|=|\langle g-\theta_xg,F\rangle|
 \le\sqrt2\,\|g\|\|F\|,\qquad V\succeq D/2 .                         \tag{2}
\]
这对任意个时间方向同时成立。应用于闭半盒的读数时，反射面上共享的切向链接固定后再分侧。

## 两轴共同的物理表示

使用[原场匹配条件](../quarter-plane/SHELL.md)或[平面零角词](../quarter-plane/DENSE.md)。先对每一张有限物理布局完成原格细化、扩盒，再取内部角平均、点涂抹或差商极限。除去零能。在 t,x 平面转动不变的同一词，取定反射号 \(\epsilon=\pm1\)。两个反射在词中心的作用相差平面半周，故号相同。可先按 x 反射的正负分量拆开，分别使用，勿混用两号的标量式。应力 33 分量及其 z 导数为正号。词支撑半径为 a，点源取 a=0。

合并重数后，只用本词 t,x 平移张成的循环空间
\[
 {\cal H}=L^2(d\nu(M)\,du),\quad M>0,\quad
 E=M\cosh u,\quad p=M\sinh u,\quad
 \psi_{t,x}=e^{-tE+ixp},\qquad t>a .
\]
谱锥、径向两点矩给这一表示，证明见上引 DENSE。对 \(t=r\cos\theta>a,\ x=r\sin\theta>a\)，作 u 的 Fourier 变换，核为 \(e^{-i\omega u}/\sqrt{2\pi}\)。以 \(\phi_r=\widehat{\psi_{r,0}}\) 记原径向波。两个反射范数分别由 \(e^{\theta\omega}\phi_r\) 和 \(e^{(\theta-\pi/2)\omega}\phi_r\) 实现。第二个用切向动量负号。在 x 表示，\(\theta_t\) 把切向位置 t 换成 −t，故为 \(\epsilon J,\ (Jh)(\omega)=h(-\omega)\)。记
\[
 Lh=e^{-\pi\omega/2}h,\qquad C_\epsilon=(I+\epsilon J)/2.
\]
于是 (1) 右端为 \(\|f-g\|+\|C_\epsilon Lg\|\)，f 为目标时间向量的傅里叶像。g 在下述实布局线性包中取。

## 为什么可以用完整的联合范数

开区域 \(t>a,x>a\) 的这些实布局在 \(L^2((1+e^{-\pi\omega})d\nu d\omega)\) 中稠密。证明分两步。

1. 若 h 在此带权空间正交于所有实布局，固定任意有理 \(r>\sqrt2 a\)。设 \(W=1+e^{-\pi\omega}\)。积分 \(\int W\bar h e^{z\omega}\phi_r\,d\nu d\omega\) 在实部落入允许角度的开条带内解析，由留有余量的两端角与 Cauchy 支配。实区间为零，竖线 Fourier 唯一性给 \(\int\bar h\phi_r d\nu=0\) 几乎处处。可数 r 取交。因此 \(1_{|\omega|\le N}Wh\) 在普通空间正交于这些表，连续性补足所有 r。
2. 在普通空间，反变换后的正交向量 k 满足 \(\int\bar k e^{-tE+ixp}d\mu=0\) 于上述开区域。固定 t 时按 x 解析延拓，利用 \(|p|\le E\) 和稍小正缓冲，故对一切实 x 成立。再按 t 延拓，取 \(t=t_0+i\tau\)，得到有限复测度 \(\bar k e^{-t_0E}d\mu\) 的两变量 Fourier 变换全零。坐标 \((M,u)\mapsto(E,p)\) 单射，故 k 为零。去掉频率截断即得 h 为零。

这里合并重数很重要。仅凭一个词不能在整个多粒 Hilbert 空间作此稠密性断言。

## 每对频率上只剩一个方向

在 \(\omega>0\) 的 \((\omega,-\omega)\) 顺序中，令 \(r=e^{-\pi\omega}\)，定义正交投影
\[
 \Pi_\epsilon=\frac1{1+r^2}
 \begin{pmatrix}r^2&\epsilon r\\ \epsilon r&1\end{pmatrix}.
\]
取 \(g=(I-\Pi_\epsilon)f\)，它逐对落在 \((1,-\epsilon r)\) 上。于是 \(C_\epsilon Lg=0\)，且 \(\|Lg\|^2\le\|g\|^2\)，因为每对的平方比为 \(2r/(1+r^2)\)。按上节用有限实布局联合逼近 g。在 (1) 取极限，得到
\[
 \boxed{\ \limsup\|P_AF\|^2\le\|\Pi_\epsilon f\|^2,\qquad
         \liminf V\ge\|(I-\Pi_\epsilon)f\|^2\ }.                    \tag{3}
\]
此处 f 也可为实布局的时间范数极限，先对每张表作估计，再按收缩性取极限。各方向的上极限无须来自唯一的非线性后验，有限表可同时逼近每列。这里是复线性的比较投影，不将它与一般复向量上的实楔正交投影等同。也没有认定原墙空间等于抽象楔区。与 [Brunetti–Guido–Longo](https://arxiv.org/abs/math-ph/0203021) 的联系限于比较几何和 boost 的作用，(1)–(3) 直接由条件期望和二点配对证明。

## 不改上一轮源所得到的数字

对固定一种正号应力分量的居中时间差表，f 为偶，故单个方向旧份额至多
\[
 \frac12+\frac12\,\mathbb E_f\operatorname{sech}(\pi\omega).
\]
按[径向卷积](../quarter-plane/RADIAL.md)，最坏的集中由 \((\pi/4)\operatorname{sech}^2(\pi\omega/2)\) 控制。令 \(z=\tanh(\pi|\omega|/2)\)，期望至多 \(\int_0^1(1-z^2)/(1+z^2)dz=\pi/2-1\)。所以补齐另一半后 \(V\succeq(1-\pi/4)D\)，超过 **21.46%**。固定 k 次横向 z 导数的概率密度至多 \(1/\sqrt{2k}\)，见[原估计](../quarter-plane/TRANSVERSE.md)，而 sech 的全实线积分为一，故 \(k=8\) 给 \(V\succeq3D/8\)。[旧位移检验](../quarter-plane/GAP.md)可原样使用 q=5/8。该改善保持八阶源不变。对一般零角词，正反射号用 x 导数，负号直接用词本身，均得到 (2) 的一半。正能上 p=0 为零测集，选上述奇态不牺牲正窗覆盖。

空间上补齐半墙，和沿时间推进一个物理步的损失，是两个不同的量。即便 (2) 对所有表成立，也不把它代入时间链的桥方差。
