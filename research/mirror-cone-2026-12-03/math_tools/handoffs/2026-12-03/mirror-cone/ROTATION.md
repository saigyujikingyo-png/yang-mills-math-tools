# 同一角平均的正权镜像行与时间压缩

## 1　原圆上可计算的行

完整采用 [seed10 (1)–(3)](../corner-team/seed10-explore.md) 的局域词、微小平面位移、垂差、角标签及混合相。每个实标签 j **先**在正半臂内部完成
\[
 F_{j,q}=\frac1q\sum_{\ell=0}^{q-1}R_{2\pi\ell/q}Y_j,\qquad
 w_{j,q}=\frac{2^{-j}}{1+\|Y_{j,q}\|_b^2}.
\]
这里的范数按上游在高度 b 定义。同一原代表及相应标签要随角一起转，反射端按真实时间反射。不能将角度当成独立正标签而去掉 \(\ell\ne\ell'\) 的交叉。取正臂中心 \(T/2+r_i,\ r_i\ge0\)，每个 q 用有限时间表。D、V、\(L,G,H\) 对每个 j 按 [MIRROR](../mirror-prefix/MIRROR.md) 形成，记为 \(D_j,V_j,L_j,G_j,H_j\)。可把不同 j 的试词放在同一词库中，各列系数允许不同。x 两道反射墙保留全部四维切向链接，时间两片保留全部空间边。所有被比较的源共用新带和旧前缀。

对任一预定的实对称半正定矩阵 W，定义
\[
 D_W=\sum_j w_{j,q}\operatorname{tr}(W D_j),\quad
 V_W=\sum_j w_{j,q}\operatorname{tr}(W V_j).
\]
逐 j 用确定矩阵 \(X_j\)、\(0<\tau_j<1\)，只需检验一条原作用线性行
\[
 \begin{split}
 B_j={}&L_j^*X_j+X_j^*L_j-X_j^*[G_j+(\tau_j^{-1}-1)H_j]X_j,\\
 \mathcal R_\eta={}&\sum_j\frac{w_{j,q}}{1-\tau_j}
 \operatorname{tr}\{W[B_j-(\tau_j+(1-\tau_j)\eta)D_j]\}
 \ \le\ V_W-\eta D_W .                                               \tag{4}
 \end{split}
\]
各列角响应可先求和，D 必须用两臂各自相干求和后交乘。不同标签允许一部分牺牲，分母一项不能漏。若某列没有试词可直接保留该列零下端并仍扣其 \(\eta D\)。系数和权重需预置、另训或合并风险。单一时距的 \(W=(1)\) 就是完整旋转正权目标。

因 W 半正定，分解为若干列平方即可把改写的源作为直和向量。对同一组前缀平均，[MIRROR (3)](../mirror-prefix/MIRROR.md) 的上端原样成立，
\[
 \overline V_W/D_W\le k/(L+1)+(1-k/(L+1))\sqrt{1-|c_W|^2}.
\]
这里 \(c_W\) 是同一 W、同一归一的移位配对。实际 (4) 对所有允许前缀同时生效。没有要求 \(V_j-\eta D_j\) 在每个时间方向半正定。

## 2　可以允许多少个时间点

下文以原 OS 构造、逐相满支撑、正能锥和零角覆盖成立为前提。先固定 q、全部角、时间和位置，沿原族细化再扩盒，再放大 q。固定 \(B\ge1\)，\(u_{il}=T+r_i+r_l\in[T,BT]\)。记原极限的旋转正权二点量为 \(D_q(u),C_q(u,x)\)。因时间只整体平移，
\[
 D_W=\sum_{il}W_{il}D_q(u_{il}),\qquad
 c_W=\frac{\sum_{il} W_{il} C_q(u_{il},x)}{D_W}.
\]
W 对所有 j 相同。以下 W 可随 q 变，计算中的真实总量为正。定义
\[
 \mathcal C_W=\frac{\sum_{il}|W_{il}|D_q(u_{il})}{D_W},\qquad
 P_W=(1+\mathcal C_W)/2 .
\]
若 W 逐元非负，则 \(\mathcal C_W=1\)。这允许任意正时间加权、多个非负组合与任意非负对角表。没有对 j 内部的角度乘积假设非负。

**统一位置近似。** 先取 \(T\to\infty,\ T=o(q)\)，位移 \(x=s\sqrt T\)。对每个 \(u\in[T,BT]\)，取最接近 \(\arctan(x/u)\) 的整倍 \(\varphi=2\pi m/q\)。离散角平均在这一旋转下严格不变。于是
\[
 C_q(u,u\tan\varphi)=D_q(u\sec\varphi),\qquad
 \sup_{u\in[T,BT]}
 \left|\frac{C_q(u,s\sqrt T)}{D_q(u)}
       -e^{-\Delta s^2T/(2u)}\right|\longrightarrow0.                 \tag{5}
\]
证明如下。距离误差 \(O_B(T/q)=o(1)\)，由正能锥乘热倾斜能量均值即可支付。径向增距一致为 \(s^2T/(2u)+o(1)\)。上游正权热倾斜在 T 处向 \(\Delta\) 集中且一阶矩收敛，时间再增加只会压低平均能量，故对全区间一致。若坚持 [原固定 R 表](../strip-gram/LIMIT.md) 的 \(T=R\cot(2\pi/q)\)，距离误差只到 \(O_B(1)\)。在各相物理能动量谱有 Lorentz 协变的前提下仍得 (5)。非真空谱点满足 \(E^2-|\mathbf p|^2\ge\Delta^2\)，由时样点移到静止系，光样点沿同向 boost 降低能量即得。因而
\(E_{\rm tilt}|p_x|\le\sqrt{E_{\rm tilt}(E-\Delta)\,E_{\rm tilt}(E+\Delta)}=o(1)\)。
这一步无需二阶矩。若不使用谱协变就取前一个角分辨率。

若 \(\limsup\mathcal C_W\le C<\infty\)，将负项保留到组成 \(1-\operatorname{Re}c_W\) 再丢，损失只乘 \(P=(1+C)/2\)，因为每个真实 \(1-\operatorname{Re}C_q(u,x)/D_q(u)\ge0\)。因此若 (4) 沿无界子列给 \(\overline V_W/D_W\) 的正下端 \(\eta\)，则
\[
 \boxed{\quad
 \Delta\ge-\frac{2}{s^2}\log\left(1-\frac{1-\sqrt{1-\eta^2}}{P}\right).
 \quad}                                                             \tag{6}
\]
特别在**任意大小的逐元非负半正定时间表**上仍得 \(-\log(1-\eta^2)/s^2\)。不损失 K、矩阵条件数或最小方向。证明只用上极限相交的同一子列。若 P 随序列发散，不能由此推出固定正隙。若按 j 选择不同的 W，不再有一个共同的 \(D_q(u)\) 承受时间系数，需另证相应覆盖。

**固定物理带宽。** 若 \(x=R>0\) 固定，取 \(T^2=o(q)\) 以将取整位置误差降到 \(o(1/T)\)。同一证明给
\[
 1-\operatorname{Re}c_W=\frac{\Delta R^2}{2T}
       \frac{\sum_{il}W_{il}(T/u_{il})D_q(u_{il})}{D_W}+o(1/T)
\]
对有界 \(\mathcal C_W\) 一致。径向增距展开可用一阶矩一致可积性，来自各 u 的非负超额均值一致趋零。逐元非负时中间比值在 \([1/B,1]\)，带增量至少 \(\gamma R/\sqrt T\) 就足以给 \(\Delta\ge\gamma^2\)。

## 3　时间压缩独立计费

令两端时间总距一同增加固定 \(h>0\)。按相同表、相同权重和分母，
\[
 \frac{\sum_{il}W_{il}D_q(u_{il}+h)}{D_W}\to e^{-h\Delta}
      \quad(\sup\mathcal C_W<\infty).                                 \tag{7}
\]
因为每个比值与 \(e^{-h\Delta}\) 的偏差至多 \(h\,E_T(E-\Delta)\)。对逐元非负 W 甚至无需 \(u_{il}\le BT\)。这一极限的有限格输入是另一张时间反射表，不能从空间投影下端推断某个有限热圆的前向时间矩阵收缩。反向项尚在原有限圆中。对所有带符号方向的 Loewner 行也不能由 (7) 的标量逼近推出。

[窗口引理](WINDOW.md) 给另一条可选路线，用三个同源时距挑选一段渐宽区间，再把同一试词族的增量从一个代表方向传向正组合。[固定小耦合](FOUR.md) 给实际单片试词能付多少的例子，未证明上述原物理提取的 (4) 有共同正号。
