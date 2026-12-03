# 保留带符号时间差的旋转源镜像检验

本节用于指定的原物理提取，与[固定格距小耦合带宽](WIDTH.md)分开。沿用 [seed10 (1)–(3)](../corner-team/seed10-explore.md) 与 [strip-gram LIMIT](../strip-gram/LIMIT.md) 的局域稠密性、混合相支撑、谱锥、逐相 Euclidean 协变及能量倾斜结论。若 \(T/q\) 有界而不趋零，使用各相联合能动量谱的 Lorentz 协变。结论均为充分判据，当前没有原运行在晚时的镜像正下端。

## 1　用一张总表付款

各标签内先作 q 角位移和相应商标签的**相干平均**，带垂差。再用原正权 \(w_{l,q}\) 在标签 l 间求和。令 \(T\to\infty,\ T/q=O(1)\)，允许原 \(T=R\cot(2\pi/q)\)。每个 q 取有限个中心时刻 \(r_i\) 共用两张切片，满足 \(T\le u_{ij}=r_i+r_j\le BT\)，B 固定。用同一个实对称半正定时间矩阵 W 作用于每个标签，允许维数、秩和符号随 q 变化。写 \(W=XX^t\)，对每个 l 的正臂源列右乘 X，吸收 \(\sqrt{w_{l,q}}\)，拆成实列 F。角度间、同一时间组合内的交叉都要保留。记
\[
 D_q(u)=\int e^{-(u-2b)E}\,d\mu_q,\quad
 D=\sum_{ij}W_{ij}D_q(u_{ij})>0,\quad
 \Gamma=\frac{\sum_{ij}|W_{ij}|D_q(u_{ij})}{D},\quad
 I=\frac{\sum_{ij}W_{ij}(T/u_{ij})D_q(u_{ij})}{D}.                  \tag{7}
\]
这里 b 是原中心高度，\(\mu_q\) 总重至多一。固定 q 的极限 D 来自原两臂交乘。I 非负，因 \(1/u=\int_0^\infty e^{-a u}da\)，分子是非负平方的积分。**新条件**为
\[
                    \log\Gamma=o(T),\qquad \limsup I\le I_*<\infty .
\]
对逐元非负的 W 自动有 \(\Gamma=1,\ 1/B\le I\le1\)。带符号时允许极大的代数相消。可用一个预定正数 \(I_*>0\) 及线性行 \(\sum W_{ij}(I_*-T/u_{ij})D_q(u_{ij})\ge0\) 验收。必须在不带格点舍入的固定布局极限判断，或对原格误差另留余量。

取任意合法新带试词列 g，与 F 同样分标签，系数已吸收。原圆上读
\(L=\operatorname{Re}\sum_i E[\overline{g_i}F_i]\)，
\(G=\sum_i E|g_i|^2\)，\(H=\sum_i E[(\Theta_xg_i)g_i]\)。
旧信息、两道空间墙及两张时间片均按 [MIRROR](../mirror-prefix/MIRROR.md)。空间墙包含真实时间链接。令 V 为所有变换列的新增预测平方和。对固定 \(\tau\in(0,1)\)，原场只需一行
\[
 2L-G-(1/\tau-1)H-[\tau+(1-\tau)\eta]D\ge0
                \quad\Longrightarrow\quad V\ge\eta D .             \tag{8}
\]
左端在有限格以真实原圆 D 计算。各标签可用不同试词，未付响应的列仍付 D。确定缩放可编入 g。标量最优值有一个诊断式。令 \(a=|L|/\sqrt{GD}\)，\(h=\sqrt{H/G}\)，\(G>0\)，则最优保证份额为
\((a\sqrt{1-h^2}-h\sqrt{1-a^2})_+^2\)。
确实对 \(v=V/D,p=\|Pg\|^2/G\le h^2\)，有
\(a\le\sqrt{p(1-v)}+\sqrt{(1-p)v}\)，实部取预定符号。若 \(a>h\)，在最小 v 处取 \(p=h^2\)；在 (8) 先优化共同缩放再优化 \(\tau\) 得同一值，端点取极限。若 \(a\le h\)，此行不给正保证，负数裁为零。由噪声数据选尺度应付联合风险。

## 2　离散角度给指数小的轴向二阶差误差

写 \(C_q(u,x)\) 为同一未改时间组合前的带标签总空间交叉，取实偶部。连续原极限上有正联合谱
\[
 C_q(u,x)=\int e^{-(u-2b)E}\cos(px)\,d\mu_q(E,p),\qquad |p|\le E .
\]
在正能谱上还可用 \(E^2-p^2\ge\Delta^2\)，由每相的时样点移到静止系，光样点则可 boost 到任意小正能。原垂差已去真空。若只用谱锥，下面另列 \(T=o(q)\) 的版本。

固定 \(u\in[T,BT]\)，在小复圆盘 \(|z|\le r<1/4\) 考虑
\[
       f(z)=C_q(u,uz)-D_q(u\sqrt{1+z^2}).
\]
实轴上 \(z=0\) 是至少二重零点。由 q 角平均精确重排，\(\pm\tan(2\pi j/q)\)，\(1\le j\le m=\lfloor q\arctan(r/2)/(2\pi)\rfloor\) 都是零点。所有这些等式仅在固定 q 的原极限使用。复盘上第一项由
\((u-2b)E-ur|p|\ge\Delta\sqrt{(u-2b)^2-u^2r^2}\)
控制。第二项用
\(\operatorname{Re}\sqrt{1+z^2}\ge\sqrt{1-r^2}\) 和
\(u\sqrt{1-r^2}-2b\ge\sqrt{(u-2b)^2-u^2r^2}\)。
故全盘上界为 \(M=2\exp[-\Delta\sqrt{(u-2b)^2-u^2r^2}]\)。当 \(T=o(q)\) 时可只用 \(M=2\)。

除以 \((z/r)^2\) 及每个其余零点对应的圆盘因子 \(r(z-z_j)/(r^2-\bar z_j z)\)。边界模不变，在零点用可去延拓，最大模原理给
\[
 |f''(0)|\le 2M r^{-2}\,4^{-m}.
\]
由低窗正权，对每个固定 \(\epsilon>0\)，充分大 q 有
\(D_q(u)\ge c_\epsilon e^{-(u-2b)(\Delta+\epsilon)}\)。
对 \(u\ge4b\)，\(M/D_q(u)\le (2/c_\epsilon)e^{u(2\Delta r^2+\epsilon)}\)。
又 \(4^{-m}\le4e^{-rq/16}\)。先取固定 r 使 \(2B\Delta r^2T<rq/64\)，再取固定 \(\epsilon\) 使 \(B\epsilon T<rq/64\)。当 \(T=o(q)\) 用粗界也足够。存在与 u 无关的 \(c>0\)，使
\[
 \left|\int p^2e^{-(u-2b)E}d\mu_q+\frac{D_q'(u)}u\right|
                  \le C u^{-2} e^{-cq}D_q(u).                      \tag{9}
\]
符号来自 \(f''(0)=-u^2\int p^2e^{-(u-2b)E}d\mu_q-u D'_q(u)\)。这个估计保留所有离散角度的精确零点。仅找最近一次旋转通常没有足够精度承受相消。

## 3　时间和空间分开读

把 \(W_{ij}e^{-(u_{ij}-2b)E}\) 的总和乘联合测度，再除 D，得到正概率 \(\mathbb P_W\)。其正性来自 W 的二次型。对 \(T/u_{ij}\) 加权后同样是正测度，总质量为 I。对任意固定 \(\delta>0\)，这两份测度在 \(E>\Delta+\delta\) 的一阶矩均至多
\(C_\delta\Gamma e^{-\delta T/3}\)，由未合成各项在 \(\Delta+\delta/2\) 以下的质量与半线上 \(E e^{-(u-2b)E}\) 的最大值直接比较。故前一份测度在 \(\Delta\) 集中，后一份的能量积分为 \(\Delta I+o(1)\)，这里使用 I 有界。由 (9) 乘 T 并求和得
\[
       T\,E_W p^2=\Delta I+o(1),\qquad
       \frac{\sum W_{ij}D_q(u_{ij}+h)}D\to e^{-h\Delta}
                          \quad(h>0\text{ 固定}).                    \tag{10}
\]
第二式仅用 \(\log\Gamma=o(T)\)，无需 I 有界。它是同一 W 的**标量**延时读数。它没有给时间矩阵的全方向压缩，也不能替代有限热圆的回绕修正。

令 \(c_x=E_W\cos(px)\)。对 \(x=s\sqrt T+o(\sqrt T)\)，在原极限中
\(1-c_x\le s^2\Delta I/2+o(1)\)。在共同 D 上将镜像上端用于所有列的直和，扩盒后 \(\overline V/D\le\sqrt{1-c_x^2}\)。若 (8) 沿无界子列给 \(\eta>0\)，便有
\[
 \boxed{\ \Delta\ge\frac{2(1-\sqrt{1-\eta^2})}{s^2 I_*}\ }.          \tag{11}
\]
固定物理宽 R 时，若份额至少 \((\gamma+o(1))R/\sqrt T\)，则 \(\Delta\ge\gamma^2/I_*\)。对非负权还可保留原高斯位移界。所有结论的次序为逐 q 先细化、再沿原提取扩盒、最后取 q 子列。带内预定试词可以改变，不能用选择重标签跳过最慢的相。未证明 (8) 在这些 Wilson 原运行上有共同正号。

## 4　一个会让绝对值计费发散的对照

径向正核 \(D(u)=u^{-\alpha}\)，\(\alpha>0\)，用 \(r=(T/2,T/2+h)\) 和 \(W=(1,-1)^t(1,-1)\)。设 \(d_a=1-2(1+h/T)^{-a}+(1+2h/T)^{-a}\)。则
\[
 I=d_{\alpha+1}/d_\alpha\to(\alpha+2)/\alpha,\qquad
 \Gamma\sim4T^2/(\alpha(\alpha+1)h^2).
\]
例如 \(\alpha=2\) 时取四维无质量自由标量两点核 \((u^2+x^2)^{-1}\)，可整体平移两源放入正半空间。其谱底为零，(9) 精确取等，(10) 第一式左侧趋零。时间差没有伪造正隙。[复算](rows.py)同时给更高阶固定差分和带负方向的例子。若只选第二个有隙标签并重算分母，两个不同谱底的直和可给假阳性。原表所有标签必须继续共用同一 W。
