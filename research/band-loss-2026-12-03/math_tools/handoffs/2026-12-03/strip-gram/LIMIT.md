# 固定宽度带的锐常数与无界阶的等价检验

沿用[有限位置 Gram](PACKING.md)和[有限旋转构造](../corner-team/seed10-explore.md)。后者从固定物理小球中的稠密局域词、微小公共位移、垂直空间差和 q 个等权旋转得到一组源。先对相同 q、同一原格族上的每个有限布局细化，再按原提取扩盒，最后才令 q 增大。下文假定此前 OS 重建、正能锥、欧氏标签协变、相连续性和满支撑条件。非真空谱非空，\(\Delta\) 是所有支撑相的共同正能谱底的下确界，允许零和无原子谱边。

取物理间距 \(R>0\)，令
\[
 \theta=2\pi/q,\quad T=R\cot\theta,\quad
 \epsilon=R/\sqrt T,\qquad K=\lfloor b/\epsilon\rfloor,\quad b>0.
\]
忽略最初 \(K<2\) 的有限项。源在直和空间归一，\(G_{ij}=C_q(T,(j-i)R)/D_q(T)\)。有限格上 R 用同一整数平移取整，以下 G 指固定 q 的原极限。写 \(\mathcal G_b\) 为 \(L^2[0,b]\) 上核 \(e^{-\Delta(s-t)^2/2}\) 的积分算子。结论是
\[
 \boxed{\displaystyle
  \lim_q\frac1\epsilon\left(\frac{\operatorname{tr}\sqrt G}{K}\right)^2
       =\left(\frac{\operatorname{tr}\sqrt{\mathcal G_b}}{b}\right)^2
       \le\left[(2\Delta/\pi)^{1/4}+\frac{6}{\sqrt b}\right]^2 .}    \tag{6}
\]
\(C_*=(2/\pi)^{1/4}\pi^{3/2}/4\)。这里给出方便使用的统一余项。见 (9) 的另一条对正隙更精确的上端。

## 1　为什么可以同时读越来越多的位置

取第十轮的归一热倾斜能量律，记随机能量为 E。对任意固定有界正能窗，有限旋转的离散平均在 OS 范数趋于角平均。零角重构保证每个 \(\Delta+\delta\) 以下总有固定词及非消失质量。因此 E 在 q 增长时趋于 \(\Delta\)，一阶矩也收敛，见上轮式 (1)–(3)。正能锥给
\[
 |C_q(T,x)-C_q(T,y)|/D_q(T)\le E_{\rm tilt}[E]\,|x-y|.
\]
对 \(0\le j<K\)，恰好可用 \(j\theta\) 转回时间轴，
\[
 C_q(T,T\tan(j\theta))/D_q(T)
     = E_{\rm tilt}\exp[-E T(\sec(j\theta)-1)] .
\]
固定 b 时，\(j\theta=O_b(T^{-1/2})\)。统一地，
\(T\tan(j\theta)-jR=O_{b,R}(T^{-1/2})\)，
\(T(\sec(j\theta)-1)=(j\epsilon)^2/2+O_{b,R}(T^{-1})\)。
所以
\[
 \max_{i,j<K}|G_{ij}-e^{-\Delta\epsilon^2(i-j)^2/2}|\longrightarrow0,
 \qquad
 (1-\operatorname{Re}G_{01})/\epsilon^2\longrightarrow\Delta/2 .        \tag{7}
\]
第二式须直接用 \(R=T\tan\theta\) 的精确恒等式。仅由第一式的逐项精度无法推出第二式。

## 2　平方根迹的高频尾

把 \(\epsilon G\) 看成步长为 \(b/K\) 的分片常数空间上的算子，其他方向补零。其积分核为 \((K\epsilon/b)G_{ij}\)，由 (7) 在平方可积范数下趋于 \(\mathcal G_b\)。固定个数的最大本征值收敛。为交换平方根迹，需要额外尾界。

令 \(W=\sqrt\epsilon\, V\)，令 \(P_n\) 为 K 点路径的前 n 个余弦方向。路径本征值 \(\lambda_j\ge 4j^2/K^2\)。由 (7) 与[有限位置式 (4)](PACKING.md)，对 \(n\ge2\)
\[
 \begin{split}
 \sum_{j>n}s_j(W)&\le \|W(I-P_n)\|_1\\
 &\le\sqrt{2\epsilon(K-1)(1-\operatorname{Re}G_{01})\,
                          K^2/(4(n-1))}=O_b((n-1)^{-1/2}).
 \end{split}                                                        \tag{8}
\]
奇异值从 1 编号，余弦方向从 0 编号。第一步可从奇异值极小极大原理对秩 n 扰动导出。故 \(\operatorname{tr}\sqrt{\epsilon G}\to\operatorname{tr}\sqrt{\mathcal G_b}\)。式 (6) 第一处等号成立。若 \(\Delta=0\)，算子核为常数一，右侧精确为 \(1/b\)。

缺少 (8) 时有具体反例。取 \(G=(1-\delta)\mathbf1\mathbf1^*+\delta I\)，\(\delta=c\epsilon\)。逐项一致趋于 1，但 \(\operatorname{tr}\sqrt{\epsilon G}\to\sqrt b+b\sqrt c\)。这是正定的平移 Gram。只知有限布局的极限而放任高频，会把零隙误判为正隙。

## 3　长区间的边界代价

对 \(\Delta>0\)，令 \(g(t)=(2\Delta/\pi)^{1/4}e^{-\Delta t^2}\)，\(g_s(x)=g(x-s)\)。将 \(L^2[0,b]\) 卷积送入 \(L^2(\mathbb R)\) 的算子记为 B，则 \(B^*B=\mathcal G_b\)。输出限制在区间内部是正核，迹范数为 \(b g(0)\)。这是高斯卷积的 Fourier 正性及其连续对角积分，也可分解为半时高斯卷积的平方。左右外部各自至多是半轴上核 \(g(x+y)\) 的迹范数。

有两个上界。积分表示 \(g(x+y)=\int_x^\infty\int_y^\infty g''(s+t)\,dt\,ds\) 给
\[
 \|g(x+y)\|_1\le\int_0^\infty\int_0^\infty\sqrt{st}|g''(s+t)|\,ds\,dt
    =\frac{\pi}{8}\int_0^\infty u^2|g''(u)|du\le C_*\Delta^{-1/4}.
\]
还可在输入区间使用 \(\sqrt{\min(t,b)}\) 代替 \(\sqrt t\)。取上端 \(\sqrt b\) 并积分，得
\[
 \|B_{\rm left}\|_1\le\tfrac23\sqrt b\int_0^\infty u^{3/2}|g''(u)|du
 \le C_0\sqrt b .
\]
例如 \(C_0=3\) 足够，因为缩放到 \(\Delta=1\) 后，\(u^{3/2}\le(u+u^2)/2\) 且
\(\int_0^\infty (u+u^2)(2+4u^2)e^{-u^2}du=3+2\sqrt\pi\)。
因此对所有 \(\Delta\ge0\) 都可取
\[
 g(0)\le\operatorname{tr}\sqrt{\mathcal G_b}/b
       \le g(0)+\min\{2C_*\Delta^{-1/4}/b,\ 6/\sqrt b\}.              \tag{9}
\]
零隙按前一节直接代入。这里用三角不等式，边界余项不声称最优。
