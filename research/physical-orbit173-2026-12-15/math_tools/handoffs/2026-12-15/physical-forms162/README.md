# 第 162 轮　原 Wilson 精确一形式的抵消与逐边有限检验

2026-12-17，式号 WF。这里的时间是原四维场的辅助扩散时间。主要结果是有限格不等式，物理应用以 [CF1–2](../physical-clock160/README.md) 为输入。

* 在整格平移及点规不变的**精确梯度**中，普通 S1 的无界分支要求前 \(X-O(1)\) 根之和为 \(O(L^{-2})\)。同一结论传给一个只把共面异边 Hessian 放在分子的相对谱，常数不含 \(\beta\)。对任意固定 \(0<\theta<1\)，前 \(\lfloor\theta X\rfloor\) 个方向的相对抵消误差同时至多 \(C_\theta/(XL^2)\)。
* 两条原格下界分别给出这个判据的几何和积分内容。把微分 Gauss 在顶点的八条边及其外邻点一起使用，得 \(\|\nabla^2 f\|^2\ge(9/8)|df|^2+(37/28)\sum_e\|\nabla_e^2 f\|^2\)，逐场成立。把 Witten 一形式的正性用于中心边及其十八条共面邻边，在**任意**冻结外场下，对角型每单位质量至少 \(2/3\)，当 \(\beta\ge200\) 时至少 \(4/3\)。这里对角型保留一形式分量沿各边的导数。
* 可以在原律中直接取有限多项式的精确梯度。每边次数 \(N=O(1+\beta+\log L+\log(1+X))\) 足以保留上述谱和。WF29–35 给出双向误差，适用于任意小的正根，无需事先为最小根定下界。有限矩阵只含原单面作用和 Haar 积分。WF35a–d 给固定相对精度的正求积。WF35e–i 还能逐边检验一形式方程的强残差，要求补偿后**残差的平方**相对量为 \(O(1/(X^2L^4))\)。矩阵总维数仍可能极大。
* WF40–42 给出点规、平移、中心及点群同时不变的多项式反查。即使在上述有限空间内，逐场 Bochner 型也能有大量严格负方向。检验必须保留积分。

## 1　对象、量词和低谱的总费用

取基本表示 \(SU(2)=S^3\)，各因子为单位球度量，正边积概率 Haar，反行读逆。\(p\) 遍历四维格的无向基本面，每面只计一次。以四元数实部记半迹，写
\[
 c_p=\operatorname{Re}U_p,\qquad V=\sum_p(1-c_p),\qquad
 \rho(dU)=Z^{-1}e^{-\beta V}dU,\qquad
 H_0=\beta^{-1}d^*_\rho d,\qquad \beta>0 .                         \tag{WF1}
\]
各周期至少六。工作圆四边均为 \(16u\)，裸格周长 \(L=16u/a\)。保留[原历史的选择顺序](../../2026-12-12/physical-rg83/INPUT.md)、指定支撑相、共同四体积减法、全 Gauss 热迹和真实整数时步。热表的 \(u=2^nu_0\)，\(X=X_n=K_n(1)^2/K_n(2)\) 仍在空间 \(u(4,8,32)\) 上定义，保留所有电通量、平移标记、重数及首根的一份。沿[普通 S1](../physical-spectra116/RECORDS.md) 的同史 \(X\to\infty\) 子列，先固定有限物理前缀、几何和精度，再在共同提取下取充分晚的外盒和各自充分细的相容裸格，最后增长物理层。辅助谱里筛选对称函数不改变输入热表。

令 \(\mathscr G\) 为点规及四向整格平移不变的实标量，常数另计。可作复化。记 \(\lambda_j\) 为 \(H_0\) 在 \(\mathscr G\) 去常数后的升序根。有限格上密度光滑正，群积紧连通，椭圆算子的谱离散，核为常数。用 [FO1–13](../physical-fisher159/README.md)、[CF1–2](../physical-clock160/README.md) 取得同一张表。此处先只用平移多数票 \(I\)。两片号 \(A,A'\) 读时间 \((-2u,2u),(6u,10u)\) 的全部空间片。\(M=X+O(1)\)，\(p_j=\rho(A=j)\in[3/(4M),5/(4M)]\)，\(\rho(A\ne I)=O(1/X)\)。令 \(h_j=\sqrt{w_j}\)，\(\alpha_j=\|h_j\|^2\)，正号的支撑互斥，且
\[
 \sum_{j=1}^M(p_j-\alpha_j)_+\le\rho(A\ne I)+\rho(w_I\ne1)
       \le C/X,\qquad \sum_{j=1}^M \langle h_j,H_0h_j\rangle
       \le C/(XL^2).                                             \tag{WF2}
\]
左式可对各 \(A=j\) 先扣除 \(I\ne j\) 及 \(w_j\ne1\) 的质量。故 \(\alpha_j<3/(8M)\) 的至多 \(O(1)\) 个。其余各 \(h_j/\sqrt{\alpha_j}\) 正交归一，能量之和至多 \(C/L^2\)。对该空间取与常数正交的截面，丢掉至多一维，迹不增。极小极大或按升序根展开给某固定 \(C_0\)
\[
 \boxed{\quad r=\lfloor X\rfloor-C_0,\qquad
     \sum_{j=1}^{r}\lambda_j\le C/L^2,\qquad
     \lambda_j\le C/[(r-j+1)L^2]\quad(1\le j\le r).\quad}         \tag{WF3}
\]
选 \(C_0\) 为足够大整数。若再取中心翻转和超立方点群也不变的空间，改用 CF3 中的 \(cX\) 个号，仍有同一谱和上端，秩改为 \(\lfloor c'X\rfloor\)。没有要求这个有限群逐号固定原来的 \(A\)。以上是 [CY23–35](../physical-cylinder148/README.md) 和 CF 的直接谱推论。只用原扩散，不假设一次扫描已混合。

用形式和向量场的度量识别。以下未标期望的积分内积、范数用 \(\rho\)。点态矩阵范数用 Hilbert–Schmidt 范数，算子范数另标。加权一形式算子和二次型为
\[
 \begin{split}
 H_1&=\beta^{-1}(dd^*_\rho+d^*_\rho d),\qquad H_1df=dH_0f,\\
 \mathfrak h(v)&=\beta^{-1}(\|d^*_\rho v\|^2+\|dv\|^2)\\
 &=\beta^{-1}(\|\nabla v\|^2+2\|v\|^2)+
               E_\rho\operatorname{Hess}V[v,v]\ge0 .             \tag{WF4}
 \end{split}
\]
在正规标架中，交叉二阶项交换协变导数留下 Ricci，积单位三球给 \(2I\)。把 \(d^*_\rho=d^*+\beta\iota_{\nabla V}\) 代入，漂移的一阶项加入 \(\nabla^*_\rho\nabla\)，漂移的导数给 \(\beta\operatorname{Hess}V\)。同一推导在任意一组活动边、固定其余全部原边后成立。正性对所有一形式成立，后文取极小极大时再指明精确梯度限制。

若 \(f_j\) 为去常数正交本征基，\(b_j=df_j/\sqrt{\beta\lambda_j}\) 是对应精确梯度闭包的正交本征基，因 \(\|df\|^2=\beta\langle f,H_0f\rangle\)。故 WF3 原样用于 \(H_1\) 在此闭包的根，且
\[
 \mathfrak h(df)=\beta\|H_0f\|^2 .
                                                                  \tag{WF5}
\]
WF3 的低子空间用谱投影取得。未经谱处理的 \(dh_j\) 未必有小的一形式商。

## 2　八边 Gauss 和外邻点强迫的二阶费用

右平凡化取 \(\dot U_e=b_eU_e\)。对 \(e=(x,y)\) 写 \(A_e=\operatorname{Ad}U_e\)，\((Dz)_e=z_x-A_ez_y\)。这是四维顶点点规速度，含所有时间边。若 \(b=df,\ H=\nabla^2 f\)，点规不变性给
\[
 D^* b=0,\qquad
 (HDz)_e=\tfrac12[z_x+A_ez_y,b_e].                                \tag{WF6}
\]
沿点规轨道，平凡化梯度的普通导数是 \([z_x,b_e]\)，右不变标架的联络项是 \(-[(Dz)_e,b_e]/2\)。这里 \([u,v]=2u\times v\)。若对某个方向选作时间，第一式的空间散度恰等于负的时间出入项。只有在这项为零时才可只写三维散度为零，例如标量不读时间键。输入片的空间 Gauss 和工作圆的全部点规均保留。

在顶点 \(x\) 将入边也反向写成出边，切向量用 \(-A_e^{-1}\) 转换到该点。令八条边的颜色为 \(b_i\)，Hessian 对应的块为 \(H_{ij}\)，两端转换都用正交阵。在这个星形中
\[
 \sum_i b_i=0,\qquad \sum_j H_{ij}=F_i,\qquad
 F_i z=\tfrac12[z,b_i],\qquad
 F_i^\top=-F_i,\qquad |F_i|^2=2|b_i|^2 .                         \tag{WF7}
\]
按每个三阶色块的转置分出反对称部 \(K_{ij}\) 和对称部 \(S_{ij}\)。由 \(H_{ji}=H_{ij}^\top\)，有 \(K_{ji}=-K_{ij}\)。其行和为 \(F_i\)，最小平方和解为 \((F_i-F_j)/8\)，因与任一零行和反对称流正交。对称部在去掉本边后行和为 \(-H_{ii}\)。所以
\[
 \sum_{i\ne j}|H_{ij}|^2\ge \tfrac14\sum_i|F_i|^2+
                                      \tfrac17\sum_i|H_{ii}|^2 .
                                                                  \tag{WF8}
\]
有序异边对至多共一个顶点。令 \(T=\sum_{e\ne g,\ e\cap g\ne\varnothing}|H_{eg}|^2\)，\(J=\sum_e|H_{ee}|^2\)，\(R\) 为没有共顶点的有序异边项之和。对顶点求和得 \(T\ge |b|^2+2J/7\)。

再固定行 \(e=(x,y)\)。令 \(Z_e\) 为 \(x,y\) 的其余十四个邻点，每点恰有一根边 \(g\) 连到这对端点。只在 \(Z_e\) 上给 \(z\) 非零值，WF6 右端为零。由各 \(g\) 的色搬运等距，这一行的共点块平方和等于
\(\|H_{e,\mathrm{远}}D_{\mathrm{远},Z_e}\|_{\rm HS}^2\)，远边指不碰 \(x,y\) 的边。矩阵 \(D_{\mathrm{远},Z_e}^*D_{\mathrm{远},Z_e}\) 对角为 \(7I\)，非对角只来自同一横向位移的六对匹配点，块为负的正交搬运。它的算子范数至多 8。故 \(T\le8R\)，从而
\[
 \boxed{\quad T+R\ge\tfrac98|b|^2+\tfrac9{28}J,\qquad
    |H|^2\ge\tfrac98|b|^2+\tfrac{37}{28}J .\quad}                  \tag{WF9}
\]
周期至少六避免轴向外邻点在小环上额外相接。没有钉点、轨道逆或正规轨道的假设。这个改进用到了 Hessian 对称性，不能照搬给任意水平向量场。可与 [WD18、WD34](../physical-ward130/README.md) 及[轨道恒等式 (36)](../../2026-12-14/physical-holonomy99/ORBIT.md) 对读。

## 3　不筛外场的对角下界

记 \(z_e=\sum_{p\ni e} c_p\)。每面固定其余三边后，半迹是该边在 \(\mathbb R^4\) 中的单位线性坐标，故同边 Hessian 为 \(z_e I\)。记 \(O\) 为 \(\operatorname{Hess}V\) 的全部异边块，非共面时为零，共面时每块算子范数至多一，这是对两个不同位置的单位四元数各微分一次得到的。每边有十八个共面邻边，因而
\[
 \begin{split}
 \mathfrak d_e(v_e)&=\beta^{-1}(\|\nabla v_e\|^2+2\|v_e\|^2)
                            + E_\rho z_e |v_e|^2,\qquad
 \mathfrak d(v)=\sum_e\mathfrak d_e(v_e),\\
 \mathfrak h(v)&=\mathfrak d(v)+\langle v,Ov\rangle,\quad
       \|O\|_{\rm op}\le18,\qquad
       \|\operatorname{Hess}V\|_{\rm op}\le24 .                   \tag{WF10}
 \end{split}
\]
\(\nabla v_e\) 包含所有边的导数。下面证明
\[
 \boxed{\quad
     \mathfrak d_e(v_e)\ge \delta_\beta\|v_e\|^2,\qquad
     \delta_\beta=\max\{2/\beta,\ d_*(\beta)-1/\beta\},\quad
     d_*\frac{257d_*+1404+1881/\beta}{98}=24,\quad d_*>0 .
     \quad}                                                       \tag{WF11}
\]
特别地 \(\delta_\beta\ge2/3\)，\(\beta\ge200\) 时 \(\delta_\beta\ge4/3\)。结论对任意一形式的任一边分量成立。只保留中心边及其十八条共面邻边方向的导数，固定其余边取真条件积分，也成立。

### 3.1　六钉球的一次分部

将中心边暂写成 \(X\in S^3\)（本节局部记号，和热秩分开），每个面写成 \(c_i=X\cdot Y_i\)，\(Y_i\) 是另一条三边路径的积，\(1\le i\le6\)。这十八根边互异。给其余边，\(X\) 的条件密度正比于 \(e^{\beta z_e}\)，\(z_e=X\cdot\sum_iY_i\)。定义 \(B\) 为上述十九根边。只固定 \(B^c\) 并在 \(B\) 上取真条件积分，记 \(E\)。取实函数 \(h\) 满足 \(Eh^2=1\)，置
\[
 j=\beta^{-1}E|\nabla_B h|^2,\quad m=E h^2 z_e,\quad d_0=j+m+3/\beta .
\]
\(\Delta_X z_e=-3z_e\)，其中 \(\Delta=\operatorname{div}\nabla\)。对单边分部再平均给
\[
 3m+\beta^{-1} E|\nabla_X h|^2
   =\beta^{-1} E|\nabla_X h+\beta h\nabla_X z_e|^2\ge0,\qquad
             j\le\tfrac32(d_0-3/\beta).                           \tag{WF12}
\]
取 \(h\) 为 \(|v_e|\) 归一化，\(|\nabla|v_e||\le |\nabla v_e|\)，可先用平方长度加正常数后开根。\(\mathfrak d_e\) 的单位质量下端至少为 \(d_0-1/\beta\)，已得 \(2/\beta\)。单靠此式仍有大 \(\beta\) 损失。

### 3.2　十九条边上的测试一形式

令 \(P_X=I-XX^\top\)，对第 \(i\) 组三边中的 \(g\) 写 \(T_g=d_gY_i:T_{U_g}S^3\to T_{Y_i}S^3\)，它是等距满射。视作到 \(\mathbb R^4\) 的映射，设
\[
 B_g=T_g^*P_X,\qquad
 A_g=\sqrt{3/(2+c_i^2)}\, B_g,\qquad
 \|B_g\|_{\rm HS}^2=\operatorname{tr}(P_XP_{Y_i})=2+c_i^2 .
                                                                  \tag{WF13}
\]
本节局部矩阵 \(A\) 与 WF6 的色搬运分开。中心用 \(A_e=P_X\)，所有 \(A\) 的平方范数都是三。对 \(a\) 依次取 \(\mathbb R^4\) 的四个标准基，构造
\[
    v^a_e=hP_X a,\qquad
    v^a_g=s\, t_g h A_g a,\qquad
    t_g=\begin{cases}3/7&\text{三边路径的中边},\\
                      2/7&\text{两端的侧边}.
         \end{cases}                                             \tag{WF14}
\]
取 \(s\ge0\)。将条件版 WF4 之和除三。对每个边分量在四基求和后，导数作用于 \(h\) 和 \(A\) 的交叉项为零，因为 \(\|A\|_{\rm HS}\) 恒定。中心 \(\sum_a\|\nabla(P_X a)\|^2=3\)，故中心费用为 \(d_0\)。

邻边有
\[
 \|\nabla_B B_g\|^2=(5-2c_i^2)+3(1-c_i^2)+2(7-c_i^2)
                   =22-7c_i^2,\qquad
 \tfrac13\|\nabla_B A_g\|^2\le\frac{22-7c_i^2}{2+c_i^2}\le11 .
                                                                  \tag{WF15}
\]
第一项来自 \(P_X'=-uX^\top-Xu^\top\)，对三个正交切向 \(u\) 相加。第二项来自 \(g\) 自身，球上每个环境线性坐标的协变 Hessian 是负的该坐标乘度量。另两项分别来自同组三边的其余两根。两处单位切向按群乘法搬到同一端点后，混合微分是 \(abY_i\) 或 \(baY_i\)，\(a,b\) 各走遍一套纯虚正交基。九项的长度平方和为九。投掉 \(X\) 方向所减的是 \(3c_i^2+2(1-c_i^2)=2+c_i^2\)，由点积及叉积的正交分解得到。逆向因子只改两套正交基。最后的归一化微分投掉沿 \(B_g\) 的分量，给第二式。计入 Ricci 后，邻边的纯导数及曲率费用至多 \(s^2t_g^2(j+13/\beta)\)。

各异边项保留符号如下。

1. 中心与 \(g\) 的混合 Hessian 是 \(-\langle dX,d_gY_i\rangle\)，故每个有序对在四基求和除三后为 \(-s t_g E[h^2\sqrt{(2+c_i^2)/3}]\)。每组三条的 \(t_g\) 之和为一。
2. 同组 \(g,k\) 有 \(T_g A_g a=T_k A_k a\)。去掉 \(s t_g h,s t_k h\) 后两处速度搬到 \(Y_i\) 的左架相同，于是两处混合微分为 \(-|T_g A_g a|^2Y_i\)。面价的混合项除三后为 \(+s^2t_gt_k E[h^2 c_i]\)。同边的 \(z_g\le5+c_i\)。故六组的所有 \(c_i\) 项相加恰按 \(s^2m\) 收费。
3. 不同组之间能共面的只有从同一端点沿不同横轴出发的侧边。两个端点各有六根，每根可配四根，共四十八个有序对。用块范数一和 \(\|A_g\|^2=3\) 收 \(48s^2(2/7)^2\)。这些边在真实条件律下并不独立。

令 \(a_*=6[(3/7)^2+2(2/7)^2]=102/49\)。因此对每个 \(s\ge0\)，
\[
 0\le d_0-12\sqrt{2/3}\,s+
       s^2\{a_*(j+13/\beta+5)+m+192/49\}.
                                                                  \tag{WF16}
\]
用 \(m=d_0-j-3/\beta\) 和 WF12 把大括号上控为
\((257d_0+1404+1881/\beta)/98\)。在非负半轴取二次式的最小值，得 \(d_0\ge d_*\)。这证 WF11。当 \(\beta\le3\) 用 \(2/\beta\)，其余在 \(\beta=3\) 把 \(d_*=1\) 代入等式左边得 \(1144/49<24\)。在 \(\beta=200\) 代入 \(4/3+1/200\) 得 \(423347221/17640000<24\)。根随 \(\beta\) 单增。整个证明只把 WF4 正性施于真正的条件律，未把逐场势的 Hessian 当正阵。

### 3.3　只在精确梯度上留下的六钉读数

记 \(r_e=|\sum_iY_i|\)。对 \(b=df\)，在 \(e\) 上作条件 Bochner 分部，再用[倾斜三球估计](../../2026-12-14/physical-holonomy108/STAR.md) 的梯度隙 \(2+\beta r_e/2\)，得到
\[
 \begin{split}
 \mathfrak d(b)
 &=\beta^{-1}\sum_e\|d_{e,\rho}^*d_e f\|^2+
                \beta^{-1} E_\rho(T+R)\\
 &\ge \tfrac{25}{8\beta}\|b\|^2+
     \tfrac9{28\beta}E_\rho J+\tfrac12 E_\rho\sum_e r_e |b_e|^2 .
                                                                  \tag{WF17}
\end{split}
\]
为核对球隙，设 \(t=\beta r_e\)，极角 \(v\)，\(z=\cos v\)。球面角阶 \(l\) 的负生成元为
\(D_l=\partial_v^2+(2\cot v-t\sin v)\partial_v-l(l+1)/\sin^2v\)。
非零角阶只需 \(-D_1\)，零角阶非常数本征函数求导后用 \(-D_1+tz\)。分别取 \(g=\sin v\exp[-t\phi(z)]\)，\(\phi'=1/5-z/10,\ 2/5-z/10\)。两者作用于 \(g\) 后除以 \(g\) 都至少
\(3+tz^2/2+(.09t^2-.1t)(1-z^2)\ge2+t/2\)。把试函数除以 \(g\) 后分部，余下是非负导数平方，端点由光滑性和球体积因子处理。再对同一条件隙作谱展开即可得第一项的下端。WF11 和 WF17 给同一费用的两个下端，不能相加。

还可分别取常数 \(\phi'=1/5,2/5\)，同一比值为 \(3+\phi'(1-\phi')t^2(1-z^2)\ge3\)。所以 WF17 右边的 \(25/(8\beta)\) 和 \(r_e/2\) 可同时改为 \(33/(8\beta)\) 和 \((r_e-2/\beta)_+/2\)。结合 WF10 有一个与格子大小无关的直接下界
\[
               \lambda_1\ge 33/(8\beta)-18 .                    \tag{WF17a}
\]
它对 \(\beta<11/48\) 为正，不能用于所需的弱耦合尾段。

## 4　原一形式的两个抵消检验

在 \(\mathscr G\) 精确梯度的 \(\mathfrak d\) 闭包上定义自伴算子 \(K\)，以
\[
   \mathfrak d(v,Kw)=-\langle v,Ow\rangle,\qquad
   g_j=\inf_{\dim F=j}\ \sup_{0\ne v\in F}
                    \frac{\mathfrak h(v)}{\mathfrak d(v)} .
                                                                  \tag{WF18}
\]
WF11 及 \(|z_e|\le6\) 给 \(\mathfrak d\) 在固定格等价于一阶 Sobolev 范数平方，嵌入 \(L^2\) 紧，故 \(K\) 紧。\(g_j<1\) 时 \(1-g_j\) 正是 \(K\) 的第 \(j\) 个降序正根。不足时按极小极大式理解。\(\mathfrak d\le\mathfrak h+18\|\cdot\|^2\)，故
\[
 \boxed{\quad
    \frac{\lambda_j}{18+\lambda_j}\le g_j\le\frac{\lambda_j}{\delta_\beta},
    \qquad \sum_{j=1}^r g_j\le C/L^2 .
    \quad}                                                       \tag{WF19}
\]
右侧谱和用了 WF3。对该子空间的任意向量 \(b=df\)，若 \(\mathfrak h(b)\le\tau\|b\|^2\)，则
\[
 -\langle b,Ob\rangle\ge(1-\tau/\delta_\beta)\mathfrak d(b).
                                                                  \tag{WF20}
\]
分子在每一行至多有十八个共面邻块，分母含所有方向的导数及六钉实部。对任意固定 \(0<\theta<1\)，取 WF3 前 \(\lfloor\theta X\rfloor\) 个根的共同空间即可用 \(\tau=C_\theta/(XL^2)\)。WF11 使相对损失中没有 \(\beta\)。仅用同边的点态势或球隙 \(2\) 不能做到这一点。

### 4.1　有向面和 Gauss 的费用

依 [WD32](../physical-ward130/README.md) 固定各面有向首点。令 \(P_p=W_1\cdots W_4\)。正读边用 \(b_e\)，逆读用 \(-\operatorname{Ad}_{U_e^{-1}}b_e\)，再以 \(\operatorname{Ad}_{W_1\cdots W_{i-1}}\) 搬到首点记 \(u_i\)。沿乘积测地线有
\[
 C_p=\sum u_i,\quad J_p=\sum_{i<j}[u_i,u_j],\qquad
 (1-c_p)''=c_p|C_p|^2+\operatorname{Im}P_p\cdot J_p .
                                                                  \tag{WF21}
\]
由 \(P_p(t)=(\prod_i e^{tu_i})P_p\) 二次求导可见。复向量分实、虚两份相加。对上面的同一慢空间，WF4、9 给
\[
 \begin{split}
 E_\rho\sum_p\{(-c_p)_+|C_p|^2-\operatorname{Im}P_p\cdot J_p\}
 \ \ge\ & E_\rho\sum_p(c_p)_+|C_p|^2+
            \left(\tfrac{25}{8\beta}-\tau\right)\|b\|^2
                   +\tfrac{37}{28\beta}E_\rho J .
 \end{split}                                                     \tag{WF22}
\]
这里 \(J\) 是 WF9 的同边二阶项，\(J_p\) 是有序括号。WF20 和 WF22 的分母不同。即使每个普通面期望接近平坦，也不能把 \(|C_p|^2\) 或括号上的梯度权移掉。按 [WD51–54](../physical-ward130/README.md) 的同一 Hölder 计算，若输入该处的单面指数矩，令 \(M_l\) 仍表示从均匀原边抽到的归一化平方梯度的 \(l\) 阶矩，则当 \(\log M_l=o(\beta)\)、\(l>1\) 固定且 \(\beta\tau=o(1)\) 时，
\(-\beta E\sum_p\operatorname{Im}P_p\cdot J_p/\|b\|^2\ge25/8-o(1)\)。
确实 \(|C_p|^2\le4\sum_{e\in p}|b_e|^2\)，负实部事件概率至多 \(C e^{-c\beta}\)，删去的归一费用至多 \(C\beta M_l^{1/l} e^{-c(1-1/l)\beta}\)。这里的矩上端没有由 WF3 推出。

### 4.2　异边二阶导数的空间二次矩

记 \(x_e\) 为正边起点，\(A_e^0=d_{e,\rho}^*d_e\)。给任意 \(k\in (2\pi/L)\mathbb Z^4\) 在主区间内的代表，令 \(\chi_e=e^{ik\cdot x_e}\)，\(v^\pm_e=\chi_e^{\pm1} b_e\)。不投影回精确梯度。由 WF4 的两种写法，
\[
 \begin{aligned}
 &\frac1{2\beta} E_\rho\sum_{e,g}|\chi_e-\chi_g|^2|H_{eg}|^2+
   \frac1{2\beta}\sum_{\pm}
               \left\|\sum_e\chi_e^{\pm1}A_e^0 f\right\|^2\\
 &=\tfrac12[\mathfrak h(v^+)+\mathfrak h(v^-)]\\
 &=\mathfrak h(b)-\tfrac12 E_\rho\sum_{e\ne g}
            |\chi_e-\chi_g|^2\operatorname{Re}\langle b_e,O_{eg}b_g\rangle
 \ \le\ (\tau+18|k|^2)\|b\|^2 .                                 \tag{WF23}
 \end{aligned}
\]
第一项是外微分的平方。\(H_{eg}=H_{ge}^\top\) 使异边项只剩相位差。同边外微分为零。最后用共面的两个起点距离至多 \(\sqrt2\) 及每行十八项。这个式子把 [MS12](../physical-multiscale149/README.md) 中舍去的那部分显式保留。依次用四个最小轴动量，对整数最小环距 \(d\le L/2\)，有 \(|e^{2\pi i d/L}-1|\ge4d/L\)。故
\[
 \boxed{\quad
  \beta^{-1}E_\rho\sum_{e,g}\operatorname{dist}_2(x_e,x_g)^2|H_{eg}|^2
       \le (36\pi^2+L^2\tau/2)\|b\|^2 .
 \quad}                                                          \tag{WF24}
\]
这控制所有远异边的二阶项，未假定给近区后远区有统一条件谱隙。若换成带动量的一形式检查，单独每个正负号至多用 WF23 的两倍。此时保留点规等变性，通常失去水平性和闭性。第 6 节使用的是这个放宽。

## 5　逐边次数截断，仍只测精确梯度

以下先设 \(\beta\ge1\)。令 \(n_E=4L^4\)，\(B=1+\beta\)（本节不再用十九边集的字母）。在积 Haar 上以右不变正交标架写出所有分量。每根边的球谐次数为 \(n_e\ge0\)，标量 Laplace 的正根是 \(n_e(n_e+2)\)。这由四维欧氏 Laplace 的极坐标分解得到。球上次数至多 \(N\) 的空间即环境坐标多项式次数至多 \(N\) 的限制，可逐次减去 \(|U_e|^2\) 乘低阶项得到齐次调和分解。写 \(P_N=\prod_e\mathbf1_{n_e\le N}\)，是 **Haar** 正交投影。在原律并不要求它收缩。右架中的各李导数保持次数，联络系数恒定，故 \(P_Ndf=dP_N f\)，\(P_N\nabla b=\nabla P_N b\)。标量投影与点规、平移、中心和有向坐标置换对易。

**一致截断定理。** 对任意 \(H_1\) 的 \([0,1]\) 谱带内一形式 \(b\)，只要 \(32\mid N,\ N\ge1024B\)，就有
\[
 \boxed{\quad
  \|b-P_N b\|+\beta^{-1/2}\|\nabla(b-P_N b)\|
      \le \epsilon_N\|b\|,\qquad
  \epsilon_N=(1+2^{-N/8})^{n_E}-1 .
 \quad}                                                          \tag{WF25}
\]
常数与谱带维数无关。取 \(b=df\) 时左端正是用原多项式梯度 \(dP_N f\) 作近似的误差。下证此式。逐根给标量函数作绝对误差再除以 \(\sqrt{\lambda_j}\) 会在极慢根上失效。

### 5.1　先对任意一组边求总次数尾界

用 \(U_\rho=Z^{-1/2}e^{-\beta V/2}\) 乘到 Haar 空间，记 \(v=U_\rho b\)，\(\mathcal D=\nabla+(\beta/2)dV\otimes\)。\(U_\rho\nabla b=\mathcal Dv\)。对一形式有
\[
 W=U_\rho H_1 U_\rho^{-1}
  =\beta^{-1}(\mathcal D^*\mathcal D+2)+\operatorname{Hess}V
  =\beta^{-1}(\nabla^*\nabla+2)+
    \tfrac\beta4|dV|^2-\tfrac12\Delta V+\operatorname{Hess}V .    \tag{WF26}
\]
右边伴随在 Haar 下取，\(\Delta=\operatorname{div}\nabla\)。

固定非空边集 \(S\)，\(m=|S|\)，\(Q_t=\mathbf1_{\sum_{e\in S} n_e\ge t}\)。下面的两个估计使用不同的分解。
\[
 \begin{split}
  Q_t W Q_t&\succeq (t^2/(2\beta m)-9m-24) Q_t,\\
  Q_tW(1-Q_t)&=Q_tW(Q_{t-8}-Q_t),\qquad
        \|Q_tW(1-Q_t)\|_{\rm op}\le200 Bm .
 \end{split}                                                     \tag{WF27}
\]
第一式在型域上。只展开 \(S\) 方向的 \(\mathcal D_e^*\mathcal D_e\)，其余整块保留非负。\(\Delta_e V=3z_e\)，故每边负项至多九。右架联络为本边上 \(-[a,\cdot]/2\)，平方对三个色基求和为该分量长度平方的两倍。用 \(|x+y|^2\ge|x|^2/2-|y|^2\)，联络损失由 \(2/\beta\) 支付。再用 \(\sum_{e\in S}n_e^2\ge t^2/m\) 及 WF10 即得。

第二式展开全部 \(\mathcal D^*\mathcal D\)。纯动能在右架保持各次数。\(\partial_g V\)、\(\Delta_g V\) 和 Hessian 各块是四边坐标多项式，总次数至多四。平方项总次数至多八。乘次数至多八的多项式不能跨过八级，降阶的方向也可由伴随看出。\(g\) 的六面与 \(S\) 无交时对应标量势与 \(Q_t\) 对易，其余至多 \(19m\) 根。每根的标量势绝对值至多 \(9\beta+9\)，再加整份 Hessian 的算子范数 24，得上界。没有对所有方向的势作四体积估计。

令 \(\Pi=\mathbf1_{[0,1]}(W)\)，\(a_t=\|Q_t\Pi\|_{\rm op}\)。对带内单位 \(v\) 有 \(\|Q_t Wv\|\le a_t\)。将 WF27 用于 \(Q_t v\)，在右边插入 \(Wv-W(1-Q_t)v\)，除以 \(\|Q_t v\|\) 后取上确界，得
\[
     a_t\le 2^{-5} a_{t-8},\qquad t\ge128Bm .                     \tag{WF28}
\]
确实 \(t^2/(2\beta m)-9m-25\ge (8192-34) Bm\)。这种取上确界的方式同时处理整段谱，未把不同本征值的组合当成一根。

取 \(T=mN/2\)。在 \(T-16\) 起向下迭代 \(mN/32\) 次，最小使用的左端次数仍至少 \(mN/4-8\ge128Bm\)，故
\[
 a_{T-16}\le2^{-5mN/32},\qquad
 \|Q_{T-4} v\|+\beta^{-1/2}\|Q_{T-4}\mathcal D v\|
                  \le16\sqrt{Bm}\,2^{-5mN/32}.                   \tag{WF29}
\]
第二个 \(Q_{T-4}\) 按导数张量的每个右架分量作用。因 \(\mathcal D\) 的次数带宽至多四，只需估 \(u=Q_{T-8}v\) 的导数。由 WF26–27，
\[
 \beta^{-1}\|\mathcal Du\|^2\le
       \langle u,Wu\rangle+24\|u\|^2
       \le (25+200Bm)a_{T-16}^2 .
\]
带内未截的 \(v\) 还有 \(\beta^{-1/2}\|\mathcal Dv\|\le5\)。

### 5.2　再把权变回去

令 \(Q^S=\prod_{e\in S}\mathbf1_{n_e>N}\)，
\(V_S=\sum_{p:\,p\cap S\ne\varnothing}(1-c_p)\)，
\(Z_S=e^{\beta V_S/2}\)。相交指共边。\(V-V_S\) 完全不读 \(S\)，故对每个分量
\[
       U_\rho Q^S U_\rho^{-1}=Z_S^{-1} Q^S Z_S,\qquad
                    1\le Z_S\le e^{6\beta m} .                    \tag{WF30}
\]
这一步避免了用整场密度的上下界比。以指数的 Taylor 和截到 \(J_0=mN/8\) 项（含零阶到 \(J_0\) 阶），记 \(Z'_S\)。关于 \(S\) 的总次数至多 \(4J_0=T\)。因 \(48e\beta/N<1/4\)，用 \(j!\ge(j/e)^j\) 得
\[
   \|Z_S-Z'_S\|_\infty\le 2\,2^{-mN/4},\qquad
        Q^S Z'_S(1-Q_T)=0 .                                      \tag{WF31}
\]
后一式因 \(Q^S\) 要求总次数严格超过 \(mN\)。把 WF30 分别用于 \(b\) 和 \(\beta^{-1/2}\nabla b\)，以 WF29 控高次数，以 WF31 控低次数，且 \(Q^S\) 与右架协变导数交换。对 \(\|b\|=1\) 得
\[
 \|Q^S b\|+\beta^{-1/2}\|\nabla Q^S b\|
 \le 16\sqrt{Bm}\,e^{6\beta m}2^{-5mN/32}+12\,2^{-mN/4}
 \le 2^{-mN/8} .                                                 \tag{WF32}
\]
末步可用 \(16\sqrt{Bm}\le 2^{mN/64}\)、\(e^{6\beta m}\le 2^{9mN/1024}\)。对所有非空 \(S\) 展开 \(1-P_N\) 的容斥式，三角不等式给 WF25。因为每多一根高次边就多得到一份指数衰减，容斥的总费用可控。

### 5.3　可直接形成的有限矩阵

取 \(\mathcal V_N=\{df:f\in P_N\mathscr G\}\)。选任何有限基 \(b_i\)，用真实 \(\rho\) 计算
\[
 G_{ij}=\langle b_i,b_j\rangle,\qquad D_{ij}=\mathfrak d(b_i,b_j),
 \qquad C_{ij}=-\langle b_i,O b_j\rangle .                       \tag{WF33}
\]
\(G,D\) 都正定。记 \(\lambda_{j,N}\) 为 \((D-C,G)\) 升序广义根，\(g_{j,N}\) 为 \((D-C,D)\) 升序广义根，\(1-g_{j,N}\) 为 \((C,D)\) 降序广义根。当 \(\epsilon_N<1\) 且 \(\lambda_j\le1\) 时
\[
 \begin{split}
 \lambda_j\le \lambda_{j,N}
   &\le \frac{(\sqrt{\lambda_j}+\sqrt{27}\,\epsilon_N)^2}{(1-\epsilon_N)^2},\\
 \frac{\lambda_{j,N}}{18+\lambda_{j,N}}
    &\le g_{j,N}\le\frac{\lambda_{j,N}}{\delta_\beta},\qquad
 g_j\le g_{j,N} .
 \end{split}                                                     \tag{WF34}
\]
确实对每个低带单位向量 \(b\)，WF25 给 \(\|P_N b\|\ge1-\epsilon_N\)。用 WF10 和 \(\beta\ge1\) 知
\(\mathfrak h(b-P_N b)\le27\epsilon_N^2\)。在非负型的平方根中用三角不等式，按前 \(j\) 维作极小极大即得。下端仍是同一原空间的变分下端。第二行中间两根的比较对任意截断都成立。特别地，
\[
 \lambda_j\ge \min\{1,\,[(1-\epsilon_N)\sqrt{\lambda_{j,N}}-
                                       \sqrt{27}\epsilon_N]_+^2\}.
\]
若有限空间不足 \(j\) 维，WF25 已排除 \(\lambda_j\le1\)。此处与 [WD48–49](../physical-ward130/README.md) 的有限源不同，测试向量本身就用原律中有限次数的精确梯度。

例如取满足
\[
 32\mid N,\qquad N\ge\max\{1024(1+\beta),\,
             8\log_2(4n_E L\sqrt{1+X})\}
\]
的最小正整数，便有 \(\epsilon_N\le 1/(2L\sqrt{1+X})\)。WF3 给 \(\lambda_r\le1\)（充分细时），所以
\[
 \boxed{\quad
 \sum_{j=1}^{r} \lambda_{j,N}\le
    \left(\frac{\sqrt{\sum_{j=1}^r\lambda_j}+\sqrt{27r}\,\epsilon_N}
                   {1-\epsilon_N}\right)^2\le C/L^2,
 \qquad
 \sum_{j=1}^{r} g_{j,N}\le C'/L^2 .
 \quad}                                                          \tag{WF35}
\]
这也给有限空间里同一批 \(\lfloor\theta X\rfloor\) 维的 WF20、22–24，取 \(\lambda_{j,N}\) 的前段即可。\(1-g_{j,N}\) 前 \(r\) 根之积至少 \(1-C'/L^2\)。截断的式子不需要知道任何 \(w_j\)。

### 5.4　固定相对精度只需每面有限次数

这一节使 WF35 的排除试验只需有限个单球取值，避免从两个接近的大数相减求小根。先对候选标量多项式作点规 Haar 和平移平均，按需再作有限群平均，取梯度并剔除线性相关项。可用积 Haar 的 Gram 判相关，因原律严格正。公共归一因子可约去。下面的积分用未归一权。

对任意给定 \(0<\eta<1\)，写 \(n_P=6L^4\)，选
\[
 J_0+1\ge\max\{4e\beta,\log_2(n_P/\eta)\},\qquad
 w^{(J_0)}=\prod_p e^{-2\beta}\sum_{l=0}^{J_0}
                       \frac{[\beta(1+c_p)]^l}{l!} .
\]
每面相对余项至多 \((2e\beta/(J_0+1))^{J_0+1}\le2^{-J_0-1}\)，由非负 Poisson 尾的阶乘矩得到。故
\[
 (1-\eta)e^{-\beta V}\le w^{(J_0)}\le e^{-\beta V}.              \tag{WF35a}
\]
令 \(i_e v_e\) 为只留下该分量的一形式。用下列三个**非负**被积函数计算 \(G,W_1=D-C,D\) 的二次型，最后作极化。
\[
 |v|^2,\qquad F(v)=\beta^{-1}(|d^*_\rho v|^2+|dv|^2),\qquad
                              \sum_e F(i_e v_e) .                 \tag{WF35b}
\]
第三项积分等于 \(\mathfrak d(v)\)，因为 WF4 对每个 \(i_ev_e\) 成立。伴随始终用原作用的 \(d^*_\rho=d^*+\beta\iota_{\nabla V}\)，不随截断改变。用 \(w^{(J_0)}\) 计算时三个型分别夹在准确值的 \(1-\eta\) 倍与一倍之间。因此对 \((W_1,G)\)、\((W_1,D)\) 各升序广义根 \(\nu\)，截断积分的根 \(\tilde\nu\) 都满足
\[
                 (1-\eta)\nu\le\tilde\nu\le\nu/(1-\eta).          \tag{WF35c}
\]
固定 \(\eta=1/4\) 就保留 WF35 的渐近排除门槛，**即使根远小于 \(\eta\)**。这份乘法比较针对同一有限空间的积分，WF34 的次数截断仍是加法控制。截断积分时若直接以 \(O\) 的混合 Hessian 计算 \(C\)，就失去了 WF35b 的精确抵消。反过来，若以平方差计算 \(\tilde C=\tilde D-\tilde W_1\)，则不能保证非共面异边块严格为零。第 6 节的稀疏结构只在准确原律上使用。

每根边的右架 Lie 导数不升次。单面价在每根边至多一次，故 WF35b 乘截断权后，每边次数至多
\[
                   d_*=2(N+1)+6J_0 .                            \tag{WF35d}
\]
单球上有奇数次坐标的单项式均值为零，
\(E\prod_{i=0}^3 U_i^{2r_i}=\prod_i(1/2)_{r_i}/(2)_{\sum r_i}\)，由四维标准正态的方向与半径分离可证。因而对有理 \(\beta\) 可用有理数计算未归一矩阵（略去共同指数因子）。

也可直接取正求积。写 \(U=(\sqrt s\cos\theta,\sqrt s\sin\theta,\sqrt{1-s}\cos\phi,\sqrt{1-s}\sin\phi)\)，积 Haar 中 \(s\) 均匀于 \([0,1]\)，两角独立均匀于整圆。用两对独立平面高斯可核对。两角各取 \(d_*+1\) 个等距点，频率不超过 \(d_*\) 时只留常数项。于是含任一奇次幂的项消失，余下为次数不超过 \(\lfloor d_*/2\rfloor\) 的 \(s\) 多项式，用 \(\lfloor d_*/4\rfloor+1\) 个 Gauss–Legendre 节点精确积分。其精确性可由对节点多项式作带余除法及正交性看出，权为相应基插值多项式平方的积分。这样每边仅 \(O((1+\beta+\log L+\log(1+X))^3)\) 个取值就够做固定相对精度的积分。所需的是有限 Gram 型，不把节点上的原函数任意赋值当成连续群的精确梯度。全格积节点数仍可随四体积指数增长，计算时还须对数值舍入和矩阵条件数付费。

### 5.5　强残差可以逐边平方后检验

有限空间取精确梯度，输出**不投影回有限空间**。记
\[
 \begin{split}
   T_e b_e&=\beta^{-1}(\nabla_\rho^*\nabla+2)b_e+z_e b_e,\qquad
   R_e(b)=T_e b_e+\sum_{g\ne e}O_{eg}b_g,\\
   \mathcal R(b)&=E_\rho\sum_e |R_e(b)|^2=\|H_1 b\|^2
                         =\|dH_0 f\|^2\qquad(b=df).
 \end{split}                                                      \tag{WF35e}
\]
\(T_e\) 沿所有边微分。令 \(\sigma_{j,N}\) 为有限对 \((\mathcal R,G)\) 的升序广义根再开平方。由 \(\langle b,H_1 b\rangle\le\|b\|\|H_1 b\|\) 和极小极大，\(\lambda_j\le\lambda_{j,N}\le\sigma_{j,N}\)。只知道 \(\mathfrak h\) 小一般不能给 \(\mathcal R\) 小。下面直接估计截断的交换子。

对任意总次数至多四的乘法矩阵 \(M\)，若逐点算子范数至多 \(K\)，则 WF25 两项各自都允许在 \(1-P_N\) **之前**插入 \(M\)，右边乘 \(K\)。以导数项为例，
\[
     \beta^{-1/2}\|(1-P_N)M\nabla b\|
                     \le K\epsilon_N\|b\| .
\]
确实在 WF30 的证明中把 \(Q^SZ_S\) 换成 \(Q^S M Z_S\)，WF31 中改用 \(Q^S M Z'_S(1-Q_{T-4})=0\)，WF29 已预留了四级。用右架 Haar 伴随，
\[
 H_1=\beta^{-1}(\nabla^*\nabla+2)+A,\quad
 A b=\nabla_{\nabla V}b+(\operatorname{Hess}V)b,\quad
 B_*=6\sqrt{\beta n_E}+24.
\]
纯动能与 \(P_N\) 对易。后两项的乘法系数范数至多 \(6\sqrt{n_E},24\)，故
\[
 \begin{split}
 \|[H_1,P_N]b\|
  &=\|(1-P_N)Ab-A(1-P_N)b\|\le 2B_*\epsilon_N\|b\|,\\
 \boxed{\quad \lambda_j\le\sigma_{j,N}
   \le\frac{(1+\epsilon_N)\lambda_j+2B_*\epsilon_N}{1-\epsilon_N}
             \quad(\lambda_j\le1,\ \epsilon_N<1).\quad}
 \end{split}                                                      \tag{WF35f}
\]
用到 \(H_1b\) 仍在同一谱带，故 \(\|P_N H_1 b\|\le(1+\epsilon_N)\|H_1 b\|\)。最后一式在前 \(j\) 维上用同一个 \(P_N\) 得出。通过这一行可直接从有限的 \(\sigma_{j,N}\) 给 \(\lambda_j\) 下端。

把 WF35 的对数要求略加大，取满足下式的最小正整数
\[
 N\ge 8\log_2(4n_E B_* L^2(1+X)),\qquad
        32\mid N,\qquad N\ge1024(1+\beta).
\]
则 \(2B_*\epsilon_N\le1/[L^2(1+X)]\)，次数的渐近阶不变。WF3 给
\[
   \sum_{j\le r}\sigma_{j,N}\le C/L^2,\qquad
   \mathcal R(b)\le\frac{C_\theta}{X^2L^4}\|b\|^2
       \quad\text{在同一个 }\lfloor\theta X\rfloor\text{ 维空间上}.    \tag{WF35g}
\]
在最后一项取 \((\mathcal R,G)\) 的前段。WF11 给
\(\sum_e\|T_e b_e\|^2\ge\delta_\beta^2\|b\|^2\)。由于平移协变，上述两个平方和都可以在一个固定顶点只加四根出边，再同除四体积。因此对该空间所有非零 \(b\) 有
\[
 \boxed{\quad
 \frac{\sum_{i=0}^3 E_\rho|R_{(0,i)}(b)|^2}
      {\sum_{i=0}^3 E_\rho|T_{(0,i)}b_{(0,i)}|^2}
       \le\frac{C_\theta}{\delta_\beta^2 X^2L^4}.
 \quad}                                                         \tag{WF35h}
\]
这里 \((0,i)\) 指原点的第 \(i\) 向出边。若加点群取 \(\lfloor c'X\rfloor\) 维版本，在较小固定比例上可只取一根边。分子中各边的误差先平方，不能在不同边之间互相抵消。WF35e 的非负被积函数也适用 WF35a–d，因为 \(H_1 b\) 每边次数至多 \(N+1\)。算 \(\mathcal R\) 时也可以只用 \(dH_0 f\) 的右架导数。这里没有把有限矩阵 \((D-C)G^{-1}(D-C)\) 当作 \(\mathcal R\)，它会漏掉输出在测试空间正交补中的平方。

**只取一个顶点的广义特征值检验。** 记 \(Y_e=T_e b_e,\ Z_e=-(Ob)_e\)，用 \(i=0,\ldots,3\) 取原点四根出边上的量
\[
 A(b)=\sum_i E_\rho(|Y_{(0,i)}|^2+|Z_{(0,i)}|^2),\qquad
 B(b)=2\sum_i\operatorname{Re} E_\rho\langle Y_{(0,i)},Z_{(0,i)}\rangle .
\]
\(A\) 正定，\(-A\preceq B\preceq A\)。令 \(\ell_{j,N}^2\) 为 \((A-B,A)\) 的升序广义根。则
\[
 \boxed{\quad
 \frac{\sigma_{j,N}}{\sqrt{(18+\sigma_{j,N})^2+18^2}}
   \le\ell_{j,N}\le\frac{\sigma_{j,N}}{\delta_\beta},\qquad
        \sum_{j\le r}\ell_{j,N}\le C/L^2 .
 \quad}                                                         \tag{WF35i}
\]
确实 \(L^4(A-B)=\mathcal R\)，
\(\delta_\beta^2\|b\|^2\le L^4 A\le(\sqrt{\mathcal R}+18\|b\|)^2+18^2\|b\|^2\)。下端的标量函数单增，可用极小极大。故对同一个顶点的 \((B,A)\)，前 \(\lfloor\theta X\rfloor\) 根距一都至多 \(C_\theta/(X^2L^4)\)，同时满足 WF35i 的平方根费用。实际积分可直接用 \(\sum_i|Y_{(0,i)}-Z_{(0,i)}|^2\) 及 \(A\) 的非负被积函数，仍有 WF35c 的乘法界。固定顶点只限输出位置，测试多项式与 \(T_e\) 仍读全场。

## 6　一种只用共面相邻块的放宽检验

取一形式的全部右架分量各边次数至多 \(N\)，先不限制精确性或对称性，仍记 WF33 的型为 \(D,C\)。本节 \(L\) 偶数。将四个坐标方向分别标为 \(r_i\in\mathbb F_2^2\) 的四个元素。取 \(A(s,t)=(t,s+t)\)，给出边分色
\[
       c(x,i)=r_i+A\sum_j(x_j\bmod 2)(r_i+r_j) .                   \tag{WF36}
\]
同一 \(ij\) 面的两对平行边色差都是 \(A(r_i+r_j)\)。起点两色之差是 \((I+\sigma A)(r_i+r_j)\)，其中 \(\sigma=\sum_j x_j\bmod2\)。因 \(A\) 对非零元无不动点，此差既不为零也不等于前一差，四边恰有四色。每种颜色内部 \(C\) 恒为零。在 WF4 的平方和中将四种颜色的贡献相加，再用 Cauchy，得 \(0\preceq D-C\preceq4D\)。这一步分色后可失去不变性和闭性，故用全一形式正性。

在本节的全一形式有限空间定义 \(D\) 内积下的自伴压缩
\[
       P=I-\tfrac14 D^{-1}(D-C)=\tfrac34 I+\tfrac14 D^{-1} C,
             \qquad 0\preceq_D P\preceq_D I .                    \tag{WF37}
\]
在按边分块的全空间中，\(D\) 是块对角阵，\(C\) 只接共面异边，\(P^t\) 的边编号至多走 \(t\) 个邻接步。每块内部仍可依赖全部原场，边编号上的有限传播不能解释成局部读场。点规与平移和 \(P\) 对易。记 \(P_k\) 为点规等变、整格动量 \(k\) 的限制。这里平移标记约定使 \(e^{ik\cdot x_e} b_e\) 的动量为 \(k\)，反约定只交换正负。

在 WF35 中取前 \(j\) 个 \(\lambda_{i,N}\) 的有限慢空间，乘上述相位，映到 \(P_k\) 的空间，维数不变。由 WF23、11 和极小极大，若 \(q_j(k)\) 是 \(P_k\) 的降序根，则
\[
   1-q_j(k)\le\frac{\lambda_{j,N}+18|k|^2}{2\delta_\beta},
                       \qquad 1\le j\le r .                      \tag{WF38}
\]
在 \(k=0\) 时右端再除二。这里给长波一形式计数，仅 \(k=0\) 的源空间保证精确梯度。为避免大量远离一的根淹没检验，定义正部的有限迹
\[
   R_\eta(k)=\operatorname{Tr}\left[I-(I-P_k)/\eta\right]_+,
                         \qquad 0<\eta\le1/8 .
\]
只计 \(q>1-\eta\) 的根，每根最多计一。对某些固定 \(c,c'>0\)，
\[
 \boxed{\quad
   R_\eta(0)\ge r-\frac{C}{L^2\eta},\qquad
   \sum_{k\ne0}R_\eta(k)\ge c X L^4\eta^2
                       \quad(c'/L^2\le\eta\le1/8).
 \quad}                                                          \tag{WF39}
\]
第一式用 WF35、38 对前 \(r\) 根相加。例如取 \(\eta=\log(1+X)/(XL^2)\) 得 \(X-o(X)\)。第二式取 \(0<|k|\le c_1\sqrt{\eta}\)，\(c_1\) 足够小，\(c'\) 足够大。WF35、38 给 \(1-q_j(k)\le\eta/2\) 对前 \(\lfloor X/2\rfloor\) 根成立，动量球内至少有 \(c_2 L^4\eta^2\) 个非零格点。每根贡献至少 \(1/2\)。只查这些谱窗的根数也可以，用上界时正部小于等于指示。放宽以后，共精确分量也可能贡献，仍以 WF35 的限制为强。

保留谱窗很重要。在未投影的全空间中，因 \(C\) 的对角块全零，\(P\) 的平均特征值是 \(3/4\)。于是 \(\operatorname{Tr}P^t\ge(\dim P)(3/4)^t\)，\(t\ge1\) 为整数。逐边有限空间的维数随四体积指数增长，固定物理布局先加细时，\(t\asymp XL^2\) 也不足以普遍消去这项。不能把这类整迹很大本身当作低能证据。

## 7　原格上逐场抵消为什么不能作谱下界

给一根中心边 \(e\) 赋 \(U_e=c+\sqrt{1-c^2}\,\mathbf i\)，其余全一。\(c\in(-1,1)\)，令 \(s=1-c^2\)。恰有六个面半迹为 \(c\)。取
\[
        f=\sum_p g(c_p),\qquad
        g(t)=(t-c)-\frac{(t-c)^3}{3(1-c)^2}.                      \tag{WF40}
\]
则 \(g'(c)=1,g''(c)=0,g'(1)=0\)，故只有这六面贡献一、二阶导数。\(f\) 对点规、平移、中心翻转和点群均不变。在此场有
\[
 \begin{split}
       |df|^2&=54s,\qquad |\nabla^2 f|^2=144+234c^2,\\
       \operatorname{Hess}V[df,df]&=(486c+42)s .                 \tag{WF41}
 \end{split}
\]
确实中心上六个梯度相同，其他十八根各一份。单面半迹的四个对角 Hessian 块各有平方 \(3c^2\)，十二个有序混合块各有平方 \(2+c^2\)，六面之间只在中心对角交叉，另加 \(6\cdot5\cdot3c^2\)。所有梯度沿同一阿贝尔色轴，括号为零。每张相邻面上有向环流长度为 \(9\sqrt s\)。十八条外边各接五张其它面，共九十次。两根外边同处一张其它面的共有二十四张（WF16 前的四十八有序对），两项等大反向，余下四十二张各一次。即得末式。

在 \(c=-3/5,\ \beta=2\) 时，未除以 \(\beta\) 的 Bochner 积分核为
\[
    |\nabla^2 f|^2+2|df|^2+\beta\operatorname{Hess}V[df,df]
                    =-2766/125<0 .                              \tag{WF42}
\]
同一符号也适用于 \(\beta\ge2\) 及充分小的固定 \(c\) 邻域。正密度给该有限格构形邻域正质量。若放入 \(m\) 根彼此相距超过八格的中心边，取各自互异的 \(c_i\) 在这段邻域，用多项式插值令
\(g_j'(1)=0,\ g_j'(c_i)=\mathbf1_{i=j},\ g_j''(c_i)=0\)。
可取 \(\deg g_j\le2m+1\)，由 \(g_j'\) 的重节点插值再积分得到。对应的 \(f_j\) 各只在一团上有非零一、二阶导数，异团间也没有 Hessian 耦合，故其张成空间的逐场型严格负定。即使 \(m\asymp X\)，按同史先固定 \(X\) 后加细，\(2m+1\le N\) 仍能成立。此例只反查逐场论证。没有声称此类场有统一正概率，也没有否定积分后的 Witten 正性。较早的逐场障碍另见[轨道上的负方向](../../2026-12-14/physical-holonomy99/ORBIT.md)。

## 8　同史排除门槛和物理边界

在每个固定物理布局中按 WF35 选 \(N\)。任取固定 \(0<\theta<1\)，\(j=\lfloor\theta X\rfloor\)。若要否定这一普通 S1 无界分支，可检验以下任一项。

* 在候选无界子列上，\(\liminf_{\rm orig} XL^2 g_{j,N}\) 或 \(\liminf_{\rm orig} L^2\sum_{i\le j}g_{i,N}\) 无界。\(\lambda_{i,N}\) 可替换相对根，按 WF35g 选 \(N\) 时也可用 \(\sigma_{i,N}\) 或单顶点式的 \(\ell_{i,N}\)。另一版本只需对每个固定 \(A\)，\((C,D)\) 中大于等于 \(1-A/(XL^2)\) 的根数沿相应子列小于 \(\lfloor\theta X\rfloor\)，在原限序中有严格余量。只测不带常数的 \(1/(XL^2)\) 不能排除未知的固定倍数。
* 在同一候选子列和共同提取下，\(\eta=\log(1+X)/(XL^2)\) 时 \(R_\eta(0)/X\) 的原上端沿列的上极限严格小于一，或在 \(L^2\eta\to\infty,\ \eta\le1/8\) 时，WF39 第二式左边除 \(XL^4\eta^2\) 后有趋零的原上端。该试验容许检验者不掌握任何标号，但需保留约定的整个一形式扇区。
* 上述检验若只针对某个无界子列，则只否定该子列。要普遍排除这一分支，需覆盖任何可能的同史无界子列。一个有限裸格或一批未量化尾误差的样本都不够。

**紧 \(U(1)\)。** 积圆没有球 Ricci 和非阿贝尔括号。WF7 的 \(F_i\) 全零，WF13 的混合块在 \(c_i=0\) 可以整个消失。沿一个固定轴给每根该向边常数速度的平坦一形式满足 \(d v=d_\rho^*v=0\)，因为该平移不改变任何面。它沿单边角圈的周期不为零，因而并非精确梯度。不能把全部一形式上出现的核算入 WF3。紧通量扇区和零模须单读。

**三色 Maxwell。** 单独在去谐和、去纵向的自由实高斯场比较，\(H_0\) 的单振子一次根为 \(\kappa^2=4\sin^2(\pi/N_x)\)，\(N_x=x/a\)。平移不变的非零动量配对二次式 \(|a_k|^2-E|a_k|^2\) 有根 \(2\kappa^2\)，可再对颜色和偏振求和。无谐和自由场的标量平移不变空间没有一次非零模，方盒第一根即为这个二次根。用环境边坐标先分出六面对角，再将型限制到横向梯度，给此精确梯度 \(\mathfrak d/\|b\|^2=6+\kappa^2\)，相对商 \(2\kappa^2/(6+\kappa^2)\)，由一次 Hermite 分量的导数费用 \(\kappa^2\) 得到。四边同为 \(Y\) 时 \(L^2\lambda\to8\pi^2\)，相对损失为 \(L^{-2}\) 阶。故仅证明扩散尺度的相对近抵消不能识别质量隙。固定 \(Y\) 时每个有限 \(x\) 先加细再拉长，\((Y/a)^2\lambda\to8\pi^2Y^2/x^2\to0\)。物理传递能量另为 \(aE=2\operatorname{arsinh}(\sin(\pi/N_x))\)，故单振子 \(YE\) 在方盒趋 \(2\pi\)，固定 \(Y\) 拉长 \(x\) 趋零，配对则各乘二。方盒结论不能当纵长盒单尺度 32。

**共形窗和固定短边。** 四维 Banks–Zaks 或热边界 \(\mathcal N=4\) 的非平凡共形表在固定形状可有有界热秩。此时无界 \(X\) 的输入已缺，尺度型辅助慢化也不排除这类表。含费米子作用没有在此使用 WF11。固定 \(Z=Z_c=1/T_c\) 的三维 Ising 型解禁闭临界属于另一几何，临界慢化不受四边同比放大步骤的控制。

本稿没有证明上述任一原上端在弱耦合历史上成立。还缺普通 S1 本身、热表其余分支及指定相的严格正隙。辅助生成元的第一根没有解释成物理转移能量。

## 9　独立复算和适用范围

从项目根运行

```text
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-forms162/check.py
```

只用 Python 3 标准库和 NumPy，固定种子 162，不联网、不读输入文件、不写盘。2026-12-17 实际通过 68,270 项比较。检查分为下列几部分。

1. **原格整数检验。** 在周期 6、8、14 上检查 972 个中心边布局、匹配点、共面重数和四色。以分母为五的单位四元数构造方环、矩形、折环、绕圈及其线性组合，按路径的不同位置各插入一次李导数，独立重建 WF6 和 Hessian。88 个有非零有向括号的实例按整数核对 WF21。WF13–16 另取 216 根有向旁路边，检验投影微分、中心和同组交叉的符号。WF41 直接把触及十九根边的 72 张面全部列出，得到
\[
    |df|^2=864/25,\qquad |\nabla^2 f|^2=5706/25,\qquad
    \operatorname{Hess}V[df,df]=-19968/125 .
\]
2. **球积分及次数界。** WF12、17 取二类 Chebyshev 角求积，数值检查条件分部及径向试量。WF11、16 的常数、WF27–32 的递推阈值、容斥和 WF35 的次数选择用整数或有理数检验。WF35d 的正求积逐个单项式对照解析 Haar 矩，最高总次数 22。没有用浮点采样判断极限中整个谱带的尾部。
3. **一个闭合 Wilson 方环。** 四根自由 \(SU(2)\) 边，只有一个面。令 \(c=\operatorname{Re}P,\ s=1-c^2\)，在规不变标量上测 \(U_1(c),\ldots,U_{12}(c)\)（二类 Chebyshev 多项式）。积 Haar 推到 \(c\) 的偶矩是 \(\binom{2m}{m}/[(m+1)4^m]\)，奇矩为零。设 \(p=f',q=f'',\ Lf=3cp-sq-\beta sp\)。则
\[
 \begin{split}
 |df|^2&=4sp^2,\qquad H_0 f=4Lf/\beta,\quad
 |dH_0 f|^2=64s[(Lf)']^2/\beta^2,\\
 |\nabla^2 f|^2&=16s^2q^2-32cspq+(24+24c^2)p^2,\qquad
 (Odf)_e=3c(df)_e .
 \end{split}
\]
这由 WF41 之前的单面块和 \(d_gc\) 搬到面首点后相同得到。若只留一根分量，外微分的平方为三份 \(s^2q^2-2cspq+(2+c^2)p^2\)。脚本分别用这些式子和加权散度平方计算同一矩阵。在 \(\beta=1/2,1,2,4\) 上，以 128 阶正权及精确有理矩对照 WF4–5，所见最大截断积分残差低于 \(6\cdot10^{-101}\)。另将 \(12\beta-1\) 阶正权与 128 阶正权的四对五阶矩阵作有理消元比较。浮点广义根对照 WF34、35e–i、37，并检出先投影再求残差所漏的一维正项。这一方环不具备四维六钉几何，不用它验证 WF9、11 的四维常数。
4. **线性对照。** 带质量小移位的旋度平方符号核对 WF38–39 的动量和谱窗计数，另按两种几何核对 Maxwell 的辅助根及物理频率。有权有限闭路只核查 WF2–3 的迹与排序。

这些复算覆盖代数、常数、有限模型与错误替换的反查。没有生成四维弱耦合生产历史或在其上测出 WF35i 的根。原证明链、旧稿、登记和发布均未改动。
