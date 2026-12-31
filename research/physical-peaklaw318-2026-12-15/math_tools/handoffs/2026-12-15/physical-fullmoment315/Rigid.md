# 用三个短边的方向同时约束原峰远频二阶矩

2026-12-30。条件证明。固定充分大的 \(m\)，取任意充分晚的 [A277.9](../physical-peakrelay277/README.md) 峰。时间是 \(x\)，空间是 \((Y,y,z)\)，记 \(s=(x,y,z)\)，\(o=(1,1,1)\)。用
\[
 Z(Y,s)=\sum_i e^{x\mu_i(Y,y,z)}=\sum_j e^{Y\lambda_j(s)},\qquad
 A(s)=\max_j\lambda_j(s),\quad a=A(o).
\]
\(T\) 为原峰长边，\(a\to 1/m\)，\(Ta=\log X+O_m(1)\)，\(Z(T,o)/X\to2\)，平台 \(h_n=X+O(1)\)。\(k_i\) 是长边真整数。沿 [#314 B1](../physical-farangle314/Angle.md) 先在 \(\log(2+h_n)\le T\) 上选固定截断率 \(b>0\)，再取 \(m\) 使 \(\sigma=2b-1/m>0\)。只对这一只峰，固定阈值 \(e^{bT}\) 不随辅助形状改变。记
\[
 M(Y,s)=\sum_i k_i^2 e^{x\mu_i},\qquad
 N(Y,s)=1+\sum_{|k_i|\ge e^{bT}}k_i^2e^{x\mu_i},\qquad
 r_T=N(T,o)/(XT^6).
\]
则 \(E_{p_1} k^2\le CT^3+C T^6 r_T\)。以下不要求角在实径以外有解析延拓。

## 一、一个联合必要条件

对任一达到 \(\limsup r_T=r>0\) 的列可取子列，在 \(u\in\mathbb R^3\) 的每个紧段有
\[
 H(u)=\lim_T [Z(T,o+u/T)-h_n]/X,\qquad
 H(0)=1,\qquad H(u)>0.
\]
收敛在局部连同各固定阶导数成立。记 \(\partial_1\) 只动热时间对应的第一个坐标。存在**同一个**向量 \(p=(p_1,p_2,p_2)\) 满足
\[
 \boxed{\quad p_1\le-\sigma,\qquad
  \pi^2 r e^{p\cdot u}\le
  \mathcal V_1 H(u):=\partial_1^2 H(u)
        -\frac{(\partial_1 H(u))^2}{H(u)}
       \quad(u\in\mathbb R^3).\quad}                               \tag{R1}
\]
与 [Tilt397 单轴剖面](Profile.md) 相比，这里可以在**不同旁观边**上排除同一条支撑指数，且指数的第一分量有来自真远频的严格负上端。不限下穿符号。若每个可能的 \(H\) 都不允许 R1，则 \(E_{p_1} k^2=o_m(T^6)\)。

例如当 \(H(u)=\sum_{j=1}^d c_j e^{v_j\cdot u}\)，\(c_j>0\)，向量互异时，R1 还要求
\[
 p\in\bigcap_{j=1}^d\operatorname{conv}\{v_i:i\ne j\}.
                                                                    \tag{R2}
\]
因此只要这些联合方向仿射无关，即使第一坐标有三种或四种取值，也有 \(o_m(T^6)\)。[有限层定量版](Power.md) 在可检验的分支上给
\(O_m(T^{6-1/d})\)；另有只看 \(O(\log T/T)\) 邻域的完整 \(O(T^3)\) 条件。单有有限个碰撞首根不蕴含这里的有限指数表示或定量分支。

## 二、三个短边同时移动的压缩

取 \(Y\asymp T\)，\(s\) 在 \(o\) 的一个固定小邻域。则
\[
             s\longmapsto \log N(Y,s)+C T|s-o|^2
                      \quad\text{为凸函数}.                       \tag{R3}
\]
在固定 \(s\) 上移动长边，\(\log N(Y,s)+C(Y-T)^2/T\) 在 \(T\) 的固定小相对邻域也凸。我们不需要把这两种凸性拼成四变量联合凸性。

证明取 \(n_0=2\lceil T\rceil\)，在有限模数 \(Q\) 的纵角色 \(\xi\) 行读
\(e^{x\mu_i/n_0}\)。先核对沿 \(s\) 任一实单位方向有 [#313 N1](../physical-plateau313/Operator.md) 的共同小盘。第 \(l\) 个幂和用热时间 \(lx/n_0\) 的普通有理缝角 \(j/Q\) 作有限 Fourier 投影，每次只插缝一次。只复化 \(x\) 时模由无缝实热迹上控。只复化 \(y\) 或 \(z\) 时，该旁观轴作热时间，倾斜的 \(x,Y\) 两柱都在空间，故模由实部的正热迹上控，再沿 \(x\) 去缝。每种上端都可取
\[
                 C_{n,T,n_0}\exp(C T l/n_0).
\]
事实上稍宽实盒上 \(x\) 轴首指数为 \(O(T)\)，可先在固定盒内的最短 \(x/n_0\) 支付热迹，再延长。前置常数可大，指数率与模数及 \(n_0\) 无关。由 [#313 Disk 第 1.3 节](../physical-plateau313/Disk.md) 的同一论证，三变量 Chebyshev 系数另有因子 \(C\rho^{-\max(i,j,k)}\)，\(\rho>1\) 固定；在稍小椭圆乘积上求和即得共同复盒。限制到任一直线即够。

如 [#313 U3](../physical-plateau313/Return.md) 和 [Tilt397 P2](Tilt.md)，实底阶乘上端和复盒几何上端保证各行列式在辅助变量上整。总行的增长率给出共同无零小圆；各角色行列式乘积等于总行，故除以共同有界倍率后均可用 N1。实径算子正、紧，模和一、二阶导数统一有界。按
\[
       |\xi|_Q^2\,\mathbf1_{|\xi|_Q\ge e^{bT}}
\]
复制相应行，\(|\xi|_Q\) 为最小绝对代表，再直和一份常数一。直和不增大各块算子范数上端。在实点第 \(n_0\) 次迹为 \(N_Q\ge1\)，半时迹由 [#310 A1](../physical-longangle310/Axis.md) 至多 \(e^{CT}\)。N4 的 Jensen 证明给 \(\log N_Q\) 实线段上的共同二次下支撑，误差 \(CT|\Delta s|^2\)。逐次整除的模数使每个整数的复制权单调趋于所需权；放开 \(Q\) 证明 R3。长边版直接用 U3 的一变量证明，保留同一复制权，在参数 \(Y/T\) 上使用 N4，折回实长度即得。变动的 \(y,z\) 作为固定正紧旁观边不改变长边证明。这里不要求不同方向共享同一个解析算子。

## 三、只用一次未变短边的左端

固定 \(B>0\)，令 \(Y_*=T+B\log T\)。写
\[
 D_T(Y,u)=\frac{e^{-a(Y-T)}}{XT^6}N(Y,o+u/T),\qquad
 H_T(Y,u)=\frac{e^{-a(Y-T)}}X Z(Y,o+u/T).
\]
在 \(Y_-=\lfloor T-\sqrt T\rfloor\)，[Tilt397 P4](Tilt.md) 给 \(D_T(Y_-,0)\le C_m\)（\(N\le1+M\)）。此处用的是 [#313 E1](../physical-plateau313/Exponential.md) 的原旁观边 \((1,1)\)。R3 的长边版给
\[
 r_T\le(1+o(1))C_m^{\epsilon_T}D_T(Y_*,0)^{1-\epsilon_T},
 \qquad
 \epsilon_T=(Y_*-T)/(Y_*-Y_-)=O_{m,B}(\log T/\sqrt T).            \tag{R4}
\]
二次费用是 \(O((T-Y_-)(Y_*-T)/T)=o(1)\)。不曾把 E1 的平台传给变化后的旁观边。

对 \(|u|\le C_*\log T\)，置 \(x=1+u_1/T\)，取 \(Y\) 为 \(Y_*\) 两侧最近的 \(jx\)，\(j\) 正整数。若恰好重合，只取该点。由 [Tilt397 G2](Profile.md)、[#314 B7](../physical-farangle314/Angle.md) 和 [修订 C1](../physical-farangle314/Cut.md) 的真实两向反射，有
\[
 \pi^2 D_T(Y,u)\le (1+C\log T/T)\mathcal V_1 H_T(Y,u)
                              + C T^{-3} H_T(Y,u).                \tag{R5}
\]
导数在固定 \(Y\) 上取，不对选整函数求导。确实令 \(L=\log Z\)。G2 对 \(M\) 的上端为
\[
 \frac{2\pi^2 M}{j^4 Z}
 \le 2x^2 L_{xx}-\frac{2x^2}{j}L_{xY}
        +\frac{x^2}{2j^2}L_{YY}
        +\frac{xL_x+Y L_Y}{j^2}+C/T .
\]
几何换元只动 \(Y,x\)，证明中两旁观边可在预定正紧段。用 \(|L_x|\le CT,\ |L_Y|+L_{YY}\le C\)。混合项可用
\[
                 |L_{xY}|\le C(1+\sqrt{L_{xx}}).                 \tag{R6}
\]
沿 [#314 B8 的实支比较](../physical-farangle314/Angle.md)，\(|\partial_Y\mu_i|\le C(1+|\mu_i|/T)\)。半时迹给 \(E\mu^2\le C T^2\)，故 \(\partial_Y L_x=E\partial_Y\mu+x\operatorname{Cov}(\mu,\partial_Y\mu)\) 由 Cauchy 即得 R6。有限窗先在几乎处处可导的实支上计算，半时尾可积，积分后用普通两轴迹混合导数的连续性。于是 \(|L_{xY}|/j\le C(1+L_{xx})/T\)。用 \(\mathcal V_1 H_T=H_T L_{xx}/T^2\)、\(j/T=1+O(\log T/T)\)，即得 R5，常数根一由 \(Z\ge1\) 吸收。最后在两邻长边用 R3 插入 \(Y_*\)，乘数仅 \(e^{O(1/T)}\)。以下凡用 R5 的右端上界，取这两处的较大者即可。

## 四、支撑指数的存在及符号

在 \(u\) 的固定紧集，短立方的 \(A(s)\) 一致局部 Lipschitz，由双向普通热迹的凸割线即得。按 [Tilt397 F2](Folds.md) 的有限根截断，\(\lambda_j(s)\ge 1/(2m)\) 的根数一致有界。删去它们后的 \(Z(Y,s)-h_n\)，在 \(Y=1\) 的值及一阶导一致有界，二阶导至多 \(Ce^{(Y-1)/(2m)}\)，由 [A277.2](../physical-peakrelay277/README.md) 得出。故保留部分之外只付指数小的归一误差。在 \(Y=T+O(\log T)\)，保留部分中
\[
 e^{T(\lambda_j-a)}[e^{(Y-T)(\lambda_j-a)}-1]=O_{m,u}(\log T/T)
\]
一致成立，用 \(\lambda_j-a\le C_u/T\) 与 \(\sup_{v\ge0} v e^{-Tv/2}=O(1/T)\)。在 \(Y=Y_*+O(1)\) 上平台项趋零。于是 \(H_T(Y,u)\) 和中心去平台函数有相同局部极限。两个函数都在固定实盒局部有界，逐个短轴复化时用普通正谱在实部处的上端，再作三变量 Chebyshev 展开，获得共同复邻域上的正规族。取子列并对角取尽即有前述带导数收敛。首根下端与 Lipschitz 界给 \(H>0\)。由 R5，
\[
             \limsup_T \pi^2 D_T(Y_*,u)\le\mathcal V_1 H(u).
                                                                    \tag{R7}
\]

R3 使 \(f_T(u)=\log D_T(Y_*,u)+C|u|^2/T\) 为凸函数。取原点的一条支撑向量 \(p_T\)，与交换后两坐标者取均值。R4 和 \(r>0\) 给 \(\liminf D_T(Y_*,0)\ge r\)，R7 在 \(\pm e_i\) 给出 \(p_T\) 的有界性。取子列 \(p_T\to p\)，在任意固定 \(u\) 上使用支撑不等式再用 R7，得到 R1 的第二条。

第一条保留了频率阈值。对 \(0\le h\le C_*\log T\)，\(Y=Y_*\)，在同一空间以时间一的 C5 和时间二的 [Frequency398 F1 全谱版](All.md) 作 Hölder，权为 \(1-h/T,h/T\)。最后一项把两次纵整数幂在阈值上换成 \(e^{-2bT}\)。得
\[
 N(Y,o+h e_1/T)-1
 \le (C Y^6 Z(Y,o))^{1-h/T}
      (C Y^{10}e^{-2bT}Z(2Y,o))^{h/T}.
\]
由 \(Z(2Y,o)\le e^{Ya}Z(Y,o)\) 和 \(Z(Y,o)\le C_m e^{aY}\)，
\[
      D_T(Y_*,h e_1)\le C_m e^{-(\sigma-o(1)) h}.                \tag{R8}
\]
常数一在此段指数可忽略。先固定 \(h\) 令 \(T\to\infty\)，再令 \(h\to\infty\)，支撑不等式给 \(p_1\le-\sigma\)。

最后若 \(H\) 是上述有限指数和，则
\[
 \mathcal V_1 H(u)=
 \frac{\sum_{i<j} c_i c_j(v_{i1}-v_{j1})^2
                e^{(v_i+v_j)\cdot u}}{H(u)}.
\]
固定任一 \(j\)，令 \(u=t w\)，\(t\to+\infty\)。每一对中至少一个下标异于 \(j\)，另一因子可由分母支付。因此 \(p\cdot w\le\max_{i\ne j}v_i\cdot w\) 对每个 \(w\) 成立，分离即得 R2。仿射无关时，落在每个删点凸包要求所有重心坐标都是零，矛盾。单项时方差恒为零。

## 五、范围

沿上述同一个四维各向同性基本表示纯 \(SU(2)\) Wilson 历史、#107 的 \(X_nJ_n=O(1)\) 和短时输入。正边概率 Haar，反边取逆，正面一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr} U_p/2)]\)。真实时间键、完整 Gauss 迹、平移整数、通量、指定支撑相和各行实际四体积的共同减法全部保留。原格先选有限物理菜单、共同分母、相容偶步和谱窗，沿原提取加细扩盒。辅助谱、复参数、有限群取尽和长边极限均在所得同一实表上使用。先固定充分大的 \(m\) 取晚峰，末了才可对角增大 \(m\)。

R1–8 保留 [#314 G1](../physical-farangle314/Grid.md) 的远端限制，未证明所有速度上指数率无界，也没有证明一般完整 \(O(T^3)\)。没有把任意非负大块的多层折返当成已证输入。紧致 \(U(1)\) 保留平坦角和通量，三色 Maxwell 的 \(2\pi/T\) 低模仍允许。同比热迹有界的 Banks–Zaks 或热边界 \(\mathcal N=4\) 缺少峰发散前件，含物质的切口正性需另核。三维 Ising 固定临界厚度路径没有三短边同史正紧的伸缩。未验证普通 S1、排除 A277.4 或证明单尺度 32、指定相共同正隙。
