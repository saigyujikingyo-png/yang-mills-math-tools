# 三根短轴在同一冷端接触时的重数和斜率

2026-12-31。沿 [#302 Cone](../physical-peakturn302/Cone.md)、[#319 Selection](../physical-coldgap319/Selection.md)、[Spectrum](../physical-coldgap319/Spectrum.md) 与 [Endpoint](../physical-coldgap319/Endpoint.md) 的同史条件。保留四维各向同性基本表示 \(SU(2)\) Wilson 原史、全 Gauss 迹、真平移、全部整数重数及每行实际四体积的同一减法。先对固定有限物理菜单按同一提取相容整步加细、扩盒。取末次下穿，固定充分大的 \(m\) 后升层，\(T=m\log h+o(1)\)，\(a\to a_*=1/m>0\)。本页取
\[
 a=P(\infty,1,1,1),\quad b=P(\infty,\infty,1,1),\quad
 p=P(\infty,\infty,\infty,1),\qquad
 T(a-b)\to D_1,\quad T(a-p)\to D_2<\infty .
\]
各极限均可沿同一子列。以下先给普通谱结论。任意角的正性另见 [Sign](Sign.md)，它还用 [#320 的实切口](../physical-subarc320/Subarc.md)，无须 \(D_2<\infty\)。

## 1　结论

记 \(r\) 为立方普通有效首簇重数，\(d\) 为 [Spectrum (4)](../physical-coldgap319/Spectrum.md) 的有限真能份数，\(k\) 为两根短边都固定放长到 \(>1\) 时仍保持 \(1/T\) 间隔的份数。下文证明 \(k\) 与这两根边具体放长到哪里无关。设 \(J\) 为 [#318 Energy (21)](../physical-peaklaw318/Energy.md) 的一根短轴导数矩阵，\(n\) 为特征值 \(a_*\) 的重数。记 \(j\) 为同时等量移动两轴时最大斜率 \(2a_*\) 的重数。则
\[
 \boxed{\quad
  1\le k\le j,\qquad 2k\le d\le n,\qquad
  2j\le n,\qquad
  \#\{s\in\operatorname{spec}J:s\le-3a_*\}\ge j,\qquad
  r\ge n+j\ge3j .
 \quad}                                                       \tag{C1}
\]
特别地，\(\dim\ker J\le r-n-j\)，此结论在没有三根轴共用的厄米矩阵时也成立。若有共用的三个矩阵，\(j\) 正是任意两块最大斜率子空间的交维数。第 4 节另给它们在一个正定内积下的正交性。

左侧冷端位置满足
\[
 \liminf zP(\infty,\infty,\infty,z)\ \ge
       a_* \max\{1/z,4-3z\}\qquad(0<z<1).                      \tag{C2}
\]
因而 \(A_*(z)=\lim zP(\infty,z,1,1)\) 亦有此下端，在 \(1/3<z<1\) 严格加强了由 P3 和 \(p_*=a_*\) 直接给出的 \(a_*/z\)。第 5 节给同段略小立方的冷峰位置。[Offset](Offset.md) 给短时真能律的偏置检验。

## 2　普通首簇的三种几何

写
\[
 \widehat v=1+v/T,\quad
 A_n(x,y,z)=xyzP(\infty,x,y,z),\quad
 B_n(y,z)=yzP(\infty,\infty,y,z),\quad
 C_n(z)=zP(\infty,\infty,\infty,z).
\]
用 \(\lambda_i(x,y,z)\) 表示以长边作时间的普通热指数，降序计重。对固定 \(x,y>1\) 及任意实偏置 \(u,v,w\)，定义有限部分的极限多重集
\[
 \begin{aligned}
 L_0(u,v,w)&=\{\lim_n T[\lambda_i(\widehat u,\widehat v,\widehat w)-a]\}_{i,\mathrm{fin}},\\
 L_1(v,w)&=\{\lim_n T[\lambda_i(x,\widehat v,\widehat w)/x-a]\}_{i,\mathrm{fin}},\\
 L_2(w)&=\{\lim_n T[\lambda_i(x,y,\widehat w)/(xy)-a]\}_{i,\mathrm{fin}}.
 \end{aligned}                                                   \tag{C3}
\]
这里下标 \(i,\mathrm{fin}\) 表示对每一固定序号取层极限，去掉趋负无穷的序号。三组份数依次为 \(r,d,k\)。每组的实偏置可在内紧集上移动。令 \(f_l=\max L_l\)，
\(G_l=\sum_{\lambda\in L_l}e^{\tau\lambda}\)，其中 \(\tau>0\) 固定。后两组与 \(x,y\) 的具体取值无关，且
\[
 \begin{aligned}
 f_1(v,w)&=\lim T[B_n(\widehat v,\widehat w)-a],\\
 f_2(w)&=\lim T[C_n(\widehat w)-a],\\
 G_0(u,v,w)&\ \ge e^{\tau a_*u}G_1(v,w)
               \ \ge e^{\tau a_*(u+v)}G_2(w).                    \tag{C4}
 \end{aligned}
\]
特别 \(f_1(0,0)=-D_1,\ f_2(0)=-D_2\)。\(L_1(0,0)\) 正是 \(\{-D_1-u_i\}_{i\le d}\)，\(u_i\) 为 Spectrum (4) 的真能系数。

**提取。** 由紧盒上端和逐轴凸性，\(A_n\) 局部一致 Lipschitz。\(B_n,C_n\) 在剩余实轴上有同样性质。具体地固定 \(z\)，\(B_n(y,z)=\lim_{s\to\infty}A_n(s,y,z)/s\)，而 \(C_n(z)=\lim_{t\to\infty} B_n(t,z)/t\)。极限保逐轴凸性，正紧段上一致界来自压强单调和 \(A_n\)。[R2](../../2026-12-12/physical-thermal85/ROOTS.md) 在固定正紧盒给靠近首值的各有序根一致 Lipschitz。故可在每一行取一组固定的放长边，先对零偏置按序提取，再用偏置有理网和 Lipschitz 得全部实偏置同时收敛，有限份数不随偏置改变。A277.2 保证每组候选根数有界。由单调性及 \(T(a-p)=O(1)\)，第二、三行的首值均保留。

**放开一根。** 固定 \(\widehat v,\widehat w\) 为两旁观边，它们可逐层移动。起点 \(A_n(1,\widehat v,\widehat w)-B_n(\widehat v,\widehat w)=O(1/T)\)，\(B_n\to a_*>0\)。[Spectrum (1)–(11)](../physical-coldgap319/Spectrum.md) 的证明逐字适用。两轴互换保持旁观边，紧盒常数统一，P3 的线性系数改为 \(B_n(\widehat v,\widehat w)\)，时间尺度 \(R=T\)。所以 \(T[\lambda_i(x,\widehat v,\widehat w)-xB_n]/x\) 的有限多重集与 \(x>1\) 无关，最大值零。任何新取子列在预选 \(x\) 上已固定全部有限极限，故所有 \(x>1\) 得同一组。得 (C4) 第一式。

**再放开一根。** 固定 \(y>1\) 和移动的 \(\widehat w\)，以 \(x\) 为被放长边同理。压强差在起点至多 \(O(1/T)\)，因为归一后夹在 \(P(\infty,1,1,\widehat w)\) 和 \(P(\infty,\infty,\infty,\widehat w)\) 之间。先固定 \(x\) 改 \(y\)，再固定 \(y\) 改 \(x\)，故第三行与两者均无关。其最大值是
\[
             \lim T[B_n(y,\widehat w)/y-a].
\]
由 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，
\[
 0\le B_n(y,\widehat w)/y-C_n(\widehat w)
       \le [B_n(1,\widehat w)-C_n(\widehat w)]/y^2
       \le C_w/(Ty^2).
\]
最后送固定 \(y\to\infty\)，得到 (C4) 第二式。以上结论均可沿任一候选坏列再取列证明，所选常数只在指定正紧段使用。

**真实下端。** 在首行以长时间 \(Y=\tau T\) 读迹，减 \(h\) 并除 \(e^{aY}\) 得 \(G_0\)。沿 \(\widehat u\) 读真谱，有限真能根由第一步放开的 Spectrum (4) 给出，按 \(e^{aY}\) 归一后恰贡献 \(e^{\tau a_*u}G_1(v,w)\)。这些根的热指数为 \(a_*Y+o(Y)\)，与固定中心窗不相交。由 [#319 Sign S4](../physical-coldgap319/Sign.md) 删同一全零窗，误差 \(o(e^{aY})\)，其余正权给第一重不等式。对第二行固定 \(x>1\)，以长时间 \(Y/x\) 同样读迹，沿 \(\widehat v\) 读真谱，系数 \(B_n(x,\widehat w)\sim xa_*\)。时间改为 \(Y/x\) 正好消去 \(x\)，得第二重不等式。这里只调用 S4 的正紧截面形式，无需该文额外的负斜率假设。放长后的有限真能副本按 #103 POWER 给真三整数全零。不能从这两重迹序推出逐份序。

## 3　任意直线的厄米表示足以控制交维数

每一 \(L_l\) 沿任意实仿射直线都有同维数厄米铅笔 \(H+tB\) 表示。用 [Cone §3 C8](../physical-peakturn302/Cone.md) 的首簇证明，基点分别是 (C3) 中的三类形状，固定放长的边保持原值。各自首值趋 \(a_*,xa_*,xya_*\) 为正，用相应正值取隔离圆即可。步长用 \(1/T\)，从 \(T\lambda_i\) 减 \(Ta\) 或先除固定放长边再减 \(Ta\)。被剔除块在此尺度趋负无穷，Schur 补和一次展开给出整条直线的谱。每条线可以另取子列，(C3) 所固定的有序根不变。谱不只给迹，对所有实倍数同时成立。

引入每个方向的亏量谱
\[
 \mathcal D_l(v)=
   a_*(\textstyle\sum v_i)-\lim_{s\to+\infty}s^{-1}L_l(sv).
                                                                  \tag{C5}
\]
多重集按升序读。极限由过原点的铅笔取得。由逐轴单调，\(v\ge0\) 时每个亏量都非负。对 \(L_0\)，[Cone C7](../physical-peakturn302/Cone.md) 给 \(f_0(s,s,s)\le -a_*s+O_m(1)\) 于 \(s\ge0\)，因为原文偏置单位是 \(1/\log h\)，\(T/\log h\to m\)。由 (C4) 取 \(\tau\to\infty\)，
\[
      f_1(s,s)\le f_0(s,s,s)-a_*s,\qquad
      f_2(s)\le f_1(s,s)-a_*s .
\]
故三种几何都有
\[
             \min\mathcal D_l({\bf1})\ \ge\ 4a_* .              \tag{C6}
\]

以下解释为何还可沿亏量谱的任意仿射直线用一对厄米矩阵。在 \(L_l(Rv+tRb)\) 的线性表示中除 \(R\)，扣相应线性项并改号。令 \(R\to\infty\)，在 \(t=0,1\) 两点的谱有界故两只矩阵有界，取子列在所有 \(t\) 得 \(\mathcal D_l(v+tb)\) 的厄米表示。齐次性还给过原点的任意二维实平面一对共用矩阵。这个论证没有假设三个方向共用矩阵。

对 \(G_0(s,0,0)\) 除 \(e^{\tau a_*s}\) 送 \(s\to+\infty\)，由 (C4) 和过原点的铅笔，最大斜率上的压缩指数和至少为 \(G_1(0,0)\)。再送 \(\tau\downarrow0\)，得 \(n\ge d\)。对 \(G_0(s,s,0)\) 同做，得到 \(j\ge k\)。对 \(G_1(s,0)\) 同做，记 \(\mathcal D_1(e_1)\) 中的零重数为 \(n_1\)，得到 \(n_1\ge k\)。每步先取层极限，再取实偏置无穷，最后取小倍长。任一条线的端点压缩由 \(H+tB\) 在 \(B\) 的顶块上作 Schur 补得到。

**两根偏置。** 在 \(\mathcal D_1\) 的二维平面取共用矩阵 \(D,E\)。它们半正定，各有 \(n_1\) 维核，且 \(D+E\succeq 4a_*I\)。两核交为零，故 \(d\ge2n_1\ge2k\)。每一块都有至少 \(n_1\) 个特征值不小于 \(4a_*\)，这是在另一块的核上用极小极大定理。

**三根偏置。** 对 \(\mathcal D_0\) 在 \(e_1+e_2,e_3\) 张成的二维平面同做，得 \(\mathcal D_0(e_3)\) 至少 \(j\) 个值不小于 \(4a_*\)。于是 \(J\) 至少有 \(j\) 个特征值不大于 \(-3a_*\)。还需 \(n\ge2j\)。对每个 \(R\ge1\) 在下列直线上取铅笔
\[
       \mathcal D_0(Re_1+(1-t)e_2+t e_3)=\operatorname{spec}(A_R+t B_R).
\]
当 \(t=0,1\)，核各有 \(j\) 维，因为在相应二维平面上，两个正权半正定矩阵的和之核与权重无关。当 \(t=1/2\)，全部特征值至少 \(2a_*\)，用 \((1,1,1),e_1\) 张成的平面及 (C6)。且 \(\|B_R\|\) 一致有界，因为 \(t\to+\infty\) 除以 \(t\) 的谱为 \(\mathcal D_0(e_3-e_2)\)。此处 (C5) 的极限局部一致 Lipschitz，直接由 R2 得到。

令 \(R\to\infty\)。在 \(e_1,e_2\) 的平面上，\(A_R\) 的前 \(n\) 根有界，余根趋正无穷。取 \(A_R\) 本征基，提取前 \(n\) 个对角元以及 \(B_R\) 的极限。在前 \(n\) 维用 Schur 补，\(t=0,1/2,1\) 的有界根分别趋于同一压缩铅笔的谱。它在两端各至少有 \(j\) 维核，中点正定，故端点两核交为零，\(n\ge2j\)。得 (C1)。

还可得 \(n_1\le j\)。在 (C4) 取 \(u=v=s>0,\ w=0\)，两端除 \(e^{2\tau a_*s}\) 后先送 \(s\to\infty\)，得到两轴顶块的压缩迹至少为 \(L_1\) 中首轴顶块的压缩迹。再送 \(\tau\downarrow0\) 即可。因此
\[
             1\le k\le n_1\le \min(j,\lfloor d/2\rfloor).
\]

### 不需要共用三轴矩阵的行列式

令 \(F(v)\) 为 \(\mathcal D_0(v)\) 全部 \(r\) 个数的乘积。它是 \(r\) 次齐次多项式。在每条实仿射直线上它是一对厄米矩阵的行列式，次数至多 \(r\)。按三坐标分别在 \(r+1\) 个节点插值即得多元多项式，沿过原点直线的齐次性给出总次数。且
\[
 F(v)=(v_1v_2v_3)^j H(v),\quad
 F(\mathbf1)>0,\quad
 \min_i v_i\le \rho\le\max_i v_i
 \quad\text{对 }H(v-\rho\mathbf1)=0\text{ 的每个复根 }\rho.       \tag{C6a}
\]
具体地，\(v_1,v_2>0,\ v_3=0\) 时亏量有 \(j\) 个零。在 \((v_1,v_2,0), e_3\) 张成的平面取矩阵 \(A,B\)。由两轴与第三轴的正性以及 (C6)，
\(A+B\succeq4a_*\min(v_1,v_2,1)I\)。后者对任意正向量 \(v\) 都成立，在 \(v-\min_i v_i\mathbf1,\mathbf1\) 张成平面相加即可。于是 \(\det(A+sB)\) 在 \(s=0\) 恰有 \(j\) 阶零，首非零项系数是 \(A\) 在核的正交补上行列式和 \(B\) 在核上压缩行列式的乘积。对 \(v_1,v_2\) 用多项式恒等式得 \(v_3^j\) 整除，轮换即得三因子。固定实 \(v\)，在 \(v,\mathbf1\) 的平面写 \(F(v-\rho\mathbf1)=\det(C-\rho S)\)，\(S\succeq4a_*I\)，且 \(\min v_i\,S\preceq C\preceq\max v_i\, S\)。故各根为实数并满足 (C6a)。

当 \(r=3j\)，任意方向的上述广义特征值就是 \(v_1,v_2,v_3\) 各 \(j\) 份。这个结果只识别行列式的一维根，未宣称原三轴普通谱逐项为线性函数。由 \(F(e_1+s\mathbf1)\) 在零点的阶数也能独立恢复 \(n\ge 2j\)。

## 4　若有同一组三轴矩阵

设普通极限恰有共用表示 \(L_0(v)=\operatorname{spec}(-\Gamma+\sum_i v_iJ_i)\)，不要求 \([J_i,J_j]=0\)。记
\[
 D_i=a_*I-J_i,\quad S=D_1+D_2+D_3,\quad
 U_i=\bigcap_{l\ne i}\ker D_l .
\]
本节 \(D_i\) 表矩阵。\(D_i\succeq0\)，\(S\succeq4a_*I\)，\(\dim U_i=j\)（右边为 (C1) 的重数）。若 \(u\in U_i,\ v\in U_l,\ i\ne l\)，则 \(u^*Sv=0\)，因为三项中每项至少有一端被消去。因此三块在 \(S\) 给定的正定内积下两两正交。等价地，
\[
 E_i=S^{-1/2}D_iS^{-1/2},\qquad E_i\succeq0,\quad\sum_i E_i=I .
\]
\(S^{1/2}U_i\) 上 \(E_i=I\)，其余两个 \(E_l=0\)。这些是三个 \(E_i\) 的共同约化子空间。特别
\[
 \det\bigl(\textstyle\sum_i v_iD_i\bigr)=
       \det S\,(v_1v_2v_3)^j\det\bigl(\textstyle\sum_i v_iE_i|_W\bigr),
 \qquad W=\bigl(\bigoplus_i S^{1/2}U_i\bigr)^\perp.              \tag{C7}
\]
当 \(r=3j\) 时余因子为一。此合同变换未对角化 \(J_i\) 的原厄米内积，也没有将 \(\Gamma\) 与这些子空间配对。

例如取三维中对角二、非对角一的正矩阵 \(V\)，以第 \(i\) 列 \(v_i\) 令 \(D_i=4a_*v_iv_i^t\)。\(S=4a_* V^2\succeq4a_*I\)。三个矩阵不交换，各有二维核，每对核交一维，三核无公共方向。在这个例子中，三层普通铅笔也可同时满足 (C4)。令 \(\Gamma=0\)，\(J_i=a_*I-D_i\)，取 \(L_0\) 为 \(\sum_i u_iJ_i\) 的谱。取 \(L_1(v,w)\) 为 \(vJ_2+wJ_3\) 在 \(\ker D_1\) 上的压缩谱，再取 \(L_2(w)\) 为 \(wJ_3\) 在 \(U_3\) 上的压缩谱。因压缩时删去的方向在该子空间只给标量，逐次用厄米矩阵压缩的特征值交错得 (C4) 两重迹序。维数 \(r=3,d=n=2,k=n_1=j=1\)，下穿的对角斜率上端也是 \(-a_*\)。这个例子表明三层普通铅笔的迹序仍容许不交换。

若另取共享对角基的斜率向量 \((-3a_*,a_*,a_*)\) 的三种置换，能在交换情形达到三维交维数与 (C6) 的等号。这些例子均无原格实现的断言。

## 5　向左展开和相邻峰

\(L_2(w)\) 在整条实轴是一只厄米铅笔。由 (C6)，其斜率矩阵至多 \(-3a_*I\)。故对任意 \(w_2>w_1\)，
\[
             f_2(w_2)-f_2(w_1)\le-3a_*(w_2-w_1).                 \tag{C8}
\]
固定 \(w>0\)，对凸函数 \(C_n(z)\) 用从 \(1\) 到 \(1+w/T\) 的割线向左延长。由 (C4) 和 (C8)，在每个固定 \(0<z<1\) 有
\(\liminf C_n(z)\ge a_*+3a_*(1-z)\)。再用 P3 给出的 \(C_n(z)\ge p/z\)，得 (C2)。因此 [#319 Cold §1](../physical-coldgap319/Cold.md) 的左峰若存在，有 \(v_-(c)\ge1-(c/a_*-1)/3\)。

沿 [#319 Cold §3](../physical-coldgap319/Cold.md) 的同段选法。两次末下穿参数 \(m'<m\)，用较大立方为单位，较小边 \(s_n\to s\in(0,1)\)，长时间预算为 \(H/(c s_n^2)\) 及 \(H/c\)，\(c>1/(m's^4)\)。记各自右峰位置为 \(v_{s,+},v_{1,+}\)，仍用同一长度单位。较大立方的接触给 \(v_{1,+}=c/a_*\)。较小立方满足
\[
   \liminf P(\infty,\infty,s_n,s_n)
     \ge \liminf C_n(s_n)/s_n
     \ge a_* \max\{s^{-2},4/s-3\}.
\]
故
\[
     \boxed{\qquad
       \frac{v_{s,+}}{v_{1,+}}\ \le
                \min\{s^2,s/(4-3s)\} .\qquad}                  \tag{C9}
\]
若较小立方也有同类接触，直接用单位换元得上述比值恰为 \(m's^4/m\)。这里不假设所有邻峰对的尺度比不退化。

## 6　范围

(C4) 在所有短轴偏置上同时取极限。给定一只紧表之后，\(G_1\) 的有限真能只能进入第一根轴的最大斜率原子，\(G_2\) 进一步给两轴最大斜率原子的下端。不能据此识别同一个物理状态在不同切口上的标签。特别 [#277 A277.15](../physical-peakrelay277/README.md) 的长圆片号还涉及本征向量和真实核，(C7) 的合同变换没有给这些号在换轴之后的接续。本页未排除堆积或证明指定相正隙。
