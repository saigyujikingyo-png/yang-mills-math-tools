# 全部原单边与扩散的共同低窗，含显式常数

沿用原 Wilson 作用 \(S_{\rm W}\)，不含 \(\beta\)。群取十月指定的紧矩阵群，在 Lie 代数上用真实酉表示的归一实 Hilbert–Schmidt 内积。设 \(B_{\rm eo}=2I-R_e-R_o\) 为 [RUN](RUN.md) 第一种完整奇偶更新，\(B_{\rm loc}=2I-Q_e-Q_o\) 为同页的局部更新。各原边速率一的热浴及同一原概率下的正扩散记为
\[
      B_1=\sum_f (I-R_{\{f\}}),\qquad
      A=-\beta^{-1}\Delta+\nabla S_{\rm W}\cdot\nabla .
\]
\(R_{\{f\}}\) 给定其余全部原边后重抽 \(f\)。所有原时间边、所有物理空间边均参与。周期每轴至少四，特别每正面只含四根不同原边。下面不要求基本 \(SU(2)\)。

## 1　一个分组及其跨组矩阵

对边按其**起点**所在时间片的奇偶分两组，包括时间边。令 \(R^{\rm grp}_i\) 是整组 \(i\) 重抽的条件投影，\(B_{\rm grp}=\sum_{i=0,1}(I-R^{\rm grp}_i)\)。因固定组 \(1-i\) 的全部边比只固定该奇偶的空间片更细，
\[
                         B_{\rm grp}\preceq B_{\rm eo}.           \tag{801}
\]
对原空间边 \(f\)，跨组共面邻边仅来自其上下两个时间面。起点同片的时间面只在对侧有一根跨组空间边，前一个时间面则有一根跨组空间边及两根跨组时间边。对原时间边，周围六个时间面每个恰含一根跨组空间边。计数矩阵及其正特征值为
\[
     M=\begin{pmatrix}2&2\\6&0\end{pmatrix},\qquad
     \Lambda_*=1+\sqrt{13},\qquad
     w=(1,(\sqrt{13}-1)/2)^{\mathsf T},\qquad
                     Mw=\Lambda_* w .                            \tag{802}
\]
对任意非负边表 \(u_f\)，若 \(\sim_\times\) 表跨组共面的无序对，以 (802) 的两种权按边方向取值，则
\[
         2\sum_{f\sim_\times h} u_f u_h
                      \le\Lambda_*\sum_f u_f^2 .
\]
逐对用 \(2u_fu_h\le (w_h/w_f)u_f^2+(w_f/w_h)u_h^2\) 即得。每对不同原边至多共一个原面。

## 2　两种生成元的相同算子序

任取 \(X=B_1\) 或 \(A\)，令 \(X_i\) 是限于第 \(i\) 组的生成元。则 \(X=X_0+X_1\)，\(R^{\rm grp}_i X_i=0\)。对 \(B_1\) 来自条件期望塔，对 \(A\) 来自固定其余边的 Haar 分部积分。对算子核内的 \(v\)，
\[
             \sum_{i=0,1}\|X_i v\|^2
                        \le \|Xv\|^2+\Lambda_*\langle v,Xv\rangle .
                                                                    \tag{803}
\]
单边热浴时写 \(D_f=I-R_{\{f\}}\)。对不共面的两根不同边，给其余全部边后两条条件律独立，\(D_f,D_h\) 对易，所以
\(\operatorname{Re}\langle D_fv,D_hv\rangle=\|D_fD_hv\|^2\ge0\)。
其余跨组交叉项按 \(u_f=\|D_fv\|\) 用 (802)，且
\(\sum_f u_f^2=\langle v,B_1v\rangle\)，得到 (803)。

扩散时先对光滑 \(v\)，对两根不同边 \(f,h\) 取左不变的标准正交导数标架。不同边的导数彼此交换。以 \(A_f\) 表对应单边的加权正 Laplace 算子，有
\[
 \operatorname{Re}\langle A_fv,A_hv\rangle
   =\beta^{-2}E\|\nabla_h\nabla_f v\|^2
     +\beta^{-1}\operatorname{Re}E
       \langle\nabla_f v,(\nabla_f\nabla_h S_{\rm W})\nabla_h v\rangle .
                                                                    \tag{804}
\]
先按 \(f\) 分部积分，再把 \(\nabla_f\) 与 \(A_h\) 交换。唯一未交换项是 \(h\) 方向漂移的 \(f\) 导数，得到第二项，余下的 \(A_h\) 再分部积分得到第一项。故无同边 Ricci 常数。若 \(f,h\) 不共面，混合 Hessian 为零。若共一面，取单位速度 \(\xi,\eta\)，该项是面迹中在各自位置插入一次速度矩阵并取归一实迹，反向边只改符号和乘法侧。其余矩阵全酉，故由 Hilbert–Schmidt Cauchy，绝对值至多 \(\|\xi\|\|\eta\|\)。这个估计在给定表示的归一度量下无额外群维数。以
\(u_f=(\beta^{-1}E\|\nabla_f v\|^2)^{1/2}\) 应用 (802) 即得 (803)。

由两组 Cauchy，对任意 \(u\in L^2\)，
\[
   |\langle u,Xv\rangle|^2
       \le\langle u,B_{\rm grp}u\rangle
                    \langle v,(X^2+\Lambda_* X)v\rangle .
\]
代入 \(v=(X+\Lambda_*)^{-1}u\)，或在扩散时先取有限个光滑本征函数再过极限，得到
\[
         \boxed{\qquad
             \frac{X}{X+\Lambda_*}\preceq B_{\rm grp}
                     \preceq B_{\rm eo},\qquad X=B_1,\ A .
                  \qquad}                                        \tag{805}
\]
这是 [第 66 轮 ORDER (637)](../bulk-six66/ORDER.md) 形式的对偶。这里对两组仅用跨组混合项，另对全单边投影直接使用，不从基本三球的反向不等式外推到其他群。

## 3　适用于实际低频计数的阈值

令 \(E\) 为任一共同平移扇区，或再与规范不变扇区相交。所有用来计数的 \(B_{\rm eo},X\) 保持该扇区，不要求中间分组保持。对 \(a^2 b<1\)，按极小极大得
\[
     \dim E\,{\bf1}_{(0,\Lambda_* b/(1-a^2 b)]}(X/a^2)
           \ \ge\ \dim E\,{\bf1}_{(0,b]}(B_{\rm eo}/a^2).         \tag{806}
\]
若使用谱端点，也可把左端的上界任意严格放宽。两种 \(X\) 与 \(B_{\rm eo}\) 的共同零空间都只有常数，来自正密度的单边条件投影和连通紧群上的零梯度。证明只把 (805) 对低空间每个单位向量取期望，无需给原源在新算子低空间的投影幅度。

因此 [MOMENTUM (771)](MOMENTUM.md) 的整个动量盒结论对 \(X/a^2\) 同样成立，只需把 \(\lambda'\) 换成任意大于 \(\Lambda_*\lambda_{g_2}\) 的数。特别在指定 \(d\) 个方向要求零动量、其余随意的扇区 \(E_d\)，对固定偶数 \(\ell\ge4\) 和 \(u>0\) 有
\[
 \boxed{\quad
   \liminf_{R\to\infty}\liminf_{a\to0}
      \frac{\dim E_d\,{\bf1}_{(0,u\ell]}(X/a^2)}{R^{4\ell-d}}
                  =0
       \quad\Longrightarrow\quad
                \Delta_\xi\ge\sqrt{\,2u/\Lambda_*\,}.
              \quad}                                               \tag{807}
\]
这里 \(X=B_1,A\) 都可。还可对 \(A\) 直接用有限格的扩散迹 \(\operatorname{Tr} D e^{-{\cal T} A/a^2}\)。由 (806) 和 (712) 在 \(\nu=4\) 的证明，若 \({\cal T}\sim C_0\log R\)，且该迹代替 (742) 中的 \({\cal Z}_D\) 后满足增长幂 \(\delta<1\)，则
\(\Delta_\xi\ge\sqrt{8(1-\delta)/(\Lambda_* C_0)}\)。
每个固定格上 \(A\) 是紧连通流形上的椭圆算子，扩散迹有限。\(B_1\) 是有界跳跃算子，未这样使用它的全空间迹。

## 4　与局部有限色扫的比较

取 [RUN §1](RUN.md) 的 \(p\) 色全格划分，\(B_{\rm col}=\sum_C(I-R_C)\)。各色按边方向和四个起点奇偶位细分，故奇偶日程下一个色类要么整个参与，要么整个不参与，且平移、时间反射只置换整份色表。令 \(P_1,\ldots,P_k\) 为一次日程中使用的条件投影，\(A_0=P_k\cdots P_1\)。有
\[
 \frac{2}{k(k+1)}\sum_i(I-P_i)
         \preceq I-A_0^*A_0 \preceq4\sum_i(I-P_i).
\]
确实设 \(v_i=P_i v_{i-1}\)，\(v_0=v\)，\(d_i=v_{i-1}-v_i\)。则
\(\sum_i\|d_i\|^2=\|v\|^2-\|A_0v\|^2\)，
\(\|(I-P_i)v\|\le\sum_{j\le i}\|d_j\|\)，取平方和得左端。右端使用
\[
 \sum_i\|d_i\|^2+\|v-A_0v\|^2
    =2\operatorname{Re}\sum_i\langle (I-P_i)v,d_i\rangle
    \le 2\left(\sum_i\|(I-P_i)v\|^2\sum_i\|d_i\|^2\right)^{1/2}.
\]
两种时间奇偶合并，所有原边至少更新一次，时间边两次，故
\[
       \frac{2}{p(p+1)} B_{\rm col}
          \preceq B_{\rm loc}\preceq 8 B_{\rm col}.               \tag{808}
\]
一般不交分组的相同对偶允许把 (805) 右端换成 \(B_{\rm col}\)，左端分母常数换成全部邻接的最大度十八。由此 (751) 的局部正区间分支也能传到 \(X/a^2\)，例如以 \(9p(p+1)\) 倍阈值再留严格余量。常数比完整片版本大。这里未证明全体积上端，仅给出可使用的低窗及其真实原时间计量。
