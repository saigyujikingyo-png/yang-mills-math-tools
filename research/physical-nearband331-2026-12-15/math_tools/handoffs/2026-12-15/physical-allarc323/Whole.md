# 三次整换基补齐普通短圆的全部实高频

2026-12-31。沿 [#320 Arc](../physical-subarc320/Arc.md) 及 [#319 Spectrum](../physical-coldgap319/Spectrum.md) 的普通 S1 同史。先固定足够大的峰参数 \(m\)，用同一批真标记、完整 Gauss 热迹及实际体积减法。保留原加细、扩盒、取实表、最后升大层的顺序。谱比较只在原输入产生的同一张解析表上做。

## 1　结论与归约

令 \(a=A(1)\to a_*=1/m>0,\ b=P(\infty,\infty,1,1),\ \Delta=a-b,\ \tau=Y/T\) 属于正紧段，\(x=1+v/T,\ |v|\le v_0\)。沿 \(T\Delta\to D\) 及 Spectrum (12) 的子列，写
\[
 E_Y=e^{v\tau a_*}E(\tau),\qquad
 E(\tau)=\begin{cases}
 \sum_{j=1}^{l}e^{-\tau(D+u_j)},&D<\infty,\\
 0,&D=\infty .
 \end{cases}
\]
第一种情形含 \(u_1=0\)。\(h=X_{\rm therm}+O(1)\) 沿用原平台，以下 \(X\) 只作换基后的边长。对每个固定 \(\epsilon>0\)，真纵向整数 \(k_i(Y)\) 满足
\[
 \boxed{\quad\sup_{Y\|\theta\|_{\mathbb R/\mathbb Z}\ge1+\epsilon}
 \left|e^{-aY}\left(\sum_i e^{x\mu_i(Y)+2\pi i\theta k_i(Y)}-h\right)
              -E_Y\right|=o(1).\quad}                             \tag{W1}
\]
这里没有把误差乘以频点数。发散支已有 Arc (1) 的指数率，以下取 \(D<\infty\)。有限支给出高频共同值，保留全部有限能量根的贡献。

若 (W1) 失败，取失败子列。[Grid](Grid.md) 用 [#320 Full](../physical-subarc320/Full.md) 的高斯尾和 Spectrum (15) 的有理点，给出同一子列的实角 \(\eta\)，可在平移及反射后取
\[
 \eta=\alpha+O(1/(qY)),\quad \alpha=p/q\in(0,1/2],\quad
 q=o(\sqrt Y),\quad
 \eta+x/Y=l_0/j,\quad(l_0,j)=1,\quad j\asymp Y,
 \quad Y^{3/2}|\eta-\theta|\to0 .                                \tag{W2}
\]
对 \(k\ne0\) 用 Full 先把 \(|k|>A Y^{3/2}\) 的质量压低，再固定 \(A\) 作比较，可将失败角换成 \(\eta\)。若需有理长度，先固定每一层的 \(j,l_0\) 和几何选择，用足够准确的 \(x,Y\) 有理近似并同步令 \(\eta=l_0/j-x/Y\)。实表连续性允许使归一迹误差小于该层任意预定正数。可略放宽正紧段及 \(v\) 界。保持 \(\eta\sqrt Y\to\infty\)。

## 2　同一角的三个可换基点

用 Arc (3)–(7) 的几何。\(E=(x,Y\eta),F=(0,Y)\) 乘
\(M_t=\left(\begin{smallmatrix}1&t\\t&1\end{smallmatrix}\right)\)，另两边为旁观热时 \(y\) 及一。\(D_y(t)\) 为无插入迹，\(D'_y(t)\) 插一次 \(F_t/2\)。
取本原对 \((f,n)\)，其中 \(f\) 奇，\(r=f\eta+n>0\)，置
\[
 t=-fx/(Yr),\quad C=fE+nF,\quad A=cE+dF,\quad cn-df=1 .
\]
此时 \(C_t=(0,L),\ A_t=(X,s_0)\)，其中
\(L=Yr(1-t^2),\ X=x/r,\ XL=xY(1-t^2)\)。

可以经子列选出 \(t_-<0<t_1<t_2\)，同时满足
\[
 |t_-|\asymp t_1\asymp t_2-t_1,\quad
 Y\max t_i^2=o(1),\quad \min L_i\to\infty,\quad \max r_i\le1/2+o(1).
                                                                    \tag{W3}
\]
负点一律取 \((1,0)\)。分类按 \(\eta\) 的极限。

* 若极限为最简 \(p_0/q_0\in(0,1/2]\)，令 \(j_0=p_0,2p_0\)，取 \((1-2j_0 q_0,\,2j_0 p_0)\)。首项与 \(2j_0\) 及 \(p_0\) 均互素，两次 \(r\) 都趋 \(p_0/q_0\)，而 \(-f/r\) 的正极限相异。
* 若极限 \(\xi\) 为无理数，取两枚负奇数 \(f\)，使 \(f\xi+n\in(1/4,1/2)\)，第二枚绝对值大于第一枚三倍。负奇倍在圆上稠密。分别同除公因数，奇性及比值不变，\(r\) 仍有固定正极限。
* 若极限为零，取 \(n=1,\ f=-k\)，令正奇数 \(k\) 依次距 \(3/(5\eta),\,3/(4\eta)\) 至多一。三个 \(tY\eta/x\) 依次趋 \(-1,3/2,3\)。用 \(\eta\sqrt Y\to\infty\) 即得 (W3)。

由 [End](End.md) 在这三个点有
\[
 e^{-aY}(D_1(t_i)-h)=E_Y+o(1).                                    \tag{W4}
\]
对 \(t=0\) 左边先只有 \(O(1)\)，由 #320 Subarc 的绝对和得到。四个点均满足
\[
 D_{1/2}(t)\le e^{C Y},\quad
 |D'_y(t)-h|\le e^{ayY+o(Y)}\qquad(3/4\le y\le1) .                 \tag{W5}
\]
原点用 [#320 Sign (S4)](../physical-subarc320/Sign.md)。另三点用 End，奇数 \(f\) 保证相同的插入可换到 \(X/2\) 及 \(2y\)，其中 \(X/2\ge1-o(1)\)。整个论证都保留 \(F_t/2\) 的同一身份。

## 3　扣除平台后的三点比较

在四个点用 \(y\) 侧热谱 \(\lambda_i(t)\)，符号 \(\sigma_i=\pm1\) 是 \(F_t/2\) 的角色。[Filter](Filter.md) 在 (W4)–(W5) 的上端下给同一对非负有界 Lipschitz 函数 \(c_\pm\) 和固定 \(b_0>0\)，使
\[
 \begin{split}
 H(t)&=\sum_i e^{\lambda_i(t)-aY} c_{\sigma_i}(\lambda_i(t)/Y)
       =e^{-aY}(D_1(t)-h)+o(1),\\
 c_+(s)&=0\quad (|s|\le b_0),\qquad
 \sum_{i:\,\sigma_i=-1\ {\rm or}\ |\lambda_i(t)|>b_0Y}
                   e^{\lambda_i(t)-aY}=O(1).
 \end{split}                                                      \tag{W6}
\]
它仅在有限组真实热时上用到插缝谱。巨大正号平台不参加余下误差预算。

**共同算子。** 取 \(R=8\lceil Y\rceil\)，将两个角色分开。在统一小实段上
\[
   r_i(t)=e^{(\lambda_i(t)-C_1Y)/R}
\]
分别为两族正紧算子的非零谱。两族均为收缩且有一致算子范数一、二阶导数界。这正是 [#320 Arc 第二节](../physical-subarc320/Arc.md) 证明 (6) 时，在应用 N4 **之前**得到的 [N1](../physical-plateau313/Operator.md)。那里用 (W2) 把斜轴两长写成 \(Y/j,2jx\)，相对伸缩是 \(1+t,1-t\)，半平移的列系数固定。复盘先用总迹给指数率，再用正负角色的行列式乘积；两种角色取同一 \(C_1\)。应用 N1 不需要 (6) 的负号行质量下端。由实点幂和和热谱唯一性，这与 (W6) 用的是同一符号分解。长短及标记的有理近似只在取该层解析表以前进行。

**比较引理。** 从这四点取 \(s_-<s<s_+\)，令
\(\omega=(s_+-s)/(s_+-s_-)\)，则
\[
 H(s)\le\omega H(s_-)+(1-\omega)H(s_+)+o(1).                      \tag{W7}
\]
不需解析选取单根，也不需跨点跟踪重数。

证明如下。取 \(K>2C+2\) 用 (W5) 丢去源点
\(\lambda_i(s)<-KY\)，损失至多 \(2e^{(C-K/2-a)Y}\)。
其余 \(r_i=r_i(s)\ge c_0>0\)。
对同一角色的算子 \(B(t)\) 取源点单位正交特征向量 \(\psi_i\)。
记 \(\kappa_i=\langle\psi_i,B'(s)\psi_i\rangle/r_i\)，
在目标点 \(s+d\) 用 \(\psi_i\) 的谱分布 \(d\pi_i(z)\)，可含零原子。则
\[
 \int z/r_i\,d\pi_i=1+\kappa_i d+O(d^2),\qquad
 \int (z-r_i)^2d\pi_i=\|(B(s+d)-B(s))\psi_i\|^2\le C_2 d^2.
\]
固定 \(0<\delta<c_0/2\)。窗 \(|z-r_i|\le\delta\) 内
\(c_\sigma(C_1+(R/Y)\log z)\) 至少为
\(c_i^-=[c_\sigma(\lambda_i(s)/Y)-C_3\delta]_+\)。
窗外概率至多 \(C_2 d^2/\delta^2\)，故幂函数切线给
\[
 \int_{|z-r_i|\le\delta} z^R\,d\pi_i
 \ge r_i^R\left[1+R\kappa_i d-C_4 R d^2/\delta^2\right] .
\]
确实切线为 \(r_i^R[1+R(z/r_i-1)]\)，其在全谱上的绝对值至多 \(C_5 R r_i^R\)。这一步先删坏谱的切线积分，避免估计窗外高次幂上端。

乘 \(c_i^-e^{(C_1-a)Y}\)，对每个源向量均按 \(\omega,1-\omega\) 对两个目标点加权相加使线性项相消，再对两个角色、所有保留的源向量相加。每个目标点的左侧和至多 \(H\) 的该点值，由正迹和 Bessel 不等式。右侧把 \(c_i^-\) 换回 \(c_i\) 至多损失 \(O(\delta)\)，由 (W6) 的第二行控制，零权不付任何损失。因此误差至多
\[
 C_6\delta+C_7 Y\max_\pm|s_\pm-s|^2/\delta^2+o(1).
\]
先令 \(Y\to\infty\)，再令 \(\delta\downarrow0\) 即得 (W7)。

## 4　两次比较及结论边界

先取 \((t_-,0,t_1)\) 用 (W7)，由 (W4) 得 \(H(0)\le E_Y+o(1)\)。
再取 \((0,t_1,t_2)\) 用同一式，得
\[
 E_Y\le(1-t_1/t_2)H(0)+(t_1/t_2)E_Y+o(1).
\]
由 (W3) 第一权有固定正下端，故 \(H(0)\ge E_Y-o(1)\)。
代 (W6) 否定失败子列，证毕。若只放一左一右两个端点，第二次比较缺少外端，不能排除向下的窄谷。

本结论补全普通同史有限 \(D\) 支的全部高频。边界层 \(Y\|\theta\|\le1+\epsilon\) 另计；(W1) 自身不给 \(o(1/Y)\) 的单点质量误差，也不证明 \(D\) 必然发散、消去全零标记或给出原物理谱隙。
