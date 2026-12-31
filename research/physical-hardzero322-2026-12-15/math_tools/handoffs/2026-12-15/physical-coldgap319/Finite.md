# 双向热谱的整数重数迫使有界真能只剩有限份

符号、同史和限序见[首页](Plate.md)。本页的起点只需 [A277.2](../physical-peakrelay277/README.md)、两向正整数热谱及 #85 的 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 与 [R2](../../2026-12-12/physical-thermal85/ROOTS.md)。最后辨认动量和伸长律另用真实平移。允许 \(h_n\) 任意大。这里不取等比双长边。短轴 \(x>1\) 固定，增长截面上的真能窗宽也固定。

设 \(a_n=A_n(1)\to a_*>0,\ q_n=P_{\rm unit}(\infty,\infty,1,1)\)，
\[
 B_n(x)=A_n(x)-q_n x,\qquad
 0\le xB_n(x)\le B_n(1)=:\Delta_n\quad(x\ge1).
\]
取 **任意** \(U_n\to\infty,\ U_n\Delta_n=O(1)\)。这隐含 \(q_n\to a_*\)。令 \(S=tU_n\)。任一列可再取一列，有固定 \(k\ge1\) 和
\(0=\nu_1\le\cdots\le\nu_k<\infty\)，使
\[
 \begin{split}
 e^{-q_n Sx}[Z_n(S,x)-h_n]&\longrightarrow
                    \sum_{j=1}^k e^{-t x \nu_j},\qquad x>1,\\
 w_{nj}(tU_n)&\longrightarrow t\nu_j\quad(1\le j\le k),\qquad
 w_{n,k+1}(tU_n)\longrightarrow+\infty .
 \end{split}                                                     \tag{F1}
\]
在 \(t>0,x>1\) 的内紧集上一致，\(w_{nj}\) 为 \((S,1,1)\) 的归首能量，按重数从小到大排。前 \(k\) 份最终三维真整数全零，非零标记的最低真能趋于无穷。在原单位下这里的能量是物理能乘所选立方边长。

特别有压强的严格收缩
\[
 \boxed{\quad \Delta_n\to0,\ a_n\to a_*>0
 \quad\Longrightarrow\quad
 A_n(x)-q_n x=o(\Delta_n)\quad(x>1).\quad}                        \tag{F2}
\]
在 \(x\ge1+\epsilon\) 上 \(x B_n(x)=o(\Delta_n)\) 一致，零分母层左侧本来就为零。F2 不需有理缝、标记或 E1。

更一般地，对任意固定 \(1\le x<y\)，若 \(q_n\to q_*>0,\ B_n(x)\to0\)，则
\[
 B_n(y)=o(B_n(x)),\qquad
 \frac{q_n-A'_{n,+}(x)}{B_n(x)}\longrightarrow\infty
                  \quad\text{于 } B_n(x)>0\text{ 的层}.              \tag{F2a}
\]
故可沿任意预定有限串固定热时长重复这一收缩。

## 1　双向读出同一个函数

略记 \(U=U_n,\ q=q_n,\ h=h_n\)。实数 \(x\) 作时间时，指数为 \(\mu_i(S)=A_n(S)-w_i(S)\)。取 \(J(S)=\{\mu_i(S)\ge qS/2\}\)。在 \(x=1\)，
\[
 |Z_n(S,1)-h|+|\partial_x Z_n(S,1)|
       +\sum_i\mu_i(S)^2 e^{\mu_i(S)}+\sum_{P_i\ne0}e^{\mu_i(S)}
             \le C(1+S)^C e^{S a_n}.                              \tag{F3}
\]
确实在 \(1,1\pm b,1+2b,\ b=1/(2\lceil S\rceil)\)，用 [R4](../physical-plateau313/Right.md) 和紧段首值 Lipschitz。割线、中心二差、[O1](../physical-plateau313/Odd.md) 依次给各项，无标记部分不需 O1。删去 \(J\) 后前三项仍有这个界，因 \(J\) 中每份 \(\mu_i\gtrsim S\)。余迹减 \(h\) 从一积分两次，到时间 \(x\ge1\) 二阶导至多放大 \(e^{(x-1)qS/2}\)。所以在 \(x>1,\ t>0\) 的内紧集，
\[
 H_n(t,x):=e^{-q S x}[Z_n(S,x)-h]
 = e^{xB_n(S)}\sum_{i\in J(S)}e^{-x w_i(S)}+O(e^{-c S}).           \tag{F4}
\]
误差靠 \(S\Delta_n=O(1)\) 和 \(x-1\) 的正下端，\(B_n(S)\le\Delta_n/S\)。未假设 \(he^{-q S x}\to0\)。

另一方面，在紧空间 \((x,1,1)\) 上取长时间 \(S\)。沿 [#302 C6](../physical-peakturn302/Cone.md) 的时间积分，仅留 \(\lambda_j(x)\ge A_n(x)/2\) 的有界多份根，就有
\[
 H_n(t,x)=\sum_{\lambda_j(x)\ge A_n(x)/2}
         \exp\{tU[\lambda_j(x)-qx]\}+O(e^{-c S}).                   \tag{F5}
\]
因 \(A_n(x)\ge qx,\ SB_n(x)\le tU\Delta_n/x=O(1)\)，低根积分余量 \(O((1+S)^2 e^{S A_n(x)/2})\) 足够。对每个有理 \(x>1\) 同时提取，使 F5 中有限个实指数收敛或趋 \(-\infty\)。所得极限
\[
                  H(t,x)=\sum_{j=1}^{k(x)}e^{t\theta_j(x)}
 \quad\text{满足}\quad \max_j\theta_j(x)=\lim U B_n(x)\ge0.      \tag{F6}
\]

对 F4 的有序能量用 [R2](../../2026-12-12/physical-thermal85/ROOTS.md)，\(\tau=1\)。非负量
\[
      w_i(S)+\Delta_n-B_n(S)
\]
在 \(S,S'\) 间的双向倍率至多
\(\max((S-1)/(S'-1),(S'-1)/(S-1))\)。取 \(t=1\) 各序号的扩充实极限，若为无穷则在一切 \(t\) 内紧集一致趋无穷。有限者再用上述倍率取列，局部一致收敛到连续 \(\omega_i(t)\ge0\)。用任一 \(1<y<x\) 处 F4–5 的上端删去 \(w_i>R\) 的尾，费用 \(O(e^{-(x-y)R})\)，且有界窗内根数一致有限。故全体 \(x>1\) 上局部一致有
\[
                   H(t,x)=\sum_{\omega_i(t)<\infty}e^{-x\omega_i(t)} .
                                                                    \tag{F7}
\]
此时尚容许无穷多份。由 F7，\(H(t,x)\) 对 \(x\) 非增。在有理 \(x>1\) 上送 \(t\downarrow0\)，故整数 \(k(x)\) 非增，在充分大的有理 \(x\) 上恒为某个 \(k\ge1\)。

## 2　一次 Newton 恒等式排除整个无穷尾

固定上述常值段内的有理 \(b\)。记 \(p_i=e^{-b\omega_i(t)}\)，\(r=k+1\)，取
\[
 E_N(t)=\sum_{i_1<\dots<i_r}(p_{i_1}\cdots p_{i_r})^N,
                   \qquad N=1,2,\ldots .
\]
F7 保证绝对收敛。由 Newton 恒等式或形式展开，
\[
 E_N(t)=[z^r]\exp\!\left(
     \sum_{j=1}^{r}(-1)^{j-1}H(t,jNb)\frac{z^j}{j}\right).
                                                                    \tag{F8}
\]
每个 \(H(t,jNb)\) 由 F6 给出恰 \(k\) 项的实指数和。故 \(E_N\) 是至多 \(M=(k+1)^{2r}\) 项的指数和，项数界与 \(N\) 无关。比如将每项按 \(r\) 的分拆展开，分拆至多 \(2^r\)，每项至多 \(k^r\) 份。这里允许有符号系数。延拓到 \(t=0\) 有 \(E_N(0)=[z^r] (1+z)^k=0\)。另一方面 \(t>0\) 时
\[
                 0\le E_N(t)\le E_1(t)^N=O_N(t^N).
\]
取整数 \(N\ge M\)。合并相同指数后，零到 \(M-1\) 阶导数全零，Vandermonde 矩阵可逆，故 \(E_N\equiv0\)。正项定义迫使 F7 中至多 \(k\) 份。于是 \(H\le k\)，代回 F6 并送 \(t\to\infty\)，得所有有理 \(x>1\) 的 \(\lim U B_n(x)=0\)。令 \(U=1/\Delta_n\) 于正分母层，每条子列都可如此处理，再用 \(xB_n(x)\) 非增即得 F2。整个证明到此只用普通矩形。

对 F2a 以 \(x\) 作固定起点，取 \(U=1/B_n(x)\)。F3 中的时间一换成 \(x\)，指数上端用 \(S A_n(x)\)。在 F4 对任意 \(y>x\) 积分，误差的指数为 \(S B_n(x)-(y-x)q_n S/2\)，F5 用 \(yB_n(y)\le x B_n(x)\)。R2 也在 \(\tau=x\) 起算，非负修正为 \(B_n(x)-B_n(S)\)。余下 F6–8 原样成立，得第一式。第二式由凸割线
\[
   \frac{q_n-A'_{n,+}(x)}{B_n(x)}
    \ge\frac{1-B_n(x+h)/B_n(x)}{h}
\]
先固定 \(h>0\) 取下极限，再令 \(h\downarrow0\)。

**整数重数不可省。** 单独把 F7 放宽到任意正测度，\(H(t,x)=e^{t/x}\) 同样有一项 F6，F7 可由
\(\delta_0+\sum_{j\ge1}t^j w^{j-1}\,dw/[j!(j-1)!]\)
在 \(w\ge0\) 上实现。直接积分各项即可。取 \(b=1,\ r=2\)，F8 右侧给
\(E_N(t)=(e^{2t/N}-e^{t/(2N)})/2\)，故 \(E_2(t)>E_1(t)^2\) 于小正 \(t\)。该例只说明上述正项不等式的输入，未给四轴同史模型。

## 3　真整数与伸长律

若 \(t\) 的某个内紧段上仍有有界真能的非零标记 \(P\)，[#103 POWER (1)](../../2026-12-14/physical-rigid103/POWER.md) 使 \(P,2P,\dots,(k+1)P\) 各有一份有界真能，违反第 2 节。故 F4 的 \(J\) 部分插入纵向平移后极限不变。其余非零标记用 F3 乘 \(e^{(x-1)qS/2-qSx}\) 即消失。F5 侧在固定 \(x>1\) 的紧空间上，任一非零标记的归首能量有统一正下端，同样用 POWER 和 A277.2 的紧盒非零热权上端即可。于是此侧的长时非零热权除以 \(e^{qSx}\) 也趋零。

在时间 \(x\)、空间纵长 \(S\) 插入平移 \(1/p\) 周，按 [#143 CR2 实换基](../physical-curves143/README.md)，另一侧为时间 \(S/p\)、空间纵长 \(p x\) 及逆元缝。两侧面积和 \(h\) 相同。固定正整数 \(p\)，分别按上一段去缝，得
\[
                  H(t,x)=H(t/p,p x).
\]
对 \(x,y>1,\ y/x\) 有理，两者可乘整数到同一长度。再由连续性，\(H(t,x)\) 只依赖 \(tx\)。在 \(t=1\) 用 F7，对每个 \(t>0\) 先在 \(x>\max(1,1/t)\) 写 \(H(t,x)=H(1,tx)\)，再用有限指数和唯一性，得到 \(\omega_i(t)=t\nu_i\)。由 \(H(0+,b)=k\) 知恰有 \(k\) 份，一份为零。这证明 F1。也可用 \(H(0+,x)\) 与 F6 读出对每个固定 \(x>1\)，紧空间前 \(k\) 份的 \(U(\lambda_j(x)-q x)\) 趋 \(-x\nu_j\)，下一份趋负无穷。若该 \(x\) 未列入有理菜单，按 F5 局部有界再提取，唯一性仍给同一结论。

这里 F6–8 的 \(t=0\) 都是有限指数和的延拓。实表上先令层号增长，原格上始终只用严格正时长。F1 对 \(x=1\) 的总迹未作延拓，那里可能有真能趋无穷的群体带着非消失热权。
