# 在两条轴上同时开洞

式号 CLH。沿 [CLP1–13](Patch.md)。令 \(\mathbb S\) 为长四的圆，\(U_s\) 是以某一点为中心、长 \(4-s\) 的闭弧。用
\[
     {\cal C}={\cal G}_{\mathbb S},\qquad
     D=D_{\mathbb S},\qquad
     F_s=D\cap{\cal G}_{U_s}\quad(0<s<4),\quad
     F_0={\cal C},\quad F_4=D .
                                                                  \tag{CLH1}
\]
这页所有型域与算子**先限制到 \(R\) 像**，在未限制空间写出时仍标 \(\operatorname{Tr}_R\)。各域均用原型，取迹不含正交补上的伪零能列。由 [AGC2–3](../physical-gallerygate275/README.md)、[CLR2](README.md) 有
\[
 {\cal C}\subset F_s\subset D,\qquad
 \overline{{\cal C}}^{\,2}=\overline D^{\,2}
                  =RJ\mathcal H_4,\qquad
 \overline{\bigcup_{s<4}F_s}^{\,Q}=D.                              \tag{CLH2}
\]
最后一步在弧中心 \(x\) 用 \(D\subset V(x)\)，先将 \(D\) 中非负向量由 \(V_a(x)\) 近似，再与原向量取小保住 \(D\)。取小后的向量属于 \(F_{4-a}\)，按 CLP2 后的弱型逼近即可。\(s\downarrow0\) 取交回 \({\cal C}\)，按 CLP3 后的内耗尽。闭包相同不意味型域相同。

## 1　一个活动矩形足够

要求满圆上每行通过 \(L\)，并要求除一只 \(s\times t\) 矩形以外都通过统一短窗。扣去处处统一的质量。由 CLP2、CLP7、CLP9 和切口撤隙，此量为
\[
 \boxed{\quad
 K\Gamma(s,t)=\operatorname{Tr}_R
 S_{\cal C}(4-t)[S_{F_s}(t)-S_{\cal C}(t)],\qquad
 \Gamma(s,t)=\Gamma(t,s).
 \quad}                                                           \tag{CLH3}
\]
当 \(t=4\)，第一因子在共同 Hilbert 闭包上取恒等。\(s=4\) 用 CLH2，\(s=0\) 或 \(t=0\) 值为零。位置不影响，因平移与热步对易。公式是把整个圆沿一轴分成两段，先用固定补集，再使补集收缩。没有把两个分别取得的条件概率相乘。

两域定义的热步都夹在零与原步之间，顺序由固定支集检验再取型闭包给出。以下无须在差热步上假设正半定。取 \(R\) 内共同 Hilbert 闭包的两套正交规范基
\[
 H[{\cal C}]g_i=\lambda_i g_i,\qquad H[F_s]e_j=\nu_j e_j,\qquad
 w_{ij}=|\langle g_i,e_j\rangle|^2,\qquad d_{ij}=\nu_j-\lambda_i.
\]
\(w\) 行列和都为一，且小域向量在大域内型值不变，故 \(\sum_jw_{ij}\nu_j=\lambda_i\)。直接展开得
\[
 K\Gamma(s,t)=
 \sum_{i,j}e^{-4\lambda_i} w_{ij}
                 \big(e^{-td_{ij}}-1+td_{ij}\big)\ \ge0.            \tag{CLH4}
\]
线性项绝对可和，因为每行的绝对一阶矩至多 \(2\lambda_i\)。正热步均迹类。若有 \(t>0\) 使之为零，则非零重叠必有 \(\nu_j=\lambda_i\)，两算子相同，故 \(F_s={\cal C}\)。由对称性，若任一 \(s,t>0\) 为零，则全部为零，CLH2 给 \({\cal C}=D\)。空 Hilbert 闭包也属此情形。

\(R\) 像上一次相等可提升到所有活动理想。对 \(0<l<4\)，限制热步差 \(N=S_D(l)-S_{\cal C}(l)\) 在未限空间是非负核，受 \(B_l\) 支配。它在 \(R\) 像上消失，故 CLP12 得 \(AN=0\)。由限制半群取回两型域。再按 CLP2、CLP7、CLP9，交换两轴，一边读满时间，另一边读满空间，得到对于每条长 \(u\) 的弧 \(U\)
\[
 \operatorname{Tr}_R\big(S_{D_U}(4)-S_{{\cal G}_U}(4)\big)
             =\operatorname{Tr}_R\!\left([S_D(u)-S_{\cal C}(u)] B_{4-u}\right).
                                                                    \tag{CLH5}
\]
右端记号表示整个乘积在迹内。若满圈域相同，左端为零。因小域包含于大域，用 \(R\) 内限制算子的最小最大值原理逐根比较，迹相同强制各根及重数相同。最低本征空间由等号相同，逐层取正交补，得两域在 \(R\) 像相同。再用 CLP12 提升至 \(A\)。反过来，任一正长弧两域在 \(A\) 上相同，若长度小于四则由右侧正回程和核序得满圈两域相同，长度四直接成立。

## 2　只剩一个奇异的选择

若上一节各域没有全相同，则对每个固定 \(0<s\le4\)，
\[
 \begin{split}
    0<\Gamma(s,t)&=o(t),\\
    \lim_{t\downarrow0}\Gamma(s,t)/t^2&=+\infty,\\
    \lim_{t\downarrow0}[\Gamma(s,4)-\Gamma(s,4-t)]/t&=+\infty .
 \end{split}                                                     \tag{CLH6}
\]
首式针对正 \(t\downarrow0\)。在受限段两侧各留正长，用 [LNC12](../physical-lantern271/Capacity.md)。也可由 CLH4 的凸项在固定正长处控制其零端差商。

若每个 \(g_i\) 对 \(H[F_s]\) 都有有限二阶谱矩，则每个 \(g_i\) 都在这个算子的域。在稠密的 \({\cal C}\) 中配任意试向量，原型一致给 \(H[F_s]g_i=\lambda_i g_i\)。不可有真扩大，故有一只固定 \(g_i\) 的二阶矩无穷。CLH4 中逐项的二阶极限和 Fatou 即给第二式。若每个 \(e_j\) 都在 \({\cal C}\)，则截 \(F_s\) 的能量表按型范数逼近，仍得相同。故有一个 \(e_j\) 对小域的一阶谱矩无穷。在 CLH4 从右端反读，逐项左导为
\[
    w_{ij}(\lambda_i-\nu_j)(e^{-4\nu_j}-e^{-4\lambda_i})\ge0 .
\]
固定该 \(j\) 求和为无穷，凸性和 Fatou 给第三式。两处见证可依 \(s\) 改变。

## 3　两边一起收缩的量级

\(\Gamma\) 对每个变量单独非减、凸，且在 \((0,4)\) 单独实解析，后者由两个正热时的迹展开在紧子带上绝对一致收敛得到。更有
\[
 \mathcal B(s,t)=\frac{\Gamma(s,t)}{s^2 t^2}
      \quad\text{分别对数凸}\quad(0<s,t\le4).                       \tag{CLH7}
\]
对 \(t\) 用
\((e^{-td}-1+td)/t^2=d^2\int_0^1(1-z)e^{-ztd}\,dz\)
和 Hölder，另一轴用对称。这里只说分开对数凸。

由凸性 \(\Gamma(s,t)\le s\,\Gamma(4,t)/4\)，故 \(s,t\downarrow0\) 时 \(\Gamma(s,t)=o(st)\)。另一方面，在不等分支上对每个 \(\epsilon>0\) 都有
\[
   \boxed{\lim_{s,t\downarrow0}
       \frac{\Gamma(s,t)}{s^2t^2\max(s,t)^\epsilon}=+\infty.}         \tag{CLH8}
\]
令 \(s\le t\)，先固定 \(0<a<b<4\) 使 \(a/(b-a)<\epsilon\)。当 \(s<a\)，
\[
 \mathcal B(s,t)\ge
   \mathcal B(a,t)^{(b-s)/(b-a)}
   \mathcal B(b,t)^{-(a-s)/(b-a)} .
\]
由 CLH6 第一因子趋无穷，\(\mathcal B(b,t)\le C_b/t\)。结合同一固定 \(\epsilon\) 得结论。两轴可互换。特别，只要固定一宽时在另一宽趋零的某列得到二次上端，或正方洞某列得到 \(O(t^{4+\epsilon})\)，就在所有弧上消去了型域差。此处没有从普通 Wilson 原史给出所需上端，也没有用分开凸性推出联合凸性。
