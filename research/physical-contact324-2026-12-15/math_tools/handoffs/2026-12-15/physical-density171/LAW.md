# 对原片上的任意读数保留九个横向自由度的高斯波动

2026-12-17。ND1–10。本页是四维基本 \(SU(2)\) Wilson 的有限格结论。它不需要普通 S1、比热上端、改裸参数或给余项作紧性假设。

## 1　可直接量的联合分布

取周期方格，四边 \(L\)，\(V=L^4\)，\(L\ge\beta^3\)，\(\beta\) 足够大。各正面一次，\(S=\sum_p(1-\operatorname{Re}U_p)\)，实部为半迹，正边用概率 Haar，\(\rho\propto e^{-\beta S}\)。令 \(\mathcal I\) 是预定的 \(q\) 根正边，\(O=U|_{\mathcal I}\) 是它们的**全部原值**，也可换为其任意可测读数。取 [U7、U30](../physical-uniform147/README.md) 的原场正定方程，向量场改记为 \(F\)，避免与热秩 \(X\) 重名。置
\[
 Y=\frac{\beta S}{\sqrt V},\qquad
 F=Q\nabla S,\qquad Z=-\frac{\operatorname{div}_\rho F}{2\sqrt V},
 \qquad C_0=Y-Z,\qquad G_0\sim N(0,9/2).
 \tag{ND1}
\]
这里 \(\operatorname{div}_\rho F=\operatorname{div}F-\beta\langle\nabla S,F\rangle\)。\(G_0\) 在右端与原场独立。对任意 \(O\) 有
\[
 \boxed{\displaystyle
 d_{\rm TV}\big(\mathcal L(O,Y),\mathcal L(O,C_0+G_0)\big)
 \le C\left(\sqrt{\frac{1+\log\beta}{\beta}}
              +\frac{\beta^4}{\sqrt V}+\sqrt{\frac qV}\right).}
 \tag{ND2}
\]
总变差取事件之差的上确界。垂直分解后，这是给 \(O\) 的条件律总变差的**平均**。对任意预定的 \(o(V)\) 根，在原限序右端趋零。尤其两张完整空间片只需 \(q=6L^3\)。\(C_0\) 可依赖所有原边。从 ND2 不能把 \(Z\) 给定 \(C_0,O\) 的条件律认作高斯。

[U38–43](../physical-uniform147/README.md) 处理特征函数和区间长度乘密度误差。本页要允许区间总长无界，试函数还可依赖片上信息。证明改为一维高斯分部，并将原分部向量场在 \(O\) 的方向置零。

## 2　局部投影和两项收缩

令 \(P\) 是删去 \(\mathcal I\) 上整根的正交投影。乘积球度量下 \(\nabla P=0\)。本页只在普通微分里用 \(P\)，与角向固定投影无关。设
\[
 U=PF,\quad B=\frac U{2\sqrt V},\quad
 Z_P=-\operatorname{div}_\rho B,\quad C_P=Y-Z_P,\quad
 a_P=\langle B,\nabla Y\rangle,\quad
 b_P=\operatorname{tr}[(\nabla B)^2]+2|B|^2+\beta H(B,B),
 \tag{ND3}
\]
\(H=\nabla^2S\)。记 \(\lambda=\sqrt{(1+\log\beta)/\beta}\), \(\sigma^2=9/2\)。则
\[
 \begin{split}
 E|a_P-\sigma^2|+E|b_P-\sigma^2|&\le C(\lambda+q/V),\\
 E|Z-Z_P|^2&\le C q/V .
 \end{split}                                                       \tag{ND4}
\]
确实，\(P=I\) 时第一式就是 [U39–40](../physical-uniform147/README.md)，其 \(R=L\) 且 \(M=V\)，本页取 \(L\ge\beta^3\) 已满足 U §9 的 \(M\ge c\beta^9\)。再看删边的代价。由 U5、U15–16 得
\[
 E(\beta|\nabla S|^2+\beta|F|^2+|\nabla F|_{\rm HS}^2)\le CV.
\]
其中 U14 的 \(QH\) 满足
\(\|QH\|_{\rm HS}^2\le \operatorname{tr}(Q)\|Q^{1/2}H Q^{1/2}\|_{\rm op}^2\|Q^{-1}\|_{\rm op}\le CV\)，用 U7–10 和有界局部模板。按平移，这三笔在任一根只留一行时的期望均有绝对上端，\(\nabla F\) 只留一列也成立。故 \(a_P\) 的差按删去的根用 Cauchy 只付 \(Cq/V\)。矩阵平方的迹是 \(\sum_{ij}(\nabla F)_{ij}(\nabla F)_{ji}\)，去掉 \(i\) 或 \(j\) 在删根的项用上述行列界。\(H\) 每行每列仅有常数个有界局部项，同样计费。最后把 U18 用于 \((I-P)F/(2\sqrt V)\)，得第二式。这里 \(b_P\) 的第一项允许有负号。

在正规标架里由 U18 前的换序或 U41 前的逐点式，
\[
 \langle B,\nabla Z_P\rangle
       =b_P-\operatorname{div}_\rho(\nabla_B B).
 \tag{ND5}
\]
符号可由逐项展开得到。散度穿过 \(B\) 留下 \(-\operatorname{tr}[(\nabla B)^2]\) 与 \(-\operatorname{Ric}(B,B)\)，权重求导再留 \(-\beta H(B,B)\)，最后用 \(Z_P\) 的负号。单位三球 Ricci 为二倍度量。

### 高阶余项的一次二范

需要一个统一于所有删边集合的上端
\[
 \|\operatorname{div}_\rho(\nabla_B B)\|_2\le C\beta^4/\sqrt V.
 \tag{ND6}
\]
给出粗幂的证明，避免对可测检验函数求三次导。记 \(m=c_0\lambda\) 为 U7 的正则项，\(Q=(G+mI)^{-1}\)，\(T_v=\nabla_v G\)。\(G\) 是 U7 的局部矩阵，和高斯 \(G_0\) 不同。用 U7–14，有限邻域与确定界给
\[
 \|Q\|_{\rm op}\le C/m,\quad
 \|F\|_\infty\le Cm^{-3},\quad |F|\le C\sqrt V/m,\quad
 \|\nabla F\|_{\rm op}\le Cm^{-4}.
\]
这里无穷范数取各根块的最大值。\(T_v\)、\(\nabla_v H\) 的每个非零块受邻域内 \(|v_i|\) 之和乘常数上控。\((\nabla^2 G)(v,w)\) 同理，多一个 \(C/m\) 和邻域内 \(|w_i|\) 的和，因 U7 的截断只在厚度 \(m\) 的局部环上求二次导。这些模板适用于协变导数，乘积联络不扩展到远处。

写 \(D=\nabla_U F=Q(HU-T_U F)\)，则 \(|D|\le C\sqrt V m^{-5}\)。沿单位局部基 \(v=e_i\) 求导得
\[
 \nabla_vD=Q\{-T_vD+(\nabla_vH)U+H\nabla_v U
          -(\nabla^2 G)(v,U)F-T_{\nabla_v U}F-T_U\nabla_v F\}.
\]
依次对括号内六项按 \(i\) 作平方和开方，再除以 \(\sqrt V\)，界为
\[
 C\big(m^{-5},\ m^{-3},\ m^{-4},\ m^{-7},\ m^{-7},\ m^{-7}\big).
\]
第一项用 \(\sum_i|T_{e_i}D|^2\le C|D|^2\)。中间的二阶项用 \(m^{-1}\|U\|_\infty\|F\|_\infty\)，最后两项只在一个槽放无穷范数。故 \(\|\nabla D\|_{\rm HS}\le C\sqrt V m^{-8}\)。由于 \(\nabla_B B=PD/(4V)\)，用 U18、\(\|H\|_{\rm op}\le C\)，有
\[
 E|\operatorname{div}_\rho(\nabla_B B)|^2
    \le CV^{-1}(m^{-16}+(1+\beta)m^{-10})\le C\beta^8/V .
\]
这证明 ND6。所有 \(V\) 都是四维体积，未把粗幂界送到未加细的物理层。

## 3　一维分部直接取全变差

对光滑 \(|\phi|\le1\)，定义
\[
 H_\phi(c,z)=\int_0^1 E_{G_0}
       \phi'(c+t z+\sqrt{1-t^2}G_0)\,dt .
\]
暂取 \(\phi\) 紧支撑。对 \(t\) 求导再作高斯分部，
\[
 zH_\phi-\sigma^2\partial_zH_\phi
       =\phi(c+z)-E\phi(c+G_0),\qquad
 |H_\phi|+|\partial_zH_\phi|+|\partial_c H_\phi|\le C .
 \tag{ND7}
\]
最后的常数不含 \(\phi\) 的导数。一次高斯分部给 \(|H_\phi|\le C\int_0^1(1-t^2)^{-1/2}dt\)。对 \(z>0\) 将第一式乘 \(e^{-z^2/(2\sigma^2)}\) 积分到正无穷，得到 \(|z H_\phi|\le2\)。负半轴从负无穷积分。故 \(\partial_z H_\phi\) 有界。剩下的差 \(\partial_cH_\phi-\partial_zH_\phi\) 含 \(1-t\)，两次高斯分部后用 \(\int_0^1(1-t)/(1-t^2)\,dt=\log 2\)。这避免了单独对 \(\partial_c H_\phi\) 的绝对积分发散。

将 \(\phi\) 换成 \(\phi_O\)，先取关于 \(O\) 的有限可测分片。向量 \(B\) 不改变任何被读原边，故对每个固定 \(O\) 沿其余原边作分部，无需微分分片。把 ND7 的 \(c,z\) 置为 \(C_P,Z_P\)，得
\[
 \begin{split}
 E[\phi_O(Y)-\phi_O(C_P+G_0)]
 &=E[(\langle B,\nabla Z_P\rangle-\sigma^2)\partial_z H_{\phi_O}
             +(a_P-\langle B,\nabla Z_P\rangle)\partial_c H_{\phi_O}],\\
 |\text{右端}|&\le C(\lambda+\beta^4/\sqrt V+q/V).
 \end{split}                                                        \tag{ND8}
\]
这里 \(C_P=Y-Z_P\) 的导数是两个收缩之差。用 ND4–6 即得第二行。有限矩形代数对两份有限联合律之和在测度意义稠密，在每一块上以光滑函数近似实坐标的事件指示即可取全变差。最后按同场耦合用
\(d_{\rm TV}(N(c,\sigma^2),N(d,\sigma^2))\le |c-d|/(\sqrt{2\pi}\sigma)\)
及 ND4，把 \(C_P\) 换回同一份 \(C_0\)，得 ND2。

## 4　双份读数和一个无量纲下端

取 \(O=A\) 为真两片号。记 \(\nu_j=\mathcal L(C_0,A=j)\) 为**未归一**分布，\(\varphi_v\) 为方差 \(v\) 的中心高斯密度。两份原圆独立启动，\(y=Y_1+Y_2\)。令 \(f_{jk}(y)\,dy\) 是无序异号 \(\{j,k\}\) 和总值的联合子律，\(f(y)\) 是完整总值的密度。ND2 右端记为 \(\tau\)。则
\[
 \widetilde f_{jk}=2\varphi_9*\nu_j*\nu_k\quad(j<k),
 \qquad \widetilde f=\varphi_9*\left(\sum_j \nu_j\right)^{*2},
 \qquad
 \sum_{j<k}\|f_{jk}-\widetilde f_{jk}\|_1+
       \|f-\widetilde f\|_1\le 8\tau .
 \tag{ND9}
\]
这是先取两份联合律再推前。费用不乘号对数。设 \(L_r(y)\) 为给定总值后能用 \(r\) 项无序异号名单收集到的最大概率，空质量点任意定义。带波浪号的量用上式近似律。则
\[
 \int f(y)\sup_{r\ge0}|L_r(y)-\widetilde L_r(y)|\,dy\le8\tau .
 \tag{ND10}
\]
分子用前项总一范，分母改动用 \(\widetilde L_r\le1\)。公式同时包括可按壳选的名单长度。没有对某一给定的罕见总能量作密度除法估计。应用见 [同壳计数](SUM.md)。

