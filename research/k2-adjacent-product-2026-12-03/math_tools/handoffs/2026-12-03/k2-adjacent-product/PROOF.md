# 相邻磁面乘积的原得分、重分配和条件投影

## 1　保持传播源

设普通各向同性 SU(2) Wilson 作用，时间真空，空间周期至少四，横向周期为偶数。用同盒正归一转移 \(P\)，切片空间体积 \(V\)，固定 \(h=a\)。令 \(p_{i\mu}\) 为单位方环半迹，\(r_{i\mu}\) 为沿 \(\mu\) 高二格的矩形半迹。对 \((i,j,\mu)=(x,y,z)\) 取
\[
 (M,R,Q)=V^{-1/2}\sum_x\Big[(p_{i\mu}(x),r_{i\mu}(x),
 p_{i\mu}(x)p_{i\mu}(x+\hat\mu))-(i\to j)\Big].
\]
沿用[上轮定义](../k2-rectangle-mask/PROOF.md)的电面差 \(E_{i-j}\)，
\[
 F_t=E_{i-j}(t)-E_{i-j}(t+1)+(M_t-M_{t+2})/2,\quad
 v=E[F_0\mid X_0],\quad J=(M+R)/64,\qquad y=P(Pv-J).
\]
\(X_0\) 是完整中央空间片。乘积 \(Q\) 只进入检验词。保留 \(N_2\) 中原来的 \(J\)、符号、归一和臂长。

释放 \(x+y\) 偶的所有 \(\mu\) 向整列。\(W\) 包括其余所有链接和全部时间链接，\(X\) 为所选列的中央链接，\(W,X\) 决定 \(X_0\)。给定 \(W\) 时各列独立。以下 \(e\) 只走选中色。一张面触及一个选中边，连续两张面同侧触及两个。四元数 \(u=U_e\)，令 \(d_{e,k}\) 为未除 \(\sqrt V\) 的词 \(k\) 关于该边的线性系数，\(H_e\) 为真实六钉和。令
\[
 S_{e,k}=\frac{3u\cdot d_{e,k}+\beta[(u\cdot d_{e,k})(u\cdot H_e)-d_{e,k}\cdot H_e]}{\sqrt V},
 \qquad S_t=\sum_e(S_{e,M},S_{e,R},S_{e,Q})^\top_t.
\]
对每个有向横向邻居 \(\nu=\pm i,\pm j\)，符号为 \(\sigma_{\pm i}=1,\ \sigma_{\pm j}=-1\)。令 \(a_\nu(e)\) 为从 \(e\) 起点绕反侧边到 \(e\) 终点的三边钉。则
\[
 d_{e,Q}=\sum_\nu\sigma_\nu a_\nu(e)
 \sum_{\delta=\pm1}U_{e+\delta\mu}\cdot a_\nu(e+\delta\mu).
\]
每次出现均求导。\(H_e\) 不含其他选中中央边。球面分部积分给
\(E[S_{e,k}\mid\text{除 }e\text{ 外全部原场}]=0\)。

分解 \(S_0=S^0+S^-+S^+\)，后两项只含各自的时间钉。时间反射和给定 \(X_0\) 的两臂独立性给
\[
 j=E[yS_0]=\tfrac12E[(F_2-J_1)(S^0+2S^-)+(-F_{-4}-J_{-1})(S^0+2S^+)] . \tag{1}
\]
此处负臂只对 \(F_{-4}\) 和 \(J_{-1}\) 分别取负。给中央片，两臂中每个第一个因子的条件均值都为 \(y\)。若把同向力配到同一臂，内噪相关可引入偏差。\(G=E[S_0S_0^\top]\)，\(H=E[S_0S_1^\top]\) 对称，间隔大于一格的得分配对消失。对 \(t\ne0\)，在该片选中边上分部积分给 \(E[S_t\mid W,X]=0\)。

## 2　原场正交余量

对 \(O=(M,R)\)，若 \(G_{OO}>0\)，中央未掩码得分的正交方向为
\[
 w_*=\binom{-G_{OO}^{-1}G_{OQ}}{1},\quad
 G_\perp=G_{QQ}-G_{QO}G_{OO}^{-1}G_{OQ},\quad j_\perp=w_*^\top j .
\]
在 \(G_\perp>0\) 时，\(y\) 到中央三得分张成空间的投影平方相对旧两得分恰增加 \(j_\perp^2/G_\perp\)。这里计原场的全交叉成本。掩码、过滤和平移后若要谈同样的投影增量，须用相应的新 Gram 重新做 Schur 补。[独立下界](FLOOR.md)保证原场确有新方向。其响应仍可能为零。[controls.py](controls.py) 给出旧词响应为正且新增响应为零的精确对照。

## 3　固定原得分的掩码分配

以下取固定实向量 \(w\)，写 \(A_e=w^\top S_{0,e}\)，\(S=\sum_e A_e\)，\(G_w=E S^2\)。给定 \(W\) 投公平方向币，随后条件独立命中，概率为
\[
 p_e^\pm=.2402907280+.019(|H^{\rm sp}_{e,\pm1}|^2-1/64-10^{-9})_+,\quad
 \rho_e=(p_e^++p_e^-)/2,\quad h_{ef}=1-\tfrac12\sum_{\sigma=\pm}(1-p_e^\sigma)(1-p_f^\sigma).
\]
\(H^{\rm sp}\) 是四空间钉和，故上述概率只读墙。\(I_e\) 表示命中，\(L\) 记录币和全部命中，\(\mathscr B=\sigma(W,L,X_{\rm 未命中})\)，\(\mathscr F\) 为全部原场。沿用[已证钉界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03)在 \(\beta=2.299188\) 的比较。若 \(E[Z\mid\mathscr B]=0\)、\(E[yZ]=w^\top j\)，则对正成本
\[
 \frac{|w^\top j|^2}{E Z^2}\le D_p(y):=E\operatorname{Var}(y\mid\mathscr B)
 \le {\cal D}(y)\le\langle y,(I-P^2)y\rangle. \tag{2}
\]
代入原 \(N_2\) 行只能取一半。零成本时响应也为零。

首先用 \(Z_c=\sum_e I_e A_e/\rho_e\)。置 \(d_e=(p_e^+-p_e^-)/(p_e^++p_e^-)\)。先给定原场，对币和命中取期望，得
\[
 K_c=E Z_c^2=G_w+E\sum_e(\rho_e^{-1}-1-d_e^2)A_e^2+
 E(\sum_e d_e A_e)^2 .
\]
最后一项保留共享币产生的异边协方差。

令 \(\mathscr Y\) 为除 \(X\) 外的全部原场。给定 \(\mathscr Y\)，各中央边为独立六钉热浴。将 \(A_e\) 中每个伙伴边 \(U_f\) 拆成 \(m_f=E[U_f\mid\mathscr Y]\) 和 \(U_f-m_f\)，得到单边项 \(a_e\) 和每对的双中心项 \(B_{ef}\)。\(B_{ef}\) 要将来自两端的贡献先相加再平方。因各端在自身坐标上条件均值为零，每项支撑至多二边。故 \(S=\sum_e a_e+\sum_{e<f} B_{ef}\) 且分量条件正交。取
\[
 Z_Y=\sum_e I_e a_e/\rho_e+\sum_{e<f}{\bf1}_{I_e\vee I_f}B_{ef}/h_{ef},\qquad
 K_Y=G_w+\Gamma_Y,\quad
 \Gamma_Y=E\sum_e(\rho_e^{-1}-1)a_e^2+E\sum_{e<f}(h_{ef}^{-1}-1)B_{ef}^2 . \tag{3}
\]
逐掩码对未命中坐标条件化即可验证中心性。两种分配都满足 \(E[Z\mid\mathscr F]=S\)。式 (3) 在要求给定 \(\mathscr Y,L,X_{\rm 未命中}\) 仍中心化时最优，逐支撑用 Cauchy 即得。只要求给定 \(\mathscr B\) 时，[原式 (4)](../k2-rectangle-mask/PROOF.md) 使用 \(g=E[S\mid W,X]\) 的整列边际正交分解，可有更低成本。

## 4　改变原场得分的条件投影

只从全部原场移去所选列在 \(t=\pm1\) 的空间链接，保留的信息记作 \(\mathscr C\)。它包含 \(W,X\)。这批移去的链接彼此不共面，在给定 \(\mathscr C\) 时条件独立。对于任一六钉 \(H\)，设 \(n=H/|H|\)，\(r=\beta |H|\)，\(s=I_2(r)/(r I_1(r))\)。归一分布正比于 \(\exp(r n\cdot u)\)，有
\[
 E[u]=rsn,\qquad \operatorname{Cov}(u)=sI+(1-4s-r^2s^2)nn^\top ,
\]
在 \(r=0\) 时 \(s=1/4\)，轴任取。由 \(S^3\) 分部积分，或对归一积分求导即得。令 \(\tilde S=E[S\mid\mathscr C]\)，\(D_e=A_e-E[A_e\mid\mathscr C]\)，\(D=\sum D_e\)。时间钉是各邻片链接的正交搬运，\(A_e\) 对每个时间钉的系数为
\(b_e=\beta[(u\cdot d)u-d]/\sqrt V\)，其中 \(d=\sum_k w_k d_{e,k}\)。
故 \(\Delta_e=E[D_e^2\mid\mathscr C]\) 为正、负两侧搬运协方差对 \(b_e\) 的二次型之和，\(\Delta=E\sum_e\Delta_e=E D^2\)。

取 \(Z'=Z_Y-D\)。因币和命中只读 \(W\) 及外部独立随机数，
\(E[D\mid\mathscr B]=0\)，\(E[yD]=0\)。又 \(Z_Y-S\) 正交于所有原场函数，所以
\[
 E[Z'\mid\mathscr F]=\tilde S,\qquad E[Z'\mid W,X]=g,\qquad
 E[(Z')^2]=G_w+\Gamma_Y-\Delta. \tag{4}
\]
本式保持原有的掩码随机误差，改变未掩码得分。另一个合法选择是 \(E[Z_c\mid\mathscr C,L]\)。条件于 \(\mathscr C,L\)，不同 \(D_e\) 正交，故成本为 \(K_c-E\sum_e\Delta_e/\rho_e\)。这两笔节省来自不同构造，不能相加。把式 (3) 的 \(\Gamma_Y\) 直接换成投影后得分的六钉双边分解一般没有依据，投影后的支撑需要重新检查。
