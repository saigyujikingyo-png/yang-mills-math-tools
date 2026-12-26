# 给定交区后，原号换得多快

2026-12-17，EW14–26。沿 [EW1–13](ENDPOINT.md)。以下对每个 \(j\in J_*\) 及每个辅助时间 \(s>0\) 同时成立。\(s\) 不表示物理热长。

## 1　预给记录和下端

在对径点厚度 \(w\le b/2\) 的闭带内选一份记录 \(C\)，可用其中任意预定原边的可测函数。允许各个 \(j\) 用完全不同的读法与支撑。按时间平移 \(t_h\) 得 \(C_h\)。设确定格点函数 \(0\le a\le1\) 在所有 \(C_h\) 的读取边起点为一，在所有源组的切口边起点为零。切口边指到某个 \(t_h\) 的整数时间环距在 \([i-1,o+1]\) 的边，见 EW4。设
\[
  D(a)=L^{-2}\sum_x\sum_{\mu=0}^3|a(x+e_\mu)-a(x)|^2 .
 \tag{EW14}
\]
总和在四维格点上。逐号 \(a\) 可以不同。记
\[
 \begin{gathered}
 q_\pm(C)=E_j(Y_\pm\mid C),\quad e(C)=E_j(\psi_j(V)\mid C),\\
 M(C)={\bf1}_{\max(q_-(C),\,q_+(C),\,e(C))\le r/X},\quad 1\le r\le X,\\
 u_j(C)=E_j[M(C)Y_-Y_+],\quad
 R_j(C)=E_j\operatorname{Var}_j(\psi_j(V)\mid C),\quad
 \mathfrak i_j(C)=I_{P^{(j)}}(Y_-;Y_+\mid C).
 \end{gathered}\tag{EW15}
\]
\(r\) 暂省在 \(M,u_j\) 的记号中。若 \(C\) 只读 \(V\)，三份条件均值相等，此时 \(M\) 只用 \(q_+(C)\)。定义
\[
 p_j(s)=\Pr_\rho\{A(U_s)\ne j\mid A(U_0)=j\}
       =\langle I_j,(1-e^{-sH_0})I_j\rangle/p_j ,
\]
这里 \(U_s\) 按辅助扩散运行，右侧分母 \(p_j\) 仍为原边缘。则
\[
 \boxed{\quad
 p_j(s)\le\frac K r+
 \frac{Ks}{XL^2\ell}
 \left[Xu_j(C)+X^{-1}+X\varepsilon_w+
                \frac{X\ell}{r}D(a)\right],\qquad \varepsilon_w=w/L .
 \quad}\tag{EW16}
\]
其中
\[
 \begin{split}
 Xu_j(C)&\le K\big[r/X+X R_j(C)+X\varepsilon_w\big],\\
 Xu_j(C)&\le K\left[\frac rX+\sqrt{r\mathfrak i_j(C)}
       +\frac{X\mathfrak i_j(C)}{\log(2+X^2\mathfrak i_j(C)/r)}\right].
 \end{split}\tag{EW17}
\]
这两条可择小使用。第一条也可将 \(R_j(C)\) 换成任意给 \(C\) 的均方预测误差。

## 2　只在微分过的试量外乘一个硬条件

按 [EC10–14](../physical-echo174/BRIDGE.md) 和 [EX100–102](../physical-press169/TRIPLE.md) 给各个 \(J_{hj}\) 作试量 \(v_{hj}\)。具体地，空间边层取到 \(t_h\) 的时间距离，时间边层取两端较小者。内侧取第 \(k\) 层及以内，\(i\le k<o\)。每一跨面切成同始终点的三边、单边积 \(x,y\)，给原场后插入
\[
 Z_p=(1-\theta)x+\theta y+
      \sqrt{\theta(1-\theta)/\beta}\,N_p,\quad
 \zeta=\Pr(J_{hj}=1\mid Z),\quad
 v_{hj}=E_*\int_0^\zeta
       \frac{{\bf1}_{1/2<t<1-\epsilon}}{(1-t)(\ell/3)}\,dt,
 \qquad \epsilon=X^{-1/3}/2 .
 \tag{EW18}
\]
\(N_p\) 独立标准四维高斯。\(E_*\) 给原场后在上述整数区间均匀取 \(k\)，在 \((0,1)\) 均匀取 \(\theta\)，并平均高斯。\(Z\) 收全部跨面，计算 \(\zeta\) 时固定 \(k,\theta\)。由 \(|x-y|^2/2=1-\Re P_p\)，乘噪声密度后为两个热核的乘积乘常数。给 \(Z\) 后内外独立。对只读该组外壁带以外的有界 \(Y\ge0\)，EC11 的热积分和 EC13–14 给
\[
 \begin{split}
 L^2\ell\, E_\rho Y|{\cal D} v_{hj}|^2&\le K E_\rho YJ_{hj},\\
 E_\rho(1-J_{hj})v_{hj}^2&\le K/X^2,\qquad
 E_\rho G_{hj}\le K X^{-5/3},\quad
 G_{hj}=J_{hj}(1-v_{hj})^2 .
 \end{split}\tag{EW19}
\]
第一式用 \(Y\) 作外权，实际只在一个后验积分一次
\(\int (1-t)|\partial_t v_{\rm scalar}|^2dt=3/\ell\)。
后两式用另一组 \(J_{lj}\) 作外部预测，误差按 EW6 为 \(O(X^{-2})\)。这些 \(v_{hj}\) 的配置梯度支撑在 EW14 的切口边上，彼此不交。时间读数不碰其他组的切口。

在每组宽 \(z=2o/L\) 的真带上，按 EC3、EC8 和 EW6 的同一次筛号，
\[
 \|K_{G_{hj}}\|_{\rm HS}^2
 \le 2X_c E_\rho G_{hj}+ b_z(J_{hj}) \le K X^{-2/3},\qquad
 E_\rho\prod_{l\in S}G_{lj}\le K X^{-3}\quad (|S|=6).
 \tag{EW20}
\]
这里 \(K_G=W_z\circ E(G\mid\text{两端片})\)，\(b_z(J)\) 是以同一条件权积 \((W_z-W_{1-z})^2\)。六个插入落在同一圆上的原迹，取两项作 HS 配对，其余取算子范数，空隙长至少 \(1/14-2/29-O(1/L)>0\)。最后除 \(X_c\)。未按独立事件相乘。

置
\(F_j=1-\prod_{h=0}^{13}(1-v_{hj})\)，
\(M_j=\prod_{h=0}^{13}M(C_h)\)，
其中后三式按源平移并保持同一报告。则
\[
 \begin{gathered}
 \|F_j-I_j\|^2\le Kp_j/X,\qquad
 \|(1-M_j)F_j\|^2\le K p_j/r,\\
 L^2\ell\,\|M_j{\cal D}F_j\|^2
      \le Kp_j[u_j(C)+X^{-2}+\varepsilon_w].
 \end{gathered}\tag{EW21}
\]
第一式按 \(I_j,J_{0j},\ldots,J_{13,j}\) 是否一致分开。全零用 EW19，全一用 EW20，其余用 EW6。第二式在 \(I_j=1\) 上用并集，先以 \(J_{hj}\) 换 \(I_j\)，再用 \(E_j[q_-+q_++e]=3q_j\le K/X\) 和 Markov。\(M_j\) 只乘在已求出的梯度上。

证明第三式。对第 \(h\) 个梯度，去掉除 \(M(C_h)\) 之外的掩码。余下权
\(
 M(C_h)\prod_{l\ne h}(1-v_{lj})^2
\)
只读该组的外壁带以外。它可以读另一些 \(v_{lj}\) 所用的边。由 EW19，费用乘 \(L^2\ell\) 后至多为 \(K\) 倍的
\[
 E_\rho J_{hj} M(C_h)\prod_{l\ne h}(1-v_{lj})^2.
\]
若某一侧六个近邻都报 \(j\)，用 EW20。其余只需控制 \(T_j E_j[M(C){\bf1}_{D_-^{\rm near}}{\bf1}_{D_+^{\rm near}}]\)，已把源移回零点。

给 \(\mathcal H_w\) 后两臂独立。令 \(d_\pm=E_j({\bf1}_{D_\pm^{\rm near}}\mid\mathcal H_w)\)，\(b_\pm=E_j({\bf1}_{E_\pm}\mid\mathcal H_w)\)，沿 EW11、13 有 \(0\le d_\pm\le\pi_\pm^w+b_\pm\)。逐点用
\[
 d_-d_+\le\tfrac12(d_-^2+d_+^2)
 \le 2\pi_-^w\pi_+^w+(\pi_-^w-\pi_+^w)^2+b_-^2+b_+^2 .
 \tag{EW22}
\]
由于 \(M(C)\) 已给定，乘它积分时第一项正好给 \(2u_j(C)\)，后三项合计至多 \(K(X^{-2}+\varepsilon_w)\)。这证明 EW21。给定厚壁以后不能直接令两臂失败率相等。

## 3　确定的空间权让硬条件避开分部

沿 [EX1、7](../physical-einstein168/SLICE.md)。令 \(m(\lambda)=\sqrt{1-e^{-s\lambda}}\)。对任一全平移及点规不变的单位标量 \(z\)，取
\(v={\cal D}H_0^{-1}m(H_0)z\)，常数根取零。则
\(\|v\|^2\le s,\ {\cal D}^*_\rho v=m(H_0)z,\ \|m(H_0)z\|\le1\)。
在每条边起点取 \(a_e=a(x_e)\)。有
\[
 \|{\cal D}^*_\rho(av)\|^2
 \le L^{-4}\sum_x a(x)^2 + 18(s/L^2)D(a).
 \tag{EW23}
\]
确实精确一形式的 Hodge 恒等式给上端
\(\langle a^2v,H_1v\rangle-\sum_{e<g}(a_e-a_g)^2
 E_\rho\langle v_e,(\nabla^2 S)_{eg}v_g\rangle\)。
第一项按全平移平均。第二项仅共面异边非零，块范数至多一，每行至多十八项。共面起点相隔至多两步，平移平均的权差平方至多
\(2L^{-4}\sum_{x,\mu}|\Delta_\mu a|^2\)。
无序对及 \(2xy\le x^2+y^2\) 给 EW23。先用有限谱再闭合。这一步没有依场选择 \(a\)。

利用 \(a=1\) 于掩码所用边，\(a=0\) 于 \({\cal D}F_j\) 支撑，
\[
 \langle {\cal D}^*_\rho v,M_j F_j\rangle
    =\langle v,M_j{\cal D}F_j\rangle+
       \langle {\cal D}^*_\rho(av),(M_j-1)F_j\rangle .
 \tag{EW24}
\]
证明先对 \((1-a)v\) 分部。可取只读掩码边的有界光滑逼近并几乎处处收敛，微分掩码项恒为零，余项支配收敛。再用
\(\langle{\cal D}^*_\rho(av),F_j\rangle=0\)。
第二项因而只付掩码删掉的部分。

以 EW21、23 代入 EW24，将 \(M_jF_j\) 换回 \(I_j\)，误差至多 \(K\sqrt{p_j/r}\)。对上述 \(z\) 取上确界得到 \(\|m(H_0)\Pi_{\mathscr G} I_j\|\) 的界。由 \(H_0\) 对称性和 EW6，去掉 \(\Pi_{\mathscr G}\) 至多再付 \(K\sqrt{p_j/X}\)。平方除 \(p_j\) 得 EW16。若直接对 \(M_jF_j\) 取 Dirichlet 型，则硬掩码通常不在型域内。

## 4　两种实测上端

用 \(\pi_-^w\pi_+^w\le[(\pi_-^w+\pi_+^w)/2]^2\)。从均值中减去 \(e(C)\)，用 EW11 和平方三角。\(E_j M e(C)^2\le (r/X)q_j\le Kr/X^2\)，得 EW17 第一式。对第二式置 \(b_j=E_j M q_-(C)q_+(C)\le Kr/X^2\)。联合律与按 \(C\) 的条件边缘积只保留 \(M=Y_-=Y_+=1\)。由对数和及 [EC48](../physical-echo174/BITS.md)，
\[
 \mathfrak i_j(C)\ge \tfrac12 (u_j-b_j)_+\log\!\left(1+
                                \frac{(u_j-b_j)_+}{b_j}\right).
 \tag{EW25}
\]
若 \(b_j=0\) 则 \(u_j=0\)。在 \(x\le1\) 时 \(x\log(1+x)\gtrsim x^2\)，在 \(x\ge1\) 时它至少为常数乘 \(x\log(2+x\log(1+x))\)。分段反解即得 EW17。这里无需假设给 \(C\) 后协方差非负。

记 \(D_*=\sup_{j\in J_*}D(a_j)\)，
\(\mathcal R=\sum_{j\in J_*}T_j R_j(C_j)\)，
\(\mathcal I_C=I(Y_-;Y_+\mid B,C_B)\) 用全号，零中心号给固定记录。为避免平移下标歧义，这里 \(C_j\) 专指第 \(j\) 号在零中心的报告。取 \(p(J_*^c)\le1/16\)。先以 \(p_j\) 加权求和 EW16，因 \(p_j\asymp T_j\)，在 EW25 之前按 \(T_j\) 加权作同一次二元化即可使用总的 \(\mathcal I_C\)。代 \(s=m_A\)，取 \(r\) 大于充分大的固定常数，则
\[
 \boxed{\quad m_A\ge
 \frac{c XL^2\ell}{
 r/X+X\varepsilon_w+(X\ell/r)D_*
 +\min\!\left\{X\mathcal R,\sqrt{r\mathcal I_C}
      +X\mathcal I_C/\log(2+X^2\mathcal I_C/r)\right\}} .
 \quad}\tag{EW26}
\]
筛后真 \(R_j\) 也可用全号计算，任一 \(T_j=0\) 的行贡献按零。若容许各号用不同 \(w\)，取它们的共同上界即可。极限只在这张有限格估计之后使用。
