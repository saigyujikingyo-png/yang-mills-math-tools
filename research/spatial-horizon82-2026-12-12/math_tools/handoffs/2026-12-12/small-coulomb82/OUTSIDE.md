# 辛群和偶自旋群的充分时间

使用 [CIRCLE](CIRCLE.md) 的真 Wilson 约定、下层特征 \(\chi\ne1\)、覆盖、低谱和 \(T_{\rm req}=S\max_i T_i/S_i\)。记 \(u=nh\)。本页证明 (E35)，包括任一仍有相应中心特征的有限中心商。先在 [ACTION (A1)](../spatial-action81/ACTION.md) 的平坦商 \(Q\) 上证明作用下端，再对从未进过井的原格正迹使用该页的分段上端。以下 \(P\) 是可逐处换大的 \(L,1+|\log h|\) 多项式。

## 1　沿每条真平坦路分组

取扭转缝 \(\zeta\)，\(\chi(\zeta)\ne1\)。取一条 \(x\in H^1([0,u];Q)\)，两端满足 \(x(u)=\zeta x(0)\)。选一条 \(\chi_i(\zeta_i)\ne1\) 的轴，按 [CRITICAL (D53)–(D54)](../small-coulomb81/CRITICAL.md) 第 1 节将轴向闭室商路等速提升到上层闭室，仍用时间 \([0,u]\)。记该角路为 \(X\)，其两端相差被拉回特征检测的某中心步 \(z\)，且
\[
        \tfrac12|\dot x|_Q^2\ge \tfrac12 l_i^2|\dot X|^2,\quad
         D(x)\ge U_i(X),\qquad l_i=\sqrt V/L_i .
\]
\(D(x)\) 是原格协变频率差。提升只作用在一条轴的共轭类上，原平坦分支可以不兼容或不共环面。

将角路分为下列有限组 \(j\)，给每组动能 \(K_j\) 和势 \(V_j\)。

* \(C_r,\ r\ge3\)，用 [PAIR (E14)](PAIR.md) 的反序各对和可能的中项。每对取 \(V_{\rm pair}\)，\(Q_j=2(r+1),\ b_j=1+1/r\)。中项取 \(V_{\rm mid}\)，\(Q_j=r+1,\ b_j=1\)。
* \(D_r,\ r\ge4\)，若拉回轴特征在向量步上为一，则 \(z\) 为自旋步。按 [PAIR 第 4 节](PAIR.md)，每对用 \(Q_j=2(r-1)\)，中项用 \(Q_j=r-1\)，取一维势 \(V_j=Q_j\Phi_i(p)\)，全部 \(b_j=1\)。\(D_4\) 的其他特征经 [VECTOR 第 3 节](VECTOR.md) 也如此处理。
* \(D_r,\ r\ge5\)，若拉回轴特征在向量步上非平凡，用 [VECTOR (E22)](VECTOR.md) 的单组中心球。取 \(K_j=l_i^2|\dot X|^2/2,\ V_j=U_i(X),\ Q_j=4(r-1),\ b_j=1\)。\(z\) 也可以是被检测的自旋步。

故有
\[
 \begin{split}
    \tfrac12|\dot x|_Q^2+D(x)&\ge
               \sum_j(K_j+V_j)+D(x)-U_i(X),\\
   S_j&=c_i Q_j J_{0,i},\quad \sum_j S_j=S_i .
 \end{split}                                                       \tag{E32}
\]
\(S_i\) 始终取该轴的最短被检测步。每组保留如下共同性质。存在
\(q_j^{\rm top}=Q_j\Phi_i(\pi)/b_j\)，在
\(0<q\le q_j^{\rm top}\) 上取
\[
     2H_j(q)=(S_j-b_j T_i q+\epsilon q^2)_+,\qquad
                   \epsilon\ge 1/P,\qquad H_j(q_j^{\rm top})=0 .
\]
可对各组取同一充分小的 \(\epsilon\)。若 \(H_j>0\)，组权 \(a_q\) 在 \(V_j<q\) 为零，且在 \(a_q>0\) 处有
\(\big|\tfrac{d}{dt}a_q\big|\le2\sqrt{K_j(V_j-q)_+}\) 几乎处处。这正是 (E17) 或一维、球形的相同斜率条件。每一组只需在自身折叠域上满足此式。

## 2　将一个费用放在最外对上

记 \(\underline V_j=\min_{[0,u]} V_j\)。对 \(q\in[\underline V_j,q_j^{\rm top}]\)，有
\[
 \int_0^u(K_j+V_j)\,dt
    \ge 2H_j(q)+u q-\int_0^u(q-V_j)_+\,dt.                          \tag{E33}
\]
先对 \(q>\underline V_j\) 证明。按中心作用将角路延长，取该组势最低处切开，周期积分不变。每一对和中项的 \(p\) 在两端互为 \(2\pi-p\)，故穿过 \(p=\pi\)，必碰平台。中心球组的两端在不同中心球中，亦须碰平台。这里仅当 \(H_j>0\) 才需要讨论，若起点就在平台且 \(V_j<q\)，由斜率条件已是矛盾。两端的权皆为零，总变差至少为 \(2H_j(q)\)，在零权上导数几乎处处为零。用
\(K_j+(V_j-q)_+\ge 2\sqrt{K_j(V_j-q)_+}\)
即得。令 \(q\) 下降取等得到端点。若 \(\underline V_j\ge q_j^{\rm top}\)，则用 \(q=q_j^{\rm top}\) 直接成立。

选择一个指定组 \(j_0\)，在有反序对的情形选最外对 \(p=y_1+y_r\)，在球形情形选该单组。有逐点估计 \(U_i(X)\le P V_{j_0}\)。对反序对，令 \(s=\min(p,2\pi-p)\)。排序保证全部 \(y_j\) 距同一个端点 \(0\) 或 \(\pi\) 至多 \(s\)。于是每个根角模 \(2\pi\) 至多 \(2s\)，故 \(U_i\le P s\)。另一方面 \(V_{j_0}\ge c'\Phi_i(s)\ge c''s/L_i\)。对中心球组则是恒等。

在真平坦表上，[ROOTS (1020)](../small-flat71/ROOTS.md) 与 [AXIS (2)](../spatial-flux76/AXIS.md) 给 \(D(x)\ge\min(1,\mathfrak d(x))/P\)。事实上总有某轴的一份伴随角达到 \(\min(1,\mathfrak d(x))/P\)，用该轴的单色势即可。于是存在固定多项式 \(P_1\)，使 \(q_0=R/P_1<\min_j q_j^{\rm top}\)，并且
\[
                 \mathfrak d(x)\ge R/2
        \quad\Longrightarrow\quad
         D(x)-U_i(X)\ge(q_0-V_{j_0})_+ .
\]
只在 \(V_{j_0}<q_0\) 时才需用 \(U_i(X)\le P V_{j_0}\)，取 \(P_1\) 大于这些多项式的固定倍乘积即够。

对每组用 \(q_j=\min(\underline V_j,q_j^{\rm top})\)，仅将 \(q_{j_0}\) 增至至少 \(q_0\)。各组独立切开，只在同一原时间轴上合并积分。记 \(\theta_i=S/S_i\le1\) 且 \(\theta_i\ge1/P\)，
\(m_R(x)=|\{t:\mathfrak d(x(t))<R/2\}|\)。用
\(2H_j(q)\ge\theta_i(S_j-b_jT_iq+\epsilon q^2)\)
和 (E32)–(E33) 得
\[
  \boxed{\quad
   \int_0^u(\tfrac12|\dot x|_Q^2+D(x))\,dt
    \ge S+\sum_j\big[(u-\theta_i b_jT_i)q_j+
                            \theta_i\epsilon q_j^2\big]-q_0 m_R(x).
  \quad}                                                           \tag{E34}
\]
这一步不要求各组角势同时取到最低点。尤其 \(u\ge(\max b_j)T_{\rm req}\) 时中括号全部非负。对无支架要求的平坦路，直接不提高 \(q_{j_0}\) 即得总作用至少 \(S\)。

## 3　回到原 Wilson 转移

取 \(4\le L_i\le L=h^{-o(1)}\)，任一非平凡中心特征 \(\chi\)，\(n\) 至多为 \(1/h\) 的固定多项式。对固定 \(D>0\)，
\[
 \boxed{\quad
  \frac{Z_\chi(B_h)}{Z_0(B_h)}=n\delta_\chi(1+O_D(h^D))
 \quad\text{若}\quad
 \begin{cases}
   nh\ge(1+1/r)T_{\rm req}, & C_r,\ r\ge2,\\
   nh\ge(1+h^\tau)T_{\rm req}, & D_r,\ r\ge4,\quad 0<\tau<1/30 .
 \end{cases}
 \quad}                                                           \tag{E35}
\]
\(C_2\) 直接用 [RANK (E13)](RANK.md)。其余情形，\(u\ge2T_{\rm req}\) 已有 [DIRECTION (D51)](../small-coulomb81/DIRECTION.md)，故只须考虑 \(1/P\le u\le P\)。
对 \(C_r\) 取 (E24) 的 \(\alpha=3/50\)，可用其中的 \(\tau=1/100\)，对 \(D_r\) 取 \(\alpha=1/10\)，用 (E35) 的 \(\tau\)。两者都已满足 (E25)。以下在**下层**直接估计补迹。

在 [ACTION (A3)](../spatial-action81/ACTION.md) 中保留每片 \(\mathfrak d>R\)，这是补压缩的精确条件，末端规变和中心缝不改变它。按该页第 1 节取充分大的 (A4) 门槛，可使尾质量小于 \(e^{-(S+1)/h}\)，因 \(S\le P\)。在第 3 节的 (A8)–(A9) 只取可由这些路径实现的网表。每个分段端点的平坦网点与原片的轨道距至多 \(P h^{1/4}\)，所以 \(\mathfrak d\ge3R/4\)。其他步骤均放开避井限制，得到同一上端，误差仍为 \(O_*(h^{1/8})\)。

用 (A9) 中各段的匀速最短路作平坦插值 \(x\)。若该段进入 \(\mathfrak d<R/2\)，由 \(\mathfrak d\) 的 Lipschitz 界，段长 \(d_j\ge R/P\)。段时长 \(\Delta_j\le3h^{1/8}\)，且 \(\sum d_j^2/\Delta_j\le P\)。故
\[
         m_R(x)\le P h^{1/4}/R^2,\qquad
                q_0 m_R(x)\le P h^{1/4}/R .
\]
没有假定插值整段都避开井。

* 对 \(C_r\)，\(R=h^{27/500}\)。在 (E34) 至少保留 \(\theta_i\epsilon q_{j_0}^2\ge h^{27/250}/P\)，因 \(27/250<1/8\) 且 \(27/250<1/4-27/500\)，压过全部误差。
* 对 \(D_r\)，\(R=h^{9/100}\)。保留 \((u-\theta_i T_i)q_{j_0}\ge h^{9/100+\tau}/P\)，因 \(9/100+1/30<1/8<1/4-9/100\)，仍有严格净额。

由此原补迹除 \(\lambda_0^n\) 后至多为 \(\exp[-(S+h^{1/8}/P)/h]\)，包含固定数目的全部被检测缝。\(A_\chi\le S\) 由 [ORDER (D1)](../small-bridge78/ORDER.md) 得知，故相对 \(n\delta_\chi\) 超幂小。与 (E25) 合并即证 (E35)。

## 4　锐性与最终平台

(E34) 对无支架路取 \(q_0=0\)，故 [CRITICAL (D56)](../small-coulomb81/CRITICAL.md) 的领先时间满足
\[
       \max_{S_i=S}T_i\le T^\sharp_\chi\le
       \begin{cases}
          (1+1/r)T_{\rm req} & C_r,\\
          T_{\rm req} & D_r .
       \end{cases}
\]
对 \(D_r\) 若只有一组 \(Q_i\)，即无向量、自旋两种不同长度的轴同时参选，则两端相等。由 [PULSES](../spatial-action81/PULSES.md) 对任一更短时间有严格领先亏损。\(D_r\) 混合长短两类时只断言上述上、下端。

对每个固定偶数 \(r\ge2\)，[STATIC (B45)](../small-coulomb80/STATIC.md) 的 \((m,4,4)\) 辛群静止轨道在 \(m\to\infty\) 时给
\(S/(T\,r^2\Phi(\pi))\to1+1/r\)。所以对全部长宽比统一时 (E35) 的这一倍数不可再减小。奇秩辛群尚未由该例得到一致的反向等式。
