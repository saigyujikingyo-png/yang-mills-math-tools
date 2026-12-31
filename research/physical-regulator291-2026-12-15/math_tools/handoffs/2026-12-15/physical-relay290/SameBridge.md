# AR1–2 的证明

沿[首页](Tests.md)的限序和前提。下面的 \(W_v\) 全是同格、同空间、同一校准的真实转移。\(F(v)=\operatorname{Tr}W_v\)，\(F(1)=F(2)=X\)，\(U_v=e^{-cv}W_v\)。用 \(\mu=\mu_T\)。大写 \(F\) 不带参数时才表示桥端片。

保留 [SR4–11](Time.md) 的分色和细网。取 \(q=1024\) 或任一足够大的**固定**二幂，选色前加入所有所需的有限组平移。\(a=s/q\)，\(s=T/(2k)\in[1/2,1)\)，\(r=q/2\)，\(b=ra=s/2\in[1/4,1/2)\)。小写 \(t=3/32\) 是 #282 的桥长，\(4a<t\)。细距 \(a\) 无须整除 \(1/32\)。\(P,P_+\) 先给细整号空、非空，均受 \(3\mu\) 支配。换回原 \(G=J_F\) 时，各有界分数除以 \(L\) 后及事件概率的费用是 \(X^{-1+o(1)}\)。

## 1　同一对端片的变周期比较

记 \(D_{v,w}\) 为长圆 \(\mu\) 相对普通 \(v\) 圆在整段 \([0,w]\) 上的对数似然。给两端后原桥完全相同，因此
\[
 D_{v,w}=\log\frac{F(v)W_{T-w}(x_0,x_w)}
                        {F(T)W_{v-w}(x_0,x_w)} .
\]
令 \(D_0=D_{8a,4a}\)，\(R_0=[D_0]_0^L\)。令 \(D_F^\circ\) 为 \(D_{1,t}\) 对两张端片四步六步环作推前后重新计算的对数似然，\(R_F^\circ=[D_F^\circ]_0^L\)。先保留下列两个有限格式子，
\[
 \begin{aligned}
 E_\mu e^{D_0-D_{2t,t}}
   &=\frac{F(8a)F(T+2t-8a)}{F(2t)F(T)},\\
 E_\mu e^{(D_{2t,t}-D_F^\circ)/2}
   &\le\frac{|G_c|}2\sqrt{\frac{F(2t)}{F(1)}}
                   \left(1+\frac{F(T+1-2t)}{F(T)}\right),
 \quad |G_c|=8 .
 \end{aligned}                                                    \tag{AR3}
\]
第一式先换成 \(2t\) 圆上 \(e^{D_0}\) 的均值。该圆在 \([0,4a]\) 的两端密度含 \(W_{4a}\)，与分母抵消，两个剩余核相乘取迹。

第二式沿 [CT15–17](Center.md) 和 [SR25 前的完整片证明](Loops.md)。\(G_c\) 为第二片三根平坦中心翻转组成的群。记 \(A=W_t\)，\(B=W_{T-t}\)，\(C=W_{1-t}\)，下标 \(g\) 表示将第二端翻转。两张完整片上的点规可独立作用，整体同步中心翻转是两份真律的共同对称。故环像比值是
\[
 e^{D_F^\circ}=\frac{F(1)\sum_g A_gB_g}{F(T)\sum_g A_gC_g}.
\]
保留分母中恒等元给出的 \(AB\)，再用算术几何平均，
\[
 e^{(D_{2t,t}-D_F^\circ)/2}
  \le\sqrt{\frac{F(2t)}{F(1)}}\,
       \frac{\sqrt{\sum_g A_gC_g}}{A}
  \le\sqrt{\frac{F(2t)}{F(1)}}\,
       \frac{\sum_g(A_g+C_g)}{2A}.
\]
按 \(AB/F(T)\) 积分，\(A_g/A\) 与 \(C_g/A\) 的均值分别至多 \(1\) 与 \(F(T+1-2t)/F(T)\)。这是 \(\operatorname{Tr}(\tau_g W_v)\le F(v)\) 对两种真实总长的应用。\(W_v\succeq0\)，\(\tau_g\) 酉。AR3 的两个右端均为 \(O(1)\)，用 A277.2–3 和 \(F(T+h)\le e^{ch}F(T)\) 于 \(h\ge0\)。从而
\[
 E_\mu(R_0-R_F^\circ)_+=O(1),\qquad
 E_\mu(R_F^\circ-[D_{1,b}]_0^L)_+\le1 .                         \tag{AR4}
\]
第二项来自 \(E_\mu e^{D_F^\circ-D_{1,b}}=1\)，因为环记录在整段内。AR3 使短圆从 \(2t\) 改为 1，无需把 \(W_{1-t}\) 当作 \(W_t\)。

## 2　带权上端控制小分母

令 \(Y=Y_0\) 为最初四细弧全同 \(i\in K\) 时的号，否则为星。写 \(\ell_i=\min(L,\log(1/p_i))\)，\(\ell_*=0\)，\(p_i=\langle h,g_i\rangle^2\)，\(\theta=\sum p_i\)。从 [SR17–20](Readout.md) 得 \(E_P|R_0-L+\ell_Y|=o(L)\)。要证
\[
 E_P|R_F^\circ-L+\ell_Y|+E_P|[D_{1,b}]_0^L-L+\ell_Y|=o(L).
                                                                  \tag{AR5}
\]
按 AR4 及 \(P\le3\mu\)，只缺 \(D_{1,b}\) 的上端。以下全部比较保留 \([0,b]\) 内的**完整原场**。写 \(H_i=H_{0,r}(i)\)，\(H=\bigcup H_i\)，\(\nu_{i,r}\) 为 SR9。由 [CT27 的第一步](Slab.md) 得
\[
 \sum_i\|P|_{H_i}-p_i\nu_{i,r}\|_1=o(1),\qquad
 P(Y\ne *, H^c)=o(1).
                                                                  \tag{AR6}
\]
后一式用 SR6 及 \(c b\to0\)。此外 SR5 有 \(\|(U_a-1)h\|\le\sqrt{2ae}\)，\(e=O(\log T/T)\)。令 \(u=e^{-ca}\)。由 \(\|(U_a-u)g_i\|\le\alpha_i\)，
\[
 (1-u)\sqrt{p_i}\le\sqrt{2ae}+\alpha_i,\qquad \sup_{i\in K}p_i=o(1).
                                                                  \tag{AR7}
\]
这里用 \(m\le(\log L)/5\) 和固定 \(q\)。AR7 容许 \(Xp_i\) 极大。

设 \(\gamma_i=X\mu_1|_{H_i}\) 为这一段上的次限制乘 \(X\)，其真权为 \(Q_i(d\gamma_1)\cdots Q_i(d\gamma_r)W_{1-b}(x_r,x_0)\)。对有限测度写 \((\sigma-\tau)_+(1)=\int(d\sigma-d\tau)_+\)。由 \(0\le Q_i^r\le W_b\) 逐点及 \(Q_i^r=\rho_i^rG_i+Z_i^r\) 得
\[
 \begin{split}
 (\nu_{i,r}-\gamma_i)_+(1)
 &\le |1-\rho_i^{2r}|+\|Q_i^r\|_{\rm HS} d_i^r
             +\langle Q_i^r,|W_b-W_{1-b}|\rangle_{\rm HS}.
 \end{split}                                                       \tag{AR8}
\]
具体是把 \(\rho_i^{-r}G_i\) 换为 \(\rho_i^rG_i\)，再换为 \(Q_i^r\)，最后在下端比较时用 \(W_b\ge Q_i^r\)。各步乘同一段真路径权。按 \(p_i\) 合计前两项为 \(O_\infty\)。末项中 \(\|W_b-W_{1-b}\|_{\rm HS}=O(1)\)。把各 \(g_i\) 组成列算子 \(V\)，由 SR4 有 \(\|V\|^2\le C\)，因此
\[
 \Big\|\sum_i p_iQ_i^r\Big\|_{\rm HS}
 \le \|V\|^2\Big(\sum_i p_i^2\rho_i^{2r}\Big)^{1/2}
                     +\sum_i p_i d_i^r=o(1).
\]
这证明 \(\sum_i p_i(\nu_{i,r}-\gamma_i)_+(1)=o(1)\)。它控制集中先验的罕见号。仅知道 \(\mu_1\) 与普通 \(2b\) 圆的 TV 是 \(O(X^{-1/2})\) 不足以保证这一点。

置 \(Q=\sum_i p_i\nu_{i,r}\)。不同号的支撑互斥。在 \(Q\) 下，除 \(o(1)\) 质量外 \(d\mu_1/d\nu_{i,r}\ge1/(2X)\)。又 \(\int\log_+(d\mu/dQ)\,dQ\le1\)，比值限在 \(Q\) 的支撑。故
\[
 \int[D_{1,b}]_0^L\,dQ
      \le \sum_i p_i (L-\ell_i)+o(L).
\]
用 AR6 换回 \(P\)，\(H^c\) 上至多付 \(L\)。结合 AR4 与 \(R_0\) 的已知下端即得 AR5。另由 CT27 比较 \(P_+,\mu_1\) 在该段的 TV 及 \(E_{\mu_1}R_F^\circ\le1\)，有 \(E_{P_+}R_F^\circ=o(L)\)。

## 3　不用网点整除 #282 的端片和中片

任取一条完整细弧内的实际整步 \(0\le v\le a\)。在 \(\nu_{i,1}\) 中，\(x_v\) 的边缘受
\[
             \rho_i^{-1}(W_vg_i)(W_{a-v}g_i)\,dx
\]
支配，因为只撤去了两端的颜色要求。右端总质量为 \(1+\langle g_i,(W_a-Q_i)g_i\rangle/\rho_i\)。在同格非负谱上 \(|y^v-1|\le |y^a-1|\)，故
\[
 \|(W_v-1)g_i\|\le\|(W_a-1)g_i\|\le\alpha_i,\qquad
 \|(\nu_{i,1})_{x_v}-g_i^2dx\|_1
       \le \frac{(3+\alpha_i)\alpha_i+|1-\rho_i|}{\rho_i}.
                                                                  \tag{AR9}
\]
首尾点也可直接用 \(Q_i g_i=\rho_i g_i\)。这只在原整步使用核正性。

在 \(\nu_{i,r}\) 中，用各自完整细弧包住 \(0,1/32,2/32,3/32\) 上需要的片。因 \(q\ge1024\)，相邻支架至少隔一条完整细弧。在每个间隔中以 \(\rho_i^jG_i\) 换掉 \(Q_i^j\)，误差至多 \(C d_i^j\)，其中 \(j\ge1\) 为间隔弧数。对整段任一有界测试先取模，再用 \(g_i\) 的二范及间隔误差的 HS 范数。换后各支架独立，AR9 给出每个片的真边缘误差 \(O_\infty\)。

以下取 \(\liminf\theta>0\)。在 \(P_H=P(\cdot\mid H)\) 下，号 \(I\) 与完整 \(F,Y_{\rm mid}\) 的表到下列理想表的 TV 为 \(o(1)\)，
\[
 \pi(I=i)=p_i/\theta,\qquad
 (F,Y_{\rm mid})\mid i\ \sim\ (g_i^2dx)^{\otimes(2+h)},\quad h=1,2 .
                                                                  \tag{AR10}
\]
这里 \(Y_{\rm mid}\) 指 #282 的一张或两张中片。\(h\) 在 AR10 只计张数。两处空间端片和整张中片按原位置使用，未把缺口平移到别处。

## 4　所有原刀的和在空号支的下端

沿 [#282 SG2–3](../physical-slab282/README.md) 写 \(E_j=A_j B_j C_j\)，\(T_j=A_j C_j\)，\(E_{j+1}=B_j C_j\)，\(T_d=E_d\)。对任何 \(d=1,2,3\)，各 \(T_j\subset G_j\) 在第一空间轴都漏掉宽度固定为正的整条带。以同一套平移和足够细的**固定**空间网调用 [SR15–16](Grid.md) 的单法向情形，\(h=1,2\) 张片均可。由 SR8 和有限字母错位编码，
\[
 \begin{gathered}
 H_\pi(I\mid F)+H_\pi(I\mid Y_{\rm mid})=o(L),\\
 I_\pi(I:(Y_{\rm mid})_{T_j})=o(L)\quad (0\le j\le d).
 \end{gathered}
\]
这里不用 \(\eta^{-d}\) 个小格逐个拼回，也不需要第二、第三法向的墙分数。以下 \(D\) 代表空间区域时，记 \(\sigma(D)=i_\pi(I:(Y_{\rm mid})_D)\)。由 #282 SL7 的逐点恒等式，有
\[
 i_\pi(A_j:B_j\mid C_j,F)
  \ge \sigma(E_j)-\sigma(E_{j+1})-\sigma(T_j)-e_j,
       \quad e_j\ge0,\quad E_\pi e_j=o(L).
\]
具体地，先对 \(i_\pi(A_j:B_j\mid C_j)\) 加上 \(i_\pi(F:D)\) 在 \(E_j,C_j,T_j,E_{j+1}\) 的 \(+,+,-,-\) 组合。因给 \(I\) 后端片与中片独立，每个 \(i_\pi(F:D)\) 等于 \(\sigma(D)-i_\pi(I:D\mid F)\)。这四个条件项的绝对均值至多 \(H_\pi(I\mid F)+2\)，余下需扣的两个负部各至多一。求和后中间的 \(\sigma(E_j)\) 消去，各 \(\sigma(T_j)\) 正部均值 \(o(L)\)，且
\[
 \sigma(E_0)=-\log(p_I/\theta)+\log\pi(I\mid Y_{\rm mid})
                     \ge \ell_I+\log\theta+\log\pi(I\mid Y_{\rm mid}).
\]
因此 \(\sum_j [i_\pi(A_j:B_j\mid C_j,F)]_0^L\) 相对 \(\ell_I\) 的正亏损均值是 \(o(L)\)。

将理想律换回真实 \(P_H\)。对所用任一可见边缘 \(D\)，\(z=\log(d\pi_D/d\mu_D)\) 在 \(P_H\) 下满足
\[
 P_H(z>x)\le C_\theta e^{-x},\qquad
 P_H(z<-x)\le e^{-x}+o(1).
\]
前式用 \(P_H\le C_\theta\mu\)，后式用 AR10。每刀展开四个边缘，先截断再积分，只付 \(o(L)\)。给任一第一份场，按未筛选真桥重抽，将信息密度换成交换得分的平均正损失至多三。由 AR6 和 AR5，
\[
 E_P\left(L-R_F^\circ-S_{\rm br}\right)_+=o(L).
                                                                  \tag{AR11}
\]
在 \(H^c\) 上直接用 AR5，最初四弧同色而未延至 \(r\) 弧者的质量为 \(o(1)\)。若 \(\theta\to0\)，这一步已覆盖全支，前面沿 \(\liminf\theta>0\) 的论证只在必要时使用。

## 5　两盒和全体样本

在 \(P_H\) 上，将两只原盒分别向外包至细网支架，支架间仍留至少一条整细弧。沿 [CT24、CT28](Slab.md) 的证明，只将中间 \(Q_i^j\) 换成 \(\rho_i^jG_i\)，两盒的联合到 \(\pi'=\sum(p_i/\theta)C_i\otimes C'_i\) 的 TV 为 \(o(1)\)。给号后的信道是原段 \(\nu_{i,l}\) 的限制，盒内原片均可保留。首盒第一空间轴缺固定正宽带。由 SR15 最后一段的单法向、固定弧数版本，\(I_{\pi'}(U:V)\le I_{\pi'}(I:U)=o(L)\)。

记 \(q_1\) 为单位圆真两盒律，\(c_0=\log(\pi'/q_1)\)。直接用 [CT25](Boxes.md) 的信息密度分量，
\[
 E_{\pi'}\exp\{(i_1-i_{\pi'}-c_0)/2\}
 =\int_{\{\pi'>0\}}\frac{q_1\sqrt{\pi'_U\pi'_V}}
                          {\sqrt{q_{1,U}q_{1,V}}}\le1 .
\]
最后一步对 \(q_1\) 下的两个边缘根号比作 Cauchy。故 \(E_{\pi'}(B_1-[c_0]_0^L)_+\le I_{\pi'}(U:V)+3\)。截断后用 TV 换回 \(P_H\)。再用 \(E_\mu e^{c_0-D_{1,b}}=1\)，因为两盒均在 \([0,b]\) 内，且 \(q_1\) 是这同一只单位圆的投影。由 AR5 及 \(H^c\) 上的满额似然，
\[
                       E_P(B_1-R_F^\circ)_+=o(L).                \tag{AR12}
\]

在非空支上，CT27 已给 \(P_+\) 与 \(\mu_1\) 在 \([0,b]\) 上的 TV 为 \(o(1)\)。对单位圆 SG1 先把各项放大成仅用第一份场的信息密度截断值，移到 \(P_+\) 后桥分母相同。再对 \(U,V,UV\) 三个边缘分别用第 4 节的换律估计，这次取 \(\pi_D=(\mu_1)_D\)，\(P_H\) 换成 \(P_+\)。两盒信息密度可同时换为未筛选峰圆的值。每个交换的重抽边缘按所在圆取真律，损失至多三，故
\[
 E_{P_+}\big(L-S_{\rm br}-\min(B_1,S_{{\rm box},T})\big)_+=o(L).
\]
与 AR11 合并得 AR1。用 §2 的 \(E_{P_+}R_F^\circ=o(L)\) 与 AR12 可在高分处单侧判支，但 \(B_1\simeq R_F^\circ\simeq0\) 时没有这种判别结论。

最后在 \(P\) 下，将 AR5、AR11 沿整圈细网等权平均，接 [SR27](Clock.md) 即得 AR2。\(J\) 在长度至少 \(4(k'+1)\) 的极大同号段的起点记号，\(k'\ge1\) 固定，其他处记星。\(P(J)\) 是实得整字在同一细网空号条件律下的原子概率。只用细网整数平移不变性及三角不等式，未假设不同起点独立。若要进一步给全部指定缺带片，只能沿 SR28 所选的起点位和各段固定份数缺口片给出。不能给全部原色。
