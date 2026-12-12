# \(D_r\) 的截能作用与两种轴长

仍用 [CIRCLE](CIRCLE.md) 的原格窗、有限中心商及拉回特征。对每条被检测轴 \(i\)，在覆盖上用最短被检测步的 \(Q_i\)，因此
\[
  Q_i=\begin{cases}
   4(r-1)&\text{检测向量步},\\
   r(r-1)&\text{只检测自旋步}.
     \end{cases}
\]
\(D_4\) 两行相同。令
\[
 \begin{split}
    q_i^{\rm top}&=Q_i\Phi_i(\pi),\qquad
    F_i(q)= c_i Q_i\int_0^{2\pi}
                 \sqrt{2(\Phi_i(t)-q/Q_i)_+}\,dt ,\\
    f_i(u)&=\min_{0\le q\le q_i^{\rm top}}\big(F_i(q)+u q\big),\\
    \mathscr T&=\max_i\sup_{0<q\le q_i^{\rm top}}
                                     \frac{S-F_i(q)}{q}.
 \end{split}                                                       \tag{E51}
\]
\(S=\min_i S_i,\ S_i=F_i(0)\)，且 \(T_i=-F_i'(0+)\) 是该轴原格直路时间。则
\[
 \boxed{\quad I_\chi(u)\ge\min_i f_i(u),\qquad
      \max_{S_i=S}T_i\le T^\sharp_\chi\le\mathscr T\le T_{\rm req}.
 \quad}                                                           \tag{E52}
\]
若每条轴都能取到**二阶**的最短被检测步，第一式对每个 \(u>0\) 都是等号，且 \(T^\sharp_\chi=\mathscr T\)。这覆盖 \(D_r\) 的全部偶秩，允许各轴拉回特征不同，也覆盖只出现第一行的任意秩。这里判定的是指定特征差在全部被检测标号中取小的时间，不能给每个较长的单独标号套用较短步的 \(Q_i\)。

## 1　精确一维积分

仍作 [OUTSIDE (E32)](OUTSIDE.md) 的单轴投影与分组。在 [VECTOR](VECTOR.md) 的向量情形，壁价可直接取 \(2H=F_i(q)\)。因为取 \(a=c_i Q_i F_{q/Q_i}(t)\)，在球外 \(t=\pi\) 恰有此值的一半，且 (E22) 保持了完整斜率界。其余情形，每个一维组 \(j\) 的 \(2H_j\) 可同样取
\[
                 F_{i,j}(q)=\frac{Q_j}{Q_i} F_i(qQ_i/Q_j).
\]
对每组在 (E33) 取其势的最小值，若超过顶端就取顶端。因
\(q_j^{\rm top}=Q_j\Phi_i(\pi)\)，得到该组作用至少为
\((Q_j/Q_i)f_i(u)\)。把所有组相加即得 (E52) 第一式。

反向，若某条轴的最短被检测步 \(z\) 是二阶，取其标记 \(J\)。闭室上 \(z\) 的仿射作用交换 \(0,2\pi J\)，故 \(tJ\) 与 \((2\pi-t)J\) 互为扭转。沿此直线的势和动能恰为 \(Q_i\Phi_i(t)\) 和 \(c_i^2 Q_i\dot t^2/2\)。由 [CONVEX (C15)–(C16)](../small-coulomb78/CONVEX.md)，\(F_i\) 凸，\(-F_i'(q)\) 是从 \(\Phi_i(t)=q/Q_i\) 的小角根到反射根的行程时间，采用
\[
          c_i\dot t=\sqrt{2(\Phi_i(t)-q/Q_i)} .
\]
对 \(0<q<q_i^{\rm top}\) 若 \(u=-F_i'(q)\)，这条路的作用就是 \(F_i(q)+u q=f_i(u)\)。若最小点在势顶，常值 \(t=\pi\) 即可。若在零，按 \(q=0\) 走完全程，再在中心等候 \(u-T_i\)。这些角路都能沿指定轴回到原群标号，在 [CRITICAL (D54)](../small-coulomb81/CRITICAL.md) 中相应分支取等。向量步为二阶，偶秩的两自旋步也为二阶，因为双倍余权在偶和整数的余根格内。

由凸性 \(F_i(q)\ge S_i-T_i q\)，(E51) 最后一式至多 \((S/S_i)T_i\) 对应的最大值。具体用
\(F_i(q)\ge\max(0,S_i-T_i q)\ge(S/S_i)(S_i-T_i q)\)。在 \(S_i=S\) 的轴令 \(q\downarrow0\)，即知 \(\mathscr T\ge T_i\)。对 \(u\ge\mathscr T\) 全部 \(f_i(u)\ge S\)，直接中心路和等待又给 \(I_\chi(u)\le S\)，得 (E52)，下端来自 [CRITICAL (D57)](../small-coulomb81/CRITICAL.md)。若 \(\mathscr T\) 在有二阶最短步的某轴上达到上确界，任何 \(u<\mathscr T\) 在该轴均有严格亏损，于是 \(T^\sharp_\chi=\mathscr T\)。这里允许上确界从 \(q=0\) 的右侧逼近。

## 2　真实读数及幂窗

在全部 \(D_r\) 得到
\[
 \boxed{\qquad
    nh\ge(1+h^\tau)\mathscr T,\quad 0<\tau<1/30
       \quad\Longrightarrow\quad
       Z_\chi(B_h)/Z_0(B_h)
                =n\delta_\chi(1+O(h^\infty)).
 \qquad}                                                          \tag{E53}
\]
只需在 (E25)、(E34) 各改一处。仍选 \(\alpha=1/10,\ R=h^{9/100}\)。

在 (E25) 第 5 节中，若 \(T_i\le(1+h^\tau/2)\mathscr T\)，直接获得 \(h^\tau\mathscr T w_j/2\) 的余量。否则由 (E51)，再用 [SUPPORT (B14)](../small-coulomb80/SUPPORT.md)，对充分小 \(q\) 有
\[
      S_i-S\ge q(T_i-\mathscr T)-P q^2
                      \qquad(0\le q\le q_i^{\rm top}/2).
\]
取 \(q=h^\tau/P_1\)，\(P_1\) 固定且充分大，得至少 \(h^{2\tau}/P'\)。这压过 \(P(\kappa+w_*)\)。所取谱半径、圆外配对和误差比较均不再改变。所以 (E25) 的访问迹结论仍成立。

对原补迹的平坦插值路，在 (E34) 之前用完整 \(F_{i,j}\) 与同一 \(q_j\)。由 (E51)，
\[
     F_{i,j}(q_j)+u q_j
       \ge \frac{Q_j}{Q_i} S+(u-\mathscr T)q_j .
\]
仍令最外组 \(q_{j_0}\ge R/P\)，只在近井插值时段有 \(q_0 m_R(x)\) 误差。于是净余量 \(h^{9/100+\tau}/P\) 和 (E35) 完全相同，证得 (E53)。

若上确界在有二阶最短步的某轴上达到，则对全部整数 \(n\ge2\)
\[
 \boxed{\qquad
   nh\le (1-h^\tau)\mathscr T,\quad 0<\tau<1/3
       \quad\Longrightarrow\quad
     h\log\frac{Z_\chi(B_h)/Z_0(B_h)}{n\delta_\chi}
                                     \ge h^{2\tau}/P .
 \qquad}                                                          \tag{E54}
\]
确实，在该轴选 \(q>0\) 使
\((S-F_i(q))/q\ge (1-h^\tau/4)\mathscr T\)。可要求 \(q\ge h^\tau/P_2\)，仅需将右侧 \(1/4\) 换成 \(1/2\)。若 \(q<h^\tau/P_2\)，提高到 \(q'=h^\tau/P_2\)。在
\[
     \frac{S-F_i(q)}q
        =T_i-\frac{S_i-S}q-\frac{F_i(q)-S_i+T_iq}q
\]
中第二项非减，末项在 \(0<q\le q'\) 的绝对值 \(\le P q'\)，故选充分大 \(P_2\) 即可。该轴真角路的作用于是 \(\le S-h^{2\tau}/P\)，这里用已证的 \(f_i(u)\) 可达性。由 [UPPER (U17)](../small-bridge82/UPPER.md) 和 \(-h\log(n\delta_\chi)=S+O_*(h^{2/3})\)，在 \(nh\ge1/P_0'\) 的窗中得到 (E54)，因 \(2\tau<2/3\)。更短时间用 [PULSES 第 4 节](../spatial-action81/PULSES.md) 的逐边小球下端。

奇秩 \(D_r\) 的自旋步在单连通覆盖上为四阶。若仅有自旋轴，或 \(\mathscr T=\max_{S_i=S}T_i\)，由 (E52) 两端相等，仍有精确 \(T^\sharp_\chi=\mathscr T\)。在这种仅靠夹逼的情形，临界前直接使用 [PULSES (A11)](../spatial-action81/PULSES.md) 的三次亏量，容许 \(0<\tau<2/9\)。若奇秩的不同 \(Q_i\) 同时出现且仅四阶步的轴决定一个更大的 \(\mathscr T\)，本页只给 (E52) 和 (E53)，尚未把相应的四阶扭转角极小识别为单一直线。
