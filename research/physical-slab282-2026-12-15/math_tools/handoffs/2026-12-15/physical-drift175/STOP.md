# 先看全线再截取含改号的子区间

ED139–150。沿 [ED117–138](MANY.md)。这里 \(b=\sigma_A\) 为真实公平符号，沿 [ED77](LINES.md) 的原起点和原线计算，写 \(b_\gamma(t)=b(X_t)\)。仍取 \(L^2\lesssim N\le V,\ m=m_A\)。给任意非退化子区间 \(I=[t_0,t_0+l]\subset[0,1]\)，记
\[
 y_I(u)=y_\gamma(t_0+lu),\qquad b_I(u)=b_\gamma(t_0+lu),\quad
 B_I=\int_0^1 (b_I-\bar b_I)^2du,\quad 0\le B_I\le1.
 \tag{ED139}
\]
若 \(+1\) 占 \(I\) 长度的比例为 \(p\)，则 \(B_I=4p(1-p)\)。令
\[
 T_a(I)=\frac{V+\mathscr E_{a\sqrt V}(y_I)}
                       {V+\operatorname{var}_u y_I}.
 \tag{ED140}
\]
用原时间读，分子中能量为 \(l\) 乘以 \(I\) 上的最小速度平方积分，分母中方差为 \(l^{-1}\int_I (y-\bar y_I)^2\)。两端均自由，无原点中心限制。

**局部定理。** 每条线可根据整条路径、起点和符号任意可测地选有限个内部互不重叠的区间 \(\mathcal I_\gamma\)。不要求因果停止。对任意固定 \(a>0,\ K\ge1\)，
\[
 \boxed{\quad
 E_{\sigma,U}\sum_{I\in\mathcal I_\gamma}
            |I| B_I\,\mathbf1_{\{T_a(I)\le K N\}}
       \le C_a'\sqrt{(1+K)\ell_N}.
 \quad}                                                         \tag{ED141}
\]
常数不依赖区间数、最短区间或其划分方法。特别，任意 \(0<\tau\le1\)，
\[
 \boxed{\quad
 E_{\sigma,U}\left|\bigcup_{\substack{I\subset[0,1]\\
                  B_I\ge\tau,\ T_a(I)\le KN}} I\right|
           \le \frac{C_a'}{\tau}\sqrt{(1+K)\ell_N}.
 \quad}                                                         \tag{ED142}
\]
内层先对单线所有区间取并集的 Lebesgue 长度，外面才平均。这给包含观察时刻的任意区间同时成立的结论。不能用一个固定窗口的估计直接对无数窗口求和。

## 1　以段长补全换元

先用补集的区间把选定区间补成 \([0,1]\) 的分割，端点重合无妨。取原单线后依长度抽一个 \(I\)，令该联合分布为 \(\mathfrak m\)。在 \(I\) 上的单位时间取
\[
 W_I(u)=l W(X_{t_0+lu}),\qquad q_I(u)=l q(X_{t_0+lu}),\qquad
                            j_I(u)=j_{t_0+lu}.
 \tag{ED143}
\]
因此 \(-\partial_u\log j_I=q_I,\ e^{-2}\le j_I\le e^2,\ \int|W_I|^2du\le2l\)。不把 \(j_I\) 再除以 \(j_{t_0}\)。虽在固定 \(u\) 上一般没有原律换元，但按全部时间积分，给定 \(\sigma\) 有
\[
 E_{\mathfrak m\mid\sigma}\int_0^1 j_I(u) F(X_{t_0+lu})\,du
  =E_\rho\sum_I\int_I j_t F(X_t)\,dt=E_\rho F.
 \tag{ED144}
\]
这恰是 ED128–137 所需的全部换元。独立份的区间选择也要独立。若漏补剩余段后将所选段长重新归一，ED144 就可能失败。

第一份不用固定 \(\xi\)，对每个选到的 \(I\) 取
\[
 P_I(u)=B_I^{-1/2}\int_0^u(\bar b_I-b_I(v))\,dv,\qquad
 \varphi_I=P_I/j_I
 \quad(B_I>0).
 \tag{ED145}
\]
在 \(B_I=0\) 时置零。于是 \(\varphi_I\in H^1_0,\ \|\varphi_I\|_\infty+\|\varphi_I'\|_2\le C\)，且
\[
 \int_0^1 j_I(\varphi_I q_I-\varphi_I') b_I\,du
       =-\int_0^1 P_I' b_I\,du=\sqrt{B_I}.
 \tag{ED146}
\]
整段读数可测有界即够。没有对硬号求导。第一份信号算子从 \(R_0=\xi q_0-\dot\xi\) 换成 \(\varphi_I q_I-\varphi_I'\)，其时间二范有一致上端。\(P_0\) 的实振幅只用 \(\varphi_I\) 的上确界。ED135–136 中含 \(\dot z_0\) 的项不乘 \(\varphi_I'\)，因此没有额外乘子导数。

## 2　直接用未归一的信号

在 ED131–137 中把所有单线样本换成 \((\gamma,I)\sim\mathfrak m\)，时间换成 \(u\)。每份的 \(\Pi\) 为 \(j_I\,du\,d\mathfrak m\)，由 ED144 恰好是概率。ED130 的好事件仍取整条母线的 \(G\)。标记用 \(y_I,z_I\)，振幅和系数均先固定整段，故 ED90、93 的分部照旧。ED123 的函数仍是观察场上的同一列 \(g_l\)，与选段和符号辅助量无关。由 ED146 得
\[
 E_{\mathfrak m}\mathbf1_G B_I
         \frac{Jp(C_a(y_I))}{1+Jp(C_a(y_I))}
                          \le C_a'\ell_N .
 \tag{ED147}
\]
\(p\) 在这里按伙伴的 \(\mathfrak m\) 且仅带 \(G\) 计算。无需 \(E_{\mathfrak m}B_I\) 的共同下端。按 ED138 改用次概率
\(d\omega=\mathbf1_G B_I\mathbf1_{\{T_a(I)\le KN\}}d\mathfrak m\)，右侧顺序事件的下端仍是 \(\omega(1)^2/2\)，因 \(0\le B_I\le1\)。去掉 ED130 的指数小尾、再去掉补集各段的非负贡献，得到 ED141。

证明 ED142。先取有限个有理端点段，保留 \(B_I\ge\tau/2,\ T_{2a}(I)\le 2KN\) 的段，按长度递减贪心取互不交子族，并列按原次序。被略过的任一段在某个入选段的三倍同心放大中，故并集长度由 ED141 给出所示上端。取可数递增极限。对原式任一实端点段，以包含它的有理端点段从外逼近，\(y_I\) 在重计时后一致收敛，因而原段的任一最优近似对新段最终在 \(2a\sqrt V\) 带内。\(B_I\) 和 \(\operatorname{var}_u y_I\) 按积分绝对连续性收敛。故放宽后的有理并集覆盖原并集。并集长度也可按开内部读，非退化区间的并集与其开内部只差至多可数个端点。形式上取外期望也足够。还可按 \(l\ge 1/j\) 限制区间，在此紧集上 \(B_I\) 与时间方差对端点连续，ED97 使最小能量为有限网连续函数的上确界，故可行子集闭。联合可测投影在完备化后给相同外期望界。

## 3　按实际穿越停止

由 ED98，在任意 \(I\) 内从左端每跨 \(2a\sqrt V\) 就重置，完整段的真实时长记作 \(s_j\)，有
\[
 T_{4a}(I)\le
 \frac{V+4a^2 V |I|\sum_j s_j^{-1}}{V+\operatorname{var}_u y_I}.
 \tag{ED148}
\]
因此只取一个给定的时长下端 \(\delta>0\)，在原亏损趋零的反设中，任意固定 \(a,\tau>0\) 和 \(K\ge1\) 均须
\[
 \Pr_{\sigma,U}\!\left\{\exists I:\ |I|\ge\delta,\ B_I\ge\tau,\
   1+4a^2 |I|\sum_j s_j^{-1}
        \le K N (1+\operatorname{var}_u y_I/V)\right\}
                \ \le\ \frac{C_a'}{\tau\delta}\sqrt{(1+K)\ell_N}.
 \tag{ED149}
\]
这里甚至无需指定 \(t\in I\)。因只要存在一段，ED142 左侧并集至少长 \(\delta\)。若另指定 \(t\)，得到它的子事件。若按均匀的 \(t\) 取概率，则无须限制 \(|I|\)，也无须 \(\delta^{-1}\)。三个读法须分开。

并非所有时间段都可因号近似不变而避开该要求。取全段，ED77 中 \(\int (j_t\xi)'=0\) 给 \(|I_\gamma|^2\le C_\xi B_{[0,1]}\)，故
\[
                E_{\sigma,U} B_{[0,1]}\ge c>0.
 \tag{ED150}
\]
例如在有固定质量的线上，若所有快峰都可放进若干小区间，余下互不交的段仍有固定总长度加权号方差，且各段的 ED148 右端至多 \(C N\)，ED141 排除亏损趋零。这容许尖峰在删去的区间内任意高、任意快。若改号本身也集中在这些尖峰处，删峰后的每段号方差可能为零，结论并未排除此种失配。
