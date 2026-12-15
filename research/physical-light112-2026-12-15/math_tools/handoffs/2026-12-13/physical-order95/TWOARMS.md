# 同一锚点向两边截核，单时距信息密度的三维指数

这里把 [ONEPAIR (40)](ONEPAIR.md) 的幂次提高一倍。先给结论，再证明所需的截核估计。
取 \(C>0,\ b=C\log R+O(1)\) 整物理时距。取一只原 \(R^4\) 方体，
仅用 \(0,b\) 两处真片的联合律 \(P_b\)，
\(S=\rho\otimes\rho\) 为两个真实边缘的独立配对。两栏可独立隐去固定有限中心。
[ONEPAIR](ONEPAIR.md) 所列的粗带、离散报告版本也成立，需同一提取上的恢复界。

在 [LOCAL](../physical-poweraudit94/LOCAL.md) 的原相、真实低窗及空间镜对前提下，
对 \(0<\alpha<3\)，
\[
 \boxed{\displaystyle
   \liminf_R\liminf_N E_{P_b}\min\{1,R^{-\alpha}(\log(P_b/S))_+\}=0
      \quad\Longrightarrow\quad \Delta_\xi\ge {3-\alpha\over 2C}
                             \quad\text{对所有指定支撑相。}}      \tag{45}
\]
还可换用 (40) 的正部积分或 Rényi 形式。若某个指定相在 \((0,g)\)
有正谱，则对每个 \(0<\alpha<3-2Cg\)，有 \(c>0\) 使
\(P_b\{\log(P_b/S)>cR^\alpha\}\ge c\)，对所有充分大的盒及各盒充分深的细化成立。
这里取得**真概率下端**。即使互信息主要由极小概率事件贡献，此结论仍有内容。
证明未用任何比较 \(R\) 与 \(2R\) 的热压力假设。

## 1　截断原双臂

先取全圆或 [NEUTRAL](NEUTRAL.md) 的零电荷投影圆。
在物理时间上用对称半群 \(U_t\)，归一到 \(\operatorname{Tr}U_R=1\)，
故 \(0\le U_t\le I\)，在真实正格长上逐点非负。
写 \(P_b^*=U_b U_{R-b}\) 为逐点乘积。\(S_X=\rho_X\otimes\rho_X\)
用**普通**真实片边缘。记
\[
  g=\sqrt{\rho_X},\quad
  \Omega=\{U_b(x,y)\le e^\tau g(x)g(y)\},\qquad
  B=U_b{\bf1}_\Omega,\qquad F_u=B U_u .
\]
最后一个乘法是算子积。若 \(D=\log(P_b^*/S_X)\)，则
\[
  p=P_b^*(\Omega^c)\le P_b^*(D>\tau/2)+e^{-\tau/2},\qquad
  \|B\|_{\rm HS}^2\le e^\tau .                                      \tag{46}
\]
前式用 \(E_{P_b^*}\exp[\log(U_b/(g\otimes g))-D]
=\langle g,U_b g\rangle\le1\)，后式在好集只替掉一个 \(U_b\)。

从同一锚点 \(x\) 向两侧各读一条长度 \(b\) 的臂，在**每条**臂的
端片对上保留 \(\Omega\)。令 \(r=R-2b\)，
\[
    Z(v)=\operatorname{Tr}(B^*B U_v),\qquad
    M=Z(r)\in [1-2p,1] .                                           \tag{47}
\]
无须两次保留独立。保留之后，长 \(r\) 的剩余弧两端连同锚点按
\(B(x,y_0)U_r(y_0,y_r)B(x,y_r)\) 积分。\(Z\) 是正测度的 Laplace 变换。
\(B\) 可以不对易，也可以没有算子正性。只在格点对 \(F_u\) 使用逐点正性。
若 \(B(x,\cdot)\) 整行为零则该锚点无质量，以下分式只在有质量处取值。

记 \(l=b+2,\ 0<\delta\le1,\ d=R-2l-\delta\ge0\)，\(\delta\)
为格长。对远片试验的两票使用同一保留规则，保留率均为 \(M\)。
其中第一票的条件密度为
\[
             M^{-1} F_2(x,y) U_d(y,z) F_{2+\delta}(x,z).           \tag{48}
\]
第二票对换 \(y,z\)。以下证明在每个固定 \(R,\tau\)，只要 \(M\ge1/2\)，就有
\[
  T_f(l,\delta)\le {\rm TV}(\text{两票})
         \le 2p+{\delta\over2}\sqrt{\tau-\log M}+o_{R,\tau}(1) .      \tag{49}
\]
第一项是全部丢弃的质量的上端。误差只需按原次序在固定盒细化时趋零，
不要求这些核的导数随盒有界。

## 2　短弧移动只付截核的对数平方范数

本节证明 (49)，细列从[格点对调](../../2026-12-12/arc-pressure62/ARC.md)
及[混合得分](../../2026-12-12/innovations62/FISHER.md) 到有锚点边界的改动。
把 \(F_t/\sqrt{Z(v)}\) 写成 \(D_t\)，其中 \(v=r+O(\sigma)\)，
\(a\) 是细格步，\(\sigma>0\) 是稍后取的小格长。
所有出现的 \(t\) 距零留固定余量。对固定 \(R,\tau\)，
由 (46)、\(M\ge1/2\) 和谱定理，
\(Z(v)=M+O_{R,\tau}(\sigma)\)，所有固定阶正时间导数在 Hilbert–Schmidt
范数中有共同上端。具体地
\(\|\partial_t^k F_t\|_{\rm HS}\le e^{\tau/2}\sup_{\lambda\ge0}\lambda^k e^{-t\lambda}\)。
下文 \(O_*(\cdot)\) 允许依赖 \(R,\tau\)，不依赖 \(a,\sigma\)。
不需 (46) 后的硬截断在空间坐标上光滑。

对于 \(1\le t<t+a<v\)，令
\[
  \omega_t=D_t(x,y)U_a(y,y')D_{v-t-a}(x,y'),\quad
  G_t=\int D_t D_{v-t}\log(D_t/D_{v-t}),\quad
  H_t^2=\int(\sqrt{\omega_t}-\sqrt{\omega_t^\top})^2 ,
\]
上标交换 \(y,y'\)。则
\[
 \sum_{t=u,u+a,\dots,u+1-a} H_t^2
       \le {1\over2}\log{\|B\|_{\rm HS}^2\over Z(v)}
                   +O_*(a(1+|\log a|)),\quad 1\le u\le5/4,           \tag{50}
\]
这里及以下取 \(r\ge8\)。

为见此式，以各阶导数在实区间的首点绝对值加下一阶的绝对积分构造
\(\|J\|_2\le C_*\) 的共同包络。对 \(F=D_t,\ G=D_{v-t-a}\)，
\(F_+=D_{t+a},G_+=D_{v-t}\)，沿导数下降方向取步长
\(\sqrt{F/J}\) 向上对齐格点，并限于固定余量。格点非负和二阶 Taylor 给
\(|F-F_+|\le C_*(a\sqrt{FJ}+a^2 J)\)，\(G\) 同理。
若 \(\min(F,G)\le a^2J\)，则 \(FG_++F_+G\le C_* a^2 J^2\)。
用 \(\varphi=\operatorname{clip}(\log(F/G),\pm2|\log a|)\)。
交换前后，未截处
\((\omega-\omega^\top)(\varphi(y)-\varphi(y'))\ge4(\sqrt\omega-\sqrt{\omega^\top})^2\)，
截过时左侧非负，遗漏质量 \(O_*(a^2)\)。
按两个边缘展开，与 ARC (4)–(6) 相同，
\[
 \begin{split}
 2H_t^2&\le\int(FG_+-F_+G)\varphi+O_*(a^2)\\
 &=G_t-G_{t+a}-2[Z(v-a)/Z(v)-1]+O_*(a^2(1+|\log a|)).
 \end{split}
\]
展开用 \(0\le z\log z-z+1\le(z-1)^2\)，
小分母区用 \(|p\log(p/J^2)|\) 计 \(p=FG_+,F_+G\)。
两个线性项均为 \(\int D_tD_{v-t-a}-1\)，由 \(U_t\) 收缩知非负。
继续加到 \(v/2\)，若非格点则到其左侧最近格点。
\(G_{v/2}=0\) 的替代用
\(|xy\log(x/y)|\le C(x+y)^{3/2}|x-y|^{1/2}\)
已足给 \(O_*(\sqrt a)\)。要保持 (50) 所写误差，
直接用 \(|xy\log(x/y)|\le (x+y)|x-y|\)，得 \(O_*(a)\)。
起点 Jensen 给 \(G_u\le\log\int D_u^2\le\log(\|B\|_{\rm HS}^2/Z(v))\)。
这就证明了 (50)。

## 3　先移动一小段，再累加

写 \(z(v)=Z(r+v)/M\)，
\(W_t=(F_t+F_{t+\sigma})/2,\quad f_t=(F_{t+\sigma}-F_t)/(\sigma W_t)\)，
\(N=(z(-\sigma)+2+z(\sigma))/4\)。取
\(c=r-\sigma-t,\ p_t=W_t W_c/(MN)\)。
相邻片律为 \(W_t(x,y)U_a(y,y')W_{c-a}(x,y')/(MN)\)，记为 \(\omega\)。
四个分支中 \(v=r+(i+j-1)\sigma,\ u=1+i\sigma,\ i,j=0,1\)，
权重 \(Z(v)/(4MN)\) 与 \(t\) 无关。故平方 Hellinger 距离的联合凸性给
\[
 \mathcal D=\sum_{t=1,1+a,\ldots,2-a}H^2(\omega,\omega^\top)
       \le\tfrac12(\tau-\log M)+O_*(\sigma+a(1+|\log a|)).
\]
令
\[
 A_t=\int p_t f_t^2,\quad V={z'(\sigma)-z'(-\sigma)\over 2\sigma N},
 \qquad B_\sigma={z(\sigma)-2+z(-\sigma)\over \sigma^2N}.
\]
条件于 \(x,y'\)，\(f_t(x,y)\) 的均值为 \(f_{t+a}(x,y')\)，
所以 \(A_t-A_{t+a}\ge0\) 恰为该步平方损失。
\(\partial_t W_t-f_tW_t\) 在 \(L^2\) 是 \(O_*(\sigma^2)\)，
而 \(\int(f_tW_t)W'_c/(MN)=V\)，因为
\(\int F_s F_t=Z(s+t)\)。故
\[
  \int f_t(p_{t+a}-p_t)/a=A_t-V+O_*(\sigma+a/\sigma).
\]
同一 \(y'\) 处
\(\|f_t-f_{t+a}\|_{L^2(p_{t+a})}\le C_*a/\sigma\)。
这一步用上节导数估计得
\(|\sqrt{F_{t+a}}-\sqrt{F_t}|^2\le C_* a^2J\)，
对 \((\sqrt{F_t},\sqrt{F_{t+\sigma}})\) 先归一再取平方差，
与 FISHER (F9)–(F10) 相同。
以 \(\Delta=f_t(x,y')-f_t(x,y)\) 作反对称配对，得到
\[
 a v_t\le H(\omega,\omega^\top)
       [\sqrt{v_t-v_{t+a}}+C_*a/\sigma],
 \qquad v_t=A_t-V-C_*(\sigma+a/\sigma).
\]
若 \(v_2>0\)，除以 \(v_t\) 后累加，用
\((v_t-v_{t+a})/v_t^2\le 1/v_{t+a}-1/v_t\) 和 Cauchy。
若 \(v_2\le0\) 直接取上端。两者都给
\[
   A_2-B_\sigma\le\mathcal D+O_*(\sigma+\sqrt a/\sigma) .            \tag{51}
\]
这里 \(V-B_\sigma=O_*(\sigma^2)\)，且 \(\mathcal D\) 有固定盒上端。

在 (48) 中把两段可变长度改为 \(t,c\ge2\)，\(t+d+c=r-\sigma\)。
以 \(W_t(x,y)U_d(y,z)W_c(x,z)/(MN)\) 为共同参考，
把 \(\sigma\) 分别交给左、右臂的两个**同总长**真布局之差相对它的
密度是 \(N\sigma(f_t(x,y)-f_c(x,z))\)。交叉矩严格等于 \(B_\sigma\)，
两项平方为 \(A_t,A_c\)。因此这步的 TV 至多
\[
   {N\sigma\over2}\sqrt{A_t+A_c-2B_\sigma}
       \le {\sigma\over2}\sqrt{\tau-\log M+O_*(\sigma+\sqrt a/\sigma)}
                      (1+O_*(\sigma^2)).
\]
把固定 \(\delta\) 分为格长在 \([a^{1/4},3a^{1/4}]\) 内的小段，
初、末两种布局的中间弧长 \(d\) 完全相同。
用三角不等式，加回 \(1-M\) 即得 (49)。
在每个固定 \(R\) 也允许 \(\delta\) 取一个固定正数的格点逼近。
若两臂均至少为 \(1+H\)，可把 (50)–(51) 的求和段改成长 \(H\)
而在 (49) 的第二项多除 \(H\)，只须该段不越中点并有固定正余量。

## 4　回到原相

若某相在 \((0,g)\) 有正谱，取 \(0<\alpha<3-2Cg\)，
再取 \(\alpha/2<\gamma<3/2-Cg\)。
令 \(\delta\) 为 \(R^{-\gamma}\) 向上对齐细格。
[LOCAL (L2)–(L7)](../physical-poweraudit94/LOCAL.md)
与 [NEUTRAL §2](NEUTRAL.md) 在 \(l=b+2\) 给 \(T_f(l,\delta)\ge c_0>0\)，
普通或中心投影都可。取 \(\tau=R^\alpha\)。若 \(p>1/4\) 已有下端；
否则 \(M\ge1/2\)，(49) 的第二项随盒趋零。按固定盒先细化，
必有 \(p\ge c_1>0\)，(46) 使 \(P_b^*(D>\tau/2)\ge c_1/2\)。
对逐栏中心隐藏后的普通律，按 [PATH (39)](PATH.md) 转回，
再用 [BOUNDED (B4)](../physical-pair95/BOUNDED.md) 的真实反向核。
具体地，若 \(P_b^*(D>H)\ge c\)，普通隐藏后的真片律有
\(\int(P_{b,X}-e^{H/4}S_X)_+\ge (1-e^{-H/4})(c^2/k-e^{-H/2})\)。
粗报告只在第一项多损 \(o(1)\)，独立配对项经逐栏恢复精确。
这就给 (45) 的反面下端。取 \(\alpha\uparrow3-2Cg\) 时
不主张等号点的常数。

**边界核验。** 对 [LOCAL (L8)](../physical-poweraudit94/LOCAL.md) 的
\(R^3\) 份独立二态正核，同一 \(b=C\log R+O(1)\)，单份配对相关为
\(\theta=(e^{-\Delta b}+e^{-\Delta(R-b)})/(1+e^{-\Delta R})\)。
密度比为 \(1+\theta xy\)，其真对数均值为 \(\theta^2/2+O(\theta^4)\)，
方差为 \(\theta^2+O(\theta^4)\)。若 \(2C\Delta<3\)，整表信息密度以
趋一概率为 \((1+o(1)) R^3\theta^2/2\)。故此类正核上不能无条件
把 (45) 的 \(2C\) 改小。此对照不实现四维各向同性原作用。
真正未知的是原 Wilson 上单时距信息密度的上端。
