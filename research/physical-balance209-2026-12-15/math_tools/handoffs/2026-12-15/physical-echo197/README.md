# 第 197 轮　余片条件下短缺口的低谱、回读与冷却

2026-12-20。狄拉克路，式号 DEC。接 [RC](../physical-recurrence196/README.md)、[DBD](../physical-band196/README.md)。下文用“冷却”专指真实条件边缘上的可逆扩散，初场取该边缘的平衡律。

**得到的检验。** 在原圆两个相隔的窗中各公开一张时间片的大部分，各留一处短的空间缺口。只对第一处的未知原边作扩散，以第二处为输出。也能把输出换成原圆真实一批中截面，长墙全给。设 \(k\) 是预测试验份数，\(t\asymp U^2\) 是每次命中的费用，\(e_i\) 是给号行上实际命中概率，\(e=\sum\pi_i e_i\)。即使只在一只原圆读两个缺口，第一种检验也能用到 \(k\asymp U^{5/3}\) 的独立预测代价。多份试验只用来迫出原圆上公开资料后的真号后验尾，原圆只需两个读数。

* 单张时间片的缺口上用 DEC26 的矩阵系数，时长 \(s=L\) 后，原根对数回读和往返对角的高尾还保留混合二项尾，损失 \(O(1/(at))\) 加指数小项，\(a\) 是命中次数门槛。往返对角对数均值至少 \(c k t e-O(1)\)。各谱值只付一次几何和。系数有逆迹估计，未证一致椭圆常数。
* 第一处改用**两段**等宽原时间带，在各自同一个空间位置开口，用积度量单位系数。每段可窄到**一步**，保留两片间的连接键。每段 \(\ell\) 步时可用 \(s=\ell L W^{1-\gamma}\)，任意固定 \(0<\gamma<1\)，损失为指数小项。此时连实际冷却后的两栏表也要付同阶代价，见 DEC36–42。另可直接测真实条件生成元的低谱维数。
* §8 另给直接的 DBD 检验。将径向支撑扩到连续原带，两端之间留出宽度 \(w\)，可在同一单位系数热流上使用 \(c w\) 的时长，取 \(w\asymp L\) 即达线性时长。保留 DBD 墙和伴随圈输出，此项无需按号失手前提。若原联合与边缘积另有多项式秩检验，DEC60 把线性时长所需带宽降至 \(C\sqrt{L\log L}\)。分解常数有界时，DEC62–63 可用 \(C\sqrt L\)。若一批位置共用同一张下游帧，DEC64–67 更能在原两层上以平均失守率 \(O(\alpha)+o(1)\) 支持 \(\alpha n\) 时长。
* §1–7 的短缺口结果是按号预测失手时的必要条件。\(e\) 未给正下界。厚带改变了支撑，原双层结果另需检验分解输入，未在 DBD58 的全部原前提下消掉 \(1+\log L\)。没有得到新的质量下端。

| 原边支撑 | 时长示例 | 下端成立时还需要什么 |
|---|---|---|
| 一片的一处短缺口，DEC26–29 | \(L\) | 用一步对数导数的协方差调节系数，信号按 \(F_a\) 计，第一档另付 \(O(U^{-2})\) |
| 两段各一步，短缺口，DEC35–42 | \(L W^{1-\gamma}\) | 单位系数，信号按 \(F_a\) 计，另付指数小项 |
| DBD 连续径向原带，DEC45–55 | \(cL\) | 带宽为格周的固定小比例，沿 DBD3 原前提，不加检验秩条件 |
| DBD 较窄原带，DEC56–63 | \(cL\) | 宽 \(C\sqrt{L\log L}\) 时用多项式秩条件，宽 \(C\sqrt L\) 时用有界分解并控制常数费用 |
| DBD 原两层，DEC64–68 | \(\alpha n\) | 有界分解，共用下游帧，在一批位置平均，另付 \(O(\alpha)+o(1)\) |

## 1　历史、读数和先验

沿 [原输入](../physical-stride168/INPUT.md) 的普通 S1 全尾，保留同一裸历史与指定相、共同四体积减法、全部 Gauss 热谱、整数重数、动量及通量。基本表示纯 \(SU(2)\) 四维 Wilson，正边概率 Haar，反向取逆，正向基本面各一次，\(\Re\) 表半迹。\(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\) 的首根归零全热迹为 \(K_n\)，工作方圆 \(La_{\rm lat}=16u_n\)，一周计一。用
\[
 P(dU)\propto \exp(\beta\textstyle\sum_p\Re U_p)\prod_e dU_e,\qquad
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X(K_n(1)K_n(3)/K_n(2)^2-1)=O(1).                        \tag{DEC1}
\]
固定有限物理前缀后预排物理布局、整数菜单、精度和正余隙，再取足够晚外盒、足够细相容格。先加细、扩盒，最后增长物理层。可取 \(8\mid L,\ L\ge X^4\)，原输入 \(\beta\to\infty,\ \beta=O(\log L)\)。平移和固定分点按相容偶步，分解原面时逐格拆，传递只用真整数步。下面沿整条固定短带对所有裸位置作和时只用两端的热估计。

取 [SS12–13](../physical-sheet186/JUMP.md) 外硬号 \(I=F_t(Z_0,Z_{1/8})\)，\(P_i=P(\cdot\mid I=i)\)。\(g_0\) 为同一空间平坦中心作用，[SS21–27](../physical-sheet186/RATES.md) 的实际一次变号权 \(a_i=a_{g_0 i}\ge0\)，固定号置零，\(\sum a_i^2\le C\)。按 [NT4–7](../physical-transfer188/README.md) 先去先验低于 \(c/X\) 的号及搭档。双厚室 \(Y\) 绕满 \(y,z\)，在 \(0<t_{\rm geom}<1/8\) 留正余隙，时间和 \(x\) 宽各严格小于 \(1/16\)。读数标架、截口同移。固定 \(0<\delta\le1\)，TV 取事件上确界。考察
\[
 \begin{aligned}
 S_\delta&=\{i:g_0i\ne i,\ \operatorname{TV}(P_i^Y,P_{g_0i}^Y)\ge\delta\},
 & W&=\sum_{S_\delta}a_i\to\infty,\qquad U=\log W,\\
 \pi_i&=a_i{\bf1}_{S_\delta}/W,\qquad\Sigma=\sum_i\pi_iP_i,
 & W&\le C\sqrt X,\qquad d\Sigma/dP\le CX/W .
 \end{aligned}                                                \tag{DEC2}
\]
只翻 \(x\) 时截口可放室外，此前件不成立。常数个列例外在用比较列的地方可丢，下面明确如何给它们补零列，真律不重新归一。记 \(\varepsilon=C e^{-cU}\)，允许正的 \(C,c\) 换值并吸收固定多项式。

取 [ESP3–4](../physical-spine195/README.md) 的小框，时间宽 \(h\)，空间半宽 \(d\)，绕满 \(y,z\)。两时间长墙 \(D\) 给切向原边，成对短端 \(A\) 和正中 \(V\) 给其各自切向原边，保留时间键，已给角边只算一次。给 \(D,A\) 后的 \(V\) 真核 \(k_D(V\mid A)\) 在所有行相同。所有密度按相应剩余原边的 Haar 积。
\[
 \begin{gathered}
 H_0U^{-1/3}\le h\le h_0,\quad 0<d\le d_0,\quad
 r=\lfloor\kappa U\rfloor,\quad t=\delta rU/1024,\quad q_i=P_i(V\mid D),\\
 R_i=\log(k_D(V\mid A)/q_i(V)),\qquad
 e_i=P_i(R_i<t/2),\quad e=\sum_i\pi_i e_i,\quad
 F_a=\sum_i\pi_i\Pr\{\operatorname{Bin}(k,e_i)\ge a\}.
 \end{gathered}                                               \tag{DEC3}
\]
\(H_0\) 充分大，\(h_0,d_0,\kappa>0\) 充分小。\(e_i\) 低是按号下端检验通过。可把 \(t\) 缩到 ESP4 第一档可比的小常数，以致已有 \(e\le C(d+h)(h/U)^{1/4}\)。故关心的可能是很小的尾，不能把一个常数的失守率当作指数小量。

**公开几何。** 在两外片之间预留相隔固定正时间的两个短窗，和硬号的两片也隔固定正距。每窗宽严格小于 \(1/8\)，可预先缩小框菜单以便安放。在第一窗取完整 \(T\)，或取 §5 所造的两段带合为 \(T\)。每段有共同的 \(x\) 开口，宽 \(\rho>0\) 固定可很小，绕满 \(y,z\)。只读两端都在余弧内的原边 \(H\)，未读原边统称 \(x\)，含开口边界的跨键。\(T=(H,x)\)。坐标 \(x\) 与空间方向由上下文区分。第二窗的 \((O,B)\) 有两种取法，始终给
\[
 C=(H,O),\qquad \mu_C=\Sigma(dx\mid C),\quad
 p_i(C)=\Pr_\Sigma(I=i\mid C),\quad
 \theta_i(x,C)=\Pr_\Sigma(I=i\mid x,C).                         \tag{DEC4}
\]
1. **补片。** 在第二窗一张完整真时间片 \(T'\) 也只公开余弧 \(O\)，输出 \(B\) 是其剩余短缺口，\(T'=(O,B)\)。两窗开口位置可不同。取 \(1\le k\le\lfloor r/3\rfloor k_1\)。
2. **中截面。** 第二窗内真实放 \(1\le k\le k_1\) 框，\(O=D_{[k]},\ B=V_{[k]}\)，不公开 \(A_{[k]}\)。\(k_1\asymp 1/[h(d+h)]\) 按 RC28 能在一个固定小矩形放下，整个矩形在 \(x\) 也有固定外隙。

两种实验的 \(B\) 都跟第一窗相隔。给 \(C\) 扩散 \(x\)，其余未读场已按真权积分。不给 \(I\)，不把第二窗的 \(B\) 钉入扩散平衡律。后面所有输出、条件谱、积分和秩均用这只原圆，除非明确注明独立比较试验。

## 2　起点的交叉复核

### 2.1　CP14 与 DBD 的两个计数

[CP14](../physical-contact192/README.md) 对五组记号的每个真钉住配分比记 \(p_A>0\)。令 \(c_j>0\)，令五个 \(N_j\) 为零一位，位集 \(A\) 的权正比于 \(p_A\prod_{j\in A}c_je^{v_j}\)。则
\[
 \int_{\mathbb R^5}\kappa_v(N_0,\ldots,N_4)\,dv
     =\sum_{A\subseteq[5]}(-1)^{5-|A|}\log p_A.                 \tag{DEC5}
\]
对有限和的对数各位微分一次，得到联合累积量。五重微积分基本定理在方箱上取交替角和。角上中心位集取所有正坐标，余项相对 \(O_b(e^{-R})\)，一次项及常数全消。绝对收敛可将 \(|v_j|\) 最大的一位减去其零一端点，给其余四位后偏差均值由 80 个两项配分比乘 \(c_j\) 及其倒数的最大值乘 \(e^{-\|v\|_\infty}\) 控制。分区系数绝对值和 \(1+15+50+60+24=150\)。这不提供跨格一致的截尾长度。

独核 DBD34。给定环境，热半群 \(P_s\) 可逆、保正、保常数。输出列 \(Q_b\) 和为一，另取正概率 \(q_b\)。在 \(\mu(dx)Q_b(x)\) 上 \(J f(x,b)=f(x)\)，令 \(D\) 乘 \(P_sQ_b/q_b\)。则
\[
 \langle h,JP_sJ^*h\rangle
 =\left\|\sum_bP_{s/2}(Q_bh_b)\right\|^2
 \le\sum_bq_b^{-1}\langle Q_bh_b,P_s(Q_bh_b)\rangle
 \le\langle h,Dh\rangle .                                      \tag{DEC6}
\]
前一个差是带 \(q_b\) 的方差，后一个差是对称边底上 \((h_b(x)-h_b(y))^2 Q_b(x)Q_b(y)/(2q_b)\) 的积分。既需正半群谱又需转移保正。移 \(u>0\) 后按逆序取逆再压回 \(J\) 得 DBD35，积分 \(0<u<e^{-v}\) 用 \(\log(1+e^{s\lambda-v})\le s\lambda+e^{-v}\)。未对 \(JP_sJ^*\) 核空间取对数。

复核 DBD38–40、60–61，暂用该稿径向记号。\(I_j\) 递减，\(\Delta_j=I_{j-1}-I_j\)，\(I_*\le I_{2n}\)，\(I_0\le M_0=C(1+\beta)L^3\)，\(n\asymp L\)。DBD36 给
\[
 I_{j-1}-L_j-e_\omega\le\sum_{r'=j}^{j+m_j}\Delta_{r'}+12s_j\Delta_j .
                                                                    \tag{DEC7}
\]
取 \(a_j=j^p,A_v=\sum_{j\le v}a_j,\ v=\min(r',n)\)，\(1+m_j\le j/[8(p+1)],\ s_j\le j/[96(p+1)]\)。付到 \(\Delta_{r'}\) 的第一项至多 \(v/[8(p+1)]\) 个 \(v^p\)，第二项再付同量。故系数 \(\le A_v/4\)，且
\[
 \sum_{r'=1}^{2n} A_{\min(r',n)}\Delta_{r'}
       =\sum_{j=1}^na_j(I_{j-1}-I_{2n}),\qquad
 A_n^{-1}\sum_{j=j_0}^n a_jL_j
       \ge I_*-e_\omega-M_0A_{j_0-1}/A_n.                       \tag{DEC8}
\]
保留 \(I_{2n}\) 才有系数一。\(j_0=\lceil n^{1-\alpha_0}\rceil,\ \alpha_0(p+1)>3\) 给末项 \(o(1)\)。DBD13 和真负尾给典型环境 \(e_\omega=o(t_{\rm DBD}),\ I_*\ge(2-o(1))t_{\rm DBD}\)，故 DBD40 成立。另将 DEC7 先放大到公共 \(s^*,m^*\) 再取 \(L_j\) 下确界。若 \(I_*>0\)，
\[
 \sum_{j\le n}\left(1-\frac{\underline L_j+e_\omega}{I_{j-1}}\right)_+
 \le (1+m^*+12s^*)\sum_{r'=1}^{2n}\frac{\Delta_{r'}}{I_{r'-1}}
 \le (1+m^*+12s^*)\log(M_0/I_*).                               \tag{DEC9}
\]
用相对费用时每项分母只能向后移。取 \(s^*,m^*\) 至多 \((\alpha+o(1))n/(1+\log L)\)，失守比例至多 \((39\alpha+o(1))/\eta\)，因 \(39=3(1+12)\)。固定比例时长下该式不再有用。譬如抽象地取 \(I_j=I_0e^{-bj/n}\)，\(b\sim\log L\)，\(I_0=e^{2b}I_*\) 仍可低于 \(M_0\)，而 \(12s\Delta_j\ge I_{j-1}\) 对 \(s\asymp n\) 全部成立。这个数列只反驳从 DEC7 单独推得逐位置改进。

### 2.2　RC28–33 的换底及第二个缺口

**比较试验。** 唯一一次按 \(\pi\) 抽 \(I\)，给定后第一窗、补片版的第二窗及 \(k\) 个标准框各取独立真行。RC4 的输入是给定一只新框的 \(D\) 及至多 \(r\) 份同号、相互独立的开弧记录后，任何预定共同归一预测 \(Q\) 都满足 \(\Pr\{\log(k_D/Q)<t\}\le\varepsilon\)。每份记录须在宽严格小于 \(1/8\) 的时间窗里，沿 \(x\) 有固定开口。两张余片在两个不同窗，不能把同一张片用两种挖法合读。

核对 RC28 的物理装箱。第二窗小矩形按时间排 \(\asymp1/h\) 行，行间留 \(h\)，每行排 \(\asymp 1/(d+h)\) 列，列间留 \(h\)。按 NT7 只在每行两端及第一窗的固定外端加分点，层内任意稠密读法均在真实条件桥内。单片只加该时点。将独立分点比较律再换回各行自身边缘，按 \(\sum a_i^2\le C\) 付 \(C^{O(1/h)}e^{C/h^3}/W\) 乘多项式。行内依 RC28 所用 NC36–39 逐列剥离，时间宽与最小空间隙之比有界，费用至多多项式乘 \(e^{C/h^3}W^{-\alpha_1}\)，\(\alpha_1>0\) 固定。再按 [XD9](../physical-diagonal176/CUTS.md) 平移回标准位置。取大 \(H_0\) 后
\[
 \sum_i\pi_i\operatorname{TV}
  (P_i^{T,(D,A,V)_{[k]}},P_i^T\otimes(P_i^{D,A,V})^{\otimes k})
 \le\varepsilon\quad(k\le k_1).
 \qquad
 \sum_i\pi_i\operatorname{TV}(P_i^{T,T'},P_i^T\otimes P_i^{T'})
 \le\varepsilon .                                                \tag{DEC10}
\]
第二式只需固定外端。两式中 \(T\) 都可先取整个固定包络再投影。没有对一步宽带用最短步为 \(1/L\) 的 NT7。

任一固定完整时间片 \(Z\) 按 RC18、[SP1–2](../physical-split182/AVOID.md) 有好号非负单位列 \(f_i\)，\(\|[f_i]\|\le C,\ \sum_i\pi_i\operatorname{TV}(P_i^Z,f_i^2)\le\varepsilon\)。比较试验后验为 \(b_i\)，有 \(E(\sum\sqrt{b_i})^2\le C\)。前 \(m\) 大名单遗漏概率至多 \(C/(m+1)\)，由名单外 \(\sqrt{b_i}\le\sum\sqrt{b_j}/(m+1)\)。此名单移到真律只花 TV。若 \(J\) 包含 \(Z\)，取 \(m=\lfloor e^{v/2}\rfloor\)，在名单内用真后验逐项付 \(e^{-v}\)，得
\[
 \Pr_\Sigma\{-\log p_\Sigma(I\mid J)>v\}\le C e^{-v/2}+\varepsilon .
                                                                    \tag{DEC11}
\]
第一窗是双带时也可直接用固定端点或 §5 的识别器。比较试验中的额外框不妨加入 \(J\)，只要号与 \(Z\) 的边缘不变。

**链式。** 记 \(H_*=C\)（补片）或 \(H_*=H\)（中截面），\(\mathcal C=(H_*,D_{[k]})\)，\(C_j=(\mathcal C,V_{<j})\)。独立比较试验中 \(L_j=\log[q_I(V_j\mid D_j)/p(V_j\mid C_j)]\)，\(N=\#\{j:R_{I,j}<t/2\}\)。当前 \(A_j\) 不给。对其余框按每组至多 \(k_1\) 个组装在一份新原样本的同一开弧中，观测各 \(D\) 和需要的旧 \(V\)。至多 \(\lfloor r/3\rfloor\) 组，再加两份开弧仍在 RC4 限制内。预测始终用**独立试验的** \(p(V_j\mid C_j)\) 作固定函数。DEC10 只比较评估此函数的事件，付 \(O(r\varepsilon)\) 后换回。故所有 \(L_j\ge t-R_{I,j}\) 除去 \(\varepsilon\)。另有 \(E[e^{(-L_j)_+}\mid I,C_j]\le2\)。迭代负尾并用链式，除去 \(\varepsilon\)，
\[
 Nt/2-U-k\log 2
 \le\sum L_j=\log\frac{p(V_{[k]}\mid I,\mathcal C)}{p(V_{[k]}\mid\mathcal C)}
 \le-\log p(I\mid\mathcal C).
                                                                    \tag{DEC12}
\]
要换成 \(-\log p(I\mid H_*)\)，用 \(E[p(I\mid H_*)/p(I\mid\mathcal C)]\le1\) 再付 \(U\)。这里 \(N\mid I=i,H_*\sim\operatorname{Bin}(k,e_i)\)，与 \(\mathcal C\) 没有这种条件独立。\(k=O(U^{5/3})=o(t)\)，只读预订的一个次序。若 \(k\le k_1=O(U^{2/3})\)，对全部 \(3^k\) 种选组取并仍是指数小。

**把费用放回原格。** 记 \(\xi=-\log p_I(C)\)，\(J_B=\log[p_\Sigma(B\mid I,C)/p_\Sigma(B\mid C)]\)。中截面版对 DEC12 的联合及边缘密度取真律，付四个对数各一。补片版只换回 \((I,C)\) 的两个对数，全部预测框已边缘化。每个换底误差在真律上至多 \(C\,\operatorname{TV}\)，因为两密度比跑出 \([e^{-1},e]\) 的区域可分别用正负差支付。此处用 DEC10。补片版再用 \(J_B=\xi+\log p_\Sigma(I\mid C,B)\) 和 DEC11，因为 \((O,B)=T'\)。中截面版本来就有 \(J_B\le\xi\)。取 \(v=2U\)，充分晚层有
\[
 \boxed{\quad
 \Pr_\Sigma\{\xi\ge J_B\ge at/3\}\ge F_a-\varepsilon,\qquad
 1\le a\le k .\quad}                                               \tag{DEC13}
\]
尤其在补片版，原格只有**两个**真实窗，未把 \(O(U^{5/3})\) 个独立框塞进一只圆。该结论依赖先丢掉框再用完整第二片封住后验。中截面版保留了每一面真实的 \(D_{[k]}\)。

对任一第一窗读数 \(X_0=x\)，给 \(X_0,C\) 后的输出若再给号，联合真分母满足 \(\Pr\{\log[p(B\mid I,X_0,C)/p(B\mid I,C)]<-v\}\le e^{-v}\)。由 \(p(B\mid X_0,C)\ge\theta_I p(B\mid I,X_0,C)\)，DEC11–12 的余量给
\[
 \Pr\{\imath_\Sigma(X_0:B\mid C)\ge at/3\}\ge F_a-\varepsilon,\quad
 I_\Sigma(X_0:B\mid C)\ge tk e/6-\varepsilon,\quad
 H_{\rm Sh}(I\mid C)\ge tk e/3-\varepsilon .                      \tag{DEC14}
\]
这里在 \(at/2\) 后统一扣 \(O(U+k+1)\) 才降至 \(at/3\)。对比较试验保留 \(H_*\) 的真号条件熵同样成立，涵盖 RC33。互信息均值用 \(z=\imath,\ f=(z/2){\bf1}_{z\ge t/3}\)，给 \(C\) 后的边缘积满足 \(E_- e^f\le1+e^{-t/6}\)。由 \(D\ge E_+f-\log E_-e^f\) 和 \(\sum_{a=1}^k F_a=k e\) 得出。未把 TV 乘以无界信息量。

复核 RC31。两栏相对其条件边缘积的真密度为 \(w\)。若一范数误差 \(d_C\) 的有符号近似秩为 \(R_C\)，则
\[
 \Pr_+\{\log w\ge z\}
 \le E\min(1,d_C)+\Pr\{\log\max(1,R_C)>z-v\}+e^{-v}.              \tag{DEC15}
\]
给 \(C\)，事件的每个纵截面在第一边缘下质量至多 \(e^{-z}\)。对近似行空间在一范数单位球取绝对行列式最大基，任一单位行的各系数模至多一。每行归一后捕获的绝对比例 \(b\in[0,1]\) 积分至多 \(R_Ce^{-z}\)。若近似行质量 \(m\) 指其绝对积分，真行在事件中质量为 \(p\)，该行误差至少 \(|p-m b|+|1-p-m(1-b)|\ge p-b\)，将两项按 \(1-b,-b\) 取有符号组合即可。零行单付误差。故总共只付一次 \(d_C\)。此论证也适用于后文的冷却表。

## 3　使回读只付低谱以外的真费用

先给不需给号近积的判据。写 \(P_s=e^{-s\mathcal G_C}\) 为在 \(\mu_C\) 上保正保常数、自伴的连续 Markov 半群，\(\mathcal E_C\) 为其型。此 \(s\) 是扩散时间。令
\[
 w_b(x)=\frac{p_\Sigma(b\mid x,C)}{p_\Sigma(b\mid C)},\qquad
 G_s(x,b)=P_sw_b(x),\qquad
 D_s(b)=\langle w_b,P_sw_b\rangle_{\mu_C}.
                                                                    \tag{DEC16}
\]
\(E[G_s(X_0,B)\mid C,B]=D_s(B)\)，\(D_s\ge1\) 随 \(s\) 递减。\(G_s\) 在未动的真根 \(X_0,B\) 作回读。后面另写 \(X_s\) 表由 \(X_0\) 出发、给 \(C,X_0\) 后独立加噪的实际冷却场。有限格密度严格正有界，常数可随格变，亦可用有限输出分箱，但分箱后要另验 DEC13。

假定有不依实抽号的非负函数 \(u_i(x,C)\)，满足
\[
 E\sum_i|u_i^2-\theta_i|\le\eta,\qquad
 E_C\sum_i\mathcal E_C(u_i)\le \mathcal B .                       \tag{DEC17}
\]
令 \(f_i^*=u_i\min(1,\sqrt{p_i(C)/\int u_i^2d\mu_C})\)，分母为零时取零。缩小栏范数不增费用，且
\[
 \|f_i^*\|_{\mu_C}^2\le p_i(C),\qquad
 E\sum_i(\sqrt{\theta_i}-f_i^*)^2\le
 E\sum_i|\theta_i-(f_i^*)^2|\le 2\eta .
                                                                    \tag{DEC18}
\]
这一步防止在极小的条件先验上把一项 TV 误差放大为指数大。只在给定 \(C\) 后缩放，故无横向导数。

给任意 \(\lambda,s>0\)，令 \(T_\lambda={\bf1}_{[0,\lambda]}(\mathcal G_C)\)，\(E_b=\{x:P_s w_b(x)\le e^z\}\)。对 \(w={\bf1}_{E_b}w_b\)，\(P_s w\le e^z\) 只需在 \(w>0\) 处。对称边底上用 \(2|v_xv_y|\sqrt{w_xw_y}\le v_x^2 w_y+v_y^2 w_x\)，得 \(\|\sqrt w P_{s/2}\|^2\le e^z\)。低谱上反乘半个热步得 DBD26 的本地式
\[
 \int_{E_b} w_b\,|T_\lambda f|^2\,d\mu_C\le e^{z+s\lambda}\|f\|_2^2 .
                                                                    \tag{DEC19}
\]
令 \(\mathcal A_b=\{i:p_\Sigma(b\mid i,C)/p_\Sigma(b\mid C)\ge e^{4z}\}\)，由真后验 \(\sum_{\mathcal A_b}p_i(C)\le e^{-4z}\)。取 \(\lambda=z/s\)。在 \(\theta_I\ge e^{-U}\) 且 \(|T_\lambda f_I^*|\ge\sqrt{\theta_I}/2\) 上，若 \(J_B\ge4z,\ X_0\in E_B\)，则 \(4e^U\sum_{i\in\mathcal A_B}|T_\lambda f_i^*(X_0)|^2\ge1\)。先**丢号**再对 \(\mu_C(dx)w_b(x)\) 积分，用 DEC18–19。小投影的另一支用真实 \(I,x,C\) 边缘 \(\theta_i\mu_C\) 积分，恰好消掉 \(\theta_i\)。所以
\[
 \begin{aligned}
 &\Pr\{J_B\ge4z,\ \log G_s\le z\}\\
 &\quad\le\Pr\{\theta_I<e^{-U}\}+4e^{U-2z}+16\eta
      +8 E_C\sum_i\|(1-T_{z/s}) f_i^*\|_2^2 .
 \end{aligned}                                                   \tag{DEC20}
\]
没有用 \(x\perp B\mid I,C\)，也未将 \(w_b\) 换成独立试验的核。若再有 \(\log D_s<z/2,\ \log G_s>z\)，条件 Markov 只付 \(e^{-z/2}\)。

取 \(z_a=at/16\)，\(\eta\le\varepsilon\) 且 DEC11 对 \((x,C)\) 成立。由 DEC13、20，
\[
 \boxed{\begin{aligned}
 \Pr\{\log G_s>z_a,\ \log D_s\ge z_a/2\}
       &\ge F_a-\varepsilon-8s\mathcal B/z_a ,\\
 E\log D_s &\ge tk e/64-\varepsilon-8s\mathcal B .
 \end{aligned}}                                                  \tag{DEC21}
\]
第二行用 \(a=1,2,4,\ldots\le k\)。对任意非负 \(Y\)，\(\sum_a(z_a/2){\bf1}_{Y\ge z_a/2}\le2Y\)。\(\sum_a a F_a\ge k e\)。逐谱值 \(\nu\) 有 \(\sum_{z_a<s\nu}z_a\le 2s\nu\)，故 DEC20 的谱尾对均值至多付 \(4s\mathcal B\)，显示式留了余量。这里不逐档套第一行粗界，故无 \(\log k\) 损失。\(D_s\) 的单调性也给所有更短时长同时的对角下端。

第一档取逆，用 \(1-(1-u)^k\ge(1-e^{-1})\min(1,ku)\)，得
\[
 (1-e^{-1})\sum_i\pi_i\min(1,k e_i)
 \le\Pr\{\log D_s\ge t/32\}+\varepsilon+128s\mathcal B/t .
                                                                    \tag{DEC22}
\]
右侧概率可换成 \(\Pr\{\log G_s>t/16\}\)。不能从大迹反推命中，更不能把给号后的分母替代此处的真实混合分母。

## 4　一张完整原片只缺一段

取第一窗的 \(T\) 为一张固定时间片。下面给出一种真实条件扩散，系数可由未抽号前的列和条件边缘计算。单步的时间键仍按真作用积分。

令 \(\mathsf W_\tau\) 为 [SS1](../physical-sheet186/ORBITS.md) 的普通调平核，正根写作 \(e^{\tau\zeta}\)，\(\sup\zeta\le C_0\)。取 \(\Delta=1/L,\ b_0=1/4\)。DEC11 的好号列还满足 \(\sum_i\sup_{0\le\tau\le1}\|(\mathsf W_\tau-1)f_i\|^2=O(1)\)（SP2、NT5，整数步）。把常数个例外号的列置零。固定 \(O\)，写 \(\alpha_i=p_\Sigma(i\mid O)\)，\(m(T)=p_\Sigma(T\mid O)\) 为整片相对于 Haar 的真密度。定义
\[
 \psi_i=\sqrt{\alpha_i}\mathsf W_{b_0-\Delta} f_i,\quad
 d_*=\sqrt{\sum_i\psi_i^2},\quad v_i=\mathsf W_\Delta\psi_i,\quad
 q=\sqrt{\sum_i v_i^2},\quad g=\mathsf W_\Delta d_*,\quad u_i=v_i/g .
                                                                    \tag{DEC23}
\]
真核逐点正，故 \(0<q\le g\)，\(\sum_i u_i^2\le1\)。重要的是先按外读数 \(O\) 取权，未把 \(H\) 也钉在这里。由谱上端，对每一 \(O\) 都有
\[
 \begin{aligned}
 0\le\int(g^2-q^2)
 &\le e^{2C_0\Delta}\sum_i\|\psi_i\|^2-\sum_i\|v_i\|^2\le C\Delta ,\\
 E_O\int\left(|g^2-m|+\sum_i|v_i^2-m\theta_i|\right)&\le\varepsilon,\qquad
 E\sum_i|u_i^2-\theta_i|\le\varepsilon .
 \end{aligned}                                                    \tag{DEC24}
\]
首式在每个正根用
\(e^{2(b_0-\Delta)\zeta}(e^{2C_0\Delta}-e^{2\Delta\zeta})
 \le 2\Delta e^{2b_0C_0}(C_0-\zeta)e^{-2(b_0-\Delta)(C_0-\zeta)}\)，永久零根不贡献。第二行，DEC10 先换成给号后 \(T,O\) 两真行的积。投影至 \(O\) 后仍用真 \(E_O,\alpha_i\)。用 RC18、SP2 和 Cauchy 换 \(f_i^2\) 及 \((\mathsf W_{b_0} f_i)^2\)，所费至多 \(\varepsilon+C\sum_i\pi_i\|(\mathsf W_{b_0}-1)f_i\|\le\varepsilon\)，例外列另付 \(O(1/W)\)。再用首式、\(\Delta\le X^{-4}\)。第三项乘回 \(m\)，以 \(\sum_i u_i^2\le1\) 即得。这里无需固定每个 \(O\) 后的 TV 一致小。

将一步真核在时间连接键 \(\tau\) 积分**前**写作 \(K(T,Y',\tau)\)，含两边各半的纯空间作用。给 \(T,O\)，在下一片及连接键取概率
\[
 d\mathcal K=\frac{K(T,Y',\tau)d_*(Y')}{g(T)}\,dY'\,d\tau,\qquad
 S=\nabla_x\log K,\qquad \Gamma=\operatorname{Cov}_{\mathcal K}(S,S).
                                                                    \tag{DEC25}
\]
\(x\) 是未读原边，度量取单位三球积，\(n_x=3\#\{\text{未读正边}\}\)。先取这些方向的协方差块再求逆。以
\[
 \boxed{\quad A=\frac{g^2}{g^2+m}\,(1+\Gamma/\beta)^{-1},\qquad
 \mathcal E_C(u)=\beta^{-1}\int\langle\nabla_x u,A\nabla_x u\rangle\,d\mu_C .
 \quad}                                                           \tag{DEC26}
\]
定义正生成元 \(\beta^{-1}\nabla^*_{\mu_C}A\nabla\)。注意比值里 \(m\) 是整片密度，型底 \(d\mu_C\) 是已给 \(H,O\) 后的剩余边真条件律。所有系数在每个有限格对 \(x\) 光滑、严格正定。硬号只读远处外两片，积分域与 \(x\) 无关。紧流形上的该散度型给可逆保常数扩散。系数不需要实抽号。此处可计算意为给定有限格表及真实条件积分可定义，未给出多项式复杂度。

确有 \(u_i=E_{\mathcal K}(\psi_i/d_*)\)，
\(\nabla_xu_i=\operatorname{Cov}_{\mathcal K}(S,\psi_i/d_*)\)。将协方差二次式配方，得
\[
 \sum_i\langle\nabla_x u_i,(\beta+\Gamma)^{-1}\nabla_x u_i\rangle
 \le\sum_i\operatorname{Var}_{\mathcal K}(\psi_i/d_*)
 =1-q^2/g^2,\qquad E_C\sum_i\mathcal E_C(u_i)\le C/L .            \tag{DEC27}
\]
末式将 \(H\) 积回，\(m g^2/(m+g^2)\le g^2\)，用 DEC24。没有取 \(\Gamma\) 的全维最大根作无代价替换。

**系数量级。** 沿积测地线，一个 Wilson 面的半迹二阶导绝对值至多该面四个边速率之和的平方。每边至多六面，故 \(\nabla_x^2\log K\succeq-24\beta\,1\)。由 \(\nabla_x^2\log g=E_{\mathcal K}\nabla_x^2\log K+\Gamma\)，固定 \(O\) 对全片 Haar 分部，
\[
 \int g^2\operatorname{tr}\Gamma
 \le 24\beta n_x\int g^2-2\int|\nabla_x g|^2,\qquad
 \Pr_\Sigma\{\operatorname{tr}(A^{-1})/n_x>M\}
       \le C/M+\varepsilon .                                    \tag{DEC28}
\]
在 \(m>2g^2\) 上用 DEC24，余处 \(A^{-1}\preceq3(1+\Gamma/\beta)\)，再用 \(m\le2g^2\)。这排除整体系数随 \(L\) 等比缩小。单一极慢方向还可能对准全部梯度。例如 \(A=\operatorname{diag}(1/n_x,1,\ldots,1)\) 的归一逆迹小于二。若欲在**该片**改用单位系数，一个充分输入是给某个固定 \(M\) 证明
\[
 \mathcal R_M=\beta^{-1} E\sum_i
 \langle\nabla_x u_i,(1-M A)_+\nabla_x u_i\rangle=O(1/L).
                                                                    \tag{DEC29}
\]
因为 \(1\preceq MA+(1-MA)_+\)。DEC28 没有证明此输入。下节给不需它的另一种原边几何。

单片的 DEC21–22 可直接取 \(\mathcal B=C/L\)。在 \(s=L\) 逐档只丢 \(O(1/(a t))+\varepsilon\)，对角均值只丢 \(O(1)+\varepsilon\)。任意 \(s=o(Lt)\) 时第一档的额外误差仍趋零。若 \(e\) 极小，必须看**绝对**误差与被测尾的相对大小。对于 \(s\) 达到 \(L\)，这里没有把未动原根的回读当作实际冷却后两栏的秩下界。

## 5　两段相向的原时间带，单位系数

本节不再用 DEC26 的系数。选第一窗内两对预定固定分点，外对包含内对，各臂从外到内有同样的 \(n\asymp L\) 步。两臂之间隔固定正余隙。沿两臂同时内行，\(Y_j\) 为两片合读，\(S_j\) 为 \(Y_{j-1},Y_j\) 及所有一步时间连接键，\(1\le j\le n\)。先在**普通圆** \(P\) 工作。令 \(J=F_t(Y_n)\)，两端同用 SS12 的对称硬号。原面分隔和 SS12 给
\[
 I\longrightarrow Y_0\longrightarrow Y_1\longrightarrow\cdots
        \longrightarrow Y_n\longrightarrow J,\qquad
 P(I\ne J)\le C/X .                                               \tag{DEC30}
\]
固定四个端点和两外片即可。把完整硬号字母集都纳入，包括之后权为零的号。写 \(b_i(R)=P(I=i\mid R)\)，\(\mathcal M(R)=E_P\sum_i b_i(R)^2\)。条件 Jensen 与以 \(J\) 作预测给
\[
 1\ge\mathcal M(Y_0)\ge\cdots\ge\mathcal M(Y_n)\ge 1-2P(I\ne J).
                                                                    \tag{DEC31}
\]
最后一步可直接比较表示各号的单位坐标向量的条件均方误差。无需每一中间片都能独立识别硬号。

**一步内的平滑。** 每张跨面取外侧切向键 \(a\)，内侧键经两根连接键搬回得 \(b\)，反臂照实际次序取逆，四元数作单位三球。把两臂所有面串在一起。给 \(S_j\) 另取独立标准正态 \(N\)，令
\[
 Z_u=(1-u)a_*+u b_*+\sqrt{u(1-u)/\beta}\,N,\quad
 B_{ij}(S_j)=2\int_{1/4}^{3/4} E_N b_i(Z_u)\,du .
                                                                    \tag{DEC32}
\]
因为 \(\beta(1-\Re U_p)=\beta|a-b|^2/2\)，两个方差 \(u/\beta,(1-u)/\beta\) 的热核卷积恰好给原面。连接键放内侧，\(Z_u\) 可插入 DEC30 的该步。具体地，前向密度记 \(h\)，其中插 \(I=i\) 记 \(h_i\)，反向密度 \(k\)，归一使 \(h k\) 为 \(Z_u\) 密度，则 \(b_i=h_i/h\)。前两者满足 \(2\beta\partial_u=\Delta_z\)，后者满足 \(2\beta\partial_u=-\Delta_z\)。应用到 \(h_i^2/h\) 后分部得
\[
 -\frac{d}{du}\mathcal M(Z_u)=
  \beta^{-1}\sum_i\int |\nabla_z b_i|^2 h k\,dz,\qquad
 \mathcal M(Y_{j-1})\ge\mathcal M(Z_u)\ge\mathcal M(Y_j).
                                                                    \tag{DEC33}
\]
每个内闭区间上前后都是紧支撑输入的高斯卷积，后验在 \([0,1]\) 内，导数由条件均值差给界。用 DBD17 的度数计数，均值映射的微分算子范数平方至多 \(4\cdot6=24\)，不乘面数。于是
\[
 \begin{aligned}
 & B_{ij}\ge0,\qquad\sum_iB_{ij}=1,\qquad
 E_P(1-B_{I j})\le 2P(I\ne J),\\
 &\beta^{-1}E_P\sum_i|\nabla B_{ij}|^2
   \le48[\mathcal M(Y_{j-1})-\mathcal M(Y_j)] .
 \end{aligned}                                                    \tag{DEC34}
\]
首行用增广真律上的 \(E_P b_I(Z_u)=\mathcal M(Z_u)\)。不在重权 \(\Sigma\) 下重新求桥后验。二行将 \(N\) 及 \(u\) 先平均再取平方，系数二来自积分长度。此处全程是原面内部恒等式，无分数格传递。

**选两段的位置。** 令 \(1\le\ell\le n/2\)，起点 \(j_*\) 预先根据普通律的 DEC34 右端选取，使连续 \(\ell\) 步之和最小。因为每项至多被 \(\ell\) 段覆盖，有一个起点所付至多 \(C\ell/(LX)\)。也可在奇偶对齐的起点中取，常数改变。用这两段 \(T=\bigcup_{j=j_*}^{j_*+\ell-1}S_j\)，按 §1 留开口。只存一份共用原边。令 \(u_i=\ell^{-1}\sum_j B_{ij}\) 在这段作平均。每条边至多见于两步的微分。用 DEC2 将普通律一次性换回 \(\Sigma\)，
\[
 \boxed{\begin{aligned}
 E_\Sigma(1-u_I)&\le C/W,\qquad
 E_\Sigma\sum_i|u_i^2-\theta_i|\le C/W,\\
 \mathcal E_C(f)&=\beta^{-1}\int|\nabla_x f|^2\,d\mu_C,\qquad
 E_C\sum_i\mathcal E_C(u_i)\le C/(\ell L W).
 \end{aligned}}                                                   \tag{DEC35}
\]
确实，\(\sum_i|u_i^2-{\bf1}_{I=i}|\le 2(1-u_I^2)\le4(1-u_I)\)，再给 \(x,C\) 作条件平均。全梯度平方费用先乘 \(2/\ell^2\)，再乘 \(CX/W\)。最后只留未给原边的导数。即使起点随格变，取 \(u_i\) 最大的号作预测，错率至多 \(2E(1-u_I)\)。因此 \(\Pr\{\theta_I<e^{-v}\}\le C/W+e^{-v}\)，无需对随格变化的内部时点另用固定间距估计。型的底是实际重权条件律，估计无须在每个 \(C\) 都成立。挑位置不读抽到的场，亦不需把 \(O(L)\) 次 TV 误差加总。

## 6　实际冷却场和条件低谱

先取双带，\(X_s\) 用 DEC35 的单位系数半群，\(\widehat I(X_s)\) 报 \(u_i\) 最大的号，平手按固定次序。若 \(u_I(X_0)>3/4\) 且向量变动范数 \(<1/4\)，则报对。由平稳性与谱定理，
\[
 \begin{aligned}
 E\sum_i|u_i(X_s)-u_i(X_0)|^2
 &=2E_C\sum_i\langle u_i,(1-P_s)u_i\rangle\le2s\mathcal B,\\
 \Pr\{\widehat I(X_s)\ne I\}&\le C/W+C s/(\ell L W).
 \end{aligned}                                                    \tag{DEC36}
\]
\(u_i\) 只读 \(T=(H,x)\)，新的 \(x\) 仍与同一 \(H\) 拼接。对实际冷却后的两栏，给 \(C\) 的边缘仍为 \(\mu_C,p_\Sigma(b\mid C)\)，相对积底的密度恰为 \(G_s(X_s,B)\)，这是可逆性给出的等式。在 \(\widehat I(X_s)=I\) 上，若 \(J_B-\log G_s(X_s,B)>U\)，则
\(p_\Sigma(B\mid\widehat I(X_s),C)>e^U p(B\mid X_s,C)\)。
给 \(X_s,C\) 积分，右侧事件概率至多 \(e^{-U}\)，无需给定报对事件后重新归一。故
\[
 \Pr\{\imath(X_s:B\mid C)\ge at/3-U\}
     \ge F_a-\varepsilon-C s/(\ell L W).
                                                                    \tag{DEC37}
\]
对任意固定 \(0<\gamma<1\)，以下取
\[
 0\le s\le S=\ell L W^{1-\gamma},\qquad \varepsilon_\gamma=C_\gamma e^{-c_\gamma U}.
                                                                    \tag{DEC38}
\]
在任一该时长，对 DEC37 取 \(at/4\) 后应用 DEC14 的积分法与 DEC15 的有符号秩法。\(d_C,R_C\) 现在测的是**实际冷却表**，
\[
 \boxed{\begin{aligned}
 I(X_s:B\mid C)&\ge tk e/8-\varepsilon_\gamma ,\\
 E\min(1,d_C)+\Pr\{\log\max(1,R_C)>at/4-v\}
    &\ge F_a-\varepsilon_\gamma-e^{-v}.
 \end{aligned}}                                                    \tag{DEC39}
\]
此处可用 \(\ell=1\)，每臂只有两张相邻原片与中间连接键。若 \(\ell\asymp L\)，两段都在固定小窗内，时间可到 \(L^2W^{1-\gamma}\) 的常数倍，代价是隐藏的边数也随带宽增长。

**同根全时长。** 任取包含 \(0,S\) 的有限时网。固定 \(C,b\)，以起点 \(\mu_C\) 的平稳路径为底。给 \(B=b\) 的真实路径密度是 \(w_b(X_0)\)。在只读时刻 \(s\) 及其以后路径的递减信息上，密度是 \(M_s=G_s(X_s,b)\)。在真实路径律下 \(M_S/M_s\) 沿时间倒行成均值一的非负鞅，这是将条件期望的分子分母各换回平稳律即得。于是
\[
 \Pr\{\exists s\le S:\ M_s<e^{-U}M_S\}\le e^{-U},\qquad
 G_{2s}(X_0,b)=E[M_s\mid X_0,C,b].
                                                                    \tag{DEC40}
\]
前式先在网格上按首次越界求和。若某个 \(G_{2s}(X_0,b)\le e^{at/4}\)，用 \(X_0,C,b\) 选网内首个这样的时刻。它与同时 \(M_s\ge e^{at/3-2U}\) 的概率至多 \(e^{-U}\)（充分晚层）。结合 DEC37 在 \(S\) 的结论，最后在 \(2S\) 用一次条件 Markov 控制 \(D_{2S}\)。取稠密网极限，有限格扩散有连续路径，平滑正核作用在光滑 \(w_b\) 上连续，得
\[
 \boxed{\quad
 \Pr\{\inf_{0\le s\le S}\log G_s(X_s,B)\ge at/4,\quad
       \inf_{0\le s\le2S}\log G_s(X_0,B)\ge at/4,\quad
       \log D_{2S}(B)\ge at/5\}\ge F_a-\varepsilon_\gamma .
 \quad}                                                            \tag{DEC41}
\]
没有断言 \(G_s\) 本身随时长单调。选时刻时不许读 \(I\) 或未来的冷却噪声。

**直接测低谱。** 对两种几何都可用此法。记 \(N_C(\lambda)=\operatorname{rank}T_\lambda\) 含常数，\(\mathcal B\) 按 DEC27 或 DEC35。每格均为紧流形光滑严格椭圆型。对 \(1\le a\le k,\ z=at/16,\ \lambda>0\)，
\[
 \boxed{\quad \Pr_C\{\log N_C(\lambda)>2z\}
                  \ge F_a-\varepsilon-\mathcal B/\lambda .\quad}    \tag{DEC42}
\]
证明只取 \(p_i(C)\le e^{-4z}\) 的列。置 \(h_i=(f_i^*-e^{-U})_+\)。两种几何均有 \(\sum_i(f_i^*)^2\le1\)。DEC13、11 使 \(\sqrt{\theta_i}\ge e^{-U/2}\) 的所取列在平方和积分中至少占 \(F_a-\varepsilon\)。将这些平方根截低 \(e^{-U}\)，其值至少为原来的 \(1-e^{-U/2}\) 倍。再以 DEC18 和截低的 Lipschitz 性换到 \(h_i\)，平方和积分仍至少 \(F_a-\varepsilon\)。截低不增型，丢掉高谱至多 \(\mathcal B/\lambda\)。另一方面每点至多 \(e^{2U}\) 个 \(h_i\) 非零，
\[
 \left\|\sum_i c_i h_i\right\|_2^2
 \le e^{2U-4z}\sum_i|c_i|^2,\qquad
 \sum_i\|T_\lambda h_i\|_2^2\le\min(1,e^{2U-4z}N_C(\lambda)).
                                                                    \tag{DEC43}
\]
第一式用逐点 Cauchy 及 DEC18，第二式按投影正交基求和。若 \(\log N_C\le2z\)，右端指数小，即证。故双带可取 \(\lambda=1/S\) 仍留指数精度，单片可取 \(\lambda=t/L\) 而付 \(O(1/t)\)。这是给过真实余片后的条件谱，和原物理时间转移的 Gauss 谱是两张不同的表。

## 7　判据何时有内容，反例与物理对照

**可直接尝试的逆命题。** 在补片版选 \(h,d\asymp U^{-1/3}, k\asymp U^{5/3}\)，双带取一步。若给真 \(C\) 后单位系数条件扩散在 \(S=L W^{1-\gamma}\) 有 \(E\log D_S\le M\)，或 \(\Pr\{\log D_S\ge t/32\}\le p\)，分别得到
\[
 e\le \frac{64(M+\varepsilon_\gamma)}{kt},\qquad
 \sum_i\pi_i\min(1,k e_i)\le(p+\varepsilon_\gamma)/(1-e^{-1}).
                                                                    \tag{DEC44}
\]
后一式也可用 DEC42 的 \(\Pr_C\{\log N_C(1/S)>t/8\}\) 替代 \(p\)。实际冷却表的有符号秩上端则直接接 DEC39。\(M=O(1)\) 时是 \(e=O(U^{-11/3})\)。反过来，若全部行 \(e_i\) 都极小，则无论 \(W\) 多大，DEC13 可以不给任何显著命中。这是比 DBD3 额外的前件限制。未证明以上任何真实上端。

* 余片的条件不能删除。取均匀的独立 \(I,H\in\mathbb Z/m\)，\(x=I+H\)，第二窗独立取 \(O\)，\(B=I+O\)。不给余片时 \(x,B\) 独立，给 \(H,O\) 时联合表相对积底的实得密度为 \(m\)。这个小表检验公开信息的次序，没有 Wilson 输入。
* 热回读的两种抽样不能混淆。\(m\) 点上取 \(P_s=\Pi+e^{-s}(1-\Pi)\)，\(\Pi\) 为均匀重抽，输出原点。则 \(G_s(X_0,B)=D_s(B)=1+(m-1)e^{-s}\)，实际 \(G_s(X_s,B)\) 只有概率 \(e^{-s}+(1-e^{-s})/m\) 取得此值，其余为 \(1-e^{-s}\)。取 \(s=(\log m)/2\) 后，前者对数趋于无穷，后者在高概率下趋零。DEC36 的识别估计不能省。
* 单片系数可随全片条件积分变化。它只作用在短缺口的切向量，未证明系数是有限格距函数。双带使用单位系数，漂移仍由条件真边缘决定。若把 \(B\) 当额外固定环境，\(w_b\) 分母和热流都会变。若只在 \(R_I<t/2\) 上再抽，所有概率费用须按实际条件重算。两段带只比对同一次真实外号，未将一条裸历史上相邻的许多格片当成同号独立根。
* 原 DBD58 的径向条件核在不同空间上，且有无条件于按号失手率的下端。DEC35 能将 \(L\) 继续放大，关键是两片合读的**绝对**分类误差 \(O(X^{-1})\)。DBD 的参考字母上没有这条输入。把许多相邻源的平方根后验直接平均，会破坏 DBD21 的次概率恒等式。改用均方根则梯度权可在一处集中，不能直接省下带宽。两条缺失都不由标量计数消去。

以下物理对照沿 [DBD §10](../physical-band196/README.md) 的各自历史。用途是核对前件与单位。

* 紧致 \(U(1)\) 的伴随作用平凡。逐固定盒先取 \(\beta=B_0\log(1/a_{\rm lat}), B_0>8\) 的细格，保留磁分量。\(v_j=\coth(\pi j/32)\)，一色及三独立色 \(q=1,3\) 的三时归一比上端为 \([4v_1v_3/(v_1+v_3)^2]^q<1\)，不满足 DEC1 的平坦极限。
* 三色自由 Maxwell 固定耦合，保留整数电磁通量。空间 \((x,Y_0,Z_0)\)，热长 \(\rho x\)。逐形状先连续化。纵向 \(a_{\rm lat}E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)。方盒同比 \(Y_0E\to2\pi\)，反动量对 \(4\pi<32\)。若 \(Y_0,Z_0\) 固定只增长 \(x\)，则 \(Y_0E\to0\) 而热秩有界。若 \(Z_0\) 固定且 \(x=Y_0\) 增长，通量因子渐近 \([x/(\rho Z_0)]^3\)，三时比 \(64/27\)。不能将退化长宽比下的结论代入正紧方圆。
* 等边共形候选若有正的有限归零普通热迹极限，则 \(X\) 有界。两个不同正根 \(u,v\) 的重数 \(a,b\) 给三迹差贡献 \(abuv(u-v)^2\)。两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 为零，不据此确认 Banks–Zaks 红外相。热 \(\mathcal N=4\) 还须查平坦方向、普通热迹有限性及换轴的反周期条件。带物质行列式的有效作用或周期超迹都不能直接用于 DEC30–33。
* 三维 Ising 解禁闭临界的短周 \(Z_c=1/T_c\) 固定，\(Z_c/u_n\to0\)。固定裸层数时 \(N_\tau a_{\rm lat}\to0\)。这两个极限都没有本稿的方圆输入。
* UV 处 \(4\sin^2(\pi/L)\ll1/\beta\)，物理平方单位另乘 \(a_{\rm lat}^{-2}\)。波数 \(\pi/2\) 的正余弦平方和仍可给辅助根 \(8\sin^2(\pi/4)=4\)。桥参数、条件扩散时长、物理热时间各自独立。原输入 (29)、(54)–(60) 所需两根同参、整色逐对保和、原号与交换号、共同 Gram、两片可见、正窗乘子及其 \(d\chi\)、按面序的色括号和混合项全部保留。DEC35 的局部梯度估计不给 (59) 的带乘子平方距离矩。DEC41 的条件回读也未给 (60) 在 \(XL^2\) 的原号失配与正窗迹比较。

**研究边界。** 未排除 \(W\) 发散，未控制全部不可辨变号、固定号和三维零动量堆积。没有越过物理单尺度 32，没有证明四维指定相质量间隙。

## 8　直接回到 DBD 的径向实验，保留一条连续原带

这里有一条**不需要按号命中**的不同结论。保持 DBD 的墙、原输出字母、单位系数以及真实边缘。让参与扩散的径向带宽 \(w\) 增到常数比例的格周，就能把单个时长从 \(L/(1+\log L)\) 提到 \(cL\)，且不失去趋一的概率。带宽在此处是原边的支撑代价。证明完全在这条带的真条件律上做，没有给带外原边另设冻结条件。

### 8.1　实验及结果

本节恢复 DBD1–4、11–15 的记号。\(d>0\) 固定，\(n=\lfloor dL/4\rfloor\)，\(h\) 按 DEC3，取 DBD3 的 \(t_d=c_* U^2\)。给 \(D\)，或给 \(\omega=(D,\mathcal T)\) 连同两张近片。若只给 \(D\) 则记 \(\omega=D\)。两侧距中心 \(d/8\) 的伴随柱合报 \(H_{\rm in}\)。\(X_j\) 为径向由 \(d/4\) 起双臂同深的整截面，沿外行，\(S_j\) 包含 \(X_{j-1},X_j\) 和全部未给连接键。\(A\) 为外短端。令 \(R=\lceil C_*\log(2L)\rceil\)，取
\[
 \begin{gathered}
 1\le j\le n,\qquad C_1\log(2L)\le w\le n/4,\qquad
 x=\bigcup_{v=j}^{j+w-1}S_v,\qquad m=2w+4\lceil C_0R\rceil,\\
 B=B_j\ \text{在}\ j+m/2\ \text{处取 DBD 的同型外帧},\qquad
 \mu=\Sigma(dx\mid\omega),\quad
 \mathcal E(f)=\beta^{-1}\int|\nabla_x f|^2\,d\mu .
 \end{gathered}                                                   \tag{DEC45}
\]
充分晚格 \(j+m\le2n\)，\(C_0\) 大到容下柱及余隙。可用 DBD54–57 的有限比较字母。\(x\) 可以含许多原格层，只有一份共用交边。\(H_{\rm in}\) 与 \(B\) 均不在其中。用 DEC16 的定义，以 \(\omega\) 替代 \(C\)，取真实 \(p_\Sigma(b\mid x,\omega)/p_\Sigma(b\mid\omega)\)。本节扩散路径写成 \(Y_s\) 以区别于分界 \(X_j\)，\(Y_0=x\)。

存在格无关 \(c_2>0\)。\(C_1\) 固定充分大时，取 \(S=c_2w\)，对每一预定位置（亦可给 \(\omega\) 后定）有
\[
 \boxed{\begin{aligned}
 &\Pr\{\inf_{0\le s\le S}\log G_s(Y_s,B)\ge3t_d/4,\quad
       \inf_{0\le s\le2S}\log G_s(x,B)\ge t_d/2,\quad
       \log D_{2S}(B)\ge t_d/4\}\\
 &\hspace{12mm}\ge 1-\epsilon_0-C e^{-t_d/4}-C L^2 X L^{-60}.
 \end{aligned}}                                                  \tag{DEC46}
\]
\(\epsilon_0\) 为 DBD11 的误率。只给墙时为指数小。加近片时还含 \(C(d+h)(h/U)^{1/4}\)。特别取 \(w=\lfloor n/4\rfloor\) 即给 \(S\asymp L\)。位置可以在允许范围任意预选，未把所有位置的坏率取并。若能在一批固定正概率原根上给该带的 \(\log D_{2S}=o(U^2)\) 或 \(\log G_{2S}(x,B)=o(U^2)\)，便排除 DEC2 的发散前件。这里输出只需一帧和一个时长。

### 8.2　固定中间分界，再控制解除固定的影响

固定 \(\omega\)。原作用分隔使带边缘有密度
\[
 m_\omega(x)\ \propto
  L_\omega(X_{j-1})R_\omega(X_{j+w-1})
            \exp\big(\beta\!\!\sum_{p\ {\rm 带内}}\Re U_p\big) .
                                                                    \tag{DEC47}
\]
端面作用只归一侧。原墙固定，带外积分分为内外两域，硬号筛权只在外域。外域可把两臂的同一端相连，不能连过带中部。由此 \(h_a(x)=p(H_{\rm in}=a\mid x,\omega)\) 只读内端，\(Q_b(x)=p(B=b\mid x,\omega)\) 只读外端，且两字母给 \(x,\omega\) 后独立。端点权可非常不均匀，以下不估计其导数。有限格中正密度、\(h_a,Q_b\) 均光滑，因为柱报告支撑离开带端，求导只作用于原权。

令 \(E\) 为厚带中点完整分界的未给切向原边，双臂同时取。用 \(P_s\) 表 DEC45 的真扩散，\(P_s^0\) 表仅去掉 \(E\) 方向的梯度型后得到的半群。后一个过程把 \(E\) 保持初值，在其余边上用条件真律。给 \(E,\omega\) 后两侧独立且各自平稳。因此对任意矩阵 \(|c_{ab}|\le1\)，\(q_a=\sum_b c_{ab}Q_b\)，
\[
 \begin{aligned}
 \langle h_a,P_s^0q_a\rangle&=\langle h_a,q_a\rangle,\\
 \sum_a\langle h_a,(P_s-P_s^0)q_a\rangle
 &=-\beta^{-1}\int_0^s\int\sum_{i\in E^*}\sum_a
       D_i P^0_{s-v}h_a\, D_iP_v q_a\,d\mu\,dv .
 \end{aligned}                                                    \tag{DEC48}
\]
\(E^*\) 用每边三个左不变单位方向计数，\(D_i\) 取相应方向导数。第二式对 \(\langle P^0_{s-v}h_a,P_v q_a\rangle\) 直接微分。两生成元之差恰好只剩 \(E\) 的型。\(P^0\) 有光滑参数 \(E\)，可在固定参数的紧纤维上解热方程再对参数求导，或对相同积分式取差商。只以 \(P_s\) 作最后检验。

下面给关键的格无关估计。写全生成元（热方程符号）
\(\mathscr L=\beta^{-1}\sum_i(D_i^2+(D_i\log m_\omega)D_i)\)，部分生成元 \(\mathscr L^0\) 只在求和中去掉 \(E^*\)。以下 \(\mathscr L^\#\) 指任一种，活动方向集为 \(\mathcal D\)。对**非端片**方向 \(i\)，
\[
 [D_i,\mathscr L^\#]u=\sum_{k\in\mathcal D}M_{ik}D_ku,\qquad
 \sum_k|M_{ik}|\le C,\qquad
 M_{ik}=0\ \text{若两原边不同且无共面}.
                                                                    \tag{DEC49}
\]
单位三球上整边 Laplace 算子与左不变导数对易。漂移的混合导只读共面，每面乘 \(\beta\)，被型的 \(\beta^{-1}\) 消去。同一原边的括号乘该边一阶作用导，结构常数固定。若一边冻结，三个方向一起去掉。端片的非局部项对内边无导数。逐行有界只用每边至多六面，每面四边。

对活动且非端片的 \(i\) 有一个不问边界条件数的初时估计。若 \(|f|\le1,\ u=P_s^\#f\)，用 \(b(s)=1-e^{-s}\)，则
\[
 (\partial_s-\mathscr L^\#)
   \{b(s)|D_i u|^2+C_3\beta u^2\}\le0,\qquad
 \|D_iP_s^\# f\|_\infty\le C\sqrt\beta(1+s^{-1/2}).
                                                                    \tag{DEC50}
\]
确实首项上界为 \((1+2C)\sum_{k\in\mathcal D}|D_k u|^2\)，次项正好给 \(-2C_3\) 倍同一和。取 \(2C_3\ge1+2C\) 后用最大值原理，冻结时逐纤维使用。此界和字母数、端片势的曲率无关。

在 \(i\in E^*\) 处，\(D_i h_a=0\)。对 \(\sum_a\sigma_a h_a\) 取常数号 \(\sigma_a\in\{-1,1\}\)，其模至多一。DEC49 在冻结方向只剩作用于相邻活动边的一阶项。积分演化方程用 DEC50，再逐点对各号取最大，得
\[
 \sup_x\sum_a|D_iP_s^0h_a(x)|\le C\sqrt\beta(s+\sqrt s).
                                                                    \tag{DEC51}
\]
这里最大化在已经求导之后，故没有对随场变的符号求导，也没有付一个源字母数。

对全热流的 \(q_a\)，沿共面图从 \(E\) 走 \(r_0=\lfloor w/8\rfloor\) 步仍未触及任一端片。所有这些位置的初值导数为零。反复用
\(D_iP_v q_a=\int_0^v P_{v-y}\sum_k M_{ik}D_k P_y q_a\,dy\)，只在最末一次用 DEC50，得
\[
 \sup_{i\in E^*,a}\|D_iP_vq_a\|_\infty
 \le C\sqrt\beta\frac{(C v)^{r_0}}{r_0!}
                     (1+2r_0 v^{-1/2}),\qquad v>0 .
                                                                    \tag{DEC52}
\]
常数项的单纯形体积是 \(v^{r_0}/r_0!\)，奇项把 \((v-y)^{r_0-1}\) 放大到 \(v^{r_0-1}\) 后积 \(y^{-1/2}\)。每步取系数行和及热流上确界压缩，不让端点漂移进入系数。

给 \(Y_s\) 依 \(h_a(Y_s)\) 重抽 \(H_s\)，与 \(B\) 在给 \(Y_s,\omega\) 后独立。其与 \(B\) 的联合律为 \(\langle h_a,P_s Q_b\rangle\)。用 DEC48–52 对任意有界联合检验，\(\#E^*\le C L^3\)，\(r_0!\ge(r_0/e)^{r_0}\)，即得
\[
 \operatorname{TV}\big(\mathcal L(H_s,B\mid\omega),
                         \mathcal L(H_{\rm in},B\mid\omega)\big)
 \le C L^3(1+s)^3(1+r_0)\left(\frac{C s}{r_0}\right)^{r_0}
 \le L^{-60}\quad(0\le s\le c_2 w).
                                                                    \tag{DEC53}
\]
最后先选 \(c_2\) 使括号至多 \(1/2\)，再选 \(C_1\) 大到压住多项式。这里对全部字母对取 TV，未从两个给定有界函数的相关界直接跳到联合表。

### 8.3　从联合律回读真分母

按 DBD11 有 \(\log r_A(H_{\rm in})\ge2t_d\) 除去 \(\epsilon_0\)。\(r_F(a)=p(a\mid F,\omega)/p(a\mid\omega)\) 用未冷却真表。由 \(H_{\rm in}\to X_{j+m}\to A\)，实得 \(r_A/r_{X_{j+m}}\) 的期望至多一，付 \(t_d/4\)。再按 DBD13 从 \(X_{j+m}\) 换到 \(B\) 付 \(t_d/4\)。故结合 DEC53，
\[
 \Pr\{\log r_B(H_S)<3t_d/2\}\le
       \epsilon_0+C e^{-t_d/4}+C L^2 X L^{-60}.                    \tag{DEC54}
\]
\(r_B\) 仍是原表的判别函数。把 \(Y_S,B\) 改按给 \(\omega\) 的真实边缘积抽样，再依 \(h_a(Y_S)\) 补号，此时 \(r_B(H_S)\) 均值为一。换回联合表只乘 \(G_S(Y_S,B)\)，故
\[
 \Pr\{\log r_B(H_S)\ge3t_d/2,\ \log G_S(Y_S,B)<t_d\}
        \le e^{-t_d/2}.                                           \tag{DEC55}
\]
这样无需对近似表的低概率条件逐点换分母。最后 DEC40 用 \(t_d/4\) 代 \(U\)，再用一次条件 Markov，得 DEC46。DEC14–15 的变分及秩论证亦可直接用于 \(Y_S,B\) 的真实冷却表。

**代价所在。** \(w\) 与 \(s\) 需线性配合。只留一步时中间没有一张远离两端的完整分界，DEC49 不能用于端点边，DEC52 也没有可迭代距离。将两端条件势的导数当成单面导数会在这里造成错误。厚带热流投影到两层一般不构成那两层的自主 Markov 半群，不能用投影宣称已得固定两层的同样时长。

### 8.4　更窄带上的检验与相应的秩障碍

还可以把宽度改成 \(C\sqrt{L\log L}\) 而保留 \(cL\) 时长，条件是**仅需区分原联合字母表和给墙后的边缘积**的某个检验有多项式秩。本款精确给出若此时回读不高，原字母上的这类区分为何必须昂贵。秩条件加在检验矩阵上，与 DEC15 对概率表作有符号逼近不同。

给 \(\omega\)，考虑 \(0\le c_{ab}\le1\)，写作实 Hilbert 空间中的
\[
 c_{ab}=\Gamma_\omega\langle U_a,V_b\rangle,\qquad
 \|U_a\|,\|V_b\|\le1 .
                                                                    \tag{DEC56}
\]
若秩为 \(R'>0\) 可取 \(\Gamma_\omega=R'\)。在行空间的上确界单位球中取最大绝对行列式基，则行系数及基的逐项绝对值都不超过一，两边各除 \(\sqrt{R'}\) 即得。亦容许秩很大而另有更小的分解常数。下述估计对每个 \(c\) 同时成立。

记 \(h(x)=\sum h_a(x)U_a,\ q(x)=\sum Q_b(x)V_b\)，均在单位球内。\(q\) 只读外端，对每个外端方向 \(\|D_i q\|\le C\beta\)，因为给端点后对外侧作用求导是与局部面作用导数的协方差，每个面一阶导的模至多 \(\beta\)。硬号和帧均不读该端点边。对 \(i\in E^*\)，\(\|D_iP_s^0h\|_\infty\) 可用 DEC51。剩下只要从带外端把 \(dq\) 传回带中部，这次用平方积分。

确切地，在带的乘积流形上令 \(d_\mu^*\) 为 \(d\) 在 \(\mu\) 的伴随，取一形式上的
\[
 \mathscr A_1=\beta^{-1}(d d_\mu^*+d_\mu^*d)\succeq0,\qquad
 \partial_v dP_v q=-\mathscr A_1 dP_vq .
                                                                    \tag{DEC57}
\]
各 Hilbert 坐标分别作用。恒等式由 \(d^2=0\) 得到。说明需要的局部性。按每一条原边的一形式分块，Haar 积的 Hodge Laplace 不混合不同原边，因为不同因子上的外导与余导的交叉项成对反号。\(d_\mu^*=d_{\rm Haar}^*-\iota_{\nabla\log m_\omega}\)，故多出的部分是负的 Lie 导数除以 \(\beta\)。在一形式上，沿向量场的协变导数保持分块，混合项只来自 \(-\nabla^2\log m_\omega/\beta\)。这也可在任一点用各因子的正规坐标写
\((d\iota_b+\iota_b d)\alpha_i=\sum_j b^j\partial_j\alpha_i+\sum_j\alpha_j\partial_i b^j\) 核对。

给边 \(i\) 到 \(E\) 的共面图距离截于 \(r_0\)，记为 \(\rho_i\)。两端片全取到截值。取常数分块乘子 \(Z_i=\exp(-\sigma\rho_i)\)，\(0<\sigma\le1\)。写 \(\alpha=dP_v q\)，则
\[
 \begin{aligned}
 \langle Z^2\alpha,\mathscr A_1\alpha\rangle
 &\ge \langle Z\alpha,\mathscr A_1 Z\alpha\rangle-C\sigma^2\|Z\alpha\|_2^2,\\
 \|{\bf1}_{E}dP_v q\|_2
 &\le C\beta L^{3/2}\exp(-\sigma r_0+C\sigma^2 v).
 \end{aligned}                                                    \tag{DEC58}
\]
首式对调两边指标取平均，差项系数恰为 \((Z_i-Z_j)^2/2\)。端片内部任意长程系数都乘零。余下非零项只在共面边上，系数块范数有界，行度有界，\((Z_i-Z_j)^2/(2Z_i Z_j)\le\cosh\sigma-1\le C\sigma^2\)。用两倍乘积不等式求和。不把 \(Z\alpha\) 当成某个函数的微分，正性在全体一形式上使用。由 DEC57 对 \(\|Z\alpha\|_2^2\) 微分再积分，初值只在外端，得第二式。

把 DEC48 用于向量内积。在 \(s>0\) 取 \(\sigma=\min(1,r_0/(2Cs))\)，DEC51、58 与 Cauchy 给
\[
 \left|E[c_{H_s B}\mid\omega]-E[c_{H_{\rm in}B}\mid\omega]\right|
 \le C\Gamma_\omega\sqrt{\beta}\,L^3(1+s)^2
                   \exp[-c\min(w,w^2/s)] .                       \tag{DEC59}
\]
这里没有对字母数付费，改付检验本身的分解常数。

给一个确定的用法。在 DBD11–13 的原字母上取
\(c_{ab}={\bf1}_{\{\log r_b(a)\ge3t_d/2\}}\)，其中 \(r_b(a)=p(a\mid b,\omega)/p(a\mid\omega)\)。原联合漏率平均至多 DEC54 的右侧，积底误率逐环境至多 \(e^{-3t_d/2}\)。若对某个 \(M\ge1\)，\(\Pr_\omega\{\Gamma_\omega>M\}\le p_0\)，则在
\[
 B_*=\log(2L)+\log M,\qquad
 C_4 B_*\le w\le n/4,\qquad 0<S\le c_4 w^2/B_*                 \tag{DEC60}
\]
下 DEC46 仍成立，右端再减 \(p_0\)。因为 DEC59 在好环境里至多 \(L^{-60}\)，先选 \(C_4\) 大、\(c_4\) 小，\(S\le C L^2\)。DEC55 的换底不变。同样可用任何 DEC56 的检验，将原联合漏率改作该检验的平均 \(1-c\)，要求给环境的边缘积下 \(E_- c\le e^{-3t_d/2}\)。对非零一检验在补号后按其值取接受概率即可。给定有限格可直接用检验矩阵的秩作 \(M\) 的判据。

故若在 \(w\asymp L,\ S\asymp L^2/\log L\) 的适当常数下出现固定失守比例，就会迫使低秩区分失败。更精确地，在 \(w\gg\log L,\ S\ge w\) 且 \(w^2/S\gg\log L\) 时，取 \(M=\exp(c_5 w^2/S)\)，小的 \(c_5>0\) 使 DEC60 成立。若失守率有固定正下界，则在一批固定正概率的环境上，原高后验事件矩阵的秩必须超过这个 \(M\)。这条逆命题没有假定已取得小秩检验。一般字母数的上端本身远不足以满足 DEC60。

这里还能去掉显式的格点体积因子。把 \(x\) 按中分界分成内半和外半，分界归一边即可。对从内端出发的 \(f=h\)，令 \(\rho_i\) 为到外半的共面图距离截于 \(r_0\)，\(Z_i=e^{-\sigma\rho_i}\)。对 \(f=q\) 则两半反向。再置 \(\chi_i=\min(1,2(1-\rho_i/r_0))\)，使 \(D_i f\) 的全部支撑上 \(\chi_i=0\)，远半部 \(\chi_i=Z_i=1\)。令 \(\alpha_v=dP_v f\)，则
\[
 \begin{aligned}
 M(v)&=\|\chi Z\alpha_v\|_2^2,\qquad M(0)=0,\\
 M'(v)&\le C\sigma^2 M(v)+
     C r_0^{-2}e^{-\sigma r_0}\|\alpha_v\|_2^2,\qquad
 \int_0^\infty\|\alpha_v\|_2^2\,dv\le\beta/2 .
 \end{aligned}                                                    \tag{DEC61}
\]
将 DEC58 的乘子换成 \(\chi Z\)。对共面边展开 \(\chi_i Z_i-\chi_j Z_j=\chi_i(Z_i-Z_j)+Z_j(\chi_i-\chi_j)\)。第一项平方由 \(C\sigma^2\chi_i^2 Z_i^2\) 控，和式中与邻边场量相乘时，可将该权换成邻边权加 \(C r_0^{-2}e^{-\sigma r_0}\)。具体地，先用 \(\chi_i^2\le2\chi_j^2+2(\chi_i-\chi_j)^2\) 和 \(Z_i\le e Z_j\)。只要 \(\chi_i\ne\chi_j\)，就有 \(\rho_i,\rho_j\ge r_0/2-1,\ |\chi_i-\chi_j|\le2/r_0\)。第二项也由同一余量支付。端片内部仍同权。末式是对 \(\|P_v f\|_2^2\) 微分，初范数平方至多一。

积分 DEC61 得 \(M(v)\le C\beta r_0^{-2}\exp(-\sigma r_0+C\sigma^2 v)\)。对实际未固定热流直接求导，
\[
 \frac{d}{dv}\langle h,P_v q\rangle
  =-\beta^{-1}\langle dP_{v/2}h,dP_{v/2}q\rangle,\qquad
 \boxed{\quad
 \left|E[c_{H_s B}\mid\omega]-E[c_{H_{\rm in}B}\mid\omega]\right|
 \le C\Gamma_\omega\frac{\sqrt s}{w}
                       \exp[-c\min(w,w^2/s)] .
 \quad}                                                           \tag{DEC62}
\]
在每半上至少一根梯度处于远半，取该根的 \(M(v/2)\) 上界，另一根按 DEC61 的时间积分作 Cauchy。取与 DEC59 相同的 \(\sigma\)。本式不需 \(w\ge C_1\log(2L)\)，保留相同的原输出余隙，\(w\ge16\) 即可。

因此 DEC60 还可将 \(B_*\) 换成 \(1+\log M+v_0\)，其中 \(v_0\ge0\) 自选，DEC46 再付 \(C e^{-v_0}\)。取 \(M=1\) 时，\(S=\alpha w^2\) 的额外费用是
\[
 C\sqrt\alpha\,e^{-c\min(w,1/\alpha)} .                           \tag{DEC63}
\]
特别，若两端各能读出一份编号，原联合下高概率相等，而给 \(\omega\) 的边缘积下相等率至多 \(e^{-3t_d/2}\)，取两边编号对应的单位坐标向量即可。检验矩阵可满秩，仍有 \(\Gamma_\omega=1\)。固定小 \(\alpha>0\) 后，只需 \(w\asymp\sqrt L\) 即给 \(S\asymp L\)。反过来，在 \(w\asymp L,\ S=o(L^2)\) 时，若有固定失守概率，便不能存在上述高精度的两端编号。一般的高互信息未必给出这种共同编号。更一般地，若 \(w\to\infty,\ w^2/S\to\infty\)，则固定失守率迫使原高后验事件在正概率环境上有
\(\log\Gamma_\omega\ge c'\min(w,w^2/S)\)，否则 DEC62 就足以复现 DEC46。此处 \(\Gamma_\omega\) 可取所有分解的下确界，有限字母时用二者张成的至多两边字母数之和维空间即可。

### 8.5　固定两层的有条件结果

当分解常数有界，还能把参与扩散的原边**减回 DBD4 的两层**，不需要上面的带宽。代价是只要求在一批位置上平均，并让它们共用一个下游字母。用 \(j\) 在 \([\lceil n/2\rceil,n]\) 均匀，取 \(b_*=\lfloor5n/4\rfloor,\ m_j=2(b_*-j)\)。于是 \(j+m_j\le2n\)，每处的 DBD13 均可在 \(b_*\) 读同一帧 \(B\)。位置取整可向内移固定格数。令 \(x=S_j\) 为原两层带连接键，用 DBD4 的单位系数真扩散。给 \(\omega\) 固定 DEC56 的一张检验矩阵，各位置共用同一分解。

在 DBD16 的真高斯桥 \(Z_{j,u}\) 上定义向量
\[
 \begin{aligned}
 h_j(x)&=2\int_{1/4}^{3/4} E_N E[U_{H_{\rm in}}\mid Z_{j,u},\omega]\,du,\\
 v_j(x)&=2\int_{1/4}^{3/4} E_N E[V_B\mid Z_{j,u},\omega]\,du,\qquad
 q_j(x)=E[V_B\mid x,\omega]=E[V_B\mid X_j,\omega].
 \end{aligned}                                                    \tag{DEC64}
\]
\(h_j\) 对应一张由 \(x\) 给出的重抽源概率表，记为 \(h_{j,a}(x)\)，只需在首式用号的单位坐标代替 \(U\)。给 \(Z_{j,u}\) 后两端独立，故在 \(Y_0=x\) 上
\(E[c_{H_{\rm in}B}\mid\omega]=\Gamma_\omega E\langle h_j(x),q_j(x)\rangle\)。
该式保留真实的 \(q_j\)，两个分别积掉噪声的向量不能直接相乘。后面只用 \(v_j\) 估计误差，真实输出始终为 \(q_j\)。

以 \(M_H(F)=E\|E[U_{H_{\rm in}}\mid F,\omega]\|^2\)，\(M_B(F)\) 类同，外层期望也给 \(\omega\)。令
\(\Delta_j^H=M_H(X_{j-1})-M_H(X_j)\)，
\(\Delta_j^B=M_B(X_j)-M_B(X_{j-1})\)。按 DEC33–34 逐坐标对正反两向分别使用，反向将 \(u\) 换为 \(1-u\)，得到
\[
 \begin{gathered}
 \sum_j\Delta_j^H\le1,\qquad \sum_j\Delta_j^B\le1,\qquad
 \mathcal E_j(h_j)\le48\Delta_j^H,\quad \mathcal E_j(v_j)\le48\Delta_j^B,\\
 \|q_j-v_j\|_2^2\le\Delta_j^B .
 \end{gathered}                                                    \tag{DEC65}
\]
向量型是各坐标型之和。最后一式由 \(E[q_j(x)\mid Z_{j,u},\omega]=E[V_B\mid Z_{j,u},\omega]\) 及平方投影差 \(M_B(X_j)-M_B(Z_{j,u})\le\Delta_j^B\)，再对噪声和 \(u\) 用 Jensen。两端都要跨位置共用各自的向量表才能直接望远镜。逆向证明中，连接键仍按原来的分配积分。给外帧的因子进入 DEC33 中反向热方程的那一侧，故反向导数只改变符号。

给冷却后的 \(Y_s\) 用 \(h_{j,a}(Y_s)\) 补号 \(H_s\)。对 \(\langle(1-P_s)h_j,q_j\rangle\) 先写 \(q_j=v_j+(q_j-v_j)\)。第一项两边各用一次 \((1-P_s)^{1/2}\)，第二项用 \((1-e^{-s\nu})^2\le s\nu\)。故
\[
 \boxed{\begin{aligned}
 |E[c_{H_s B}-c_{H_{\rm in}B}\mid j,\omega]|
 &\le \Gamma_\omega(48s+\sqrt{48s})\sqrt{\Delta_j^H\Delta_j^B},\\
 E_j|E[c_{H_s B}-c_{H_{\rm in}B}\mid j,\omega]|
 &\le 2\Gamma_\omega(48s+\sqrt{48s})/n .
 \end{aligned}}                                                   \tag{DEC66}
\]
只在给环境后的原两层上用了热半群。源与原边联合律无需保持，唯一被重抽的是证明中的源。

对 DEC60 之前的原高后验检验，或同样低积底接受率的其他检验，按 DEC55 和 DEC40 原样换回，DEC46 在此均匀位置的两层实验中成立，右端再减
\[
 \Pr_\omega\{\Gamma_\omega>M\}
       + 2M(48S+\sqrt{48S})/n .                                  \tag{DEC67}
\]
一般检验将 \(\epsilon_0+C e^{-t_d/4}+C L^2 X L^{-60}\) 中来自原联合漏判的部分换成该检验的实际漏率。故若 \(M=O(1)\) 且异常环境率趋零，取 \(S=\alpha n\) 时只另付 \(O(\alpha)+o(1)\)。\(1\le M=o(\log L)\) 也可用 \(S=\alpha n/M\) 超出 DBD58 的时长。反之，若原两层在某个 \(S\ge1\) 的同帧检测有固定正的失守率，原高后验检验的最小分解常数须在一批固定正概率环境上至少为 \(c n/S\)。若失守延续到所有足够小的固定 \(\alpha\) 且概率下端统一，则这些原表不能有统一有界的分解常数。这里没有从 DEC13 或 DBD11 推出有界分解常数。单独的大信息量不能代替此条件。

**反例检验。** 高后验在一般正表上确实不足以自动给 DEC67 的小常数。取素数 \(p\)，一方为模 \(p\) 平面点 \((x,y)\)，另一方为 \((m,b)\) 所定直线 \(y=mx+b\)，各 \(N=p^2\) 个。记关联矩阵为 \(M\)，全一矩阵为 \({\bf J}\)。正表取
\[
 P_+=(1-\eta)M/(Np)+\eta{\bf J}/N^2,\qquad
 P_-={\bf J}/N^2,\qquad
 |E_+c-E_-c|\le (1-\eta)\Gamma/\sqrt p .                         \tag{DEC68}
\]
取 \(0<\eta<1\)。两边缘均匀。两点横坐标相异恰好同在一条线上，同横坐标的相异点没有共同线，故 \(MM^\top=p\,1+{\bf J}-\operatorname{diag}({\bf J}_p,\ldots,{\bf J}_p)\)。因此 \(M\) 去常数方向后的算子范数为 \(\sqrt p\)。对 DEC56 按坐标用此范数和 Cauchy，两边平方和至多 \(N\) 即得。取 \(\eta=1/p\) 后，真表以趋一概率给出至少 \((\log p)/2\) 的对数比，积表落在关联事件的概率为 \(1/p\)。但任何有固定正区分度的检验都需要 \(\Gamma\ge c\sqrt p\)。此例只测定信息输入的逻辑边界，不含 Wilson 传递或原面的几何。

## 9　离线核查

在本目录执行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](check.py) 用确定小表及原面单元复算，含非均匀条件概率、非对角谱、真实归一、截低、热流与倒向鞅。另验冻结分界积分恒等式、两层投影反例、双向桥中必须保留的真输出核、加权一形式及 DEC68 的五张关联表。小表不模拟四维 Wilson 尾。[Audit.lean](Audit.lean) 用 Lean 4.32.0 核对 96 条标量与有限和结论，含一次有符号行误差、低谱截断费用的二倍和、协方差配方、相邻段微分计数、热复合、冻结分界的符号和、真换底、一形式的分块差、截断余量及双向桥费用。脚本逐条核对公理输出，仅准标准环境的命题外延、选择与商。条件积分、流形分析、谱测度与同史极限由正文证明，未声称已整篇形式化。
