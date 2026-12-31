# 移动原峰每个横行在行底以上的开窗计数

2026-12-31，条件推导。沿 [#328 Omni §§1–2](../physical-omni328/Omni.md)、[Visible497 §1](Compare.md) 的同一普通 S1 历史与 A277.4 峰列。本页把 [#331 Divisor (D5)–(D9)](../physical-nearband331/Divisor.md) 的整除论证用于移动的 \(Y\asymp T\)。另外将同模全部提升的整数误差相加，得到更大的计重下界。小分母留下缩短空间的横行，最末还要单列三整数全零的贡献。

## 1　横行、余类和间距

固定充分大的峰参数 \(m_{\rm peak}\)，\(a=A(1)\to1/m_{\rm peak}>0,\ H=\log Y\)。普通空间 \((Y,1,1)\)，写
\[
 d_i(Y)=aY-\mu_i(Y),\qquad I_L(Y)=\{i:\ell_i=L,\ (k_i,\ell_i)\ne0\},
 \qquad d_L(Y)=\min_{I_L(Y)} d_i(Y).
\]
\(k_i\in\mathbb Z,\ \ell_i,L\in\mathbb Z^2\)，缺位取 \(+\infty\)。在其它普通空间 \(y\) 仍用本层同一个 \(a\)。下略 \(Y\)。记 \(I_{q,r}=\{i\in I_L:k_i\equiv r\bmod q\}\)，\(b_{q,r}\) 是该类最低能量。所有计重都按谱份。取固定 \(A>1,\ A'>0\)，只论 \(d_L\le AH\) 的行，允许行和窗随层变化。

**整行结论。** 给定 \(d_L\le E<F\le A'H\)，记
\[
 w_b(E,F)=\sqrt{(F-b)/H}-\sqrt{(E-b)/H},\qquad
 \tau_H=\frac{\log H}{\log\log H}.
\]
在 \(Yw_{d_L}(E,F)\ge C H\) 时，同一开窗 \((E,F)\) 内有
\[
 \boxed{\quad
 \#\{\text{谱份}\}\ge cYH w_{d_L},\qquad
 \#\{\text{不同真纵整数}\}\ge cYw_{d_L}\tau_H,\qquad
 \#\{\text{不同能量}\}\ge c\frac{Yw_{d_L}}{H}.
 \quad}                                                        \tag{G1}
\]
特别，行底到 \(A'H\) 之间任何空隙在 \(\sqrt{(E-d_L)/H}\) 坐标中宽至多 \(CH/Y\)。在原能量中至多 \(O(H^2/Y)=o(1)\)。若只看行底右侧紧邻的空隙，上端为 \(O(H^3/Y^2)\)。开窗两端的根都不给窗内计数。这里排除的是该段内固定宽度的空隙。行底本身可随层增高。

**逐余类结论。** 下表给起算点 \(b\)。有固定整数 \(D\)，设 \(R=D!\)，\(g=\gcd(q,R,L_1,L_2)\)。对任意整数 \(q\ge1,\ r\bmod q\)，在
\[
 b\le E<F\le A'H,\qquad X=\frac{Y}{q}w_b(E,F)\ge C H
\]
时，\(I_{q,r}\) 在开窗中满足
\[
 \boxed{\quad
 N\ge c H X,\qquad V\ge c X\tau_H,\qquad Z\ge c X/H ,
 \quad}                                                        \tag{G2}
\]
其中 \(N,V,Z\) 分别为谱份、不同真纵整数和不同能量的数目。常数 \(c,C\) 可依赖固定前件、\(A,A'\)，下文允许调整。此处及 (G1) 均只论充分晚的层。

| 条件 | 可用起算点 \(b\) |
|---|---|
| 任意 \(L\)，任意 \(q,r\) | 该类自己的 \(b_{q,r}\) |
| \(L=0\)，包括 \(r=0\) | \(d_L\) |
| \(L\ne0,\ g\mid r\) | \(d_L\) |
| \(L\ne0\)，任意 \(q,r\) | \(b_{g,r\bmod g}\) |
| \(d_L\le2H\)，任意 \(q,r\) | \(d_L\) |

第一行在 \(L=0,r=0\) 时还须比较两个起算点，见 §4。若 \(b=+\infty\)，相应类为空。特别地，任一余类只要在 \(E\) 或以下已有一份，就可在 (G2) 直接使用 \(X=Yw_{d_L}(E,F)/q\)，因为 \(w_{b_{q,r}}\ge w_{d_L}\)。第三行包括所有横标互素的行、所有 \((q,R)=1\) 的模数。任一行、任一模至少 \(q/R\) 类从行底起算。第四行仅需至多 \(R\) 个固定模 \(R\) 的余类最低值，按合并取最小即可。若 \(L\ne0\) 且 \(g\nmid r\)，还有 §3 的判据 (G8)。在可能有小分母抵消时，本文保留各类的起点。

上表任一适用起点 \(b\le A'H\)，在 \(q\le cY/H\) 时有
\[
 0\le b_{q,r}-b\le C Hq^2/Y^2.                               \tag{G3}
\]
若 \(b_{q,r}=b\)，此式自动。由 (G2)，对任意空窗有
\[
 F-E\ \le\ C\left(\frac{qH}{Y}\sqrt{H(E-b)}+
                             \frac{q^2 H^3}{Y^2}\right) .        \tag{G4}
\]
特别每个固定模的每类在自身起点以上至 \(A'H\) 都无固定宽度的空隙。取 \(q=1\) 得 (G1)。取 \(E=d_L\) 时，计重可另用 [#328 Edge (E8)](../physical-omni328/Edge.md) 和 [Edge490 Visible §5](Visible.md) 的**含端点**估计。它们的窗包含行底全部重数。

## 2　换基到所有小分母，留下零标记

先固定 \(B\ge100(1+A+A')\)，再定精度 \(J_*>10B+2(A+A')+500\)，最后取 \(D\ge5\) 足够大。固定 \(p_0\equiv1\bmod R\)，大于 \(D\) 和 [Visible (V1)](Visible.md) 的分母下端。对一批待用模数取 \(M\) 至少等于它们的最大值和 \(Dp_0\)。在
\[
  6\le s\le Y/(D^2 M),\qquad s\le t\le2s
\]
写 \(F_t\) 及 \(C_t=H_Z(Dt,Y/D)\) 如 Omni (5)。设 \(p/j\) 最简，\(2\le j\le M\)，\(\omega\) 为两横角。则
\[
 \begin{aligned}
 F_t(p/j,\omega)
   &=H_Z^0(jt,Y/j;(0,j\omega))+O(Y^{-J_*s}),\\
 F_t(p/j,\omega)&=C_t+O(Y^{-J_*s})\qquad(j>D).                 \tag{G5}
 \end{aligned}
\]
第一式先用 [Twist §6](../physical-diaglaw326/Twist.md) 的整换基。若 \(up+vj=1\)，长热时 \(Y/j\) 的空间长列为 \((jt,j\omega)\)，时间缝列系数是 \((u/j,0,0)\)。仅去时间缝，换回无空间缝的普通表，即得到所示横角 \(j\omega\)。由 Twist (16) 误差至多 \(C e^{-c(Y/j)\log(jt)}\)。因 \(js\in[6,Y/D^2]\) 且 \(\log z/z\) 递减，有
\[
 (Y/j)\log(jt)\ge D^2s\log(Y/D^2)\ge (D^2/2)sH.
\]
第二式沿 Omni (5) 比较到共同矩形 \((Y/(jD),jDt)\)。所有所用短边至少 \(Ds\)，较大边至少 \(\sqrt Y\)，Twist (16) 常数先于 \(D\) 固定。只要求约分后的 \(j>D\)。第一式也适用于 \(j=1\) 的零频，误差为零。

对 \(j\le D\) 定义
\[
 U_j(t)=
 \begin{cases}
 \mathbf1_{\{j\mid L\}}\displaystyle\sum_{i\in I_{L/j}(Y/j)}
                       e^{-jt d_i(Y/j)}, &L\ne0,\\[3pt]
 \displaystyle\sum_{i\in I_0(Y/j)}
       (1-\cos(2\pi k_i/p_0))e^{-jt d_i(Y/j)}, &L=0.
 \end{cases}
\]
\(j\mid L\) 指两分量同时整除，不整除时首式直接置零。\(U_j\) 是对能量 \(j d_i(Y/j)\) 的非负测度的热矩。记 \(G_0(t)=\sum_{I_0(Y)} e^{-td_i(Y)}\)，
\[
 \mathcal Z(t)=\sum_{(k_i,\ell_i)=0}e^{-td_i(Y)},\qquad
 \mathcal B(t)=h e^{-atY}+C_t-\mathcal Z(t),\qquad
 c_j(r)=\sum_{\substack{p\bmod j\\(p,j)=1}}e^{-2\pi i pr/j}.
\]
\(c_1=1\)。每个模数 \(q\le M\) 有
\[
 \boxed{\quad
 q\sum_{I_{q,r}}e^{-td_i}
 =\sum_{\substack{j\mid q\\j\le D}}c_j(r)U_j(t)
    +q\mathbf1_{\{L=0,\ r=0\bmod q\}}\mathcal B(t)
    +O(qY^{-J_*s}).
 \quad}                                                        \tag{G6}
\]
这里 \(\mathcal B(t)=G_0(t)-U_1(t)+O(Y^{-J_*s})\)，不作小量处理。

为核对 \(L=0\)，在空间 \(Y/j\) 的热时 \(jt\) 插 \(\pm1/p_0\) 周和任意横角 \(\omega'\)。按 (G5) 第一式的换基去时间缝，与在原空间 \(Y\) 插 \(\pm1/(jp_0)\) 周及 \(\omega'/j\) 的读数比较。两次都到同一普通空间 \(Y/(jp_0)\)、热时 \(jp_0t\)、横角 \(p_0\omega'\)。误差只付上段的 \(jp_0\le M\)。原空间用第二式，故短空间这两个插入都等于 \(C_t+O(Y^{-J_*s})\)。固定同一横角取二者平均，再从零纵插入减去、取横零系数，恰得 \(U_j(t)\)。横角乘 \(j\) 保持零系数。对 \(L\ne0\) 取横系数则直接给 \(j\mid L\) 的条件。最后有限纵反演，同一约分分母的相位之和为 \(c_j(r)\)。共同 \(C_t\)、扣掉的 \(h\) 和应剔除的 \(\mathcal Z\) 恰留下 (G6) 的第二项。三整数全零的根无论是否靠近行底都计入这笔，不能把 \(\mathcal Z\) 等同于平台。

**提升恒等式。** 暂称 \(L\ne0\) 或 \(r\ne0\bmod q\) 的表为可用表。若 \((l,R)=1,\ r'\equiv r\bmod q,\ ql\le M\)，则对可用表
\[
 l\sum_{I_{ql,r'}} e^{-td_i}
       =\sum_{I_{q,r}}e^{-td_i}+O(lY^{-J_*s}).                 \tag{G7}
\]
确实 \(j\le D\) 时 \(j\mid ql\) 等价于 \(j\mid q\)，相位和不变。证明 (G7) 也可只用 Omni (5) 和小分母插入逐项相消。\((l,q)=1\) 不需要。若 \(L=0,r=0\)，先改用模 \(p_0q\) 的非零提升 \(q\bmod p_0q\)，它的窗内份数和不同整数都是所求表的下界。此后只在该提升上用 (G7)。

## 3　共同多项式与各类的第一份

以下把 \(b\) 用作能量起点，\(0\le b\le B H/100\)。在本节的类底估计中允许 \(b\le\max(A,A')H\)。取
\[
 m=\left\lfloor\frac{BHY}{4D^2 M}\right\rfloor,\quad
 s=\frac{2m}{BH},\quad n=\lfloor m/3\rfloor,\quad h_1=\lfloor3m/2\rfloor,
 \quad x(z)=e^{(b-z)/(BH)} .
\]
选 \(M\le cY\) 使 \(s\ge6\)。在 \(z\ge b\) 置
\[
 \theta(z)=\arccos x(z)=\Theta\left(\sqrt{(z-b)/H}\right),\quad
 \Theta(u)=\arccos e^{-u^2/B}.
\]
\(\Theta'(u)=2u/(B\sqrt{e^{2u^2/B}-1})\)，在 \(0\le u\le\sqrt{A'+1}\) 上有固定正上、下界，零端取右极限。对 \(b\le z\le(A'+1)H\)，\(x(z)\ge0.95\)。

在角圆上使用 [#331 Mass (10)](../physical-nearband331/Mass.md) 的偶非负核 \(K_n\)，度数至多 \(n\)，归一积分一。选择 \(0<\rho<1/8,\ n\rho\ge C_0 H\)。需要的两条界为
\[
 \int |u|K_n(u)\frac{du}{2\pi}\le C/n,\qquad
 \int_{|u|>\rho}K_n(u)\frac{du}{2\pi}\le C e^{-c n\rho}
 \quad (|u|\le\pi).
\]
例如取 \(D_h(u)=h^{-1}\sum_{v=0}^{h-1}e^{ivu}\)，将
\(|D_{\lfloor n/8\rfloor}|^4 |D_d|^{2l}\) 除以其积分，其中
\(d=\lceil 16/\rho\rceil,\ l=\lfloor n/(4d)\rfloor\)。归一化前的积分 \(\asymp1/n\)，下端在 \(|u|\le1/n\) 用 \(|D_h|^2\ge1-(hu)^2/2\) 和 \(ld^2/n^2=O(1/(n\rho))\)。一阶矩用 \(|D_h|\le\min(1,\pi/(h|u|))\)，尾部再用 \(|D_d|\le\pi/16\)。

对圆上偶阶梯 \(f\)，取值零、一，定义
\[
 P_f(\cos\theta)=(K_n*f)(\theta),\quad
 B_m(x)=\sum_{j=m}^{h_1}\binom{h_1}{j}x^j(1-x)^{h_1-j},\qquad
 W_f(z)=\big[B_m(x(z)) P_f(x(z))\big]^2 .
\]
平方使 \(z<b\) 时延拓的多项式也非负。所有非零单项式的次数都在 \(2m\) 至 \(4m\) 间，故实际热时都在 \([s,2s]\)。Chebyshev 递推和二项展开给 \(\|P_f\|_1\le C3^n,\ \|B_m\|_1\le3^{h_1}\)，范数为幂基系数绝对和。应用 (G6)、(G7) 时，乘回的 \(e^{tb}\) 至多 \(Y^{2\max(A,A')s}\)，多项式代价至多 \(C3^{4m}\)。合计误差 \(O(Y^{-200})\)，包括任一模数至多 \(Y\) 项的求和。以下只对 \(b\le\max(A,A')H\) 用到此误差。

在 \(z\ge b\) 上 \(0\le W_f\le1\)。当 \(x\ge0.95,\ x\le1\)，二项式遗漏至多 \(2^{h_1}0.05^{m/2}\le e^{-c m}\)。令 \(v=\lceil BH\rceil\le m/2\)，对所有 \(0\le x\le1\) 有
\[
 B_m(x)\le \binom{h_1}v x^v/\binom m v\le 3^v x^v .
\]
这是对成功次数取第 \(v\) 个二项矩。每个实际行和 \(U_j\) 的节点 \(z\) 在 \(z\ge b\) 部分满足
\[
 \sum B_m(x(z))\le C3^v e^b,
\]
因 \(x^v\le e^{b-z}\) 且 \(\sum_{I_L(y)} e^{-d_i(y)}\le C\) 于 \(y=Y/j,\ 1\le j\le D\) 成立，\(U_j\) 的单份系数至多二。这里用 Omni §1 的一时总权和 \(d_i(y)\ge0\)，仅涉及有限个固定比例的空间。于是只要取 \(C_0\) 充分大，在距阶梯边界至少 \(\rho\) 的零侧，\(W_f\) 的总误差至多 \(O(Y^{-150})\)。在同样分离、阶梯值为一且 \(z\le(A'+1)H\) 的一侧，\(1-W_f\) 的总误差亦如此，因份数至多 \(C Y^{A'+1}\)。对 \(b>A'H\) 的行底判别可把这里所有 \(A'+1\) 换成 \(\max(A,A')+1\)。

**选择起点。** 先对可用表证明 (G3)。选 \(M=\max(q,Dp_0)\)，取 \(q\le cY\)，其中 \(c\) 足够小。角宽 \(\rho=K_1q/Y\)，\(K_1\) 可取充分大固定数使 \(n\rho\ge C_0H\)。再减小 \(c\) 使 \(6\rho<1/4\)。用 \(f=\mathbf1_{[-3\rho,3\rho]}\)。若有一个参考读数在 \(0\le\theta\le\rho\) 内有固定正权，且其它带负号的项只在 \(\theta\ge5\rho\) 出现，则目标表必有 \(\theta<5\rho\) 的份。否则左边 \(q\sum W_f=O(Y^{-149})\)，右边有固定正下端。该结论也适用于直接比较两个可用表。由 \(-\log\cos(5\rho)\ll\rho^2\) 得 (G3)。

* \(L\ne0\)。在 (G6) 中非零贡献仅可能来自 \(j\le D,\ j\mid g\)。因此 \(q\) 与 \(g\) 的同余读数用相同多项式后右端完全相同，取 \(b=b_{g,r\bmod g}\) 即有参考份。若 \(g\mid r\)，全部保留的系数 \(c_j(r)=\varphi(j)>0\)，保留 \(j=1\) 一份即可取 \(b=d_L\)。任何正号项即使在 \(z<b\) 也可直接舍掉，因 \(W_f\) 是平方。更一般地，只要
\[
 \boxed{\quad j d_{L/j}(Y/j)\ \ge\ d_L+C_1 Hq^2/Y^2
       \quad(2\le j\le D,\ j\mid g,\ c_j(r)<0),\quad}          \tag{G8}
\]
  也可取 \(b=d_L\)。固定 \(C_1\) 使 \(\Theta(\sqrt{C_1}\,q/Y)\ge5\rho\)，必要时再缩 \(c\)。由 [Omni (3)](../physical-omni328/Omni.md) 与一时总权，非空行的 \(d_{L/j}(Y/j)\ge H+\tfrac12\log H-O_D(1)\)。因此 \(d_L\le2H,\ q\le cY/H\) 时 (G8) 自动。这里的 \(2\) 还可换成 (G8) 中最小的负系数分母。对 \(g\nmid r\) 且 (G8) 不成立的高行，不把可能抵消的缩放行删掉。
* \(L=0\)。由 (V1)，\(U_1\) 在 \(d_L+C H p_0^2/Y^2\) 以下有权至少 \(1-\cos(2\pi/p_0)\) 的一份，增大 \(K_1\) 可使之落在 \(\theta\le\rho\)。记 \(f_0(y)=\min_{i\in I_0(y)}d_i(y)\) 为该横行中纵标非零的最低值。由 [Visible (V2)、(V3)](Visible.md) 和 [Visible497 (C5)](Compare.md)，
\[
 f_0(Y/2)\ge\tfrac12 f_0(Y)+c_AH/2,\qquad
 j f_0(Y/j)\ge \frac{2(Y-j)}{Y-2} f_0(Y/2)
                      \ge f_0(Y)+c'_A H\qquad(2\le j\le D).
\]
  第二步将 (V2) 的比例下界分有限段相乘，标记集合始终为 \(\ell=0,k\ne0\)。于是 \(j>1\) 的比较点与 \(d_L\) 分离，减小 \(c\) 即得目标。对 \(r=0\) 用 §2 末的模 \(p_0q\) 非零提升，常数吸收 \(p_0^2\)。这证明了零横行全部类的 (G3)。

## 4　把所有提升的整数误差相加

先取可用表，选 §1、§3 允许的任一起点 \(b\)。这些起点均为本类所有节点的下界。令
\[
 \alpha=\theta(E),\quad \beta=\theta(F),\quad \delta=\beta-\alpha\asymp w_b,
 \qquad I=[\alpha+\delta/3,\ \beta-\delta/3].
\]
取 \(n_*=\lceil C_2 H\rceil\)，
\[
 l_j=1+R(n_*+j),\qquad 1\le j\le n_*.
\]
设 \(B_*\) 为它们的最小公倍数的对数，按顺序加入各项，以每次的对数增量除以 \(B_*\) 作为该项的权。记这一概率为 \(\pi_l\)。对每个素数幂 \(p^v\)，若 \(p\mid R\) 则不整除任一项，否则至多整除 \(1+\lfloor(n_*-1)/p^v\rfloor\) 项。因此
\[
 B_*\ge\log\frac{\prod_j l_j}{(n_*-1)!}\ge n_*\log 2,\qquad
 \sum_{l\mid N_0}\pi_l\le\frac{\log N_0}{B_*}\quad(N_0\in\mathbb N_{>0}).
\]
后式因只保留整除 \(N_0\) 的项时每一步的增量只会增大。取 \(C_2\) 充分大，使 \(1\le N_0\le C Y^{A'}\) 时此权至多 \(1/2\)。这一步与 [Edge490 Audit §二](Audit.md) 使用同一增量。

取 \(M=\max(Dp_0,q\max_j l_j)\)，得 \(m,n\asymp Y/q\)。由 \(X\ge CH\) 和 \(w_b\le\sqrt{A'}\)，可通过放大 \(C\) 使 \(s\ge6,\ n\delta/20\ge C_0H\)。取 \(\rho=\delta/20\)，对阈值 \(v\in I\) 用 \(f_v=\mathbf1_{[-v,v]}\)。本类和各提升类分别记
\[
 T_{\mathcal E}(v)=\sum_{i\in\mathcal E}W_{f_v}(d_i),\qquad
 N_{\mathcal E}(v)=\#\{i\in\mathcal E:\theta(d_i)\le v\}.
\]
母类略下标，\(l\) 个提升写 \(T_{l,j},N_{l,j}\)，\(0\le j<l\)，即 \(r+jq\bmod ql\)。它们无一含三整数全零。由 (G7)
\[
               T_{l,j}(v)=T(v)/l+O(Y^{-200}).                  \tag{G9}
\]
又由 (G3) 及 \(Yw_b/q\ge CH\)，母类必有一份的角度 \(\ll q/Y<\delta/3\)。故 \(1\le N(v)\le C Y^{A'}\)，特别包括 \(E=b\) 时。

对每个 \(v\)，若 \(l\nmid N(v)\)，则
\[
 \sum_{j<l}|N_{l,j}(v)-N(v)/l|
      \ \ge\ l\,\operatorname{dist}(N(v)/l,\mathbb Z)\ge1.
\]
把所有提升一起用，省去了单提升中可能出现的 \(1/l\) 损失。按 \(\pi_l\) 平均，左端至少 \(1/2\)。若假设整窗无根，(G9) 和阶梯误差已直接给 \(l\mid N(v)\) 对所有 \(l\) 成立，与最小公倍数矛盾。这是整数空窗法。为了计重，保留每一份在阈值积分中的代价。

具体地，写
\[
  \mathcal D(v)=\sum_{i\in I_{q,r}}
       \big|\mathbf1_{\theta(d_i)\le v}-W_{f_v}(d_i)\big| .
\]
(G9) 与各提升的不交分割将上面整数误差和上控为 \(2\mathcal D(v)+O(lY^{-200})\)。在 \(d_i\le E\) 和 \(d_i\ge F\) 上，§3 给出的总误差至多 \(O(Y^{-150})\)，包括两端。其余每份的积分至多 \(C/n+O(e^{-cm})\)。确实 \(0\le P_{f_v}\le1\)，平方至多把误差加倍，二项遗漏指数小。圆上平移 \(u\) 使到零的距离改变至多 \(|u|\)，所以对 \(v\) 积分后只付核的一阶矩。因而
\[
   \delta/6\le \int_I 2\mathcal D(v)\,dv+O(\delta Y^{-149})
             \le (C/n)N+O(\delta Y^{-149}).
\]
这先给 \(N\gg n\delta\gg X\)。把整个开窗在平方根坐标内分为 \(\lfloor X/(C H)\rfloor\) 个等长开子窗，每个非空，得到 \(Z\gg X/H\)。不同子窗不能直接保证纵标不同。

若 \(L=0,r=0\)，先在非零提升 \(q\bmod p_0q\) 上取 \(b=d_L\)，\(\delta\) 不变，\(X\) 除以固定 \(p_0\)，放大常数即得母类结论。若要用 \(b=b_{q,0}\)，(G3) 给
\[
  w_{d_L}(E,F)\ge w_b(E,F)-\sqrt{(b-d_L)/H}
                      \ge w_b(E,F)-Cq/Y .
\]
在门槛内至多损失固定倍数。此转换对下两节同样适用。

## 5　对两个阈值之间的局部份数作二阶差分

把角窗分成若干等长开子窗。记 \(L_*=\lfloor H\rfloor\)，每只子窗的角宽 \(\delta_0\) 满足
\[
             C_3 qH/Y\le \delta_0\le 2C_3 qH/Y.
\]
先选充分大的 \(C_3\)，随后把 (G2) 的门槛增大，使可取 \(\lfloor\delta Y/(C_3 qH)\rfloor\) 只。每只子窗中间三分之一由 §4 已有至少 \(L_*\) 份，因为角宽与 \(w_b\) 一致可比。待证每只子窗有 \(\gg H^2\) 份。只需考虑子窗内总份数 \(N_{\rm loc}\le H^2\) 的情形。

取同一批倍数
\[
    \mathcal L=[L_*/2,L_*]\cap(1+R\mathbb Z).
\]
对任意整数 \(L_*\le a_0\le H^2\)，有
\[
      \underset{l\in\mathcal L}{\operatorname{avg}}
                \operatorname{dist}(a_0/l,\mathbb Z)\ge c_0>0.       \tag{G10}
\]
这是 [#328 Difference §2](../physical-omni328/Difference.md) 的二阶情形。为明确常数，取 \(\lambda=a_0/L_*\)，\(h=R\lceil L_* /(64R\sqrt\lambda)\rceil\)。因 \(\lambda\le 2H\)，晚层
\(L_* /(64\sqrt\lambda)\le h\le L_* /(32\sqrt\lambda)\)。对 \(l\in\mathcal L,\ l\le3L_*/4\)，三项都在 \(\mathcal L\)，而
\[
 \frac{a_0}l-\frac{2a_0}{l+h}+\frac{a_0}{l+2h}
       =\frac{2a_0 h^2}{l(l+h)(l+2h)}
                \in [1/2048,1/64].
\]
各项分别取最近整数后，差分改变至多三个到整数距离按 \(1,2,1\) 相加。起点数至少占四分之一，各移位映射为单射，故 (G10) 可取 \(c_0=1/32768\)。步长可依赖 \(a_0\)，平均分布固定。

对子窗 \((\alpha_0,\alpha_0+\delta_0)\) 取
\[
  v\in\alpha_0+[\delta_0/8,\delta_0/4],\qquad
  u\in\alpha_0+[3\delta_0/4,7\delta_0/8].
\]
仍先处理可用表，取 \(M=\max(Dp_0,qL_*)\)，\(n\asymp Y/q\)，\(\rho=\delta_0/32\)。增大 \(C_3\) 确保 §3 的核尾条件。两个阈值用同一核。记 \(a_0=N(u)-N(v)\)，则 \(L_*\le a_0\le H^2\)，不受子窗以下累积的巨大份数影响。依 (G9)，
\[
 \begin{split}
 l\,\operatorname{dist}(a_0/l,\mathbb Z)
 &\le \sum_{j<l}|N_{l,j}(u)-N_{l,j}(v)-a_0/l|\\
 &\le 2\mathcal D(u)+2\mathcal D(v)+O(lY^{-200}).
 \end{split}
\]
先在 \(\mathcal L\) 上平均，由 (G10) 左边至少 \(c_0L_*/2\)。再在两个阈值段分别取均匀平均，§4 的一阶矩估计只支付该子窗内的份数，外部由核尾支付，故
\[
             c_0 L_*/2\le \frac{C}{n\delta_0}N_{\rm loc}
                                      +O(Y^{-149}).
\]
这给 \(N_{\rm loc}\gg H^2\)。对所有开子窗求和得到 (G2) 的 \(N\gg H X\)。此处使用的整数是两个阈值之间的计数。只有先取得每只子窗内部的下界，才能把大累计份数的整除障碍换成固定阶差分。

## 6　同一组窗内权给出的不同纵整数

仍先取可用表。取充分小固定 \(\epsilon>0\)，令
\[
 Q=\lfloor\epsilon X\rfloor,\quad M=\max(Dp_0,qQ),\quad
 J=\lfloor H\rfloor,\quad
 d=\max\{v\ge1:v\equiv1\bmod R,\ v\le Q/J\}.
\]
将总门槛 \(C\) 在 \(\epsilon\) 后选大，保证 \(Q/J\ge 2R+2\)，故 \(Q/(2J)\le d\le Q/J\)。§3 的 \(s\asymp Y/(qQ)\gtrsim1/(\epsilon w_b)\)，故可使 \(s\ge6,\ n\delta/20\ge C_0H\)。这里重新选 \(m,n\)，不同于 §4 的计重。取 \(\rho=\delta/20\)，\(f\) 为
\(\alpha+\delta/5\le|\theta|\le\beta-\delta/5\) 的指示函数。记 \(T=\sum_{I_{q,r}}W_f(d_i)\)。由 §4 已证的计重，在中间三分之一角段至少有一份，故 \(T\ge1/2\)。使用该结论时把门槛再放大一个固定倍数，中间角段在平方根坐标也占固定比例。§3 给 \((E,F)\) 外的总权 \(O(Y^{-150})\)。

对所有素数 \(J/16<p\le J\)，取 \(l=dp\)。晚层 \(p>D\)，故 \((l,R)=1\)，\(l\le Q\)，允许 \(p\mid d\) 或 \(p\mid q\)。对每个窗内不同真纵整数 \(k\) 定义一次实权
\[
   u_k=\frac dT\sum_{\substack{i\in I_{q,r},\ k_i=k\\E<d_i<F}}W_f(d_i).
\]
对每个 \(a\bmod d\) 取 \(S_a=\{k:(k-r)/q\equiv a\bmod d\}\)，仅包括窗内已有的整数。由 (G7)，在 \(S_a\) 内按 \((k-r)/q\equiv a+jd\bmod dp\) 分为 \(p\) 个互不相交的组，每组满足
\[
            \left|\sum_{\text{该组}}u_k-\frac1p\right|
                      \le e^{-15H}.                              \tag{G11}
\]
确实删窗前每个提升权为 \(T/(dp)+O(Y^{-200})\)，删窗总费 \(O(Y^{-150})\)，且 \(d/T\le2Y\)。没有采用模 \(dpp'\) 的读数。对一个 \(k\) 的权在所有素数中相同。

现在 [Resid491 §§3–4](Resid.md) 的分组论证对此处**每个** \(S_a\) 适用，没有有损组。简述如下。设 \(\mathcal P\) 为所用素数集，按该页 (R3) 有
\(|\mathcal P|\ge J/(4\log J)\)，\(\prod_{\mathcal P}p\le e^{3J}\)。该初等界来自中央二项式与 \(\operatorname{lcm}(1,\ldots,J)\)，不需要素数分布渐近。若 \(N_a=|S_a|\le J\log J/(512\log\log J)\)，每个 \(p\) 至少半数组的大小至多 \(4N_a/p\le\log J/(8\log\log J)\)。以概率 \((\log J)^{-3}\) 独立抽取元素。每个小组被整体抽中的概率至少 \(J^{-3/8}\)，同一 \(p\) 内事件独立。故每个 \(p\) 整组命中数的期望至少 \(J^{5/8}/32\)，命中数小于 \(\lfloor\sqrt J\rfloor\) 的概率至多
\(\exp(\sqrt J-(1-e^{-1})J^{5/8}/32)\)，对命中数的负指数用 Markov 即可。并集界及样本大小的 Markov 界给一个样本，大小至多 \(2N_a/(\log J)^3\)，每个 \(p\) 都有 \(\lfloor\sqrt J\rfloor\) 个完整组。

每个 \(p\) 固定这些组的顺序，任选前 \(c_p\) 组，\(0\le c_p\le\lfloor\sqrt J\rfloor\)。由 (G11)，各选择的总权与 \(\sum c_p/p\) 之差至多 \(J^2e^{-15H}\)。不同选择的有理数相距至少 \(e^{-3J}\)，乘素数积后对一个不同的素数取模即可。于是每个选择给不同的样本元素使用次数向量，每个元素至多使用 \(|\mathcal P|\) 次。比较数量的对数得到
\[
 J/8\le|\mathcal P|\log(1+\lfloor\sqrt J\rfloor)
          \le \frac{2N_a}{(\log J)^3}\log(1+J)=o(J),
\]
矛盾。因此所有 \(S_a\) 至少有 \(cJ\log J/\log\log J\) 个不同整数。对 \(d\) 个不交的 \(a\) 求和，得 \(V\gg Q\tau_H\gg X\tau_H\)。零横零余类沿 §4 末的非零提升即得。

## 7　尺度、限制与三组反查

在行底起算的类，开窗 \((d_L,d_L+\epsilon)\) 只要 \(\epsilon\ge Cq^2 H^3/Y^2\) 且上端仍在检查段内，就有
\[
 N\gg\frac{Y\sqrt{H\epsilon}}q,\qquad
 V\gg\frac{Y}{q}\sqrt{\epsilon/H}\,\tau_H .
\]
把左端换成 \(d_L+\epsilon/2\) 也成立，常数可调整。按 [Omni §§6–7](../physical-omni328/Omni.md) 的两轴玻色表作量级核查，在 \(M\sim H\) 的那一支，单粒子能差为 \(p^2/(\sqrt{M^2+p^2}+M)\)。能差在 \([0,cH]\) 时，\(|p|\) 对 \(\sqrt{\epsilon/H}\) 的导数与 \(H\) 同阶。因此该支单粒子的每个余类计数为区间动量长乘 \(Y/(2\pi q)\) 再加 \(O(1)\) 的格点误差，正负两侧分别算。对横零行排除 \(k=0\) 后，起点另移 \(O(1/(Y^2 H))\)，不改变门槛内的量级。该检验未构造同一 Wilson 历史。

小分母的符号确有影响。例如 \(L=(2,0),q=2\) 时，(G6) 的两个主项分别是 \(U_1+U_2\) 与 \(U_1-U_2\)。仅从这条算术关系，若两份测度在某段相等，奇类主项可全消。一个有限算例是两份测度都在同一能量放同数目的单位原子，全部归偶类。它只检查投影恒等式，不是任何物理反例。本文未证明任意高能非原始横行的每个小模余类都从行底出现，未给每个指定真纵整数的根。纵整数和谱份都不能换算为不同能量。真归首 \(d_i-d_1(Y)\) 只需把两端和起点平移同一量，不能把 \(d_1(Y)\) 预设为零。

**限序。** 四维各向同性基本表示 \(SU(2)\) Wilson 原格，保留真实时间键、完整 Gauss 迹、通量、指定支撑相、普通整步和所需斜切同奇偶偶步正核、真平移与整数重数。每个形状按实际四体积乘同一密度减法，层内共同平台 \(h\) 不取整。先固定有限批有理几何、全部平移分母和相容步数，沿同一原史加细、扩盒取得实表。可数菜单按共同有限前缀提取。去缝及换基先在有理数据上做，普通实长度按有限角色连续性、稍短热时尾和略宽的几何范围逼近。普通实横角按该层绝对可和恢复。每次幂组合都在同一普通空间，换空间只比较标量读数。角阈值积分仅用已取出的同一组热矩，窗可在本层事后选。固定 \(m_{\rm peak}\) 及上述常数后，沿同一峰列升物理层，\(Y/T\) 始终处于正紧段。未采用先把每张表的空间送到无穷所得的起效长度、有限质量 \(M\)、首簇 \(J\) 或 \(b=P_{\rm unit}(\infty,\infty,1,1)\) 归一。

**三组物理反查。** 依 [#277 REDTEAM §2 第 6–7 项](../physical-peakrelay277/REDTEAM.md) 和 [Visible497 §6](Compare.md) 的条件比较。

1. 紧 \(U(1)\) 要保留平坦 holonomy 和通量。三色 Maxwell 纵模 \(E=2\pi/x\)，在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y,Z\) 后仅将 \(x\) 放长才有 \(YE\to0\)。这些资料没有给出所用峰列和非平凡角色的短端对数下界。
2. Banks–Zaks 候选与热边界的 \(\mathcal N=4\) 含物质。若固定形状同比放大的无量纲热迹有界，原高秩前件缺失。积掉物质后的短时正核与换轴仍须另证。
3. 三维 Ising 型解禁闭临界路径先固定物理短周期 \(Z_c=1/T_c\)，再放长其余方向，离开四边同比的初始限序。该情形不能提供原峰上的一致正隙或快混合。

以上均为同史条件推导。未验证普通 S1，未排除 A277.4 的全零近零堆积，未证明指定相或全相质量隙。

## 8　有限复算

本目录运行以下命令。仅用 Python 标准库，不联网、不写文件。

~~~sh
python3 -IB gridcheck.py
~~~

[脚本](gridcheck.py) 共 54,292 项整数和有理数检查。

* 766 项换基与列补偿，1,518 项按分圆多项式精确反演。保留 \(10^{90}+1/7\) 的平台和非零的全零修正。
* 33,396 项模数提升，1,265 项共同小因子，20 项小分母符号对照，覆盖 \(q,l\) 不互素。
* 25 项多项式次数和系数，175 项平方非负及取值，125 项二项尾和加权上界。
* 52 项最小公倍数，12,280 项增量权，3,280 项两个阈值相减后的整数误差，前缀含 \(10^{80}\) 量级的公共项。
* 25 项差分步长，100 项二阶差分，5 项平均距离，450 项跨模分组和 810 项计数向量，含 \(p\mid d\) 或 \(p\mid q\)。

小群数据只核查有限代数和误差方向。无穷谱、渐近一致性、同史取表与 Wilson 物理前件均不由这些算例验证。
