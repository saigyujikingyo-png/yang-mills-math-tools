# 第 232 轮　换根保留原权时，单根误差只付一次

2026-12-27，RBT。[复算](check.py) · [Lean 有限引理](Audit.lean) · [JLW2–17](../physical-jointlaw231/README.md) · [NFC8–10、19–24](../physical-fractcover231/README.md) · [PRF12](../physical-profile230/README.md)

设 \(p\) 为目标四列真律，实得各根独立同律于 \(q\)，缩放仍用 **\(p\) 的原权**，可有未知的正单列因子。固定列数，保留 JLW4 在 \(p\) 上的好根条件 \(p(G)\to1,\ A/n\to0\)，以及 JLW13 的积分和迭代精度。下列结果都读同一张表，先对第四列求和。

* **单根 \(D(q\Vert p)=o(1)\) 足够。** JLW12 的求和底换成 \(q\) 的各单列边缘积，碰撞只按 \(q\) 的边缘封顶。保留原权后积分余项落在 \(p\)，真槽评分另付一次 \(D(q\Vert p)\)。允许 \(q\) 完全漏掉 \(p\) 的小尾部，不要求 \(p\ll q\)。
* **单根 \(\delta=\mathrm{TV}(q,p)\) 满足 \((1+\Omega)\delta=o(1)\) 也足够。** \(\Omega\) 为原权除去任意单列因子后的对数振幅上界。允许坏根有原律零测的取值。Wilson 原作用可取 \(\Omega=2\beta m_p\)，故 \(\delta=o(1/(\beta k^4))\) 即可，即使 \(n\delta\to\infty\)。只看整张表的越阈频率时，容许看完整批后任意改动少量根。
* **仅有 \(\delta=o(1)\) 与 \(D(p\Vert q)=o(1)\) 同时成立仍可失败。** 一族四列正表有 \(\liminf p\{J_p>c\}\ge1/2\) 对每个固定实数 \(c\) 成立，受污染表却有 \(T_H(c)\to0\) 对每个固定 \(c>0\) 成立。反例检验一般配平步骤，不声称 Wilson 圆含有这种带状结构。

两条充分条件保留 JLW14 的实得同根评分、JLW15 的两侧门槛及 JLW17 的固定门槛必要条件。它们不需要近似律的边缘、密度或好坏标签。取得独立近似根及证明它们的误差仍是单独的任务。

若准许调整试验，§4 给有整根原权比时的简单接收法，只需一个独立校准根和至多 \(2n\) 个新提案。§6 还给只有单列乘子不明的原权时的办法，只要求单根 TV 趋零、保留原配对。它要比较许多子表，不能沿用 JLW1 的成本。

## 1　误差的口径

固定 \(m\ge2\) 列，\(M=[m],\ d=m-1\)。四列时记为 \(B,X,Y,D\)。每格的真律 \(p\) 对单列边缘积 \(\mu_p=\bigotimes_j p_j\) 的密度 \(h^p\) 有正的上下界，允许随格变化。所有空间均取标准 Borel 空间，全部对数为自然对数。\(h^p_S\) 表示边缘对相应乘积的密度。给 \(G\) 和 \(1\le A<n\)，在 \(G\) 上要求
\[
 h^p_{S\cup\{j\}}/h^p_S\le A
 \quad(\varnothing\ne S\subset M,\ j\notin S),\qquad
 p(G^c)=\delta_0 .                                                \tag{RBT1}
\]
实得 \(n\) 根内部按整元组联合取样。各列独立均匀重排，锚列可不排。槽号保留，\(v\in[n]^m\)，\(Y_v\) 是照槽取值的组合。给齐乱序表，\(P^q_v\) 是这些槽来自同一根的条件概率。按 \(q\) 独立取根时，一个均匀实得根的真实槽格条件律是 \(P^q/n\)。每轴每槽和均为一。

用 \(h^p(Y_v)\) 的精确多轴缩放记为 \(Q\)，计算表 \(H\) 允许任意正单槽乘子、余下的统一对数误差 \(\epsilon\) 和 [NFC23–24](../physical-fractcover231/README.md) 的 \(t\) 整轮迭代，末轴平衡锚 \(B\)。对任一逐表平衡的概率 \(R\)，即每轴边缘都为均匀律，
\[
 D(R\Vert H/n)\le D(R\Vert Q/n)+\xi,\quad
 \xi=2\epsilon+\frac{2S_m\omega^2}{t+16S_m},\quad
 S_m=\sum_{j=1}^{m-1}j^2 .                                       \tag{RBT2}
\]
\(\omega\) 按实际送入迭代的正权取对数振幅。\(Q\) 为正，\(H/n\) 总和一。单槽因子按平衡相消，实得根的单列密度从不作为输入。额外的共同资料先给定，所有独立性及边缘按条件理解。

四列时将 \(D\) 积掉，对任一概率 \(R\) 的三个边缘及锚边缘置
\[
 {\cal J}_R(v)=\log\frac{R_{BXY}(v)R_B(v)}{R_{BX}(v)R_{BY}(v)},\quad
 T_R(c)=R\{{\cal J}_R>c\},\quad
 J_p=\log\frac{h^p_{BXY}}{h^p_{BX}h^p_{BY}} .                     \tag{RBT3}
\]
边缘只看其标注的槽位。对零质量槽可令读数任意并在实得根比较中计作失败。RBT3 对所有项同时乘常数不变。以下 \(T_H,{\cal J}_H\) 沿 JLW3、15 表示 \(R=H/n\) 的读数。密度在 \(p\) 的零测集外按固定版本取值，落在例外集的根可全部计作失败。

## 2　真权不变，单根相对熵只付一次

### 2.1　把好根条件移至实得律

设 \(\rho=D(q\Vert p)<\infty\)，\(\delta=\mathrm{TV}(q,p)\le\sqrt{\rho/2}\)，取 \(\tau>0\)。写 \(u_S=dq_S/dp_S\)，
\[
 E_\tau=\bigcap_{\varnothing\ne S\subseteq M}
          \{e^{-\tau}\le u_S\le e^\tau\},\qquad
 a_\tau=(2^m-1)\delta\,\frac{e^\tau+1}{e^\tau-1}.
\]
对任一 \(S\)，在 \(u_S>e^\tau\) 与 \(u_S<e^{-\tau}\) 上分别用正差、负差至多 \(\delta\)，得
\[
 \max\{p(E_\tau^c),q(E_\tau^c)\}\le a_\tau,\qquad
 F=G\cap E_\tau,\quad s=q(F)\ge1-\delta_0-\delta-a_\tau.          \tag{RBT4}
\]
同一估计对两个离散概率及其任一边缘也成立，分母为零时按异常事件处理。对 \(F\) 上的实得根，
\[
 h^q_S=h^p_S\,u_S/\prod_{j\in S}u_j,\qquad
 \frac{h^q_{S\cup\{j\}}}{h^q_S}
 =\frac{h^p_{S\cup\{j\}}}{h^p_S}\frac{u_{S\cup\{j\}}}{u_S u_j}
 \le A'=Ae^{3\tau},\qquad |J_q-J_p|\le4\tau .                    \tag{RBT5}
\]
末项用 \(u_{BXY}u_B/(u_{BX}u_{BY})\)。以下取 \(s>0,\ A'<n\)。记 \(e,b,U\) 为 [JLW5–8](../physical-jointlaw231/README.md) 在 \(q,F,A'\) 上的数，即
\[
\begin{aligned}
 \Phi(z)&=(1+z)\log(1+z)-z\log z,\quad 0<\theta<1,\\
 e&=-\log s+\log(1+(A'-1)/n),\\
 U&=-m\log s-d\log(1-\theta)+
       [-m\log s+d\Phi(A'/(ns))]/\theta,\\
 g&=U+de,\qquad b=g+\sqrt{2dg}+de .
\end{aligned}                                                    \tag{RBT6}
\]
实得均匀根还原真槽号 \(i\)，对 \(R_S=\log(n^{|S|-1}P^q_S(i^S)/h^q_S)\) 有
\(E[R_M\mid F]\le U,\ E[|R_S|\mid F]\le b\)。

这里 \(q\) 可有零密度。因为 \(D(q\Vert\mu_p)=\rho+E_q\log h^p<\infty\)，分拆成对 \(\mu_q=\bigotimes q_j\) 的散度和各单列散度后都有限。在给 \(F\) 的试验中相对原底的密度再乘 \(1_F/s\)，散度仍有限。JLW5、7 消去后验分母时跳过不可能槽，逐项上界仍成立。后文 [NFC8–10](../physical-fractcover231/README.md) 的各根分母只在实得点使用。逐槽构造的条件密度在前缀概率零时可用一，前面已有零因子，乘积不变。单列始终有权且条件密度一，故混合分母与新密度为正。由此零点不会在删根或封顶中引入额外条件。

### 2.2　碰撞底按 \(q\)，积分余项按 \(p\)

在 \(V=\{\prod_j u_j>0\}\) 上取
\[
 K=h^p/\prod_j u_j,\qquad K\,d\mu_q=1_V\,dp,\qquad
 E_q\log(h^q/K)=\rho .                                           \tag{RBT7}
\]
可以去掉各单列的无穷密度零测集。实得交叉表上 \(K\) 和 \(h^p\) 的精确缩放相同。\(p(V)\) 可以小于一，不重新归一。设 \(S_i(v)=\{j:v_j=i\}\) 按真实槽编号书写，\(L=\log n\)，
\[
 c_S=\log h^q_S-(|S|-1)L,\qquad
 f_v=n^{-d}K(Y_v)\exp\left[-\sum_{i:S_i(v)\ne\varnothing}
                               (c_{S_i(v)}(Y^i))_+\right].
\]
按来源分割 \(\pi\) 积分，其底为 \(d\mu_q\prod_{S\in\pi}h^q_S\)。每组的 \(h^q_S\) 和封顶相乘后为 \(\min(h^q_S,n^{|S|-1})\)。因此有
\[
 \begin{split}
 E\sum_v f_v/n
 &=\sum_\pi\frac{n^{\underline{|\pi|}}}{n^{|\pi|}}
      \int_V\prod_{S\in\pi}
            \min\left(1,\frac{h^q_S}{n^{|S|-1}}\right)dp \\
 &\le 1+(\operatorname{Bell}_m-1)(p(F^c)+A'/n)=:C .
 \end{split}                                                     \tag{RBT8}
\]
全单列分割至多一，其余在 \(F\) 上至少有一个两列以上的组，按 RBT5 连乘得因子至多 \(A'/n\)。\(p(F^c)\le\delta_0+a_\tau\)。公式中的下阶乘过长取零。

记 \(B_f^q\) 为 [NFC1](../physical-fractcover231/README.md) 在 \(L\) 的最优分数覆盖值。单槽消项、逐根覆盖及对数和不等式给出
\[
 \frac1n\sum_i\log\frac{n^dQ_{i^m}}{K(Y^i)}
 =\frac1n\sum_v Q_v\log(Q_v/f_v)
    -\frac1n\sum_{i,S}\lambda_{iS}(c_S(Y^i))_+
 \ge-\log(\sum_v f_v/n)-\frac1n\sum_i B_f^q(Y^i),
 \quad\lambda_{iS}=\sum_{v:S_i(v)=S}Q_v .                         \tag{RBT9}
\]
确实 \(\log(Q_v/K(Y_v))\) 是单槽函数之和，真格均值恰等于 \(Q/n\) 加权均值。每个根的每列入射权和为一，去掉负价组可用其单列权补回。实得槽的真后验是 \(P^q\)。将其对 \(Q\) 的散度写成真格对数比均值，代入 RBT7–9，
\[
 \begin{aligned}
 E D(P^q/n\Vert Q/n)&\le \rho+\log C+E_q[R_M+B_f^q],\\
 \mathcal D:= E D(P^q/n\Vert H/n)&\le
 \boxed{\ \rho+\log C+sU+\psi_m(1-s)+\xi\ }=:D_*,\\
 \psi_m(z)&=z\left[m\log m+1+m\left(1+\log\frac{m}{z\log 2}\right)\right].
 \end{aligned}                                                   \tag{RBT10}
\]
这里 \(E_q\) 包括试验的其余根和洗牌，\(\psi_m(0)=0\)。在 \(F\) 上 \(B_f^q=0\)，在 \(F^c\) 用 NFC10。既没有用 \(n\rho\)，也没有假设 \(q/p\) 或 \(p/q\) 一致有界。把 \(p(F^c)\) 换成实得律的坏率时至多再加 \(\delta\)。

### 2.3　固定门槛和同根读数

令 \(\eta>4\tau\)。将 \(P^q/n\) 与 \(H/n\) 投到 \(BXY,BX,BY\)，按 [PRF12](../physical-profile230/README.md) 和 KL 的数据处理，真实槽处三个对数比的绝对均值各至多 \(D_*+\sqrt{2D_*}\)。锚边缘相同。于是
\[
 \Pr\{|{\cal J}_H(i^m)-J_p(Y^i)|>\eta\}
 \le 1-s+\frac{3sb+3(D_*+\sqrt{2D_*})}{\eta-4\tau}=:r(\eta).
                                                                    \tag{RBT11}
\]
给齐槽值的条件均值以 \(P^q/n\) 加权，换 \(H/n\) 至多付 TV。实得根独立，各阈值指示频率的标准差至多 \(1/(2\sqrt n)\)。故
\[
 \max\left\{E[T_H(c)-p(J_p>c-\eta)]_+,\,
            E[p(J_p>c+\eta)-T_H(c)]_+\right\}
 \le r(\eta)+\delta+\frac1{2\sqrt n}+\sqrt{D_*/2}.                 \tag{RBT12}
\]
右边的 \(\delta\) 只为换回目标律上的阈值。若 \(\delta_0,A/n,\rho,\xi\to0\)，取 \(\tau\to0\) 且 \(\delta/\tau\to0\)，再按 JLW8 取 \(\theta\) 可令右边趋零。全圆的单根 KL 上端可经数据处理给四列，列内有多少原键均不另计。

例如任意 \(0\le w\le1,\ z=E_pw\to1\)，令 \(q=wp/z\)，即使 \(w=0\) 的集合非空，也有
\[
                 D(q\Vert p)\le-\log z .                         \tag{RBT13}
\]
只删尾时取等号。此时 \(n(1-z)\) 可以很大，\(D(p\Vert q)\) 可以无穷。


## 3　少量根被改写，允许替代值落在原支撑之外

设 \(K_0\) 是求和前的正原权。约去任意一组固定的正单列因子后，\(\log K_0\) 的振幅至多 \(\Omega\)。只需在两批可能形成的所有交叉点有这个界，零测处要给出同样有界的正延拓。它与 RBT2 的 \(\omega\) 有别。前者可在证明中消掉未知单列乘子，后者用于实际迭代。若原权有全局公式，优先直接用公式的界。

### 3.1　只看整表时允许任意选择改写对象

先取一批独立的 \(p\) 根。还原真编号，至多改写 \(r\) 个完整根的任意部分。允许 \(r\) 随机，改写规则可看见完整样本和配对。令 \(Q,Q'\) 分别是改前、改后表的精确缩放，\(H'\) 是在改后表按 RBT2 计算的结果。对除过单列因子的两张底表记 \(\Delta=\log K'_0-\log K_0\)。在未触及改写根的格上 \(\Delta=0\)，其余 \(|\Delta|\le\Omega\)。对任一平衡概率 \(R\)，触及部分的 \(R\) 质量至多 \(mr/n\)。由单槽项相消，
\[
 \begin{split}
 D(R\Vert Q'/n)-D(R\Vert Q/n)
 &= -D(Q'/n\Vert Q/n)+\langle Q'/n-R,\Delta\rangle,\\
 D(R\Vert H'/n)&\le D(R\Vert Q/n)+2m\Omega r/n+\xi .             \tag{RBT14}
 \end{split}
\]
特别 \(R=P^p/n\) 仍取改前的真后验，不改其槽号。以 \(\mathcal D'=E D(P^p/n\Vert H'/n)\) 记此时散度。JLW12 的右端加 \(2m\Omega E(r/n)+\xi\) 即为上界。

给改前乱序表后，\(H'\) 可能还知道配对。只在 \(P^p/n\) 上比较 \({\cal J}_{H'}\) 与改前的 \(J_p(Y_v)\)。投影 KL 和 PRF12 都是逐表不等式，JLW8 只对 \(P^p\) 和原值使用。对 \(J_p(Y_v)\) 的阈值，用改前真后验条件平均。于是 RBT12 对 \(T_{H'}\) 成立，取 \(\delta=\tau=0,\ s=p(G),\ A'=A,\ D_*=\mathcal D'\)。这里未将 \(P^p\) 当成给改后表的后验，结论针对按新表加权的阈值。

### 3.2　独立污染时也能读回每个典型实得根

取 \(\delta=\mathrm{TV}(q,p)\in(0,1)\)。在 \(p,q\) 的共同部分 \(p\wedge q\) 上耦合为相等，余下两部分按各自归一律独立抽。各根耦合独立。令 \(L\) 标记是否使用余下部分，\(\lambda=\operatorname{Bern}(\delta)\)。在改前每列附上同一根的标记 \(L\)，得到实得扩展律 \(q^\dagger\)。作比较的扩展真律 \(p^\dagger\) 在 \(p\) 上给每列独立加一个 \(\lambda\) 标记。于是
\[
 h^{p^\dagger}=h^p,\qquad
 \rho^\dagger=D(q^\dagger\Vert p^\dagger)
    =m h_2(\delta)-H(L\mid Y)\le m h_2(\delta) ,                  \tag{RBT15}
\]
其中 \(Y\) 为改前整根，\(h_2\) 为二元熵，熵以自然对数计。真律的 RBT1 和 \(J_p\) 不变。扩展标记只在证明中可见。

先在改前表按 RBT4–10 取 \(q^\dagger,p^\dagger\) 及精确 \(Q\)，记其上端为 \(D^\dagger_*\)（取 \(\xi=0\)）。设 \(P^\dagger\) 为给带标记表后的真后验。再按 RBT14 替换那些 \(L=1\) 的根，
\[
 E D(P^\dagger/n\Vert H'/n)\le
                D^\dagger_*+2m\Omega\delta+\xi .                   \tag{RBT16}
\]
给改前的各列标记和值后，两类根内分别配对。再揭全部坏根的对应和替换值，不改变好根上的条件配对律。因而在好根上评价新表的同根评分时，仍可用 \(P^\dagger/n\) 的好根限制（不再除以好根比例）。在坏根上直接付 \(\delta\)。RBT11 的右边加 \(\delta\) 即可，其中 \(s,b,\tau\) 用扩展试验，\(D_*\) 用 RBT16。注意 \(\delta\) 是真实污染比例的均值，扩展试验 RBT4 的 TV 可用 \(\sqrt{\rho^\dagger/2}\)。\(\delta=0\) 时直接使用原根结果。

所以 \(\delta(1+\Omega)\to0\) 同时保证两种读数。这里 \(D(q\Vert p)\) 可以无穷。若有更好的跨格对数误差估计，可在 RBT14 中直接改用两份平衡质量对 \(|\Delta|\) 的实际积分。

## 4　能算整根原权比时，单根 TV 即可

这一节允许在缩放前做一次接收筛选。可在完整原圆上做，也可在所需四列上做。要求能对 \(q\) 根计算一个数
\[
 W(y)=C\frac{dp}{dq}(y),\qquad 0<C<\infty,                        \tag{RBT17}
\]
其中只取 \(p\) 对 \(q\) 的绝对连续部分，\(C\) 可未知但必须整批相同。两律若有共同底，就是未归一原权比。不同列各有未知的函数乘子时，单凭这些表权一般无法给出 RBT17。全圆的提案密度若已知，可直接在完整圆上算 \(e^{-S}/q\)，与四列表积分时约去哪些单列因子无关。

先另取一个独立的校准根 \(Y_0\sim q\)。\(W_0=W(Y_0)\) 非正或无穷时报失败。每个新提案 \(Y\sim q\) 独立按 \(\min(1,W(Y)/W_0)\) 接收。在最多 \(2n\) 个新提案中保留最先接收的 \(n\) 个，凑不齐时报失败。给 \(c_0=W_0/C\)，记
\[
 \alpha=(p\wedge c_0 q)(\mathcal Y),\qquad
 s_0=\alpha/c_0,\qquad g=(p\wedge c_0 q)/\alpha .
\]
给定校准根，命中率为 \(s_0\)。再给全体命中标记，命中的值仍独立同律于 \(g\)，故成功事件不改变这 \(n\) 个值的条件律。设 \(\delta=\mathrm{TV}(q,p)\)，则
\[
\begin{aligned}
 \Pr\{c_0\notin[e^{-\tau},e^\tau]\}&\le
                 \delta\,\frac{e^\tau+1}{e^\tau-1},\\
 \alpha&\ge(1-\delta)\min(1,c_0),\\
 \min(\alpha,s_0)&\ge b_0:=(1-\delta)e^{-\tau}
          \quad\text{在上述好区间上},\\
 D(g\Vert p)&\le-\log\alpha\le-\log b_0 .
\end{aligned}                                                    \tag{RBT18}
\]
第一行用 RBT4 的单比证明，允许 \(p\) 有奇异部分。第二行对共同部分逐点取小，最后一行用 RBT13。若 \(b_0>1/2\)，给好校准根后再失败的概率至多 \(\exp[-n(2b_0-1)^2]\)，由独立有界和的 Hoeffding 界。取 \(\tau\to0,\ \delta/\tau\to0\)，RBT11–12 的条件误差一致趋零。校准根无须并入缩放表。

这一路新增至多 \(2n+1\) 次提案及整根权比评估。若只有四列的可积原权而提案密度也在四列上，须把每个比的积分成本计入。若 \(W\) 的对数计算误差统一至多 \(\epsilon_0\)（零值仍为零），接收概率夹在理想值的 \(e^{\pm2\epsilon_0}\) 倍之间，条件接收律对 \(g\) 的密度上端为 \(e^{4\epsilon_0}\)。RBT18 命中率下端乘 \(e^{-2\epsilon_0}\)，KL 上端多 \(4\epsilon_0\) 即可。


## 5　少量远跳使整张缩放表集中到另一侧

这一节用有限字母的四列正表，同时检验同根评分和全表越阈。字母数 \(N\to\infty\)，带宽 \(1\le w<N/2\)，批量 \(n=N^5\)。取 \(L_0\ge N,\ t_0=e^{-L_0}\)。在 \(0,\ldots,w\) 上令
\[
 a_w=1/4,\qquad a_j=3/(4w)\ (0\le j<w),\qquad
 g=w-\sum_{s=0}^w s a_s=3(w+1)/8 .
\]
\(B\) 在 \(0,\ldots,N-1\) 上均匀，\(D\) 为独立公平一比特。先定义 \(p^0\)。取独立 \(S\sim a\)，\(Y=B+S\)，\(X\) 以概率 \(3/4\) 等于 \(S\)，余下概率按 \(a\) 独立重抽。令 \(u\) 为保持 \(B,X,D\) 这三个边缘、\(Y\) 在 \(0,\ldots,N+w-1\) 上均匀的积律。取
\[
 \begin{split}
 p&=(1-t_0)p^0+t_0 u,\qquad
 \lambda_b=2(b+1)/[w(w+1)]\quad(0\le b<w),\\
 r&:\quad B\sim\lambda,\quad Y=N+B,\quad
               X\sim a,\quad D\text{ 公平，后二者独立},\\
 \alpha&=g/(N+g),\qquad
 q=(1-\alpha)p+\alpha r,\qquad q^0=(1-\alpha)p^0+\alpha r .
 \end{split}                                                     \tag{RBT19}
\]
两律处处正。 \(\delta\le\alpha,\ D(p\Vert q)\le-\log(1-\alpha)\)。\(r\) 只落在带外，故 \(\delta\ge\alpha(1-t_0)\)。每个 \(p\) 的单列原子至少 \(1/(8Nw)\)，给任何其它列值的条件原子至多一，所以 RBT1 可取整空间及 \(A=8Nw=o(n)\)。

在 \(Y=B+s,X=s\) 上，真 \(J_p\) 为
\[
 J_p=\log\left[1+
  \frac{(1-t_0)a_s}{(1-t_0)a_s+t_0/(N+w)}
       \frac34(1/a_s-1)\right].                                  \tag{RBT20}
\]
因 \(X\) 给 \(B\) 的真边缘为 \(a\)，带外补底仍用该边缘。\(w\to\infty\) 时，\(s<w\) 且直接正读的概率至少 \((1-t_0)9/16\)，其 \(J_p\) 一致趋于正无穷。另有 \(s=w,\ X=w\) 的概率至少 \((1-t_0)13/64\)，这部分 \(J_p\to\log(13/4)>1\)，对所有 \(w\) 都成立。

### 5.1　精确缩放如何改变带内分配

将实得 \(q\) 样本的 \(Q/n\) 按槽值合并为概率 \(R\)，轴边缘恰为实得经验律 \(\widehat q_j\)。它在这些边缘下最小化 \(D(R\Vert p)\)。证明如下。相同值的重复槽由精确缩放唯一性可互换。合并后 \(R/p\) 在实际支持上是单列正函数之积，重数也是单列因子。因此对同边缘的任一 \(F\)，有 \(D(F\Vert p)=D(F\Vert R)+D(R\Vert p)\)。按重复次数平摊回槽，RBT3 中全部重数消掉，所以 \(J_R\) 就是实得槽读数。

先给 \(q^0\) 的四个单列边缘找一份带内耦合 \(F_0\)。以质量 \(1-\alpha\) 取 \(B\) 均匀、\(Y=B+w\)，另以质量 \(\alpha\) 取 \(B\sim\lambda,\ Y=B\)，两部分均令 \(X\sim a,D\) 公平且独立。左端 \(0\le b<w\) 处恰有
\[
 \alpha\lambda_b=\frac{1-\alpha}{N}\sum_{s\le b}a_s .
\]
右端 \(N+b\) 的原缺额恰是同一个数。中间 \(w\le y<N\) 上的质量均为 \((1-\alpha)/N\)。所以四个边缘都正确。两种位移处的 \(X\) 条件律在 \(p^0\) 下均至少为 \(a/4\)，从而 \(F_0/p\le32w\)。

把 \(F_0\) 的各轴用单列最大耦合送到 \(\widehat q_j\)，得到可行 \(F\)。记
\[
 \gamma=\sum_j\mathrm{TV}(\widehat q_j,q^0_j),\quad
 E\gamma\le4t_0+\tfrac12\sum_j\sqrt{|\mathcal Y_j|/n}
              =O(N^{-2}),\qquad \mathrm{TV}(F,F_0)\le\gamma .
\]
第二步来自逐原子二项方差和 Cauchy 不等式。按耦合中是否改变整根先付一比特，再付改变后的字母数，熵至多下降 \(\log2+\gamma\log|\mathcal Y|\)。而 \(\operatorname{osc}\log p\le L_0+O(\log N)\)。令 \(O=\{Y-B\notin[0,w]\}\)，则
\[
 L_0R(O)-\log2\le D(R\Vert p)\le D(F\Vert p)
       \le\log(64w)+\gamma[L_0+O(\log N)] .                      \tag{RBT21}
\]
第一步只用了 \(p(O)\le e^{-L_0}\) 的二元散度。于是 \(E R(O)\le\log(128w)/L_0+O(N^{-2})\)。

边缘固定了平均位移，因为 \(E_{q^0}(Y-B)=(1-\alpha)(w-g)+\alpha N=(1-\alpha)w\)。在全部字母上有
\[
 1_{\{Y\ne B+w\}}\le w-(Y-B)+N1_O.
\]
以 \(R\) 求和后再对样本平均，\(E\int(Y-B)\,dR=E_q(Y-B)\)。因此
\[
 \chi=R\{Y\ne B+w\},\qquad
 E\chi\le\alpha w+O(Nt_0)+\frac{N\log(128w)}{L_0}+O(1/N).        \tag{RBT22}
\]
少量带外远跳提高了实得位移均值。缩放为满足同一批单列边缘且避免高价带外位置，只得让多数根的位移取带内最大值。

### 5.2　两种读数同时失败

对任一 \(b,x\)，在 \(y=b+w\) 上
\[
 J_R(b,x,y)\le-\log R(Y=b+w\mid B=b),\qquad
 T_R(c)\le\chi+\frac{\chi}{1-e^{-c}}\quad(c>0).                    \tag{RBT23}
\]
后一式先丢掉非最大位移，再用锚边缘对条件缺额作 Markov。对同根读数，真槽中满足 \(Y=B+w,\ X=w\) 的比例趋于 \(13/64\)。这些实得根中 \(J_R>1/2\) 的比例按全批为分母至多 \(\chi/(1-e^{-1/2})\)，因为锚经验律正是 \(R_B\)。此处原 \(J_p>1\) 对充分大 \(N\) 成立。

* 取 \(w=\lfloor N^{1/4}\rfloor,\ L_0=N^2\)。则 \(E\chi\to0\)，所有固定 \(c>0\) 有 \(T_R(c)\to0\) 依概率，而所有固定 \(c\in\mathbb R\) 上 \(\liminf p(J_p>c)\ge9/16\)。实得同根误差超过 \(1/2\) 的概率下极限至少 \(13/64\)。
* 改取 \(w=1,\ L_0=1000N\)。此时 \((1+\Omega)\delta=O(1)\) 可取 \(\Omega=\operatorname{osc}\log p\)，仍有 \(\limsup E\chi\le\log(128)/1000<0.005\)。故 \(\limsup E T_R(1/2)<0.018\)，而 \(\liminf p(J_p>1)\ge13/64\)。只将 RBT16 的消失乘积放宽到有界就可能失效。即使遍寻单列因子，固定 \(X,D\) 后取相距大于 \(w\) 的两个 \(B\) 及相同两个 \(Y\)，两条对角在带内、交叉两格在带外，对数交比至少 \(2L_0-O(\log N)\)，所以振幅无法消去这一阶。

两例都可直接用原正权 \(p\) 迭代，取 RBT2 的 \(\xi\to0\)。相同值仍逐轴同权，合并后的 \(R'\) 保留锚边缘，\(\mathrm{TV}(R',R)\le\sqrt{\xi/2}\)。RBT23 及同根比较只需将 \(\chi\) 增加 \(\sqrt{\xi/2}\)。反例没有改变列数，也没有利用小批量或不同的物理极限。


## 6　只知单根 TV 趋零时，保留配对并比较删根后的表

这一节改变估计程序。仍只计算 \(p\) 的原权，允许未知单列乘子。无须 \(q\) 的密度、整根原权比、TV 收敛速度或 \(\delta\Omega\to0\)。要求**保留实得根的完整配对**，各根独立同律于 \(q\)，\(\delta\to0\)，并在所有交叉值上有可用的正原权版本。只在 \(p\) 上要 RBT1 及 \(\delta_0,A/n\to0\)。先给算法，再证明以下结论。

> 选出的一张子表读数 \(\widehat R\) 满足 RBT11 的依概率收敛和 RBT12 的两个期望正部趋零，对每个固定 \(\eta>0\) 成立。把被删原根的评分全计为失败也可。代价包括删根子集的枚举。

### 6.1　算法

把实得的完整配对在全部槽格上的经验概率记为 \(\mathbb P_n\)。每个保留根集留下各列等量的槽，记这些槽集为 \(C=(C_1,\ldots,C_m)\)，槽数 \(\ell=|C_j|\)。仅在留下的槽上按 \(p\) 权缩放，取概率 \(R_C=H(C)/\ell\)，其余格填零。缩放可精确，也可用 RBT2 且在 \(\ell\ge n/2\) 的各子表采用一致趋零的 \(\xi\)。给槽集后，算法只读槽值和事先固定的顺序，其余真配对不参与缩放。

令 \(j=1,\ldots,\lceil\log_2 n\rceil,\ \gamma_j=2^{-j}\)。第 \(j\) 级列出删去至多 \(\lfloor n\gamma_j\rfloor\) 个完整根后的所有 \(R_C\)，记为 \(\mathcal R_j\)。在该族中取
\[
 \begin{aligned}
 \mathcal A_j&=\{\{v:R(v)>S(v)\}: R,S\in\mathcal R_j\},\\
 R_j&\in\arg\min_{R\in\mathcal R_j}\max_{E\in\mathcal A_j}
                                   |\mathbb P_n(E)-R(E)|,\\
 t_j&=\min(1,16\sqrt m\,h_2(\gamma_j)^{1/4}).
 \end{aligned}                                                   \tag{RBT24}
\]
取满足 \(\mathrm{TV}(R_j,R_i)\le2(t_i+t_j)\) 对每个 \(i\le j\) 都成立的最大 \(j=\widehat j\)，输出 \(\widehat R=R_{\widehat j}\)。一级总可选。同分按固定次序。候选均来自 \(p\) 的同一张原权表，子表上需重新平衡。

### 6.2　证明用的一份隐藏子表

置 \(s=(1_G(p\wedge q))(\mathcal Y)\ge1-\delta_0-\delta\)，\(g=1_G(p\wedge q)/s\)。对充分大的 \(n\) 有 \(s>0\)。仅在证明中将 \(q\) 表成含权 \(s\) 的 \(g\) 与剩余律的混合。各根独立标记，\(g\) 根留下的槽集记 \(C_*\)，\(\ell\sim\mathrm{Bin}(n,s),\ \ell/n\to1\)。记 \(R_*=R_{C_*}\)。下文只在 \(\ell\ge n/2\) 使用它。\(g\le p/s\)，\(g(G)=1\)，\(\mathrm{TV}(g,p)\le1-s\)。RBT10–12 已保证这张子表的评分与门槛收敛。还需在揭开部分配对时使用一个均匀的一阶矩界。

取 \(a\) 个独立 \(g\) 根，后验记 \(P_a^g\)。在均匀真槽 \(V\) 定义
\[
 Z_a=\log\frac{a^d P_a^g(V)}{h^p(Y_V)},\qquad
 G_\ell^*=\log\frac{\ell^d H(C_*)(V)}{h^p(Y_V)} .
\]
第二个量在 \(\ell\) 个根上取。以下上端对 \(n/4\le a\le n,\ n/2\le\ell\le n\) 一致，
\[
                      E|Z_a|+E|G_\ell^*|=o(1).                   \tag{RBT25}
\]
证 \(Z_a\)。沿 JLW5 将 \(Z_a\) 拆成 \(d\) 个前缀增量 \(T\)，后验按 \(g\)，密度比按 \(p\)。可能槽的比至多 \(A\)，其它根的单列边缘至多 \(p_j/s\)，故 \(E e^{-T}\le 1/s+A/a\)。按 JLW7 令 \(D_a^g\) 为乱序槽值表对逐槽 \(p_j\) 积底的散度。删一根给
\[
 \begin{split}
 E Z_a&=D_{a-1}^g-D_a^g+D(g\Vert p),\\
 D_a^g&\le a[-m\log s+d\Phi(A/a)],\\
 E Z_a&\le-\log s-d\log(1-\theta)
             +[-m\log s+d\Phi(A/a)]/\theta .
 \end{split}                                                     \tag{RBT26}
\]
第二行用 \(D(g\Vert p)\le-\log s\) 及逆矩，第三行同 JLW6，在末 \(\lceil\theta a\rceil\) 个大小上比较揭开多余配对后的条件熵并望远镜。给每个增量加 \(\log(1/s+A/a)\)，按 PRF12 即有 \(E|Z_a|=o(1)\)。再以 RBT10 的 \(g,p\) 版和 PRF12 控制 \(\log(P_\ell^g/H(C_*))\) 的绝对均值，得 RBT25。这里的全一阶矩只在 \(g\) 上使用，不能从 JLW8 直接删除坏根指示。

### 6.3　大量事后选取的集合也能比较

固定 \(0<\gamma\le1/2,\ h=h_2(\gamma),\ t=\min(1,16\sqrt m\,h^{1/4})\)。给乱序表、隐藏槽集 \(C_*\) 以及所有非 \(g\) 根的完整配对，统记为 \(\mathcal O\)。给 \(\mathcal O\) 后尚未揭示 \(C_*\) 内的对应。任一只由 \(\mathcal O\) 决定的格集族 \(\mathcal E\) 若大小至多 \(K\exp(2mnh)\)，\(K\) 固定，则
\[
             \Pr\left\{\max_{E\in\mathcal E}
               |\mathbb P_n(E)-R_*(E)|>t\right\}\longrightarrow0. \tag{RBT27}
\]
若 \(t=1\) 结论直接成立。设 \(t<1,\ \beta_*=\sqrt h,\ r=\lfloor\beta_*\ell\rfloor\)，则 \(\beta_*<1/(256m)\)。从 \(\ell\) 个隐藏好锚中均匀无放回地依次抽 \(r\) 个。记其配对格为 \(V_1,\ldots,V_r\)，经验概率为 \(\mathbb P_r\)。

真条件试验 \(\mathsf L\) 使用隐藏的实际配对。比较试验 \(\mathsf B\) 按完全相同的方式选锚，再按 \(H(C_*)\) 的各锚行**条件独立**地补完。两试验的 \(\mathcal O\) 同律。对固定 \(E\)，比较试验先对独立补完用有界和的指数界，再对选出的行均值用无放回的同一界，得
\[
 \mathsf B\left\{\max_{E\in\mathcal E}|\mathbb P_r(E)-R_*(E)|>t/2
             \,\middle|\,\mathcal O\right\}
 \le 4K\exp(2mnh-r t^2/8).                                      \tag{RBT28}
\]
确实行均值落在 \([0,1]\)，整体均值为 \(R_*(E)\)。无放回时指数矩为正数 \(z_i=\exp(\theta x_i)\) 的 \(r\) 项子积均值，不超过 \((\sum z_i/\ell)^r\)。固定总和时把任两项换为其均值，只有同时含二者的项会增加，反复平均最大最小项即可。单个中心化 \([0,1]\) 变量的对数矩母函数二阶导是倾斜方差，至多 \(1/4\)。两次各取偏差 \(t/4\)，并对集合数求和即得 RBT28。

在真试验逐个揭开 \(V_j\)，每次删掉一根。余下配对律正是余表的 \(g\) 后验。因此对包含选锚顺序的试验，
\[
 \log\frac{d\mathsf L}{d\mathsf B}
 =\sum_{j=1}^r\left[Z_{\ell-j+1}(V_j)-G_\ell^*(V_j)
                      +d\log\frac{\ell}{\ell-j+1}\right].        \tag{RBT29}
\]
每个 \(Z\) 在删根后的剩余表上算，\(G_\ell^*\) 始终在同一张未删根的好表上算。按 \(\mathsf L\) 平均，抽取顺序独立于槽值，余表各次均可应用 RBT25。故左边除以 \(r\) 至多 \(2d\beta_*+o_{\Pr}(1)\)。在 \(\ell\ge n/2\) 上 \(r\ge\beta_*n/3\) 对充分大 \(n\) 成立。将 RBT28 乘 \(\exp(3d\beta_*r)\)，另付真试验对数比超出此界的 \(o(1)\) 概率。因
\[
      2mnh/r\le6m\beta_*,\qquad t^2/8=32m\beta_*,
         \qquad 6m+3d<32m ,
\]
在真试验 \(\max_E|\mathbb P_r(E)-R_*(E)|\le t/2\) 的概率趋一。

最后固定整批实际配对，取使好根经验频率与 \(R_*\) 之差最大的一个集合。这个集合在选锚前已确定。其抽取频率的条件方差至多 \(1/(4r)\)，故全体好根经验频率的最大偏差以趋一概率至多 \(3t/4\)。补回非 \(g\) 根至多再加 \(1-\ell/n\)，得 RBT27。全体行的真配对没有被当成条件独立。

### 6.4　选择子表并转回读数

固定 \(j\)，把 RBT24 中由实得配对产生的候选，扩大到每列各自任选至多 \(\lfloor n\gamma_j\rfloor\) 个删除槽而余数相同的全部候选。扩大只在证明中使用，得到由 \(\mathcal O\) 决定的族。因
\[
 \sum_{b\le n\gamma_j}\binom nb\le\exp(nh_2(\gamma_j))
\]
（在参数 \(\gamma_j\) 的二项概率中逐项提出最小权），全部比较集合至多 \(\exp(2mnh_2(\gamma_j))\) 个。RBT27 可用。隐藏候选 \(R_*\) 以趋一概率属于实际的 \(\mathcal R_j\)。故它的最大偏差至多 \(t_j\)，被选的 \(R_j\) 也至多 \(t_j\)。把二者在 \(\{R_j>R_*\}\) 上比较，得到
\[
                \mathrm{TV}(R_j,R_*)\le2t_j                      \tag{RBT30}
\]
以趋一概率成立。对任一固定 \(j_0\)，前 \(j_0\) 级同时满足此式的概率趋一，故 \(\widehat j\ge j_0\)，且 \(\mathrm{TV}(\widehat R,R_*)\le6t_{j_0}\)。先令 \(n\to\infty\) 再增 \(j_0\)，得选中概率表的 TV 误差依概率趋零。

对任意固定 \(\eta>0\)，取比较集合为 \(R,S\) 的 RBT3 边缘有零值，或两读数差超过 \(\eta\) 的格。RBT4 的单比界用于四个边缘，给
\[
 S\{\text{上述异常}\}\le
         4\frac{e^{\eta/4}+1}{e^{\eta/4}-1}\,\mathrm{TV}(R,S).     \tag{RBT31}
\]
当 \(R=\widehat R,S=R_*\)，右边趋零。于是 \(T_{\widehat R}\) 的上下偏差由 \(T_{R_*}\) 的稍移门槛、RBT31 和 TV 控制。再取 \(j_0\) 固定，RBT31 的所有比较集合也满足 RBT27 的计数。以趋一概率 \(\widehat R,R_*\) 同属第 \(j_0\) 级候选，所以实得配对的异常频率至多为 RBT31 右端再加 \(t_{j_0}\)。先送 \(n\) 再增 \(j_0\)，得同根评分结论。被删根的实得槽有零值，已经计入。所有频率有界，依概率误差可转成正部期望误差。

每级的候选数至多 \(2^n\)，直接算全体比较集再逐候选求偏差，至多 \(8^n\) 倍的全表求和，另计各子表的缩放。若事先知道 \(\gamma_n\to0\) 且 \(\Pr\{n-\ell\le n\gamma_n\}\to1\)，可只用该一级，候选至多 \(\exp(nh_2(\gamma_n))\)。RBT27 对任意固定且最终大于 \(\gamma_n\) 的 \(\gamma\) 使用后再送 \(\gamma\to0\)。此时枚举成本降到 \(\exp(o(n))\) 倍，仍可能远高于 JLW1。没有保留原配对时无法直接计算 \(\mathbb P_n\)。


## 7　普通原圆、网格代表值和固定门槛

### 7.1　按每根的精度调用

取 [JLW §4–6](../physical-jointlaw231/README.md) 的普通四维基本表示 \(SU(2)\) Wilson 等方圆，周期 \((t,x,y,z)=(4,4,8,32)k\)。正键概率 Haar，逆键按方向取逆，每张正面一次 \(e^{-\beta(1-\Re U_p)}\)，\(\Re\) 为实半迹。保留时键、点规、全 Gauss 迹、扇区与重数。取四列 \(B,X,Y,D\)，交角横键归 \(B\)，第四列在切面上依原孔宽收取。未给键全部按原作用积分，若分开开段仍要补足依赖多列的真实回程。使用 JLW16、19 或 JLW25、26 选择相应的好根条件和批量。

全圆面数 \(m_p=6(4k)^2(8k)(32k)\)，给任意报告后，未归一权积分在 \([e^{-2\beta m_p},1]\) 内。故
\[
 \Omega\le 2\beta m_p,\qquad
 \delta=o(1/(\beta k^4))\quad\Longrightarrow\quad
                   (1+\Omega)\delta=o(1).                        \tag{RBT32}
\]
JLW1 或 JLW19 上的 \(n\) 可以大得多。若某单根程序已保证 TV 至多 \(e^{-v}\)，在 \(\beta=O(\log k)\) 时 \(v=6\log(2+k)\) 就足以保留固定门槛。这只用于 RBT11–12 的局部评分及频率结论，不给出整批样本律的 TV 近似。若需要整批联合法，仍须另外支付。若使用 [JLW §5.2](../physical-jointlaw231/README.md) 的截断多项式给所有原面并按其归一律独立取连续根，截断与原作用的比在去掉同一公共常数后落在 \([e^{-\epsilon},1]\)，则 RBT13 直接给单根 KL 至多 \(\epsilon\)。

### 7.2　有限网格与连续真律互相奇异时

把每个正键的三球分成有限个可测格，直径至多 \(a\)，保留格内一个固定代表。距离用单位四元数的欧氏弦长。设 \(M_e=4(4k)^2(8k)(32k)\)。左乘、右乘单位四元数及取逆都是等距变换。每个面逐边作差，一根键最多在六张面中出现。于是把任意一部分键换成代表值，总对数误差至多
\[
                   \Delta=6\beta M_e a.                         \tag{RBT33}
\]
给报告 \(S\) 后，对其余键的原权积分同样成立，积分内可固定同一批未给值。\(J_p\) 可写成 \(BXY,B,BX,BY\) 四个对 Haar 的原权边缘对数之差，故实得根与其代表之间 \(|\Delta J_p|\le4\Delta\)。

有限网格目标 \(q_0\) 按代表处全圆原权乘各格 Haar 体积积后归一。仅在证明中，给每个代表独立补回其格内均匀 Haar 值，得到连续律 \(p_{\rm lift}\)。相对于原 \(p\)，未归一密度的对数差至多 \(\Delta\)，归一后
\[
 D(p_{\rm lift}\Vert p)\le2\Delta .
\]
若实际独立根来自近似网格律 \(q_1\)，记 \(\gamma=\mathrm{TV}(q_1,q_0)\)。可耦合网格根并补回 \(q_0\) 的格内值，在改前根 \(p_{\rm lift}\) 的各列附上表示网格不相同的共同标记。与 \(p\) 上附独立标记的 \(p^\dagger\) 比较，按链式及数据处理，报告上的
\[
 D(q^\dagger\Vert p^\dagger)\le2\Delta+m h_2(\gamma).
\]
用 RBT10 得改前带标记后验到改前真权缩放的散度上端 \(D^\dagger_*\)。在没有碰到坏根的交叉格，改为实算网格代表的对数原权差至多 \(\Delta\)，其它格至多 \(\Omega\)。RBT14 给
\[
 E D(P^\dagger/n\Vert H_{\rm grid}/n)
       \le D^\dagger_*+2\Delta+2m\Omega\gamma+\xi .               \tag{RBT34}
\]
给定改前槽值和全部坏根配对及其替代后，所有好槽的代表都是本槽的固定函数，好根后验仍不变。RBT11 多付 \(\gamma\) 并将门槛误差减少 \(4\Delta\) 即给网格同根版。RBT12 用改前带标记试验。即使全体格代表在 \(p\) 下概率为零，\(\Delta\to0,\ (1+\Omega)\gamma\to0\) 仍充分。这里实算表的未给键继续按连续原权积分，或使用 RBT2 保证的同一精度。

例如用 \((\sqrt r\,e^{i\theta},\sqrt{1-r}\,e^{i\varphi})\) 的概率 Haar 坐标，把 \(r\) 等分为 \(l^2\) 段，两角各等分为 \(l\) 段。每格质量 \(l^{-4}\)，弦长至多 \(\sqrt2(1+2\pi)/l\)，因为平方根增量不超过原增量的平方根。取 \(l=k^6\) 即够。这只说明一种空间取值精度，未提供该网格上独立取样的成本。单凭某种求积公式对低次多项式精确，不能断言其离散样本与连续样本的 TV 小。

### 7.3　物理门槛的限序

同一裸史、指定支撑相、共同四体积扣除和 [JLW17](../physical-jointlaw231/README.md) 所列普通 S1 合取若给出每个固定 \(c\) 上 \(\liminf_* p(J_p>c)\ge p_0>0\)，则以上任一适用的收敛版都给
\[
 \forall c\in\mathbb R,\ \zeta>0,\qquad
            \Pr\{T_H(c)\ge p_0-\zeta\}\longrightarrow1 .          \tag{RBT35}
\]
对 §6 用 \(T_{\widehat R}\)。在 \(c+1\) 用前提，在 \(c\) 用误差容限一和 Markov 即得。物理前缀、余量、固定阈值、菜单及相容步整先定，晚外盒与各盒自己的充分细格按原序通过，再增物理层，长管后置。RBT32、34 沿原表可直接用 JLW1 的积分与迭代成本，另计取根。§6 不具备这一成本保证。

RBT35 只保留必要条件。一般正表上的 RBT10 与 RBT27 同样适用于没有隙的有限试验。紧致 \(U(1)\) 和三色 Maxwell 还须处理绕数、零模及规变，方盒的 \(YE\) 与固定 \(Y\) 后增长管的 \(YE\) 不能对换。Banks–Zaks 候选和热边界 \(\mathcal N=4\) 另有物质与开窗问题。固定厚度 \(Z_c\) 的 Ising 解禁闭布局有 \(Z_c/u_j\to0\)，不在上述同比增长几何中。未证明真四维门槛的反向上界，未产生生产样本。


## 8　来源、否证点和复算

本篇使用 [JLW4–15、27](../physical-jointlaw231/README.md) 的删根与碰撞分割、[NFC1、8–10、23–24](../physical-fractcover231/README.md) 的分数覆盖与迭代、[PRF12](../physical-profile230/README.md) 的逆矩转绝对均值。RBT7–10 的异律消项、RBT14–18 的污染与接收法、RBT19–23 的带状反例、RBT24–31 的子表比较和 RBT32–34 的取值误差在本文推导。未查外部文献。

**可否证点。** 在 RBT8 若把碰撞处的 \(h_S^q\) 换成 \(h_S^p\)，来源底无法消去。若 RBT17 缺的是随根变化的乘子，校准不能消掉它。若没有实得真对应，或近似根共享未给的随机状态而非条件独立，RBT24–29 所用的经验比较或删根律可能失效。RBT19–23 给了两种失败的具体参数。RBT34 对通常的离散求积节点还需证明格内直径和权重假设。

在项目根执行

    python3 -IB math_tools/handoffs/2026-12-15/physical-robust232/check.py --lean

去掉末选项仅用 Python 标准库。程序生成全部小表，不写文件，不联网。Lean 读取已有 VerifiedCore 中的 Lean 4.32.0 与 Mathlib，可用环境变量 VERIFIED_CORE 指定目录。警告即错，逐名核查公理仅许 propext、Classical.choice、Quot.sound。

| 范围 | 本次复算 |
| --- | --- |
| RBT7–10 | 二至四列共 12 组原律及实得律，穷举 1,481 批和 31,495 个来源格。3 组缺整列某个取值，3 个实得点覆盖价格为正。另核 41 次单槽乘子消去 |
| RBT4、14–18 | 144 次稀疏修改，48 个双向密度门槛，24 个扩展标记律，13 个有效校准根和 3,159 个达到接收数的四提案序列 |
| RBT19–23 | 29 个带状模型、82,472 个有理原子、116 个单列边缘和 7,438 个位移不等式 |
| RBT23 数值例 | \(N=6,w=1,n=7776,t_0=2^{-30}\)，指定 \(q^0\) 四个单列边缘，所需计数均为整数。按值合并后缩放 255 轮，\(p(J_p>1/2)=0.203125000\) 与 \(T_R(1/2)=0.041301135\) 均为九位小数。此处只给一组可达边缘的数值，不代表按 \(q\) 重复抽批的平均值 |
| RBT24–31 | 6 组删根表的 4,500 个配对前缀和 9,000 个余表条件概率，77 个无放回正矩、2,500 个基数界。14 族的 912 个比较集、88 个偏差界、8,208 个边缘与门槛比较，另核 90,990 次四级选择半径 |
| RBT33–34 | 4,096 份有理单位四元数正面和 15 种给值后的积分误差。只测一个面的代数 |
| [Audit.lean](Audit.lean) | 51 条有限引理，包括 oneRootCharge、restrictedIntegral、dualChange、incidentBudget、pilotTotal、cappedKL、offsetIndicator、indicatorAverage、likelihoodProduct、exponentBudget、selectedRadius 和 gridCharge |

来源权、余表后验、接收概率、带状模型和四元数积使用有理数。对数、指数、极点价格和多轮平衡用双精度。程序中等式比较 near 的最大绝对残差约 \(2.5\cdot10^{-15}\)，各浮点检查容差见程序。Lean 只证列出的有限和、代数与不等式，未形式化一般条件概率、信息论极限或物理上游。

