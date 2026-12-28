# 第 268 轮　单底低分必须与异时刻的高分同时出现

2026-12-28，式号 CNY。[横向分量的共同读数](math_tools/handoffs/2026-12-15/physical-canopy268/Column.md) · [原 Wilson 短圈](math_tools/handoffs/2026-12-15/physical-canopy268/CYCLES.md) · [复算](math_tools/handoffs/2026-12-15/physical-canopy268/check.py) · [有限引理](math_tools/handoffs/2026-12-15/physical-canopy268/Audit.lean) · [口径与来源](math_tools/handoffs/2026-12-15/physical-canopy268/INPUT.md)

**一份样本上有两个相反的检验。** 在横宽趋零的框里，底片给定后若两墙还能有固定概率只共享有限信息，则在同一批真样本上，用底片预测另一时刻整片，删去任意一口都要损失线性于横周的对数分。可以把多个预测器一起用，甚至先定指数多个位置。下端斜率由横向首部的第一条幸存根给出。只需测两个有限格实分数的交事件。没有假设低分事件由底片决定。

[SH2–7](math_tools/handoffs/2026-12-15/physical-canopy268/Column.md) 从横向开核给出另一约束。第 4 节把所有横宽、联合行数和倾斜参数压到同一条横向分量上。其候选列表有限。上限只用普通热迹的左导数。两种检验仍未排除实际单底漏列。

独立的 [CY2–4](math_tools/handoffs/2026-12-15/physical-canopy268/CYCLES.md) 直接用原作用。两段森林中按指定几何插回一批短圈，条件互信息的新增上界为每根弦 \(O_B(\beta^{-1/2})\)。因此稀疏读数若也要实现第 267 轮的高分，恢复森林所需弦数必须快于 \(\sqrt\beta\) 增长。保留真实给定记录和普通回程。

## 1　只在一个方向筛选

沿 [FRG1–2、7–16](math_tools/handoffs/2026-12-15/physical-ribbon267/README.md)。四维各向同性基本表示 \(SU(2)\) Wilson 原圆，正边概率 Haar，反向取逆，每张正面实半迹一次，作用 \(\beta\sum_p(1-\operatorname{ReTr}U_p/2)\)。保留真实时间键、全部 Gauss 热迹、通量与整数重数。普通全尾 S1 有界支，标准空间 \(4,8,32\) 的单位长热概率 \(p_j\) 满足 \(X=(\sum p_j^2)^{-1}=O(1)\)，\(X\sum p_j(Xp_j-1)^2=O(1)\)。同一裸史与指定相，长度单位 \(2^j u_0\)。先定正长菜单、相容整步及余量，在每个充分晚外盒内取充分细原格，再升物理层，合称星限 \(*\)，可用共同保尾超滤。截秩、缩宽、增加横周均在相应星限以后。第 3 节起另加 [GLR1–3](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的同史正峰及全部横首分量的 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md)。

固定 \((t,x,y,z)=(s,T,8,32)\)，在 \(t=0\) 读整片 \(Y\)，在 \(t=h\) 读整片 \(V\)，\(0<h<s\)。在 \(x\) 方向底宽 \(b\) 的框中，给定 \(Y\) 在框内的全部原键，含交线，读两端完整横墙之间的信息密度，记为 \(B(I)\)。也可读内墙与两端之间的信息密度 \(J(I)\)。均取真分母。低分事件 \(L\) 指分数不超过有限门槛。对这类事件写 \(\Pr^\circ\) 时，依次取星限、门槛趋无穷、\(b\downarrow0\)，必要时取上极限。在涉及其它分数的交事件中，只放开这一个门槛。沿 [S13–17](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md)，单底真正高分的横向投影记为 \(P\)。横热步 \(B_T\) 已归首，有
\[
 q_T=\Pr^\circ(L)=\operatorname{Tr}((I-P)B_T)/Z_T^x,\qquad Z_T^x=\operatorname{Tr}B_T . \tag{CNY1}
\]

普通时间的热步写 \(T_h^T\)，共同四体积扣除，\(\mathcal Z=\operatorname{Tr}T_s^T\)。暂略上标。在 \(\mathcal H_T\) 上记 \(R=\mathcal R_T\) 为 [RFL1–3](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的首部投影。它是保正正交投影，约化热步。令 \(u=\sqrt{p_Y}\)，密度一律相对于原边 Haar。由 FRG7，\(u\) 在正热空间内。取
\[
 M=\max\{f:0\le f\le u,\ f\in R\mathcal H_T\},\quad
 \alpha=\|M\|^2,\qquad
 \theta_T={\operatorname{Tr}(R T_s)\over\mathcal Z}.
 \tag{CNY2}
\]
最大按逐点序，在二范极限内取。见 FRG14–16。用实格代表 \(M_k\) 截到 \([0,u_k]\)，仍强实现 \(M\)。置 \(z(Y)=M_k(Y)^2/u_k(Y)^2\)，零分母处置零。

**带可变底片权的低分上端。** 任意随格选取 \(0\le w(Y)\le1\)，有
\[
 \limsup^\circ\{E[w1_L]-E[wz]\}\le0,\qquad q_T\le\alpha .
 \tag{CNY3}
\]
同一 \(M\) 通用于全部权。这里上极限取整个差。证明只需补明 [FRG15](math_tools/handoffs/2026-12-15/physical-ribbon267/README.md) 的最后一步。先取两处相距固定正长的框，低分交在付 \(e^{-v}\) 后由 FRG10 的事件覆盖。给 \(Y\) 该事件的条件概率记为 \(G\)。同一经验平均给 \(D_b\ge u(\sqrt G-\epsilon)\)，任意固定 \(b\) 可把 \(\epsilon\) 取得任意小。FRG15 使 \(\|(D_b-M)_+\|_2\to0\)。于是
\[
 \int (u^2G-M^2)_+\le 2\|(u\sqrt G-M)_+\|_2\to0 .
\]
可直接乘 \(w\)，无须它有物理强极限。两框缩宽后将框距送零，按 FRG6 和 \(P^2=P\)，两处低分不一致概率趋零。再按 S13–17，两种分数的高分在嵌套时只有一个可能的差向，缩宽后同质量，故同址使用任一种均可。这样去掉第二框和辅助参数，得 CNY3。也可逐 \(b\) 先将 \(w\) 取为条件概率差为正的指标。

## 2　同样本的异时刻检验

在 \(Y\) 上删一口固定正宽的 \(x\) 私段，两侧交线可以保留，余片记为 \(A\)。余片中可以有几乎整条横圈。在实格上任取预报密度 \(g(V\mid A)\)，用真实的 \(p(V\mid Y)\) 作分子。允许随格、随菜单选择。可把 \(V\) 扩成包含该完整片的更大记录，只须对给 \(Y\) 的条件律用共同底测度，分母只读 \(A\)。以下的核心上端为
\[
 \boxed{\quad
 \Pr^\circ\left\{L,\quad
 \log{p(V\mid Y)\over g(V\mid A)}\le l\right\}
      \ \le\ (e^l\theta_T)^{1/3}.\quad}                            \tag{CNY4}
\]
\(l\) 在固定形状先定。只要求缺口对每个形状为固定正长。未给单个格步的结论。取 \(g=p(V\mid A)\)，左侧第二个分数便是给余片后，补回缺口带来的条件信息密度。若有 \(D\) 种候选预测器 **共用同一口**，即使看真值再选最优者，也只需把 \(e^l\) 换成 \(D e^l\)，因为可用它们的等权混合。不同缺口可分别取并界。

**证明。** 先只用一个时刻。令 \(W=\sqrt{p(Y,V)}\)，则
\[
 W={\sqrt{T_h(Y,V) T_{s-h}(Y,V)}\over\sqrt{\mathcal Z}},
 \qquad
 \|(R\otimes I)W\|_2^2\le
      {\langle R T_h,R T_{s-h}\rangle_{\rm HS}\over\mathcal Z}
      =\theta_T.                                                   \tag{CNY5}
\]
开根和乘积均按点。第一式按 FRG11 在物理张量空间理解。确实实格上有 \(2\sqrt{\mathcal Z}\,W\le aT_h+a^{-1}T_{s-h}\) 对每个正有理 \(a\) 成立，在二范内过限后再施保正投影，取可数下确界，平方积分。最后一步用 \(R^2=R\) 和热步对易。\(h=s/2\) 时取等。

实格单位球内的试向量
\[
       V_g(Y,V)=M_k(Y)\sqrt{g(V\mid A)}
\]
压到物理张量空间后，像落在 \(R\mathcal H_T\otimes\mathcal H_T\)。确实用第二腿任意固定物理单位向量的实格代表 \(v_k\) 测，收缩得到 \(M_k(Y) f_k(A)\)，其中 \(|f_k|\le1+o(1)\)。由 [RFL3](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 在所缺口内部强实现 \(R\)，与 \(f_k\) 逐格对易。故对第一腿任意 \(\ker R\) 内的物理向量配对为零。保留任意有限批物理列，再对 \(W\) 作二范逼近。因此在真实底片律下
\[
 \limsup_* E\big[\sqrt{z(Y)}\,a(Y)\big]\le \sqrt{\alpha\theta_T},
 \quad a(Y)=\int\sqrt{p(V\mid Y)g(V\mid A)}\,dV.                 \tag{CNY6}
\]
更大记录只使每个条件亲和度减小。这里没有假定预报密度逐格一致有界。

最后记 \(d(Y)\) 为给定底片、第二个分数不超过 \(l\) 的概率，\(d\le e^{l/2}a\)。真交概率在给 \(Y\) 后至多为两事件的较小概率。CNY3 允许取随格的指标 \(w=1_{\{P(L\mid Y)>z(Y)\}}\)，故所需上界为 \(E\min(z,d)\) 的上极限。由
\[
        \big(E\min(z,d)\big)^{3/2}
        \le E\min(z,d)^{3/2}\le E\sqrt z\,d
        \le e^{l/2} E\sqrt z\,a                                \tag{CNY7}
\]
得 CNY4，右侧还可乘 \(\alpha^{1/3}\)。用两事件概率之积取代较小值需要另证条件独立。

**不损系数的筛选版。** 单独以 \(z(Y)\) 抽一位，所用辅助币给 \(Y\) 后与其余场独立，称通过为 \(+\)。若 \(\alpha>0\)，则
\[
 \limsup_* E[a\mid+]\le\sqrt{\theta_T/\alpha},\qquad
 \liminf_* I(Y:V\mid A,+)\ \ge\ \log(\alpha/\theta_T).           \tag{CNY8}
\]
第一式只用 \(z\le\sqrt z\)。第二式在第一式取 \(g=p(V\mid A,+)\)，注意 \(p(V\mid Y,+)=p(V\mid Y)\)，用 KL 与亲和度不等式及 Jensen。这里 \(+\) 只是底片上构造的辅助选择，并未将它认作框内的真实低分。

## 3　两种斜率与两个不同障碍

以下取 \(s=4\) 且加 GLR 合取。令
\[
 d_R=\min\operatorname{spec}(-\log B_1|_{R_4\mathcal H_4}),\qquad
 Z_T^x\theta_T=\operatorname{Tr}(R_4 B_T)
        \le Z_1^x e^{-(T-1)d_R}\quad(T\ge1).                     \tag{CNY9}
\]
第二个关系用 GLR19。零像时 \(d_R=+\infty\)，后式右边取零。其余情形 \(d_R\ge d_\perp>0\)，由 LZG4，\(d_R\) 也恰是首个活动理想的能量。若 \(P\xi_i\ne\xi_i\) 称为漏列，令 \(m_i=\|(I-P)\xi_i\|^2\)，则
\[
 q_T\ge m_i/Z_T^x,\qquad
 \liminf_{T\to\infty}\Pr^\circ
 \left\{L,\quad\log{p(V\mid Y)\over g(V\mid A)}>cT\right\}
           \ge m_i/r \quad(0<c<d_R).                            \tag{CNY10}
\]
交事件这里取相应下极限。每个 \(T\) 可另选 \(0<h<4\)，可趋向端点，缺口也可缩小，仍逐形状先过星限。若同口有 \(\exp(c'T)\) 只预报且 \(c+c'<d_R\)，可要求它们同时过线。漏列亦迫使原圆上
\[
 \liminf_{T\to\infty} T^{-1}\liminf_* I(Y:V\mid A)
     \ge d_R\,m_i/r ,                                           \tag{CNY11}
\]
因为真分母信息密度的负部期望至多 \(1/e\)。CNY8 按底片先筛选后给出无 \(m_i/r\) 的斜率。若 \(R_4=0\) 则由换轴 \(R_T=0\)，CNY3 已排除漏列。

**与不加低分条件的比较。** 在 \(Y\) 的缺口内给余片 \(A\) 投到条件密度的平方根，即取纤维秩一检验 \(F\)，由 [GLR5](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 及 CNY5 同一逐点证明，
\[
 \limsup_* E a(Y)
    \le \limsup_*\|(F\otimes I)W\|_2
    \le\sqrt{\epsilon_T}+\sqrt{r/K_T}.                           \tag{CNY12}
\]
此处 \(K_T\) 沿普通时间归首，\(Z_T^x\) 沿横向归首。故无条件已有 \(c<\min(d_\perp,\gamma_*)\) 的真分数高概率下端，失率至多是 CNY12 乘 \(e^{cT/2}\)。CNY10 可用到首部真正活下来的 \(d_R\)，没有 \(K_T^{-1}\) 那一项，代价是只对上述真交事件断言。两者可能同率。

**合并的列数与列内状态。** 按 [LZG4–10](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 在普通时间空间拆各活动组 \(B\)，每只理想的实正首列作底，记载该列编号为 \(J\)。它可用底片上不交理想支撑读出。每个 \(B\) 内编号个数 \(m_B\) 有限。取 \(V\) 为完整对径片。对 CNY8 的选择，给定通过后 \(Y\) 和 \(V\) 在相同 \(J\) 内。再把公共因子 \(\mathcal F\) 取作像 \(R\mathcal H_T\) 的乘子代数，含组别。具体在每组用 LZG4 的 \(\eta_B\) 为底，取保常数的正交投影 \(R\)，其像为闭向量格，取截断、水平集和单调极限即条件期望。给正权的可数各组另配正概率权，底的总和可取一。用物理热核的极限联合表，得
\[
 \boxed{\quad
 \log(\alpha/\theta_T)\le I(Y:V\mid\mathcal F(Y),+)
 = E_+\left[-\log w_J\right]+I(Y:V\mid J,\mathcal F(Y),+) .\quad}  \tag{CNY13}
\]
这里 \(\mathcal F\) 在 \(Y\) 上读取。对第一式重做 CNY6–8 即可，因为用 \(\mathcal F\) 作输入的有界乘子保持 \(R\) 的像，按底变换为 \(L^2\) 后使用相同的 Cauchy。投影到 \(J=i\) 时 LZG8 给出 \(\Pr_+(J=i\mid\mathcal F)=w_i\)，而 \(V\) 给出同一 \(J\)。按链式即等号。允许无限值。没有把原格任意给定序列的条件熵极限等同于这个物理条件熵。

若通过律下 \(E_+\log m_B=o(T)\)，则后一项至少为 \((d_R-o(1))T\)。还有无需熵可积性的概率版。给定 \(\mathcal F\) 的最优预报取真边缘，再注明 \(J\) 后，真分数恰减去 \(-\log w_J\)（不同 \(J\) 支撑不交）。因 CNY8 和 Markov，对任意 \(b,c,l\ge0\)，
\[
 P_+\{m_B\le e^b,\quad i(Y:V\mid\mathcal F,J,+)\le l\}
 \le e^{-c}+e^{(b+c+l)/2}\sqrt{\theta_T/\alpha}.                  \tag{CNY14}
\]
第一项来自组内总小权 \(\sum_{w_i<e^{-b-c}}w_i\)。所以用少数大合并组拉大均值仍须满足逐概率限制。用多项式列数解释线性量时，缺下来的只能由同列内的变化补足。

事实上可去掉 CNY14 的 \(e^{-c}\) 而取 \(c=0\) 于第二项。给定 \(\mathcal F\)，直接取 \(m_B\) 只注明 \(J\) 后的真预报的**等权**混合。实现的 \(J\) 那一项至少有 \(1/m_B\) 的份额。因此
\[
 P_+\{i(Y:V\mid\mathcal F,J,+)+\log m_B\le l\}
             \le e^{l/2}\sqrt{\theta_T/\alpha}.                   \tag{CNY15}
\]
同理可把 \(\log m_B\) 换成任一预定的码长 \(l_J(\mathcal F)\) 满足 \(\sum e^{-l_j}\le1\)。T 为固定形状，极限概率空间只用可分的物理 \(L^2\) 表示，条件分布可由可数生成的标准模型读出。

## 4　只须核对有限多条横分量

[SH1–7](math_tools/handoffs/2026-12-15/physical-canopy268/Column.md) 中对每个横宽 \(b\) 能找一条活动列。现在将列选到所有 \(b\) 及所有读数之前。沿用横热步 \(B_T\)，以 \(a_j\) 标每个不交理想 \(H_j\) 的首能，\(\xi_j\) 为其非负单位首列。\(a_i=0\) 的原横首列按 GLR19 都不活动。用 [AX1–2](math_tools/handoffs/2026-12-15/physical-axes202/README.md) 的共同实紧提取及 \(4\) 左邻域，令
\[
 \Gamma=A(4)-4A'_-(4)
     =\lim_{s\uparrow4}\frac{4A(s)-s A(4)}{4-s}.                  \tag{CNY16}
\]
共同扣除换一项线性函数不改变此数。这里 \(s\) 暂作邻近周长。若漏第 \(i\) 条列，则存在**同一**活动 \(j\) 满足
\[
 \begin{gathered}
 0< d_R\le a_j\le\Gamma,\qquad
 \mu_{j,b}\ge c_b Q_{i,b}\quad(b>0,\ c_b>0),\\
 \log\operatorname{spr}\big((V_{\exp(tG)}B_g)|_{H_j}\big)
      \ \ge\ t Q_{i,b}(G)-\Gamma(b+g)
       \qquad(b,g>0,\ 0\le G\le1,\ t\in\mathbb R).                \tag{CNY17}
 \end{gathered}
\]
\(\operatorname{spr}\) 是算子谱半径。读数 \(G\) 及行数均如 SH1，可随格变动，置于本段内部，端部读数可从略长的段撤回。相应常数 \(c_b\) 与该长度内的时刻表、行数和词无关。候选数至多 \(e^{\Gamma}Z_1^x\)。若 \(a_j=\Gamma\)，必有 \(\mu_{j,b}=Q_{i,b}\) 对全部这些菜单成立。

**只取一次首能。** 用 SH3 的 \(A_T,E,H_T,\beta_T\)，普通时间单独归首。记 \(b_0\) 为 \(A_T E\) 的限制型首能。它也是 \(R_T E\) 的限制型首能。确实 \(R_T\) 与两投影、全部热步对易，故约化第一只限制型。取首列绝对值仍是极小元。按 SH3 后面的非零论证，其 \(R_T\) 像非零，仍是同能。故写 \(K_s(T)=\operatorname{Tr}e^{-sH_T}\)，有
\[
 \frac{m_i K_4(T)}{Z_T^x}\le
 \operatorname{Tr}e^{-4H_{T,A_TE}}
 \le e^{-(4-s)b_0}K_s(T),
 \qquad Z_T^x\beta_T\ge \frac{Z_T^x e^{-4b_0}}{K_4(T)}.             \tag{CNY18}
\]
其中第一行上端由最小最大值逐根比较。代入 AX1 的
\(K_s(T)=\exp(TA(s)-s\lambda_1(T))K_s^x(T)\)，\(\lambda_1(T)\) 是普通时间未归首的最大对数根。得到
\[
 Z_T^x\beta_T\ \ge\
     \left(\frac{m_i}{K_s^x(T)}\right)^{4/(4-s)}
           \exp\left[-T\frac{4A(s)-sA(4)}{4-s}\right],
 \qquad \liminf_{T\to\infty}\frac{\log(Z_T^x\beta_T)}T\ge-\Gamma. \tag{CNY19}
\]
先增整数 \(T\)，再让 \(s\uparrow4\)。本步不把 SH3 左侧交质量直接给 \(R_T E\)。由 AX2 的一致常数和凸性还能令 \(s=4-1/T\)，不过不能据此假定次指数因子有统一正下界。

**在同一张长段上排除所有不合者。** 取 \(b'=T-2\)，只用 SH7 的一只 \(D\)。设某活动 \(j\) 在固定短段上不满足任何正的 SH2 常数。把短段嵌入长段。若 \(D|_{H_j}\ne0\)，用 \(\xi_j\) 夹 SH7 及两头真实热步，立刻给出某个正的比较常数，矛盾。加宽或缩小已有读数的端部空程不改变两份首列概率。

其次若一条候选在某个 \((b,g,G,t)\) 处严格违反 CNY17，取 \(n=\lfloor b'/(b+g)\rfloor\)。在长段中重复此词 \(n\) 次，每次后留 \(g\)。据 EA3 分段乘积，\(Q_{i,b'}\) 下这 \(n\) 份读数同分布且独立，在这里只需两两积矩。取 \(W\) 为平均值在 \(Q_i(G)\) 的固定 \(\epsilon\) 范围内的事件。则 \(Q_{i,b'}(W)\to1\)。按真实正核
\[
 Q_{i,b'}(W)D
 \ \le\ V_W
 \ \le\ e^{-n(tQ_i(G)-|t|\epsilon)}
       (V_{\exp(tG)} B_g)^n B_{b'-n(b+g)} .                     \tag{CNY20}
\]
选 \(\epsilon\) 严格小于失败余量所许。由谱半径公式，\(D|_{H_j}\) 算子范数至多 \(O(e^{-(\Gamma+\delta_j)T})\)，\(\delta_j>0\)。若余段趋零，逐形状先按实际格步留余量或少用一组，末步一律只收范数一。各候选可用各自的 \(W\)，因为 \(D\) 在 SH7 已经共同固定。

没有满足 CNY17 的候选时，对这有限批用上述范数乘 \(\operatorname{Tr}B_2\) 即可。其余活动理想的首能有严格余量，因 \(B_1\) 迹类。在它们上 \(0\le D\le B_{b'}\) 按核序，范数至多 \(e^{-(\Gamma+\delta)b'}\)。全杀理想在 \(R_4\) 的迹中贡献为零。因此 SH7 的 \(\operatorname{Tr}(R_4 D B_2)\) 违背 CNY19。若 \(a_j=\Gamma\)，在 \(t=0\) 处倾斜算子的未扰动首根简单孤立，左右求导得 \(\mu_{j,b}(G)=Q_i(G)\)。具体将 \(V_{\exp(tG)}\) 在范数中展开至一次，余项 \(O(t^2)\)，按首根和正交补分块，补块离开首值有固定隙，两个非对角项均为 \(O(t)\)，故对数首根的一次项恰为 \(\mu_{j,b}(G)\)。

## 5　有限口径及边界

同组中即使只有两列，列内信息也可独立长大。例取均匀两列，另附 \(D\) 个等权内部状态，各列内走 \(K_t=e^{-t}I+(1-e^{-t})\mathbf1\mathbf1^*/D\)，两列不互通。\(R\) 投到全常数。\(u\) 恒定，\(\alpha=1\)，\(\theta=1/[2(1+(D-1)e^{-4})]\)。对径时给一端后，返同内部号概率趋一，内部条件信息约 \(\log D\)。若改成 \(2D\) 个不交单点，内部费用为零，全由列数支付。这些正半群只演示 CNY13 的两个来源，未给多方向相容的原 Wilson 场，也不设有漏列。

* 只给 \(K_T\) 的上界或一份横首簇数，不能确定 \(d_R\)、\(\Gamma\)、\(Q_i\) 或 CNY17 的倾斜谱半径。若另得 \(d_R>\Gamma\)，或逐候选给出严格反例，即推回 [FRG24](math_tools/handoffs/2026-12-15/physical-ribbon267/README.md) 的全部首列。没有假定这种严格差。
* [CY3b](math_tools/handoffs/2026-12-15/physical-canopy268/CYCLES.md) 的单面元、SU(2) 三个颜色、共同树与点规补偿为真实的四维原格输入。它仍容许满片中大量短圈，尚不能付一张完整底片。判别有限表、复秩或热迹界本身不能排除紧致 \(U(1)\)、三色 Maxwell 或四维共形候选（含 Banks–Zaks 与热边界 \(\mathcal N=4\) 对照）。本文固定 \(8,32\) 后增 \(T\)，没有以同比方盒 \(x=Y\) 的纵模 \(2\pi/Y\) 取代固定 \(Y\) 增 \(x\) 时的 \(2\pi/x\)。没有穿过有限热盒的三维 Ising 临界点，也没有假定 \(Z\ne Z_c\) 就能给任何谱上端。
* 本次削去的是单底漏列中“任一异时删口预测可代替真预测”、或“所有活动列均可被各自的重复测试排除”的分支。星限条件、横列存在、真实 Wilson 费用及有限格代码的范围见 [INPUT](math_tools/handoffs/2026-12-15/physical-canopy268/INPUT.md)。未得物理质量隙。
