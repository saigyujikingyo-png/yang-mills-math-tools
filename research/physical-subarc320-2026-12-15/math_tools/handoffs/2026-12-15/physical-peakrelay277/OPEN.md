# 峰圆上看一段开弧的最优误差

在 [#277 主稿](README.md) 和 [B277.1–4](BRIDGES.md) 的同一圆、同一格、同一对称两端划分上，预先固定一条长 \(b\) 的观察弧。目标为整号 \(J_F\) 或其非空位 \(B=1_{J_F\ne\bot}\)。记 \(R_b\) 为从可见片恢复目标的最小错误率，按峰圆真先验取，分别写 \(R_b^{\rm bit},R_b^{\rm lab}\)。记
\[
 V_b=\operatorname{TV}(\mathcal L(\text{可见片}\mid B=1),\mathcal L(\text{可见片}\mid B=0)).
\]
允许读取弧内所有原格时间片，保留整个空间片。上界只需弧内被原报告读取的片。以下 \(b\) 表示弧长，不表短圆校准差。

在 A277.9 的峰列上，亦可用 \(L=\log X\ge m\) 版本，若 \(b=O(m)\)，有
\[
 \boxed{\quad R_b^{\rm bit}\le R_b^{\rm lab}\le\tfrac12 e^{-cb}+o(1),
 \qquad V_b\ge 1-e^{-cb}-o(1).\quad} \tag{O1}
\]
这三个方向的界都可同时达到。若 \(b/m\to x\in[0,\infty)\)，最坏误差极限是 \(e^{-x}/2\)，最坏条件 TV 极限是 \(1-e^{-x}\)。固定正短弧的最坏误差趋 \(1/2\)。任何 \(b/m\to\infty\) 足以使误差趋零，由单调性先取任意固定的 \(x\) 即得。另有与最坏模型完全同谱、所有正时核元仍严格正的模型，一张预定细片就把错误压至任给的正数。故 \(b\asymp m\) 的必要性只针对最坏保证。

## 1　固定格的两个平方和

记 \(n=2k,\ W=W_s,\ M=e^{cs}=\|W\|,\ T=ns\)，沿用 B277.2 的 \(Q_i,d_i,D,I\)。在 \(I_1=\{i\in I_0:d_i\le1/2\}\) 上取 \(Q_i\) 最大根 \(\rho_i\) 的非负实单位向量 \(g_i\)，置 \(G_i=g_i\otimes g_i\)，其余部分 \(Z_i=Q_i-\rho_iG_i\)。由 B277.6 的证明，
\[
 |\rho_i-1|\le d_i,\quad \|Z_i\|_2\le d_i,\quad G_iZ_i=0.
\]
定义 \(a_i=\langle g_i,(W-Q_i)g_i\rangle\ge0\)，\(v_i=\|(W-Q_i)g_i\|^2\)。有
\[
 \boxed{\qquad \sum_{I_1}(a_i+v_i)\le CD.\qquad} \tag{O2}
\]
证明只用正性与两次短时迹。由 \(|I_1|=X+O(D)\)，被剔除的 \(I_0\) 内指标数及 \(\sum\|Q_i\|_2^2\) 均为 \(O(D)\)。用互斥性得
\[
 \sum_{I_1}\rho_i^2=F(2s)+O(D)=X+O(D),
 \qquad \sum_{I_1}\rho_i^4\ge 2\sum_{I_1}\rho_i^2-|I_1|\ge X-CD.
\]
核逐点有 \(0\le\sum_{I_1}Q_i^2\le W^2\)，算子序有 \(Q_i^2\succeq \rho_i^2G_i\)。故
\[
 \tfrac1{16}\sum_{i\ne j\in I_1}\operatorname{Tr}G_iG_j
 \le\sum_{i\ne j\in I_1}\operatorname{Tr}Q_i^2Q_j^2
 \le F(4s)-\sum_{I_1}\rho_i^4=O(D).
\]
令 \(S=\sum_{I_1}G_i\)，则 \(\|S\|_2^2=X+O(D)\)，
\[
 \sum_{I_1}(2\rho_i a_i+v_i)=
 \operatorname{Tr} W^2 S-\sum_{I_1}\rho_i^2
 \le \tfrac12(F(4s)+\|S\|_2^2)-\sum_{I_1}\rho_i^2\le CD.
\]
用 \(2\rho_i\ge1\) 即得。这里的 \(\|\cdot\|_2\) 是 HS 范数，\(\|\cdot\|\) 为算子范数或向量范数。

## 2　只在可见弧上读连号

先取 \(r\ge2\) 条连续细弧，\(b=rs,\ q=n-r\)，两端连同中间的片都可见。固定 \(I'\subset I\)，仅在这 \(r\) 条弧上全读到相同的 \(i\in I'\) 才报 \(i\)，其他一律报空。记此报告为 \(A\)。它不会把整号的非空值换成别的非空值。令 \(H(t)=\sum_{\log y_j\ge c/2}y_j^t\)，且 \(\Lambda=\max(1,\max_{i\in I'}\rho_i)\)。在 B277.2 有限格上直接成立
\[
 \boxed{\begin{split}
 F(T)\Pr(A\ne J_F)
 &\le 2|I\setminus I'| + M^2\Lambda^{r-2} H(qs) \\
 &\quad +CD(1+q)^2 M^{q/2}.
 \end{split}} \tag{O3}
\]
若 \(q=0\) 直接用全报告即可。以下取 \(q\ge1\)。

未合并的每一号有真差
\[
 F(T)\Pr(A=i,J_F=\bot)=\operatorname{Tr} Q_i^r W^q-\operatorname{Tr}Q_i^n .
 \tag{O4}
\]
峰头部分的算子界由
\[
 \big\|\textstyle\sum_{I'} Q_i^r\big\|
 \le \Lambda^{r-2}\big\|\textstyle\sum_{I'}Q_i^2\big\|
 \le \Lambda^{r-2} M^2
\]
给出。第一步对每个自伴核在谱上夹住 \(\pm Q_i^r\)，第二步对 \(|u|\) 用逐点核序。体部取 \(W\) 的根 \(x\ge0\)，有
\[
 x^q 1_{x<M^{1/2}}-\rho_i^q
 \le q\rho_i^{q-1}(x-\rho_i)+Cq^2 M^{q/2}(x-\rho_i)^2 .
\]
若 \(x\le M^{1/2}\) 用泰勒余项与 \(\rho_i^n\le e^{1/4}\) 于 \(i\in I\)。若 \(x>M^{1/2}\) 且 \(x<\rho_i\) 仍用同一余项，其余点直接成立。对 \(g_i\) 的谱测度积分并乘 \(\rho_i^r\)，由 O2 得所需误差。余项 \(Z_i^r\) 与 \(Z_i^n\) 的迹范数不超过 \(d_i^r,d_i^n\)，在体部至多乘 \(M^{q/2}\)。最后按 B277.3 支付被主动删去的号。全程的分母都是 \(F(T)\)。

在 A277.9 的峰列上，\(m\to\infty,\ L\ge m,\ n\asymp T\)，\(D=O(1)\)，\(H(T)=X+O(T^2\sqrt X),\ F(T)=2X+O(T)\)。为免格上峰头端点重合，也可直接用该格 \(V=O(1)\) 和相同的二次余项，给 \(|H|\le C m^2\) 和这个 \(H(T)\) 估计。取 \(I'=I\) 且 \(b=O(m)\) 时，\(M^2\Lambda^{r-2}=1+o(1)\)。由 Hölder，
\[
 H(T-b)\le H(T)^{1-b/T}|H|^{b/T}
 \le (1+o(1)) X e^{-cb},
\]
因为 \((b/T)(|cT-L|+\log |H|)=O((1+\log m)/L)\)。O3 末项除以 \(F(T)\) 为 \(O(T^2/\sqrt X)\)。真非空时 \(A\) 必报对，故 \(V_b\ge1-\Pr(A\ne J_F)/\Pr(B=0)\)。这证明 O1。

更一般地，若固定 \(\epsilon>0\)，\(2s\le b\le(1-\epsilon)T\)，先在 \(I\) 中删去 \(d_i>1/(nL)\) 的至多 \(O(n^2L^2D)\) 个号，仍有 \(M^2\Lambda^{r-2}=1+o(1)\)。因 \(H(T-b)\ge e^{c(T-b)}\)，删号与余项皆为 \(o(H(T-b))\)。于是
\[
 R_b^{\rm lab}\le(1+o(1))\frac{H(T-b)}{F(T)}
 \le (1+o(1))\frac12\left(\frac{|H|}{X}\right)^{b/T}.
 \tag{O5}
\]
若预选弧端点不在原网格，向内用最近细片，损失不超过 \(2s\)，\(H(T-b)\) 至多乘 \(e^{2cs}=1+o(1)\)。若可用长度不足两条细弧，O1 中直接恒报空。此时 \(cb=o(1)\)。

## 3　严格正、完全同谱的两端模型

取整数 \(N\to\infty,\ \beta=1/m\)，可取 \(N=2^{4m}\) 满足 \(L\ge m\)，或 \(N=2^{2^{10m}}\) 满足主稿长前缀。对任一每个分量严格正的实单位向量 \(v\in\mathbb R^N\)，令
\[
 U_t=e^{-\beta t}I+(1-e^{-\beta t})v v^*,\quad
 a_t=e^{\beta t}-1,\quad h_t=1+a_t/N,\quad
 z=h_1/h_2,\quad
 W_t=e^{ct}U_t=z^t(I+a_t vv^*),\quad c=\beta+\log z .
\]
\(U_t\) 的首根为一，其余均为 \(e^{-\beta t}\)。每个正时间核元严格正，自伴正定，满足真半群乘法。这里小写 \(h_t\) 只作标量，实际两端标签沿用 B277.2，定义为两端同为状态 \(i\) 时报 \(i\)，否则报空。对全部 \(v\) 有
\[
 F(t)=Nz^t h_t,\quad
 X=N h_1^2/h_2=N-(1-1/N)a_1^2/h_2,\quad
 V=(N-1)z(z-1)^2+e^c(e^c-1)^2=O(\beta^2).
\]
取 \(D_*\asymp X\) 的二幂、\(T=\lfloor D_*m\log X\rfloor/D_*\)，及主稿 \(k,s\)。则 \((c-\beta)T=O(L/N)\)，\(e^{\beta T}/N=1+O(1/N)\)，\(F(T)/X=2+O(L/N)\)，全部峰时标量满足所需精度。各号用 \(P_i=e_i e_i^*\)，\(Q_i=z^s(1+a_s v_i^2)P_i\)，\(R_i\) 同理。于是 \(\sum d_i^2=O(\beta^2)\)，空号核平方同阶，\(D=O(1)\)。

**均匀向量。** 若 \(v_i=N^{-1/2}\)，所有号通过 \(I\) 的门槛。可见弧恰跨 \(r\) 条细弧，\(b=rs\)。记 \(A_0\) 为所见 \(r+1\) 个细片状态全相同，\(p=\Pr(B=1),\ u=\Pr(A_0)\)。按闭圆补弧真权，
\[
 p=h_s^n/h_T,\qquad u=h_s^r h_{T-b}/h_T . \tag{O6}
\]
即使读到弧内全部加细片，给定粗片后，这些补桥在 \(B=1\) 和 \(B=0\) 下相同。对每个 \(i\)，可见粗片全为 \(i\) 时，后验 \(\Pr(B=1\mid\text{可见资料})=p/u\)，非空则必为 \(i\)。其余可见情形后验为零。故对所有随机或确定的预测器，最优值恰为
\[
 \boxed{\qquad R_b^{\rm bit}=R_b^{\rm lab}=\min(p,u-p),
 \qquad V_b=\frac{1-u}{1-p}.\qquad} \tag{O7}
\]
条件 TV 是因为空号条件律在 \(A_0\) 上恰含质量 \((u-p)/(1-p)\) 的非空条件律，余部与之互斥。只给一个网格片也适用，取 \(r=0\) 即可。给定任一 \(\epsilon>0\)，对 \(0\le b\le(1-\epsilon)T\) 一致有
\[
 u-p=\frac{h_s^r}{h_T}(h_{T-b}-h_s^{n-r})
      =(1+o(1))\frac{e^{-cb}}2.
\]
这是因为 \(h_s^{n-r}-1=O(L/N)\)，而 \((e^{\beta(T-b)}-1)/N\gg L/N\)。又 \(p=1/2+o(1)\)，故 \(R_b^{\rm bit}=R_b^{\rm lab}=(1+o(1))e^{-cb}/2\)，\(1-V_b=(1+o(1))e^{-cb}\)。一般开弧向外包到网格端点、向内缩到网格端点，配合可见资料的单调性即可。固定短弧若无内网格片，直接用 O1 及外包下界。此例 \(|H|=1\)，也达到 O5 的系数。

**集中向量。** 取 \(v_1^2=1-\delta\)，\(v_j^2=\delta/(N-1)\ (j>1)\)，\(0<\delta\le1/4\)。仍用完全相同的标签。第一号有 \(d_1\asymp\beta\gg1/k\)，其余号有 \(d_j=O(\beta/N)\)。因此 \(I=\{2,\ldots,N\}\)。看到一张预定细片时，状态一报空，其余状态报自身。真非空必报对，误差为
\[
 \frac{N-1+\delta a_T-(N-1)(1+a_s\delta/(N-1))^n}{N h_T}
 \le \frac{\delta a_T}{N h_T}<\delta.
\]
可任取 \(\delta\downarrow0\)。所以谱和峰高不能给逐模型的正误差下端。

## 4　物理范围

保留 [#277 反查 §2](REDTEAM.md) 的全部量词和三类物理护栏。紧圆群及三色 Maxwell 的通量、纵模与形状取限仍须分别核验，不能用离开正紧形状窗的堆积替代前件。固定形状同比放大的共形有限非平凡热表有有界热秩，积掉物质后的边缘未获纯 Wilson 核假设。固定临界短周期的解禁闭极限不能替代四边同比放大。这里的两个例子只证有限正半群层面的最优性，不构造满足四维换轴、同历史 S1 与上升引理的 Wilson 例。O1–O5 在原稿输入下保留同一格的整步限序。没有把最优预测、条件 TV 或辅助更新的结论换算成物理质量隙。

## 5　复算

从项目根运行 `python3 -I -B math_tools/handoffs/2026-12-15/physical-peakrelay277/check_open.py`。两组实对称严格正三态核分别穷举 6,561 条八步细路径。每第二张片为报告片，弧内还保留所有半步桥。第一组用有理数逐个可见记录核对后验、两种 Bayes 误差及 TV，第二组核对预选片预测的精确误差。小表直接指定保留号，只测路径恒等式。另取 \(N=2^{4m}\)、\(m=8,16,32,64,128\) 核对实际门槛、峰时、\(b\approx0,1,m,2m,T/2\) 的 O6–7。十进制多精度环节非有向舍入证明。
