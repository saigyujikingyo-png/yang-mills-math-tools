# 同一运行跨外盒的裸耦合与高纯度传递

2026 年 12 月 3 日。审计对象为十月构造固定提交 [3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 中的 SU(2) 运行。下文的新估计是从原字段逐步推出的纸面证明。未把这些估计另外编成 Lean 定理。

**结论。** 同层所有物理周期共用格距、粗端校准值与各步预测。真实裸端点还有各自的余项。原估计能把它们包进一个显式公共区间，尚未给出区间直径趋零。另一方面，原校准曲线在真实裸参数上有统一的双向 Lipschitz 界。因此只要在每个目标外盒各自任意细的子列上，裸端点距一枚有界物理长度的好种子所用耦合为 \(o(1)\)，就能把谱界传给原连续相。这个办法保留所有固定外盒的分离词极限，未断言原端点的有限格压力超额也有上界。第 4 节给出直接控制该超额的另一项充分条件。

## 1. 真实端点与允许的子列

令 \(R=\mathrm{fundedRun}\)，\(p\) 标物理周期，\(N\) 标最细层，\(i\le N\) 标同一条历史的内部层。记
\[
 P=P_p,\quad D_0=1,\quad D_{i+1}=r_iD_i,\quad
 L_{N,p}=P_p D_N,\qquad
 B=\bar\beta,\quad X_i=B+c_0\log D_i,\quad c_0=11/(3\pi^2).
\]
\(b_i^{N,p}\) 表示该历史在 \(i\) 的逆耦合。\(b_0^{N,p}=B\)，真正的 Wilson 裸参数为 \(\beta_{N,p}=b_N^{N,p}\)。\(N=0\) 的裸端点对所有 \(p\) 精确重合。选择运行早于任何抽取，核罚参数 1 与 \(B\) 分列。见[运行的选择](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L12-L31)、[同一运行的字段](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L26-L54)、[格长和周期](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L79)、[真实裸端点与律](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L24-L46)、[历史的两端、漂移和共同路径](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L220-L240)。

- 原路径相等的字段只比较 path。实际的校准根按 \((p,N)\) 选取。更强的唯一性也在同一 \(p,N\) 内。共同的周期预算把长度门槛及 \(X_i\) 门槛买在同一套参数上。[校准根](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rods.lean#L51-L80)、[固定周期的唯一性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Stage/Coup.lean#L53-L62)、[共同周期计划](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Integration/CommonPeriodPurchase.lean#L21-L45)
- 实际 \(r_i>102^{J(i+1)^2}\)，\(J(i)\to\infty,\ J(i)\ge4\)。故若 \(M,N\to\infty\) 而 \(D_M/D_N\) 上下均有固定正界，最终必须 \(M=N\)。相邻层的对数比可以趋近 1，物理格距的比却无界。下文只用 \(X_{i+1}-X_i>24\)。[Fits 的预算](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L97-L118)、[同一运行的支撑指数 100](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)、[SU(2) 常数及代入](../../../../scalar/mixed_paired_schedule.md)
- 混合日程的两种抽取分别作用在格距序号和周期序号上，细化只各自复合。最终混合表对每个适用的固定 \(p\) 有全格距极限，随后按选出的周期子列取极限。检验这一张表的配对时，内层可对不同 \(p\) 另取不同的细化子列，外层仍须保留该表的极限。另选任意无界周期列再调用存在性，所得表和相可能改变。[两种序列及复合](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Orders.lean#L20-L42)、[指名运行的完整量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L26-L48)、[公开的两次极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L79-L90)

## 2. 同一层上的共同中心和显式界

从该 \(R\) 的原存在性见证取回 \(T:\mathrm{Campaign}\ R\) 和对应的 Pillars。记 \(\alpha_{Ni}=R.\mathrm{alloy.B.kin.alpha}\ N\ i\)，它不带 \(p\)。令
\[
 \begin{split}
 e_{Ni,p}&=b_i^{N,p}-b_{i+1}^{N,p}-\alpha_{Ni},&
 b_N^\circ&=B-\sum_{i<N}\alpha_{Ni},\\
 M(x)&=\exp((\log\log x)^2),&
 f(x)&=x^{-1/10}/M(x)^2,\qquad G(x)=x f(x).
 \end{split}
\]
原用语中 \(e\) 为 owed，\(v=T.\mathrm{pay}\)。设 \(F_i=\mathrm{fn}(a,i,v)\)。逐层有
\[
 |e_{Ni,p}|\le F_i
 =v\,\mathrm{credit}(G_{\rm gauge},\mathrm{params}_i)
    \frac{(X_i^{-1/2})^{11/5}}{(X_i^{-1/2}M(X_i))^2}
 \le \frac{f(X_i)}{16384}.
 \tag{1}
\]
这里的证明用原 [Campaign.center 和 gains](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Stage/Crests.lean#L20-L36)。对固定周期取 Ops，沿该中心用 [forthB 识别 owed、sparkN 控制活动范数、priorB 望远求和](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Dance.lean#L39-L73)，再用 [termsN 的第二项](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Rate.lean#L78-L80)。由 [Plato.earn](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Motion.lean#L42-L67) 和 [glint](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Amp/Shelf.lean#L16-L20)，\(2v\le1/128\)，且 [credit 可直接取 \(1/64\) 上界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticBridge/VERIFIED_RESET_STEP/Tables.lean#L32-L48)。其余代换见 [fn](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Table/Mirth.lean#L37-L40)、[chores](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sym/Purse.lean#L24-L27)、[δE](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/SCHEDULE/Dues.lean#L62-L64)、[阈值](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L77-L85)和 [budget](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L141-L147)。

有一个可顺手加强的真实尺度下界。\(q=T.\mathrm{width}\) 满足 \(\mathrm{fee}(q/4,1/4)\le1\)，故 \(q\ge32e\)。又 \(q/2\le\mathrm{grand}(B)=B^{1/256}\)，于是
\[
             B\ge(16e)^{256},\qquad \log B>965,\qquad P_p\ge93\,273\,800 .
 \tag{2}
\]
最后一项用 \(\mathrm{sizeT}\) 在第 0 层和向上取整。[fee](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Amp/Head.lean#L13)、[choir](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Rate.lean#L36)、[radiusY](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Motion.lean#L44-L56)、[grand 与宽度坐标](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Table/Atlas.lean#L18-L26)、[sizeT](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L107-L110)

因此同一 N 的所有端点都在
\[
 I_N=[b_N^\circ-\textstyle\sum_{i<N}F_i,\ b_N^\circ+\sum_{i<N}F_i],\qquad
 \boxed{\ \operatorname{diam}I_N\le G(X_N)/147456\ }.                 \tag{3}
\]
确实，\(f\) 递减，\(G'(x)=(.9-4\log\log x/\log x)f(x)\ge(3/4)f(x)\) 在 \(x\ge B\) 上成立。故 \(18 f(X_i)\le G(X_i)-G(X_{i-1})\) 对 \(i\ge1\) 成立，首项 \(18 f(B)\le G(B)\)。求和并乘 \(2/16384\) 即得。也可逐项与同一历史的 drift 上端、[共同预测误差半径](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/COUPLING_RESET/Stability.lean#L51-L52)取最小值再比较两周期。式 (3) 是 \(o((\log D_N)^{9/10})\)，其右端仍随 \(N\) 无界。中心 \(b_N^\circ\) 也未被这些式子识别成 \(X_N\)。

## 3. 校准曲线的统一逆估计及其在连续谱上的用法

**新推论。** 固定 \(N,p\)，在原同一处方的两条成功试验间，令 \(\Delta_i=b'_i-b_i\)。存在与 \(p,N\) 无关的 \(\eta<10^{-60}\)，使
\[
 \Delta_0,\Delta_N\ \text{同号或同为零},\qquad
 (1-\eta)|\Delta_N|\le|\Delta_0|\le e^\eta|\Delta_N| .
 \tag{4}
\]
这个比较只在同一 \(p\) 内进行。

令 \(W_i=X_i^{31/32}\)。以 \(d_i\) 记两个归一耦合坐标 pitch 之差的绝对值，以 \(a_i\) 记两个完成空间内活动向量之差的范数，\(H_i=\max(d_i,a_i)\)。[riseB、dueP 和 hope](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Cannon.lean#L37-L85) 给
\[
 \tfrac{17}{10}W_id_i\le|\Delta_i|\le\tfrac{23}{10}W_id_i .
\]
保留 [ticket](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Rate.lean#L93-L103) 中的**本步输入范数**，用同一 Ops 的 forthB 对齐输出及 [bootD](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Motion.lean#L34-L38) 处理顶层，得
\[
 a_N\le d_N/16,\qquad a_i\le H_{i+1}/16,\qquad
 |\Delta_i-\Delta_{i+1}|\le8F_iH_{i+1}.                            \tag{5}
\]
在这里过早把 \(H_{i+1}\) 换成所有层的最大值会丢掉所需的幂。倒推 \(H_i\le|\Delta_i|/(1.7W_i)\)。顶层已经成立。若 \(i+1\) 成立，令
\[
 \theta_i=\frac{8F_i}{1.7W_{i+1}}
 \le\frac5{17408}\frac{X_i^{-171/160}}{M(X_i)^2},\qquad
 |\Delta_i-\Delta_{i+1}|\le\theta_i|\Delta_{i+1}|.
\]
因 \(\theta_i<1/2\) 且 \(W_i\le W_{i+1}\)，式 (5) 的活动项不超过 \(|\Delta_i|/(1.7 W_i)\)，坐标项也满足此界。倒推完成。用 \(X_i\ge B+24i\) 作积分比较，
\[
 \sum_{i\ge0}\theta_i\le
 \eta:=\frac{5}{17408\,M(B)^2}
 \left(B^{-171/160}+\frac{160}{24\cdot11}B^{-11/160}\right)<10^{-60}.
\]
逐步保号，相乘即得 (4)。这里只用到粗下界 \(\log B>960,\ \log\log B>6\)。极小的是同一周期内曲线的斜率误差，跨周期的截距仍要由 (3) 另计。

**可传给原连续相的条件。** 给定 \(R_*<\infty\)，记
\[
 \mathcal B_N(R_*)=
 \{v>0\mid \exists n\in\mathbb Z,\ 256\le n\le R_*D_N,\
        Z_v(2n;(2n)^3)/Z_v(n;(2n)^3)^2\ge1601/1681\}.
\]
空间固定为 \((2n)^3\)，使用完整 Gauss 投影及全部中心扇区。若在保留目标混合表的某个无界周期子列上，每个固定 \(p\) 都有
\[
 \boxed{\quad\liminf_{N\to\infty}
        \operatorname{dist}(\beta_{N,p},\mathcal B_N(R_*))=0,\quad}
 \tag{6}
\]
则原连续相得到至少 \(.175/R_*\) 的谱下界。这里允许 \(n\) 随 \(N,p\) 改变。若好种子仅在某固定锚周期 \(p_0\) 的耦合上已知，高纯度与两端点接近必须发生在同一列 \(N\) 上。若只知道该锚周期的压力超额有界，还须核实确有命中，任何固定 \(P_0\) 都有平凡上界 \(\log_2P_0\)。

证明如下。

1. 在给定 \(p\) 的内层子列取 \(v_N\in\mathcal B_N(R_*)\) 使 \(|v_N-\beta_{N,p}|\to0\)。[有限校准曲线的存在、解析性和唯一性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Stage/Coup.lean#L53-L62)及 (4) 表明，任一固定正粗参数半径的小弧，其裸参数像都覆盖中心两侧一个不随 \(N\) 缩小的区间。介值定理给同一处方的试验精确到达 \(v_N\)，所需粗端改变量至多 \(e^\eta |v_N-\beta_{N,p}|\to0\)。
2. 在**原运行**上，[Funded.locrian、wild、hasSky](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)与原 Pillars 经 [offers](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Glide/Vac.lean#L65-L74) 和 [clients](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Finale/Program.lean#L84-L113) 给出每个固定 \(p\) 的 Travel。其 [spin 正且与 \(N\) 无关](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Tess/BarsP.lean#L37-L41)。对每个固定有限分离词及紧支撑，另有固定 \(w>0\)，实坐标的粗端为 \(B+\mathrm{spin}\,w\,\mathrm{beamWidth}\,s\)，见 [price_arc 和 physF](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Finale/Real.lean#L74-L81)。上述改变量对应 \(s_N\to0\)。[Spending 与 TargetSpace](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Finale/Atlas.lean#L55-L91) 在严格内盘上给涂抹配对的一致极限，故这些配对仍趋于中心原值。不同测试可取不同 \(w\)，使用同一 film 参数。所需二词、四词及反射读数用同一批实际校准的插入。[真实场的 Based、局域截面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Finale/Real.lean#L36-L54) 给出 [实结构及反射公式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L70-L109) 所用条件。不能直接把中心插入固定后仅替换积分里的 \(\beta\)。
3. 当 \(P_p>2R_*\) 时，在 \(v_N\) 上按[逐轴传播](../seed-envelope/CLOCK.md)到 \(P_pD_N\) 空间边，格点谱隙乘 \(D_N\) 至少为 \(.175/R_*\)。先过各自的内层极限，所需分离四词也回到原值。再沿保留原表的周期子列取极限，[原热圆到支撑相的配对证明](seed2-proof.md)照用。只在第 2 步固定 \(p\) 使用非零解析半径，不需要半径对所有 \(p\) 一致。

一个可检验的替代输入是在 (3) 内取最大网距趋零的裸耦合网，网点全都满足同一 \(R_*\) 的好种子判据。例如网距 \(1/\log X_N\)，含两端的网点数至多 \(2+G(X_N)\log X_N/147456\)，与外盒数无关。这仍须另证网点上的高纯度。

## 4. 直接传递原端点的压力超额

记 \(S_n=-\log p_n,\ U(r)=2\log(1+r)-\log(1+r^2)\)。[原增长式 (1)](../seed-envelope/CLOCK.md) 在 \(n\ge256\) 给
\[
 S_n(b)\le U(1/40)\ \Longrightarrow\
 x_{2n}\ge 2\log40-903/256>\log47
 \ \Longrightarrow\ S_{2n}(b)<U(1/47).
\]
记 \(\delta=U(1/40)-U(1/47)>.0071\)。直接换耦合的一个充分条件为
\[
 144(2n)^4|\log(b'/b)|\le\delta .
 \tag{7}
\]
在任一不退化的普通周期盒，面半迹均值介于 \(I_2(v)/I_1(v)\) 和 1。取该面的一轴作时间，单边电卷积除平凡表示系数后，在 \(k\) 次表示上的本征值为 \(I_{k+1}(v)/I_1(v)\)。各相邻比 \(I_{j+1}/I_j\) 是密度正比于 \(e^{vx}(1-x^2)^{j-1/2}\) 的均值，导数为方差，故这些乘积递增。对所选电面微分，正算子序在夹磁半权、规范压缩、与其余相同步转移相乘取迹后保留。[单边卷积及谱坐标](../odd-seam/PINS.md) 对 \(j=1\)，\(1-x\) 的律是形状 \(3/2\)、率 \(v\) 的 Gamma 律再乘递减权 \((2-y)_+^{1/2}\) 并归一，均值至多 \(3/(2v)\)。于是
\[
 |S'_k(v)|=96k^4|\overline P_k(v)-\overline P_{2k}(v)|
            \le144k^4/v .
\]
积分给 (7)。它仅是直接估计的充分精度，不能据此断言 \(D^{-4}\) 的相对精度必要。

还可保留符号而容许固定的累计损失。令 \(k_j=2^j n,\ 1\le j\le m\)，
\[
 A_j(v)=\mathbf1_{\{U(1/47)<S_{k_j}(v)<U(1/40)\}}\ S'_{k_j}(v).
\]
任一 \(v\) 至多一项活跃，由刚才的倍距增长立即得到。沿 \(b\) 到 \(b'\) 对每个熵作区间截断再微分，若原 \(n\) 在 \(b\) 命中，则
\[
 \int_b^{b'}\sum_{j=1}^{m} A_j(v)\,dv <m\delta
 \quad\Longrightarrow\quad
 \exists j\le m,\ S_{k_j}(b')\le U(1/40).                          \tag{8}
\]
因为各截断在起点均处于下端，若终点全失败，积分恰等于 \(m\delta\)。适用于任一方向。若 \(\int_{I_N}\max_{1\le j\le m}|A_j(v)|\,dv\) 有不随 \(m,N\) 变的上界 \(K\)，固定 \(m>K/\delta\) 即足。结合 (3)，在活跃带上有统一的 \(|S'_k|=O(1/G(X_N))\) 也足够。由此得到实际原端点的好种子物理长至多 \(2^mR_*\)，在充分大外盒上压力超额至多 \(\log_2 R_*+m+6.5\)。原处方尚未给出这个面差积分界。

## 5. 三个容易越过的量词边界

1. 在标量约束层面，取 \(\alpha_{Ni}=-c_0\log r_i\)，令
   \(b_i^{N,p}(s)=B+s+c_0\log D_i+\varepsilon a_p\mathbf1_{i\ge1}\)，\(a_p=p/(1+p)\)。固定小 \(\varepsilon>0\) 只需落在第零步允许的正余差内。所有同周期曲线斜率为 1，固定内部层的细化极限存在，共同首项、粗端、逐步小误差及 (4) 同时成立。跨固定周期的差可为非零常数。这个例子检验标量推理，没有构造满足原非线性递推的另一份 Wilson 运行。
2. 先固定 \(N\) 再沿 \(p\to\infty\) 对 (3) 作紧性和可数对角化，的确能逐 \(N\) 得到共同聚点。把上例的 \(a_p\) 换成 \(\mathbf1_{N\ge p}\)，每个固定 \(N\) 的周期极限偏移为零，每个固定 \(p\) 的细化极限偏移为 \(\varepsilon\)。任意有限个固定周期都可用这个例子测试极限交换。
3. 甚至公开 [JointExistence](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L177-L188) 也不保证任一预先指定的有限锚周期与大周期接近。只改某个 \(p_0\) 的一整行，充分大 \(N\) 取 \(\widetilde\beta_{N,p_0}=\sup_{p\ne p_0}\beta_{N,p}+\sqrt{\log D_N}\)，把这一行的全部插入设为零。统一 running 使上确界有限，改变后仍有同一首项。零插入仍局域、连续、规范不变。该行所有非空涂抹矩极限变成零，空积照旧。每条严格增周期列至多访问它一次，原来全部外层极限及重构结论保持。见[可独立指定的插入和作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L35-L57)、[逐行极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L83-L90)及[公开正则性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L11-L22)。这反驳从公开接口强行推出固定锚比较，未否定指名运行可能有额外的跨周期抵消。

## 附录 A　四词投影的 \(P^{-3}\) 界

这里另以 \(N=PD\) 记原时间圆的格步数。取一条含首尾正物理缓冲、总计 \(r\) 步的带核 \(A_x\)，每个空间轴各施八阶固定物理步长差分。记 \(h=N/2-2r\)，取 \(h\) 留有正物理间隔。若额外 \(am\sim C\log P\) 步已经并入带，必须计入 \(r\)。要求插入总个数、空间支撑直径、涂抹权的总变差有统一上界，实际词点按时空保持固定正分离。时间带允许增长。令 \(x,y,w,w'\) 独立均匀取自同一边长 \(P/32\) 的三轴直积粗网格小盒。其差均属于所投影的平移子群，物理步长取 1 即为精确整格。令 \(z=w-w'\)。
\[
 R_c=\frac{\mathbb E_x A_x\Pi_c T^h A_x^*}{\sqrt{Z_N}},\qquad
 B_{xy}=A_y^*A_x,\qquad Z_N=\operatorname{Tr}T^N .
\]
同时对角化 \(T\) 和该有限平移群，记特征值、字符为 \(\lambda_i,\chi_i\)。精确地
\[
 \sum_c\|R_c\|_{\rm HS}^2
 =\frac1{Z_N}\mathbb E_{x,y}
   \sum_{\chi_i=\chi_l}(\lambda_i\lambda_l)^h |(B_{xy})_{il}|^2.
\]
因各项非负，同字符指示可上放至
\(\left|\mathbb E_w(\chi_i\overline{\chi_l})(w)\right|^2\)，它在同字符时恰为 1。所得上端为
\[
 \frac1{Z_N}\mathbb E_{x,y,z}\operatorname{Tr}
   (T^h U_z B_{xy}^* U_z^{-1} T^h B_{xy}).
\]
没有群阶因子，且 \(2h+4r=N\)。平移后四处空间位置为 \(0,u,z,z+u\)，\(u=x-y\)，各词仍处在原时间圆，带相接一侧靠各自内部缓冲分离。

对各轴 \(a\) 令 \(R_a=\min(|u_a|,|z_a|,|u_a+z_a|)\)，\(R=\max_a R_a\)。轴向跨度至多 \(P/16+O(1)\)。展开其余有限差，只留位置 0 在取得最大值的轴上的八阶差。[原前缀分解](../../../../scalar/thermal_multicluster_rank.md) 给归一四词绝对值至多 \(C(1+R)^{-4}\)。当 \(R=O(1)\) 时直接用[全位置分离矩](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)。每轴 \(u_a,z_a\) 及两者和的最大点质量均为 \(O(P^{-1})\)，后者可用独立卷积。三轴独立，所以
\[
 \Pr(R\le t)\le C(1+t)^3/P^3,\qquad
 \mathbb E(1+R)^{-4}
 \le\frac{4C}{P^3}\int_0^\infty(1+t)^{-2}\,dt .
\]
故 \(\sum_c\|R_c\|_{\rm HS}^2=O(P^{-3})\)。若小盒不取三轴直积，需另证这个三维小球计数。若缓冲只留固定格步，固定物理分离的假设不能直接调用。

## 附录 B　复算

原始固定提交的两份本地副本中，逐字比较了 Gain/Rate、Finale/Program、Stage/Crests 和 RG/History 四个源文件，结果一致。下列有理数检查已运行，分别核对 (2) 的取整、(4) 的保守常数以及 (7) 的余量。用 \(e>8/3,\ e<3\) 即足。

~~~python
from fractions import Fraction as F
z, m = F(1, 3), 18
lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(m))
hi = lo + 2*z**(2*m+1)/((2*m+1)*(1-z*z))
assert 932736 < (256*(1+4*lo))**2 < (256*(1+4*hi))**2 < 932737
assert F(5,17408)*(1+F(160,24*11))*F(3,8)**138 < F(1,10**60)
assert 5*lo + F(6,97) > F(903,256)
r = F(41**2 * 2210, 1601 * 48**2)
assert 2*(r-1)/(r+1) > F(71,10000)
~~~
