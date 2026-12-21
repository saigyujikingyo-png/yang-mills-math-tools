# 第 123 轮独核　原片后验的七方向检验与谱底重数的单次判据

在 [第 107 轮 (3)–(6)](../../2026-12-14/physical-mark107/README.md)、[Z1–Z5](../physical-zero116/README.md) 的无严格有限初值分支上，固定一张带三整数的聚点表 \(G\)。全尾假设为 \(X_nJ_n=O(1)\)，取表列满足每个固定整数 \(d\) 的 \(b_{n_j+d}\to0\)。保留原群、原 Wilson 历史、全 Gauss 正转移谱、共同四体积减法、全部真实平移和相容实表。本文提出以下必要条件。

1. 在普通圆给定起片，求对径片条件密度的平方根。取它随三根平移的全部 Fourier 分量，保留三分平移下非平凡者。按保留的总平方范数重抽起片。此时全部分量的归一外积直和，在平方根的 Hilbert–Schmidt 距离下，可用 \(O_\eta(r^{-6}\log^3(2/r))\) 个半径 \(r\) 的球装下 \(1-\eta\) 质量。任意七项 DG8 型有界测量的联合极限全奇异。特别地，27 张三分缝给出的 13 个逆元配对份额，任取七个都受此限。
2. 对固定维读数另有无对数损失的 Rényi 熵界。若一步代价有界且七个方向上的原链微分保持非退化，则一组有符号的真实缝合 Wilson 作用响应必须无界。归一标记半热核一、二阶导数都受控时，整张后验算子的第七个微分奇异值依重抽律趋零。没有假定先给出局部低能坐标。
3. 在 [第 122 轮](../physical-quant122/README.md) 的 \(\gamma=g\) 情形，取一个 \(b_h=g\) 的完整整数行 \((1,h)\)。若底部累积量有平方根上端且读数的一步代价为 \(O(1/t)\)，先放开纵长，投影后正两片律给读数差至多 \(2r\) 的事件至少 \(cr\) 质量，适用于 \(C/\sqrt t\le r\le1/2\)。仅知 CB6 也能沿同一列低温时刻取此下端。
4. **单次判据。** DG64、DG68 把平方根上端、最低根 \(O(L^{-2})\) 定位、临界窗常数重数和有界一次修正合并成同一个谱条件。只取 \(L=K2^j\)，每个长度测试一次热秩。DG69 用原热核的线性组合及单个实读数给出充分条件。若已有平方根上端却仍有无界堆积，则 DG70、DG73 迫使某列长度上这些重数在 \(L^{-2}\) 窗内进一步集中，且逐份计数与 \(L^2\) 时刻热秩只差有界量。这条必要条件无需额外动力学假设。

原四维 Wilson 的全尾条件及这里提出的各项动力学条件均待验证。§9 区分各类对照，§10 给出最强的谱判据与临界窗结论，§11 列有限复算。

## 1　先在实际格取片，再按有限分母核算谱

固定物理空间 \(S=(L,Y,Z)\) 和圆周 \(t>0\)。用 [第 121 轮 S1–S2](../physical-seam121/README.md) 的实际格表示。原片底测度为积 Haar \(dx\)，步长 \(\Delta\)，\(K_\Delta\) 逐元非负、自伴、正半定，顶值归一成一，\(K_s=K_\Delta^{s/\Delta}\) 在整数步使用，零谱的能量约定为 \(+\infty\)。原迹归一有共同因子 \(e^{a_0s}\)，在取表时 \(a_0\to0\)。半时取整数步。有限个所需的辅助时长可以用同格的邻近整数步，按正热迹单调夹逼。实边和有理平移按原实表相容实现。

记 \(\Lambda\) 为该格完整空间平移群，\(U_\tau\) 为其酉作用，\(P_\chi\) 为 Fourier 投影。\(H_q\subset\Lambda\) 表示每根空间边只取 \(q\) 等分平移的子群，要求该格兼容这些分母。用 \(P_{a,q}\) 表示限制到 \(H_q\) 后的特征 \(a\in(\mathbb Z/q)^3\) 的投影。置
\[
 M=I-\frac1{27}\sum_{\tau\in H_3}U_\tau,\quad
 B=M K_{t/2},\quad
 Z_M(s)=\operatorname{Tr}M K_s,\quad Z_*=Z_M(t).
 \tag{DG1}
\]
这里和下文都在同一套格及同一裸参数上用投影。\(a\bmod 3\ne0\) 指至少一个分量非零。令 \(Z_v^G(s)\) 是 \(G\) 中联合整数为 \(v\ne0\) 的正热和。对每个**固定** \(3\mid q\)，只读 \(a\bmod3\ne0\) 的行。将有限组实缝的极限作离散 Fourier 反演，得
\[
 Z_{a,q}(s):=\operatorname{Tr}P_{a,q}K_s
       \ \longrightarrow\ \sum_{v\equiv a\ (q)} Z_v^G(s).
 \tag{DG2}
\]
共同减法后的常数、全零标记和 Z3 体积项都消掉。右端并不识别原格的单个 \(\chi\)。式中及以下固定前缀开限，均指先按原次序在所需有限物理前缀上加细、扩盒，再取上述物理层列。也可以在兼容格列上逐份逼近这些前缀。涉及所有精度时可只用 \(q=3\cdot 2^j\)，每个固定的 \(j\) 最终兼容且具有 DG2。单在某个全程只兼容三分的格列上若无更细投影的接口，下文不从它推出同样结论。

由 [J3–J6](../../2026-12-14/physical-drift109/JOINT.md) 和 [K42](../physical-cone110/EUCLIDEAN.md)，每个固定 \(v\ne0\) 都有正热和。每行 \(1\le E\le R\) 的份数至多 \(C R^3\)，常数对 \(v\) 一致。低于一的非零标记合计有限，由非零标记热和有界或 Z2 得到。用 \(E\ge |2\pi v/S|\) 留半个时间，得到
\[
 Z_v^G(s)\le C(1+s^{-3})e^{-c s|v|},\qquad
 \sum_{v\equiv a\ (q)} Z_v^G(1/R)\le C R^3
       \quad(q\ge R\ge1,\ a\bmod3\ne0).
 \tag{DG3}
\]
末式按间距 \(q\) 对指数尾求和。于是 \(Z_*\asymp_{S,t}1\)，而且对每个固定 \(q,R\) 如上，在够晚的原格上
\[
 \#\{w\le R\text{ 属于 }P_{a,q}\}
      \le e Z_{a,q}(1/R)\le C R^3,\qquad
 \frac{Z_{a,q}(t)}{Z_*}\le C_t e^{-c_t |a|_q}.
 \tag{DG4}
\]
\(w\) 从 \(K_\Delta\) 的本征值 \(e^{-\Delta w}\) 读出，\(|a|_q\) 取最短代表长度。若 \(1/R\) 不是整数步，取下方的步数。常数可以对 \(q,R\) 统一，格何时够晚允许依赖所有已固定量。以下只在选定精度、所需有限 \(R\) 及足够大而固定的 \(q\) 后使用 DG4。总计数的六次方上端若不保留联合整数，会把后面的维数上端放宽到十二。

## 2　同一普通圆给出的全部后验

记 \(f(x)=B(x,\cdot)\)，在终片 Hilbert 空间作实际 \(\Lambda\) 的正交分解 \(f(x)=\bigoplus_\chi f_\chi(x)\)，仅列限制到 \(H_3\) 非平凡者。起、终片特征互为逆，以下分量按起片特征编号。写
\[
 a(x)=\|f(x)\|^2=(MK_t)(x,x),\quad b(x)=\sqrt{a(x)},\quad
 \mu(dx)=a(x)\,dx/Z_*,\qquad
 {\cal D}_x=\bigoplus_\chi\frac{|f_\chi(x)\rangle\langle f_\chi(x)|}{a(x)},
 \quad G_x=\sqrt{{\cal D}_x}.
 \tag{DG5}
\]
\(a=0\) 时任选固定的不变取值，所有带 \(f\) 的式子在那里取零。\({\cal D}_x\) 为正、迹一，\(G_x\) 为 Hilbert–Schmidt 单位向量。起片平移只改各分量相位，因此两者在完整 \(\Lambda\) 下都不变。它们亦规变不变。

普通圆起片律 \(\pi\) 和给定起片时的对径片密度 \(p_x\) 满足
\[
 \pi(dx)=\frac{K_t(x,x)}{\operatorname{Tr} K_t}\,dx,\qquad
 \sqrt{p_x(y)}=\frac{K_{t/2}(x,y)}{\sqrt{K_t(x,x)}},\qquad
 r_0(x)=\|M\sqrt{p_x}\|^2,\qquad
 \mu=\frac{r_0\pi}{E_\pi r_0},\quad E_\pi r_0=\frac{Z_*}{\operatorname{Tr}K_t}.
 \tag{DG6}
\]
这里 \(M\) 作用在终片。于 \(X_n\to\infty\) 时 \(E_\pi r_0\asymp X_n^{-1}\)。DG5 的外积可直接对 \(\sqrt{p_x}\) 做并改用 \(r_0\) 归一。只要求 27 次三分平移时，取 \((\mathbb Z/3)^3\setminus\{0\}\) 的 13 个逆元对代表 \(\alpha\)。对 \(r_0>0\) 置
\[
 p_{\pm\alpha}(x)=
 \frac{\|P_{\alpha,3}\sqrt{p_x}\|^2+\|P_{-\alpha,3}\sqrt{p_x}\|^2}{r_0(x)},
 \quad
 \frac{\|\sqrt{p_x}-U_{\tau/3}\sqrt{p_x}\|^2}{r_0(x)}
   =2\sum_{\pm\alpha}(1-\cos(2\pi\alpha\cdot\tau/3))p_{\pm\alpha}(x).
 \tag{DG7}
\]
故这些份额可由平移亲和度反演。每份都是 \({\cal D}_x\) 的投影迹。对任意终片有界自伴算子 \(O\)，只用它的对角块即可，并有
\[
 | \operatorname{Tr}O({\cal D}_x-{\cal D}_y)|
 \le\|O\|\|{\cal D}_x-{\cal D}_y\|_1
 \le2\|O\|\,\|G_x-G_y\|_2 .
 \tag{DG8}
\]
这里下标一、二为迹范数与 Hilbert–Schmidt 范数。终片测量可以随格改变。以下凡称固定维数，均允许测量随格改变但范数统一有界。


## 3　整张后验算子的覆盖数

以下范数按原片 \(dx\) 积分，向量值函数也用
\(\mathcal E_\Delta(u)=\langle u,(I-K_\Delta)u\rangle\)。
逐元非负给 \(\mathcal E_\Delta(\|u(\cdot)\|)\le\mathcal E_\Delta(u)\)。记 \(\bar E_t\) 为 \(M\) 行按正热权的平均能量。因 \(w e^{-tw}\le C_t e^{-tw/2}\)，
\[
 \mathcal E_\Delta(f)
 =\sum_{M}(1-e^{-\Delta w}) e^{-tw}
 \le\Delta Z_*\bar E_t,\qquad
 \bar E_t\le C_t Z_M(t/2)/Z_*\le C'_t.
 \tag{DG9}
\]
令 \(u_x=f(x)/b(x)\)。对 \(a(x)a(y)>0\)，写 \(d_\chi(x)=\|f_\chi(x)\|/b(x)\)，\(c_\chi\) 是 \(f_\chi(x),f_\chi(y)\) 两个单位方向的复内积，任一为零则取零。于是
\[
 z_{xy}=\langle G_x,G_y\rangle_2=\sum_\chi d_\chi(x)d_\chi(y)|c_\chi|^2
       \in[0,1],\qquad
 1-z_{xy}\le 2(1-\Re\langle u_x,u_y\rangle).
 \tag{DG10}
\]
用到 \(1-|c|^2\le2(1-\Re c)\) 和 \(\sum d_\chi(x)d_\chi(y)\le1\)。把 \(G_x\) 当作实 Hilbert 空间的向量，对 \(k\ge1\) 取
\[
 \begin{aligned}
 \Phi_k(x)&= f(x)\otimes G_x^{\otimes k},\\
 \mathcal E_\Delta(\Phi_k)&\le
    \mathcal E_\Delta(f)+2k(\mathcal E_\Delta(f)-\mathcal E_\Delta(b))
    \le(2k+1)\mathcal E_\Delta(f),\\
 \|P_{a,q}\Phi_k\|^2&=Z_{a,q}(t)\quad (a\bmod3\ne0).
 \end{aligned}
 \tag{DG11}
\]
第二行由能量差的积分核
\(K_\Delta(x,y)b(x)b(y)\Re\langle u_x,u_y\rangle(1-z_{xy}^k)\)
和 DG10 得到。最后一行用 \(G_x\) 在起片平移下逐点不变，故投影可穿过整组张量因子。其余行严格为零。这里保留了每个细分母行的原热质量。

给定 \(0<\eta,r<1/2\)。先固定 \(k\)，取
\(R=C_t(k+1)/\eta\)，\(A=C_t\log(2/\eta)\)，再取兼容 \(q\ge R+2A\)。舍去 \(|a|_q>A\) 的行，DG4 控制舍去的平方范数。保留行只取 \(w\le R\)，其余用 \(1-e^{-\Delta w}\ge\Delta R/2\) 和 DG11 控制。取常数够大，得到起片有限秩正交投影 \(P\) 满足
\[
 \|(I-P)\Phi_k\|^2\le\eta Z_*/4,\qquad
 \operatorname{rank}P\le D=C_t\,\eta^{-3}\log^3(2/\eta)(k+1)^3 .
 \tag{DG12}
\]
\(I-P\) 在此只作用于起片。将 \(P\Phi_k\) 用该投影空间的一组基展开，所得至多 \(D\) 个向量在**值域**中张成的投影记为 \(\Pi\)。那么 \(\|(I-\Pi)\Phi_k\|^2\le\eta Z_*/4\)。由 Markov 不等式，除 \(\mu\) 质量至多 \(\eta\) 外，
\[
 \|\Pi(u_x\otimes G_x^{\otimes k})\|^2\ge 3/4 .
 \tag{DG13}
\]

在这个好集上若 \(\|G_x-G_y\|_2\ge r\)，相应单位张量内积的模至多 \((1-r^2/2)^k\)。取
\(k=\lceil C_t r^{-2}\log(C_t/(\eta r))\rceil\)，使此上端至多 \(1/(8\lceil D\rceil)\)。若能选取 \(2\lceil D\rceil\) 个两两如此分离的点，其单位张量 Gram 矩阵算子范数至多 \(5/4\)。经 \(\Pi\) 的投影平方和至多 \(5D/4\)，与 DG13 矛盾。依次补点即得
\[
 \boxed{\quad
  \mu\big\{x:G_x\in\textstyle\bigcup_{i=1}^N \overline B_i(r)\big\}
      \ge1-\eta,\qquad
 N\le C_t\,\eta^{-3}\log^3(2/\eta)\ r^{-6}\log^3(C_t/(\eta r)).
 \quad}
 \tag{DG14}
\]
常数还可依赖 \(G,S\)。覆盖球可在该格的值域中选，故无须假定不同格的终片 Hilbert 空间已相互识别。

若把 \(G_x\) 由统一 Lipschitz 映射送入一固定紧度量空间，对推前律取任一弱极限，DG14 仍成立，半径乘 Lipschitz 常数即可。证明对每一固定 \(\eta,r\) 提取有限多个球心，再对略扩张闭球用弱收敛，最后缩回。取 \(r_j=2^{-j},\ \eta_j=(j+1)^{-2}\)。极限律几乎处处最终落在这些覆盖上，故有可数个紧集承载全质量，每个紧集的上盒维数至多六。确实可对每个起始指标取其后全部覆盖闭集的交。特别地 DG8 的任意七项或更多项读数在欧氏空间中的弱极限均与 Lebesgue 测度互奇异。结论同时控制按特征求和的概率和有界算子读数，不需要从标记中预先猜出某七个低能态。

## 4　固定维读数的盒数与一步动力学

取有界的 \(F(x)\in[-1,1]^d\)，在全部起片平移下不变。定义
\[
 {\cal J}_t(F)=\frac{1}{\Delta Z_*}
 \iint K_\Delta(x,y)b(x)b(y)|F(x)-F(y)|^2\,dx\,dy,\qquad
 e_\Delta(b)=\frac{\mathcal E_\Delta(b)}{\Delta Z_*}.
 \tag{DG15}
\]
若 \(F\) 对 \(G_x\) 的 Lipschitz 常数为 \(D_F\)，由 DG10 得
\[
 {\cal J}_t(F)\le 4D_F^2
 \left(\frac{\mathcal E_\Delta(f)}{\Delta Z_*}-e_\Delta(b)\right)
 \le4D_F^2(\bar E_t-e_\Delta(b)).
 \tag{DG16}
\]
一般报告可以直接检验 DG15。固定维数下存在更强的精确幂次。用边长 \(r\in(0,1)\) 的半开方盒分割，\(p_j=\mu\{F\in Q_j\}\)。对 \(3/4<\alpha<1\)，够晚的原格上
\[
 \boxed{\quad
 \left(\sum_jp_j^\alpha\right)^{1/(1-\alpha)}
       \le C_{t,d,\alpha}\big(1+r^{-2}{\cal J}_t(F)\big)^3 .
 \quad}
 \tag{DG17}
\]
因此对 DG8 的固定组读数，Rényi 熵至多 \(6\log(1/r)+C\)。同一式适用于 Shannon 熵。以下证明直接使用原场的矩阵核。

在方盒上取 \(h_j(z)=(1-4\operatorname{dist}_\infty(z,Q_j)/r)_+\)，\(g_j=h_j/(\sum_i h_i^2)^{1/2}\)，只需取与读数范围相交的盒。每点至多 \(2^d\) 项非零，\(\sum g_j^2=1\)，自己盒上 \(g_j^2\ge2^{-d}\)，按各指标奇偶着 \(2^d\) 色后同色支撑不交。两点的 \(g\) 向量平方距离至多 \(C_d r^{-2}|z-z'|^2\)。用 \(G_j\) 表示乘子 \(g_j(F(x))\)，置
\[
 \mathcal B=\frac{1}{Z_*}\sum_jG_j M K_t G_j,\qquad
 \mathcal B\ge0,\quad \operatorname{Tr}\mathcal B=1,\qquad
 \operatorname{Tr}\frac{I-K_\Delta}{\Delta}\mathcal B
       \le \bar E_t+C_d r^{-2}{\cal J}_t(F).
 \tag{DG18}
\]
末式将 \(\sum_j\mathcal E_\Delta(G_jf)-\mathcal E_\Delta(f)\) 展开，积分中出现 \(\Re\langle f(x),f(y)\rangle\) 乘以 \(1-\sum_jg_j(F(x))g_j(F(y))\)，用 \(b(x)b(y)\) 及平方距离的一半估计。

所有 \(G_j\) 保持各 \(P_{a,q}\) 行。写 \(p_{ja}=\operatorname{Tr}(G_j P_{a,q}K_tG_j)/Z_*\)，\(w_a=\sum_jp_{ja}=Z_{a,q}(t)/Z_*\)，\(p_j\le2^d\sum_a p_{ja}\)。此处及下面均只计 \(a\bmod3\ne0\)。对每一行每一颜色，按 \(p_{ja}\) 递减排序。该色各项正算子的值域支撑互不相交。按迹归一后每项都小于等于对应支撑的正交投影。故取排序前 \(l\) 个非零项各自归一后相加，得到迹 \(l\)、算子范数至多一的正算子。它对 \((I-K_\Delta)/\Delta\) 的迹至少是该行首 \(l\) 个最小本征值的和。用相邻 \(p_{ja}\) 的非负差求和，再把各色合并排序，有
\[
 \sum_a\sum_j p_{(j)a}\,
    \frac{1-e^{-\Delta E^a_{\lceil j/2^d\rceil}}}{\Delta}
 \le \operatorname{Tr}\frac{I-K_\Delta}{\Delta}\mathcal B.
 \tag{DG19}
\]
\(p_{(j)a}\) 为同行全部盒合并降序，\(E^a_j\) 是该行能量升序。合并时每个权值能使用的低位按颜色至多各一次，因而把最大权值配给最小能量且每位可用 \(2^d\) 次给下端。

固定 \(r,d\) 后只有 \(n=O_d(r^{-d})\) 个盒。用 DG4 在 \(1\le R\le 2+n^{1/3}\) 的整数点，先固定大于所有这些点的 \(q\)。对全部 \(j\le n\)，
\[
 1+\frac{1-e^{-\Delta E^a_{\lceil j/2^d\rceil}}}{\Delta}
        \ge c_d j^{1/3}.
\]
确实对较大 \(j\) 可取 \(R=\lfloor c_d j^{1/3}\rfloor\) 使计数严格少于 \(\lceil j/2^d\rceil\)。\(\Delta\) 足够小即可。令 \(A_a=\sum_j j^{1/3}p_{(j)a}\)，得
\[
 \sum_a A_a\le C_d(1+\bar E_t+r^{-2}{\cal J}_t(F)),\qquad
 \sum_jp_{ja}^\alpha\le C_\alpha w_a^{4\alpha-3} A_a^{3(1-\alpha)} .
 \tag{DG20}
\]
第二式在 \(w_a>0\) 时以 \(J=(A_a/w_a)^3\) 分开。前段上端 \(J^{1-\alpha}w_a^\alpha\)，后段用 Hölder 得
\(A_a^\alpha(\sum_{j>J}j^{-\alpha/[3(1-\alpha)]})^{1-\alpha}\)。
指数可求和恰需 \(\alpha>3/4\)。最后把 \(p_j\le2^d\sum_a p_{ja}\) 代入，利用次可加性和
\[
 \sum_a w_a^{4\alpha-3} A_a^{3(1-\alpha)}
 \le \left(\sum_a w_a^{(4\alpha-3)/(3\alpha-2)}\right)^{3\alpha-2}
       \left(\sum_a A_a\right)^{3(1-\alpha)} .
 \tag{DG21}
\]
第一项由 DG4 统一有界。这样证明 DG17，不涉及原格全体高频的预设热尾。

若 \({\cal J}_t(F)\le C\)，对每个 \(\eta>0\) 取最多 \(C_{t,d,\eta} r^{-6}\) 个盒就能覆盖 \(1-\eta\) 质量。事实上若 DG17 的左端为 \(N\)，概率低于 \(\eta^{1/(1-\alpha)}/N\) 的盒总质量至多 \(\eta\)。这也给出了从有限维读数验证或否定结论的直接办法。


## 5　原链的七方向微分

以下取 \(d=7\)。先设报告 \(F\) 为光滑的七维函数，或仅在 \(a>0\) 光滑且下面分部积分的截断误差消失。取原片 \(SU(2)\) 空间链上的七个光滑实向量场 \(V_i\)，可为随格选取的左不变链导数或其光滑组合。向量场本身无需保持平移。令
\[
 J_{ij}=V_i F_j,\qquad
 w=\frac{(\det J)^2}{1+(\det J)^2},\qquad
 Y_l=\sum_i\frac{(\det J)(\operatorname{adj}J)_{li}}{1+(\det J)^2}V_i,
 \qquad Y_l F_j=w\delta_{lj}.
 \tag{DG22}
\]
也可以取 \(w=\theta(J)\)，\(0\le\theta\le1\) 光滑、紧支撑在可逆矩阵内，此时 \(Y_l=\sum_i(\theta J^{-1})_{li}V_i\)，系数延拓为零。记
\[
 Q=\frac1{Z_*}\sum_{l=1}^7\|\operatorname{div}_{dx}(aY_l)\|_1,\qquad
 \nu=F_\#(w\mu)\le F_\#\mu .
 \tag{DG23}
\]
分部积分得 \(\sum_l\|\partial_l\nu\|_{\rm TV}\le Q\)，这里取导数的总变差质量。在 \(E_\mu w\ge c>0,\ {\cal J}_t(F)\le C\) 的格上，对任意充分小的固定 \(r\)，前缀取够晚后
\[
                         Q\ge c' r^{-1/7}.
 \tag{DG24}
\]
确实由 DG17 取至多 \(C_c r^{-6}\) 个盒的并 \(A\)，有 \(\nu(A)\ge3c/4\)，其七维 Lebesgue 体积至多 \(C_c r\)。令 \(\rho_h\) 为非负单位质量光滑磨光核，尺度 \(h\)。平移沿坐标逐次积分给
\(\|\nu-\rho_h*\nu\|_{\rm TV}\le C h Q\)
（先对再磨光的测度证明，再对连续测试取限）。同时 \(\|\rho_h*\nu\|_\infty\le C h^{-7}\)。取 \(h=C'_c r^{1/7}\) 即得 DG24。这是先固定精度再来的下端，没有指定 \(r\) 与裸格距的关系。

**真实缝权。** 令 \({\cal U}\) 为完整原格链变量，\({\cal U}_0=x\) 为所留空间片。对 \(\tau\in H_3\)，取时间缝移 \(\tau\) 的 Wilson 作用 \(S_\tau\)，记 \(c_\tau=\mathbf1_{\tau=0}-1/27\)。取任意在该缝链坐标上光滑、且限制到片坐标为 \(Y_l(x)\) 的向量场 \(\widetilde Y_{\tau,l}\)。选时间切口及核的方向使截面边缘是 \(K_t(x,U_\tau x)\) 乘共同因子，反向同时置换 \(\tau,-\tau\) 也给同一公式。对每个光滑测试 \(\varphi\)，
\[
 \frac1{Z_*}\int\varphi(x)\operatorname{div}_{dx}(aY_l)\,dx
 =
 \frac{\displaystyle\sum_{\tau}c_\tau
       \int\varphi({\cal U}_0)
        [\operatorname{div}\widetilde Y_{\tau,l}
                 -\widetilde Y_{\tau,l}S_\tau]e^{-S_\tau}\,d{\cal U}}
      {\displaystyle\sum_\tau c_\tau\int e^{-S_\tau}\,d{\cal U}} .
 \tag{DG25}
\]
将两端分别分部积分到 \(-Y_l\varphi\) 即得，包含整个缝上的时间链积分和共同归一。若使用截断，右端也按同一截断求极限。对每个 \(l\) 以 \(|\varphi|\le1\) 取上确界，再求和就是 DG23。特别要保留求和中的符号。各扭迹分别取绝对值所得的粗上端可以很大，不能单凭它验证 DG24。

**整张后验的微分。** 定义片上的反对称一阶算子
\(D_i=V_i+\frac12\operatorname{div}_{dx} V_i\)，作用于 \(B\) 的起片。若沿兼容列有
\[
 \frac{\sum_i\|D_i B\|_2+\sum_{i,j}\|D_iD_j B\|_2}{\sqrt{Z_*}}\le C ,
 \tag{DG26}
\]
其中算子核取 Hilbert–Schmidt 范数，则
\[
 \boxed{\quad
 \inf_{|u|=1,\ u\in\mathbb R^7}
 \Big\|\sum_i u_i V_i{\cal D}_x\Big\|_1
             \ \xrightarrow[\mu]{\rm prob.}\ 0 .
 \quad}
 \tag{DG27}
\]
这还给迹范数换成 Hilbert–Schmidt 范数的版本。因而若原片七个方向能分开后验的一阶响应，DG26 所述的标记导数必有失控者。

证明先取七个范数至多一的自伴测量 \(O_j\)，\(F_j=\operatorname{Tr}O_j{\cal D}_x\)。令 \(H_i=D_i f\)，\(H_{il}=D_iD_l f\)，在 \(a>0\) 有
\[
 \begin{aligned}
 V_i F_j&=2\Re\langle (O_j-F_j)u_x,H_i/b\rangle,\\
 |V_i V_l F_j|&\le C\big(\|H_{il}\|/b+\|H_i\|\|H_l\|/b^2\big),\\
 \operatorname{div}(aV_i)&=2\Re\langle f,H_i\rangle.
 \end{aligned}
 \tag{DG28}
\]
取 \(O_j\) 的对角块。商求导时 \(D_i\) 的零阶项相消，同样有 \(V_i(H_l/b)=H_{il}/b-(H_l/b)\Re\langle u_x,H_i/b\rangle\)。DG26 和 Cauchy–Schwarz 给 \(J\) 的 \(L^2(\mu)\) 上端、\(V_iJ\) 的 \(L^1(\mu)\) 上端和 \(\|\operatorname{div}(aV_i)\|_1/Z_*\) 的上端。故对每个固定光滑紧支撑 \(\theta\)，DG23 的 \(Q\) 有统一上端。分部积分可先乘 \(a/(a+\epsilon)\)。在每个固定格上产生的加项以 \(C_\theta\sum_i |V_i a|\) 支配且逐点趋零。因而 DG24 迫使 \(E_\mu\theta(J)\to0\)。由 \(J\) 的二次矩上端先截矩阵范数，再取 \(\theta\) 在最小奇异值至少固定正数的紧集上为一，得
\[
                 \sigma_{\min}\big((V_i F_j)\big)\to0
                        \quad\text{依 }\mu\text{ 概率}.
 \tag{DG29}
\]
此结论对随格选取的七个有界测量同样适用。

最后取终片投影 \(P_R\) 为 \(M\) 内 \(w\le R\) 的部分，按实核同一谱在终片实现。它与所有平移对易，且对固定 \(R\)，秩由 \(e Z_M(1/R)\) 统一控制。令 \(T_R=I-P_R\)。由反对称性和热尾，
\[
 \|B T_R\|_2^2/Z_*\le C_t e^{-tR/2},\qquad
 \|D_iB T_R\|_2^2\le \|B T_R\|_2\,\|D_i^2 B\|_2 .
 \tag{DG30}
\]
在行外积及其导数中插入 \(P_R\)，差的每项至少有一侧带 \(T_R\)。对角分块可视为平移共轭平均，在迹范数下收缩。由 DG28 的同一商法，积分误差
\[
 E_\mu\|V_i{\cal D}_x-P_R(V_i{\cal D}_x)P_R\|_1
 \le C\left(\frac{\|D_i B T_R\|_2}{\sqrt{Z_*}}
       +\frac{\|H_i\|_2\|B T_R\|_2}{Z_*}\right)=o_R(1).
 \tag{DG31}
\]
若 DG27 失败，先固定大 \(R\)，压缩后的七方向在固定正质量上仍有统一正下端。在秩有界的自伴矩阵空间中，迹范数与 Hilbert–Schmidt 范数等价。取 Hilbert–Schmidt 正交基作测量，每项算子范数至多一。再以 DG26、DG28 截去各方向迹范数过大的小质量。由 Gram 行列式的 Cauchy–Binet 展开，剩下的每一点存在一个七列子式有统一正下端。列数有统一上端，故每格可选一组固定七列在统一正质量上有此下端，且矩阵范数有界。这与 DG29 矛盾，证毕。


## 6　按完整联合整数检验低温的两片运动

### 6.1　正的两片律与热秩

固定 [ZE1–ZE3](../physical-zedge116/README.md)、[CB1–CB7、CB21–CB22](../physical-checkboost117/README.md) 的 \(Y,Z>0,\ \omega\ne0\)。先给适用于任一联合标记 \(v=(1,h)\) 的原格不等式。把 DG1、DG5、DG9、DG15 中的 \(M\) 换成
\[
 P=P_{v\bmod q,q},\quad Z_P(t)=\operatorname{Tr}P K_t,\quad
 C_t(x,y)=(P K_t)(x,y),\quad
 d\lambda_t(x,y)=\frac{|C_t(x,y)|^2}{Z_P(2t)}\,dx\,dy.
 \tag{DG32}
\]
此处 \(C_t\) 专指核。允许复特征。依然取 \(B=P K_{t/2}\)、\(b^2(x)=C_t(x,x)\)、\(Z_*=Z_P(t)\)。\(\lambda_t\) 是概率，两个边缘都是时长 \(2t\) 的 \(\mu\)。普通圆 \(2t\) 的对径片联合密度是 \(K_t(x,y)^2/\operatorname{Tr}K_{2t}\)，按 \(|C_t/K_t|^2\) 重抽即可得到 DG32。Wilson 有限格核严格正。此处用模方所生的正律，不能把特征加权的复缝本身作为概率。

令 \(F\) 是平移不变的实 \(d\) 维报告，允许随 \(t,L,q\) 和格改变，允许无界，要求 \({\cal J}_t(F)\) 有限。记
\(p_t(r)=\lambda_t\{|F(x)-F(y)|_\infty\le 2r\}\)，\(r>0\)。
对 \(s\) 为正整数步，有
\[
 \boxed{\quad
 p_t(r)\ \ge\
 \frac{Z_P(t)^2}{Z_P(2t)Z_P(2s)}
 \left[1-\Delta\big(\bar E_t+C r^{-2}{\cal J}_t(F)\big)\right]_+^{2s/\Delta}.
 \quad}
 \tag{DG33}
\]
可取 \(C=\pi^2/8\)，与 \(d\) 无关。这一步没有应用 DG17。

取 \(h(z)=\prod_{j=1}^d\cos(\pi z_j/2)\mathbf1_{|z_j|\le1}\)，其中指示函数逐因子取乘积。它在 \(L^2(\mathbb R^d)\) 范数为一，梯度的 Gram 矩阵为 \((\pi^2/4)I\)。给 \(x\) 配向量 \(H_x=h(\cdot-F(x)/r)\)，则
\[
 \langle H_x,H_y\rangle=0\ \ (|F(x)-F(y)|_\infty>2r),
 \qquad 1-\langle H_x,H_y\rangle\le\frac{\pi^2}{8r^2}|F(x)-F(y)|^2 .
 \tag{DG34}
\]
用 \(f(x)\otimes H_x\) 的 Gram 核除以 \(Z_P(t)\) 得正迹一算子 \(\mathcal B_F\)，核为 \(C_t(x,y)\langle H_x,H_y\rangle/Z_P(t)\)，取行 Gram 时第一项不作共轭。它的值域仍在 \(P\) 中。与 DG18 一样有
\[
 \operatorname{Tr}\frac{I-K_\Delta}{\Delta}\mathcal B_F
      \le\bar E_t+C r^{-2}{\cal J}_t(F),\qquad
 \operatorname{Tr}\mathcal B_F^2\le\frac{Z_P(2t)}{Z_P(t)^2}p_t(r).
 \tag{DG35}
\]
把 \(\mathcal B_F\) 的对角质量放在 \(K_\Delta\) 的谱上，对 \(u^{s/\Delta}\) 用 Jensen 下端，再用
\(\operatorname{Tr}(K_s\mathcal B_F)\le\sqrt{Z_P(2s)\operatorname{Tr}\mathcal B_F^2}\)，即得 DG33。

**下文的限序。** 固定 \(L,t,s,r,q\)，先按 DG2 的原次序，随后 \(q\to\infty\)。因为 \(v=(1,h)\)，始终避开零行。DG2–DG3 和半时间上端使三个热和以及均值分别趋于 \(G\) 上单个整数 \(v\) 的对应量，记 \(Z_v(t;L)\)、\(\bar E_t(L)\)。均值可用两侧固定割线夹逼导数。若报告没有唯一极限，令 \(J_t(L)\) 为 DG15 的上述逐层上极限，\(p_t^-(r;L),p_t^+(r;L)\) 为概率的逐层下、上极限。\(J_t(L)<\infty\) 时 DG33 给
\[
 p_t^-(r;L)\ge
     \frac{R_t(L)}{Z_v(2s;L)}
         \exp[-2s(\bar E_t(L)+C J_t(L)/r^2)],\qquad
 R_t(L)=\frac{Z_v(t;L)^2}{Z_v(2t;L)} .
 \tag{DG36}
\]
所需物理时刻和有理分母都可逐份实现，未将任何增长分母的单个格特征与 \(v\) 等同。

### 6.2　从下端选择同一列低温时刻

以下取 \(b_h=g\) 的一行。这样的 \(h\) 存在。按 CB1 反演 \(\omega_h=\sum_{j\mid h}j^{-4}S_j\pi_{h/j}\)，\(b_h\ge\max(g,P_h)\)，在 \(g\) 附近只有有限多个 \(h\) 参与，\(j\ge2\) 的部分从 \(2g\) 才开始。\(\Omega_{h,1}=\pi_h\)。固定 \(t\ge t_0\) 足够大，先送 \(L\to\infty\)，CB21–CB22 给
\[
 A(t):=e^{gt}\lim_{L\to\infty}Z_v(t;L)/L
      =4\pi\int(\sqrt a+1/t)e^{-t(\sqrt a-g)}\,d\pi_h(a)
      \ge c t^{-1/2},
 \qquad
 \bar E_t(L)\longrightarrow g-(\log A)'(t).
 \tag{DG37}
\]
下端为 CB6。均值极限仍由相邻割线得出。\(A\) 非增且对数凸，因为 \(e^{gt} F_{1,h}(t,0)\) 是正测度的 Laplace 变换，含 \(1/t\) 的项可并入连续段。这里取 \(t_0\) 留足两侧时间。若再有 \(\pi_h([g^2,g^2+u])\le C\sqrt u\)，则 \(A(t)\asymp t^{-1/2}\)。反向也成立，在 \(u=1/t\) 的窗上被积核有统一正下端。

记 \(J_t^\infty=\limsup_{L\to\infty}J_t(L)\)，\(p_t^-(r)=\liminf_{L\to\infty}p_t^-(r;L)\)，\(p_t^+(r)\) 类同取上极限。由 \(A(2t)\le A(t)\) 和 DG36，
\[
 p_t^-(r)\ge
   \frac{A(t)}{A(2s)}
       \exp\{-2s[-(\log A)'(t)+C J_t^\infty/r^2]\}
                  \qquad(s,t\ge t_0).
 \tag{DG38}
\]
若 \(J_t^\infty\le C_0/t\)，存在一列 \(t_j\to\infty\)，对所有 \(\sqrt{t_0/t_j}\le r\le1/2\) 同时有
\[
                        p_{t_j}^-(r)\ge c r .
 \tag{DG39}
\]
确实若 \(\sqrt t A(t)\) 有界，由 DG37 上下界，任意大时刻都满足
\[
 \sqrt u A(u)\le C\sqrt t A(t)\quad(t_0\le u\le t).
\]
否则选连续函数 \(\sqrt t A(t)\) 的历次新最大值时刻。用 \(u=t/2\) 和对数凸性得 \(-(\log A)'(t)\le 2\log(A(t/2)/A(t))/t\le C/t\)。在 DG38 取 \(s=t r^2\) 即得 DG39。因而只要有 CB6 就能选同一列同时试验所有这些分辨率。若已有平方根上端，则任意够大的 \(t\) 都可用。更一般地 \(A(t)\asymp t^{-\alpha}\)，\(0\le\alpha\le1/2\)，同法给 \(c r^{2\alpha}\)。原子情形下端为正常数。

更强的逆向约束只取固定 \(s\)。此时均值有上端。若对每个充分大的 \(t\) 都有
\(p_t^+(r)\le C_1 r^\delta\)
于 \(0<r<r_1\)，取 \(r=c_1 A(t)^{1/\delta}\)，\(c_1>0\) 足够小且固定。DG38 迫使
\[
                 J_t^\infty\ge c A(t)^{2/\delta}
                                \ge c' t^{-1/\delta}.
 \tag{DG40}
\]
只需在所用 \(r\) 处的上端。特别是 \(\delta>1\) 排除 \(O(1/t)\) 代价。若 \(\delta=1\) 且代价为 \(O(1/t)\)，只检验 \(r=t^{-1/2}\) 的上端 \(p_t^+(r)\le Cr\) 也可从 DG38 反推 \(A(t)\le C t^{-1/2}\)，排除底点原子和比平方根更大的持续堆积。

对 DG8 的读数，DG16 给出另一种原片条件。令 \(\Pi_{<g}\) 表示实际格 \(K_\Delta\) 的 \(w<g\) 投影。因 \(b\) 在全部起片平移下不变，
\[
 e_\Delta(b)\ge \frac{1-e^{-\Delta g}}{\Delta}
                  \left(1-\frac{\|\Pi_{<g}b\|^2}{Z_P(t)}\right).
 \tag{DG41}
\]
所以在 DG39 所选时刻，若右括号中减去的质量按同一层序取上极限后为 \(O(1/t)\)，归一读数有 \(J_t^\infty=O(1/t)\)。反之 DG40 在 \(\delta>1\) 强迫这份**全零平移**的径向低能质量至少为 \(c t^{-1/\delta}\) 于这些时刻。此量包括原格真空和零标记低簇，不能在 DG41 中径直用剩余正谱替换原格全空间。


## 7　一次固定窗的原场试验可把 PQ3 重数压到常数

### 7.1　所需输入

现在假定 \(\gamma=g\)，继续取上节 \(v=(1,h),\ b_h=g\)。这是 [PQ2–PQ3、PQ36](../physical-quant122/README.md) 的无低簇行。对某个合格常数 \(K\)（取 PQ36 允许的充分大常数），只用离散长度 \(L=K n\)，\(n\) 遍历充分大正整数。在每个这样的长度，只试验二倍时刻
\[
             t=t_0 2^j\le L^2,\qquad j=0,1,\ldots .
\]
先按 DG36 取完原格前缀和 \(q\) 的极限。假设各次能找到平移不变的报告 \(F\) 满足统一上端
\[
 \boxed{\qquad
              J_t(L)\le C,\qquad p_t^+(1;L)\le C/\sqrt t .
 \qquad}
 \tag{DG42}
\]
一个实数就够。这里 \(F\) 允许无界，比如把 §6.2 的归一读数乘 \(\sqrt t\)。常数须对所有上述 \(n,j\) 统一。可先要求对每个充分大的 \(K\) 成立，此时无需提前确定 PQ36 的常数。没有要求取 \(t>L^2\)，也没有假定某个格尺度启动扩散。

**结论。** 对该行有
\[
 \begin{aligned}
 c\sqrt u&\le\pi_h([g^2,g^2+u])\le C\sqrt u\qquad(0<u\ll1),\\
 |v_*(L)-g|&\le C L^{-2},\qquad
 \#\{i:v_i(L)\le g+u\}\le C(1+L\sqrt u)
                  \qquad(L\gg1,\ 0<u\ll1),\\
                 \sup_{t\ge t_*}e^{gt}|T_{1,h}(t)|&<\infty .
 \end{aligned}
 \tag{DG43}
\]
后两行遍历全部大实长度和实时间。此处沿用 PQ2 中的 \(v_i(L)=\sqrt{E_i(L)^2-(2\pi/L)^2}\)、\(v_*(L)=\min_i v_i(L)\) 和 CB26 的一次修正。单从第一行按 PQ3 只得到临界窗对数重数上端。

### 7.2　从实际最小值起数

在 DG36 取固定 \(s=t_0\) 和 \(r=1\)。CB22 给 \(Z_v(2s;L)\le C L\)，由 DG37 和热均值随时间非增，所有 \(t\ge t_0\) 的 \(\bar E_t(L)\) 也有统一上端。于是 DG42 给
\[
        \sum_i e^{-t(E_i-E_{\min})}
           \le R_t(L)\le C L/\sqrt t
                       \qquad(t=t_0 2^j\le L^2).
 \tag{DG44}
\]
左式因为 \(Z_v(2t;L)\le e^{-t E_{\min}}Z_v(t;L)\)。先固定二倍时刻送 \(L\to\infty\)，得到 \(A(t)\le A(t)^2/A(2t)\le C/\sqrt t\)。按单调性补齐时间，由 DG37 的等价性及 CB6 得 DG43 第一行。

固定合格 \(L\)，取不超过 \(\min(L^2,1/u)\) 的最大二倍时刻。由于 \(v\mapsto\sqrt{v^2+(2\pi/L)^2}\) 在正半轴是 1-Lipschitz，DG44 给出
\[
              \#\{i:v_i\le v_*+u\}\le C(1+L\sqrt u)
                            \qquad (0\le u\le 1/t_0).
 \tag{DG45}
\]
\(u=0\) 使用最后一个时刻。这一估计还未把中心移到 \(g\)。

### 7.3　把中心移到谱底

在 [PQ40 及其证明](../physical-quant122/README.md) 取 \(L=Kn\)，用
\[
 x_i=e^{g-v_i},\qquad d\nu_L=\sum_i x_i^{s_0}\delta_{x_i},\qquad
 Y=n^2(1-x),\quad D=L^2(g-v_*)_+ .
\]
\(s_0\in[t_*,t_*+1]\) 固定。取该稿的 Fejér 多项式 \(F_n\)，有
\(0\le F_n\le\min(1,1/Y)\) 于 \(0<Y\le n^2\)，\(F_n\ge1\) 于 \(Y<0\)。平方根上端已证，故 PQ40 适用，
\[
 \int_{Y<0}|Y|F_n^2\,d\nu_L
       \le C+\int_{Y\ge0}Y F_n^2\,d\nu_L .
 \tag{DG46}
\]
若 \(D>0\)，左侧最低一份根的贡献至少 \(D/K^2\)。右侧在 \(0\le Y\le z\) 的质量有界为
\[
       \nu_L\{0\le Y\le z\}\le C_K(1+\sqrt D+\sqrt z)
                                        \qquad(z\ge1).
 \tag{DG47}
\]
确实当 \(z\le c n^2\) 时，\(v_i-v_*\le D/L^2+2z/n^2\)。PQ2 已知 \(v_*\to g\)，故取小 \(c\) 后能用 DG45，且在此半轴 \(x^{s_0}\le1\)。\(z>c n^2\) 时用总质量 \(O(L)\)。DG46 的右端积分在 \(Y\le1\) 用 DG47，在 \(Y>1\) 按倍增段对 \(1/Y\) 求和，至多 \(C_K(1+\sqrt D)\)。故 \(D\le C_K\)。在 DG45 取 \(u=(D+A)/L^2\)，对每个固定 \(A\) 即有
\[
                   \#\{v_i(Kn)\le g+A/(Kn)^2\}\le C_{K,A}.
 \tag{DG48}
\]
这恰是 PQ36(c) 所需的窗，连同所有低于 \(g\) 的根。由 PQ36(b,d) 得 DG43 的其余结论。这个步骤用到了固定时间真实换轴的端点比较。若只知一个未经换轴约束的热秩上端，DG45 的中心一般不能移到 \(g\)。

### 7.4　直接用原核和原链测 DG42

下述试验在 DG32 的一只原格上进行，最后按 DG36 取限。取一份光滑实报告 \(F\)，\(V\) 为原片实向量场，\(D_V=V+\frac12\operatorname{div}V\)。若有 \(VF\ge0\)，则
\[
 p_t(1)\le
       \mu_{2t}\{VF<1\}
          + C\frac{\|D_V C_t\|_2}{\sqrt{Z_P(2t)}} .
 \tag{DG49}
\]
在此 \(D_V\) 只作用第一片。取非负光滑紧支撑函数等于一于 \([-2,2]\)，用它的一个有界原函数 \(\psi\)。对 \(\psi(F(x)-F(y))\) 在 \(x\) 分部积分，因
\(\operatorname{div}_x(|C_t|^2 V)=2\Re(\overline{C_t}D_V C_t)\)，得 DG49。可以把首项换成 \(E_{\mu_{2t}}(1-VF)_+\)，再用 \(0\le\psi'\le1\)，此版本不要求 \(VF\ge0\)。故若原标记核沿某方向的归一导数只有 \(O(1/\sqrt t)\)，而同一方向能在起片上以误差 \(O(1/\sqrt t)\) 展开一个 DG15 代价有界的标量，DG42 成立。向量场可取 \(F\) 的梯度乘光滑非负系数。紧片上不能假设处处 \(VF=1\)，坏集或误差是试验的一部分。

DG49 的有符号版本只需控制 \(Z_P(2t)^{-1}\|\operatorname{div}_x(|C_t|^2 V)\|_1\)。这个量同样有 DG25 的 Wilson 表达。把 \(C_t\) 展为
\[
 C_t(x,y)=|H_q|^{-1}\sum_{\tau\in H_q}
         \overline{\chi_v(\tau)}\,K_t(U_\tau x,y).
 \tag{DG50}
\]
按选定的 Fourier 方向定义 \(\chi_v\)，反过来只会取共轭。两份半圆从 \(U_\tau x,U_\lambda x\) 出发，终片都是 \(y\)，权为 \(\overline{\chi_v(\tau)}\chi_v(\lambda)/|H_q|^2\)。每一乘积是两个开带在 \(x,y\) 上按该平移缝合的真实 Wilson 积分。对含 \(x,y\) 的测试，在完整链坐标取延拓 \(V\) 于 \(x\)、在 \(y\) 为零的向量场，按 DG25 求有符号响应。分母为两带以同一权缝合的无插入值，等于共同归一乘 \(Z_P(2t)\)。两带各自的片上半作用相加，保持原链一次。这样保留了复权之间的抵消。一步代价 DG15 则只用同一原传递核及其标记热核的正对角。本文未从裸耦合或渐近自由推出 DG42 或 DG49 所需的上端。


## 8　两个正热核反查

### 8.1　三分份额确实能带六个独立实方向

以下只检验 DG3–DG4 用到的逐行上端和正核，不赋予例子完整换轴或 Wilson 实现。取单位角环 \(T^3_\theta\times T^6_z\)，\(\theta\) 的三根平移给联合标记 \(m\in\mathbb Z^3\)。取六个不同的三分平移逆元对代表 \(\tau_j\)，在 \(H_3\) 上用三维模三向量编号。取小的固定 \(\epsilon>0\)，
\[
 H=|{-}i\nabla_\theta|-\Delta_z
       +\epsilon\sum_{j=1}^6 (2+\cos z_j)
                    \left(I-\frac{U_{\tau_j}+U_{-\tau_j}}2\right).
 \tag{DG51}
\]
前两项是正热核，第一项的乘子 \(e^{-t|m|}\) 是 \(e^{-s|m|^2}\) 对密度 \(t e^{-t^2/(4s)}/(2\sqrt\pi\,s^{3/2})\) 的积分，可直接作高斯积分。末项为有界非负跳跃生成元，取其负加充分大常数倍的恒等算子后逐元非负，按有界扰动的指数展开得全核非负。每行能量在 \(|m|+|\ell|^2,\ \ell\in\mathbb Z^6\) 上只加有界非负量，这里按同行升序比较。故 \(E\ge |m|\) 且每行 \(E\le R\) 的份数至多 \(C(1+R)^3\)。注意若要求 J6 在逼近锥面时的线性下端，本例在该处只有立方量级。

记 \(Q_{\alpha,\tau}=\mathbf1_{\alpha\cdot\tau\ne0\bmod 3}\)，行列均取非零逆元对。它是 \(13\times13\) 矩阵，每列有九个一，两列同为一的行数为六。因此
\[
 Q^{\mathsf T}Q=3I+6\mathbf1\mathbf1^{\mathsf T},\qquad
 Q^{\mathsf T}(I-\mathbf1\mathbf1^{\mathsf T}/13)Q
           =3(I-\mathbf1\mathbf1^{\mathsf T}/13).
 \tag{DG52}
\]
去列均值后任取六列都线性独立。在标记 \(m\bmod3=\pm\alpha\) 上，六个 \(z_j\) 项分离，非平凡跳跃的附加势都是 \(\frac32\epsilon(2+\cos z_j)\)。令 \(k_\epsilon(z)\) 为此一维势加普通圆 Laplace 算子的时间 \(t\) 对角热核，\(k_0\) 为零势的常数对角，\(d(z)=\log(k_\epsilon(z)/k_0)\)。DG7 的份额正好是
\[
 p_{\pm\alpha}(z)=
 \frac{a_\alpha\exp(\sum_j Q_{\alpha,\tau_j} d(z_j))}
      {\sum_\beta a_\beta\exp(\sum_j Q_{\beta,\tau_j}d(z_j))},
 \qquad a_\alpha=\sum_{m\bmod3=\pm\alpha}e^{-t|m|}>0 .
 \tag{DG53}
\]
取 \(\log(p_{\pm\alpha}/a_\alpha)\) 并去掉行平均即可线性读回全部六个 \(d(z_j)\)。

\(d\) 在全部够小的正 \(\epsilon\) 下非常数。事实上 \(k_\epsilon\) 在零处的一阶变分为
\[
 -\tfrac32\int_0^t\int k^0_s(z-u)(2+\cos u)k^0_{t-s}(u-z)\,du\,ds,
\]
其中 \(k_s^0\) 为圆热核，\(du\) 取归一 Haar。其余弦一次系数严格为负，因为两热核的 Fourier 系数全正。高阶展开绝对收敛，逐次平移积分变量后对 \(z\) 求导也收敛，势的导数有界且每阶只多付该阶的因子。故某开区间 \(d'\ne0\)。重抽律在该区间的六次积有光滑正密度。DG53 在那里有秩六，因而至少一组六个原始份额的联合律具有非零绝对连续部分。这已说明用上述正核和逐行计数不能把七方向检验任意降为六方向。这里只说六个坐标可独立变化，没有要求它们在概率论意义独立。

### 8.2　固定窗的临界幂与有限长度截止

取 \(T_\theta\times T_z\) 上的正半群，能量为
\[
                E_{m,l}=g|m|+l^2/L^2,\qquad m,l\in\mathbb Z .
 \tag{DG54}
\]
只沿 \(\theta\) 平移，读 \(m=1\)。在长轴 \(L\gg1\) 有 \(E\ge 2\pi|m|/L\)。这一行的最小值 \(g\)，且 \(e^{gt}Z_v(t;L)/L\to\sqrt{\pi/t}\)。核模方重抽后 \(\theta\) 消去，\(z-z'\) 的密度正比于圆热核 \(k_{t/L^2}^0(z-z')^2\)。取一项标量 \(F(z)=L\,\operatorname{dist}_{T}(z,0)\)，角度以弧度计。平移不变，DG15 的 \(b\) 为常数。一步的实线布朗增量方差为 \(2\Delta/L^2\)，绕回圆上只会缩短最短距离，故
\[
                  {\cal J}_t(F)\le2,\qquad
         p_t(1)\asymp t^{-1/2}\qquad(1\le t\le L^2).
 \tag{DG55}
\]
确实令 \(u=t/L^2\le1\)。周期化高斯的峰值为 \(O(1/\sqrt u)\)，在距离至多 \(\sqrt u\) 时至少 \(c/\sqrt u\)。平方归一后的密度峰值仍为 \(O(1/\sqrt u)\)，中心有同量级下端。给定 \(z\)，标量差至多二的允许弧长至多 \(8/L\)，且包含以 \(z\) 为中心、半径 \(1/L\) 的小弧。遂得 DG55。若 \(t/L^2\to\infty\)，该概率为 \(\asymp 1/L\)，显示 DG42 的有限时刻截止有实际作用。本例同样只检验涉及的热秩和动力学幂次，不满足已知全部换轴数据。

## 9　适用范围与对照

本页没有验证原 Wilson 历史的全尾费用、聚点条件、DG26、DG42 或足以否定 DG27 的雅可比下端。仅凭热和和正核仍允许 \(\gamma=g\)。DG42 如在某原始行成立，会排除该行的超临界累积和无界临界窗重数。若另能证明真实后验在七方向非退化且 DG26 成立，将直接排除采用的聚点分支。两件事均为有待核验的原场输入，本文未证明四维正隙。

按 [第 118 轮 §8 的 C36–C39](../physical-cross118/README.md) 区分以下控制。

* 紧圆 \(U(1)\) 固定物理盒先细化，在裸值 \(B_0\log(1/a_{\rm lat})\)、\(B_0>8\) 的一色及三色对照中，平坦角差集中而边缘 Haar。磁分量在时长 1、3 的方差 \(\coth(\pi t/32)\) 不同，热和比 \(K(1)K(3)/K(2)^2\) 离一。高热秩本身不给本文的全尾及逐行上端。
* 三色 Maxwell 须保留整数通量。取 \(t=\rho x\) 时，\(x=Y\to\infty,\ Z\) 固定有 \(X_{\rm heat}\asymp x^3\)。若 \(Y,Z\) 固定只放开 \(x\)，热秩有界。纵光子能为 \(2\pi/x\)，前一限序 \(Y(2\pi/x)=2\pi\)，后一限序趋零。若 \(t\) 固定，两种限序的 \(\log X_{\rm heat}\) 和热和比对数分别按 \(x^2,x\) 增长。DG37 固定旁观对且要求正底 \(g\)，不可用于这些无质量极限。
* 四维共形窗口若固定形状同放大后得到含零能和正能的有限热迹，热秩有界，严格对数凸性使热和比大于一。本文既未排除此时全尾有界，也未核验具体味数的共形极限、Z1 或正底测度。DG26、DG42 在这样的极限下亦无自动保证。
* 三维 Ising 热临界按 C39 固定短向 \(2s,\ s\ge6\)，放大横边 \(R\)。每个固定 \(0<\beta<\infty\) 已有两片联合与边缘积的亲和度 \(\alpha_R\le e^{-c_{\beta,s}^2R^2/72}\)。这种普通圆亲和度不能替代 DG32 的投影两片律，也不能区分热临界值。固定短向热极限不提供四边共同放大的真空结论。


## 10　每个离散长度只需一次试验

以下是对 §7 的加强。继续取 \(\gamma=g,\ b_h=g,\ v=(1,h)\)。只取 \(n=2^j,\ L=K n\)，\(K\) 为充分大的固定常数。每个这样的长度只需 DG42 的一个时刻
\[
        D_L=L^2(g-v_*(L))_+,\qquad t_L=\frac{L^2}{1+D_L}.
 \tag{DG56}
\]
若另知平方根上端，可把时刻直接固定为 \(L^2\)。未知谱底偏差时，§10.3 给出一个不需 \(v_*\) 的原格替代，只用 \(O(L)\) 个不同时间的真实热核合成一次两片律，连平方根上端也能反推。本节还给出**不加任何动力学假设**的谱结论 DG62、DG68、DG73。

### 10.1　正测度和有符号修正一起取最大值

按 [PQ17–PQ22](../physical-quant122/README.md) 固定 \(s_0\in[t_*,t_*+1]\)，可取整数。写
\[
 x=e^{g-v'},\quad
 d\nu_L=\sum_i x_i^{s_0}\delta_{x_i},\quad
 d\lambda_p=x^{s_0}dM_p(v'),\quad \lambda=\lambda_0,\quad
 U(x^k)=e^{g(s_0+k)}T_{1,h}(s_0+k),
 \qquad p=2\pi/L .
\]
\(v'\) 为质量变量。\(M_p\) 是该行 CB26 的正测度，\(\lambda_p\le C\lambda\) 支撑于 \([0,1]\)。PQ17 对次数至多 \(\epsilon_0 L\) 的多项式成立，
\[
 \nu_L(P)=L\lambda_p(P)+U(P)
                  +O(e^{-c\sqrt L}\|P\|_{[0,1]}).
 \tag{DG57}
\]
\(U\) 只当多项式的线性泛函。记
\[
 F_l(x)=\frac{1-T_l(2x-1)}{2l^2(1-x)},\qquad
 D_l(x)=\frac{F_{2l}-F_l}{l^2}=(x-1)F_l^2,\qquad F_l(1)=1 .
\]
\(T_l\) 在此为 Chebyshev 多项式。注意多项式 \(D_l\) 和数值 \(D_L\) 的指标有别。由 PQ21，在全部 \(x\ge0\) 上 \(D_{2l}-D_l\ge0\)，在 \(0\le x\le1\) 上进一步有
\[
     0\le D_{2l}-D_l\le |D_l|\le F_l/l^2,\qquad F_{2l}\le F_l .
 \tag{DG58}
\]
取 \(L'=K l\)，将 DG57 用于此非负差。\(K\) 取到次数均合格，并足以使用 PQ22 后 \(U(D_l)\to0\) 的证明，那里可直接取 \(\alpha=0\)。于是
\[
 U(D_{2l})-U(D_l)\ge -C l^{-1}\lambda(F_l)-C l^{-2}e^{-c\sqrt l}.
\]
对 \(l,2l,4l,\ldots\) 求和，按 DG58 控制后面各 \(\lambda(F_{2^k l})\)，得
\[
                U(F_{2l})-U(F_l)\le C l\,\lambda(F_l)+C .
 \tag{DG59}
\]
这一步无需预设底部的幂律。

只在 \(2\) 的非负整数次幂上定义
\[
 B(n)=1+\max_{\substack{l=2^k\le n\\k\ge0}}
                \max\{l\lambda(F_l),\,U(F_l)\}.
 \tag{DG60}
\]
若 \(B\) 无界，取 \(n\) 使右边最大值在 \(l=n\) 处创记录，令 \(B=B(n)\)。由 DG57 和 DG59，
\[
 \begin{aligned}
 \nu_{Kn}(F_l)&\le C_K B\,n/l\qquad(l\le n,\ l=2^k),\\
 \nu_{Kn}(F_{2n})&\le C_K B,\qquad
 \nu_{Kn}(F_n)\ge c_K B-C_K .
 \end{aligned}
 \tag{DG61}
\]
确实若是修正创记录，直接用模型项非负。若是 \(n\lambda(F_n)\) 创记录，PQ20 在 \(Kn/2,Kn\) 比较给 \(\nu_{Kn}(F_n)\ge cKn\lambda(F_n)-O(e^{-c\sqrt n})\)。这也覆盖两项同高的情形。

令 \(Y=n^2(1-x)\)。DG61 的后果是，沿这些记录长度，存在只依固定数据的 \(A>0\)，
\[
 \boxed{\quad
 D_L\le C_K B,\qquad
 c_K B\le\#\{i:|v_i(L)-g|\le A/L^2\}\le C_K B .
 \quad}
 \tag{DG62}
\]
先看 \(Y<0\)，\(F_{2n}=F_n+|Y|F_n^2\)，\(F_n\ge1\)，故最低一份根给 \(F_{2n}\) 积分至少 \(D_L/K^2\)。且 \(Y<-J\) 对 \(F_n\) 积分贡献至多 \(C_K B/J\)。在正半轴有
\[
               \nu_L\{0\le Y\le z\}\le C_K B\sqrt z
                                      \qquad(z\ge1).
 \tag{DG63}
\]
当 \(z\le c n^2\)，取 \(2\) 的幂 \(l\asymp n/\sqrt z\)，比例取小，保证目标窗 \(F_l\ge c'>0\)，再用 DG61。更大的 \(z\) 用总质量 \(O(L)\)。因此 \(Y>J\) 对 \(F_n\) 的贡献至多 \(C_K B/\sqrt J\)。固定足够大的 \(J\) 后，\(|Y|\le J\) 还留下 \(c_K B\) 的积分。其内每一份根贡献至多 \(C_J\)，且 \(|v_i-g|\le2J/n^2\)。反向用 DG63 和负半轴 \(F_n\ge1\) 即得份数上端，证毕。

### 10.2　单时刻的等价条件

记 \(R_t(L)\) 如 DG36。以下三项等价。
\[
 \begin{array}{ll}
 \mathrm{(i)}& B(n)\text{ 有界},\\
 \mathrm{(ii)}&\text{DG43 的全部结论},\\
 \mathrm{(iii)}&\displaystyle
    \sup_{n=2^j,\ L=Kn}\ \frac{R_{t_L}(L)}{\sqrt{1+D_L}}<\infty
                     \quad\text{只取充分大的 }n .
 \end{array}
 \tag{DG64}
\]
若 (i) 成立，用 \(F_n\ge c\) 于 \(1-x\le c'/n^2\) 读出 \(\lambda([1-u,1])\le C\sqrt u\)，二倍步距足以覆盖全部小 \(u\)。这等价于 DG43 第一行的上端，因 \(M_0([0,v'])=4\pi v'\pi_h([0,(v')^2])\)。再用 DG61 的两个上端，它们对全部 \(n\) 都成立，不需创记录。负半轴最低根给 \(D_L=O(1)\)。要用 PQ36(c) 遍历全部正整数长度指标时，对任意大实 \(L'\) 取 \(n\asymp L'/K\) 为不超过 \(L'/K\) 的最大整数幂 \(2^j\)。DG57 仍给 \(\nu_{L'}(F_n),\nu_{L'}(F_{2n})\le C_K\)。任意固定 \(A\) 的 \(v_i(L')\le g+A/(L')^2\) 窗上，取再小固定比例的 \(2\) 的幂使核有统一正下端，遂得 PQ36(c)，推出 (ii)。反过来由 DG43 的计数在 \(L=Kn\) 得 \(\nu_L(F_n)=O(1)\)，在 \(Y>1\) 只须按倍增段对 \(1/Y\) 求和。结合 DG57 和平方根上端得 (i)。

由 (ii)，\(t_L\asymp L^2\)，从实际最低根起算的 \(E_i\le E_{\min}+u\) 份数至多 \(C(1+L\sqrt u)\) 于固定小 \(u\)。用热积分和固定时长 \(O(L)\) 的尾界得 \(\sum e^{-t_L(E_i-E_{\min})}\le C\)，故 \(R_{t_L}(L)\le C\)。最后若 (i) 失败，在 DG62 的窗内 \(t_L(E_i-E_{\min})\le(A+D_L)/(1+D_L)\le C_A\)。DG44 左式给 \(R_{t_L}(L)\ge c_K B\)，而 \(D_L\le C_K B\)，与 (iii) 矛盾。证明不需假定 \(D_L\) 已经有界。

因此每个合格 \(L\) 只在 \(t=t_L\) 检验 DG42 就够了。PQ2 保证 \(t_L\to\infty\)。按 DG36 取固定 \(s\)，得到 \(R_{t_L}(L)\le C L/\sqrt{t_L}\)，正是 (iii)。

### 10.3　用时长不超过 \(s_0+n-1\) 的原开带核合成一次试验

若不使用 \(v_*(L)\)，仍只需一次原格两片试验。取
\[
 \begin{aligned}
 {\cal F}_n(x)&=\sum_{l=2^k\le n,\ k\ge0}(l/n)^3 F_l(x),\\
 W&=P K_{s_0}\,{\cal F}_n(e^g K_1),\qquad
 b_W(x)^2=W(x,x),\qquad
 d\lambda_W(x,y)=\frac{|W(x,y)|^2}{\operatorname{Tr}W^2}\,dx\,dy.
 \end{aligned}
 \tag{DG65}
\]
\(P\) 是 DG32 的原格细分母投影。热核时间步按同格原步实现，若有舍入，先以一份趋近 1 的整步作单位，\(s_0\) 及全部次数都用它的整数倍。这里需要给定目标底点 \(g\)，不需要知道最低根。核 \(W\) 作为算子非负，逐元允许有符号或为复数。所有热因子均在 \(s_0,\ldots,s_0+n-1\) 之中。开带按模方两两缝合后，普通或带缝的总圆周至多 \(2(s_0+n-1)\)。线性组合的系数可随 \(n\) 指数增长，本判据没有给出低精度估计量的误差担保。

写 \(w_n(E)=e^{-s_0 E}{\cal F}_n(e^{g-E})\)，按 DG36 次序，\(\operatorname{Tr}W^i\) 的极限是同行的 \(\sum_j w_n(E_j)^i\)，\(i=1,2\)。先逐份固定 \(n,L\) 后才取限。记
\[
           R_W(L)=\frac{(\sum_j w_n(E_j))^2}{\sum_j w_n(E_j)^2}.
\]
沿 DG61 的新最大值且 \(B\to\infty\)，有
\[
 \sum_j w_n(E_j)\ge c B,\qquad
 \sum_j w_n(E_j)^2+\sum_j E_j w_n(E_j)\le C B .
 \tag{DG66}
\]
确实在 DG62 的窗上 \(|E_i-g|\le C_A/L^2\)。取 \(l/n\) 为足够小的固定二倍比例，有 \(F_l(e^{g-E_i})\ge c_A\)，故该窗给第一式。对 \(Y<0\)，\(e^{g-E_i}\le x_i\)，若左者低于一则各核至多一，否则用双曲正弦式的单调性，得到
\({\cal F}_n(e^{g-E_i})\le C F_n(x_i)\)。这里 \(F_n^2\le C F_{2n}\)，因为 \(|Y|\ge1\) 时由 DG62 证明中的倍频式直接得到，小于一时 \(F_n\) 有界。该段能量至多 \(g+|p|\)，用 DG61 即可。对 \(Y\ge0\) 直接求和，
\[
 {\cal F}_n(e^{g-E_i})\le
 \sum_{l=2^k\le n}(l/n)^3\min\{1,n^2/(l^2 Y)\}
                       \le C\min\{1,1/Y\}.
 \tag{DG67}
\]
在 \(0\le Y\le n^2/2\) 上能量有界，结合 DG63 就够了。其余段用 \(C/n^2\) 乘以固定时间的 \(O(L)\) 热和及一阶矩。后者可由 CB22 的稍短固定时间得到，预先取 \(s_0\) 留足余量。由此证明 DG66。

实际上
\[
        \boxed{\quad\sup_{n=2^j,\ L=Kn} R_W(L)<\infty
                         \quad\Longleftrightarrow\quad
                         \text{DG43 成立}.\quad}
 \tag{DG68}
\]
若 B 无界，DG66 已经给出矛盾。若 B 有界，DG43 的最低根给 \(\sum w_n(E_j)^2\ge c>0\)，DG66 的同一上端证明给 \(\sum w_n(E_j)=O(1)\)。

**原场充分条件。** 在 DG15 换 \(b=b_W,\ Z_*=\operatorname{Tr}W\) 定义 \({\cal J}_W\)。每个合格长度只要有一项平移不变的报告，使
\[
 \limsup {\cal J}_W\le C,\qquad
 \limsup \lambda_W\{|F(x)-F(y)|_\infty\le2\}\le C/L ,
 \tag{DG69}
\]
则 DG43 成立。上极限次序同 DG36。证明把 DG34–DG35 的 \(f\) 换为 \(W^{1/2}\) 的行，\(C_t\) 换成 \(W\)，\(\bar E_t\) 换成 \(W\) 权的均值。即使 \(W^{1/2}\) 不按开带核实现，所需能量仍由其谱和 DG9 直接计算。DG66 若成立，均值有界。DG33 取固定 \(s\) 和 \(r=1\) 给 \(\liminf\lambda_W\{|F(x)-F(y)|_\infty\le2\}\ge c R_W(L)/L\)，与无界记录矛盾。原试验只使用 \(W(x,x)\)、\(|W(x,y)|^2\) 和一步热核。不同时间的归一须保持相同顶值约定。


### 10.4　临界上端下，逃逸重数必须更紧地聚在底点上

现在另知 \(\pi_h([g^2,g^2+u])\le C\sqrt u\)。若 DG43 失败，则 \(U(F_n)\) 在 \(n=2^j\) 上无界。沿它的正新最大值 \(M_n=U(F_n)\to\infty\)，仍取 \(L=Kn\)。以下所有结论只用谱表。定义 \(\xi_i=L^2(v_i-g)\)。对每个固定 \(A>0\) 有
\[
 \boxed{\begin{aligned}
 D_L&=O(1),\qquad
 \#\{i:|\xi_i|\le A\}=M_n+O_A(1),\\
 \sum_{|\xi_i|\le A}\xi_i^2+
      \left|\sum_{|\xi_i|\le A}\xi_i\right|&\le C_A .
 \end{aligned}}
 \tag{DG70}
\]
所以即使只保留任意小的固定对称窗，增多的那些根仍须留在里面。窗内各份 \(\xi_i\) 的均方根为 \(O_A(M_n^{-1/2})\)，有符号均值为 \(O_A(M_n^{-1})\)。

为证 DG70，用平方根上端得 \(l\lambda(F_l)\le C\)，于是 DG59 的每次增量至多常数。对 \(2\le l=2^k\le n\)，定义
\[
 H_l=l^2(D_l-D_{l/2})=
     \frac{[l^2(1-x)]^2}{4}F_{l/2}^2(F_{l/2}+F_l)\ge0 .
\]
这是 PQ21 的倍角恒等式。由 \(U(F_n)\) 是记录，\(U(F_l)\ge U(F_n)-C\log(n/l)\)，\(U(F_{l/2})\le U(F_n)\)。故
\[
 \begin{aligned}
 U(H_l)&=U(F_{2l})-U(F_l)-4(U(F_l)-U(F_{l/2}))
                 \le C(1+\log(n/l)),\\
                 \nu_L(H_l)&\le C_K n/l .
 \end{aligned}
 \tag{DG71}
\]
第二式用 \(\lambda(H_l)\le4\lambda(F_{l/2})=O(1/l)\) 及 DG57。在 \(Y<0\) 取 \(l=n\)，有 \(H_n\ge |Y|^2/2\)。因此 \(D_L=O(1)\)，且负半轴 \(Y\) 的二阶矩一致有界。对 \(0\le Y\le J\) 的任意固定 \(J\)，取 \(l/n\) 为充分小的固定二倍比例，有 \(H_l\ge c_J Y^2\)，仍得二阶矩有界。

对 \(1\le z\le c n^2\)，取 \(l\asymp n/\sqrt z\) 为 \(2\) 的幂，比例足够小但固定，保证 \(z\le Y\le2z\) 上 \(F_{l/2},F_l\ge c'>0\)。在此段 \(H_l\) 也有固定正下端。更大的 \(z\) 用总质量 \(O(L)\)。于是
\[
         \nu_L\{z\le Y\le 2z\}\le C_K\sqrt z
                     \qquad(z\ge1),\qquad
         \int_{Y>1}\frac{d\nu_L}{Y}\le C_K .
 \tag{DG72}
\]
特别地 \(Y>1\) 对 \(\nu_L(F_n)\) 与 \(\nu_L(|Y|F_n^2)\) 的贡献都有界。又有
\(U(F_{2n})-U(F_n)\ge-C\)，因为
\(U(D_n)-U(D_{n/2})\ge-C/n^2\)
而 \(U(D_{n/2})\ge0\)。由 DG57 及 \(|Y|F_n^2\le F_n\) 于模型支撑上，得
\(\left|\nu_L(YF_n^2)\right|=O(1)\)。

在 \(|Y|\le1\) 上 \(F_n=1+O(|Y|)\)，负侧取双曲正弦。窗外负侧由 \(D_L=O(1)\) 和二阶矩，只有有界份数且 \(F_n\) 有界。于是 \(\left|\int_{|Y|\le1}Y\,d\nu_L\right|=O(1)\)。再用
\[
 F_n=1-\tfrac13(1-n^{-2})Y+O(Y^2)\qquad(|Y|\le1).
\]
余项一致，可由正弦和反正弦在 \(Y=0\) 的展开得到，负侧同理。故 \(\nu_L(F_n)=\nu_L\{|Y|\le1\}+O(1)\)。左侧由 DG57 为 \(M_n+O_K(1)\)。窗内 \(x_i^{s_0}=1+O(n^{-2})\)，总质量 \(O(L)\)，可以改成计数。任意两个半径固定为正的有界窗只差有界份数，由前述局部二阶矩即得。在这些窗内 \(\xi_i=K^2 Y_i+O_K(Y_i^2/n^2)\)。合并以上估计即得 DG70。

固定每个 \(\rho>0\)，沿这些同一记录长度还有
\[
 \boxed{\quad
 e^{g\rho L^2}Z_v(\rho L^2;L)
       = e^{-2\pi^2\rho/g} M_n+O_{\rho,K}(1),\qquad
                 R_{\rho L^2}(L)=M_n+O_{\rho,K}(1).
 \quad}
 \tag{DG73}
\]
确实在 \(|Y|\le1\) 上，
\(L^2(E_i-g)=\xi_i+2\pi^2/g+O_K(L^{-2})\)。
对 \(e^{-\rho \xi_i}\) 展到一次，用 DG70 的有符号一阶矩和二阶矩，得所示主项。负侧窗外为有界项。正侧 \(Y>1\) 时，
\(e^{-\rho L^2(E_i-g)}\le x_i^{s_0} e^{-c_{\rho,K}Y}\)
于充分大 \(n\)，由 DG72 可求和。把时间加倍即得热秩。于是临界密度下，只要在全部充分大的 \(L=K2^j\) 上，固定一个 \(\rho>0\) 的时刻 \(t=\rho L^2\) 有 \(R_t(L)\) 有界，就能反推 DG43。一次 DG42 就足以给这一上端。若不加任何原场试验，DG70、DG73 仍排除了临界窗重数无界却不能以该精度向底点集中的候选。


## 11　有限复算

在项目根用 [check.py](check.py) 运行，只用标准库，不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-degeneracy123/check.py
~~~

* 取 \((\mathbb Z/6)^3\) 上带四点中性坐标的正随机游走，核对 216 个平移、208 个非平凡行、108 份三分缝比较、3456 个 DG10 角度不等式及 180 份 DG32–DG36 两片比较，其中 63 份有非平凡的概率下端。另算 16 份分盒定位和 180 份有序矩上端。
* 以整数计算 48 个七阶伴随矩阵，包括奇异例。另用 70 组复行导数与两个单位四元数的 Haar 积分核对分部积分，27 组光滑权的最大误差低于 \(10^{-13}\)。这些是导数代数和 Haar 延拓的试验，未模拟四维 Wilson 动力学。
* 对三组正 Laplace 例在 313 个记录时刻试验 3443 份不同分辨率。对 DG52 检查全部 1716 个六列子集。DG54 的 48 个二倍时刻中，\(\sqrt t\,p_t(1)\) 在 \(0.95\) 至 \(2.20\) 之间，\(\sqrt t\,R_t/L\) 在 \(2.47\) 至 \(2.51\) 之间。
* 检查 20 份有偏移的窗口与 504 份有理数倍频差，包含 \(x>1\)。另对 21 组人工集中谱检查 DG73 的质量和热秩换算。以四次色散给出底部累积为四次根的对照，七个长度的 \(R_W/\sqrt L\) 落在 \(8.23\) 至 \(8.76\) 之间。人工集中谱只核对从窗口到热秩的代数，未赋予它们 CB26 或相容实表。

脚本还检查全部式号、相对链接和主要数学环境的配对。有限算例不能证明上述取限、动力学输入或指定相的共同正隙。
