# 两张共边面的首个有符号校正

保留 [Blocks (1)–(4)](Blocks.md) 的整表插值、坏边处理和全部正赔率口径。下面计算那里的十四次项。\(Z_c=2\Re Y_c\)，基本面为 \(f\)，六环为 \(h\)，所有无向环只计一次。记
\[
 \mathcal T=\{\{f,f',h\}: f\ne f'\text{ 共一边},\
                      h=f\triangle f'\},\quad
 S=\sum_{\mathcal T}\rho_f\rho_{f'}\rho_h.
\]
粗格周期充分大，没有折叠或二重绕回。每个面有固定个共边邻面，故
\(cNw_{\min}^{14}\le S\le CNw^{14}\)。未对记录取独立副本。

## S1　任意体积的插值公式

对 \(F(x)=\log x,x^a,dx/(1+dx)\)，用 \(W\) 同 Blocks，定义
\[
 {\bf T}_F(L)=
  \begin{cases}E\log L&F=\log,\\\log E F(L)&\text{其余情形}.\end{cases}
\]
左右两端分别在自己的对照律上取期望。中间取 \(Q\otimes\gamma\)，记 \(m_c(t)=M_c/L_t\)，给定粗边和噪声后的记录后验均值。则
\[
\begin{split}
 {\bf T}_F(L)-{\bf T}_F(\mathcal L_{46})
 &=7\int_0^1 t^{13}\,
 \frac{E\left[L_t^3F'''(L_t)\sum_{\mathcal T}m_f(t)m_{f'}(t)m_h(t)\right]}
 {E W(L_t)}\,dt\\
 &\qquad+O_{T_0}(Nw^{16}+Nw^8q^8/b).
\end{split}                                                        \tag{S1}
\]
这里 \(q=C e^{-(3/10-o(1))\tau}\) 为 Blocks 的全记录上端，\(T_0\) 只限制 \(|a|\)。余项为 \(o(S)\)，因为 \(g<4/15\) 为严格不等式。对逆向熵需取上式的负号。对幂矩，\(L_t^3 F'''(L_t)=a(a-1)(a-2)W(L_t)\)。单个 \(m_c\) 可以有符号，不能在一般记录上先断言乘积为正。

**证明。** 坏边的费用在 Blocks 给的是 \(Cq^8 E_\eta B\)，直接保留即为 S1 的第二项。以后均在坏边删去的插值上工作。固定一根边 \(e\)，在 Blocks 取块时可用距 \(e\) 至多 12 的边。已知
\[
 \int_A DU=t\int_A D^2,\qquad U=U_0+tD,\qquad
 D=D_4+D_6+O(w^8).
\]
积分 \(D U_0^2\) 为零。\(D_4+D_6\) 同时在 \(Y_e\mapsto-Y_e\) 下变号，故 \(\int_A D^3=O(w^{16})\)。还须算 \(2t\int_A D^2 U_0\)。

在块内把 \(U_0\) 展开到六次。把含 \(e\) 的各只四环、六环的边的并集 \(A_0\) 放在揭示的最后。先揭示 \(A\setminus A_0\) 产生密度 \(1+O(w^4)\)。对同一记录，在 \(x_e=0\) 时与 \(Y_e\) 无关，最后各环都不走 \(e\)。对仅用 \(A_0\) 的 Haar 居中试词 \(V\)，
\[
 \int_A VU_0 =
 \sum_{\substack{c\subset A,\ e\notin c\\ |c|=4,6}}
       t^{|c|}\bar v_c\int_A VZ_c+O(w^8\|V\|_\infty).
\]
确实所有碰 \(A_0\) 的短环都在 \(A\) 内，按最后一边出现一次。早期密度的 \(O(w^4)\) 与一次项相乘后为 \(O(w^8)\)，常数项对 \(V\) 为零。完全在 \(A\setminus A_0\) 的环在右边可补入。用 \(V=(D_4+D_6)^2\) 减其均值，得到
\[
 \int_A DU^2
 =2t\sum_{i,j\ni e,\ k\not\ni e}
      t^{|i|+|j|+|k|-2}\bar v_i\bar v_j\bar v_k
                      E_Q[Z_i Z_j Z_k]+O(w^{16}).
\]
所有环长为四或六，且为有序三元组。只保留总长不超过十四的项。逐边乘中心负号迫使每条使用的边恰好出现两次。于是任意两环的对称差为第三环。三只方环需两张不同方环共两条边，不可能。两方一六恰为 \(\mathcal T\)。把共边本身与其余两条三步路积看成三个独立 Haar，得三迹积分 \(1/2\)。每个七边并集中的任意一边都恰在两个环内，\(i,j\) 排序有两份，故
\[
 \int_A DU^2=2t^{13}\!\!\sum_{\mathcal T:\ e\ \text{在并集中}}\!\!
                 \bar v_f\bar v_{f'}\bar v_h+O(w^{16}).
\]
将该式乘以 \(H^3 F'''(H)/2\)。常数项积分为零，线性项与高斯导数的每边误差 \(O(w^{16}W(H))\) 已在 Blocks 控制，三次余项由 \(|U|+|D|=O(w^4)\) 给同样上端。最后 \(H\) 改成 \(L_t\)、\(\bar v_c\) 换为 \(m_c(t)\)，因为 \(m_c(t)=\bar v_c+O(w^{|c|+4})\)，每边误差至多 \(O(w^{18}W(H))\)。对边求和，恰得系数七。按正期望或常数一作分母并积分，证 S1。

## S2　正向熵的系数无需网格体积限制

写 \(R_{46}\) 为 \(\mathcal L_{46}\) 相对标准高斯的混合律。对 [Higher](Higher.md) 的 Wilson 粗表，
\[
 \boxed{\quad D(P\Vert Q)=D(R_{46}\Vert\gamma)-4S+o(S).\quad}         \tag{S2}
\]
这是对保留真均值混合的**差**求首项。右侧并非只取 \((I+J)/2\)。

取 \(F=x\log x,W=x\)，此时 \({\bf T}_F=E F\) 不取对数。虽然 \(F'\) 无统一上界，Blocks 中每个单边微分在其余坐标固定后都减去一个常数，二阶及以上满足 \(|x^k F^{(k)}(x)|\le C x\)。每个 \(t\) 上 \(E L_t=1\)。坏边段的 \(E_\eta B\) 甚至就是 \(E_\mu B\)。所以 S1 原样适用，\(L_t^3 F'''(L_t)=-L_t\)。由后验的边际恒等式及 D1，每个 \(c\) 都有
\[
 E[L_t |m_c(t)-2\rho_c|]\le E_\mu|v_c-2\rho_c|\le C\delta\rho_c .
\]
在三项乘积逐个替换，其他两项由 H3 给绝对值上界，无须后验独立。故 \(E L_t\sum_{\mathcal T}m_fm_{f'}m_h=8S+O(\delta S)\)。积分 \(7\int_0^1t^{13}dt=1/2\)，得 S2。对等长 \(d\) 维网格，\(S=N\binom{2(d-1)}2 w^{14}\)，因每条边参与 \(2(d-1)\) 张面，每对面只在一边相遇。

若另有 \(I\delta=o(S)\)，则链式法则及以 \(N(Ev,\mathrm{Id})\) 为比较律给
\[
 D(R_{46}\Vert\gamma)=\tfrac12 E\|v\|^2
       -I(v;G+v)=\tfrac12(I+J)+O(\delta I),
\quad
 I(v;G+v)\le\tfrac12 E\|v-Ev\|^2.
\]
这里信息符号 \(I(v;G+v)\) 与尺度 \(I\) 按有无自变量区分。因而此更短窗内正向熵本身为 \((I+J)/2-4S+o(S)\)，不限制 \(I\) 的大小。举例等距时只需 \(\tau e^{9g\tau}=o(\sqrt\beta)\)。

## S3　逆向熵需要检查典型记录

下式在 \(I=O(1)\)，或 \(I\to\infty\) 且 \(I\le (2-\epsilon)\log(1/\delta)\)（固定 \(\epsilon>0\)）时成立，
\[
 \begin{aligned}
 D(Q\Vert P)&=D(\gamma\Vert R_{46})-8S+o(S),\\
 \log E_Q L^a&=\log E_\gamma\mathcal L_{46}^a+
                    4a(a-1)(a-2) S+o(S),\quad 0\le a\le1 .
 \end{aligned}                                                       \tag{S3}
\]
在这个范围也可把 S1 赔率式的三个 \(m\) 换为 \(2\rho\) 而保留外层赔率权。证明如下。令
\[
 T(o)=\frac1S\sum_{\mathcal T}\rho_f\rho_{f'}\rho_h
       \sum_{c\in\{f,f',h\}}|v_c/(2\rho_c)-1|.
\]
有 \(0\le T\le C,\ E_\mu T\le C\delta\)。令 \(\widehat T\) 是同一插值下后验，故 \(E L_t\widehat T\le C\delta\) 一致于 \(t\)。

给固定记录，删坏边的插值本身也满足 Blocks 第 2 节的局部消元。将该节的积分上端从一改为任意 \(t\)，取固定 \(p>0\) 的 \(F(x)=x^{-p}\)，用单个确定均值的高斯积分及 Jensen 得
\[
 \log E L_t^{-p}\le
 \tfrac{p(1+p)}2 (1+C\delta)^2(I+J)+O_p(Nw^{14}).
\]
若 \(I\to\infty\)，取固定小 \(\alpha>0\) 使 \((1/2+\alpha)(2-\epsilon)<1\)，设 \(l=\exp[-(1/2+\alpha)I]\)。取 \(p<2\alpha\)，Markov 给 \(\Pr\{L_t<l\}=o(1)\)，且 \(\delta/l=o(1)\)。在 \(I=O(1)\) 时改用 \(l=\sqrt\delta\)。

三种权 \(W\) 都非降且 \(W(x)/x\) 非增。在 \(\{L_t<l\}\) 上用 \(W(l)\) 上控，在另一侧用 \(L_t W(l)/l\) 上控，分母至少 \(W(l)\Pr\{L_t\ge l\}\)。因此
\[
 \frac{E W(L_t)\widehat T}{E W(L_t)}\le
 C\frac{\Pr(L_t<l)+\delta/l}{\Pr(L_t\ge l)}=o(1).
\]
由逐项替换即得 S3。S3 的逆向熵系数与 S2 差一个二倍因子，对照 Blocks 末节的两面模型。若 \(I\) 可比或大于临界值以上，保留 S1 或单独证明 \(\widehat T\) 在对应试验下小，不能仅用 N5 的指数首项代替。

