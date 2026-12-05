# 条件得分接口的独立冷审

日期：2026-12-04

审阅性质：冷审。本文只依据题面接口和本轮给出的候选强化式独立重推，未读取工作区其他报告或上游证明。本文审的是条件算子命题；**本文不是 Wilson 理论的构造证明，也不是质量隙证明。**

## 1. 审阅结论

在第 2 节明确列出的时间协方差、共同平稳移位与可积性假设下，题面的原主不等式、原滤波表达式、谱阈值推论、最优系数的能量闭包以及旧表物理能量的可加性均成立。没有发现需要先假设谱隙、条件矩阵可逆或一致条件数的步骤。

原式可以加强。记
$$
D_b=I-P^b,\qquad \Phi(M)=\mathbb E[H^*M^\dagger H].
$$

已独立核实的三个层级为：

| 层级 | 适用整数 | 条件矩阵 \(M\) | 滤波函数 \(k(t)\) |
|---|---:|---|---|
| 题面原式 | \(b\ge1\) | \(\left(1-\frac1{2b}\right)G+\frac3{2b}C\) | \(\frac{2bt}{(2b-1)t+3}\) |
| 交替频率，加零频得分正性 | \(b\ge1\) | \(\left(1-\frac1{2b}\right)G+\frac1bC\) | \(\frac{2bt}{(2b-1)t+2}\) |
| 两个频率的联合 Gram 配对 | \(b\ge2\) | \(\left(1-\frac1b\right)G+\frac1bC\) | \(\frac{bt}{(b-1)t+1}\) |

每一行都给出
$$
W^*D_bW\succeq\Phi(M).
$$

目前可统一采用的最强已核版本为
$$
M_b^{\rm audit}=
\begin{cases}
\frac12G+C,&b=1,\\[2mm]
\left(1-\frac1b\right)G+\frac1bC,&b\ge2.
\end{cases}
$$

“最强已核”仅比较本表三个候选式，不宣称已完成所有可能条件下的最优常数问题。

## 2. 必须写进正式声明的假设

设中央 Hilbert 空间为 \(\mathcal H=L^2(\pi;\mathbb C)\)。将有限列中央观测 \(W=(W_1,\ldots,W_m)\) 看成从 \(\mathbb C^m\) 到 \(\mathcal H\) 的列算子，故 \(W^*W\) 表示 Hilbert Gram 矩阵，而非未取期望的逐点矩阵。

需要明确以下条件。

1. **全部时间协方差由 \(P\) 给出。** 对任意中央 \(g,h\in\mathcal H\) 及整数 \(i\)，
   $$
   \mathbb E[\overline{g(X_0)}h(X_i)]
   =\langle g,P^{|i|}h\rangle,\qquad 0\le P=P^*\le I.
   $$
   平稳可逆 Markov 链具有这一性质。若“转移 \(P\)”仅指一阶条件期望，而未包含 Markov 性或上述全部滞后协方差规则，后面的时间窗口推导没有充分输入。应把该规则明列为所使用的 Wilson 时间真空接口；本文不证明这一物理接口成立。

2. **共同平稳移位。** \(S_t,X_t,\mathcal B_t\) 及 \(f(\mathcal B_t)\) 来自同一平稳双侧移位规则。题面以时刻 0 为中心的 Ward 恒等式和得分协方差条件，因此可平移到任意中心时刻。仅有 \(X_t\) 平稳而没有得分的联合平稳性，不足以使用得分 Toeplitz 窗口。

3. **有限维与可积性。** \(p,m<\infty\)，\(S_0\in L^2(\mathbb C^{1\times p})\)，\(W_j\in\mathcal H\)，且 \(\mathcal B_0\subset\sigma(X_0)\)。旧表相加结论还要求 \(O\) 有有限列、各列属于 \(\mathcal H\) 并为 \(\mathcal B_0\)-可测。

4. **整个有界系数类的接口。** 对每个有界 \(\mathcal B_0\)-可测系数 \(f\)，令 \(s_f=S_0f\)、\(y_f=Yf\)，并按上述规则平移。题面的
   $$
   \mathbb E[s_f\mid\mathcal B_0]=0,\qquad
   \mathbb E[\overline{s_{f,0}}g(X_i)]
   =\mathbf1_{\{i=0\}}\langle y_f,g\rangle
   $$
   对所有中央 \(g\in\mathcal H\) 成立；得分与得分的协方差在 \(|i|\ge2\) 时为零。该要求是关于协方差的有限支撑，不要求概率意义上的一依赖或独立性。

不需要另加遍历性、质量隙、\(C\) 或 \(G\) 正定性、统一秩、统一最小特征值，也不需要 \(P\) 保持 \(\mathcal B_0\)-可测子空间。以下所有条件矩阵恒等式均取几乎处处版本。

## 3. 条件矩阵的支撑与可测性

写
$$
Y=\mathbb E[S_0\mid X_0],\quad
C=\mathbb E[S_0^*S_0\mid\mathcal B_0],\quad
G=\mathbb E[Y^*Y\mid\mathcal B_0],
$$
$$
H=\mathbb E[Y^*W\mid\mathcal B_0],\qquad
A_{\mathcal B}=\mathbb E[W^*W\mid\mathcal B_0],\qquad
A=\mathbb E[A_{\mathcal B}].
$$

条件 Jensen 与条件 Gram 正性给出
$$
0\preceq G\preceq C,\qquad
\begin{pmatrix}G&H\\H^*&A_{\mathcal B}\end{pmatrix}\succeq0.
$$
因此
$$
\operatorname{ran}H\subseteq\operatorname{ran}G
\subseteq\operatorname{ran}C,\qquad
H^*G^\dagger H\preceq A_{\mathcal B}.
\tag{3.1}
$$

这是有限维奇异 Gram 矩阵的 Schur 补结论：若 \(u\in\ker G\)，沿向量 \((tu,v)\) 的二次式对任意复数 \(t\) 均非负，迫使 \(u^*Hv=0\)；再在 \(\operatorname{ran}G\) 上完成平方即可。

条件矩阵为有限维可测矩阵，其支撑投影、平方根和 Moore–Penrose 伪逆均为矩阵的 Borel 函数，可选择可测版本。小特征值可以趋于零，秩可以随 \(\mathcal B_0\) 改变。伪逆在每个有限矩阵纤维上仍有有限条目，不要求其条目无权 \(L^2\) 可积。

## 4. 先处理不变核

先固定有界系数 \(f\)。若 \(u\in\ker(I-P)\)，则
$$
\mathbb E|u(X_0)-u(X_1)|^2
=2\|u\|^2-2\operatorname{Re}\langle u,Pu\rangle=0.
$$
故 \(u(X_0)=u(X_1)\) 几乎处处。用 Ward 恒等式的 \(i=0,1\) 两种情形，
$$
\langle y_f,u\rangle
=\mathbb E[\overline{s_{f,0}}u(X_0)]
=\mathbb E[\overline{s_{f,0}}u(X_1)]=0.
\tag{4.1}
$$

于是 \(y_f\perp\ker(I-P)\)。由于 \(P\) 的谱在 \([0,1]\)，对每个整数 \(b\ge1\)，
$$
\ker D_b=\ker(I-P).
$$

本文的 \(D_b^{-1/2}\) 一律表示约化谱逆：在正谱上取 \(d^{-1/2}\)，在零谱上取零，并使用相应闭算子定义域。表达式
$$
\langle y_f,D_b^\dagger y_f\rangle
$$
只作二次型记号，准确含义为 \(\|D_b^{-1/2}y_f\|^2\)。不要求 \(y_f\) 属于更强的算子定义域 \(\operatorname{Dom}(D_b^\dagger)\)。下一节由窗口 Gram 证明所需半逆定义域性质，未先假定谱隙。

## 5. 交替时间 Gram 的独立推导

先取单列系数 \(f\)，记
$$
c_f=\mathbb E|s_f|^2=\mathbb E[f^*Cf],\quad
g_f=\|y_f\|^2=\mathbb E[f^*Gf],\quad
r_f=\mathbb E[\overline{s_{f,0}}s_{f,1}].
$$

取偶数 \(n\)，令
$$
A_n^-=\frac1{\sqrt n}\sum_{j=0}^{n-1}(-1)^js_{f,j},\qquad
B_n^-(g)=\frac1{\sqrt n}\sum_{j=0}^{n-1}(-1)^jg(X_j).
$$
平稳性、得分协方差有限支撑及 Ward 恒等式给出
$$
\mathbb E|A_n^-|^2
=c_f-\left(1-\frac1n\right)(r_f+\overline{r_f}),\qquad
\mathbb E[\overline{A_n^-}B_n^-(g)]=\langle y_f,g\rangle.
$$

中央窗口谱核为
$$
F_n^-(x)
=1+2\sum_{k=1}^{n-1}\left(1-\frac kn\right)(-x)^k
=\frac{1-x}{1+x}
+\frac{2x(1-x^n)}{n(1+x)^2}.
\tag{5.1}
$$
该式在偶数 \(n\) 时对全部 \(x\in[0,1]\) 成立，特别地 \(F_n^-(1)=0\)。余项至多 \(1/(2n)\)，故在整个谱区间上一致收敛到
$$
K_-=\frac{I-P}{I+P}.
$$

把 \(\mathbb E|A_n^--B_n^-(g)|^2\ge0\) 取极限，得到对每个 \(g\in\mathcal H\)，
$$
2\operatorname{Re}\langle y_f,g\rangle-\langle g,K_-g\rangle
\le B_{\pi,f},\qquad
B_{\pi,f}=c_f-r_f-\overline{r_f}.
\tag{5.2}
$$

取
$$
g_\varepsilon=
\mathbf1_{\{P\le1-\varepsilon\}}\frac{I+P}{I-P}y_f.
$$
每个固定 \(\varepsilon>0\) 的乘子有界。由 (5.2)，
$$
\left\langle y_f,\mathbf1_{\{P\le1-\varepsilon\}}
\frac{I+P}{I-P}y_f\right\rangle\le B_{\pi,f}.
$$
利用 (4.1) 再作单调极限，得到
$$
2\|D_1^{-1/2}y_f\|^2-g_f
=\left\langle y_f,\frac{I+P}{I-P}y_f\right\rangle
\le B_{\pi,f}.
\tag{5.3}
$$
这同时证明 \(y_f\in\operatorname{Dom}(D_1^{-1/2})\)。

题面原式可用简单 Cauchy–Schwarz 界
$$
|r_f|\le c_f,\qquad B_{\pi,f}\le3c_f
$$
推出。完整时间窗口还给出更好常数。令
$$
A_n^+=\frac1{\sqrt n}\sum_{j=0}^{n-1}s_{f,j}.
$$
则
$$
0\le\lim_{n\to\infty}\mathbb E|A_n^+|^2
=B_{0,f}:=c_f+r_f+\overline{r_f}.
$$
从而 \(B_{\pi,f}=2c_f-B_{0,f}\le2c_f\)，因此
$$
\boxed{\ \|D_1^{-1/2}y_f\|^2\le\frac12g_f+c_f.\ }
\tag{5.4}
$$

以上未把协方差有限支撑误用为独立性。对矩阵系数，应用于 \(f\xi\) 并遍历确定向量 \(\xi\)，即可得到相应 Loewner 不等式。

## 6. 两个频率的联合 Gram 配对

本节核实本轮新增的候选强化式，尤其处理零频率在 \(P=1\) 处的无限方差。

令
$$
B_n^+(g)=\frac1{\sqrt n}\sum_{j=0}^{n-1}g(X_j).
$$
其中央谱核在 \(x<1\) 时为
$$
F_n^+(x)=\frac{1+x}{1-x}
-\frac{2x(1-x^n)}{n(1-x)^2},
$$
而 \(F_n^+(1)=n\)。因此不能无条件声称该核在全谱上有有限极限。

正确做法是先只选 \(g=\mathbf1_{\{P\le1-\varepsilon\}}g\)，再令 \(n\to\infty\)。在截断谱区间上 \(F_n^+\) 一致收敛到
$$
K_+=\frac{I+P}{I-P}.
$$
Gram 残差给出
$$
2\operatorname{Re}\langle y_f,g\rangle-\langle g,K_+g\rangle
\le B_{0,f}.
$$
现选取
$$
g_\varepsilon=\mathbf1_{\{P\le1-\varepsilon\}}K_-y_f,
$$
得到
$$
\left\langle y_f,\mathbf1_{\{P\le1-\varepsilon\}}K_-y_f\right\rangle
\le B_{0,f}.
$$
令 \(\varepsilon\downarrow0\)，并将 \(K_-\) 在 \(P=1\) 处定义为零，得到
$$
\left\langle y_f,\frac{I-P}{I+P}y_f\right\rangle\le B_{0,f}.
\tag{6.1}
$$

这里没有对核上的无限方差进行代数相消，也没有先把无界协方差核当成有界算子再取伪逆。

将 (5.3) 与 (6.1) 相加并除以 2，
$$
\left\langle y_f,\frac{I+P^2}{I-P^2}y_f\right\rangle
\le\frac{B_{\pi,f}+B_{0,f}}2=c_f.
$$
等价地，
$$
\boxed{\ 2\|D_2^{-1/2}y_f\|^2-g_f\le c_f.\ }
\tag{6.2}
$$

## 7. 从时间 Gram 到各整数 \(b\)

### 7.1 对所有 \(b\ge1\) 的插值

对 \(0\le x<1\)，
$$
\frac1{1-x^b}
\le1-\frac1b+\frac1{b(1-x)}.
\tag{7.1}
$$
证明只需消去分母并使用
$$
\bigl(b-(b-1)x\bigr)\sum_{j=0}^{b-1}x^j
=b+\sum_{j=1}^{b-1}x^j-(b-1)x^b\ge b.
$$

将 (7.1) 与 (5.3) 的粗界 \(B_{\pi,f}\le3c_f\) 组合，
$$
\|D_b^{-1/2}y_f\|^2
\le\left(1-\frac1{2b}\right)g_f+\frac3{2b}c_f.
\tag{7.2}
$$
将 (7.1) 与 (5.4) 组合，则
$$
\|D_b^{-1/2}y_f\|^2
\le\left(1-\frac1{2b}\right)g_f+\frac1bc_f.
\tag{7.3}
$$

### 7.2 对所有 \(b\ge2\) 的两频率强化

对实数 \(b\ge2\) 及 \(0\le x<1\)，
$$
\frac{x^b}{1-x^b}\le\frac2b\frac{x^2}{1-x^2}.
\tag{7.4}
$$
令 \(q=x^2\)、\(r=b/2\ge1\)，则
$$
1-q^r=\int_q^1r u^{r-1}\,du
\ge r q^{r-1}(1-q),
$$
直接给出 (7.4)，端点按连续性处理。因此
$$
\frac1{1-x^b}\le1-\frac2b+\frac2b\frac1{1-x^2}.
$$
与 (6.2) 组合得到
$$
\boxed{\ 
\|D_b^{-1/2}y_f\|^2
\le\left(1-\frac1b\right)g_f+\frac1bc_f,\qquad b\ge2.
\ }
\tag{7.5}
$$
不能把 (7.5) 直接外推到 \(b=1\)，该情形保留 (5.4)。

综上，对各自适用范围中的 \(M=aG+cC\)，均有
$$
(D_b^{-1/2}Yf)^*(D_b^{-1/2}Yf)
\preceq\mathbb E[f^*Mf].
\tag{7.6}
$$

## 8. \(C\)-能量闭包与半逆闭算子

定义
$$
\mathcal F_C
=\{f:\ f\text{ 为 }\mathcal B_0\text{-可测},
\ \mathbb E\operatorname{tr}(f^*Cf)<\infty\}
/\{f:C^{1/2}f=0\}.
$$

它等距识别为闭子空间
$$
\{v\in L^2(\mathcal B_0;\mathbb C^{p\times m}):\Pi_Cv=v\},
\qquad v=C^{1/2}f,\quad \Pi_C=C^\dagger C.
$$
反向代表取 \(f=C^{\dagger/2}v\)。因此这确实是完整的能量闭包。若 \(f\in\mathcal F_C\)，则
$$
f_n=f\,\mathbf1_{\{\|f\|_{\rm F}\le n\}}
$$
有界且在 \(C\)-能量中收敛到 \(f\)。

因为 \(G\preceq C\)，
$$
\|S(f_n-f)\|_2^2
=\mathbb E\operatorname{tr}[(f_n-f)^*C(f_n-f)]\to0,
$$
$$
\|Y(f_n-f)\|_2^2
\le\mathbb E\operatorname{tr}[(f_n-f)^*C(f_n-f)]\to0.
$$

Ward 配对、条件均值为零及得分协方差恒等式均通过 \(L^2\) 连续性延伸到 \(\mathcal F_C\)，各时刻的收敛由共同平稳性保证。

条件 Cauchy–Schwarz 还给出
$$
\|f^*H\|_{\rm F}
\le\bigl(\operatorname{tr}(f^*Gf)\bigr)^{1/2}
   \bigl(\operatorname{tr}A_{\mathcal B}\bigr)^{1/2}.
$$
所以 \(f^*H\) 可积，且 \(f_n\to f\) 的 \(C\)-能量收敛蕴含
\(\mathbb E[f_n^*H]\to\mathbb E[f^*H]\)。由有界截断可严格延伸
\(\mathbb E[f^*H]=(Yf)^*W\)，不需要直接把无界系数移入条件期望。

对各个 \(M=aG+cC\)，
$$
cC\preceq M\preceq(a+c)C,\qquad c>0.
$$
由 (7.6) 应用于 \(f_n-f_k\)，\(D_b^{-1/2}Yf_n\) 为 Cauchy 列。约化半逆 \(D_b^{-1/2}\) 是闭算子，且 \(Yf_n\to Yf\)，所以
$$
Yf\in\operatorname{Dom}(D_b^{-1/2}),\qquad
D_b^{-1/2}Yf_n\to D_b^{-1/2}Yf.
$$
因此 (7.6) 对整个 \(\mathcal F_C\) 成立。这个闭算子步骤处理了无谱隙时不能直接交换的逆算子极限。

## 9. 条件伪逆、\(T,R,Z\) 与滤波

所有对象先逐纤维定义：
$$
T=C^{\dagger/2}GC^{\dagger/2},\quad
R=C^{\dagger/2}H,\quad Z=T^{\dagger/2}R.
$$
由第 3 节，
$$
0\preceq T\preceq\Pi_C,\qquad
\operatorname{ran}R\subseteq\operatorname{ran}T.
\tag{9.1}
$$
特别地 \(T\) 的谱在 \([0,1]\)，且 \(R=T^{1/2}Z\)。

精确身份为
$$
Z^*Z=R^*T^\dagger R=H^*G^\dagger H\preceq A_{\mathcal B}.
\tag{9.2}
$$
为核查非交换情形，令 \(L=G^\dagger H\)，则
$$
R=TC^{1/2}L,
$$
故
$$
R^*T^\dagger R
=L^*C^{1/2}TT^\dagger TC^{1/2}L
=L^*GL=H^*G^\dagger H.
$$
于是 \(\mathbb E[Z^*Z]\preceq A\)，可测 \(Z\) 确实属于所需 \(L^2\) 空间。

对于 \(M=aG+cC\)，
$$
M=C^{1/2}(aT+c\Pi_C)C^{1/2}.
$$
因 \(c>0\)，\(M\) 与 \(C\) 的核相同。在 \(\operatorname{ran}C\) 上作通常逆，或核对 Moore–Penrose 条件，得到
$$
M^\dagger=C^{\dagger/2}(aT+c\Pi_C)^\dagger C^{\dagger/2}.
$$
因此
$$
H^*M^\dagger H
=R^*(aT+cI)^{-1}R
=Z^*\,\frac{T}{aT+cI}\,Z.
\tag{9.3}
$$

这里没有使用一般情况下错误的乘积伪逆公式，也没有假设 \(C,G\) 可交换。式中 \(I\) 可用全空间单位阵，因为左右的 \(R\) 已位于 \(C\) 支撑内。在 \(C=0\) 的纤维上，\(G=H=T=R=Z=0\)，所有式子取零。

由 (9.3) 得第 1 节三个滤波函数。因 \(t\in[0,1]\)，分别还有
$$
\Phi(M_{\rm orig})\preceq\frac b{b+1}A,\quad
\Phi(M_{\pi})\preceq\frac{2b}{2b+1}A,\quad
\Phi(M_{\rm two})\preceq A.
\tag{9.4}
$$
所需期望有限，不依赖伪逆的无权可积性。

## 10. 主不等式与最优系数

设 \(V=D_b^{1/2}W\)、\(J_bf=D_b^{-1/2}Yf\)。核的处理及谱计算保证
$$
(J_bf)^*V=(Yf)^*W=\mathbb E[f^*H].
\tag{10.1}
$$
由 \((V-J_bf)^*(V-J_bf)\succeq0\) 及 (7.6)，对每个 \(f\in\mathcal F_C\)，
$$
W^*D_bW\succeq
\mathbb E[f^*H+H^*f-f^*Mf].
\tag{10.2}
$$

取
$$
f_{\rm opt}=M^\dagger H.
$$
支撑结论给出 \(Mf_{\rm opt}=H\) 及
$$
f_{\rm opt}^*Mf_{\rm opt}=H^*M^\dagger H.
$$
由 \(M\succeq cC\) 和 (9.4)，
$$
\mathbb E[f_{\rm opt}^*Cf_{\rm opt}]
\preceq\frac1c\Phi(M)<\infty.
\tag{10.3}
$$
故该系数属于允许的 \(C\)-能量闭包。原式给出题面要求的
$$
\boxed{\ 
\mathbb E[f_{\rm opt}^*Cf_{\rm opt}]
\preceq\frac{2b}{3}\Phi(M_{\rm orig}).
\ }
$$
两个加强版本的相应常数均为 \(b\)。不必要求
\(\mathbb E\|f_{\rm opt}\|_{\rm F}^2<\infty\)。

将 \(f_{\rm opt}\) 代入 (10.2)，即得
$$
\boxed{\ W^*D_bW\succeq\Phi(M).\ }
\tag{10.4}
$$

“最优”的精确含义是同时最大化该矩阵二次对偶式：
$$
\Phi(M)-\mathbb E[f^*H+H^*f-f^*Mf]
=\mathbb E[(f-f_{\rm opt})^*M(f-f_{\rm opt})]\succeq0.
$$
它在商空间 \(\mathcal F_C\) 中唯一。不声称主不等式左侧对任意 \(W\) 均等于 \(\Phi(M)\)，也不声称该下界在一切可能方法中最优。

## 11. 谱质量阈值

设 \(\tau>0,\eta\ge0\)，且额外假设
$$
\mathbb E[Z^*\mathbf1_{\{T\ge\tau/b\}}Z]\succeq\eta A.
\tag{11.1}
$$
三个滤波函数在 \(t\ge0\) 上均递增。原式满足
$$
k_{\rm orig}(\tau/b)
=\frac{2\tau}{(2-1/b)\tau+3}\ge\frac{2\tau}{2\tau+3}.
$$
因此题面结论成立：
$$
\boxed{\ W^*D_bW\succeq\frac{2\tau}{2\tau+3}\eta A.\ }
\tag{11.2}
$$

对于交替频率加强版，
$$
k_\pi(\tau/b)
=\frac{2\tau}{(2-1/b)\tau+2}\ge\frac{\tau}{\tau+1};
$$
对于 \(b\ge2\) 的两频率版，
$$
k_{\rm two}(\tau/b)
=\frac{\tau}{(1-1/b)\tau+1}\ge\frac{\tau}{\tau+1}.
$$
两个加强版本均给出
$$
\boxed{\ W^*D_bW\succeq\frac{\tau}{\tau+1}\eta A.\ }
\tag{11.3}
$$

若 \(\tau/b>1\)，谱投影为零；当 \(\eta>0\) 时，假设 (11.1) 本身强迫 \(A=0\)。该边界情形无矛盾。

(11.1) 是额外的谱质量输入。本文没有证明它对 Wilson 目标族、体积极限或连续极限一致成立。

## 12. 与旧表物理能量相加

令 \(O\) 为任意有限列、\(\mathcal B_0\)-可测的中央 \(L^2\) 旧表，记
$$
D=D_b,\quad F=D^{1/2}O,\quad
B_O=F^*F=O^*DO,\quad U=F^*D^{1/2}W=O^*DW.
$$
由 \(\mathbb E[S_f\mid\mathcal B_0]=0\)，
$$
O^*Yf=\mathbb E[O^*S_f]=0.
$$
又因 \(Yf\) 位于约化半逆定义域并与 \(\ker D\) 正交，
$$
F^*J_bf=(D^{1/2}O)^*(D^{-1/2}Yf)=O^*Yf=0.
\tag{12.1}
$$
不需要 \(D\) 与条件期望可交换，也不需要 \(D\) 保持旧信息子空间。

有限列 \(F\) 的范围闭，令
$$
\Pi_F=F B_O^\dagger F^*
$$
为其正交投影。由 \(\ker B_O=\ker F\)，自动有
$$
\operatorname{ran}U\subseteq\operatorname{ran}B_O.
$$
旧表伪逆表达式没有遗漏支撑条件，且
$$
(D^{1/2}W)^*\Pi_F(D^{1/2}W)=U^*B_O^\dagger U.
$$

用残差 \(V_0=(I-\Pi_F)D^{1/2}W\) 替代第 10 节的 \(V\)。由 (12.1)，
\((J_bf)^*V_0=\mathbb E[f^*H]\)，故相同的对偶证明给出
$$
\boxed{\ 
W^*DW\succeq U^*(O^*DO)^\dagger U+\Phi(M).
\ }
\tag{12.2}
$$

这正是所要求的可加性，对所有已验证的 \(M\) 均成立。若旧表不为共同 \(\mathcal B_0\)-可测，则 (12.1) 未由题面保证，不能无条件保留相加结论。若推广到无限列旧表，需要另用闭子空间投影和适当的算子定义域说明；本文没有把有限矩阵伪逆公式直接用于该情形。

## 13. 独立常数核对例

取平稳实 Gaussian AR(1) 链，\(\mathbb E[X_0X_i]=\rho^{|i|}\)，\(0\le\rho<1\)，共同旧信息平凡，\(p=m=1\)。定义
$$
S_t=\frac{(1+\rho^2)X_t-\rho(X_{t-1}+X_{t+1})}{1-\rho^2}.
$$
直接计算协方差可得
$$
\mathbb E[S_0X_i]=\mathbf1_{\{i=0\}},\quad
Y=X_0,\quad G=1,\quad C=\frac{1+\rho^2}{1-\rho^2},
$$
$$
\mathbb E[S_0S_1]=-\frac{\rho}{1-\rho^2},\qquad
\mathbb E[S_0S_i]=0\quad(|i|\ge2).
$$

联合 Gaussian 的条件期望为
\(\mathbb E[S_0\mid X_i]=\mathbf1_{\{i=0\}}X_i\)，故 Ward 条件对任意中央 \(L^2\) 函数成立，不局限于线性测试。该 Gaussian 转移族满足 \(P_aP_b=P_{ab}\)，且每个 \(P_a\) 自伴、为 \(L^2\) 收缩；于是 \(P_\rho=(P_{\sqrt\rho})^2\)，直接验证 \(0\le P_\rho\le I\)。

取 \(W=X_0\)、\(b=2\)。两频率版给出
$$
M_2=\frac12G+\frac12C=\frac1{1-\rho^2},\qquad
\Phi(M_2)=1-\rho^2=W^*(I-P^2)W.
$$
所以 \(b=2\) 的两频率常数可达到等号，提供了符号、系数与伪逆方向的一致性检查。

## 14. 审阅边界与建议

正式声明应显式包含第 2 节的全部滞后协方差规则和共同平稳移位，明确逆算子的出现均为约化二次型意义，并把系数空间写成 \(C\)-能量闭包。旧表相加项应明确限定为共同旧信息下的有限列 \(L^2\) 表。

在这些边界内，原命题通过冷审。可采用第 1 节加强版本；原弱式仍正确。条件伪逆、秩变化、无谱隙和最优系数无权不可积均不构成漏洞，前提是按本文的支撑与闭算子步骤处理。

本报告没有验证 Wilson 时间真空的实际存在、得分接口对具体模型的成立、谱质量假设的统一性，或任何连续极限与体积极限。因此本文只完成条件接口的数学核查，**不是 Wilson 或质量隙证明**。本轮只写入此审阅文件，未读取其他报告，未修改 GitHub，也未开展新的物理生产构造。

