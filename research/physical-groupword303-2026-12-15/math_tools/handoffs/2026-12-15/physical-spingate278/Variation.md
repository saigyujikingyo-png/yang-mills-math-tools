# WG5–12　用中点的原面力代替整条插值

[几何和 WG1](README.md) · [整批输出](Batch.md)

WG1 使用一路条件得分的平方积分。本页给出一处足够的测量。**在整批输出上只计算中点的条件面力，剩余费用是原粗界的三次方。** 一个端点也可用，余项为二次方。这里的面积和均按实际同一次换元计算。

## 1　正作用的逐格四阶恒等式

沿 WG1，先固定边 \(xy\)、角方向和两侧共同外部资料。给定所积键的同一原条件律，左右乘在两种插入间沿大圆走，\(s\in[0,1]\)，再按同一速度延长至任意实 \(s\)。记
\[
 \begin{split}
 \delta_e^2&=d(L_e,L'_e)^2+d(R_e,R'_e)^2,\qquad
 d_0=\beta\sum_e\delta_e^2,\\
 w_s&=Z^{-1}e^{-S_s},\qquad z_s=\partial_s\log w_s=-\partial_s S_s .
 \end{split}                                                       \tag{WG5}
\]
\(S_s\) 是原正作用在逆换元后的值，\(Z\) 不随 \(s\) 变化。外部的非相关常数可去掉。每张面只有四根键，换元后每个左右因子的 \(l\) 次导数模不超过其恒速的 \(l\) 次方。因此对 \(r\ge2\) 有
\[
 |\partial_s^r S_s|
 \le C_r\beta\sum_e\delta_e^r
 \le C_r\beta^{1-r/2} d_0^{r/2}.
                                                                    \tag{WG6}
\]
用到每根原键至多出现于六张面。大圆为两端任意选定的一条最短路，遇到对径点先确定其轴。以下取 \(\beta\ge1\)。

对 \(\int w_s=1\) 微分得 \(E_s z_s=0,\ E_s z_s^2=-E_s z_s'\)。四阶时
\[
 \boxed{\quad
 E_s\left[z_s^4+6z_s^2z_s'+3(z_s')^2+4z_s z_s''+z_s'''\right]=0 .
 \quad}                                                           \tag{WG7}
\]
由 WG6 及二阶式有 \(E_s z_s^4\le C d_0^2\)。还可对任意实数 \(u\) 用
\(\log w_{s+u}\ge\log w_s+u z_s-C_2 u^2 d_0/2\) 积分，得
\[
 E_s e^{u z_s}\le e^{C_2 u^2 d_0/2},\qquad
 E_s |z_s|^r\le C_r d_0^{r/2}\quad(r>0).                           \tag{WG8}
\]
后一式由正负指数尾积分。关键是保留整份原条件律的分母。把归一后输出的对数二导直接当成 WG6 会漏掉条件方差。

## 2　先读完整报告，再投影得分

以固定输出底写推前密度 \(p_s\)，\(F_s=\sqrt{p_s}\)。定义
\[
 a_s=E_s[z_s\mid Y],\quad b_s=E_s[z_s^2+z_s'\mid Y],\quad
 c_s=E_s[z_s^3+3z_s z_s'+z_s''\mid Y],\qquad I_s=E_s a_s^2 .
\]
输出核可有随机化，可不光滑，只有输入密度在求导。按 WB4 的换底方法在全路径共用输出底，\(p_s'/p_s,p_s''/p_s,p_s'''/p_s\) 分别为 \(a_s,b_s,c_s\)。零支撑统一置零。于是
\[
 \begin{aligned}
 F_s'&=F_s a_s/2,\\
 F_s''&=F_s(b_s/2-a_s^2/4),\\
 F_s'''&=F_s(c_s/2-3a_s b_s/4+3a_s^3/8),\\
 \|F_s'\|_2^2&=I_s/4,\qquad
 \|F_s''\|_2\le C d_0,\qquad \|F_s'''\|_2\le C d_0^{3/2}.
 \end{aligned}                                                     \tag{WG9}
\]
最后一行逐项用条件 Jensen、WG6–8。具体地 \(\|a_s\|_{L^6(p_s)}\le C\sqrt{d_0}\)，\(\|b_s\|_{L^3(p_s)}\le C d_0\)，\(\|c_s\|_{L^2(p_s)}\le C d_0^{3/2}\)。二阶余项只需 WG7。以上常数不依赖输出个数、最小输出概率或所改总键数。

令 \(H=H(\mu_0,\mu_1)=\|F_1-F_0\|_2\)。在端点展开一次，在中点分别向两边展开两次后相减，得
\[
 \boxed{\quad
 \left|H-\tfrac12\sqrt{I_0}\right|\le C d_0,\qquad
 \left|H-\tfrac12\sqrt{I_{1/2}}\right|\le C d_0^{3/2}.
 \quad}                                                           \tag{WG10}
\]
中点展开中两只二导项逐输出相消，故要用同一套试验，不可分别优化两侧输出。若 \(d_0=0\) 则三只量都是零。

对整批输出 \(Y=(Y_1,\ldots,Y_m)\)，令 \(A_r=E_s[z_s\mid Y_1,\ldots,Y_r]\)。从 \(A_0=0\) 起有
\[
         I_s=\sum_{r=1}^m E_s |A_r-A_{r-1}|^2 .                     \tag{WG11}
\]
这是同一 \(s\) 同一样本上条件期望的正交增量。可以用一条真实前缀逐个收费。若把前缀去掉改成各自边缘上的得分，EX3 所示的联合信息会被漏掉。

## 3　并入原几何

记 \(\langle\cdot\rangle_{\rm edge}\) 为 WB5 求同步边差时的同一带权积分，\(G\) 为上述几何所需的系数。例如固定数目的偏移用 \(G=B+L^{2/D}\)。WG10 直接给
\[
 \left|\sqrt{D_{\rm syn}}-
                \tfrac12\sqrt{\langle I_{1/2}\rangle_{\rm edge}}\right|
   \le C\sqrt{\langle d_0^3\rangle_{\rm edge}}.                    \tag{WG12}
\]
故若 \(G\langle d_0^3\rangle_{\rm edge}=o(1)\)，则 \(G D_{\rm syn}=o(1)\) 恰等价于 \(G\langle I_{1/2}\rangle_{\rm edge}=o(1)\)。只查一端时用 \(d_0^2,I_0\)。也可预先按场和角分组，坏组按 \(H^2\le2\) 结算，只在好组使用 WG10。坏组的边质量须乘回 \(G\)。这些比较保留带符号的条件力，其投影在原史上是否足够小需要另证。

例如 \(B\asymp L\) 且位置数固定时，若每条待查边的 \(\sum_e\delta_e^2=o(\beta^{-4/3})\)，则三次余量已合格，仍需中点得分判据。直接用 WG1 的原粗界要求 \(o(\beta^{-2})\)。这是端点间的**相对换元角平方总和**，与两端各自到恒等的费用分开。
