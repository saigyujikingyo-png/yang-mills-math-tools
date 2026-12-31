# 同四体积的一对普通长方体与立方体

本页给出一项长时的充分条件和无条件余项公式。只取指定历史的一张相容第二层实表，在 [来源及限序](../physical-seed89/SOURCES.md) 的前提下工作。没有采用连续极限中的各向异性调参，也没有假设斜圆在旋转后等于普通圆。

令 \(t=u_0e^x\)，固定 \(u_0>0\)。取任一固定 \(L>1\)，令
\[
 h=\tfrac14\log L,\quad A=\tfrac14(L-1),\qquad
 D=A-h>0,\quad \nu=17/16,\quad p=3/\nu=48/17.
\]
对 \(F(x)=\log Z(t,t,t,t)\)，\(b(x)=t^4P(\infty,t,t,t)\)，定义普通读数
\[
 J_L(x)=\log Z(Lt,t,t,t)-F(x+h).
 \tag{1}
\]
两个盒的四体积完全相等。最便于原格使用的是 \(L=16\)，把边长为 \(n\) 的三个短边和长为 \(16n\) 的长边，换成四个 \(2n\)。每个裸参数上的真空减法、按面或按点给的归一因子逐项抵消。先固定物理形状取细化、同表扩盒极限，此后才考察 \(X\to\infty\)。

**充分条件。** 如果
\[
 \boxed{\quad
 \liminf_{X\to\infty}\frac{\displaystyle
 \sup_{0\le Y\le X}\int_0^Y J_L(x)\,dx}{\log X}
 <\frac{D}{1+2p}
 =\frac{17(L-1-\log L)}{452},\quad}
 \tag{2}
\]
则全部指定支撑相有共同正隙。也可把分子换成 \(\int_0^X(J_L)_+\)。例如 \(L=16\) 的门槛约为 \(0.45988\)。不要求 \(b\to0\)，不要求 \(J_L\) 非负。下文还给出若无共同隙，对真实长时读数必要的反向估计。尚未从原作用证明 (2)。

## 1　尺度导数和精确耗散

用同一个 \(t^3\) 空间的真空归一能级，列出全部重数。记
\[
 w_i=tE_i(t,t,t),\quad K_r=\sum_i e^{-r w_i},\quad
 M=K_1^{-1}\sum_i w_i e^{-w_i},\quad H=\log K_1+M .
\]
由 [四轴导数 (79)](../physical-seed89/CROSSING.md)，
\(F=b+\log K_1,\ F'=4(b-M),\ H=F-F'/4\)。
这里 \(H\) 是 Gibbs 熵。按 [实轴上端 (C6)](../physical-dimension86/CUBIC.md)
有 \(0\le b\le F=O_{u_0}(e^{2x})\)。
定义
\[
 \Phi_L=\log(K_L/K_1)+(L-1)M,\qquad
 W_L(x)= A F(x)-\int_0^h F(x+v)\,dv .
\]
前者是 \(e^{-w_i}/K_1\) 相对于 \(e^{-Lw_i}/K_L\) 的相对熵。
后者亦非负，事实上
\[
 W_L(x)=\int_0^h(Le^{-4v}-1)\,H(x+v)\,dv,\qquad
 \boxed{\quad W_L'(x)=J_L(x)-\Phi_L(x).\quad}
 \tag{3}
\]
前式由 \(F'-4F=-4H\) 积分可得，权的积分正好为 \(D\)。后式直接代入
\(\log Z(Lt,t,t,t)=L b+\log K_L\)。
在固定盒把时间伸长和在立方线上移动，分别出现这两个不同的导数。若只知 \(J_L\) 的上端，不可删去 \(W'_L\) 而逐点上控 \(\Phi_L\)。

有一项不需要能级间距的下端。设 \(c=L-1\)，在 \(e^{-w_i}/K_1\) 下取期望，得到
\[
 e^{\Phi_L}-1=E[e^{c(M-w_i)}-1-c(M-w_i)]
 \ \ge\ K_1^{-1}(e^{cM}-1-cM)
 \ \ge\ \tfrac12 c^2 e^{-F}M^2.
\]
第一步保留一份真空，其他项逐一非负。因此有只依赖 \(L\) 的 \(C_L<\infty\)，
\[
       \min\{1,M^2\}\le C_L e^F\Phi_L .                         \tag{4}
\]
大于一的 \(\Phi_L\) 用平凡项，小于一用 \(e^r-1\le(e-1)r\)。没有把谱的普通方差替换成压力二阶导数。

## 2　对真实压力的上端

设 \(Q(X)=W_L(0)+\sup_{0\le Y\le X}\int_0^Y J_L\)。
由 (3)，\(0\le W_L(s)\le Q(X)\) 对 \(0\le s\le X\) 成立，且
\(\int_0^X\Phi_L\le Q(X)\)。进一步有
\[
 \boxed{\quad 0\le b(s)\le F(s)
    \le Q(X)/D+C_L' e^{4s-2X}\quad(0\le s\le X).\quad}          \tag{5}
\]
常数 \(C_L'\) 可依赖表和 \(u_0\)，与 \(X\) 无关。证明如下。写
\(T f(s)=A^{-1}\int_0^h f(s+v)\,dv\)，则 \(F=W_L/A+TF\)。
常数 \(Q(X)/D\) 解右端的常数强迫，\(T(e^{4s})=e^{4s}\)。
在 \(X\le s\le X+h\) 用先验 \(F(s)\le C e^{2s}\le C e^{4s-2X}\)。
于是在 \([0,X]\) 上两边之差的正部至多其在 \([0,X+h]\) 上的上确界乘
\(h/A<1\)。这就证明了 (5)。

特别地，若某个固定长宽比有 \(J_L\le C\)，则 \(b(x)=O(1+x)\)。
若 \(J_L\le C/(1+x)\)，则 \(b(x)\le(C/D)\log(1+x)+O(1)\)。
这两项本身都不能拿来代替小压力判据。若要从同一测量估计更小的 \(b\)，可以保留 (4)：
对 \(S=\sup_{0\le s\le X/3} F(s)\)，当 \(S\ge0\) 时，
\[
 \int_0^{X/3} b(s)\,ds
 \le C_L''\big[\sqrt{X e^S Q(X)}+(1+S)e^S Q(X)+Q(X)\big]+S/4 .
 \tag{6}
\]
确实，\(\int b=\int M+\Delta F/4\)。在 \(M\le1\) 部分用 (4) 与 Cauchy 不等式。
在 \(M>1\) 部分用 \(cM=\Phi_L+\log K_1-\log K_L\le\Phi_L+F\)，其长度至多 \(C_L e^S Q(X)\)。整个估计只依赖上述两盒对数比的原函数上端。

## 3　没有共同隙时，尺度积分被迫增长

若没有共同正隙，在每个固定 \(s\) 由 [伸盒 (20)](../physical-seed89/THREE.md) 及 [短时立方 (R1)](../physical-superlinear90/RAISE.md) 得
\[
                      b(s)\ge c_0 e^{-p F(s)} .                  \tag{7}
\]
当 \(0<b\le m_0^{-3}\) 时取 \(m=b^{-1/3}\) 有
\(e K_1\ge\mathscr Z(t;mt,mt,mt)>m^\nu\)。
\(b=0\) 可把 \(m\) 任意放大而矛盾。\(b>m_0^{-3}\) 只需减小 \(c_0>0\)。
此处的 \(m_0\) 是 (R1) 的充分大绝对常数，数值暂未知。

用 (5) 取 \(S\le Q(X)/D+O(e^{-2X/3})\)。若 \(Q(X)\ge 2D\log X\) 则下述必要下端已成立。否则 \(Q(X)=O(\log X)\)。由 (6),(7) 得
\[
  c_0 X e^{-p S}/3
       \le C_L'''\big[\sqrt{X e^S(1+\log X)}
                       +e^S(1+\log X)^2\big].
\]
若 \(S\ge \tfrac12\log X\) 下端也已成立。
其余情形第二项被第一项吸收。故在无共同隙的假设下有
\[
 \boxed{\qquad
 Q(X)\ \ge\ \frac{D}{1+2p}\,[\,\log X-\log\log X\,]-O(1).
 \qquad}                                                        \tag{8}
\]
这证明 (2)，且容许次级对数的改善。把上端条件写成 \(\log t\) 的倒数时，\(X=\log(t/u_0)\)，式 (8) 的主增长是 \(\log\log(t/u_0)\)。

该证明的非矩形输入只在 (7) 使用。若只采用第 89 轮的 (21)，同理可将门槛改为 \(D/7\)。有了 (3)，可把更强的伸盒或相传递结果逐项代入。式 (2) 仍是一项真实红外输入，紫外的 \(F\) 渐近式没有给出它。
