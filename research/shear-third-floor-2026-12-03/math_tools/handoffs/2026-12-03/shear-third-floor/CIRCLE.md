# 有限热圆内保留符号，改用二阶插入

沿用 [circle-center](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/69522b51/research/propagated-inner-arms-2026-12-03/scalar/shear_circle_center.md) 和 [有限圆](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/finite-circle-wall-2026-12-03)。同一普通 \(2n\) 圆，原端片 \((0,n)\)，外端片 \((-s,n+s)\)，\(0<2s<n\)。\(F=E[O\mid X_0,X_n]\) 中 \(O\) 只读原正弧。内积用 \(d\pi\,d\pi/Z,\ Z=\operatorname{Tr}P^{2n}\)，
\[
 K=P^n,\quad J=P^{n+2s},\quad L=P^{n-2s},\quad R=P^s\otimes P^s,\quad
 \Phi=R(KF),\quad H=\|KF\|^2,\quad t=\|\Phi\|^2 .
\]
前三个符号指密度核。外端点的实际权为 \(JL\)，两个独立副本只重抽长正弧。取 \(Q=J\) 或 \(Q=\max(J,L)\)，\(D=J-L,\ A=|\Phi|^2/Q\)。预测 \(\Phi/Q\) 对 \(F\) 的均方误差为
\(H-t+\langle D,A\rangle\)。展开后差因子为 \((Q-J)(Q-L)=0\)。取 \(Q=J\) 时才是最佳条件预测 \(G\)，其平方期望为 \(\langle L,A\rangle\)。\(t\) 在两种情形下都是 \(\langle Q,A\rangle\)。

由 \(RK=J\) 与核 Cauchy 得 \(0\le A\le C:=R(K|F|^2)\)。所以任意 \(\lambda\le1\)，
\[
 H-t+\langle D,A\rangle
 \ \le\ H-(1-\lambda)t+\langle(D-\lambda Q)_+,C\rangle.                 \tag{C1}
\]
若只知道 \(t\ge t_-\)，可在右端替换。允许负的 \(\lambda\)，保留一个严格负的已知配对。例如 \(O\equiv1,\ Q=J\) 时 \(A=C=J\)，取 \(\lambda\le\inf D/J\) 即得零误差。若知道准确 \(t\)，(C1) 在所有 \(0\le A\le C,\ \langle Q,A\rangle=t\) 的放宽中取下确界恰为上确界。证明是按 \(D/Q\) 大小填满 \(QC\) 的质量，边界取局部分数。因为 \(D/Q\le1\)，无需 \(\lambda>1\)。

在实际同圆上，令 \(Y=(X_{-s},X_{n+s})\)，则
\[
 \langle(D-\lambda Q)_+,C\rangle
 =E_\circ\!\left[\frac{(D-\lambda Q)_+(Y)}{L(Y)} |F|^2\right]
 \le E_\circ\!\left[\frac{(D-\lambda Q)_+(Y)}{L(Y)} |O|^2\right] .          \tag{C2}
\]
第一式把短弧权 \(L\) 除去。第二式利用给定原端点及外端点后，原弧内部的条件均值仍为 \(F\)。已知 \(\Phi\) 的下端可用任何真核试词 \(A_0\) 的平方完成
\[
 t\ge 2\operatorname{Re} E_\circ[\overline{A_0(Y)}O/L(Y)]-\|A_0\|^2 .
\]
因此可在二阶插入和给定密度比可控时避免四阶矩。成本是端点核比或其同向认证界。对 \(A_0=L g\)，线性项直接为 \(2\operatorname{Re}E_\circ[\bar g(Y)O]\)，平方项 \(\|Lg\|^2\) 需要相应短圆归一或上界。对 \(Q=J\)，(C2) 的权是 \([(1-\lambda)J/L-1]_+\)。若有与 \(Y\) 同条件的真似然比上界即可直接替换，不能用全圆平均迹比取代随机端点比。

全背景 \(cB_\circ\) 用 (C1) 即可。若按例外算子付费，取 \(Q=\max(J,L)\) 并另加原 \(4p_{\rm op}H\)。用真实 \(Q=J\) 的例外行则仍按原坏事件加权项处理。没有将二者的好处拼在一起。本行以端点核为条件，未从有限圆档案产生一个新的真空下端。
