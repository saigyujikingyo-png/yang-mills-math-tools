# 扣净全部单面词后，双面试词的高阶响应趋于零

沿用[第 29 轮双面构造](../corner-team/seed29-explore.md)的普通四维 SU(2) Wilson 真空次序，固定有限 \(\beta\ge2\)。\(\mathcal A\) 是时零全部位置、方向的单个基本面函数与常数的闭线性包，\(Q=1-\Pi_{\mathcal A}\)。\(P\) 是正规化时间转移。令 \(F(B)=B\) 或 \(B+T_{12}(B)/44\)，\(C=\|F\|_\infty\)，\(B'=\tau_z^2B\)。取该稿任一种 \(H_m\) 和任意固定 \(h\ge1\)。对 \(k\) 个互异正整数构成的集合 \(I\)，记
\[
 G_m q=\tfrac12\sum_{j\in I}q_j(U^{h+j}-U^{-h-j})[F(B)H_m(B')],
 \qquad S_m=\operatorname{ran}QG_m,\qquad
 Wp=\sum_{j\in I}p_jP^j(U^h-U^{-h})F(B).
\]
取 \(\delta=\operatorname{arsinh}(1/(6\beta))\)。对固定整数上界 \(b\ge\beta\)，所有充分大的偶数 m 都有
\[
 \boxed{\quad \|P\Pi_{S_m}\|=\|\Pi_{S_m}P\|
            \le K_{\beta,b,F}\sqrt{k}\,e^{-\delta m} .\quad}       \tag{1}
\]
常数与位置、时距和真空聚点无关。特别是任意两个固定正时距，甚至任意固定有限正时距表，都有
\[
 \sup_{p\ne0}\frac{\|\Pi_{S_m}QWp\|^2}{\|Wp\|^2}
   \le \frac{4C^2 k^2\beta^2 K_{\beta,b,F}^2}{\lambda}
              e^{-2\delta m}.                                    \tag{2}
\]
这里 \(\lambda\) 是上引稿 §1 的时间表下端。确实 \(\Pi_{S_m}Q=\Pi_{S_m}\)，将 W 提出一步 P 后，其余算子范数至多 \(2C\sqrt k\)。若分母也换成 \(\|QWp\|^2\)，在固定态、固定表的非零余项上仍一致趋零，因 \(QW\) 在核的正交补上有正的最小奇异值。这个说法没有断言 \(QW\) 满秩。

## 1　明确归一化与弱极限

第一版令 \(\tau=1\)，第二版令 \(\tau=t\ge1\)，用该稿 §2 的记号写成
\[
 Z_m=(1-H_m)/\tau
     =E_m(\chi_m/a_m+s\chi_{m+2}/a_{m+2}),\qquad
 E_m(v)=\sum_{i=0}^{2m}(-\beta v)^i/i!,
\]
其中第一版 \(s=0\)，第二版 \(s=1/t-1\)。有 \(|s|\le1,\ 1\le a_j\le3^b\)。Haar 半迹律记为 \(\nu\)。角色在 \(L^2(\nu)\) 正交归一，\(E_m\) 一致收敛到 \(e^{-\beta v}\)，故 \(Z_m\rightharpoonup0\) 于 \(L^2(\nu)\)。单边条件密度相对 Haar 至多 \(e^{12\beta}\)，所以 \(f\mapsto f(B')\) 是从 \(L^2(\nu)\) 到原场 \(L^2\) 的有界算子。乘 F、平移及 Q 保持弱收敛。因 Q 消去 F，每列 \(QG_m/\tau\) 都弱趋零。

另一方面 \(E_m(v)\ge e^{-\beta}\) 于实区间，正 v 用偶阶 Taylor 余项，负 v 逐项非负。故 \(\|Z_m\|_{L^2(\nu)}\ge e^{-\beta}3^{-b}\)。由角色与低次多项式正交，\(|\int Z_m\,d\nu|\le2e^\beta\beta^m/m!\)。取 \(m\ge2b\) 且此上端不超过 \(e^{-\beta}3^{-b}/2\)。由上引稿 (3) 的两根私边下端，
\[
 \|QG_m q/\tau\|\ge \kappa |q|_2,\qquad
 \kappa=\sqrt{\gamma}\,e^{-7\beta}3^{-b}/(4\beta).                 \tag{3}
\]
因此对任意固定时零向量 \(w\)，\(\|\Pi_{S_m} w\|\to0\)。这一结论只需有限列弱收敛及 (3)。下面给一步传播后的统一速率。

## 2　从旧投影中分出只读第二张面的项

先看一个位置。取任意时零向量 Y，以真实下一片的同词 R 代表 \(PY=E[R\mid X_0]\)，有 \(\|R\|_2=\|Y\|_2\)。写 \(A=\Pi_{\mathcal A}PY\)。对 \(B'\) 的四条边，令 \(J_i\) 表示在其余链接固定下按 Haar 积掉第 i 边，令
\[
 T=\prod_{i=1}^4(1-J_i),\qquad
 1-T=\sum_{i=1}^4 J_i\prod_{l<i}(1-J_l).
\]
给定四边以外的全部原场，至多 21 张作用面读这些边，联合密度相对四份 Haar 在 \([e^{-42\beta},e^{42\beta}]\) 中。上式各乘积在 Haar 空间为正交投影，故原场算子范数至多 \(e^{42\beta}\)。不同基本面至少漏一根边，T 将其消掉。在 \(B'\) 自身的半迹函数上，T 只减去 Haar 均值。取闭包得到 \(TA=a(B')\)。若允许单面四边的任意函数，先对 A 作局部规范平均即可，规范不变的单面函数只依赖半迹。这里可将 Y 限于物理空间，因为 \(S_m\) 规范不变且 P 保持该空间。

置 \(D=R-(1-T)A\)。它是五项之和，每项至少漏掉 \(B'\) 的一根边，五项的 \(L^1\) 范数之和至多 \(L\|Y\|_2\)，其中 \(L=1+4e^{42\beta}\)。由旧表正交，
\[
 E[R-A\mid B']=0,\qquad a(B')=E[D\mid B'] .                       \tag{4}
\]
此处用真实 R 至关重要。整片预测 \(PY\) 本身未必漏掉任何一根边。

## 3　单边条件密度给指数界

对漏一根边的 X，记 \(k_X(\theta)\) 为测度 \(E[X\,;\,B'\in dv]\) 相对 \(\nu(dv)\) 的密度，\(v=\cos\theta\)。条件于该边以外的一切，将面乘积作为单位四元数坐标。单边 Wilson 权给
\[
 k_X(\theta)=E\!\left[X\int_{S^2}
 \frac{\exp(h_0\cos\theta+\mathbf h\cdot\omega\sin\theta)}
      {Z(h)}\,d\omega\right],\qquad
 |h|\le6\beta,\quad 1\le Z(h)\le e^{6\beta}.
\]
球面测度归一，Z 为单边 Haar 归一。这个公式给偶的 \(2\pi\) 周期整函数，有限和可逐项选边。于 \(|\Im\theta|\le\delta\)，指数的实部绝对值至多 \(6\beta\cosh\delta\)，虚部绝对值至多一。置
\[
 M=e^{6\beta\cosh\delta},\qquad c=\tfrac12 e^{-6\beta}/M .
\]
于是 \(|k_X|\le M E|X|\)，且 \(\Re k_1\ge c\)。F 与第二面不共边，故 D 和 DF 都能逐项使用这条界。由 (4)，
\[
 E[(R-A)F(B)Z_m(B')]
 =\int Z_m(v)\left(k_{DF}-k_D k_F/k_1\right)(\arccos v)\,d\nu(v).
\]
括号乘 \(E_m(\cos\theta)\) 在闭带内解析且模至多
\(J\|Y\|_2\)，其中 \(J=e^{\beta\cosh\delta}CL(M+M^2/c)\)。
用 \(2\sin^2\theta\,\chi_j(\cos\theta)=\cos(j\theta)-\cos((j+2)\theta)\)，将偶周期函数的 Fourier 积分移到带边，每个角色项至多 \(2J e^{-j\delta}\|Y\|_2\)。故左侧模至多 \(4J e^{-m\delta}\|Y\|_2\)。复内积时对 Y 取共轭即可。

各位置系数绝对和至多 \(\sqrt{k}|q|_2\)，因此
\[
 |\langle PY,QG_mq/\tau\rangle|
 \le4J\sqrt{k}\,e^{-\delta m}\|Y\|_2|q|_2 .
\]
除以 (3)，得到 (1)，可取 \(K_{\beta,b,F}=4J/\kappa\)。

这个障碍针对同一双面构造继续升阶时的净捕获。它允许某个固定阶数在两个正时距上有严格正响应，也没有排除换用其他空间词。[第 28 轮的旧表](../corner-team/seed28-explore.md)只含指定源的 x 平移和时间前缀，故其扣旧结论与这里相容。

## 4　不付最小奇异值的慢波检验

沿用[普通轴整片定理](../corner-team/seed19-sources.md)对原时零空间和正收缩 P 的识别。对任意单位波 w，
\[
 \|\Pi_{S_m} w\|
 \le \|(1-P)w\|+\|\Pi_{S_m}P w\|
 \le \sqrt{\langle w,(1-P)w\rangle}
       +K_{\beta,b,F}\sqrt{k}\,e^{-\delta m}.
\]
于是即使各个时间系数和时距都随 m 改变，只要固定有限耦合、\(\log k=o(m)\) 且一步损失趋零，净捕获也趋零。这一式不再含 (2) 的最小时间表常数。若格距同时细化，须重新计入 \(\delta\) 与 K 的耦合依赖。
