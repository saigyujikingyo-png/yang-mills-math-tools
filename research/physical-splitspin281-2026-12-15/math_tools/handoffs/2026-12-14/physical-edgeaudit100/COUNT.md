# 同一原场的大体积低谱计数

这是对 [EDGE](../physical-limitaudit100/EDGE.md)、
[RATE](../physical-limitaudit100/RATE.md)、
[RARE](../physical-limitaudit100/RARE.md) 的限序核查及推论。
以下都在普通四维周期 Wilson 律或其任一周期热力学弱极限上。
测整个周期格，或测 Dirichlet 矩形。\(V\) 是测量点数，\(H\) 是已经去掉
共同不动块的四维协变差平方，\(\lambda_j\) 按重数升序计，\(j\) 是确定正整数，
允许随参数变化。定义
\[
    n_V(u)=\operatorname{Tr}{\bf1}_{[0,u]}(H).
\]
有限母周期和测量区最短边均须远大于下述局部格步 \(s\)。所有收敛结论
沿任意满足这些条件的确定序列成立，无须各长边比例有界。

## 1　一个计数不等式，两个低能窗口

令 \(u\) 为被测能量，\(s\) 为局部格步，\(r\) 为对数概率尺度，\(J\)
为局部体积率。逐行使用下表，均有 \(s\to\infty\)，\(r\to\infty\)。

| 假设 | \(u\) | \(s\) | \(r\) | \(J\) |
|---|---|---|---|---|
| \(\beta\to\infty,\ 0<a<m\) 固定，单李代数伴随 | \(a/\beta\) | \(\sqrt\beta\) | \(\beta^2\) | \(I(a)\) |
| \(\beta\ge1,\ \beta E\to0,\ t>0\) 固定，无不动块 | \(tE\) | \(E^{-1/2}\) | \(E^{-2}\log(1/(\beta E))\) | \(K/t^2\) |

置 \(S=V/s^4\to\infty\)。对任意固定 \(\eta>0\)，充分远时有
\[
 \begin{aligned}
  \mathbf E n_V(u)&\le S e^{-(J-\eta)r},\\
  \Pr\{n_V(u)\ge1\}&\ge (1-o(1))\Big[1-\exp\{-S e^{-(J+\eta)r}\}\Big],\\
  \mathbf E n_V(u)&\ge (1-o(1)) S e^{-(J+\eta)r}.                    \tag{8}
 \end{aligned}
\]
若 \(\mu=S e^{-(J+\eta)r}\to\infty\)，还有
\[
       \Pr\{n_V(u)<\mu/2\}\le o(1)+4/\mu.                            \tag{9}
\]

**上端。** 取实光滑截断支持在边长 \(As\) 的盒内，其全部格平移
\(\phi_z\) 归一为 \(\sum_z\phi_z^2=1\)。周期格上只用一套周期平移，
Dirichlet 测量用零延拓。设 \(u'>u\) 与 \(u\) 属同一行，取充分近使
对应体积率超过 \(J-\eta/3\)。固定大 \(A\)，使
\(c=1-(u+C/(As)^2)/u'>0\) 一致。令 \(b_z\) 指示该盒的 Dirichlet
第一根至多 \(u'\)，\(W=\sum_z b_z\phi_z^2\)。
[RARE §1](../physical-limitaudit100/RARE.md) 的逐边展开在这个有限测量区仍给
\[
     P W P\succeq cP,\qquad P={\bf1}_{[0,u]}(H).
\]
盒子可跨过被测 Dirichlet 边界，局部向量已在外面置零。
由 \(P\preceq e\,e^{-H/u}\) 和自由热核支配，逐点
\(\operatorname{tr}P(x,x)\le C s^{-4}\)。周期格可逐轴从
\[
     \frac1N\sum_{k=0}^{N-1}
        \exp[-(2-2\cos(2\pi k/N))/u]\le C(\sqrt u+1/N)
\]
直接得到，Dirichlet 时用全格自由核。于是
\[
  c\mathbf E n_V(u)
      \le Cs^{-4}\sum_{x\ {\rm 被测}}\sum_z\phi_z(x)^2\,\mathbf E b_z .
\]
第一行用 (V7)，第二行用 (S2)，母场平移不变，常数吸收到 \(\eta\)。
这一步控制全部低根。它没有把低向量的模长误当成一族正交向量。

**下端。** 在测量区放 \(N\ge c_0 S\) 个固定倍数 \(s\) 的候选包围盒，
盒间留三格，必要时也在周期切口两侧留缝。每个候选的内部边集记为 \(E_i\)。
给定 \(\mathcal H=\sigma(U_e:e\notin\bigcup_i E_i)\)，没有一张面同时读两组
不同的 \(E_i\)。各候选内部条件律为原来单盒条件律的乘积。
每个候选的 Dirichlet 成功事件只读 \(E_i\)，因为跨出支撑的零延拓能量
与链接无关。每盒的 \(\Xi_i\) 则只读 \(\mathcal H\)。

第一行选 (V8) 的大盒及外部阈值，第二行在 (I1) 代入 \(tE\)，
选标量测试的形状、参数充分逼近 \(K\)，并要求
\(\beta\Xi_i\le\sqrt{\log(1/(\beta tE))}\,L^4\)。
第二行的代价系数用
\(\log(1/(\beta tE))/\log(1/(\beta E))\to1\)，以及
\(L^3\log(2\beta)=o(L^4)\)。两行对任意盒，外部阈值违反概率均为 \(o(1)\)，
达标时条件成功率至少 \(e^{-(J+\eta/2)r}\)。
不合格比例的期望为 \(o(1)\)，故以 \(1-o(1)\) 概率至少半数合格。
此事件已在 \(\mathcal H\) 内。条件于它所对应的共同外场，成功数是独立
Bernoulli 之和，均值 \(m_{\mathcal H}\ge\mu\)，方差至多 \(m_{\mathcal H}\)，
零成功概率不超过 \(\exp(-m_{\mathcal H})\)。成功向量的支撑彼此不共边，
由极小极大原理，成功数不超过 \(n_V(u)\)。得到 (8)–(9)。
其中第二行的 \(1-o(1)\) 是乘在稀有概率外的因子，即使 \(\mu\to0\) 也可用。

**热力学极限。** 每个固定 \(\beta\) 下只需有限个候选。单盒或其不交并的
Wilson 条件积分是有限层外链的连续函数，对连续柱函数过极限再用单调类
即可恢复上述条件律。无限格每点的期望谱质量则在同一行满足
\[
       \lim r^{-1}\log[s^4 N_\beta(u)]=-J .
\]
上端用平移协变的 \(\mathbf E\operatorname{tr}(PWP)(0,0)
=\mathbf E[W(0)\operatorname{tr}P(0,0)]\)。
下端在略小能量 \(u''<u\) 的单盒成功时，总投影质量至少
\(1-u''/u\)，除以盒点数再平均。先固定能窗余量，最后缩到零。
没有把有限域随机计数的弱收敛直接用于指数小的概率。

## 2　稀有事件和移动序号

由 (8) 及 \(1-e^{-x}\ge(1-e^{-1})\min(1,x)\)，若
\(\log S/r\to w\in[0,\infty]\)，就有
\[
  r^{-1}\log[\mathbf E n_V(u)/S]\longrightarrow-J,\qquad
  r^{-1}\log\Pr\{\lambda_1\le u\}\longrightarrow-(J-w)_+ .          \tag{10}
\]
当 \(w>J\)，还有 \(r^{-1}\log(n_V(u)/S)\to-J\) 依概率，
约定 \(\log0=-\infty\)。这是 (9) 和 Markov 并用。
临界 \(w=J\) 时 (10) 只断言对数率为零，无法从中读出非退化分布。
若 \(\log(S/j)/r\) 的上极限小于 \(J\)，则
\(\Pr\{\lambda_j\le u\}\le \mathbf E n_V(u)/j\to0\)。
若下极限大于 \(J\)，用 (9) 得 \(\Pr\{\lambda_j\le u\}\to1\)。

因此有下列两项推广，均按重数、依概率成立。

* 单李代数伴随，\(\beta\to\infty\)，最短边远大于 \(\sqrt\beta\)，
  \(\log(V/j)/\beta^2\to w\in(0,\infty)\)，则
  \(\beta\lambda_j\to I^{-1}(w)\)。这里只需在极限值两边各选固定 \(a\)。
* 令 \(D_j=\log(V/j)\)，\(W_j=D_j/\beta^2\to\infty\)，\(\beta\ge1\)，
  \(E_j^2=K\log W_j/(2D_j)\)，最短边远大于 \(E_j^{-1/2}\)。
  则 \(\lambda_j/E_j\to1\)。确实
  \(\beta E_j=\sqrt{K\log W_j/(2W_j)}\to0\)，取第二行 \(E=E_j\)，
  有 \(r\sim D_j/K\)，\(\log(S/j)=D_j+2\log E_j\sim D_j\)。
  分别选固定 \(t<1\) 与 \(t>1\) 即可。

这里 \(j\) 可指数增长。对第一行把 \(j\) 固定就回到 (V3)，
第二行回到 (R3)。量词不要求存在同一个无限格抽样供所有 \(\beta\) 共同使用。

## 3　接近常规谱底的序号边界

现在取 \(\beta\to\infty\)，最短边远大于 \(\sqrt\beta\)，
允许任一固定无共同不动块的表示。令 \(S=V/\beta^2\)。
若 \(j=o(S)\)，\(\log(V/j)=o(\beta^2)\)，则
\[
                     \beta\lambda_j\longrightarrow m .             \tag{11}
\]
下端用 [EDGE (E3)](../physical-limitaudit100/EDGE.md) 的例外指示 \(\chi\)，
对 \(P={\bf1}_{[0,(m-2\delta)/\beta]}(H)\)，取 \(0<2\delta<m\)
且 \(\delta<1\)。有 \(P\chi P\succeq(\delta/a_0)P\)，\(a_0\) 是
(E3) 中预先取的近 \(m\) 门槛。对有限域取迹、逐点用热核支配再取期望，
由 (E2) 得
\[
              \mathbf E\operatorname{Tr}P
                 \le C_\delta S e^{-c_\delta\beta^2}.
\]
除以 \(j\) 给所需下端。上端在 \(c_A S\) 个分离的边长 \(A\sqrt\beta\)
盒上用 [LIMIT (20)](../physical-holonomy99/LIMIT.md)，
先取 \(A\) 固定且大，令连续自由第一根小于 \(\delta\)。
每盒在 \((m+2\delta)/\beta\) 下成功率趋一，失败的期望比例趋零。
无需独立就有足够多的试向量。这一步明确依赖 (20) 的上端。

为核实 \(j=o(S)\) 的必要性，以下只用 (20) 的固定盒逐根结论
及热核上端，另证**整盒计数**。记 \(M=3g_4 C_R\)，对固定 \(a\ge0\)，
\[
    S^{-1} n_V(a/\beta)
      \longrightarrow \mathcal D(a)
      :=\frac{\operatorname{tr}(aI-M)_+^2}{32\pi^2}
                       \quad\text{于 }L^1 .                          \tag{12}
\]
取 \(T_V(a)=\operatorname{Tr}(aI-\beta H)_+\)。对一个固定边长
\(A\sqrt\beta+O(1)\) 的 Dirichlet 盒，局部 \(T_B(a)\) 在 \(L^1\) 趋于
\[
 T_A^0(a)=\sum_{i=1}^D\sum_{\ell\in\mathbb N_{>0}^4}
      (a-m_i-\pi^2|\ell|^2/A^2)_+ ,
\]
其中 \(m_i\) 是 \(M\) 的各根。由热核界，给定 \(a,A\) 只有确定有界个
非零加项，圆整可在 \(A\pm\varepsilon\) 的盒之间夹逼。
即使整片场有相关性，任意确定的一批平移盒的局部和之平均与
\(T_A^0(a)\) 的 \(L^1\) 差仍趋零，直接用三角不等式。

下端排满各隔一个空层的这些盒，按极小极大
\(T_V(a)\ge\sum T_B(a)\)，盒数为 \((1+o(1))S/A^4\)。
上端在边长 \(A\sqrt\beta\) 盒用相同的平移截断，模板取
\(0\le\phi\le1\)，支于单位开方盒，\(\int\phi^2\ge1-\gamma\)。
归一后 \(\sup_z\|\phi_z\|_\infty^2\le[(1-\gamma+o(1))A^4\beta^2]^{-1}\)。
以 \(P={\bf1}_{[0,a]}(\beta H)\) 测逐边展开，得
\[
 T_V(a)\le
  \sum_{z:\,\phi_z\text{ 触及测量区}}
    \operatorname{Tr}\!\left[
       \phi_z P\phi_z\big((a+C_\phi/A^2)I-\beta H^D_{B_z}\big)\right]
 \le \sup_z\|\phi_z\|_\infty^2\sum_z T_{B_z}(a+C_\phi/A^2).
\]
右端求和同样限于触及测量区的平移，其数至多 \((1+o(1))V\)。
零延拓使局部迹公式在边界也成立。固定 \(\gamma,A\) 先取格极限，
再令 \(A\to\infty\)，最后 \(\gamma\to0\)。由四维正象限 Riemann 和，
上下端共同给
\[
     T_V(a)/S\to\operatorname{tr}(aI-M)_+^3/(96\pi^2)
                             \quad\text{于 }L^1 .
\]
用两侧差商夹住 \(n_V(a/\beta)\)，极限函数处处可微，就得到 (12)。
这也与 [LOCAL (L2)](../physical-limitaudit100/LOCAL.md) 单点预言相合。

若 \(j/S\to\ell\in(0,\infty)\)，(12) 给 \(\beta\lambda_j\to
\mathcal D^{-1}(\ell)>m\)。例如单李代数伴随取
\(j=\lfloor V/\beta^2\rfloor\) 时，虽有 \(\log(V/j)=o(\beta^2)\)，
极限为 \(m+\sqrt{32\pi^2/D}\)。这给出把 (11) 的序号限制删掉时的反例。
若 \(j/S\to\infty\) 且 \(j\le DV\)，则 \(\beta\lambda_j\to\infty\) 依概率。

## 4　物理读数

(8)–(12) 读的是四维格点上有色测试向量的能量和按格点计数的谱质量。
在固定物理体积、对数裸轨道上，若 \(\log V=O(\beta)\) 且最短边远大于
\(\sqrt\beta\)，则固定序号由 (11) 控制。此处 \(m\) 是 \(\beta H\)
的势能端点，\(H\) 的对应根为 \(m/\beta+o_{\Pr}(1/\beta)\)。
固定 \(\beta\) 后先取无限格，近单位盒给几乎处处本质谱底零；
这与 (11) 同时成立。以上既未估计 Wilson 单态时间转移的第一激发能，
也未将辅助格步 \(\sqrt\beta\) 当作物理相关长度。
