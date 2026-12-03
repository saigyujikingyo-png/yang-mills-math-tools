# 斜圆代价的两种障碍与二次覆盖

2026 年 12 月 3 日。沿用[斜圆与普通矩形](../diagonal-return/RECTANGLE.md)和[热圆条件](../diagonal-return/GAP.md)的记号。同一个有限格上所有比较都固定局部权。下文用 \(\log\) 表示自然对数。

**结论分两层。**

1. 真实的各向同性最近邻有限自旋模型可以同时满足坐标反射正、斜轴站点反射正、严格正且有单重最大本征值的坐标转移、\(D\to0\) 和热端概率尾消失，却有 \(\log(Z_\diamond/Z)\gtrsim P\)。因此从这些性质普遍推出 \(o(P)\) 的斜圆代价有反例。此例的 \(X\) 很大。
2. 即使加强到 \(X=1\)，所有标量去扭、正交长度对数凸及有限覆盖比较的递归闭包仍不足。这个结论有一张在全体周期格上定义的抽象配分表作证。若允许 \(\log X=O(1)\)，还可同时满足预先固定的任意有限组扭转矩阵正性检验。这一层没有实现为同一个局部作用的全部转移。

故两者都没有否定指定 SU(2) 族的质量隙，也没有排除其真实局域结构给出更强的估计。本文不把另一个模型的反例当作真实 Wilson 压力的下界。

## 1　原格上的两种精确比较

只写 \(t,x\) 两向，另两向均以 \(N\) 为周期。设 \(4\mid N\)。用 \(A\) 表示斜轴两层正转移，切向半周期平移为 \(J\)。令
\[
 L_0=N\mathbb Z^2,\qquad
 L_\diamond=\langle (N/2,N/2),(N,-N)\rangle,\qquad
 \Gamma=\langle (N,N),(N,-N)\rangle.
\]
\(\Gamma=L_0\cap L_\diamond\) 在两格中各为指数 2 的子格。由同一个两层转移的谱，
\[
 Z=\operatorname{Tr}(JA^{N/2}),\quad
 Z_\diamond=\operatorname{Tr}A^{N/2},\quad
 Z_\Gamma=\operatorname{Tr}A^N.
\]
若 \(\varrho=A^{N/2}/Z_\diamond\)，\(p_-=\operatorname{Tr}((I-J)\varrho)/2\)，则
\[
 \frac{Z_\diamond}Z=(1-2p_-)^{-1},\qquad
 \frac{Z_\diamond^2}{Z^2}
 =\frac{Z_\Gamma/Z^2}{\operatorname{Tr}\varrho^2}
 \le\frac{1}{\operatorname{Tr}\varrho^2}.
\]
最后一步将 \(\Gamma\) 按 \(t\) 方向读作时长 \(N\)、宽 \(2N\)、扭转 \(N\)。去扭后沿 \(x\) 用 \(\operatorname{Tr}T^{2N}\le(\operatorname{Tr}T^N)^2\)。此二次覆盖把问题转给了斜向纯度。原时间上的 \(D\) 并未控制这项纯度。

还有一次可用的反向比较。取宽 \(2N\) 的坐标时间转移，记 \(Q=T^{N/2}\)，\(U\) 是沿 \(x\) 平移 \(N/2\) 的四阶酉算子。则
\[
 \operatorname{Tr}QU=Z_\diamond,\qquad
 \operatorname{Tr}QU^2\le Z,\qquad
 2Z_\diamond\le Z(1/2,2)+Z.
\]
第二式用到周期格 \(\langle(N/2,N),(0,2N)\rangle=\langle(N/2,N),(N,0)\rangle\)。换轴后为原宽、原长加半周扭转。第三式对 \(U\) 的四个字符应用 \(2\Re u\le 1+\Re(u^2)\)，再利用 \(Q\) 正且与 \(U\) 对易。它仍留下一个更扁的普通圆。

## 2　真正反射正的局部模型

### 2.1　严格的斜圆增益

在四维整数格取二态自旋，计数测度，每条正向最近邻边放入同一权
\[
 B(s,t)=2^{\mathbf1_{\{s=t\}}}.
\]
坐标一层转移是正对角矩阵夹着 \(B^{\otimes N^3}\)，矩阵 \(B\) 的本征值为 3 和 1。斜轴站点反射也成立。沿 \(t+x\) 分层，最近邻边只在同层或相邻层，反射固定整层，层内权各分一半。把同奇偶层按 \((1,1)\) 平移识别，连续两层核互为伴随。显式地，用 \(j=x-\lfloor(t+x)/2\rfloor\bmod N\) 编号，另两向合记 \(y\)，层内权为 \(M\)，则
\[
 K(\sigma,\eta)=\sqrt{M(\sigma)M(\eta)}
   \prod_{j,y}B(\sigma_{j,y},\eta_{j,y})B(\sigma_{j,y},\eta_{j+1,y}),
 \qquad A=KK^* .
\]
\(J\) 作用为 \(j\mapsto j+N/2\)。取 \(\sigma\) 仅在 \((0,0)\) 处翻一自旋，\(\eta\) 在同一位置也仅翻一个。\(N\ge4\) 时，该 \(\eta\) 的翻点邻接 \(\sigma\) 的翻点，却不邻接 \(J\sigma\) 的翻点。层内权在平移下不变，故 \(K(\sigma,\eta)\ne K(J\sigma,\eta)\)。因此 \(K^*(|\sigma\rangle-|J\sigma\rangle)\ne0\)，\(A\) 的 \(J\) 奇子空间中有正本征值。记此模型的普通配分为 \(z_j\)，其中时间为 \(j\)、空间固定为 \(N^3\)，则
\[
 z_\diamond>z_N>0 .
\]
上述判断在每一对坐标上都成立。

### 2.2　直和与时间端的正规化

给定整数 \(b\ge1\)，取整数 \(r\) 使 \((z_\diamond/z_N)^r\ge2^{4b}\)。每个站点允许 \(m=2^b z_N^r\) 个冻结颜色或一个 \(r\) 份二态自旋组成的状态。所有边采用同一个分块权
\[
 B_0=I_m\oplus B^{\otimes r}.
\]
在任一连通环面上，要么整图为同一冻结色，要么整图为 \(r\) 个副本，故
\[
 Z_j=m+z_j^r,\qquad Z_\diamond=m+z_\diamond^r .
\]
每延长时间一层，复制末片给出原配置到新配置的单射。旧的闭合边保留，复制层产生 \(N^3\) 条同色时间边，所有新空间因子至少为一。于是 \(z_{j+1}\ge2^{N^3}z_j\)。特别地 \(j\le N\) 时 \(z_j^r/m\le2^{-b}\)。

对任意偶数 \(2\le t<N\)，均有
\[
 \begin{split}
 0\le D&=1-\frac{Z_{(N+t)/2}^2}{Z_NZ_t}
       \le1-(1+2^{-b})^{-2}\le 2^{1-b},\\
 \frac{Z_\diamond}Z&\ge\frac{1+2^{3b}}{1+2^{-b}}\ge2^{3b-1},\\
 X&=\frac{Z_t Z_{2N-t}}{Z_N^2}
       \ge 2^{r(N-t)N^3-b-2}.
 \end{split}
\]
每个冻结态在 \(p_i=\lambda_i^N/Z_N\)、\(q_i=\lambda_i^t/Z_t\) 下有 \(p_i/q_i=Z_t/Z_N\le1\)。所以 \(p\{p_i>q_i\}\le2^{-b}\)。这里明确区分原热端的概率尾和由较长时间圆支付的二阶矩。

### 2.3　消去硬约束与简并

把每条边的权改成 \(B_\varepsilon=B_0+\varepsilon \mathbf1\mathbf1^T\)，所有条目严格正，且保持矩阵正定。坐标一层转移现在严格正定、所有条目严格正，其最大本征值单重。沿每条对角线仍有第 2.1 节的反射分解。对固定的 \(N,b\)，取
\[
 S=m+2^r,\quad V_*=3N^4,\quad E_*=4V_*,\qquad
 \varepsilon=\frac{2^{-b}}{4E_* S^{V_*}(2^r+1)^{E_*}} .
\]
任一上述几何至多有 \(V_*\) 个站点和 \(E_*\) 条边。逐边望远镜展开给配分的绝对增量不超过 \(2^{-b}/4\)。所有旧配分至少为 1。因而
\[
 D_\varepsilon\le 3\cdot2^{-b},\qquad
 Z_{\diamond,\varepsilon}/Z_\varepsilon\ge2^{3b-2}.
\]
对扰动后的同一转移谱，\(\sum_i\sqrt{p_iq_i}=\sqrt{1-D_\varepsilon}\)。在 \(p_i>4q_i\) 上有 \((\sqrt{p_i}-\sqrt{q_i})^2\ge p_i/4\)，故尾概率至多 \(8D_\varepsilon\)。令 \(b=\lceil P\rceil\)，对每个 \(N\) 按上述方式选一次局部权，在该 \(N\) 的全部几何和覆盖上共用。这样在先细化、再增大 \(P\) 的顺序下，\(D\) 和热端尾消失，真实斜圆费至少线性增长。局部状态数与权可以随格族指标改变。此处没有建立固定场种、固定作用族或指定连续极限上的反例。

若希望固定 \(P\) 时斜圆对数费还有有限上界，可先保留最初选到的 \(r\)，再把二态同色权从 2 连续降向 1。中间值定理给某个权使 \((z_\diamond/z_N)^r=2^{4b}\)。此时 \(m\) 取 \(\lceil2^b z_N^r\rceil\)。只用 \(z_{j+1}\ge z_j\) 即得相同的 \(D\) 与尾界，斜圆比在常数倍的 \(2^{3b}\) 内。扰动公式照用。

## 3　任意多次标量反射、覆盖及插值的共同障碍

这里直接在所有欧氏满秩周期格上定义一张抽象表，用以检查递归比较的逻辑强度。维数为 \(d\)，先除去原周期 \(N\) 做无量纲化。令 \(V(L)\) 为格的余体积，\(m_0(L)=1\)，\(m_j(L)\) 为所有秩 \(j\) 子格中最小的 \(j\) 维余体积。极小值存在，因为非零外积落在离散外幂格内。定义
\[
 f_L(r)=\max_{0\le j\le d}\log\frac{r^j}{m_j(L)},\qquad
 \mathcal P(L)=V(L)\int_0^\infty f_L(r)\frac{dr}{r^2}.
\]
被积函数在零附近为零，在无穷远为 \(O(r^{-2}\log r)\)。\(\mathcal P\) 对等距和整数换基不变。

**去扭。** 设切向格 \(H=L\cap e^\perp\) 秩为 \(d-1\)，\(e\) 为单位向量，\(L=H+\mathbb Z(ae+b)\)，其中 \(a>0\)、\(b\perp e\)。去掉 \(b\) 得 \(L^\circ=H\oplus a\mathbb Ze\)。任一秩 \(j\) 子格若不在 \(H\) 内，沿法向投影为 \(ka\mathbb Z\)，\(k\ge1\)，其切向核的秩为 \(j-1\)。底乘高给其余体积至少为 \(a\,m_{j-1}(H)\)。完全切向者至少为 \(m_j(H)\)。在去扭格上这两个可行端点由乘积子格实现，所以
\[
 m_j(L)\ge m_j(L^\circ)=\min\{m_j(H),a m_{j-1}(H)\},
 \qquad \mathcal P(L)\le\mathcal P(L^\circ).
\]
越界下标的项按无穷大处理。只取 \(j=1\) 已说明去扭从不增加最短周期。由立方得到斜圆后它从 1 降到 \(1/\sqrt2\)，单靠连续去扭无法返回立方。上述证明对允许的整数坐标轴和正负斜轴一并成立。

**正交长度与覆盖。** 由这个精确的最小值公式，
\[
 f_{L^\circ}(r)=f_H(r)+\max\{0,\log(r/a)\},\qquad
 \mathcal P(L^\circ)=a\mathcal P(H)+V(H).
\]
因此沿任一正交长度严格仿射，满足所有正交长度对数凸比较。对于指数 \(m\) 的覆盖格 \(L'\subset L\)，有 \(m_j(L)\le m_j(L')\le m\,m_j(L)\)。上界取极小子格与 \(L'\) 相交，其指数至多 \(m\)。故 \(f_{L'}(r)\le f_L(r)\) 且 \(f_{L'}(mr)\ge f_L(r)\)。换元给
\[
 \mathcal P(L)\le\mathcal P(L')\le m\mathcal P(L).
\]
特别包括所有从普通热迹幂得到的覆盖上界。

**代入。** 对正交边长 \(a_1,\ldots,a_d\)，迭代给
\[
 \mathcal P(L)=\sum_i\prod_{j\ne i}a_j .
\]
取 \(\log\widehat Z(L)=M\mathcal P(L)\)，\(M>0\)。在四维立方、斜圆和原矩形上直接得到
\[
 \log\widehat X=0,\qquad \widehat D=0,\qquad
 \log(\widehat Z_\diamond/\widehat Z)=(3/\sqrt2-2)M,\qquad
 \log\widehat W=M/2 .
\]
此处斜圆的四个正交边长为 \(1/\sqrt2,\sqrt2,1,1\)。可以取 \(M=P\) 或更大。因所有标量前提对同一张全域表成立，即使不断修改切向格、取二次或高次覆盖、递归插值并取极限，也不能仅从这些前提出结论。该表未声称存在同时产生全部扭转迹的局部转移。

## 4　加上任意固定有限组扭转矩阵检验

上面的标量表还可以作一个有界于短时间端的修正。定义
\[
 \Theta(L)=V(L)\sum_{v\in L}e^{-\pi|v|^2}
           =\sum_{\nu\in L^*}e^{-\pi|\nu|^2},\qquad
 \log\widehat Z(L)=M\mathcal P(L)+A\Theta(L).
\]
这里 \(L^*=\{\nu:\langle\nu,L\rangle\subset\mathbb Z\}\)。第二式是高斯的 Poisson 求和，也可直接在基本域对周期化高斯作 Fourier 展开。对覆盖格，原格与对偶格的两种写法分别给 \(\Theta(L')\le m\Theta(L)\) 与 \(\Theta(L')\ge\Theta(L)\)。

对 \(L=H+\mathbb Z(ae+b)\)，在横向 \(H\) 上周期化高斯。其 Fourier 系数全正，故沿第 \(n\) 层的切向和在 \(nb\in H\) 时取最大值，\(b\notin H\) 时第 1 层已有严格损失。正交格上
\[
 \Theta(L^\circ)=\Theta(H)\,g(a),\qquad
 g(a)=a\sum_{n\in\mathbb Z}e^{-\pi n^2a^2}
     =\sum_{n\in\mathbb Z}e^{-\pi n^2/a^2}.
\]
\(g(0+)=1\)，且 \(g''(a)>0\)。在 \(a\ge1\) 对第一式求二阶导，每个非零项之符号为 \(2\pi n^2a^2-3\)。在 \(a\le1\) 对第二式求导，符号为 \(2\pi n^2/a^2-3\)。两区间都为正。这样保持了第 3 节的标量不等式。特别是
\[
 \log\widehat X=A\Theta(\mathbb Z^3)[g(t/N)+g(2-t/N)-2g(1)]=O(A)
\]
一致于 \(0<t/N\le1\)，与 \(M\) 无关。

固定任意有限批切向格 \(H\) 和有限组位置 \((s_i,b_i)\)，其中 \(s_i>0\)，\(b_i\in e^\perp/H\)。同一组的重复位置先合并。考虑普通或斜向空转移应满足的扭转 Gram 检验
\[
 G_{ij}=\widehat Z\big(H+\mathbb Z((s_i+s_j)e+b_i-b_j)\big).
\]
用 \(G_{ij}/\sqrt{G_{ii}G_{jj}}\) 归一。由于 \(\mathcal P\) 在正交长度上仿射且去扭不减，其对归一项的对数贡献非正。由 \(\Theta\) 的严格凸性及严格去扭，任一非对角项中 \(\Theta\) 的贡献至多 \(-A\delta_{ij}\)，其中
\[
 \delta_{ij}=\tfrac12\Theta(H)[g(2s_i)+g(2s_j)]
  -\Theta\big(H+\mathbb Z((s_i+s_j)e+b_i-b_j)\big)>0 .
\]
选一次 \(A\) 使每组每行 \(\sum_{j\ne i}e^{-A\delta_{ij}}<1\)，全部矩阵对任意 \(M\ge0\) 同时正定。重复位置添回后为半正定。含四阶平移的完整有限字符比较也在此类中。还可在每组放入一个趋向零的长度，只要同组各位置有互异极限且切向格固定。长度和趋零时，用
\[
 \Theta(L)=\sum_{\kappa\in H^*}e^{-\pi|\kappa|^2}
       \sum_{m\in\mathbb Z}\exp[-\pi(m-\kappa\cdot b)^2/a^2]
\]
可见非平凡极限扭转仍有严格损失。内和在 \(a\le1\) 一致有界，取某个 \(\kappa\cdot b\notin\mathbb Z\) 即有损失。其余项的上极限至多 1。

矩阵的个数、阶数及无量纲测试配置在这里预先固定。若测试点彼此靠拢、阶数增大，所需的 \(A\) 可能增大。因此仍可尝试利用全谱一致性、网格不断加密的检验或原作用特有的恒等式。本节只排除了固定有限批这类空圆 Gram 比较与第 3 节各项的组合。

## 5　复算

运行 [seed5-proof.py](seed5-proof.py)，只用 Python 标准库。程序在二维 \(N=4\) 用整数计算，以两个独立切向核交叉核对同一斜圆。二维算例只复算切口与分块算术，第 2 节的四维结论由逐边证明。

| 量 | 复算结果 |
|---|---:|
| 普通圆 \(z_4\) | 48,002,415,106 |
| 斜圆 \(z_\diamond\) | 51,347,048,962 |
| 公共覆盖 \(z_\Gamma\) | 1,554,218,749,678,672,495,618 |
| 宽 8 长 2 的扭转 0、2、4 | 92,367,178,114 / 51,347,048,962 / 47,451,418,114 |
| 目标 \(b=5\) 的最小副本数 | 206 |
| \(t=2\) 的 \(D\) | 0.0303030303 |
| \(\log_2(Z_\diamond/Z)\) 与 \(\log_2 X\) | 14.97356979 / 3600.4611 |
| 四维标量表的斜圆及矩形系数 | 0.1213203436 / 0.5 |

另取 \(H=\mathbb Z^3\)，沿第一切向取 \((s_i,b_i)=(.01,0),(.01,.5),(.32,.25),(.48,0)\)。高斯和截断复算给 \(\min\delta_{ij}\simeq.0424159407\)，\(A\simeq49.02500117\) 即足以使归一矩阵严格对角占优。数值仅作对照，严格性来自第 4 节的解析估计。
