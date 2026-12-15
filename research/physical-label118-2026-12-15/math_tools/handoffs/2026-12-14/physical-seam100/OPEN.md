# 薄带上的换接、辅助空间与有符号近似

用 [NOTATION](NOTATION.md) 所列输入，取真长圆原格两片 \(P=P_b\)。
\(a=a_D=D\pi^2/720,\ c=c_D=15a,\ \mathcal N=(R/\delta)^3\)。
若 \(b\) 有界，\(a,c\) 各换成 (47) 的 \(a_{D,b},c_{D,b}\)。
全节给出真原片的排除方向，只需 [局部核及开段](../physical-costaudit100/OPEN.md)
和 [CUT (4)](CUT.md) 中的长圆界。对该方向，不需要 (6) 的移动短圈公式。
有界步分支用原格直接比较，也不需要对 (5) 不允许的 \(R\) 使用 (4)。
在 (C9) 的长圆迹用格长 \(q\asymp b y_N^2\) 的
[TRACE (13)](../../2026-12-13/physical-source98/TRACE.md)
及迹单调性即可。

## 1　任意原换接，保留的是哪两张片

定义 \(S=P_X\otimes P_Y\)，\(p=dP/dS\)，\(\iota=\log p\)。
取任意固定 \(0\le\rho<c\)，次数 \(\log k\le(\rho+o(1))\mathcal N\)。
若在两种布局下，同一保留坐标的边缘分别是
\(P\) 和 \(k\) 项非负乘积混合 \(Q\)，则任意以这组坐标为公共底的
完整路径亲和度、最大公共质量及两向成功子流质量的上界为
\[
             \exp[-(\mathcal E_D(\rho)-o(1))\mathcal N].           \tag{53}
\]
曲线取 [正成本表](../physical-costaudit100/README.md)，
固定 \(b\) 用 [同格版本](../physical-costaudit100/GAUSSIAN.md)。
这里成功子流须在两个边缘都由相应概率律支配，并在这组坐标上相等。
证明为投影后取公共质量，再用 (C13)。这不要求提议本身可逆。
若负票权有额外总因子 \(z\)，用亲和度上界时另乘 \(\sqrt z\)。
例如当正票根为 \(P_+\)，运输后换回原坐标的概率为 \(P_-\)，
\(C=-\log(dP_-/dP_+)\)，则
\[
 E_+ \min(1,z e^{-C})\le \sqrt z\,{\rm Aff}(P_+,P_-),\qquad
 P_+(C\le v)\le e^{v/2}{\rm Aff}(P_+,P_-).
\]
如 \(C\) 用未归一的两种作用计算，必须同时补配分比。
在 \(\log z=o(\mathcal N)\) 时不能用此放大消去严格正的指数。

若两份独立普通长圆比较配对与交换配对，
完整保留四张指定片，则按 [CYCLE (C18)](../physical-costaudit100/CYCLE.md)
可用 \(a\) 替代 (53) 的 \(\mathcal E_D(\rho)\)，无需转成单对产品。
这包含交换独立两片、原伙伴保持不动的攻击，也允许保留规范轨道。
因原两片密度对每片独立规范不变，给轨道后可各自按 Haar 抽轨道点，
局部抽样给回完整两片，轨道版本的两向比较等价。
两真实片的名义距离、裸参数和原圆要一致，换成另一个圆时须另证。
若只保留部分坐标或按场变化选择切口，不能直接用整片费。
预先枚举 \(e^{o(\mathcal N)}\) 种允许布局时，可逐种支配后相加。

## 2　信息低尾及带符号的密度

固定 \(0<c_0<a\)。有 \(\eta>0\) 使
\[
            P(\iota\le c_0\mathcal N)\le e^{-\eta\mathcal N}.      \tag{54}
\]
在事件非空时取条件律，成本 \(d\) 为其负对数概率。
条件互信息至多 \(d+c_0\mathcal N\)，因以 \(S\) 作乘积参考。
据 [REPEAT (46)](REPEAT.md) 及 [SHORT (48)](SHORT.md) 已足够推出 (54)。
若只想用开段证明，直接用
[DUAL (D3)](../physical-repeataudit100/DUAL.md)，\(s=1\)，\(J\) 为常数，
先选有限 \(\lambda\) 使 \(\Psi_{1,\lambda}>c_0\)。
其 (D1) 逐条件应用于 (C12) 即可，给出
\(\liminf d/\mathcal N\ge(\Psi_{1,\lambda}-c_0)/(1+\lambda)\)。
固定 \(b\) 分支同理。

现取 \(E=\{\iota>c_0\mathcal N\}\)。
对 \(P_X\) 几乎每个 \(x\)，有 \(P_Y(E_x)\le e^{-c_0\mathcal N}\)。
令 \(q\) 为相对于 \(S\) 的任意有限秩可积核，允许复数。若其秩 \(\le k\)，则
\[
           P(E)\le \|p-q\|_{L^1(S)}+k e^{-c_0\mathcal N}.         \tag{55}
\]
可在各列的张成空间取 [单位对偶基](../../2026-12-13/physical-order95/RANK.md)，
于是对 \(D(y)=\|q(\cdot,y)\|_1\)，
\(|q(x,y)|\le D(y)H(x)\)，\(\int H\,dP_X\le k\)。
令 \(t(y)=\int_{E^y}|q(x,y)|dP_X/D(y)\)，零列取零。
以 \(1_E-t(y)\) 检验 \(p-|q|\)。这个函数模至多一，且对 \(|q|\) 积分为零。
对 \(p\) 的第二项恰为 \(\int t(y)dP_Y\le k e^{-c_0\mathcal N}\)，证毕。
因此若 \(\limsup\log k/\mathcal N<a\)，即使不限制相消大小，
最小一范数误差仍为 \(1-O(e^{-\eta'\mathcal N})\)，零核给上端。
这里对有符号核收的是一范数，不能直接按概率表的总变差解释。

若还要求 \(\int q\,dS=1\)，结论可提高到 \(2-O(e^{-c'\mathcal N})\)。
令 \(\theta=\sqrt{k e^{-c_0\mathcal N}}\)。
从 \(E\) 中剔除 \(t(y)>\theta\) 的列，所得 \(E'\) 有 \(P(E')\ge P(E)-\theta\)，
且 \(\int_{E'} |q|\,dS\le\theta\|q\|_1\)。
用 \(2{\bf1}_{E'}-1\) 测试实部，
\((1+2\theta)\|p-q\|_1\ge2P(E)-4\theta\)。
任意归一乘积律给误差上端二。

## 3　局部辅助空间只付一次秩

\(W\) 是左右带任意辅助空间的单位 Hilbert 张量，左、右主坐标以 \(P_X,P_Y\) 为底，
\(w(x,y)=\|W(x,y)\|_{\rm aux}\)。若左右 Schmidt 秩不超过 \(k\)，则
\[
 \int\sqrt p\, w\,dS
 \le\sqrt{P(E^c)}+\sqrt{k e^{-c_0\mathcal N}},
 \qquad
 \left(\int\sqrt p\, w\,dS\right)^4
        \le k\, \operatorname{Tr}\big[(A A^*)^2\big],\quad
                    A(x,y)=\sqrt{p(x,y)}.                          \tag{56}
\]
左式将 \(\sqrt p\) 在 \(E\) 上沿 \(W\) 的逐点单位方向提升，零处可用零。
固定 \(y\) 后将提升投到 \(W\) 的左支撑。由正交单位基 \(u_j\) 及 Cauchy，
投影的平方范数至多
\(\sum_j \int_{E^y}\|u_j(x)\|^2dP_X\)，
因 \(\int p(x,y)dP_X=1\)。对 \(y\) 积分，给出第一式。
右式将全表同样提升为辅助核 \(A'\)。逐项算四圈迹时，辅助收缩的模不超过
该圈四个辅助 Hilbert–Schmidt 范数的积，故
\(\operatorname{Tr}[(A'A'^*)^2]\le\operatorname{Tr}[(AA^*)^2]\)。
前 \(k\) 个奇异值平方和至多 \(\sqrt{k\operatorname{Tr}[(A'A'^*)^2]}\)，得证。
再用 (C18)，给出对数速率 \(\rho<a\) 时至少 \((a-\rho)/4\) 的亲和度指数。
任意固定 \(p_0\ge2\) 也可延至 \(2p_0\) 圈，指数下端为
\([s_{D,p_0}-(p_0-1)\rho]/(2p_0)\)。
左式和 (55) 沿用分析侧热谱张量回件的切片检验思路。
以上没有对一般辅助空间主张 (31) 的系数 \(15a\)。

## 4　余下的动力学

原电层、两片间任何 \(o(1)\) 物理距离的整带保留法均受上述条件制约。
这是薄带对换接造成的限制。固定正物理宽度的运输另见
[WORK](../physical-annuli100/WORK.md)，
其中须在同一原场计入磁面、真实测度比及 Jacobian。
当 \(\delta\) 保持固定或增长时，不能把本页的 \(o(1)\) 当作已经控制。
