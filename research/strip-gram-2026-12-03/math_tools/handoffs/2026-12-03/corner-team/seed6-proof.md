# 原 Wilson 族的短距幂界与同点四词

2026 年 12 月 3 日。固定十月构造 [3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的同一运行。下文从原证明中保留粗层参数，给出新的纸面推论。未另行编译为 Lean 定理。

**结论。** [实轴交叉稿](seed5-explore.md) 式 (2) 所需的 \(J_F\) 幂界可以由原构造取得。设同时词 \(F\) 有 \(n\) 个互异的空间锚，第 \(j\) 个原字母的登记级别为 \(d_j\)，另带 \(\ell_j\) 次固定阶、归一的一格差分。设
\[
                 w(F)=\sum_{j=1}^n(d_j+\ell_j).
\]
对任意 \(\delta>0\)，充分小的固定正物理间距 \(s\)，以及足够大的原物理周期 \(P\)，有
\[
 \boxed{\quad\limsup_{N\to\infty}J_{F,N,P}(s_N)
       \le C_{F,\delta}\,s^{-4w(F)-\delta},\qquad s_N\longrightarrow s.\quad}       \tag{1}
\]
\(N\) 在本文表示细化层号，格距为 \(a_N\)，每轴格数为 \(P/a_N\)。\(s_N\) 是物理长度，取格距的整数倍。常数与 \(s,P\) 无关，细化起点允许依赖 \(s\)。所以在原来的两次极限下，任意固定 \(\theta>0\)、\(s(P)=P^{-\theta+o(1)}\) 均给
\[
       \limsup_{N\to\infty}J_{F,N,P}(s_N)
          \le P^{4\theta w(F)+o(1)} .                                  \tag{2}
\]
不必另找间距子列。若使用[同时间稠密性](seed5-jets.md)中全部固定分级原字母，可直接令所有 \(\ell_j=0\)。此时第 2 节中格差的额外论证可以省掉。

## 1　固定运行与量词

取[事先选定的运行](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L12-L31>) \(R\)，写 \(C=R.\mathrm{family}\)。[同一个 Run 的字段与定理](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L40-L75>)给 \(R.\mathrm{makes}\)，且对简单群有
\[
           (R.\mathrm{again}\ h_G).1.\mathrm{control}
                 : \mathrm{Extraction.Wcmain}\ C .
\]
这里没有重新挑选场族。实际的细端耦合 \(C.\beta(N,p)\) 和柱函数 \(C.O\) 见[原族定义](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L24-L46>)。外盒编号为 \(p\)，对应 \(P=P_p\)。[全体积滤子](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L12-L20>)中的最终成立，精确等于所有充分大的细化层 \(N\) 对全部 \(p\) 成立。

[FixedBounds](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52>)的对外字段确实只保证每个固定 \(r>0\) 各有一个上界。所需的额外信息在它的证明上游。[Wcmain 与 centeredBudget](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Center.lean#L21-L40>)给每个固定级 \(d\)、半径 \(R_0>0\)、\(\varepsilon>0\) 一个 \(A<\infty\)，顺序为
\[
 \exists A\ge0\quad \forall k\ge C.\mathrm{ref}(d)\quad
 \forall^{\mathrm{event}}N\quad \forall p,\ \forall \|v\|\le R_0,\ \forall o .
\]
在以 \(o\) 为中心、物理边长 \(a_k\) 的棋盘上，原插入位于允许的内域，其中心铺排读数 \(\mathrm{rootTest}\) 至多
\[
                         A\,a_k^{-d-\varepsilon}.                     \tag{3}
\]
最重要的是 \(A\) 在粗层 \(k\) 以前选定，细化起点在 \(k\) 以后选。原文 [Rent.primaries](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L120-L128>)为取得存在性直接用了 \(\varepsilon=1\)。由它引用的 Wcmain 可原样保留任意固定的正 \(\varepsilon\)。

## 2　归一格差也有跨粗层的统一价格

记单槽的 \(\ell\) 次差为 \(D_{\mathrm{lat}}^\ell F\)，各次可以沿不同坐标。[原定义](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L15-L21>)每次都已除以 \(a_N\)。对每个固定的这类字母，存在一个只依赖字母、差分表和 \(\varepsilon\) 的 \(A'\)，使下式对所有充分大的粗层 \(k\) 成立，在每个这样的 \(k\) 下对充分大的 \(N\) 和所有 \(p\) 成立，
\[
 \mathrm{rootTest}_k(D_{\mathrm{lat}}^\ell F)
                           \le A'\,a_k^{-d-\ell-\varepsilon}.           \tag{4}
\]
同时保留 [Affords](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L16-L35>) 所要求的固定有限支撑、平移与中心内域。证明如下。

1. 在 [Run.financed 的实际实例化](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L24-L33>)中，提升级别恰为 \(d'=d+\ell\)。[prepared_rows](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Paid.lean#L47-L49>)给这一等级的系数行 \(x\)，使 \(\mathrm{upper}(x)-D_{\mathrm{lat}}^\ell F\) 的读数最终由趋零费用控制。
2. [Moneys.cap](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Moneys.lean#L23-L38>)先选一个固定探针层 \(k_0\) 和固定探针，得到投影系数行 \(y=\mathrm{display}(x)\) 的范数在整个 mesh 上最终不超过一个常数 \(Z\)。\(k_0\) 在该存在性证明内用完。待估插入的铺排层 \(k\) 尚未出现，所以 \(Z\) 与 \(k\) 无关。
3. [Moneys.improved 的分解](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Moneys.lean#L65-L78>)给 \(\mathrm{upper}(x-y)\) 另一项趋零费用。两个误差各由 fixed_cost 按 1 支付。对 \(\mathrm{upper}(y)\) 用半径 \(\max(1,Z)\) 的 (3)。[中心半范数的相加与变号](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L61-L92>)便给
\[
 \mathrm{rootTest}_k(D_{\mathrm{lat}}^\ell F)
      \le A a_k^{-d'-\varepsilon}+2
      \le (A+2)a_k^{-d'-\varepsilon}.
\]
两个趋零项的细化起点都允许依赖 \(k\)，每一项只加 1。以上是在原 Funded 存在性证明内显式保留其费用函数。单独引用抽象 Funded 的定义不会给出这一增长率。

符号坐标变换和共轭保留登记级别，见[标签定义](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Register.lean#L86-L95>)及[原格反射等式](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L17-L19>)。反向差等于平移一格的前向差乘负号，多阶亦然。故任意固定的反射像也满足 (4)，只需对有限组字母取共同常数。

## 3　恢复从任意物理间距到粗层的精确选择

设共有 \(m\ge1\) 个插入，允许各槽不同。令 \(D_i=1/a_i\)，\(L_i=\log D_i\)，记 \(b_i=D_{i+1}/D_i\)。由[原日程](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L46>)和[步长、尺度的定义](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L133>)，\(b_i\ge3\)。原族的 Levels 包含 [Fits](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L131-L139>)，其中 [mesh 字段](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L97-L103>) 给出 Gentle，故
\[
       \frac{L_{i+1}}{L_i}
       =1+\frac{\log b_i}{L_i}\longrightarrow1 .
\]
上游也有[此比值的直接引理](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/North/Lauder.lean#L14-L19>)。实际的 \(b_i\) 可以很大，这里只使用对数尺度比。

假定所有插入锚两两的[周期最大距离](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Site.lean#L77-L87>)乘 \(a_N\) 至少为 \(r\)。选
\[
 l=\min\{i:a_i<r\},\qquad h=\min\{j:3^j>6m\},\qquad k=l+h.              \tag{5}
\]
对充分小的 \(r\)，\(k\) 已超过所有固定字母在 (4) 中的粗层起点。由选法有
\[
            6m a_k<a_l<r\le a_{l-1}.                                  \tag{6}
\]
可以直接在 [Cohort 的铺排证明](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L37-L66>)中指定这两个层。第 41–47 行选层时只用了 \(a_l<r,\ 6m a_k<a_l,\ k\ge l\) 和各槽已经具有中心估计。第 48 行以后才选细化起点。具体地，边长 \(a_l/a_N\) 的棋盘只需平移一个共同原点，使每个锚离格壁至少 \(3a_k/a_N\) 格。逐坐标的禁用长度总和由 (6) 控制。因 \(a_l<r\)，两个不同锚不能在同一格内。第 63–66 行借助 [staff 的中心搬移](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L17-L32>)及棋盘反射正性，给出同一普通圆的原始 Wilson 期望
\[
 \left|\mathbb E_{N,p}\prod_{j=1}^m
               D_{\mathrm{lat}}^{\ell_j}O_j(z_j)\right|
      \le \Big(\prod_j A'_j\Big) D_k^{\,W+m\varepsilon},
       \qquad W=\sum_{j=1}^m(d_j+\ell_j).                              \tag{7}
\]
因此没有来自相邻粗层额外放大的未知费用。抽象 cohort 只写了“最终所有 \(k\)”，在此使用的是其证明内部列出的充分条件。

由 \(L_{l-1}\le\log(1/r)<L_l\) 和固定的 \(h\)，
\[
 1<\frac{L_k}{\log(1/r)}
 \le\prod_{i=l-1}^{l+h-1}\frac{L_{i+1}}{L_i}
 \le (1+\gamma_l)^{h+1}\longrightarrow1,\qquad
 \gamma_l=\max_{l-1\le i<l+h}\frac{\log b_i}{L_i}.
\]
取 \(\varepsilon=\delta/(2m)\)，再令 \(r\) 足够小，使 \((W+\delta/2)(1+\gamma_l)^{h+1}\le W+\delta\)。于是对任意 \(\delta>0\)，
\[
 \boxed{\quad\forall\,0<r<r_0\quad \exists N_0(r)\quad
    \forall N\ge N_0(r),\ \forall p,\ \forall z\ {\rm with\ separation}\ge r,
    \quad \left|\mathbb E_{N,p}\prod_j D_{\mathrm{lat}}^{\ell_j}O_j(z_j)\right|
       \le C_\delta r^{-W-\delta} .\quad}                              \tag{8}
\]
分离距离按物理单位。这里 \(C_\delta\) 和 \(r_0\) 还可以依赖整组固定字母和差分表。只需要某个有限幂时，甚至可直接迭代[上游的网距不等式](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L132-L162>) \(a_{i+1}\ge c a_i^2\)，得到 \(D_k\le c^{-(2^{h+1}-1)}r^{-2^{h+1}}\)。这给独立的粗略核对。

## 4　同点、反射实虚部与多盒

在[实轴交叉稿](seed5-explore.md)式 (1) 的 \(x=y\) 情形，四份词的中心位于 \(0,s_N,P/2,P/2+s_N\)。同一份内空间锚有固定正间距。不同份的同一锚在时间上至少隔 \(s_N\)，除两条短弧外的时间分离为宏观量。固定的有限支撑、差分重定位和反射中心的取整只造成 \(O_F(a_N)\) 偏移。因此先固定 \(P,s\)，充分细时可令 \(r=s/2\)。四份均在原普通圆上，用 \(m=4n,\ W=4w(F)\) 代入 (8) 即得 (1)。反射实部、虚部及固定有限线性组合逐项展开，取各项的最大 \(w(F)\) 即可。所有位置的估计一致，空间平均不改变上界。

取 \(s(P)=P^{-\theta+o(1)}\)。先对每个 \(P\) 做原细化上极限，再对 \(P\) 取上极限，得到
\[
 \limsup_{P\to\infty}
 \frac{\log^+(\limsup_N J_{F,N,P}(s_N))}{\log P}
            \le (4w(F)+\delta)\theta .
\]
最后令 \(\delta\downarrow0\) 即为 (2)。没有令 \(N\) 和 \(P\) 沿未获授权的联动路径同时趋于无穷。

对任意固定 \(b\) 个相互分离的盒，若各盒全取同点并按真实格反射复制，每个四词中心仍按上面的短弧放置，且跨盒所有锚分离至少 \(s/2\)，则直接令 \(m=4bn\)。全同点联合读数的绝对值至多
\[
                      C_{F,b,\delta}s^{-4b w(F)-\delta}.              \tag{9}
\]
取 \(1/b\) 次幂后得到单盒级别的损耗。本项只给全同点联合读数的上界，部分碰撞若要另用棋盘或其他插值，仍须核对其格内位置与反射配对。这里不将各盒当作独立统计事件。

## 5　代回奇差估计与复算

在[实轴交叉稿](seed5-explore.md)式 (9)，若平移点数 \(\mathcal M\asymp P^3\)，则同点项满足
\[
    \mathcal M^{-1}s^{-3}J_F(s)
       \le P^{-3+\theta(3+4w(F))+o(1)} .
\]
给定任意损失 \(\zeta>0\)，可以先选 \(\theta>0\) 使 \(\theta(4w(F)+4)<\zeta\)，再选固定奇差截断阶 \(m_{\rm diff}\ge2+3/\theta\)。异点余项 \(s^{m_{\rm diff}-2}\) 至多 \(P^{-3+o(1)}\)。高阶差分只在异点的固定分离估计中使用，没有把这个阶数计入 \(J_F\) 的分级。至此解决了短距输入。三圆曲率、热端集中及其它谱条件仍需各自的论证。

[复算程序](seed6-proof.py)可单独用 Python 3 运行。加上参数 \(\texttt{--tree}\) 和十月提交的检出目录，可同时核对所引用的 18 个上游原件。程序不依赖 Lean 或第三方包。固定提交的组合 SHA-256 为
\[
 \texttt{92aa04798a54da941f15189fcd50547bdff468c19102a01b67be3ad670f1606f}.
\]

程序用整数和有理数检查了 210 组铺排及相邻尺度比较。对测试日程 \(b_i=3^{(i+1)^2}\) 和三槽样例 \((d,\ell)=(2,1),(3,0),(4,2)\)，\(w=12\)。单盒、四盒及十六盒时，(5) 的 \(h\) 分别为 4、6、7，程序分别核得 (8) 的幂不超过 49、193、769。取 \(\theta=1/416\)，截断阶 1250，单盒异点项的衰减指数为 3，同点项按宽松幂 49 计为 \(23/8\)。这些数字只验证尺度代数，测试日程不用于替代原运行。
