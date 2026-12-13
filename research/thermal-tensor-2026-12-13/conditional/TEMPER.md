# 原圆换序的有限温度路径与方向费用

只用原短圆和一只独立的原长圆。这里的“温度”指两布局作用之间的辅助插值，
两个实际圆的裸耦合始终相同。以下公式在任一有限格上成立。
文末的渐近只针对辅助步数，在跨体积时直接用有限步不等式。

## 1　路径的亲和度能直接读

以 \(e\) 记保留的真实五片，内部坐标记 \(x\)。
两布局联合法则 \(P,Q\) 的端点亲和度为
\(A_d=\int\sqrt{P_E Q_E}\)，端点坐标和顺序按 [CIRCLE](CIRCLE.md)。
给 \(e\) 后取条件概率密度 \(\mu_i\)，\(0\le i\le n\)，
起终分别为 \(P(dx\mid e),Q(dx\mid e)\)。设 \(v_i=\sqrt{\mu_i}\)。

正向从原 \(P\) 启动，坐标从 \(x_0\) 经可逆核 \(K_i\) 至 \(x_i\)，
\(1\le i<n\)，\(K_i\) 保 \(\mu_i\)。反向从原 \(Q\) 启动，按逆序用同一批核。
给定端点，令 \(S_i=M_{v_i}K_iM_{v_i}^{-1}\)，
这里 \(M_v\) 是乘法，\(K_i\) 作用在函数上。
由详细平衡 \(S_i\) 是自伴收缩，\(S_i v_i=v_i\)。
两条链的完整路径测度记作 \(\mathbb P,\mathbb Q\)，在同一方向排列坐标。
则
\[
\begin{split}
 H&=\operatorname{Aff}(\mathbb P,\mathbb Q)
   =\int \sqrt{P_E Q_E}\,h_e\le A_d,\\
 h_e&=\langle v_n,S_{n-1}\cdots S_1v_0\rangle,\\
 C&=\log{d\mathbb P\over d\mathbb Q}
   =\log{P(e,x_0)\over Q(e,x_{n-1})}
             +\sum_{i=1}^{n-1}\log{\mu_i(x_i)\over\mu_i(x_{i-1})},\\
 H&=E_{\mathbb P}\frac1{1+e^{C/2}}+
    E_{\mathbb Q}\frac1{1+e^{-C/2}} .                            \tag{T1}
\end{split}
\]
核可能只动一个局部块，有保持原场不变的点质量。
此时 \(K_i(x,dy)/K_i(y,dx)\) 的简写应读作详细平衡给的双向路径密度比。
对两条路径开根相乘，第 \(i\) 个核变成其对称化 \(S_i\)。
最后一式在共同底上通分即得。两次得分都在零和一之间。
若给定方向只抽一条链，须以合适的选择概率倒数重权。

特别令 \(D(e,x)=\log[Q(e,x)/P(e,x)]\)，
\(\mu_i\propto P(e,\cdot)\exp(iD/n)\)，得
\[
                 C=-{1\over n}\sum_{i=0}^{n-1}D(e,x_i).          \tag{T2}
\]
两真布局的共同配分相消，中间各表只用同温度同端点内比。
当换序是对合且核的选择也反向等变，可用两倍正向得分。
在一般情形保留两次实验。若用某个前向确定扫描，反向必须把扫描顺序倒过来，
框架、选择概率、逆提议和 Jacobian 也须保持一致。
上式只用核对称性，既不要求桥中间达到平衡，也不假定各步独立。
与 [Neal 的温度转移](https://glizen.com/radfordneal/ttrans.abstract.html) 及
[非平衡候选 Monte Carlo](https://arxiv.org/abs/1105.2278) 的比较见 [SOURCES](SOURCES.md)。

## 2　一个有限步的精确变分式

本节给定 \(e\)，省略下标。为证明引入 \(S_0,S_n\)，
分别为投到 \(v_0,v_n\) 的正交投影。它们对原内积不产生影响，也不要求实际抽样。
令 \(D_i=(I-S_i^2)^{1/2}\)，按以下约束选任意向量表，
\[
  w_{-1}=v_0,\quad w_n=v_n,\quad
            w_{i-1}=S_iw_i+D_i a_i\quad (0\le i\le n).
\]
在实 Hilbert 空间有
\[
 \boxed{\quad {1-h\over1+h}=\min \sum_{i=0}^{n}\|a_i\|^2. \quad}  \tag{T3}
\]
这与 [ENERGY (E2)](ENERGY.md) 有不同的端点条件。
若只给出一张可行表，其费用为 \(R_*\)，便有
\(h\ge [(1-R_*)/(1+R_*)]_+\)。截到零使用了 (T1) 的概率核正性。
任意有符号自伴收缩在 \(h>-1\) 时仍有 (T3)，截到零须另证。

证明取 \(F_{-1}=v_0,\ F_i=S_i F_{i-1}\)，
\(G_n=v_n,\ G_{i-1}=S_iG_i\)。于是 \(F_n=h v_n,\ G_{-1}=h v_0\)。
望远镜给
\[
 1-h=\sum_i\langle D_iF_{i-1},a_i\rangle,\qquad
 \sum_i\|D_iF_{i-1}\|^2=1-h^2 .
\]
这给下端。\(w_i=(F_i+G_i)/(1+h)\)，
\(a_i=D_i F_{i-1}/(1+h)\) 达到下端。\(h=1\) 时同式给零。
若实际只有
\(w_{i-1}=S_iw_i+D_i a_i+\epsilon_i\)，仍有
\[
            1-h\le\sqrt{(1-h^2)R_*}+\sum_i\|\epsilon_i\| .       \tag{T4}
\]
因此给 \(0\le r\le1\)，只要 \(R_*\le r\) 就有
\(h\ge (1-r)/(1+r)-2\sum_i\|\epsilon_i\|\)。
事实上在 \(h\le h_0=(1-r)/(1+r)\) 时，
\(1-h-\sqrt{r(1-h^2)}\ge(1-h)-\sqrt{(1-h)(1-h_0)}\ge(h_0-h)/2\)。

## 3　只给改变布局的两个方向付费

取 \(0\le S_i\le I\)，例如单块条件热浴的随机混合。
记 \(r_i=\langle v_{i-1},v_i\rangle\)，取
\[
 w_i={v_i+v_{i+1}\over1+r_{i+1}}\ (0\le i<n),\qquad
 x_i=w_{i-1}-v_i,\quad y_i=w_i-v_i.
\]
它们对 \(v_i\) 正交，且
\(\|x_i\|^2=(1-r_i)/(1+r_i)\)，\(\|y_i\|^2=(1-r_{i+1})/(1+r_{i+1})\)，
缺项 \(x_0,y_n\) 记零。
令
\(\mathcal J_i(z)=\|(I-S_i)^{-1/2}z\|^2\)，按谱积分定义，
在不动空间上有分量或积分发散时视为正无穷。
则
\[
 {1-h\over 1+h}\le R_{\rm dir}:=
                  \sum_i\big(\mathcal J_i(x_i)+\mathcal J_i(y_i)\big).    \tag{T5}
\]
因为 \(D_i a_i=x_i-S_i y_i\)，在谱坐标 \(0\le l<1\) 上
\((x-ly)^2/(1-l^2)\le (x^2+y^2)/(1-l)\)。
凡右侧有限都给可行的 \(a_i\)。
这条式子只问相邻布局改变的方向。即使全核有额外不动量也可用。

若 \(S_i=\sum_j\alpha_{ij} P_{ij}\)，各 \(P_{ij}\) 为正交投影，\(\alpha_{ij}>0\) 和为一，
\(Q_{ij}=I-P_{ij}\)，则
\[
    \mathcal J_i(z)=
        \inf_{z=\sum_j z_j,\ P_{ij}z_j=0}\sum_j\|z_j\|^2/\alpha_{ij}.    \tag{T6}
\]
证明令 \(B a=\sum_j\sqrt{\alpha_{ij}}Q_{ij}a_j\)，则 \(B B^*=I-S_i\)。
极分解给 \(\operatorname{ran}B=\operatorname{ran}(I-S_i)^{1/2}\)，
最小范数原像的范数平方是左端。无可行项时两端都是无穷。
对热浴要把 \(z_j\) 除以 \(v_i\) 后再要求给块外部的真条件均值为零。
若只分解到 \(z+\delta\)，该步按 (T4) 支付相应的误差，两个方向至多付
\(\|\delta_x\|+\|\delta_y\|\)。不能用误差向量正交性抵掉跨步成本，除非另有证明。

作为较易比较的充分条件，若对上述方向
\(\mathcal J_i(z)\le\|z\|^2/\gamma\) 且 \(0<\gamma\le1\)，则等距指数插值给
\[
     R_{\rm dir}
     \le {2\over\gamma}\sum_{i=1}^n {1-r_i\over1+r_i}
     \le {1\over\gamma}\sum_i-\log r_i
     \le {\operatorname{osc}_x D(e,x)\over4 n\gamma}.             \tag{T7}
\]
令 \(L(t)=\log\int P(e,x)e^{tD(e,x)}dx\)。
每个 \(-\log r_i\) 是区间两端函数值的均值减中点函数值，
至多 \(1/(4n)\) 乘该段导数增量，求和得末式。
在 (T5) 上可改步距和每步更新方案，(T7) 的末项只对等距。

对普通归一化实迹的 Wilson 作用，交换两张真实中心片，其余原场坐标保留。
两中心的磁作用之和不变，四排电面各有 \(M\) 张，单面半迹在 \([-1,1]\) 内。
因此 \(|D|\le8\beta M,\ \operatorname{osc}D\le16\beta M\)。
若各方向的 \(\gamma\) 能直接下控，则
\(n\ge12\beta M/\gamma\) 给 \(h_e\ge1/2\)。
这只保证对端点亲和度的读取效率，不给 \(A_d\) 本身的大小。
其他作用规范应按各面取值范围重新计费。
若坏端集合 \(B\) 上不证方向估计，则
\[
        H\ge\tfrac12\big(A_d-\sqrt{P_E(B)Q_E(B)}\big) .
\]
用的是两种真边缘，不是试验的无条件抽样频率。
对 (T2)，\(x_i/v_i\) 或 \(y_i/v_i\) 是
\((e^{\pm D/(2n)}/\sqrt{E_{\mu_i}e^{\pm D/n}}-r)/(1+r)\)。
这说明该问哪些具体边界响应。条件配分仍可藏在解析判据里，
直接读取 (T1) 不用这些配分。

## 4　固定有限系统的首项与独立因子

给定 \(e\)，只在本节取有限状态且 \(v(t)\) 二阶连续可微，\(S(t)\) 一阶连续可微，
\(S(t)v(t)=v(t)\)，\(0\le S(t)\le I\)。
假定在全路径包含 \(v(t)\) 的一个共同约化空间内，
\(\|S(t)-|v(t)\rangle\langle v(t)|\|\le\kappa<1\)。
用 \(i/n\) 的等距样本作 (T1)，则
\[
  \lim_{n\to\infty} n(1-h_e)=
    {1\over2}\int_0^1
    \left\langle v'(t),{I+S(t)\over I-S(t)}v'(t)\right\rangle dt. \tag{T8}
\]
逆只在约化空间的瞬时正交补上使用。此处的 \(n\) 是人为插值步数，和物理时距的格步数分开。
不假定在任意体积上一致收敛。

证明写 \(F_i=c_i v_i+z_i,\ z_i\perp v_i\)，
\(B_i=S_i-|v_i\rangle\langle v_i|\)，
\(a(t)=-(I-B(t))^{-1}B(t)v'(t)\)，\(\delta=1/n\)。
对内部步骤有
\[
  c_i=r_i c_{i-1}+\langle v_i-v_{i-1},z_{i-1}\rangle,\qquad
  z_i=B_i\left[z_{i-1}+c_{i-1}(v_{i-1}-v_i)\right].
\]
第一式在最后的正交投影也成立。由第二式、\(|c|\le1\) 与几何求和，
先得 \(z_i=O(\delta)\)，再由第一式得 \(c_i=1+O(\delta)\)。
在第二式减去 \(\delta a(i/n)\)，因 \(a\) 为 Lipschitz，
余项有收缩 \(\kappa\) 加 \(O(\delta^2)\)，故
\(z_i=\delta a(i/n)+O(\delta^2+\delta\kappa^i)\) 至 \(n-1\)。
由 \(1-r_i=\|v_i-v_{i-1}\|^2/2\)，第一式求和并乘 \(n\)，
得 \(\int [\|v'\|^2/2-\langle v',a\rangle]dt\)，化简即 (T8)。

对指数路径 \(v'(t)=(D-E_tD)v(t)/2\)，右端是平衡态下
\[
          {1\over8}\int_0^1
      \big[\operatorname{Var}_t D+
              2\sum_{k\ge1}\operatorname{Cov}_t(D_0,D_k)\big]\,dt .        \tag{T9}
\]
\(D_k\) 来自固定同一 \(t\) 下的核。由几何级数和约化条件得到，
不是非平衡链沿途的样本方差。它和
[热力学度量](https://arxiv.org/abs/1201.4166) 的时间相关成本有同样的结构。
若改用 \(t=t(\tau)\) 的光滑进度，(T8) 中局部密度乘 \(t'(\tau)^2\)。
原密度记为 \(G(t)\)，Cauchy 给最优首项为
\((\int_0^1\sqrt{G(t)}dt)^2\)，正密度时取等速，零点可先加一个正常数再趋零。

**张量积。** 独立因子有各自的真实端与辅助核，按同一时钟取条件直积。
有 \(h=\prod_j h_j\)。故 (T3) 的精确最小值 \(R=(1-h)/(1+h)\) 满足
\[
        \operatorname{arctanh} R
                =\sum_j\operatorname{arctanh} R_j .              \tag{T10}
\]
允许零亲和度时取扩展实数。各因子的 \(G\) 对同一时间相加，
可由 (T8) 的导数按不同因子正交分拆直接看出。允许并行且每个因子自行选进度时，
先各自按弧长匀速即可，不能把整表一律乘因子数。
若一个因子的根恒定且每个核固定它，则该因子的 \(h\) 为一，导数费用为零。
即使这个旁观因子有完全不动的非平凡函数，仍不影响活动因子的精确式；
(T5) 的两方向也都只读活动因子张量上共同根的空间。
若因子间有未条件化的共同标签，先固定它或重新计算联合项，不能直接乘。
