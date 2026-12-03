# 完整时间矩阵可以直接上控的一类区域

在[两端同时外移](COLUMNS.md)的同一个 Wilson 热圆上，现固定一个预选的空间边集合 S，各边互不共面，大小 k。每步释放的列可取 S 的任意子集。全程最大步数 m，保留固定正物理长度的补弧。把第 1 步起 S 上覆盖的最大外弧一次放开，即空间列时间标签从 \(N+1\) 到 \(2N-1\)，仅放开这些空间边。未放开的全部原链接信息记 \(\mathcal W_*\)。两张初始墙都保留，所以 \(F_0\) 对 \(\mathcal W_*\) 可测。

## 1　共同外部使病态时间矩阵也能处理

令 \(\mathcal R=I-E[\cdot\mid\mathcal W_*]\)。所有试词 \(S_i\) 只须满足 \(E[S_i\mid\mathcal W_*]=0\)，可以混用任意时间、空间及阶数。按[外弧规则](OUTER.md)逐步构造的试词满足这个条件，因为 \(\mathcal W_*\subseteq\mathcal W_i\)。记 \(\mathcal E\) 为试词的闭线性包。对任意确定复系数 \(\lambda_j\)，令 \(\lambda_{m+1}=0\)，有
\[
 Z_\lambda=\sum_{j=1}^m\lambda_j(F_{j-1}-F_j),\qquad
 \|\Pi_{\mathcal E} Z_\lambda\|^2
 \le \|\mathcal R Z_\lambda\|^2
 \le \underbrace{\sum_{j=1}^m|\lambda_{j+1}-\lambda_j|^2}_{Q_\lambda}
     \underbrace{\sum_{j=1}^m B_j(S)}_{\mathcal B(S)} .       \tag{13}
\]
这里 \(B_j(S)\) 按 (10) 放开 S 在**整圆**上的空间列。证明为
\[
 \mathcal R Z_\lambda=\sum_{j=1}^m(\lambda_{j+1}-\lambda_j)\mathcal R F_j,
 \qquad
 \|\mathcal RF_j\|^2\le B_j(S).
\]
第一式用求和分部和 \(\mathcal RF_0=0\)，第二式用嵌套条件方差。再作 Hilbert 空间 Cauchy 即得。对有限个试词，左端是完整 \(r^*C^\dagger r\)，其中 \(C_{il}=\langle S_i,S_l\rangle,\ r_i=\langle S_i,Z_\lambda\rangle\)。所有跨步响应都在，零空间自动与 r 正交。没有条件数损失，允许随格距重训和同时扩表，但必须维持共同零条件均值。

## 2　哪些物理时间组合能用

若 \(\lambda_j\) 是固定物理时间上的 Lipschitz 权，末端在一个格步内降至零，则 \(Q_\lambda=O(a)\)。一个例子是把 \((F_0-F_j)\) 在一段固定物理宽度的终点区间内等权平均，系数先为 1 再线性减到零。由 (11)
\[
 \|\Pi_{\mathcal E} Z_\lambda\|^2
   = O\!\left(k\,a^{5/2-2c_+}(1+\log(1/a))^4\right).          \tag{14}
\]
因此 \(k=O(a^{-13/8})\) 仍趋零，一整条固定物理长度的纵边直线给 \(o(a^{5/8})\)。这也控制先对每个终点分别优化再对平方取平均，因为
\[
 \sum_{j=1}^m \|\Pi_{\mathcal E_j}(F_0-F_j)\|^2
 \le \sum_j\|\mathcal R F_j\|^2\le\mathcal B(S)
\]
对每个满足共同零均值条件的试词族 \(\mathcal E_j\) 都成立。

若归一所用的真值 \(\|Z_\lambda\|^2=\sum|\lambda_j|^2d_j\) 本身趋零，则 (14) 只给绝对上端。对单个硬截终点，\(Q_\lambda=1\)，从 (13) 直接读到的是 (11) 的较弱指数。若旧前缀校正器改变零条件均值，必须保留 \((I-\mathcal R)S_i\) 的代价。若各步换列后并集含共面相互作用，(10) 不能直接用于并集。

## 3　不指定光滑权的补充

记 \(H_a(t)=H_{\lfloor t/a\rfloor}\)。在固定正补弧的物理区间，假设同一源 \(H_0\) 一致有界。沿任给的细化列可抽子列使该单调函数在单调极限 H 的每个内点连续处收敛。对其中任一连续点 t 和任意 \(j_a a\to t\)，令 I 为 t 后方物理宽度 \(\epsilon\) 内的格点。由塔性质和三角不等式
\[
 \|\mathcal R(F_0-F_{j_a})\|
 \le \sqrt{H_{j_a}-H_{\max I}}+\sqrt{\mathcal B(S)/|I|},
\]
其中 I 可取从 \(j_a\) 到 \(\lfloor(t+\epsilon)/a\rfloor\)，时间范围稍作预留。第一项来自两端预测之差，第二项来自终点均值。若 \(k=O(a^{-13/8})\)，先沿子列细化，再令 \(t+\epsilon\) 沿连续点降至 t，右端趋零。这给出该子列上除至多可数个物理终点以外的结论。未证明任意预先指定的终点必为连续点，亦未证明极限 H 唯一。
