# 只看立方热权的起始判据

取 [ANGLE](../physical-cooling85/ANGLE.md) 的同一张形状表，保留 \(p(\infty^4)=0\)。在空间 \(T,T,T\) 和热时长 \(T\)，令
\[
 A(T)=\log Z(T,T,T,T),\quad b(T)=T^4 p(\infty,T,T,T),\quad
 S(T)=A(T)-b(T),\quad
 q_i(T)=\exp[-T E_i(T,T,T)-S(T)] .
\]
\(H(T)=-\sum_i q_i\log q_i\) 表示热熵。固定正整数 \(k\)，\(Q(T)=\sum_{i>k}q_i(T)\) 是去掉前 \(k\) 个按重数编号的热权后剩下的概率。

**判据。** 以下任一条件均足以给出 [INTEGER (25)](../physical-cooling85/INTEGER.md) 的平台，整数 \(k_0\) 在 \(1\) 与 \(k\) 之间。

1. \(\limsup_{T\to\infty} Q(T)<1/4\) 且 \(\liminf_{T\to\infty} Q(T)=0\)。
2. 对某个 \(0<\theta<1\) 和某列 \(T_n\to\infty\)，有 \(\sup_n A(\theta T_n)<\infty\) 且 \(Q(T_n)\to0\)。

第一条特别包括 \(Q(T)\to0\)。由 [EXTERIOR (46)](../physical-cooling85/EXTERIOR.md) 和 \(h!\delta_h\le h Q\)，其等价表述为 \(\delta_{k+1}(T)\to0\)，其中 \(h=k+1\)。后者只涉及同一空间上的 \(k+1\) 个普通时长。全实尾条件不自动从整数稀疏取样推出。第二条允许只取整数序列和固定有理数 \(\theta\)。

本页先给出独立的熵估计和从中心到邻盒的转移。最后从一个固定网格传到全部大尺度时，使用 [EXTERIOR](../physical-cooling85/EXTERIOR.md) 的外幂迭代。只需谱隙时，可在 §2 的有限网格处停止。平台后的精细指数见 [CROWD](CROWD.md)。

## 1　熵积分的短区间相消

先只假设 \(Q(T)\le\lambda<1/4\) 对大 \(T\) 成立。则
\[
                           \sup_{T\ge1} A(T)<\infty .              \tag{T1}
\]
由首权 \(q_1=e^{-S}\ge (1-\lambda)/k\)，有 \(S=O(1)\)。取固定 \(0<\alpha<1\)，将时间换到 \(\alpha T\)，横截面仍是 \(T,T,T\)。记相应的真空归一对数迹为 \(S_{\rm short}\)。前 \(k\) 项熵至多 \(\log k+1/e\)，对其余项按概率 \(q_i/Q\) 用对数的凹性，
\[
 -\sum_{i>k} q_i\log q_i
  \le \frac{Q}{1-\alpha}
       \left(\log\sum_{i>k} q_i^\alpha-\log Q\right).
\]
\(Q=0\) 直接略去。由
\[
 \log\sum_i q_i^\alpha=S_{\rm short}-\alpha S
       =\log Z(\alpha T,T,T,T)-\alpha A(T)
       \le \alpha^{-3} A(\alpha T)-\alpha A(T)
\]
和左端非负，得到
\[
 H(T)\le C_{\alpha,k}+
    \frac{\lambda}{1-\alpha}\{\alpha^{-3} A(\alpha T)-\alpha A(T)\}.
                                                                    \tag{T2}
\]
归一时的 \(-\alpha A(T)\) 需要保留。

由 [BARRIER (33)](../physical-cooling85/BARRIER.md)，
\(T A'(T)=4(A(T)-H(T))\)。积分并用 \(A(T)/T^4\to0\)，有
\[
              A(T)=4\int_1^\infty H(Tu)\,\frac{du}{u^5}.
\]
[COOL (10)](../physical-cooling85/COOL.md) 的 \(A(T)=O(T^2)\) 允许把 (T2) 的两项分开积分。第一项换变量 \(v=\alpha u\)，区间 \([1,\infty)\) 上的两个积分完全相消，故
\[
 A(T)\le C_{\alpha,k}+
       \frac{4\lambda\alpha}{1-\alpha}
                 \int_\alpha^1 A(Tv)\,\frac{dv}{v^5}.              \tag{T3}
\]
最后积分算子的总质量趋于 \(4\lambda\) 当 \(\alpha\uparrow1\)。固定使其小于 1 的 \(\alpha\)，在 \([T_0,L]\) 取上确界，右边至多用到同一段和固定初段 \([\alpha T_0,T_0]\)。这就给出 (T1)。不需知道 \(Q\) 的下降速度。

若 \(Q(T)\to0\)，从 (T1) 和上述熵界还得到 \(H(T)\le\log k+o(1)\)，从而 \(\limsup A(T)\le\log k\)。这里把头部的熵换成 \((1-Q)\log(k/(1-Q))\)，对尾部只用一次固定 \(\alpha\)。

## 2　用一个短立方控制有序能级的移动

现在只用第二条假设，略写 \(T=T_n\)。由 \(Q\to0,\ e^{S(T)}\le k/(1-Q)\) 得
\[
                  T E_{k+1}(T,T,T)\to\infty .
\]
固定任意 \(D>1\)。把一根空间轴从 \(T\) 伸到 \(sT\)，\(1\le s\le D\)，另两根 \(Y,Z\in[T,DT]\)。在 [CROWD (C5)](CROWD.md) 取 \(r=\theta T\)，有
\[
 K\le(D-\theta)/(1-\theta),\qquad
 T g(\theta T)\le D^2\theta^{-3} A(\theta T).
\]
连用三次，得到
\[
          \inf_{{\bf L}\in[T,DT]^3}T E_{k+1}({\bf L})\to\infty .
\]
同时 \(S_{\bf L}(\theta T)\le D^3\theta^{-3} A(\theta T)\)。在同一横截面从 \(\theta T\) 延长到 \(T\)，即得
\[
 \sup_{{\bf L}\in[T,DT]^3}
       \sum_{i>k}e^{-TE_i({\bf L})}\longrightarrow0.              \tag{T4}
\]
这一步只在形状表上使用。把 \(D\) 取为 [EXTERIOR (43)](../physical-cooling85/EXTERIOR.md) 所需的固定最大倍数，得到 \(M(T_n)\to0\)，(45) 给 \(e_p\) 的正指数。

## 3　从网格到平台

选取一个充分大的 \(n\)，固定 \(s=T_n\)，使 \(C_k M(s)<1/2\)。由 [EXTERIOR (45) 及 (55)](../physical-cooling85/EXTERIOR.md)，沿 \(s_j=2^j s\) 有 \(M(s_j)\le C_k^{-1}2^{-2^j}\)，可沿二倍序列把三根有限轴依次放开。

具体用 (55) 之后三根有限轴依次加倍的式子，令 \(D_0\) 为该文 (42) 的次数，
\[
 0\le p(\infty,s_j,s_j,s_j)-p(\infty,s_{j+1},s_{j+1},s_{j+1})
     \le 9\log(2k)\,s_j^{-4}M(s_j)^{1/[2k(D_0+1)]}.
\]
这里两条保留轴分别在 \(s_j,2s_j\) 中取值。沿 \(j\) 望远镜到无限，使用 \(p(\infty^4)=0\)，得 \(b(s_j)\) 指数小。由 \(0\le b(T)\le(T/s_j)^4 b(s_j)\) 对 \(s_j\le T\le2s_j\) 成立，全部大尺度上也有指数上端。

按 [BARRIER](../physical-cooling85/BARRIER.md)，这给整数平台。由 [INTEGER (27)–(28)](../physical-cooling85/INTEGER.md)，平台上前 \(k_0\) 个热权均趋于 \(1/k_0\)，其余总质量趋零。已知沿 \(T_n\) 有 \(Q(T_n)\to0\)，故 \(k_0\le k\)。本节只需第 85 轮外幂法的定性传递，§1–2 的常数不依赖其大次数。

## 4　四分之一是 (T1) 的临界值

用 [SHARP (15)](../physical-cooling85/SHARP.md) 的同一 \(D,F\)，把四个扇区作直和
\[
             Z_\oplus(\mathbf l)=
                  \sum_{i=1}^4 D(l_i,\prod_{a\ne i}l_a).
\]
每轴仍有正谱、整数重数、同一置换对称配分和全无限归一。核只要求非负，直和不要求严格正。在空间 \(T,T,T\)，三个空间扇区的首指数为 \(\gamma T\)，第四扇区为 \(\gamma/T^3\)，其中 \(\gamma=\pi/12\)。对 \(T>1\)，
\[
 A(T)=\log4+\gamma T^2+F(T^2),\qquad
             Q(T)=1-\tfrac34 e^{-F(T^2)}\quad(k=3).
\]
所以 \(Q(T)\to1/4\) 而 \(A(T)\) 无界。这验证 (T1) 的严格余量有实际必要。例子没有满足第一条的下极限零条件，也未构造 Wilson 场，不能用它否定针对该场的更强结论。
