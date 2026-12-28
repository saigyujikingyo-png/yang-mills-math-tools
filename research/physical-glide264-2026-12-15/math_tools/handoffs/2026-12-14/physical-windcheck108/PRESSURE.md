# 不要求整条尾段的立方首指数趋零

固定[原相接口](../physical-roofaudit100/BRIDGE.md)的一张相容 Wilson 实表，采用[第 107 轮 (3)–(6)、(32)](../physical-mark107/README.md)和[第 108 轮长轴稿](../physical-cusp108/README.md)的其余输入。保留全部 Gauss 谱和整数重数，共用四体积减法。令 \(u_n=2^nu_0\)，\(X_n,J_n,h_n\) 取空间 \((4,8,32)\) 的读数。写 \(\mathcal P_n(\ell)=u_n^4P(u_n\ell)\)，
\[
 p_n=\mathcal P_n(\infty,\infty,\infty,1),\quad
 q_n=\mathcal P_n(\infty,\infty,1,1),\quad
 b_n=\mathcal P_n(\infty,1,1,1).
\]
本篇中 \(q_n\) 只表示压强。令
\[
 V_n=X_n(p_n+q_n^3)
           \left(p_n+\frac{q_n^3}{\log^2(2X_n)}\right).
\]

**条件定理。** 只加 \(\sup_n X_nJ_n<\infty\)。若无严格有限初值，则
\[
 \boxed{\displaystyle
        \liminf_n V_n>0,\qquad \liminf_n X_n b_n^2>0.} \tag{P1}
\]
任一下极限为零即可验收并经原相接口返回共同正隙。这里不假设全尾 \(b_n\to0\)。证明把[绕数 (W1)](../physical-winding108/README.md)与[曲率比较 (89)](../physical-cusp108/QUADRATIC.md)局部化。前者的独立核查见[本目录正文](README.md)。这些假设和费用尚未在原运行上验证。

## 1　沿三条有限边逐次使用同一压强比较

由[第 85 轮 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)，设 \(r\ge1,\ c=r^{-2}\)，则
\[
 \mathcal P_n(\infty,r,y,z)
 \le c\,\mathcal P_n(\infty,1,y,z)
       +(1-c)\mathcal P_n(\infty,\infty,y,z).
\]
\(y,z\) 可为无穷。右边两项系数非负，故可以对另外两边逐项再做。以 \(r=2^k\) 计，换单位须乘 \(r^4=c^{-2}\)。四向全无限值为零，得到
\[
 \begin{split}
 p_{n+k}&\le r^2p_n,\\
 q_{n+k}&\le q_n+2(r^2-1)p_n,\\
 b_{n+k}&\le c b_n+3(1-c)q_n+3r^2(1-c)^2p_n.
 \end{split} \tag{P2}
\]
特别地，若 \(q_n\to0\) 沿一列，则每个固定 \(k\ge0\) 上
\(\limsup b_{n+k}\le4^{-k}\sup b_n\) 沿该列成立。若只用逐轴非增，倍率会是 \(16^k\)，无法由 \(q_n\to0\) 得到这一结论。

另有简单的全尾等价。在 \(b_n\) 有界时，\(q_n\to0\) 蕴含 \(b_n\to0\)，因为每个固定 \(k\) 都给同一个全尾上极限 \(\limsup b_n\le4^{-k}\sup b_n\)。反向由 \(q_n\le b_n\)。因此[绕数稿 (W1)](../physical-winding108/README.md)对每一张聚点的原子结论也可用全尾 \(q_n\to0\) 作输入。

## 2　选出所有固定层移都合格的列

按[面积审计 §1](../physical-areaaudit106/README.md)，无需 \(b_n\to0\) 即有
\[
 h_n\asymp X_n\ge1,\quad h_n\ge1,\quad
 |h_{n+1}-h_n|\le C,\qquad \sup_n b_n<\infty,
\]
和普通迹减 \(h_n\) 后的紧盒界、非零动量上端、固定空间标记紧性。反设沿一列 \(V_n\to0\)。有 \(p_n,q_n\to0\)，因为 \(V_n\ge X_np_n^2\) 且
\(V_n\ge q_n^6 X_n/\log^2(2X_n)\)，后一系数在 \(X_n\ge1\) 上有严格正下界。每个固定 \(k\ge0\) 有 \(X_{n+k}\asymp_k X_n\)，两份 \(\log(2X)\) 也可比。压强单调给 \(p_{n+k}\le16^kp_n,\ q_{n+k}\le16^kq_n\)，所以 \(V_{n+k}\to0\)。

置 \(B=1+\sup_n b_n\)。依次固定正整数 \(j\)，在这列中选足够晚的 \(n_j\)，使
\[
      V_{n_j+2j}<1/j,\qquad b_{n_j+k}\le B\,4^{-j}
                             \quad(j\le k\le3j).
\]
这是 (P2) 在有限个固定 \(k\) 上的应用。故 \(N_j=n_j+2j\) 满足
\[
     V_{N_j}\to0,\qquad b_{N_j+d}\to0
                               \quad(\text{每个固定 }d\in\mathbb Z). \tag{P3}
\]
已完成原来两层提取后才挑这些物理层号。

## 3　绕数论证只需要 (P3) 中的固定层移

对全部 \(N_j+d\) 同时取所用紧盒、标记、斜迹及 \(h_{N_j+d}-h_{N_j}\) 的聚点。只需可数个固定 \(d\)。每个固定空间 \(S\) 在这些列上的原首指数趋零。确实取足够大的固定 \(m\) 使 \(2^m S\) 各边至少一，逐轴压强单调给
\[
 a_{N_j+d}(S)\le \operatorname{vol}(S)16^m b_{N_j+d-m}.
\]
因此正能量与带标记实支在任一固定形状及任意固定短端的两向比较、二阶零原子表示、普通与倾斜截面凸性都可用。奇标记和普通矩形差的严格下端直接取自[第 107 轮 (32)](../physical-mark107/README.md)，该步不要求 \(b_n\to0\)。

写 \(G_d\) 为移 \(d\) 层的聚点，则 \(G_d(\mathbf v)=G_0(2^d\mathbf v)-\Delta_d\)，\(|\Delta_d|\le C|d|\)。若 \(A_{G_0}\equiv0\)，则所有 \(A_{G_d}\equiv0\)，且此族对固定层移封闭。[一阶和 (27)](../physical-cusp108/MELLIN.md)只需这个族，正紧盒常数来自全尾 (3)，无需该族闭合。[本目录正文](README.md) 从一次上端直接导出绕数矛盾，不需对未选层作任何原子判断。故 \(A_{G_0}\not\equiv0\)，再依[长轴稿 (3)–(4)](../physical-cusp108/README.md)得 \(C_{G_0}(2)>0\)。这两式的缩放也只用各个固定层移。平方体积的同时极限用[长短轴稿 §1](../physical-cusp108/HOT.md)的单调修正，先固定 \(G_0\)。

另有一条独立的短推论。若起初沿一列 \(X_n b_n^2\to0\)，同样可选 \(N_j\) 使 \(X_{N_j} b_{N_j}^2\to0\)，因为对每个固定 \(k\) 有 \(b_{n+k}\le16^k b_n\)。[长轴稿 (5)](../physical-cusp108/README.md)的近零窗只在这列用首指数小量，给 \(A_{G_0}\equiv0\)，已矛盾。故 (P1) 的第二项可独立于 (89) 使用。

## 4　随长度改变的辅助层也必须核对

现在只在 \(n=N_j\) 的一条共同聚点列使用[曲率比较 (90)–(98)](../physical-cusp108/QUADRATIC.md)。不能将 (P3) 直接用于随长度变动的层移。以下说明该处的统一性。

1. [同时伸长 (53)–(58)](../physical-cusp108/BOOTSTRAP.md) 中，(53)–(55)、(58) 是同层压强与横轴比较。(57) 用紧形状上端，并先选固定的大倍率 \(D\)，随后需要 \(e^{C_D b_n}\le D^\epsilon\)。所以 (56)、(57) 上端只需该层足够晚、\(b_n\) 小于一个固定正数。此处统一取 \(\epsilon=1/4\)，短边改成 2 只改常数。
2. (90)–(93) 在原层使用上述界。(94)–(95) 另读 \(n'=n+\log_2 r\)，其中 \(r\) 为八进幂，\(P_R=p_n R^3+q_n R\le1\)，\(1\le r\le\min(R^{1/16},P_R^{-1/16})\)。按 (P2)，对全部这些 \(R,r\) 一致有
   \[
     b_{n'}\le b_n+3q_n+3p_n^{7/8}=o(1).
   \]
   用的是 \(P_R\ge p_n\) 及 \(r^2p_n\le p_n^{7/8}\)，在 \(p_n=0\) 时直接成立。因此变层后的 (57)、(93) 也可用。其余两份压强满足原证明所用的 \(p_{n'}\le r^4p_n,\ q_{n'}\le r^4 q_n\)。第二份余缝在时间 \(V/2\)、空间 \((2U,W,2)\)，当 \(2U<V/2\) 时按原 (95) 前的 \(B(U)\) 比较，费用仍为 \(O(p_{n'}S^3+q_{n'}S^2/U+b_{n'}/U)\)。
3. (96) 起只在原层累计。具体地，\(s=p_n+q_n^3\) 时二进终点取 \(R_{\rm end}\asymp\lambda s^{-1/3}\)。从大固定 \(R_0\) 到终点误差为 \(O((\lambda+\lambda^3)^{1/4}+R_0^{-1/4})\)。由 \(C_{G_0}(2)>0\) 得到 (97)，继而 \(h_ns^2\ge c>0\)、\(d_n(2R_{\rm end})\ge c/s\)。若 \(s=0\)，可把终点任意放大，与 \(Z(2R)\le C h_n\) 冲突。

为明确最后的量级，记 \(H=h_ns\)。有 \(c'\sqrt{h_n}\le H=o(h_n)\)，故 \(\log(2H)\asymp\log(2X_n)\)，由 (P3) 得 \(Hp_n\to0\)、\(Hq_n^3=o(\log^2(2H))\)。对固定大 \(M\) 取 \(R_*=M\max(H^{1/3},\sqrt{Hq_n})\)。此时 \(p_nR_*^3+q_nR_*=o_M(\log H)\)，且 \(R_*^{5/2}=o_M(H)\)。于是[对数递推 (59)–(62)](../physical-cusp108/BOOTSTRAP.md)在原层可用，直至某个 \(R\in[R_*,2R_*]\) 仍有 \(s d_n(R)\ge c/2\)。但 (55) 给
\[
 s d_n(R)\le C(Hp_n+M^{-2}+b_n H^{-1/3}).
\]
先固定足够大的 \(M\)，再令 \(j\to\infty\)，即矛盾。这就证明 (P1)。

## 5　可用的读数与反向核查

* (P1) 两式可沿所有实尺度 \(u\to\infty\) 使用。写 \(u=\sigma u_n,\ 1\le\sigma\le2\)。压强单调给 \(p(u)\ge p_{n+1}/16\)，\(q,b\) 同理。第 107 轮 (3) 在 \((\sigma t;\sigma S_*)\)、\(S_*=(4,8,32),\,t=1,2\) 上一致，故 \(X(u)=h_n+O(1)\asymp X_{n+1}\)，两份 \(\log(2X)\) 亦可比。无需随 \(\sigma\) 重新选择无穷子列。
* 由 \(p_n\le q_n\le b_n\) 和有界 \(b_n\)，还得 \(\liminf X_n q_n^2>0\)。单用这个下界会丢掉 (P1) 中两种不同压强的幂。
* 在任意 \(X_n q_n^6=O(1)\) 的子列，(P1) 要求 \(\liminf\sqrt{X_n}\,p_n>0\)，若 \(X_n\to\infty\) 沿该列成立。若热秩不发散，可改用 \(X_n q_n^6\to0\)。仅有 \(O(1)\) 且 \(X_n\) 有界时，对数分母不能让第二项归零。
* 因 \(h_n=O(n+1)\)，(P1) 还给 \(\liminf (n+1)(p_n+q_n^3)(p_n+q_n^3/\log^2(2+n))>0\)。展开三项后用 \(x/\log^2(2x)\) 在无穷处递增即可。
* (P2) 保留 \(q_n\) 前的常数阶系数。仅将两个有限边同时放大，乘 \(r^4\) 后来自 \(c^2 q_n\) 的系数恰为 1。不能据此推出 \(q_{n+k}\le r^{-2}q_n+2r^2p_n\)。[复算脚本](check.py)逐项核对系数和这一反向对照。
