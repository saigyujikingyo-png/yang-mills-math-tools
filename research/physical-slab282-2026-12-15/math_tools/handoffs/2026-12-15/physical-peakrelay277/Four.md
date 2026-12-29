# 四张片读回峰圆

取[主稿 A277.1–15](README.md)的峰圆，\(s=T/(2k)\)，\(1/2\le s<1\)。选 [B277.1–4](BRIDGES.md) 的两条不同短弧，中间剩下两段空弧 \(a,b\ge0,\ a+b=T-2s,\ a\le b\)。本页的 \(a,b\) 只表示空弧。沿 A277.6 或主稿 §6 的 \(L\ge m\) 版本取限。

从 \(J_F\) 的非空号中再预删 \(O(T^2\sqrt X)\) 个，余集 \(I'\)。删号一律并入空号。令 \(G\) 是删号后的整圈报告，令 \(Y_{a,b}\) 只在两对短片各自都报同一保留号时取该号，其余报空。四张片足够，空弧为零时只需三张。全程同一原圈，保留清单与两对位置无关。

\[
 \boxed{\begin{aligned}
 &\Pr(G\ne\bot)=1/2+O(T^2/\sqrt X),\qquad
      G\ne\bot\ \Longrightarrow\ Y_{a,b}=G,\\
 &\Pr(Y_{a,b}\ne G)
     \le \tfrac12(1+o(1))\exp[-(a/T)(L-2\log T-C)]
              +O(T^2/\sqrt X).
 \end{aligned}}\tag{F277.1}
\]
因此 \(a/m\to z<\infty\) 给出上极限 \(e^{-z}/2\)。只要 \(a/m\to\infty\)，错误就趋于零。可用 \(a\asymp m\log L=o(T)\)，也可取对径间隔得到 \(X^{-1/2+o(1)}\) 上端。任意两种这样的预置读法都针对同一整号。

## 1　按谱重叠删极少数号

以 \(y_p\) 表示 \(W_1\) 的根，设
\[
 {\cal H}=\{p:\log y_p>T^{-1}\},\quad R=|{\cal H}|,\quad
 \Pi=\mathbf1_{\cal H},\qquad  R\le VT^2 .
 \tag{F277.2}
\]
零根归于补集。用主稿 \(V=\sum y_p(y_p-1)^2=O(1)\)。由 B277.2，
\(\sum_{i\in I_0}P_i\preceq C\mathbf1\)，因为对每一 \(f\)，
\[
 \sum_i\|Q_i f\|^2\le\|W_s|f|\|^2\le e^{2cs}\|f\|^2,\qquad
 \sum_{I_0}\|(Q_i-P_i)f\|^2\le D\|f\|^2 .
 \tag{F277.3}
\]
第一步使用短时核逐点非负和真实端片上的划分。取实本征基 \(\xi_p\)。对每一 \(i\)，用 \(Q_i\) 的非负核在分量向量
\(v(x)=(\xi_p(x))_{p\in{\cal H}}\) 上估计
\[
 \sum_i\|\Pi Q_i\Pi\|_2
 \le \sum_i\iint Q_i(x,y)|v(x)||v(y)|\,dxdy
 =\langle |v|,W_s|v|\rangle\le e^{cs}R .
 \tag{F277.4}
\]
所以**只需**从 \(I\) 删去 \(\|\Pi Q_i\Pi\|_2>X^{-1/2}\) 的号，删去的个数至多 \(e^{cs}R\sqrt X\)，B277.3 给出 F277.1 第一行。以下记余集为 \(I'\)。余下号的高热权双投影平方和至多 \(e^{cs}R/\sqrt X\)。这里只给可检验量，尚未给低代价获得 \(\Pi\) 的算法。

## 2　不等时间的真实两次命中

在同一圆上精确有
\[
 F(T)\Pr(Y_{a,b}\ne\bot)=
 \sum_{i\in I'}\operatorname{Tr}(Q_i W_a Q_i W_b)
 =\sum_{p,q} y_p^a y_q^b D_{pq},\qquad
 D_{pq}=\sum_{i\in I'}|\langle \xi_p,Q_i\xi_q\rangle|^2 .
 \tag{F277.5}
\]
间隔零取恒等。为此把实片空间的核零空间也计入，零根零次幂为一。所有项非负。四个界如下。
\[
 \sum D_{pq}\le F(2s)=X+O(1),\quad
 \sup_p\sum_qD_{pq}\le e^{2cs},\quad
 \sum_{p,q\in{\cal H}}D_{pq}\le e^{cs}R/\sqrt X,\quad
 \sum_{\log y_p>0}\log y_p\le \sqrt{XV}.
 \tag{F277.6}
\]
末项用正部项数至多 \(F(1)=X\)。前三项用互斥性、F277.3 和 F277.4。

两指标都在补集时，按 \(e^x-1\le e x\) 对 \(0\le x\le1\)，总量至多 \(X+O(1+T\sqrt X)\)。两指标都在 \({\cal H}\) 的总量由 \(e^{cT}\le F(T)\) 控为 \(O(R\sqrt X)\)。

恰有一个在 \({\cal H}\) 时，两个方向分别至多
\[
 e^{a/T+2cs}\sum_{{\cal H}} y_p^b,\qquad
 e^{b/T+2cs}\sum_{{\cal H}} y_p^a .
 \tag{F277.7}
\]
令 \(M=\sum_{\cal H}y_p^T\)。补集上，\(|y^T-y|\le C T y |y-1|\)，因为指数 \(T-1\ge1\) 的幂在 \([0,e^{1/T}]\) 上导数至多 \(e T\)。故
\[
 M=F(T)-X+O(T\sqrt{XV}+R e^{1/T})=X+O(T\sqrt X+T^2).
\]
对 \(0\le l\le T\)，\(\sum_{\cal H} y_p^l\le M^{l/T}R^{1-l/T}\)。F277.7 第二项因 \(a\le T/2\) 至多 \(O(T\sqrt X)\)。第一项至多
\[
 (1+o(1))X\exp[-(a/T)(L-2\log T-C)] .
\]
用到了 \(c\to0\) 及 \(R=O(T^2)\)。将全部贡献相加，扣除 \(F(T)\Pr(G\ne\bot)\)，得 F277.1。此界不要求补弧已混合。

## 3　后果与范围

同一圆上把第一对短片固定。只要再读到相距至少 \(a\) 的任一预置短片对，整圈非空号就有上面的恢复率。预置菜单可以很大，结论对每一项一致。若看完场再挑一对，应先取并集或使用另证的同时版本。对**任意**两种同间隔位置，因 \(G\) 在任一保留整号上必被读回，双读法错误概率至多 F277.1 第二行之和。对原 \(J_F\) 的错误上端多付 \(O(T^2/\sqrt X)\)。

对径检验还可以删去短片对在本峰圆上的所有边缘质量大于 \(X^{-1/2}\) 的正号，至多 \(\sqrt X\) 个。由 B277.3，整号只少 \(O(X^{-1/2})\) 质量。以两组独立边缘作对照，保留号相遇率至多 \(X^{-1/2}\)，同圆则至少 \(1/2-O(T^2/\sqrt X)\)。[两片版](Two.md) 用另一种估计，允许单片划分，显式扣除体带。
