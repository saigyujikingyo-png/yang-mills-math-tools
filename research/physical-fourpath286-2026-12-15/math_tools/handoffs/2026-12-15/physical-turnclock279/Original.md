# #279 规则一的原更新谱与原幂

在 [Positive §1–6](Positive.md) 规则一固定实数 \(w\)。记
\[
 d=e^{-w},\quad R=1-e^{-d},\quad n=|I|\sim X,\quad
 p_i=\mu(A_i),\quad a=\sum_i p_i=1/2+o(1).
\]
本页的 \(K\) 是保真圆律的自伴 Markov 更新，\(0\preceq K\preceq I\)，保留要求允许 \(o(1)\) 的失败。取限顺序与 [#277 §1](../physical-peakrelay277/README.md) 一致。所有子空间及事件均先在当前原格上构造。

## 1　原更新前 \(n\) 个谱值

在 \(1^\perp\) 上取 \(K\) 的前 \(n\) 个从大到小的变分值
\[
 \lambda_j=\sup_{\dim H=j}\inf_{0\ne f\in H}\frac{\langle f,K f\rangle}{\|f\|^2}.
\]
这也允许本质谱及非平凡固定空间。沿任一共同弱收敛子列，记这些值的经验律极限为 \(\rho\)，PK6 可见号压缩的经验律极限为 \(\nu\)。有
\[
 \boxed{\quad B=\int(t^{-1}-1)\,d\nu\le R,
 \qquad \int(\lambda^{-1}-1)\,d\rho\le B-\frac{B^2}{d}.\quad} \tag{M1}
\]
因此令 \(h=\min(R,d/2)\)，\(D=h-h^2/d<R\)，任意 \(0<\theta<1\) 有
\[
 \liminf X^{-1}\operatorname{rank}\mathbf1_{(\theta,1]}(K|_{1^\perp})
 \ge 1-D\frac{\theta}{1-\theta}. \tag{M2}
\]
确实 \(\rho([0,\theta])\le D\theta/(1-\theta)\)，开集 \((\theta,1]\) 取下极限即可。比如 \(w=0\) 时，PK2 的系数 \(1-e^{-1}\) 在原核可改为 \(1/4\)。这也说明 PK6 在压缩上的可达性不能用来论证同一常数在原核上可达。未证 M1、M2 最优。

## 2　空号中达标号的计数

用 [TC7](Blocks.md) 的单片分类及名单。定义 \(B_i\) 为真空号且该号出现比例严格大于 \((\log L+w-m^{-1/2})/L\) 的事件，名单外取空集。记 \(N=\sum_i1_{B_i}\)。
\[
 \mu(\cup_iB_i)\le aR+o(1),\qquad
 \sum_i\mu(B_i)=E N\le ad+o(1),\qquad
 \sum_i\Pr(U\in A_i,V\notin A_i\cup B_i)=o(1). \tag{M3}
\]
第一条由 TC1。第三条由 TC7 的非空好样本读错比例严格小于 \(m^{-1/2}/L\)。若一端是这样的 \(i\) 样本，另一端的共同保留位置上必读到足够多次 \(i\)。另一端若也为好非空则同号。

第二条要重新数见证，不能从第一条直接得到。用 [Sharp §2–3](Sharp.md) 的同一随机抽点格，把 \(w\) 换成 \(w-m^{-1/2}\)。对每条固定路径、每个达标号分别有 \(1-o(1)\) 的抽点成功率，误差一致。按号作期望即可，不要求一次抽样让所有号同时成功。若没有相距至少 \(K_{\rm grid}\) 的同号命中对，各个成功号都有一个首命中中心，不同号的中心不同。故成功号个数由 Sharp (4) 求和前的中心事件数上控。其与真空号相交后的期望至多 \((1/2+o(1))e^{-w+m^{-1/2}}\)。若有远对，成功号数至多为格数 \(\lceil L(\log L)^6\rceil\)，而该坏事件与空号相交的概率为 \(O(L^{-9+o(1)})\)。乘积趋零。平均并除以 \(1-o(1)\) 得第二条。

这里 \(N\) 在空号之外定为零。上述计数只涉及真实格片。固定 \(w\) 使 \(d\) 独立于限序。规则二没有相应的固定 \(d\) 预算，本页的严格改进不用于规则二。

## 3　有限维迹差

令 \(V\) 为任意一组非空号的正交单位指示列，\(P=VV^*\)。只在 \(C=V^*KV\) 正定时使用下式。写
\[
 U=K^{1/2}VC^{-1/2},\quad
 H=U^*KU=C^{-1/2}(V^*K^2V)C^{-1/2},\quad
 E=C^{-1}V^*K(I-P)KVC^{-1}.
\]
\(U\) 是等距映射，\(C\preceq H\preceq I\)，且
\(I+E=C^{-1/2}HC^{-1/2}\preceq C^{-1}\)。有
\[
 \begin{aligned}
 \operatorname{Tr}(C^{-1}-H^{-1})
 &=\operatorname{Tr}\{C^{-1}[I-(I+E)^{-1}]\}\\
 &\ge \operatorname{Tr}\{(I+E)[I-(I+E)^{-1}]\}
 =\operatorname{Tr}E=\|(I-P)KVC^{-1}\|_{\rm HS}^2. \tag{M4}
 \end{aligned}
\]
所乘方括号正半定，只用正半定二因子的迹非负。没有假定两矩阵可交换。\(H\) 的有序根逐个不超过原算子在含常数空间上的相应变分值。

## 4　证明 M1

写 \(q_{iD}=\langle1_{A_i},K1_D\rangle\)，\(t_i=q_{ii}/p_i\)。按 M3 与 B277.3 可删去 \(o(n)\) 行，使余行一致满足
\[
 p_i=(1+o(1))a/n,\qquad q_{iB_i}/p_i=1-t_i+o(1),\qquad
 \sum_{j\ne i,\ j\in I} q_{ij}/p_i=o(1).
\]
例如各相对误差的加权均值趋零后按均值平方根删行，且 \(p_i\asymp1/n\)。同 PK5 的非负对称行界，在余行的任意子集有 \(\|C-\operatorname{diag}(t_i)\|_{\rm op}=o(1)\)。压缩交错和删常数至多另损两行，所以所有 \(t_i\) 的经验律也趋于 \(\nu\)。

先固定 \(\delta>0\) 为 \(\nu\) 的连续点，再只保留 \(t_i\ge\delta\) 的余行，记集合为 \(J\)。此时 \(C\succeq(\delta/2)I\)，\(C^{-1}=\operatorname{diag}(1/t_i)+o_\delta(1)\) 为算子范数结论。记
\(B_\delta=\int_{[\delta,1]}(t^{-1}-1)\,d\nu\)。有
\[
 n^{-1}\operatorname{Tr}(C^{-1}-I)\to B_\delta.
\]
在 M4 右端换上述对角逆，除以 \(n\) 的代价是 \(o_\delta(1)\)。每列在 \(B_i\) 上没有 \(P\) 分量。逐列作 Cauchy，再对各列作 Cauchy，得
\[
 \begin{aligned}
 \frac{\operatorname{Tr}E}{n}
 &\ge \frac1n\sum_{i\in J}\frac{q_{iB_i}^2}{t_i^2 p_i\mu(B_i)}-o_\delta(1)\\
 &\ge \frac{(\sum_{i\in J} q_{iB_i}/t_i)^2}
          {n\sum_{i\in J}p_i\mu(B_i)}-o_\delta(1).
 \end{aligned}
\]
零分母项按零贡献。由 M3 分母至多 \(a^2d+o(1)\)，分子为 \((a B_\delta+o(1))^2\)。从而
\[
 \limsup n^{-1}\operatorname{Tr}(H^{-1}-I)
 \le B_\delta-B_\delta^2/d .
\]
令 \(f_M(x)=\min(M,x^{-1}-1)\)，在零取 \(M\)。对含常数的原算子用变分比较，前 \(|J|\) 个值的 \(f_M\) 和至多为上式的迹。添回行及去掉常数使归一代价不超过 \(M(n-|J|+1)/n\)。所以
\[
 \int f_M\,d\rho\le B_\delta-B_\delta^2/d+M\nu([0,\delta)).
\]
固定 \(M\) 令 \(\delta\downarrow0\)。PK6 先保证 \(\nu\{0\}=0\) 且 \(B_\delta\to B\)。再令 \(M\to\infty\)，即 M1。这里没有对坏行或有限格的全压缩取逆。

## 5　先乘幂再压缩

设 \(P_G\) 是到 \({\cal V}\cap1^\perp\) 的投影。沿同一子列，记 \(u=\int t\,d\nu\ge(1+R)^{-1}\)。对任意固定实数 \(r\ge2\)，
\[
 \boxed{\quad
 \liminf n^{-1}\operatorname{Tr}(P_G K^r P_G)
 \ge u\left(u+\frac{(1-u)^2}{du}\right)^{r-1}.
 \quad} \tag{M5}
\]
证明先用所有非空指示列。\(r=2\) 的每列平方范数在 \(A_i\) 上至少贡献 \(t_i^2\)，在 \(B_i\) 上至少贡献 \(q_{iB_i}^2/(p_i\mu(B_i))\)。如 §4 仅去掉 \(o(n)\) 行，在第二项不带 \(1/t_i\) 使用同一 Cauchy，得 \(u^2+(1-u)^2/d\)。也可把 \(u^2\) 改为 \(\int t^2 d\nu\)。添空号去常数的迹代价至多二。对 \(P_G\) 各正交基向量的原谱概率测度取平均，再按 \(\lambda\) 加权归一，用 \(x^{r-1}\) 的凸性即得 M5。右边在 \([(1+R)^{-1},1]\) 上的最小值严格大于 \((1+R)^{-r}\)。因此 PK6 末段对先乘幂的 Jensen 界在规则一固定 \(w\)、\(r\ge2\) 时可严格提高。
