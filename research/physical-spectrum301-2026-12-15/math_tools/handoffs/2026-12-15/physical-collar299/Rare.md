# 短闭路会放大实样中很少见的分量

以下给 [P1–P6](Cross.md) 的边界。采用计数底，公共边和远墙只一态。两半条件独立、反射同律，用逐项严格正的相同 \(K_s,U_s\)，在合并字母上外部有非负 Gram 分解。没有声称它是 Wilson 局部作用。

## 显式有限表

取偶数 \(k\ge2\)，\(q=2^k,\ n=2q^8,\ \delta=q^{-1/2},\ h=(nq)^{-1},\ \varepsilon=h^4\)。中央两个字母 \(a,e\) 取值于
\[
 V=\mathbb F_2\times(\mathbb F_2^4)^k\times(\mathbb F_2^4)^k,\qquad |V|=n .
\]
半侧壁 \(s=(d,i)\)，\(d\in V,\ i\in\mathbb F_2^k\)，取类型 \(\tau=d_0\)。令 \(f(x)=x_1x_2+x_3x_4\) 在二元域取值，\(\chi_\tau(a)\) 将 \(f\) 分别施于第 \(\tau\) 组的 \(k\) 块，\(m_s(a)={\bf1}_{\chi_\tau(a)=i}\)。私端 \(x\in\{*\}\cup V\)。定义
\[
 K_s(a,*)=1,\qquad U_s(e,*)=h,\qquad
 K_s(a,x)=\delta m_s(a){\bf1}_{a=x}+\varepsilon,\quad
 U_s(e,x)={\bf1}_{e=x+d}+\varepsilon \quad(x\in V).
\]
直接相乘得
\[
 H_s(a,e)=\delta P_s(a,e)+h+\delta\varepsilon m_s(a)+\varepsilon+n\varepsilon^2,
 \qquad P_s(a,e)=m_s(a){\bf1}_{e=a+d} .
\]
故 \(h\le H_s-\delta P_s\le2h\)。对每个 \((a,e)\)，恰一份 \(s\) 有 \(P_s(a,e)=1\)，且 \(\sum_s m_s(a)=n\)。积分掉半侧壁以后，
\[
 H(a,e)\equiv h_0=1+\delta+n\delta\varepsilon+nq\varepsilon+n^2q\varepsilon^2\le1+2\delta .
\]
这是一张秩一常数核。每端取非星的真实概率为 \((h_0-1)/h_0\le2\delta\)，故 \(H(B)+H(C)=O(\delta\log n+\delta|\log\delta|)=o(1)\)。这里 \(H(B)\) 表示熵。因此联合 \(I(A:BC\mid s,t)\) 与全部三对条件互信息都趋于零。对有界截断，直接用稀有分量的概率也可检验。

## 与此同时，Perron 比有正概率增长

给任意 \(w\in\mathbb F_2^4\) 和任意 \(j\in\mathbb F_2\)，都能取 \(x\) 使 \(f(x)=f(x+w)=j\)。\(w=0\) 时任取原像。否则交换两对和对内坐标使 \(w_1=1\)，取 \(x_1=0,x_3=1,x_4=j\)，再以 \(x_2\) 解一次方程 \(f(x+w)-f(x)=0\)。两原像大小为十和六，所以 \(\sum_a m_s(a)\le n(10/16)^k\le n/\sqrt q\)。

取异型 \(s=(d,i),t=(d',i')\)。\(\Delta=d+d'\ne0\)。在两组互不相交的块上分别用上面的原像事实，可以选一个 \(a\) 使 \(a,a+\Delta\) 都满足 \(m_s=m_t=1\)。于是 \(P_sP_t^*\) 在这两行有互换的两个一，\(H_sH_t^*\) 的 Perron 根至少 \(\delta^2\)。但 \(P_s,P_t\) 没有公共非零位置，故
\[
 q^{-2}=n^2h^2\le Z_{st}\le 4n^2h^2+4h\delta n/\sqrt q=8q^{-2},\qquad
 \rho_{st}\ge q/8 .
\]
异型有 \((nq)^2/2\) 对，原测度分母 \(\sum_{s,t}Z_{st}=n^2h_0^2\)。因此
\[
 \Pr(\text{异型})\ge1/(2h_0^2)\ge1/8,\qquad
 E(\log\rho)_+\ge\tfrac18\log(q/8),\qquad E\rho\ge q/(2h_0^2).
\]
将 \(k\) 与截断同阶放大可使截断后的补偿也有同阶下端。这个例子只排除从反射半段的 Gram 分解、未给壁的秩一核或小真实互信息直接推出 Perron 补偿小。其两步闭路来自非星分量。它没有在小三对信息下制造大的联合信息。

## 若只给一份非对称表，外部正定也不能限住交叉块

对任意矩形逐点正权 \(V_{ij}\)，使用不交字母集合 \(X\sqcup Y\)。对每对 \(i,j\) 取非负向量 \(v_{ij}=\sqrt{V_{ij}}(e_i+e_j)\)。
\[
 W=I+\sum_{i\in X,j\in Y} v_{ij}v_{ij}^*+\eta\mathbf1\mathbf1^*,\qquad \eta>0
\]
逐元严格正、正定且有非负 Gram 分解，交叉块是 \(V+\eta\)。两根不同臂的新增列各补严格正的小常数。固定有限表后送这两个小量至零，联合律恢复原任意矩形表。有限字母熵连续，逐表选择足够小的常数可保持任意指定信息误差。若要求交叉块精确为 \(V\)，先取 \(\eta<\min V\) 并在 \(v_{ij}\) 中改用 \(V_{ij}-\eta\)。这一步用不同臂选取互斥字母，不能直接替换真实反射平均。
