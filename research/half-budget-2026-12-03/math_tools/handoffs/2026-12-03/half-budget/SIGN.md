# 允许旧预测再读一个二值符号

先独立核查[原稿第 100 阶](../propagated-cut/INNOVATION.md)，再用同一条共享边上的一组不同阶读数降低代价。给定 \(\mathcal R\) 为全部过去和中央七边外部，\(\mathcal R_+=\mathcal R\vee\sigma(v)\)。两种误差记
\[
 V=E|m-E[m|\mathcal R]|^2,\quad
 V_+=E|m-E[m|\mathcal R_+]|^2 .
\]
条件版本以同一 \(\mathcal R\) 取期望。旧预测允许外部和 v 任意组合。下端在给定 \(\mathcal R\) 后仍平均 v 的两种读数。

## 1　原单频检查

给定除了共享 z 边 q 以外的全场。令 \(t'=q\cdot(A-B)/|A-B|\)，A、B 为其余两条三边绕路，\(v=\operatorname{sgn}t'\)。分母零的例外集由私有边密度排除。其条件密度为
\[
 D(t)=\frac2{\pi Z(s)}\sqrt{1-t^2}\ e^{at}
       \operatorname{sinhc}(b\sqrt{1-t^2}),\qquad
 s=\sqrt{a^2+b^2}\le6\beta .
\]
\(Z(s)=\sum_{i\ge0}(s/2)^{2i}/[i!(i+1)!]\)，\(b\ge0\)。两档 \(s<16\)。在 \(|t|\le1/16\)，平方根偏离 1 至多 \(1/256\)。用角平均的模比较得 \(|D(t)|\le4D(0)\)。因此在 \(l=1/1024\) 上，\(D(lz)/D(0)\) 的 Taylor 系数绝对值至多 \(4\cdot64^{-i}\)。

令 \(z=t'/l=\cos\theta\)，只在 \(|z|\le1\) 用 \(-\sin(100\theta)\)。换元时要乘 \(\sin\theta\)。其与次数不超过 98 的多项式积分全消，正半段积分为 \(100/9999\)。乘符号后只需密度偶部，扣 \(4/4095\) 足够。用 \(3^{-16}/2\le D(0)\le3^{16}\) 复出原条件泄漏小于 \(10^{-160}\)，有符号响应大于 \(10^{-13}\)。与 m 的配对要先把 m 展成未来原词，不能把 m 视作不读 q。

## 2　加权的 192 个频率

改取 \(l=1/32,\ K\ge1\)。令 \(j=2K,\ldots,8K-1\)，\(M_j=2j\)，
\[
 Z_K=\mathbf1_{|t'|\le l}\sum_j
       \frac{(-1)^{j+1}}{M_j}\sin(M_j\arccos(t'/l)),\qquad
 S_K=\sum_j M_j^{-2}\ge3/(32K).
\]
指示域外逐项定义为零。求和下端由积分比较。记给定 q 外部后的期望为 \(E_q\)。同一场下
\[
 E_q[Z_Kv]\ge \tfrac85 lD(0)S_K,\qquad
 E_q Z_K^2\le 2lD(0)S_K,\qquad
 |E_q Z_K|\le\delta_K ,
 \quad
 \delta_K=4l\,3^{28}\tfrac{16}{15}
                 \sum_j16^{-(M_j-1)}/M_j .                       \tag{5}
\]
证明如下。密度偶部除 \(D(0)\) 在 \([0,1]\) 为
\[
 F(z)=\cosh(alz)\frac{\sinh(b\sqrt{1-l^2z^2})}{\sinh b}.
\]
b 为零按连续值。第一因子从 1 增到至多 \(8/7\)，第二从 1 降到至少 \(1-17l^2\)，因为 \(b\coth b\le 1+b\)。故总变差不超过 \(1/7+(8/7)17l^2<1/5\)。原函数
\[
 \int_0^\theta(-1)^{j+1}\sin(M_j u)\sin u\,du
\]
模至多 \(M_j/(M_j^2-1)\)，且在 \(\pi/2\) 恰取正上端。对 \(F(\cos\theta)\) 积分分部，得每项保留至少 \(4/5\)。这是第一式。Z 的平方为偶，丢去换元中的 \(\sin\theta\le1\)，再按正弦正交给第二式。不能把每个频率的单独平方成本粗暴乘频率数。

在 \(|t|\le1/2\) 有 \(|\sqrt{1-t^2}-1|\le1/4\)，故 \(|D(t)|\le2\cdot3^{12}D(0)\)。缩到 l 后 Taylor 比为 \(1/16\)，每个频率全消至 \(M_j-2\)，用 \(D(0)\le3^{16}\) 得末式。

## 3　把听见符号的成本放回同一波

设 \(m=E[\zeta\mid X_0]\)，\(\zeta\) 只读第 1 片或更晚，故回到全部过去至 0 的条件均值仍为 m。写
\[
 E[m|\mathcal R_+]=\Pi m+b_0(v-\Pi v),\qquad
 h_0=\tfrac85 l d_0 S_K,\qquad U_K=\frac{\sqrt2}{(8/5)\sqrt{l d_0 S_K}},
 \quad 0<d_0\le D(0).
\]
给定 \(\mathcal R\)，(5) 的响应下端 h 和二矩上端用同一个 \(E[D(0)|\mathcal R]\)，故 \(h\ge h_0\)，\(\sqrt{E[Z_K^2|\mathcal R]}/h\le U_K\)。Z 只读中央，先配 \(\zeta\) 再在 q 上条件积分。条件 Cauchy 给
\[
 (h-\delta_K)|b_0|
     \le h U_K \sqrt{V_+(\mathcal R)}
             +\delta_K(E[|\zeta||\mathcal R]+|\Pi m|).
\]
再用 \(\sqrt{V(\mathcal R)}\le \sqrt{V_+(\mathcal R)}+|b_0|\)。令 \(a_K=\delta_K/h_0<1\)，取整体二范数或保留条件范数，得
\[
 \boxed{\quad
 \sqrt{V_+}\ \ge\
 \frac{[(1-a_K)\sqrt V-a_K(\|\zeta\|_2+\|m\|_2)]_+}
      {1-a_K+U_K} .\quad}                                        \tag{6}
\]
此处没有把正交分量的条件范数误认成 \(|b_0|\)，只用了 \(\operatorname{Var}(v|\mathcal R)\le1\)。

取 \(K=32\)，频率 128 至 510，\(S_K\ge3/1024\)。两档用 \(s\le13.8,15.07\) 分别得到 \(d_0=1/24000,1/75000\)，且 \(\delta_K<10^{-142}\)。[原七边 (2)](../corner-team/seed21-explore.md) 的非零 \(m=aPv+bP^2v,\ |a|\ge2\cdot10^{-7}|b|\)，归一 \(|a|^2+|b|^2=1\)，有逐 \(\mathcal R\) 的 \(V>10^{-250}\)。此时 \(\zeta=a v_1+b v_2\)，两个范数之和小于 3。由 (6)，按两个耦合的顺序，
\[
     V_+(\mathcal R)>4.8\cdot10^{-259},\qquad
     V_+(\mathcal R)>1.5\cdot10^{-259}.
\]
一般系数乘回 \(|a|^2+|b|^2\)。这是依赖上游 23 阶原场估计的严格算术加强。没有增加独立统计信息。

## 4　随时间选择频率

沿用 [ROW](ROW.md) 的同一波，取 \(\zeta=(P^{n-1}p(P^d)v)(X_1)\)。固定 k、d、两生产耦合，\(K=n+32\) 时 \(U_K=O(\sqrt n)\)，\(a_K\) 指数小。由 [KERNEL (4)](KERNEL.md) 及 (6)，
\[
                   V_+^{1/(2n)}\longrightarrow B_* .
\]
任意其他固定有限正耦合可把 l 缩到 \(1/(32+12\beta)\)，复圆盘上用 \(2e^{(3/4)6\beta}\)，\(D(0)\) 用相应固定正下端。第一因子的增幅和第二因子的变差仍在上面的预算内。此延伸只涉及固定 β 的符号校正，(4) 的回拉按其原假设使用。旧信息若加入整组其他符号，未证明同样的结论。
