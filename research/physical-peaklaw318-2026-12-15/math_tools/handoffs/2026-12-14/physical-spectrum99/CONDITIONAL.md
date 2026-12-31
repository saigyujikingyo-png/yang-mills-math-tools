# 允许条件核的前 \(r\) 个方向，只多付 \(2\log r\)

这是 [小盒判据](PATCH.md) 的加强。门槛仍是体积分数。
先固定一批原链接的值 \(a\)，再看另一端片的**条件二阶矩算子**，
允许取任意多个有符号方向。无需训练预测器，无需控制算子中极小的正特征值。
按 [CLASSICAL](CLASSICAL.md) 定义 \(P,p,v_x,f,K_s\)。

## 1　原条件谱

对第 \(i\) 个小盒，\(a_i=x|_{A_i}\)。在另一端原片的 Hilbert 空间置
\[
       R_i(a)=\mathbb E_p[\,|v_X\rangle\langle v_X|\mid a_i=a\,],
       \qquad
       V_i(r)=\int p_i(a)\sum_{\ell=1}^r\lambda_\ell(R_i(a))\,da .       \tag{K1}
\]
每个 \(R_i(a)\) 正、迹一，特征值降序计重。其平均恰为 \(f^* f\)，
故 \(\|\mathbb E R_i\|_{\rm op}=1/K_s\)。
平均向量外积不大于二阶矩，因而
\[
                  U_i\le V_i(1)\le V_i(r)\le1 .
\]
若只固定原链值，记 \(u\) 是余部，\(M_a(u,u')=\mathcal L^s((a,u),(a,u'))\)。
这是在**同一固定链接值**上看两端的连续核，仍对余部按 Haar 积分。
对任意一只盒有
\[
               V_i(r)=
           \frac{\int da\,\sum_{\ell\le r}\lambda_\ell(M_a)}
                {\operatorname{Tr}\mathcal L^s}.                   \tag{K2}
\]
事实上以 \(f((a,u),y)\) 为核的算子 \(F_a\) 满足
\(F_a^* F_a=p_i(a) R_i(a)\)，
\(F_a F_a^*=M_a/\operatorname{Tr}\mathcal L^s\)。
这里按原 Haar 直接积分的是**未归一**有序根和，
没有将 \(\mathcal L^s\) 换成中间每步都钉住 \(a\) 的转移。
链值连续时光滑核保证这些对象有意义。式 (K1) 也可直接用于小盒局部可测读数。

## 2　上端与证明

任取两两可按 [PATCH](PATCH.md) 分开的读区，其乘积支配费用为 \(B_{ij}\)。
可各用不同的正整数 \(r_i\)。有
\[
 \boxed{\quad
      \sum_i V_i(r_i)\le1+
                2\sum_{i<j}\left(\frac{e^{B_{ij}}r_i r_j}{K_s}\right)^{1/3}.
       \quad}                                                       \tag{K3}
\]
对 \(k=m^3\) 只平移小盒，记 \(V=V_i(r),\ B_*=\max B_{ij}\)，得
\[
 \boxed{\qquad
     V>1/k\quad\Longrightarrow\quad
     \log K_s\le B_*+2\log r+3\log\frac{k-1}{V-1/k}.
       \qquad}                                                       \tag{K4}
\]
这控制的是原时间全迹，重数和近真空全部保留。

令 \(P_i(a)\) 为 \(R_i(a)\) 前 \(r_i\) 个正方向的正交投影，
不足时全取。可用固定可数基投到各根空间后按序 Gram–Schmidt 选取。
根可由可数稠密集的极小极大式给出，正特征值投影可由
\((1+n(R-\lambda)^2)^{-1}\) 的强限取得，故可测。
置
\[
      u_i(x)=P_i(a_i)v_x,\qquad
      w_i(x)=\|R_i(a_i)^{-1/2}u_i(x)\| .
\]
逆只在保留的有限正空间使用。按定义，
\[
  \mathbb E_p\|u_i\|^2=\mathbb E_p\langle v_X,u_i\rangle=V_i(r_i),\qquad
  \mathbb E_p[w_i^2|a_i]=\operatorname{rank}P_i(a_i)\le r_i .
\]
空投影取 \(w_i=0\)。用 \(\|v-\sum_i u_i\|_{L^2(p)}^2\ge0\)，
只需估计每个交叉项。
给一对盒的读数 \(a,c\)，令
\[
 H(a,c)=\operatorname{Tr}(R_i(a)R_j(c)),\qquad
 \int p_i(a)p_j(c) H(a,c)\,da\,dc
       =\operatorname{Tr}[(f^* f)^2]= K_{2s}/K_s^2\le 1/K_s .                       \tag{K5}
\]
最后一步用 \(K_{2s}\le K_s\)。
用 \(\|R_i^{1/2}R_j^{1/2}\|_{\rm op}\le\sqrt{H}\)，
并用两个投影向量长度至多一，得到
\[
          |\langle u_i(x),u_j(x)\rangle|
            \le\min(1,w_i w_j\sqrt H)\le(w_i^2w_j^2H)^{1/3}.
\]
由 [STRIPS (Q1)](STRIPS.md)，
\(p_{ij}\le e^{B_{ij}}\sigma_i\sigma_j\)，
其中 \(\sigma_i,\sigma_j\) 可随这一对而变。在 \(p\) 下几乎处处，
\[
 w_i^2 w_j^2 H\le e^{B_{ij}}
       \left(\frac{p_i p_j}{p_{ij}} H\right)
       \left(\frac{\sigma_i}{p_i}w_i^2\right)
       \left(\frac{\sigma_j}{p_j}w_j^2\right).
\]
取三次根、积分、用三项 Hölder。第一括号的期望由 (K5) 至多 \(1/K_s\)，
后两项的期望由条件二次矩至多 \(r_i,r_j\)。得到 (K3)。
这一步保留了所有模式的联合二次矩，没有对每对本征向量分别付费。

**更强的左端。** (K5) 不必取最后一步。于是 (K3) 右侧分母的
\(K_s\) 可换成 \(K_s^2/K_{2s}\)，(K4) 左端可换成
\(2\log K_s-\log K_{2s}\)。这也是第 98 轮热核算法中的二阶熵。

### 小盒的量子测量

(K3) 允许先在每只小盒上做任一有限或可数结果的量子测量，
再看另一端片的条件态。无需限制测量在链值上对角。
令各盒的正算子值测度为 \(E_i(a)\)，满足 \(\sum_a E_i(a)=I\)。
因支撑分离，可联合测量。给联合结果 \(z=(a_1,\ldots,a_k)\)，
在另一端取未归一密度算子
\[
        L_z=\operatorname{Tr}_X[(\textstyle\prod_i E_i(a_i)\otimes I)
                                           |f\rangle\langle f|].
\]
它为正，因偏迹内可将平方根放在两边。取谱分解
\(L_z=\sum_b p(z,b)|v_{z,b}\rangle\langle v_{z,b}|\)，仅用正权。
以 \((z,b)\) 为上述证明中的 \(x\)，联合概率为 \(p(z,b)\)。
则 \(R_i(a)\) 恰为只知道第 \(i\) 只盒测量结果时另一端的条件密度算子。
所有 \(L_z\) 之和为原另一端热态。两盒结果的联合分布仍由 (Q1) 支配。
证明中只用 \(v_x\) 为单位矢，对复数交叉项取实部再以绝对值放大。
故 (K3)、(K4) 和更强的二阶熵版本全部保留。

因其它盒的结果在计算 \(V_i\) 时全部忘掉，对每一盒可独立优化测量，
用逼近上确界的测量再取极限。这个上确界也能覆盖原链值读数。
将连续读数用有限可测分割逐次逼近，
条件密度在平均迹范数收敛，前 \(r\) 个根和对迹范数为一阶 Lipschitz。
前者可先把迹类值可积函数用有限简单函数逼近，再用条件平均的收缩性。
后者直接用秩至多 \(r\) 投影下的最大权重表示。

## 3　低温可留多少方向

沿 [PATCH 第 2 节](PATCH.md) 的原提取及其全部纸面前提，
仍取 \(s/d_N\sim C_0\log R\) 和给定 \(\theta\)。
若任意大原盒各有任意深原格满足
\[
             V-m^{-3}\ge e^{-R^{\alpha+o(1)}},\qquad
             \log r\le R^{\eta+o(1)},\qquad
                        0\le\alpha,\eta<3 ,
\]
则
\[
               \Delta_\xi\ge\min(3-\alpha,3-\eta,d(\theta))/C_0
\]
对每个原指定支撑相成立。特别，**固定一个单位物理小盒**，
取 \(r=\lceil\exp(R^2)\rceil\)。
若 \(V\ge(1+\delta)R^{-3}\)，任意固定 \(\delta>0\)，
即得 \(\Delta_\xi\ge1/C_0\)。取固定充分小的间隙即可。
若无共同正隙，对任意固定 \(\eta<3\)、任意随盒和细格变化而满足上式的 \(r\)，
[PATCH (PCH3)](PATCH.md) 及其任意 \(q<1/3\) 的定量上端
对 \(V(r)\) 仍然成立。

可用其它易证的下端代替求根。例如对每个 \(a\) 选一个秩至多 \(r\) 的投影，
其在 \(R_i(a)\) 下的权重给相应下端。给出 \(r\) 份可测候选条件振幅时，
只看它们的线性包，允许非正交和带符号。
也可用原四片相遇量
\[
   \mathbb E_{a_i}\operatorname{Tr}[R_i(a_i)^2]
    =\mathbb E_{x,x'|a_i,\ a_i}
       \frac{|\mathcal L^s(x,x')|^2}
             {\mathcal L^s(x,x)\mathcal L^s(x',x')}
    \le V_i(1).
\]
这项不强于 (C1)，但便于用完全平方的正积分。

**关键限制。** 不能从全局的窗口计数直接推得上述低温超额。
若小盒读数是常量，\(R_i=f^*f\)，就有 \(V_i(r)\le r/K_s\)。
即使物理时间方向上每个固定形状的正温迹有限，
当 \(R\) 增大时也未给所需的严格超额。
本页是新的有限格上端和动力学判据，未完成该下端。

## 4　无条件的量子互信息上端

条件谱还可与下面的平均熵事实对照。取 \(Y\) 为半时间圆另一端的
完整量子片，\(A_i\) 为本端 \(k\) 条相同宽度平移带，沿一根轴留宽 \(b_i\)
的间隔。以 \(A_\cup\) 表示它们的并。按强次可加反复使用条件次可加，
\[
\begin{split}
 k I(A_1:Y)
 &\le I(A_\cup:Y)+\sum_i S(A_i)-S(A_\cup)\\
 &\le 2 S(\omega)+2\sum_i S_x((b_i-1)/2)-S_x(n).
\end{split}                                                         \tag{K6}
\]
第一步因 \(\sum_i S(A_i|Y)\ge S(A_\cup|Y)\)，
第二步用 (Q1) 和全片纯化。取物理热时 \(t_R\sim C_0\log R\)，
每条带物理宽度至多 \(C_1\log R\)，
取 \(k\asymp R/\log R\)，间隔至少 \(\log R\)。
按 [第 85 轮 (P6)](../../2026-12-12/physical-thermal85/PRESSURE.md)
在每个固定原盒的形状聚点上，\(S(\omega)=O(R^3/\log R)\)，
各横向项 \(S_x((b_i-1)/2)=O(R^2)\)，取整余量可并入任一间隔。
故在同一提取中每盒充分细时有
\[
                       \boxed{I(A_1:Y)\le C R^2 .}                 \tag{K7}
\]
任何置于这条带内的小盒和局部测量都适用。
这里使用既有矩形热界，没有使用待证的条件谱超额或正隙。
对任一这样的测量，\(S(\omega)-\int p_i(a)S(R_i(a))\,da\)
即其结果与另一端的互信息，因而也至多 \(C R^2\)。
于是要取得 \(S(\omega)\) 的严格次体积幂上端，
还可只证某一次测量后的平均条件熵有这样的上端。
若所需的 \(V(r)\) 只比 \(R^{-3}\) 稍大，通常并不能靠平均熵的通用界推出，
所以 (K4) 保留了对条件谱前部的独立作用。
