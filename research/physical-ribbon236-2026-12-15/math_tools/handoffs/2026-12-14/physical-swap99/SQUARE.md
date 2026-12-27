# 两个互补切口与四个原热圆

本页用归一热密度 \(\omega\)，\(\operatorname{tr}\omega=1\)，\(p=\operatorname{tr}\omega^2\)，\(K_*=1/\|\omega\|_\infty\)。在原 Wilson 空间边张量积上零延拓。可任选一个非空真子区 \(A\)，补集记 \(B\)。写 \(a=\operatorname{Tr}_B\omega,\ b=\operatorname{Tr}_A\omega\)。这里的 \(a\) 不表格距。

## 1　定理

把 \(\omega\) 的四个脚由 \(A B\mid A B\) 改排成 \(A A\mid B B\)。记所得矩阵为 \(G\)，在 \(a,b\) 各自的本征基上有
\[
 G_{ii',jj'}=\omega_{ij,i'j'},\qquad
 (D_A)_{ii'}=\sqrt{a_i a_{i'}},\quad (D_B)_{jj'}=\sqrt{b_j b_{j'}} .
\]
后二者是作用在成对指标上的对角算子。基变换在成对空间是酉矩阵，以下范数不依赖简并基选择。零本征值行列直接删掉，正性保证 \(\omega\) 在这些腿上本来就是零。

对任意 \(1\le q<\infty\)，定义
\[
 H_q=D_A^{-(1-1/q)/2}G D_B^{-(1-1/q)/2},\qquad
 N_q=\operatorname{tr}\!\left[(H_qH_q^\dagger)^q\right].
\]
则
\[
 \boxed{\quad p^q\le N_q\le p\le K_*^{-1},\qquad
          \log K_*\le-\log N_q\le q(-\log p).\quad}                \tag{1}
\]
特别地，\(q=2\) 只需四个核心圆，不要求每个子区约化密度有小熵或有限秩。对一张任意纠缠的纯真空 \(N_q=1\)。夹入再多独立纯对，读数不变。上端和下端的幂都可取到。

**证明。** 规范化的相关算子
\[
 C=D_A^{-1/2}G D_B^{-1/2}
\]
是收缩。确实对有限支持矩阵 \(X,Y\)，双线性型 \(\operatorname{tr}\omega(X\otimes Y)\) 的模用 Cauchy 上控为
\[
 (\operatorname{tr}aXX^\dagger)^{1/2}(\operatorname{tr}bY^\dagger Y)^{1/2},
 \qquad
 (\operatorname{tr}aX^\dagger X)^{1/2}(\operatorname{tr}bYY^\dagger)^{1/2}
\]
两者任取。将 \(X\) 换成 \(a^{-z/2}X a^{-(1-z)/2}\)，\(Y\) 换成 \(b^{-(1-z)/2}Y b^{-z/2}\)。在 \(\Re z=1\) 用首式，\(\Re z=0\) 用次式，两边都只剩两个 Hilbert–Schmidt 范数之积。三线不等式在中点给 \(\|C\|_\infty\le1\)，转置或复共轭不改变测试范数。若 \(a,b\) 的支撑都非空，取对应单位向量 \(\operatorname{vec}\sqrt a,\operatorname{vec}\sqrt b\) 可见范数为一。

因此 \(D_A^{-z/2}G D_B^{-z/2}\) 在左边界的二范数为 \(\sqrt p\)，右边界的算子范数至多一。插值得 \(\|H_q\|_{2q}\le p^{1/(2q)}\)。具体地，有限截断上以奇异值为 \(s_i\) 的对偶测试矩阵取迹配对，令 \(\sum s_i^{2q/(2q-1)}=1\)。保持左右奇异基不变，改用 \(s_i^{q(1+z)/(2q-1)}\)。左边界对偶二范数、右边界对偶一范数都为一，在 \(1-1/q\) 恢复原测试矩阵。三线不等式给断言。反向以 \(u=2q/(q-1)\) 用 Hölder，
\[
 \|G\|_2\le \|D_A^{1/u}\|_{2u}\|H_q\|_{2q}\|D_B^{1/u}\|_{2u}
             =\|H_q\|_{2q},
\]
因为 \(\operatorname{tr}D_A^2=\operatorname{tr}D_B^2=1\)。\(q=1\) 是恒等式。无限维先压到有限对角投影，收缩由稠密性延拓。更直接地 \(H_q=D_A^{1/(2q)} C D_B^{1/(2q)}\)，两外因子有有限 \(4q\) 范数，有限角压缩在相应范数下收敛。故没有使用无界逆在零谱上的形式消去。最后 \(p\le\|\omega\|_\infty\) 因 \(\operatorname{tr}\omega=1\)。

对 \(q=2\)，还可直接算
\[
             N_2=\operatorname{tr}[(GC^\dagger)^2]
                   \le\|GC^\dagger\|_2^2\le p.                    \tag{2}
\]
把 \(C\) 改为任意收缩，首项的绝对值仍小于等于 \(p\)，但下端 \(p^2\) 未必保留。

## 2　四个圆怎样相接

令 \(\eta=(a^{-1/8}\otimes b^{-1/8})\omega(a^{-1/8}\otimes b^{-1/8})\)。在有限支撑上 \(H_2\) 就是 \(\eta\) 的改排。取 \(\sigma=(12)(34)\)，\(\tau=(14)(23)\)，则
\[
 N_2=\operatorname{tr}\left[\eta^{\otimes4}\, S_A(\sigma)S_B(\tau)\right].   \tag{3}
\]
按第一、三份取 \(H_2\)，第二、四份取复共轭，利用自伴性互换每个共轭项的上下指标即可。式 (3) 的含义是每张 \(A\) 接口带 \(a^{-1/4}\)，每张 \(B\) 接口带 \(b^{-1/4}\)。没有一对副本在两侧都直接配对。无限维只以上述截断极限解释 (3)，不另外声称 \(\eta\) 迹类。

一个安全的整数实现是先取
\[
 f_n(x)=\sum_{j=0}^n \frac{(1/8)_j}{j!}(1-x)^j,\qquad 0\le x\le1 ,
\]
其中 \((c)_j=c(c+1)\cdots(c+j-1)\)。以 \(f_n\) 同时替代上述负八分之一次幂，得到 \(N_{2,n}\)。比函数 \(r_n(x)=x^{1/8}f_n(x)\) 在正谱逐点增到一，且不超过一。故 \(H_{2,n}=R_A H_2 R_B\)，这里 \(R_A\) 的成对指标权为 \(r_n(a_i)r_n(a_{i'})\)，\(B\) 类似。Schatten 理想性及有限秩逼近给
\[
                0\le N_{2,n}\ \uparrow N_2\le p.                   \tag{4}
\]
无需任何尾估计便可把每个有限 \(n\) 的下端用于正质量条件。每个 \(f_n^2\) 按单项式展开接口权。一个 \(a^j\) 就是在这根 \(A\) 接口多串入 \(j\) 个普通圆，未用的 \(B\) 侧各自在本圆闭合。\(B\) 侧同理。故全式只用至多 \(4+16n\) 个整数副本和已知有理系数。每个单项式是严格正的 Wilson 积分除以相应普通配分的幂，整个和有正负系数。不能当成逐构型非负的随机变量。文中使用的 \(n\) 可随裸格改变。

## 3　严格的边界表示消去

沿用 [CUT (25)](../../2026-12-13/physical-orbit98/CUT.md) 的物理嵌入，写
\[
 \Omega_{\lambda\mu}:
 M_\mu\otimes N_\mu\longrightarrow M_\lambda\otimes N_\lambda,\quad
 A_\lambda=\operatorname{Tr}_{N_\lambda}\Omega_{\lambda\lambda},\quad
 B_\lambda=\operatorname{Tr}_{M_\lambda}\Omega_{\lambda\lambda}.
\]
边界群表示腿的维数积记 \(d_\lambda\)。定义 \(G_{\lambda\mu}\) 为 \(\Omega_{\lambda\mu}\) 的同一改排，\(D_{A,\lambda\mu}\) 的对角元为 \(\sqrt{(A_\lambda)_i (A_\mu)_{i'}}\)，另一侧类似。则
\[
 N_q=\sum_{\lambda,\mu}
  \left\|D_{A,\lambda\mu}^{-(1-1/q)/2}
     G_{\lambda\mu}D_{B,\lambda\mu}^{-(1-1/q)/2}\right\|_{2q}^{2q}. \tag{5}
\]
因为原 \((\lambda,\mu)\) 成对表示块在 \(G\) 中张有 \(d_\lambda d_\mu\) 维的恒等矩阵并乘 \((d_\lambda d_\mu)^{-1/2}\)，每个 \(D\) 也乘同一标量。加权后变成 \((d_\lambda d_\mu)^{-1/(2q)}\)，取 \(2q\) 次迹正好抵掉。允许共轭基或固定酉变换替代恒等。式 (5) 只消掉表示矩阵大小。不消掉标签、重数、耦合及异型相干。抹去全部异型相干可能把一个纯态误作高熵混合态。

若每个标签的两端重数均为一，记 \(r_i=\Omega_{ii}\)，则
\[
 N_q=\sum_{ij}r_i r_j\left(\frac{|\Omega_{ij}|^2}{r_i r_j}\right)^q.
\]
这是经典的正条件平均。括号在零质量外介于零和一之间。一般紧单群格上重数不全是一，不能用此式替代 (5)。

## 4　界的尖锐性与截断障碍

* 共享的非相干正交标签 \(\sum_i r_i|ii\rangle\langle ii|\) 给 \(N_q=p\)。两端各自最大混合的乘积也给 \(N_q=p\)。
* 对角标签中令 \(\Omega=(1-\epsilon)I_d/d+\epsilon{\bf J}_d/d\)，\({\bf J}_d\) 是全一矩阵。则 \(p=1/d+(1-1/d)\epsilon^2,\quad N_q=1/d+(1-1/d)\epsilon^{2q}\)。令 \(d^{-1}=o(\epsilon^{2q})\) 时 \(N_q/p^q\to1\)。
* 纯态若有 \(d\) 个相同 Schmidt 权，则 \(p=N_2=1\)，但 \(N_{2,n}=r_n(1/d)^{16}\)。因 \(f_n(x)\le f_n(0)=\prod_{j=1}^n(1+1/(8j))\le e^{1/8}(n+1)^{1/8}\)，故 \(N_{2,n}\le e^2((n+1)/d)^2\)。真实的切口谱尾可能造成极大费用。把 (5) 的表示腿先移掉能避免单纯的 \(d_\lambda\) 放大，但不解决重数尾。
* 不加负幂直接用四圆值 \(N_{2,0}\) 除以 \((\operatorname{tr}a^2)(\operatorname{tr}b^2)\) 并不安全。令 \(\omega\) 等权混合 \(k\) 个局部支撑互不相交的纯纠缠对。第一对为积态，其余各有 \(D\) 个相等的 Schmidt 权。该比值为
\[
 \frac{1+(k-1)/D^2}{(1+(k-1)/D)^2}\ \longrightarrow 1
\]
而 \(p=K_*^{-1}=1/k\)。本例还可取所有向量的系数矩阵均为正半定对角矩阵，且 \(\omega\) 及其任意正幂的空间改排都半正定。它未假设四维 Wilson 至少一条给定运行可以实现这些谱。

