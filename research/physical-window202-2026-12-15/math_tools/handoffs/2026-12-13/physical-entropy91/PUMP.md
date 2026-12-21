# 用升能跃迁制造熵

这是一个单独的 Hilbert 空间判据。它处理表内不对易、相距很远仍有小尾的算子。
联用 [DETECTOR](DETECTOR.md) 后，可把 [OPERATOR (87)](OPERATOR.md)
的全部对数损失去掉。以下证明只在真实能量空间里改变试验态。配分、起始态和最后
比较的热态均由同一个 \(H\) 产生。

## 一、同一张表的三个费用

设 \(H\ge0\)，\(K(t)=\operatorname{Tr}e^{-tH}<\infty\) 对一切正 \(t\) 成立。
\(A_j\) 为有界算子，允许指标 \(j\) 含连续部分。以下和号含相应积分。
假设 \(\sum\|A_j\|^2<\infty\)，先不要求与体积无关。
定义
\[
 Q=\sum A_j^*A_j,\qquad R_-=\sum A_j A_j^*,\qquad
 C^+_{ji}=[A_j,A_i^*],\quad C^-_{ji}=[A_j^*,A_i].
\]
两个矩阵按这个次序，在指标的 \(L^2\) 空间张量原空间上取算子范数。
假定
\[
  \|C^+\|\le c_+,\qquad \|C^-\|\le c_-,\qquad
  A_j:\ E\mapsto E+[a,b],\quad 0<a\le b .                      \tag{89}
\]
升能的含义是在 \(H\) 的各能量对上只保留区间内的差。
还要求以下能量费用成立，对任意有限个低能级的共同谱截断 \(P\)，
把表和 \(H\) 都压到 \(P\) 上后，
\[
                  \operatorname{Re}\sum A_j^*[H,A_j]\le h Q .    \tag{90}
\]
这里 \(\operatorname{Re}C=(C+C^*)/2\)，右端也用截断后的表。
只知跃迁能量在 \([a,b]\) 还不能直接把 \(h\) 取成 \(b\)。
[DETECTOR](DETECTOR.md) 给出可选的原实时间表。

令
\[
        c_0=(1+2\lceil b/a\rceil)\,c_-/a .
\]
可任意将 \(c_\pm,c_0,h\) 换成较大的正上端。给一个有限平均能量的忠实
起始热态 \(\rho_0\)（温度自选），\(E_0=\operatorname{Tr}\rho_0 H\)，
\(q_0=\operatorname{Tr}\rho_0 Q\)。则任意 \(s>0\) 有
\[
 \boxed{\quad \log K(s)+(s+1/h)E_0
     \ \ge\ e^{-1}\min\{c_+^{-1},e^{-1-sh}/(c_0 h)\}\ q_0 .\quad} \tag{91}
\]
起始态也可取任意基态混合。先掺入比例趋零的固定忠实热态，在有限截断中应用同样的熵增下界，再令掺入比例趋零。
起始能量 \(E_0\) 没有强制乘以位置数。

## 二、反向总率的能量界

\(P_e={\bf1}_{[0,e]}(H)\)，\(r(e)=\|P_e R_-P_e\|\)，负下标为零。
在 \(\xi=P_e\xi\) 上，
\[
 \langle R_-^2\rangle_\xi
  =\sum_{j,i}\langle A_i^*A_j^*\xi,A_j^*A_i^*\xi\rangle
      +\sum_{j,i}\langle A_j^*\xi,C^-_{ji}A_i^*\xi\rangle
  \le (r(e-a)+c_-)\langle R_-\rangle_\xi .
\]
第一和用 Cauchy 及 \(A_j^*P_e=P_{e-a} A_j^*P_e\)。
由压缩的平方不超过平方的压缩，\(r(e)\le r(e-a)+c_-\)。
\(r(e)=0\) 于 \(e<a\)，从而 \(r(e)\le c_-\lfloor e/a\rfloor\)。
这是降能探测器估计的离散矩阵形式。

把全轴按 \([na,(n+1)a)\) 分格。每格压缩至多 \(nc_-\)，
因每个有限能区间只有有限重数，也可从下端逼近开端点。
\(R_-\) 的带宽至多 \(b-a\)。正型的分块 Cauchy 及行内至多
\(1+2\lceil b/a\rceil\) 个可能非零块给
\[
                         R_-\ \le\ c_0 H .                         \tag{92}
\]
此处是二次型比较。不能将整个 Hilbert 空间的 \(R_-\) 范数按此常数估计。

## 三、正向总率不可能突降

只用升能的跳跃，生成元取
\[
     {\cal L}C=\sum A_j^* C A_j-(QC+CQ)/2 .
\]
这是有界的保单位完全正半群的生成元。作用在态上的对偶记 \({\cal L}_*\)，
\(\rho_u=e^{u{\cal L}_*}\rho_0\)。也可由无跳部分
\(e^{-uQ/2}\rho e^{-uQ/2}\) 和正的跳跃项作 Duhamel 迭代直接得到。
以下为完整表上的恒等式，
\[
 {\cal L}Q={1\over2}\sum_{i,j}[A_i,A_j]^*[A_i,A_j]
                    -\sum_{j,i} A_j^* C^+_{ji} A_i .
\]
第一份是两个升能次序之差的平方。展开交叉项得
\(\sum A_j^*A_i^*A_jA_i\)，与 \(Q^2\) 之差正是第二份。
于是对所有 \(u\ge0\)，
\[
      q(u)=\operatorname{Tr}\rho_u Q\ge e^{-c_+ u}q_0,\qquad
      J(u)=\int_0^u q(v)dv\ge u e^{-c_+u} q_0 .                   \tag{93}
\]
关键是两个方向的交换子矩阵用相反的次序。将后一项逐对取绝对值，
或删去行列中的内部交叉，都可能使估计失去表长一致性。

## 四、热变分和截断

先取 \(P_e\) 压缩，归一截断起始态，在本节暂略去下标 \(e\)。
由 (90)，\(E(u)=\operatorname{Tr}\rho_u H\le E_0+hJ(u)\)。
并且 \(r(u)=\operatorname{Tr}\rho_u R_-\le c_0 E(u)\)，因为
\(\sum P_e A_j P_e A_j^* P_e\le P_e R_-P_e\)。
暂不对压缩后的正向率使用 (93)。

有限维演化的无跳项正定。令 \(p_i\) 为当时的本征概率，
\(b_{li}=\sum_j |(A_j)_{li}|^2\) 用该时刻的本征基，则 von Neumann 熵满足
\[
       S'(\rho_u)=\sum_{l,i} b_{li}p_i\log(p_i/p_l)
                       \ge q(u)\log(q(u)/r(u)).
\]
这里左边表示沿 \(u\) 求导，只用迹微分，无须本征向量可微。
下界是对两张非归一表的对数和不等式。再沿 \(u\) 用一次同一不等式，
并用 Gibbs 变分，得
\[
 \begin{split}
 \log K(s)+s E_0
 &\ge J(u)\left(\log {J(u)\over c_0 u(E_0+hJ(u))}-sh\right)\\
 &\ge J(u)\big(\log[1/(c_0 hu)]-sh\big)-E_0/h .                   \tag{94}
 \end{split}
\]
零项按连续极限。第一行另可加起始熵。第二行用 \(\log(1+x)\le x\)。

固定盒与表后去掉截断。各 \(P_e A_jP_e\) 及伴随强收敛，
\(\sum_j\|A_j\|^2<\infty\) 给共同支配，故对偶生成元在每个迹类元上
按迹范数收敛，算子范数一致有界。指数级数给出有限时间内态的迹范数收敛。
\(Q_e\to Q\) 强且范数有界，故 \(J_e(u)\to J(u)\)，起始能量也收敛。
不需要在无限维对熵求导。现在才用 (93)。
取 \(u=\min\{1/c_+,e^{-1-sh}/(c_0h)\}\)，得到 (91)。

相关的降能探测器估计见 [Dybalski–Gérard](https://arxiv.org/abs/1211.3393)；
量子熵率的背景见 [Das、Khatri、Siopsis、Wilde](https://arxiv.org/abs/1707.06584)。
以上离散的双交换子、受控加热及 Gibbs 结论均给了直接证明，不需散射完备性。
