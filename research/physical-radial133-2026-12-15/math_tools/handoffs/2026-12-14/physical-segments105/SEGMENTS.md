# 两倍和四倍时长决定长圆

本页为抽象的有限格向长圆传递引理。它不要求任何粗作用有正转移谱。我们只在真正的转移 \(Q\) 上使用算子范数一。在给定标记的转移上同时读希尔伯特–施密特范数和四次谱矩。**需要控制重合标记上的密度**，仅有总变差小不足以使用本页。

## 1　输入与结论

令 \(h\to\infty\)。记 \(\mathcal P\) 为 \(h\) 的固定幂上界，\(\epsilon_\infty\) 为小于其每个固定负幂的非负误差。有限次相加、取任意固定正次幂、乘以 \(\mathcal P\) 仍用同一记号。依赖 \(h\) 的标准概率空间 \(\mathsf X,\mathsf Y\) 可连续或离散。\(C_y\) 是 \(\mathsf X\) 上具有非负核的一族可测算子，\(\theta\) 为 \(\mathsf Y\) 上保测度对合。设
\[
 C_{\theta y}=C_y^*,\qquad Q=\int C_y\,dy,\qquad
 \|Q\|\le1,\quad \int a_y\,dy\le\mathcal P,\qquad a_y=\|C_y\|_2 .
                                                               \tag{1}
\]
下标 2 表 Hilbert–Schmidt 范数。取 \(\theta\) 不变的 \(Y\subset\mathsf Y\)，假定
\(\|\int_{Y^c} C_y\,dy\|_2\le\epsilon_\infty\)，\(a_y>0\) 于 \(Y\)。
为方便直接假定 \(C_y\) 逐点严格正，且其第一对奇异向量可取唯一正的单位向量。对于本文有限格应用，严格正且有界的积分核即满足此假设。实 Hilbert 空间即可。

设 \(G(y,z)\ge0\) 为 \(Y^2\) 上的乘积 Borel 可测版本，包括逐点给出的 \(G(y,\theta y)\) 在内，\(G(y,z)=G(\theta z,\theta y)\)。令
\[
 b_y^2=G(y,\theta y)G(\theta y,y)>0,\qquad
 M_{yz}=G(y,z)^2G(z,\theta z)G(\theta y,y).
\]
所需短圆数据只有
\[
 \begin{split}
 |a_y^2-b_y^2|&\le\epsilon_\infty b_y^2,\\
 \left|\|C_y C_z\|_2^2-M_{yz}\right|
     &\le\epsilon_\infty\,(M_{yz}+b_y^2 b_z^2).
 \end{split}                                                     \tag{2}
\]
第二式在 \(z=\theta y\) 也要求成立。具体密度均取逐点版本。

还允许一族保持 \(Y\) 的保测度空间置换 \(S\)，与 \(\theta\) 交换，且
\(C_{Sy}=S C_y S^{-1}\)、\(G(Sy,Sz)=G(y,z)\)，其中同名字母表示作用在两空间的酉算子，函数按逆像作用。对任意固定 \(B<\infty\)，下式对所有 \(2\le k\le h^B\) 与所有这些 \(S\) 一致成立，
\[
 \boxed{\displaystyle
 \operatorname{Tr}(Q^k S)
      =\int_{Y^k}\prod_{i=1}^k G(y_i,y_{i+1})\,\prod_i dy_i
                       +O(\epsilon_\infty),\qquad y_{k+1}=S y_1 .} \tag{3}
\]
故原短圆的头两张**带标记**表足以重建任意固定幂长的圆。误差为绝对误差。若闭合处的平移使迹极小，(3) 不给相对精度。

## 2　首奇异向量与段间乘子

在 (2) 取 \(z=\theta y\)。因 \(M_{y,\theta y}=b_y^4\)，若 \(\lambda_j\) 按降序为 \(C_y C_y^*\) 的特征值，则
\[
 \lambda_1 a_y^2\ \ge\ \sum_j\lambda_j^2
       =(1+O(\epsilon_\infty))a_y^4 .
\]
令 \(u_y,v_y\) 分别为 \(C_y\) 的正左、右第一奇异向量。它们可由对常数一反复作用 \(C_y C_y^*, C_y^* C_y\) 并归一化取得，故可测并满足全部置换，\(u_{\theta y}=v_y\)。令 \(R_y=a_y u_y v_y^*\)。则
\[
  \|C_y-R_y\|_2^2=2a_y(a_y-\sqrt{\lambda_1})\le\epsilon_\infty a_y^2.
                                                               \tag{4}
\]
这里只在 \(Y\) 上选向量。丢弃部分用单个积分核的范数 \(\|\int_{Y^c} C_y\,dy\|_2\)，无须对逐标记范数作尾估计。令 \(A,B_0\) 为从 \(L^2(Y)\) 到 \(L^2(\mathsf X)\) 和反向的两个算子，前者以 \(\sqrt{a_y}\,u_y\) 为列，后者以 \(\sqrt{a_y}\,v_y^*\) 为行。两者平方范数 \(\|\cdot\|_2^2\) 都为 \(\int_Y a_y\,dy\)。由 (1) 和 (4)，
\[
 \|A B_0-Q\|_2\le\epsilon_\infty,\qquad
 (B_0 A)(y,z)=\sqrt{a_y a_z}\langle v_y,u_z\rangle=:L(y,z).
\]
以 \(C\) 换成 \(R\) 时，\(\|C_y C_z\|_2^2\) 至多改变 \(\epsilon_\infty a_y^2a_z^2\)。又有
\(\|R_y R_z\|_2^2=a_y a_z L(y,z)^2\)。
由 \(\|C_y C_z\|_2^2\le a_y^2a_z^2\) 和 (2) 先得 \(M_{yz}\le 2b_y^2b_z^2\)，再得
\[
 \left|L(y,z)^2-\frac{M_{yz}}{b_y b_z}\right|
        \le\epsilon_\infty a_y a_z .
\]
令 \(d_y=G(y,\theta y)/b_y\)，就有
\[
 \widetilde G(y,z):=G(y,z)\sqrt{d_z/d_y}
        =\sqrt{M_{yz}/(b_y b_z)},\qquad
 \|L-\widetilde G\|_2\le\epsilon_\infty .                          \tag{5}
\]
这里对正根使用 \((\sqrt p-\sqrt q)^2\le|p-q|\)。
对角校正因子可能很大。只要在闭环内逐项相消即可，从未把无界对角乘子视作有界相似变换。空间平移下 \(d_{Sy}=d_y\)。

## 3　控制误差而不假定正规性

由 \(\|AB_0\|\le1+\epsilon_\infty\)，在所需长度内
\[
 \sup_{0\le i\le h^B}\|L^i\|
 \le 1+\|B_0\|\|A\|(1+\epsilon_\infty)^{h^B}\le\mathcal P .
\]
对 \(i\ge1\)，同样有 \(\|L^i\|_2\le\mathcal P\)。由
\(\widetilde G^i=L^i+\sum_{j=0}^{i-1}L^j(\widetilde G-L)\widetilde G^{i-1-j}\)
在所有 \(i\le h^B\) 取算子范数最大值，和项系数至多 \(h^B\mathcal P\epsilon_\infty<1/2\)。故此最大值仍为 \(\mathcal P\)，再乘第一因子的 Hilbert–Schmidt 范数即得正幂的同类上端。取 \(i=k\ge2\) 时，和项中至少还有一个正幂。按两个 Hilbert–Schmidt 因子的乘积上控迹范数，得
\[
 \|\widetilde G^k-L^k\|_1+\|(AB_0)^k-Q^k\|_1\le\epsilon_\infty . \tag{6}
\]
第二项直接用 \(Q,AB_0\) 的算子范数及 (1)、(4)。两端用 \(S\) 闭合，\(A,B_0\) 与相应表示交织。迹的循环性给
\(\operatorname{Tr}(L^k S)=\operatorname{Tr}((AB_0)^k S)\)。用两个 Hilbert–Schmidt 核计算 \(\operatorname{Tr}(\widetilde G^k S)\) 得 (3) 的积分，正核用 Tonelli 展开。没有把 \(k=1\) 时的核对角与迹等同。

### 误差的适用范围

若已知 (1) 和 (2) 的所有 \(\epsilon_\infty\) 至多 \(\eta\)，\(\eta\) 充分小，记 \(D_0=1+\int a_y\,dy\)。同一证明在 \(kD_0^2\eta^{1/4}\) 充分小时给 (3) 的绝对误差至多 \(C kD_0^3\eta^{1/4}\)。这里 (4) 的范数误差为 \(O(\eta^{1/2})\)，(5) 的为 \(O(D_0\eta^{1/4})\)，(6) 中另两段的乘积最多花 \(O(D_0^2)\)。因此不能任意用低阶的逐点近似替换 (2)。
