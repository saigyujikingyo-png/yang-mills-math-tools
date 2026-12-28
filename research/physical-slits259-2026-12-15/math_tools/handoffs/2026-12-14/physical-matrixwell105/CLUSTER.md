# 三维的中心类与最低能级簇

这里进一步区分两个问题。对给定空间格上的**直接 Wilson 转移**，
可以估计同一最低簇内的劈裂。对另一张真实热表，除了无标记热迹的极限，
还要能回传每个中心类的带标记限制。以下把后一个条件单独列出。

## 1　中心类的精确等权

设 \(D=3\)，用 [总稿](README.md) 的 \(\nu=|{\cal C}|=N_F/|F|\)。
格权取直接 Wilson 或 [HEALTH (H1)](HEALTH.md)。
本页时间圆普通闭合，允许在不同位置以不同上端作健康域截断，
下阈值固定为 \(\epsilon(\log\beta)^{P_0},\ P_0>1/2\)，
域内的额外筛选只用各面弦距。令
\[
              1\le \tau=T\delta\le C\beta^{1/8}.
\]
按任意非空时间片集合读空间根轴圈。
以三个圈最近的有限元同时共轭类给标记 \(f\)，只在距离不超过
\(2\beta^{-\gamma}\) 且最近元可交换时标记，否则记为域外。仍取 \(\gamma=1/400\)。
写 \(Z_f(T)\) 为所有被读片的标记都等于 \(f\) 的积分。
则统一有
\[
 0\le 1-\sum_f\frac{Z_f(T)}{Z(T)}
      \le C e^{-c\tau\beta^{1/3-\gamma}},\qquad
 \left|\frac{Z_f(T)}{Z(T)}-\frac1\nu\right|
      \le C e^{-c\tau\beta^{1/3-\gamma}} .                          \tag{C1}
\]
不需要所读片数固定，能把所有片都标记。

先延长 [FAR](FAR.md) 的上端。只在本页允许上述 \(\tau\) 增长。
在 (F2) 的补集，零片树规误差和三根圈的群交换子至多
\(\mathcal P\beta^{-13/48}\)，整条空间边的总变差至多
\(\mathcal P\beta^{-1/24}\)，分别由 \(\sqrt{T/\beta}\) 和 \(T/\sqrt\beta\) 得到。
颜色酉近似的误差至多 \(\mathcal P\beta^{-13/384}\)。
(F3) 后的行列式误差因而至多
\[
     \mathcal P\{1+T(s+\beta^{-1/24}/s+\beta^{-13/384}/s)\},
             \qquad s=\beta^{-1/80}.
\]
它仍是 \(o(T\beta^{-\gamma}/n)\)。因此按 (M3) 归一，
(F2) 或 \(\rho(H)\ge\beta^{-\gamma}\) 的质量至多
\(e^{-c\tau\beta^{1/3-\gamma}}\)。其余场在整条圆上保持同一标记，
因为任一片三圈在时间平行搬运后的变化至多
\(\mathcal P\beta^{-1/24}\)。

在这个好域中用 [SLICE (S1)](SLICE.md) 的**精确**坐标。
不同 \(f\) 的好域有完全相同的积分。具体地在统一小图内，
各圈为小指数之积乘 \(f_i\)，再作同一点共轭，距 \(F\) 只读小指数之积距一的距离。
所有直接面中的有限扭转彼此消去，所有搬运字中的有限扭转在伴随上恒等。
(S1) 的真实 Jacobian 内，点规变的微分在边上只用
\(\operatorname{Ad}(\exp(x+z)f_i)=\operatorname{Ad}\exp(x+z)\)，
指数微分的体积也不依赖右乘的 \(f_i\)。
时间边的常值微分可在 \(k_j\) 使用左指数坐标，体积不依赖 \(k_j\)。
两处 \(\operatorname{vol}K_f\) 的抵消是精确的，不涉及 (S3) 的 Taylor 误差。
剩余 \(dk_j\) 的伴随像均为同一 \(SO(3)\) 概率 Haar，
因为 \(K_f\supset G^\circ\) 且三维时伴随像只有 \(SO(3)\)。
所以把上述局部图的截断放宽至共同稍大区间再用好域指示，
每份好域积分完全相同。这里可以把权乘上任何在该图中只依赖
\(x,z,A,\operatorname{Ad}k_j\) 而与 \(f\) 无关的共同因子。
单有大小接近一的任意因子不保证此精确等权。

还要保证归一的分母不太小。在上述范围，
\[
                        e^{-T B_{n,\beta}}Z(T)\ge e^{-C'\tau}.      \tag{C2}
\]
只做下端。在 (S1) 取一个中心类，使用 (Q2) 后的 \(w\) 链。
把时间分为 \(O(\tau)\) 个整格步段，各段无量纲长度在 \([1/3,2]\)。
起点及各分点留在单位球，终点按 \(\operatorname{Ad}k\) 闭合。
每段内部留在固定大球并要求
\(\max|\nabla w|\le\sqrt\delta(\log\beta)^{P'}\)，
\(1/2<P'<\min(1,P_0)\)。每段的自由核有固定正下端，
偏差桥越过大球的概率小于 \(1/4\)，单步增量并集失败概率趋零。
故整条自由链质量至少 \(e^{-C\tau}\)。
势能平方和乘时间步至多 \(C\tau\)。
取 [HEALTH §2](HEALTH.md) 的快高斯好事件，给定所有慢变量后概率一致趋一。
整个域满足 (F2) 的补集及下阈值，因最大面至多
\(C y^C\epsilon(\log\beta)^{P'}\)。
逐项重验精度，(S3)、(S6) 的费用至多 \(\mathcal P\tau\delta\)，
(S5) 至多 \(\mathcal P T\epsilon\)。
由 \(\|\nabla w\|_2^2\le\mathcal P\tau\) 和 \(r_x\le\mathcal P\delta\)，
(Q1)、(Q2) 的总费用至多 \(\mathcal P\tau\sqrt\delta\)。
这些量即使在上端也都是 \(o(1)\)，别名更小，故证 (C2)。
由此把域外绝对上端变成相对上端，得到 (C1)。
若权另乘统一 \(e^{\pm\omega}\) 夹住的非负因子，\(\omega=o(1)\)，
(C1) 的混合上端不变，第二个等权上端需加 \(O(\omega)\)，
除非在好域内已知因子本身与 \(f\) 无关。

## 2　由有标记幂迹读最低簇

以下是一个独立的算子引理。令 \(Q\) 为非负自伴紧算子，
具有非负积分核，\(\|Q\|=1\)，\(R_f\) 为 \(\nu\) 个自伴算子，
其核逐点非负且 \(\sum_f R_f\le Q\) 逐核成立。
不要求 \(R_f\) 的谱非负。取整数 \(m\ge2\) 及偶数 \(k=mp\)，
假设涉及的幂均可按核积分求迹，且
\[
      \operatorname{Tr}Q^m\le C,\quad
      \lambda_{\nu+1}(Q)^m\le\rho<1
\]
（降序从一编号）。设
\[
      \eta=\operatorname{Tr}Q^{2k}-\sum_f\operatorname{Tr}R_f^{2k},\qquad
      \alpha=\max_{f,g}|\operatorname{Tr}R_f^k-\operatorname{Tr}R_g^k|.
\]
则
\[
           1-\lambda_\nu(Q)^k
                  \le C_\nu(\sqrt\eta+\alpha)+C\rho^{p-1}.          \tag{C3}
\]
证明置 \(A=Q^k,\ B_f=R_f^k\)。因 \(k\) 偶，\(B_f\succeq0\)，
又 \(A-\sum B_f\) 具有非负核。Hilbert–Schmidt 平方展开给
\[
 \left\|A-\sum_f B_f\right\|_2^2+
       \sum_{f\ne g}\operatorname{Tr}(B_f B_g)\le\eta .
\]
取块行 \(D=(B_f^{1/2})_f\)，则 \(DD^*=\sum B_f\)，
\(D^*D\) 与 \(\bigoplus_f B_f\) 之差的 Hilbert–Schmidt 范数至多 \(\sqrt\eta\)。
所以某个 \(B_f\) 的范数至少 \(1-2\sqrt\eta\)。
由 \(\alpha\) 的定义，每份 \(\operatorname{Tr}B_g\ge1-2\sqrt\eta-\alpha\)。
又 \(\operatorname{Tr}A\ge\sum_f\operatorname{Tr} B_f\)，可用半幂核的平方积分。
第 \(\nu\) 项以后的尾至多 \(C\rho^{p-1}\)，得到 (C3)。

## 3　给定格上的直接 Wilson 与原表所需条件

直接 Wilson 以 \(Q=\mathscr T/\|\mathscr T\|\)，
\(R_f=P_f Q P_f\)，其中 \(P_f\) 是空间片标记 \(f\) 的指示乘子。
取 \(m\) 为最接近 \(\delta^{-1}\) 的上取偶数，\(p=\lceil\beta^{1/8}\rceil\)。
由 [LIMIT (L4)](LIMIT.md)，上节的 \(C,\rho\) 可固定，
因 (M1) 的最低能量恰有 \(\nu\) 重。按 (C1) 读全部片，
在 \(k,2k\) 两个幂上有
\(\eta+\alpha\le C e^{-c p\beta^{1/3-\gamma}}\)。
由 (C3) 取对数，适当缩小 \(c>0\)，
\[
    \boxed{\displaystyle
       0\le-\delta^{-1}\log\lambda_\nu(Q)
                    \le e^{-c\beta^{1/8}}\ .}                       \tag{C4}
\]
这允许 \(\nu\) 份是不同连通分支的扇区。没有假定存在传递作用于所有类的中心群。
若 \(G=SU(2)\)，还可用三方向的中心翻转，它们与 \(Q\) 交换并置换全部标记。
在 \(m\) 幂直接去掉非对角的空间标记块，有
\[
 \left\|Q^m-\sum_f P_f Q^m P_f\right\|_2^2
   =\operatorname{Tr}Q^{2m}-\sum_f\operatorname{Tr}(P_f Q^m P_f)^2
                  \le C e^{-c\beta^{1/3-\gamma}},
\]
其中 (C1) 只需读两张片。保留的块酉等价，故用极小极大原理，
(C4) 的 \(1/8\) 可换成 \(1/3-\gamma\)。

在另一张真实原表上，若取得 (L5) 及**带标记的**幂迹比较，
可用同一方法。具体令 \(Q\) 为一段真空归一转移，
某个 \(m\asymp\beta^{1/3}\) 使 \(Q^m\) 对应固定过渡时间。
设 \(R_f\) 是把这一段的带标记限制到类 \(f\) 后的核，
带标记事件在反射下不变，故 \(R_f\) 自伴。
若对 \(k=mp,2mp\)（\(m\) 偶），原迹与仅留同类带标记的原迹，
都和 (C1) 两端对应的辅助积分乘**同一个每步标量的相应幂**
相差小于 \(\beta\) 的每个负幂，则 \(\eta,\alpha\) 也小于每个负幂。
由 (C3)，最低簇内的缩放能量也小于每个负幂。
如果逐类回传只允许 \(e^{\pm\omega}\) 的相对误差，
而混合标记的尾仍另有任意负幂上端，则相应结论为
\(O(\omega/p)\) 加小于任意负幂的量。
若没有单独的混合尾精度，只有所有比较统一的 \(O(\omega)\) 误差，
由 (C3) 得 \(O(\sqrt\omega/p)\) 加小于任意负幂的量。
这些是**条件归约**。无标记的 (L5) 本身只给逐能级极限，不能单独推出劈裂速度。

平方根损失一般不能删。取
\(Q=\left(\begin{smallmatrix}1-a&a\\a&1-a\end{smallmatrix}\right)\)，
\(0<a<1/2\)，取两份单点压缩作 \(R_f\)。
在任意固定偶数 \(k\) 时有 \(\alpha=0\)，
\(\eta=1+(1-2a)^{2k}-2(1-a)^{2k}\sim 2k(2k-1)a^2\)，
而 \(1-\lambda_2(Q)^k\sim2ka\)。

## 4　两项可直接核对的充分条件

**局域修正的等权性。** 在 (S1) 图中，去点规变后写
\(k_j=g_j f'_j,\ g_j\in G^\circ,\ f'_j\in F\cap K_f\)。
在 \(K_f\) 上取概率 Haar 等价于独立取 \(G^\circ\) 与 \(F\cap K_f\)
的概率 Haar 后相乘。因为这两个子群逐元交换、乘法满射，推前测度左右不变。
每条边分解为恒等分支边乘有限边，有限边在空间方向为 \(f_i(y)\)，在时间方向为 \(f'_j\)。
该有限场平坦，因三个 \(f_i\) 两两交换并且每个 \(f'_j\) 与全部 \(f_i\) 交换。
**不需要**不同 \(j\) 的 \(f'_j\) 彼此交换。

若一项规变不变函数的支集能装入一个无绕行的覆盖格方盒，
在这个方盒内有限场是纯规变，用有限群的点规变可消去，
恒等分支的边完全不变。于是这项修正只读 \(x,z,A,g_j\)，
不读 \(f\) 或 \(f'_j\)。允许各项的方盒不同。
若对数权是绝对收敛的局域项和，只有总和规变不变，
对每项作独立点 Haar 平均也保持总和及支集上界。
若该分解只在一个规变不变域上成立，可在此域上作同样平均，
前提是每项确有依赖所述局部边的代表。
所以在所有局域项的直径小于最短周期的一小固定比例时，
只需对剩下的长程尾付等权误差。特别是若修正的对数在全健康域为
\(o(1)\)，又能以这种局域和近似到任意负幂，则 (C1) 的比例误差
小于任意负幂。\(o(1)\) 用于保住域外抑制和 (C2)，
任意负幂的局域近似才给精细等权。

**限制带标记的传递。** 以下使用两倍与四倍标记圆重建时的算子条件。
设 \(Q=\int C_y\,dy\) 逐核非负，\(\|Q\|=1\)，
\(C_{\theta y}=C_y^*\)。令 \(Y\) 是保留的标记域。
在 \(Y\) 上有秩一列行分解 \(a_y u_y v_y^*\)，
\(a_y>0,\ u_y,v_y\ge0\) 为单位向量，
\[
 \int_Y a_y\,dy\le\beta^C,\qquad
 \int_Y\|C_y-a_y u_yv_y^*\|_2\,dy\le\epsilon_\infty .
\]
记 \(\epsilon_\infty\) 为小于 \(\beta\) 的每个负幂的上端，
下标 2 表 Hilbert–Schmidt 范数。
取算子 \(A\) 以 \(\sqrt{a_y}u_y\) 为列，\(B\) 以
\(\sqrt{a_y}v_y^*\) 为行。若非负核 \(G'\) 满足
\[
        \|G'-BA\|_2\le\epsilon_\infty,\qquad
        G'(y,z)=G(y,z)\sqrt{d_z/d_y},\quad 0<d_y<\infty ,
\]
则任意可测 \(Z\subset Y\)、任意固定幂范围 \(2\le j\le\beta^b\) 内，
\[
 \operatorname{Tr}\!\left(\int_Z C_y\,dy\right)^j
    =\int_{Z^j} \prod_{i=1}^j G(y_i,y_{i+1})\,\prod_i dy_i
                              +O(\epsilon_\infty),\quad y_{j+1}=y_1 .  \tag{C5}
\]
确实取 \(P=1_Z\)。由逐核正性，
\(Q_Z=\int_Z C_y\,dy\) 的范数至多一，故
\(\|Q_Z-APB\|_2\le\epsilon_\infty,\ \|APB\|\le1+\epsilon_\infty\)。
置 \(L=PBA P\)，则 \(L^i=PB(APB)^{i-1}AP\)。
在上述幂次内，正幂的算子范数和 Hilbert–Schmidt 范数均有固定多项式上端。
对 \(L'=PG'P\)，把 \(L'^i-L^i\) 逐项写成
\(\sum_{r=0}^{i-1}L^r(L'-L)L'^{i-1-r}\)，
对 \(i\) 取范数最大值，右端该最大值的系数小于 \(1/2\)。
故 \(L'\) 的正幂同样有多项式上端。
在 \(j\ge2\) 的迹上作同一望远镜，用至少两份 Hilbert–Schmidt 因子，
可从 \(Q_Z\) 换到 \(APB\)，轮换到 \(L\)，再换到 \(L'\)。
各 \(d\) 因子在循环内消去，给 (C5)。
这里没有假设去掉 \(Y\setminus Z\) 的概率很小。
若 \(Z=Y_f\) 在 \(\theta\) 下不变，就可取 \(R_f=Q_Z\) 使用 (C3)。
标记带以一张空间片为反射中面时可读该片的三根轴圈。
若反射交换相邻两张片，要求两片同属该类也可，(C1) 的混合估计不变。
