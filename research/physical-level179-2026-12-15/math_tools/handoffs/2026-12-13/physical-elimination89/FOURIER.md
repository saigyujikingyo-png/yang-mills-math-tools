# 换轴以后的三个支撑条件能确定什么

这里给一个有限维张量的精确消元定理。它回答的问题是，在某一时向上的一整批低温系数，能否只用**其它三个时向**的系数重建。不知道其中一个时向的谱有多稀疏，也不需要换轴后每个系数分别为正。第 88 轮 [TRANSVERSE §2](../physical-flux88/TRANSVERSE.md) 只直接处理含一个缺失标号的三元组。以下还处理三个标号各自都能出现、却从不在同一个低态中共存的情形。前两节完全是有限群代数。

## 一　陈述

取 \(C\) 为任意有限循环群或 \((\mathbb Z/2)^2\)，\(c=|C|\)，
\(D=C\oplus\widehat C\)，辛配对
\([(\mu,\chi),(\nu,\psi)]=\chi(\nu)\overline{\psi(\mu)}\)。
记 \(L=L^\perp\) 的子群为拉格朗日子群，给定其中一族 \(\mathcal A\)，不用指定重数。定义
\[
 U=\bigcup_{L\in\mathcal A} L^3,\qquad B=D^3\setminus U,\qquad
 R_B n=n|_B .
\]
对任意复数表 \(n:D^3\to\mathbb C\)，用三个实形状换轴的标号变换。第一个为
\[
 (F_1n)(a,b,d)=c^{-2}\sum_{u,v\in D}n(a,u,v)[b,v]\overline{[d,u]} .
                                                               \tag{1}
\]
其余两个按空间保向循环置换定义。每个变换为酉矩阵，平方至多带符号换向。这里直接沿用 [TRANSVERSE (57)](../physical-flux88/TRANSVERSE.md) 的方向。记
\[
 \mathcal H=\{H\le D:\ H^\perp\subset H,\quad
 H=\bigcup_{\substack{L\in\mathcal A\\ H^\perp\subset L\subset H}}L\},
                                                               \tag{2}
\]
所有包含号容许等号。每个 \(L\in\mathcal A\) 自己在 \(\mathcal H\) 内。则有**等式**
\[
 \boxed{\quad
 \bigcap_{i=1}^3\ker(R_B F_i)=
       \bigoplus_{H\in\mathcal H}\mathbb C\,\mathbf1_{H^3} .\quad}  \tag{3}
\]
所以存在只依赖有限标号的线性重建
\[
                 R_B n=\sum_{i=1}^3 M_i R_B F_i n                \tag{4}
\]
当且仅当 \(\mathcal H=\mathcal A\)。若右边严格多出 \(H\)，其单个指示张量就否证 (4)，且四张表都非负。这是四表的一个代数障碍。它没有给出依赖所有实长度、符合原 Wilson 作用的动力学反例。

### 换轴约束给出的群

把 \(n\) 在三根电角色上反演到四维反对称标号 \(\omega\)，即取
\[
 f(\mu,e)=\sum_{\chi\in\widehat C^3} n(\mu,\chi)
                    \chi_1(e_1)\chi_2(e_2)\chi_3(e_3),\quad
 (\mu_1,\mu_2,\mu_3)=(\omega_{23},\omega_{31},\omega_{12}),\
 e_i=\omega_{0i}.
\]
若 \(n\) 支撑在各向同性三元组上，则 \(f\) 在时间基向量加任意空间基向量的变换下不变。事实上 \(e\) 增加 \(\mu\) 的一条收缩行，各非零项乘上的相位正是两个标号的配对。按 (1) 和 [ISOTROPIC (34)](../physical-flux88/ISOTROPIC.md)，若 \(F_i n\) 支撑在 \(U\)，在以第 \(i\) 轴为时间的标架中同样成立。于是三个条件一起使 \(f\) 在第 \(i\) 个空间基向量加另一根空间基向量的操作下不变。这里只要空间 \(SL_3(\mathbb Z)\)。转回 \(n\) 后，三项 \(w_j=(\mu_j,\chi_j)\) 按同一行变换。未假定以第零轴作时间时 \(n\) 已经支撑在各向同性三元组上。

若 \(C\) 循环，\(D\) 的每个子群最多需两个生成元。在每个素数分量上，张满同一子群的两个三元组可通过空间行操作互变，见 [ISOTROPIC §2](../physical-flux88/ISOTROPIC.md) 的补行论证。若 \(C=(\mathbb Z/2)^2\)，允许三个独立生成元，直接用模二满秩矩阵和初等行操作。因此 \(n\) 只依赖三元组生成的子群。按包含关系从大到小做 Möbius 反演，
\[
                  n=\sum_{H\le D} a_H \mathbf1_{H^3} .           \tag{5}
\]
循环情形系数唯一。在四维二元空间时先令 \(a_D=0\)，其余生成得到的子群给出唯一表示。放开 \(a_D\) 后只有一条关系，将在下一节用到。

## 二　筛掉其它子群

逐项代入 (1)，记 \(K=H^\perp,\ b_K=|H|^2 a_H/c^2\)，得
\[
 (F_1 n)(a,b,d)=\sum_{\langle b,d\rangle\subset K\subset a^\perp}
                                                    b_K .        \tag{6}
\]
这里 \(\langle b,d\rangle\) 是生成的子群。若 \(C\) 循环，取 \(a=0\)，让 \(b,d\) 生成任一非各向同性子群。左边为零，且每个超群也非各向同性。倒序反演即得所有这类 \(K\) 的 \(b_K=0\)。

若 \(C=(\mathbb Z/2)^2\)，令 \(V=\langle b,d\rangle\) 为非退化平面。取非零 \(a\in V^\perp\) 得 \(b_V+b_{a^\perp}=0\)。所有三维子空间的 \(b\) 相同，因为配对非平凡的任意两点张成一个非退化平面，可取作 \(V^\perp\)，而这样的邻接图连通。取 \(a=0\)，又有 \(b_D=-2b_{a^\perp}\)，右边用任一非零 \(a\)。零张量的关系为
\[
       \sum_{H\le D} (-1)^j 2^{j(j-1)/2}\mathbf1_{H^3}=0,
                     \qquad j=\operatorname{codim} H .
\]
这正是二元子空间格的 Möbius 反演，因为没有三元组张满 \(D\)。它在三维 \(K\) 处系数非零。减去适当倍数令上述三维系数全为零，于是所有非各向同性 \(K\) 的系数也为零。剩余表示唯一。

现在只剩各向同性 \(K\)。取任意这样的 \(K\) 和 \(a\in K^\perp\)，令 \(b,d\) 生成 \(K\)。若 \(\langle a,K\rangle\) 不在任何一个 \(L\in\mathcal A\) 内，则 (6) 为零，所有参与的真超群也有同一问题。倒序归纳，得到 \(b_K=0\)。因而 \(b_K\ne0\) 要求每个 \(a\in K^\perp\) 都能和 \(K\) 共处于某个活跃 \(L\) 中。这样的 \(L\) 自动包含在 \(K^\perp\) 中。这就是 (2)。反过来，(2) 使 \(\mathbf1_{H^3}\) 的三个换轴像都支撑在 \(U\)，因为对应第一项在 \(H\)，其余两项在 \(H^\perp\)。这证明了 (3)。

若 \(H^\perp\subsetneq H\)，则 \(H\) 中有两个配对非平凡的元素，故 \(\mathbf1_{H^3}\) 在 \(B\) 上非零。反之若 (3) 右侧只有活跃 \(L\)，其核包含在 \(\ker R_B\) 内，有限维因子分解即得 (4)。这个证明只使用三次空间转置及单群中心允许的两类 \(C\)。
