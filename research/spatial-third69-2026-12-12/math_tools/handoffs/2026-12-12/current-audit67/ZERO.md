# 常值四元组的维数损失

设 \(\mathfrak a\) 为紧 Lie 代数，配正定不变内积，记
\[
 d_{\mathfrak a}=\dim\mathfrak a,\quad z_{\mathfrak a}=\dim Z(\mathfrak a),\quad
 n_{\mathfrak a}=d_{\mathfrak a}-z_{\mathfrak a},\quad
 u_{\mathfrak a}=\text{简单理想中与 }\mathfrak{su}(2)\text{ 同构者的个数}.
\]
以下给出四矩阵积分在有限截断下的双边估计。关于无限截断的玻色矩阵积分，可参见 [Austing 与 Wheater 的一般群工作](https://arxiv.org/abs/hep-th/0103159)。这里直接证明所需的有限半径和对数次数，包括中心项。

## 1　维数不等式

若 \(\mathfrak b\subseteq\mathfrak a\) 且包含 \(Z(\mathfrak a)\)，则
\[
 d_{\mathfrak a}-d_{\mathfrak b}\ge
                      2(z_{\mathfrak b}-z_{\mathfrak a}).             \tag{D1}
\]
\(Z(\mathfrak b)\) 在 \(\mathfrak b^\perp\) 上作用为可交换斜对称矩阵，核恰为 \(Z(\mathfrak a)\)。同时对角化后，每一对共轭非零权至少占两个实维度，权的张成维数等于商中心的维数。若等号成立，补空间恰为若干正交实二维平面，其权线性独立。与全部中心作用交换的斜对称矩阵因而构成交换代数。于是 \([\mathfrak b,\mathfrak b]\) 作用在补空间上为零，它是 \(\mathfrak a\) 的理想，特别地
\(u_{\mathfrak b}\le u_{\mathfrak a}\)。

若 \(\mathfrak a\) 是紧非交换简单代数，\(\mathfrak b\) 是非零元的中心化子，则除 \(\mathfrak a\simeq\mathfrak{su}(2)\) 外均严格不等。确实，等号迫使真子代数 \(\mathfrak b\) 交换。不同权平面的括号为零，因为权和与权差均不在权表中。同一平面的括号落在 \(\mathfrak b\)，且非零，由内积不变性和非零旋转作用得到。取一平面及该括号生成的直线。Jacobi 恒等式说明该直线与其余平面交换，所以这三维空间是理想。简单性迫使全代数三维，在正交基中不变内积给出非零全反对称三阶结构常数，因此同构于 \(\mathfrak{su}(2)\)。

## 2　径向分层

设
\(Q(X)=\sum_{1\le i<j\le4}|[X_i,X_j]|^2\)。
对任意固定 \(c>0\) 和 \(R\ge2\)，有
\[
 \int_{\max_i |X_i|\le R}\!e^{-cQ(X)}\,dX
                   \asymp_{\mathfrak a,c} R^{4z_{\mathfrak a}}
                                                (\log R)^{u_{\mathfrak a}} .
                                                                        \tag{D2}
\]
先按正交理想分解。该分解可由不变内积使理想的正交补仍为理想，递归得到。各个中心方向直接给四份半径因子，固定个因子的球与直积球只差半径常数。因此只需对简单代数按维数归纳。下端在非三维的简单情形取单位小球即可。

在简单情形 \(d=d_{\mathfrak a}\) 中，取 \(R\le\max|X_i|\le2R\) 的一层。可令第一向量最大。对 \(X_1/R\) 所在的紧环带用有限个开图覆盖。固定中心点 \(a\)，其中心化子为 \(\mathfrak b\)，\(k=d_{\mathfrak b}<d\)。小图取
\[
       X_1=\operatorname{Ad}(e^v)H_1,\qquad
       H_1/R\text{ 靠近 }a,\quad H_1\in\mathfrak b,\quad
                                      v\in\mathfrak b^\perp .
\]
因为 \(\operatorname{ad}a\) 在补空间上可逆，局部反演给 \(dX_1\le C R^{d-k}dH_1\,dv\)。其余三向量转回同一框架分解成 \(H_i+W_i\)，\(H_i\in\mathfrak b,\ W_i\in\mathfrak b^\perp\)。缩小图后第一向量的三项对易子平方和至少为
\(\sum_{i>1}|[H_1,H_i]|^2+c_a R^2\sum_{i>1}|W_i|^2\)，因两个分量正交。余下对易子投影到 \(\mathfrak b\) 后为
\([H_i,H_j]+\Pi_{\mathfrak b}[W_i,W_j]\)。只取它们平方和的充分小固定比例，利用 \(|W_i|\le2R\)，可把纯 \(W\) 四次误差吸收到前面二次项中。故
\[
       Q(X)\ge c'_a Q(H)+c'_a R^2\sum_{i>1}|W_i|^2.
\]
积分三个补空间 Gaussian，结合归纳假设，该图的整层上端为
\[
                C_a R^{-2(d-k)+4z_{\mathfrak b}}
                                  (\log R)^{u_{\mathfrak b}} .
\]
若简单代数非三维，(D1) 给严格负次幂，按二进层求和有限。三维时中心化子一维，每层至多常数。下端取 \(|X_1|\in[R,3R/2]\) 的全部方向，另三向量沿 \(X_1\) 的分量在 \([-R/2,R/2]\)，垂直分量在半径 \(1/R\) 的二维球。对易子均有界，体积下端 \(c R^3(R\cdot R^{-2})^3=c\)。所以每层至少固定正量。这完成 (D2)。

## 3　低模系数

令 \(a_0,c>0\) 任意固定。中心变量保持不缩放，在其余变量作 \(X_i=\beta^{-1/4}Y_i\) 并用 (D2)，可得
\[
 \beta^{3d_{\mathfrak a}/2}
   \int_{\max |X_i|\le a_0} e^{-c\beta Q(X)}dX
       \asymp \beta^{d_{\mathfrak a}/2+z_{\mathfrak a}}
                             (\log\beta)^{u_{\mathfrak a}}.           \tag{D3}
\]
四个中心化子低模来自任意固定的交换四元组时，\(\mathfrak a\) 包含原群中心的 Lie 代数，因群连通。由 (D1)，(D3) 的 \(\beta\) 指数至多为原 Lie 代数的相应指数。若指数相同，对数次数也不增加。因此有限图求和以平凡四元组的阶为上端。
