# 真交换元组的局部切片与分支分离

取紧连通 \(G\subset U(D)\) 及一个极大环面 \(T\)。群距取给定固定双不变度量，李代数相应正交，弦长与此群距可比。令 \({\cal C}={\cal C}_G(k)\) 为 [ALMOST (1438)](ALMOST.md) 的交换元组，定义
\[
   {\cal A}=G\cdot T^k\subset{\cal C},\qquad
       g\cdot A=(g A_i g^{-1})_i .
\]
本页证明 \({\cal A}\) 是 \({\cal C}\) 的一个完整连通分支，包含所有中心元组，且与其余集合有固定正距离。\(k=3\) 时允许 \({\cal C}\setminus{\cal A}\ne\varnothing\)。

## 1　共同轨道的正交分解

固定 \(A\in{\cal C}\)。写
\[
 \begin{split}
 H&=\bigcap_i Z_G(A_i),\qquad \mathfrak h=\operatorname{Lie}H,\qquad
 \mathfrak m=\mathfrak h^\perp,\qquad
 U_i=\operatorname{Ad}_{A_i},\qquad D_i=I-U_i,\\
 |u|_a^2&=\sum_i a_i^2 |u_i|^2,\qquad
   (D v)_i=D_i v,\qquad D_a^* u=\sum_i a_i^2 D_i^* u_i,\\
  \sigma_a(A)&=\min_{\substack{v\in\mathfrak m\\ |v|=1}} |D v|_a .
 \end{split}                                                       \tag{1442}
\]
\(\mathfrak m=0\) 时令 \(\sigma_a=+\infty\)，此时下文所有 \(\mathfrak m\) 分量直接为零。其他情形 \(\sigma_a>0\)。对任意边向量组 \(u\in\mathfrak g^k\)，有精确恒等式
\[
 \boxed{\quad
  \sum_{i<j}a_i^2 a_j^2|D_j u_i-D_i u_j|^2+|D_a^*u|^2
           =\sum_{i,j}a_i^2 a_j^2 |D_j u_i|^2 .
 \quad}                                                            \tag{1443}
\]
因为 \(U_i\) 两两对易且均为正交矩阵，复化后可同时酉对角化。每个共同本征方向上 (1443) 只是向量 \((a_i u_i)\) 与 \((a_iD_i)\) 的外积平方加 Hermitian 内积模平方等于二者范数平方之积。实形式由各共同方向相加。故若 \(D_a^* u=0\)，写 \(u_i=x_i+y_i\) 为 \(\mathfrak h\oplus\mathfrak m\) 分解，则左端第一项至少 \(\sigma_a^2|y|_a^2\)。

## 2　局部方程没有纯单坐标二阶余项

令 \(B_i=e^{u_i} A_i\)，\(\max_i |u_i|\le c_0\)，其中 \(c_0\) 为群的固定小数，不依赖 \(A\) 或权。记
\[
  {\cal B}(s,t)=\log(e^s e^t),\qquad
  F_{ij}(u)={\cal B}(u_i,U_i u_j)-{\cal B}(u_j,U_j u_i).
\]
两项是 \(B_iB_j\) 与 \(B_jB_i\) 右乘同一 \((A_i A_j)^{-1}\) 后的小对数，故
\(|F_{ij}(u)|\le C |B_iB_j-B_jB_i|\)。\({\cal B}(s,t)-s-t\) 在任一变量为零时消失，其一阶导数对第一变量至多 \(C|t|\)，对第二变量至多 \(C|s|\)。当全部 \(y_i=0\) 时，两份小对数都在 \(\mathfrak h\)。从该点沿 \(y\) 积分即得
\[
 \begin{split}
  |F_{ij}(u)-D_j u_i+D_i u_j|&\le C |u_i|\,|u_j|,\\
  |P_{\mathfrak m} F_{ij}(u)-D_j y_i+D_i y_j|
       &\le C\big(|u_i|\,|y_j|+|u_j|\,|y_i|\big).
 \end{split}                                                       \tag{1444}
\]
若 \(D_a^*u=0\)，由 (1443) 和带权二范数得
\[
  \boxed{\qquad
       (\sigma_a(A)-C|u|_a)\,|y|_a\le C R_a(B).
  \qquad}                                                          \tag{1445}
\]
特别地，\(B\in{\cal C}\) 且 \(C|u|_a<\sigma_a(A)\) 时只有 \(x\) 分量。这时 \(e^{x_i}\) 互相交换，因为均在 \(H^\circ\) 且 \(A_j\) 固定它们。小矩阵对数的收敛级数说明各 \(x_i\) 在李代数内交换。反之，任一交换的 \(x\in\mathfrak h^k\) 都给真交换的 \(B\)。这里把两个积各自取短对数再相减，使误差在各对 \((i,j)\) 上带精确的交叉权。

## 3　切片和有限分支

本节先取 \(a_i=1\)。在原点附近的映射
\[
 (v,x,y)\longmapsto
       e^v\cdot\big(e^{x_i+y_i}A_i\big)_i,\qquad
     v\in\mathfrak m,\quad x\in\mathfrak h^k,\quad
                  y\in\mathfrak m^k\cap\ker D_1^*
                                                                    \tag{1446}
\]
具有微分 \(D v+x+y\)。三项像是正交直和且张满 \(\mathfrak g^k\)，故给出局部微分同胚。半径可依 \(A\) 缩小，以使 (1445) 的系数为正。在该图中的**全部**真交换元组，恰是 \(v\) 自由、\(y=0\)、\([x_i,x_j]=0\) 的点。沿 \(v,x\) 同时收缩到零给出连接到 \(A\) 的路径。由紧性用有限张参数球覆盖，故真交换集合只有有限个连通分支，且各自是道路连通的开闭子集。没有要求整个 \(H\) 连通。

若 \(A\in{\cal A}\)，先共轭使 \(A_i\in T\)。则 \(T\subset H^\circ\)，各 \(A_i\) 是 \(H^\circ\) 的中心元。任何交换的 \(x_i\in\mathfrak h\) 同时落在一份 Cartan 代数，因为它们生成的指数的闭包是紧连通阿贝尔子群。由 \(H^\circ\) 内极大环面共轭，可将其同时送入 \(\mathfrak t\)，所有 \(A_i\) 保持不变。因此 (1446) 中的真交换元组全部属于 \({\cal A}\)。另一方面 \({\cal A}\) 是紧连通空间 \(G\times T^k\) 的连续像。综上
\[
 \boxed{\quad
  {\cal A}\text{ 是 }{\cal C}\text{ 的单位连通分支},\qquad
   \operatorname{dist}_{G^k}({\cal A},{\cal C}\setminus{\cal A})
                    \ge c_{G,k}>0 .
 \quad}                                                            \tag{1447}
\]
空补集时距离取无穷。每个中心元在 \(T\) 中，因而中心位移保持 \({\cal A}\)。不同分支间的正分离对固定秩和固定 \(k\) 一致。

例如 \(SO(3)\) 中绕两条正交轴各转半圈，连同单位给一个真交换三元组，却不在同一极大环面中。这个例子也表明仅有交换不足以在全空间读一份共同环面。上面的切片没有删去这类点。

## 4　到最近真交换元组的附加估计

对一般正权令 \(B\in G^k\)，取极小化 \(\sum_i a_i^2 d_G(B_i,A_i)^2\) 的真交换 \(A\)。设各距离都在 (1444) 的短球中，\(B_i=e^{u_i}A_i\)。沿 \(A\) 的共同共轭轨道作一阶变分，得 \(D_a^*u=0\)。还可让某一个 \(A_i\) 单独左乘 \(e^{tX},\ X\in\mathfrak h\)，因为其余各元都与 \(X\) 交换。于是每个 \(x_i=P_{\mathfrak h}u_i=0\)，即使 \(H\) 非阿贝尔也成立。将 (1439) 与 (1445) 合并，对 \(R_a(B)>0\) 得
\[
       |u|_a\le C
          \frac{R_a(B)}{\sigma_a(A)+\sqrt{R_a(B)}} .
                                                                    \tag{1448}
\]
当 \(\sigma_a\le C'\sqrt{R_a(B)}\) 用 (1439)，反之用 (1445) 吸收。若 \(\mathfrak m=0\)，上述变分已给 \(u=0\)，不可能有 \(R_a(B)>0\)。最近点不必唯一。
