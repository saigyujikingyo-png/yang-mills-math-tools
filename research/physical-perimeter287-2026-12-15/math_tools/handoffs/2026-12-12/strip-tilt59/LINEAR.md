# 时间规的全片线性增量，含末端规范投影

令 \(G\subset U(q)\) 为固定紧连通矩阵群，使用原忠实表示及归一实 Hilbert–Schmidt 度量。空间边取正向，乘积空间各坐标正交。原四维各向同性 Wilson 立方周期 \(L\ge4\) 为偶数，各正面费用为 \(\beta(1-\operatorname{Re}\operatorname{tr} U_p/q)\)。任选一个坐标为时间轴。取长度 \(k<L\) 的开弧，沿真实时间链接把每一张空间片平行移到这条弧的起端，得到 \(X_0,\ldots,X_k\)。每一原时间键在同一站点的所有被运送链接上共用。

## 1　未投影迹和投影迹相差多少

以 \(W\) 表空间磁作用的指数权，\(\mathcal K\) 为不含末端规范投影的电卷积，略去与所有场无关的共同正因子后其核为 \(\exp(\beta X\cdot Y)\)。写
\[
          T=W^{1/2}\mathcal K W^{1/2},\qquad
          P=\int \mathscr U(g)\,dg .
\]
\(P\) 是逐空间站点的规范投影，\(T\) 为正自伴迹类且与 \(P\) 对易。只在本页，\(T\) 特指未投影转移。原配分迹为 \(\operatorname{Tr}P T^L\)。当 \(L\to\infty,\ \beta\asymp\log L\)，有
\[
 1\le\mathcal R_L={\operatorname{Tr}T^L\over\operatorname{Tr}P T^L}
      \le\exp\{C_GL^3(1+\beta)^{C_G}
                      \exp[-c_G L/(1+\beta)]\}.                     \tag{1}
\]
实际上 \(\operatorname{Tr}(\mathscr U(g)T^L)/\operatorname{Tr}P T^L\)
就是全部时间 Polyakov 乘积的联合密度，取逆或共轭由取向决定。把各站点最后一根时间键以所有时间键的有序积取代，保留其余时间键。逐片用此前的时间积作顶点框架变换，积 Haar 不变，所有磁面不变，电项给上式。在 \(g=I\) 处为 \(\mathcal R_L\)，下界由 \(P\) 的正投影给出。

上界不需要假设规范荷有隙。按空间三坐标和的奇偶将站点分两色。偶站点保留偶时刻起步的时间键，奇站点保留奇时刻的。任意两条保留键不共面。给定所有其他原边，每列的 \(L/2\) 个保留键独立，且各列相互独立。各单边密度为六条旁路给出的指数线性倾斜，参数模至多 \(6\beta\)。由 [HORIZON §3](../grid-innovation/HORIZON.md)，其每个非平凡表示的归一 Fourier 算子范数至多 \(1-c_G/(1+\beta)\)，密度上确界至多 \(C_G(1+\beta)^{C_G}\)。卷积中夹入任意已知群元不增算子范数。留下开头和结尾两根作 \(L^2\) 估计，其余用零均值卷积收缩，所以每列的密度与一之差的上确界至多
\(C_G(1+\beta)^{C_G}\exp[-c_G L/(1+\beta)]\)。
逐列相乘再解除条件，即得 (1)。有限 \(L\) 的密度为连续版本，因而上端包括单位元。对 \(L=4\) 可增大前面的常数。

## 2　全部空间边的联合估计

对任意实环境向量 \(\lambda_0,\ldots,\lambda_{k-1}\) 有
\[
 \boxed{\quad
 E_\mu\exp\sum_{j<k}\langle\lambda_j,X_j-X_{j+1}\rangle
      \le\mathcal R_L^{k/L}
                 \exp\!\left({1\over2\beta}\sum_{j<k}|\lambda_j|^2\right).
 \quad}                                                          \tag{2}
\]
不要求倾斜规范不变，允许每一步取不同的全片线性组合。左侧始终用真实共同时间运输，不能把片各自定规后直接相减。

证明用单场实高斯特征。设
\[
 v_X(z)=\exp(\sqrt\beta\,X\cdot z-\beta|X|^2/2),\quad z\sim N(0,I).
\]
在第 \(j\) 步令 \(u=\lambda_j/(2\beta)\)，并取
\[
 a_X=e^{\beta u\cdot X+\beta|u|^2/2}v_{X-u},
 \qquad b_Y=e^{-\beta u\cdot Y+\beta|u|^2/2}v_{Y+u}.
\]
则
\[
 \langle a_X,b_Y\rangle=e^{\lambda_j\cdot(X-Y)}\mathcal K(X,Y),
 \qquad
 \langle a_X,a_Y\rangle=\langle b_X,b_Y\rangle
         =e^{|\lambda_j|^2/(2\beta)}\mathcal K(X,Y).
\]
恢复磁权的两个平方根，所得特征积分算子记作 \(A_j,B_j\)，置 \(T_j=A_j^*B_j\)。由 Schatten Hölder，
\[
   \|T_j\|_L\le\|A_j\|_{2L}\|B_j\|_{2L}
             =e^{|\lambda_j|^2/(2\beta)}(\operatorname{Tr} T^L)^{1/L}.
\]
原圆上沿整段先定时间规，末端规范平均留在未加倾斜的补弧。故左侧期望乘原配分迹为
\(\operatorname{Tr}[T_0\cdots T_{k-1}P T^{L-k}]\)。
最后一个因子的 \(L/(L-k)\) 范数为 \((\operatorname{Tr}P T^L)^{1-k/L}\)，再用一次 Hölder 即得。各 \(T_j\) 不需要与 \(P\) 对易。

## 3　长条、折返和同框架多步

同一确定单位实向量 \(h\) 贯穿开弧，由指数 Markov 两个方向并优化参数，
\[
  \Pr\{|\langle h,X_0-X_k\rangle|\ge u\}
     \le 2\mathcal R_L^{k/L} e^{-\beta u^2/(2k)} .               \tag{3}
\]
因此记 \(U_{k,1}\) 为长 \(k\) 宽一的原矩形有序积，在 (1) 的标度上，任意固定 \(1\le p<\infty\) 同时有
\[
             E|I-U_{k,1}|^p\le C_{p,G}(k/\beta)^{p/2},
                           \quad 1\le k<L.                       \tag{4}
\]
因为单边两端值的弦长恰为这个矩形的弦长，只需对该边环境中的固定正交坐标积分 (3) 并用有限维范数比较。允许所有取向和时间起点。若 \(k/\beta\) 很大，群的直径更好。没有为小概率反向样本选择特定规范，也未把非闭合路径视为规范不变量。

更一般，\(\sum_{j=0}^k c_j=0\) 时，线性时间表的费用为
\(\sum_{j<k}|\sum_{i\le j}c_i|^2/(2\beta)\)。这里只用 Abel 求和。向量可以选在不同空间边上，梯度项、相关性和 Cauchy 常数不随片内边数变坏。若先把 \(k\) 个读数各自取得的尾上端算出再相加，将失去该联合形式。结论只涉及原时间键平行移动后的增量，未得到空间和时间同时细化的正质量隙。
