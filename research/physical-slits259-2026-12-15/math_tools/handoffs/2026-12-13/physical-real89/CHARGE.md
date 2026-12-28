# 真 Wilson 转移中非零局部规范荷的代价

这是对[时间规未投影迹估计](../../2026-12-12/strip-tilt59/LINEAR.md)的分扇区补充。全程保留原紧矩阵群 \(G\)。写 \(H=G^\circ\)，\(D=\dim H>0\)。空间三轴先为偶格数，每轴至少四格。\(d_N=1/a\) 为物理格距的倒数，\(\beta=B_{N,p}(z)>0\)。用 \(T=W^{1/2}\mathcal K_\beta W^{1/2}\) 记未作端点投影的对称时间规转移，已除最大特征值。\(W\) 是空间面权，电核按空间边相乘。顶点规变 \(\mathscr U(g)\) 与它交换。严格正核的最大根取在完整 \(G\) 不变空间。可直接把最大根向量取非负再按规变平均，积分保持非零。故真 Gauss 规范化用的就是同一最大根。

对每个空间点 \(x\) 选 \(H\) 的不可约酉型 \(\sigma_x\)，维数 \(d_{\sigma_x}\)，按原归一化李代数内积的二次 Casimir 为 \(\lambda_{\sigma_x}\)。记 \(P_{\boldsymbol\sigma}\) 为这些顶点类型的联合正交投影，\(P_{\boldsymbol1}\) 为逐点 \(H\) 不变投影。若有些类型组合不存在，投影自动为零。

## 1　逐扇区真迹

对整数时间步数 \(n\ge2\)，有
\[
 \boxed{\quad
    0\le\frac{\operatorname{Tr}P_{\boldsymbol\sigma}T^n}
                 {\operatorname{Tr}P_{\boldsymbol1}T^n}
      \le\prod_x d_{\sigma_x}^2
                  \left(1+\frac{\lambda_{\sigma_x}}{6D\beta}
                     \right)^{-\lfloor n/2\rfloor/2}.
         \quad}                                                   \tag{G1}
\]
乘积对整项取。因而该型中任一能级 \(E=-d_N\log\lambda(T)\) 满足
\[
          E\ \ge\ \frac{d_N}{4}
                   \sum_x\log\left(1+\frac{\lambda_{\sigma_x}}{6D\beta}
                             \right).                              \tag{G2}
\]
(G2) 是在固定有限空间先令 \(n\to\infty\) 得到的，最大根为一，分母迹趋于其有限重数。

先证明单边不等式。任一直时间边给定其余原边和自身所在的分支，平移到 \(H\) 后的条件概率均为 \(f\,dh\)，其对数为常数加至多六项 \(\beta\Re\operatorname{Tr}(A h)/\mathrm{repDim}\)，\(A\) 酉。含逆元时先取共轭迹。以正交单位颜色 \(X_j\) 的左乘方向微分为 \(\nabla_j\)，由 \(-X_j^2\succeq0\) 且归一迹一，积分分部得
\[
         \mathcal I(f)=\int f\sum_j|\nabla_j\log f|^2
                    =-\sum_j\int f\nabla_j^2\log f\le6D\beta .
\]
对任一型 \(\sigma\) 和单位向量 \(v\)，置 \(w=\int f(g)\sigma(g)v\,dg\)。在分部积分后的向量中减去 \(w\)，因每个得分均值零，得
\[
 \begin{split}
 d\sigma(X_j)w&=-\int f(g)(\nabla_j\log f)(g)\,(\sigma(g)v-w)\,dg,\\
 \lambda_\sigma\|w\|^2&\le\mathcal I(f)(1-\|w\|^2).
 \end{split}
\]
故 Fourier 算子范数至多 \((1+\lambda_\sigma/(6D\beta))^{-1/2}\)。双不变度量受整个 \(G\) 的共轭保持，所以任一分支代表诱导的 \(H\) 自同构不改该上端。

按顶点角色投影公式，(G1) 左边的商等于时间环各站点的规闭合量 \(g_x\in H\) 在密度正比于 \(\operatorname{Tr}\mathscr U(g)T^n\) 下
\(\prod_x d_{\sigma_x}\overline{\chi_{\sigma_x}(g_x)}\)
的期望。改变规变约定只会把角色整体取共轭。这一正密度也可由原 \(G\) 的 Wilson 路径积分条件于每条时间直线的有序积属于 \(H\) 得到。对每列用该有序积代替最后一根时间边，先前时间边作逐片规变，乘积 Haar 不变即得。分支有限，所条件事件有正概率。

给定全部时间边的分支、所有空间边，并按空间点奇偶各保留一半时间边。偶点保留偶时刻、奇点保留奇时刻，未保留的全给定。没有两根保留边共面，分支约束已定，故余下边独立，密度恰为上段形式。沿各列把固定代表移到一边，出现的共轭已处理。每列至少有 \(\lfloor n/2\rfloor\) 次单边 Fourier 收缩，取角色再付维数，逐列相乘即得 (G1)。

## 2　投影前后热压的量级

对 \(n\ge C_G(1+\beta)\)，(G1) 求和给
\[
 0\le\frac1{|\Lambda|}\log
      \frac{\operatorname{Tr}T^n}{\operatorname{Tr}P_{\boldsymbol1}T^n}
                  \le C_G e^{-c_G n/(1+\beta)} ,                 \tag{G3}
\]
其中 \(|\Lambda|\) 是空间格点数。这里常数 \(c_G\) 只是正数，不指原时钟斜率。若只想控制具有指定支集的荷，将 (G1) 的非平凡型只在这些点求和，即得右端指数因子的相应次幂。

为核实求和，\(H\) 的正 Casimir 值有正下端 \(\lambda_*>0\)，且 \(\sum_{\lambda_\sigma\le u}d_\sigma^2\le C(1+u)^{D/2}\)。可用下述初等证明。Peter–Weyl 的矩阵系数为对应 Laplace 本征函数，有限线性组合中频率 \(\le u\) 者的梯度能量至多 \(u\|f\|_2^2\)。以半径 \(r=c(1+u)^{-1/2}\) 的有界重叠小球覆盖紧群，球数 \(\le Cr^{-D}\)。若各球积分为零，由法坐标中通常的球 Poincaré 不等式，\(\|f\|_2^2\le C r^2u\|f\|_2^2\)。取小 \(c\) 即知这些积分对该空间是单射。零频因连通性只有常量。由此分离正频并得到计数上端。最后对 \(K\ge1\)，
\[
       K\log(1+\lambda/K)\ge\log(1+\lambda).
\]
取 \(K=1+6D\beta\)，将 (G1) 的幂次一分为二，一半用最小非零频率，另一半用计数上端求和。非平凡型的单点总费用 \(\le C e^{-c n/(1+\beta)}\)。包含平凡型再逐点相乘取对数得 (G3)。

对连通 \(G\)，\(P_{\boldsymbol1}\) 正是完整 Gauss 投影。在固定物理时长 \(s>0\) 上，\(n\sim s d_N,\ \beta=O(\log d_N)\)，故 (G3) 即使按物理体积再乘 \(d_N^3\) 仍快于任意格距幂趋零。(G2) 还说明一切有界物理能窗在充分细时已完全落在 \(H\) 不变空间。非连通 \(G\) 仍要在该空间上作逐点有限分支群投影，(G3) 没有估掉这一步。上述代价排除了非零局部连续规范荷充当物理低能态的可能，对物理单态扇区内的低能谱仍须另证。

