# 按同一张起始片消去热权

在 [QUARTERS](QUARTERS.md) 的几何上，可把三片判据上控为一只整圆与
一只较短圆的**条件**两片判据。这里只用正自伴转移。
写 \(L=R/2,\ \delta=L-\ell,\ P=K_\delta,\ Z=\operatorname{Tr}K_R\)。
给真起始片 \(z\) 后，记
\[
 x=K_\ell(z,\cdot),\quad y=K_L(z,\cdot)=Px,\quad
 a=\langle x,x\rangle,\quad b=\langle x,y\rangle,\quad c=\langle y,y\rangle,\quad
 d\rho=y^2/c,\quad W={cx\over by}.
\]
这里 \(d\rho\) 相对于片的参考测度，\(E_\rho W=1\)。
令 \(\lambda=W\rho\)。起点的真实概率为 \(c\,dz/Z\)，条件于它，
\(\rho\) 是总长 \(R\) 的对径片律，\(\lambda\) 是总长
\(L+\ell\) 在距起点 \(\ell\) 处的真片律。比较两律时**始终给定同一个起点**。

## 1　只预留一个正方向

令 \(T_z\) 为给定 \(z\) 时的三片排序后验平方。取 \(W'\) 为 \(W\) 的独立副本，
\(d(s,t)=(s-t)^2/(s+t)\)。则
\[
 \begin{split}
 T_z&\le \tfrac12 E_\rho d(W,W')
             \le 2\,T(\lambda,\rho),\\
 T_z&\le \tfrac12 E_\rho d(W,W')
             \le 1-{b^2\over ac}.                                  \tag{117}
 \end{split}
\]
这里 \(T(\lambda,\rho)=\tfrac12E_\rho d(W,1)\)。
前一行就是两组独立候选，其中一个来自短圆条件片，另一个来自长圆条件片，
问哪一个来自短圆，起点自始至终不换。

证明在 (107) 的 \(v=0\) 条件式中，用 \(q_t=y e^{-t y/x}\)。
由 \(P\succeq0\)，
\[
 1-T_z={2\over c}\int_0^\infty \langle q_t,Pq_t\rangle\,dt
    \ge {2\over bc}\int_0^\infty\langle q_t,y\rangle^2\,dt
    =E_\rho{2WW'\over W+W'} .
\]
被扣去的余量是 \(P^{1/2}q_t\) 在 \(P^{1/2}x\) 垂直方向的平方积分。
第一个上端用 (108) 证明中 \(E d(U,V)\le E d(U,1)+E d(V,1)\)。
第二个用 Cauchy
\(E[2WW'/(W+W')]\ge(E WW')^2/E[WW'(W+W')/2]=1/EW^2\)。
因此
\[
 \boxed{\quad
   T_N\le 1-{1\over Z}\int
     {K_{L+\ell}(z,z)^2\over K_{2\ell}(z,z)}\,dz
    \le 1-{(\operatorname{Tr} K_{L+\ell})^2\over
          Z\operatorname{Tr}(K_{2\ell})} .\quad}                     \tag{118}
\]
最右端的分子是**迹的平方**。第一界在给定起点后才比较三个时长，
可消去片上可识别的共同静态分支。若各分支有不同的基态能偏移，
最右端的全局比较不一定紧。

## 2　只读一次原圆的检验

不需要生成任何较短圆，也可保留 (107) 中的原排序符号 \(J\)。
给定三张已显示片，以原有序路径为真根，做任意保持
“给定这三个读数的标签及内部路径条件律”的 Markov 更新 \(K\)。
可随三片而变。记 \(J_1,J_2\) 为从同一根独立更新后的符号，
则有
\[
 T_N\le E J_1J_2,\qquad
 E J_1J_2-T_N=E\,{\rm Var}(KJ\mid\text{显示的三片}).                \tag{119}
\]
同样适用于 (111) 的粗报告，条件律中包含所有未报的真实输入。
若把 \(J\) 换为 \(J-\sum_i(I-K_i)f_i\)，其中每个核保持同一条件律，
条件均值不变。两支若用相同函数，仍给上端。
单独优化一个标签预测器通常只给下端。
(119) 不要求这些核已混合，但若它们几乎保留标签，上端可能接近一。
它没有推出实际热浴的速率。

更直接的无内扫读数如下。条件于各未报根 \(\omega\) 后，三份末层
独立噪声的联合密度为 \(f_\omega\)。若带内还有共同预随机量，先放入 \(\omega\)。
令 \(P=E f_\omega,\ P_n=n^{-1}\sum_{i=1}^n f_{\omega_i}\)，\(\sigma\)
交换后两栏，\(\mathfrak T(P)=T(P,P\circ\sigma)\)。
在 \(n\) 份真根中任选一份生成末层，公平交换两栏，读
\([(P_n-P_n\circ\sigma)/(P_n+P_n\circ\sigma)]^2\)。则
\[
 0\le E\mathfrak T(P_n)-T_m
        \le {2\over n}\int {\operatorname{Var} f_\omega\over P},
      \qquad E\mathfrak T(P_n)\ \downarrow\ T_m                      \tag{120}
\]
（均方界用独立真根，允许右边无穷）。取 \(m_0=(P+P\circ\sigma)/2\)，
\(r=(P-P\circ\sigma)/(2m_0)\)，经验版加下标 \(n\)。条件投影给精确差
\(E\int m_n(r_n-r)^2\)。在一点处写 \(s=m_n/m_0\)，则两个密度的
平均 Pearson 费用除以 \(m_0\) 为
\((s-1)^2+s^2(r_n-r)^2/(1-r^2)\)。
用 \((r_n-r)^2\le4\) 可见其两倍至少 \(s(r_n-r)^2\)。
空密度处作连续或直接约定。最后积分，利用独立样本均值的方差。
随机删一根及凸性给单调性；逐点大数律和密度质量一给 \(L^1\) 收敛，
被积函数对两密度是全局 Lipschitz 的。
如 \(f_\omega\le B\) 且底测度为概率，积分至多 \(B-1\)，
其中 \(B\) 可以随粗带坐标数指数增长。多项式坐标数不等于多项式样本量。
