# 给定外部链接后的小盒第一根

这页独立证明下列下界，不调用 [LIMIT (20)](../physical-holonomy99/LIMIT.md) 的均匀化结论。
用普通四维 Wilson 作用 \(\beta\sum_p s(U_p)\)，\(s=1-\Re\operatorname{tr}\rho/\dim\rho\)。
群紧连通，\(\rho\) 忠实酉，用 \(s\) 在单位元的 Hessian 选李基。
\(R\) 是固定实正交表示，先去掉共同不动子空间。记
\[
 D=\dim R,\quad C_R=-\sum_a dR(e_a)^2,\quad
 g_4=\int_{\mathbb T^4}\lambda(p)^{-1}\frac{dp}{(2\pi)^4},\quad
 \lambda(p)=\sum_i(2-2\cos p_i),\qquad m=3g_4\lambda_{\min}(C_R)>0.
\]
这里 \(m\) 的单位是重标算子的能量，即主稿中的最小 \(m_i^2\)。

**结论一。** 令 \(B=[1,q]^4\) 是格盒，\(E_B\) 包含两端都在 \(B\) 的边。
\(\lambda_B^N\) 是只用 \(E_B\) 的协变差平方第一根，\(A_B\) 要求所有读到
\(E_B\) 的面都满足 \(\sqrt{2s}\le\beta^{-1/4}\)。对每个固定 \(a<m\)，
\[
 \lim_{q\to\infty}\limsup_{\beta\to\infty}\sup_{\mathrm{ext}}
 \Pr(A_B,\ \beta\lambda_B^N\le a\mid U_{E_B^c}=\mathrm{ext})=0 . \tag{N1}
\]
外部可任意，盒与相邻一层嵌入即可。关键在于保留 \(A_B\) 作交事件。
下文的常数可依赖表示和 \(a\)，凡依赖 \(q\) 的局部展开均先在 \(q\) 固定时用完。

## 1　条件积分的有限维坐标

称一个格点在边界上，当某个坐标为 \(1\) 或 \(q\)。
内面全在 \(B\) 中。任何读到 \(E_B\) 的其它面恰有一条边 \(e=(x,y)\) 在 \(E_B\)，
其余三条给定一条从 \(x\) 到 \(y\) 的绕行，记对应运输为 \(W_{p,e}\)。
这种混合面只用到一条平行于盒某个边界面的边，边的两端都在该边界面上。
反之每条这样的边至少可选一个混合面。

在上述边界切向边中选一棵边界顶点生成树。图连通，因为每一面内部连通且相邻面相交。
用选定绕行在树上规定边界标架 \(g_x\)，使树上 \(g_x^{-1}W_{p,e}g_y=1\)。
严格内部顶点各沿第一轴负向取一条指向边界的父边，形成以边界为根的森林 \(T\)。
沿 \(T\) 用真实链接延续标架。在这些坐标中
\[
 V_e=g_x^{-1}U_e g_y,\qquad V_e=1\quad(e\in T),\qquad
 W'_{p,e}=g_x^{-1}W_{p,e}g_y .
\]
边界标架仅依赖外场。乘积 Haar 精确分成严格内部顶点的 \(dg_x\) 及非森林边的
\(dV_e\)，由森林顺序和左右不变性得到。内面及混合面的作用与 \(g_x\) 的内部值无关，
后者可写为 \(s(V_e(W'_{p,e})^{-1})\)。第一根也与这些内部标架无关。

若 \(A_B\) 非空，边界树上的 \(V_e\) 到单位元是 \(O(\beta^{-1/4})\) 弦距。
加上 \(T\) 得整盒生成树。每条其余边与树围出的固定闭路能在盒内用有限张面填入，
例如先把所有顶点按第一坐标逐层缩到一个面上，再依次缩其它坐标。
逐面相乘及弦距三角得
\[
   \max_e |V_e-1|+\max_{p,e}|W'_{p,e}-1|=O_q(\beta^{-1/4})
                 \qquad\text{在 }A_B\text{ 上}.                    \tag{N2}
\]
第二项只依赖外场，故只要交事件可能发生，外场参数就有这一界。

将 \(V_e=\exp X_e\) 写在单位元小坐标中，\(X_e=0\) 于 \(T\)。
令 \(S(X,W')\) 为所有涉及边的面作用之和，不含 \(\beta\)。
在 \(X=0,W'=1\) 的 Hessian 为按颜色独立的
\[
 \mathcal L(b,b)=\|d_1 b^{\,0}\|_{\ell^2(\mathbb Z^4)}^2,\qquad
              b_e=0\ (e\in T),                                    \tag{N3}
\]
其中零延拓在 \(E_B\) 外。混合面恰提供零延拓对应的单边平方。
若 (N3) 为零，内面旋度为零给 \(b=d_0 f\)，混合面令 \(f\) 在边界上常值，
森林约束又把这个常值传入所有内部点。这证明严格正定。

对固定 \(q\)，取坐标中的固定小欧氏球，在 \(W'\) 充分近 \(1\) 时 Hessian 有共同正下端。
隐函数定理给球内唯一局部极小点 \(X_*(W')\to0\)。
交事件全在此球内，条件概率上界可把分母也限制到球内。
于是沿任一使交事件非空的外场列，在球内归一的
\[
             b=\sqrt\beta(X-X_*)\ \Longrightarrow\
             \mathcal N(0,\mathcal L^{-1}\otimes I_{\mathfrak g})
                                                                    \tag{N4}
\]
有密度的 \(L^1\) 收敛。事实上 Taylor 余项在固定 \(b\) 上趋零，Haar 坐标密度光滑正，
支持扩到全空间，减去极小值后由 \(C_q e^{-c_q|b|^2}\) 支配。
此处没有要求 \(\sqrt\beta X_*\) 有界。

## 2　去掉可能很大的条件中心

记 \(T(X)u=(R(\exp X_e)u_y-u_x)_{e=(x,y)\in E_B}\)。
令 \(P_\beta\) 投到 \(\ker T(X_*)^*\)，沿子列可设 \(P_\beta\to P\)。
设 \(\Pi_B\) 是标量边空间到 \(\ker d_{0,B}^*\) 的投影，\(d_{0,B}\) 只用内部边。
则
\[
     P\le \Pi_B\otimes I_D,\qquad
     \operatorname{rank}(\Pi_B\otimes I_D-P)\le D .                 \tag{N5}
\]
第一式由 \(P_\beta T(X_*)=0\) 过限，第二式由
\(\operatorname{rank} T(0)=D(|B|-1)\) 及顶点空间维数 \(D|B|\) 得出。

固定 \(b\)。若沿一子列 \(\beta\lambda_B^N(X_*+\beta^{-1/2}b)\le a\)，
则再取子列，归一极小向量趋向常向量 \(w/\sqrt{|B|}\)，\(|w|=1\)。
对差分先作用 \(P_\beta\)，其乘 \(T(X_*)\) 严格消失。由有限维微分得
\[
       \min_{|w|=1}\ |B|^{-1}\|P A_b w\|^2\le a,\qquad
           (A_b w)_e=dR(b_e)w .                                    \tag{N6}
\]
故固定 \(q\) 的条件概率上极限由 (N4) 下 (N6) 的概率上控，可取所有 (N5) 的上确界。
这一步可先用密度 \(L^1\) 收敛，再对指示函数取反向 Fatou。
若给定任意外场的上确界有更大上极限，取近极值外场列及上述子列即矛盾。
\(P\) 可以依赖外场列，在取高斯概率时它是确定矩阵。

## 3　有限盒横向涨落的体积平均

令 \(K_B\) 是 (N4) 中某一李坐标的 \(\Pi_B b\) 的协方差。
对 \(h\in\ker d_{0,B}^*\)，有
\[
 \begin{split}
 \langle h,K_B h\rangle
   &=\sup_{b\in\mathbb R^{E_B}}
        \left(2\langle h,b\rangle-\|d_1 b^0\|_2^2\right),\\
 \langle h,\Delta_{E_B}^{-1}h\rangle
   &\le\langle h,K_B h\rangle
     \le \langle h^0,\Delta_\infty^{-1}h^0\rangle .                 \tag{N7}
 \end{split}
\]
第一式可去掉 \(b|_T=0\) 的条件，因为减去一个边界为零的标量势的梯度能实现
该条件，且不改变配对和零延拓旋度。\(\Delta_{E_B}\) 是按边方向分量压缩的
自由正格拉普拉斯。用 \(\|d_1 b^0\|^2\le\langle b,\Delta_{E_B}b\rangle\)
给下端。上端把允许的 \(b^0\) 扩到无限格有限支撑一形式，\(h^0\) 仍无散。
在非零频率横向子空间，\(d_1^*d_1\) 恰是 \(\lambda I\)，逐频率配方给上端。
四维自由核上端 \(C(1+|z|)^{-2}\) 与行和估计给
\(\|K_B\|\le C q^2,\ \operatorname{tr}K_B\le C|B|\)。

还要确定迹下端。记 \(\Pi_\infty\) 为无限格无散投影，\(\chi\) 表示限制到内部边，
则 \(\chi\Pi_\infty\chi^*-\Pi_B\ge0\)，因为有限无散向量零延拓仍无散。
各方向的对角元是 \(3/4\)，所以此差的迹为
\[
        \tfrac34|E_B|-(|E_B|-|B|+1)=q^3-1 .
\]
用 \(G_n(z)=[1-(1-z/16)^n]/z\)，令 \(g_{4,n}=\int G_n(\lambda)\,dp/(2\pi)^4\)。
对固定 \(n\)，(N7) 和 \(0\le G_n(\Delta_{E_B})\le\Delta_{E_B}^{-1}\) 给
\[
 \operatorname{tr} K_B
 \ge\operatorname{tr}\Pi_B G_n(\Delta_{E_B})
 = 3|B|g_{4,n}+O_n(q^3).                                           \tag{N8}
\]
替换 \(\Pi_B\) 只付上述迹差乘 \(n/16\)。再去掉距离边界至多 \(n+1\) 的行，
其余对角与无限格相同。四方向之和按符号 \(\operatorname{tr}\widehat\Pi_\infty=3\)
计算。为给出相应的上极限，记 \(\mathcal J\) 为内部边到全空间的包含，
由 (N7) 有
\[
 \operatorname{tr} K_B \le
    \operatorname{tr}\Pi_B\mathcal J^*\Delta_\infty^{-1}\mathcal J .
\]
这里单用 \(\Pi_B\le\chi\Pi_\infty\chi^*\) 不得把两个压缩直接合并。
把 \(\Delta_\infty^{-1}\) 先换成 \(G_n(\Delta_\infty)\)，尾项至多
\(|E_B|(g_4-g_{4,n})\)，因为尾为正。固定 \(n\) 的主项按 (N8) 同样给
\(3|B|g_{4,n}+O_n(q^3)\)。因此本页只用并已证明
\[
       \lim_{q\to\infty}|B|^{-1}\operatorname{tr}K_B=3g_4 .          \tag{N9}
\]

高斯下 \(X_w=(\Pi_B\otimes I_D)A_b w\) 的协方差为
\(K_B\otimes S_w\)，其中 \(S_w=\sum_a dR(e_a)w\otimes dR(e_a)w\)。
对单位 \(w\)，(N5) 表明投影损失的均方至多 \(C D q^2\)，所以
\[
 |B|^{-1}E\|P A_b w\|^2
   = |B|^{-1}\operatorname{tr}K_B\,\langle w,C_R w\rangle+O(q^{-2}).
\]
高斯平方的方差为协方差平方迹的两倍，故
\(\operatorname{Var}(|B|^{-1}\|P A_b w\|^2)\le Cq^2/|B|=Cq^{-2}\)。
对固定颜色基及其两两和作极化，矩阵在均方下趋于 \(3g_4 C_R\)，
上端对所有允许的确定 \(P\) 一致。这使 (N6) 的概率趋零，得 (N1)。

下一页 [EDGE](EDGE.md) 把 (N1) 升到边长随 \(\beta\) 增长的盒，
并处理未满足小面条件的概率。
