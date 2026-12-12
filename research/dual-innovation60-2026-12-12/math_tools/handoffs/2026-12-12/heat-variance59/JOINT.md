# 多通道预测的共同费用与弱标记

沿用 [UNIFORM (14)–(20)](UNIFORM.md) 全部记号。\(q\) 是真实 Wilson 原场，\(Y_t\) 是所选边的热观测。\(J\) 是由 \(q\) 生成的任意附加标记，给定 \(q\) 后独立于 \(Y_t\)，其条件律对 \(q\) 的规范旋转不变。所有信息量使用自然对数。表维数在本页记作 \(k\)，格步盒半宽的参数仍记作 \(r=\lfloor\beta^\alpha\rfloor\)，\(0<\alpha<1/3\)。

## 1　任意联合标记的相对熵

设 \(D=I(J;q)<\infty,\ \mathcal I(t)=I(J;Y_t)\)。有
\[
 \begin{split}
       -\mathcal I'(t)&\le C_G A(t)[D-\mathcal I(t)]+C_G B(t),\\
       \mathcal I(t)&\le C_G[A(t)D+B(t)].                          \tag{24}
 \end{split}
\]
这里 \(A=CK\lambda^2,\ B=CN\lambda^2(\beta^{-2}r^{-2}+e^{-2\sigma t})\)，常数允许依赖 \(\alpha\)。\(K=(1+r)^4,\ \lambda=e^{-2ct}\)。若 \(J\) 为有限标签，\(D\) 可放大为标签熵 \(\mathrm H(J)\)。随机标签按一次联合律计算。重复读取同一个 \(q\) 时不能给每个标签另发一份 \(B\)。

证明先取有限标签。每个条件输出密度和输出边缘都以 \(\Delta/2\) 演化，正时刻光滑为正。在乘积 Haar 上将相对熵求导再分部积分得到
\[
 -\mathcal I'(t)
    =\frac12 E\left\|E[Z\mid J,Y_t]-E[Z\mid Y_t]\right\|^2 ,
                         \qquad Z=\nabla_y\log p_q(y).              \tag{25}
\]
所有条件矩都能使用真实乘积核后验，理由同 [POSTERIOR (6)](POSTERIOR.md)。特别是 (25) 中取轨道核的梯度后，关于 \(q\) 的被积函数仍规范不变。

在 \(Y_t=y\) 上写 \(Z=z_0+\lambda B(y)v+\xi\)，这里 \(B(y)\) 是 POSTERIOR (7) 的确定线性算子，区别于标量 \(B(t)\)。局部项 \(v\) 在 \(P_y\) 下满足 (9)，余项满足 \(2E_{P_y}\|\xi\|^2\le B(t)\)。对 \(Q=P(\cdot\mid J=j,Y_t=y)\) 和任意 \(u\)，
\[
       \langle u,E_Qv\rangle\le D_{\rm KL}(Q\Vert P_y)+C_G K|u|^2/2
       \quad\Longrightarrow\quad
       \|E_Q v\|^2\le 2C_G K D_{\rm KL}(Q\Vert P_y).
\]
这是对 \(\exp(\langle u,v\rangle)dP_y/dQ\) 作 Jensen 后优化 \(u\)。局部项在 \(P_y\) 下均值为零。余项条件均值的方差至多为 \(E_{P_y}\|\xi\|^2\)。在 (25) 中按两项平方和上控后，所花的平均相对熵为
\[
      E D_{\rm KL}(Q\Vert P_y)=I(J;q\mid Y_t)=D-\mathcal I(t),
\]
最后使用条件独立。由 \(\mathcal I(\infty)=0\) 和 \(A(t+s),B(t+s)\) 都按至少 \(e^{-4cs}\) 衰减，得到 (24)。对普通 Borel 标记同样成立。每个固定有限格在正时刻邻域内的核有正下界和有限的二阶导数上界，逐 \(j\) 条件积分后仍有同一界，允许微分积分换序。条件相对熵链式法则给同一证明，或对第二式先取有限分割再取上确界。

## 2　给定物理体积下的预算

整张格上 \(N=L^4\)。固定物理周期 \(R\) 及正数 \(b_R\)，置
\[
      T_R=\frac{\log N-(2+2\alpha)\log\beta-\log b_R}{4c}.
\]
在此时间 \(A(T_R)=O_{G,\alpha}(\beta^{2+6\alpha}b_R/N)\)，\(B(T_R)\le C_{G,\alpha}b_R+o_R(1)\)。因而若 \(D\) 和 \(k\) 在每个固定 \(R\) 上一致有界，则
\[
 \begin{split}
     \limsup_{a\downarrow0} I(J;Y_{T_R})&\le C_{G,\alpha} b_R,\\
     \limsup_{a\downarrow0}\int_{T_R}^\infty
      E\operatorname{tr}(C_t^\dagger D_t^*D_t)\,dt
              &\le C_{G,\alpha} b_R.                               \tag{26}
 \end{split}
\]
第二式直接由 UNIFORM (15) 得到，\(C_t(y)=\operatorname{Cov}(\mathbf F\mid Y_t=y)\)，\(D_t(y)\) 是整表预测梯度。可令 \(D,k\) 随 \(R\) 任意增长，只需先固定 \(R\) 取细化极限。若随细化也增长，可保留误差 \(C A(T_R)(D+k)\)。尤其 \(b_R=R^2\) 时两项共同给二次幂上界。该选择对有界读数的逐点后验条件方差也没有施加额外要求。

## 3　从弱标记到确定协方差下的恢复迹

现令 \(\mathbf F(q)\in\mathbb R^k\) 为任意规范不变中心表。取与全部场独立的标准高斯 \(G_0\)，构造 \(J=\tau\mathbf F+G_0,\ \tau>0\)，则有
\[
       I(J;q)\le \tfrac12\tau^2 E\|\mathbf F\|^2 .
\]
事实上对给定 \(q\) 的高斯平移和标准高斯 \(\gamma\) 算相对熵，再用链式法则，等号右边减去左边恰为 \(D_{\rm KL}(P_J\Vert\gamma)\)。这避开了直接用连续确定读数作标记时的无穷信息。

若在所有确定方向有
\(E e^{u\cdot \mathbf F}\le e^{S|u|^2/2}\)，则
\(J\) 的对应参数为 \(1+\tau^2 S\)。和第 1 节一样在给定 \(Y_t\) 后用相对熵变分，得
\[
    E\|E[\mathbf F\mid Y_t]\|^2
       \le {2(1+\tau^2 S)\over\tau^2}I(J;Y_t)
       \le C_G(1+\tau^2 S)\big[A(t) E\|\mathbf F\|^2+B(t)/\tau^2\big].
                                                                    \tag{27}
\]
若 \(S\) 一致且 \(\tau=1\)，取 (26) 的 \(b_R=R^2\)，整表的恢复迹在细化后至多为 \(C_{G,\alpha,S}R^2\)。对原协方差为 \(I_k\) 的表，这意味着任何固定阈值以上的预测特征值个数至多为常数乘 \(R^2\)。

对 [DENSITY (4)](../coherent-tube/DENSITY.md) 常见的另一组条件，只假设
\(\operatorname{Cov}(\mathbf F)\preceq C I_k,\ \|\mathbf F\|^2\le M^2 k\)。
取独立同分布的 \(\mathbf F'\)。高斯密度比的交叉积分和 Jensen 给
\[
 \begin{split}
 D_{\rm KL}(P_J\Vert\gamma)
   &\le\log E\exp(\tau^2\mathbf F\cdot\mathbf F')
       \le\tfrac12 C^2 k\tau^4 e^{\tau^2 M^2 k},\\
 \tfrac12\tau^2 E\|E[\mathbf F\mid Y_t]\|^2
   &\le I(J;Y_t)+D_{\rm KL}(P_J\Vert\gamma).                       \tag{28}
 \end{split}
\]
第一行用 \(E(\mathbf F\cdot\mathbf F')^2=\operatorname{tr}(\operatorname{Cov}(\mathbf F)^2)\le C^2 k\) 和中心性。第二行在每个输出点以标准高斯为参考测度作相对熵变分，均值给下界，再取平均。令 \(k\ge2,\ \tau^2=(\log k)/(2M^2 k)\)，得到
\[
    {1\over k}E\|E[\mathbf F\mid Y_t]\|^2
           \le C_{G,C} A(t)+
               C_G M^2 {B(t)\over\log k}
                       + C_{C,M}{\log k\over\sqrt k}.               \tag{29}
\]
这里 \(M>0\) 固定。对 \(k\asymp_A R^{3l}\) 的表，只要 \(b_R=o(\log R)\)，依次先细化再放大周期就有恢复迹 \(o_A(k)\)。此结论允许以 \(R\) 的对数因子把噪声时间再前移。在原低窗表上，逐列有界、确定 Gram 上端及维数正比例保留可传给任何算子范数一致的线性投影和换基。预测取条件期望及空间平均也保持点态行范数和确定 Gram 的共同上端。固定 \(A\) 时可把相应常数计入 \(C,M\)。若用方向依赖的非线性裁剪，须重新核实这两项，不能把非线性族直接当成线性表。

## 4　两条不可省略的区别

第一，(26) 的第二行使用逐输出点的条件协方差。除非能控制其最大特征值，否则乘回后不能直接取得 (27) 的恢复迹。

第二，若只知道逐列有界和确定 Gram，信息下界可能只有对数阶。取 \(d\) 个独立公平比特组成 \(X\in\mathbb F_2^d\)，以其全部非平凡 Walsh 字符
\((-1)^{a\cdot X}\) 作表，\(k=2^d-1\)。每列绝对值一，中心且正交，列联合编码只需 \(\log(k+1)\) 自然信息。直接观测 \(X\) 即可恢复全表。该例只说明从信息量单独推导恢复迹的障碍。它没有使用 Wilson 作用，也未排除实际空间平移词存在更好的联合尾界。
