# 三次式消失与四次式集中

沿用 [LINEAR](LINEAR.md)。记
\[
    j_b(X)=\sum_e\log|\det J_{X_e}|+\log\det(I+L(X)).
\]
相对零点已扣除常值项。一次项在 \(E\) 上由扭转平移不变性消失。记二、三、四次齐次项为 \(J_2,J_3,J_4\)。用 \(M_j=H U_j(X)\)，按 [LINEAR (G1)](LINEAR.md) 得
\[
 \begin{split}
 J_2(X)&=\tfrac1{24}\operatorname{Tr} A_X^2+
                 \operatorname{Tr} M_2-\tfrac12\operatorname{Tr} M_1^2,\\
 J_3(X)&=-\operatorname{Tr}(M_1M_2)+\tfrac13\operatorname{Tr} M_1^3,\\
 J_4(X)&=-\tfrac1{2880}\operatorname{Tr} A_X^4+
                 \operatorname{Tr} M_4-\tfrac12\operatorname{Tr} M_2^2
                  +\operatorname{Tr}(M_1^2 M_2)-\tfrac14\operatorname{Tr} M_1^4 .
 \end{split}                                                       \tag{G6}
\]
含 \(A_X\) 的单独迹作用于边，所有含 \(M_j\) 的迹作用于顶点。相似因子在迹内已消去。所有 \(J_j\) 都用 (G6) 延拓到全部边数组。以下 \(\partial_Y\) 表示沿给定向量 \(Y\) 先对物理边变量求一次微分，\(\nabla_\xi\) 则对代入 \(Z,Y\) 后的整个多项式微分。

令
\[
       D_3=J_3(Z)+\partial_Y J_2(Z),\qquad
       D_4=J_4(Z)+\partial_Y J_3(Z)+J_2(Y).
\]
在完整 Gaussian 下 \(D_3\) 为奇次，\(D_4\) 为四次。对任意固定 \(p\ge2\) 有
\[
 \begin{split}
    \|D_3\|_{L^p_\gamma}+\|\nabla_\xi D_3\|_{L^p_\gamma}
                      &\le C_{a,p}\sqrt{N\ell},\\
    \|D_4-E D_4\|_{L^p_\gamma}+\|\nabla_\xi D_4\|_{L^p_\gamma}
                      &\le C_{a,p}\,m\sqrt N\,\ell .
 \end{split}                                                       \tag{G7}
\]
乘 \(\tau^3,\tau^4\) 后，两行上端各自都趋于零，只需 \(m\tau\) 有界。下文不要求试分布的截断偶对称，也不对 \(J_2(Z)\) 单独断言相同集中。

## 1　系数和 Gaussian 多项式

对于 (G6) 中含 \(j\le3\) 个 \(M\) 因子的项，固定第一处边位置为根，其余相对位置 \(x_2,\ldots,x_j\) 的绝对系数由
\[
         C_a\prod_{i=1}^j h_3(x_i-x_{i+1}),\qquad
           h_k(x)=(1+\operatorname{dist}(x,0))^{-k},
           \qquad x_1=x_{j+1}=0
\]
控制。因为 \(U_j\) 仅使用本边和两个端点，\(H\) 的核有三阶衰减。任一位置作根同样成立。由 [SQUARE (3)](../pressure-ghost68/SQUARE.md) 绝对系数之和一致有界。逐边 Haar 项满足同一性质。特别 \(J_2(X)=\langle X,\mathsf B X\rangle\) 可取 \(\|\mathsf B\|\le C_a\)，\(\mathsf B\) 自伴并与全部扭转平移对易。

以下对固定次数多项式只须证明二次矩。具体地将标量多项式作 Gaussian 正规次分解，\(j\) 次对称系数 \(D\) 给二次矩 \(j!\|D\|_{\rm HS}^2\)，梯度二次矩为它的 \(j\) 倍。这由展开 \(\exp(\langle h,\xi\rangle-|h|^2/2)\) 及两份生成函数的平均直接得到。固定偶阶矩用 Wick 配对，每份缩并的绝对值至多所有系数的 Hilbert–Schmidt 范数之积。可依次合并两个顶点并收缩所有共边，每次用两份矩阵 Hilbert–Schmidt 范数之积上控乘积范数。正规次之间无自连。再取有限和，即得维数无关的固定 \(p\) 次矩界。对向量的各分量平方用 \(L^{p/2}\) 三角不等式即可。特别有
\[
     \operatorname{Var} D\le E|\nabla_\xi D|^2
                \le k\,\operatorname{Var}D
\]
对实多项式次数至多 \(k\) 成立。

## 2　两个三次式都没有一次正规项

两个三次式各自不变，其 \(\xi\) 坐标 Laplace 是高模上的不变线性式，必为零。因此只有三次正规项。对 \(J_3(Z)\) 固定全部相对位置和局部指标，三阶张量是各根 \(x\) 的三根 \(R\) 行张量积之和。未对称化的平方和对根 \(x,x'\) 产生三个 \(K\)，每个上端 \(C_a h_2(x-x')\)，因为相对位置相同。允许在跨缝处给颜色施正交变换。于是这份平方和至多 \(C_a N\sum_x h_6(x)\le C'_a N\)。按第 1 节的绝对系数对各张量用三角不等式，再对称化，仍为 \(O_a(N)\) 的平方和。

令 \(\mathsf C=R^*\mathsf B R\)。逐动量有 \(\|\mathsf C(p)\|\le C_a\kappa_p^{-2}\)，故
\[
      \|\mathsf C\|_{\rm HS}^2\le C_a N\ell,\qquad
      E|\mathsf C v(\xi)|^2\le C_a\|\mathsf C\|_{\rm HS}^2.
\]
第二式来自 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md) 的输出方差 \(Evv^*\preceq CI\)，对 [共轭组排序](../spatial-third69/ORDER.md) 仍成立。\(\mathsf C v\) 是纯二次正规项，系数平方和为其二次矩的一半。故 \(\partial_Y J_2(Z)=2\langle \xi,\mathsf C v\rangle\) 的三阶系数平方和至多 \(C_a N\ell\)。此步只保留一份四维对数，若对 \(R\) 单独用最大算子范数会失掉所需的趋零。第 1 节的正规次估计给出 (G7) 第一行。

## 3　纯 \(Z\) 四次项

在 \(J_4\) 末迹以外，第 1 节给
\[
             |J_{4,<4}'(Z)[d]|\le C_a\|Z\|_6^3\|d\|_2 .
\]
这是对绝对系数的非负权重用六、六、六、二次 Hölder，各单位置的边缘总量一致有界。取 \(d=R h,\ |h|=1\)，右端二次矩开根至多 \(C_a m\sqrt N\)，由逐坐标六次矩。余迹 \(\operatorname{Tr} M_1^4=\operatorname{Tr} M^4,\ M=L_1(Z)\) 的微分满足
\[
        |\partial_{\xi,h}\operatorname{Tr} M^4|
              \le 4\|M\|\|M^2\|_{\rm HS}\|L_1(R h)\|_{\rm HS}
              \le C_a m \|M\|\|M^2\|_{\rm HS}.
\]
由 [LINEAR (G2)](LINEAR.md) 和 [SQUARE (1)](../pressure-ghost68/SQUARE.md) 得 \(C_a m\sqrt N\,\ell\) 的梯度二次矩开根上端。这里将循环微分中的 \(M^3\) 取出一份算子范数，留下原次序相乘的 \(M^2\)。

## 4　含 \(Y\) 的四次项

对 \(J_2(Y)=\langle v,\mathsf C v\rangle\)，梯度为 \(2A^* \mathsf C v\)，其中 \(A=Dv(\xi)\) 是速度的导数。由 [OUTPUT (4)](../spatial-pressure68/OUTPUT.md)，\(\big\|\,\|A\|\,\big\|_{L^4_\gamma}\le C_a m\)，第 2 节给
\(\|\mathsf C v\|_{L^4_\gamma}\le C_a\sqrt{N\ell}\)。故梯度二次矩开根至多 \(C_a m\sqrt{N\ell}\)。

令 \(g(Z)=\nabla_X J_3(Z)\) 为物理边上的二次式。则
\[
     \nabla_\xi(\partial_YJ_3(Z))
       =R^*(\nabla_X^2 J_3(Z))Y+A^*R^*g(Z).
\]
第一项在 \(R^*\) 之前每个坐标的二次矩一致有界，由第 1 节固定外部位置的系数和、\(Z,Y\) 的逐点四次矩即得。整个第一项至多 \(C_a m\sqrt N\) 的二次矩开根。

对第二项，\(E g(Z)\) 为不变边数组，故 \(R^* E g(Z)=0\)。余下纯二次式协方差的逐动量算子范数至多 \(C_a\ell\)。证明时对固定输出 \(p\)，按 \(q+r=p\) 展开，系数至多 \(C_a/\sqrt N\)，因为第 1 节给固定根的核绝对可和。去掉均值后仅两个交叉配对。因此该块协方差迹至多
\[
        \frac{C_a}{N}
             \sum_{q+r=p}\kappa_q^{-2}\kappa_r^{-2}
                           \le C'_a\ell
\]
由 Cauchy 和两份 \(\sum\kappa^{-4}\) 得出。扭转相容性保证频率条件，\(q,r\) 都非零。协方差在不同动量间无混合。故
\[
      E\|R^*g(Z)\|_2^2
              \le C_a\ell\operatorname{Tr}(R R^*)\le C'_a N\ell.
\]
用固定次四矩和 \(A\) 的算子四矩给第二项的二次矩开根至多 \(C_a m\sqrt{N\ell}\)。合并第 3、4 节并用第 1 节的正规次矩即证 (G7)。
