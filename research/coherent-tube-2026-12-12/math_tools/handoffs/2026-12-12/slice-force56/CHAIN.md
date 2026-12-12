# 逐层联合散度、四倍费用及三片慢读数

接 [CENTER](CENTER.md) 和 [NECESSITY](../seam-order/NECESSITY.md)。在一张实际热圆上用原来的**嵌套**双切口 \(X_0,\ldots,X_n\)。每步两端各向外一层，所有不同 \(X_j\) 的原空间边互不相交，只有 \(X_j,X_{j+1}\) 有共同电面。记
\[
 f_j(v)=E[U(v)\mid X_j],\quad A_j=f_j^*f_j,\quad
 d_j=f_j-f_{j-1},\qquad L_j=d_j^*d_j=A_{j-1}-A_j .
\]
星号组成的积都按真实概率二范数取 Gram 矩阵。对 \(i<j\) 有 \(f_i^*f_j=A_j\)，故 \(d_j\) 两两正交。用 \(D_j=\beta^{-1/2}\nabla_{X_j}\) 作为角导数，不再用它表示标量预测损失。下文不要求内外臂等长。

## 1　联合散度对所有其他切口正交

对只读 \(X_j\) 的切向量场 \(V_j\)，取完整场联合律下的伴随
\[
        J_j V_j=-\beta^{-1/2}\operatorname{div}_{X_j}V_j+
                   \sqrt\beta\,\langle\nabla_{X_j}S,V_j\rangle .
\]
它是完整场上的函数。给定全部非 \(X_j\) 链接，其均值为零。因此
\[
    f_k^* J_j V_j=
       \begin{cases}(D_j f_j)^*V_j,&k=j,\\0,&k\ne j.\end{cases}       \tag{25}
\]
使用真实 \(X_j\) 边缘的联络伴随，记
\[
 \begin{split}
 B_j&=(18+2/\beta)I+\beta^{-1}\nabla^*\nabla,\\
 B_j'&=(4+2/\beta)I+\nabla^2 M_{\rm sp}(X_j)+\beta^{-1}\nabla^*\nabla,\\
 B_j^\circ&=2I+J_j^*J_j .
 \end{split}
\]
所有 \(J_j^*\) 从完整场回到只读 \(X_j\) 的向量场。积分分部和交换协变导数给
\[
 \|J_jV\|_2^2=\frac1\beta E\left[
    \sum_{\alpha,\gamma}
       \overline{\nabla_\alpha V_\gamma}\nabla_\gamma V_\alpha
         +2|V|^2\right]+E\langle V,\nabla_{X_j}^2 S\,V\rangle .       \tag{26}
\]
这里 \(2I\) 是乘积单位三球的 Ricci，指标在正交框架中求和。可在一点用法坐标展开 \(D_jJ_jV\)，二次导数换序的收缩给 Ricci 项，一次漂移项和二次导数合成真实加权分部积分。中心片磁 Hessian 逐面上端 \(4\) 乘四个本面分量的平方和，每边有四个空间面。每侧电面 Hessian 在 \(X_j\) 上至多为一。因而
\[
                J_j^*J_j\preceq B_j,\qquad
                2I\preceq B_j^\circ\preceq B'_j .                  \tag{27}
\]
\(B'_j\) 的 \(4\) 含两个真实单侧电面以及下一节两个跨时配对的预算。它的正下端来自 (26)，没有假定磁 Hessian 逐点非负。闭形式可从光滑场出发闭包，\(J_j\) 可闭，因为完整场光滑函数在其伴随域中稠密。

对 \(T=B_j,B'_j,B_j^\circ\) 记 \(R_j(T)=(D_j f_j)^*T^{-1}(D_j f_j)\)。也可先用
\[
  v^*R_j(T)v=\sup_{V}\{2\operatorname{Re}\langle D_j f_j(v),V\rangle
                                        -\langle V,TV\rangle\}
\]
定义。由 (25)、(27)，\(R_j(B_j)\preceq A_j-A_j A_{j-1}^{\dagger}A_j\)。确实将 \(f_j\) 减去在 \(f_{j-1}\) 列空间中的正交投影，再对 \(J_j V\) 用 Cauchy。若该中心确实等长，用两个反射副本之和代替 \(f_{j-1}\)，其 Gram 为 \(2(A_{j-1}+A_j)\)，与 \(f_j\) 交叉为 \(2A_j\)，故还有
\[
            R_j(B_j)\preceq A_j-2A_j(A_{j-1}+A_j)^\dagger A_j.
\]
这也核对了单步标量 \(A(S-A)/(S+A)\) 及矩阵次序。

## 2　全段只需支付四分之一的预测损失

对不同 \(j,k\)，联合散度的内积由再次分部积分给出
\[
        \langle J_j V_j,J_k V_k\rangle
                  = E\langle V_j,\nabla_{X_j}\nabla_{X_k}S\, V_k\rangle .
\]
\(V_j\) 不读 \(X_k\)，故没有混合导数项。只有相邻时间层可能非零，混合电面 Hessian 是负的等距搬运后作切向投影，算子范数至多一。因此
\[
    \Big\|\sum_{1\le j<n}(-1)^j J_j V_j\Big\|_2^2
              \le \sum_{1\le j<n}\langle V_j,B_j^\circ V_j\rangle .  \tag{28}
\]
这里每个内层最多参与两项配对。

把 (28) 左侧的和与 \(\sum_{j=1}^n(-1)^j d_j\) 配对。每个 \(J_j V_j\) 在 \(d_j,d_{j+1}\) 中恰得两份相同的 \(\langle D_j f_j,V_j\rangle\)。另一向量的平方范数为全部 \(L_j\) 之和。因此在**每一张有限热圆**上
\[
 \boxed{\qquad
           4\sum_{1\le j<n}R_j(B'_j)
             \preceq4\sum_{1\le j<n}R_j(B_j^\circ)
             \preceq A_0-A_n .
       \qquad}                                                     \tag{29}
\]
取任意标量源方向，对 (28) 中的 \(V_j\) 取上确界即可。没有对预测损失另作小量展开。端点 \(j=n\) 不在左侧，因为没有第 \(n+1\) 个增量。适用于任意连续子段并保留其两个端点增量。

另有保留时间信息的版本。记 \(R_j=R_j(B_j^\circ)\)。取任意系数 \(c_j\)，置 \(R_0c_0=R_nc_n=0\)。将 \(\sum(-1)^jJ_j(B_j^\circ)^{-1}D_j f_j c_j\) 正交投影到全部 \(d_j\) 的列空间，有
\[
 \sum_{j=1}^n (R_j c_j+R_{j-1}c_{j-1})^*
        L_j^\dagger(R_j c_j+R_{j-1}c_{j-1})
           \le\sum_{1\le j<n} c_j^*R_j c_j .                        \tag{30}
\]
每一对向量自动在相应 \(L_j\) 的像内，由 (25) 直接得到。换用 \(B'_j\) 也成立。

## 3　适配原慢源的归一化

限制到 [NECESSITY (8)](../seam-order/NECESSITY.md) 的 \(r\) 维正定源表。令 \(W_n=A_n^{-1/2}\)，反向取
\[
     C_j=(W_j^*A_{j-1}W_j)^{-1/2},\qquad W_{j-1}=W_j C_j .
\]
则 \(W_j^*A_j W_j=I,\ 0<C_j\le I\)。有
\[
 H=\sum_{j=1}^n\|d_j W_{j-1}\|_{\rm HS}^2
     =\sum_{j=1}^n\operatorname{Tr}(I-C_j^2)
             \le \log\det A_0-\log\det A_n=:\mathcal L .
\]
在 (28) 中按列取 \(V_j=(B_j^\circ)^{-1} D_j f_j W_j\)，只保留
\(\mathcal G_\epsilon=\{1\le j<n:C_j\ge(1-\epsilon)I\}\) 的层。与带交替号的 \(d_j W_{j-1}\) 逐列配对并求和，得到
\[
 (2-\epsilon)\sum_{j\in\mathcal G_\epsilon}\operatorname{Tr}(W_j^*R_j W_j)
       \le \sqrt{H}
               \left[\sum_{j\in\mathcal G_\epsilon}
                           \operatorname{Tr}(W_j^*R_j W_j)\right]^{1/2}.
\]
理由是每个保留的层贡献
\(\operatorname{Tr}[(I+C_j)W_j^*R_j W_j]\)，无需任何矩阵对易。故
\[
  \sum_{j\in\mathcal G_\epsilon}\operatorname{Tr}(W_j^*R_j W_j)
       \le\frac{\mathcal L}{(2-\epsilon)^2},\qquad
  \#\{1\le j<n:j\notin\mathcal G_\epsilon\}
       \le\frac{\mathcal L}{-2\log(1-\epsilon)} .                    \tag{31}
\]
例如固定物理长度、有限维源表后取 \(\epsilon=\sqrt a\)，坏层占比趋零。若每一保留层考察 \(K\) 维单位方向的最小最大 \(R_j\) 费用，按层取最小的 \(K\) 个本征方向，该费用至多为迹除以 \(r-K+1\)。故在 NECESSITY 的有界源低窗假设下，每个固定 \(0<\eta<1\) 至少 \(1-\eta\) 的层，可取这类 \(K\) 维真实单位预测，费用不超过
\[
   \frac{a}{\eta}\,\frac{r}{r-K+1}
             \left(\frac{g}{2}+\frac{\log(2M^2/c)}{4A}+o_{A,R}(1)\right).
\]
此处 \(n=A/a\)，先固定 \(A,K\) 与源表，后按原体积与细化的次序应用。系数 \(\frac12\) 来自四倍不等式和反射平方的 \(2g\)。这并未给出非零的反向动力学下界。

## 4　原积分上的三片逆向

给单层 \(f=f_j\) 及 \(L\) 为 [CENTER 第 2 节](CENTER.md) 中冻结所有非 \(X\) 链接后的正算子。令 \(\lambda>0\)，取
\[
             h=\lambda(L+\lambda)^{-1}f,\qquad
             V=\|f-\Pi f\|_2^2\le \|f_j-f_{j-1}\|_2^2 .
\]
\(\Pi\) 投影到冻结变量。\(h\) 恰好只读 \(X,Y,Z\)，后两者已经按真时间键搬入。\(h\) 为正热半群的指数时间平均，因此上确界不增。对任何只读冻结变量的函数 \(U'\)，
\(\langle U',h\rangle=\langle U',f\rangle\)。特别地与实际物理源的配对**完全相同**。谱定理给
\[
    \|f-h\|_2^2\le V,\qquad \|D_X h\|_2^2\le \lambda V/4 .
\]
对 \(Y,Z\) 的普通球面梯度同样按 \(1/\sqrt\beta\) 归一。参数微分给
\[
      (L+\lambda)D_{Y,Z}h
            =-(\nabla_{Y,Z}\nabla_X S)D_Xh .
\]
可逐个固定 \(Y,Z\) 的切向量求导。紧乘积上的椭圆逆有统一 \(1/\lambda\) 的二范数上界，差商恒等式也给同一结果。右侧两个电面混合 Hessian 叠加后的范数至多 \(\sqrt2\)，故
\[
  \boxed{\quad
     \|D_X h\|_2^2+\|D_Y h\|_2^2+\|D_Z h\|_2^2
                           \le\tfrac14(\lambda+2/\lambda)V .
  \quad}                                                           \tag{32}
\]
\(\lambda=\sqrt2\) 给 \(V/\sqrt2\)。等长几何还有 \(V\le D_{\rm pred}/2\)。按内禀球面微分计算 (32)，未把原时间键微分再算一遍。在 \(V=O(a)\) 的多数层，\(h\) 仍是真源的有界非消失三片读数，范数和所有远源相关被保存至消失误差。由于 \(h\) 是真实条件热流的平均，后文若需 \(h\) 的词级显式构造，可在有限格上按乘积球面多项式逼近和规范平均处理。它一般不是只读 \(X\) 的条件预测，(32) 也不是把 (29) 的 \(R_j\) 原样改成无权梯度。
