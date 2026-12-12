# 变换后二次修正的全部非恒定部分

使用 [OUTPUT](OUTPUT.md) 的三次式和速度。以下所有期望均在完整标准 Gaussian 下取，不含截断权。设
\[
   Q=U+\nabla P\cdot v-\tfrac12|v|^2
                          -\tfrac12\operatorname{Tr}(A^2),
             \qquad A=Dv .
\]
需要的是
\[
     EQ=EU+\tfrac12 EP^2,\qquad E|\nabla Q|^2\le CN .               \tag{5}
\]
第二式只对合成后的修正要求。单独的四次作用在 Wick 二次项上可以损失对数。

## 1　标量和任意外方向

以 \(\delta v=\xi\cdot v-\operatorname{div}v=P\) 表 Gaussian 散度。分部积分给
\(E\nabla P\cdot v=EP^2\) 和
\[
 E(\delta v)^2=E(|v|^2+\operatorname{Tr}(A^2)).
\]
第二式也可用 \(\nabla_i(\delta v)=v_i+\delta(\partial_i v)\) 后再分部一次。故 (5) 第一式成立。

令 \(h\in E\) 是任意实确定向量，\(v_h=Dv(\xi)h\) 是线性向量场，\(\operatorname{div}v_h=0\)。写
\[
   P_h=\partial_h P,\qquad
   \delta v_h=\xi\cdot v_h=P_h-h\cdot v .
\]
这两个二次式均中心化，因 \(Ev=0\)。对 \(E Q(\xi+t h)\) 取 \(t^2\) 的系数。含 \(v(h)\) 或 \(\nabla P(h)\) 乘完整高斯下另一个二次式的项为零。由此有精确关系
\[
\begin{split}
  [t^2] E Q(\xi+t h)
    &=[t^2]E U(\xi+t h)
              +E[\nabla P_h\cdot v_h]
              -\tfrac12 E[|v_h|^2+\operatorname{Tr}((Dv_h)^2)]\\
    &=[t^2]E U(\xi+t h)
              +\tfrac12 E P_h^2-\tfrac12 E(h\cdot v)^2\\
    &=\mathfrak W_b(Rh)-\tfrac12 E(h\cdot v)^2,                     \tag{6}\\
 \mathfrak W_b(B)&=J_{b,2}(B)-\tfrac12 E\partial_B^2 V_{b,4}(Z)
                              +\tfrac12\operatorname{Var}(\partial_B V_{b,3}(Z)).
\end{split}
\]
第二等号用 \(E[P_h\delta v_h-(\delta v_h)^2/2]\) 配方。\(Dv_h\) 是线性场的常导数，迹中的矩阵平方一般不是转置乘原矩阵。末行外微分对物理边数组取。

## 2　Wick 二次项

[空间核估计](../pressure-ghost68/WARD.md)由[常值变分消去](../current-audit67/MASS.md)给出 \(\mathfrak W_b\) 在动量 \(p\ne0\) 上的算子范数至多 \(C(\kappa_p+m^{-1})\)。因此 (6) 对应的实对称算子 \(D_2\) 逐动量满足
\[
      \|D_2(p)\|\le C(\kappa_p^{-1}+1),\qquad
             \|D_2\|_{\rm HS}^2\le CN .                            \tag{7}
\]
确实 \(\|R(p)\|\le C/\kappa_p\)，第二个平方由 (3) 的左方差界控制。两项均与扭转平移对易。按 Gaussian 正规次展开，(6) 的系数恰是 Wick 二次部分的系数。对任意正规次，给输入增加 \(t h\) 后再取均值，就将每一个输入换成 \(t h\)，由展开 \(\exp(\langle z,\xi\rangle-|z|^2/2)\) 即证。故二次部分为 \(\xi^*D_2\xi-\operatorname{Tr}D_2\)，其梯度二次矩为 \(4\|D_2\|_{\rm HS}^2\)。

若改用 \(v=\nabla P/3\)，(6) 仍成立，但最后一项只有一般的 \(C\kappa_p^{-2}\) 估计，平方求和会损失对数。消去只解决 \(\mathfrak W_b\)，并没有把速度本身的代价删去。

## 3　Wick 四次项

四次部分只有三项。实四阶系数的完全对称化是 Hilbert–Schmidt 正交投影，故可先用不对称的系数估计。

1. \(-V_{b,4}(Z)\) 是固定平移跨度的各面四次项之和。其系数平方和由两个这样的顶点间的四份 \(K_b=RR^*\) 交叉收缩控制。每个系数有界，故至多
\(CN\sum_{x\in\mathbb Z^4}(1+|x|)^{-8}\)。
2. 写 \(B_v,B_P:E^{\otimes 2}\to E\) 分别为 \(v\) 与 \(\nabla P\) 的二次系数，对两个输入对称。它们均无迹。于是
\[
  2B_v B_v^*=Evv^*\preceq CI,\qquad
  2\|B_P\|_{\rm HS}^2=E\|\nabla P\|^2\le CN.
\]
\(\nabla P\cdot v\) 的系数为 \(B_v^*B_P\)，其 Hilbert–Schmidt 平方和至多 \(CN\)。
3. \(|v|^2\) 同理用 \(B_v^* B_v\) 和 \(E|v|^2\le CN\)。

四次正规次梯度平方期望等于对称系数平方和的 \(4\cdot4!\) 倍。由 (7) 和奇次项为零得到 (5)。以上估计保留所有颜色及边的交叉。
