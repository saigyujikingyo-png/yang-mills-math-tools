# 一只真实短圆上的信息差

这是 [TABLE](TABLE.md) 的单圆补充。它扣掉沿圆细分产生的条件互信息，只用有限个切片的联合分布。原圆长 \(s\)，取 \(m\ge2\) 张相邻间隔为 \(b_1,\ldots,b_m\) 的不同原片 \(X_1,\ldots,X_m\)，\(b_j>0,\ \sum b_j=s\)，按循环次序，\(X_{m+1}=X_1\)。记总相关量
\[
     {\rm TC}(X_1,\ldots,X_m)
          =D_{\rm KL}\!\left(P_{X_1,\ldots,X_m}\,\middle\Vert\,
                                    \prod_j P_{X_j}\right)
\]
和可观测差
\[
         {\cal C}(\mathbf b)=
                 \sum_{j=1}^m I(X_j:X_{j+1})-{\rm TC}(X_1,\ldots,X_m).
\]
两张片时同一对按两个方向计，\({\cal C}=I(X_1:X_2)\)。特别三张片时，
\({\cal C}=I(X_1:X_2)-I(X_1:X_2\mid X_3)\)。

## 1　每次细分只会减小上端

沿用 [DROP (A36)–(A37)](../../2026-12-12/physical-audit84/DROP.md) 的 \(h_t\)，有
\[
 \boxed{\quad
         S(s)\le {\cal C}(\mathbf b)
           = S(s)+\sum_j(h_{s-b_j}-S(s))
           \le S(s)+\sum_j(S(s-b_j)-S(s)).
              \quad}                                              \tag{I1}
\]
各原片联合密度为 \(e^{-S(s)}\prod_j K_{b_j}(X_j,X_{j+1})\)，故
\({\rm TC}=\sum_j h_{b_j}-S(s)\)。代入两片互信息即得。将间隔 \(b+c\) 分成两段 \(b,c\)，右边的观测上端减少量恰为
\[
           h_{s-b-c}-h_{s-b}-h_{s-c}+S(s)
                   = I(X_0:X_{s-b-c}\mid X_{s-b})\ge0.           \tag{I2}
\]
时间原点在此式中移到该段的末端。此单调性来自真正圆上的转移恒等式，不能直接把它当作任意有限表的 Shannon 不等式。

特别，对径两片逐段细分得到一列非增的上端，均不低于 \(S(s)\)。若所有间隔 \(\le u<s\)，由真谱凸性还有
\[
                  {\cal C}\le S(s)-s S'(s-u).
\]
等分细化至任意小物理间隔的极限上端因而不超过热 Shannon 熵 \(S(s)-s S'(s)\)。未把该端点与 \(S(s)\) 认同，也未假设分箱本身保留 (I2) 的精确符号。

## 2　有限分箱及体积归一

所有间隔固定且可对齐。按 [TABLE §2](TABLE.md) 同时取 \(m\) 条粗带，记为 \(C_j\)，及其有限编号 \(U_j\)。令 \({\cal C}_B\) 是上式直接以 \(U_j\) 代 \(X_j\) 的有限表值。设空间体积 \(V\)，\(\tau=\min_j b_j>0\)，对应的共同网格为 \(4/d_{v_0}\)，则有
\[
        |{\cal C}_B-{\cal C}(\mathbf b)|
        \le C_{\tau,v_0}m V\left[
            E_\ell+\rho_\ell+\kappa b_{\ell+1}d_\ell^4\rho_\ell\xi
                           \right].                               \tag{I3}
\]
\(C_{\tau,v_0}\) 可对固定 \(s\) 取。特别是 (I1) 的上端与 (I2) 扣除的正量可以只用短圆的固定层读数，在每物理体积意义下任意逼近。

证明。令 \(Z_j=(X_j,C_j)\)。两片信息直接用 (T3)。对总相关量，先读全部 \(C_j\)，再按顺序读 \(X_j\)。有
\[
   {\rm TC}(Z)-{\rm TC}(C)
          =\sum_j I(X_j:X_{<j},C_{\ne j}\mid C_j)
                          \le C m V E_\ell.
\]
这里 [PLANES (P2)](PLANES.md) 的远端允许任意多张有共同正间隔的原片。反方向，把各 \(Z_j\) 都提升到包含全部读取锥的原路径段，半宽 \(v=O(\rho_\ell)\)。给路径段后这些局部核彼此独立。路径段联合密度除以各自边缘乘积，只留下全部间隙及长补弧。因此
\[
 \begin{split}
     0\le{\rm TC}(Z)-{\rm TC}(X)
       &\le \sum_j (h_{b_j-2v}-h_{b_j})-m(h_{s-2v}-S(s))\\
       &\le C_{\tau,v_0}m V v .
 \end{split}
\]
末行用 (A36) 与离散凸性。最后按 (T2) 的联合箱内对数振幅，所有粗带作箱内独立 Haar 提升时总相关量损失至多 \(C m V\kappa b_{\ell+1}d_\ell^4\rho_\ell\xi\)。合并得 (I3)。

## 3　对应的普通热压判据

把 \({\cal C}_B\) 加 (I3) 右端作为上端，代入 [TABLE (T11)–(T12)](TABLE.md)，即可用一只矩形检验相同的共同正隙和无限空间压强条件。若希望对真短迹作任意紧的上逼近，则 [TABLE (T4)](TABLE.md) 还用一只较长的矩形。单圆 (I3) 的优点是没有长圆上插入权乘积的稀有事件，代价是可能保留 (I1) 的非负余项。

