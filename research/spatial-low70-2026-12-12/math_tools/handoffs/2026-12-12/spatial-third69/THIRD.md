# 原高模的下一项与小比例四维盒

用[第 68 轮的形状约定](../pressure-ghost68/SHAPE.md)。四维普通 Wilson 作用，面权 \(\exp[-\beta(1-\operatorname{ReTr}\rho(U_p)/\dim\rho)]\)，紧连通矩阵群、固定忠实酉表示、各边概率 Haar。写 \(d=\dim G>0\)，\(N=\prod_{i=0}^3 l_i\)，\(\tau=\beta^{-1/2}\)。本页先取四条偶周期 \(m\le l_i\le2m\)，\(m\) 为二幂，\(\beta^{1/4}\le m\le c_0\sqrt\beta\)，群与表示固定后选 \(c_0>0\) 充分小。

## 1　三个有限常数

记 \(c_J\) 为[实际体积四次项 (G12)](../pressure-ghost69/GHOST.md)的密度，\(c_B\) 为[面作用 (11)](FIFTH.md) 中 \(N^{-1}E B_6\) 的极限，\(\sigma_G^2\) 为[涨落 (13)](FLUCTUATIONS.md)中的极限方差。定义
\[
 c_G^{(2)}=c_J+c_B+\sigma_G^2/2,\qquad
 f_\beta^*=3\log j_G+\frac{3d}{2}\log(2\pi/\beta)
                -d I_\infty+\frac{c_G^{(1)}}\beta
                         +\frac{c_G^{(2)}}{\beta^2}.               \tag{14}
\]
这里 \(j_G\) 是度量 Haar 体积的倒数，\(I_\infty\) 是标量 Laplace 符号的平均对数，\(c_G^{(1)}\) 用 [WICK (41)](../variance62/WICK.md)。三个新常数都可按单位体积的 Gaussian 收缩极限定义。不需要在该极限中先给原格指定一个真空。

对每张固定平坦图 \(a\) 和常值低模 \(b\)，[试分布](CONTIGUITY.md)中的高模归一因子满足
\[
 \log\mathcal Z
       =N\big(\tau^2 c_{a,b,l}+\tau^4 c_G^{(2)}\big)+o(1).          \tag{15}
\]
证明时从任意序列中取 \(N\tau^4\to v_0\in[0,\infty)\) 的子列。令
\(P=-V_3(Z)\)，\(U=J_2(Z)-V_4(Z)\)，\(Q=U+\nabla P\cdot v-|v|^2/2-\operatorname{Tr}((Dv)^2)/2\)。
由[第 68 轮 (5)](../spatial-pressure68/WICK.md)，\(B=\tau^2 E Q=N\tau^2 c_{a,b,l}\)。对原 Gaussian 取概率，代入 \(T\xi=\xi+\tau v\) 后的一阶项由 \(P=\xi\cdot v,\ \operatorname{div}v=0\) 恰消。[同频对角块 (7)](ORDER.md) 表明 \(\log\det DT+\tau^2\operatorname{Tr}((Dv)^2)/2=o_P(1)\)。其余项由 (11)–(13) 和 (G12) 给
\[
     \mathcal F-B=\tau^2(Q-EQ)+v_0(c_J+c_B)+o_P(1).
\]
这些等式在原 Gaussian 概率趋一的集合成立，足以确定极限律。用[指数权 (6)](CONTIGUITY.md) 得极限对数增量 \(v_0(c_J+c_B)+v_0\sigma_G^2/2\)。极限式对任意允许的背景序列相同，因此余项一致。特别是这里没有将体积中实际的矩阵迹项换成平方范数。

## 2　常值方向

[首修正 (950)](../bulk-nine69/COVARIANT.md) 给
\[
       N\tau^2|c_{a,b,l}-c_G^{(1)}|
                 \le C_a(m/\beta)\log^3(2m)=o(1).
\]
这一步若只保留旧的 \(O(m^{-2})\) 系数界，会留下可能依赖常值方向的量。把 [DET (929)](../bulk-nine69/DET.md) 代入未积分的 (15)，令 \(f_b\) 为六个低模面弦的合成范数。若 \(\beta N f_b^2\le T\) 对固定 \(T\) 成立，行列式中新误差为 \(o_T(1)\)。在其余部分，
\[
 C_a N\log(2m)(f_b/m^2+f_b^2)
             \le \beta N f_b^2/4+O_a\big(\beta^{-1}\log^2(2m)\big).
\]
故剩余指数仍以 \(e^{-c\beta N f_b^2}\) 支配。

注意 [CENTRE (C5)](../pressure-ghost68/CENTRE.md) 的最后 \(4d\) 列须计实际 Jacobian。每个单位常值列有逐边上端 \(C N^{-1/2}\)，两矩阵的列误差二范数至多 \(C(N^{-1/4}\|y\|_4+|b|)\)。在固定截断球内它趋于零，列归一矩阵的逆一致有界，改变的秩固定，故绝对行列式比为 \(1+o(1)\)。

因此在[原四维形状公式 (C7)](../pressure-ghost68/SHAPE.md) 的证明中，用 (15) 和上述吸收替换该页的高模估计。小固定 \(c_0\) 下，[原格覆盖](../current-audit67/COVER.md)使漏失概率趋零。中央图取 \(b=X/m\)，\(\nu=N/m^4\)，低模积分仍是
\((\beta\nu)^{-n}(\log\beta)^{u_{\mathfrak g}}(C_{\mathfrak s}+o(1))\)，\(n=d-\dim Z(\mathfrak g)\)。固定 \(T\) 的部分再取 \(|X|\) 小，行列式的移位差由[旧估计 (E3)](../current-audit67/DET.md)趋小。固定半径外为 \(o(1)\) 相对量，\(T\) 尾按上一段的指数支配。余图仍由[低模分层 (C3)](../pressure-ghost68/CONSTANT.md)压到相对小量。这给出
\[
 \boxed{\quad F(l):=\log Z^{\rm raw}(l)
     =N f_\beta^*+H_\beta+C_G
       -d(\log\det{}'\Delta_l-N I_\infty)
                            +\tfrac d2\log N+o(1).\quad}            \tag{16}
\]
\(H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_{\mathfrak g}\log\log\beta\)，\(u_{\mathfrak g}\) 数 \(\mathfrak{su}(2)\) 简单理想，\(C_G\) 见 (C7)。只在原配分层面删去相对小量。求首值的上端还使用[第 68 轮 (H2)](../spatial-pressure68/HORIZON.md)的所有图。
