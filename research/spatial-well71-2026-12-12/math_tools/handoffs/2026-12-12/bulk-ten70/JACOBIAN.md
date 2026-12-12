# 两项约束下的规范微分和完整体积

使用 [AXIAL (956)](AXIAL.md) 的固定交换图，\(b_i\in\mathfrak h,\ l_i|b_i|\le d_a\)。以下是确定性结论，不要求 \(m^2 f_b\) 小。给定 \(C_*<\infty\)，取
\[
 \begin{gathered}
   y\in E,\qquad \|y\|_8\le C_* N^{1/8}\tau,\qquad
       m\|\mathbf1_{0<\kappa<B/m}y\|_\infty\le\delta_m,\qquad
       \delta_m\longrightarrow0 .
 \end{gathered}                                                    \tag{974}
\]
常数 \(C_{a,K}\) 允许依 \(C_*\)。\(B\) 可以是足够大的固定数，或者随 \(m\) 增大。这里**不要求**轴和有界或 \(\|y\|_4\) 小。Hölder 给
\[
                 \|y\|_4\le C_{A,K},\qquad
      \|y\|_\infty\le\|y\|_8\le C_{A,K}m^{-1/2}.
\]
使用的矩阵为 [GAUGE (17)](../variance62/GAUGE.md) 和 [CENTRE §2](../pressure-ghost68/CENTRE.md) 的
\[
 M_b=[\,\mathcal A_{e^ye^b}|_W,\ J_y|_E,\ J_y|_{E_0}\,],\quad
 \widetilde M_b=[\,\mathcal A_{e^ye^b}|_W,\ J_y|_E,\
                       \operatorname{Ad}(e^y)J_b|_{E_0}\,],
 \qquad E_0=\mathfrak h^4 .
\]
其中 \((\mathcal A_U q)_e=q_x-\operatorname{Ad}U_e\,q_w\)，\(e=(x,w),\ w=x+\hat i\)。常值列按数组正交坐标度量。

## 1　一个可在环境矩阵上复用的自伴估计

令 \(V\) 为有限维实内积空间，顶点按四个固定的可交换正交矩阵 \(S_i\) 扭转。正向平移记为 \(T_i\)，令
\(d=(I-T_i)_i,\ \Lambda_V=(d^*d)^{1/2}\)，逆仅在去掉共同不变常值后的正交补上使用，其余延零。边上给斜对称算子 \(A_e\in\mathfrak{so}(V)\)，按 \(S_i A_e S_i^{-1}\) 扭转，满足逐点
\[
       \sum_i(A_i(x)-A_i(x-\hat i))=0.
\]
以该算子表的扭转颜色频率定义 \(A_{<}=\mathbf1_{\kappa<B/m}A\)，**包括**常值。设
\[
   (\mathcal T_A q)_e=A_e(q_x+q_w)/2,\qquad
         P_A=\Lambda_V^{-1}d^*\mathcal T_A\Lambda_V^{-1}.
\]
则
\[
        P_A=P_A^*,\qquad
        \|P_A\|\le C_{S,A_{\rm asp}}\left(
             m\|A_{<}\|_\infty+\sqrt{m/B}\,\|A\|_8\right).            \tag{975}
\]
下标 \(A_{\rm asp}\) 指长宽比上端，常数也依非零扭转频率与零的最小间隔。

自伴性可逐边核对。对任意顶点 \(q,r\)，两份配对之差为
\(\sum_e(\langle q_x,A_e r_x\rangle-\langle q_w,A_e r_w\rangle)\)，
按顶点相消。跨缝处把同一项两端在同一提升中计算，扭转保持内积。取 \(Q=\mathbf1_{\kappa\ge B/(2m)}\) 作用于顶点。按 [FOURIER (9),(15)](../variance62/FOURIER.md)，
\[
    \|\Lambda_V^{-1}\|_{2\to4}\le C_S,\qquad
    \|\Lambda_V^{-1}Q\|_{2\to 8/3}
        \le \|\Lambda_V^{-1}Q\|_{2\to2}^{1/2}
             \|\Lambda_V^{-1}Q\|_{2\to4}^{1/2}
        \le C_S\sqrt{m/B}.
\]
第一项只需把普通带质量的格 Sobolev 用于模长，质量项由去常值的下端支付，固定长宽比的常数吸收入 \(C_S\)。由 \(\|d\Lambda_V^{-1}\|=1\) 和 Hölder 得 \(P_A Q\) 的上端，亦得 \(Q P_A\) 的同一上端。余下两侧低频的块只读 \(A_{<}\)。确实在复联合颜色中，作用于频率 \(q\) 到 \(p\) 只用 \(p-q\) 的系数，且
\(\kappa(p-q)\le\kappa(p)+\kappa(q)\)。这对固定端点移位仍成立。由 \(\|\Lambda_V^{-1}\|\le C_S m\) 得其上端，完成 (975)。

## 2　规范方阵

记 \(\Lambda=\Lambda_{\mathfrak g}\)，取
\[
 \begin{split}
   U_b(y)&=J_y^{-1}\mathcal A_{e^ye^b}|_W-G_b,\qquad
   L(y)=\Lambda H_b U_b(y)\Lambda^{-1},\\
   (U_{0,1}(y)q)_e&=-\tfrac12[y_e,q_x+q_w].
 \end{split}
\]
由 \(J_y^{-1}=I-\operatorname{ad}y/2+O(|y|^2)\) 逐边展开，\(U_b(0)=0\)，\(U_b(y)-U_{0,1}(y)\) 的端点系数至多 \(C(|y_e|^2+|b_i||y_e|)\)。因此
\[
 \begin{split}
  L(y)&=\Lambda(G_0^*G_b)^{-1}\Lambda\,
          \Lambda^{-1}G_0^*U_{0,1}(y)\Lambda^{-1}+\mathcal R,\\
  \|\mathcal R\|&\le C_a(\|y\|_8^2+|b|\,\|y\|_4)\le C_{a,K}/m,\\
  \|L(y)\|&\le C_a\left(\delta_m+C_*N^{1/8}\tau\sqrt{m/B}\right)
                              +C_{a,K}/m .                          \tag{976}
 \end{split}
\]
第一因子统一有界，见 [AXIAL §2](AXIAL.md)。余项使用 \(\|\Lambda H_b\|\le C_a,\ \|\Lambda^{-1}\|_{2\to4}\le C_a\)。自伴的是第二因子。对其使用 (975)，\(A_e=-\operatorname{ad}y_e\) 按扭转等变，且 \(G_0^* y=0\) 和 \(\pi_0 y=0\) 分别保证散度消去和系数无常值。低频投影与该固定等变线性映射可交换。第一因子不必自伴。取 \(B\) 足够大，(976) 右端小于 \(1/2\)。

为看清逆的界，将两方阵首列右乘 \(\Lambda^{-1}\)，其余列不变。对 \(M_b\) 先将输出乘 \(J_y^{-1}\)，方程变成
\[
               (G_b+U_b)\Lambda^{-1}q+v=f,\qquad v\in E\oplus E_0.
\]
用 \(\Lambda H_b\) 求得 \(q=(I+L)^{-1}\Lambda H_b f\)。由 \(\|G_b\Lambda^{-1}\|\le C_a\) 和
\(\|U_b\Lambda^{-1}\|\le C_a\|y\|_4\le C_{a,K}\) 再求 \(v\)。因此归一方阵及其逆范数至多 \(C_{a,K}\)。真实末列与简化末列只差 \(4\dim\mathfrak h\) 列，每个单位常值表的逐点长度为 \(N^{-1/2}\)。差的 Hilbert–Schmidt 范数至多 \(C_a(N^{-1/2}\|y\|_2+|b|)\le C_{a,K}/m\)。于是两份归一方阵及其逆都统一有界，由固定秩展开得
\[
           \left|\frac{|\det\widetilde M_b(y)|}{|\det M_b(y)|}-1\right|
                                  \le C_{a,K}/m.                    \tag{977}
\]
这在整个域上一致，故对任何非负被积权也同样成立。

## 3　规范对数体积及其余项

行消元及首列求逆给
\[
 \begin{split}
    j_b(y)&=\log|\det M_b(y)|-\log|\det M_b(0)|
       =\sum_e\log|\det J_{y_e}|+\log\det(I+L(y)),\\
    j_b(0)&=0,\quad j_b'(0)|_E=0,\qquad
      |j_b''(y)[v,w]|\le C_{a,K}\|v\|_2\|w\|_2\quad(v,w\in E).
 \end{split}                                                        \tag{978}
\]
由 (976) 对数在恒等附近连续取实值，线性项由平移不变性消去。按 [VOLUME §3](../variance62/VOLUME.md)，\(U_b\) 的端点系数一、二阶导数分别由 \(C|v_e|,C|v_e||w_e|\) 控制。又 \(\Lambda^{-1}\) 每行二范数有固定上端，故 \(L'[v]\) 的 Hilbert–Schmidt 范数至多 \(C_a\|v\|_2\)，\(L''[v,w]\) 的核范数至多 \(C_a\|v\|_2\|w\|_2\)，后者逐边按固定秩相加。代入对数微分即得。特别在 \(\kappa\ge B/m\) 的 \(v\) 上，\(\tau^2 |j_b''[v,v]|\le C_{a,K}K_+^2 B^{-2}\|\Lambda v\|_2^2\)，这里 \(\Lambda\) 按边分量取普通格差的正根。

由 (976) 可沿用 [GHOST (8)–(10)](../pressure-ghost68/GHOST.md) 的确定性迹展开。另有一个在真实覆盖中可实现的加强，令 \(J_{b,j}(y)\) 为 \(j_b\) 在零点的 \(j\) 次齐次项，则
\[
 \left|j_b(y)-\sum_{j=2}^4 J_{b,j}(y)\right|
       \le C_a\ell\,\|y\|_4^4\left(\|L(y)\|+\|y\|_\infty\right).      \tag{979}
\]
证明先看单个端点的线性算子 \(D_q T_i\Lambda^{-1}\)，\(D_q\) 是逐点乘矩阵系数 \(q_x\)，移位 \(T_i\) 也可为恒等。设 \(K\) 为 \(\Lambda^{-2}\) 延零后的核。由平移等变性或有限 Fourier 等式，\(\sum_z\|K(x,z)\|_{\rm HS}^2\le C_a\ell\)，因为 \(N^{-1}\sum_{p\ne0}\kappa^{-4}=O_a(\ell)\)。对各列同样成立。由四次 Schatten 范数的定义，
\[
       \|D_q T_i\Lambda^{-1}\|_{\mathfrak S_4}^4
              \le \sum_{x,z}|q_x|^2 |q_z|^2\|K(x,z)\|_{\rm HS}^2
              \le C_a\ell\sum_x|q_x|^4 .
\]
最后用两数乘积不超过平方均值。乘有界左因子并对有限个端点和方向求和，得 \(\|L\|_{\mathfrak S_4}\le C_a\ell^{1/4}\|y\|_4\)，以一次齐次项 \(L_1\) 替代也成立，\(L-L_1\) 多出 \(C\|y\|_\infty\)。五次起的对数迹总和由 \(\|L\|\le1/2\) 及 Schatten Hölder 至多 \(C\|L\|\|L\|_{\mathfrak S_4}^4\)。四次迹中把 \(L\) 换成 \(L_1\) 的误差至多 \(C_a\ell\|y\|_\infty\|y\|_4^4\)。

一至三次迹中消去相似因子后，固定一个边位置，其余边位置的系数绝对和有统一上端。确实 (960) 在各因子间给 \(h(x)=(1+|x|)^{-3}\)，长度二的闭链用 \(\|h\|_2^2\)，长度三用 \(\|h\|_{3/2}^3\) 和卷积 Young，两者在四维一致。逐边固定邻移只改变常数。局部系数按比例 \(t y\) 作四阶 Taylor 后，余项由 \(C(\sum_{\nu\le3}|y_{e_\nu}|)^5\) 控制。保留一份 \(\|y\|_\infty\) 后对各位置的四次幂求和，得 \(C_a\|y\|_\infty\|y\|_4^4\)。逐边 Haar 项同理。这证明 (979)。

如只取固定 \(B\)，(979) 右端未必趋零。可保持原 \(B\) 作低高积分的分割，**另**加入
\[
      m\|\mathbf1_{0<\kappa<B'/m}y\|_\infty<m^{-1/24},
                    \qquad B'=m^{1/12}.                           \tag{980}
\]
[覆盖 (967)](COVER.md) 和 (961) 给左端 \(O_{a,K}(m^{-1/12}\sqrt\ell)=o(m^{-1/24})\)。因此该凸限制不改变所证原概率漏失，且按 \(B'\) 重用 (976) 得 \(\|L(y)\|\le C_{a,K}m^{-1/24}\)。连同 (977)、(979) 有一致的
\[
       \boxed{\quad
       \log|\det\widetilde M_b(y)|
           =\log|\det M_b(0)|+\sum_{j=2}^4 J_{b,j}(y)
                   +O_{a,K}(m^{-1/24}\ell).\quad}                  \tag{981}
\]
这是关于真行列式的逐场结论，四次迹仍保留在内，未以一次修正代替高模积分。
