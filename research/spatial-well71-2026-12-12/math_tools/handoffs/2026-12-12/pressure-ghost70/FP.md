# 分离有限低频后全规范微分的逆与体积

在 [第 62 轮 FOURIER](../variance62/FOURIER.md) 的固定扭转图上，四条周期 \(l_i\in[c m,C m]\)，\(0<c<C<\infty\) 固定，\(N=\prod_i l_i\)。设
\[
    \tau=\beta^{-1/2},\qquad m\to\infty,\quad
               0<K_-\le m\tau\le K_+<\infty .
\]
允许 \(K_+\) 任意大但固定。常值背景 \(b\) 按该文的 \(m\max_i|b_i|\le d_a\) 取小，或满足 [ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 的固定形状条件。本页用到 \(b_i=O_a(1/m)\)、\(\|(G_0^*G_b)^{-1}(p)\|\le C_a\kappa_p^{-2}\) 及 \(\|G_b(p)\|\le C_a\kappa_p\)。下标 \(a\) 允许依赖固定图、群、表示和形状范围。

顶点高模空间 \(W\) 仅扣去常值共同中心化子。\(E_0\) 是四组常值边，\(E\) 为无常值且 \(G_0^*y=0\) 的边。对 \(E\) 另作正交分解
\[
      E=E_L\oplus E_H,\qquad 0<\kappa_p<B/m\text{ 归入 } E_L,
                         \quad \kappa_p\ge B/m\text{ 归入 }E_H .
\]
\(B\) 是固定大数，\(E_L\) 维数至多 \(C_a(1+B)^4\)。不要求整个规范微分只作用在高频。以下考虑
\[
   y=l+h,\quad l\in E_L,\quad h\in E_H,\qquad
          \delta=m\|l\|_\infty,\qquad
          \|h\|_8\le M\tau N^{1/8}.                               \tag{F1}
\]
\(M\) 为预先给定的正数。范数一律按未归一计数测度取。

## 1　两端同时保留高频

记 \(G_0=(I-T_i)_i,\ G_b=(I-B_iT_i)_i,\ B_i=e^{\operatorname{ad}b_i}\)，
\(\Lambda=(G_0^*G_0)^{1/2}|_W\)，\(H=(G_0^*G_b)^{-1}G_0^*\)，
\[
 U(y)=J_y^{-1}\mathcal A_{e^y e^b}|_W-G_b,\quad
 L(y)=\Lambda H U(y)\Lambda^{-1},\quad
              F_0=\Lambda^{-1}G_0^*G_b\Lambda^{-1}.
\]
实际前列的规范矩阵归一后为
\[
      \Lambda^{-1}G_0^*J_y^{-1}\mathcal A_{e^y e^b}\Lambda^{-1}
                    =F_0(I+L(y)).
\]
由 [LINEAR (G1)](../pressure-ghost69/LINEAR.md) 的精确指数微分，逐边记 \(D_i=\operatorname{ad}y_i\)，则
\[
       U_i(y)=-\tfrac12D_i(I+B_iT_i)+R_i(y)(I-B_iT_i),
                          \qquad \|R_i(y)\|\le C |y_i|^2 .
\]
后项已含一份 \(G_b\)。因为 \(\|G_b\Lambda^{-1}\|\le C_a\)，其对 \(L\) 的费用至多 \(C_a\|y\|_\infty^2\)。线性项把 \(B_i\) 换成 \(I\) 的费用至多 \(C_a\|y\|_\infty\)，使用 \(\|B_i-I\|=O_a(1/m)\)、\(\|\Lambda^{-1}\|\le C_a m\)。

记剩下的未乘 \(F_0^{-1}\) 的线性矩阵为 \(-S(y)/2\)，
\[
      S(y)=\Lambda^{-1}\sum_i (I-T_i^*)D_i(I+T_i)\Lambda^{-1}.
\]
它在 \(W\) 上自伴。确实 \(D_i^*=-D_i\)，未归一部分减其伴随等于
\(2\sum_i(D_i-T_i^*D_iT_i)=2\operatorname{ad}(G_0^*y)=0\)
逐点成立。跨缝的颜色共轭与括号相容。等价地，算子作用在顶点乘子上时，可以把没有格差的项减去，余项只含 \(y\) 乘顶点一阶差。这一恒等式需要全部 \(y\) 横向。

在顶点 \(W\) 取 \(P_-\) 为 \(0<\kappa<B/(3m)\) 的投影，\(P_+=I-P_-\)。由扭转频率相容性，\(P_- S(h) P_-=0\)，因为两份顶点频率的差有 \(\kappa\) 至多 \(2B/(3m)\)，与 \(h\) 的支撑不交。低模 \(l\) 对整个 \(S\) 的费用至多 \(C_a\delta\)。在其余块，先把 \(P_+\) 放在输入侧。由 [FOURIER (9)](../variance62/FOURIER.md) 和二、四次范数插值，
\[
 \|\Lambda^{-1}P_+\|_{2\to8/3}\le
       \|\Lambda^{-1}P_+\|_{2\to2}^{1/2}
       \|\Lambda^{-1}P_+\|_{2\to4}^{1/2}
                        \le C_a\sqrt{m/B}.
\]
故
\(\|S(h)P_+\|\le C_a\|h\|_8\sqrt{m/B}\le C_a M K_+/\sqrt B\)。
输出侧用自伴性。由于 \(\|F_0^{-1}\|\le C_a\)，合并得
\[
     \boxed{\quad
        \|L(y)\|\le C_a\left(\delta+\frac{M K_+}{\sqrt B}
                            +\|y\|_\infty+\|y\|_\infty^2\right).
           \quad}                                                  \tag{F2}
\]
其中 \(\|y\|_\infty\le \delta/m+C M K_+/\sqrt m\)。先固定 \(M,K_\pm\)，再选 \(B\) 充分大，最后要求 \(\delta\) 固定足够小，\(m\) 充分大。可以取 \(\|L(y)\|\le1/8\)。增加 \(B\) 无需改变前面的 \(C_a\)。若另加整个横向空间内四次范数足够小的扰动，仍有 \(\|L\|\le1/4\)，因为 \(L\) 在逐边小邻域的 \(4\to{\rm op}\) Lipschitz 常数由 \(\|\Lambda^{-1}\|_{2\to4}\) 给出。此时不再要求扰动保持频段。

## 2　完整方阵和二阶导数

用 [GAUGE (17)](../variance62/GAUGE.md) 的真实高模列和简化常值列。首组右乘 \(\Lambda^{-1}\)，逐边左乘 \(J_y^{-1}\)。在正交行坐标 \([G_0\Lambda^{-1},\iota_E,\iota_{E_0}]\) 中，所得矩阵为
\[
             P(y)=\begin{pmatrix}F_0(I+L(y))&0\\ Q_y&I\end{pmatrix}.
\]
\(\|Q_y\|\le C_a(1+\|y\|_4)\)，由 \(\|\Lambda^{-1}\|_{2\to4}\) 和逐边 Hölder 得出。在 (F1) 的域内
\(\|y\|_4\le C(\delta+M K_+)\)。故 \(P,P^{-1}\) 一致有界，常数可依 \(M,K_+\)，独立于最终的 \(B\)。这是全 \(W,E,E_0\) 的方阵，给定 \(l\) 后对高模积分时使用完整换元的密度，不用高频子块的行列式代替它。

简化方阵的相对零点对数为
\[
        j_b(y)=\sum_e\log|\det J_{y_e}|+
                                    \log\det(I+L(y)).
\]
在逐边小球且 \(\|L(y)\|\le1/2\) 时，不论 \(\|y\|_4\) 大小，
\[
 \begin{split}
          \|j_b''(y)\|&\le C_a,\\
          \|j_b''(y)-j_b''(0)\|
                          &\le C_a(\|L(y)\|+\|y\|_\infty).           \tag{F3}
 \end{split}
\]
均在边数组二范数下取。由 [VOLUME (29)](../variance62/VOLUME.md) 的逐行界，\(\|L'(y)[v]\|_{\rm HS}\le C_a\|v\|_2\)，\(\|L''(y)[v,w]\|_{\mathfrak S_1}\le C_a\|v\|_2\|w\|_2\)。两者减零点后都可另乘 \(\|y\|_\infty\)，由局部系数再求一次导数即可。将它们代入
\[
    \operatorname{Tr}\big(D L''[v,w]
                  -D L'[v]D L'[w]\big),\qquad D=(I+L)^{-1},
\]
并用 \(\|D-I\|\le2\|L\|\)，加上逐边 Haar 项的同一界，得到 (F3)。若只知 \(\|L(y)\|\le1/4\) 与 \(\|y\|_\infty\) 小，则整个 \(s y,\ 0\le s\le1\) 的 \(\|L\|\) 仍小于 \(1/2\)，因为 (G1) 的非线性余项至多 \(C_a\|y\|_\infty^2\)。所以在 \(E\) 上有
\[
         \|j_b'(y)-j_b''(0)y\|_2
             \le C_a(\|L(y)\|+\|y\|_\infty)\|y\|_2 .               \tag{F4}
\]
这里已用 \(j_b'(0)|_E=0\)。若在全边空间先求导，则在左边再减 \(j_b'(0)\) 即可。

## 3　真实低模末列

将常值列换回 \(\operatorname{Ad}(e^y)J_b|_{E_0}\)，先提出固定列因子 \(J_b|_{E_0}\)。它在常值空间可逆，绝对行列式为 \(1+O_a(m^{-1})\)。与 \(P(y)\) 的差 \(\mathcal E(y)\) 仅在这 \(4k\) 列，其中 \(k\) 为共同中心化子维数。由每列的常值基分量为 \(O(N^{-1/2})\)，
\[
  \begin{split}
  \|\mathcal E\|&\le C_a N^{-1/2}\|y\|_2,\\
  \|\mathcal E'[v]\|&\le C_a N^{-1/2}\|v\|_2,\qquad
  \|\mathcal E''[v,w]\|\le C_a N^{-1/2}\|v\|_2\|w\|_2.
  \end{split}
\]
归一后的 \(P',P''\) 在同样方向下各有 \(C_a\|v\|_2,\ C_a\|v\|_2\|w\|_2\) 的上端，此处用 \(\Lambda^{-1}\) 的行二范数。\(N^{-1/2}\|y\|_2\le C(\delta+M K_+)/m\)。对最后 \(4k\) 个方向计算
\(r(y)=\log|\det(I+P^{-1}\mathcal E)|\) 及两次导数，得到
\[
       |r(y)|+\|r'(y)\|+\|r''(y)\|\le C_{a,M,K_+}/m .              \tag{F5}
\]
所以完整方阵仍可逆，其实际密度与简化密度之比为 \(1+O_{a,M,K_+}(m^{-1})\)。在整个域中，完整与简化两种对数体积的边 Hessian 上端均为 \(C_a+O_{a,M,K_+}(m^{-1})\)。特别对高边向量 \(v\in E_H\)，
\[
    |(j_b+r)''(y)[v,v]|\le C'_a\|v\|_2^2
            \le C''_a (K_+/B)^2\beta\langle v,D_b v\rangle.        \tag{F6}
\]
这里 \(D_b\) 是原面作用在常值背景上的高模精度。取 \(B\) 足够大，(F6) 给任意小的相对误差。低频方向不使用最后这个比较。
