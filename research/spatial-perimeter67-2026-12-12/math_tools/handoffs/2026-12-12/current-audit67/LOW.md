# 匹配 \(\sqrt\beta\) 规模辅助环面的热熵下端

采用 [第 66 轮 SHARP](../spatial-maxwell66/SHARP.md) 已给出的高模积分 (66)–(67) 与 [REFINED](../spatial-maxwell66/REFINED.md) 的有限图内部覆盖。本页只从这些局部结论出发，保留每个常值方向的体积和行列式。\(G\) 为固定正维紧连通矩阵群，\(\mathfrak g\) 的维数为 \(d\)。记
\[
      \gamma_G=d/2+\dim Z(\mathfrak g),\qquad
      u_G=\#\{\mathfrak g\text{ 的 }\mathfrak{su}(2)\text{ 简单理想}\}.
\]
沿用 [WICK](../variance62/WICK.md) 的 \(a_G,I_\infty,c_G^{(1)}\)。当四条偶周期在 \([m,2m]\)，\(m\) 是充分大的二幂，\(m\le c_G\sqrt\beta\)，设 \(N\) 为四维点数。取同一真实 Haar 和每面 \(\beta(1-\Phi)\) 的约定，则
\[
 \begin{split}
 \log Z^{\rm raw}_\beta={}&
 N\big(3a_G-\tfrac{3d}2\log\beta-d I_\infty+c_G^{(1)}/\beta\big)
     +\gamma_G\log\beta+u_G\log\log\beta\\
 &\qquad +O_G\big(1+(m^2/\beta)\log(2m)\big).                         \tag{F1}
 \end{split}
\]
常数对 \(m,\beta\) 一致。特别地
\[
 S_2(m;2m,2m,2m)=\gamma_G\log\beta+u_G\log\log\beta
                              +O_G\big(1+(m^2/\beta)\log(2m)\big).   \tag{F2}
\]
若 \(m=o(\sqrt\beta)\)，其主对数系数精确。若 \(m\le c_G\sqrt{\beta/\log\beta}\)，第二个对数也分辨到 \(O_G(1)\)。若取不超过 \(c_0\sqrt\beta\) 的最大二幂，先固定足够小的 \(c_0>0\)，则
\(S_2(m;2m,2m,2m)\ge\frac12\gamma_G\log\beta\)
对充分大 \(\beta\) 成立。此时 \(V/\beta^{3/2}\) 在两个固定正数间。因此 [SHARP (62)](../spatial-maxwell66/SHARP.md) 的对数在其完整长宽比家族内一般不能去掉。该下端只在所列辅助环面上证明，未将其乘空间盒数。后续 [MASS](MASS.md) 把本页两条公式的余项统一缩小为 \(O_G(1+(m^4/\beta^2)\log(2m))\)，[BUDGET](BUDGET.md) 进一步处理完整热迹与长空间轴。

## 1　精确去除稳定子的常值规变

固定一张平坦图 \(a\)，使用 [FOURIER (8)](../variance62/FOURIER.md) 的 \(W,E,E_0,b,y\) 及 [GAUGE (17)](../variance62/GAUGE.md) 的 \(M_b(y)\)。令 \(H\) 为 \(a_i\) 共同中心化子的单位分支，\(\mathfrak h=\operatorname{Lie}H,\ k=\dim H\)。整格顶点群为 \(G^N\)，其常值 \(H\) 子群按对角嵌入。以 \(H\backslash G^N\) 的 Riemannian 商度量取局部截面，用
\[
            (h,y,b)\longmapsto h^{-1}\cdot(e^y e^b)
\]
对原群元阵列积分。这里已按该图提出周期扭转。在商图的交上，不同截面仅以常值 \(H\) 共轭 \(y,b\) 作为过渡，其体积和积分域不变。可将商分成可测的不交局部图再应用普通换元计数。

左平移回顶点的正交坐标时，水平切空间正是 \(W\)。局部截面的额外竖直微分为常值 \(\phi\in\mathfrak h\)，其在边上的微分恰可由 \([\phi,y]\in E,\ [\phi,b]\in E_0\) 吸收，故不改变行列式。水平微分和 \(y,b\) 的三组列是
\[
              [\,\mathcal A_{e^y e^b}|_W,\ J_y|_E,\
                              \operatorname{Ad}(e^y)J_b|_{E_0}\,].
\]
按 [GAUGE §2](../variance62/GAUGE.md)，它与 \(M_b(y)\) 各自在首组列右乘 \((G_0^*G_0)^{-1/2}\) 后均与正交矩阵相距充分小，且只差 \(4k\) 列，故其绝对行列式之比在两固定正常数间。这里图半径均在取有限覆盖之前选好。

商体积为 \((j_G)^{-N}/(N^{k/2}\operatorname{vol}H)\)，因为每一竖直方向在全顶点的长度放大 \(\sqrt N\)。乘原 \(4N\) 个 Haar 的体积密度，取
\[
 \mathscr I_a(b)=\int_{y\in E,\ \|y\|_4<\delta_a}
            e^{-\beta\mathscr S(e^y e^b)}|\det M_b(y)|\,dy,\quad
 \mathcal J_a=N^{-k/2}
   \int_{\max_i |b_i|<d_a/m}\mathscr I_a(b)\,db .                  \tag{F3}
\]
这里 \(db\) 为常值数组的正交 Lebesgue 体积，\(\|b\|_2=\sqrt N |b|\)。[REFINED](../spatial-maxwell66/REFINED.md) 保证至少半数概率的场进入有限图，故按覆盖重数有
\[
           Z^{\rm raw}_\beta\le C_G (j_G)^{3N}\sum_a \mathcal J_a .
                                                                         \tag{F4}
\]
没有以粗的多项式界估算纤维体积。非连通稳定子情形也可仅除去其单位分支，过计不会破坏上端。

## 2　平凡图全低模球的单射性

平凡图 \(a_i=I\) 时，商等价于全规群除去常值 \(G\)。缩小平凡图半径至固定小量后，在整个 (F3) 域内这个商映射单射。下面把 [GAUGE §3](../variance62/GAUGE.md) 的正交论证推广到乘积坐标。

若两个解满足
\(e^{y'_e}e^{b'_i} k_z=k_x e^{y_e}e^{b_i}\)，\(e=(x,z)\) 是 \(i\) 向边。设
\[
 \bar k=N^{-1}\sum_x k_x,\quad
       U_e=y'_e\bar k-\bar k y_e,\qquad V_e=b'_i\bar k-\bar k b_i .
\]
\(U,V\) 是实矩阵值数组。\(U\) 无常值分量且无散度，\(V\) 常值，所以它们与 \(d_0 k=(k_x-k_z)_e\) 两两正交。令 \(\delta\) 为四个数组 \(y,y',b,b'\) 非归一四次范数之和，可取充分小。则
\[
          \|d_0k-U-V\|_2
             \le C\delta\big(\|d_0k\|_2+\|U\|_2+\|V\|_2\big).
\]
具体地，\(e^{y'_e}e^{b'_i} k_z-k_z e^{y_e}e^{b_i}\) 分成
\(e^{y'_e}(e^{b'_i} k_z-k_z e^{b_i})\) 和
\((e^{y'_e} k_z-k_z e^{y_e})e^{b_i}\)。各括号用指数差积分，前后因子离恒等至多 \(C\delta\)。右侧 \((k_x-k_z)e^{y_e}e^{b_i}\) 同理。线性项把 \(k_z\) 换成 \(\bar k\) 的误差由 Hölder 和四维离散 Sobolev
\(\|k-\bar k\|_4\le C\|d_0 k\|_2\)
给出，适用于各个实矩阵分量。这证明不等式。由正交性得到 \(d_0k=U=V=0\)，即 \(k\) 恒定且两解只差同时共轭。故此图在商坐标中的换元不多计。应用与 (F4) 相同的微分比较，得
\[
                         Z^{\rm raw}_\beta\ge c_G(j_G)^{3N}\mathcal J_I .
                                                                         \tag{F5}
\]
平凡图可另加一张较小图专供下端使用，不改变上端覆盖。此处只缩小固定常数，低模球保留全部 \(4d\) 个方向。

## 3　各图的高低模相乘

用 [WICK (42)](../variance62/WICK.md) 的精确高模分解，[SHARP (66)–(67)](../spatial-maxwell66/SHARP.md) 的高模余项，以及 [DET (E1)](DET.md) 的行列式，得到
\[
 \begin{split}
 \log \mathscr I_a(b)
  ={}&\tfrac{3dN-3k}2\log(2\pi/\beta)
       -d N I_\infty-2k\log m+N c_G^{(1)}/\beta
       -\tfrac12\beta N f_b^2\\
  &+O_a\!\left(1+\tfrac{N\ell}{m^2\beta}+
            \tfrac{N\ell}{\beta^2}+ N f_b/m+N f_b^2\ell\right),
                  \qquad \ell=\log(2m).                             \tag{F6}
 \end{split}
\]
对两侧同时用 \(C_a N f_b/m\le\beta N f_b^2/8+C'_a N/(\beta m^2)\)，再吸收 \(C_a N f_b^2\ell\)。因此含 \(b\) 的指数从上下两侧夹在 \(-C_a\beta N f_b^2\) 和 \(-c_a\beta N f_b^2\) 之间，另付与 \(b\) 无关的 \(O_a(1+(m^2/\beta)\ell)\)。所有这类常数在选定有限图后统一。先选定每张图所用小半径，再取有限覆盖和各误差常数的上端，在这之后才固定公共的 \(c_G\)。后续把 \(c_0\) 缩小到 \(c_G\) 以下时，仍用已经固定的图表和误差常数。

令 \(X_i=m b_i\)。因 \(N\asymp m^4\)，(E3) 给 \(N f_b^2\asymp Q(X)\)。商、行列式和低模坐标的体积因子满足
\[
            N^{-k/2}\,m^{-2k}\,(\sqrt N/m)^{4k}\asymp 1.
\]
共同体积项以外，只剩下
\[
        \beta^{3k/2}\int_{\max|X_i|<d_a}e^{-c\beta Q(X)}dX .
\]
取 [ZERO (D3)](ZERO.md)，上端每张图均被 \(C\beta^{\gamma_G}(\log\beta)^{u_G}\) 控制，平凡图下端达到同阶。合并 (F4)、(F5) 即为 (F1)。

取 \((m,2m,2m,2m)\) 和 \((2m,2m,2m,2m)\) 两个辅助环，前者两倍对数减后者，所有共同体积项精确消去。得到 (F2)，也消去原转移首值的未知归一。固定小 \(c_0\) 时的正下端先用 (F1) 的统一常数，随后缩小 \(c_0\) 即可。由正谱 \(S(t)\ge S_2(t)/2\)，在此同一形状的原热迹上也有相应的对数下端。
