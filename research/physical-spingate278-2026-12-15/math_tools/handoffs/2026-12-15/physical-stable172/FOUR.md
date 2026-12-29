# 临界四次矩与固定壁的散度坐标

NV39–46。独立加强 [NV34–38](WALL.md) 的输入。此页只用 [NV18–19、21–23](BOARD.md) 中的首面与首次失败两类，不用 NV17 的三次高代价事件或 DA 第 9 节的耦合。后两节另接 [EF2–6](../physical-fibre171/CHART.md) 与 [ES6–13](../physical-spin172/FRAME.md)。全页 \(b=\Lambda^4,\ \Lambda=1+\log\beta\)。

## 1　四维的临界幂

定义 \(H^{(4)}(U,h)=\sum_e(1+\beta |(h\cdot U)_e-1|^2)^2\)。有
\[
 \boxed{\quad \Pr_\rho\{\min_h H^{(4)}(U,h)>C K V\}
                    \le e^{-c V/\beta^4},\qquad
                   K=\Lambda^{160001}.\quad} \tag{NV39}
\]
对 \(d_*=32u\) 用 [NV24](PATCH.md) 的全格帽，令 \(N\) 为无精度 \(h_0=\beta^{-1/2}b^{30}\) 标架的帽盒数。为免混淆，\(h_0\) 只在此段表示精度。按 NV22 的内含见证证明，只有首面和首次失败两类，即有 NV23 的指数矩。由 \(e^{-c b^{10}}\ll\beta^{-4}\) 可知 \(N>V/\beta^4\) 的概率至多 \(e^{-c V/\beta^4}\)。在其补集，好帽取给出的标架，坏帽取任意标架。

按 NV25 的高斯归一构造，仍写 \(W=Z_x-U_e Z_y=A Z_x+W_0\)，\(E|W|^2=s_e^2\)。令 \(g_x=Z_x/|Z_x|\)。在 \(|Z_x|\le\beta^{-1}\) 处直接用弦距二，概率至多 \(C\beta^{-4}\)。其余部分有
\[
 \begin{split}
 E|g_x-U_e g_y|^4
 &\le C\beta^{-4}
       +C\|A\|^4+C E|W_0|^4
                         E\big[|Z_x|^{-4}{\bf1}_{|Z_x|>\beta^{-1}}\big]\\
 &\le C\beta^{-4}+C\Lambda s_e^4 .
 \end{split} \tag{NV40}
\]
最后一步只积 \(\int_{\beta^{-1}}^1 dt/t\) 和收敛的高斯尾。若无截断，负四阶矩发散。取 \(h_x=g_x^{-1}\)，逐边加总并以上确界控制帽重叠，
\[
 E H^{(4)}(U,h)
 \le C V+C\Lambda\beta^2\!\left[V(d_*^{-4}+h_0^4)+N d_*^4\right]
 \le C K V .
\]
确实 \(\beta^2 d_*^{-4}\le C b^{40000}\)，\(\beta^2 h_0^4=b^{120}\)，\(\beta^2 N d_*^4\le C V\)。取不超过期望的实现即得 NV39。对数幂只是按 DA4 原值保留的上界。

## 2　稀疏壁上的四次费用

下文取 ES 的商格和四块联合约定。取
\[
 r=\lceil\beta^{1/8}\rceil,\quad d=\lceil\beta^{1/16}\rceil,\quad
 \varepsilon=\Lambda^{-2},\qquad
 p=4/3+\Lambda^{-1},\qquad
 \mathfrak D=K\Lambda\,\beta^{-1/16} L^3 .
 \tag{NV41}
\]
壁网边长在 \([r,2r]\)，\(d\) 是角切换厚度。\(K\) 如 NV39。以 \(H^{(4)}\) 的两份和与壁边部分替代 NV34–36 的 \(H_*,H_\alpha\)，阈值取 \(AKV\) 与 \(C K V/r\)。全场试验 \(h\) 与实际壁规 \(g_W\) 均使用相应四次费用的负指数密度。归一平移权仍取 NV35。设 \(v_e^*=|(h\cdot U)_e-1|,\ v_e=|(g\cdot U)_e-1|\)，在实际壁边 \(v_e\) 只读壁规。记
\[
 T_C^{(4)}=\sum_{e\in C}\beta^2(v_e^*)^4+
        r\!\sum_{e\in C\cap E_W}\!\beta^2\big[(v_e^*)^4+v_e^4\big],
 \qquad
 \Pr\Big\{\sum_C T_C^{(4)}>C K V\Big\}\le e^{-c V/\beta^4}.
 \tag{NV42}
\]
和按两处提升及两份计。NV36 的证明逐项成立，球内每边新费用至多原费用的固定倍，留半指数后树边仍可按 \(\exp(-c\beta v_e^2)\) 积分。壁网连通，各条边至多被固定多盒计入，故有 NV42。此时壁密度每点关于点规的对数 Lipschitz 常数为 \(C\beta^2\)，取半径 \(c\beta^{-2}\) 的球，ES4 的条件密度上端改为 \((C\beta^{12})^{|B|}\)，因每壁点有两份三维球。固定阶原场导数仍至多同一密度乘多项式。

## 3　同壁延拓与非零散度

各开提升盒 \(C\) 用 ES6 的非壁边 \(D(C)\)、严格内点差分 \(\partial\)、散度 \(\delta\) 与 \(\Delta=\delta\partial\)。边对数 \(Z\) 用主角。所有范数按计数测度，联合盒取直和，厚度和常数只与长宽比有关。若 \(T_C^{(4)}\le c\beta^2\varepsilon^4\)，存在以所抽壁规为端值的代表 \(Z^0\)，满足
\[
                  \beta^2\|Z^0\|_4^4\le C T_C^{(4)}.
 \tag{NV43}
\]
证明如下。每个壁点的相对点规记 \(k_x=g_x h_x^{-1}\)，其差 \(|k_x-k_y|\le v_e+v_e^*\)。壁上的四次差和记 \(E_\partial\)。在任一三维面，振幅至多 \(C r^{1/4}E_\partial^{1/4}\)。具体对给定点，将面沿各轴二等分到单点。任一边长 \(s\) 量级的父矩形上，子均值和父均值之差至多 \(C s^{1-3/4}\|\partial k\|_{4,\rm 父}\)，因为两点差沿坐标路望远镜，平均每条边的系数至多 \(C s^{-2}\)，再用 Hölder。长度为一的轴停止等分，各阶段长宽比有界。按尺度求和，借相交面传递到整壁。故振幅至多 \(C(r E_\partial)^{1/4}\le Cc^{1/4}\varepsilon\)。

用 ES12 的径向构造。在标准化最大半径 \(s\ge1/2\) 将最近壁投影的 \(k\) 减壁平均，再乘 \(2s-1\) 加回平均，内半盒取常平均。在真实壁上保持原值。相邻投影在壁上距离有界，每个投影格点的前像至多 \(Cr\)。投影变化的四次和至多 \(Cr E_\partial\)。系数变化贡献至多 \(C r^4 r^{-4}(\operatorname{osc}k)^4\le Cr E_\partial\)。延拓像在原壁值凸包内，范数至少 \(1/2\)，逐点归一只损固定倍。此相对点规作用于试验场，三角不等式及小弦距与主角的比较给 NV43。

给定一份严格内点读数 \(u_C\)，令 \(Y_C=\partial\Delta^{-1}u_C\)。在
\(\|Z^0\|_4+\|Y_C\|_4\le c\varepsilon\)
时，用严格内点规可以达到
\[
       \delta Z=u_C,\qquad
       \|Z\|_4\le C(\|Z^0\|_4+\|Y_C\|_4).
 \tag{NV44}
\]
这比二范延续所需的假设弱。按 ES6 写
\(B(Z)f=-\partial f+E(Z)f,\ M(Z)=-\delta B(Z)\)，有
\(|(E(Z)f)_e|\le C|Z_e|(|f_x|+|f_y|)\)。对零壁点量，临界嵌入
\(\|f\|_\infty\le C(1+\log r)\|\partial f\|_4\)
可按上一段改用四维矩形证明。父子均值差每级只付 \(C\|\partial f\|_4\)，总层数 \(O(1+\log r)\)，全盒均值沿某一轴与零壁比较再付 \(C\|\partial f\|_4\)。令 \(P=\partial\Delta^{-1}\delta\)。由 [EF3](../physical-fibre171/CHART.md) 有 \(\|P\|_{4\to4}\le C\)，这个上端不能仅由二范收缩得到。

沿 \(\delta Z(t)=(1-t)\delta Z^0+t u_C\) 作内点规延续。解
\(M(Z)f=\delta Z^0-u_C\)，取 \(\dot Z=B(Z)f\)，壁边速度为零。ES6 在 \(\|Z\|_4\le2\varepsilon\) 给可逆性。由方程
\[
 \|\partial f\|_4
 \le C\|Z^0\|_4+\|Y_C\|_4+
          C\|Z\|_4(1+\log r)\|\partial f\|_4 .
\]
因 \(\varepsilon(1+\log r)=o(1)\) 可吸收。于是 \(\|\dot Z\|_4\le C(\|Z^0\|_4+\|Y_C\|_4)\)。取 \(c\) 充分小，全程保持在 \(\varepsilon/2\) 内，有限格点规紧性给出延续至一。任意相同小域内的同壁代表给同一个 \(u_C\) 时，ES6 后用 EF5 的单射证明只需 \(\delta(Z-Z')=0\)，仍成立。真实壁边包含在 NV43–44 的左边，\(P\) 只施于非壁边。

## 4　行列式的二次估计

在 \(\|Z\|_4\le 2\varepsilon\) 时有
\[
 \left|\log\frac{\det M(Z)}{\det\Delta}\right|
       \le C\|Z\|_2^2\le C r^2\|Z\|_4^2 . \tag{NV45}
\]
\(\Delta\) 已包含三色与全部直和。确实 \(A=\Delta^{-1/2}(M-\Delta)\Delta^{-1/2}\) 有 \(\|A\|\le1/2\)。因为 \(\Delta^{-1/2}\delta\) 二范算子范数一，且 \(\Delta^{-1}\) 各对角元有绝对上界，
\(\|A\|_{\rm HS}^2\le\|E(Z)\Delta^{-1/2}\|_{\rm HS}^2\le C\sum|Z_e|^2\)。
每条边上
\[
 B(Z)f=f_x-f_y-\tfrac12[Z_e,f_x+f_y]
                   +O(|Z_e|^2)(|f_x|+|f_y|).
\]
这是对 \(\log(\exp(t f_x)\exp Z_e\exp(-t f_y))\) 在零处求导，按 \(Z_e\) 展开一阶。线性括号在颜色内斜对称，\(\Delta^{-1},\delta\) 都在颜色上为标量，故 \(\operatorname{tr}A\) 的一阶精确为零。余项按每边两个端点及 \(|(\Delta^{-1})_{xy}|\le C\) 付 \(C\sum|Z_e|^2\)。用 \(|\operatorname{tr}A^j|\le\|A\|_{\rm HS}^2\|A\|^{j-2}\) 对 \(j\ge2\) 求和，证 NV45。矩阵可以不对称。若只用 ES6 的一范差，在当前阈值下会多一份 \(r/\varepsilon\)。

## 5　四次读数

抽 \(u_C\sim N(0,\beta^{-1}I)\)，置 \(A_C^{(4)}=\beta^2\|Y_C\|_4^4\)。有
\[
 E A_C^{(4)}\le C r^4,\qquad
 \Pr\Big\{\sum_C\min(A_C^{(4)},\beta^2\varepsilon^4)>C V\Big\}
                 \le e^{-c V/(\beta^2\varepsilon^4)} . \tag{NV46}
\]
逐边一个坐标的 \(\beta\) 倍方差为 \((\partial\Delta^{-2}\delta)_{ee}\)。零壁正弦基 \(\phi_k\) 归一后有
\(|\partial\phi_k(e)|^2\le C r^{-4}\lambda_k\)，
\(\lambda_k\ge c|k|^2/r^2\)。四维整数环带求和得 \(r^{-4}\sum \lambda_k^{-1}\le C\)，故高斯四次矩逐边有绝对上端。各盒的读数条件独立，第二式用 [NV37](WALL.md) 的有界弦估计。未截四次式的正指数矩不适用。
