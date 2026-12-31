# 横截面分部与有序漂移

沿用 [H1–3](README.md)。\(n\asymp b^{1/12}\)，\(L=\lfloor n/32\rfloor\)，\(s=\sqrt{b/\beta}\)。本节的 \(C\) 可依赖 \(A\)。记 \(\pi_j=\operatorname{Sym}^j(\mathbb C^2)\)，\(d_j=j+1\)，\(\lambda_j=j(j+2)\)。三个单位纯虚四元数为 \(e_i\)，有
\(-\sum_i d\pi_j(e_i)^2=\lambda_j I\)，\(\|d\pi_j(x)\|_{\rm op}\le j|x|\)。第一式由在最高权向量上计算或单位三球的球谐次数得出，第二式由张量积求导。以下 \(j\ge1\)，算子估计采用算子范，矩阵作为向量时采用归一 Hilbert–Schmidt 范数，使酉矩阵长一。

## 1　真实截面上的条件协方差

在某轴某步放开横向三维盒 \(D\) 中的同轴键。盒半宽介于 \(c n\) 与 \(C n\) 之间，所有需用的点离盒壁至少 \(c n\)。顶点 \(x\in D\) 上的纵键为 \(h_x\)。给定其它原场后该片只读相邻两层的横键和同一纵步的固定边界纵键。两片的活动键没有共同作用面时条件独立。本节可同时对许多这样的片取条件。

在扩大一格的横盒各层用同一固定坐标序的树。根 \(o\) 在盒外一格，同轴根键保持在记录中。沿根键把相邻层的根框架串接，因此在选定的根框架中所有这些根键均为一。根路先走第一个横轴再走另两轴，若要读取附近两列，就让根与两列共线，并把这条线作第一横轴。这样每层两列的短直接头是树段。固定的坐标序也适用于非共线的短折路。原根处可以选任意初标架，最后的共轭全由记录给出。

定规后所涉及的每根横键、边界纵键或活动纵键均是恒等元，或一个由有界只数、边长不超过 \(Cn\) 的矩形拼成的共轭积。横键把单位步移过其后至多两段，纵键把根纵步移过至多三段。故 P2 甚至给出 \(O_q(\sqrt{n/\beta})\) 的弦距 \(L^q\) 界。以下仅用较宽松的
\[
             \|\,|h-I|\,\|_q\le C_q n/\sqrt\beta .                   \tag{R1}
\]
这是对每个键的原律界，不要求所有键同时良好。

将单位元邻域的实李对数用光滑截断延拓为 \(A_x\)。给记录的期望写作 \(E_o\)，纵键的左乘导数记作 \(\partial_{x,i}\)。对盒内条件密度 \(p_D\) 有
\[
 \beta^{-1}\partial_{x,i}\log p_D
       =-(\Lambda A^i)_x+c^i_x+R^i_x,\qquad
 \Lambda=6I-\operatorname{Adj}_D,\quad
 \|R^i_x\|_q\le C_q n^2/\beta .                                     \tag{R2}
\]
\(c_x^i\) 只读记录。每一相邻横边上，面作用在恒等处的二次项为
\(\frac12|A_x-A_y+\text{给定的一阶量}|^2\)。左右不变导数在单位元等同坐标导数。取一次导数的线性部分，即得 R2。余项在局部为有限个键弦距平方和的常数倍，在局部外由紧性及至少一个弦距超过固定常数得到同一上界。边界纵键的一阶量归入 \(c\)。

记 \(G_D=\Lambda^{-1}\)，\(u_x=E_o A_x\)。对 \(A_y^k-u_y^k\) 做 Haar 分部，得
\[
 \sum_z\Lambda_{xz}\operatorname{Cov}_o(A_z^i,A_y^k)
 =\beta^{-1}E_o\partial_{x,i} A_y^k+
                  E_o[R_x^i(A_y^k-u_y^k)] .
\]
导数项为 \(\beta^{-1}\delta_{xy}\delta_{ik}+O_{L^q}(n/\beta^{3/2})\)，余项为 \(O_{L^q}(n^3/\beta^{3/2})\)。\(G_D\) 逐项非负，行和至多 \(Cn^2\)，可比较一个坐标的二次抛物线解 \(\Lambda f\ge1\) 并用最大值原理。于是
\[
 \operatorname{Cov}_o(A_x^i,A_y^k)
       =\frac{G_D(x,y)}{\beta}\delta_{ik}
                         + O_{L^q}(n^5\beta^{-3/2}).                \tag{R3}
\]
在离壁 \(cn\) 处 \(G_D(x,y)=G(x-y)+O(1/n)\)，由简单游走首次出界及 \(G(z)\le C/(1+|z|)\) 即得。后一界以及下文开盒的 Neumann 版本可见 [Transport §1](Transport.md)。

## 2　所有低于自然截止的矩阵系数

令 \(m_x=\exp u_x\)，每个 \(m_x\) 乘回原键的两端框架时也只读记录。对 \(j\le\sqrt\beta\)，单点给出
\[
 E_o\pi_j(h_x)= e^{-\lambda_jG_D(x,x)/(2\beta)}\pi_j(m_x)+E_j,
 \qquad E\|E_j\|_{\rm op}\le C j^3 n^5\beta^{-3/2}.                \tag{R4}
\]
对双点，用 \(\mathcal T_j(h,k)V=\pi_j(h)V\pi_j(k)^*\)，记 \(D_i V=[d\pi_j(e_i),V]\)。置
\[
 \Gamma_D=G_D(x,x)+G_D(y,y)-2G_D(x,y),\qquad
 K_j=\exp\!\left[\frac{G_D(x,y)}{2\beta}\sum_i D_i^2\right].
\]
同理
\[
 E_o\mathcal T_j(h_x,h_y)
   = e^{-\lambda_j\Gamma_D/(2\beta)}
                K_j\,\mathcal T_j(m_x,m_y)+E'_j,\qquad
 E\|E'_j\|_{\rm op}\le C j^3 n^5\beta^{-3/2}.                      \tag{R5}
\]
\(K_j\) 是正自伴收缩，\(K_j I=I\)，\(\|I-K_j\|\le C j^2/\beta\)。

具体地，令 \(F\) 为上述单点或双点表示在李对数上的微分。对 \(\exp F\) 展至二次，三阶算子范余项由 \(\|F\|^3/6\) 控制，因为 \(F\) 反自伴。截断例外由 R1 的三阶矩支付。减去均值处的二次展开后，仅余协方差，R3 使其误差为 \(O_{L^1}(j^2 n^5\beta^{-3/2})\)。双点时写 \(L_i V=d\pi_j(e_i)V,\ B_iV=-Vd\pi_j(e_i)\)，则 \(D_i=L_i+B_i\) 且 \(L_i,B_i\) 对易。协方差项精确为
\[
 Q=\frac1{2\beta}
       \left[-\lambda_j\Gamma_D I+G_D(x,y)\sum_i D_i^2\right].
\]
它非正，\(\|Q\|\le Cj^2/\beta\)。将 \(\exp(E_o F)+Q\) 换成 \(e^Q\exp(E_o F)\)，误差至多 \(C\|Q\|^2+\|Q\|\,\|E_o F\|\)。R1 和 \(j/\sqrt\beta\le1\) 给 R4–5。无需交换两因子。对有序积使用收缩的望远镜，每至多 \(4b\) 步的总期望误差为
\[
               C j^3 b n^5\beta^{-3/2}
                  \le C(js)^3/n .                                 \tag{R6}
\]
基本表示时该误差还至多 \(Cs^2/n\)。片内条件中心可有任意方向，R4 并未假定中心恰为恒等元。

## 3　宽矩形的漂移

现在取 \(a>n\)。将四条管的活动中心边全换成 R4 的 \(m\)，角部保持原值，按原次序组成 \(M\in SU(2)\)。设 \(t_D\) 为所有活动步的 \(G_D(0,0)/\beta\) 之和。R4 适用于逆读，且四组之间没有共面相互作用。由 H1、\(G_a+G_b\le C/n\)、少去 \(O(n)\) 步得
\[
 |t_D-t|\le Cs^2/n,\qquad
 E\left\|E_o\pi_j(H)-e^{-\lambda_jt_D/2}\pi_j(M)\right\|_{\rm op}
                       \le C(js)^3/n .                             \tag{R7}
\]
[基本表示的下界 T10](Transport.md) 给
\[
 E\Re H\ge e^{-3g(b+a)/\beta}-C s^2/\sqrt n.
\]
用 \(j=1\) 及 \(e^{-3t_D/2}\ge c_A>0\) 代入 R7，
\[
                    E|M-1|^2\le C s^2/\sqrt n .                    \tag{R8}
\]
这一步是有序漂移的实质估计，仅由粗尺度 \(E|H-1|^2=O(s^2)\) 得不到 R8。

## 4　窄矩形的漂移与两列交叉项

取 \(a\le n\)，用同片的两列 \(x=0,\ y=ae_1\)，把短直路都选入树。两端短路在树规中均为 \(I\)。先取从起始短边沿第一列出发的次序。换起点为另一角点时可从该端重排树、纵轴和两列，或反向取逆。原角点与树规间的共轭只由记录决定。用 \(V_j=I\) 表归一 Hilbert–Schmidt 单位向量，定义
\[
 U_{j,l}=\mathcal T_j(m_{x,l},m_{y,l}),\quad
 W_{j,h}=(K_jU_{j,b-h+1})\cdots(K_jU_{j,b})V_j,\quad
 Z_{j,h}=U_{j,b-h+1}\cdots U_{j,b}V_j .
\]
\(h=0\) 时取空积。真实末 \(h\) 步矩形在此框架中的矩阵，恰是把相应各步 \(\mathcal T_j(h_{x,l},h_{y,l})\) 依次作用在 \(V_j\) 上。给记录后逐步用 R5，对每个 \(0\le h\le b\) 误差满足 R6。基本表示的 [T5](Transport.md) 同时给
\[
 E\Re H_h\ge e^{-3(g-G_a)h/\beta}-Cs^2/n .
\]
因 \(|\Gamma_D-2(g-G_a)|\le C/n\)，对归一实内积有
\[
 E[1-\Re\langle V_1,W_{1,h}\rangle]\le C s^2/n,\qquad
 E\bigl[\|V_1-W_{1,h}\|^2+1-\|W_{1,h}\|^2\bigr]\le C s^2/n.          \tag{R9}
\]
这里所有后缀的上端相同，只在各自的期望中使用，无需对 \(h\) 取随机上确界。

将 \(W_{1,h}\) 的收缩逐次撤掉。对 \(0\le K\le I\)，
\(\|(I-K)v\|^2\le\|I-K\|(\|v\|^2-\|Kv\|^2)\)。
按原有顺序，左侧取酉前缀，右侧取含收缩的后缀。望远镜、Cauchy 和 \(\|I-K_1\|\le C/\beta\) 给
\[
 \|Z_{1,h}-W_{1,h}\|^2
     \le C(h/\beta)(1-\|W_{1,h}\|^2),\qquad
 E\|Z_{1,h}-V_1\|^2\le C s^2/n .                                  \tag{R10}
\]
\(Z_{j,h}\) 是同一个群元 \(Z_{1,h}\) 在表示 \(\pi_j\) 下的矩阵。由 \(j\) 次张量提升，
\(E\|Z_{j,h}-V_j\|\le Cjs/\sqrt n\)。恢复任意 \(j\) 时，望远镜改用含收缩的左前缀与纯酉右后缀。因 \(K_jV_j=V_j\)，
\[
 E\|W_{j,b}-Z_{j,b}\|
    \le \sum_{h=1}^b \|I-K_j\| E\|Z_{j,h}-V_j\|
    \le C(js)^3/\sqrt n .                                         \tag{R11}
\]
此外 \(|b\Gamma_D/\beta-t|\le C s^2/n\)，因为 \(a\le n\) 且 \(n^2\le b\)。

## 5　统一系数

由 R7–8、R10–11、张量提升以及指数对时长的导数上端，将两种情形合并。对 \(j\le\sqrt\beta\) 有
\[
 E\left\|E_o\pi_j(H)- e^{-\lambda_jt/2}I\right\|_{\rm HS,norm}
 \le C n^{-1/4}\{js+(js)^2+(js)^3\}.                               \tag{R12}
\]
这里矩阵范数按 \(\dim\pi_j\) 归一。\(j>\sqrt\beta\) 时 \(js>\sqrt b\)，由两项范数均至多一，增大常数后同一不等式仍真。高表示的可和性另见 [Density](Density.md)。
