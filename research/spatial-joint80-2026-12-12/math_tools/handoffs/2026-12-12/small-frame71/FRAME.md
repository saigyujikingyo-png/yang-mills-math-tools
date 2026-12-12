# 单个中心平坦井的根切片与真实 Haar 因子

取三维空间环面，周期 \(L_1,L_2,L_3\ge4\)，顶点数 \(V=\prod_i L_i\)，正边数 \(M=3V\)。固定紧连通简单 Lie 群 \(G\) 及忠实酉表示，\(d=\dim G\)。在表示的矩阵中用归一实 Hilbert–Schmidt 内积，\(|I|=1\)。记 \(dg\) 为概率 Haar，\(j_G=1/\operatorname{vol}(G)\) 对应这份度量。价格和单边归一为
\[
 s(g)=1-\operatorname{ReTr}(g)/\dim\rho=\tfrac12|I-g|^2,\qquad
                 z_\beta=\int_G e^{-\beta s(g)}dg,\quad
                         \tau=\beta^{-1/2}.
\]
原价与原 Haar 的来源见 [记录](SOURCES.md)。以下 \(C,c\) 只依群和表示，允许逐式改变。所有格空间二范数为未归一计数范数。

## 1　单片空间和电卷积

在 \(L^2(G^M,\prod dg)\) 上定义
\[
  (K_\beta f)(U)=z_\beta^{-M}
       \int_{G^M} \exp\!\left[-\frac{\|U-U'\|_2^2}{2\tau^2}\right]
                                  f(U')\,dU'.
                                                                  \tag{S1}
\]
它是自伴 Markov 算子，与顶点规变 \(h\cdot U=(h_x U_e h_z^{-1})_{e=(x,z)}\) 对易。其核正定亦由
\(\exp(\beta\langle U,U'\rangle)\) 的张量幂展开得到。写 \(P\) 为所有顶点的 Haar 平均，\(W(U)=\exp(-\beta\mathscr S_{\rm sp}(U)/2)\)，其中 \(\mathscr S_{\rm sp}\) 计每个几何空间面一次。每步各电边先除 \(z_\beta\) 后，转移为
\[
              T_\beta=W\,P K_\beta P\,W .
\]
确实一层时间键的 Haar 积分是在一端作顶点平均，\(P^2=P\) 且 \(P\) 与 \(K_\beta,W\) 对易。在物理子空间 \(\operatorname{im}P\) 上只须用 \(WK_\beta W\)。未作逐边电归一的原转移多出 \(z_\beta^M\)，周期 \(n\) 的原迹多出 \(z_\beta^{Mn}\)。本页及 [电核估计](ELECTRIC.md) 均未再除首值或磁单片积分。

选根 \(o\)。写 \((D\phi)_e=\phi_x-\phi_z\)，\(W_o=\{\phi_o=0\}\)，\(D_o=D|_{W_o}\)，
\[
     E=\ker D^*,\qquad
     s_0=\dim W_o=(V-1)d,\qquad r=\dim E=(2V+1)d .
\]
对 \(y\in E\) 取 \(q_i=V^{-1}\sum_x y_{x,i}\)，\(z_{x,i}=y_{x,i}-q_i\)，则
\[
 \begin{gathered}
      E=\mathfrak g^3_{\rm const}\oplus E',\quad
      E'=\{z\in E:\sum_x z_{x,i}=0\ \text{对每个 }i\},\\
      \|y\|_2^2=V|q|^2+\|z\|_2^2,\qquad
             dy=V^{3d/2}\,dq\,dz .
 \end{gathered}                                                     \tag{S2}
\]
\(dy,dz\) 取子空间的正交 Lebesgue 体积，\(dq\) 按常边每个方向的一份 Lie 代数计。所有常值方向都在 \(E\) 内。

为明确尺寸依赖，定义
\[
   \mathcal R=\max\left(1,\ \max_{x}\sup_{\phi_o=0,\ \phi\ne0}
                              \frac{|\phi_x|^2}{\|D\phi\|_2^2}\right)
                                                                  \tag{S3}
\]
此处可取标量 \(\phi\)，同一上端对任一有限维实值表成立。沿最短路 Cauchy 给 \(\mathcal R\le\operatorname{diam}\)。非零动量的 Fourier 求和给
\[
  c L_{\max}^2/V\ \le\ \mathcal R\ \le\
    1+\frac4V\sum_{p\ne0}\frac1{\sum_i|1-e^{\mathrm i p_i}|^2}.
\]
下端取最长轴上的 \(1-\cos(2\pi(x_i-o_i)/L_i)\)。上端将去平均量在 \(x,o\) 的差用格差二范数控制即可。三边比例在固定紧区间时，\(\mathcal R=O(1)\)，由三维频壳点数 \(C V h^3\) 于 \(\kappa\le h\) 求和。这里 \(\mathcal R\) 是根到各顶点的最大有效电阻与 1 的较大者。

## 2　保留同时共轭，根不再积分

给定中心三元组 \(a\in Z(G)^3\)，令 \(a_e=a_i^{\mathbf1_{x_i=L_i-1}}\)，\(e=(x,x+\hat i)\)。取 \(\rho=c_0/\sqrt{\mathcal R}\)，其中 \(c_0>0\) 只依群和表示且充分小。置 \(D_t=\{y\in E:\|y\|_2<t\}\)。在 \(D_{2\rho}\) 用映射
\[
       F_a(g,y)=g\cdot(a e^y),\qquad g\in G^V,\quad g_o=I .
                                                                  \tag{S4}
\]
因 \(a\) 为平坦中心缝，磁作用与 \(a=I\) 完全相同，两个端点同乘 \(a\) 不改变电价。不同中心井将在 [分离估计](COLLAR.md) 单独比较。

在每张图上 (S4) 为单射，并有
\[
   \|y-y'\|_2+\|Dk\|_2\le C\|F_a(g,y)-F_a(g',y')\|_2,\qquad
                     k_x=(g'_x)^{-1}g_x.                         \tag{S5}
\]
此处 \(Dk\) 取环境矩阵差。为证，逐边置
\[
 B_e=k_x e^{y_e}-e^{y'_e} k_z,\qquad
          A_e=y'_e k_z-k_z y_e .
\]
则 \(\|B\|_2\) 等于 (S5) 右端去常数后的值。由
\[
     (Dk)_e=B_e e^{-y_e}
                     +\int_0^1 e^{t y'_e} A_e e^{-t y_e}\,dt ,
\]
及 \(\|k-I\|_\infty\le\sqrt{\mathcal R}\|Dk\|_2\)，得到
\[
 \|A-(y'-y)\|_2\le C c_0\|Dk\|_2,\qquad
 \|Dk-(y'-y)\|_2\le\|B\|_2+C c_0(\|Dk\|_2+\|y'-y\|_2).
\]
环境矩阵意义下仍有 \(\langle Dk,y'-y\rangle=0\)，因为 \(D^*(y'-y)=0\) 是逐点等式。由此吸收末项得 (S5)。若两像相同，\(k\) 常值，根约束迫使 \(k=I\)。这里未假定规变接近常值。

任一顶点规变 \(h\) 作用后仍在同一图中，根坐标变成
\(g'_x=h_xg_x h_o^{-1},\ y'=\operatorname{Ad}(h_o)y\)。
故物理态恰对应 \(E\) 上的同时共轭不变函数。\(P\) 的根方向已经通过这一条件保留，不再除 \(G\) 的体积或某一共轭轨道的体积。

## 3　真实 Jacobian

令 \(J_y\) 是边指数微分右移回单位元的矩阵，
\[
  J_{y_e}b=\int_0^1\operatorname{Ad}(e^{t y_e})b\,dt,\qquad
  (\mathcal A_{y,o}\phi)_e=
          \phi_x-\operatorname{Ad}(e^{y_e})\phi_z,\quad\phi\in W_o .
\]
正交切坐标中 (S4) 的绝对行列式为
\[
 \begin{split}
   J_o(y)&=|\det[\,\mathcal A_{y,o},J_y|_E\,]|,\qquad
   b_o(y)=\sqrt{\det(\mathcal A_{y,o}^*\mathcal A_{y,o})},\\
   J_o(0)&=b_o(0)=\sqrt{\det(D_o^*D_o)}
        =V^{-d/2}(\det{}'\Delta_{\rm scalar})^{d/2} .
 \end{split}                                                       \tag{S6}
\]
最后一式可把根为零的顶点表先正交投到零均值表。单色 Gram 是 \(I_{V-1}-{\bf1}{\bf1}^*/V\)，其行列式为 \(1/V\)。在零均值表上 \(D^*D\) 给标量去零模行列式的 \(d\) 次幂。换用顶点体积时，根处没有变量。

有一致的
\[
 \left|\log\frac{J_o(y)}{J_o(0)}\right|
 +\left|\log\frac{b_o(y)}{b_o(0)}\right|
           \le C\mathcal R\|y\|_2^2,\qquad
      \|D_o\phi\|_2/2\le\|\mathcal A_{y,o}\phi\|_2
                               \le 2\|D_o\phi\|_2 .                \tag{S7}
\]
详证如下。设 \(L=(D_o^*D_o)^{1/2}\)，首列组右乘 \(L^{-1}\)，零点整个方阵正交。由 (S3)，\(L^{-1}\) 的任一顶点评价范数不超过 \(\sqrt{\mathcal R}\)。所以
\[
 \begin{split}
  C_y&=(\mathcal A_{y,o}-D_o)L^{-1},\\
  \|C_y\|_{\rm HS}+\|(J_y-I)|_E\|_{\rm HS}
                         &\le C\sqrt{\mathcal R}\|y\|_2,\\
  \|C_y-C_1(y)\|_{\mathfrak S_1}
       +\|(J_y-I-J_1(y))|_E\|_{\mathfrak S_1}
                         &\le C\sqrt{\mathcal R}\|y\|_2^2 .
 \end{split}
\]
\(C_1,J_1\) 表线性项，第二个范数为奇异值之和。第一行估计逐边行平方相加，下一行先对每边的有界秩行取迹范数再加，系数分别为 \(O(|y_e|),O(|y_e|^2)\)。由此归一矩阵在图内可逆，且有 (S7) 的末式。正交矩阵 \(Q=[D_oL^{-1},\iota_E]\) 的一阶对数迹为零，因为
\[
 \operatorname{Tr}\big((D_o L^{-1})^* C_1(y)\big)=0,\qquad
           \operatorname{Tr}\big(\iota_E^*J_1(y)\iota_E\big)=0 .
\]
第一式中顶点标量算子与颜色恒等相乘，各边只需 \(\operatorname{Tr}\operatorname{ad} y_e=0\)。第二式因为 \(J_1(y)=\operatorname{ad} y/2\) 反对称。于是归一方阵的对数迹余项由上述迹范数和 Hilbert–Schmidt 范数平方支付。同理，\((\mathcal A_{y,o}L^{-1})^*\mathcal A_{y,o}L^{-1}\) 的一阶迹也为零，其余项用相同上端。这证明 (S7)。

另有精确消元式
\[
  J_o(y)=b_o(y)\sqrt{\det g_y},\qquad
       g_y=(J_y|_E)^*P_{(\operatorname{im}\mathcal A_{y,o})^\perp}
                                                         (J_y|_E).
                                                                  \tag{S8}
\]
\(0\prec g_y\preceq I\)，由可逆性和 \(J_y\) 为正交作用的平均。\(I-g_y\) 的迹也至多 \(C\mathcal R\|y\|_2^2\)，由 (S7) 与 \(-\log t\ge1-t\) 即得。这说明对角处的轨道体积正好由积分规变的 Gram 体积抵消，横向度量无一阶损失。

## 4　酉映射

因为正边有 \(M\) 份 Haar，根以外有 \(V-1\) 个自由顶点，对任一可积 \(F\) 有
\[
 \begin{split}
 \int_{\operatorname{im}F_a} F(U)\,dU
   &=\int_{D_{2\rho}}\!\int_{g_o=I}
       F(F_a(g,y))\prod_{x\ne o}dg_x\ a_o(y)\,dy ,\\
                a_o(y)&=j_G^{M-V+1}J_o(y).
 \end{split}                                                       \tag{S9}
\]
所有群积分均为概率 Haar。右端不再有根稳定子因子。物理态的酉坐标是
\(f\mapsto a_o(y)^{1/2}f(a e^y)\)，值域为 \(L^2(D_{2\rho},dy)^{\operatorname{Ad}G}\)。缩小同心球时限制两边即可。若改用 \(dq\,dz\)，再乘 (S2) 的密度平方根 \(V^{3d/4}\)。各条中心缝给同一酉模型。
