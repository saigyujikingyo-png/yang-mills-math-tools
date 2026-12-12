# 改变高模截面时的精确低模通量

本页只在**平凡图**的 \(n^4=N\) 周期格上计算一个独立极限，先固定 \(n\) 求导。常值单位顶点表空间记 \(W_c\)，其正交补为 \(W\)。正边常值空间为 \(E_0\)，取标准正交嵌入 \(C:\mathbb R^{4d}\to E_0\)，故每处常值为 \(r/\sqrt N\)。\(E_0^\perp=\mathcal E_+\)。固定任意李代数四元组 \(B\)，\(b=tB\)，\(t\) 在零点附近按有限格求导。对 \(s\in[0,1]\)，取一组等距嵌入
\[
     Y=Y_{s,t}:E\longrightarrow E_s=\mathcal E_+\cap\ker G_{stB}^* .
\]
具体可用 \(Y=\Pi_{stB}\iota_E(\iota_E^*\Pi_{stB}\iota_E)^{-1/2}\)，
\(\Pi_a=I-G_a(G_a^*G_a)^{-1}G_a^*\) 在全高模边空间。这个选择与平移对易，\(Y_{s,0}=\iota_E\)。只在 \(t=0\) 附近使用，所需邻域可随 \(n\) 变化。

定义 \(c_s(t)\) 为 [EXPAND](EXPAND.md) 的有限格每站 Gaussian 首项，作用和体积在同一背景 \(e^{tB}\) 上计算，只是把被积的高模截面换为 \(Y E\)。体积方阵的第二组列同时换成 \(J_y Y\)，其余两组不变。结论为
\[
          \boxed{\quad
          \big|[t^2]\big(c_1(t)-c_0(t)\big)\big|
                              \le C_B n^{-1}\log^2(2n).
                 \quad}                                            \tag{943}
\]
有限体积中这两个截面的积分通常不同。以下追踪被略去的常值顶点规变和全部 \(4d\) 个未积分的常值边，保留三次平方中的整个高模 Gaussian 收缩。

## 1　局部坐标的散度公式

在全边指数坐标 \(e^y e^{tB}\) 写
\[
 \begin{split}
     A_t(y)&=\mathscr S(e^y e^{tB}),\\
     X_\psi(y)&=J_y^{-1}\mathcal A_{e^y e^{tB}}\psi,\qquad
                                   X(y)=X_{\cdot}(y)|_W,\\
     w(y)&=|\det J_y|\exp[-A_t(y)/\varepsilon^2],\\
     y&=Yz+Cr,\qquad M=[X(y),Y,C],\quad P=(M^{-1})_W,\qquad
                                  \mu=w(y)|\det M|.
 \end{split}
\]
\(\varepsilon>0\) 仅为提取局部系数的参数，\(P\) 是逆矩阵的顶点高模行，不是正交投影。固定 \(n\) 后在所有变量足够接近零时满秩。顶点基本场 \(X_\psi\) 相对 \(w(y)\,dy\) 散度为零，因原作用与 Haar 在各个顶点规变下保持。\(J_y\) 是逐边指数左速度，和 \(y\) 的截面正交坐标区分开。

以点表 \(\phi\) 及边坐标参数 \(u,v\) 唯一分解截面变化，
\[
        \dot Y z=X\phi+Y u+C v,\qquad
           \phi=P\dot Y z,\qquad v=-C^* X\phi .
\]
点表示 \(\partial_s\)。取 \(W_c\) 的标准正交表 \(\xi_\alpha\)，每个站点的值是固定李基向量除以 \(\sqrt N\)。则有恒等式
\[
 \boxed{\quad
   \partial_s\mu=\operatorname{div}_z(\mu u)
                   +\operatorname{div}_r(\mu v)+\mu\,\Xi,\qquad
       \Xi=-\sum_\alpha
           \big\langle[\xi_\alpha,\phi],\,P X_{\xi_\alpha}(y)\big\rangle .
       \quad}                                                      \tag{944}
\]
为证，将等式除以 \(\mu\)。第一项 \(\log w\) 的沿 \(X_\phi\) 导数为
\(-\operatorname{Tr}DX_\phi\)，此微分保持 \(\phi\) 的系数固定。微分 \(\log|\det M|\)，扣除 \(u,v\) 方向后第一组列给
\(\sum_a\langle e_a,P DX_{e_a}(X_\phi)\rangle\)，其中 \(e_a\) 为 \(W\) 的正交基。其余列和减去的 \(\operatorname{div}(u,v)\) 合计给
\(\operatorname{Tr}((I-XP)DX_\phi)\)。直接对 \(\dot Yz=X\phi+Yu+Cv\) 关于 \(z,r\) 微分再乘 \(M^{-1}\) 的末两组行即可，\(X\,d\phi\) 被这两组行消去。合并后只余
\[
          \sum_a\langle e_a,P(DX_{e_a}(X_\phi)-DX_\phi(X_{e_a}))\rangle .
\]
对左规变作用，基本场反同态，括号内为 \(-X_{[\phi,e_a]}\)，亦可在原链接上直接对出入端点求导。Lie 括号投到 \(W\) 后的迹为零，因为 \({\rm ad}\,\phi\) 反对称。常值分量则用
\(\langle\xi_\alpha,[\phi,e_a]\rangle=\langle e_a,[\xi_\alpha,\phi]\rangle\) 得到 (944)。特别不能把 \(W\) 当成顶点李子代数。

## 2　提取 \(\varepsilon^2 t^2\) 系数

以下等式只对局部全部高模的积分作展开。取光滑紧支撑截断 \(\chi(z)\)，小球内一，支撑在固定 \(n\) 的共同正定邻域。置
\[
          \mathcal I(s,t,r)=\int\chi(z)\,\mu(z,r)\,dz .
\]
对 \(r,t\) 近零，\(\partial_z A_t(Yz+Cr)|_{z=0}=0\) 由平移不变性与高模无常值。其 \(z\) Hessian
\(D(s,t,r)\) 正定，固定 \(n\) 可取统一下端。令
\[
  L(s,t,r)=\big[\log|\det J_y|+\log|\det M|\big]_{z=0}
                                              -\tfrac12\log\det D(s,t,r).
\]
局部 Laplace 计算给
\[
 \log\mathcal I
   =-A_t(Cr)/\varepsilon^2+
          \tfrac{\dim E}{2}\log(2\pi\varepsilon^2)
                       +L(s,t,r)+\varepsilon^2 c^{\rm tot}(s,t,r)
                                         +O_n(\varepsilon^4).
\]
在 \(r=0\)，\(c^{\rm tot}=N c_s(t)\)。因 \(z\) 的线性体积项按平移不变性为零，令 \(z=\varepsilon Z\) 展开负指数与体积，二阶恰为
\(E[J_2-V_4+V_3^2/2]\)。本节所有有限阶参数导数可逐阶提取。具体可先除掉常数指数因子，对放大变量 \(|Z|\le\varepsilon^{-1/10}\) 充分多次 Taylor，奇次在中心 Gaussian 下积分为零，外部由正定下端给超多项式衰减。任一固定参数导数只增多项式和有限个 \(\varepsilon^{-1}\) 因子，增加 Taylor 次数即可。常数可依赖 \(n\)，从未对此余项取 \(n\to\infty\)。

对 \(r\) 近零，\(C^*X(Cr)=0\)，\(P X_{\xi_\alpha}(Cr)=0\)，均由常值处的平移性。故 \(v,\Xi\) 的 \(z\) 展开都始于二次。记其齐次部分 \(v_2,\Xi_2\)，并令
\[
       V(s,t,r)=E_{D(s,t,r)} v_2(Z),\qquad
       U(s,t,r)=E_{D(s,t,r)} \Xi_2(Z),
\]
期望下标为精度。按归一局部积分，\(E_\mu v=\varepsilon^2 V+O_n(\varepsilon^4)\)，\(E_\mu\Xi=\varepsilon^2 U+O_n(\varepsilon^4)\)。积分 (944)，\(\nabla\chi\) 项指数小。正规化后有
\(\partial_s\log\mathcal I=\operatorname{div}_r E_\mu v+
                 E_\mu v\cdot\nabla_r\log\mathcal I+E_\mu\Xi\)
到任意固定代数阶。因原常值背景作用从四次开始，\(\nabla_r A_t(Cr)|_{r=0}=O_n(t^3)\)。它即使与 \(E_\mu v\) 的下一阶相乘，也不贡献 \(t^2\)。所以
\[
       N\partial_s [t^2] c_s(t)=
        [t^2]\big(\operatorname{div}_r V+
                                V\cdot\nabla_r L+U\big)\big|_{r=0}.
                                                                     \tag{945}
\]
三次项平方已在左侧的完整局部首项中，没有单独对一个三次顶点作奇性忽略。

## 3　低模通量的量级

写 \(p\ne0\) 的格频率 \(\kappa^2=\lambda(p)\)。本节的次数只需 \(j\le2\)，常数可依 \(B\)，与 \(s\in[0,1]\) 一致。对 \(t^j\) 的系数，在 \(r=0\) 有
\[
 \begin{array}{c|ccccc}
         &Y&\dot Y&P(Cr)&D^{-1}&
               \phi_1(Z)=P(Cr)\dot Y Z\\ \hline
 \text{逐块系数上端}
   & C\kappa^{-j}&C\kappa^{-j}&C\kappa^{-1-j}
            &C\kappa^{-2-j}& C\kappa^{-1-j}\ \text{乘输入}
 \end{array}
\]
\(\dot Y,\phi_1\) 的 \(j=0\) 系数均为零。每项若再作一次 \(r\) 导数，最多多乘 \(C/(\sqrt N\kappa)\)。对 \(Y\) 用正交投影和逆平方根的固定阶微分。对 \(P\) 将 \(X(Cr)(p)\) 列按 \(\kappa^{-1}\) 归一，在零点得到正交方阵的相应高频部分，导数计量随即成立。\(D\) 的每个 \(t\) 导数损失一幂 \(\kappa\)，同 (11) 的证明。对 \(Cr\) 处的 Hessian 可先把常值换成
\(B'_i=e^{(Cr)_i}e^{tB_i}\)，再把输入乘 \(J_{Cr}\)，并加上作用力乘有界二阶坐标导数。该力从总三次开始，故所有所需 \(r\) 导数也满足以上计量。这里 \(r\) 按正交常值坐标，不能漏掉 \(\sqrt N\)。

在常值处记 \(P_0=P(Cr)\)。以 \(X_1[YZ]\) 记 \(X\) 沿 \(YZ\) 的一次变化，可写出
\[
 \begin{split}
 v_2(Z)&=-C^*X_1[YZ]\phi_1(Z),\\
 (\ P X_{\xi_\alpha}\ )_1[YZ]
       &=P_0\big((X_{\xi_\alpha})_1[YZ]
          -X_1[YZ]P_0 X_{\xi_\alpha}(Cr)\big)
         =P_0(X_{\xi_\alpha})_1[YZ].
 \end{split}
\]
第二行由逆矩阵导数，末两组列不依 \(y\)。\(X_1\) 是逐边双线性，读顶点输入的两端。对常值 \(\xi_\alpha\) 另得 \(C/\sqrt N\)。在 \(U\) 中与 \([\xi_\alpha,\phi_1]\) 配对再得一个 \(C/\sqrt N\)。应用平移不变的 Gaussian 二次矩，各频率只需一个协方差块。于是
\[
 \begin{split}
 |[t^j]V(s,t,0)|&\le C N^{-1/2}\sum_{p\ne0}\kappa^{-3-j},\\
 |[t^j]\operatorname{div}_r V(s,t,0)|+
                     |[t^j]U(s,t,0)|
              &\le C N^{-1}\sum_{p\ne0}\kappa^{-4-j}.
 \end{split}                                                       \tag{946}
\]
例如 \(v_2\) 中 \(C^*\) 产生 \(N^{-1/2}\)，其余两份 \(Z\) 平移对应同频内积，取期望就是不带 \(N\) 倍数的谱和。求 \(r\) 导数时，包括 Gaussian 协方差的变化在内已由上一段的导数计量覆盖。这一项相当于低向导数与二次通量的连通收缩。

## 4　剩下的一项必须保留首行列式

有
\[
      \nabla_r L(s,0,0)=0,\qquad
      |[t]\nabla_r L(s,t,0)|\le C_B\log(2n).
                                                                     \tag{947}
\]
只需在 \((t,r)=(0,0)\) 保留总次数二。记 \(b'=\log(e^{Cr}e^{tB})\)，\(T=J_{Cr}\) 是按方向恒定的速度变换。在 \(z=0\)，将 \(M\) 左乘 \(T\) 后得到
\([G_{b'},TY,TC]\)。\(T\) 保持常值与高频分解。在高模写
\(TY=\iota_E R+G_{b'}F\)，其中 \(R,F\) 按有限 \(n\) 在零点附近光滑，\(R\) 可逆。行列式给出低模 \(\det(T|_{E_0})\)、\(\det R\) 和原 \(\det M_{b'}(0)\)。真实 Hessian 在 \(TY\) 上的压缩与 \(R^*D_{b'}R\) 只差总次数至少三的项，因 [DET (936)](DET.md) 中 \(H G_{b'}=O(|b'|^3)\)。坐标变换的二阶导乘一阶力同样从三次开始。故到总次数二，
\[
       L(s,t,r)=\log|\det M_{b'}(0)|-\tfrac12\log\det D_{b'}
                             +\log|\det(T|_{E_0})|
                                           +O_n((|t|+|r|)^3).
\]
最后的低模行列式只依 \(r\)，在零点无线性项，因为 \({\rm ad}\) 反对称。由 (929) 和 \(f_{b'}=O(|b'|^2)\)，前两项与 \(-\log\det\Delta_{b'}\) 的一次系数相同，二次系数差 \(O(n^2\log(2n))\)。平凡无移位网格上该标量对数的一阶为零，二阶由原 (E2) 受 \(C n^2\) 控制。因每个 \(r\) 导数另含 \(1/\sqrt N=n^{-2}\)，得到 (947)。只用行列式导数的逐频率绝对和会错付一个 \(N\) 级误差。

由 (946) 和 \(\dot Y(s,0)=0\)，\(V(s,0,0)=0,\ |[t]V|\le C n^2\log(2n)\)，另外两项的二次系数总和至多 \(C n^2\)。故 (945) 沿 \(s\) 积分实际给
\[
          |[t^2]\,(c_1-c_0)|\le C_B n^{-2}\log^2(2n),               \tag{948}
\]
从而也给 (943)。只需趋零即可用于 (939)。所有常值方向和括号误差均已保留。
