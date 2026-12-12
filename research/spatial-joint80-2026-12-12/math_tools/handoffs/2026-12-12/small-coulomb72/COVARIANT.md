# 快模电能量与协变频率的逐项核验

采用 [FREEZE (C8)–(C15)](FREEZE.md)。令 \(q\in\mathfrak g^3\) 为常值边的实际对数，\(g_h(q)=g_{\widehat q}|_{E'}\) 为快模上的横向度量。设
\[
 H(q)=\left.\nabla_w^2 \mathscr S_{\rm sp}(e^{\widehat q+w})\right|_{w=0,E'},
 \qquad D_h=H(0),\qquad
 \omega(u)=\operatorname{arcosh}(1+u/2).
\]
这里 \(\mathscr S_{\rm sp}\) 是未乘 \(\beta\) 的空间几何面总价，每面只计一次。在常值背景，高模一阶项由格平移不变性为零。\(D_h\) 在 \(p\ne0\) 处的值为 \(\ell(p) I_{E_p}\)，\(\ell(p)=\sum_i 4\sin^2(p_i/2)\)。这一点可从第 3 节令 \(q=0\) 得到。以下先计算冻结背景的快模。慢模 Hermite 项仍留在 (C10)，不在任意 \(L^2\) 算子范数下把它删掉。

## 1　实际电项在快基态上的压缩

写
\[
 \begin{split}
 B(z,z')&=e^{-\langle z,D_h z\rangle/4}
          g_h^{(1)}(z'-z)e^{-\langle z',D_h z'\rangle/4},\\
 \Omega&=\omega(D_h),\qquad \Lambda=e^{-\operatorname{Tr}\Omega/2},\\
 \psi(z)&=c_\psi e^{-\langle z,\sinh(\Omega)z\rangle/2},
                                      \qquad\|\psi\|_2=1 .
 \end{split}
\]
高斯积分给 \(B\psi=\Lambda\psi\)，逐特征方向的二次型系数为 \(\cosh\omega(\ell)=1+\ell/2\)。首值由正核及正本征函数的加权 Schur 估计得 \(\|B\|=\Lambda\)。在
\(\Lambda^{-1}\psi(z)B(z,z')\psi(z')\,dz\,dz'\)
下，每个方向的端点对为中心 Gaussian，精度矩阵是
\(\left(\begin{smallmatrix} e^\omega&-1\\-1&e^\omega\end{smallmatrix}\right)\)。
因此 \(z'-z\) 的协方差是 \(2(e^\Omega+I)^{-1}\)。代入 (C9) 得
\[
 \begin{split}
    &\Lambda^{-1}\iint\psi(z)B(z,z')\psi(z')\,
                    {\cal H}_h(a,z'-z)\,dz\,dz'\\
    &\hspace{2em}= -{\cal E}_{\rm el}(a),\qquad
    {\cal E}_{\rm el}(a)=\tfrac12\operatorname{Tr}
                                    [D_h\omega'(D_h)M_h(a)]\ge0 .
 \end{split}                                                        \tag{C16}
\]
这里 \(\ell\omega'(\ell)=\ell/(2\sinh\omega(\ell))=\tanh(\omega(\ell)/2)\)。电核中的二次系数是负号，转成负对数中的能量系数为正号。若在 (C10) 只保留指数而漏掉 \(\sqrt{\det g}\)，会少掉 (C9) 中的负迹，改变 (C16)。

固定 \(a\) 时，慢项 \({\cal H}_0(a,v_0)\) 关于标准 Gaussian 的均值严格为零。算子应用时这需要额外条件。例如在全慢空间、取左端 \(a=x\)，对紧支光滑 \(f\) 有
\[
 \left\|\int g_0^{(\sqrt\kappa)}(x'-x)\,
             {\cal H}_0(x,(x'-x)/\sqrt\kappa)f(x')\,dx'\right\|_2
              \le C\sqrt\kappa\|(1+|x|^2)\nabla f\|_2 .
\]
先减去 \(f(x)\)，再沿 \(x+t\sqrt\kappa v_0\) 积分梯度。由 (C13)，\(\|M_0(x)\|\le C|x|^2\)，平移后只需标准 Gaussian 的有限次矩。对双端硬截断，不能未经边界估计直接套用这一减法。

## 2　逆协方差与磁 Hessian 的合并

令 \(0<|q|\le c/L^2\)，在 \(q=0\) 处按连续性定义。由单面导数有界、每边只遇到固定数目的面，
\[
 \|H(q)-D_h\|\le C|q|,\qquad
 H(ta)=D_h+t H_1(a)+t^2 H_2(a)+O(|t|^3|a|^3).
\]
这里导数方向是每点同一个 \(a\)，估计不含 \(\sqrt V\)。确实各 Hessian 矩阵元只涉及同一面上的边，每行与每列的绝对和用单面界即可。\(D_h\succeq 16 L^{-2} I\)，因此 \(H(q)\succ0\)。
(C6) 的导数计算仅要求 \(CL\|\widehat q\|_\infty\) 足够小，在此范围同样有效，故
\(g_h(ta)=I-t^2 M_h(a)+O(L^3|t|^3|a|^3)\)。

冻结的快核为两端 \(e^{-\langle z,H(q)z\rangle/4}\) 乘中间协方差 \(g_h(q)^{-1}\) 的**已归一** Gaussian。用 \(u=g_h(q)^{1/2}z\) 酉换元，卷积成为单位协方差，磁矩阵变成
\(Y(q)=g_h(q)^{-1/2} H(q)g_h(q)^{-1/2}\)。行列式被换元精确消去。因而冻结快首值的负对数为
\[
 \mathfrak F(q)=\tfrac12\operatorname{Tr}_{E'}\omega(Y(q)).
\]
若仅改变电核并固定 \(H=D_h\)，把相应量记为 \(\mathfrak F_{\rm el}\)，则
\[
        \tfrac12\frac{d^2}{dt^2}\mathfrak F_{\rm el}(ta)\Big|_{0}
                            ={\cal E}_{\rm el}(a).                 \tag{C17}
\]

为同时验证 (C17) 与磁项的系数，记
\(\ell_s=2-2\cos s,\ R_s=(D_h+\ell_s I)^{-1},\ d\nu=ds/(2\pi)\)，
\(s\in[-\pi,\pi]\)。利用
\(\ell+\ell_s=e^{\omega(\ell)}|1-e^{-\omega(\ell)}e^{{\rm i}s}|^2\)，第二因子的对数积分为零，由收敛的幂级数即知。故
\[
 \mathfrak F(q)=\tfrac12\int
       [\log\det(H(q)+\ell_s g_h(q))-\log\det g_h(q)]\,d\nu(s).
                                                                    \tag{C18}
\]
由此得到
\[
 \begin{split}
 \mathfrak F(ta)&=\mathfrak F(0)+
       \tfrac t2\int\operatorname{Tr}(R_s H_1(a))\,d\nu(s)
        +t^2\mathfrak F_2(a)+O(V L^6 |t|^3 |a|^3),\\
 \mathfrak F_2(a)
    &=\tfrac12\int\operatorname{Tr}\left[
       R_s H_2(a)-\tfrac12 R_s H_1(a) R_s H_1(a)
                           +D_h R_s M_h(a)\right]\,d\nu(s).
 \end{split}                                                        \tag{C19}
\]
特别地 \(I-\ell_s R_s=D_h R_s\)，对 \(\omega(\ell)\) 的对数积分求导给 \(\int R_s\,d\nu=\omega'(D_h)\)，即证 (C17)。该推导没有假定 \(H_1,H_2,M_h\) 彼此可交换。

余项的具体上端可直接由 (C18) 取得。把第一项的矩阵扰动夹在 \(R_s^{1/2}\) 之间。其一次、二次及剩余项的范数依次至多
\(C L^2 |q|,\ C L^4 |q|^2,\ C L^5 |q|^3\)。
总范数小于 \(1/2\)，对数迹高阶和至多 \(C V L^6 |q|^3\)。第二项的对数用同样的估计即够。对 \(|a|\le\kappa^{-1/100},\ t=\kappa,\ L\le\beta^{1/100}\)，余项除以 \(\kappa^2\) 至多 \(C L^9\kappa^{97/100}=o(1)\)，并且 \(|q|\le c/L^2\) 最终成立。

## 3　用协变频率核验总二次项

记 \(c_{\rm ad}\) 如 (C15)。则
\[
 \boxed{\begin{split}
 \mathfrak F_2(a)&=c_{\rm ad}\sum_{i=1}^3 |a_i|^2 S_i,\\
 S_i&=\sum_{p\ne0}\left[
          \cos p_i\,\omega'(\ell(p))
             +2\sin^2 p_i\,\omega''(\ell(p))\right] .
 \end{split}}                                                       \tag{C20}
\]
(C19) 中的一次项为零。为证，先利用三个独立的轴反射。对第 \(i\) 轴令 \(\sigma_i\) 反转顶点坐标。边对数在该向按 \(w_{v,i}\mapsto-w_{\sigma_i v-\hat i,i}\) 移动，其他方向按 \(w_{v,j}\mapsto w_{\sigma_i v,j}\) 移动。该正交变换保留 \(E'\)，在常值背景只改变 \(q_i\) 的符号。原磁作用在格反射下不变，故 \(H(q)\) 正交共轭到反射后的矩阵。又
\[
      \langle w,g_{\widehat q}w\rangle
           =\min_{\phi\in U}\|J_{\widehat q}^E w+A_{\widehat q}\phi\|^2 .
\]
右端是规变后链接图的微分范数平方取最小。反射连同相应边的取逆为等距映射，顶点表反射保留 \(U\)，故这个最小值也反射不变。两矩阵使用同一个边正交变换，因而 \(\mathfrak F\) 对每个 \(q_i\) 独立偶对称。求二次系数只须处理一个方向有背景的情形。

固定轴 \(j\)，令 \(q=t a\)，其中 \(a_i=0\) 当 \(i\ne j\)。此时原场平坦，各圈互相可交换。对每个 \(p\ne0\) 取
\[
 U_i=\operatorname{Ad}(e^{q_i}),\qquad
 d_i=I-e^{{\rm i}p_i}U_i,\qquad
 \Delta_q(p)=\sum_i d_i^*d_i .
\]
三矩阵 \(d_i\) 可同时酉对角化。规方向 \(A_{\widehat q}\) 在此动量上为 \(\phi\mapsto(d_i\phi)_i\)。以右平移至单位元的边变化量 \(b=J_{\widehat q}^E w\) 计算，单位面在平坦点的微分为
\[
     b_i+e^{{\rm i}p_i}U_i b_j-e^{{\rm i}p_j}U_j b_i-b_j
                  =d_j b_i-d_i b_j .
\]
此处 \(i,j\) 在单面公式中遍历不同方向。因面价是弦距平方的一半，Hessian 的型就是上述面微分的范数平方和。逐颜色对角化给
\[
  \sum_{i<j}\|d_j b_i-d_i b_j\|^2
     =\sum_i\langle b_i,\Delta_q(p)b_i\rangle
                                  -\left\|\sum_i d_i^* b_i\right\|^2 .
\]
写 \(P\) 为投到 \((\operatorname{im}A_{\widehat q})^\perp\) 的正交投影，\(\boldsymbol\Delta_q\) 为 \(\Delta_q(p)\) 按方向复制三次。设 \(R=P J_{\widehat q}|_{E_p}\)，则
\[
     H(q;p)=R^*\boldsymbol\Delta_q R,\qquad
        g_h(q;p)=R^*R .                                             \tag{C21}
\]
各色的列向量 \((d_i)\) 非零，因为 \(p\ne0\) 且 \(|q|\le c/L^2\)。故 \(P\) 的秩为 \(2d\)，等于 \(\dim_\mathbb C E_p\)。由 \(g_h(q;p)\) 的正定性，\(R g_h(q;p)^{-1/2}\) 是 \(E_p\) 到投影像的酉同构。于是 \(Y(q;p)\) 的谱精确为 \(\Delta_q(p)\) 的每个颜色特征值各两份。这里仅对平坦的单轴背景用同谱，未把一般非交换背景当作平坦场。

令 \({\rm i}\lambda_\alpha\) 为 \(\operatorname{ad} a_j\) 在复化李代数中的特征值，按重数计。则
\[
 \begin{split}
 \mathfrak F(ta)
     &=\sum_{p\ne0}\sum_{\alpha=1}^d
                      \omega(\ell(p+t\lambda_\alpha\hat j)),\\
 \sum_\alpha\lambda_\alpha^2
     &=\|\operatorname{ad}a_j\|_{\rm HS}^2=c_{\rm ad}|a_j|^2 .
 \end{split}                                                        \tag{C22}
\]
正交补的两份极化和 \(\mathfrak F\) 的 \(1/2\) 抵消。对 \(\ell\) 求一、二阶导数分别为 \(2\sin p_j,2\cos p_j\)，取二阶 Taylor 系数即得 (C20)。在 (C22) 中始终排除**原动量** \(p=0\)。若把它也纳入，\(\omega(\ell(t\lambda_\alpha\hat j))\) 可产生 \(|t|\) 首项，那些自由度属于慢空间。

(C16)–(C22) 是原电核二次项与冻结快能量的系数核查。它们单独不控制非冻结磁项、慢态截断误差或其他中心井的贡献。

## 4　逐个动量的抵消，不需要先对格方向平均

还可在每个 \(p\ne0\) 独立验算 (C19)。令
\(w_p=\sum_i\sin(p_i)a_i\)，记 \(E_p^{\rm sp}\) 为相同横向条件下的无颜色空间，复维数为 2。\(E_p=E_p^{\rm sp}\otimes\mathfrak g_{\mathbb C}\)。则有
\[
 \begin{split}
 H_1(a;p)&=-2{\rm i}\,I_{E_p^{\rm sp}}\otimes\operatorname{ad}w_p,\\
 \operatorname{Tr}H_1(a;p)&=0,\qquad
 \operatorname{Tr}\big(H_1(a;p)^2\big)=8c_{\rm ad}|w_p|^2 .
 \end{split}                                                        \tag{C23}
\]
并有逐频的精确抵消
\[
 \boxed{\quad
 \operatorname{Tr}_{E_p}\big(H_2(a;p)+\ell(p) M_h(a;p)\big)
             =2 c_{\rm ad}\sum_i\cos(p_i)|a_i|^2 .
 \quad}                                                             \tag{C24}
\]
其中 \(H_1,H_2\) 仍为对任意背景方向 \(a\) 的原磁 Hessian 系数。即使 \(a_i\) 之间不对易，两式仍成立。

先取 \(a_i=t_i X\)，\(X\in\mathfrak g,\ t_i\in\mathbb R\)。该方向上的所有背景 \(q=s a\) 都平坦，(C21) 及其证明同时适用于三根共线分量。令 \(R_s\) 暂记该式中的 \(R\)。在 0 点 \(R_0\) 为原 \(E_p\) 的嵌入，\(\boldsymbol\Delta_0=\ell I\)。因此
\[
 H(s a;p)=\ell g_h(s a;p)+
                R_s^*(\boldsymbol\Delta_{s a}-\ell I)R_s .
\]
对 \(s\) 求一次导数，\(d g_h|_0=0\)，其余只需对 \(\boldsymbol\Delta\) 求导。单方向
\(d_i^*d_i=2I-e^{{\rm i}p_i}e^{s\operatorname{ad}a_i}
               -e^{-{\rm i}p_i}e^{-s\operatorname{ad}a_i}\)，
故所得为 (C23)。通过单轴方向的线性组合即对一般 \(a\) 有效，两个迹由反对称性和颜色 Casimir 得到。

对同一共线背景，(C21) 给
\[
       \operatorname{Tr}_{E_p}(g_h^{-1}H)=
                          2\operatorname{Tr}_{\mathfrak g_\mathbb C}\Delta_{s a}(p).
\]
取 \(s^2\) 系数，左侧为 \(\operatorname{Tr}(H_2+\ell M_h)\)，右侧为 (C24) 右端。要从共线方向推出任意 \(a\) 的二次迹，注意两边均是实值的同时共轭不变二次型。任一对颜色之间的实不变双线性型是给定内积的倍数。事实上，对应线性算子与全部 \(\operatorname{ad}X\) 交换，对称部分的特征子空间都是理想。若反对称部分为 \(K\)，则
\(\operatorname{ad}(KX)=K\operatorname{ad}X\)。
左端反对称，右端为两个可交换反对称算子的乘积而对称，故二者为零。因中心为零，\(K=0\)。因此差二次型只能写作 \(\sum_{ij}b_{ij}\langle a_i,a_j\rangle,\ b_{ij}=b_{ji}\)。它在所有 \(a_i=t_iX\) 为零，迫使每个 \(b_{ij}=0\)。这证明了 (C24)。

将 \(D_h|_{E_p}=\ell I\) 和上述恒等式代入 (C19)，利用
\(\int(\ell+\ell_s)^{-2}d\nu(s)=-\omega''(\ell)\)，单个动量的贡献为
\[
 {\mathfrak F}_{2,p}(a)=c_{\rm ad}
       \left[\omega'(\ell)\sum_i \cos(p_i)|a_i|^2
                         +2\omega''(\ell)|w_p|^2\right].            \tag{C25}
\]
这与直接取单轴频率和的推导相符。逐频公式保留 \(w_p\) 中的交叉项。在全部 \(p\ne0\) 求和时才由逐方向反号配对消去，得到 (C20)。
