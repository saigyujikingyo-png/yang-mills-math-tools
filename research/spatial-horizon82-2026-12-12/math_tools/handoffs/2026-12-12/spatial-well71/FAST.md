# 中心图上的两套尺度和非零动量

固定紧连通单 Lie 群和忠实酉表示，群度量、原 Gauss 转移 \(T_\beta\) 和电归一见 [TRANSFER (1002)–(1003)](../small-flat71/TRANSFER.md)。三个周期 \(4\le L_i\le L\le\beta^{1/100}\)，\(V=\prod L_i\)。不要求周期之比有界。取
\[
 \tau=\beta^{-1/2},\qquad R_*=\beta^{-1/4},
 \qquad \kappa=(\beta V)^{-1/3},\qquad \Lambda=\lambda_{\rm osc}.
 \tag{1}
\]
常数可依群和度量。所有比较均在真转移上做，先不除首值。

## 1　尺度与磁型

对任一个中心井用 [FRAME (S2)–(S4)](../small-frame71/FRAME.md) 作根切片。切片上的剩余规变为同时共轭。取其诱导实内积和 Lebesgue 体积，原波函数乘根切片密度的平方根。切片变量及缩放为
\[
 y_{\ell,i}=q_i+h_{\ell,i},\qquad
 q_i=\kappa x_i,\quad h=\tau z\in E',
 \qquad \|y\|^2=V\kappa^2|x|^2+\tau^2\|z\|^2 .
 \tag{2}
\]
\(E'\) 是各分量和为零的无散度空间，维数 \(2d(V-1)\)。再乘常数 Jacobian 的平方根。原切片半径 \(R_*\) 内的函数延零到
\[
 {\cal H}=L^2(\Omega_\beta)\otimes L^2(E'),\qquad
 \Omega_\beta=\{x:\sqrt V\,\kappa|x|<R_*\}.
\]
这张球的半径至少为 \(\beta^{1/12}/\sqrt L\)，趋向无穷。切片上方差为 \(\tau^2\) 的各向同性高斯卷积，化成两空间分别以 \(\kappa\)、1 为方差的积卷积。其常值端方差正是 \(\tau^2/(V\kappa^2)=\kappa\)。

写 \(S\) 为未乘 \(\beta\) 的空间作用。记 \(D=d_1^*d_1|_{E'}\)，其中 \(d_1\) 是按有向边界取和的线性格旋度。记 \(M_1(q)\) 是对 \(h\) 的 Hessian 在 \(q=0\) 处沿 \(q\) 的一阶改变量。在整张球内
\[
 \begin{split}
  \beta S(e^y)
   &=W_\kappa(x)+\tfrac12 z^*Dz+\tfrac12 z^*M_1(q)z+{\cal E},\\
  W_\kappa(x)&=\kappa^{-3}
    \sum_{i<j}s(e^{\kappa x_i}e^{\kappa x_j}
                          e^{-\kappa x_i}e^{-\kappa x_j}),\\
  \|M_1(q)\|&\le C |q|,\qquad
  |{\cal E}|\le C(|q|^2\|z\|^2+\tau\|z\|^3).
 \end{split} \tag{3}
\]
常系数项用 \(\kappa^{-3}=\beta V\)。在任意常值背景对 \(h\) 的一阶项严格为零，因为各方向的导数对格平移不变。在零场单面 Hessian 为边界和的范数平方。每面只有四根边、每边只见四张空间面，所以各阶 Taylor 余项只需把面上局部范数的相应次方求和。由此得到 (3) 的体积无关常数。在同时共轭下 \(M_1\) 等变。

对 \(p_i=2\pi j_i/L_i\) 记 \(\ell_p=\sum_i4\sin^2(p_i/2)\)。\(D\) 的谱为每个 \(p\ne0\) 的 \(\ell_p\)，重数 \(2d\)。这是对离散梯度的正交补取旋度后所得，实维数由共轭动量成对计入。因此 \(c/L^2\le D\le12\)。记 \(Z(z)=z^*Dz\)，(3) 的最后两项绝对值之和至多为 \(C R_* L^2 Z\)。

## 2　高斯比较的相对尺度

写 \(g_s\) 为协方差 \(s^2 I\) 的高斯核。定义
\[
 A_\kappa=e^{-W_\kappa/2}\,g_{\sqrt\kappa}\,e^{-W_\kappa/2}
  \quad\text{限制在 }\Omega_\beta,\qquad
 B_D=e^{-Z/4}g_1 e^{-Z/4}.
 \tag{4}
\]
前者是 [低频离散算子](../small-valley71/OSCILLATOR.md)，范数至多 1。后者逐坐标是 Mehler 核。对单一 \(\ell>0\)，置
\[
 \cosh\omega=1+\ell/2,\qquad b_\ell=\sinh\omega.
\]
核为 \((2\pi)^{-1/2}\exp[-\cosh\omega\,(u^2+v^2)/2+uv]\)。代入 Hermite 生成函数，以 \(e^{-b_\ell u^2/2}\) 为基态，每阶本征值为 \(e^{-(k+1/2)\omega}\)。因此
\[
 \|B_D\|=\Lambda=\exp\Big[-d\sum_{p\ne0}\omega(\ell_p)\Big],\qquad
 B_D|_{\psi^\perp}\le (1-c/L)\Lambda I ,
 \tag{5}
\]
其中 \(\psi\) 是正的二范数归一积基态，对同时共轭不变。其平方为协方差 \((2\sinh\omega(D))^{-1}\) 的高斯，协方差范数至多 \(CL\)。

若 \(0\le t\le1/2\)，用 \(\ell\omega'(\ell)\le1\) 得
\[
 \| B_{(1-t)D}\|\le e^{CVt}\Lambda .
 \tag{6}
\]
在两端还可各乘 \(\|z\|^k\) 或 \(\|z'\|^k\)，总次数 \(m\) 固定，范数至多
\(C_m(L\sqrt V)^m e^{CVt}\Lambda\)。只要将每侧再让出 \(cZ/V\) 到乘子，用 \(Z\ge c\|z\|^2/L^2\) 取逐点上端。以下 \(t\le C R_*L^2\)，故 \(Vt=o(1)\)。控制相对范数要保留 (6) 的 \(\Lambda\)，它本身可随体积指数变小。

## 3　压在快基态的一阶项

令 \(u\in{\cal H}\) 是原图内归一化后的延零函数，仍满足同时共轭约束，记根切片及缩放的等距映射为 \(\mathcal U\)。定义 \(C_1\) 在球内为乘子 \(z^*M_1(\kappa x)z/4\)。把后式延至所有 \(z\)，其 \(x\) 仍在 \(\Omega_\beta\)。置 \(A=A_\kappa\otimes B_D\)。有
\[
 \left|\langle {\cal U}^{-1}u,T_\beta{\cal U}^{-1}u\rangle
        -\langle u,(A-C_1 A-A C_1)u\rangle\right|
       \le C L^{10}\beta^{-1/2}\Lambda\|u\|^2 .
 \tag{7}
\]

先只替换电核。由 [窄核 (S22)](../small-frame71/NARROW.md)，对称差的绝对值受两宽度高斯差
\[
 D_0=(1+a)g_{\tau(1+b)}-(1-a)g_{\tau(1-b)}
\]
逐点控制，\(0\le a\le C L^4R_*^2,\ b\ge0\)。整切片上 \(D_0\) 逐点非负，而以 Fourier 变换看，二次型 \(D_0\preceq 2a g_\tau\)。前一性质用于取绝对值，后一性质再用于两端同乘实际磁权的 \(|u|\)。由 (3) 磁权至多 \(e^{-W_\kappa/2}e^{-(1-t)Z/4}\)，(6) 给 \(C L^4R_*^2\Lambda\) 的相对差。这里从未用 \(D_0\succeq0\) 的型断言。

再展开两端磁权。对两端合并的指数，用
\(|e^v-1-v|\le |v|^2 e^{|v|}/2\)，也可先对余项取一次积分差，留下 \(C_1\) 的线性项。核余项逐点至多为软化后的积核乘
\[
 C\sum_{z_*=z,z'}\left[
 R_*^2(\|z_*\|^2+\|z_*\|^4)+\tau\|z_*\|^3\right].
\]
由 (6) 和 \(R_*^2=\tau,\ (L\sqrt V)^4\le L^{10}\) 得 (7)。此证明对混合矩阵元也可用极化。

在全张量空间上令 \(\mathcal P=I\otimes|\psi\rangle\langle\psi|\)。由 (6)
\[
 \|C_1 A\|+\|A C_1\|\le C R_* L^5\Lambda,\qquad
            {\cal P}C_1{\cal P}=0 .
 \tag{8}
\]
第二式对每个 \(x\) 成立。压缩后只剩 \(\mathfrak g^3\) 的一个同时共轭不变线性泛函。因 \([\mathfrak g,\mathfrak g]=\mathfrak g\)，它恒为零。故即便 \(\beta^{-1/4}\) 大于目标能量 \(\kappa\)，也没有该量级的对角费。

把 \(\bar u=(I\otimes\langle\psi|)u\) 写作慢变量函数，\(u^\perp=u-\bar u\otimes\psi\)。在 (8) 的混合项用 \(2ab\le\delta a^2+\delta^{-1}b^2\)，取 \(\delta\) 为 (5) 的相对隙的固定小倍数，快补空间对角项同样被吸收。得
\[
 \frac{\langle {\cal U}^{-1}u,T_\beta{\cal U}^{-1}u\rangle}{\Lambda}
  \le\langle\bar u,A_\kappa\bar u\rangle
    +(1-c/L)\|u^\perp\|^2+C L^{11}\beta^{-1/2}\|u\|^2 .
 \tag{9}
\]
这里用 \(R_*L^6=o(1)\)，且
\(
 L^{11}\beta^{-1/2}/\kappa\le L^{12}\beta^{-1/6}=o(1).
\)

反向测试取固定有限维同时共轭不变的紧支光滑函数族 \(\varphi(x)\)，在 \(z\) 端乘 \(\psi\) 后截在 \(\tau\|z\|\le c_0 R_*\)，\(0<c_0<1/2\) 固定。对大 \(\beta\) 支撑在原图内。由 (5) 的高斯矩母函数，删去部分的范数为 \(O(\exp[C V-c\beta^{1/2}/L])\|\varphi\|\)。用 (7)–(8) 在已替换的算子上去截断，不支付原转移的绝对范数。原 Rayleigh 分子除 \(\Lambda\) 后为
\[
               \langle\varphi,A_\kappa\varphi\rangle
                    +o(\kappa)\|\varphi\|^2 .                    \tag{10}
\]
全部常数对给定有限维族统一。
