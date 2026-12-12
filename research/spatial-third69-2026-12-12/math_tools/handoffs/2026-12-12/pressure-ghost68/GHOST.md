# 变换后的规范行列式和 Haar 体积

用 [SQUARE](SQUARE.md) 的记号，设 \(\beta^{1/4}\le m\le c_0\sqrt\beta\)，四条偶周期在 \([m,2m]\)，\(N\) 是四维点数。令
\[
 T(\xi)=\xi+\tau v(\xi),\quad Y=Rv(\xi),\quad
             y=\tau R T(\xi)=\tau Z+\tau^2Y .
\]
\(v:E\to E\) 为二次齐次映射，与原扭转平移等变。它在标准 Gaussian 下均值为零，因为高模 \(E\) 没有不动向量。假设 \(Y_e\) 的任意固定矩有逐位置、逐色的一致上端。取截断权 \(0\le w\le1\)，使
\[
  \mathcal D=\{w>0\}\subseteq
        \{\|y\|_4\le\delta_a,\ \|\tau Dv\|\le1/2\},\qquad
             E_\gamma(1-w)\le C_a e^{-c_a/\tau^\epsilon}
\]
对某个固定 \(\epsilon>0\) 成立。可用满足同一条件的其他超多项式小尾。取 \(\delta_a\) 如 (5)。按 [VOLUME (29)](../variance62/VOLUME.md) 写
\[
   F_J(T)=j_b(y)=
       \sum_e \log|\det J_{y_e}|+\log\det(I+L(y)),\qquad
   B_J=F_J(T)-\tau^2 J_{b,2}(Z),
\]
其中 \(J_{b,2}\) 是 \(j_b\) 的二次齐次项。结论为
\[
    \boxed{\quad |E_\gamma w B_J|
                   +E_\gamma w\|\nabla_\xi B_J\|_2^2
                        \le C_a N\tau^4.\quad}                     \tag{7}
\]
两项也可以除以 \(E_\gamma w\)。梯度作用于 \(B_J\)，没有对 \(w\) 微分。截断本身的 Fisher 项由选择截断的步骤另行支付。这里只需上述等变性、二次性、逐点矩和支持条件。速度的散度与输出频率分配不用于 (7)。

## 1　前三个迹的局部估计

把 \(U(y)\) 沿边延拓到全顶点，写 \(L=\Lambda H U\Lambda^{-1}\)。在有限次数 \(j=1,2,3\) 的迹中消去相似因子后，展开成有限个方向和颜色分量。相应边位置 \(x_1,\ldots,x_j\) 的系数绝对值由
\[
                 C_a \prod_{\nu=1}^j h_3(x_\nu-x_{\nu+1}),
                         \qquad x_{j+1}=x_1                          \tag{8}
\]
控制，因每根边只用其两端点。固定任一位置对其余位置求和，(3) 给统一常数。每个位置还乘一个 \(U\) 的局部系数，它在小球中为 \(O_a(|y_e|)\)，固定阶导数一致有界。指数 Haar 对数项直接按单位置计。

令 \(J_{\le3}\) 表示保留前三个迹及全部边 Haar 的函数。它与 \(j_b\) 在三阶内的齐次部分相同。常值项为零，一次项在 \(E\) 上由平移不变性为零。其余两项记为 \(J_2,J_3\)，其中 \(J_2=J_{b,2}\)。由 (8) 逐乘积 Taylor 展开，
\[
 \begin{split}
  |J_{\le3}(y)-J_2(y)-J_3(y)|&\le C_a\|y\|_4^4,\\
  |(J_{\le3}-J_2)'(y)[d]|&\le C_a\|y\|_4^2\|d\|_2 .                \tag{9}
 \end{split}
\]
第一行的四次余项用 \((\sum_{\nu\le3}|y_{e_\nu}|)^4\) 控制。第二行用两份 \(y\) 和一份 \(d\)，在 (8) 的非负权重上分别用四、四、二次 Hölder。各单位置边缘之和由 (3) 统一控制。同理 \(J_2(y)=\langle y,A_b y\rangle\) 可取自伴、平移等变的 \(A_b\)，\(\|A_b\|\le C_a\)。

将四次起的对数迹尾记为 \(J_{\ge4}\)。由 (6) 和级数微分，
\[
 |J_{\ge4}(y)|\le C\|L(y)^2\|_{\rm HS}^2,\qquad
 |J_{\ge4}'(y)[d]|\le C_a\|L(y)^2\|_{\rm HS}\|d\|_2 .               \tag{10}
\]
对第二式用迹的循环性，\(j\) 次迹的一阶微分产生的 \(j\) 抵消 \(1/j\)，分出 \(L(y)^2\) 与 \(L'(y)[d]\) 两份 Hilbert–Schmidt 算子，再用 \(\|L\|\le1/2\) 求和。\(L'\) 的 Hilbert–Schmidt 界由 (2) 后的逐行二范数和逐边微分直接得到。

## 2　均值

由 (5)、(9)、(10) 及逐点四次矩，前三个迹的四次余项和整个四次以上迹的绝对期望之和在截断下至多 \(C_a N\tau^4\)。\(J_3(y)-\tau^3J_3(Z)\) 展开后每项至少含一份 \(\tau^2Y\) 与另两份 \(\tau Z\) 或 \(\tau^2Y\)。用 (8) 和逐点三次矩，每项绝对期望总计至多 \(C_aN\tau^4\)。另有
\[
            J_2(y)-\tau^2 J_2(Z)=
                 2\tau^3\langle Z,A_bY\rangle+\tau^4 J_2(Y).        \tag{11}
\]
末项按 \(\|A_b\|\) 即得所需上端。剩余
\(\tau^3(J_3(Z)+2\langle Z,A_bY\rangle)\)
为奇函数，完整 Gaussian 平均为零。其二次矩开根至多 \(C_a N\tau^3\)，由 (8) 和固定点高阶矩可知。对 \(1-w\) 用 Cauchy 即可忽略漏失。故 (7) 的均值成立。这里利用的是完整 Gaussian 的奇对称，并未假设变换后的截断也偶对称。

## 3　梯度和交叉三次式

在 \(\mathcal D\) 上，\(\|\partial_\xi y\|\le C_a\tau m\le C'_a\)。由 (9)、(10) 和 (5)，
\[
  E_\gamma w\left\|\nabla_\xi\big(j_b(y)-J_2(y)\big)\right\|^2
                \le C_a E_\gamma w\big(\|y\|_4^4+
                             \|L(y)^2\|_{\rm HS}^2\big)
                \le C_a'N\tau^4 .
\]
(11) 的末项在 \(\mathcal D\) 上有 \(\|D_\xi Y\|\le C_a m/\tau\)。故 \(\tau^4 J_2(Y)\) 的梯度平方期望至多
\(C_a \tau^6 m^2 N\le C_a' N\tau^4\)。

最后对交叉三次式 \(C(\xi)=\langle R\xi,A_bY\rangle\) 要避免把 \(Dv\) 的最坏算子界直接乘在 \(\nabla J_2(Z)\) 上。取正交坐标使
\[
      Y_e=\sum_{i,j} B_{eij}\xi_i\xi_j,\qquad
              B_{eij}=B_{eji},\quad \sum_i B_{eii}=0 .
\]
由 Gaussian 二次矩，\(2\|B\|_{\rm HS}^2=E_\gamma\|Y\|_2^2\le C_a N\)。\(C\) 的完全对称三阶系数张量 \(D\) 满足
\[
      \|D\|_{\rm HS}\le\|R\|\,\|A_b\|\,\|B\|_{\rm HS}
                                             \le C_a m\sqrt N .
\]
因为未对称化时只是对第一个指标施 \(R^* A_b\)，对称化为正交投影。又 \(\Delta_\xi C\) 是平移不变的线性式，故为零。也即 \(D\) 在任意两指标的收缩均为零。三次式梯度的二次 Gaussian 配对直接给
\[
                E_\gamma\|\nabla C\|^2
                      =18\|D\|_{\rm HS}^2\le C_a m^2 N .
\]
乘 (11) 中 \(4\tau^6\) 即得 (7)。此处允许一般扭转图和全部高模，去掉常值模是线性式消失的关键。

## 4　完整末列的版本

主积分按 [GAUGE §2](../variance62/GAUGE.md) 用 (17) 的简化方阵即可。若直接使用末列 \(\operatorname{Ad}(e^y) J_b|_{E_0}\)，同样结论适用于其相对零点的对数行列式和相应二次齐次项。理由如下。

先把固定的 \(J_b|_{E_0}\) 因子在末列提出，它在相对行列式里消去。逐行乘 \(J_y^{-1}\)，与零点方阵比较并消去 \(E\) 列，剩下作用于 \(W\oplus E_0\) 的恒等加扰动。与 (29) 的差是用
\[
 H_+=\begin{pmatrix}H\\P_{E_0}\end{pmatrix},\qquad
 \Lambda_+=\operatorname{diag}(\Lambda,I_{E_0}),\qquad
 U_+(y)=[\,U(y),\quad
                (J_y^{-1}\operatorname{Ad}(e^y)-I)|_{E_0}\,]
\]
替代 \(H,\Lambda,U\)。两个输入块分别嵌入全顶点和全边坐标再用局部公式。\(P_{E_0}\) 在全边坐标上的块核由 \(C_a/N\) 控制，故 (2) 中 \(H\) 的三阶衰减和 \(\Lambda^{-2}\) 的二阶衰减都适用于增广版本。常值嵌入的 \(2\to4\) 范数至多一。于是 (1)–(11) 的全部证明保留。这个版本不将新二次项混同于 [MASS](../current-audit67/MASS.md) 的原二次项。

若需保留原 \(J_{b,2}\)，新旧二次项之差作为边二次型的核由
\(C_a(N^{-1}1_{x=y}+N^{-1}h_3(x-y)+N^{-2})\)
控制，允许固定邻移。每个新增迹至少含一次常值投影。故算子范数至多 \(C_a m/N\)，由 (2) 中 \(K\) 的再收缩有 \(|E_\gamma(\widetilde J_2-J_2)(Z)|\le C_a\)。在截断下乘上 \(\tau^2\) 后，均值损失至多 \(C_a\tau^2+o(\tau^2)\le C_a' N\tau^4\)，因为 \(N\ge\beta\)。梯度平方损失至多 \(C_a\tau^4 m^4/N\)。因此 (7) 在完整末列下也可原样减去 \(\tau^2 J_{b,2}(Z)\)。
