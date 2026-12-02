# 单空间格点周期 Wilson 转移的九个零动量分量

三维周期空间各方向只取一个格点，离散欧氏时间仍保留任意多层。\(SU(2)\) 的三条空间自环 \(U_1,U_2,U_3\) 产生三张磁面，每面都是两个 holonomy 的群交换子。取各向同性裸系数 \(\beta\)，每条时间卷积按其平凡表示本征值归一，每张磁面使用归一化迹缺额。在规范不变、立方标量、三个空间一形式中心变换均为偶的共同扇区内，将转移本征值降序编号为 \(\lambda_0,\lambda_1,\ldots\)。令 \(\epsilon=\beta^{-1/3}\)。对每个固定 \(j\) 存在有限常数 \(C_j\)，使充分大 \(\beta\) 上 \(\lambda_j\ge1-C_j\epsilon\)。首个标量能隙以格点时间步计，具体有
\[
 \limsup_{\beta\to\infty}\beta^{1/3}
       \left[-\log\frac{\lambda_1}{\lambda_0}\right]
 \le \frac{3953+\sqrt{1090182}}{432}=11.567402\ldots .       \tag{1}
\]
这个结果来自八个中心构型附近的试探函数。后续推导已控制沿平坦谷外逃的低态，证明本几何全部固定低能级的极限，并把缩放隙夹在 \(0.38649\) 与 \(5.28017\) 之间。此空间盒的物理边长只有一个格距，恢复物理单位时还要将格点能隙除以 \(a_t\)。[后续的双侧界与定位证明](periodic_zero_limit.md) · [离散时间单个独立方环的不同极限](ring_doubling.md) · [Lüscher 的周期小体积谱研究](https://doi.org/10.1016/0550-3213(83)90436-4)

## 实际转移与平坦构型

把 \(SU(2)\) 认作单位四元数 \(u=(u_0,\mathbf u)\)。取单位三球度量，纯虚四元数 \(X\) 的范数满足 \(\|X\|^2=-\operatorname{ReTr}(X^2)/2=|\mathbf X|^2\)，\([X,Y]=2\mathbf X\times\mathbf Y\)。记群交换子为 \([u,v]_{\rm gr}=uvu^{-1}v^{-1}\)，\(p(u)=1-u_0\)。在 \(L^2(SU(2)^3)\) 的同时共轭不变子空间上
\[
 W(U)=\sum_{i<j}p([U_i,U_j]_{\rm gr}),\quad M=e^{-\beta W/2},\quad
 T_\beta=MD_\beta M,\qquad
 D_\beta f(U)=\mathbb E f(U_1e^{Y_1},U_2e^{Y_2},U_3e^{Y_3}).
\]
三个增量独立，各 \(e^{Y_i}\) 的 Haar 密度正比于 \(e^{\beta\operatorname{ReTr}(e^{Y_i})/2}\)。原始每层还存在唯一一条动态时间边 \(v\)，它在相邻层之间对三个上层自环同时共轭。其 Haar 积分恰为 Gauss 投影，在上述子空间为恒等算子。三个中心 \(\{\pm1\}^3\) 分别乘相应空间链接，空间立方群通过坐标置换和反向取逆作用。这些操作均与转移对易。\(D_\beta\) 的自旋 \(l/2\) 单边本征值为 \(I_{l+1}(\beta)/I_1(\beta)>0\)。因而 \(T_\beta\) 是正、单射的紧收缩，满足 \(0\le T_\beta\le I\)。其核严格正，唯一正真空具有全部列出的对称性。[Wilson 的有限转移](https://doi.org/10.1007/BF01614090) · [十月源码中的定向面与归一化作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33) · [Wilson 时间角色系数](colour.md)

逐项相乘四元数，或将 \(\mathbf v\) 绕 \(\mathbf u\) 旋转两倍类角，有全群恒等式
\[
 p([u,v]_{\rm gr})=2|\mathbf u\times\mathbf v|^2.              \tag{2}
\]
相互对易的三元组给一整个平坦集。特别地，有八个中心点 \(z=(z_1,z_2,z_3)\)，每个 \(z_i=\pm1\)。在其中任意点写 \(U_i=z_i e^{\epsilon X_i}\)，\(X_i\in\mathbb R^3\)。令 \(\operatorname{sinc}(t)=\sin(t)/t\)。式 (2) 给
\[
 \epsilon^{-1}\beta W
   =2\sum_{i<j}\operatorname{sinc}^2(\epsilon|X_i|)
                 \operatorname{sinc}^2(\epsilon|X_j|)
                  |X_i\times X_j|^2
   \ \longrightarrow\ V(X)=\tfrac12\sum_{i<j}\|[X_i,X_j]\|^2 .
 \tag{3}
\]
收敛在每个固定紧集上一致。三个独立的李代数向量一共九个实分量，规范约束作用为颜色空间中的同时旋转。周期小体积的哈密顿研究也把这九个分量及八个中心点联系起来。按通常的基本表示归一化，裸系数满足 \(\beta=4/g_0^2\)，这里的 \(\beta^{-1/3}=4^{-1/3}g_0^{2/3}\) 与小体积研究中的指数相呼应。本文的系数取自单格离散时间 Wilson 转移。[van Baal 的周期真空谷及九个零模](https://www.sciencedirect.com/science/article/abs/pii/0920563288900813) · [原始 \(SU(2)\) 迹的固定 GitHub 实现](https://github.com/claudio-bonati/yang-mills/blob/c402df8d7f2909a60d9cdde948fdaabcefd76fb8/include/su2.h#L613-L616)

## 局部试探二次型与极小极大原理

取 \(\phi\in C_c^\infty(\mathbb R^9)\)，要求它在颜色同时旋转及空间坐标的有符号置换下不变。在八个不交的小邻域都放置同一个 \(\phi(X)\)，邻域外取零，得到 \(F_{\epsilon,\phi}\)。每份共同乘 \(c_\epsilon=[(2\pi^2)^3/(8\epsilon^9)]^{1/2}\)。单链接 Haar 在此坐标的密度是 \(\epsilon^3\operatorname{sinc}^2(\epsilon|X_i|)/(2\pi^2)\)。于是试探向量的 Gram 矩阵收敛至普通 \(L^2(d^9X)\) Gram 矩阵。中心群恰好置换八份波包，试探严格中心偶。

记 \(f=F_{\epsilon,\phi}\)。对任意有限组这样的试探及其线性组合，有
\[
 \lim_{\beta\to\infty}\epsilon^{-1}
 \langle f,(I-T_\beta)f\rangle
  =Q(\phi)=\int_{\mathbb R^9}
     \left(\tfrac12|\nabla\phi|^2+V|\phi|^2\right)d^9X .       \tag{4}
\]
首先用精确分解 \(I-T_\beta=(I-M^2)+M(I-D_\beta)M\)。式 (3) 使第一项在缩放后趋于势能，且 \(\|(1-M)f\|=O(\epsilon)\)。为计算动能，以右移的生成元 \(R_{ia}\) 记三个链接的九个单位方向导数，\(R_Y=\sum_{i,a}Y_{ia}R_{ia}\)。群上单位右移和二阶 Taylor 公式给
\[
 \begin{aligned}
 \langle f,(I-D_\beta)f\rangle&=\tfrac12\mathbb E
       \|f(\,\cdot\,e^Y)-f\|_2^2,\\
 \|f(\,\cdot\,e^Y)-f-R_Y f\|_2
    &\le\tfrac12\|R_Y^2 f\|_2
      \le C_\phi |Y|^2\epsilon^{-2},\qquad
 \|R_Y f\|_2\le C_\phi |Y|\epsilon^{-1}.
 \end{aligned}
\]
单链接 \(Y=\theta n\) 的方向均匀，角密度正比于 \(\sin^2\theta e^{-\beta(1-\cos\theta)}\)。以 \(x=\sqrt\beta\,\theta\) 换元，\(1-\cos\theta\ge2\theta^2/\pi^2\) 给出高斯支配。故 \(\mathbb EY_{ia}Y_{jb}=\delta_{ij}\delta_{ab}\beta^{-1}(1+o(1))\) 且 \(\mathbb E|Y|^m=O(\beta^{-m/2})\) 对固定 \(m\) 成立。平方 Taylor 余项和交叉项的期望分别为 \(O(\epsilon^2)\)、\(O(\epsilon^{3/2})\)。群上导数在每个有界的 \(X\) 邻域内满足 \(\epsilon R_{ia}=\partial_{X_{ia}}+O(\epsilon)\cdot\nabla_X\)，从而 \(\epsilon^2\sum\|R_{ia}f\|^2\to\int|\nabla\phi|^2\)。这给出未插入 \(M\) 的动能极限及 \(\|(I-D_\beta)^{1/2}f\|=O(\sqrt\epsilon)\)。又因 \(\|(I-D_\beta)^{1/2}\|\le1\)，将 \(f\) 改成 \(Mf\) 仅令动能变化 \(O(\epsilon^{3/2})\)。极化给出整个有限试探矩阵的极限。

在上述不变函数的 Friedrichs 二次型域内，记 \(e_j=\inf_{\dim S=j+1}\sup_{\phi\in S}Q(\phi)/\|\phi\|^2\)，编号从零开始。光滑紧支撑的不变函数在二次型范数下稠密，可先作通常的截断和光滑化，再对紧对称群平均。由 (4) 的有限矩阵收敛与极小极大原理，
\[
 0\le\limsup_{\beta\to\infty}\epsilon^{-1}(1-\lambda_j)
 \le e_j,\qquad
 \limsup_{\beta\to\infty}\epsilon^{-1}
      [-\log(\lambda_j/\lambda_0)]\le e_j .                  \tag{5}
\]
第二式用到 \(\lambda_0\le1\) 与 \(\lambda_j\to1\)。任意数目的线性独立试探可显式取为同一光滑径向截断乘 \(1,|X|^2,\ldots,|X|^{2j}\)，支撑到中心的距离均为 \(O_j(\beta^{-1/3})\)。式 (5) 只要求试探能量受控。若要取等号，必须另行排除对易平坦谷等区域带来的更低阶态。两条 Ritz 能量上界也不能相减来给谱隙上界。

## 两个九维径向试探

设 \(\nu=9/2,\ t=\alpha|X|^2\)，取单位高斯 \(\phi_0=(\alpha/\pi)^{9/4}e^{-t/2}\) 及首个径向激发 \(\phi_1=(t-\nu)\phi_0/\sqrt\nu\)。这两个试探可先乘半径 \(R\) 的光滑截断，先取格点极限再令 \(R\to\infty\)。高斯尾保证各矩阵元收敛。在九维球面上，每对不同坐标平方的平均积为 \(|X|^4/[9(9+2)]\)。由式 (3) 的交叉项计数，\(V\) 的球面平均为 \((4/11)|X|^4\)。\(|\phi_0|^2\) 下 \(t\) 服从形状 \(\nu\)、率参数 1 的 Gamma 分布，积分给出正交归一基的 Ritz 矩阵
\[
 H(\alpha)=
 \begin{pmatrix}
  9\alpha/4+9/\alpha^2 & \sqrt{9/2}\,(-\alpha/2+4/\alpha^2)\\
  \sqrt{9/2}\,(-\alpha/2+4/\alpha^2) & 13\alpha/4+21/\alpha^2
 \end{pmatrix}.                                               \tag{6}
\]
在 \(\alpha=2\) 时它对角化，给 \(e_0\le27/4,\ e_1\le47/4\)。选 \(\alpha=9/4\)，矩阵的较大特征值即 (1) 的常数。这是当前两维试探空间给出的一个显式选择。

## 有限裸耦合的有理证书

还可以不取极限而直接下界 \(\lambda_1(T_\beta)\)。令 \(s_i=|\operatorname{Im}U_i|^2=\sin^2\theta_i,\ z=\alpha\beta^{2/3}\)，在全群取两个中心偶、规范与立方群不变的光滑函数 \(e^{-u/2}\) 及 \((u-\nu)e^{-u/2}\)，其中 \(u=z\sum_i s_i\)。对它们的每个线性组合 \(f\) 和任意 \(\eta>0\)，有
\[
 \langle f,(I-T_\beta)f\rangle
 \le \beta\int W|f|^2+
  (1+\eta)\tfrac{\sigma_\beta^2}{2}\int|\nabla f|^2+
  (1+\eta^{-1})\tfrac{\beta^2}{4}\int W^2|f|^2,\qquad
 \sigma_\beta^2=\mathbb E\theta^2/3
     \le \beta^{-1}+\frac{15}{8\beta^2}.                      \tag{7}
\]
各积分均取三链接 Haar 概率。沿右移路径用 Cauchy–Schwarz 得 \(\langle f,(I-D_\beta)f\rangle\le\tfrac12\mathbb E\|R_Yf\|^2\)。对 \(\|(I-D_\beta)^{1/2}Mf\|\) 将 \(Mf=f+(M-I)f\) 展开，用 \(|1-M|\le\beta W/2\) 得 (7)。给出 \(\sigma_\beta^2\) 有理上界时，令 \(p=1-\cos\theta\)。它的概率律是把形状 \(3/2\)、率 \(\beta\) 的 Gamma 分布用递减因子 \(\sqrt{(2-p)_+}\) 再加权，故 \(\mathbb Ep\le3/(2\beta)\)、\(\mathbb Ep^2\le15/(4\beta^2)\)。由 \(\arcsin^2 x\) 的非负 Taylor 系数，在 \(0\le x\le1\) 其 \(x^2\) 后的项至多为 \((\pi^2/4-1)x^4\)。取 \(x=\sqrt{p/2}\)、\(\pi^2<10\) 即得所列常数。

给定三个 \(s_i\)，颜色轴独立且在二球面上均匀。写 \(A=(s_1s_2,s_1s_3,s_2s_3)\)，角平均恰为
\[
 \overline W=\tfrac43\sum_a A_a,\qquad
 \overline{W^2}=\tfrac{32}{15}\sum_a A_a^2+
                         \tfrac{32}{9}\sum_{a<b}A_a A_b .
\]
Haar 下的 \(s_i\) 独立服从 \(\operatorname{Beta}(3/2,1/2)\)。令 \(v_i=z s_i\)，则 \(\sum_i(\partial_{\theta_i}u)^2=4z\sum v_i-4\sum v_i^2\)。式 (7) 的两个矩阵于是只含至多六阶的一维矩的乘积。脚本用相同的正因子归一，各矩可写成
\[
 J_m(z)=\frac1{\Gamma(3/2)}\int_0^z v^{m+1/2}e^{-v}(1-v/z)^{-1/2}\,dv .
\]
在 \(v\le z/2\) 把最后一个因子展开到三阶，余项介于零与 \(2(v/z)^4\) 之间。将多项式延伸到无穷引入的尾部，可用 \(e^{-z/4}2^{m+j+3/2}(3/2)_{m+j}\) 界住第 \(j\) 个单项式的未加系数积分。奇异端区 \(v\ge z/2\) 的原积分至多为 \(4z^{m+2}e^{-z/2}\)（\(z\ge1\)）。代码再用 \(e^{-a}\le32!/a^{32}\) 将每个端点向外放宽为有理数。对 \(\beta=h^6,\alpha=9/4,\eta=1/h\)，用正对角元素及正行列式验证二阶矩阵 \(C\epsilon\,\mathrm{Gram}-H_{\rm upper}\) 正定。下表均是这一有理不等式给出的实际有限转移界。

| \(\beta\) | \(\beta^{1/3}(1-\lambda_1)\) 的严格上界 | \(\lambda_1\) 的严格下界 |
| ---: | ---: | ---: |
| 15,625 | 15.233 | \(9767/25000\) |
| 1,000,000 | 13.303 | \(86697/100000\) |
| 64,000,000 | 12.411 | \(387589/400000\) |
| \(10^{12}\) | 11.733 | \(9988267/10000000\) |

复算还以有理单位四元数直接检查 (2)，并以符号积分验证 (6) 的全部矩阵元。[有理证书及精确 Gaussian 矩阵](periodic_zero_modes.py)

~~~bash
python3 -B -m scalar.periodic_zero_modes
~~~

十月构造的格点周期边长始终为四的倍数。这里的单点周期空间保留了三条自环及其全部交换子面，显示改变块的空间边界会引入能量随裸耦合降低的标量态。在原构造的增长体积上，还需要对相同对称扇区作独立的低能控制。[构造的格点周期](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L73-L76)
