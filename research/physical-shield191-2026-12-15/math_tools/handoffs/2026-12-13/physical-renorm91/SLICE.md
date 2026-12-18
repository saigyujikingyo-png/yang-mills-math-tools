# 四条近交换整圈的局部坐标与归一因子

本页在 [SUFFIX](SUFFIX.md) 的 \(m\) 层工作。沿用 [HOLONOMY §1–4](HOLONOMY.md) 的群距、指数图和颜色。允许任意固定充分大的 \(A\) 代替 10。记
\[
 n=R d_m=(\log h)^{A+o(1)},\quad V=n^4,\quad
 \epsilon=\beta^{-1/2}\asymp h^{-1/2},\qquad y=2+\log b_m .
\]
对任意固定的 \(C,\gamma>0\)，均有
\(y^C=o(n^\gamma),\ n^C=o(\epsilon^{-\gamma})\)。
以下 \(O(n^C)\) 泛指某个固定多项式界，指数可逐处增大。\(D=\dim G\)。实际粗场记 \(U\)。由 (H3) 的证明，事件
\[
               \max_f q(U_f)\le\epsilon n^5                        \tag{L1}
\]
以外的概率为 \(o(h^{-B})\)，对每个固定 \(B\) 均成立。确实 \(n^{10}/y\gg V\log h\)，而 \(n^5=o(M)\)。下文用到的图中所有场也都在无旗区内。

## 1　有限个图

选有限多个交换四元组 \(g=(g_1,g_2,g_3,g_4)\in G^4\) 作中心。每个图内记
\[
 K=\bigcap_i C_G(g_i),\quad \mathfrak k=\operatorname{Lie}K,\quad k=\dim K ,
 \qquad C(Y)^2=\sum_{i<j}|[Y_i,Y_j]|^2,\qquad Y\in\mathfrak k^4 .
\]
中心、半径 \(\delta>0\) 及下文所有图常数只依赖于 \(G\) 和这些固定选择。可将单位四元组的图加进来。允许 \(K\) 不连通乃至有限。格点坐标取 \(0,\ldots,n-1\)。置
\[
 B_i(Y;x)=\exp(Y_i/n)\,g_i^{\mathbf 1_{x_i=n-1}},\qquad
 T_i^* f(x)=\operatorname{Ad}(g_i)^{\mathbf1_{x_i=n-1}} f(x+e_i).
\]
这里星号在 \(T_i^*\) 专指零背景 \(Y=0\)，伴随另写 \({}^\dagger\)。
令 \(T_i^Y=e^{\operatorname{ad}Y_i/n}T_i^*\)，\(D_Y=(T_i^Y-I)_i\) 从点场至边场，\(d_Y\) 为同样差分的外积从边场至正面。下标 \(*\) 表示 \(Y=0\)。内积均用格点求和。谐点、谐边子空间分别为常值的 \(\mathfrak k,\mathfrak k^4\)。它们的正交补记 \(P,E\)，在 \(T_i^Y\) 正反作用下保持。定义
\[
          \mathcal D=E\ominus D_* P,\qquad \dim\mathcal D=3(DV-k).
\]

可固定充分大的整数 \(b\)，使 (L1) 中每个场均有以下表示，允许若干个图重叠，
\[
 \begin{split}
 U&=\Omega\cdot (\exp Z\, B(Y)),\qquad \Omega\in G^V,\quad Z\in\mathcal D,\\
 |Y|&\le\delta,\qquad C(Y)\le\epsilon n^b,\qquad \|Z\|_2\le\epsilon n^b .
 \end{split}                                                        \tag{L2}
\]
规变惯例是左端乘 \(\Omega_x\)，右端乘 \(\Omega_{x+i}^{-1}\)。同一图中表示唯一到
\((\Omega,Y,Z)\mapsto(\Omega v^{-1},\operatorname{Ad}v\,Y,\operatorname{Ad}v\,Z)\)，\(v\in K\)。

**证明有限维部分。** 固定交换中心，考虑 \(G^4\) 上同时共轭的轨道。在左指数坐标中，轨道切空间为 \((\operatorname{Ad}g_i-I)_i\) 的像，正交于 \(\mathfrak k^4\)。余下的共同正交补记 \(W\)。用共轭方向、\(Y\in\mathfrak k^4\)、\(w\in W\) 作局部坐标，后两者对应 \((\exp w_i\exp Y_i\,g_i)_i\)。微分可逆。四元组两两群交换子的对数在中心处的微分，是由 \(\operatorname{Ad}g_i-I\) 形成的外积。联合对角化可见该微分在 \(W\) 上单射，且像正交于 \(\mathfrak k^6\)。\(w=0\) 时交换子对数全在 \(\mathfrak k^6\)。投影到上述像并用微分连续性可得
\[
 |w|+C(Y)\lesssim \max_{i,j}q([H_i,H_j])
\]
对该中心附近经共轭写成这些坐标的四元组 \(H\) 成立。这里用到
\(\log[\exp a,\exp b]=[a,b]+O((|a|+|b|)|[a,b]|)\)。
例如先用 \(e^{\operatorname{ad}a}b-b\) 的积分式，再在该差为零处展开
\(\log(\exp(b+\mathrm{差})\exp(-b))\)。半径取小使余项可以吸收。

还需一个带常数的唯一性事实。在轨道法向的小指数球内，两组法向代表经某 \(v\in G\) 共轭后相距 \(\eta\)，则 \(v\) 距 \(K\) 至多 \(C\eta\)，两法向坐标在某个距 \(v\) 至多 \(C\eta\) 的 \(K\) 元作用后相距至多 \(C\eta\)。理由是轨道法向指数在零截面的微分可逆，紧轨道给统一小半径和有界逆微分。若小半径下仍有多值，令半径趋零取收敛子列，即与极限点的局部逆矛盾。对两代表作法向投影得轨道脚点距离界，轨道映射在 \(K\) 的正交补上有局部有界逆，再比较法向坐标。相同论证对空间三元组与其稳定子也成立。

以半径小于上述 \(\delta/4\) 的邻域覆盖全部交换四元组，取有限子覆盖。由紧性，交换子充分小者必落在此覆盖中。由 (H4) 的树估计，(L1) 给 \(H_i\) 的交换子 \(O(\epsilon n^7)\)，树规下的场距仅有四条扭转的背景也是 \(O(\epsilon n^7)\) 逐边。把 \(B(Y)\) 作同一树规，其根圈正是 \(\exp Y_i g_i\)，每个面为 \([\exp(Y_i/n),\exp(Y_j/n)]\)，故同样结论成立。共轭对齐，再去掉 \(B(Y)\) 的树规，场已在 \(B(Y)\) 的 \(\epsilon n^{O(1)}\) 邻域内。

**证明格上部分。** 在 \((I,Y,0)\) 处限制点规变对数至 \(P\)。规变微分为 \(-D_Y\)，\(Z\) 微分是 \(\mathcal D\) 的嵌入，\(Y\) 微分在谐边上为每色每方向 \(n(I+O(\delta/n))\)，其中 \(n=\sqrt V/n\)。\(D_*\) 在 \(P\) 上的最小奇异值至少 \(c_g/n\)，由联合扭转频率 \((2\pi l+\theta)/n\) 直接计算。因 \(\|D_Y-D_*\|\le C\delta/n\)，取 \(\delta\) 足够小，这一微分可逆且逆范数 \(O(n)\)。指数、乘法和对数在此邻域的二阶导数有多项式界，故逆函数定理给半径至少 \(n^{-C}\) 的定义和唯一性邻域。具体可把一阶逆乘到方程上，在小球中使余项 Lipschitz 常数小于 \(1/2\)。这给 (L2) 的存在性，取 \(b\) 充分大。

若两组表示都满足 (L2)，相对规变的根值将两组 \(\exp Y_i g_i\) 共轭到 \(\epsilon n^{O(1)}\) 以内。由法向投影事实，除去同一个 \(K\) 元后，两组 \(Y\) 和根规变均差至多 \(\epsilon n^{O(1)}\)。沿树递推，其余点规变也都在此精度内。再乘一个近 1 的常值 \(K\) 元，使点规变对数在 \(\mathfrak k\) 的平均为零。这由平均映射在恒等元沿常值 \(\mathfrak k\) 的微分为恒等、二阶导有界得到。应用刚证的局部唯一性即可。所有论证也适用于将 \(\delta\) 略微放大的图，先在大半径检查小量条件。

## 2　Haar 因子

设 \(j_0\) 为颜色正交基下概率 Haar 在单位的局部密度。记
\[
 J_Y=|\det[\mathcal D\hookrightarrow E,\ D_Y:P\to E]| .
\]
对于图上的任意被积函数，用 \(\Omega\) 的乘积概率 Haar，\(dY,dZ\) 用欧氏 Lebesgue。原边的乘积概率 Haar 为
\[
 \frac{j_0^{3V}}{\operatorname{vol}(K)}
          \, n^{2k}J_Y (1+o(1))\,d\Omega\,dY\,dZ .                \tag{L3}
\]
\(\operatorname{vol}(K)\) 取颜色内积诱导体积，零维取点数。确实，规变选局部截面到 \(G^V/K\)，在所算点取水平导数 \(P\)。体积沿纤维分解时常值 \(K\) 的体积放大 \(V^{k/2}\)，而规变群总体积为 \(j_0^{-V}\)。纤维内 \(K\) 作用对 \(Y,Z\) 都保体积，故可还原为全规变的概率积分。边场给 \(j_0^{4V}\)，谐边微分给 \(n^{4k}(1+o(1))\)，合并即得。微分从 \(Z=0\) 改到 (L2) 范围仅差 \(\epsilon n^{O(1)}\)，乘上逆阵及总维数后仍为 \(o(1)\)，所以体积相对误差一致。特别可用独立点 Haar 生成图上实际场。

## 3　精确背景与横向二次型

令 \(M_Y\) 为 [HOLONOMY §4](HOLONOMY.md) 的直接项加行平方，用 \(T_i^Y\) 按字的原次序代入。所有实颜色均保留，\(T_i^Y\) 可以不交换。各槽的绝对字长矩对任意固定阶均为 \(y^{O(1)}\)。交换时的符号 \(M(p)\) 满足
\[
 M(0)=I,\quad y^{-C} I\le M(p)\le y^C I,\qquad
 \|\partial^\alpha M\|\le y^{C_\alpha}.                            \tag{L4}
\]
零点等式是十月 metric_zero 的六个面方向的矩阵等式，带符号变换仅作正交置换。非交换代入仍有直接项下端 \(aI\) 和上端 \(y^{O(1)}I\)。

以 \(F_Y\) 表示 \(B(Y)\) 的六个面的小图对数构成的常值场，值在 \(\mathfrak k\)。设
\[
 U_0(Y)=\langle F_Y,M_YF_Y\rangle,\qquad
 K_Y=(d_Y^\dagger M_Y d_Y)|_{\mathcal D}
\]
其中限制指二次型压缩。去掉标量的原活动权在整个 (L2) 上为
\[
       \exp[-(U_0(Y)+\langle Z,K_Y Z\rangle)/(2\epsilon^2)+o(1)],
       \qquad U_0(Y)\asymp C(Y)^2.                               \tag{L5}
\]
证明如下。各面距 1 至多 \(\epsilon n^{O(1)}\)，严格小于 \(t\)，(H5) 的展开可直接使用实际字，不将 Ad 作交换近似。面的一阶式为 \(F_Y+d_Y Z\)，逐槽差为 \(O((1+\mathrm{字长})\epsilon^2 n^C)\)。在指数中仍给 \(o(1)\)。\(d_Y Z\) 正交于常值 \(\mathfrak k^6\)，而 \(M_Y\) 保持两正交分量，故交叉项严格为零。在常值分量上 \(M_Y=I+O(y^C/n)\)，因每一步平移与恒等差 \(O(\delta/n)\)。由指数交换子展开得 \(U_0(Y)=(1+o(1))C(Y)^2\)。在指数中始终保留 \(U_0\) 原值，未将相对小误差乘到可能很大的 \(C(Y)^2/\epsilon^2\) 上。

## 4　行列式中 \(n\) 的幂恰好消去

在 \(P,E\) 上分别置
\[
 \Delta_Y=D_Y^\dagger D_Y,\qquad
 A_Y=d_Y^\dagger M_Y d_Y + D_YD_Y^\dagger .
\]
其逆矩阵及 \(K_Y^{-1}\) 都为 \(n^{O(1)}\)。确实
\(\|d_* X\|^2+\|D_*^\dagger X\|^2=\sum_i\|(T_i^*-I)X\|^2\)
在 \(E\) 上至少 \(c_g^2\|X\|^2/n^2\)。\(O(\delta/n)\) 的扰动下仍成立，在 \(\mathcal D\) 上只需 \(d_Y\)。由 \(d_YD_Y=O(\epsilon n^C)\) 及 (L4)，得到
\[
      \frac{J_Y}{\sqrt{\det K_Y}}
       =(1+o(1))\frac{\det\Delta_Y}{\sqrt{\det A_Y}}.               \tag{L6}
\]
具体将 \(A_Y\) 拉回到 \(X=Z+D_Y\psi\)。忽略梯度的旋度后，二次型为
\(\langle Z,K_Y Z\rangle+\|D_Y^\dagger Z+\Delta_Y\psi\|^2\)。
剪切给行列式 \((\det K_Y)(\det\Delta_Y)^2\)。忽略项的算子范数为 \(\epsilon n^{O(1)}\)，条件数和维数只损失多项式。

在每个 \((\operatorname{Ad}g_i)_i\) 联合特征空间上，取四个 Hermite 阵 \(-\mathrm i\operatorname{ad}Y_i\)。它们有界，交换子 \(O(\epsilon n^b)\)。按 [DET §5](DET.md) 的分簇证明，改成可交换 Hermite 阵的误差至多 \(O((\epsilon n^b)^{1/8})\)。此处块截断后直接保持 Hermite，不需极分解。所有精度、协方差及行列式对数的改变均为 \(o(1)\)，因为损失至多 \(n^{O(1)}\)。复近似只用来估算原实矩阵。谐分量是联合底扭角 \(\theta=0\) 时的 \(l=0\) 模，在改动前后都按此固定定义剔除。

用 \(D(p),d(p)\) 表示符号，令
\[
 a(p)=d(p)^\dagger M(p)d(p)+D(p)D(p)^\dagger,\quad
 \Delta(p)=\sum_i|e^{\mathrm i p_i}-1|^2,\quad
 f(p)=\log\Delta(p)-\tfrac12\log\det a(p).
\]
对每色用 \(p=(2\pi l+\theta+\lambda)/n\)，\(\lambda\) 为上面近似生成元的联合特征值。若 \(\theta\ne0\)，取小 \(\delta\) 保证 \(\theta+\lambda\) 距零模有固定正下端。一切保留模均有 \(\rho=|p|_{\mathbb T^4}\ge c_g/n\)。对 \(\rho\lesssim1/n\)，有 \(f(p)=-2\log\rho+O(1)\)。对 \(1\le j\le 5\)，有
\[
 |\partial^j f|\le C \rho^{-j}(1+y^C\rho).
\]
这是因为当 \(\rho\le y^{-C_0}\) 且 \(C_0\) 充分大时，(L4) 给 \(a\asymp\rho^2 I,\ |\partial^j a|\le C_j\rho^{2-j}\)。其余区域用 [DET §4](DET.md) 的粗界，增大 \(C\) 吸收 \(y^{C_0}\)。

从 \(f\) 先减常数 \(2\log n\)，再按 DET 的方法于 \(\rho\le3\pi/n\) 截成零，\(\rho\ge4\pi/n\) 恢复。五阶导的 \(L^1\) 范数为 \(O(n+y^C\log n)=O(n)\)。截断环带函数本身有界，所改积分乘 \(n^4\) 也有界。故由同一 Fourier 绝对求和公式，单色离散和与 \(V\int f\) 之差为 \(O(1)\)，若剔除了 \(l=0\) 模则再减 \(2\log n\)。积分为归一 Haar。各图剔除的模数就是 \(k\)。由 (L6) 得一致估计
\[
       n^{2k}\,\frac{J_Y}{\sqrt{\det K_Y}}
                      \asymp \exp(DV\int f).                      \tag{L7}
\]
不需要宽度、路径账或 clip 下端在全部阶段具有固定常数。

## 5　总配分因子和各图上界

记 \(a\) 遍历以上有限个图，暂将 \(\mathfrak k,k,\delta\) 加图下标。定义
\[
 {\cal M}(\epsilon)=\sum_a\epsilon^{-3k_a}
         \int_{|Y|\le\delta_a}e^{-C(Y)^2/(2\epsilon^2)}\,dY .
                                                                    \tag{L8}
\]
这里积分于各 \(\mathfrak k_a^4\)。有
\(c\epsilon^{-D}\le{\cal M}(\epsilon)\le C\epsilon^{-3D}\)。
下端用恒等图 \(|Y|\le\sqrt\epsilon\)。将 \(\epsilon\) 乘 \(\alpha>0\) 后，比值及其倒数均至多 \(C\max(\alpha,\alpha^{-1})^{C}\)，由 \(Y\mapsto\sqrt\alpha Y\) 及积分域嵌套立得。固定倍数放大径向边界与改变指数中的正常数也只有常数代价。

由 (L3)、(L5)、(L7)，去掉标量的原配分函数与
\[
         j_0^{3V}(2\pi\epsilon^2)^{3DV/2}\exp(DV\int f)
                         \,{\cal M}(\epsilon)                     \tag{L9}
\]
之比有固定的正上下界。上界用 (L1) 及全图求和，下界取最大的单图积分。截断 \(C(Y)>\epsilon n^b\) 只去掉指数尾，\(Z\) 的中心高斯在 \(\|Z\|\le\epsilon n^b\) 内至少有一半质量，由逆阵和维数的多项式界先选大 \(b\)。所有图的边界均可取闭，积分用局部换元，其低维边界无关。

特别，任意指定图中的实际概率子测度均受以下测度控制，
\[
 \frac{C}{ {\cal M}(\epsilon)}\epsilon^{-3k}
       \exp[-c C(Y)^2/\epsilon^2]\,dY\,
       \mathcal N_{\mathcal D}(0,\epsilon^2 K_Y^{-1})(dZ)\ d\Omega .
                                                                    \tag{L10}
\]
只在 (L2) 范围内使用右侧，允许去掉额外筛选条件。可按固定次序把图重叠处只分给首图。此时实际子测度未必在给定 \(Y\) 后恰为高斯，(L10) 用的是单侧密度比较。

