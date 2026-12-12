# 真实首值归一的 \(h^{2/3}\) 项可以严格非零

本页固定空间格，沿用 [UPPER (U17)](UPPER.md)。固定 \(\zeta\ne1\)，写
\[
 D_*=\min\{D(q):\zeta q=q\},\qquad
 T_{\rm st}^2=\inf_{B(\gamma)<D_*}
          \frac{K(\gamma)}{D_*-B(\gamma)}.
\]
按 [SHORT (1528)](../small-shape81/SHORT.md)，这里 \(K\) 和 \(B\) 是时长一的可行商路的动能及势积分，\(0<T_{\rm st}<\infty\)，且
\(\mathcal I_\zeta(\tau)=\tau D_*\) 当 \(0<\tau\le T_{\rm st}\)。

称固定点 \(q\) 正则，若其三份绕圈的共同中心化子李代数阿贝尔，允许零维。**假设所有取到 \(D_*\) 的固定点均正则**。则对任一固定正紧区间 \([\tau_-,\tau_+]\subset(0,T_{\rm st})\)，一致地对 \(\tau=nh\) 落在该区间的整数 \(n\)，有
\[
 \boxed{\begin{split}
       -h\log Y_n(\zeta)
          &=\tau D_*+\tau\log(\lambda_0 e^{F_0})+O_*(h)\\
          &=\mathcal I_\zeta(\tau)
                        -\tau V^{-1/3} E_0\,h^{2/3}+o(h^{2/3}).
 \end{split}}                                                       \tag{U22}
\]
此处 \(O_*\) 只允许对数的固定幂，常数可依固定空间、表示、区间与群。
\(E_0>0\) 为 [SPECTRUM (18)–(19)](../spatial-well71/SPECTRUM.md) 的三份常模振子首值，\(\kappa=(\beta V)^{-1/3}=h^{2/3}V^{-1/3}\)。该处结果给 \(\log(\lambda_0 e^{F_0})=-\kappa E_0+o(\kappa)\)。以下证第一行，使用
\[
     \Lambda=e^{-F_0},\qquad
     \widehat Y_n=(\lambda_0/\Lambda)^nY_n ,
\]
即只在本页证明中暂用振子归一。所求是
\(-h\log\widehat Y_n=\tau D_*+O_*(h)\)。

在 \(SU(N_c)\) 中，若三元标号 \(\zeta\) 在 \(Z(G)^3\) 的阶为 \(N_c\)，则每一固定点均正则。确实，交换酉三元组可共同对角化。三个共同特征值组成的有重数点集位于 \((S^1)^3\)，共 \(N_c\) 个点。乘 \(\zeta\) 保持点集且每个轨道长度 \(N_c\)，故只有一个轨道，每点重数一。共同中心化子为极大环面。这包括 \(SU(2)\) 的每个非单位标号。因此 (U17) 的 \(2/3\) 在首值归一、只扣定时作用的情形不能一致提高。若极小静态点保留非阿贝尔共同中心化子李代数，本页的正则证明不适用，其余常模可能贡献同阶。

## 1　正则邻域的坐标

固定一个取到 \(D_*\) 的实际平坦表 \(X_*\)。记其所在分支的参数环面为 \(K\)，\(\ell=\dim K\)，\(d_G=\dim G\)，\(N=3Vd_G\)。由 [COMPONENT (1475)](../small-shape81/COMPONENT.md) 和正则性，共同中心化子李代数恰为 \(\mathfrak a=\operatorname{Lie}K\)。记
\[
              p=Vd_G-\ell,\qquad k=3\ell,\qquad f=N-p-k.
\]
规方向有 \(p\) 维，因为站点的平坦表稳定元由任一根处的共同中心化子元唯一决定。代表取
\[
       Y(y)=Y(a,x)=g(a)\cdot Y_{\rm aff}(x_*+\mathsf A^{-1}x),
       \qquad a\in\mathbb R^p,\quad x\in\mathbb R^k .
\]
\(Y_{\rm aff}\) 为 [SPEED (1479)](../small-shape81/SPEED.md) 的实际边表，\(\mathsf A\) 在三轴的倍率分别为 \(\sqrt V/L_i\)，\(x\) 使用正交欧氏坐标。\(g(a)\) 取站点规群中与稳定子横截的小片，令 \(Y(0)=X_*\)。由 (1484) 后的正交性，诱导度量为
\[
                   da^\top G(y)\,da+|dx|^2 ,
         \qquad G(0)=I, \qquad G(y)>0 .                             \tag{U23}
\]
\(G(0)=I\) 可由选择规参数的线性基实现。

这些参数正好铺满 \(X_*\) 处的平坦表局部流形。由 [SPECTRAL (1017)](../small-flat71/SPECTRAL.md) 的共同动量分解，点场协变平移的共同零频维数等于 \(\ell\)，因为对应的是平行点场。其余 \(Vd_G-\ell\) 个方向各给旋度两份非零奇异值，故 \(J_{X_*}\) 的核维数为 \(p+k\)，恰为 (U23) 的秩。取 \(f\) 份独立的面分量微分使用隐函数定理，局部零集是 \(p+k\) 维流形，已由 (U23) 的同维浸入填满原点邻域。因这些表都真平坦，完整平坦集在此邻域等于该流形。

在小邻域内取光滑正交法标架，记管坐标为
\(\Psi(y,z)=\exp_{Y(y)}(\mathcal N_y z)\)，其中 \(z\in\mathbb R^f\)，使用全表 Riemann 指数，\(\mathcal N_y\) 为法向等距嵌入。缩小图后，底点为唯一最近平坦表，\(H(y)=\mathcal N_y^*J_{Y(y)}^*J_{Y(y)}\mathcal N_y\) 一致正定，而且
\[
  S(\Psi(y,z))=\tfrac12 z^\top H(y)z+O(|z|^3),\qquad
  \tfrac12\operatorname{Tr}\omega(H(y))=F_0+D(Y(y)).
\]
由此 \(D(Y(y))=D_{\rm loc}(x)\) 在该图光滑。写 \(j_G\) 为概率 Haar 在正交指数坐标原点的密度。管内体积为
\(j_G^{3V}\sqrt{\det G(y)}(1+O(|z|))\,dy\,dz\)。所有图均可在较大同类图内取相对紧支架，故导数和逆微分有界。

## 2　在真静态表旁取下端

此方向只需有**一个**取到 \(D_*\) 的正则固定点。取实现
\(X_*=g_*\cdot(\zeta X_*)\) 的末规变。按 [LOWER §1](../small-bridge81/LOWER.md) 给初片及末规变各取逐坐标半径 \(h^2\) 的球，体积负对数为 \(O(|\log h|)\)。两端表距 \(X_*\) 均为 \(O(h^2)\)，计算内部下端时把两端暂换为 \(X_*\)，实际总对数价差至多 \(O(1)\)，因为只有两个端点相邻的步受影响，价光滑且除以 \(h^2\)。

置 \(X_j=\Psi(h w_j)\)，\(w_j=(u_j,v_j)\)，\(w_0=w_n=0\)。用两端固定的 Gaussian 参考价
\[
       L_2=\tfrac12\sum_{j=1}^n|w_j-w_{j-1}|^2+
              \tfrac12\sum_{j=1}^{n-1}v_j^\top H(0)v_j .
\]
由 [BLOCK (B3)–(B4)](../small-bridge76/BLOCK.md)，以 \((2\pi)^{-nN/2}\prod dw_j\) 为底测度，此积分至少为
\((2\pi n)^{-N/2}e^{-n(F_0+D_*)}\)。
参考概率中 \(u_j\) 各方向方差至多 \(n\)，\(v_j\) 的至多常数，增量的也至多常数，最后一条可由去掉磁价后的桥协方差上控。限制 \(\max h|w_j|\le c\) 到一份固定小图内，概率损失 \(O(e^{-c'/h})\)，所有四次矩仍有相同上端量级，且整体反号不变。

按 (U23)，在原点的全微分等距。对一对内部变量 \(w,\widetilde w\)（也可有一个为零），
\[
 \begin{split}
 \frac{|\Psi(hw)-\Psi(h\widetilde w)|^2}{2h^2}
    &=\tfrac12|w-\widetilde w|^2+h P_3(w,\widetilde w)
        +O\big(h^2(|w|^2+|\widetilde w|^2)|w-\widetilde w|^2\big),\\
 \frac{S(\Psi(hw))}{h^2}
    &=\tfrac12 v^\top H(0)v+h Q_3(w)
                               +O(h^2|w|^2|v|^2).
 \end{split}                                                       \tag{U24}
\]
第一行沿两坐标点间的线段积分微分。第二行因 \(S(y,0)=0\) 且一阶导为零，可沿 \(z\) 写成二次型乘光滑矩阵，再展开矩阵。两份三次多项式的条件期望为零，余项由四次矩及 Cauchy 每步至多 \(C h^2 n=O(h)\)。体积密度扣原点值的对数为一次项加 \(O(h^2|w|^2)\)，同样只付每步 \(O(h)\)。按 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，电归一与内部体积留下上述 \((2\pi)^{-nN/2}\) 以及单个因子 \((j_G h^{d_G})^{-3V}\)，相对对数误差 \(O(nh^2)\)。用条件 Jensen 即得
\[
                 -h\log\widehat Y_n\le \tau D_*+O(h|\log h|).
                                                                    \tag{U25}
\]
此方向即使 \(\tau=T_{\rm st}\) 也成立。

## 3　只留下静态点的图内积分

以下要求全部静态极小点正则，且 \(\tau_+<T_{\rm st}\)。由 (1528) 的比值公式，对时长 \(\tau\) 的任意实际可行路换到单位时间，作用下端为
\[
  \tau D_*+\frac1\tau\big(1-\tau^2/T_{\rm st}^2\big)K_{\rm actual}.
\]
因为当 \(B<D_*\) 时有 \(D_*-B\le K_{\rm quotient}/T_{\rm st}^2\le K_{\rm actual}/T_{\rm st}^2\)，当 \(B\ge D_*\) 时直接成立。故极小路全是实际常路。静态极小表的集合紧，可用有限份 §1 的小图覆盖。图可依 §4 的条件先缩小再选取有限子覆盖。由 [UPPER (U21)](UPPER.md)，在真概率下可以只保留整条路位于某一份同一小图内的部分，所丢概率指数小。严谨地，可选每个静态表在环境空间中一个开球，球内的实际表仍在图中，用这些球给常路的一致开邻域。若对整个时间区间不一致，取一个 \(\tau_h\) 收敛的反例子列即与 (U21) 矛盾。

再用 [LOCAL (A18)](../spatial-action81/LOCAL.md) 把原步价全限在对数多项式内。两次限制合计保留概率至少 \(1/2\)，这一概率也适用于 \(\widehat Y_n\)。在每份图内写 \(X_j=\Psi(y_j,z_j)\)，\(y_j=(a_j,x_j)\)，含 \(j=n\) 的真实终点。截断和法向正定性给
\[
       |z_j|+|y_{j+1}-y_j|\le O_*(h)
\]
（终点只取第一项）。对固定末规变 \(g\)，由最近平坦投影唯一，\(Y(y_n)=\mathcal O Y(y_0)\)，\(z_n\) 是 \(z_0\) 的正交变换，此变换只依赖 \(y_0,g\)。由 [COMPONENT (1478)](../small-shape81/COMPONENT.md) 及 (1484)，
\[
                               x_n=R x_0
\]
对某个固定有限列表中的正交 \(R\) 成立。确实可能的实仿射变换只有有限种线性部分，平移量在有限份格陪集中。将坐标原点移到所选 \(x_*\) 后，充分缩小图，只剩固定该点的变换。每个这样的 \(R\) 保持 \(D_{\rm loc}\)。可以对列表取正和。

在每步首底点 \((y_j,0)\) 一阶展开管坐标，得
\[
 \begin{split}
 |X_{j+1}-X_j|^2
   &=(a_{j+1}-a_j)^\top G(y_j)(a_{j+1}-a_j)
          +|x_{j+1}-x_j|^2+|z_{j+1}-z_j|^2+O_*(h^3),\\
 S(X_j)&=\tfrac12 z_j^\top H(y_j)z_j+O_*(h^3).
 \end{split}
\]
在真实截断内先用此上端控制核，再把相应的积分域放大。空间 Haar 及电归一逐步给
\((2\pi h^2)^{-N/2}\sqrt{\det G(y_j)}\)，合并上式后每步对数误差 \(O_*(h)\)。总误差为 \(O_*(1)\)。

**法坐标。** 固定全部 \(y_j\)，将每份法坐标放开到 \(\mathbb R^f\)。\(j\) 至 \(j+1\) 的电卷积为 \(k_{h^{-2},f}\)，两端乘子分别为
\(\exp[-z^\top H(y)z/(4h^2)]\)。由 [TRANSFER (1008)、(1010)](../small-flat71/TRANSFER.md)，每步范数至多
\(\exp[-(F(Y(y_j))+F(Y(y_{j+1})))/2]\)。两份 Hilbert–Schmidt 范数可用统一常数上控，因为 \(H\) 一致正定且缩放 \(z/h\) 后无 \(h\) 依赖。末规变在法空间给一个酉变换。故整份法积分至多
\(C\exp[-\sum_{j<n}F(Y(y_j))]\)。乘回 \(\Lambda^{-n}\) 后只留
\(\exp[-\sum_{j<n}D_{\rm loc}(x_j)]\) 以及常数。

**规坐标。** 固定全部 \(x_j\)。对 \(a_j\) 到 \(a_{j+1}\) 的实 Gaussian 行核，用
\[
  (2\pi h^2)^{-p/2}\sqrt{\det G(y_j)}
        \exp\left(-\frac{(a_{j+1}-a_j)^\top G(y_j)
                                     (a_{j+1}-a_j)}{2h^2}\right).
\]
在整个目标空间行积分为一。先把最后一行用 \(C h^{-p}\) 逐点上控，再从 \(a_{n-1}\) 向前积分，\(a_0\) 只占固定有界体积。这不要求将最后规端点独立积分。上述正交法变换、\(a_n\) 和 \(x_n\) 的条件只用在实际可行底点上，取上界后不再要求每一份放大域里的点都实现它们。所有估计均一致于 \(g\)。

所以只需证明每份实扭转 \(R\) 及相应小坐标球内，
\[
 \int_{x_n=R x_0}\prod_{j=0}^{n-1}\frac{dx_j}{(2\pi h^2)^{k/2}}
    \exp\left[-\sum_{j<n}
          \left\{\frac{|x_{j+1}-x_j|^2}{2h^2}
                      +D_{\rm loc}(x_j)-D_*\right\}\right]
                       \le C h^{-C}.                               \tag{U26}
\]
若 \(k=0\)，此式直接成立。

## 4　严格静态区内的实扭转二次型

置 \(H_0=D_{\rm loc}''(0)\)，它和 \(R\) 对易。对联合复单位本征向量，设其本征值为 \(\lambda,e^{\mathrm i\gamma}\)，\(-\pi<\gamma\le\pi\)。有
\[
                        \lambda\ge -\gamma^2/T_{\rm st}^2 .         \tag{U27}
\]
确实，静态点在时长 \(T_{\rm st}\) 仍极小。在单位时间变量 \(s\) 上，实提升可以沿 \(e^{\mathrm i\gamma s}\) 乘该向量的实部与虚部作两份变分，即分别取整个乘积的实部与虚部。两者均满足末端变换 \(R\)，故二阶变分相加非负，得到 (U27)。也可在所有 \(\tau<T_{\rm st}\) 先取二阶变分，再令 \(\tau\) 递增。

记 \(F_R=\ker(I-R)\)，\(\mu=\operatorname{proj}_{F_R}(n^{-1}\sum_{j<n}x_j)\)，\(u_j=x_j-\mu\)。取充分小的坐标球，使球内 Hessian 不小于 \(H_0-\epsilon I\)，\(\epsilon>0\) 稍后固定。因 \(\mu\) 是固定点，\(D_{\rm loc}(\mu)\ge D_*\)，且 \(\nabla D_{\rm loc}(\mu)\in F_R\)。故
\[
 \sum_{j<n}(D_{\rm loc}(x_j)-D_*)
       \ \ge\ \tfrac12\sum_{j<n}
                      \langle u_j,(H_0-\epsilon I)u_j\rangle .
\]
一次项在求和后为零。实扭转差分平方除 \(h^2\) 在相应颜色方向上有本征值
\[
         l_{\nu,\gamma}=4h^{-2}
           \sin^2\left(\frac{2\pi\nu+\gamma}{2n}\right),
                    \qquad 0\le\nu<n .
\]
零值恰是已分出的常 \(F_R\) 方向。非零部分均有
\[
 l_{\nu,\gamma}+\lambda-\epsilon\ge c l_{\nu,\gamma},
              \qquad
 \sum_{\nu,\gamma:l_{\nu,\gamma}>0}l_{\nu,\gamma}^{-1}\le C ,
\]
求和按本征方向含重数。第一式由 (U27) 及 \(\tau\le\tau_+<T_{\rm st}\) 得到。具体地，非零 \(\gamma\) 的最小 \(l\) 为
\((\gamma/\tau)^2(1+O(n^{-2}))\)，零 \(\gamma\) 去常模后用 \(2\pi\) 代替 \(|\gamma|\)。只有有限份 \(R\)，故可统一取足够小的 \(\epsilon\)。第二式将频率折回 \([-\pi,\pi]\)，用 \(|\sin(t/2)|\ge |t|/\pi\) 比较收敛的倒平方和。

放开非零模的积分，相对纯差分 Gaussian 的行列式倍率因而至多
\(\exp(C\sum l_{\nu,\gamma}^{-1})\le C'\)。剩余归一也只有幂次。事实上对每个 \(\gamma\ne0\)，
\(\prod_{\nu=0}^{n-1}|1-e^{\mathrm i(2\pi\nu+\gamma)/n}|=|1-e^{\mathrm i\gamma}|\)，而对 \(\gamma=0\) 去掉零因子后的积为 \(n\)。已分出的实常模正交坐标 \(\sqrt n\,\mu\) 只占 \(O(n^{\dim F_R/2})\) 体积。代回 (U26) 给上端 \(C(h\sqrt n)^{-\dim F_R}\)。复化只用来列实对称矩阵的本征值，没有另乘重数。

合并有限图、有限末变换与 §3 的总误差，再恢复保留概率，得到
\(-h\log\widehat Y_n\ge \tau D_*-O_*(h)\)。配合 (U25) 及真实首值公式，即得 (U22)。严格静态区上端不能直接取 \(\tau=T_{\rm st}\)，因为 (U27) 可能不再给正比例余量。
