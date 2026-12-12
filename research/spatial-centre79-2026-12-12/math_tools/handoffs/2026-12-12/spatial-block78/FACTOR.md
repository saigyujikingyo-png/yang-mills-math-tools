# 中心化子的原转移上端

接 [ENTRY (1341)–(1342)](../small-shape78/ENTRY.md)。与 [WEIGHT (W1)](../small-coulomb78/WEIGHT.md) 一致，\(h=\beta^{-1/2}\)，空间三周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod L_i,\ E=3V,\ \kappa=(h^2/V)^{1/3}\)。\(O_*\) 允许乘以 \(L,1+|\log h|\) 的固定多项式。取固定 \(G=SU(N)\)，忠实酉表示的度量为基本表示归一度量的 \(\alpha\) 倍。记
\[
 D=\sum_p\omega(\ell(p)),\qquad
 \Lambda_K=\exp[-(\dim K)D],\qquad
 \Lambda=\Lambda_G .
\]
分块 \(N=n+k,\ H=S(U(n)\times U(k))\)，令 \(Q=2nk,\ F_b=QD,\ E_H\) 为导出代数 \(\mathfrak{su}(n)\oplus\mathfrak{su}(k)\) 按原内积的慢基态能量。零块能量为零。

## 1　实轴频率的低端

对内域非空纤维的 \(A\)，有
\[
       \operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)
       \ \ge\ F_b+Q\Phi_i(t_A)-O_*(h^{797/1000}).                  \tag{F1}
\]
事实上 [AXIS (2)](../spatial-flux76/AXIS.md) 只用连接矩阵的正交性。应用于 \(H\) 在非对角块 \(\mathfrak m\) 上的作用。对单根绕圈，复化后的 \(Q\) 个相位成对，正向的一半是 \(x_a-y_b\)，其中 \(x_a,y_b\) 为两个簇分别实提升的角，簇内径各至多 \(5\eta\)，\(\eta=h^{2/5}\)。均值差为 \(t_A\) 模 \(2\pi\)。离交叉零点至少 \(c h_0,\ h_0=h^{3/1000}\)。在均值差处展开周期偶函数 \(\Phi_i\)，一次项的和严格为零，二次误差至多 \(P(L)\eta^2/h_0\)，见 [WEIGHT (W3)](../small-coulomb78/WEIGHT.md) 前的导数界。更换平行绕圈只多出 \(O_*(\delta)\)，其中 \(\delta=h^{99/100}\)。这是因为 [LINE](../small-shape78/LINE.md) 与 [STEP (1319)](../small-shape78/STEP.md) 给 \(R(A)\le P(L)\delta\)，环间带含多项式数量的面，且共轭在块内进行。小角径使各块内提升的均值在相邻扰动下局部 Lipschitz，换支只增整圈。于是对轴向取平均仍得 (F1)。

## 2　兼容提升

令 \(\mathscr A\) 是上述纤维底表的集合。以下一条只用 \(R(A)\le P(L)\delta\) 和三根基圈在各自块内的角径都是 \(o(1)\)。我们证明
\[
    \boxed{\displaystyle
      \|1_{\mathscr A} B_{H,h}1_{\mathscr A}\|
       \le \Lambda_H\exp[-\kappa E_H+O_*(h^{4/3})] .}             \tag{F2}
\]
这里的核正是 [STEP (1315)](../small-shape78/STEP.md)，未预先做中心投影。设 \(g=\gcd(n,k)\)，覆盖
\[
 \widehat H=SU(n)\times SU(k)\times\mathbb T
 \longrightarrow H,\quad
 (u,v,e^{\mathrm i\theta})\mapsto
 \operatorname{diag}(e^{\mathrm i k\theta/g}u,e^{-\mathrm i n\theta/g}v).
\]
这是满射，核 \(C\) 有 \(nk/g\) 个元素。略去 \(SU(1)\)。用拉回内积，圆的角坐标单位长度为 \(b=\sqrt{\alpha nk}/g\)。给每张小磁面指定单位附近的唯一提升。全边提升若给出这些指定面值，称为兼容。

每张底表都有兼容提升。先作坐标树规范，从原点按三坐标固定顺序走至每个点。该规范下，非越界边距单位、越界边距该轴的基圈都至多 \(P(L)\delta\)。直接交换轴步，每次只带入一个经搬运的单位附近面元。选定三个基圈任意提升，分别是 \(\widehat H\) 中心的 \(o(1)\) 邻近元，因为两个特殊酉因子各自的本征角径都为 \(o(1)\)。把规范中的边按上述距离就近提升。每个面上的参考乘积或为单位，或为两个基圈提升的交换子及其共轭或逆，仍距单位 \(o(1)\)。因此每张面的乘积都是指定提升。逐点任取规范变换的提升还原原表。这一步排除了非平凡磁通的阻碍，未假设任意近乎平坦表均可提升。

所有兼容提升恰差一个 \(C\) 值平坦边表。其数 \(K=|C|^{V-1+3}\) 由树规及三圈直接计出。两张底表在乘积距离 \(\delta\) 内时，任一兼容提升有唯一逐边近距匹配的另一提升，它自动兼容，因为每张面变动 \(O(\delta)\)，各支间距有固定正下界。取各自概率 Haar，每个局部原像的测度为底测度的 \(|C|^{-E}\) 倍。故
\[
 (\mathscr L f)(\widehat A)
     =(|C|^E/K)^{1/2}1_{\{\widehat A\ {\rm compatible}\}}\,
                                     f(\pi\widehat A)
\]
是底表受限 \(L^2\) 到覆盖表的等距嵌入。

## 3　乘积与圆的常模

在 \(\widehat H\) 每个 \(SU(r)\) 因子取基本面价乘 \(\alpha r/N\)，在圆上取主角价 \(b^2\theta^2/2\)，每个因子的分母均按本身新价积分。圆的主角价只用于局部比较。三者和在单位附近与原价相差 \(O({\rm dist}^4)\)，因为逆不变且二阶相同。分母之积
\[
             \widehat z=\frac{z_{H,h}}{|C|}(1+O(h^2))
\]
由小球的同一局部对数坐标、Haar 密度和 Gaussian 四阶矩给出。比较电距 \(\le\delta\) 的二次型，两个端点和电步中每项的对数误差总和 \(O_*(h^{196/100})\)。配对积分处每个匹配覆盖核比底核多出 \(|C|^E\)。计入上面的等距因子、两端局部测度和 \(K\) 份匹配，因子恰为
\[
    |C|^E\,(|C|^E/K)\,|C|^{-2E}K=1 .
\]
底表电距 \(>\delta\) 的核范数为 \(O(\exp[-c h^{-1/50}])\)，可用距离可比和减半电权后的行积分 \(e^{O(V)}\) 看到。在匹配积分中对函数取绝对值，利用非负性放开两个特殊酉因子，圆因子只保留面角和电角逐个小于 \(1/10\) 的截断。于是
\[
  \|1_{\mathscr A} B_{H,h}1_{\mathscr A}\|
    \le e^{O_*(h^{196/100})}\,
       \| B_{SU(n)}\|\ \| B_{SU(k)}\|\ \|B_{\mathbb T}^{<}\|
                                      + O(e^{-c h^{-1/50}}).       \tag{F3}
\]
各特殊酉因子的全核首值等于其 Gauss 首值，严格正核的正首函数在所有规范变换下不变。代 \(h\mapsto h/\sqrt{\alpha r/N}\) 到 [REDUCE (12)](../spatial-shape72/REDUCE.md)，两者的积为
\[
       \Lambda_{SU(n)}\Lambda_{SU(k)}
                   \exp[-\kappa E_H+O_*(h^{4/3})].
\]

为算剩余圆的上端，取实上一阶到二阶的格外微分 \(d_1\)。设 \(R\) 是各面主角乘 \(b\)，\(q\) 是两表逐边相对主角乘 \(b\)。小角截断中精确有 \(R'=R+d_1q\)。以严格正权
\[
 W(R)=\exp\left[-\frac{\langle R,k(d_1d_1^*)R\rangle}{2h^2}\right],
 \quad k(t)=\sqrt{1/t+1/4}\ (t>0),\quad k(0)=0
\]
作 Schur 上端。在积分中延长 \(q\) 至全实空间，电分母只需补 \(1+O(V e^{-c/h^2})\)。无旋度边方向的归一积分为一。对每个 \(d_1\) 的正奇异值 \(\sqrt t\)，置 \(a_t=k(t)+1/2\)。沿该方向
\[
  \int k_{h,1}(q)\,
      \exp\left[-\frac{R^2/2+a_t(R+\sqrt t q)^2}{2h^2}\right]dq
   =(1+t a_t)^{-1/2}\exp[-k(t)R^2/(2h^2)] .
\]
这用 \(a_t=1+a_t/(1+t a_t)\)，且 \(1+t a_t=\exp\omega(t)\)。
\(R\) 在 \(\ker d_1^*\) 的分量只留下不大于一的额外磁权。在每个非零动量有两份正平方奇异值 \(\ell(p)\)。故圆上端为 \(\Lambda_{\mathbb T}(1+O(Ve^{-c/h^2}))\)。同一估计容许存在闭而非恰当的面角，毋须对圆的三个谐和绕向作小球截断。由 (F3) 得 (F2)。

## 4　接回原有向核

在 [PATCH (J1)](../small-coulomb78/PATCH.md) 的内域取 \(k=1\)，其跨块隙 \(\gtrsim h_0\)，三轴的块内角径控制满足 (F2)。由 [WEIGHT (W2)](../small-coulomb78/WEIGHT.md) 有
\[
         \tfrac Q2 w(t_A)^2
                 \le Q\Phi_i(t_A)-\kappa(E_0-E_H)-Qh^{7/10}.
\]
这只需 \(0\le\gamma\le1\) 和 \(d(t_A)>2r_0\)。代入 [ENTRY (1341)](../small-shape78/ENTRY.md)，由 (F1)–(F2) 得
\[
    \|\mathcal T_H\|
    \le \Lambda\exp[-\kappa E_0-Qh^{7/10}+O_*(h^{797/1000})].
\]
因此 (1342) 给 (J1)，例如可取 \(c=Q/2\)。真空首值的一次修正 \(-\kappa E_0\) 由两个独立部分组成。跨块权提供 \(-\kappa(E_0-E_H)\)，真实 \(H\) 核提供 \(-\kappa E_H\)。即使 \(E_H>0\) 也无需丢掉这个常数。
