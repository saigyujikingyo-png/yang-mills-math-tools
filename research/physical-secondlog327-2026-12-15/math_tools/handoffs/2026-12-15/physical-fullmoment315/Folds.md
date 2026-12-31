# 多次折返的面积约束和下穿峰上的最小二阶费用

沿 [主文](Tilt.md) 与 #314 C4。以下把几何下界、额外假设下的归约及抽象张量反查分开。

## 1　真实下穿峰上的矩形下界

固定充分大的 \(m\)，使用 [#302 (13)](../physical-peakturn302/Heat.md) 指定的充分晚峰。对任一固定 \(A,B>0\)，存在 \(\epsilon,\kappa,c>0\)，在
\[
       1-A/T\le x\le 1+\epsilon/T,\quad |Y-T|\le B
\]
有
\[
 \begin{pmatrix}
 L_{xx}/T^2&L_{xY}/T+\kappa\\
 L_{xY}/T+\kappa&L_{YY}
 \end{pmatrix}\succeq c I .                                        \tag{F1}
\]
常数可依赖 \(m,A,B\)。下面给不需要峰头简单性的证明。

记 \(G_T(u,v)=Z(T+v,1+u/T)/X\)。在每个固定实方盒上有界，上界来自 \(Z(T,1)\asymp X\) 和双轴割线。各自复化的模由实部处的正热迹给出，用 [#314 Squares](../physical-farangle314/Squares.md) 的两向 Chebyshev 论证，有共同复邻域和各固定阶导上端。故可沿任何晚层列取子列，在实紧集 \(C^2\) 收敛到
\[
                 G(u,v)=1+e^{v/m}H(u).                            \tag{F2}
\]
为核对形式，在 \(x=1+u/T\) 仅留 \(\lambda_i(x)\ge1/(2m)\) 的根，份数按 A277.2 一致有界。删根后的 \(Z(t,x)-h_n\)，在 \(t=1\) 的值及一阶导有界，二阶导由 \(Ce^{(t-1)/(2m)}\) 上控，于 \(t=T+v\) 整体为 \(o(X)\)。保留根有 \(\lambda_i(x)\le a+O(1/T)=1/m+O_m(1/T)\)。以 \(e^{T\lambda_i}/X\) 加权后，\(e^{v\lambda_i}\) 可换为 \(e^{v/m}\)，因 \(z e^{-Tz}=O(1/T)\) 对 \(z\ge0\) 成立。于是 (F2) 并且 \(H(0)=1\)。

每个 \(G(u,v)\) 在 \(u\) 上对数凸。令 \(v\to+\infty\)，可知 \(H\) 非负、对数凸。由 \(H(0)=1\) 和在全实线取值，任一点都严格正。由下穿 (13) 和 \(G_v(0,0)=1/m\) 得 \(H'(0)\le-1/(3m)\)。因此在 \(-A\le u\le\epsilon\) 有 \(\ell=(\log H)'(u)\le-1/(4m)\)，\(\epsilon\) 可由共同导数界选取。置 \(p=e^{v/m}H/G\)，在上述紧盒 \(p,1-p\) 均有共同正下端。则
\[
 \nabla^2\log G
  =p(1-p)
     \begin{pmatrix}\ell^2&\ell/m\\ \ell/m&1/m^2\end{pmatrix}
    +p\begin{pmatrix}(\log H)''&0\\0&0\end{pmatrix}.
\]
第一项的混合元一致严格负。在两个非对角元各加同一个充分小的 \(\kappa>0\)，第一项行列式增加 \(2\kappa p(1-p)|\ell|/m-\kappa^2\)，故得共同正定下界。取回原列即证 F1。没有把仅满足 A277.9 的任意峰当成下穿峰。

现在考虑任意多只普通矩形 \((Y+b_i,s+a_i)\)，权 \(\alpha_i\ge0,\ \sum\alpha_i=1\)，连同 \((Y,s)\) 均在 F1 的盒中。记 \(E\) 为按 \(\alpha_i\) 加权。若
\[
        E a_i=E b_i=0,\qquad E[(s+a_i)(Y+b_i)]=sY-th,\quad th>0 ,
\]
则 \(E a_ib_i=-th\)，且
\[
 \boxed{\displaystyle
 E L(Y+b_i,s+a_i)-L(Y,s)
 \ge \kappa T th+\tfrac c2 E(T^2 a_i^2+b_i^2) .}                   \tag{F3}
\]
直接在每条线段积分 F1 即可，权和切块数可以随全部参数变化。等价地，
\(L(Y,s)+\kappa T sY\) 减去 \(\tfrac c2(T^2s^2+Y^2)\) 在盒内凸。F3 适用于任意有理权、任意同号以及任意不是等距的折返。

在 C4 的目标补热选择 \(j=\lceil T\rceil+1\) 和 \(w=-\delta\) 处，先令 \(\delta\downarrow0\)，所有中心都在上述短边窗口，\(|t|\asymp\delta,\ |h|\asymp\delta/T\)，故 F3 给 \(c_m\delta^2\) 的下端。中心 \(L(Y,s)\) 和 \(L(S,c)\) 只差 \(O(\delta^2/T)\)。因角为 \(\asymp\delta/T^2\)，只把这种几何平均作为负端上界时，右边费用至少是 \(T^4\) 阶，目标 \(T^3\) 需要 \(O(\delta^2/T)\)。若改取 \(w=-\eta\delta,\ 0<\eta\le1\)，F3 仍给 \(\kappa' \eta\delta^2\)，而按两端距离消一次项要再除 \(\eta\)。缩短反向步长不能弥补这一幂。

非中心权也有可检验条件。只保留面积约束时，F3 的右边再加
\[
         (L_x+\kappa T Y)E a_i+(L_Y+\kappa T s)E b_i .              \tag{F4}
\]
因此若 \(T|E a_i|+|E b_i|=o(Tth)\)，同样达不到目标。这给出了绕过 F3 所需的均值偏移量。F3 没有给倾斜迹本身的下端。

## 2　实际多层铺砌和条件归约

只写 \(t,h>0\)，两者同负由普通反射处理。令整数 \(r\ge1\)，取
\[
 a=(s+t/r)/2,\quad c=(s-t/r)/2,\quad
 b=(Y/r+h)/2,\quad d=(Y/r-h)/2,\qquad e=(a,b),\ f=(-c,d).
\]
有 \(e-f=(s,h)\)，\(r(e+f)=(t,Y)\)。假设以上四长度均正，在相容整格取
\(A=[0,a)\times[0,d), B=[-c,0)\times[-h,d)\)，层号为 \(e,f\) 系数和模 \(2r\)。与 #314 C1 相比，改动仅在层号。\(A_p\) 左右各接 \(B_p\) 的右上、左下长 \(d\) 段。\(A_p\) 顶部右侧长 \(c\) 接 \(B_{p+1}\) 整底，底部左侧长 \(c\) 接 \(B_{p-1}\) 整顶。顶部左侧余段接 \(A_{p+1}\) 底部右侧余段。\(B_p\) 左上余段接 \(B_{p+1}\) 右下余段。逐边以 \(e,f,e-f\) 平移即得。邻点封闭，且总面积 \(2r(ad+bc)=sY-th\)，故每个商格点一次。

自然候选是
\[
 Z\!\begin{pmatrix}s&t\\h&Y\end{pmatrix}^2
 \ \stackrel{?}{\le}\
      Z(Y-rh,s+t/r) Z(Y+rh,s-t/r).                                 \tag{F5}
\]
几何成立，\(r=1\) 由修订 C3 成立。\(r>1\) 暂未证。F3 给该右端几何平均的对数费用至少
\(c_m[T^2t^2/r^2+r^2h^2]\)。由两轴二阶界也有同阶上端，故在下穿峰 C4 上最优 \(r\asymp T\)，短边偏移 \(O(\delta/T)\)，代价 \(\asymp_m\delta^2\)。

**与主文结合后目标会改变。** 若在主文 P7 的 \(Y_+\) 处可对全部充分小 \(\delta\) 取得 F5，甚至只需一个 \(r\asymp T^{3/2}\)，则 [P2](Tilt.md) 可以把完整 \(O_m(T^3)\) 送回原峰。具体地，P7 同一有限首簇给
\[
 L_{YY}(Y_+,1)=O_m(T^{-2}),\qquad
 L_{xY}(Y_+,1)=O_m(1),\qquad L_{xx}(Y_+,1)=O_m(T^2).               \tag{F6}
\]
首簇的 \(a-\lambda_i\) 在归一首簇热权下二阶矩 \(O_m(T^{-2})\)，因 \(z^2e^{-Y_+z}\le C/T^2\) 且簇秩有界。其混合项是 \(\operatorname{Tr}\sigma J_0\) 加上 \(Y_+\) 乘 \(\lambda_i\) 与 \((J_0)_{ii}\) 的协方差。平台占比 \(O_m(T^{-3})\)，故附加长时方差为 \(O_m(T^{-3})\)，混合项附加 \(O_m(T^{-2})\)。余根可在 \(|Y-Y_+|\le 2\) 上用 #302 L2 的实 \(Y\) 估计。要将 \(Y\) 导数也纳入，可直接对删簇余项
\(R(t,x)=Z(t,x)-h_n-\sum_{i\le d}e^{t\lambda_i(x)}\)
用实 \(x\) 的剩余正谱。二阶 \(t\) 导由 A277.2 及固定间隔直接给 \(O(e^{t(a-\epsilon)})\)，一阶由初始割线与积分给同阶上端。混合导用 \(R_x\) 在实 \(t\) 的 #302 L2 导数界和 \(R_{xtt}\) 的粗上端作小步差商。后者至多 \(O(T e^{ta})\)，因为总迹按主文 P5 后的混合 Cauchy 界，首簇在中心取 \(J_0\) 后直接求导。取步长 \(e^{-\epsilon T/2}\) 即可。

P3 中二次型随 F5 改成
\[
     (2/r^2)L_{xx}- (2/Y)L_{xY} +(r^2/(2Y^2))L_{YY}.
\]
代 F6 及 \(r\asymp T^{3/2}\) 全部为 \(O_m(1/T)\)，其余项及 B7 仍为 \(O_m(1/T)\)。因此 P7 右边可换为 \(C_m T^3 e^{aY_+}\)，P4 和 P2 左端权 \(O_m(\log T/\sqrt T)\) 恰可吸收全部三幂。这里的 \(r\) 在每个固定 \(T\) 上先选，之后才令 \(\delta\) 趋零，所以无需对 \(\sqrt T\delta\) 给统一的非小位移估计。此段为条件归约，尚缺 F5 的真实短时核证明。

更一般地，只要原场在上述右端对选定的 \(1\le r\le T^{3/2}\) 满足 F5，或者满足其对数版加上 \(O_m(\delta^2/T)\) 的误差，P2 即给
\[
                     E_{p_1}k^2\le C_m(T^3+T^6/r^2+r^2).
\]
例如若能证明 \(r\asymp T\)，可得 \(O_m(T^4)\)。这些条件只需二阶上极限，不需全斜率。

还可以把目标表成一道不含折返的同号试验。取主文 P3 的 \(Y=Y_+\)、负端 \(s,t,h,Y'\)，记
\[
 D(\delta)=\log Z\!\begin{pmatrix}s&t\\ h&Y'\end{pmatrix}
                       -L(Y',s).
\]
对每个固定 \(Y\) 先令 \(\delta\downarrow0\)，则有
\[
 \limsup_{\delta\downarrow0}
 \left|\frac{D(\delta)}{\delta^2}
      -\frac{2\pi^2 E_{p_1(Y)}k^2}{Y^4}
      +\frac{L_x}{Y^2}+\frac{L_Y}{Y}\right|
                 \le C_m/T .                                      \tag{F7}
\]
这里 \(p_1(Y)\) 是普通空间 \((Y,1,1)\) 在热时一的完整热概率。事实上 B7 给
\(F_q(-\delta)+F_q(\delta)=2F_q(0)+O(\delta^2/T)\)。
由 B4、B3 及 A1 在热时 \(1/2\) 的二阶可积性，在固定层的正端可用支配收敛得到精确角亏系数。代入主文 P3 之前列出的三个几何差，两个分母的对数一阶项共同抵消，即得 F7。无需对两道不同实缝作联合解析延拓。于是
\(\limsup_{\delta\downarrow0} D(\delta)/(th)\le C_m\)
在上述右端与该处完整 \(O_m(T^3)\) 等价，也足以由 P2 传回峰心。F7 是定位等价条件，不能把它单独当作这个上端。

## 3　单靠任意大块的矩阵代数不够

记 \(X\) 为两条公共水平接边的合指标，\(i,i'\) 为 A 的底、顶余段，\(j,j'\) 为 B 的右下、左上余段。每个层间的两条公共边用 \(y,z\) 编号。按上述布局，一层的矩阵为
\[
   M_{i'y'z'j',\,iz yj}
      =\sum_X A_{X,i'y',iy} B_{X,j'j,z'z}.
\]
这里输入顺序中第二、第三项有交换。多层闭合是 \(\operatorname{Tr} M^{2r}\)。普通双块竖向传递的两矩阵，忽略不改变奇异值的输入输出排列，是
\[
       R_A=\sum_X A_X\otimes A_X,\qquad
       R_B=\sum_{X,j',j}B_{X,j'j}\otimes B_{X,j'j}.
\]
对真实可反射的块，左右反射把一条竖向传递的两个半宽块互认，上下反射使这只整行传递自伴，切向反序与换面正交对合在两端以正交变换出现。因此 F5 右边分别是 \(\operatorname{Tr}(R_A^tR_A)^r\) 与 \(\operatorname{Tr}(R_B^tR_B)^r\)。可直接看两份 A 共用左右边后，第一份沿上下方向编号，第二份用左右镜像恢复，所得双块两端只是统一重排。下一层用上下镜像，\(2r\) 层后正好闭合。B 同理。

若丢掉真实大块关系，想把这条结论当作对任意非负 A、B 的不等式，\(r=2\) 即失败。令 \(X\) 只有一个值，其余均二值，按字典序取
\[
 A_{i'y',iy}=\begin{pmatrix}1&0&0&3\\0&2&0&0\\0&0&7&0\\3&0&0&0\end{pmatrix},
 \qquad
 B_{j'j,z'z}=\begin{pmatrix}7&0&0&2\\0&0&3&0\\0&3&0&0\\0&0&0&2\end{pmatrix}.
\]
由本地复算可直接得到严格反号。这里 B 左右两余段都保留，计算对象为完整闭合，并未用错误的部分迹等同。此例排除任意非负矩阵的多层推广，不是同一 Wilson 格点张量产生的反例。它没有推翻 F5 的原场版本。

按上述顺序，此例
\[
 \operatorname{Tr}M^4=6821184,\quad
 \operatorname{Tr}(R_A^tR_A)^2=6843456,\quad
 \operatorname{Tr}(R_B^tR_B)^2=6784519 .
\]
左端平方超过两个右端的乘积 \(98\,993\,904\,192\)。

## 4　正定键模型也能检出错误的余段处理

有人可能先把 \(B\) 的余段 \(j,j'\) 读为一层传递的额外输入、输出腿，置
\[
     (\widetilde B_X)_{j'z',jz}=B_{X,j'j,z'z},\qquad
     W=\sum_X\widetilde B_X\otimes\widetilde B_X .
\]
对一层 \(M\) 去掉整组输入的交换后，它成为 \(\sum_X A_X\otimes\widetilde B_X\)。将 \(|\operatorname{Tr}M^{2r}|\) 上控为 Schatten \(2r\) 次幂，再展开 \(\operatorname{Tr}(M^tM)^r\)，对 \(2r\) 个 \(X\) 的整组用 Cauchy，确有
\[
 |\operatorname{Tr}M^{2r}|^2
 \le \operatorname{Tr}(R_A^tR_A)^r\ \operatorname{Tr}(W^tW)^r .
\]
但最后一项可能严格大于 \(\operatorname{Tr}(R_B^tR_B)^r\)。这次可以在同一最近邻正模型内检出误差。

取两态实自旋，每根边的权为
\[
    \begin{pmatrix}5&4\\4&5\end{pmatrix},\qquad
    V_0=(1,2),\quad V_1=(2,1).
\]
每个格点用 \(T_{lrdu}=\sum_{\sigma=0,1} V_\sigma(l)V_\sigma(r)V_\sigma(d)V_\sigma(u)\)。键权是 \(V_\sigma\cdot V_{\sigma'}\)，两本征值 \(9,1\)，各轴真实一步传递是正定键的张积两侧乘以层内正对角权的平方根。取 \(a=3,b=2,c=2,d=1,r=2\)，从同一局部张量拼 \(2\times2\) 的 B。精确整数复算得
\[
 \operatorname{Tr}(W^tW)^2-\operatorname{Tr}(R_B^tR_B)^2
  =278727829745015619878423171471057911967948597760000>0 .
\]
第二项另按普通自旋直接算 \(Z(4,8)\) 复核。对周期 \((5,1),(2,6)\)，以 \(x-5y\bmod28\) 编号直接算 28 点自旋迹，完整 F5 在这组参数仍成立。故此例排除了靠键正定性把这一个单次序上端换成普通矩形的做法。它未排除多次序的插值，也未把自旋模型当成 Wilson 原场。
