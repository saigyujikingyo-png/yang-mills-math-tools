# 利用带荷矩形和离散微分再扩大单对片的检验尺度

沿用 [MOTION](MOTION.md) 的真实测度、记号与假设。这一页只改动积分分部用的向量场，不改动可观察量 (30)。对固定 \(m\) 有如下更强的禁区。

**结论。** 任取 \(R\ge\max(R_0,2j+1)\)，令 \(R^3\le\sqrt\beta\)，以下各局部盒能嵌入。缩小常数 \(c_2\) 后有
\[
 \boxed{\displaystyle
 J\{D_j\le c_2/(\sqrt\beta R)\}
 \le C(1+\lambda)\left[
    \frac{R^3}{\sqrt\beta}+R^{-8}+
                         \left(\frac{L_0}{n}\right)^{3/2}\right].}    \tag{42}
\]
若不动切口两侧相隔
\(b=o(\beta^{1/6})\) 的某一对相应磁片，换号率必趋零。只要求两片上 (30) 不变时也成立。此处是单对检验，把许多对的坏概率相加要另付片对数目因子。第 (25) 式的同时指数上端仍有独立作用。

## 1　树规中的直线和

全页 \(\|\cdot\|_2\) 对实际普通圆取，不在钉住外场后使用矩形律。按 (31)、(39)，记
\[
 u(z)=R+|z-(x,0)|_1,\qquad
 B_e^\circ=\sqrt\beta\,|\widehat U_e-1|,\qquad
 F_p=\sqrt\beta\,\operatorname{Im}\widehat P_p .
\]
本页的 \(F_p\) 是面上的三维向量，区别于根点读数 \(F_x\)。在距中心 \(O(L_0)\) 内有
\[
 \|F_p\|_4\le C,\qquad
 \|B_e^\circ\|_2\le C\sqrt{u(e)},\quad
 \|B_e^\circ\|_4\le C u(e),\qquad
 \|(dA)_p-F_p\|_2\le C u(p)^2/\sqrt\beta .                           \tag{43}
\]
四次矩只用 (27) 逐面和三角不等式。支撑外再保留 \(20R+20\) 格余量即可做下面的平移，这在 (36) 的装箱里只改常数。

令 \(\nu\) 是一个面 \(p\) 的两个方向之一，\(1\le l\le4R\)。则
\[
 \left\|\sum_{j=0}^{l-1}F_{p+j\nu}\right\|_2+
 \left\|\sum_{j=0}^{l-1}(dA)_{p+j\nu}\right\|_2
                                      \le C\sqrt l .                  \tag{44}
\]
这里平移时使用相同的树根和树规，不能逐面重新选根。为证第一项，把这条带的面按顺序沿一条长边搬到同一角，乘积就是 \(1\times l\) 的矩形或其逆。逆向时统一改变方向。若 \(\nu\) 为另一坐标，可相应倒排乘积。每一步的搬运矩阵 \(Q_j\) 是至多 \(l+1\) 根树规边的乘积。由 (43) 逐项估计
\[
 \|(\operatorname{Ad}_{Q_j}-I)F_{p+j\nu}\|_2
                  \le C l\,U/\sqrt\beta,\qquad
 U=\max_{\text{条带及其邻点}} u .
\]
把乘积减一换为增量和，乘 \(\sqrt\beta\) 后的二范数误差至多 \(Cl^2/\sqrt\beta\)，由望远展开及逐面四次矩。对矩形用 (39)，合计至多 \(C(\sqrt l+l^2 U/\sqrt\beta)\)。第二项由 (43) 再加 \(ClU^2/\sqrt\beta\)。因为 \(U\le C R\log^2(2R)\)，
\[
 (l^{3/2}U+l^{1/2}U^2)/\sqrt\beta
      \le C R^{-1/2}\log^4(2R)
\]
一致有界。由此得 (44)。只在面内两方向上断言此界。

**方形面积给出的改进。** (38) 的短边也可换成长度 \(r\) 的整条直线路径。对应的 \(B\) 仍是两个实际端点间协变的等距乘法，故任一矩形的平均半迹 \(w_{r,l}\) 满足
\[
     w_{r,l}\ge w_{r,1}^{\,l}\ge w_{1,1}^{\,rl},\qquad
              E\beta|U_{r\times l}-1|^2\le C r l .
\]
第二步将一个格步的矩形旋转读轴，用 (39)。这里只在大 \(\beta\) 使用，基本面平均半迹为正。对一张 \(r\times r\) 方形，所有 \((dA)_p\) 的和恰是四周 \(4r\) 根树规边上 \(A_e\) 的有向和。用四元数乘积的望远展开，和周界乘积的 \(\sqrt\beta\) 倍虚部比较，二范数误差由 (43) 至多为 \(Cr^2 U^2/\sqrt\beta\)，其中 \(U\) 取周界最大 \(u\)。于是
\[
 \left\|\frac1{r^2}
     \sum_{i,j<r}(dA)_{p+i\mu+j\nu}\right\|_2
        \le C\left(\frac1r+\frac{u(p)^2}{\sqrt\beta}\right)
        \le \frac{C}{r}\left(1+\frac{u(p)^2}{R^2}\right)
           \quad(1\le r\le 2R).
\]
此处两个指标从零起，\(\mu,\nu\) 是该面方向。用到了 \(R^3\le\sqrt\beta\) 和 \(U\le C u(p)\)。直接对有向边界求和，避免了给每张内部基本面分别比较非交换乘积的费用。

## 2　把树规边写成梯度与平滑部分

以 \(\tau_\nu\) 记正向一格平移，\(\partial_\nu=\tau_\nu-I\)，格微分写为
\(d=\sum_\nu e_\nu\wedge\partial_\nu\)。
\(\iota_\nu\) 是对 \(e_\nu\) 收缩，故 \(d\iota_\nu+\iota_\nu d=\partial_\nu\)。对 \(r=1,2,4,\ldots\) 定义
\[
 S_r=\prod_{\nu=0}^3\frac{I+\tau_\nu+\cdots+\tau_\nu^{r-1}}r,\quad
 P_{r\nu}=(I+\tau_\nu^r)/2,\quad
 K_r=-\tfrac12\sum_{\nu=0}^3
   \left(\prod_{\mu<\nu}P_{r\mu}\right)
       (I+\tau_\nu+\cdots+\tau_\nu^{r-1})\iota_\nu .
\]
\(K_r\) 的行绝对和至多 \(2r\)。直接望远得到
\(S_r-S_{2r}=(dK_r+K_r d)S_r\)。
令 \(Q\) 为最小的不小于 \(R\) 的二次幂，求和只取小于 \(Q\) 的二次幂。精确地有
\[
 A=d\varphi+\widetilde A,\qquad
 \varphi=\sum_{r<Q}K_r S_r A,\qquad
 \widetilde A=A_*+\sum_{r<Q}A_r,\quad
 A_*=S_Q A,\quad A_r=K_r S_r dA .                                    \tag{45}
\]
局部张量由格尾点标记，不额外平移。对任一坐标 \(\nu\)，以下范数在标记点 \(z\) 逐点成立。设 \(w(z)=1+u(z)^2/R^2\)
\[
 \begin{array}{ll}
 \|A_r\|_2\le C\min(\sqrt r,w(z)),&\|\partial_\nu A_r\|_2\le C/\sqrt r,\\
 \|A_*\|_2\le C\sqrt{u(z)},&
                   \|\partial_\nu A_*\|_2\le C\sqrt{u(z)}/R,\\
 \|\varphi\|_2\le C R\sqrt{u(z)},&
                   \|\partial_\nu\varphi\|_2\le C\sqrt{u(z)} .
 \end{array}                                                         \tag{46}
\]
第一行用 (44) 和方形面积界分别给 \(\|S_r dA\|_2\le C/\sqrt r\) 及 \(C w(z)/r\)。对 \(\partial_\nu S_r\)，先把 \(\nu\) 方向平均换成两个端点的差除以 \(r\)，再用该面的**另一个**方向作 (44) 的平均，故得到 \(C r^{-3/2}\)。第二行直接沿 \(\nu\) 作端点差。第三行左侧用 \(K_r\) 行和与 (43)，右侧用 (45) 的前两行及 \(\sum_{r<Q}\sqrt r\le C\sqrt R\)。每个平移长度 \(O(R)\)，故所有 \(u\) 只改常数。

## 3　沿一个面内方向求和分部

将某一方向的所有面按尾点 \(z\) 标记，令 \(G_z\) 为任意有限支撑的向量读数。由 (44)，沿该面任一坐标向 \(\nu\) 有
\[
 E\left|\sum_z F_z\cdot G_z\right|
 \le C\left[
       r^{-1/2}\sum_z\|G_z\|_2+
       r^{1/2}\sum_z\|\partial_\nu G_z\|_2\right]\quad(1\le r\le Q). \tag{47}
\]
把 \(F_z\) 换成长度 \(r\) 的前向平均，得第一项。原值减平均等于
\((I-\tau_\nu)r^{-1}\sum_{l=1}^{r-1}\sum_{j=0}^{l-1}\tau_\nu^j F_z\)。
移一个差分到 \(G\)，再用 (44) 及 Cauchy 得第二项。这不需要 \(F,G\) 独立。

以下省略试探函数的指标 \(i\)，写 \(V=V_i\)。除 (29) 外还用
\[
 \sum|\partial_\nu V|u^p\le C R^{2+p},\qquad
 \sum|\partial_\nu dV|u^p\le C R^{1+p}\quad
       (0\le p\le2,\ \nu\text{ 为空间向}).                           \tag{48}
\]
同一 Fourier 估计多乘一个或两个差分符号即可。只选空间向避免时间绝对值折点处求二阶差分。每张面至少有一个空间向。

给 (47) 的 \(G_z\) 取 \(V\) 的一个固定平移分量乘 \(A_r\) 的一个固定平移分量，平移限于同一面上的端点。此时在 (47) 中取平均长度 \(l=\lfloor \sqrt r\rfloor\)，而 \(A_r\) 的尺度保留 \(r\)。按 (46)、(48) 和 \(w\) 的二次权，右端至多
\[
 C\left[l^{-1/2}R^3+\sqrt{l}\,(R^2+R^3/\sqrt r)\right]
 \le C r^{-1/4} R^3 .
\]
对二次幂 \(r\) 求和仍为 \(C R^3\)，没有对数损失。
取 \(A_*\) 时令 \(r=Q\) 并按权 \(u^{1/2}\) 求和，仍至多 \(CR^3\)。取 \(G_z=(dV)_z\,\varphi_z\) 时也令 \(r=Q\)，两项中的范数和分别至多 \(CR^{7/2},CR^{5/2}\)。这些估计对与固定有界矩阵作线性复合仍成立。因此
\[
 E\left|\sum F\cdot (V\,\widetilde A)\right|
     +E\left|\sum F\cdot(dV\,\varphi)\right|
                          \le C R^3.                         \tag{49}
\]
此处每一项表示上述固定分量、有限平移和有限线性组合。关键是先沿每个尺度的一个面内方向作求和分部，不能在求和前对每个面取绝对值。

## 4　按 (45) 调整原场向量场并保留散度

令 \(K=\mathbf i_\alpha\)，把虚四元数与实三维向量等同，括号为四元数交换子。将 (32) 改成
\[
 {\cal L} U_e=\beta^{-1/2} T_z^{-1}
       V(e)\big(K-\beta^{-1/2}[\varphi_z,K]\big)T_z U_e .             \tag{50}
\]
它连续光滑、局部、协变，完整流仍可逆。它的散度一般不为零。令 \(D_{e,a}\) 为 (32) 中仅在 \(e\) 上取单位系数、方向取 \(\mathbf i_a\) 的单边向量场。由其无散性
\[
  \operatorname{div}{\cal L}=
  -\beta^{-1/2}\sum_{e,a}V(e)
       \langle [D_{e,a}\varphi_z,K],\mathbf i_a\rangle .
\]
按 [MOTION 第 5 节](MOTION.md) 的树导数式，在任意边 \(f\) 上有
\(D_{e,a}A_f=c_{ef}\mathbf i_a+\epsilon_{ef,a}\)，
\(c_{ef}\) 为树路径和单边的带符号出现次数，\(|\epsilon_{ef,a}|\le C B_f^\circ/\sqrt\beta\)。因 (45) 逐颜色作同一标量运算，主项与 \(\mathbf i_a\) 平行，取括号再内积后消失。由 \(\varphi\) 的行和 \(O(R)\) 及 (43)
\[
 E|\operatorname{div}{\cal L}|
 \le C\beta^{-1}R\sum_e |V(e)|\sqrt{u(e)}\le C R^{9/2}/\beta .         \tag{51}
\]
若用作实际运输，沿流积分这个散度才是对数 Jacobian。以下只用它的一阶积分分部。

对 \(Y_l\) 求导时，仍按树架求导。树项的常数部分被 \(d^*W_l\) 消去。沿任一路径，(50) 中新增的系数和的二范数至多 \(CR\sqrt{u(z)}/\sqrt\beta\)，由 (46) 与 \(V\) 的直线和估计。把这些项乘树规边的误差，用 (43) 的二范数。再加不乘边误差的直接新增项，后者期望至多
\(C\beta^{-1/2}\sum|W_l V|R\sqrt u\)。合计
\[
 E|{\cal L}Y_{l\nu}-\delta_{\alpha\nu}(\Sigma_\sigma)_{il}|
       \le C(R^{5/2}/\sqrt\beta+R^{-8}) .
\]

最后展开真实作用导数。树架的导数对每个面价均消去。令 \(z_p\) 为面起点，按有向环路访问每根几何正边 \(e\)，\(s_e=\pm1\) 为其方向。令 \(Q_{p,e}\) 为从面起点到该**正边尾点**的树规前缀，负向访问时包括这一步。实部求导恰给
\[
 {\cal L} S=\sum_p F_p\cdot
      \sum_{e\in\partial p}s_e V(e)\operatorname{Ad}_{Q_{p,e}}
                       \big(K-\beta^{-1/2}[\varphi_z,K]\big).
\]
这里 \(z\) 是 \(e\) 的正边尾点。对 \(\operatorname{Ad}\) 一阶展开，令
\(A_{p,e}\) 是同一前缀上的带符号 \(A\) 和。常数项为 \(K\)，一阶项为
\[
 \beta^{-1/2}[A_{p,e}-\varphi_z,K]
    =\beta^{-1/2}[\widetilde A_{p,e}-\varphi_{z_p},K] .
\]
这就是选取 (50) 符号的原因。每个前缀至多四根边，全局余项逐构形至多
\(C\beta^{-1}\sum_{f\in\partial p}[(B_f^\circ)^2+B_f^\circ|\varphi_z|]\)。
这是单位四元数乘积的二阶望远余项及
\(|\operatorname{Ad}_Q-I|\le 2|Q-1|\)，无需小场事件。
乘 \(|V(e) F_p|\) 再求和，(43)、(46) 与 Cauchy 将余项的期望控制在
\[
 \frac C\beta\sum_e |V(e)|
       \big[u(e)^2+R\,u(e)^{3/2}\big]\le C R^{11/2}/\beta .
\]
一阶项中的 \(\varphi_{z_p}\) 不依赖面内哪条边，符号和给 \(dV\)。故一阶项整体用 (49)。常数项为 \(\sum F_p\cdot K (dV)_p\)，换成 \(\langle dA_\alpha,dV\rangle\) 的一阶矩误差至多
\(C\beta^{-1/2}\sum|dV|u\le C R^3/\sqrt\beta\)，用 (43) 的二次矩估计边的平方。由 (29) 以及 \(R^3\le\sqrt\beta\)，遂得
\[
 E|{\cal L} S-\operatorname{div}{\cal L}-Y_{i\alpha}|
     \le C\left(R^3/\sqrt\beta+R^{-8}\right).                \tag{52}
\]
所有期望都在原 Wilson 全场上。

## 5　检验的结论

在盒外给定后，真实条件积分分部仍成立，只须把 (35) 前的作用导数换成 \({\cal L} S-\operatorname{div}{\cal L}\)。解特征函数的径向方程后对外场积分，使用刚刚得到的两个一阶矩上端。沿用 (40) 的条件方差估计，把其第一项换为 \(R^3/\sqrt\beta\)。最后按 (41) 的位移比较，附加项 \(R^3/\sqrt\beta\) 正好同阶，得到 (42)。对固定 \(m\) 取 \(R=\max(\lceil\beta^{1/16}\rceil,b)\) 即得所述禁区。

这个改进只使用纵向时间为任一格轴的反射正转移、短边矩形及局部平移的求和分部。若把第 3 节的 (47) 用成每个面各自取绝对值，或者把 (50) 当成无散流，就不能得到本页的证明。


## 6　不能把位移集中在极少数根边

还可在位移中把一次大变动的贡献截平。对任意两片、规变及平坦中心对齐后的 \(d_e\)，定义
\[
 {\cal U}_j(R)=\frac1{n^3}\min_{g,\zeta}
     \sum_{e\text{ 在两片内}}\min\big(\sqrt\beta R\,d_e,\ L_0^3\big).
                                                                    \tag{53}
\]
在 (42) 中可把左端事件改为 \(\{{\cal U}_j(R)\le c_3\}\)，调整常数即可。在 (25) 中按那里的每对片所用 \(R\) 计算 (53)，也有同样替换。

证明时先按 (53) 取最优对齐。把达到截点的边所影响的根位置全部剔出，每根边至多影响 \(CL_0^3\) 个位置，剔出比例至多 \(C{\cal U}_j(R)\)。因 (30) 介于零和一，这部分的平均误差至多同一上端。其余根的全部空间树和读数路径都避开这些边。在 [MOTION 第 7、8 节](MOTION.md) 的逐根上端中，按原总体积分母对其余根求和，所有项非负，故可用未达截点的边的总距离除以 \(n^3\) 替换 \(D_j\)，此量至多 \({\cal U}_j(R)/(\sqrt\beta R)\)。对面及树规边平方的平均仍使用原总体上端。取 \(c_3\) 充分小即得断言。

特别地，在 (25) 的同一个好集内，任意对齐在每对片上都须至少有 \(c n^3/L_0^3\) 根边移动 \(\ge c/(\sqrt\beta R)\)。否则，小于此位移的至多 \(6n^3\) 根边在 (53) 中共付至多 \(6c\)，较大的边共付至多 \(c\)。首对片的 \(R=R_0\) 为常数，于是**正比例的空间边必须移动至少常数倍 \(1/\sqrt\beta\)**。这排除了只依靠稀疏位置的大变动来承担全部原边位移的方案。它仍然没有把位移当成作用差加 Jacobian 的净费用。


