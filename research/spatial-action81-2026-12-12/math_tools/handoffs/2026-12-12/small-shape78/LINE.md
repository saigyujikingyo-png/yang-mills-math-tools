# 按轴绕圈选出破缺方向和正交横截

本目录研究 \(SU(N)\) 的原空间表，\(N\ge2\) 固定，取任一固定忠实酉表示和归一实迹度量。角和不变子空间用定义表示读。所有弦距都与群测地距可比，两种表示只影响常数。沿 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的核、概率 Haar 与 Gauss 投影。写
\[
 h=\beta^{-1/2},\quad 4\le L_j\le L=h^{-o(1)},\qquad
 V=\prod_j L_j,\quad E=3V,\qquad
 \delta=h^{99/100},\quad \eta=h^{2/5},\quad h_0=h^{3/1000}.
                                                                    \tag{1299}
\]
\(V,E\) 也作次数标记，分别指站点和正边的数目。各表的范数均为未除体积的欧氏二范数，\(P(L)\) 表逐式可变的固定多项式上界。令
\(R(X)^2=\sum_f|P_f(X)-I|^2=2 S(X)\)，每张空间几何面只取一次。

## 1　域和选择

定一轴 \(i\)，\(m=L_i,\ M=V/m\)，及 \(1\le k<N,\ n=N-k\)。写
\[
 \begin{split}
  G&=SU(N),\qquad H=S(U(n)\times U(k)),\qquad
              \mathfrak g=\mathfrak h\oplus\mathfrak m,\\
  Q&=\dim_{\mathbb R}\mathfrak m=2nk,\qquad
   J=\operatorname{diag}(\mathrm i k I_n/N,-\mathrm i n I_k/N),\qquad
                     C_{\rm ad}|J|^2=Q .
 \end{split}                                                        \tag{1300}
\]
\(\mathfrak m\) 为两个非对角块，\(\mathfrak h\) 是块对角。分裂按任一不变度量正交，末式由非零根差均为 \(\pm1\) 得到。\(G/H\) 是秩 \(k\) 复子空间的 Grassmann 流形，基点为后 \(k\) 维，度量取商度量。\(k=1\) 时即题设单根对应的直线。

任取每个顶点 \(x\) 出发的轴绕圈 \(U_x(X)\)。本页取
\[
 \begin{gathered}
    R(X)\le C_0\delta,\qquad
    x_1\ge\cdots\ge x_N,\quad \sum_a x_a=0,\quad x_1-x_N\le2\pi,\\
   \min_{a\le n<b} d(x_a-x_b)\ge\theta,\qquad
   c_0 h_0\le\theta\le1,\qquad d(t)=\operatorname{dist}(t,2\pi\mathbb Z).
 \end{gathered}                                                     \tag{1301}
\]
第二行要对各 \(U_x(X)\) 的闭室本征角成立。可先在一个根上加强常数验证，因为同轴各圈共轭后相差 \(O(L^2 R(X))\)，由按矩形逐次换面得到，闭室角亦局部 Lipschitz。后者可将两个矩阵用短测地连接，对简单谱处取角导数再经置换及整数平移折回闭室，最后以一般位置逼近，见 [ALCOVE §1](../small-coulomb77/ALCOVE.md)。两簇内部允许重根。(1301) 本身不限制另外两轴。后文 [SLOPE](SLOPE.md) 在这里再用同簇角径 \(\le C\eta\)。

令 \(\mathscr L^0_x(X)\) 为 \(U_x(X)\) 的后 \(k\) 维谱空间。两簇由正圆隙分开，且跨簇的实序壁和周期间切口均未碰到，故该选择光滑、规范等变。只需局部谱投影，不需选簇内本征基。对 \(l\in(G/H)^V\) 置
\[
   {\cal E}_X(l)=\tfrac12\sum_{e=xy}
             \operatorname{dist}_{G/H}(l_x,X_e l_y)^2,\qquad
                      \mu=c\,\theta/m
                                                                    \tag{1302}
\]
其中 \(c>0\) 为下文固定的小常数。一个边取 \(x\) 为始点、\(y\) 为终点，\(X_e\) 将终点空间搬至始点。

同一边对应的两绕圈共轭差至多为该边沿轴平移一周所过面弦长之和，轴向边的差为零。先各用 Cauchy，再对所有边求和，每面至多用 \(m\) 次，故这些差的总二范数至多 \(C m R(X)\)。对相邻两个圈先把后圈作对应共轭。任一前簇与后簇本征值之间的弦距离下端仍为 \(c\theta\)，由闭室匹配及 \(P(L)\delta=o(\theta)\)。在两套本征基之间，矩阵差的混合矩阵元等于本征值差乘本征向量内积，故两个后簇投影的距离至多为矩阵差的 \(C/\theta\) 倍。固定维数下投影距离与商距可比。于是
\[
          \sqrt{2{\cal E}_X(\mathscr L^0)}
                      \le C R(X)/\mu .
                                                                    \tag{1303}
\]
若 (1301) 的两场 \(X,Y\) 满足 \(\operatorname{dist}(X,Y)\le C\delta\)，逐圈比较边差的同一计算还给
\(\operatorname{dist}(\mathscr L^0(X),\mathscr L^0(Y))
 \le C\operatorname{dist}(X,Y)/\mu\)。

## 2　局部极小化

把 \(\mathscr L^0\) 逐点规变为基点。在任一靠近该选择的 \(l\) 下也作同样的规变，得唯一分解
\[
 X_e^g=g_x^{-1}X_e g_y=e^{p_e} A_e,\qquad
 A_e\in H,\quad p_e\in\mathfrak m,\qquad
 2{\cal E}_X(l)=\|p\|^2,\quad g_x H=l_x .
                                                                    \tag{1304}
\]
确实右商中基点的短测地为 \(\exp(tp)H\)，因为群中对应的测地始终水平。由法向图单射，\(p\) 正是终点的短对数。各 \(g_x\) 的剩余自由度为右 \(H\)，改变 \(A\) 作 \(H\) 规变，改变 \(p_e\) 只作始点的伴随等距。

定义
\[
 D_A:\mathfrak m^V\longrightarrow\mathfrak m^E,\qquad
 (D_A v)_e=v_x-\operatorname{Ad}_{A_e}v_y,\qquad
 P_A=I-D_A(D_A^*D_A)^{-1}D_A^* .
\]
对 \(l=\mathscr L^0\)，由 (1303) 得 \(\|p\|\le C\delta/\mu\)。故 \(U_x(A)\) 的后块与前块仍有至少 \(c'\theta\) 的圆隙，后块即后 \(k\) 个角。确实 \(U_x(X^g)\) 此时已经块对角，且与 \(U_x(A)\) 相差 \(O(m\|p\|)=o(\theta)\)。在
\(\operatorname{dist}(l,\mathscr L^0)\le b_*\mu^2\)
中，选择沿各站短测地移动的代表，\(A\) 与初值的变化至多 \(C b_*\mu^2\)。所以 \(b_*>0\) 足够小时有同样的簇标号和隙。沿任一轴绕圈求和 \(D_A v\)，得到
\((I-\operatorname{Ad}_{U_x(A)})v_x\)。
该伴随作用在 \(\mathfrak m\) 上的全部角正是跨簇角差，故左侧的模至少为 \(c'\theta |v_x|\)。再按 (1303) 的重用次数求和，固定 (1302) 中的 \(c\) 后有
\[
                \|D_A v\|\ge\mu\|v\| .
                                                                    \tag{1305}
\]

在 (1304) 中沿 \(g_x\mapsto g_x e^{t v_x}\) 求变分，边速度右平凡化为 \(-v_x+\operatorname{Ad}_{e^{p_e}A_e}v_y\)。测地平方的一半以 \(p_e\) 配对，且其与 \(\operatorname{Ad}_{e^{p_e}}a\) 的配对等于与 \(a\) 的配对。因而
\[
    {\cal E}'_X(l)[v]=-\langle p,D_Av\rangle,\qquad
 {\cal E}''_X(l)[v,v]=\|D_Av\|^2+O(\|p\|\|v\|^2).
                                                                    \tag{1306}
\]
第二式在 \(p=0\) 是短对数的微分平方。对小 \(p\) 在每一固定维数的边图内作一次 Taylor，余项至多 \(C|p_e|(|v_x|^2+|v_y|^2)\)。这里速度曲线在乘积商上是测地。

在上述球中有 \(\|p\|\le C(\delta/\mu+b_*\mu^2)\)。缩小 \(b_*\) 后，(1305)–(1306) 使 Hessian 至少为 \(\mu^2 I/2\)。乘积球可取强测地凸，半径固定上限独立于 \(V\)，因为分量在各自固定凸球内且到中心的平方和沿短测地凸。在边界上，初点一次项为 \(O(\delta b_*\mu)\)，二次下端为 \(c b_*^2\mu^6\)，而 \(\delta=o(\mu^5)\)。所以存在唯一内点极小 \(\mathscr L(X)\)，其定义对规变等变，且由隐函数定理局部光滑。极小值比较及强凸又给
\[
 \boxed{\quad
    \operatorname{dist}(\mathscr L,\mathscr L^0)
       \le C R(X)/\mu^2,\qquad
    X^g=e^p A,\quad \|p\|\le C R(X)/\mu,\qquad
                                D_A^*p=0 .
 \quad}                                                            \tag{1307}
\]
最后一项是精确正交，效力及于整个破缺顶点规空间。对 \(A\) 的全部 \(\mathfrak h\) 边变分，\(p\) 也逐边正交。只在所标号的球中取最近点。平坦轴可能另有其他不变子空间，在整个 Grassmann 积上极小化并不指定哪一支。

## 3　另外两轴的角

在 \(X=e^p A\) 的代表中，原 \(\mathscr L_x^0\) 与标准后块相差至多 \(C R(X)/\mu^2\)。若给定另外两轴在同一点绕圈、投到 \(\mathscr L_x^0\) 和其正交补再取酉极分解的同块角径上端，则该上端也传到 \(A\)，只需增加
\[
                 C\big(m_j R(X)/\mu+R(X)/\mu^2\big),
                    \qquad m_j=L_j .
\]
确实先用短等距将两个分解对齐，变动至多 \(C R(X)/\mu^2\)，然后用 \(m_j\) 条乘积的望远镜比较。与酉块的距离已经趋零，故压缩可逆，极分解的酉因子在这里一致 Lipschitz，由正矩阵逆平方根可见。角径对酉谱的扰动也是 Lipschitz。换基点时只需再加 \(P(L)R(A)\)。下页之后将证 \(R(A)\le C R(X)\)。因此原来的 \(4\eta\) 可用 \(5\eta\) 承接。没有约束两块中心之间的相对 \(U(1)\) 角。
