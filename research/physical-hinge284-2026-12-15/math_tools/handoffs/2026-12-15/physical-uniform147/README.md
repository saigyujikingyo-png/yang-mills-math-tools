# 第 147 轮 P2　原作用的比热下界和六面作用的逐点二阶系数

2026-12-16。编号 U。沿用 [第 146 轮 F1–116](../physical-force146/README.md) 的各向同性四维基本表示 \(SU(2)\) Wilson 积分。除 U72 明列的带源扩展外均无源。正边取概率 Haar，群元取单位四元数，实部是基本半迹。第 2–6 节的比热下界只需单面尾界，在这里重证。第 7 节起的改进另用 F79、F87 及 F112 的压强值上端。第 19 节逐项说明对 F 的独立核查和物理尺度的剩余差距。

## 1　结论和量词

裸耦合为 \(s\)，时间格数 \(R\ge 2\)，空间格数 \(N_i\)，四维顶点数 \(M=R N_1N_2N_3\)。所有导数均在整组格点数固定时取。置

\[
 S=\sum_p (1-\operatorname{Re}U_p),\qquad
 p_R(s)=M^{-1}\log\!\int e^{-sS}\,dU,\qquad
 A_R=-p_R'=M^{-1}E_s S .
\]

每点计六张正向面。时间只有两格也按起点区分正边。下列常数与各周期无关。\(R=\infty\) 表有限三维空间的首根真空，\(p_{\rm th}\) 表各轴同时趋于无穷的压强。两者的导数分别按 F80、F113 读。记 \(A_{\rm th}=-p_{{\rm th},+}'\)，即采用右导数，另列双侧读法时除外。\(1/\infty=0\)。

**原有限盒的比热。** 当 \(s\) 足够大，三条空间边至少 \(s^2\)，任意整数 \(R\ge2\)，有

\[
 \boxed{\quad s^2p_R''(s)=\frac{s^2}{M}\operatorname{Var}_s S
      \ \ge\ \frac92-C(1+\log s)^2
                       \left(\frac1s+\frac1{\sqrt s R^2}\right).\quad} \tag{U1}
\]

不对裸耦合平均。证明中的正质量和大面上的正对角阵只用来选择分部积分向量场，作用、测度和周期均不改。

**原六面作用。** 在 \(\beta\le s\le 2\beta,\ N_i\ge 2\lceil(2\beta)^3\rceil\) 上，任意固定 \(\delta>0\)，全部时长及真空同时满足

\[
 \boxed{\quad
 s\left|A_R(s)-\frac9{2s}-\frac{c_{\rm vac}}{s^2}\right|
 \le C_\delta\beta^\delta
         \left(\frac1{\beta^{3/4}R^2}+\frac1{\beta^{5/4}}\right).
 \quad}                                                          \tag{U2}
\]

\(c_{\rm vac}\) 是 [H48](../physical-heat144/README.md)、[F18、F67](../physical-force146/README.md) 的同一常数。在 \(R\ge\beta^{1/4}\) 逐点识别了 \(s^{-2}\) 项。四维热力学压强的左、右导数也各有真空档的上端。特别对任意固定 \(\gamma<5/16\) 有

\[
   \sup_{\substack{\beta\le s\le 2\beta\\2\le R\le\beta^\gamma\\R'\ge R}}
             sR^4 |A_{R'}(s)-A_R(s)|\longrightarrow0,                \tag{U3}
\]
其中 \(R'\) 可为真空。在 \(R'=2R\) 的读法上，F49、F70 已给到 \(\gamma<1/6\)。U3 同样按六面读，若用球梯度换成力平方，系数仍是 F55 后的 \(s/12\)。

**长圆。** 令 \(L_*=2\lceil(2\beta)^3\rceil,\ l(\mathbf n)=\min_i n_i\)，一条边可为无穷。记 \(s=\beta x,\ Y_{\mathbf n}(x)=s|A_{\mathbf n}(s)-A_{\rm th}(s)|\)。对 \(L'\ge L_*\) 有

\[
 \begin{split}
 \int_1^2 \sup_{l(\mathbf n)\ge L'}Y_{\mathbf n}^2\,dx
     &\le C_\delta \beta^{-17/8+\delta}/L',\\
 \left|\left\{x\in[1,2]:
      \sup_{l(\mathbf n)\ge L_*}\sqrt{l(\mathbf n)}Y_{\mathbf n}>v\right\}\right|
     &\le \min(1,C_\delta\beta^{-17/8+\delta}/v^2),\qquad v>0 .
 \end{split}                                                       \tag{U4}
\]

F113–114 的指数为 \(9/8\)。U4 的改进来自在取导数以前扣掉所有候选函数共有的一份曲率。第 8 节给出任意裸参数窗口、指定的加细序列和带平移序列能分别得到的结论。U2 无例外，U4 仍有例外，特别不以 U4 代替指定历史上的长圆逐点估计。

**其余结论的位置。**

| 对象 | 式号 | 能直接读出的范围 |
|---|---|---|
| 给定墙外后预测一份原场的六面和 | U58、U69、U74–76、U86–90 | 每根群值可自适应精确读取。指定裸斜率下，固定四体积的 \(k^{-4}\) 窗口允许留下 \(O((\log k)^2)\) 根未读边，常数成功率需要同一阶上端。 |
| 指定网格的六面期望差 | U77–82 | 整数层的平方和尾界及带符号部分和允许逐层取小范围内最坏的裸参数，不用共同平移。保留第 17 节的网格条件。 |
| 原截面体积 | U45–57、U83–84 | 轨道体积、低根精确幂次和实际场截断行列式的双向比较。 |
| 局部作用的协方差和信息 | U92–96 | 格胞权重的原压强比较。指定历史上，\(n\log s/s\to\infty,\ n\le s^{3/2-\epsilon}\) 且相对边界趋零时，格胞和逐层有条件高斯极限。长距离两点函数另有分离方向的差分上端。 |

第 19 节给出独立核查与正谱反测，第 23 节列出[独立复算](check.py)。这些结论尚未得到固定物理四体积上 \(l^4\) 乘六面期望差的逐层上端。

## 2　选取向量场

以下在有限格作微分。\(E=E_s\)，\(L=1+\log s\)，令

\[
 m=c_0\sqrt{L/s},\qquad J=L+s^{1/4}/R ,
 \qquad \rho_p=|1-U_p|,\quad \rho_p^2=2(1-\operatorname{Re}U_p).
\]

\(m\) 是直接加在二阶阵上的数，\(c_0\) 为充分大的固定常数。为避免少数大曲率面上求逆失效，会用一个局部光滑截断。所需尾界是

\[
  E e^{s\rho_p^2/4}\le C,\qquad
       \|\rho_p\|_{L^r(E)}\le C\sqrt{r/s}\quad (r\ge2).              \tag{U5}
\]

用 [F41](../physical-force146/README.md) 的一轴证明即可，以下写明单面的系数。沿本面所含的一个空间轴转移，将这一步中对应一条电边的卷积耦合由 \(s\) 降到 \(s/2\)。其 Haar 总质量在两者之比有常数上端，由 \((2/\pi)\sin^2\theta\,d\theta\) 直接积分。归一卷积在维数 \(j\) 的表示上的根为 \(I_j(s)/I_1(s)\)，用特征标 \(\sin(j\theta)/\sin\theta\) 对 \(e^{s\cos\theta}\) 分部积分即得。各相邻比 \(I_{j+1}/I_j\) 为密度正比于 \(e^{st}(1-t^2)^{j-1/2}\) 的均值，由幂级数积分或分部积分可验，导数为方差。因此改动后的卷积核在正算子序下至多为常数倍原核。张量积、点规压缩及两侧相同的磁半片乘子保序。与其余各步组成的正幂取迹，给 U5。未把多张面当作独立。

取乘积单位三球的双不变度量，向量用 \(\dot U_e U_e^{-1}\) 平凡化。点色空间维数 \(3M\)，边色空间维数 \(12M\)。设

\[
 g=\nabla S,\quad H=\nabla^2 S,\quad
 (Dz)_{x,i}=z_x-\operatorname{Ad}U_i(x)\,z_{x+\hat i},\quad
 \Delta=D^*D,\qquad A=\bigoplus_{i=0}^3\Delta .
\]

\(H\) 是对称的 Riemannian Hessian，\(A\) 在每个方向只按边的起点运输。下文不带下标的 \(A\) 仅为这个矩阵。点规生成元 \(Dz\) 随 \(U\) 变动。由 \(D^*g=0\)，对任意边向量 \(v\) 有

\[
             \langle v,HDz\rangle
                    =-\langle g,(\nabla_vD)z\rangle.               \tag{U6}
\]

这条式子的右边只有本边两端的点变量和本边的 \(g\)。导数取在边流形上，点色空间用平凡联络。

**局部比较。** 设 \(B_0=H+DD^*-A\)。行列的邻接半径、每行非零个数均有绝对上界，每个条目由附近有界张 \(\rho_p\) 的和上控。证明可在覆盖格列出固定半径的行模板。对平坦零场，\(H\) 为普通旋度平方，加 \(DD^*\) 后正好是逐方向点 Laplace。将模板内一棵坐标树的边规到一，其余边由有界张面填充的树路给出，故模板到平坦模板的误差为上述和的常数倍。搬回时三份矩阵都按起点共轭，结论不变。短时间圈把模板按周期折回，同一条目的原像数有固定上端。等价地可在多重时间覆盖上把切向量重复，限制二次型再除覆盖数，导数和 Hessian 均给原式。这避免在两格圆的整个时间方向要求平坦规范。

取 \(0<\eta\ll1\) 为固定常数。选 \(\psi\) 光滑非负，在 \([0,1]\) 为零，在 \([2,\infty)\) 为一，值至多一。在边 \(e\) 的三个颜色上加同一标量

\[
 W_e=C_1\sum_{p\ \text{在 }e\text{ 的固定邻域}}
              \rho_p\,\psi(\rho_p/(\eta m)),\qquad
 G=H+DD^*+W,\qquad Q=(G+mI)^{-1},\quad P=(\Delta+mI)^{-1}.           \tag{U7}
\]

邻域包含上面行和列所需全部面。用 \(2|v_i v_j|\le v_i^2+v_j^2\)，先选 \(C_1\) 足够大、\(\eta\) 足够小，使 \(|\langle v,B_0v\rangle|\le \langle v,(W+mI)v\rangle/2\)。于是

\[
 \tfrac12(A+mI+W)\preceq Q^{-1}\preceq 2(A+mI+W),
 \qquad DD^*\preceq 4A,\qquad
 \|Q^{1/2}H Q^{1/2}\|+\|Q^{1/2}D\|\le C .                         \tag{U8}
\]

中式由四个方向后向差分和的平方上端给出，每一本向前后差分的二范相同。最后一式直接由前两式和 U7。\(W\) 沿每个坐标的一阶导有界，二阶导至多 \(C/m\)，因 \(\rho_p=0\) 附近截断恒零。\(W\) 及导数非零时邻域至少有一张面 \(\rho_p\ge\eta m\)。由 U5 可增大 \(c_0\)，使每个固定位置这一概率 \(\le s^{-100}\)。从始至终只把这份费用按位置相加。


## 3　逆的列和一个一阶收缩

令 \(Q_0=(A+mI)^{-1}\)，\(r\) 为同一周期的标量 \((\Delta_{\rm fl}+mI)^{-1}\)。\(P,Q_0\) 的色块范数受 \(r\) 逐项支配。以下 \(e_i\) 表单个点色或边色的单位向量，由维数区分。

### 3.1　无需全盒好事件

对标量懒游走 \(K=I-\Delta_{\rm fl}/16\)，有
\[
 r=(16+m)^{-1}\sum_{j\ge0}
        (16/(16+m))^j K^j,\qquad
 r_{xx}\le C,\qquad \sum_y r_{xy}^2\le C J .                       \tag{U9}
\]
在 \(j\le s^2/3\) 时，归一 Fourier 基给
\(K^j(x,x)\le C[(1+j)^{-2}+R^{-1}(1+j)^{-3/2}]\)。
确实每个轴用 \(\min_{n\in\mathbb Z}|t-2\pi n|^2\lesssim 1-\cos t\)，再将一维高斯和按网格步长上控。其余 \(j\) 用一即可，因质量权的尾比任意固定负幂小。平方逆在级数中多 \(j+1\) 和一个有界因子，故其对角上端为 \(C(L+m^{-1/2}/R)\le C J\)。协变游走每步乘正交矩阵，支配随之成立。

由 U8–9，
\[
 Q_{ii}\le C,\qquad
 \|D^*Q e_i\|\le C,\qquad
 \big\|\,\|Q e_i\|_2\,\big\|_{L^r(E)}
              \le C\sqrt J\,(1+\sqrt{r/L})\quad(r\ge2).             \tag{U10}
\]
前两条是确定性的。为证末条，写 \(C_2=G-A=B_0+W\)，各行仍由附近 \(\rho_p\) 之和控制。用 \(Q=Q_0-Q C_2 Q_0\)，\(\|Q\|\le 2/m\)。将 \(L^r\) 范数移入向量二范，U5、U9 给
\[
 \big\|\,\|C_2 Q_0 e_i\|_2\,\big\|_{L^r(E)}
                                      \le C\sqrt{r J/s}.
\]
没有把场依赖的逆与场分开求期望。取 \(r=2L\) 后用 Markov，取大固定 \(C_3\) 得每列
\[
         \mathbb P(\|Qe_i\|_2>C_3\sqrt J)\le s^{-100},
               \qquad E\operatorname{Tr} Q^2\le C M J .            \tag{U11}
\]

还会用到 \(X=Qg\) 在一根边上的确定性粗界。\(G+mI\) 的谱在 \([m/2,C_4]\)，半径有界。把逆写成 \(C_4^{-1}\sum_{j\ge0}(I-(G+mI)/C_4)^j\)，第 \(j\) 项的行二范至多 \(e^{-c m j}\)，支撑至多 \(C(1+j)^4\) 个坐标。\(g\) 条目绝对有界，故 \(|X_i|\le C m^{-3}\)。这个上界与 \(M\) 无关，足以在 U11 的单列坏事件中使用。

### 3.2　邻项到平坦的比较

在一个固定半径小盒内沿坐标树取标架，记 \(Q_{\rm fl}\) 为 \(Q_0\) 的平坦值，仍用原周期。对小盒中任意指定的邻项，在该标架内有
\[
 \|(Q-Q_{\rm fl})_{ij}\|_{L^2(E)}
          \le C\big(s^{-1/2}L^2+R^{-2}\big)=:C\kappa .              \tag{U12}
\]
\(R\) 小于小盒直径的固定倍数时只需 U8–9 的粗界，\(R^{-2}\) 吸收常数，无需求这只小盒上的单值标架。其余情形，先用 \(Q-Q_0=-Q C_2 Q_0\) 及 U10 的四次矩，得单条目 \(L^2\) 上端 \(C J/\sqrt s\)。这在 U12 内，因 \(s^{-1/4}/R\le (s^{-1/2}+R^{-2})/2\)。

为比较 \(Q_0\) 和 \(Q_{\rm fl}\)，用 U9 的步路。长 \(j\le s^2/3\) 的步路无空间绕行，带非零时间绕数 \(n\) 的终点概率至多
\[
            C(1+j)^{-2}\exp[-c n^2 R^2/(1+j)] .
\]
把步路平分，一半用覆盖格上的最大点质量，另一半用有界独立步的偏移尾，再把两半交换。端点有界的固定位差调入常数。先对 \(j\) 求和再对 \(n\ne0\) 求和，得到 \(C R^{-2}\)。此处运输只用范数一。

零绕的终点差 \(w\) 有界。给定提升终点，增量可交换，长 \(a\le j\) 的子段净位移二矩至多 \(C a+(a/j)^2 |w|^2\)。这是从给定增量表中不放回抽样的方差界，也可先对随机表条件化再平均。将任一路逐层二分，在每个子段内将路换成按轴有序的坐标路。合并两半已排序的路时，异向交换所扫的面数至多常数乘两个子段净位移平方之和，同向往返直接消去。按层相加，填充面数的条件均值至多 \(C(1+j)\log(2+j)\)。最末坐标路与两端的树路只差有界张面。每扫一面，伴随运输的变化在算子范数中至多 \(C\rho_p\)，即使路径返回同一张原面多次也可用三角不等式和 U5。以 \(C(1+j)^{-2}\) 乘回终点概率，按 U9 求和得到 \(C L^2/\sqrt s\)。这个论证沿用 [F35](../physical-force146/README.md) 的路面填充，但保留每个邻项的二次矩。由此得 U12。

### 3.3　取消第一份偏差

对边色单位基写 \(T_a=\nabla_{e_a}G\)。每个 \(T_a\) 是对称阵，只有 \(a\) 的固定邻域内有非零条目，系数一致有界。定义
\[
 k=\sum_a T_a Q e_a,\qquad
 w=\sum_a T_a Q^2 e_a,\qquad
 h=\sum_a T_a Q H Q e_a.
\]
有
\[
  \|k\|_{L^2(E;\ell^2)}\le C\sqrt M\,\kappa,\quad
  \|w\|_{L^2(E;\ell^2)}\le C\sqrt M\,J,\quad
                       \|h\|_\infty\le C .                         \tag{U13}
\]
后两式分别用 U10 的四次矩及 \(|(QHQ)_{ij}|\le C\sqrt{Q_{ii}Q_{jj}}\)，后者由 U8。第一式的要点是 \(k\) 在全平坦一场为零。收缩在正交基变换下等变，统一共轭留住平坦一场，但每根边的三色空间没有非零不动向量。对每个输出位置单独用 U12 的标架。在局部树规下，\(T_a\) 与平坦值的条目差的 \(L^2\) 上端为 \(C/\sqrt s\)，由局部光滑、树路填充及 U5，\(W\) 的导数支撑只多 U7 的稀有事件。固定点规的作用是等距变换，协变导数按张量搬运。选树规只用于比较数值，不对所选树规求导。U12 给第一式。若 \(R\) 有固定上界，直接用每个 \(k_i=O(1)\)。


## 4　分部积分的费用

\(L^2(E;\ell^2)\) 下简记向量均方根为 \(\|\cdot\|_{2,E}\)。对向量场 \(V\)，令
\[
 \mathcal D_s V=\operatorname{div} V-s\langle g,V\rangle,\quad
    E[f\,\mathcal D_s V]=-E\langle\nabla f,V\rangle .
\]
由紧群 Haar 分部即得。以下在每个计算点用正规正交标架写协变导数，所有局部公式均可如此逐点计算。特别
\[
 X=Qg,\qquad Z=QH,\qquad
     \nabla X=Z+C_X,\qquad (C_X)e_a=-Q T_a X.                      \tag{U14}
\]

### 4.1　二范与一次项

把 \(V=QX\) 代入分部公式，利用 \(\nabla_a Q=-Q T_a Q\)，得
\[
  s E\|X\|^2
     = E\operatorname{Tr}(QZ)-E\langle w,X\rangle-E\langle k,QX\rangle .
                                                                    \tag{U15}
\]
\(|\operatorname{Tr}(QZ)|\le C\operatorname{Tr}Q\le CM\)，由 U8。置 \(Y=\|X\|_{2,E}\)，则
\[
   s Y^2\le C M+C\sqrt M\,(J+\kappa/m)Y .
\]
由于 \(J+\kappa/m\le C\sqrt s\) 对全部 \(R\ge2\) 一致，解二次不等式得到 \(Y\le C\sqrt{M/s}\)。保留 U15 中乘 \(m\) 的精度。置
\[
         \varepsilon_s(R)=L^2(s^{-1}+s^{-1/2}R^{-2}).
\]
便有
\[
 \begin{split}
  m\,|s E\|X\|^2-E\operatorname{Tr}(QZ)|
                    &\le C M (m J+\kappa)/\sqrt s\le C M\varepsilon_s(R),\\
  E|\operatorname{Tr} C_X|&=E|\langle k,X\rangle|
                            \le C M\varepsilon_s(R),\\
  E\|C_X\|_{\rm HS}^2&\le C M J/s\le C M\varepsilon_s(R).
 \end{split}                                                       \tag{U16}
\]
末行将每一列用 U14 按有限邻域展开。在 U11 的有关各列都合格时，该列的平方由 \(C J\) 乘邻域内的 \(X_i^2\) 之和控制，每个 \(i\) 只出现有界次。在该列的坏事件中，用 \(\|Q\|\le 2/m,\ |X_i|\le C m^{-3}\) 即够。所有含 \(s^{-3/4}/R\) 的项用 \(2s^{-3/4}/R\le s^{-1}+s^{-1/2}R^{-2}\)。

### 4.2　交叉项只在期望中估计

还需
\[
      |E\operatorname{Tr}(Z C_X)|=|E\langle h,X\rangle|
                                      \le C M\varepsilon_s(R).      \tag{U17}
\]
这里把每个条目先取绝对值再用 \(E\|X\|^2\) 会损失半个耦合幂。对 \(Qh\) 分部，
\[
             s E\langle h,X\rangle
            =E\operatorname{Tr}(Q\nabla h)-E\langle k,Qh\rangle .
\]
末项由 U13 至多 \(CM\kappa/m\)。为控第一项，记 \(F=QHQ\)，U8 给 \(F_{ij}=O(1)\)，
\(\|F\|_{\rm HS}^2\le C\operatorname{Tr}Q^2\)，后者可在 \(Q\) 的本征基用 \(q_i q_j\le(q_i^2+q_j^2)/2\)。导数为
\[
        \nabla_b F=-Q T_b F-F T_b Q+Q(\nabla_b H)Q .
\]
在 \(\operatorname{Tr}(Q\nabla h)=\sum_b\langle Qe_b,\nabla_b h\rangle\) 中，导到 \(T_a\) 时，\(a,b\) 及其余指标相距有界。二阶导的额外费用 \(C/m\) 只在 U7 的单处坏事件出现，期望总计 \(O(M)\)。导到 \(F\) 时，\(T_a\) 和 \(T_b,\nabla_b H\) 各将一组指标限制在 \(a,b\) 的固定邻域。于是每项是三个从 \(a\) 邻域到 \(b\) 邻域的 \(Q,F\) 条目相乘，另有有界局部系数。取一条目上端，另两条目平方平均，按 \(a,b\) 求和至多
\(C(\operatorname{Tr}Q^2+\|F\|_{\rm HS}^2)\)。
由 U11，第一项至多 \(CM(1+J)\)。除 \(s\) 即 U17。这里 \(k\) 在 U13 中有邻项到平坦的增益，\(h\) 只用一致有界性。

### 4.3　方差下界

对任一光滑向量场 \(V\)，有
\[
 E|\mathcal D_s V|^2
  = E\{\operatorname{Tr}[(\nabla V)^2]+2\|V\|^2+s H(V,V)\}.           \tag{U18}
\]
一次分部给 \(-E\langle V,\nabla\mathcal D_s V\rangle\)。在正规标架中换序 \(\nabla_i\nabla_j V^j=\nabla_j\nabla_i V^j-\operatorname{Ric}_{ij} V^j\)，再对 \(j\) 分部，关于 \(g_j\nabla_i V^j\) 的两项相消。单位三球的 Ricci 张量为二倍度量，乘积沿各因子相加，故得 U18。式中为矩阵平方的迹，允许 \(\nabla V\) 不对称。

展开 \(E[s(S-ES)+\mathcal D_s X/2]^2\ge0\)，用 \(sE\langle g,X\rangle=E\operatorname{div}X\) 及
\[
        H(X,X)=\langle X,g\rangle
                 -m\|X\|^2-\|D^*X\|^2-\langle X,WX\rangle .
\]
去掉最后两项带来的非负增益，得到
\[
 \begin{split}
 s^2\operatorname{Var} S
   &\ge E\operatorname{div}X-\tfrac14 E|\mathcal D_s X|^2\\
   &\ge \tfrac14 E\{3\operatorname{Tr} Z-\operatorname{Tr}Z^2
                               +m\operatorname{Tr}(Q Z)\}
                                  -CM\varepsilon_s(R).             \tag{U19}
 \end{split}
\]
第二步用 U14–18。保留 \(m\operatorname{Tr}(QZ)\) 才能在下一节消去质量一次项。


## 5　规范方向上的期望迹

置 \(N=QDD^*,\ T=D^*Q D,\ T_0=\Delta P\)，\(K=HD,\ K_W=WD\)。有精确等式
\[
       QD=DP-Q(K+K_W)P,\qquad
       T_0-T=D^*Q(K+K_W)P .                                      \tag{U20}
\]
从 \((G+mI)D=D(\Delta+mI)+K+K_W\) 即得。关键是 \(K\) 用 U6，可以再分部一次。

### 5.1　用于分部的局部矩阵元

以下五个边到点配对阵均视为从点色到边色的矩阵。用 \(B\) 泛指其中任一个，
\[
       QDP,\quad QD T_0 P,\quad QD T P,\quad
                       m Q^2 DP,\quad m QD P^2 .                   \tag{U21}
\]
对任一对指标 \(i,j\) 和任一单位边色方向 \(e_a\)，有确定性上界
\[
       |B_{ij}|+|(\nabla_a B)_{ij}|\le C\sqrt J.                   \tag{U22}
\]
这一步不对无质量的纵向投影求导。给出各矩阵因素的计费。

* \(Q'=Q,m Q^2\) 均有有界条目，且 \(\|D^* Q'e_i\|\le C\)，因为 \(\|Q^{1/2}D\|\le C,\ Q_{ii}\le C,\ m\|Q\|\le2\)。\(Q'D D^* Q\) 也有有界条目。\(P'=P,mP^2\) 有有界条目及 \(\|P'e_j\|\le C\sqrt J\)，由 U9。又 \(T_0=I-mP,\ \|T_0\|\le 1,\ \|T\|\le C\)。故 \(Q'D U P'\) 对 \(U=I,T_0,T\) 的条目至多 \(C\sqrt J\)。
* 导到 \(Q'\) 给 \(-Q T_a Q\)，或两项 \(-Q'T_a Q-QT_a Q'\)。导到 \(P'\) 是同样公式，用 \(\nabla_a\Delta\) 代 \(T_a\)。这些插入阵及 \(\nabla_aD\) 都只在 \(a\) 邻域内有界个位置非零，故用前一项的条目界即可。导到 \(T_0=I-mP\) 时可把 \(m\) 放在右边的 \(P^2\) 上。
* 导到 \(T\) 时，把
\[
       (\nabla_a D)^*Q D+D^*Q(\nabla_a D)-D^*Q T_a Q D
\]
夹在 \(QD\) 和 \(P\) 中。第一项在局部插入的两边用 \(QD,QDP\)，第二项用 \(QDD^*Q,P\)，第三项用 \(QDD^*Q,QDP\)。同样至多 \(C\sqrt J\)。

因而对 U21 中每一份 \(B\) 都有
\[
        |E\langle K+K_W,B\rangle_{\rm HS}|
                          \le C M\sqrt J/s .                       \tag{U23}
\]
确实 \(K_W\) 的有界条目只在 U7 的单处坏事件出现。由 U6，
\(\langle K,B\rangle_{\rm HS}=-\langle g,V_B\rangle\)，其中
\[
          V_B=\sum_{i,j} B_{ij}(\nabla_{e_i}D)e_j .
\]
\(j\) 为点色基。每个输出坐标只含有界个本边的输入，\(D\) 及前两阶导局部有界。在正规标架求导，U22 给 \(|\operatorname{div}V_B|\le CM\sqrt J\)。用 \(s E\langle g,V_B\rangle=E\operatorname{div}V_B\) 完成。若先对 \(K\) 取绝对值，这里通常只得到 \(s^{-1/2}\) 的幂。

### 5.2　不用对角化两份点阵

由 U20 和 U23，使用 U21 的前三份矩阵，得
\[
  |E\operatorname{Tr}(T_0-T)|+
      |E\operatorname{Tr}(T_0^2-T^2)|\le C M\sqrt J/s.               \tag{U24}
\]
平方差用 \(\operatorname{Tr}[(T_0+T)(T_0-T)]\)。另由 U21 最后两份及
\[
    m(\|DP\|_{\rm HS}^2-\|QD\|_{\rm HS}^2)
           =\langle K+K_W,\,mQ(DP+QD)P\rangle_{\rm HS}
\]
得
\[
        m|E\operatorname{Tr}(\Delta P^2-D^*Q^2D)|
                         \le CM\sqrt J/s .                        \tag{U25}
\]
这些是期望差的绝对值。

## 6　九个方向和比热下界

在 U19 中，\(Z=I-N-mQ-QW\)。展开迹多项式，含 \(QW\) 的项总期望为 \(O(Ms^{-100})\)。理由是各因子在同一相似变换 \(B\mapsto Q^{-1/2}B Q^{1/2}\) 后有一致算子范数，含 \(QW\) 的乘积秩至多 \(\operatorname{rank}W\)，其期望由 U7 控。其余项恰是
\[
       24M-\operatorname{Tr}T-\operatorname{Tr}T^2
                  -3m\operatorname{Tr}(D^*Q^2D)-2m^2\operatorname{Tr}Q^2.
                                                                    \tag{U26}
\]
最后一项的期望绝对值至多 \(CMm^2 J\le CM\varepsilon_s(R)\)。其余三项由 U24–25 换成点谱上的
\[
        \operatorname{Tr}(T_0+T_0^2+3m\Delta P^2).
\]
若 \(z=\lambda/(\lambda+m)\in[0,1]\)，每根给
\[
            z+z^2+3z(1-z)=2-2(1-z)^2\le 2 .
\]
点空间只有 \(3M\) 维，完全没有关于最小非零点根的假设。U26 在期望下至少 \(18M-CM\varepsilon_s(R)\)，代回 U19 并除 \(M\)，得到 U1。这里的 \(9/2\) 同时依赖四维、三色、点规迹以及 U19 中留下的质量修正。

**可单独使用的版本。** U1 对全四轴都长的候选盒给一份共同下曲率。取 \(s=\beta x,\ I=[1/2,3]\)，设
\[
        p_*(s)=p_0(s)+c_{\rm vac}/s,\qquad
        p_0(s)=3\log[(2\pi/s)^{3/2}/(2\pi^2)]-3\int_\xi\omega
\]
如 [F2](../physical-force146/README.md)。在第 1 节 U2 的格点条件下，置
\[
       b_R=C(1+\log\beta)^2
                      \big(\beta^{-1}+\beta^{-1/2}R^{-2}\big).
\]
只要固定 \(C\) 充分大，函数
\[
       x\longmapsto p_R(\beta x)-p_*(\beta x)+\tfrac12 b_R x^2       \tag{U27}
\]
在 \(I\) 上凸。因 \(s^2 p_*''=9/2+2c_{\rm vac}/s\)，这个推论甚至允许把 \(c_{\rm vac}\) 换成任一固定常数。可取更大共用 \(b\)，特别 \(R\ge\beta^{1/4}\) 时取 \(b=C'(1+\log\beta)^2/\beta\)。给定有限三维空间，首根真空由有限圆逐点取限继承凸性。对四条边均趋于无穷的极限同理，无需先假定热力学压强可微。


## 7　不去掉任何裸参数的力估计

令 \(f_R(x)=p_R(\beta x)-p_*(\beta x)-H_R(0)/R\)，其中 \(H_R\) 为 [F2](../physical-force146/README.md) 的格色散热项，真空处取零。F79、F87 在整个 \(I\) 给
\[
   |f_R|\le E_R=C_{\delta'}\beta^{\delta'}
            \left(\beta^{-1}R^{-2}+\beta^{-3/2}\right).              \tag{U28}
\]
\(f_R+b_R x^2/2\) 凸，不随 \(x\) 改变的格色散项对差商没有贡献。对 \(1\le x\le 2,\ 0<t\le1/2\)，任一侧导数都满足
\[
             |f_R'(x)|\le 2E_R/t+b_R t/2 .
\]
取 \(t=\sqrt{E_R/b_R}\)，因 \(E_R/b_R\le C_{\delta'}\beta^{-1/2+\delta'}\)，只需 \(\delta'<1/2\)。所得上端 \(C\sqrt{E_R b_R}\) 即 U2，先取 \(\delta'<\delta\) 吸收对数。U2 的真空档对四轴热力学压强在每点的两个单侧值也成立，由 U27–28 取限。对 \(R'\ge R\) 同用 U2，得到
\[
       s R^4|A_{R'}-A_R|
                  \le C_\delta\beta^\delta
                   (\beta^{-3/4}R^2+\beta^{-5/4}R^4).              \tag{U29}
\]
两个开端分别为 \(3/8,5/16\)，即 U3。第二项在 \(5/16\) 的障碍来自 U28 的共用真空误差，不能据此推定真作用差在该处不再减小。

### 7.1　原格上一份可观测的余项

由 U19 的第一步展开及第二步的估计，还得到原律中的平方证书
\[
 \begin{split}
  W_S&=s(S-ES)/\sqrt M,\quad
  Z_S=-\mathcal D_s X/(2\sqrt M),\qquad V_S=W_S-Z_S,\\
  E V_S^2&\le s^2p_R''(s)-9/2+C\varepsilon_s(R).                    \tag{U30}
 \end{split}
\]
\(X\) 的取法只用同一份场上 U7 的正定线性方程。\(Z_S\) 期望精确为零，所以 \(sS/\sqrt M-Z_S\) 是一份均值未变的原场读数。对每组固定格数在 \(\beta\le s\le2\beta\) 有
\[
 \int_1^2 \left(E_{\beta x} V_S^2
               +|(\beta x)^2 p_R''(\beta x)-9/2|\right)\,dx
                    \le C b_R .                                  \tag{U31}
\]
确实 U1 限住负部，正负相抵的积分对 \(p_R(\beta x)-p_*(\beta x)\) 分部一次，边界和积分由 U2 给 \(O_\delta(\beta^\delta[\beta^{-3/4}R^{-2}+\beta^{-5/4}])=O(b_R)\)，显式 \(2c_{\rm vac}/s\) 也在 \(O(b_R)\) 内。U30 给余下部分。U31 不将不同候选盒的二阶导放进同一个积分内取上确界。第 9 节给出没有裸耦合平均时 \(Z_S,V_S\) 的联合结论。

## 8　所有长圆的力差

为了同时处理固定三维空间和四轴均长，记 \(\mathcal N_\beta\) 是至少三根**有限**轴长 \(\ge L_*\)、另一根可取任意整数 \(\ge2\) 或无穷的所有盒。取 \(l=l(\mathbf n)\) 为最短边。定义
\[
 d(l)=\frac1{\beta l^2}+\frac1{\beta^{9/8}(l+\beta^{3/8})},
    \qquad B(l)=\beta^{-1}+\beta^{-1/2}l^{-2}.                      \tag{U32}
\]
全部候选在 \(I\) 上同时满足
\[
    |p_{\mathbf n}(\beta x)-H_l(0)/l-p_{\rm th}(\beta x)|
                       \le C_\delta\beta^\delta d(l).              \tag{U33}
\]
若 \(l\ge L_*\)，直接由 [F112](../physical-force146/README.md) 及 \(H_l(0)/l\lesssim l^{-4}\)。若 \(l<L_*\)，取短轴作时间，同一三维空间先按 F110 比首根真空，再用 F112 比 \(p_{\rm th}\)，后一步付 \(O_\delta(\beta^{-9/8+\delta}/L_*)\)。比较 \(R=\infty\) 的候选时 \(H_l(0)/l\) 只是一个可减常数，未将该首根按另一短轴重新标记。

### 8.1　先取上确界再积分

对 \(L'\ge 2\) 及 \(\mathcal N_\beta\) 中 \(l\ge L'\) 的各候选，用共同凸化
\[
 \begin{split}
   f(x)&=p_{\rm th}(\beta x)-p_*(\beta x)+b x^2/2,\\
   G_{\mathbf n}(x)&=p_{\mathbf n}(\beta x)-H_l(0)/l-p_*(\beta x)+b x^2/2,
       \qquad b=C(1+\log\beta)^2 B(L').
 \end{split}
\]
U27 给凸性，U2 及稍扩区间的同一差商给在 \([3/4,5/2]\) 上的全部斜率绝对值 \(\le C b\)。只需在 \(I\) 内取差商，故格点条件不变。用 F111 的斜率积分，有
\[
       \int_1^2\sup_{l\ge L'} Y_{\mathbf n}^2\,dx
                 \le C_\delta \beta^\delta d(L') B(L').            \tag{U34}
\]
简证如下。在 \(f'(x)\) 与 \(G_{\mathbf n}'(x)\) 间的每个 \(z\) 都满足 \(f(x)-zx\) 至多比其在 \([3/4,5/2]\) 的最小值高 \(2D\)，\(D=C_{\delta'}\beta^{\delta'}d(L')\)。这是由两个端点的支撑线和关于 \(z\) 的凸性得出。斜率差平方由允许的 \(z\) 上 \(2|z-f'(x)|\) 的积分上控，先积 \(x\)，凸函数在这个子水平集两支的总变差至多 \(4D\)。再积长度 \(O(b)\) 的 \(z\) 即得，使用 \(Y=x|G_{\mathbf n}'-f'|\)。凸函数不可微点组成至多可数集，候选族也可数。所有右导数都可用于定义这些点的读数。

按各自长度归一时，可同时给
\[
 \left|\left\{x\in[1,2]:
        \sup_{\mathbf n\in\mathcal N_\beta}
       \frac{Y_{\mathbf n}}{\sqrt{d(l) B(l)}}>v\right\}\right|
              \le \min(1,C_\delta\beta^\delta/v^2).                \tag{U35}
\]
只对基准 \(f\) 取 \(b_\infty=C(1+\log\beta)^2/\beta\)，\(df'\) 在稍扩段 \([3/4,5/2]\) 的总质量至多 \(C b_\infty\)。令
\[
       U(x)=1+\sup_{0<t\le1/4}
                    \frac{df'([x-t,x+t])}{2tb_\infty}.
\]
三倍区间覆盖给 \(|\{U>z\}|\le C/z\)，即对任意紧子集先取有限子盖，按长度递减选互不交闭区间，三倍区间盖回，逐个用质量下端。宽度可由上方有理宽度逼近，端点宽度另计，故可测。对每只候选，以其自身的 \(b_l=C(1+\log\beta)^2 B(l)\) 凸化，同时给 \(f\) 加 \((b_l-b_\infty)x^2/2\)。两侧差商得
\[
       Y_{\mathbf n}(x)
         \le C\{D_l/t+t b_l U(x)\},\qquad
       D_l=C_{\delta'}\beta^{\delta'}d(l).
\]
其中 \(D_l/b_l\le C_{\delta'}\beta^{-1/2+\delta'}\)。取 \(t=\sqrt{D_l/(b_l U)}\)，同时得到 U35，\(U=\infty\) 处按平凡界。对 \(l\ge\beta^{3/8}\)，\(d(l)B(l)\asymp\beta^{-17/8}/l\)。于是 U34–35 给 U4，实际只要三根轴长满足大空间条件且第四根至少 \(\beta^{3/8}\)。对任意两候选盒读力差，取两者较短的 \(l\)，三角不等式只改常数。若在同一固定三维空间仅变时间，令 \(f\) 中的 \(p_{\rm th}\) 改为该空间的 \(p_\infty\)，用 F110 代 U33、时长代 \(l\)，即使时长超过所有空间边，U34–35 仍成立。

### 8.2　裸参数例外集和共同平移

用裸变量 \(s\)，在 \(\mathcal N_s\) 中取
\[
        Z(s)=\sup_{\mathbf n\in\mathcal N_s}
            s\sqrt{l(\mathbf n)}\,|A_{\mathbf n}(s)-A_{\rm th}(s)|.
\]
任取 \(0\le\alpha<9/16,\ 0<\delta<9/8-2\alpha\)，有
\[
  \boxed{\quad
   |\{s\ge T: Z(s)>s^{-\alpha}\}|
                    \le C_{\alpha,\delta}T^{-9/8+2\alpha+\delta}
             \qquad(T\ \text{充分大}).\quad}                       \tag{U36}
\]
在 \([B,2B]\) 中，候选族都包含于 \(\mathcal N_B\)。对 \(l\le B^{3/8}\) 用 U2 和热力学版本，权后上端为 \(O_{\delta'}(B^{-3/4+\delta'})\)，此段无例外。其余用 U35，换 \(ds=B\,dx\)，然后按 \(B=T,2T,\dots\) 求和。更一般，U2 使每个 \(\alpha\) 对 \(l\le s^{5/2-2\alpha-\epsilon}\) 也无例外，\(\epsilon>0\) 固定。这里放行了大空间上的较短热轴，对四轴均长的物理盒仍适用 U36 的测度结论。

若指定序列 \(t_j\to\infty\) 满足
\(\#\{j:t_j\in[t,t+1]\}\le C(1+t)^\chi\)，且 \(\chi+2\alpha<9/8\)，则对任一固定有界正长度区间中几乎处处的**同一**平移 \(\theta\)，
\[
      Z(t_j+\theta)\le(t_j+\theta)^{-\alpha}
                      \qquad\text{对全部充分大的 }j .             \tag{U37}
\]
在每个二进裸段，平移区间重叠至多 \(O(B^\chi)\) 次，用 U36 的分段界求和即可。例如 \(t_j=c\sqrt j,\ c>0\) 允许 \(\chi=1,\ \alpha<1/16\)，而 \(t_j=c j+O(\log j)\) 对任意固定正小 \(\chi\) 有这个上端。\(t_j=c\log j\) 不满足此条件。U37 不保证 \(\theta=0\)，也没有把平移后的裸参数认作原物理历史。


## 9　指定物理历史上的作用涨落

本节仍用 U30 的三个实随机变量和原 U7 的同一 \(X\)。条件为 \(M\ge c s^9,\ N_i\ge s^2\)，在 U2 的范围及任一固定物理前缀上均满足。这里不需要 F79 或 F87。记
\[
      \lambda_s(R)=m+\sqrt{J/s}+\frac{\kappa}{\sqrt{s m}},
       \qquad \nu_0(z)=\frac1{3\sqrt\pi}\,e^{-z^2/9}.
\]
\(\nu_0\) 为方差 \(9/2\) 的高斯密度。对全部 \(R\ge2\)，\(\lambda_s(R)=O(s^{-1/4})\)。当 \(R\ge s^{1/4}\) 时，\(\lambda_s(R)=O(\sqrt{L/s})\)。

### 9.1　联合特征函数

对 \(t,u\) 在任一固定有界区间内，一致有
\[
 E e^{i(t Z_S+u V_S)}
       = e^{-9t^2/4}\, E e^{iu V_S}
                +O_{t,u}\big(\lambda_s(R)+s^{7/2}/\sqrt M\big).      \tag{U38}
\]
若余量 \(V_S\) 沿子列依分布收敛，联合极限中的 \(Z_S\) 就是独立的上述正态量。即使 \(V_S\) 不紧，也有接下来 U43 的小区间上端。U38 没有声称单个指定裸历史上的 \(W_S\) 自身必为正态。

先证明两份均值绝对差。令
\[
     a=\frac{s}{2M}\langle X,g\rangle,\quad
     b=\frac1{4M}\{\operatorname{Tr}[(\nabla X)^2]+2\|X\|^2+sH(X,X)\}.
\]
则
\[
                 E|a-9/2|+E|b-9/2|\le C\lambda_s(R).              \tag{U39}
\]
在 U24–25 中把绝对值移入期望时，用 U22 以及 \(E|g_i|\le C/\sqrt s\) 仍有 \(CM\sqrt{J/s}\) 的上端。后者直接由 U5 和每面 \(S_p=\rho_p^2/2\) 的局部导数得到。由 \(T_0=I-mP,\ \operatorname{Tr}P\le CM,\ Q_{ii}\le C\)，展开 \(Z=I-N-mQ-QW\) 得
\[
      E|\operatorname{Tr} Z-9M|+E|\operatorname{Tr}Z^2-9M|
                \le CM(m+\sqrt{J/s}).
\]
二次式中 \(m\operatorname{Tr}D^*Q^2D\le Cm\operatorname{Tr}Q\)，用 U8。含 \(W\) 的项仍用秩。由 U14 及 U13、U16，可将 \(Z\) 换成 \(\nabla X\)，交叉项的绝对值在此可直接按 \(C\sqrt M\,E\|X\|\) 控制。由 U18 和 \(sE\|X\|^2\le CM\)，有 \(E|\mathcal D_s X|^2\le CM\)。代 \(\mathcal D_s X=\operatorname{div}X-s\langle g,X\rangle\) 即得第一份绝对差，\(M^{-1/2}\) 已被 \(\lambda_s\) 吸收。

为控制第二份，还需估计 \(sE\|D^*X\|^2\)。把 \(QDD^* X\) 放入分部公式，得
\[
 \begin{split}
 sE\|D^*X\|^2
 &= E\operatorname{Tr}(N Z+N C_X)-E\langle k,N X\rangle\\
 &\quad+E\sum_a\langle Qe_a,(\nabla_a(DD^*))X\rangle .             \tag{U40}
 \end{split}
\]
\(\operatorname{Tr}(N Z)\) 除含 \(W\) 的小项外为 \(\operatorname{Tr}(T-T^2-m D^* Q^2D)\)，用 U24–25 后 \(T_0-T_0^2=m\Delta P^2\) 恰好抵消。第二项迹用 U14 和 \(QDD^*Q\) 的有界条目，最后一项用局部性和 \(Q\) 的有界条目，各付 \(CM/\sqrt s\)。余下 \(E|\langle k,N X\rangle|\le CM\kappa/\sqrt{s m}\)，因 \(\|N\|\le C/\sqrt m\)。所以 U40 左边至多 \(CM\lambda_s(R)\)。另 \(s E\langle X,WX\rangle\) 用逐处稀有性和 \(|X_i|\le C m^{-3}\)，\(sm E\|X\|^2\le CMm\)。代回 U19 前的 \(H(X,X)\) 恒等式，得到 U39。

写 \(F=e^{i(tZ_S+u V_S)}\)，\(\Phi=E F\)。点态的乘积法则给
\[
  -\langle X,\nabla\mathcal D_s X\rangle
  =4M b-\mathcal D_s(\nabla_X X).
\]
将 \(\operatorname{div}(\nabla_X X)\) 展开，用 U18 的同一换序即可。于是
\[
  \partial_t\Phi=-u E(a F)-(t-u) E(b F)
                      -\frac{t-u}{4M} E\langle\nabla F,\nabla_X X\rangle .
                                                                    \tag{U41}
\]
最后一项至多 \(C(|t|+|u|)^2s^{7/2}/\sqrt M\)。以下给出所需维数界，均只为控制这项余量。

* U14、逐点 \(|X_i|\le C m^{-3}\) 和局部性给 \(\|\nabla X\|\le C m^{-4}\)（算子范数），故 \(\|\nabla_X X\|_{2,E}\le C m^{-4}\sqrt{M/s}\)。
* \(\nabla_a\operatorname{Tr}Z=\operatorname{Tr}(Q\nabla_a H)-\operatorname{Tr}(Q H Q T_a)\)，每坐标有界。又 \(\|\nabla k\|\le C/m\)。导在 \(T_a\) 上时局部有界个条目各至多 \(C/m\)。导在 \(Q\) 上时，第 \(i,j\) 条目为有界个 \(Q_{i'j'}Q_{i''j''}\) 型乘积的有界线性组合，两个带撇的 \(i,j\) 分别在本指标的固定邻域。因 \(\sum_b Q_{ab}^2\le \|Q\|Q_{aa}\le C/m\)，行列绝对和均至多 \(C/m\)。结合 \(\operatorname{div}X=\operatorname{Tr}Z-\langle k,X\rangle\)、\(\|k\|\le C\sqrt M\)，得 \(\|\nabla\operatorname{div}X\|_{2,E}\le C\sqrt M\,m^{-4}\)。
* 对 \(\langle g,X\rangle\) 的第 \(a\) 个导数有精确式 \(2\langle H e_a,X\rangle-\langle X,T_a X\rangle\)。因此其梯度均方根至多 \(C(1+m^{-3})\sqrt{M/s}\)，故 \(\|\nabla F\|_{2,E}\le C(|t|+|u|)s^2\)。

由 U39–41，
\[
 |\partial_t\Phi+(9/2)t\Phi|
    \le C (|t|+|u|)\lambda_s(R)
              +C (|t|+|u|)^2 s^{7/2}/\sqrt M .
\]
沿 \(t\) 从零积分得 U38。尤其在对角 \(u=t\) 上，积分因子
\(\exp[-9(t^2-v^2)/4]\) 在 \(0\le |v|\le |t|\) 上积分至多 \(C\min(|t|,|t|^{-1})\)，得到对全部实 \(t\) 的
\[
  |E e^{it W_S}-e^{-9t^2/4} E e^{it V_S}|
       \le C\min(1,t^2)
                 \left(\lambda_s(R)+|t|s^{7/2}/\sqrt M\right).       \tag{U42}
\]

### 9.2　下降到任意短区间

对任一有界区间 \(I'\subset\mathbb R\) 有
\[
 \boxed{\quad
 \left|\mathbb P(W_S\in I')-\int_{I'} E\nu_0(z-V_S)\,dz\right|
 \le C |I'|\left(\sqrt L\,\lambda_s(R)+
                       Ls^{7/2}/\sqrt M\right)+e^{-c s M}. \quad}    \tag{U43}
\]
高频部分要直接使用原群的条件律。固定一个空间方向，从该方向的 \(M\) 条正边中选 \(\mathcal B\) 使任两边不共面。每条边至多禁止另六条，贪心可取 \(|\mathcal B|\ge M/7\)。给定其余边，所选各边独立，\(S\) 的有关部分为 \(\sum_{e\in\mathcal B}(6-\operatorname{Re}(U_e h_e))\)，其中 \(h_e\) 是六份其余三边的有向积之和，\(r_e=|h_e|\le6\)。反向边可先用实部在取逆下不变。若一半以上 \(r_e<3\)，由所含面不重合有 \(S\ge 3M/14\)。这类外部的概率 \(\le e^{-c s M}\)。确实在每根边距一小于固定小数的积帽内 \(S\le M/14\)，该积帽的 Haar 质量至少 \(e^{-CM}\)，由此下控分母即可。

在其余外部，至少 \(M/14\) 个变量 \(T_e=s(r_e-\operatorname{Re}(U_e h_e))\) 的密度正比于
\[
            e^{-y}\sqrt y\,\sqrt{1-y/(2b_e)}\,1_{[0,2b_e]}(y),
                      \qquad b_e=s r_e\ge 3s .
\]
从三球 Haar 角密度直接换元。对足够大的 \(s\)，这些变量的特征函数绝对值统一不超过 \((1+c t^2)^{-1/2}\)。在小 \(t\) 用两份独立拷贝之差，两个固定分离小区间各有固定质量，故 \(1-|E e^{itT_e}|^2\ge c t^2\)。在离零紧段，密度以 \(L^1\) 收敛到正比于 \(\sqrt y e^{-y}\) 的密度，后者特征函数模严格小于一。在大 \(t\) 用密度的单峰性、有界峰高和分部积分，得到 \(C/|t|\)。顺次取小固定 \(c\) 即可。

把合格外部贡献的 \(W_S\) 子概率律记为 \(\nu\)。由独立性，其 Fourier 变换至多
\[
                  |\widehat\nu(t)|\le(1+c t^2/M)^{-M/28}.
\]
右边在 \(|t|>C_5\sqrt L\) 的积分为 \(O(s^{-20})\)，\(C_5\) 取大。到 \(\sqrt M\) 前直接用高斯上端，其余置 \(t=\sqrt M\,v\)，将指数分半，一半抽出 \(e^{-c'M}\)，另一半积分有界。于是 \(\nu\) 有连续密度。对该密度和 \(E\nu_0(z-V_S)\) 用 Fourier 反演，低频积 U42 以及 \(|\widehat\nu-Ee^{it W_S}|\le e^{-csM}\)，高频用上述尾界。得到一致的密度差上端，乘区间长再加未取的子概率质量，即 U43。没有对罕见外部宣称一致的密度上端。

### 9.3　物理四体积上的一项无例外结果

由 \(\nu_0\le1/(3\sqrt\pi)\)，当 \(R\ge s^{1/4}\) 时，任一给定原盒均有
\[
 \sup_{a\in\mathbb R}\mathbb P_s\{S/M\in[a,a+\Delta]\}
 \le \left(\frac1{3\sqrt\pi}+O\!\left(\frac{1+\log s}{\sqrt s}\right)\right)
              s\sqrt M\,\Delta+e^{-csM},\qquad\Delta\ge0.           \tag{U44}
\]
在既定历史上 \(M\asymp k^4,\ s\asymp\log k,\ R\asymp k\) 的任一固定物理盒，取 \(\Delta=C/k^4\)，右端为 \(O((\log k)/k^2)\)。这给在物理四次幂分辨率上，单份原六面**样本均值**落入任一预置窗口的概率上端，中心可以取该盒的期望，也可以取热力学值。它不估计这两个期望之差。两只独立抽取的原盒，条件于一只后可对另一只用同一结论。对强相关的两份抽样，未证明它们的差也有这个上端。

另一方面，固定格数后，U31 和 \(\sup|\nu_0'|<\infty\) 给
\[
 \int_1^2
 \sup_{z}|E_{\beta x}\nu_0(z-V_S)-\nu_0(z)|\,dx\le C\sqrt{b_R}.
\]
可与 U43 合并得到按裸耦合平均的局部高斯结论。指定 \(s\) 时仍保留真实 \(V_S\) 的混合。U44 中的常数是该混合的上界，对指定裸历史的峰值没有给出相等的下端。


## 10　独立补篇一　G18 的轨道体积

第 10–12 节核验本轮转来的三个数学建议，均由已给定义重新推导。只使用 [G7–29](../physical-gauge143/README.md)、[H5–16](../physical-heat144/README.md) 以及 [F7–16、F90](../physical-force146/README.md) 的记号和明列条件。先独立推导，后与本轮提供的分析侧轨道补件对照，第 10–11 节的量词与次数一致。此处只核查解析推导，不评价其他脚本和形式化文件。本节至第 12 节重用这些页的局部字母，尤其 \(M,E\) 回到开盒顶点数和正边数，\(G=B^*B+DD^*\)，不再指 U7。

### 10.1　准确的双向量词

令 \(p=3M-\dim P\)，\(P\) 为 G17 的高点谱正交列基，\(P_-\) 为补基。取 G7 的 \(r,\tau,v,q,d\)，\(\rho=d\) 或 \(\alpha=\beta^{-1/2}\log\beta\)。记
\[
                   B_\rho=(r\rho\sqrt{v(r)})^p .
\]
在 G19 中，\(\rho=d\) 时保留原面条件，\(\rho=\alpha\) 时只用边半径。则有
\[
 \begin{split}
   (2\pi^2)^M I_\delta(U)&\le B_\rho\, e^{Cq}
                                        &&\text{对所有 }U,\\
   (2\pi^2)^M I_\delta(U)&\ge B_\rho\, e^{-Cq}
                           &&\text{对有内区截面代表的 }U .
 \end{split}                                                       \tag{U45}
\]
第二行要求已有 \(H^*a_{\rm in}=0,\ \|a_{\rm in}\|_\infty\le\rho/4\)，当 \(\rho=d\) 还要求原面合格。固定格后对充分小 \(\delta>0\) 成立。故 G18 第一行的 \(e^{Cq\log\beta}\) 可换为 \(B_d^{-1} e^{Cq}\)，第二行的 \(e^{-Cq\log\beta}\) 可换为 \(B_\alpha^{-1} e^{-Cq}\)。第二行积分的内侧逼近半径可取 \(\alpha'\uparrow\alpha\)，保持该常数。若无内区代表，不能将 U45 第二行说成所有 \(U\) 的下端。例如平坦中心的一张原面取 \(-1\)，所有点规变都保留其实部，小边图根本不碰此轨道。

### 10.2　上端只编码相对增量

若有贡献，先固定一个送入边半径的规变 \(g_*\)。任一其他规变 \(g\) 与之的左商 \(j=g g_*^{-1}\) 满足
\[
             |j_x-U^0_e j_y(U^0_e)^{-1}|\le C\rho
                           \quad(e=xy).
\]
在一片时间、空间距 \(\asymp r\) 取点网，有 \(O(M/v(r))\) 点，覆盖半径 \(O(r)\)，取一棵相邻网点树。根上精度 \(r\rho\) 的网值只付 \(O(\log\beta)\) 对数费用。在每条树边，父值沿一条固定长 \(O(r)\) 的细路搬到子点后，子值只能落在 \(C r\rho\) 内。取极大 \(r\rho\) 分离网，候选只有常数个，因三球小帽体积与半径三次幂可比。因此总数至多 \(e^{Cq}\)，根费用用 G7 的大盒尺寸吸收。每类任选 \(g_0\)，则
\[
      g=\exp\psi\,g_0,\quad
      \|\psi\|_\infty\le C r\rho,\qquad
      \|D_0\psi\|_\infty\le C\rho .
\]
取上面两约束的凸交，固定 \(z=P_-^*\psi\) 后，\(y=P^*\psi\mapsto H^*a\) 按 G19 的证明单射。在整个交上 \(a=O(\rho)\) 且 \(D_0 W_{\rm pt}=W_{{\rm pt},x}D_0+O(\rho)\)，实际导数右乘 \(N_0^{-1}\) 后距一 \(O(r\rho)\)。点指数的 Haar 雅可比非常数部分乘 \(|\det N_a|\) 再除该导数的绝对行列式，等于 G19 的 \(p\) 维 Schur 补行列式绝对值。该补距一 \(O(r\rho)\)，故比值上下界为 \(e^{\pm Cpr\rho}\)。余下 \(z\) 球半径至多 \(C\sqrt M\,r\rho\)，体积至多
\[
          (C\sqrt{M/p}\,r\rho)^p\le B_\rho e^{Cq},
\]
因为 \(p\le Cq,\ p\log(M/(p v(r)))\le C M/v(r)\)。球体积上端也可把高斯在半径 \(\sqrt p\) 的球上取最小值直接得到。\(p=0\) 时空积为一。按所有类合并得 U45 上端。

### 10.3　低点谱的体积下端

在低谱空间 \(\mathcal U=\operatorname{im}P_-\)，给固定充分小 \(c_1>0\)，有
\[
 {\rm vol}_{p}\{u\in\mathcal U:
      r^{-1}\|u\|_\infty+\|D_0u\|_\infty\le c_1\rho\}
                 \ge B_\rho e^{-C_{c_1}q}.                         \tag{U46}
\]
为避免多付每点一个对数，先给 G16 的一个最大范数版本，对任意点向量 \(v\) 有
\[
    \|D_0 v\|_\infty
       \le C\left(r^{-1}\|v\|_\infty+r\|\Delta_0v\|_\infty\right).
                                                                    \tag{U47}
\]
在空间真壁用 G15 的偶反射，在时间作提升。半径 \(3r+10\) 内用坐标路使 \(D_0=D_{\rm fl}+T,\ T=O(re)\)。截断帽 \(\zeta\) 在中心边上一，支撑半径 \(2r+4\)，一、二差分别 \(C/r,C/r^2\)。写 \(\Delta_{\rm fl}(\zeta v)=g_1+D_{\rm fl}^*j\)。这次将帽交换子按 \(v_y-v_x\) 展开，保留一份梯度，得
\[
 \begin{split}
 \|g_1\|_\infty &\le C\{\|\Delta_0v\|_\infty+r^{-2}\|v\|_\infty
                             +(r^{-1}+re)\|D_0v\|_\infty\},\\
 \|j\|_\infty&\le C re\|v\|_\infty .
 \end{split}
\]
确实 \(\Delta_{\rm fl}v=\Delta_0 v-D_{\rm fl}^*Tv-T^*D_0v\)，只把第一项差异放入散度，乘帽移过散度的 \(O(e)\|v\|_\infty\) 由 \(e r^2=o(1)\) 吸收。用于 G16 的普通懒游走这次只迭代到 \(\lfloor a^2 r^2\rfloor\)，其中 \(a>0\) 为小固定常数。中心梯度至多
\[
 C\{(a r)^{-1}\|v\|_\infty+a r\|g_1\|_\infty+
                                  \log(2+r)\|j\|_\infty+re\|v\|_\infty\}.
\]
取最大值，先取 \(a\) 小吸收 \(Ca(1+r^2e)\|D_0v\|_\infty\)，再用 G7 的 \(r^2 e\log(2+r)=o(1)\)，得到 U47。常数依赖于固定的 \(a\)，不依赖格数。

对 \(u\in\mathcal U\) 置 \(u_j=(r^2\Delta_0/8)^j u,\ j\ge0\)。其二范至多 \(2^{-j}\|u\|_2\)，且 \(r\|D_0u_j\|_\infty\le C(\|u_j\|_\infty+8\|u_{j+1}\|_\infty)\)。记 \(A_1=\sup_j\|u_j\|_\infty\)。取覆盖半径 \(c_2 r\) 的点网，\(c_2\) 充分小，仍只需 \(C M/v(r)\) 点，因 \(R/r\to0\)。沿网点到任一点的路搬运，得
\[
                A_1\le \sup_{z\ {\rm 网点},j}|u_j(z)|+A_1/2 .
\]
故只需把网点上 \(u_j\) 的三个实坐标都限到 \(c_3 r\rho\)，\(c_3>0\) 固定充分小。

在 \(\mathcal U\) 上取各向同性高斯，每个正交坐标的标准差 \(\sigma=r\rho\sqrt{v(r)}\)。由 G16 的点估计，网点上任一 \(u_j\) 坐标的标准差至多 \(C2^{-j}r\rho\)。对应单条对称带的概率下端 \(a_j>0\) 可取 \(\mathbb P(|N(0,1)|\le c_3 2^j/C)\)，有 \(\prod_{j\ge0} a_j>0\)。这些带的交概率至少为各自概率的乘积。证明可逐条加入，按新带法向把高斯写成一个标准正态和独立正交补，旧带凸对称交在正交补上的高斯截面质量沿法向为偶对数凹函数，按 G23 的逐坐标分位证明即得。因此它随法向坐标绝对值非增，与新带指标的协方差非负（取两份独立拷贝作差相乘）。零法向的带直接跳过。先做有限条再取递减极限。故交概率至少 \(e^{-Cq}\)，除以高斯密度上端即为 U46。这里不需要普遍的两个凸体的高斯相关不等式。

### 10.4　送回真实截面，保留低维雅可比

从内区代表 \(a_{\rm in}\) 出发，将新对数写作
\[
  a(\psi)=a_{\rm in}+D_0\psi+\mathcal N(\psi),\qquad
  \|\mathcal N'(\psi)v\|_j
    \le C\rho\big(\|v\|_j+r\|D_0v\|_j\big),\quad j=2,\infty .        \tag{U48}
\]
在 \(r^{-1}\|\psi\|_\infty+\|D_0\psi\|_\infty\le C c_1\rho\) 内用 G17 前的逐边展开。余项在 \(\psi=0\) 为零。这里的二范式按有界邻接直接相加。对 U46 中的每个 \(u\) 和 \(\|\xi\|_2<\delta\)，解
\[
    \psi=u+P N_0^{-1}\xi-\mathcal L_{U^0}\mathcal N(\psi),
           \qquad N_0=(P^*\Delta_0P)^{1/2}.                        \tag{U49}
\]
G15 和 U48 在上述最大范数中给收缩常数 \(O(b^3r\rho)=o(1)\)，且 \(P N_0^{-1}\xi\) 在这个范数中至多 \(C\delta\)。取适当固定球和 \(\delta\ll c_1\rho\)，解存在唯一并光滑依赖参数。\(H^*a=\xi\) 因高点谱上 \(\chi=1\)。\(\|a\|_\infty<\rho\) 由内区余量和小 \(c_1\) 保证。若 \(\rho=d\)，原面合格且 \(d^2=o(e)\) 保证 G17 的线性面约束也严格满足。

不能把 U49 的 \(\mathcal L_{U^0}\) 默认为像在高谱。它的低频过渡段使 \(P_-^*\psi\) 和 \(P_-^*u\) 可能不同。使用能量范数 \(r^{-1}\|v\|_2+\|D_0v\|_2\)，\(\mathcal L_{U^0}\) 从边二范到此范数的算子范数至多二。由 U48，U49 的微分在此范数中的修正算子为 \(O(r\rho)\)。低谱上能量范数与 \(r^{-1}\|v\|_2\) 可比，因此固定 \(\xi\)，用 \(P_-\) 坐标有
\[
      \left\|\frac{\partial(P_-^*\psi)}{\partial(P_-^*u)}-I\right\|
                    \le C r\rho .
\]
低域为凸集，映射单射，行列式绝对值介于 \(e^{\pm Cpr\rho}\)。现在先按 \((P_-^*\psi,\xi)\) 换元，再按 \((P_-^*u,\xi)\) 换元，第一步的体积比仍为第 10.2 节的低维 Schur 补。归一的 \(\xi\) 球积分精确为一，U46 给 U45 下端。

**可移用的条件。** U47 和 U49 只需 G15 或 F8 的收缩余量，以及局部标架的边偏差 \(k_0\) 满足 \(r k_0\log(2+r)=o(1)\)。若 \(R>r\)，将点网改为四维网，点数仍为 \(O(M/v(r))\)。相应 \(b^3r\rho=o(1)\) 和内区面条件满足时，可同样用于 [F9](../physical-force146/README.md) 的各级。这里只改每一图的轨道体积，图数和剩余低方向的积分仍需单计。


## 11　独立补篇二　G29 的等式与低根幂次

沿用 G25、G29，星号省略，\(P\) 是高点谱列基，\(p=3M-\dim P\)。\(T,T'\) 分别为截面高低边列，\(l'=\dim T'\)。取
\[
    C=P^*\Delta P,\quad \Pi=DP C^{-1}P^*D^*,\quad
    A_1=B(I-\Pi) W T,\qquad
    P_A=A_1(A_1^*A_1)^{-1}A_1^* .
\]
此处 \(A_1\) 为投影后的第一组上块，与 G20 的 \(B_0 T\) 有别。用第 12 节的压缩逆行界，可以证明
\[
 \boxed{\quad
 \log\frac{|\det K_*|}{w(a_*)}
    =\tfrac12\ell(G_*)-\ell(\Delta_*)+(2p-l')\log\tau
                            +O(q+J\|F_*\|^2).
 \quad}                                                          \tag{U50}
\]
在 G17 图内，最后一项也可写为 \(O(q+M e^2 J)\)。这里 \(K_*\) 是 G25 之后的方阵，非下面的堆叠阵。

### 11.1　准确的两组体积

令
\[
 \mathcal K=[B;P^*D^*],\qquad \mathcal J'=[(I-\Pi)WT,DP],
       \qquad E_1=(I-P_A)BDP C^{-1}.
\]
第一组下块为零，第二组上下块为 \(BDP,C\)。把第二组正交投影到第一组的正交补，再右乘 \(C^{-1}\)，立即得到
\[
   \log\operatorname{vol}(\mathcal K\mathcal J')
       =\log\operatorname{vol}A_1+\log\det C+
                              \tfrac12\log\det(I+E_1^*E_1).        \tag{U51}
\]
\(\operatorname{vol}\) 表 Gram 行列式平方根。由 G11 或下节 U55，末项介于零和 \(C J\|F_*\|^2\) 之间。\(BD\) 非零时该项一般不能省去。第一组与 G25 的 \(Y_*=B(I-D\mathcal L_*)WT\) 相差秩 \(O(q)\)，由 G29 的点谱比较。二者之差范数至多 \(Cer\)，因为 \(\Pi=DP(DP)^+\)、\(\|(DP)^+\|,\|\mathcal L_*\|\le C r\)，且 \(\|BD\|\le Ce\)。二者最小奇异值均 \(\ge c\tau\)，用 \(B_0 T\) 的 \(2\tau\) 下界与 \(d+er=o(\tau)\)。将两组右乘 \(K_*^{-1}\)，一组等距，差的秩 \(O(q)\) 且范数 \(O(er^2)=o(1)\)。故
\[
     \log\operatorname{vol} A_1=\log|\det K_*|+O(q).
\]

### 11.2　删维不多付一个 \(\log\beta\)

用一个压缩引理。设 \(L_0\succeq0\)，至多 \(Cq\) 个根低于 \(\tau^2\)，正交列 \(U,V\) 拼成方阵，\(\dim V=n_0=O(q)\)，\(U^*L_0 U\succeq c\tau^2 I\)。再设存在同维列空间 \(V_0\)，与 \(V\) 的投影差范数 \(\le1/2\)，且 \(L_0\) 在 \(V_0\) 上的压缩至多 \(C\tau^2 I\)。则
\[
       \log\det (U^*L_0U)
                    =\ell(L_0)-2n_0\log\tau+O(q).                 \tag{U52}
\]
将 \(L_0\) 的低根抬到 \(\tau^2\) 得 \(\widehat L\)，对 \(U\) 压缩后的对数费用 \(O(q)\)，因改变秩 \(O(q)\)、范数 \(\le\tau^2\)、旧压缩有下端。由分块行列式
\[
    \det(U^*\widehat L U)=\det\widehat L \cdot\det(V^*\widehat L^{-1}V).
\]
末阵 \(\asymp\tau^{-2}I\)。上端直接，给任一单位 \(v\in\operatorname{im}V\)，取 \(v_0\) 为其在 \(V_0\) 上的投影，则
\(\langle v,\widehat L^{-1} v\rangle\ge |\langle v,v_0\rangle|^2/\langle v_0,\widehat L v_0\rangle\gtrsim\tau^{-2}\)。
这一步只要求删除空间和一份低能空间有固定重叠，未把投影差 \(O(dr)\) 误用为 \(O(\tau)\)。

先向点阵 \(\Delta\) 应用 U52，取 \(U=P,\ V=V_0=P_-\)。\(\|DP_-\|\le 2\tau+Cd\)，高列 \(DP\) 的最小奇异值至少 \(\tau\)，故 \(\log\det C=\ell(\Delta)-2p\log\tau+O(q)\)。

再令 \(L_0=\mathcal K^*\mathcal K=G-DP_-P_-^*D^*\)。改动秩至多 \(p\)，且正差迹至多 \(C p\tau^2\)，所以 \(|\ell(L_0)-\ell(G)|\le Cp\)，按有序根和截断对数的 \(\tau^{-2}\) Lipschitz 界即可。低根仍只有 \(O(q)\) 个。取 \(U\) 张成 \(\operatorname{im}\mathcal J'\)，取 \(V_0=T'\)。在 \(T'\) 上 \(B_0,D_0^*\) 的范数各至多 \(2\tau\)，故 \(L_0\) 的压缩满足所需上端。另一方面
\[
 [WT,DP(P^*\Delta_0P)^{-1/2}]
                   =[T,H]+O(dr),
\]
其中右端列正交，左端列像就是 \(\operatorname{im}\mathcal J'\)。因此其正交补和 \(T'\) 的投影差为 \(O(dr)=o(1)\)。在 \(U\) 上，若 \(u=(I-\Pi)WTz\)，则 \(\|Bu\|\ge\tau\|z\|\ge\tau\|u\|\)，并有
\[
  \|\mathcal K(u+DP y)\|
     \ge(\|Bu\|^2+\|Cy\|^2)^{1/2}-\|BDP y\|
     \ge(\tau-Cer)\|u+DP y\| .
\]
用了 \(u\perp DP y,\ \|Cy\|\ge\tau\|DP y\|\)。G7 的 \(er^2=o(1)\) 给下端。最后给 \([WT,DP]\) 添 \(WT'\)，方阵绝对行列式为 \(w(a_*)\)，添列投到 \(\operatorname{im}V\) 后奇异值均为 \(1+O(dr)\)。用体积在列剪切下不变即 \(\log\operatorname{vol}\mathcal J'=\log w+O(q)\)。U52 给
\[
    \log\operatorname{vol}(\mathcal K\mathcal J')
         =\log w+\tfrac12\ell(G)-l'\log\tau+O(q).
\]
与 U51 比较得到 U50。\(2p\) 来自点阵全行列式，\(l'\) 来自边阵 Gram 平方根。若 \(er^2\) 不小，不能直接用本节的最小奇异值证明代替 [F 第 11.1 节](../physical-force146/README.md) 的添行法。

## 12　独立补篇三　H16 的短证与 H14 首行的反向

### 12.1　压缩点逆，包括 F90

在 [H10、H15–16](../physical-heat144/README.md) 或 [F11、F14](../physical-force146/README.md) 的记号下，用实际 \(D=D_*,\Delta=\Delta_*\)，高点谱列基 \(P\) 仍取在中心。令 \(C_P=P^*\Delta P,\ J_P=P C_P^{-1}P^*\)，\(\tau=1/u\)。则
\[
       (\Delta+\tau^2)J_P
          =PP^*+\tau^2 J_P+(I-PP^*)\Delta J_P.                     \tag{U53}
\]
最右项范数
\[
 \le \|D(I-PP^*)\|\,\|D J_P\|
       \le (2\tau+Cd)\,\tau^{-1}=O(1).
\]
这里直接用中心低根的定义和 \(\|D_*-D_0\|\le Cd=o(\tau)\)，以及 \(J_P\Delta J_P=J_P,\ \|J_P\|\le\tau^{-2}\)。因此
\[
    \|e_i^*J_P\|_2
       \le C\|e_i^*(\Delta+\tau^2)^{-1}\|_2
       \le C\sqrt J .                                              \tag{U54}
\]
末步为 H10 或 F11，实际点阵的平方逆对角。因 \(BDz|_p=z_x F_p-F_p z_y\) 逐面只含两端，
\[
             \|BDP C_P^{-1}\|_{\rm HS}=\|BD J_P\|_{\rm HS}
                          \le C\sqrt J\,\|F_*\| .                   \tag{U55}
\]
这证明转来的 H16 改进，并在 \(J=J_0\) 时直接给 F90，无需处理硬截止核的传播。\(P\) 与 \(\Delta_*\) 不必对易，丢弃 U53 最右项会得到错误的矩阵等式。

### 12.2　H14 首行可取双向，且可去掉外面的对数

沿用 H8–10 的两轮条件和实际开盒。以下证明
\[
          \boxed{\quad |\ell(G_*)-4\ell(\Delta_*)|
                         \le C(q+J f_*^2).\quad}                   \tag{U56}
\]
在 F10–13 的各级参数下也成立。关键是比较截断谱函数的二阶差，避开对每个低根都按整段对数跨度收费。

设 \(a=\tau^2\)，选固定光滑 \(h\) 在 \([0,1/2]\) 为零，在 \([2,\infty)\) 为 \(\log x\)。写 \(h_a(x)=\log a+h(x/a)\)。对端点处低于 \(2a\) 的根数 \(O(q)\) 的正阵，\(\operatorname{Tr} h_a\) 与 \(\ell\) 相差 \(O(q)\)。有
\[
 |h_a'(x)|\le C/(x+a),\qquad
 |(h_a'(x)-h_a'(y))/(x-y)|\le C/[(x+a)(y+a)] .
\]
第二式在 \(x+a,y+a\) 可比时用二阶导界，不可比时用一阶导两端界，重根处取极限。对直线 \(L_t=L_0+tE_0\succeq0\)，\(R_t=(L_t+aI)^{-1}\)，有
\[
 \left|\frac{d^2}{dt^2}\operatorname{Tr} h_a(L_t)\right|
 \le C\|R_t^{1/2}E_0 R_t^{1/2}\|_{\rm HS}^2 .                       \tag{U57}
\]
在 \(L_t\) 的当点本征基中，二阶导为上述一阶导的二点差商乘 \(|(E_0)_{ij}|^2\) 后求和。对多项式由乘积求导和迹循环直接成立。在有限谱区间上一致逼近 \(h_a''\) 后积分两次即可传给 \(h_a\)，逼近可用 Bernstein 多项式，其一致收敛由二项分布方差和一致连续性给出。

若 \(R_t\preceq C R\)，写 \(R_t^{1/2}=R^{1/2}V,\ \|V\|\le C'\)。U57 右端至多
\[
 C\|R^{1/2} E_0 R^{1/2}\|_{\rm HS}^2
          \le C\operatorname{Tr}(R^2 E_0^2).
\]
末步在 \(R\) 的本征基用平方平均。若 \(E_0\) 为局部对称阵，各条目至多邻域内面弦距之和的常数倍，则 \(E_0^2\) 受附近面弦距平方和构成的对角阵支配，所以只要 \((R^2)_{ii}\le C J\)，费用至多 \(C J f_*^2\)。

先从 \(\mathcal A_*\) 线性插值到 \(G_*\)，由 H9 沿路 \(R_t\preceq C(\mathcal A_*+aI)^{-1}\)。H8 给局部差结构，H10 给所需平方逆对角。在 \(t=0\) 的一阶迹中，异方向块完全消失，余下同向块系数是 \(O(|F_p|^2)\)。\(h_a'(\mathcal A_*)\) 条目有界，因其绝对值阵按谱受 \(C(\mathcal A_*+aI)^{-1}\) 支配，后者对角有界。于是
\[
              |\ell(G_*)-\ell(\mathcal A_*)|\le C(q+J f_*^2).
\]
此步不需要 \(u^2\|F_*\|_\infty\) 有界。

将空间真壁补成周期，增加边任取。 \(\mathcal A_*\) 与 \(\Delta_*\) 各只改 \(O(M/L)\) 秩或维数，按交错总费用 \(O(M\log\beta/L)\)。新增面平方和 \(O(M/L)\)。在周期盒每一方向块为
\((\Delta^{\rm per}+U_i\Delta^{\rm per}U_i^*)/2\)，\(U_i\) 表该方向终点平移并沿边搬回的酉算子。两个端点酉等价，差为局部阵，其条目受附近面弦距控制，因每一对运输只差一个面。对这两个端点作线性插值，在 \(t\le1/2\) 处用 \(R_t\preceq2(\Delta^{\rm per}+aI)^{-1}\)，在 \(t\ge1/2\) 处用另一端点的两倍逆。其平方逆对角均由 H10 的游走证明控制，酉搬运只平移和旋转一个三色块。两个端点的 \(\operatorname{Tr} h_a\) 相等，U57 在中点给
\[
   |\ell(\mathcal A_*^{\rm per})-4\ell(\Delta_*^{\rm per})|
                     \le C(q+J(f_*^2+M/L)).
\]
中点本身的低根计数仍由 H10。H、F 的参数均有 \(v(u)(J+\log\beta)\lesssim L\)，例如 F 的最大 \(u\le C\beta^{5/12}\)、\(J\le C(1+\log\beta+u)\)、\(L=\lceil\beta^3\rceil\)。故真壁各项均为 \(O(q)\)，证毕。U56 比较的是 \(G_*,\Delta_*\) 两份截断行列式，不将一般非平坦场的伴随闭路迹与平坦迹的单向比较倒过来用。


## 13　任意外部读数和一个固定物理子盒

U44 可改成给定子盒外部全部边的版本。这里所有期望和概率仍在原周期 Wilson 律下，外部没有改成指定的任意边界值。用 [第 146 轮墙条件的记号背景](../physical-channel146/README.md) 时，可将本节的读数交给墙外的一方。第 10–12 节的局部符号在此结束，回到 U1–44。

令 \(D_1\) 为任意确定的顶点集，\(n=|D_1|\ge c s^9\)，\(\partial D_1\) 为跨出或跨入的无向邻接数，记 \(\zeta=|\partial D_1|/n\)。取以 \(D_1\) 内顶点为起点的全部正边为内边，其他为外边，\(\mathscr O\) 为全部外边生成的 \(\sigma\) 代数。记 \(S_D\) 为含至少一根内边的面作用之和，\(S-S_D\) 已在 \(\mathscr O\) 内。记 \(B\) 为内边色的正交坐标投影，\(B_0\) 为相应点色投影。定义
\[
  X_D=BX,\quad Z_D=-\mathcal D_s X_D/(2\sqrt n),\quad
  W_D=s(S_D-E[S_D\mid\mathscr O])/\sqrt n,\quad V_D=W_D-Z_D .
\]
\(X\) 可依赖全场，但 \(X_D\) 只沿内边微分。给定外部后 \(E[Z_D\mid\mathscr O]=0\)。任一 \(\mathscr O\) 可测实数 \(a\) 和确定 \(\Delta\ge0\) 都满足
\[
 \begin{split}
 \mathbb P\{S_D/n\in[a,a+\Delta]\}
       &\le \left(\frac1{3\sqrt\pi}+C\epsilon_D\right)
                     s\sqrt n\,\Delta+e^{-csn},\\
 \epsilon_D&=\sqrt L\,(\lambda_s(R)+\zeta)+L s^4/\sqrt n .
 \end{split}                                                       \tag{U58}
\]
还可以将 \(S_D\) 换成 \(S\)，或给 \(a\) 添加独立随机种子。U61 给出条件混合密度的上确界误差，对外部取**一阶绝对矩**。常数不含 \(M/n\)。对厚度、空间宽度均为固定正物理数的矩形，\(n\asymp k^4,\ \zeta=O(1/k),\ R\asymp k\) 或更大。此时任一外部预测在 \(C/k^4\) 的预置误差窗中成功的概率至多 \(O((\log k)/k^2)\)。这是原历史每个充分细格的结论。

### 13.1　分部只在内边上进行

把 U39 的 \(X\) 换为 \(X_D\)，\(M\) 换为 \(n\)，分别得 \(a_D,b_D\)，其中 \(g,H\) 仍是总作用的梯度和 Hessian。下证
\[
             E|a_D-9/2|+E|b_D-9/2|
                         \le C(\lambda_s(R)+\zeta).                \tag{U59}
\]
先给几个局部化的细节。对全场的平移等变矩阵，整行或整列二范平方的期望，按同类点或同类边求和后每个顶点相同。由 U8、U10、U15–16、U40 有
\[
 \begin{split}
 E\|BX\|^2 &\le Cn/s,\quad
 E\|B C_X\|_{\rm HS}^2\le CnJ/s,\quad
 E\|B\nabla X\|_{\rm HS}^2\le Cn,\\
 E\|QD B_0\|_{\rm HS}^2&\le Cn,\quad
 s E\|B_0D^*X\|^2\le C n\lambda_s(R).
 \end{split}
\]
第三式用 \(E\|Z\|_{\rm HS}^2\le CM\)，由 \(Z=I-N-mQ-QW\)、\(Q D D^* Q\preceq C Q\) 及 U7。第四式亦由同一序。这里所有截取都在**原律期望的外面**，没有假定条件律平移不变。

写 \(D^* B=B_0 D^*+E_\partial\)，其中 \(E_\partial\) 只有跨界边在点端的有界个系数。于是 \(D^*B QD=B_0 T+E_\partial QD\)。第二项只有 \(O(|\partial D_1|)\) 行，每行二范由 U10 直接有界，故一次和二次迹的误差均至多 \(C|\partial D_1|\)，二次交叉用 \(\|T\|\le C\)。对 \(B_0 T\) 的一次和二次迹，分别换 \(T\) 为 \(T_0\) 的误差期望绝对值至多 \(C n\sqrt{J/s}\)。确实
\[
 E\|(K+K_W)P B_0\|_{\rm HS}^2\le C n J/s
\]
由 U5、U6、U9 的逐项支配。与 \(QD B_0\) 的均方根配对，U20 给一次式。二次式在配对中间多 \(B_0(T+T_0)B_0\)，范数有界。\(T_0=I-mP\) 的一次和二次截迹都在 \(3n+O(nm)\) 内。

由这些估计，
\[
 E|\operatorname{Tr}(B Z)-9n|+
 E|\operatorname{Tr}((B Z)^2)-9n|
                  \le Cn(m+\sqrt{J/s}+\zeta).
\]
为明确其中的质量项，\(m^2 E\operatorname{Tr}((BQ)^2)\le C n m^2 J\)，而
\[
  m|\operatorname{Tr}(B Q B N)|
       \le m\|D^* B Q\|_{\rm HS}\,\|B QD\|_{\rm HS}.
\]
第二范数至多 \(C\sqrt n\)，第一范数均方根至多 \(C(\sqrt n+\sqrt{J|\partial D_1|})\)，由 \(D^*B\) 分解及 U10。用 \(mJ\le C\) 吸收。含 \(W\) 的项在迹中可将各个因子都压缩到 \(B\) 上，\(E\|B Q W B\|_{\rm HS}^2\le C n m^{-2} s^{-100}\)，故误差可略。再改 \(BZ\) 为 \(\nabla X_D=B\nabla X\)，用上面的 HS 两乘即可。

U18 给 \(E|\mathcal D_s X_D|^2\le C n\)，故 U59 的第一份误差成立。第二份只需比较 \(sH(X_D,X_D)\) 和 \(s\langle X_D,g\rangle\)。先把第二根 \(X_D\) 改成 \(X\)，因 \(H\) 局部，只付 \(C|\partial D_1|\) 期望费用。再用 U7。质量项至多 \(Cnm\)，\(W\) 项仍逐处付费，\(D\) 项为
\[
   s\langle D^*X_D,D^*X\rangle
      = s\|B_0 D^*X\|^2+s\langle E_\partial X,D^*X\rangle .
\]
右端第一项期望由 U40，第二项按边界邻项 Cauchy 至多 \(C|\partial D_1|\)。故得 U59。

### 13.2　条件特征函数和高频

U41 对条件期望仍成立，因为 \(X_D,\nabla_{X_D}X_D\) 均只沿内边，外部可测函数在各项分部中都可原样保留。把导数限为 \(\nabla_D\)，不必对条件均值求导。以下给出余项的估计以排除对环境大小的依赖。仍有
\(\|\nabla_{X_D}X_D\|_{2,E}\le C m^{-4}\sqrt{n/s}\)。
对 \(F=e^{i(tZ_D+u V_D)}\)，有
\[
                \|\nabla_D F\|_{2,E}\le C (|t|+|u|)s^{5/2}.
\]
具体地，\(\operatorname{div}X_D=\operatorname{Tr}(BZ)-\langle k_D,X\rangle\)，\(k_D=\sum_{e_a\in B} T_a Qe_a\)，只在内边固定邻域有 \(O(n)\) 个有界坐标。其导数范数仍 \(\le C/m\)，也只用该邻域的输出坐标。沿内边导 \(\operatorname{Tr}(BZ)\) 时出现 \(Q H B Q\) 的局部条目，按两列二范的确定性界 \(\|Q e_a\|\le C/\sqrt m\) 付 \(C/m\)。因此 \(\|\nabla_D\operatorname{div} X_D\|_{2,E}\le C\sqrt n\,m^{-4}\)。对 \(\langle g,X_D\rangle\) 用 \(\|B g\|_{2,E}\le C\sqrt{n/s},\ \|\nabla X\|\le C m^{-4}\)，所以梯度均方根至多 \(C m^{-4}\sqrt{n/s}\)。合计得所列界。

对条件特征函数的微分方程先在每个外部固定时积分，再求一阶绝对矩。U39 换成 U59，U42 变为
\[
 \begin{split}
 E\big|E[e^{it W_D}\mid\mathscr O]
       -e^{-9t^2/4} E[e^{it V_D}\mid\mathscr O]\big|
 \le C\min(1,t^2)\big(\lambda_s(R)+\zeta+ |t|s^4/\sqrt n\big).
 \end{split}                                                       \tag{U60}
\]
在内边同一空间方向选至少 \(n/7\) 根互不共面的边。所涉及的面集 \(\mathcal P\) 每面都含该方向。此时用 U5 的同时版本
\(E\exp\{(s/2)\sum_{p\in\mathcal P}(1-\operatorname{Re}U_p)\}\le C^{|\mathcal P|}\)。
同一方向下每个步核对所含各电边用 U5 的算子序，按全时长为指数的 Schatten Hölder 及正算子特征值单调相乘即可，亦见 F41。若一半以上所选边的 \(r_e<3\)，这一组面的作用至少 \(3n/14\)，故概率至多 \(e^{-csn}\)。这次不能用整只大盒的体积作分母下端。

把合格部分给定 \(\mathscr O\) 后的子概率密度记为 \(f_{\mathscr O}\)。U43 的高频界对额外固定的外部逐点成立，不合格部分的条件质量平均至多 \(e^{-csn}\)。按 U60 作同一 Fourier 反演，先用频率积分上控全体 \(z\) 的上确界再对外部积分，得到
\[
  E\sup_z |f_{\mathscr O}(z)-E[\nu_0(z-V_D)\mid\mathscr O]|
                   \le C\epsilon_D.                               \tag{U61}
\]
中心即使依赖外部，区间长仍为 \(s\sqrt n\,\Delta\)，故得 U58。未要求任何粗码精度、剩余空间上端或外部读数的连续性。若固定的读墙含内边，须先内缩顶点集，保证全部读数位于 \(\mathscr O\)。


## 14　给定墙后，哪些代价能按室数相除

在同一有限周期格上令 \(D_1\) 为矩形，四边为 \(d_0,d_1,d_2,d_3\)，\(n=\prod_i d_i\)。取
\[
       t=\lceil C_6\sqrt{\beta(1+\log\beta)}\rceil,\qquad
       \min_i d_i\ge 10 t,\quad N_i\ge 2\lceil(2\beta)^3\rceil .
\]
以下先固定整组格点数，包括子盒，再改变 \(s\in[\beta,2\beta]\)。记 \(\theta_D=\sum_i t/d_i\)。则
\[
 \begin{split}
 E_s V_D^2 &\le C\{E_s V_S^2+\theta_D+s^{-20}\},\\
 \int_1^2 E_{\beta x} V_D^2\,dx
       &\le C\{b_R+\theta_D\}.                                    \tag{U62}
 \end{split}
\]
常数同样不含环境与室的体积比。本节第一式用 \(V_S\) 的真实值，第二式才用 U31。\(V_D\) 中的中心是每份外部的条件均值。对固定物理矩形，\(\theta_D=O(\sqrt{\beta(1+\log\beta)}/k)\)。联合 U61 即得给定外部、按裸耦合平均的局部正态逼近。此时若只需 U62，无需 U58 的 \(n\ge c s^9\) 条件。

### 14.1　截短向量场

将 U11 后几何级数的 \(Q\) 截到 \(j_0=\lfloor t/C_7\rfloor\) 项，\(C_7\) 大到使相应的 \(X^{(t)}\) 每根输出只用半径 \(t\) 邻域的原边。取 \(C_6\) 足够大，令 \(Y=X-X^{(t)}\)，则
\[
     \|Y\|_\infty\le s^{-40},\qquad
            \sup_i \|\operatorname{row}_i(\nabla Y)\|_2\le s^{-40}.
\]
的确每项行二范至多 \(C e^{-cm j}\)，导一次时至多插入 \(j\) 个位置的一份局部有界矩阵，故每个指定导数的行二范至多 \(C(1+j)e^{-cm j}\)。用到的输入坐标和导数坐标个数分别至多 \(C(1+j)^4\)，与 \(g,\nabla g\) 配对只多固定多项式。因 \(m t\gtrsim C_6\log\beta\)，尾和可取所示幂。U18 于是给任何确定内边投影 \(B'\) 的
\[
       E|\mathcal D_s(B'Y)|^2\le C\,\operatorname{rank}(B')\,s^{-60}.
                                                                    \tag{U63}
\]
对 \(X\) 同一式去掉 \(s^{-60}\) 成立，用 U59 前的行和及平移，部分方向可对整点上控。对 \(X^{(t)}\) 也由平方三角不等式得到。每个截断得分仍在其作用坐标上精确分部。

### 14.2　密铺时用正交而非独立的误差上界

按轴从周期起点取相隔至少 \(3t\) 个点的长 \(d_i\) 区间，数目可取
\(\max(1,\lfloor N_i'/(d_i+3t)\rfloor)\)，其中 \(N_i'\) 表这根轴的全周期。若只取一个区间，首尾不必另留空段。直积给 \(K_0\) 只平移子盒，同一原周期内彼此至少相隔 \(3t\)，且 \(K_0 n\ge cM\)。固定这些子盒外的所有边，条件律在各室内独立，因任一张面不会同时含来自不同室的内边。每室的条件均值只依赖相邻外部边，等于单独固定该室全部外部的版本。\(X^{(t)}\) 在各室内也不取另一室的边。

令 \(V_j^{(t)}\) 是用 \(X^{(t)}\) 定义的第 \(j\) 室余量，\(V_S^{(t)}\) 为整盒的相应量。写 \(P_{\mathscr E}\) 为给定全部室外边后的条件期望。各 \(V_j^{(t)}\) 条件均值零，且条件正交。令 \(B_{\rm near}\) 取室外边中起点到任一室距离至多 \(2t\) 的边。更远的室外得分已完全由 \(\mathscr E\) 决定，故
\[
    \sum_{j=1}^{K_0}\sqrt n\,V_j^{(t)}
     =(I-P_{\mathscr E})\left\{\sqrt M\,V_S^{(t)}
                    -\tfrac12\mathcal D_s(B_{\rm near}X^{(t)})\right\}.
\]
这里采用 U30 的符号，\(V_S=W_S+\mathcal D_s X/(2\sqrt M)\)。两边取二次矩，左边为 \(K_0 n E(V_D^{(t)})^2\)。右边的条件投影不增加二范，室外近层的边数至多 \(C K_0 n\theta_D\)，按 U63 后的整批平方上端控制。除 \(K_0 n\)，再用 U63 换回原 \(X\) 即得 U62。这里没有把整批室外误差按室数平方放大，也没有要求对同一外部逐点估计条件方差。

### 14.3　直接给任意原墙的平均预测上端

对任一确定的读边集 \(\mathcal A\)（不必是矩形）以及从这些边和独立种子得到的报告 \(C_0\)，还可不用密铺直接得
\[
 \frac{s^2}{M}\operatorname{Var}\big(E[S\mid C_0]\big)
       \le 2 E V_S^2+C\,|\mathcal A|/M .                           \tag{U64}
\]
将 \(X\) 在读边上的分量记为 \(X_{\mathcal A}\)。未读边的得分给定全部读边后均值为零，所以 \(E[Z_S\mid C_0]=-E[\mathcal D_s X_{\mathcal A}\mid C_0]/(2\sqrt M)\)。条件投影缩短二范，按 U63 后的 \(X\) 版即可。在固定格数上取 U31 的平均，右端为 \(O(b_R+|\mathcal A|/M)\)。墙的面积比例虽趋零，U64 仍只控制全作用的预测，不提供任意中心标签的可见性估计。


## 15　允许边看边选，还可下放到较小的室

将固定室的全部外边和独立随机种子免费给出。内边可依先前所有读数逐根选，决定何时停止，最多读 \(q_0\) 根不同内边。用 \(\mathscr T\) 记完整读数，包含顺序和停止时刻。以下两类加强面向不同问题。此处要求 \(q_0=o(n)\)，保留 U58 的峰高常数。第 16 节允许把内边读到只余很少，给另一份上端和相配的读法。

### 15.1　确定性列界及逐边矩

将 U7 的常数选到每个三色块行均满足
\(\sum_j \mathcal B_{ij}\le (W_i+m)/2\)，其中 \(\mathcal B_{ij}=\|(B_0)_{ij}\|\)。这在 U8 之前已可做到，因块大小固定、邻项有界个。此处 \(B_0\) 指第 2 节的局部差，\(W_i\) 为块上的标量。记 \(\mathcal A\) 为每个方向一份普通标量点 Laplace，
\[
     L_1=\mathcal A+W+mI-\mathcal B,\quad
                   L_2=L_1-mI/2.
\]
有 \(L_2\succeq\mathcal A\)，非对角非正，行和非负。逐块成立
\[
 \boxed{\quad
 \|Q_{ij}\|\le (L_1^{-1})_{ij},\qquad
    \sum_j\|Q_{ij}\|(W_j+m)\le 2,\qquad
    (Q^2)_{aa}\le C J .
 \quad}                                                          \tag{U65}
\]
第一式先取 \(R_1=(\mathcal A+W+mI)^{-1}\)，对带 \(W\) 的协变逆用带停留权的步路，逐块由 \(R_1\) 支配。即在充分大的固定 \(c\) 上展开 \(I-(A+W+mI)/c\) 的非负幂，运输只改变方向。余下 \(\mathcal B\) 项按 \(R_1\mathcal B\) 展开，该非负阵行和至多 \(1/2\)，求和恰为 \(L_1^{-1}\)。第二式用 \(L_1\mathbf 1\ge(W+mI)\mathbf 1/2\)。由对称性及逐行 Jensen，\(Q\) 在各个 \(\ell^p,\ 1\le p\le\infty\) 上的算子范数均至多 \(C/m\)。

给出第三式的证明，以免从一次逆的矩阵序直接对逆平方作推断。\(f(t)=\exp(-tL_2)e_i\) 非负且一范至多一，由 \((I-tL_2/j)^j\) 取极限。置 \(y=\|f\|_2^2\)，有 \(y\le1,\ y'\le-2\langle f,\mathcal A f\rangle\)。在 \(4\le t\le s^2/4\) 对 \(\mathcal A\) 作 Fourier 分解，低于 \(3/t\) 的各方向频率比例至多 \(C(t^{-2}+R^{-1}t^{-3/2})\)，因为三根空间边至少 \(s^2\)。用 \(f\) 的一范控制这些系数，其余用能量，即
\[
       y'+6y/t\le C(t^{-3}+R^{-1}t^{-5/2}).
\]
乘 \(t^6\) 积分得 \(y\le C(t^{-2}+R^{-1}t^{-3/2})\)。所以
\[
     (L_1^{-2})_{ii}=\int_0^\infty t e^{-tm/2}y(t/2)\,dt
                                \le C J ,
\]
尾段用一。第一式逐块平方求和即 U65。因而此前用 U11 的单列尾界之处也可直接用 U65，原来的弱界足够证明 U1。

对单个边色坐标 \(a\)，有
\[
            \|X_a\|_{L^{2p}(E)}
                  \le C\left(\sqrt{p/s}+p/(s m)\right)
                       \qquad(p=1,2,\ldots).                       \tag{U66}
\]
令 \(e_a\) 为固定平凡化下的正交场，\(\xi_a=\langle X,e_a\rangle\)。对 \(\xi_a^{2p-1}Qe_a\) 分部。因 \(\operatorname{div}(Qe_a)=-\langle k,Qe_a\rangle+\operatorname{Tr}(Q\nabla e_a)\)，U65 及 \(k\) 的确定性有界条目给 \(|\operatorname{div}(Qe_a)|\le C/m\)。由 U14，
\[
 |\partial_{Qe_a}\xi_a|
 \le C+C\sum_{i\sim a}|X_i|
        +C\sum_{b,\ i\sim b,\ j\sim b}|Q_{ab}Q_{ai}|\ |X_j| .
\]
这里 \(\sim\) 表某一固定邻域，第一项用 \(Q H Q\) 的有界条目，第二项是平凡化标架本身的导数。上式中乘 \(|X_j|\) 的非负系数阵，行列和均至多 \(C J\)，用平方平均和 U65。写 \(Y=(\sum_a E|\xi_a|^{2p}/(12M))^{1/(2p)}\)。乘 \(|\xi_a|^{2p-2}\) 后对 \(a\) 求和，用 Young 按 \(2p-1\) 次分配，得
\[
     sY^{2p}\le CpY^{2p-2}+Cp(J+1/m)Y^{2p-1}.
\]
对 \(p=1\) 直接使用列和即可。\(J\le C/m\)，解二次式，再由平移和每点仅十二个坐标得 U66。

还得到每个坐标的行列估计
\[
 \begin{split}
       \|\operatorname{row}_i Z\|_2&\le C,\\
       E\|\operatorname{row}_i C_X\|_2^4+
       E\|\operatorname{col}_i C_X\|_2^4&\le C (J/s)^2 .
 \end{split}                                                       \tag{U67}
\]
前式在 \(N\) 项上用 U10，在 \(QW\) 项上用 U65。后式的列由 U14、U65–66 直接得出。行平方至多 \(C\sum_{a,\ j\sim a} Q_{ia}^2 |X_j|^2\)。再平方时抽一份行平方和 \(CJ\)，对 \(i\) 相加又抽一份列平方和 \(CJ\)。最后用 U66 及平移。这里的列指矩阵整列。

### 15.2　停止读边后的条件分部

在每份终端记录上，尚未读的内边投影记为 \(B'\)，原内边投影仍为 \(B\)。给定 \(\mathscr T\) 后，这些未读边的条件律恰为冻结已读边的原律。固定种子并按可能的有限有序指标串分解，每串出现的条件只涉及该串取到的边和外部。故对每串可先按这些边分解测度，再相加。没有对实值读数取单点事件概率。即使选边规则不连续，仍可在未读边上将 \(B'\) 视为固定矩阵微分。

令 \(Z'=-\mathcal D_s(B'X)/(2\sqrt n)\)，\(W'=s(S_D-E[S_D\mid\mathscr T])/\sqrt n,\ V'=W'-Z'\)，散度只沿未读边。记
\[
         \eta_D=\lambda_s(R)+\zeta+\sqrt{q_0/n}+n^{-1/2} .
\]
U59 的 \(a_D,b_D\) 将 \(B\) 换成 \(B'\)，其左端至多 \(C\eta_D\)，对任意 \(n\ge1\) 成立。以下是逐项换法。

* 不换 \(B\) 时第 13.1 节只在散度的标准差除 \(n\) 处用到 \(n\) 大，这里保留 \(n^{-1/2}\)。将 \(s\langle g,BX\rangle\) 或 \(s H(BX,BX)\) 换成 \(B'\) 后，每项差的期望绝对值至多 \(C\sqrt{nq_0}\)。因 \(H\) 是局部有界阵，差别只涉及至多 \(Cq_0\) 个位置及固定邻域。在一共 \(O(n)\) 个候选位置上用 Cauchy，单点 \(s|X_i|^2,s|g_i|^2\) 由 U66 和 U5 有界二次矩。同样适用于 \(\|BX\|^2\)。
* 对 \(\operatorname{Tr}[(B\nabla X)^2]\)，差的绝对值由 \(C\sum_{i\ {\rm 已读内边}} \sum_{j\in B}|(\nabla X)_{ij}(\nabla X)_{ji}|\) 上控。由 U65 及 \(H\) 的局部有界性，\(Z\) 的每列二范至多 \(C\sqrt J\)。两份 \(Z\) 相乘时，只用已读行平方和 \(Cq_0\) 及全内块平方和 \(Cn\)。两份 \(C_X\) 相乘时，在已读行列的平方和上用 U67 和 Cauchy，期望至多 \(C\sqrt{nq_0}\,J/s\)。混合项对 \(Z\) 用行列的确定性上端，对已读的 \(C_X\) 行或列，范数之和的期望至多 \(C\sqrt{nq_0}\sqrt{J/s}\)。因 \(J/\sqrt s\le C\)，费用至多 \(C\sqrt{nq_0}\)。这样无需假定 \(Z\) 的列也有常数上端。

取 \(D_1\) 为整盒，报告 \(C_0\) 为自适应记录的任意函数，则
\[
 \boxed{\qquad \frac{s^2}{M}\operatorname{Var}(E[S\mid C_0])
                 \le E V_S^2+C\sqrt{q_0/M} .\qquad}                \tag{U68}
\]
因为 \(E[Z'\mid\mathscr T]=0\)，左端不超过 \(E(W_S-Z')^2\)。交叉项由条件分部，\(E(W_S Z')=E a_D'\)，平方项 \(E(Z')^2=E b_D'\)。上面换 \(B\) 为 \(B'\) 的费用直接给 U68。U64 在确定读边时另有线性费用。两者都可以在每个固定格数上按 U31 积分，读法本身可以随所取的裸参数改变。

### 15.3　小室的条件峰高

对 \(q_0\le n/100,\ n\) 至少为一个充分大的绝对常数，及任意 \(1\le T\le\sqrt n\)，有
\[
 \begin{split}
 E\sup_z\left|f_{\mathscr T}(z)-E[\nu_0(z-V')\mid\mathscr T]\right|
        &\le C\left(T\eta_D+\frac{T^2}{m\sqrt n}+e^{-cT^2}\right),\\
 E\left[1-\int f_{\mathscr T}(z)\,dz\right]&\le e^{-csn}.
 \end{split}                                                       \tag{U69}
\]
\(f_{\mathscr T}\) 是 \(W'\) 给定读数后的一份子概率密度。于是若 \(n m^2\to\infty,\ \zeta+q_0/n\to0\)，可取 \(T\) 缓慢趋于无穷，对任意由终端记录决定的 \(a\) 有
\[
      \mathbb P\{S_D/n\in[a,a+\Delta]\}
                  \le (1/(3\sqrt\pi)+o(1))s\sqrt n\,\Delta
                                     +e^{-csn} .                  \tag{U70}
\]
这包括 \(n\asymp s^2\) 的小室，不要求 \(n\asymp M\)。若 \(n\asymp k^4,\ s\asymp\log k\)，则允许 \(o(k^4)\) 次自适应读边。若 \(\mathcal S_{D_1}\) 改计以 \(D_1\) 中各点为起点的恰好六张正向面之和，先将 \(D_1\) 内缩一层为 \(D_1^-\)，使每一内点的所有一步邻点均在原集。凡涉及 \(D_1^-\) 正边的面都以原集中的点为起点，两种和的差由内缩后外边决定。\(|D_1^-|\ge n-|\partial D_1|\)，且新边界大小仍为 \(O(|\partial D_1|)\)，故 U70 对 \(\mathcal S_{D_1}/n\) 仍成立，在 \(o(1)\) 和绝对常数内吸收体积比。

以下核对 U69 的小室余量。所有范数只对原律取均方根，投影范围至多为原内边及固定邻域。U8 给
\[
  \|Z\|\le C m^{-1/2},\qquad
  \|\nabla_{B'X}(B'X)\|_{2,E}\le C\sqrt{n/(s m)}.
\]
后一式的 \(Z\) 项由前式。\(C_X\) 作用于 \(B'X\) 时，左乘 \(Q\) 前为局部二次式，均方根由 U66 至多 \(C\sqrt n/s\)，再付 \(C/m\)。因 \(sm\to\infty\) 可吸收。写 \(F=\exp(i(t Z'+u V'))\)，还有
\[
            \|\nabla_{\rm 未读} F\|_{2,E}
                      \le C(|t|+|u|)\sqrt{s/m}.
\]
为证此式，首先对 \(\operatorname{Tr}(B' Z)\) 每个未读坐标微分，至多 \(C\sqrt J\)，因只用 \(Q\) 及 \(Q H B' Q\) 的局部条目，后者按 U65、U67。对 \(\langle k_{B'},X\rangle\) 微分，\(k_{B'}=\sum_{a\in B'}T_a Q e_a\)，沿未读边的导数算子范数 \(\le C/m\) 由第 9.1 节行列和证明，输出仅在原内边邻域。导到 \(X\) 时用 \(\|Z\|\le C/\sqrt m,\ |(k_{B'})_i|\le C\) 及
\[
             \|B'C_X^* k_{B'}\|_{2,E}
                   \le C\sqrt{n/s}/m,
\]
因为 \(Q k_{B'}\) 各条目至多 \(C/m\)，再由局部 \(T_a X\) 配对。故散度的未读梯度均方根至多 \(C\sqrt{n/m}\)。

其次，\(\langle g,B'X\rangle\) 的未读梯度均方根至多 \(C\sqrt{n/(s m)}\)。涉及 \(H,Z\) 两项直接由范数，其余 \(B'C_X^* B'g\) 用
\[
 E\sum_i |(Q B'g)_i|^4\le C n/(m^4 s^2),\qquad
                E\sum_{j\ {\rm 内边邻域}} |X_j|^4\le Cn/s^2 .
\]
前者用 U65 的四范算子界及 U5，后者用 U66。按固定邻域配对，所求均方根至多 \(C\sqrt n/(ms)\)。乘 \(s/\sqrt n\) 合并得到 \(F\) 的梯度界。

因此 U41 的最后一项为 \(O((|t|+|u|)^2/(m\sqrt n))\)，采用条件期望时先取绝对值再对读数平均。按 U60 的积分得到 \(C\min(1,t^2)(\eta_D+|t|/(m\sqrt n))\)。高频先固定原来至少 \(n/7\) 根独立候选边，对应 \(r_e\ge3\) 的至少半数时，余下仍有至少 \(n/14-q_0\) 根合格。此处的合格事件可在补齐**候选以外**各边后判定，完全不读任何候选的值。按终端指标串，未读候选仍条件独立，故高频估计保留。坏质量仍由第 13.2 节的一组电面给出。按 \(|t|\le T\) 和补集分别作 Fourier 积分得到 U69。

### 15.4　缩短 U62 的截断距离

U62 可把 \(t\) 换成
\[
                    t=\left\lceil C\beta^{1/4}
                                    (1+\log\beta)^{3/4}\right\rceil . \tag{U71}
\]
于是边长均为 \(\asymp\sqrt\beta\) 的矩形也有 U62 右端趋零。给定其外边后按 \(\beta\le s\le2\beta\) 平均，U69 与 U62 联合给相应的局部高斯结论。对自适应读数，条件余项仍有
\[
          E(V')^2\le E V_D^2+C\sqrt{q_0/n}.
\]
确实 \(E(W')^2\le E W_D^2\)，另两项按 U68 的换法。这里 \(V_D\) 用读内边前的外部中心，\(V'\) 用读完后的中心。

证明 U71 只需换掉 U63 的第一步。令 \(A'=G+m I\)，谱含在 \([a,b]\)，\(a=m/2,\ b\) 为充分大固定数。置 \(Y'=(2A'-(b+a)I)/(b-a)\)，\(r'=(\sqrt b-\sqrt a)/(\sqrt b+\sqrt a)\)。用 \(T_j(\cos\theta)=\cos j\theta\)，有
\[
   Q=(ab)^{-1/2}\left(I+2\sum_{j\ge1}(-r')^j T_j(Y')\right).
\]
标量恒等式由等比和直接验证。每项传播半径 \(O(j+1)\)，多项式矩阵范数至多一，导数的算子范数至多 \(Cj^2\) 乘插入阵范数。为核对非交换微分，导 \(T_{j+1}=2Y'T_j-T_{j-1}\)，解得导数
\[
   U_{j-1}(Y')E'+2\sum_{\ell=1}^{j-1}
                   U_{j-1-\ell}(Y')E'T_\ell(Y'),\qquad
     U_i(\cos\theta)=\sin((i+1)\theta)/\sin\theta ,
\]
其中 \(E'\) 为 \(Y'\) 的导数。由 \(|U_i|\le i+1\) 即得。故 U63 的行和导数尾界只需将指数 \(e^{-cmj}\) 换为 \(e^{-c\sqrt m j}\)，前因子和导数只多固定多项式。取 \(t\) 如 U71，则 \(\sqrt m\,t\gtrsim C\log\beta\)，仍可取 U63 的任意指定幂。后续条件正交的各步不变。


## 16　四次幂窗口需要读多少根原边

本节估算单份六面作用读数的可预测性，始终允许无限精度读取选中的单根群值。定量变量为未读根数 \(b\)，和前面凸化的系数无关。仍用第 13 节的室与 \(S_D\)，不限制 \(M/n\)。本节不用 U1–71 的比热或导数结论。先证明一条全强度的面集估计，再把 [第 108 轮单边下界](../../2026-12-14/physical-holonomy108/SECOND.md) 放入条件小球估计。

### 16.1　任意降系数的原面矩

这一段单独允许 [F1](../physical-force146/README.md) 中相同时间列源 \(f\)。令 \(c(v)=\int e^{-v(1-\operatorname{Re}u)}du\)，\(s_p\) 是每张面任意给定的数，\(0\le s_p\le s\)。对所有周期均至少二格，有
\[
 \boxed{\qquad
 E_{\rho_{R,f}}\exp\!\left\{\sum_p(s-s_p)(1-\operatorname{Re}U_p)\right\}
                     \le\prod_p \frac{c(s_p)}{c(s)} .
 \qquad}                                                          \tag{U72}
\]
这补足 [FI93](../physical-field129/README.md) 与 F41 分轴后普通 Hölder 的指数费用，也允许奇数周期、单独降到零和任意混合。以往偶周期下任意接近整份系数的矩上端见 [第 69 轮](../../2026-12-12/variance69/TRANSFER.md) 及 [RING (14)](../../2026-12-14/physical-holonomy108/RING.md)。这里保留准确的单边 Haar 质量比，未断言各面独立或逐张条件随机支配。

先沿一根空间轴 \(i\) 转移。记完整步长为 \(N\)。把含该轴的面称为电面，其余称磁面，带源列全在一个切片内。令 \(M_j\) 是第 \(j\) 片的磁面及源的**全权**乘法，\(K_j\) 是从第 \(j\) 片到下一片的电卷积带 Gauss 投影。\(K\) 为所有电面系数还原为 \(s\) 的同一卷积。每根电边的卷积是中心卷积，与起、终点的左右作用都交换，所以电步均与 Gauss 平均交换。在各边表示的张量积分解上，U5 的 Bessel 比单调性给
\[
 K_j=K^{1/2}T_j K^{1/2},\qquad
           0\preceq T_j\preceq
      \left(\prod_{p\ {\rm 第}\ j\ {\rm 步电面}}\frac{c(s_p)}{c(s)}\right) I .
\]
可直接在每个表示块用标量比，投影外取零。系数为零时仅保留平凡表示，\(s=0\) 的全等式另按一取。\(K\) 为迹类，单边核的非负字符和在单位元收敛，由指数的张量幂展开可见。

循环取迹，将 \(K^{1/2}\) 放到各片乘法的两侧，置 \(L_j=K^{1/2}M_j K^{1/2}\)。对 \(T_j\) 用算子范数，每个 \(L_j\) 的 Schatten 指数取 \(N\)，得到
\[
 Z(\{s_p\},f)
    \le \prod_{p\ {\rm 电面}}\frac{c(s_p)}{c(s)}
                    \prod_{j=1}^N(\operatorname{Tr}L_j^N)^{1/N}.
\]
每个末项的迹恰为同一格上电面全部恢复、只把第 \(j\) 片的磁系数逐片重复的配分，时间列源不变。换下一根空间轴，在这些配分上分别做同一步。每一个尚未恢复的面出现 \(N\) 份，正好被外面的 \(1/N\) 抵消。三根空间轴已覆盖所有面。末尾只余 \(Z_R[f]\)，得到 U72。论证没有对几个正算子的乘积直接取正算子序。

### 16.2　合力模在零点附近的四次幂

以下恢复无源，周期均至少八格。原边 \(e\) 的六个旁路群元统一取从起点到终点，记 \(r_e\) 为其向量和在 \(\mathbb R^4\) 中的模，与 U43 相同。对任一 \(0<\chi<11.169\)，存在 \(u_0>0,C_\chi<\infty\)，使所有充分大 \(s\) 和 \(0<u\le u_0\) 均有
\[
                     \mathbb P(r_e\le u)
                        \le C_\chi e^{-\chi s}u^4 .                \tag{U73}
\]
这里 \(11.169\) 取 [SECOND (32)](../../2026-12-14/physical-holonomy108/SECOND.md) 的向下有理截值，其 \(s\) 在该页局部为 \(\sin(\pi/8)\)，与本文裸参数分开。该式在固定的 312 张面上给下端
\[
      S_{312}\ \ge\ 11.169-r_e-0.681 r_e^2.
\]
第 19 节另核对此处所需的计数和系数。选 \(u_0\) 使右端在 \(r_e\le u_0\) 时大于某个 \(\chi'>\chi\)。把这 312 张面的系数全部改为零，U72 给配分比至多 \(c(s)^{-312}\le C(1+s)^{468}\)。原概率至多为新概率乘此配分比和 \(e^{-\chi' s}\)。

六条旁路各有一根与 \(e\) 平行的边。对每根平行边，其入射六面是与 \(e\) 的一张中心面、四张首圈 \(E\) 面及一张向外的第二圈 \(B\) 面。因而这六根边在新律中全都已脱开。给定其余边后，六条旁路是独立三球 Haar。两只独立 Haar 四元数之和的 Lebesgue 密度在 \(|z|<2\) 正比于
\[
                   |z|^{-1}\sqrt{1-|z|^2/4} .
\]
由内积密度 \((2/\pi)\sqrt{1-t^2}\) 和 \(|z|^2=2+2t\) 得出。这个密度平方可积，故四只之和的密度由二份卷积和 Cauchy 一致上控。其余两只再卷积仍有同样上端。新律下 \(u\) 球概率至多 \(C u^4\)，代回吸收固定多项式就得 U73。与仅估计 \(r_e\) 小于固定数不同，这里将允许把误差窗任意缩小，结论中无需保留一项与窗长无关的坏概率。

### 16.3　只余 \(b\) 根未读的准确量级

令 \(1\le b\le4n\)。读法如第 15 节，可自适应读至多 \(4n-b\) 根不同内边。记 \(P_b(\Delta)\) 为所有读法和由记录决定的区间 \([a,a+\Delta]\) 上，事件 \(S_D/n\in[a,a+\Delta]\) 的概率上确界。\(S_D\) 换成总作用 \(S\) 同样，因为差由外边决定。对任意 \(\chi\) 如 U73，
\[
 \boxed{\quad
 P_b(\Delta)\le
 \min\left\{1,\ C_\chi n\Delta
       \left(\frac{s}{\sqrt b}+
               \left(\frac{n e^{-\chi s}}{b^3}\right)^{1/4}\right)\right\}.
 \quad}                                                          \tag{U74}
\]
当 \(1\le b\le n/7\)，还有
\[
       P_b(\Delta)\ge c\min\{1,s n\Delta/\sqrt b\}.                 \tag{U75}
\]
若 \(s n\Delta/\sqrt b\to\infty\)，这个范围可使成功率趋于一。

证明上端时按方向、再按同方向共面邻接贪心七色，得至多 28 个固定类，同类任两根边不共面。选未读根数最多的类，同数按固定顺序。这个选择只依记录。该类有至少 \(b/28\) 根未读边。令 \(h=\lceil b/56\rceil\)，\(r_*\) 为其中第 \(h\) 小的 \(r_e\)，则至少 \(b/56\) 根有 \(r_e\ge r_*\)。在原场上逐边用 U73 及计数的 Markov 不等式，得
\[
      \mathbb P(r_*\le u)\le
                  \min\{1,C_\chi (n/b)e^{-\chi s}u^4\}
                               \qquad(0\le u\le u_0).
\]
不需要把未读集当成独立抽取的集。由尾积分，充分大 \(s\) 时
\[
     E[\min(1,sr_*)^{-1}]
        \le 1+\int_1^\infty\min(1,C_\chi n e^{-\chi s}/(b s^4 v^4))\,dv
        \le 1+C_\chi(n e^{-\chi s}/b)^{1/4}/s .
\]

给定记录后，额外固定所选类以外的全部边。按第 15.2 节的指标串论证，该类未读边条件独立，所有这些 \(r_e\) 和 \(r_*\) 已给定，未对其他各类的合力再作条件。在这一条件下 \(s S_D\) 相差已知常数是 U43 的 \(T_e\) 之和。将 \(T_e\) 除以 \(d_e=\min(1,s r_e)\)，其密度有绝对常数上端，特征函数模至多 \((1+c t^2)^{-1/2}\)。大 \(s r_e\) 见 U43。小 \(s r_e\le1\) 时缩放后密度正比于
\(e^{-s r_e y}\sqrt{y(2-y)}\,1_{[0,2]}(y)\)。
随 \(s r_e\) 从零到一是连续的一族单峰密度。剩余有界参数段同理，U43 的小频、中频、大频论证逐段适用。\(r_e=0\) 由 U73 是零概率事件。

取至少 \(b/56\) 个不小于 \(r_*\) 的变量，若实际取到 \(l\ge2\) 个，特征函数模上端的积分为
\[
           \int_{\mathbb R}(1+c\,\min(1,s r_*)^2 t^2)^{-l/2}\,dt
                    \le \frac{C}{\min(1,s r_*)\sqrt l}.
\]
作一次缩放后，在一以内用高斯，一以外抽出可积幂再用指数即可。只取到一个时直接用密度上端。其余变量卷积不增加峰高。乘 \(s n\Delta\)，再对记录和额外条件取期望即得 U74。证明也适用于由记录指定、总长不超过 \(\Delta\) 的可测集合。

下端预留 \(b\) 根互不共面的同向边，其余都读。给定这些读数，各 \(T_e\) 独立且方差至多绝对常数，直接由上述密度族和 U43 的指数尾。于是在条件均值两侧各 \(C\sqrt b/(sn)\) 的窗内至少有 \(3/4\) 的质量。按长 \(\Delta>0\) 切段，取质量最大的一段，同数按顺序，末段可向右补到 \(\Delta\)。条件质量和均值是已读数的可测函数，给出 U75。若窗长比标准差上端大得多，直接由 Chebyshev 使成功率趋一。

**指定裸斜率的读法。** 在 [原基本表示斜率](../../2026-12-14/physical-holonomy108/README.md)
\(s=(11/(3\pi^2)+o(1))\log k\)，固定正物理四体积 \(n\asymp k^4\) 时，取 \(\chi=11\) 就有 \(n e^{-\chi s}\to0\)。从而对 \(1\le b\le n/7\)，任意长 \(\Delta\ge0\)，
\[
             P_b(\Delta)\asymp\min\{1,s n\Delta/\sqrt b\}.          \tag{U76}
\]
对 \(b>n/7\) 保留上端。因此 \(\Delta=C/k^4,\ C>0\) 固定，想让成功概率有正常数下端必须 \(b=O((\log k)^2)\)，预留这么多互不共面的原边也足够。只余 \(o((\log k)^2)\) 根时有成功率趋一的读法。对整盒 \(D_1\) 这就是每点恰好六面的平均。对一般子盒的六面起点版本，若仍用 U74，须在内缩一层后的边集计 \(b\)，让边层面差由免费外边给出。若只假定 \(s\asymp\log k\) 而未给出具体斜率，U74 仍原样有效，不能一律去掉第二项。

这是**原样本**的逐边读数问题，给全场任意函数时一个实数就能读出 \(S\)。同样，不能把 U76 的尺度当成估计 \(E_s S\) 或比较两只盒子的期望所需的样本量。


## 17　无需共同平移的整条整数加细

本节回到原六面**期望**。先给一个对每个裸参数小区间内部取上确界的离散版本。再保留符号，利用原转移在长度方向上的凸性。两项都允许相容整数格数逐层改变。\(A_{\rm th}\) 统一用负的右导数，在不可微点也有明确取值。写
\[
       y_{\mathbf n}(s)=s(A_{\mathbf n}(s)-A_{\rm th}(s)),
      \qquad Y_l^*(s)=\sup_{l(\mathbf n)\ge l}|y_{\mathbf n}(s)| .
\]
上确界仍含一根轴为无穷的候选。下标 \(l\) 表下限。长度变化时每只盒的 \(A\) 仍由**固定该盒**的导数给出。

### 17.1　先取每格上确界的求积

对每个大整数 \(h\) 任意选 \(l_h\ge 2\lceil(2(h+2))^3\rceil\)。将 \([h,h+1]\) 等分成 \(N_h=\lceil l_h/h^{9/8}\rceil\) 个闭小区间 \(I_{h,i}\)。则任意 \(0<\delta<9/8\) 有
\[
 \boxed{\quad
   \sum_{h\ge T} h^{9/8}
        \sum_{i=1}^{N_h}\left(\sup_{s\in I_{h,i}}Y_{l_h}^*(s)\right)^2
                  \le C_\delta T^{-9/8+\delta}.
 \quad}                                                           \tag{U77}
\]
\(T\) 为充分大整数。常数与整列 \(l_h\) 无关。结论也允许每个单位段固定有界重数的 \(l_h\)，或把小区间各向两端扩大固定倍数。格子里可以选出最坏的裸参数、最坏的盒以及任一侧斜率，故该求积不需要代表点避开异常裸参数。

取 \(T,2T,\ldots\) 的任一段 \(\beta\le h<2\beta\)。在 \(x=s/\beta\) 上，\(f\) 为 U35 的基准凸函数，\(G_{\mathbf n}=p_{\mathbf n}(\beta x)-p_*(\beta x)+b_\infty x^2/2\)，其中 \(b_\infty=C(1+\log\beta)^2/\beta\)。在 \(I=[1/2,3]\) 上有
\[
     0\le G_{\mathbf n}-f\le D/l_h,\qquad
       D=C_{\delta'}\beta^{-9/8+\delta'},\quad l(\mathbf n)\ge l_h .
\]
此处直接用 F112，不减 \(H_l(0)/l\)。\(f\) 的斜率测度 \(\mu\) 在 \([3/4,5/2]\) 上总质量至多 \(C b_\infty\)。在每个 \([(h-1)/\beta,(h+2)/\beta]\) 上，其质量至多
\[
          C b_\infty/\beta+C_{\delta'}\beta^{-5/4+\delta'} .
\]
这是用 U2 控制 \(p_{\rm th}-p_*\) 的各单侧斜率。若处理扩大的小区间，以下各单位段外多留一个单位，同样成立。

对 \([h,h+1]\) 全部 \(x\) 和全部候选，从 \(f'\) 到 \(G_{\mathbf n}'\) 的斜率段落在一个共同的 \(z\) 区间中，其长度可取
\[
         w_h=\mu([(h-1)/\beta,(h+2)/\beta])+4\beta D/l_h .
\]
在 \(x\) 两边各取长 \(1/\beta\) 的差商即可。因此 \(\sum_h w_h\le C b_\infty\)，\(\max_h w_h\le C_{\delta'}\beta^{-5/4+\delta'}\)，这里求和只取本段，利用 \(l_h\gtrsim\beta^3\)。

对于每个小区间先任取一点，再取 \(l\ge l_h\) 的所有候选。固定 \(z\)，若 \(z\) 在某个斜率段上，U34 的支撑线给
\[
     \phi_z(x)= f(x)-zx-\min_{x'\in[3/4,5/2]}(f(x')-zx')
                                    \le 2D/l_h .
\]
在该单位段将 \(|f'_+(x)-z|\) 限于这个子水平集，并截到 \(w_h\)，得非负函数 \(g_z\)。超水平集至多是两个区间，允许单点，因为 \(f'_+\) 单调。沿两支积分有 \(\int g_z\,dx\le 4D/l_h\)。对任一区间 \(J'\)，样点在 \(x\) 坐标中落入 \(J'\) 的个数至多 \(2+\beta N_h|J'|\)。故
\[
       h^{9/8}\sum_i g_z(x_i)
          \le C(\beta D+h^{9/8} w_h).
\]
即使在拐点用另一侧斜率，也可分别对 \(f'_+\) 和 \(f'_-\) 各计一次。对 \(z\) 积分，用 \(|y|^2=x^2|G_{\mathbf n}'-f'|^2\) 及 U34 的斜率段积分，得到本单位段的费用至多
\[
                  C(\beta D+h^{9/8}w_h)w_h .
\]
每个小格内样点可任取，按有限个小格各自逼近上确界。由于 \(9/8-5/4=-1/8\)，对 \(h\) 求和得 \(O_{\delta'}(\beta^{-1/8+\delta'} b_\infty)\)。先缩小 \(\delta'\) 再对二进段求和即证 U77。这里若只从 U4 的平方积分选一个点，无法控制同一小格内最坏的读数。

### 17.2　所有整数上的平方和

例如取裸参数参考值 \(t_j=c\log j+d\log\log j+e,\ c>0,\ d,e\) 固定。对任意 \(C_0,c_*>0\)，有
\[
 \boxed{\quad
  \sum_{j\ge J}\ 
      \sup_{|s-t_j|\le C_0(\log j)^{9/8}/j}
             (Y_{c_* j}^*(s))^2
       \le C_\delta (\log J)^{-9/8+\delta}.
 \quad}                                                           \tag{U78}
\]
更一般地，只需 \(c_1/j\le t_{j+1}-t_j\le c_2/j\) 对充分大的 \(j\) 成立，\(c_1,c_2\) 固定正数。于是 \(t_j\asymp\log j\)，每个 \([h,h+1]\) 中的 \(j\) 最大最小相差至多固定倍数，取 \(l_h=c_*\min j\)，空段略去。每个 U77 小格中至多 \(C h^{9/8}\) 个 \(j\)，且所求邻域包含于将该小格扩大固定倍数所得区间。直接应用 U77。取任意相容子列也成立，因每项非负。U78 允许实际取样点来回抖动或多层落在同一处。

特别对所有 \(0\le\alpha<9/16,\ 0<\delta<9/8-2\alpha\) 和 \(v>0\)，用 \(Y_j\) 记 U78 中未平方的上确界，则
\[
 \sum_{\substack{j\ge J\\
       (\log j)^\alpha\sqrt j\,Y_j>v}}\frac1j
           \le C_{\alpha,\delta}v^{-2}(\log J)^{-9/8+2\alpha+\delta}.
                                                                    \tag{U79}
\]
可在证明 U77 的二进裸段上多乘 \(\beta^{2\alpha}\) 后求和。故超标整数集的调和和有限，特别自然密度为零。这里 \(j\) 遍历全部整数，未抽随机共同平移。U78 是整条序列平方和的上端。U79 中带 \(\sqrt j\) 后允许无限稀疏例外。只给 \(s_j\sim c\log j\) 还不足以套用所列参考网格条件，若一段把很多整数挤在一个裸参数上，需直接按 U77 计其占用数。

### 17.3　一根轴每次只改一格

同一裸参数段、同样长轴下限 \(L_*\) 下有一条较 F112 细的逐点式。对 \(x\in I\)，
\[
         |p_{\mathbf n}(\beta x)-p_{\mathbf m}(\beta x)|
            \le C_\delta\beta^{-9/8+\delta}
                         \sum_{i=0}^3|1/n_i-1/m_i| .              \tag{U80}
\]
任取一根轴先视为时间，固定其余三向体积 \(V\)。令 \(F(r)=V^{-1}\log K(r)\)，\(K\) 为这次换轴后的首根归一迹，\(r\) 可为实数。正谱给 \(F\ge0\)、非增且凸，实幂在 \(r\ge L_*/2\) 收敛。按 [F56、F110](../physical-force146/README.md) 的较短时长上端，\(F(r/2)\le C_\delta\beta^{-9/8+\delta}\) 对 \(r\ge L_*\) 成立。故
\[
       0\le F(r)-r F'(r)\le F(r)+2(F(r/2)-F(r))
                         \le 2C_\delta\beta^{-9/8+\delta}.
\]
这正是 \(F(r)/r\) 对 \(1/r\) 的导数。逐根更换，某轴为无穷时由有限轴取限即可。未用同一个谱给四个方向同时标号。

以一个固定长盒 \(\mathbf m\) 为共同基准，U34 的斜率积分于是给
\[
 \int_1^2\sup_{\sum_i|1/n_i-1/m_i|\le a}
    s^2 |A_{\mathbf n}(s)-A_{\mathbf m}(s)|^2\,dx
               \le C_\delta\beta^{-17/8+\delta}\,a .               \tag{U81}
\]
候选仍要求 \(l(\mathbf n)\ge L_*\)。各轴仅作有界格步调整且原最短边 \(l\) 时，可取 \(a=C/l^2\)。因此固定盒的整数舍入在此二范内付 \(O_\delta(\beta^{-17/16+\delta}/l)\)。这是固定参考盒的积分，不是对任意移动的 \(\mathbf m\) 同时取上确界。


### 17.4　保留符号后，每段都多得半个长度幂

令 \(t_j=\varphi(j)\)，大实数 \(r\) 上 \(c_1/r\le\varphi'(r)\le c_2/r,\ |\varphi''(r)|\le C/r^2\)。包括第 17.2 节的对数例。实际裸耦合和实际格数只要求
\[
 |s_j-t_j|\le C_0(\log j)^{9/8}/j,\qquad
             1/n_{j,i}=v_i/j+O((\log j)^{9/8}/j^2),\quad v_i\ge0
\]
其中 \(v_i\) 固定，允许一根轴无穷。下式中的上确界允许逐项选择各自的 \(s_j,\mathbf n_j\)，保持同一组常数。任意 \(\delta>0\)，
\[
 \boxed{\quad
  \sup_{J\le P\le Q\le 2J}
      \left|\sum_{j=P}^Q s_j
           (A_{\mathbf n_j}(s_j)-A_{\rm th}(s_j))\right|
        \le C_\delta(\log J)^{-1/8+\delta}.
 \quad}                                                           \tag{U82}
\]
特别，每个完整倍增段 \(J\le j\le 2J\) 的**带符号平均**至多 \(C_\delta(\log J)^{-1/8+\delta}/J\)。任两条同一裸参数下的各向相容盒列也可直接相减。条件允许指定的一般偶数、固定整倍数舍入。若仅按固定步长取整数，换指标后 \(\varphi\) 和 \(v_i\) 仍满足相同类型条件。删去任意稀疏或不规则子列不能直接沿用有符号式。

取 \(\beta=t_J\asymp\log J,\ x_j=t_j/\beta,\ x_j'=s_j/\beta\)。全部 \(x_j,x'_j\) 在 \(1+O(1/\beta)\) 内，所有格长至少 \(cJ\)。用上面的 \(f,G_{\mathbf n},D\)，置 \(d_j=G_{\mathbf n_j}-f\)，有
\[
      |d_j|\le CD/J,\qquad
      |d_j-d_{j+H}|\le CD H/J^2
\]
其中 \(H=\lceil C_1\beta^{9/8}\rceil\)，\(C_1\) 为足够大固定数，第二式仅用于两个下标都在所求段内，由 U80 及格数条件。在总和中 \(x_j' d_j'(x'_j)\) 换成 \(x_j d_j'(x'_j)\) 只花 \(C_\delta\beta^{-9/8+\delta}\)，因为 U2 控制 \(|d'_j|\le C_\delta\beta^{-5/4+\delta}\)。\(y_{\mathbf n_j}(s_j)=-x_j' d_j'(x'_j)\)。

由 \(\varphi'\) 下端，\(x_{j-H}\le x'_j\le x_{j+H}\)。给 \(G_{\mathbf n_j}'(x'_j)\) 分别用 \([x_{j+H},x_{j+2H}]\) 和 \([x_{j-2H},x_{j-H}]\) 的差商作上下界。减 \(f'_+(x'_j)\) 后，除 \(d_j\) 的相应差商外，误差至多
\(\mu([x_{j-2H},x_{j+2H}])\)。每点重数至多 \(4H+1\)，且所有区间并在长 \(O(1/\beta)\) 的段内，故总误差至多
\[
           C_\delta H\beta^{-5/4+\delta}
                             \le C_\delta\beta^{-1/8+\delta}.
\]

最后累加 \(d_j\) 差商。以上侧为例，置 \(a_j=x_j/(x_{j+2H}-x_{j+H})\)。有 \(a_j\le C\beta J/H\)，\(|a_{j+H}-a_j|\le C\beta\)，后一式由分母相差至多 \(C H^2/(\beta J^2)\) 及分子一阶差得到。把
\[
                \sum_{j=P}^Q a_j(d_j(x_{j+2H})-d_j(x_{j+H}))
\]
第一份正项与后移 \(H\) 个下标的负项配对。至多 \(2H\) 个端点项总计 \(O(\beta D)\)。内部由
\[
   |a_j-a_{j+H}|\,|d_j|+
              a_{j+H}|d_j-d_{j+H}|
                        \le C\beta D/J
\]
合计也是 \(O(\beta D)\)。下侧用同样的相邻两段，只将 \(x\) 的下标前移。合并即 U82。这里没有对一条随裸耦合换盒的压强曲线求导，所有差商都在各自固定的原盒上。

**可证伪的附加条件。** 例如若在同一指定历史上，某个 \(0\le\alpha<1/8\) 有
\[
    z_j=j(\log j)^\alpha y_{\mathbf n_j}(s_j),\qquad
    \lim_{\rho\downarrow0}\limsup_{J\to\infty}
              \sup_{J\le j\le (1+\rho)J}|z_j-z_J|=0 ,
\]
则 U82 蕴含 \(z_j\to0\)。若某子列 \(|z_J|\ge c>0\)，取充分小固定 \(\rho\)，整段同号并远离零，故 U82 左端至少 \(c'(\log J)^{-\alpha}\)，矛盾。存在极限的版本也同样排除非零极限。本文没有证明这个连续性条件。无条件时 U82 允许不同加细层的正负抵消，仍不能逐层去掉绝对值中的例外。


## 18　把双向体积公式延至 F 的后续图

再回到 [F10–14 与 F90–95](../physical-force146/README.md) 的开盒星号，及 [H8–16](../physical-heat144/README.md) 的同一组阵。取 \(p=3M-\dim P,\ l'=\dim T_2\)，\(P_-\) 表中心点谱的低列基。这里 \(K_1\) 是直接由 \(B_*W_*T_1\) 取得的正平方根，与 U50 的均值规变不同。记 \(J=J_0\) 或 H 的 \(J\)。在上述各级已有的 \(d u=o(1)\) 等条件下，
\[
 \boxed{\quad
    \log\frac{\det K_1}{w(a_*)}
       =\ell(\Delta_*)+(2p-l')\log\tau
              +O\!\left(q+J f_*^2+d\sqrt{MJ}\,f_*\right).
 \quad}                                                          \tag{U83}
\]
这里 \(f_*=\|F_*\|_2\)。特别允许 \(u^2\|F_*\|_\infty\) 大，也不需要 F14 后初始证明所用的 \(\|X\|\|Y\|=o(1)\)。估计直接双向，不只给 F13 的下端。证明以下省星号，\(W\) 指边指数导数。

### 18.1　先补足低根

记
\[
 \mathcal K=[B;P^*D^*],\quad L_0=\mathcal K^*\mathcal K,\quad
 \widehat L=\max(L_0,\tau^2 I),\quad C=P^*\Delta P,\quad
                  \mathcal J=[W T_1,DP].
\]
取 \(R_0^*R_0=\widehat L-L_0\)，只用非零谱行。因 \(\|DP_-\|\le2\tau+Cd\)，有
\[
 0\preceq G-L_0=DP_-P_-^*D^*\preceq C'\tau^2 I,\quad
 \operatorname{rank}(G-L_0)\le p .
\]
由 F10–11、U52 的交错论证，\(\operatorname{rank}R_0=O(q),\ \|R_0\|\le\tau\)，且
\[
   \ell(L_0)=\ell(G)+O(q),\quad \widehat L\asymp G+\tau^2I,\qquad
                       \operatorname{Tr}\widehat L^{-1}\le C' M .
\]
\([WT_1,DP(P^*\Delta_0 P)^{-1/2}]\) 距正交列 \([T_1,H]\) 为 \(O(du)\)，故 \(\operatorname{im}\mathcal J\) 的正交补与 \(T_2\) 的投影差为 \(o(1)\)。在 \(T_2\) 上 \(L_0\) 的压缩至多 \(C'\tau^2 I\)，故同样适用于 \(\widehat L\)。对 \(\widehat L\) 本身用 U52 的逆余子式论证，此时无条件有压缩下端。补列体积与点阵按第 11.2 节处理，得到
\[
 \begin{split}
  \log\operatorname{vol}([\mathcal K;R_0]\mathcal J)
      &=\log w+\tfrac12\ell(G)-l'\log\tau+O(q),\\
  \log\det C &=\ell(\Delta)-2p\log\tau+O(q).
 \end{split}                                                       \tag{U84}
\]
这里无需先给 \(\mathcal K\) 在 \(\operatorname{im}\mathcal J\) 上的最小奇异值。

### 18.2　归一后保留两份非对角块

令
\[
 \begin{split}
 P_1&=\mathcal J\,\operatorname{diag}(K_1^{-1},C^{-1}),\\
 \mathcal N&=[\mathcal K;R_0] P_1
     =\begin{pmatrix}U&X\\Y&I\\R_1&R_2\end{pmatrix},\\
 U&=BWT_1 K_1^{-1},\quad X=BDP C^{-1},\quad
 Y=P^*D^*WT_1 K_1^{-1}.
 \end{split}
\]
\(U\) 等距，\(\|P_1\|\le C' u\)，因为 \(\|DPC^{-1}\|=\|C^{-1}\|^{1/2}\)。U54–55 及 F12、F14 给
\[
 \|X\|_{\rm HS}\le C'\sqrt J f_*,\qquad
 \|Y\|\le C'du,\quad \|Y\|_{\rm HS}\le C'd\sqrt M,\qquad
 \|[R_1,R_2]\|_{\rm HS}^2\le C' q .
\]
上端先做列剪切，从第一组扣去第二组乘 \(Y\)，上块变 \(U-XY\)，下块变 \(R_1-R_2Y\)。新阵记 \(\mathcal N'\)。对 Gram 特征值用 \(\log t\le t-1\)，令 \(n_0\) 为总列数，得
\[
     \log\operatorname{vol}\mathcal N
        \le(\|\mathcal N'\|_{\rm HS}^2-n_0)/2
        \le C'\left(q+\|X\|_{\rm HS}^2
                            +\|X\|_{\rm HS}\|Y\|_{\rm HS}\right).
\]
其中 \(|\operatorname{Tr}(U^*XY)|\le\|X\|_{\rm HS}\|Y\|_{\rm HS}\)，平方项用 \(\|XY\|_{\rm HS}\le\|X\|_{\rm HS}\|Y\|\)。无需在 \(U-tXY\) 上逐 \(t\) 求逆。

### 18.3　反向用左乘矩阵

要从 \(\mathcal N z\) 恢复 \(Y z_1\)，其中 \(z=(z_1,z_2)\)。存在有界阵 \(D_1\) 使
\[
            D_1 P_1 z=Y z_1,\qquad \|D_1\|\le C'd .
\]
事实上 \(\|K_1^{-1}z_1\|\le C'\|P_1 z\|\)，由 U84 前两组列的统一夹角。又
\(Y z_1=P^*(D^* W-D_0^*)T_1 K_1^{-1}z_1\)，括号范数至多 \(C'd\)。在 \(\operatorname{im}P_1\) 上这样定义，再在正交补上取零。令
\[
        L_3=D_1 P_1\mathcal N^+ ,
\]
其中 \(+\) 表左 Moore–Penrose 逆。则 \(L_3\mathcal N=[Y,0]\)，而且
\[
 \begin{split}
 (P_1\mathcal N^+)(P_1\mathcal N^+)^*
       &=P_1(P_1^*\widehat L P_1)^{-1}P_1^*\preceq\widehat L^{-1},\\
            \|L_3\|&\le C'du,\qquad \|L_3\|_{\rm HS}\le C'd\sqrt M .
 \end{split}
\]
上式的矩阵序由两端乘 \(\widehat L^{1/2}\) 后成为正交投影得到。现在取
\[
       \mathcal M=
          \begin{pmatrix}U^*&-U^*X&0\\0&I&0\end{pmatrix}
                   +\begin{pmatrix}U^*X L_3\\0\end{pmatrix}.
\]
有 \(\mathcal M\mathcal N=\left(\begin{smallmatrix}I&0\\Y&I\end{smallmatrix}\right)\)，故
\(1\le\operatorname{vol}(\mathcal M^*)\operatorname{vol}(\mathcal N)\)。
这可将 \(\mathcal N\) 的列和 \(\mathcal M^*\) 的列各自正交化后，对两份等距阵的内积矩阵取行列式证明。将第二组行左乘 \(U^*X\) 加回第一组行，去掉 \(-U^*X\)，体积不变。此时基准行正交，剩余是 \(U^*X L_3\)。同样用 \(\log t\le t-1\) 得
\[
     -\log\operatorname{vol}(\mathcal N)
       \le\log\operatorname{vol}(\mathcal M^*)
       \le C'\left(\|X\|_{\rm HS}\|L_3\|_{\rm HS}
                            +\|X\|_{\rm HS}^2\|L_3\|^2\right).
\]
至此上下端都只需 \(O(q+Jf_*^2+d\sqrt{MJ}f_*)\)。代 U84 并用 U56，即为 U83。对 \(I-U^*XY\) 本身没有作可逆性假设。

在 F 的参数内 \(M d^2 J/\beta=O(q)\)，因为 \(J v(u)\le C u^4(1+\log\beta)\)。后续图有 \(d\le C b^{42}/\sqrt\beta,\ u\le C\beta^{5/12}\)，初始图用 \(d=ub^{14}/\sqrt\beta,\ u\le C\beta^{1/4}\)，故 \(d^2 J v(u)/\beta\) 在两种情形分别至多 \(C b^{84}\beta^{-1/3}(1+\log\beta)\) 与 \(C b^{28}\beta^{-1/2}(1+\log\beta)\)。因此任意固定 \(\epsilon_0>0\) 下，U83 的误差还可写成
\[
                         C_{\epsilon_0} q+\epsilon_0\beta f_*^2 .
\]
这只把两份行列式的低根幂次算清，轨道体积、低坐标积分和覆盖数仍有各自的费用。U83 本身没有提高 F 的热圆长度上限。


## 19　核查、反测和适用边界

### 19.1　第 146 轮的关键步骤

以下逐项以 [F 原稿](../physical-force146/README.md) 的对象核算。独立复跑其 [有限检查](../physical-force146/check.py) 通过 13865 项。脚本结果只说明相应有限项，解析层面的判断如下。

* **F8、F16。** 一维懒核的一差可先把每步均匀指派给一个轴，再在该轴以 \(1/4,1/2,1/4\) 取负步、停留、正步。这样给定各轴指派次数后确有平移二项核。若只数实际非零步，就会有奇偶空格。\(u\) 层真壁的端点平方由沿法向逐点望远镜再平均给出，代入时取被搬运向量的模。异向平行边在自由端正好有这条法向点列，本向在开端取边列，固定宽度的少量端点可内移起点。F10 的逐帽比较同时给定这些差分的平方和上端。提升格上每一份真壁也重复，除以重复次数后没有 \(u/T\) 损失。主项的壁价 \(Cd\|v\|E_v\) 只用 \(du=o(1)\)。
* **F40。** \(m=2\lfloor R/(2D)\rfloor\) 至少二且偶，\(mD\le R\)。\(A\) 只需自伴，\(\operatorname{Tr}|A|^m=\operatorname{Tr}A^m\)。余谱幂 \((R-D)m/(m-1)\ge R\) 给因子 \(Z_R[0]^{(R-D)/R}\)，与分母相除恰余 \(Z_R[0]^{-D/R}\)。非整除不产生第二份试验圆。
* **F51、F79。** \(j(R)=H_1 j(0)H_2^{-1}\) 中右乘逆不可交换，故 \(j(R)g_2(R)=H_1j(0)g_2(0)\)。同记录时局部变换可写为 \(g_1^{-1}g_2\)，首末误差直接由 \(H_1^{-1}H_2-I\) 得到。时间规后 \(e^{R A_x}H_x=H_*\)，从而最后一步为 \(e^{-A_x}H_*\)。在后续尺度穿过 \(R\) 时，时间棋盘只在 \(D\le R/2\) 用，此时两份色散压强差 \(O(R^{-4})\) 乘 \(D^4\) 有界。只作空间反射后两者用同一 \(H_R(0)/R\)。没有将两个不同时间圆上的场对齐。
* **F58–61。** 线性 Wick 分量确系 \(4A^\circ g\)。三次分量二次矩至多 \(4\cdot3!\operatorname{Tr}[(A^\circ)^2]\)，线性分量另有 \(16\operatorname{Tr}[(A^\circ)^2]\)。三只中心二次式只能形成三角，故系数为八。\(g\mapsto-g\) 保留 \(B(g)\) 而反转 \(B'(g)\)，奇次抵消先在整高斯律做，不能直接要求任一截域有同一对称性。F61 比较的是 \(\Delta=Y-g'\)，线性项仍在 \(g\) 处，平方差留下 \(2\epsilon\|z\|\|\Delta\|\)。
* **F63–66。** 从 \(GD=D\Delta+B_0^*B_0D\) 得 F64，非平坦方格的末项一般非零。\(D^*e_i\) 是两端点差，低根梯度行界给在 \(\lambda\le\sigma^2\) 上投影二范 \(O(\sigma^3\log\beta)\)，乘两份逆和一次左差后为 \(O(\log\beta)\)。其余二进段相加只多一个对数。F66 的行列绝对和需要的是换完后的 \(C_m\) 的整行二范，必须先换协方差再拿迹范数配对。
* **F75–77。** 质量差每档只付 \(CM\sigma^2\)，在 \(w\le\sigma\) 用 \(w^2+w/R\le2\sigma^2\)。两端用同一张量时三根为正阵的收缩非负，先整盒作比较，再按第一位置分组。低低段用最大频率的单位阵使两端相邻，若最大频率 \(t>\sigma\)，另两者仍至多 \(\sigma\)，故 \(t^{-2}\) 足够。该论证不允许提前把一个张量换成局部截取，也无需共同本征基。F77 中无质量的中间一根才会出现 \(J_0^{1/4}\)。
* **F90–94。** U53–55 是 F90 的直接点阵证明。中心二次式 \(\sum \lambda_i(g_i^2-1)\) 的四次矩为 \(12(\sum\lambda_i^2)^2+48\sum\lambda_i^4\)，用 \(\sum\lambda_i^4\le(\sum\lambda_i^2)^2\) 得 F92 的 15。F93 把 \(P_{\rm lo}\) 放在全差 \(W\) 左侧才可用 \(2/\sigma^2\) 乘低秩，单独低段的范数可能任意大。F94 的两个次序都是逆差恒等式，给列二范时用最右侧是 \(Z_0\) 的次序。U83 另给双向体积比较。
* **F112–116。** 四轴各自固定横截面，改一次长度再取下一次谱，上端还可加强为 U80。热力学导数只在可微点由局部一致收敛夹逼，非可微点另取单侧。F114 的超水平集必须取严格不等号才可直接用 Fatou。回裸变量要付整段长度 \(\beta\)，F115 的 \(1/8\) 正是 \(9/8-1\)。共同平移的可数并只在给定重叠上端下成立。U77–82 给的是另一类整数求积。

这些复核未发现需要撤回 F 所列范围的步骤。U1、U38–44 及 U58–76 中不引用 U31 的分部和原样本上端，不以 F79、F87 的两阶校准为前提。U2–4、U31、U36、U62 的积分式、U77–82、U91 和 U93–96 涉及压强值时仍依赖前稿相应定理。

### 19.2　对 U73 所用价格的独立有限核算

[SECOND §§1–5](../../2026-12-14/physical-holonomy108/SECOND.md) 以中心边作第零轴。脚本按每个不同轴的有符号横步对生成 12 只立方，第一圈 48 张互不重复，另有中心六张。对第一圈沿该立方垂直本面的轴再向外走一格，余下五面按端盖、侧面分为 \(A,B\)。端盖组有 72 张用一次、12 张用四次，侧面组有 96 张用一次、6 张用四次。在每个邻点用剩余两横轴及第零轴再作立方，除去两张已有电面，\(D\) 组有 48 张用一次、24 张用两次。三组不交。尤须区分第二圈里立方路径的次数和几何原面的张数。

为核对 (32)，在本段令 \(S_0=\sin(\pi/8),C_0=\cos(\pi/8),d=1-C_0\)。按该页 (30)–(31)，置
\[
 b_0=3/2-3S_0,\quad
 K_0=4S_0/3-1/(6C_0),\qquad h=K_0/(8K_0+1),\quad f=5K_0/(192K_0-20).
\]
代入两份平方配方后，常数、负 \(r^2\) 的系数、对向量 \(L\) 的正系数分别为
\[
 \begin{split}
  6+64d+24hS_0^2-96fd^2&>11.169,\\
  2S_0/3+S_0^2/b_0+hS_0^2/2+f(2S_0^2-8d S_0)&<0.681,\\
  2S_0/3-hS_0^2-f(4S_0^2+16d S_0)&>0.20.
 \end{split}
\]
先用 \(4C_0^2-2=2-4S_0^2=\sqrt2\) 的有理夹逼，再用 \(h\) 的单调增和 \(f\) 的单调减，三个严格方向均留有余量。\(L\ge0\)，所以 U73 可取 \(\chi=11,\ u_0=1/10\)。这里在原几何下复算第二圈与数字，(28)–(31) 的有向四元数路径不等式仍按该页的解析证明。

### 19.3　为何单个指定裸参数仍会留下问题

以下构造一族正转移反测。保留长度递减、四轴对称、真空单根和低温长盒压强的误差量级。每一 \(\beta\) 独立构造，只讨论格长为固定块长倍数的盒。没有 Wilson 局部性，也没有为短圆加入 F2 的完整格色散。

令 \(B=\lceil\beta^{9/8}\rceil,\ N=B\lceil e^\beta/B\rceil,\ a=\beta^{-5/4},\ h=\beta^{-1/4}\)，取 \(x=s/\beta\in[1/2,3]\)。令
\[
 x_c=3/2-1/(N B a),\quad
 u=\sqrt{(x-x_c)^2+N^{-4}},\qquad v=\sqrt{u^2+h^2}.
\]
各 \(n_i\) 是 \(B\) 的倍数且 \(\ge2\lceil(2\beta)^3\rceil\)。定义
\[
 \begin{split}
 P_{\rm th}(x)&=p_*(\beta x)+4a(u-v),\\
 P_{\mathbf n}(x)&=P_{\rm th}(x)+
       \sum_{i=0}^3\frac{\log(1+\exp(-n_i B a u))}{B n_i}.
 \end{split}                                                       \tag{U85}
\]
沿任一轴 \(i\) 取其余三向体积 \(V_i\)，用 \(V_i/B\) 份独立二阶阵作张量积。二阶阵在常向量和反向量上根为 \(1,\exp(-B a u)\)，故所有条目严格正。整步再乘
\(\exp(V_i[P_{\mathbf n}-\log(1+\exp(-n_i B a u))/(B n_i)])\)，此数只依横截面和 \(x\)。\(n_i\) 次幂取迹的每点对数恰为 U85。同一组压强在每一方向都能如此实现，未构造一份共同的四维局部测度。

每个方向的压强增量介于零和 \(\log2/(B n_i)\)，对 \(1/n_i\) 的导数为相应二元熵除以 \(B\)，故也有 U80。原余项 \(4a(u-v)=O(\beta^{-3/2})\)，斜率 \(O(\beta^{-5/4})\)。对 \(t\ge0\) 函数
\(at+(B n_i)^{-1}\log(1+\exp(-n_i B a t))\)
递增且凸，代入 \(t=u\) 仍凸。而 \(v''\le1/h\)，所以 \(P_{\mathbf n}-p_*(\beta x)\) 的二阶导下端为 \(-4/\beta\)，也符合 U27。所有压强实解析。然而在预先指定的 \(x=3/2\)，四个 \(n_i=N\) 时
\[
    |P_{\mathbf n}'-P_{\rm th}'|
           =4a\, u'/(1+\exp(N B a u))\ \sim\ 4a/(1+\exp 1).
\]
乘 \(\sqrt N\) 后反而发散。这排除了只从上述实变量界和各向正谱得到处处长圆平方根率的推理。模型可把尖峰放在段内任一指定点，但没有证明同一个 Wilson 历史上会出现这种峰。

### 19.4　原物理历史和三个对照

保留 [F 第 16.3 节](../physical-force146/README.md) 和 [四室第 1 节](../physical-channel146/README.md) 的原先后限。先定有限物理前缀、相、几何和需保留的读数，按原提取选足够晚的外盒，再在对应盒上取相容的充分细原格，最后才送层。若用共同真空或四体积减法，各时长均用同一份。\(k\) 格步为一个物理单位，\(s\asymp\log k\)。U3 覆盖的物理热宽仍趋零。U78、U82 对给定调参网格有额外明列的间距或逼近条件，不能由裸斜率一个首项补出。它们的求和始终在固定物理形状的整数逼近上，不在同一原格上无限送层。

| 读法 | 三色 Maxwell | 四维共形对照 | 固定 \(Z_c\) 三维 Ising 型解禁闭 |
|---|---|---|---|
| 比热与六面期望 U1–4、U77–82 | 方盒 \(x=Y\) 上纵向动量 \(p=(2\pi/x,0,0)\) 的横极化量子 \(YE=2\pi\)。固定 \(Y\) 再伸长 \(x\) 时同一支 \(YE\to0\)。三色两极化给热系数 \(\pi^2/15\)，不能据此区别第二个极限。 | Banks–Zaks 和热边界 \(\mathcal N=4\) 均要另加各自物质作用及边界。即便出现相同的四次热幂，U3 的短轴及 U82 的有符号求和都不排除同比放大的共形热表。 | 要在 \(R/k\to Z_c>0\) 研究中心相关。U3 的 \(R/k\to0\)，U78 的平方和与 U82 的带符号整段界都没有给出临界点的单层导数、指数或解析延拓。 |
| 条件波动与读边 U38–44、U58–76 | 方盒的非零能级和固定横宽后纵向量子的趋零都可与局部高频噪声共存。紧 \(U(1)\) 的 Haar 维数和点规方向也不同，U73 的三球密度和 312 面价格不可照搬。 | 两类真实权重的分部、条件独立、中心卷积及局部合力分布要重新证明。由原场六面样本的峰高不能推算其物质场热谱。 | 读边结论即使在此宽度也只估计一份六面和的条件峰高。Ising 型中心标签和两端条件信息需要各自的观测，不由该峰高给出。 |

U45–57、U83–84 属于指定局部图的体积计算，U85 是有限正转移反测，均不改变这些物理判断。特别尚缺指定原历史的逐层 \(l^4\) 期望差控制、原相的低温慢谱上端、\(X_nJ_n=O(1)\)、\(b_n\to0\) 或对应单尺度 32。没有据此证明质量隙，也没有判定无隙。


## 20　去掉坏概率，并直接估计报告需要的信息

下面仍在原 Wilson 律上，\(N_i\ge s^2,\ R\ge2\)。报告的信息量都用自然对数。讨论的是预测一份六面样本，保留原始条件读数，不将 \(S\) 的数值等同于中心号。

### 20.1　全条件密度

U43、U58、U69、U70 的末尾坏概率可以**全部删除**。U61 和 U69 可取完整条件概率密度，误差仍为相同量级。这里不需要 U73 的八格限制和指定裸斜率。

取第 13.2 节沿一个固定空间方向的独立候选类 \(\mathcal B\)。对其中的任一根 \(e\)，用垂直于它的另两空间轴的四个有符号方向，给出四条旁路。把相应的四根平行边留活，其余边全固定。四根不共面，时间短到两格也成立。每根条件 Haar 密度峰高至多 \(1/c(s r)\le C(1+s)^{3/2}\)，\(r\) 是该根自己的合力模且 \(r\le6\)。这四个变量到四条旁路各自为保 Haar 的左右乘。另两条时间旁路已固定，因此 U73 的四只卷积证明直接给
\[
                \mathbb P(r_e\le u)\le C(1+s)^6 u^4
                                    \qquad(u>0).                   \tag{U86}
\]
此处的四根仅用来对原概率作估计，无需是未读边。

在 \(q_0\le n/100\) 的终端记录上，补齐候选以外的边，尚有至少 \(n/7-q_0\) 根候选未读。取其中从小到大的中位 \(r_*\)，由计数和 U86 得
\(\mathbb P(r_*\le u)\le C(1+s)^6u^4\)。
令 \(D_*=\min(1,sr_*)^{-1}\)，则 \(E D_*^2\le C(1+s)^2\)，直接在 \(v\ge1\) 积 \(2v\min(1,C(1+s)^2/v^4)\) 即可。U74 的 Fourier 上端表明，在上述补齐后，\(W'\) 密度峰高至多 \(C D_*\)，已计入 \(\sqrt n\) 缩放。对原来舍去的事件 \(\mathcal E\)，即 \(\mathcal B\) 中过半 \(r_e<3\)，其全部密度贡献在对记录取平均的上确界范数中至多
\[
          C E[1_{\mathcal E} D_*]
             \le C(1+s)\mathbb P(\mathcal E)^{1/2}
             \le C'e^{-c'sn}.
\]
它可以并入 U69 的密度误差，因为 \(T\le\sqrt n\)。U43 及 U61 则并入各自的多项式误差。所有区间估计现在都是窗长乘密度上端，包括任意快缩小的窗。对终端读数本身没有逐份一致的条件密度常数。

特别在 \(n m^2\to\infty,\ \zeta+q_0/n\to0\) 下，对任意给定读数后指定的可测集合 \(I'\)（在 \(W'\) 尺度，Lebesgue 长度至多 \(t\)），有
\[
         \mathbb P(W'\in I')
              \le\int_{-t/2}^{t/2}\nu_0(z)\,dz +o(1)\,t .          \tag{U87}
\]
每一移位高斯的质量由同长度中心段上控，把密度按高度层积分即可。再混合、取期望，U69 给 U87。若 \(I'\) 是任意给定外边后选择的近似中心窗口，窗口仍只需付其自身长度。

### 20.2　条件微分熵的下端

在 U87 的条件下有
\[
 \boxed{\qquad
       h(W'\mid\mathscr T)\ge \tfrac12\log(2\pi{\rm e}\,9/2)-o(1).
 \qquad}                                                          \tag{U88}
\]
其中 \(h(W'\mid\mathscr T)=-E\int f_{\mathscr T}\log f_{\mathscr T}\)，已取完整密度。写 \(f=f_{\mathscr T},\ g=E[\nu_0(\cdot-V')\mid\mathscr T]\)，\(d=\|f-g\|_\infty\)。U69、U86 给 \(Ed=o(1)\)。任取固定 \(0<\gamma\le1\)，有
\[
 \int f^{1+\gamma}
   \le\int f g^\gamma+d^\gamma
   \le\int g^{1+\gamma}+2d^\gamma
   \le\int \nu_0^{1+\gamma}+2d^\gamma .
\]
第一步用 \(f^\gamma\le g^\gamma+d^\gamma\)。第二步用
\((f-g)_+\le d^\gamma f^{1-\gamma}\) 和 Hölder，末步对混合用 Jensen。固定有限格时变量有界，条件密度上确界有一阶矩，熵可积。于是
\[
        h(W'\mid\mathscr T)
        \ge -\gamma^{-1}\log\left(\int \nu_0^{1+\gamma}
                                          +2(Ed)^\gamma\right).
\]
先沿给定条件使 \(Ed\to0\)，再令 \(\gamma\downarrow0\)，得到 U88。没有要求 \(V'\) 先紧，也没有从密度接近直接假设熵连续。

### 20.3　原六面样本的报告代价

设先按第 15 节读完边，**再**得到任一报告 \(C\)，允许报告看到全场并使用额外随机性。若用记录加报告预测 \(S_D/n\) 的均方根误差不超过 \(\Delta>0\)，则
\[
      I(S_D:C\mid\mathscr T)
          \ge \log\!\left(\frac{3}{\sqrt2\,s\sqrt n\,\Delta}\right)-o(1).
                                                                    \tag{U89}
\]
右端为负时另取零。事实上平移中心由记录决定，\(W'\) 尺度的均方误差至多 \(d_0^2=s^2 n\Delta^2\)。在每份记录和报告下比较到以预测为均值、方差 \(d_0^2\) 的高斯核，非负相对熵给 \(h(W'\mid\mathscr T,C)\le\frac12\log(2\pi{\rm e} d_0^2)\)。若条件律无密度，原 \(W'\) 给记录的律有密度，正质量上的奇异部分已使信息为无穷。有限信息时也可直接在对数密度比中插入上述高斯核，避免另假设条件熵有限。用 U88 即得 U89。

对固定正物理四体积，\(n\asymp k^4,\ s\asymp\log k,\ \Delta=C_1/k^4\) 且 \(q_0=o(n)\)，U89 的下端为
\[
                      2\log k-\log\log k-O(1)                     \tag{U90}
\]
个自然对数单位。在整盒就是六面平均。内缩版本按 U70 的差分作已知平移也成立。报告若为有限字母，熵和字母数的对数都有同一下端。允许误差以固定正常数概率达标而不要求均方根时，U87 的峰高仍给字母数至少 \(c k^2/\log k\)。后一条甚至允许先读字母后依字母自适应查边。逐个预设字母，固定对应的后续策略，在原律中不条件于真字母直接用 U70，再对所有字母取并。这个并集证明不能用于把 U89 的条件互信息下端原样搬到先给报告的次序。

### 20.4　按原裸参数段平均时的熵收敛

整盒 \(D_1\) 时，设 \(q_0=o(M)\) 一致于 \(s\in[\beta,2\beta]\)。任意此类读法都有
\[
 \boxed{\quad \int_1^2
     D_{\rm KL}\!\left(P_{\beta x}^{W_S,\mathscr T}
                 \,\middle\|\,\nu_0\otimes P_{\beta x}^{\mathscr T}\right)dx
                                   \longrightarrow0 .
 \quad}                                                          \tag{U91}
\]
固定格数取 U31 的格点范围，读法随 \(x\) 改变时取可测版本。这里 \(\nu_0\) 同时表示相应概率律。U91 左端也上控 \(I(W_S:\mathscr T)\) 的同一积分。事实上，减去记录可测的条件均值不改变条件熵，所以 \(h(W_S\mid\mathscr T)=h(W'\mid\mathscr T)\)。在每个 \(s\) 有上端
\[
 D_{\rm KL}\!\left(P_s^{W_S,\mathscr T}
                 \,\middle\|\,\nu_0\otimes P_s^{\mathscr T}\right)
        \le \big(s^2p_R''(s)-9/2\big)/9+o(1).
\]
用 \(-\log\nu_0(z)=\log(3\sqrt\pi)+z^2/9\) 及 U88 即得，积分后用 U31。左边减去 \(D_{\rm KL}(P_s^{W_S}\|\nu_0)\) 正是所列互信息。

矩形室若满足 U62、U69 的条件且 \(\theta_D\to0,\ n m^2\to\infty,\ \zeta+q_0/n\to0\)，可将 U91 的 \(W_S\) 改为 \(W_D\)。对 \(X\) 在原内边上的投影用 U59 和 U18 得 \(E Z_D^2=9/2+o(1)\)，再由 U62 和 Cauchy 得 \(\int_1^2 E W_D^2\,dx=9/2+o(1)\)。按同一证明即可。\(W_D\) 在读内边**以前**已扣除外部条件均值。这没有给出未扣中心的 \(I(S_D:\mathscr O)\) 趋零。

在这些平均条件下 U89 的信息常数也可达到。取 \(v_s=E (W')^2\)，由 U88 和高斯最大熵有 \(v_s\ge9/2-o(1)\)，由条件方差缩短和上一段得 \(\int_1^2|v_{\beta x}-9/2|\,dx=o(1)\)。若 \(d_0^2<v_s\)，报告
\[
       C=\lambda W'+\sqrt{\lambda}\, d_0 N,\quad
       \lambda=1-d_0^2/v_s,\quad N\sim N(0,1)
\]
其中 \(N\) 是新独立随机数。用 \(C\) 直接预测 \(W'\)，均方误差恰为 \(d_0^2\)。由方差及高斯最大熵，信息至多 \(\frac12\log(v_s/d_0^2)\)。若 \(d_0^2\ge v_s\) 只报零。与 U89 的正部之差在该裸参数段的积分趋零，允许 \(\Delta\) 随格变小。这里比较的是可随机化实值报告的互信息，不是一次有限字母编码长度。

U86–90 是指定历史上逐个充分细格的结论。U91 和上端的平均达到仍要固定格数再积分。它们适用第 19.4 节的**条件波动**一行。方盒 \(x=Y\) 的 Maxwell 非零模 \(YE=2\pi\) 与固定 \(Y\)、\(x\to\infty\) 的 \(YE\to0\) 均未被这类局部信息下端区分。Banks–Zaks 及带热边界的 \(\mathcal N=4\) 仍缺本节所用的原群条件密度控制。固定 \(R/k\to Z_c>0\) 的 Ising 型中心号亦不是 U89 的六面样本报告，U91 不推出其互信息趋零。


## 21　指定历史上的局部比热上端与高斯极限

U91 对整盒还用到裸参数平均。本节给一个**逐个裸参数**的版本，允许室在整只物理盒中的任意位置。关键是对每个四维单位格胞分别改变耦合，再用原转移比较到空间与时间都均匀的系数。全程无源。

### 21.1　任意格胞系数的精确压强比较

格胞 \(c\) 按起点标记。记
\[
      S_c^\square=\frac14\sum_{p\ {\rm 是}\ c\ {\rm 的二维面}}
                                  (1-\operatorname{Re}U_p).
\]
每胞含 24 张面，每面由四胞共享。于是 \(\sum_c S_c^\square=S,\ E S_c^\square=A_R\)，每个方向对各有一张面的总权。包括两格时间在内，各边与面都按实际起点区分。对每胞给任意非负实数 \(s_c\)，则
\[
 \boxed{\quad
        \log\int\exp(-\textstyle\sum_c s_c S_c^\square)\,dU
                              \le \sum_c p_R(s_c).
 \quad}                                                          \tag{U92}
\]
右边每一只均匀压强都用原盒全部周期。这次允许同时升、降系数，无需任何整除或奇偶条件。

沿一根轴转移，按该轴把格胞分成 \(N\) 层，每层跨相邻两张点片。第 \(j\) 层格胞对每张电面给出的系数恰含全部四个相邻胞，所跨的两片上每张磁面各有两个相邻胞属于这层。故该层权给一个左右对称转移 \(T_j\)。其电步为各边的中心卷积带 Gauss 投影，系数非负，仍为正算子。两端磁面权各为将本层系数沿法向重复时的半权，片上可有任意横向变化。因此 \(T_j\) 自伴非负，合并各步磁半权后正好是左端原积分。用指数全为 \(N\) 的 Schatten Hölder，
\[
     \operatorname{Tr}(T_1\cdots T_N)
                     \le \prod_{j=1}^N(\operatorname{Tr}T_j^N)^{1/N}.
\]
每个幂迹是第 \(j\) 层格胞系数沿本轴重复所得的原积分。再作另外三轴，最后每个原胞出现一份均匀系数的配分，取 \(1/M\) 次方，证毕。这里先分配每张面的四份权，若只按面起点给全部权，跨层时两端的磁权就未必相同。

### 21.2　稀疏权重的协方差算子

取 U2 的大空间条件，令
\[
              e_R=C_\delta\beta^\delta
                            (\beta^{-1}R^{-2}+\beta^{-3/2}).
\]
对任一支持在至多 \(n\) 个胞上的确定实向量 \(w\)，只要 \(n e_R\le c\) 且 \(c>0\) 为充分小绝对常数，就有
\[
 \boxed{\quad
  \operatorname{Var}_s\left(s\sum_c w_c S_c^\square\right)
       \le \left(\frac92+C(s^{-1}+\sqrt{n e_R})\right)\sum_c w_c^2 .
 \quad}                                                          \tag{U93}
\]
胞可以彼此相隔任意距离，权重可带符号。权重须先定，不能按读出的场选权。此处 \(0<\delta<1/4\) 可任意固定，\(C_\delta\) 取足以给出 U28 的常数。

只证 \(\sum w_c^2=1\) 的情形。给 \(0<t\le1/4\)，按 U92 分别取 \(s_c=s(1\pm tw_c)\)，都在扩区内。用原变量及独立同分布拷贝的差，双侧指数矩之积至少为 \(1+t^2\operatorname{Var}(s\sum w_c S_c^\square)\)，因差为对称变量。其对数至多
\[
 \begin{split}
 \sum_{w_c\ne0}
       \big[p_R(s(1+tw_c))+p_R(s(1-tw_c))-2p_R(s)\big]
  &\le \sum_{w_c\ne0}\left[-\tfrac92\log(1-t^2w_c^2)
                                  +C t^2 w_c^2/s+4e_R\right]\\
  &\le \tfrac92 t^2+C(t^4+t^2/s+n e_R).
 \end{split}
\]
第一步扣去共同的色散项，用 F79、F87 全时长值界。\(c_{\rm vac}/s\) 的对称差按绝对值估计。取 \(t=(n e_R)^{1/4}\)，对指数作二阶上端、再除以 \(t^2\) 得 U93。全程没有对值误差求导。特别 U93 给任一确定的 \(n\) 胞主子阵的最大协方差根上端，常数不依赖该子阵在全格的位置和直径。

### 21.3　接近一整组胞的条件方差

仍取 U93 的 \(n e_R\le c\) 条件。取确定胞集 \(D\)，\(n=|D|\)，仍把其起点作为顶点集，\(\zeta=|\partial D|/n\)。令 \(D^\circ\) 为删去距补集图距离不超过四的起点后的集合。取 \(\zeta\) 充分小，\(n^\circ=|D^\circ|\ge n-C|\partial D|\ge n/2\)，其相对边界大小仍为 \(O(\zeta)\)。置
\[
       S^\square_D=\sum_{c\in D} S_c^\square,\qquad
             W^\square=s(S_D^\square-n A_R)/\sqrt n .
\]
读出所有起点不在 \(D^\circ\) 的正边，可另自适应读 \(q_0\le n^\circ/100\) 根内边。记 \(\mathscr T\) 为终端读数，\(Z', W', V'\) 均按第 15.2 节在 \(D^\circ\) 上定义，取 \(a_0=\sqrt{n^\circ/n}\)。所有涉及内边的面由 \(D\) 中四个胞完整计入。故 \(S_D^\square\) 与第 13 节内室面和的差已在外部给出，
\[
         W^\square-E[W^\square\mid\mathscr T]=a_0 W'.
\]
**\(W^\square\) 本身只扣整盒常数 \(n A_R\)。** 由 U59、U68 的分部及 U93，得
\[
 \begin{split}
  \big|\operatorname{Var}W^\square-9/2\big|
   +E|W^\square-a_0 Z'|^2
   +E\big|E[W^\square\mid\mathscr T]\big|^2
   +E|V'|^2
       &\le C\gamma_D,\\
 \gamma_D&=\lambda_s(R)+\zeta+\sqrt{q_0/n}
                               +n^{-1/2}+\sqrt{n e_R}.
 \end{split}                                                       \tag{U94}
\]
具体地，\(E W^\square Z'=a_0(9/2+O(\eta_D)),\ E(Z')^2=9/2+O(\eta_D)\)，用 U59 的未读版本，\(\eta_D\) 改为内缩后的同阶量。于是
\[
          E|W^\square-a_0 Z'|^2
                        =\operatorname{Var}W^\square-9/2+O(\eta_D).
\]
左边非负给比热下端，U93 给上端。左边也恰为
\(E|E[W^\square\mid\mathscr T]|^2+a_0^2E|V'|^2\)，由条件正交。证得 U94。这里不再使用 U62 的按裸耦合平均项。若关心以原点起算恰好六张面的原样本，U94 最后的 \(E|V'|^2\) 可直接用于其**已扣外部条件均值**的版本，因内缩后两种面和只差外部可测量。对未扣外部均值的六张起点面，尚未证明边层差在 \(\sqrt n/s\) 尺度可略。

### 21.4　指定裸参数上的局部信息极限

若沿一列相容格
\[
      \zeta+q_0/n\longrightarrow0,\quad
      n m^2\longrightarrow\infty,\qquad n e_R\longrightarrow0 ,
\]
则对上述全部策略同时有
\[
 \boxed{\quad
  D_{\rm KL}\left(P_s^{\,W^\square,\mathscr T}
                     \,\middle\|\,\nu_0\otimes P_s^{\mathscr T}\right)
                      \longrightarrow0,\qquad
       E\sup_z\left|f_{W^\square\mid\mathscr T}(z)-\nu_0(z)\right|
                      \longrightarrow0 .
 \quad}                                                          \tag{U95}
\]
第一式由 \(h(W^\square\mid\mathscr T)=h(W'\mid\mathscr T)+\log a_0\)，U88 及 U94 的无条件二阶矩。第二式先对 \(W'\) 用 U69、U86 的完整密度与
\(E\sup_z|E[\nu_0(z-V')\mid\mathscr T]-\nu_0(z)|\le C(E|V'|^2)^{1/2}\)。
再用 \(W^\square\) 的条件仿射式，U94 控制平移，\(a_0\to1\) 且 \(\sup_z|\nu_0(z)|+\sup_z|z\nu_0'(z)|<\infty\) 控制尺度变化。U95 也适用于用外部条件均值扣除的起点六面样本，在未读边记录之前扣中心时，用 U94 条件投影的缩短。未将给定某一指定外场的条件律都换成高斯。

在既定有限物理前缀的原格上，\(R\asymp k,\ s\asymp\log k\)。因此可令
\[
                  s\ll n\le s^{3/2-\epsilon},\qquad
                              0<\epsilon<1/2 ,
\]
取任意固定 \(0<\delta<\min(\epsilon,1/4)\)，下端只须 \(n\log s/s\to\infty\)。只要相对边界趋零，胞集可以分散在整个物理盒。U94、U95 在**每个充分细格**渐近成立，未取平移或裸参数平均。U89 的实值报告上端也可用第 20.4 节的方法对这样的室逐格达到相差 \(o(1)\) 的精度。两式控制的是上面这一级 \(n\)，不足以直接取 \(n\asymp k^4\)。U93 的 \(n e_R\) 项给出了精确障碍。

例如，在原物理盒的若干预置位置各取一个互相隔开的矩形胞集，各自满足 U95 条件。若个数固定，U95 的联合版本把这些 \(W^\square\) 与外部任意读数的联合律比较到独立高斯和外部真边缘，相对熵仍趋零。确实按任意顺序逐室使用条件相对熵链式公式，以前各室的面和及共同外部都是本室外边的函数，按数据处理上控即可。共同外部只给各室内边的补集，不包含任何一室内边。若要送室数，需先另控逐室误差总和。

这一项也遵循第 19.4 节的限序。三色 Maxwell 方盒 \(x=Y\) 的 \(YE=2\pi\) 与固定横宽 \(Y\) 伸长 \(x\) 的 \(YE=2\pi Y/x\to0\) 属于低能分支。U95 的局部格胞高斯化不能判别它们。四维 Banks–Zaks、热边界 \(\mathcal N=4\) 须重证带物质的逐层正算子比较，不能沿用 U92。固定 \(Z_c>0\) 的三维 Ising 型解禁闭即便与本节的短距离涨落并存也不矛盾，因本节仅控制小于物理四体积的格胞数，U95 没有给其中心标签的联合分布。


## 22　原两点关联沿长轴的差分

U93 对支持位置不作限制，尤其可以取连在一条直线上的胞。令
\[
 O_c=s(S_c^\square-A_R),\qquad C_\mu(r,z)=E_s O_0 O_{r\hat\mu+z},
\]
其中 \(z\) 是任意横向格移，\(N\) 是第 \(\mu\) 轴的真实周期。写 \(\Delta_r f(r)=f(r+1)-f(r)\)。在 U93 的同一裸参数、格长条件下，对任意固定整数 \(j\ge0\)、\(2j+4\le r\le N/2\)，有
\[
 \boxed{\quad
   |\Delta_r^j C_\mu(r,z)|
              \le C_j r^{-j}\left(r^{-1}+e_R\right).
 \quad}                                                          \tag{U96}
\]
这包括 \(j=0\) 的未差分两点函数。轴可任取，\(e_R\) 仍按原压强值的上端，未因换轴而把小空间当作大空间。

沿第 \(\mu\) 轴取原一步 \(T\)，在单步中插入 \(O_0\) 后为 \(A\)。胞的两端面等权，所以 \(A\) 自伴，横向移位得到 \(A_z\)。令 \(T\) 的正根为 \(\lambda_a\)，热迹 \(Z=\operatorname{Tr}T^N\)。在两插入之间至少各有一步时，核取迹给
\[
 C_\mu(r,z)
       = Z^{-1}\sum_{a,b} A_{ab}(A_z)_{ba}
                          \lambda_b^{r-1}\lambda_a^{N-r-1}.
\]
\(r=1\) 时取整本征基，包括零根，并按零次幂一计。核均为 Hilbert–Schmidt，逐项绝对收敛用 Cauchy 即可。\(z=0\) 时每项系数是绝对值平方，交换 \(a,b\) 后可见 \(C_\mu(r,0)\ge0\)，从 \(1\) 到半圈非增。零根只可能在端点添非负项。一般 \(z\) 用 Cauchy，因横向移位与 \(T\) 交换且两阵同谱权下的平方和相等，得 \(|C_\mu(r,z)|\le C_\mu(r,0)\)。

在同一轴取 \(n\) 个连续胞，权均为 \(n^{-1/2}\)。若 \(2\le n\le r\) 且 \(n e_R\le c\)，U93 给
\[
     C\ge\operatorname{Var}\big(n^{-1/2}\sum_{i=1}^n O_{i\hat\mu}\big)
             \ge\frac2n\sum_{i=1}^{n-1}(n-i) C_\mu(i,0)
             \ge(n-1) C_\mu(r,0).
\]
取 \(n=\min(r,\lfloor c/e_R\rfloor)\) 即得零阶。对差分 \(j\ge1\)，每项的长度权变为
\[
   (\lambda_b-\lambda_a)^j
                       \lambda_b^{r-1}\lambda_a^{N-r-j-1}.
\]
令 \(q=\lfloor r/2\rfloor\)。若 \(\lambda_b\le\lambda_a\)，除以
\(\lambda_b^{q-1}\lambda_a^{N-q-1}\) 后的模为
\(v^{r-q}(1-v)^j\)，其中 \(v=\lambda_b/\lambda_a\)。上端 \(C_j r^{-j}\)。若 \(\lambda_a<\lambda_b\)，换用对称长度 \(N-q\) 的权，得到 \(v^{N-r-j-q}(1-v)^j\)，其中 \(v=\lambda_a/\lambda_b\)，指数也至少 \(r/2-j\)，由 \(r\ge2j+4\) 仍有同一上端，常数可依赖 \(j\)。对两份非负谱权分别作 Cauchy 后用 \(C_\mu(q,0)=C_\mu(N-q,0)\) 的零阶界即可。

在指定历史上，若各轴 \(\asymp k,\ s\asymp\log k\)，两胞相隔固定正物理距离，选一根最小周期位移 \(r\asymp k\) 的轴并取正向，则
\[
       k^j|\Delta_r^j C_\mu(r,z)|
                       \le C_{\delta,j}(\log k)^{-3/2+\delta}.
\]
特别 \(j=4\) 的四次幂确实作用于原格的**分离方向四阶差分**。这没有将 \(k^4\) 乘到未差分期望、热圆伸长前后的均值差或已重整化的应力张量上。方盒 \(x=Y\) 与固定 \(Y\) 伸长 \(x\) 的三色 Maxwell 模分别有 \(YE=2\pi\) 及 \(YE\to0\)，正谱差分只会削弱慢模。四维 Banks–Zaks 与热边界 \(\mathcal N=4\) 的共形关联亦需各自的格胞压强输入。固定 \(Z_c\) 的三维 Ising 型临界关联不会由 U96 被排除。几何仍按第 19.4 节先定有限物理前缀，再在每只相容格上作这几步有限差分。


## 23　独立冷运行

从项目根目录执行

~~~bash
python3 -I -B math_tools/handoffs/2026-12-15/physical-uniform147/check.py
~~~

也可把 [check.py](check.py) 单独放到任意目录，从任一工作目录直接按绝对路径执行。只用 Python 3.9 以上标准库，不读项目的其他脚本、文件、网络或随机输入，不落盘。当前输出末行为

~~~text
PASS 11737 deterministic assertions
~~~

* 有理反查从一张开方格的四根不对易 \(SU(2)\) 群元重建实际 Hessian、两条对角路的微分和点规差。得到 \(S=6173/5525\)，\(\|HD\|_{\rm HS}^2=481691536/30525625\)，U51 的 \(\det(I+E_1^*E_1)=165434766044/11451805625>1\)。三组 U83 反查都故意让未补行的阵有核。
* 其余精确项包括 U18 和 U41 的三球点态分部、非对易矩阵迹、墙层、整圆端点、奇偶时间余段、中心高斯三次收缩、点逆和补行、U71 的非交换多项式微分、U73 的 312 面计数和有理外包、U77 的斜率拐点、U82 的两种位移及 U96 的双侧谱权。U72 的二维离散群对照枚举 4096 份场，U92 的三维对照枚举 16384 个等重面取值，四维另检查 720 张面各自的四胞分配。这两份离散群求和只核对代数结构。
* 浮点反测用于三球 Haar 求积、Bessel 比、特征函数与熵、U85 的尖峰及 Maxwell 两种几何。有限断言不能替代解析不等式或极限，也没有验证其他形式化工程。

