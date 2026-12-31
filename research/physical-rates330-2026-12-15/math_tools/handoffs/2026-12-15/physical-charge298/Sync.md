# 共享六面力，两条不同接路的条件协方差

这是对 [Charge](Charge.md) 的另一种试验。**两路完全共用每一步的真实力。** 改变相对搬运后，两路半迹的条件相关会消失。将两个条件半迹的协方差乘以取样数，得到一个有显式系数的九自由度平方和。下述证明只用原 Wilson 直接估计和 [#288 H1–3](../physical-tube288/README.md) 的矩形结论。本文不依赖 S1 的峰反设。

## 1　定理

沿原作用、整步几何与条件记录 \(O\)。只用一组 \(m\) 个互不相邻的预定纵键，每层生成一次 \(X_t\)。另留两根纵线，空间相距 \(a\ge2\) 格，沿空间坐标的最短直线相连。预留两线与选点的并在每一层都不共面。取第一根纵线的空间点为每层根，第一接路用该线。第二接路先沿片内直线到第二根线，走一步后由下一片的直线回根，逐步相接时中间的空间接头相消。写两路到第 \(t\) 层的前缀为 \(K_t,K'_t\)，起点为 1，定义
\[
 g_t=K'_t K_t^{-1},\quad B_t=\operatorname{Ad}(g_t)\in SO(3),
 \quad V_t=K_t\frac{1+X_t}{\sqrt{1+|X_t|^2}}K_t^{-1}.
\]
时层 \(0\le t<q\)。令
\[
 Z=\prod_t V_t,\qquad Z'=\prod_t g_t V_t g_t^{-1},\qquad
 \mathscr C=E[\Re Z\Re Z'\mid O]-E[\Re Z\mid O]E[\Re Z'\mid O].
\]
两条都是沿真实接路插入后，用其**自己的**真实接路逆向闭合。\(O\) 保留两根纵线。从 \(O\) 中再移走两根纵线所用的 \(q\) 步，余下记 \(\mathcal B\)。选键的全部六钉在 \(\mathcal B\) 内。所有量均用原条件律，\(\mathscr C\) 可由四阶实矩阵连乘精确计算。若对同一条接路只作固定的起点共轭，半迹逐场相等，以下极限不适用。

设 \(\beta,m\to\infty,\ q\le N_0,\ N_{\min}/\beta\to\infty\)，
\(d=1/(6\beta m),\ \tau=qd\to t_*>0\) 有限。取一子列使 \(a=a_*\) 固定，或 \(a\to\infty,\ a/\beta\to A\in[0,\infty]\)。令 \(G_j,g\) 沿 #288 H1，记
\[
 J=
 \begin{cases}
  1/[8(g-G_{a_*})],&a=a_*,\\
  e^{-8g A}/(8g),&a\to\infty .
 \end{cases}                                                       \tag{SY1}
\]
有
\[
 \boxed{\begin{split}
 (q\beta)^{-1/2}\sum_{t<q}B_t
      &\Longrightarrow \sqrt{2J/3}\,G_{3\times3},\\
 m\mathscr C&\Longrightarrow e^{-3t_*}\frac{t_*J}{18}\chi^2_9,
 \\
 m E\,\mathscr C&\longrightarrow e^{-3t_*}\frac{t_*J}{2}.
 \end{split}}                                                     \tag{SY2}
\]
\(G_{3\times3}\) 的九个实条目是独立标准高斯。更强，给 \(\mathcal B\) 后对任意固定有界 Lipschitz 测试的条件平均，依 \(L^1\) 收敛到右侧的确定平均。这允许再乘任意随参数变化、绝对值不超过一的 \(\mathcal B\) 报告。式中 \(E\,\mathscr C\) 是先给 \(O\) 做协方差，再在原律平均。

## 2　同一力的四维条件矩

令 \(u_t=|X_t|^2\)，
\[
 b_t=E[(1-u_t/3)/(1+u_t)\mid O],\quad
 c_t=(1+3b_t)/4,\quad l_t=E[(1+u_t)^{-1/2}\mid O],
 \quad \eta_t=(1-b_t)/(1+3b_t).
\]
这些标量都只依赖 \(\mathcal B\)，沿用 [Charge (6)–(7)](Charge.md)，
\[
 c_t=1-3d(1-\delta_t)+O(d^2),\qquad
 0\le c_t-l_t^2\le C d^2,\qquad
 \eta_t=d(1-\delta_t)+O(d^2).
\]
第二项是条件方差。单位四元数 \(y\) 对应矩阵
\(H(y)=4\bar y\bar y^\top-I_4\)，用标准实坐标。对实四元数 \(v\) 的一步算子为
\[
 E[V_t v g_t\overline{V_t}\bar g_t\mid O]
   = b_t v+(1-b_t)\Re(vg_t)\bar g_t
   = c_t(I+\eta_t H(g_t))v.                                     \tag{SY3}
\]
这由对 \(vg_t\) 取各向同性共轭平均得到。两个任意四元数 \(x,y\) 所给实线性算子 \(v\mapsto xv\bar y\) 的迹为 \(4\Re x\,\Re y\)，可在四个基元上验证。按原次序复合并在不同时间用条件独立，
\[
 \mathscr C=\left(\prod c_t\right)
           \frac14\operatorname{Tr}\prod_t(I+\eta_t H(g_t))-\prod l_t^2 .
                                                                    \tag{SY4}
\]
标量项差至多 \(Cqd^2=o(1/m)\)。由 \(E\delta_t\le C/\beta\)，\(\prod c_t\to e^{-3t_*}\) 在每个有限次均方意义成立。\(H\) 无迹，且
\[
 \frac14\operatorname{Tr}H(g_i)H(g_j)
 =4\Re(g_i\bar g_j)^2-1=\operatorname{tr}(B_i^\top B_j).
\]
所以二次项恰为
\[
        \frac12\left(\Big\|\sum_t\eta_t B_t\Big\|_{\rm F}^2
                           -3\sum_t\eta_t^2\right).              \tag{SY5}
\]
这里的下标 \({\rm F}\) 是**未除维数**的 Frobenius 范数。减项是 \(o(1/m)\)。不同的物理矩形首度在此式出现。

## 3　条件乘积中的振荡余项

给定 \(\mathcal B\)，\(D_t=(K_t,K'_t)\) 在 \(SU(2)^2\) 作逐步独立右乘，起点固定，步律可按真实横片和六钉任意改变。这里不以独立样本替代同场的任何片。每个预留键的第 \(j\ge1\) 阶乘子由 [Gap (23)](Gap.md) 的分部界控制。确定的前后接头只给酉旋转。故从第 \(i\) 到 \(j\) 的条件转移算子可写为
\[
 P_{ij}=\Pi+D_{ij},\qquad
 \|D_{ij}\|_{\infty\to\infty}\le C e^{-c(j-i)/\beta},\quad j\ge i,   \tag{SY6}
\]
\(\Pi\) 是两份独立 Haar 平均。长度小于 \(16\beta\) 的区段用界 2，含零长度。整条路的有序积只含各纵键一次，允许空间接头任意重叠。由于 \(g_t=K'_t K_t^{-1}\)，\(H(g_t),B_t\) 的每一矩阵元在 \(\Pi\) 下均值为零。

更一般地，令 \(F_i(D_i)\) 为给 \(\mathcal B\) 后预置的固定阶矩阵函数，逐项 Haar 均值为零，矩阵元绝对值至多一。若 \(q\ge\beta\)，对任意 \(k\ge1\) 有
\[
 \left\|\sum_{i_1<\cdots<i_k<q}F_{i_1}(D_{i_1})\cdots F_{i_k}(D_{i_k})
       \right\|_{L^2(\cdot\mid\mathcal B)}
       \le C^k(q\beta)^{k/2}.                                    \tag{SY7}
\]
范数可取未归一 Frobenius。证明把平方展开成两列各自升序的 \(2k\) 个时刻，按 \(4^k\) 以内种次序交织，相等处保留两次，中间接恒等转移。逐项插入 SY6，包含从零到第一个时刻的转移。每个 \(\Pi\) 开一独立段，若段中只有一个矩阵元则此项为零。开始可能另有一段从固定起点用 \(D\) 连到的项，不限制其长度。故 \(\Pi\) 至多出现 \(k\) 次。将 \(2k\) 个非负间隔分别求和，\(\Pi\) 的间隔各付 \(q\)，其余各付 \(C\beta\)。取平方根，包括逐项展开矩阵乘法及所有切段方式，总计即 SY7。常数只依赖固定矩阵维数和 SY6。

将 \(\eta_i H(g_i)\) 除以 \(Cd\) 后可用 SY7，故 SY4 中三次及以后的合计条件二范数为
\[
        O_T((d\sqrt{q\beta})^3)=O_T(m^{-3/2}).
\]
没有把每层均方误差先开根再相加。对 \(B_i\) 的矩阵元用同一分段法，任意固定阶 \(2k\) 的归一化和矩均有界，允许时间重复。再用
\[
 |E[B_i^{ab} B_j^{cd}\mid\mathcal B]|\le C e^{-c|i-j|/\beta},
 \qquad |\eta_i-d|\le Cd(\delta_i+d)
\]
和 \(E\delta_i\le C/\beta\)，得
\[
 E\Big\|\sum_i(\eta_i-d)B_i\Big\|_{\rm F}^2
        \le C d^2 q\beta(\beta^{-1}+d).
\]
平方差用 Cauchy。系数 \(\prod c_i\) 的替换由四阶矩保证。至此在原律一范数下
\[
 m\mathscr C=
 e^{-3t_*}\frac{t_*}{12}
       \left\|(q\beta)^{-1/2}\sum_{i<q}B_i\right\|_{\rm F}^2+o(1).  \tag{SY8}
\]
该式对具有 SY6 的一般真实预留路径也成立。无需先知任何小角协方差。

## 4　原矩形给出协方差的确定极限

设 \(B_i^{ab}\) 取行 \(a\) 列 \(b\)，本段指标与空间距离同名时空间距离改记 \(a_{\rm sep}\)。\(i\) 到 \(i+h\) 的两条真路积为 \(W,W'\)，各自保留末端接头。写
\(C_{ih}=\operatorname{tr}\operatorname{Ad}(W'W^{-1})\)，这是 \(h\times a_{\rm sep}\) 的原矩形字符，\(C_{i0}=3\)。若 \(D_i\) 取独立双 Haar，给 \(W,W'\) 后 \(g_i,g_{i+h}\) 同时受到两个独立的公共左右 Haar 作用。两次三维旋转矩给
\[
 E_\Pi(B_i^{ab}B_{i+h}^{cd}\mid W,W',\mathcal B)
     =\frac{\delta_{ac}\delta_{bd}}9 C_{ih}.
\]
实际 \(D_i\) 从固定点开始。把第一个位置换成 \(\Pi\) 的误差至多 \(C e^{-ci/\beta}e^{-ch/\beta}\)，第二因子来自在终点矩阵元上用 SY6。全和除 \(q\beta\) 后误差 \(O(\beta/q)\)。非平稳均值项的归一化平方同阶。只须求
\[
     \frac1{q\beta}\sum_{h\ge1}\sum_{i<q-h}
                   E[C_{ih}\mid\mathcal B]\ \longrightarrow\ 3J
            \quad\text{在 }L^1\text{ 中}.                         \tag{SY9}
\]

固定 \(0<\epsilon<D\)。只保留 \(\epsilon\beta\le h\le D\beta\)，两侧误差 \(O(\epsilon+e^{-cD})\)，其中远侧按 SY6 先对两条实际纵线求条件平均。**中段先对原场矩形作空间时间平均，再用条件 Jensen。** 若 \(a_{\rm sep}/\beta\) 有界，沿 [#288 H1–3](../physical-tube288/README.md) 的长方形适用区域，每个矩形的字符均值与 \(3e^{-4t_{ih}}\) 相差 \(o(1)\)，其中
\[
 t_{ih}=\tfrac2\beta\{h(g-G_{a_{\rm sep}})+a_{\rm sep}(g-G_h)\}.
\]
实际矩形可转向取长边，特征标与起始角点无关。两原矩形若时间投影在真实圆上距离超过 \(C_{D,A}\beta\)，第二矩形完全由第一矩形的管外记录决定。由 H3 的条件一范上界，协方差为 \(o(1)\)，对全部这些位置一致。余下配对比例至多 \(O_{D,A}(\beta/q)\)，直接用有界性。故归一化中段在二范数下可将实际字符换为确定值。给 \(\mathcal B\) 后同样，未对管内的钉环、空间接头等作任何独立性假定。

若 \(a_{\rm sep}/\beta\to\infty\)，对横向一条长边的原格键先条件于其余场。它们彼此不共面，且不在另一矩形中时 [Gap (23)](Gap.md) 给 \(O(e^{-c a_{\rm sep}/\beta})\)。同一层或交叠时间投影的配对仍按 \(O_D(\beta/q)\) 计。无须将 H3 用于超出其长度窗的矩形。\(a_{\rm sep}\) 取最短距离，横键没有绕圈复用。

前两种情形的确定和分别化为
\[
 3\int_\epsilon^D e^{-8(g-G_{a_*})x}\,dx,\qquad
 3\int_\epsilon^D e^{-8g(x+A)}\,dx .
\]
权重 \(1-h/q\) 在截段上一致趋一。最后增 \(D\) 再减 \(\epsilon\) 得 SY9。因此归一化九维和给 \(\mathcal B\) 的协方差矩阵在一范数趋 \((2J/3)I_9\)，其中对角 \(h=0\) 自身仅 \(O(1/\beta)\)。

## 5　给外部后的高斯极限

取 \(R=q/\beta\)，长块长度 \(\lfloor\beta R^{1/3}\rfloor\)，块前留 \(\lceil C\beta\log R\rceil\) 步。间隔及末余段总长度 \(o(q)\)。任意预置子表的二阶和由 SY6 控制为 \(O(\beta\,\#\text{子表})\)，归一后删这些层只付 \(o(1)\) 二范数。给 \(\mathcal B\) 后，保留块的联合律与逐块独立从双 Haar 起步的版本 TV 至多 \(O(R^{2/3}R^{-cC})\)，按顺序条件化并用 SY6。选 \(C\) 使此误差为 \(o(R^{-2})\)。归一化全和绝对值至多 \(3\sqrt R\)，故换前后协方差之差也趋零。独立版每块均值为零，绝对值至多 \(3R^{-1/6}\)。对任一固定实线性组合展开各块特征函数至二阶，余项和至多最大块幅乘总二矩的固定倍数。由 SY9 和上述换律，这个总二矩有确定极限。于是每条子列可抽出更细列，使条件律弱收敛几乎处处成立，回到全列即得有界 Lipschitz 测试下的 \(L^1\) 收敛。退化 \(J=0\) 时直接用二阶矩。结合 SY8 和四阶一致可积性证 SY2，包括期望常数。
