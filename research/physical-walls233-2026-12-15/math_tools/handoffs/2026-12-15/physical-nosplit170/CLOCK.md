# 同一层内也可变斜率，有限正圆在此处失效

2026-12-17。接[逐层优化 NS40–47](PROFILE.md)。以下的 \(\theta\in(0,1)\) 只是一次高斯分解的插值位置，既不改变物理层，也不走辅助扩散。

[NS36](LAYERS.md) 的限制有实质作用。即使每个原号、每层都另选斜率和平均权，整层共用斜率的桥费用仍可能有 \(c/\log X\) 的下端。本页允许在一层内按 \(\theta\) 调整，得到更强的**原格充分条件与必要条件**。在同一有限正圆上，只取每层最初的 \(1/1024\) 段就能把真实桥费用降到幂次小量。因而这只圆不能再用来阻挡这个加强。

## 1　带权梯度的真实密度

回到 [NS1](AUDIT.md) 的原格高斯桥。取 [NS3–5](CAPACITY.md) 的任一固定几何、\(q>1,\ r>2q\)、号 \(j\) 和二进候选表 \(f\)。沿 NS40 写 \(I=[\varepsilon_j,1-\varepsilon_j],\ u(t)=\min(t,1-t),\ l_j=\log(1/(2\varepsilon_j))\)。对每带、每层及外字 \(c\)，定义在 \((0,1)^2\) 上的非负密度 \(a_{hd,c}(\theta,t)\)。对有界非负 Borel 函数 \(g\)，
\[
 \begin{split}
 \iint g(\theta,t)a_{hd,c}(\theta,t)d\theta dt
   &=\frac{X}{2\beta}\int_0^1 E\left[
      {\bf1}_{b_{-h,j}=c}\, g(\theta,\pi^d_{hj})|\nabla_Z\pi^d_{hj}|^2
                                     \right]d\theta,\\
 \int_0^1 a_{hd,c}(\theta,t)d\theta
   &\le D_{hd,c}(t)\quad\text{几乎处处}.
 \end{split}                                                      \tag{NS82}
\]
首式期望按原场及给原场后的高斯噪声。右侧不微分外字。有限性与第二式用单层 NS1。固定内点 \(\theta\) 后，\(Z\) 有密度，\(\pi\) 对 \(Z\) 光滑。梯度为零的点不收费，其余点可用某一坐标换成 \(\pi\)，在可数小邻域上换元即给绝对连续。再按 \(\theta\) 用 Fubini。亦可直接在 \((\theta,Z)\) 作这一换元。

**无需求导的复算。** 对 \(0<v<w<1\)，用原高斯分解在两个内点读取，
\[
 \int_v^w a_{hd,c}(\theta,t)d\theta
   =X E\,{\bf1}_{b_{-h,j}=c}
     \big[(\pi^d_{hj}(v)-t)_+-(\pi^d_{hj}(w)-t)_+\big].           \tag{NS83}
\]
由 NS1 热分部在闭内段上取等，对二阶导数测试后得到上式，左右按 \(t\) 取相应版本。各次只用边缘分布，不需耦合噪声。端点 \(0,1\) 用内极限。若以两对实际端片的差替代整个区间的总差，仍只声称上界。对一般公共外权也有相同的两式。

## 2　连续插值位置上的最优费用

令 \(\langle b\rangle=\sum_{d=i}^{o-1}\int_0^1 b_d(\theta)d\theta\)，故 \(\langle1\rangle=n\)。对每个 \(h,t\) 定义
\[
 \begin{split}
 A_d(\theta,t)&=\sum_c M_h(f,c)^2 a_{hd,c}(\theta,t),\\
 \langle(\tau(t)-A)_+\rangle&=u(t)\delta_j^q,\qquad
 B_d(\theta,t)=\max\{A_d(\theta,t),\tau(t)\},\\
 K^\natural_{hj}(f)&=l_j n^2
       \left(\int_I\langle B^{-1}\rangle\,dt\right)^{-1},
 \qquad K_j^\natural=\inf_f\sum_h K^\natural_{hj}(f).
 \end{split}                                                      \tag{NS84}
\]
\(\tau\ge u(t)\delta_j^q/n\)，严格过本质下确界后方程左端连续严格递增。用有理数试根可取可测版本。固定格上一切倒数可积，分母严格为正。逐层常数斜率仍可取，故
\[
 K^\natural_{hj}(f)\le K_{hj}(f),\qquad
 \boxed{\quad\mathcal M_R\le C_{m,q}\left[
       \frac1{R d_*}+\sum_{\delta_j\le d_*}K_j^\natural/l_j\right].
       \quad}                                                     \tag{NS85}
\]
[NS54–59](INTERFACE.md) 的同批平台和触发推论也可使用 \(K_j^\natural\)，原来的两墙必要条件仍由 \(K_j\ge K_j^\natural\) 保留。

证明取非负有界 \(G_d(\theta,t)\) 支持于 \(t\in I\)，满足 \(\int_I\langle G\rangle\,dt=1\)，定义
\[
 x_{hj}=\sum_d\int_0^1 E_{N_{\rm G}\mid U}
          \left[\int_{I\cap[0,\pi^d_{hj}(\theta)]}
                         G_d(\theta,t)\,dt\right]d\theta .
\]
这就是按密度 \(\lambda_d(\theta)=\int_I G_d(\theta,t)\,dt\) 取样，再用值在 \([0,1]\) 的斜坡。位置密度和斜坡先按真律决定，不读当前场。各带可独立选。由 [NS34](CAPACITY.md) 前的两端误判估计逐层逐 \(\theta\) 一致，五段或一般 \(r\) 段真迹不变。逐边 Cauchy 时用未加权的 \(d\theta\)，故梯度平方按 \(G^2\) 收。由 NS16 及 NS82，对 \(Y=|\partial_h\widetilde f(x)|^2\)，
\[
 XL^2 E Y|\mathcal D x_{hj}|^2
   \le C_{m,q} n^2\int_I\left[
       \langle A G^2\rangle+
       u(t)\delta_j^q\operatorname*{ess\,sup}_{d,\theta}G_d(\theta,t)^2
                       \right]dt.                                 \tag{NS86}
\]
余项仍是同一外权，按 NS82 对 \(\theta\) 积分后再按层望远镜，只付一次。对几乎处处定义的 \(G\)，链式法则可用光滑逼近或逐个 \(\theta\) 的 Lipschitz 原函数，梯度非零处由 NS82 忽略阈值零测集。有限格未加权式先保证型域。这里不出现 \(\partial_\theta G\)。

按 NS41–45 做连续版，括号至少为 \(\langle B G^2\rangle\)。取
\[
 G_d(\theta,t)=B_d(\theta,t)^{-1}\Big/
              \int_I\langle B^{-1}\rangle\,ds,                    \tag{NS87}
\]
分母中 \(B\) 按 \(s\) 读取。收到补量的集合有正测度，恰取最高斜率，故此上端的最优化有等号。对候选表取下确界即可用 NS43 的证明。费用严格为正，例如对每个 \(t\) 由 \(\langle B^{-1}\rangle\le n^2/(u(t)\delta_j^q)\) 得到。要构造平台只需选到各自下确界的两倍。

**有限网。** 若分割 \(\theta\) 为各宽 \(s_\alpha\) 的有限段并令每段的 \(G\) 为常数，用 NS83 的段积分 \(A_{d\alpha}\)。把 NS84 的补量方程换成
\[
 \sum_{d,\alpha}(s_\alpha\tau-A_{d\alpha})_+=u(t)\delta_j^q,\qquad
 \langle B^{-1}\rangle\ \longmapsto\
      \sum_{d,\alpha}\frac{s_\alpha^2}{\max(A_{d\alpha},s_\alpha\tau)}.
                                                                    \tag{NS88}
\]
分子须有两次段宽。网越细，此费用单调不增。对固定 \(f\) 二幂细分后收敛到 NS84，因对 NS87 的有界斜率按每一层和阈值取段均值，保归一、最大值不增，\(\langle A G^2\rangle\) 积分由几乎处处收敛和控制收敛取极限。先固定任一近最优表，亦得取表下确界后的收敛。

## 3　若仍达到对数阶

在 [NS46](PROFILE.md) 中，将计层改成测量
\[
 \left\langle {\bf1}_{A_d(\theta,t)\le e\,u(t)\delta_j/n}\right\rangle
                         \ge \nu n .                              \tag{NS89}
\]
把阈值 \(t\) 的总斜率均摊到这个位置集，NS46 原式仍成立。故 NS85 在 \(R=X,\ d_*=D\log X/X\) 的同批筛选给出下列必要条件。若 \(p_*\ge c_0/\log X\)，则至少 \(cX/\log X\) 个号满足 \(K_j^\natural\ge c'\delta_j\) 且 \(\delta_j\le D\log X/X\)。在 NS59 的任一触发下有至少 \(cX\) 个这样的号且 \(\delta_j\le D/X\)。

每个保留号及任一候选表，都能在指定 \(\nu,\alpha\) 之前选定一带 \(h\)，使对任意固定 \(0<\nu,\alpha<1\)，除 \(dt/(2l_j u(t))\) 质量至多 \(\alpha\) 的阈值外，均有
\[
      A_d(\theta,t)>c''\nu\alpha\,u(t)\delta_j/n
   \quad\text{于至少 }(1-\nu)n\text{ 的层与插值位置总测度上}.       \tag{NS90}
\]
例如取 \(m=21,r=5,q=2\) 的多数票。若每个 \(\delta_j\le X^{-1/2}\) 的原号和每个带均有固定 \(\nu,\alpha>0\)，使 NS89 在 \(e=X^{-1/2}\) 时成立的阈值质量至少 \(\alpha\)，就有 \(p_*=O(X^{-1/2})\)。这项检验可以只用任一有限网的 NS88，给每个位置格子使用段平均 \(A_{d\alpha}/s_\alpha\)。NS90 规定的是乘积测度，不能解作每一个固定插值位置都须满足同一个逐层下端。

## 4　同一严格正圆的早段构造

取 [NS20–21](MODEL.md) 的 \(\kappa=1,\ N\ge3\) 奇数，\(m\ge3,\ L\ge C m^3\)。\(n\asymp L/m\)。以下写
\[
       \theta_*=\frac1{1024},\qquad
       \psi(p)=\min(1,\max(0,20(p-17/20))).
\]
在第 \(d\) 层，\(x,y\) 为实际两根内端点。对任意号 \(j\)，
\[
 P_{d,j}(j,j)\ge12/13,\qquad
       (x,y)\ne(j,j)\Longrightarrow P_{d,j}(x,y)\le4/5 .          \tag{NS91}
\]
同墙时只保留恒等项，因 \(e^{2d/L}\le e^{1/5}\le5/4\)。异墙时选一个非 \(j\) 的端点，短源两片均等于此端，把另一次换号留在另一侧余隙，概率至少
\[
 \frac{u_{(d-a_0)/L}}{u_{2d/L}}\ge
       \frac{d-a_0}{2d}e^{-2d/L}\ge1/5,\qquad a_0=\lfloor L/(10m)\rfloor .
\]

给定任一原路径及 \(0<\theta\le\theta_*\)。两根桥的每个噪声位移模至多 \(1/8\) 的好事件，其例外条件概率至多
\[
             4N\exp[-\beta'/(128\theta)].
\]
此时 \(Z\) 在真实内端点坐标的值比其余坐标至少大 \(1-2\theta-1/4>1/2\)。按 [NS37 后的内端点后验](LAYERS.md)，真端点对以外的总条件质量至多
\(C m N^3 e^{-\beta'/(2\theta)}<1/100\)，其中原矩阵元最大最小比至多 \(C mN\)。由 NS91，在好事件上有
\[
       \psi(\pi^d_j)={\bf1}_{x=y=j},\qquad
                         \nabla_Z\psi(\pi^d_j)=0 .
\]
其余事件用内端点对后验指数族的微分，
\(\nabla_Z\pi^d_j=(\beta'/\theta)E[(P_{d,j}-\pi^d_j)(e_x,e_y)\mid Z]\)，范数至多 \(\sqrt2\beta'/\theta\)。因而对每条原路径一致有
\[
 \boxed{\quad
 \int_0^{\theta_*}E_{N_{\rm G}\mid U}|\nabla_Z\psi(\pi^d_j)|^2d\theta
       \le C N\beta' e^{-8\beta'}.
 \quad}                                                          \tag{NS92}
\]
用到 \(\int_0^{\theta_*}\theta^{-2}e^{-\beta'/(128\theta)}d\theta
 =(128/\beta')e^{-8\beta'}\)。噪声急剧变小的端点并未留下未积的 \(\theta^{-2}\)。

**第一种，固定带数。** 用每层最初 \(\theta_*\) 均匀条件平均，径向权 \(1/n\)。换回 \(d\theta\) 后，斜坡为 \(\theta_*^{-1}{\bf1}_{0<\theta\le\theta_*}\psi\)，桥费计入 \(\theta_*^{-2}\)。取任意固定 \(m\) 的多数票，或只取第一带。沿用 NS35 的真实外权与几何系数，记此时的全表费用为 \(\mathcal E\)，则
\[
 \boxed{\quad
 \sum_j E|F_j-I_j|^2\le C/N,\qquad
 \mathcal E
      \le C X L^2 (m/n)\,N^2 e^{-8\beta'}
      \le C m^2 N^{-5} L^{-7}.
 \quad}                                                          \tag{NS93}
\]
常数可依赖固定 \(m\)。末步用 \(e^{-\beta'}\le2/(NL)\)，导数外权至多一。误差也可由下面更一般的计数看出。

**第二种，仍保持原均匀的 \(\theta\) 平均。** 只令斜坡随插值位置取
\({\bf1}_{0<\theta\le\theta_*}\psi\)，在每个位置都取值于 \([0,1]\)。取 \(m=\lceil4\theta_*^{-1}\log N\rceil\) 和 \(\widetilde f(x)=1-\prod_h(1-x_h)\)。NS93 仍成立，常数与 \(m\) 无关。确实，设 \(q_0=4N e^{-8\beta'}\)。全路径常为 \(j\) 时每带 \(x_h\ge\theta_*(1-q_0)\)，故漏报至多 \(e^{-m\theta_*(1-q_0)}\)。任何路径上，从未出现的号每带至多 \(\theta_* q_0\)，故这些号总误差平方至多 \(N(m\theta_*q_0)^2\)。若用第一种平均，这两处把前面的 \(\theta_*\) 改为一，固定多数的误差按逐位 Lipschitz 加，总平方同阶。

对非常值路径，令 \(D\) 为出现过的不同号数。已出现的列总误差平方至多 \(D\)。把每一步的 \(I+u_{1/L}\Pi\) 正展开，非空的投影选择数记为 \(K\)，空选择时 \(K=0\)。\(D\le1+K\)，非常值必有 \(K\ge1\)。由真实展开的迹，
\[
      E K=L u_{1/L}(1+u_{1/L})^{L-1}/F(1)\le C/N.
\]
故非常值路径的这一笔至多 \(2E K\)，证毕。第二种的所有条件与 NS35 相符，只放开了同层各 \(\theta\) 共用斜率这一条。

**在原优化表上反查。** 第一种方法取固定 \(m=21,r=5,q=2\)，充分大 \(N\) 后 \([17/20,9/10]\subset I\)。将
\(G_d=20{\bf1}_{(0,\theta_*]}{\bf1}_{[17/20,9/10]}/(n\theta_*)\)
代入 NS86 的费用泛函。主项按 NS92，最大斜率余项按 \(\delta_j^q\)。于是同圆有
\[
       \sum_j K_j^\natural
        \le C\log N\,\big[N^{-1}+ N^{-5} L^{-7}\big]=o(1).         \tag{NS94}
\]
这里只需两个插值格子。该圆满足 NS36 的下端和 NS60 的两端事件，却不满足 NS90 的大批必要条件。真正起作用的是内端点状态离散，且远离同一段阈值。四维 Wilson 原边是连续的，尚未得到 NS91 的替代品。NS92–94 给出了旧反例的失效边界，不宣称已经把原格上 NS85 的右端证成幂次小量。

## 5　完全相同的整层数据，改用半群分步则不降费

在**同一只圆上**还有另一种合法的正传递分步。它与 NS82 的高斯插值不能混用。仍取 NS20 的 \(T_t^{\rm raw}=I+u_t\Pi\)，把每个实际步按任意比例拆成两份半群核，读半径 \(s=d+\theta\) 的两个中间状态。给这两端后内源报号的真概率记作 \(P_s^{\rm tr}\)。给原路径后的插入律是两段传递的真实条件桥，沿半径增加有同样的后验条件收缩。定义
\[
 a^{\rm tr}_{hd,c}(\theta,t)=
    -X\frac{d}{d\theta}
       E\left[{\bf1}_{b_{-h,j}=c}(P^{\rm tr}_{d+\theta}-t)_+\right].
                                                                    \tag{NS95}
\]
这是非负的铰链损失密度。固定有限格各项来自有限正矩阵的光滑函数及正部，绝对连续。对几乎处处的 \(t\)，
\[
      \int_0^1 a^{\rm tr}_{hd,c}(\theta,t)d\theta
          =D_{hd,c}(t)=\int_0^1 a_{hd,c}(\theta,t)d\theta .         \tag{NS96}
\]
右边的高斯等号按 NS21。左边只由半群拼接。NS95 没有假定额外的微分梯度等式。

用 \(a^{\rm tr}\) 代替 \(a\) 算 NS84，记为 \(K_j^{\rm tr}\)。对固定 \(m=21,r=5,q=2\) 及充分大 \(N\)，有
\[
 \boxed{\qquad
   K_j^{\rm tr}\asymp 1/N,\qquad
   \sum_j K_j^{\rm tr}\asymp1,\qquad
   \sum_j K_j^\natural=O((\log N)/N).
 \qquad}                                                         \tag{NS97}
\]
证明取 [NS22](MODEL.md) 的外字 \(c_h\) 和外事件 \(O_{hjk}\)。任取 \(i\le s<s+\xi\le o\) 的实半径。给定此事件，半径 \(s+\xi\) 两墙为 \((j,k)\) 的概率至少 \(u_{2(s+\xi)/L}/u_{2o/L}\)。再给这一对墙，半径 \(s\) 的两墙同为 \(j\) 或同为 \(k\) 的概率各至少 \(u_{\xi/L}/u_{2(s+\xi)/L}\)。用 NS23 的两端 Jensen 差公式，\(P_s^{\rm tr}(j,j)\ge1-C/N,\ P_s^{\rm tr}(k,k)\le C/N\)，而 \(t\in I\) 与两端的最小距离 \(\varepsilon_j\gg 1/N\)。故给 \(O_{hjk}\) 后的两墙铰链差期望至少
\[
       \frac{u_{\xi/L}}{2u_{2o/L}}\,u(t)
                 \ge c_m(\xi/n)\,u(t).
\]
对 \(k\ne j\) 求并，用 NS22 后乘 \(X\)，再取导数，得
\(a^{\rm tr}_{hd,c_h}\ge c_m u(t)/(nN)\) 几乎处处。对任何表 \(f\)，令 \(v_h=|\Delta_h f(c_h)|\)，则 \(A^{\rm tr}\ge c_m v_h^2 u(t)/(nN)\)，从而 NS84 给 \(K_{hj}^{\rm tr}(f)\ge c'_m v_h^2/N\)。沿这条从全零到全一的路径有 \(\sum_h v_h^2\ge1/m\)。上端按 NS96 只看整层即可。高斯一侧用 NS94。

这一对比把静态限制说得更精确。全部正热迹、原片号、整层铰链和共同带外字都相同，沿真实传递的分数步填入 NS88 仍给常数级总费用。要使用 NS90 继续削枝，必须检验原作用的高斯桥内部，或另证该桥和物理分步间有适用的比较。NS97 既没有否定高斯在原格上可以节省，也没有给出一份原格动力学下端。
