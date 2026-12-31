# H1 独立复核与不限制长边相对速度的版本

2026-12-31。条件数学推导。复核对象为 [Hard447](Hard.md)。固定充分大 \(m\)，沿同一 [#277 A277.1–9](../physical-peakrelay277/README.md) 普通实表取晚峰。长空间边 \(Y\)，其余两空间边为一，短热时 \(x\)。记
\[
 Z(S,x)=\sum_i e^{x\mu_i(S)}=\sum_j e^{S\lambda_j(x)},\qquad
 a=\max_j\lambda_j(1)\to a_*=1/m,\qquad a_0=a_*/2.
\]
逐行使用同一实际四体积减法，保留真实平移、整数重数及原有前缀取限顺序。下文的 \(h\) 在同层各形状上完全相同。有限群、各实参数的有理逼近和足够细的共同整步先在任意有限菜单内固定，按同一历史加细、扩盒，再在相容表上推导。辅助算子的谱零点只作补零。

**判定。** 在原定 \(Y/T\) 正紧段，H1 通过。H3、H4 的费用按余维算，H8 的扰动只乘删过后的余谱，H9 的三阶余项只乘受控的二阶和。H10 的 \(e^{-aS}\) 以及 H11 的 \(-uvY\) 方向均正确。原稿两次使用四分之一时长总迹的粗界，依赖 \(\log(2+h)=O(Y)\)，此项由该段的下端保证。没有发现未支付的 \(h\) 乘子。

**加强。** 用下文的迹差替换 H8、H10 中涉及小谱的两处估计，得到 H1 的以下量词。存在 \(c>0\)，对所有充分晚的层和所有充分大的实 \(Y\) 同时成立，不要求 \(Y/T\) 有正下端或有限上端。在真实谱上可选同一批副本 \(I\)，使
\[
 \boxed{\begin{gathered}
 \mathbf k_i=0,\quad |\mu_i(Y)|\le e^{-cY}\quad(i\in I),\\
 0\le h-|I|,\qquad
 h-|I|+\left|\sum_{i\in I}\mu_i(Y)\right|+\sum_{i\in I}\mu_i(Y)^2
             \le e^{(a-c)Y},\\
 \sup_{|x|\le M}\left|\sum_{i\in I}e^{x\mu_i(Y)}-h\right|
             \le C_M e^{(a-c)Y}\qquad(M<\infty).
 \end{gathered}}                                                     \tag{R1}
\]
热时可复。允许取部分重数，各实长边分别选择。没有断言整只固定窗或所有窄窗根的热权都达到此精度。若 \(h\) 已不超过误差尺度，空集可能足够。本文不验证同史前件、Wilson 的普通 S1 或质量隙。

## 一　中心计数只需固定实频段

可直接用 [#318 Window (1)–(3)](../physical-peaklaw318/Window.md) 和 [CenterAudit (5)](../physical-peaklaw318/CenterAudit.md)。为独立检查精度，下面只用 CenterAudit (6) 和第二节关于极限首根曲率的结论。可以沿任意候选反例列先作该项提取。存在固定 \(w>0\)，使同层的所有充分大实 \(s\) 满足
\[
 \sup_{|v|\le w}|Z(s,1+iv)-h|\le C e^{as}.
\]
将 \(Z(s,1)-\Re Z(s,1+iv)\) 在 \([0,w]\) 平均，平台精确消掉。由
\(1-\sin(wy)/(wy)\ge c_w\min(1,y^2)\) 得
\[
 \sum_i e^{\mu_i}\min(1,\mu_i^2)\le C e^{as}.                       \tag{R2}
\]
这里及本节 \(\mu_i=\mu_i(s)\)。又
\[
 \sum_i e^{\mu_i}(1-\sin(w\mu_i)/w)
          =Z(s,1)-w^{-1}\Im Z(s,1+iw)=h+O(e^{as}).
\]
在任意固定 \([-r,r]\) 内左侧单项为 \(1+O_r(\mu_i^2)\)，窗外绝对和由 R2 支付。因此 \(N_s(r)=\#\{|\mu_i|\le r\}=h+O_r(e^{as})\)。对固定宽一窗的非零三整数个数 \(n_s\)，用 [#308 Transfer (6)](../physical-rootmarks308/Transfer.md) 在同一角色内把 \(s\) 的根单射到 \(s-1\) 的固定宽 \(r'>1\) 窗。取 \(Q\) 大于源窗内各标记的最大绝对坐标，非零源必映到非零目标。由 Window (2) 的同一论证，
\[
 n_s\le n_{s-1}+N_{s-1}(r')-N_{s-1}(1)\le n_{s-1}+Ce^{a(s-1)}.
\]
迭代至固定正紧长边，再用 A277.2 与 \(a\ge a_0\) 得 \(n_s=O(e^{as})\)。此处只用较粗的计数精度，无须 CenterAudit (9) 的碰撞一致移路。

还要单独记录四分之一时长。令 \(s\asymp Y\)。A277.2 在 \(x\in\{1/8,1/4,3/8\}\) 给 \(|Z(s,x)-h|\le e^{C Y}\)，由长时从一积分两次即可。三项同时减 \(h\) 得
\[
 \sum_{|\mu_i|>1}e^{\mu_i/4}
 \le \frac{Z(s,3/8)-2Z(s,1/4)+Z(s,1/8)}{2(\cosh(1/8)-1)}
 \le e^{C Y}.                                                     \tag{R3}
\]
该上端不含 \(\log h\)。直接估计 \(Z(s,1/4)\) 没有这个性质。

## 二　H2–H7 的余维与配对

以下 H 编号均指原稿。按 [#313 U3](../physical-plateau313/Return.md) 的证明，在 \(S/Y\) 的固定盘上取 \(N=8\lceil Y\rceil\) 和全部有限平移角色行的正交直和 \(B(S)\)。普通行也可直接用 Transfer (5) 的 \(e^{CLY/N}\) 模界。行列式半径来自总行，直和算子范数取最大值。所用常数与 \(Q,h\) 无关。令 \(d,b,\epsilon,L_Y,F,P,R,J\) 如 H2。

* R2 给 \(\mu_i\ge-32bdY,\ |\mu_i|>\epsilon\) 的份数上端 \(Ce^{aS+32bdY}\epsilon^{-2}\)。对 \(S\le(1-d)Y\)，与 \(L_Y\) 相比的指数余量至少为 \((1-1/32-1/10-1/2)a_0dY\)。结合宽一窗的全标记和真全零计数得 H2。用原稿 \(N^2\) 二差也可，指数余量足够。
* \(\operatorname{Ran}P_z\cap\ker J\) 投到 \(P\) 块单射，因 \(R\) 块的逆范数至多 \(2/b\)，交叉项至多 \(b/8\)。余维上端是 \((h+L_Y)-(h-L_Y-L_Y)=3L_Y\)。在 \(p\) 个实节点取交，再以算子范数插值，余维乘 \(p\)，没有乘总秩。H3 的基函数模和至多 \((2e)^{p-1}\)，围道每个商至多 \(2/7\)。取 \(\kappa\log(2e)<a_0 d/20\) 足够。
* [#313 E6–8](../physical-plateau313/Exponential.md) 的系数比较在实径上成立，尾向量属于 \(R\)，与 \(L f\) 正交。H3 代入后可取 \(K=\lfloor\eta Y\rfloor\) 使 \(2\eta\log(8/(\rho\alpha))<\beta\) 且 \(\eta\log(24/\rho)<\beta\)。恢复 \(J\) 行时先在 \(0,\dots,K\) 的系数取共同核，余维再加 \((K+1)L_Y\)。因 \(\alpha=1/8\)，截断多项式在 \(|z|\le4\) 上有界，\(|z|\le3\) 上该行余项为 \(O_d((3/4)^K)\)。若截到 \(\lfloor h\rfloor\)，新增漏计至多一。这给 H4，正指数率可取小于 \(a_0d/2\)。
* 写 \(U=\iota+V\)，其中 \(\iota\) 是 \(E\) 的自然嵌入，\(V\) 值在 \(R\)。在 \(|z|\le3\)，\(\|V\|\le3/5\)，故 \(U^\# U=1+V^\# V\) 与恒等的距离至多 \(9/25\)。H5 在复盘解析有界，实点是正交压缩。H4 给 \(\|(B-1)\Pi\|\le Ce^{-\sigma Y}\)，自伴性给另一侧同界，展开 \(D=(1-\Pi)B(1-\Pi)\) 即 H6。

取足够小的固定 \(r>0\)，在实 \(|s-Y|\le rY\) 有 \(h-R_*\le e^{as-\sigma Y/2}\)。对 \(B(s)\) 与 \(\Pi(s)+D(s)\) 的平凡角色行按降序配对，其余行不变。两侧正紧，有限秩时可补零。逐序号极小极大给差至多 \(\varepsilon_Y=Ce^{-\sigma Y}\)。先把与 \(\Pi\) 的 \(R_*\) 份一相配的真实根列为 \(I(s)\)。这些根都非零，且 \(|\mu_i(s)|\le 2N\varepsilon_Y\)。取 \(Q\) 在 \(s=Y\) 的宽一窗去混叠即可。删去这 \(R_*\) 对以后，剩下的配对写作 \((t_i,\lambda_i)\)，其中 \(t_i=e^{\mu_i/N}\) 属于真实余谱，以下不带 \(x\) 的 \(\lambda_i\) 表示 \(D(s)\) 的非零本征值，按需补零。碰撞处保留各个副本。由 R2、R3 和宽一窗删后计数，
\[
 \sum_{i\notin I(s)}t_i^N+\sum_{i\in I(s)}\mu_i^2\le C e^{as},
 \qquad \sum_{i\notin I(s)}t_i^{N/4}\le e^{C_0Y}.                 \tag{R4}
\]
第二项矩用 \(|\mu_i|\le1\) 时 \(e^{\mu_i}\ge e^{-1}\)。全程没有以 \(h\) 乘逐根误差。

## 三　实谱先切小值

固定 \(0<\delta<1/4\)，其大小稍后确定。实径上对 \(x=1+iu,\ |u|\le1\)，有
\[
 \begin{aligned}
 \sum_{\lambda_i\ge\delta/4}\lambda_i^N &\le C e^{as},\\
 \left|\sum_{\lambda_i\ge\delta}\lambda_i^{Nx}
                  -\sum_{i\notin I(s)}e^{x\mu_i}\right|
     &\le C_\delta N\varepsilon_Y e^{as}+(2\delta)^{3N/4} e^{C_0Y}.
 \end{aligned}                                                     \tag{R5}
\]
确实第一行参与的每一对均有 \(t_i\ge\delta/8\)，所以
\(\lambda_i^{Nx}=t_i^{Nx}(1+O_\delta(N\varepsilon_Y))\)。第二行未配入的 \(t_i<2\delta\)，用 R4。该步固定 \(\delta\) 后才取晚层和大 \(Y\)。在原稿范围，由正压缩还知 \(\operatorname{Tr}D^{N/4}\le Z(s,1/4)\le e^{CY}\)，故可直接添回 \(\lambda_i<\delta\) 的幂和，即 H8。

**不加相对速度条件时不能照抄整迹界。** 在 \(h=2^{24Y^2}\) 个相同二维块上取 \(B=\operatorname{diag}(1,0)\)，\(\Pi\) 投到单位向量 \(((1-t^2)/(1+t^2),2t/(1+t^2))\)，\(t=2^{-Y}\)，\(Y\) 为正整数。逐块 H6 型误差为 \(O(t)\)。所有真实单位根都已配走，压缩 \(D\) 每块仍有一根 \((2t/(1+t^2))^2\)，故 \(\operatorname{Tr}D^{8Y}\ge2^{8Y^2}\)。这只是否证单凭配对和算子误差可控制任意相对速度下的整迹，未满足全套双向谱条件。

## 四　有限秩差的幂迹引理

设有限方阵 \(A,C\) 满足 \(\|A\|\le R\)，\(R\ge2\)，\(\|C\|\le\delta/8\)，\(\operatorname{rank}(A-C)\le q\)。设 \(t_j\) 为 \(A\) 的全部特征值，按代数重数计。则每个正整数 \(k\) 都有
\[
 \boxed{\left|\operatorname{Tr}(A^k-C^k)-\sum_{|t_j|\ge\delta}t_j^k\right|
        \le 2 q\log(1+4R/\delta)\, k\delta^k.}                      \tag{R6}
\]
不需要 \(A,C\) 正规，也不要求它们交换。

**证明。** 在 \(|\zeta|\le2/\delta\) 取
\[
 H(\zeta)=\frac{\det(I-\zeta A)}{\det(I-\zeta C)}
       =\det\!\left(I-\zeta(A-C)(I-\zeta C)^{-1}\right).
\]
后式中从恒等扣去的矩阵秩至多 \(q\)，范数至多 \(4R/\delta\)，故 \(|H|\le(1+4R/\delta)^q\)。再除以
\(\prod_{|t_j|\ge\delta}(1-\zeta t_j)\)，得函数 \(G\)。被除去的零点皆可去，外圆上这些因子的模都至少一，故 \(G\) 在整盘上有相同上端。\(G(0)=1\)，在 \(|\zeta|<1/\delta\) 内无零点。取 \(\log G(0)=0\)，则
\[
 [\zeta^k]\log G=-\frac1k\left(\operatorname{Tr}(A^k-C^k)
                                    -\sum_{|t_j|\ge\delta}t_j^k\right).
\]
在任意半径 \(\rho<1/\delta\) 的圆上，\(q\log(1+4R/\delta)-\Re\log G\) 非负且均值为 \(q\log(1+4R/\delta)\)。其第 \(k\) 个 Fourier 系数模至多均值，令 \(\rho\uparrow1/\delta\) 得 R6。因子二来自实部的正频系数。整个估计不含矩阵维数。

## 五　用迹差全纯逼近真实余谱

在 \(s=Y\) 固定 \(D(Y)\) 的谱投影
\[
 E_\delta=\mathbf1_{[\delta/16,\infty)}(D(Y)),\qquad
 C(S)=(1-E_\delta)D(S)(1-E_\delta).
\]
由逐份配对和 R4，\(\lambda_i(Y)\ge\delta/16\) 时 \(t_i(Y)\ge\delta/32\)。故
\[
 \operatorname{rank}(D(S)-C(S))\le q:=2\operatorname{rank}E_\delta
       \le 2(32/\delta)^{N/4}e^{C_0Y}.                             \tag{R7}
\]
右侧常数 \(C_0\) 不依赖 \(\delta\)。缩小 \(S/Y\) 的固定盘，Cauchy 界使 \(\|C(S)\|\le\delta/8\)。取 \(R\ge2\) 使 \(\|D(S)\|\le R/2\)，可在选择 \(\delta\) 前固定 \(R\)。

用 H10 的多项式
\[
 p_u(t)=t^N R^{iuN}\sum_{j=0}^N(-1)^j {iuN\choose j}(1-t/R)^j
              =\sum_{k=N}^{2N} p_k t^k .
\]
对 \(|u|\le1\)，在 \(|w|=1/2\) 对 \((1-w)^{iuN}\) 取 Cauchy 界，有
\[
 \sum_{k=N}^{2N}|p_k|\delta^k
 \le \delta^N\sum_{j=0}^N\left|{iuN\choose j}\right|(1+\delta/R)^j
 \le e^{C_1N}\delta^N,                                             \tag{R8}
\]
其中 \(C_1\) 与 \(\delta\) 无关。定义
\[
 D_u^{\rm reg}(S)=e^{-aS}\operatorname{Tr}
                       [p_u(D(S))-p_u(C(S))].                     \tag{R9}
\]
迹作用于整个差。\(D-C=E_\delta D+(1-E_\delta)D E_\delta\)，故它在迹范数中全纯。差幂以
\(D^k-C^k=\sum_{j=0}^{k-1}D^{k-1-j}(D-C)C^j\) 展开，R9 全纯成立，不要求两个复点的单独迹存在。

取强趋于恒等的有限秩正交投影 \(P_l\)，对 \(A_l=P_l D P_l,\ C_l=P_l C P_l\) 用 R6。记 \(t_j\) 为 \(A_l\) 的特征值。R7、R8 给
\[
 \left|\operatorname{Tr}[p_u(A_l)-p_u(C_l)]
                -\sum_{|t_j|\ge\delta}p_u(t_j)\right|
 \le C_{\delta,R}N e^{C_0Y+C_1N}32^{N/4}\delta^{3N/4}\le e^{-Y}.  \tag{R10}
\]
先固定充分小的 \(\delta\)，同时使 R5 最后一项至多 \(e^{-Y}\)。R10 左侧的迹差在每个固定 \(S\) 收敛到 R9 中未归一的迹差。事实上 \(P_l(D-C)P_l\) 在迹范数中收敛，其他有界各因子及伴随强收敛，代入差幂展开即可。实点可另取 \(D(s)\) 的本征基压缩，有限个 \(\lambda_j\ge\delta\) 从某一项起全被包含。R10 不需要在复点逐根取无限维极限。

### 大根的复移与截断 Jensen 估计

写 \(S=s+ivY\)。对任意有限压缩，取 \(A_l(S)\) 的酉 Schur 基，固定当前的第 \(j\) 个单位向量 \(f_j\)，置
\[
 b_j(w)=\langle f_j,A_l(s+wY) f_j\rangle,\qquad b_j(iv)=t_j.
\]
内积对第二个变量线性。若 \(|t_j|\ge\delta\)，在充分小的固定盘有 \(b_j(0)\ge3\delta/4\)，\(b_j(-uv)\ge\delta/2\)，并且 \(|1-t_j/R|\le q_0<1\)。这是实径正性、\(\|D\|\le R/2\) 与一致 Cauchy 界的结果。取 \(q_0<q_1<1\)，再取 \(u_0>0\) 使 \(\pi u_0/2<\log(q_1/q_0)\)。故对 \(|u|\le u_0\)
\[
 |p_u(t_j)-t_j^{N(1+iu)}|
 \le C|t_j|^N e^{\pi |u|N/2}(q_0/q_1)^N
 \le C|t_j|^N e^{-c_1Y}.
\]
只在该右半平面邻域取主对数。令 \(L=\log b_j\)，实径取实值。因 \(L,L',L''\) 一致有界，
\[
 \Re((1+iu)L(iv))=L(0)-uvL'(0)+O(v^2)=L(-uv)+O(v^2).              \tag{R11}
\]
这里实参数移向 \(s-uvY\)，没有把 \(e^{-aS}\) 移去该处。若归一也跟着移动，就会丢掉 H10 所需的线性节省。

对 \(D_*=D(s-uvY)\) 和 \(d_j=b_j(-uv)\ge\delta/2\)，标量 Jensen 给
\[
 d_j^N\le\langle f_j,D_*^N f_j\rangle
   \le \langle f_j,\mathbf1_{[\delta/4,\infty)}(D_*)D_*^N f_j\rangle
                      +(\delta/4)^N .
\]
末项至多 \(2^{-N}d_j^N\)，逐份吸收后再求和。这是避免重新引入 \(h\) 的另一处。由 R5，
\[
 \sum_{|t_j|\ge\delta}|t_j^{N(1+iu)}|
 \le 2e^{C v^2Y}\sum_{\lambda_i(s-uvY)\ge\delta/4}\lambda_i(s-uvY)^N
 \le Ce^{a(s-uvY)+C v^2Y}.
\]
以 \(u=0\) 估计相同的 \(\sum |t_j|^N\)，用于支付多项式误差。缩盘使 \(Cv^2<c_1/2\)，与 R10 合并并放开有限压缩。实点再按 R5 配回真余谱，得到
\[
 \begin{aligned}
 D_u^{\rm reg}(s)&=e^{-as}\sum_{i\notin I(s)}e^{(1+iu)\mu_i(s)}
                          +O(e^{-cY}),\\
 |D_u^{\rm reg}(s+ivY)|&\le C\exp[(-a u v+C v^2)Y]+Ce^{-cY}.
 \end{aligned}                                                     \tag{R12}
\]
此式直接替代 H8 与 H10 合用的结果，无须 \(\log h=O(Y)\)。原稿所在范围也可用 [#314 B6](../physical-farangle314/Angle.md)，实径的 \(S_{N/4}\) 范数只取四分之一时迹的 \(4/N\) 次幂，故其常数在该范围内有界。

## 六　两热时反演与反射余量

沿第一节所取子列，用 CenterAudit (6) 的有界首簇 \(\alpha_{nj}\)，令
\[
 C_u(S)=\sum_j e^{S(\alpha_{nj}(iu)-a)},\qquad
 M_k(s)=e^{-as}\sum_{i\in I(s)}\mu_i(s)^k \quad(k=1,2).
\]
对实径所有 \(s\) 和 \(x=1+iu\)，R12 给
\[
 C_u(s)-D_u^{\rm reg}(s)
  =xM_1(s)+\tfrac12x^2M_2(s)+O(e^{-cY}).                            \tag{R13}
\]
常数项实为 \(e^{-as}(R_*-h)\)，上端 \(e^{-\sigma Y/2}\)。三阶余项至多
\(C\max_{i\in I(s)}|\mu_i|\,e^{-as}\sum_{i\in I(s)}\mu_i^2\)，由 R4 支付。空集时该余项为零。不能用单根三阶余项直接乘 \(h\)。

取两个充分小的固定正频率 \(u,2u\)，写 \(x_1=1+iu,\ x_2=1+2iu\)，\(G_v=C_v-D_v^{\rm reg}\)。全纯反演可写成
\[
 F_2=2\frac{G_{2u}/x_2-G_u/x_1}{x_2-x_1},\qquad
 F_1=G_u/x_1-x_1F_2/2 .
\]
\(x_2-x_1=iu\)，损失为与层无关的固定常数。两式用同一 \(I(s)\)，实径 \(F_j(s)=M_j(s)+O(e^{-cY})\)，故虚部一致指数小。没有对 \(M_j\) 求导。

极限根芽写成 \(a_*+s_j z+b_jz^2/2+O(z^3)\)。由 CenterAudit 第二节，\(s_j\le0\) 的芽满足 \(b_j>0\)。对选好的两个固定频率 \(w\in\{u,2u\}\)，将晚层的无序根组与极限组在 \(iw\) 处配对。前类有 \(\Re(\alpha_{nj}(iw)-a)\le-cw^2\)、\(|\Im\alpha_{nj}(iw)|\le Cw\)。正斜率类有 \(\Im\alpha_{nj}(iw)\ge cw\)，且由实频界精确地有 \(\Re(\alpha_{nj}(iw)-a)\le0\)。所以 \(0\le v\le c' u\) 时上半盘有 \(|C_w(s+ivY)|\le C e^{-c''uvY}\)。R12 用 \(a\ge a_0>0\) 再缩小 \(c'\)，同样成立。故 \(|F_j(s+ivY)|\le C e^{-b vY}\) 对某固定 \(b>0\) 成立。全盘的粗界为 \(C e^{A Y}\)。

**显式反射。** 记 \(L_j(S)=F_j(S)-\overline{F_j(\bar S)}\)。取共同全纯盘内一只固定相对半径 \(r\) 的闭盘，以 \(z=(S-Y)/(rY)=p+iq\) 为坐标。全盘 \(|L_j|\le C e^{A Y}\)，实径 \(|L_j|\le C e^{-\gamma Y}\)。在上半单位盘考虑调和多项式 \(B=p^2-q^2+2q\)。实径 \(B\ge0\)，圆弧上 \(B=1+2q(1-q)\ge1\)。故
\[
 \log |L_j(S)|\le\log C-\gamma Y+(A+\gamma)Y B(p,q).
\]
下半盘将 \(q\) 换成 \(-q\)。取固定 \(0<r'<1\) 使 \((A+\gamma)((r')^2+2r')\le\gamma/2\)，则 \(|z|\le r'\) 上反射误差至多 \(Ce^{-\gamma Y/2}\)。取更小的固定 \(0<r''<rr'\)，使整圆 \(|S-Y|=r''Y\) 落在可用的高度内，且 \(b r''\le\gamma/2\)。于是整圆上
\[
 |F_j(Y+r''Y e^{i\theta})|\le C e^{-b r''Y|\sin\theta|}.
\]
对 \(\log|F_j|\) 用次平均不等式，得到
\[
 |F_j(Y)|\le C e^{-2br''Y/\pi}.
\]
这也给原稿的高斯矩形步骤一个独立证明。若直接平均 \(|F_j|\)，只能从这条圆周上端读出多项式精度。

R13 和 \(h-R_*\) 的上端给 R1 的矩与计数。再用 \(|e^{x\mu}-1-x\mu|\le C_M\mu^2\) 得复热时结论。先固定 \(m\) 和历史，各候选反例列只需提取一次首簇。若无统一指数率和起点，就可取层、\(Y\) 都至少为 \(j\) 且对 \(1/j\) 的计数、逐根或矩界失败的列。上述提取给这一列的子列一个固定正率，矛盾。热权的 \(C_M\) 随后由 Taylor 界给出。这个论证不限制 \(Y\) 与层的相对速度。

## 七　删集的用途与复算

固定 \(Y\)，按 \((|\mu|,\mu)\) 对 \(\mathbf k=0, |\mu|\le1\) 的全部副本排序。先取前 \(R_*\) 份。与原 \(I(Y)\) 的对称差至多
\(2(\#\{\mathbf k=0,|\mu|\le1\}-R_*)=O(e^{aY})\)。两组都逐根指数小，且件数相等，故换根时热权常数项相消。再补至 \(\lfloor h\rfloor\) 份，不足则全取，补入数至多 \(h-R_*\)，每份仅须 \(|\mu|\le1\)。此显式选法保留计数、两项矩及热权精度，逐根结论只对前一组保证。若也想保留逐根结论，可在已知指数率的窄窗内限额。

对 [#319 Filter (F4)](../physical-coldgap319/Filter.md)，实热时 \(|x-1|\le s\) 及任意真实角 \(\theta\) 的删集误差是
\[
 \left|e^{-axY}\left(\sum_{i\in I} e^{x\mu_i+2\pi i k_i\theta}-h\right)\right|
 \le C e^{-(c-as)Y}.
\]
选 \(s\) 使 \(\sup_n a\,s<c/2\) 即可。该式只解决 [Review §3 第三项](../physical-coldgap319/Review.md) 的归一化误差。若要延长整个高频筛选，还需相应的带缝估计与尾界。不能把此处的任意相对速度直接传给那些估计。

在本目录运行
~~~sh
python3 -IB reviewcheck.py
~~~
仅用 Python 标准库，不写文件。共 31,980 项，其中精确算术 31,957 项，链接与标号 23 项。包含第三节的反向对照、非正规二阶矩阵上的 R6 与 R10、R11 的实移、截断 Jensen 吸收、两热时反演以及反射多项式。有限复算不验证同史输入、无限维极限或统一解析盘。
