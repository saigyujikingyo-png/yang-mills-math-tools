# 正角色投影在任意热时长的误差

沿用 [TRANSFER (1)–(2)](TRANSFER.md)，本页前两节允许 \(\beta>0\)。空间盒不变。以 \(P_j\) 表单根链接上不可约表示 \(j\) 的整组矩阵元空间投影，\(d_j,\chi_j,\mathcal C_j\) 分别为维数、角色、正 Casimir，常数表示的 Casimir 为零。记 \(\nu_n\) 为 (6) 中同一电缝的电表概率。各边标签在一条缝中可以同时读取。

## 1　给每个表示乘一个正系数

令 \(\tau\) 为给定酉表示的实正交化，实维 \(N=2\dim\rho\)。写
\(\Phi(g)=\operatorname{Tr}\tau(g)/N\)。取李代数单位球面上的均匀随机方向 \(X\)，令
\[
  M_*=\max_{|X|=1}\|d\tau(X)\|,\qquad
  c(r)={\cosh(M_* r)-1\over M_*^2},\qquad
  a_j(r)=E_X\,{\operatorname{Tr}\exp(i r\,dj(X))\over d_j}.
\]
\(M_*\ge1\)，因归一二阶矩为一。作以下实参数 \(r\ge0\) 的辅助卷积核
\[
 l_r(g)=z_\beta^{-1} e^{-\beta}
    E_X\exp\left[\frac{\beta}{N}
                 \operatorname{Tr}(e^{i r\,d\tau(X)}\tau(g))\right].
\]
写 \(k_\beta=\sum_j d_j b_j\chi_j\)。有
\[
 l_r=\sum_j d_j b_j a_j(r)\chi_j,\qquad
 |l_r(g)|\le e^{\beta c(r)}k_\beta(g),\qquad
 a_j(r)\ge\cosh(r\sqrt{\mathcal C_j/d}).                             \tag{25}
\]
第一式由指数正幂逐项分解 \(\tau\) 的复化张量幂。微分算子在该分解中也逐块作用。球面共轭不变性与 Schur 引理使平均在每块上为标量，系数 \(b_j\ge0\)。在固定 \(r\) 的有界区间，张量次数 \(m\) 的变换使绝对值至多增加 \(e^{m r M_*}\)，仍有阶乘分母。

第二式由于 \(d\tau(X)\) 为实反对称，奇次项不改变迹的实部。令 \(Y=i d\tau(X)\)，则
\[
 \operatorname{ReTr}[(e^{rY}-I)\tau(g)]
 \le\operatorname{Tr}(\cosh(rY)-I)\le c(r)\operatorname{Tr}Y^2=N c(r).
\]
这里用了正矩阵乘正交矩阵的迹上端和 \((\cosh(ru)-1)/u^2\) 随 \(|u|\) 不减。最后 \(X\) 正负对称，在方向及表示的特征值上取概率平均，\(i\,dj(X)\) 的二次矩为 \(\mathcal C_j/d\)，对 \(\cosh(r\sqrt x)\) 作 Jensen 即得第三式。该构造只用给定矩阵表示的指数，无须假设群上的 Wilson 卷积有任意正分数幂。

基本 \(SU(2)\) 在 \(\rho\) 为二维表示时记 \(j=0,1,\ldots\)，有
\[
 d_j=j+1,\quad b_j=I_{j+1}(\beta)/I_1(\beta),\quad
 \mathcal C_j=j(j+2),\quad M_*=1,\quad
 a_j(r)=\frac{\sinh((j+1)r)}{(j+1)\sinh r}.                          \tag{26}
\]
最后一式由单位李方向基本频率为 \(\pm1\)，在第 \(j\) 个对称幂中相加得到，在 \(r=0\) 连续延拓。

## 2　逐缝和多缝的定价

给定边集 \(J\) 及非负 \(r_e\)，以 \(K_{\boldsymbol r}\) 表在这些边上换成 \(l_{r_e}\) 的张量卷积，其余不变。对单条缝上的任一标签事件 \(D\)，令 \(P_D\) 为联合正交投影，定义
\[
 h_D=\inf_{\boldsymbol j\in D}\sum_{e\in J}\log a_{j_e}(r_e)
                                    -\beta\sum_{e\in J}c(r_e),\qquad
 T_D=Q^*P_D Q .
\]
对 \(p=1,2,\ldots,\infty\)，用 Schatten 范数有
\[
      \|T_D\|_p\le e^{-h_D}\|T\|_p,\qquad
                        \nu_n(D)\le e^{-h_D}.                     \tag{27}
\]
事实上 \(K P_D\preceq K_{\boldsymbol r}/\inf_D\prod a_{j_e}\)。两侧同时压上 \(\Pi\) 并夹以磁半权，由正算子本征值单调即可比较 Schatten 范数。辅助算子自身的核绝对值由 (25) 逐点被 \(e^{\beta\sum c(r_e)}T\) 的核控制。对整数 \(p\) 取 \(p\) 份核乘积的圆迹，取 \(p\) 次方根，再取极限给 \(p=\infty\)。真概率由 \(\operatorname{Tr}(T_D T^{n-1})/\mathcal Z_n\) 给出。不同缝上可有不同的事件，Schatten Hölder 给
\[
 {|\operatorname{Tr}(T_{D_1}\cdots T_{D_n})|\over \mathcal Z_n}
                 \le\exp(-\textstyle\sum_i h_{D_i}).
\]
空限制的费用指数取零。这里没有使用多条缝上任意投影乘积的迹非负。如果在一批缝上分别删除事件 \(D_i\)，依次作望远差，并用 \(0\preceq T-T_{D_i}\preceq T\) 及 (27)，原迹的相对误差至多 \(\sum_i e^{-h_{D_i}}\)。

例如 \(m=|J|\ge1\)，令 \(D=\{\sum_{e\in J}\sqrt{\mathcal C_{j_e}}\ge m\sqrt d\,x\}\)，可取
\[
 h_D\ge m\left[\min\left({x^2\over4\beta},{x\over2M_*}\right)
                                      -\log2\right].               \tag{28}
\]
取全部 \(r_e=\min(x/(2\beta),1/M_*)\)，用 \(c(r)\le r^2\) 和 \(\cosh u\ge e^u/2\) 即得。此处上端也可直接优化 (25) 的双曲函数。特别地，\(0<\epsilon<1\)，取
\[
 L=\log 2+\tfrac1m\log(n/\epsilon),\qquad
 H=2m\sqrt d\max\{\sqrt{\beta L},M_* L\},                            \tag{29}
\]
在 \(n\) 条缝上全都删除总量不小于 \(H\) 的部分，相对误差至多 \(\epsilon\)。若要逐边限阶，对 \(m=1\) 取 \(L=\log(2n|E|/\epsilon)\) 后并合即可。首值或任一有序本征值的一步变化也至多 \(\lambda e^{-h_D}\)，由 (27) 的算子范数和极小极大原理成立。

## 3　截断后的同参递推与反向不等式

取 \(P=I-P_D\)。在单缝频率基上，先按全部顶点规范平均取不变向量的标准正交基 \(\{v_i\}\)，每个向量有确定的链接表示表 \(\boldsymbol j_i\)，\(k_i=\prod_{e\in E} b_{j_{i,e}}\)。保留的初始矩阵为
\[
             (PBP)_{ij}=\sqrt{k_i k_j}\int \overline{v_i}M v_j.
                                                                        \tag{30}
\]
非物理空间上的零值无需列入。原 \(M\) 是所有空间面的同一片权，故矩阵半正定。任意正整数时间以普通矩阵乘法或二进制平方读出。平方时 \((A^2)_{ij}=\sum_k A_{ik}A_{kj}\)，不能只把 \(k_i\) 逐步乘方。只要始终使用同一投影，所得迹为 \(\operatorname{Tr}(PBP)^n=\operatorname{Tr}(T-T_D)^n\)。这是可认证的有限矩阵递推，不声称计算量小。

即使使用了完全准确的长段 \(B^\ell\)，再把每个段端点压到某个固定正交投影 \(P\)，对 \(n=\ell r\) 也有
\[
 \boxed{\quad
 v\ \le\ 1-\frac{\operatorname{Tr}(P B^\ell P)^r}{\mathcal Z_n}
                       \ \le\ r v,\qquad
 v=\operatorname{Tr}(I-P)\rho^E_n .}                                \tag{31}
\]
这里 \(P\) 允许不对易于各边标号或规范平均。对 \(P B^\ell P\) 在 \(P\) 的像内逐个单位本征向量用 \(x^r\) 的 Jensen 得左式。右式用 \(Y=B^\ell,\ X=B^{\ell/2}P B^{\ell/2}\)，有 \(0\preceq X\preceq Y\)。由正算子迹幂的切线不等式
\(\operatorname{Tr}Y^r-\operatorname{Tr}X^r\le r\operatorname{Tr}[(Y-X)Y^{r-1}]\)，得结论。切线可在 \(Y\) 的本征基逐项用标量凸性及 Jensen 证明。按热系综的真标号定价时，只乘实际受限的端点数 \(r\)。磁表以 \(T,\rho^M_n\) 代入同样成立。

## 4　可达规模和不得省去的局部维数

给定群有
\[
 \sum_{\sqrt{\mathcal C_j}\le y}d_j^2\le C(1+y)^d,\qquad
 \sum_j d_j^2 e^{-\sqrt{\mathcal C_j}/s}\le C s^d\quad(s\ge1).        \tag{32}
\]
给第一式一个粗秩证明。用有限个闭坐标小立方的内部覆盖紧群，在稍大坐标图内度量及 Haar 密度可作固定的上下比较。在每个小立方内细分边长 \(\asymp\delta/(1+y)\) 的小块。若低谱维数超过总块数，可取一非零低谱函数在每块上坐标均值为零。逐块 Poincaré 后相加，得
\(\|f\|_2^2\le C\delta^2(1+y)^{-2}\|\nabla f\|_2^2\le C\delta^2\|f\|_2^2\)，取 \(\delta\) 足够小矛盾。第二式在长度 \(s\) 的区间求和即可。

取 (29) 的 \(J=E\)。树定规把任何保留的有限线性组合单射到 \(g(E)=2V+1\) 条弦的函数。各树边矩阵元此时取在单位元，不增加其余各边的频率。因而保留维数至多
\[
                 e^{H/s}(C s^d)^{g(E)},\qquad s\ge1.              \tag{33}
\]
例如 \(\beta\ge1,\ \log(n/\epsilon)=O(V)\) 时可取 \(s=\sqrt\beta\)，得上端 \(C^V\beta^{d(2V+1)/2}\)。这是原格误差保证下的规模估计，仍随体积指数增长。

另一方面，任意正交投影 \(P\) 的像若包含在 \(\mathcal V_S\otimes\mathcal H_{\bar S}\)，\(\dim\mathcal V_S=D\)，则由 (31) 及 [CUT (17)–(18)](CUT.md)
\[
 \frac{\operatorname{Tr}(P B^\ell P)^r}{\mathcal Z_n}
 \le\operatorname{Tr}P\rho^E_n
 \le D\|\rho^E_{S,n}\|\le D C^V\beta^{-d(b(S)-4)/2}.                \tag{34}
\]
磁表把 4 换成 3。空间图中可取 \(S\) 为生成树、余图仍连通，从而 \(b(S)=V-1\)。例如第一轴正边取所有不跨缝且横向坐标不为 \((0,0)\) 的边。再取第一坐标零的整张横片上一棵树。在其它每张横片各取一条由 \((0,0)\) 到 \((1,0)\) 的边，接入尚未连接的顶点。共 \(V-1\) 条，连通。余图中非零横片各只缺一条横向边，仍连通，并由横向坐标 \((0,0)\) 的整条第一轴线相连。零横片上的每点还可通过第一轴的跨缝边接入。

因此当 \(\beta,L_*\to\infty\) 时，要保留任何固定正比例的原热迹，此森林的局部像空间维数的对数至少为
\((d/2-o(1))V\log\beta\)。给每条森林边分配固定的秩，或只保留 \(\sqrt{\mathcal C_j}=o(\sqrt\beta)\) 的频率，均令热迹比趋零。对真空，(34) 中的单片概率上端同样成立，因而也限制相应切分的 Schmidt 秩近似。此处是关于**局部像空间或乘积支撑**的限制。投到一个事先精确知道的全局真空向量，通常已经需要很大的局部像空间，不能由此推断全局低谱本身有指数多态。
