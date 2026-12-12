# 一般中心轴的内域转移上界

保持 [GENERAL](GENERAL.md)、[TUBE (1358)–(1359)](TUBE.md)、[SLOPE (1366)](SLOPE.md) 的固定 \(G,z,J,H,\phi\)。对满足 (1359) 的任一全规不变可测内域 \(\mathscr X\)，允许在原核两侧各取域限制。记 \(B_{G,h},B_{H,h}\) 为 [STEP (1315)](../small-shape78/STEP.md) 的真转移，\(H\) 取同一表示的限制，电分母按 \(H\) 的概率 Haar 重新取。令
\[
    K_\pm(X,Y)=B_{G,h}(X,Y)
                  \exp\big[\pm(\phi(Y)-\phi(X))/h\big],\qquad
    K_{\rm s}=(K_++K_-)/2 .
\]
每种核可再只保留短电步。定义
\[
 \begin{split}
 \mathscr V(A)&=\tfrac Q2 w(t_A)^2-
                           \operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A),\\
 {\cal T}_H&=1_{\mathscr A}e^{\mathscr V/2}
                   B_{H,h} e^{\mathscr V/2}1_{\mathscr A}.
 \end{split}                                                       \tag{1370}
\]
这里 \(t_A\) 从内域底表 \(A\) 的任一指定根轴圈按 (1364) 读取。 \(\mathscr A\subset H^E\) 只保留有正体积横截纤维的表。右侧不再含原场的破缺坐标。

## 1　定向双线性型

对任意两个全表函数 \(f_1,f_2\)，存在同一变换给出的非负 \(H\) 物理函数 \(v_1,v_2\)，分别满足
\(\|v_j\|_2=\|1_{\mathscr X} f_j\|_2\)，且对 \(K=K_+,K_-,K_{\rm s}\) 同时成立
\[
 \boxed{\begin{split}
 |\langle f_1,1_{\mathscr X}\Pi K\Pi1_{\mathscr X} f_2\rangle|
 &\le e^{P(L)h^{11/15}}
        \sqrt{\langle v_1,{\cal T}_H v_1\rangle
                           \langle v_2,{\cal T}_H v_2\rangle}
        +e^{-c h^{-1/50}}\|f_1\|\,\|f_2\| .
 \end{split}}                                                      \tag{1371}
\]
拿掉 \(\Pi\) 也成立。

以下核对从 \(SU(N)\) 改为 (1350) 后全部几何依赖。未更改的有限维高斯配方及体积常数沿用 [第 78 轮 ENTRY](../small-shape78/ENTRY.md)。

* 首先作 [SHIFT (1331)–(1334)](../small-shape78/SHIFT.md)。每侧先取
\(F_j=(1_{\mathscr X}f_j)^\sharp\)，即沿站点规变平均模平方再开根。这个变换保二范数。异侧配方只在真实表示的实矩阵环境平移高斯特征，对 \(G\) 的类型没有要求。得到两个端乘子 \(e^{b(X)/2}\) 的普通真二次型。
* 标架坐标用 [TUBE (1363)](TUBE.md)。以 \(l\) 为所选极小点，\(k(l)\) 是 \(G^V\to\mathcal L^V\) 可测局部短截面的拼合。每片的坐标为 \(X=k(l)\cdot(e^pA)\)，\(p\in\ker D_A^*\)。其单射由极小点和短对数的唯一性给出。\(H\) 保持 \(\mathfrak m\)，(1362) 给 \(D_A\) 的全秩和相同逆界。因此 [JACOBIAN (1308)–(1314)](../small-shape78/JACOBIAN.md) 的微分、商体积和剩余规表示都成立。行列式的偶性用 \(C_\pi\) 共轭代替块反号，由 (1351) 它在整个 \(\mathfrak m\) 上反号而逐点固定 \(H\)。具体有
\[
 \begin{split}
    dX&=(j_G/j_H)^{E-V}{\cal J}(A,p)\,d\nu(l)\,dA\,dp,\\
    v_j(A)^2&=\int_{\mathscr D_A}
        (j_G/j_H)^{E-V}{\cal J}(A,p)|F_j(e^pA)|^2\,dp .
 \end{split}                                                       \tag{1372}
\]
这里 \(j_G,j_H\) 为概率 Haar 体积常数。\(d\nu\) 是概率商测度，\(dp\) 是横截正交 Lebesgue 体积，\(\mathscr D_A\) 限于 (1363) 在标准标架处的实际纤维。积分的精确含义见 (1313)，其等距性不收 \(H\) 的稳定子重数。
* 在 [STEP (1316)–(1323)](../small-shape78/STEP.md) 中，短步推出相对标架靠近基点所需的两条界正是 (1360) 和 (1363)。电步展开只用表示群乘积与三份正交分量
\(\mathfrak h^E,\operatorname{im}D_A,\ker D_A^*\cap\mathfrak m^E\)。磁端偶、奇分解也使用同一 \(C_\pi\)。这里 \(C_\pi^2=z\) 在原群居中。若表示可约，共轭在不同中心特征之间的非对角环境矩阵上未必为对合。证明只需表示群矩阵及其微分所张成的子空间，该空间中的每个元素都与表示的 \(z\) 对易，在它上面是正交对合。真实电步虽含完整矩阵环境，磁分解从不在那些额外的非对角块上使用。破缺规的体积按 (1321) 与近电步积分抵消，剩下每个 \(H\) 底表的真实核及每侧一个 \(e^{-F_b(A)/2}\)。
* [FREQ (1324)–(1330)](../small-shape78/FREQ.md) 对这里的实正交表示完全一样。尤其真实面微分右平凡化后仍为
\(u_i+T_i u_j-\operatorname{Ad}_{P_{ij}(A)}(u_j+T_j u_i)\)。
(1362) 给出 \(\Delta_A\succeq \mu^2 I\)，且最大面弦 \(\le C\delta=o(\mu^2)\)。所以
\[
      |F_b(A)-\operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)|
                  \le C R(A)^2/\mu^3 .
\]
最后用 (1368) 在 (1372) 内取 \(e^{b/2}\) 的逐纤维上端。各步乘性对数的费用依次不超过
\[
 P(L)\left(h^{71/75}+h^{251/300}+h^{89/50}+h^{11/15}\right).
                                                                    \tag{1373}
\]
头三项分别来自
\(\delta^2/(h\sqrt\theta)\)、\(\delta^3/(\mu^2 h^2)+V(h^2+\delta/\mu^2)\) 和 \(\delta^2/\mu^3\)。
因 \(h_0=h^{1/15}\)，所有项均为 \(o(h^{7/10})\)。所余大步尾由 \(\exp(P(L)-c\delta^2/h^2)\) 控制，证明 (1371)。

## 2　合并真实真空

记 \(\kappa=(h^2/V)^{1/3}\)，\(E_{\mathfrak g},E_{\mathfrak k}\) 为各自李代数三矩阵慢算子的谱底，内积从 \(\mathfrak g\) 限制。\(D_0\) 是 (1369) 的单色基频和，\(\Lambda_G=\exp(-\dim G\,D_0)\)。若内域的标量权满足
\[
   \tfrac Q2 w(t)^2
        \le Q\Phi_i(t)-\kappa(E_{\mathfrak g}-E_{\mathfrak k})
                                  -Q h^{7/10},
\]
则 (1369)、(1370) 和 [VACUUM](VACUUM.md) 的原 \(H\) 整表上端给
\[
     \|{\cal T}_H\|
        \le\Lambda_G
            \exp[-\kappa E_{\mathfrak g}-Q h^{7/10}+P(L)h^{11/15}].
\]
确实破缺表示提供 \(Q D_0\)，剩余群提供 \((\dim H)D_0\) 和 \(\kappa E_{\mathfrak k}\)，而 \(\dim H+Q=\dim G\)。把它代入 (1371)，加性尾在除掉 \(\Lambda_G\) 后仍为超幂小量，于是
\[
 \boxed{\qquad
    \|1_{\mathscr X}K1_{\mathscr X}\|
       \le \Lambda_G
               \exp[-\kappa E_{\mathfrak g}-(Q/2)h^{7/10}] .
 \qquad}                                                           \tag{1374}
\]
有无 Gauss 投影均可。常数 \(Q/2\) 可换为任一固定小于 \(Q\) 的正数，条件是 \(h\) 足够小。横向两圈的非阿贝尔成分和中心角均自由。这个内域结论本身没有建立外域或各中心扇区之间的谱分离。

## 3　保留每个跨根角

对单连通 \(G\)，还可取 \(\eta=\varepsilon h_0\)，其中 \(\varepsilon>0\) 固定充分小。在 [TUBE (1359)](TUBE.md) 的所有放大管中预留 (1352) 的小常数后，(1360)–(1364) 的证明只需 \(C\eta\le c\theta,\ \delta=o(\mu^5)\) 及 \(P(L)\delta/\theta^2=o(\eta)\)，故仍成立。此时用 [EXACT (A31)–(A32)](../small-coulomb79/EXACT.md) 的 \(B_\times(A)\) 替换 (1370) 的 \(Qw(t_A)^2/2\)。在 (1371) 的证明中只使用 (1369) 第一行保留所有跨根角，以 (A31) 代替 (1368)。同点的斜率和频率逐根相消。乘性对数费用中最后一项改为 \(P(L)\delta/\mu\)，故总费用可取 \(P(L)h^{251/300}\)。这个变体不使用 (1368) 和 (1369) 中将各角换成唯一均值角后的误差。
