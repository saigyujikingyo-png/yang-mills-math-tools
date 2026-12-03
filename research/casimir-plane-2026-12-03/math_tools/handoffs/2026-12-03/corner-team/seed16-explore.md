# 一整条法向线的时间表，用面内电转移分离首层

本文使用普通四维各向同性 \(SU(2)\) Wilson 作用，固定 \(\beta\ge2\)。空间周期 \(L_x,L_y,L_z\) 均为偶数且至少四，记 \(L=L_y\)。时间先取任意偶圆 \(N=2M\ge4\)，也可在每个空间盒取时间真空。固定 z 起点，\(p_{x,y,t}\) 表示 \(yz\) 面半迹。源与[原空间时间表](../forward-loss/README.md)相同，
\[
 F_{x,t}=(p_{x,0,t}-p_{x,2,t})/2,\qquad F_t(a)=\sum_x a_x F_{x,t}.
\]
允许复系数。支撑可取法向 x 的全部位置，任意子表只须补零。

## 1　结论

有限圆上记 \(\mathcal Z(a)=\sum_{j=0}^{M}E[F_j(a_j)\mid X_0,X_M]\)，条件为两张完整时间片。时间真空上记 \(\mathcal Z(a)=\sum_{j\ge0}P^j F_0(a_j)\)，P 为真空条件转移。以上两种范数平方都是原时间反射 Gram，保留所有交乘。令 \(S=\sum_j\|a_j\|_{\ell^2_x}\)。

1. 若 \(S<\infty,\ \|a_0\|_2\ge\alpha S,\ 0<\alpha\le1\)，存在下面显式的 \(L_*(\beta,\alpha)\)、\(b(\beta,\alpha)>0\)，使
\[
         L\ge L_*(\beta,\alpha)\quad\Longrightarrow\quad
                     \|\mathcal Z(a)\|\ge b(\beta,\alpha)S .         \tag{1}
\]
不计法向长度、第三轴长度、未来项个数和时距上限。允许首层范数为 1，未来任意多层范数和有固定上端。试词只在第零片读一个面函数的空间 Fourier 组合。
2. 任意固定互异非负整数时间表 \(\mathbf t\)，有限圆要求 \(\max t_i\le M\)。当 L 大于只依赖 \(\beta,\mathbf t\) 的阈值时，存在与整条线长度无关的 \(b_{\mathbf t}>0\)，使 \(\|\mathcal Z(a)\|\ge b_{\mathbf t}S\)。在普通空间立方盒，结合[有限面表的字符证明](../forward-rank/CHARACTER.md)与[有限圆版本](../forward-rank/CIRCLE.md)，对全部边长都成立。在时间真空得到
\[
            A=Z^*Z\succ0,\qquad H=Z^*PZ\preceq(1-\eta)A ,
            \quad Z a=\mathcal Z(a),\quad\eta=\eta(\beta,\mathbf t)>0 .
                                                                    \tag{2}
\]
3. 单独使用时距 0，(2) 对**所有**上述长方体成立，无需 L 足够大。本文常数随耦合变差，未证 \(\beta\to\infty\) 的统一收缩。

证明的关键是沿 y 作物理转移。一次配对里保留同一条电边两个插入的接触项。其余部分在 y 动量中是 Stieltjes 变换，测度的总量由局部交换子控制。用有限个 y 频率消去绝大部分变换后，接触项直接检测首层。普通周期格沿对角线反射时，远缝含半周期平移，见[原几何](../odd-seam/SEAM.md)。以下只沿坐标轴切分。

## 2　电面插入、逆一步与定义域

以 y 为转移轴，片上坐标为 x、z、原时间 t。记 \(e=(x,z,t)\) 为正向 z 边，沿 y 跨一步形成要读的面。用 Haar 概率，令
\[
 T=m K\Pi m,\qquad K=\bigotimes_e K_e,\qquad
 K_e(u,v)=e^{\beta u\cdot v},\qquad Z_y=\operatorname{Tr}T^L .
\]
K 的张量积包括片上全部边。m 为片磁权正平方根，\(\Pi\) 为顶点规范投影。T 限于物理空间。每个中心卷积与顶点投影对易，m 规范不变。T 在此空间严格正且有光滑核。每个非零本征向量光滑。时间有限时所有片空间都是有限个紧群的乘积。

记 \(\chi_j\) 为维数 \(j+1\) 的角色，\(p=\chi_1/2\)。单边中心卷积的本征值和对数导数为
\[
 b_j=\frac{2I_{j+1}(\beta)}\beta,\qquad
 D_j=\frac{b'_j}{b_j}=\frac j\beta+\frac{I_{j+2}(\beta)}{I_{j+1}(\beta)}
                    \in[0,1+j/\beta].
\]
Haar 角积分给第一式。也可将 \(b_j\) 写成正常数乘 \(\beta^j\int_{-1}^1 e^{\beta v}(1-v^2)^{j+1/2}dv\)，对数导数余项即区间内正倾斜的均值。正级数给 \(b_j\ge(\beta/2)^j/(j+1)!\)。

取实试验 \(\phi=p\) 或 \(g_j(p)=e^{-\beta p}\chi_j(p)\)。把电核中 e 的因子换成 \(e^{\beta p}\phi(p)\)，所得单步带源转移记 \(B_e^\phi\)。定义 \(D_e^\phi\) 只在 e 的表示指标 k 上取乘子
\[
             D^p(k)=D_k,\qquad
             D^{g_j}(k)=\frac{\mathbf1_{k=j}}{(j+1)b_j} .
\]
写 \(m_e\) 为 m 中含 e 的至多四个面因子的积。光滑函数上有
\[
 E_e^\phi=m^{-1}D_e^\phi m=m_e^{-1}D_e^\phi m_e,\qquad
                 B_e^\phi=T E_e^\phi=(E_e^\phi)^*T .                \tag{3}
\]
这里 \(E_e^\phi\) 是局部算子。跨 y 的规范键只在 \(\Pi\) 中积分。不同 e 的 D 乘子互相对易，包括不同类型作用于同边的情况。

**加权 Hilbert–Schmidt 界。** 设
\[
 A_p=6e^{4\beta},\qquad A_j=e^{4\beta}(2/\beta)^j j!,
 \qquad U_p=1,\quad U_j=e^\beta(j+1).
\]
下标 j 代表 \(g_j\)，\(U_\phi\) 是一致范数上界。则
\[
 \|E_e^\phi T^{L/2}\|_{\rm HS},\
 \|(E_e^\phi)^* T^{L/2}\|_{\rm HS}
                       \ \le\ A_\phi\sqrt{Z_y}.                    \tag{4}
\]
对 \(g_j\) 用 \(b_j\) 下端和 \(\|m_e^{\pm1}\|_\infty\le e^{2\beta}\)。对 p，单边三球拉普拉斯在 k 次球谐上本征值为 \(-k(k+2)\)，故
\(\|D_e^p u\|_2\le\|u\|_2+\beta^{-1}\|\nabla_e u\|_2\)。
固定右端片，正核 \(T^{L/2}(X,Y)\) 左端 e 只出现在四个半磁面和一个电面。每个半迹沿单位三球梯度至多 1，故逐点
\[
 |\nabla_e T^{L/2}|\le3\beta T^{L/2},\qquad
 |\nabla_e (m_e^{\pm1}T^{L/2})|\le5\beta m_e^{\pm1}T^{L/2}.
\]
可在未积掉中间片和规范键之前逐项估计。先按左片积分再按右片积分，得 (4)。证明没有将整个 m 的条件数带入体积估计。

## 3　沿 y 的精确矩与接触项

初取实系数的电边表，令 B、E 分别为式 (3) 的相同线性组合。记 T 的正本征值为 \(s_i\)。对两个相同的表，y 距离 n 的虚拟矩为
\[
 C_n^*=Z_y^{-1}\sum_{i,k}s_i^{L-n-1}s_k^{n-1}|B_{ik}|^2,
                   \qquad -1\le n\le L+1 .                         \tag{5}
\]
在 \(1\le n\le L-1\) 它就是真实矩 \(C_n\)。星号只指同一谱式的延拓。两种不同表取极化，以下实对称矩阵可复化。由 (3)，\(B_{ik}=s_i E_{ik}\)，于是
\[
 \begin{split}
 C_{-1}^*&=\operatorname{Tr}(T^L E^*E)/Z_y,\quad
 C_1^*=\operatorname{Tr}(T^L EE^*)/Z_y,\\
 C_0^*&=\operatorname{Tr}(T^L E^2)/Z_y .
 \end{split}
\]
这些式子按光滑本征向量的二次型求和。前两项由 (4) 有限，中间幂用 Hölder 或 Cauchy。故无须估计无界逆转移的裸算子范数。

若两个插入在同一 y 步而电边不同，真实双插入核恰为 \(T E_e^\phi E_f^\psi\)，因为电核是逐边乘积。因而矩阵
\[
              \mathcal N=C_0-C_0^*                                  \tag{6}
\]
只在**完全同一条**电边上有条目。其绝对值至多 \(U_\phi U_\psi+A_\phi A_\psi\)。对同类型对角项，(5) 给 \(C_0^*\ge0\)，故还有单侧上端 \(\mathcal N_{\phi\phi}\le U_\phi^2\)。另一方面，\(C_{-1}^*-C_1^*\) 的二次型来自 \(\operatorname{Tr}T^L[E^*,E]/Z_y\)。若 e、f 不相同且不共磁面，则 \((E_e^\phi)^*\) 与 \(E_f^\psi\) 在光滑函数上对易。两者即使都读取某些其他边，也只对这些边作乘法。极化后相应条目为零。每个条目的绝对值至多 \(2A_\phi A_\psi\)。对于同向 z 边，给定 e 只有本身和 x、t 方向各两个邻居，故固定类型的二次型上端为 \(10 A_\phi^2\) 倍系数平方和。

对于非零格频率 \(\eta=2\pi k/L\)，令 \(u=2-2\cos\eta\)。有矩阵等式
\[
 \sum_{n=0}^{L-1} e^{in\eta} C_n
      =\mathcal N+\int_{[0,\infty)}\frac{d\mathcal W(s)}{s+u},
 \qquad \mathcal W\succeq0,\quad
 \int d\mathcal W=C_{-1}^*-C_1^*.                                   \tag{7}
\]
确实，将 (5) 的每对不同本征值按比值 \(x=s_{\rm small}/s_{\rm large}\) 合成 \(x^n+x^{L-n}\) 乘正权。等能项在非零频率消去。有限几何和的乘子是
\[
      \frac{(x^{-1}-x)(1-x^L)}{u+x+x^{-1}-2}.
\]
分子正好是该对的负一步与正一步之差，取 \(s=x+x^{-1}-2\)。对任意表都得到同一按谱对求和的正矩阵测度。两份单位系数的 \(\phi,\psi\) 表之间，交叉测度总变差至多 \(10 A_\phi A_\psi\)，由每个谱集合上的 Cauchy 再跨分割求和。特别允许两表在不同原时间 t。

## 4　删一个面迫使某个接触项非零

对完全同一条 y 电边，记 \(N_j=\mathcal N(g_j,p)\)。从原作用去掉此**一个**面 \(e^{\beta p}\)，写
\[
 R=E[e^{-\beta p}]\ge e^{-\beta},\qquad
 H_j^0=E[e^{-\beta p}\chi_j(p)]/R,\qquad H^0_{-1}=0,\quad H^0_0=1 .
\]
由 (3)，\(D_e^{g_j}D_e^p=D_jD_e^{g_j}\)，所以
\[
 N_j=R\{(H^0_{j-1}+H^0_{j+1})/2-D_j H_j^0\}.                       \tag{8}
\]
这是单面可读量，不需要真空波函数。令 \(h_j=(j+1)b_j/b_0\)。角色乘积给 \(2D_j h_j=h_{j-1}+h_{j+1}\)，初值同上。这是只保留一面自身作用时的角色矩。

另一方面，去掉一面后，给定其他原链接，目标四边相互独立。没有其他基本面同时读取两条目标边。每边条件热浴场模至多 \(5\beta\)。k 次表示的热浴矩阵是一个酉表示矩阵乘 \(I_{k+1}(b)/I_1(b)\)，其中 \(0\le b\le5\beta\)。相邻 Bessel 正级数比较给 \(I_{k+1}(b)/I_k(b)\le b/[2(k+1)]\)。沿四边相乘取迹得
\[
 |H_j^0|\le(j+1)\left[\frac{(5\beta/2)^j}{(j+1)!}\right]^4,\qquad
 h_j\ge e^{-\beta}\frac{(\beta/2)^j}{j!}.
\]
取 \(d=\lceil16\beta\rceil\)，有
\[
 |H_d^0|/h_d\le(d+1)^{-3}
 \left[e^{1/16}\frac{625 e^3}{8\cdot16^3}\right]^d<1/2.
\]
用 \(d!\ge(d/e)^d\) 即可。对于 \(0\le j<d\)，\(D_j\le17\)。式 (8) 给
\(|H_j^0-h_j|\le36^j e^\beta\max_{i<d}|N_i|\) 至 \(j=d\)。从 j=0、1 出发，用 \(34+1/36+2/36<36\) 归纳。因此
\[
 \boxed{\displaystyle
        \max_{0\le j<d}|N_j|\ge
                \delta=\frac{e^{-2\beta}}{2d!}(\beta/72)^d>0 .}       \tag{9}
\]
同一圆上所有位置共用一个 j。也可以保留全部 d 把词。本节不假设 \(N(p,p)\) 单独有固定符号。

## 5　有限频率消去 Stieltjes 余项

选任意 J 个不同节点 \(u_i\in[1,3]\)，令
\[
      w_i=\frac{u_i^{J-1}}{\prod_{k\ne i}(u_i-u_k)} .
\]
对 \(s\ge0\)，部分分式直接给
\[
  \sum_i w_i=1,\qquad
 0\le\sum_i\frac{w_i}{s+u_i}
          =\frac{s^{J-1}}{\prod_i(s+u_i)}
          \le\frac{1}{J}.                                         \tag{10}
\]
最后用 \((s+1)^J\ge J s^{J-1}\)，J=1 时以连续值解释。只需在真实网格上测这些节点。把 \([\pi/3,2\pi/3)\) 切为 J 个等长小区间，各取左半段的格频率 \(\eta_i\)。由于 \(du/d\eta\ge\sqrt3\)，排序后
\[
 u_k-u_i\ge(k-i)/(2J)\quad(k>i),\qquad
                  \sum_i|w_i|\le\Lambda_J=(12J)^{J-1}/(J-1)! .
\]
当 \(L\ge24J\)，每段有至少 \(L/(12J)-1\ge L/(24J)\) 个节点，故可形成至少 \(L/(24J)\) 组不相交的 J 点表。每组的权分别按 (10) 算。无需 L 被任何新数整除。

### 5.1　原片上的 Fourier 与响应

取单位归一，
\[
 p_{\xi,\eta,t}=(L_x L)^{-1/2}\sum_{x,y}e^{i(\xi x+\eta y)}p_{x,y,t},
 \qquad
 F_{\xi,t}=L_x^{-1/2}\sum_x e^{i\xi x}F_{x,t}.
\]
对 \(g_j\) 同样定义 \(g_{j;\xi,\eta,t}\)。固定 \(\xi\) 后，沿 x 的权二范数为 1。定义
\[
 K_p=U_p^2+11A_p^2,\quad
 K_g=\max_{j<d}(U_j^2+11 A_j^2),\quad D=10 A_p\max_{j<d} A_j .
\]
在 \(u\ge1\) 的网格，(6)–(7) 给
\(\|g_{j;\xi,\eta,0}\|_2^2\le K_g\)。另有
\[
 \|F_{\xi,0}\|_2^2
   =\frac1L\sum_\eta\sin^2\eta\,\|p_{\xi,\eta,0}\|_2^2
   \le K_p.                                                       \tag{11}
\]
零频和交替频的系数正好为零，其余用 \(\sin^2\eta/u\le1\)。由平移正交，\(\|F_0(a)\|_2^2\le K_p\|a\|_2^2\)。这个界对任意 L 成立。

令 \(a_{t,\xi}=L_x^{-1/2}\sum_x e^{-i\xi x}a_{t,x}\)，\(S_\xi=\sum_t |a_{t,\xi}|\)。在有限圆上写
\[
 z_{\xi,\eta}=\sum_t a_{t,\xi} E[p_{\xi,\eta,t}\mid X_0,X_M],
 \qquad Z_\xi^2=L^{-1}\sum_\eta \sin^2\eta\,\|z_{\xi,\eta}\|^2 .
\]
不同空间动量正交，故 \(\|\mathcal Z(a)\|^2=\sum_\xi Z_\xi^2\)。只读零片，选 (9) 的 j。由 (7)
\[
 \left\langle g_{j;\xi,\eta,0},z_{\xi,\eta}\right\rangle
   =a_{0,\xi}N_j+\int\frac{dW_\xi(s)}{s+u},\qquad
                 \|W_\xi\|_{\rm TV}\le D S_\xi .                   \tag{12}
\]
对每个原时距 t，左端配对等于未条件化的配对。沿 y 切片，\(t>0\) 的边与零时边不同，接触项严格消失。每个 t 的余项在不同 y 频率上使用同一测度，故 (10) 可以逐层后合并。这里 \(\|\cdot\|_{\rm TV}\) 是总变差质量。

每组节点用 (10) 和 Cauchy 得
\[
   \delta |a_{0,\xi}|
       \le \Lambda_J\sqrt{K_g}
                \left(\sum_{i\ {\rm in\ group}}\|z_{\xi,\eta_i}\|^2\right)^{1/2}
            +D S_\xi/J .
\]
对不相交组取平均，用 \(\sin^2\eta_i\ge3/4\) 得
\[
    \delta|a_{0,\xi}|\le \Lambda_J\sqrt{32 J K_g}\,Z_\xi+D S_\xi/J .
\]
对 \(\xi\) 取二范数，利用 \(\|(S_\xi)_\xi\|_2\le S\)。取
\[
 \boxed{\displaystyle J=\max\{1,\lceil2D/(\alpha\delta)\rceil\},\quad
 L_*=24J,\quad
 b(\beta,\alpha)=\frac{\alpha\delta}{2\Lambda_J\sqrt{32JK_g}}.}      \tag{13}
\]
这证明 (1)。无需每个法向动量单独满足首项比例。对有限时间表，固定空间再令 N 沿偶数趋于无穷，真实反射矩收敛到真空矩，得到完全相同下端。对 \(\sum_t\|a_t\|_2<\infty\) 用 (11) 收敛后取极限，截去未来项只会提高首项比例。

## 6　去掉首层比例，保留每个固定时间表

记 \(B=\sqrt{K_p}\)，\(C=(K_p+319/(8\beta^2))^{1/2}\)。对任意 x 权 a，原时间方向的负一步矩满足
\[
                       v_{-1}(a)\le C^2\|a\|_2^2 .                 \tag{14}
\]
用[带投影的多项式逆一步](../../../../scalar/shear_charged_inverse.md)式 (1)–(2) 和[单面径向导数预算](../face-polynomial/WILSON.md)。其单个半迹的逆一步减一步至多 \(319/(4\beta^2)\)。本表各面互不共边，所有非空同坐标导数的交乘为零，面系数平方和为 \(\|a\|_2^2/2\)。原一步由平稳 Cauchy 和 (11) 支付。实虚系数分拆即可。

在有限时间圆上，用时间转移本征值 \(\lambda_i>0\) 及 \(x=\lambda_k/\lambda_i>0\)，以 \(\lambda_i^N/\operatorname{Tr}T_{\rm time}^N\) 作为 \((i,k)\) 的权，向量
\[
        u(i,k)=\sum_j x^j (F_0(a_j))_{ik}
\]
的平方范数恰为 \(\|\mathcal Z(a)\|^2\)，见[同圆谱式](../forward-rank/CIRCLE.md)。单独每一项乘 \(x^{-1/2}\) 后，平方范数用 \(2j-1\) 阶矩估计，\(j=0\) 用 (14)，\(j\ge1\) 用平稳 Cauchy，故 \(\|x^{-1/2}u\|\le CS\)。真空则用 P 的谱。若整体时距再增 r，仍留在同一允许半圆内，则 Jensen 给
\[
     \|x^r u\|\ge\|u\|\left(\frac{\|u\|}{CS}\right)^{2r}.           \tag{15}
\]
有限圆保留 \(x>1\)，没有把每一次移位当成收缩。

对固定表 \(\mathbf t=(t_1<\cdots<t_K)\) 给一个直接递归。单项取 \(\alpha=1\)，用 (13) 后移 \(t_1\) 步。多项时假设剩余子表已有下端 \(b'>0\)，令
\(\alpha=b'/[2(B+b')]\)。若 \(\|a_{t_1}\|_2<\alpha S\)，丢首项及三角不等式给 \(\|\mathcal Z\|\ge b'S/2\)。否则把全部时间先减 \(t_1\)，用 (13) 后以 (15) 加回。下端为
\[
     b_{\mathbf t}=\min\{b'/2,\ b(\beta,\alpha)
                      [b(\beta,\alpha)/C]^{2t_1}\}.
\]
面内周长阈值取所有已用阈值的最大值。单项时只取第二项。此处紧性只涉及时间表，没有把越来越长的空间向量看成一个紧集。

在立方空间盒，剩下 \(L<L_*\) 的法向位置数也有有限上限。每个 L 用[已证有限面表](../forward-rank/CHARACTER.md)第 5 节，\(F\) 每列两面正负相消，底层系数平方和只多因子 \(1/2\)。有限圆按[同一权的两端版本](../forward-rank/CIRCLE.md)第 2–3 节逐个面代入，取所有剩余 L 的最小值。因而对立方盒没有还需要检验的例外边长。这一补法同样允许 \(L_x\) 被 \(L_y\) 的某个固定有限值函数所界，\(L_z\) 任意。

## 7　时间真空的收缩

把 \(\mathbf t\) 与 \(\mathbf t+1\) 作并表，记前节给它的下端为 \(b_+\)。令 E 为每个 x 上时间多项式乘 \(1-X\) 并合并同幂的系数矩阵。它是固定的单射，最小奇异值 \(s_E>0\)。用 \(0\le P\le I\)，
\[
 A-H\succeq Z^*(I-P)^2 Z\succeq b_+^2 s_E^2 I,\qquad
 A\preceq K K_p I .
\]
这证明 (2)，可取 \(\eta=b_+^2s_E^2/(K K_p)\)。只在真空用这个算子序。

**只取时距 0。** 无须任何长度阈值。对两时片 \(t=0,1\) 上每个 \(p_{x,0,t},p_{x,2,t}\) 选一条 y 边，其 z 偏移为 \(x+t\bmod2\)。所有这些边两两不共作用面，因为沿 x 或 t 相邻时 z 偏移不同，同一层的两个 y 起点相隔二格。给定其他原链接后各边热浴独立。[单边条件方差](../angular-pairs/BARE.md)下端是 \(1/(36\beta^2)\)。于是
\[
  2\,a^*(A-H)a=E|F_0(a)-F_1(a)|^2\ge\|a\|_2^2/(36\beta^2),\quad
               \eta\ge 1/(72\beta^2 K_p).
\]
式 (11) 在这一步不可缺少，直接逐面三角会损失线长。

## 8　有限热圆的逆移项，时间尾按平方和计

这里仅补[全平面稿](../line-transfer/PLANE.md)的有限圆逆移。使用该稿 (1) 的 \(C_\beta\)，令 \(a_t\) 为整张 x、z 平面权。同第 6 节，将半圆内的时间表写成热跃迁向量
\[
    u=\sum_{t=0}^M x^t F_{a_t},\qquad
    v=\sum_{t=1}^M x^{t-1}F_{a_t}.
\]
每个 \(F_a\) 在此指时间转移基底里的矩阵元，内积权为 \(\lambda_i^N/Z_N\)。平面稿 (1) 及条件投影收缩分别给
\(\|v\|^2,\|xv\|^2\le C_\beta\sum_{t\ge1}\|a_t\|_2^2\)。对一切 \(x>0\)，\(2x\le1+x^2\)，故 \(\|x^{1/2}v\|^2\) 也有此界。首项沿用该稿的多仿射延拓，记 \(D_\beta=(1+4/\beta)^4-1\)。每根被导的边至多出现在两面，平方和用两项 Cauchy，原两格差的平方系数和为原表的一半。由热圆带荷逆一步，
\[
 \|x^{-1/2}F_{a_0}\|^2\le(C_\beta+D_\beta)\|a_0\|_2^2,\qquad
 \boxed{\displaystyle
 \|x^{-1/2}u\|^2\le(2C_\beta+D_\beta)\sum_{t=0}^M\|a_t\|_2^2 .}       \tag{16}
\]
最后一步仅将两部分范数相加，再对首层和余层的系数范数作 Cauchy。因而 (15) 与固定前缀递推也可直接用在有限时间圆，保留正反两类跃迁。时间表整体移动后须仍在同一闭半圆内。

## 9　复核和边界

运行[离线程序](seed16-explore.py)检查单面角色矩、接触递推、离散滤子、有限正转移的交叉矩和交换子稀疏性。只依赖 NumPy 和 SciPy，不需要场档。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/corner-team/seed16-explore.py

程序通过 102 组精确有理恒等式及 68 组离散频率网格。在五根二态边和相邻磁权的有限转移对照中，(7) 的最大误差为 \(9.8\times10^{-16}\) 以内，异边接触和非邻边交换子总量的最大绝对值各小于 \(2.5\times10^{-15}\)、\(10^{-16}\)。这组有限正矩阵只验证代数。按 (13) 在 \(\beta=2.299188,\alpha=1\) 的保守长度约为 \(10^{151.62}\)。[接触量优化稿](../line-transfer/CONTACT.md)另给两档更短的节点表。

公式 (13) 的阈值很大，仅用来证明体积一致性。对任意长 \(L_x\) 而 \(L_y\) 小且有界的长方体，多时间下端仍缺额外论证。删除单面给出的接触下端不足以推出耦合无关常数，也没有给任意多时间列共同的质量隙。这里使用真实坐标轴的电转移，未借用有限方环面对角远缝上的反射正性。
