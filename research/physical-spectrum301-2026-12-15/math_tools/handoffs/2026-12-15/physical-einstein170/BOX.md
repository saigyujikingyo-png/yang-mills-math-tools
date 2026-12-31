# 在同一平台上降低固定宽度的真盒费用

2026-12-17，EZ27–40。接 [EZ26](TABLE.md)。任意先固定整数 \(R_\circ\ge1\)，全部 \(1\le R\le R_\circ\) 可再省 \(\log X\)。全部 \(1\le R\le L/16\) 的原六次幂与 \(CR/L\) 逐场振幅同时保留。这里 \(C\) 可依赖 \(R_\circ\)，不声称其对 \(R_\circ\to\infty\) 一致。后文另给[宽度随格增长的版本](GROW.md)，后者改动小盒的逐场振幅上端。

## 1　要证明的量

固定 EZ17 的任一列 \(j\)，写 \(e=e_j,\ \ell=\log X,\ A=e/L^2,\ B=A/\ell\)。原限序可要求 \(\log L\asymp\beta,\ \ell=o(\beta)\)。对同批 \(j\) 用同一正 Markov 核把 \(z_j\) 变成 \(v_j\)，\(\sum v_j\le1\)。核保持真律，点规、全平移不变的输入仍不变。所有格子先固定，核均可用于光滑输入。结论为
\[
 \begin{aligned}
 &\|v_j-z_j\|^2\le C A,\qquad \|{\cal D}v_j\|^2\le C B,\\
 &\operatorname{osc}_{D_R(x)}v_j\le CR/L,\qquad
 \|Q_{D_R(x)}v_j\|^2
       \le C e(R/L)^6
       \begin{cases}\ell^{-1}&1\le R\le R_\circ,\\1&R_\circ<R\le L/16.\end{cases}
 \end{aligned}
 \tag{EZ27}
\]
**关键区别。** 低作用小盒的方差由原微分支付。高作用处以有小概率上端的真条件重抽抹去读数。只改一次会留下分块缝。五轮不同长方体使每一轮新缝上的代价由上一轮已经付过的更宽盒承担。

## 2　小作用条件双根

固定 \(r\ge1,\ d=D_r(x)\)，\(U,V\) 是给 \(d^c\) 后的条件独立双根，\(E_s(x)\) 表示基点在格点半径 \(s\) 盒内的所有面价之和。存在 \(\eta_r>0,\ C_r<\infty\)，对一切光滑点规不变 \(g\)，\(\beta\) 充分大，有
\[
 E\!\left[{\bf1}_{E_{r+3}(x;U),\,E_{r+3}(x;V)\le2\eta_r}
                    |g(U)-g(V)|^2\mid U_{d^c}\right]
 \ \le\ C_r P_d\!\left[\sum_{e'\in d}|{\cal D}_{e'}g|^2\right].
 \tag{EZ28}
\]
这里的 \(\mathcal D\) 已有 \(\beta^{-1/2}\)。上端对外场一致，左端没有除以两根落入小作用区域的概率。

**规固定与凸域。** 取顶点半径 \(r+1\) 的立方体，含 \(d\) 及所有触及 \(d\) 的面。该立方体的非 \(d\) 边连通外壳及 \(d\) 每个边界格点，因为每个边界点都有向外邻边。固定这张图的一棵树，仅用外场把树边规成一。每个严格内点再沿第一正方向选一边，直至正端壁为止，得到补全的树。后一步是壁上恒等的点规。给定选中的内树边后，其余内边仍以乘积 Haar 为参考，内树边积分为一。作用和 \(g\) 不变。前一步对外场作同一坐标变换，条件积分的比值不动。

每条非树边在该规中的值是基本回路的共轭。立方体可缩，回路可逐步以面交换和反向消去收缩。固定 \(r\) 时用面数有有限上端，故低作用时每条边的弦距至一为 \(O_r(\sqrt{\eta_r})\)，含外壳非树边。若该外场没有这种内填充，左端为零。否则取自由内边的单位元指数坐标，在一个固定小欧氏球积内工作。平坦点的条件作用 Hessian 是
\(\sum_p|\sum_{e'\in\partial p}\pm v_{e'}|^2\)，树边和外边扰动置零。若为零，整张立方体上的扰动无旋，沿路积分给顶点势，树边为零迫使势为常数，故矩阵正定。按连续性，先取小球积再减小 \(\eta_r\)，使所有低作用状态都在球积内，且球积中条件作用 Hessian 全部 \(\succeq c_r I\)。Haar 对数雅可比 Hessian 在其中有界，坐标微分与球度量一致可比。负对数权 Hessian 因此 \(\succeq c_r\beta/2\)。

凸域内 Neumann Poincaré 常数至多 \(2/(c_r\beta)\)。例如先在光滑凸域上对均值零本征函数积分 Bochner，得
\(\int|\mathcal L f|^2\ge (c_r\beta/2)\int|\nabla f|^2\)，边界第二基本型非负，再以光滑凸域从内逼近球积。若球积质量为 \(p\)，将双根事件放大至两根皆在球积，方差前乘 \(2p^2\)，条件微分积分去归一只损 \(p^{-1}\)。内树固定后对自由边微分的群架只作等距旋转，所以得到 EZ28。没有假设整只条件格只有一个井。

另对任一固定 \(r,\eta>0\)，以 \(S_d\) 记所有触及 \(d\) 的面价和。有
\[
 P_d\{S_d\ge \inf S_d+\eta\}\le C_{r,\eta}e^{-c_\eta\beta}.
 \tag{EZ29}
\]
在条件最小点积球取半径 \(1/\beta\)，由逐边力上端六，积分下端为 \(c_r\beta^{-3|d|}\exp(-\beta\inf S_d-C_r)\)，足够证明。EZ29 只处理两根作用差，任意外壁下 \(S_d\) 自身未必小。

## 3　一个长方体内的局部核

用 [RD19–24](../physical-rings166/DISTANCE.md) 及 [IR54–61](../physical-inner167/README.md)。先选固定 \(K\) 大到任意本节所选固定半径 \(m\) 有
\[
 \rho\{\exists y:E_m(y)>K\}=o(B/L^4).
 \tag{EZ30}
\]
确实 RD19 给 \(CL^4\exp(-\beta K/8+C m^4)\)。\(e\ge X^{-2}\) 及 \(\log L\asymp\beta,\ \log X=o(\beta)\) 允许先定 \(K\) 再定有限半径和最后的充分细格。下文省掉这项全场例外时，双根仍各有原边缘。

给本轮目标宽 \(r\)，取二幂 \(q\ge\max(16,r+4)\)，令 \(\eta=\eta_r\)。由 RD24 选固定 \(H\ge16\)，置 \(d_y=D_{Hq}(y)\)，
\[
 \mathcal C_y=\{E_{2q}(y)>\eta/2,\ E_{2Hq}(y)<2K\},
 \qquad P_{d_y}{\bf1}_{\mathcal C_y}\le e^{-c\beta}.
 \tag{EZ31}
\]
系数 \(\eta/2,2K\) 在 RD21 的内外门槛中使用。这里 \(H\) 可以依赖本轮固定 \(r\)。在大长方体内取任意一组网心 \(y\)，距其外壁至少 \(3Hq\)。以 \(D\) 表示长方体两端都在内部或闭壁上的边。设
\[
 a_y=\alpha(E_{2q}(y))\psi(E_{2Hq}(y)),\quad
 h=1-(1-\delta)\prod_y(1-a_y),\quad
 \delta=e^{-c\beta/4},\qquad
 K_D g=(1-h)g+h\,m_Dg,\quad
 m_Dg=P_D(hg)/P_Dh .
 \tag{EZ32}
\]
\(\alpha\) 从 \(\eta/2\) 到 \(\eta\) 光滑升零至一，\(\psi\) 从 \(K\) 到 \(2K\) 光滑降一至零。\(h\) 只读 \(D\)，\(\delta\le h\le1\)。本页所有长方体在裸格步中均有固定大小上端，故
\(P_D h^2\le 2\delta^2,\ |dh|\le C\)。
\(K_D\) 是正的保 \(\rho\) Markov 核，关于原律自伴，二次型在零与一之间。取若干个长方体，两两隔至少四格，故这些核及其外部共面邻域互不干扰，乘积记 \(\mathcal K\)。

若 \(g\) 在每只固定半径 \(m\) 上有 \(\sum_x\|Q_{D_m(x)}g\|^2\le C_m A\)，则
\[
 \|\mathcal K g-g\|^2\le C A,\qquad
 \|{\cal D}\mathcal K g\|^2\le
              2\|{\cal D}g\|^2+C(\beta^{-1}+\beta\delta)A .
 \tag{EZ33}
\]
前者用可交换正收缩及 \(\langle g,(1-K_D)g\rangle\le\|Q_Dg\|^2\)，各块取不同中心的固定半径包盒。后者按 IR61，内边附加项为 \(-({\cal D}h)(g-m_Dg)\)，外边为 \(-\sqrt\beta\,h\,m_D[(g-m_Dg)d_{e'}S]\)，仅共面外边非零。由 \(P_Dh^2/(P_D h)^2\le2\) 及力上端，平方附加费分别至多 \(C\beta^{-1}\|Q_Dg\|^2,C\beta\delta\|Q_Dg\|^2\)。其余核与相应微分交换并收缩，主项按逐根收缩。故初始微分平方 \(O(B)\) 经固定轮数仍为 \(O(B)\)。

另有 \(Q_{D_m(x)}\) 的范数及振幅在一轮后分别不超过原表相应半径 \(m+C\) 的范数及振幅。对范数，把扩大盒外的预测先过 \(\mathcal K\)，得到原盒外可测量，再用收缩。对振幅，同步远块的随机选择，近块只改扩大盒内部。因而固定轮数后仍有上述固定半径前提，也有 \(m\le L/32\) 时全宽度的原方差和振幅上端。较宽盒可用 EZ26 与第一项距离另付。

## 4　两类位置

本轮更新后记 \(g'=\mathcal K g\)。以 \(d=D_r(x)\) 取两份条件独立根。若 \(x\) 是某长方体的网心，称它为本轮中心。此时 \(d\subset D\)，所有其余核均与 \(P_d\) 交换，不会增加最终 \(Q_d\) 范数，只需核查 \(K_Dg\)。在双根都满足 \(E_{r+3}\le2\eta\) 时，按 EZ28 用 \(K_D g\) 的 \(d\) 内梯度支付。对同一 \(D\) 的不同 \(x\) 求和，内边重叠固定。不同 \(D\) 的内边互不交，按 EZ33 的单块内边公式即够。

若第一根 \(E_{r+3}>2\eta\)，则 \(E_{2q}(x)>2\eta\)，除 EZ30 外 \(h(U)=1\)。若第二根 \(E_{2q}(x;V)\ge\eta\)，则也有 \(h(V)=1\)，两值相同。否则 \(S_d(U)-S_d(V)>\eta\)，因为 \(E_{2q}\) 包含全部触及 \(d\) 的面。差为
\((1-h(V))(m_D g-g(V))\)。给 \(d^c\) 后，\(U\) 的高价事件按 EZ29 付 \(e^{-c'\beta}\)，另一因子只读 \(V\)，所以每个中心至多另付 \(C e^{-c'\beta}\|Q_Dg\|^2\) 及例外。交换两根同理。合计
\[
 \sum_{x\ {\rm 本轮中心}}\|Q_{D_r(x)}g'\|^2\le C B .
 \tag{EZ34}
\]

**已受保护的旧位置。** 令 \(r'\ge4Hq+r+10\) 固定。设 \(P\) 为任意位置集，已知
\(\sum_{x\in P}\|Q_{D_{r'}(x)}g\|^2\le C B\)。则
\[
                 \sum_{x\in P}\|Q_{D_r(x)}g'\|^2\le C'B .
 \tag{EZ35}
\]
具体地，略去与 \(d\) 不相交也不共面的核，它们与 \(P_d\) 交换。其余固定个近核依次作用，取固定更大盒 \(G\) 含 \(d\) 与全部近块，\(m=P_G g\)。设某步输入 \(f\)，前面的近核固定 \(m\) 且为收缩。写 \(\Delta f=f(U)-f(V)\)，由 [IR62](../physical-inner167/README.md)
\[
 \begin{aligned}
 \Delta K_D f={}&(1-h(U))\Delta f+
       (h(V)-h(U))(f(V)-m)\\
   &+h(U)(m_D f(U)-m)-h(V)(m_D f(V)-m).
 \end{aligned}\tag{EZ36}
\]
末行平方积分至多 \(C\delta^2\|Q_G g\|^2\)。中项若变化，必有某个读到 \(d\) 的 \(a_y\) 在至少一场上正，把 \(f(V)\) 移到该场至多多付一次 \(\Delta f\)。\(\mathcal C_y\) 只读本块，前面的核固定它及 \(m\)。故
\[
 E_\rho{\bf1}_{\mathcal C_y}|f-m|^2
  \le E_\rho{\bf1}_{\mathcal C_y}|g-m|^2
  \le 2\|Q_{d_y}g\|^2+2e^{-c\beta}\|Q_Gg\|^2 .
\]
最后一步先减 \(P_{d_y}g\)，再用 EZ31。若 \(a_y\) 读到 \(d\)，则 \(d_y\subset D_{r'}(x)\)。各项的个数有固定上端，故有限次迭代及按 \(x\) 求和给出 EZ35。这里跨缝项按已经得到的**更宽**真盒支付，无须假设条件方差可按内部单边分解。

## 5　五轮覆盖的实际几何

从末轮 \(r_4=R_\circ\) 倒推 \(r_3,\ldots,r_0\)，各取满足下一轮 EZ35 的 \(r'\)。每轮 \(a=0,\ldots,4\) 据 \(r_a\) 选 \(q_a,H_a\)，取 \(M_a=3H_a q_a+10\)。再正向取整数
\[
 b_{-1}=0,\qquad b_a=10(b_{a-1}+M_a+10).
\]
每轴按长度在 \(100b_4\) 与 \(200b_4\) 间的整段分圆，区分各轴的分点，不需整除。记 \(\delta_\nu(x)\) 为第 \(\nu\) 坐标至最近本轴分点的距离。设
\[
 P_a=\{x:\#\{\nu:\delta_\nu(x)\le b_a\}\le a\},
        \qquad P_{-1}=\varnothing .
 \tag{EZ37}
\]
对第 \(a\) 轮，选任意 \(a\) 根坐标轴各用一个分点及其两侧半径 \(b_{a-1}+M_a\) 的区间，余轴各用一整段两端削去 \(b_a-M_a\) 的中部。所有这样的积长方体同轮相隔至少四格。若两份选轴不同，至少有一轴的分点邻域与段中部相隔 \(b_a-b_{a-1}-2M_a\)。同一选轴的不同长方体在选分点或选中段的某轴分离。网心取每一长方体内离壁至少 \(M_a\) 的全部格点。

对 \(x\in P_a\setminus P_{a-1}\)，恰有 \(a\) 根坐标至分点距 \(\le b_{a-1}\)，其余 \(>b_a\)，所以是本轮中心。零轮直接用四根坐标都远离分点。EZ34 付这组，EZ35 付 \(P_a\cap P_{a-1}\)。各轮只承诺新的 \(P_a\)，最后 \(P_4\) 就是全部位置。于是
\[
 g_0=z_j,\quad g_{a+1}=\mathcal K_a g_a,\qquad
 \sum_x\|Q_{D_{R_\circ}(x)}g_5\|^2\le C B .
 \tag{EZ38}
\]
对整套分块做全平移平均得 \(v_j\)。由 Jensen 除以 \(L^4\) 后得 EZ27 小盒上端，较小半径按方差单调。原六次方界在 \(R\le L/32\) 用有限次半径扩大，\(R>L/32\) 用距离及 EZ26。全程每一轮用同一几何处理各列。

## 6　光滑互斥平台和条件熵

取 \(\Phi\) 在 \(v\le2/3\) 恒为零、\(v\ge3/4\) 恒为一的平滑台阶，按 [CF33](../physical-clock160/README.md) 使任意固定正次幂的 \(\Phi\) 和 \(1-\Phi\) 都光滑且 Lipschitz。置
\[
 w_j=\Phi(v_j),\quad w_0=1-\sum_{j\in\mathcal J}w_j,\quad
 h_j=\sqrt{w_j},\quad S_j=\operatorname{supp}w_j,\quad
 G_j=\{I=j,\ A=j,\ w_j=1\}.
\]
\(v_j\) 非负且和至多一，正号闭支撑互斥，补号各次幂也光滑。\(D\subseteq D_R(x)\)，记 \(d_D(f)=E_\rho f\log(f/P_D f)\)。对所有 \(j\in\mathcal J\)，
\[
 \boxed{\begin{aligned}
 &\rho(S_j\setminus G_j)+\rho(\{A=j\}\setminus G_j)\le C e_j,\quad
   \|{\cal D}h_j\|^2\le C e_j/(L^2\ell),\\
 &\operatorname{osc}_D w_j^p\le C_p R/L\quad(p>0),\\
 &d_D(w_j)+\|Q_D h_j\|^2
   \le C e_j(R/L)^6\left({\bf1}_{R\le R_\circ}/\ell+
                                  {\bf1}_{R>R_\circ}\right).
 \end{aligned}}\tag{EZ39}
\]
第一行用 EZ25–27 与固定台阶余量。方差和梯度直接按 Lipschitz 量传递，振幅同样。

对 \(R\le L/32\) 按 [FO17](../physical-fisher159/README.md) 逐纤维用
\(\operatorname{Ent}(w)\le C\operatorname{Var}(\sqrt w)+C(\operatorname{osc}w^{1/8})^8\)。
五次局部核的任意固定几何下，给 \(D_R(x)^c\) 的两场可用相同随机性，使输出只在 \(G=D_{R+C_*}(x)\) 内不同，\(C_*\) 为固定总半径增量。逐轮对外块同步，近块全收进新增半径即可。故在每条输入纤维先取振幅，再用随便一份输入的输出作参照，Jensen 和保真律给
\[
 E_\rho(\operatorname{osc}_{D_R(x)}v_j)^8
       \le E_\rho(\operatorname{osc}_{G}z_j)^8
       \le C e_j((R+C_*)/L)^8 .
\]
最后一步用 EZ25–26。\(R\le R_\circ\) 时额外两幂支付 \(\ell\)，其余 \(R\le L/32\) 足够。对更大盒，原 \(z_j\) 纤维不恒为端点的概率至多 \(Ce_j\)。其余纤维只有在 \(|v_j-z_j|\ge1/4\) 时最后台阶可能改变原端点。总概率 \(p\le C e_j/L^2\)。原端点为零时按条件失误率 \(p'\) 用 \(-\mu\log\mu\le p'\log(e_{\rm nat}/p')\)，其中 \(\mu\le p'\) 为条件均值、\(e_{\rm nat}=\exp(1)\)。端点一时费用至多 \(p'\)。积分再用凹性，\(p\log(e_{\rm nat}/p)\le C e_j\)，因 \(e_j\ge X^{-2}\)。这得到 EZ39，子集用条件熵、方差的单调性。补号的局部式以 \(\sum_{j\in\mathcal J} e_j\) 代 \(e_j\)，两场差至多涉及两个正号，梯度逐点至多一项，大盒例外取并集。若丢掉的原号仍都归入补号，补号总质量只保证 \(O(X^{-1/2})\)。

按 EZ17 和 \(p_j=\rho(A=j)\asymp1/X\)，\(\alpha_j=E w_j\asymp\rho(S_j)\asymp1/X\)。给预定小比例 \(\omega>0\)，只删 \(e_j>C_\omega X^{-2}\) 的列，保留至少 \((1-\omega)M\) 个原指标。令 \(f_j=w_j/\alpha_j,\ \xi_j=f_j\rho\)，则
\[
 \boxed{\begin{aligned}
 &\xi_j(S_j)=1,\quad \xi_j(G_j)\ge 1-C_\omega/X,\quad
 0\le f_j\le C X,\qquad D(\xi_j\Vert\rho)=\log X+O(1),\\
 &\beta^{-1}E_\rho|\nabla\sqrt{f_j}|^2+\sum_{e'} d_{e'}(f_j)
                     \le C_\omega/(X L^2\log X),\\
 &d_D(f_j)+\|Q_D\sqrt{f_j}\|^2
      \le \frac{C_\omega}{X}(R/L)^6
       \left({\bf1}_{R\le R_\circ}/\log X+{\bf1}_{R>R_\circ}\right).
 \end{aligned}}\tag{EZ40}
\]
全局熵下端用支撑，上端用密度。单边取 \(R=1\) 对 \(4L^4\) 根求和。这里常数仍可依赖 \(R_\circ\)。用 EZ39 求和，在 \(\mathcal J\) 上 \(h_j/\sqrt{p_j}\) 对原号的 HS 误差平方至多 \(C\)，总梯度平方至多 \(C/(L^2\log X)\)。逐列除以 \(\sqrt{\alpha_j}\) 归一后仍成立。未将正号结论延伸为全号无擦除的分配。

