# 原层有多弱，能否调到强耦合

下面均为同一个 `fundedRun` 的真实原盒。可取中心竞争者，也可取 [AR](AR.md) 的任意 \(z\in J\)。记层 \(i\) 的 \(b=b_i,\ y=\log b,\ M=e^{(\log y)^2},\ t=M/\sqrt b,\ n=Rd_i,\ V=n^4\)。\(t\) 在本页只指掩膜阈值。记 \(a,\lambda\) 为 `clip.direct` 与 `clip.linear`，\(C_*\) 为 `paths`，\(\Lambda\) 为 `loopCap`。所有价格均用同层实际值。由 `Poetry`、`Fits` 及 `PathData.Bounds.metric`，
\[
 y\ge 500000,\qquad
 160/y\le16\lambda<a\le1,\qquad
 0<C_*\le y,\qquad \Lambda\le2M,\qquad M\le b^{1/100}.             \tag{D1}
\]
最后一项按 \((\log y)^2/y\) 在此范围单调下降即得。以下两个估计直接对所有层，包括 0 层成立，无需先取 \(i\to\infty\)。

## 1　每张实际面都集中

设 \(q_f\) 是原群中该层面乘积到一的归一化 Frobenius 距离。对每张面
\[
 \boxed{\quad
   \mathbb E\min(q_f^2,tq_f)\le y^3/b,\qquad
   \Pr(q_f>t)\le y^3/M^2,\qquad
   \mathbb E q_f\le \frac{y^{3/2}+y^3/M}{\sqrt b}.
       \quad}                                                     \tag{D2}
\]
特别是在全部已购入的层上，面实归一迹的期望接近一。这说明任何要求接近乘积 Haar 的小参数判据都不能直接在这些层中挑选。

证明。把标量从实际密度剥去，记所得函数为 \(f=e^{-\mathcal A}\mathcal G\)。
按 [原核输入](../../2026-12-12/physical-rg83/INPUT.md) 的气体预算
\(0<f\le e^{-\mathcal A+V w}\)，\(w=e^{-M^{1/5}}\)。这里 \(f>0\) 用真实 Wilson 启动和推前，气体上端仅按绝对权计。
正则项的绝对值至多 \(V\delta\)，\(\delta=b^{-11/10}\)，非底价路径项的绝对值至多 \(V P\)，取
\[
              P=2b C_*(t^3+t^4)+\Lambda t^2\le4C_*+1 .
\]
这是 `Vac/Caps` 中 `healthy_atom`、`volume_price` 的估计，最后用 (D1) 即得。保留底价中直接面，利用 \(a>16\lambda\)，按有符号方向平均后仍有
\[
       \log f\le V(w+\delta+P)
                 -\beta_i\lambda\sum_f\min(q_f^2,tq_f).
\]
反向，把每根原边限制在距单位 \(\le b^{-1/2}/4\) 的球上，所有面距 \(\le b^{-1/2}\)，无旗，气体为一。`Vac/Shelter` 给行平方与直接面总费用至多
\(6V(a+C_*^2)\)，小球乘积 Haar 的负对数至多
\(4V\dim_{\mathbb R}(G.\mathrm{Mat})(\log16+y/2)\)。
因此
\[
  w+\delta+P-V^{-1}\log\int f
     \le 2(1+4C_*+1)+1+6(a+C_*^2)
                    +4\dim_{\mathbb R}(G.\mathrm{Mat})(\log16+y/2)
     =\mathrm{Vac.fiat}\le y^2 .                                  \tag{D3}
\]
这里直接代入 `Offstage.price`，没有只从一个最终成立的引理倒推初层。归一密度 \(f/\int f\) 对概率 Haar 的相对熵非负，遂得
\(\beta_i\lambda\sum_f\mathbb E\min(q_f^2,tq_f)\le V y^2\)。
平移、带符号坐标置换使每面相同，\(\beta_i\ge3b/4,\ \lambda\ge10/y\)，得 (D2) 第一项。按 \(q_f\le t\) 与其补集分开即可得其余两项。

这个约束也区别于固定支持的普通强耦合展开。任取非零李代数方向所在的非平凡不可约表示分量，乘积 Haar 下该分量的面角色均值为零。即使忠实矩阵表示含平凡直和，(D1) 中的 `fiat` 已使 \(\dim_{\mathbb R}G.\mathrm{Mat}\le y/2\)。一张面上整个忠实归一实迹在乘积 Haar 下至多 \(1-1/\mathrm{repDim}\)，而 (D2) 和 \(q^2/2\le q\) 给出远小于 \(1/\mathrm{repDim}\) 的实际亏量。

## 2　也不能用极小惩罚把实际末步变成近均匀噪声

对每个 \(i<N\)，令 \(\gamma=\kappa\beta_{i+1}\) 为产生 \(X_i\) 的实际噪声强度。则
\[
                 \boxed{\ \gamma\ge 1900\,b_i/\log b_i .\ }       \tag{D4}
\]
这条下端由同一个推前密度的两种精确表达给出。取单位颜色 \(X\)，矩阵仍记 \(X\)，原规范为
\(-\Re\operatorname{Tr}X^2/\mathrm{repDim}=1\)。
取四分量 \(v=(1,-1,1,-1)/2\)，令
\(A_{x,\mu}=(-1)^{\sum_\nu x_\nu} v_\mu X\)。
边长为偶数。置 \(U_e(\theta)=\exp(\theta A_e)\)，记
\[
                 \mathcal H=-\partial_\theta^2
                                 \log\rho_i(U(\theta))|_0 .
\]

* 按真实噪声混合 (P7)，每个标签和细场给出的代价为
  \(\gamma\sum_e s(U_e(\theta)\widehat Q_e^{-1})\)。
  负对数的二阶导是后验下的平均代价二阶导减去一阶导方差。因 \(-A_e^2\) 正半定、预测器酉，单边二阶导至多 \(\gamma v_\mu^2\)。所以 \(\mathcal H\le V\gamma\)。可在固定有限格直接对输出变量微分，不对预测器分支取导。
* 在平坦场附近无旗且全部 kept，正则项的二阶导绝对值至多 \(V\delta/t^2\)，把 \(t A\) 放入 `dirBound` 后用同方向的一参数群即可。气体恒一。每面颜色的一阶变分是离散旋度，六面平方总和按每站点为
  \(4\sum_{\mu<\nu}(v_\mu-v_\nu)^2=16\)。
  直接项给 \(16V\beta_i a\)，行平方的二阶变分非负，三、四次项无二阶项。每个 loop 槽一阶变分范数至多 2，两个槽求两次导给每站点绝对值至多 \(8\Lambda\)。沿带符号置换，直接平方和不变，槽的绝对上端也不变。所有级数用指数价格及固定格有限方向微分，或用面颜色 \(O(|\theta|)\) 对二阶差商直接支配。

比较即得
\[
            \gamma\ge16\beta_i a-8\Lambda-\delta/t^2
                     \ge1920 b/y-16M-b^{-1/10}/M^2 .
\]
由 (D1) 得 (D4)。先挑极小固定 \(\kappa\)，再让存在性定理买足时钟时，这个限制依旧成立。这个论证没有排除把第零层**继续**作新的长距离积分后出现强耦合。十月给出的 `Jewel.query` 有 \(m<N\)，从 \(m+1\) 走到 \(m\)，并不含从 \(0\) 再走一步的估计。

## 3　真实调参的平坦场读数

还能不经活动的编号，几乎精确地从物理原层读出它的 \(\beta_i\)。在层 \(i\) 上取两根同向边 \((0,0),(x,0)\)，各沿上述同一颜色 \(X\) 左乘。在全一场定义
\[
 H_i(x)=\partial_{(0,0)}\partial_{(x,0)}(-\log\rho_i),\quad
 {\cal B}_i=-\tfrac12\sum_x \operatorname{lift}(x)_1^2 H_i(x).
\]
这里横向坐标取轴 1，\(\operatorname{lift}\) 是分量最短整数代表，正负半周期的平方没有歧义。存在只依赖原历史的 \(C,c>0\)、固定整数 \(A\)，令 \(B=\lceil y^2\rceil\)，则
\[
 \begin{split}
       |{\cal B}_i-\beta_i|&\le C b^A e^{-c n/B},\\
       \sum_{\operatorname{dist}(0,x)>D}
           (1+\operatorname{dist}(0,x)^2)|H_i(x)|
                          &\le C b^A e^{-c D/B}.                  \tag{D5}
 \end{split}
\]
用周期最大距离或格路距离仅改变常数。特别可在 \(D=C_q B\log b\) 截断，增加 \(O_q(b^{-q})\) 的误差。该截断只限两个微分位置，背景仍是**完整平坦场**。

证明。平移不变性把 \({\cal B}_i\) 改写为所有有序同向边对的加权和再除以 \(V\)。对逐项支集用下述恒等式。设一项的二阶矩阵为 \(H_{ef}\)，两个方向均取 0，\(u_e\) 为这项局部坐标中边起点的第 1 分量。若该矩阵湮灭常量方向，则
\[
      -\tfrac12\sum_{e,f}(u_e-u_f)^2 H_{ef}
                           = \sum_{e,f}u_e H_{ef} u_f.            \tag{D6}
\]
支集在锚点十分之一周期内时，所有差的平方都是真实最短差的平方。

正则项在这种支集上确实湮灭常量。只在方向 \(X\) 的交换一参数子群内作微分。在局部支集上给站点赋该点第 0 坐标乘 \(X\) 的规变，即在所有第 0 向边上平移同一常量，其他方向不变。该规变可任意补到全环，局部读边的两端均在支集中。对任意原有同色微扰，这个平移不改变该项，故混合导数为零。(D6) 右侧又是锚点仿射场的二阶变分，恰由 `Activities.RegularFamily.vanish` 为零。这个消项使用了真实复位的仿射规约。

路径项按覆盖格上的每项展开，行平方展开成两槽。不取周期最短代表，先取各槽的实际覆盖格坐标差。二阶项全是离散面旋度的双线性式，因平坦时曲率为零，路径共轭的微分乘零。它们逐项湮灭常量。(D6) 的仿射场使 \(01\) 面旋度恒为单位颜色的正或负，其他为零。直接项加全部行平方按 `metric_zero` 给每站点恰为 \(\beta_i\)，loop 由 `loop_jets` 的零阶和为零。带符号坐标置换只改面方向和符号，不改这个和。

最后核实两类尾。正则项支集 \(P\) 的覆盖数 \(m\) 给 \(\operatorname{diam}P\le(2B+1)m,\ |P|\le(2B+1)^4m\)。逐边二阶导至多 \(c_\alpha/t^2\)，同色方向的混合左导即所需导数。将 \(|P|^2(1+\operatorname{diam}P^2)\) 乘入，非 `Nonwrapping` 项必有 \((2B+1)m\ge n/10\)。每锚点用一半支集指数吸收 \(m\) 的多项式，另一半给 \(e^{-c n/B}\)。超距尾把 \(n/10\) 换成 \(D\)。原支集指数单调且初值严格正。路径项的两面坐标差由总路径长加固定常数控制。只有长度至少 \(n/2-O(1)\) 才可能改动覆盖差的平方，至少 \(D-O(1)\) 才落入超距尾。用一半宽度吸收长度平方，另一半给指数，因 \(\mathrm{width}\ge10/y\)，(D5) 的界足够。截断行的条件在全一场附近恒开。以上也说明所有求和次序合法。

若 \(i<N\)，记在真实 \(X_i=1\) 下，细层与预测标签的后验分布为 \(\pi_i\)，即在原分布上乘全部输出取一的噪声权再归一。令
\(j_x=\partial_{\theta}s(e^{\theta X}\widehat Q_{x,0}^{-1})|_0\)。
两根不同边的固定标签代价无混合导，故有精确式
\[
          {\cal B}_i=\frac{(\kappa\beta_{i+1})^2}{2}
                   \sum_x \operatorname{lift}(x)_1^2
                           \operatorname{Cov}_{\pi_i}(j_0,j_x).   \tag{D7}
\]
(D5)–(D7) 把原调参的一部分变成平坦背景上可局部截断的真实二点响应。不能由此把两个不同周期的 \(\pi_i\) 认作局部相同，也不能把全一背景换成普通粗场平均。
