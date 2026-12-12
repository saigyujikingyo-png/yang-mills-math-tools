# 对整段热时间的端点响应分离

取 [STRIP §1](../grid-innovation/STRIP.md) 的两缝及中段粗图 \(\mathcal Q_0\)，两端读数 \(f,g\) 各自只读内、外补弧，均有界。先取基本 \(SU(2)\)。在该粗图每条直边乘积 \(Q_j\) 上独立右乘时间 \(t\) 的三球热核，得 \(Y_t\)，其律记为 \(\nu_t\)。用 [ORTHOGONAL §2](../grid-innovation/ORTHOGONAL.md) 的记号
\[
                     m_t^f(y)=E[f\mid Y_t=y]
\]
及下文相同的 \(g\)。这里没有预先指定 \(Q\) 的外部条件律，先在原场抽取 \(Q\)，再加热噪声。

## 1　时间和尺度

记 \(\Lambda_\beta=\log(2+\beta)\)，取 \(s\ge4\)，参数 \(u\ge1\)，满足
\[
              s^{16}u^2\le c_*\beta,\qquad
              s^{12}u^3\Lambda_\beta\le c_*\beta,\qquad
              \beta s^{5/2}\sqrt u=o(b),\qquad b=o(L).              \tag{91}
\]
\(c_*\) 是充分小的固定常数。置 \(t_*=s^2u/\beta\)。例如 \(b=\lceil\beta^4\rceil\)、\(s\le c\beta^{1/16}\) 可取 \(u=1\)。固定 \(s\) 时 \(t_*\) 可以达到 \(c_s\beta^{-2/3}\Lambda_\beta^{-1/3}\)。

将每条粗边按其两个端点时刻的中点，依所属切口的向外坐标分成前半 \(\mathcal I\)（中点不超过 \(b/2\)）和后半 \(\mathcal O\)。对任意固定 \(p>0\)，在整个 \(0\le t\le t_*\) 一致地有
\[
 \begin{split}
 E|\operatorname{Cov}(f,g\mid Y_t)|
       &\le \|f\|_\infty\|g\|_\infty o_R(a^p),\\
 \sum_{j\in\mathcal O}\int|\nabla_j m_t^f|^2\,d\nu_t
       &\le \|f\|_\infty^2 o_R(a^p),\\
 \sum_{j\in\mathcal I}\int|\nabla_j m_t^g|^2\,d\nu_t
       &\le \|g\|_\infty^2 o_R(a^p).
 \end{split}                                                       \tag{92}
\]
这里的一致指确定参数的共同上端，不对一条热轨道的所有时刻同时要求场事件成立。式 (92) 的两组梯度是对观测 \(y\) 作真后验导数。它们可将 [DEFICIT (15)](../grid-innovation/DEFICIT.md) 的早期两组自配对下端读成每个端点各自损失的全部能量，见第 6 节。

## 2　单位三球热核的两个局部估计

对 \(k_t\) 使用生成元 \(\Delta/2\) 和概率 Haar。存在固定局部阈值 \(r_*,t_{\rm loc}>0\)，使 \(0<t\le t_{\rm loc}\)、\(|z|\le r_*\) 时
\[
      \nabla_z^2[-\log k_t(e^z)]\succeq(2t)^{-1}I,\qquad
      P\{d(\eta_t,1)>r\}\le C e^{-cr^2/t}
             \quad (0<r\le r_*,\ \eta_t\sim k_t).                   \tag{93}
\]
给出直接验证。球角 \(\theta\in[0,\pi]\)，径向 Laplace 算子为
\(\partial_\theta^2+2\cot\theta\,\partial_\theta\)。乘 \(\sin\theta\) 后，径向本征函数由区间的正弦基给出。按 \((2/\pi)\sin^2\theta\,d\theta\) 归一，单位元处的核为
\[
 k_t(\theta)=\sum_{\ell\ge1}\ell e^{-(\ell^2-1)t/2}
                          \frac{\sin(\ell\theta)}{\sin\theta}
  =\frac{\sqrt{2\pi}e^{t/2}}{2t^{3/2}\sin\theta}
      \sum_{h\in\mathbb Z}(\theta+2\pi h)e^{-(\theta+2\pi h)^2/(2t)}.
\]
第二式将周期化的一维高斯按 Fourier 展开后求一次导数。对 \(|\theta|\le\pi/2\) 提出 \(h=0\) 项，余项相对主项为
\[
  \theta^{-1}\!\sum_{h\ne0}(\theta+2\pi h)
                         e^{-((2\pi h)^2+4\pi h\theta)/(2t)} .
\]
分子在零点为零，至三阶导数均为 \(O(e^{-c/t})\)，由逐项高斯尾求和得到。除以 \(\theta\) 可写成分子一阶导数沿半径的平均，故此比值及前两阶导数也是 \(O(e^{-c/t})\)，在零点为偶光滑函数。于是负对数等于 \(\theta^2/(2t)\) 加常数及有界二阶导数的径向函数。用 \(\theta=|z|\) 得第一式。乘径向 Haar 体积后，\(\theta\le\pi/2\) 的密度由 \(C t^{-3/2}\theta^2 e^{-\theta^2/(2t)}\) 上控，\(\theta\ge\pi/2\) 部分直接对周期和取绝对值并积分，至多 \(C e^{-c/t}\)。得第二式。由 (91) 有 \(s^2u/\beta\le C\beta^{-1/2}s^{-6}\to0\)，足以应用 (93)。

## 3　热观测作为软钉的坐标

按 [SKELETON §3](../bulk-next58/SKELETON.md) 的树规，对指定 \(Y_t=y\) 的后验积分，原每条粗边的末根 \(V_j=Q_j\) 现在也是动变量。权为原 Wilson 权乘
\(\prod_{j\in\mathcal Q_0} k_t(Q_j^{-1}y_j)\)，其余粗末根仍按原 Haar 积分。这里 \(j\in\mathcal Q_0\) 指该给定子图的边。只在所需走廊及其外两胞保护层内取图。胞内参考连接为一，跨胞边的参考值为对应的 \(y_j\)，这里涉及的观测都在子图内。取
\[
                       \alpha=c_0s^{-5}u^{-1}.
\]
每个位置要求本胞所有动边实坐标 \(z_e=\log(V_eD_e^{-1})\) 各分量小于 \(\alpha\)（按绝对值），含原粗末根，同时要求本胞正向粗面参考曲率角小于 \(\alpha\)。树边不参加变分。对粗末根，热势即
\(-\log k_t(e^{z_j})\)，因为 \(k_t\) 共轭不变且关于逆对称。

**判据的成本。** 若位置 \(X\) 未通过，则至少有一种情形发生，
\[
   S_{\overline C_X}>c_1s^{-12}u^{-2},
     \qquad
   \text{某个相关 }j\text{ 有 } d(Q_j,y_j)>c_2\alpha .               \tag{94}
\]
相关边只涉及以 \(X\) 为起点的粗边和这些正向粗面的边，数目及反向重叠次数均为绝对常数。按 [SKELETON §4](../bulk-next58/SKELETON.md) 的闭路对比，先取 \(Q\) 为参考，所需距离至多 \(Cs\sqrt{S_{\overline C_X}}\)。换成 \(y\) 时每条边只多一个误差，粗面至多四个，得 (94)。

**新的精度。** 自由变分在树边和冻结位置延零，记 \(v_T\) 为自由粗末根的变分。该页的非跨胞边填充不变。跨胞的比较路径现在多了一个可以改变的末根，故
\[
       \|v\|^2\le C s^5\|d_D v\|^2+C s^3\|v_T\|^2 .                   \tag{95}
\]
每个末根只为同一粗胞某方向的至多 \(Cs^3\) 条跨胞细边使用。末根本身可直接放入最后一项。孔外任何自由末根均有热观测。由 (93)，其热势提供 \((2t)^{-1}\|v_T\|^2\)。作用和 Haar 按 [SKELETON (35)](../bulk-next58/SKELETON.md) 处理，非平方误差至多 \(C\beta\alpha\|v\|^2\)。于是对全部 \(t\le s^2 u/\beta\)，
\[
                        H\succeq c\beta s^{-5}u^{-1} I .            \tag{96}
\]
选小 \(c_0\) 以吸收误差。热势只作用在同一末根的实坐标块内，与按细边位置选的指数权对易。相邻细边的非对角块仍只由 Wilson 作用贡献，上界 \(C\beta\)。所以 [SKELETON (36)](../bulk-next58/SKELETON.md) 的加权证明取细边指数 \(c s^{-5/2}u^{-1/2}\)，得到按粗胞的衰减长度
\(r_0=s^{3/2}\sqrt u\)，所有前因子均为 \(\beta\) 的固定幂。边界插值的混合导数也不接触任何热势的跨边二阶项。即使 \(t\downarrow0\)，这里不出现 \(t^{-1}\) 的额外前因子。\(t=0\) 本身直接用硬钉。

## 4　两份后验的坏分支

取 \(D_0=\lceil C_* r_0\Lambda_\beta\rceil\)，
\(N=\lceil A_p s^{12}u^3\rceil\)，按 [SPARSE (58)](../bulk-next58/SPARSE.md) 排除高密连通集。给定 \(y\) 先取两份独立后验，再按 \(Y_t\) 原边缘律积分。任一份连同 \(Y_t\) 都是原 Wilson 场及其独立热观测的真实联合律。

若固定 \(D_0\) 连通集 \(J\) 有至少 \(|J|/2\) 个并集坏点，则至少一份在至少 \(|J|/8\) 个位置出现 (94) 的第一情形，或至少一份在这么多位置出现第二情形。对前者由 [SKELETON (32)](../bulk-next58/SKELETON.md) 及有限重叠，概率至多
\(\exp\{|J|(Cs^4-c\beta s^{-12}u^{-2})\}\)。对后者至少有 \(c|J|\) 个不同的观测热位移超界，在该份联合律中这些位移本来独立。由 (93) 及至多 \(C|J|\) 个候选位置的子集求和，概率至多
\[
       \exp\{|J|(C-c\alpha^2/t)\}
                  \le \exp\{|J|(C-c'\beta s^{-12}u^{-3})\}.
\]
乘以 \(L^4(2D_0+1)^{8|J|}\) 后求和，(91) 第一条吸收细场的 \(Cs^4\)，第二条吸收全部形状计数的对数。选 \(c_*\) 小，再取 \(A_p\) 大，故任意 \(t\le t_*\) 都有失效概率 \(o_R(a^p)\)。这里 \(D_0\) 等于固定常数乘至多 \(\beta\) 的固定幂，\(\log(2D_0+1)\le C\Lambda_\beta\) 对充分细格成立，\(A_p\) 和 \(C_*\) 可按固定幂上端确定。

对任意两组相隔固定比例 \(b\) 且中间留有已观测走廊的读数，用 [LOCAL §2](../bulk-next58/LOCAL.md) 的保护层和 [SWAP](../bulk-next58/SWAP.md) 的两个大孔交换。热权逐个末根出现，若末根冻结则其两份权重乘积在孔交换下不变。若自由则由 (96) 纳入凸积分。两份归一分母相同，判据的 \(y\) 相同。走廊粗胞厚度至少 \(c b/s-O(1)\)，由 (91) 有
\[
                         b/s\gg\beta r_0,\qquad
                    (N+2)D_0\le C_p\beta r_0 .
\]
所以 [SPARSE (62)](../bulk-next58/SPARSE.md) 给出
\[
                 C L^K e^{-c b/(s^{5/2}\sqrt u)}=o_R(a^p).
\]
于是 (92) 第一条成立，同样可对下面将用的两种带内分隔成立。

## 5　把观测导数移回单根真实末键

对任一已观测粗边 \(j\)，将 \(y_j\) 和树坐标中的对应末根 \(V_j\) 同时左乘 \(e^{hA}\)。热权精确不变，末根的原 Haar 测度不变。两端观测均不读取该末根，且所有树框架是独立坐标。由此
\[
     D_{y_j,A}m_t^f
       =-\operatorname{Cov}\!\left(
                   f,\,\beta D_{V_j,A}S(V)\,\middle|\,Y_t\right).
                                                                    \tag{97}
\]
对 \(t=0\) 直接对给定末根的原条件积分求导，结论相同。力的绝对值至多 \(C\beta\)，支撑在末根及其邻面，连同相应树框架只触及常数个邻胞。没有对 \(t\) 很小时可能很大的热核对数导数取最坏上界。

当 \(j\in\mathcal I\) 时，力的原时间支撑在靠内一侧至多到 \(b/2+O(s)\)。对两条缝都取可动走廊 \([9b/16,11b/16]\)，把该力与外端 \(g\) 分在两个大孔。走廊到未给网格及相关观测都还相隔 \(b/16-O(s)\)，足以留两胞保护层。当 \(j\in\mathcal O\) 时，用 \([5b/16,7b/16]\) 把力与 \(f\) 分开。第 4 节与 (97) 给每个远端方向的梯度在一范数上至多
\(\|f\|_\infty C\beta\,o_R(a^{p'})\) 或相应 \(g\) 上界。同时逐点至多 \(2C\beta\|f\|_\infty\)。故在平方和上，即使乘以 \(O(L^4)\) 个方向也只需先增大 \(p'\)。这证明 (92) 的后两条。

## 6　早期两组响应的精确费用

设 [DEFICIT §1](../grid-innovation/DEFICIT.md) 中 \(X,Y\) 各有 \(r\) 列，每列有共同上界 \(M_{\rm bd}\)。\(X\) 在内端，\(Y\) 在外端。把区间 \(0<t<t_*\) 的 [ORTHOGONAL (11)](../grid-innovation/ORTHOGONAL.md) 响应分成 \(\mathcal I\) 和 \(\mathcal O\) 两组，并保留两个分开的起始残余组。令这四组的第三种平方根差下端为 \(\Lambda_{3,\rm early}\)，按该页 (15) 归一。则
\[
 \boxed{\quad
 \Lambda_{3,\rm early}=
 \frac{\|X\|_{\rm HS}^2+\|Y\|_{\rm HS}^2
        -\|m_{t_*}^X\|_{\rm HS}^2-\|m_{t_*}^Y\|_{\rm HS}^2}{r}
                +M_{\rm bd}^2 o_R(a^p).
 \quad}                                                           \tag{98}
\]
每组的 Hilbert–Schmidt 平方包含相应原边缘期望。证明在 \(\mathcal I\) 组用 (92) 控制 \(Y\) 的整组平方，在 \(\mathcal O\) 组控制 \(X\) 的平方。交叉的两个平方根乘积由另一边的总平方上界和任意预设幂的小量吸收。起始残余组中本来就没有交叉项。再用 [ORTHOGONAL (10)](../grid-innovation/ORTHOGONAL.md) 的热能量恒等式即得。后段全部响应的下端仍非负。

式 (98) 只说明在这一时间窗里两种响应的区分没有额外损失。尚需下控任一端点在时间 \(t_*\) 前的实际预测损失。\(t_*\) 远小于 [HORIZON (6)](../grid-innovation/HORIZON.md) 所需的全图消失时间，不能把后者的范数上端放在 (98) 的 \(t_*\) 处。
