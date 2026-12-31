# \(SU(2)\) 电谱逐根指数匹配的临界能量

固定 [JOINT](JOINT.md) 的正有理空间倍率 \(\mathbf a\)。\(u\downarrow0,\ H=\log(1/u)\)，按普通首根归零，能量都乘 \(u\)。同一原 \(SU(2)\) 群、忠实表示和指定裸历史。本页上端用 [R105 PRODUCTS (27)、(30)](../physical-gapaudit105/PRODUCTS.md) 及 [RECTANGLE §2](../physical-gapaudit105/RECTANGLE.md) 的真实算子估计。锐性的反方向再用 [DETERMINANT](DETERMINANT.md)。未用中心扩张的另一套原作用。

给定非平凡电角色 \(\chi(z)=\prod_{i\in I} z_i\)，其中 \(\varnothing\ne I\subset\{1,2,3\}\)。令
\[
         g_i=\frac{4\prod_l a_l}{\pi^2}
             \sum_{j\in\mathbb Z^3:\ j_i\ {\rm 奇}}
                           |\mathbf a j|^{-4},
       \qquad g_\chi=\min_{i\in I}g_i .                            \tag{N66}
\]
在每一电块 \(\psi\) 内可选择按全部动量排序，也可选择按同一指定的真动量 \(m\) 排序。两列用相同的选择，记 \(x_j^\psi=uE_{\psi,j}\)，按重数从一开始。则
\[
 \boxed{\quad
  0<b<g_\chi,\quad
     \min(x_j^\psi,x_j^{\psi\chi})\le b
       \quad\Longrightarrow\quad
        |x_j^\psi-x_j^{\psi\chi}|\le e^{-c_b\sqrt H}.
       \quad}                                                     \tag{N67}
\]
对每个固定 \(b\) 在充分小的 \(u\) 上，全部 \(\psi,j,m\) 同时成立，缺项按正无穷。反向对 \(\psi=1\)，取全部动量或真零动量，任何 \(b>g_\chi\) 都不能成立，甚至不能把右端放宽到小于 \(H\) 每一固定负幂的误差。这正是 [SPLITTING (N64)](SPLITTING.md)，下文证明两页的 \(g_\chi\) 相同。所以指数匹配窗的上确界恰为 (N66)。未判定端点 \(b=g_\chi\)。该阈值是**两套谱开始可分辨的能窗**，最低的带电根本身仍按第 105 轮指数小。

## 1　每个符号分界有精确的最低角代价

在一张中间空间片的每个格点 \(x\) 取三条整轴圈 \(h_i(x)\)，定义
\[
       F_i=S^{-1}\sum_x \tfrac12\operatorname{Tr}_{\mathbb C^2}h_i(x),
                 \qquad i\in I .
\]
\(S\) 是片格点数。用定义表示仅作平滑的观测，实际面价不变。中心乘子使 \(F_i\mapsto z_i F_i\)，空间整移保持 \(F\)。对平坦空间圈 \(g_i^{\rm hol}\) 同时对角化，写特征值 \(e^{\pm i\theta_i}\)。[PRODUCTS (28)](../physical-gapaudit105/PRODUCTS.md) 的实际角代价为
\[
     \mathcal V(\boldsymbol\theta)=\frac{2V_s}{\pi^2}
         \sum_{j\ne0}\frac{1-\cos(2j\cdot\boldsymbol\theta)}
                               {|\mathbf a j|^4},\qquad V_s=\prod a_i .
\]
当 \(\cos\theta_i=0\) 时有 \(\mathcal V\ge g_i\)，等号可取其余 \(\theta_l=0\)。确实固定横向 \(\widehat j\ne0\)，若 \(R^2=\sum_{l\ne i}a_l^2 j_l^2\)，则
\[
    \sum_{p\in\mathbb Z}\frac{(-1)^p}{(a_i^2p^2+R^2)^2}
       =\int_0^\infty t e^{-tR^2}
            \frac{\sqrt{\pi}}{a_i\sqrt t}
              \sum_{m\in\mathbb Z}
                e^{-\pi^2(m+1/2)^2/(a_i^2t)}\,dt>0 .
\]
逐项积分与一维移位高斯求和即得。因而把横向角置零使每一份带余弦的势能最小。横向零项本来就不变。在全取 \(\theta_i=\pi\zeta_i/2\) 的点，\(\mathcal V=g_{(-1)^\zeta}\)，用 [DETERMINANT](DETERMINANT.md) 的定义。故只要 \(\chi(z)=-1\)，至少有一个 \(i\in I\) 被翻转，\(g_z\ge g_i\)，单独翻转最小的一轴便达到 (N66)。这证明与 (N63) 一致。穿过若干面时，固定任意另一个翻转的横向单位频率即知严格大于单翻某一轴的代价。

## 2　真正的未标记步有足够小的范数

选 \(b<b_1<b_2<b_3<g_\chi\)。固定充分小的 \(\tau>0\)。若所有 \(|F_i|>\tau\)，以 \(\prod_{i\in I}\operatorname{sign}F_i\) 给带贴 \(+\) 或 \(-\)，其余贴 \(*\)。记真实一步首根归一转移 \(Q_{\rm step}=R_++R_-+R_*\)，每项按 [BANDS §2](../physical-segments105/BANDS.md) 将对应事件插入中间带后积分。它们自伴、逐核非负，与全部对齐的整空间平移对易。中心群按 \(\chi\) 置换正负，保持未标记集合。

断言在真实原格尾上
\[
       \|R_*\|\le e^{-b_1},\qquad
       \left\|\iint e^{\|F(y)-F(z)\|_\infty/\epsilon}
                          C_y C_z\,dy\,dz\right\|\le C ,
       \qquad \epsilon=(\beta_m')^{-1/2}\sim(c_G H)^{-1/2}.         \tag{N68}
\]
第二式用两带的实核 \(C_y,C_z\)，此处 \(z\) 临时指带值。

第一式的精度很重要。由紧性和 §1，若有 \(i\in I\) 满足 \(|\cos\theta_i|\le2\tau\)，可令 \(\mathcal V\ge b_3\)。取偶段数 \(j\sim L\log H\)，\(L\) 待选。按 [TRANSFER (19)](../physical-segments105/TRANSFER.md) 只在这组段数计算 \(\operatorname{Tr} R_*^j\)。在 [PRODUCTS §2.1](../physical-gapaudit105/PRODUCTS.md) 的小面域内，任意所读整圈经搬运均距相应的严格交换背景圈 \(o(1)\)，故带标记 \(*\) 蕴含上面的角条件。该页 (27) 支付
\[
        \operatorname{Tr} R_*^j
            \le \exp[C_1\log H+o(j)-j b_3]+O_\infty(H).
\]
这里 \(C_1\) 与固定的 \(L\) 无关。任意固定正有理形状用 [RECTANGLE §2](../physical-gapaudit105/RECTANGLE.md) 的同一改法。选 \(L\) 使 \(C_1/L<b_3-b_2\)，再用任意负幂误差和 \(b_1<b_2\)，由偶次迹上端得到第一式。只保留未标记的正概率上端 \(\|R_*\|<1\) 会丢掉临界值。

第二式在 [PRODUCTS §§3–3.3](../physical-gapaudit105/PRODUCTS.md) 的证明中可把 \(q(z^{-1}h_i)^2\) 换作定义表示的半迹。为明确这一替换所需性质，逐项核对如下。

* 微分在最大紧群上有界。对任何与 \(g_i^{\rm hol}\) 交换的元，微分的李代数代表由伴随固定。故该页 (31) 的空间平均一阶项仍有系数 \(a_i/(V_s n^2)\)，乘相应的微分代表。常值项在相邻带作差时严格消去，二阶余量和逐步交换背景的误差均为 \(O(\epsilon^{3/2}\ell^{O(1)})\)。
* 小增量部分只用上述代表及符号 \(M(0)=1\)，高斯方差的固定常数允许依赖观测。中增量的两对四段估计也只用同一线性项。方向数有限，不改变取极值的并集代价。
* 大增量处用 \(|\operatorname{Tr}_{\mathbb C^2}(x-y)|\le C q(xy^{-1})\)，右侧的 \(q\) 仍用原忠实表示。此式由单位元附近李代数单射和紧性成立。因而 [RECTANGLE §2 第 3 项](../physical-gapaudit105/RECTANGLE.md) 的单面见证及 \(e^{-3s}\) 尾只改变固定常数，仍可取加权矩 (N68)。这一项须在真实原格单面上估，不能将 (19) 的绝对误差乘以任意长的指数权。

## 3　去掉两边重复的全未标记路径

由于正负标签的 \(F\) 距离至少 \(2\tau\)，由 (N68) 和 [PRODUCTS (34)](../physical-gapaudit105/PRODUCTS.md) 的奇偶配对，有
\[
          \|R_+R_*^jR_-\|+\|R_-R_*^j R_+\|
                \le C e^{-c/\epsilon-c' j}.
\]
具体是把 \(e^{-b_1j}\) 和 \(2e^{-\tau/\epsilon}\max(1,C)^{(j+2)/2}\) 作小权几何平均。故 \(k\) 步词中出现两种标记的全部贡献范数至多 \(Ck e^{-c/\epsilon}\)。在每一给定的交叉位置与间隔外按 \(Q_{\rm step}\) 求和，逐核支配，再对间隔求几何和。

关键是对每一块都**先删全未标记的词**。令
\[
     D_\pm=(R_\pm+R_*)^k-R_*^k,\qquad
     D=D_++D_-,\qquad\mathcal D=(D_+,D_-).
\]
各 \(D_\pm\) 逐核非负、自伴，允许负特征值。由词的逐项分类和上面的交叉估计，
\[
 \begin{aligned}
  \|Q_{\rm step}^k-D\| &\le e^{-b_1 k}+Ck e^{-c/\epsilon},\\
  \|D_+D_-\|+\|D_-D_+\| &\le Ck e^{-c/\epsilon}.
 \end{aligned}                                                     \tag{N69}
\]
第二式每个词都真的跨类。于是
\[
  \|D^2-\mathcal D\mathcal D^*\|
    +\|\mathcal D^*\mathcal D-\operatorname{diag}(D_+^2,D_-^2)\|
                                       \le Ck e^{-c/\epsilon}.
\]
只在这两个估计中平方。第一式的 \(e^{-b_1k}\) 在比较奇异值时按一次付费。

固定任一对齐平移群和其中一个标记。块空间的电中心作用为原作用加上按 \(\chi\) 的两块置换，\(\mathcal D\) 交织到原作用。块上的 \(\operatorname{diag}(1,-1)\) 保持对角平方算子、保持平移标记，且将电角色 \(\psi\) 精确送到 \(\psi\chi\)。对每一对应子空间，\(\mathcal D^*\mathcal D,\mathcal D\mathcal D^*\) 的非零谱相同。用极小极大原理、\(|\sqrt a-\sqrt b|\le\sqrt{|a-b|}\) 和 (N69) 第一式对奇异值的 Lipschitz 界，得
\[
   |\lambda^\psi_j(Q_{\rm step})^k
              -\lambda^{\psi\chi}_j(Q_{\rm step})^k|
        \le 2 e^{-b_1 k}+C\sqrt{k}\,e^{-c/(2\epsilon)}
                                      + Ck e^{-c/\epsilon}.        \tag{N70}
\]
所有列用重数并补零。若直接将 \(Q_{\rm step}^{2k}\) 和未删词块行比较，会在取根时把 \(b_1\) 降为一半。

取 \(k=\lfloor a\sqrt H\rfloor\) 且 \(a>0\) 小到使 \(c\sqrt{c_G}/2>a b_1\)。先在固定 \(H\) 后取物理极限，\(\lambda^k\) 成为 \(e^{-kx}\)。只需一根满足 \(x\le b\)，除以这根权后右端指数小，取对数得 (N67)。真动量读法先固定 \(q\) 足够大，使 [SHARP (S1)](../physical-momaudit105/SHARP.md) 在 \(w\le b+1\) 的所有可能标记互相模 \(q\) 不混叠，再按 [JOINT §2](JOINT.md) 对齐。由 (N70) 送回的另一根也在该能窗内，故排序编号和真标记都正确。没有随 \(H\) 任意放大分母。

## 4　锐性与边界

[N64](SPLITTING.md) 只在固定时间乘子 \(L\log H\) 用到了 (N56) 的相对渐近。若只想得到它的指数率，可直接从 §1 的角代价看出候选值，但不反演出非零的实际电谱差。反向的 (N67) 在 \(k\asymp\sqrt H\) 使用 (N69)，并未要求这一时长的中间格比较具有指数精度。两者合在一起才得到锐阈值。

\(\psi=1\) 时，对每个固定 \(\delta>0\)，在 \([g_\chi-\delta,g_\chi+\delta]\) 中可取 (N64) 的 \(x_j\)，有 \(y_j-x_j\ge H^{-A}\)，常数可依赖 \(\delta\)。这是因为临界值以下相隔固定距离时 (N67) 与这一差值不相容。两列在此处有相同连续正的局部密度 (N49)，按计数夹逼也有 \(y_j-x_j=o(1)\)。不把 \(\delta\downarrow0\) 与 \(H\to\infty\) 同时取。没有从固定小空间的临界值推出原相的质量。

删去全未标记词确有必要。取两点空间 \(Q_{\rm step}=I,\ R_*=\rho I,\ R_+=(1-\rho)\operatorname{diag}(1,0),\ R_-=(1-\rho)\operatorname{diag}(0,1)\)。交换两点就是翻转。直接相乘 \((R_++R_*)^k(R_-+R_*)^k=\rho^k I\)，删去后则 \(D_+D_-=0\)。这是对算子估计的有限维检验。

## 5　原长方体上的量级

当 \(\mathbf a=(4,8,32)\) 时有
\[
     3.7271<g_1<3.7331,\qquad .7329<g_2<.7388,\qquad
       \frac{\pi}{32}<g_3<\frac{\pi}{32}(1+4\cdot10^{-9}).         \tag{N71}
\]
前两式在 [window_check.py](window_check.py) 中按 \(A=\operatorname{diag}(1,2,8)\) 直接和
\((16/\pi^2)\sum_{\rm 奇}|Aj|^{-4}\) 得到。在 \(|Aj|_\infty\le R=240\) 逐项以 \(10^{-16}\) 为单位向下取整并上加一单位。尾部赋每点体积 16、半对角小于 5 的矩形单元，去掉奇偶限制后用
\[
       \tfrac{4\pi}{16}\int_{R-5}^\infty r^2(r-5)^{-4}dr
         =\tfrac\pi4\big[(R-10)^{-1}+5(R-10)^{-2}
                                      +\tfrac{25}3(R-10)^{-3}\big]
\]
估计未乘 \(16/\pi^2\) 的尾。

第三式另有相对精度。固定 \(j_i=p\) 奇数，在其余两轴的高斯和作 Poisson 求和，该步也可直接写出单位周期高斯的 Fourier 系数。以 \(s=(a_i p)^2t\)，零频总和恰为
\(4(\pi a_i)^{-1}\sum_{p\ {\rm 奇}} p^{-2}=\pi/a_i\)。其它频率 \(v\in\mathbb Z^2\setminus0\) 与每个 \(p\) 的零频比为
\[
      \int_0^\infty e^{-s-\pi^2 a_i^2p^2 |v/\widehat{\mathbf a}|^2/s}ds
        \le \frac1\delta
             e^{-2\pi\sqrt{1-\delta}\,a_i|p| |v/\widehat{\mathbf a}|} .
\]
这里 \(\widehat{\mathbf a}\) 删去第 \(i\) 轴。取 \(i=3,\ \delta=31/256\)，按最大坐标壳 \(8m\) 计数，相对余量至多 \(8q/[\delta(1-q)^2]\)，\(q=e^{-15\pi/2}\)。用正指数前 72 项和有理圆周率下界得 (N71)。因此长轴翻转的临界值在普通首个非零动量极限 \(\pi/16\) 以下。其余动量的较高匹配窗见 [MOVING](MOVING.md)。
