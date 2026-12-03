# 小正耦合下，随时间增长的点表和完整空间带

这份补证独立于[第十四轮的裸面试词与聚合估计](seed14-explore.md)的验收范围。沿用该稿式号 (1)–(20)，本稿从 (21) 起。下面给出完整坐标带的相对估计及其推论，采用[小正耦合低带展开](seed13-explore.md)为输入。固定格距 1，固定充分小的正 \(\beta\)，同时要求 \(9\beta<1\)。

## 1　同一热圆、任意整点表与目标

取普通各向同性四维 \(SU(2)\) Wilson 作用，偶周期 \(N\ge64T\)，\(T=2n\to\infty\)。在同一正臂的互异整数时距 \(n\le l_1<\cdots<l_K\le 2n\) 放置同一垂差源 \(F=(I-\tau_y^2)\chi_{yz}/2\)，仅时距变化。所有方向共用时间固定片 \(0,N/2\)，\(\zeta\) 是两片全部切向链接。令 \(r_j=l_j/T\)，把任意非零组合乘共同标量写成
\[
 \mathcal F=T^{5/4}\sum_j c_j\lambda_*^{-l_j}F(l_j),\qquad
 f(x)=\sum_j c_j e^{-r_j x},\qquad \int_0^\infty x^{3/2}|f(x)|^2dx=1.
\]
\(\lambda_*\) 为最高非平凡低带在零动量的本征值。置 \(m_f=E[\mathcal F\mid\zeta]\)，
\[
 D_f=E|m_f|^2=E[(\Theta_t\mathcal F)\mathcal F],\qquad
 V_f=E|(Q-P)m_f|^2 .
\]
时间反射含共轭。所有期望均在原热圆上，分母含每个时距交乘。P 是旧信息的条件投影，Q 是再读新带后的投影。新带读取近片 \(x=1,\ldots,h\) 全部空间链接，也可同读对径片相同空间带。跨层边以正向终点归层。旧信息为负半侧两片链接中任意指定的坐标子集，允许空集。源在带心取最近格点，位置 z 相对源记。与[固定点表的整带论证](../mirror-aperture/SLAB.md)相同，旧信息若经过任意压缩，只沿用下端。

记 \(\omega(p)=-\log(\lambda(p)/\lambda_*)=\kappa |p|^2+O_\beta(|p|^4)\) 为原低带的真实色散，\(\kappa>0\)。令
\[
 \widehat\phi_f(p)=ip_2 f(\kappa|p|^2),\qquad
 A_f(p)=T^{5/4}ip_2 f(T\kappa|p|^2),\qquad
 \check A_f(y)=T^{-3/4}\phi_f(y/\sqrt T).
\]
动量积分取 \(dp/(2\pi)^3\)，逆变换取 \(e^{ipz}\)。两份位置波形的平方范数均为 \(d_\kappa=1/(12\pi^2\kappa^{5/2})\)。令
\[
  \nu_f(h)=d_\kappa^{-1}\int_{|u_1|\le h/(2\sqrt T)}
                          |\phi_f(u)|^2\,du .
\]
对 \(K=o(T)\)，以及任意固定的 \(0<c<C<\infty\) 下
\(c\sqrt T\le h\le C\sqrt{KT}\)，有
\[
 \boxed{\qquad V_f/D_f=(1+o(1))\nu_f(h).\qquad}                     \tag{21}
\]
这是对全部真实整点表及方向的**相对误差**。对压缩过的旧子信息，下端仍成立。证明将保留窄带的相对精度。

下面具体列出对前稿的依赖。记 \(\mathcal M(p)\) 为 J 坐标下的单步低带转移，\(C_0(p)e_1\) 为 \(yz\) 基本面的低带投影坐标，\(\Pi_{\rm top}\) 为最高根投影，\(e=(1,1,1)^{\mathsf T}/\sqrt3\)。取面起点相位，则[第十四轮式 (5)、(10)、(12)](seed14-explore.md)给出
\[
 \begin{split}
 \sum_j|c_j|&\le e_{\rm nat}\sqrt2\,(4T)^{K-1}/(K-1)!=\exp(o(T)),\\
 \widehat{\mathbf v}(p)
    &=T^{5/4}\frac{1-e^{-2ip_2}}2
         \sum_j c_j[\mathcal M(p)/\lambda_*]^{l_j} C_0(p)e_1,\\
 \Pi_{\rm top}(0)C_0(0)e_1&=b_\beta e,\qquad
 \sigma_Z^2=e^*M_J(0)e,\qquad
 D_f=b_\beta^2\sigma_Z^2d_\kappa+o(1).
 \end{split}
\]
这里 \(e_{\rm nat}=\exp(1)\)，\(M_J\) 是 J 列的真空协方差符号。第一行依赖原格时间间距至少 1，只用于吸收指数尾。第三行只作为共同分母的相对估计。第二行保留完整转移幂，后面不会把它在全空间中的 \(o(1)\) 波形误差直接除以窄带质量。

## 2　把低带的片函数改成正交的局域函数

记真空归一的转移为 S，单位最高向量为 \(\psi\)，真空片律为 \(\pi=\psi^2dX\)。令 J 为[低带的面坐标嵌入](seed13-explore.md)，用其在有限空间片律 \(\pi\) 下的协方差矩阵 \(M_{J,N}\)，指标为位置与三类面。J 的代表按 \(\pi\) 中心化。在位置卷积上定义
\[
        J^\circ=J M_{J,N}^{-1/2},\qquad
        \mathbf b_N=M_{J,N}^{1/2}\mathbf v_N ,
\]
其中 \(\mathbf v_N\) 为 (10) 的实际有限盒版本。这样 \(J^\circ\) 的全部列在 \(\pi\) 下**精确正交归一**。它们仍可一致地截到固定半径的局部函数。由[低带展开第 2、3 节](seed13-explore.md)，\(M_{J,N}-I\) 的第 j 阶支撑在 \(C(j+1)\) 内，系数至多 \(C^{j+1}\)，常数阶为零。对小正 a，在算子核按位置差取 \(e^{a|z|}\) 加权绝对行和的卷积范数下，\(M_{J,N}-I\) 为 \(O(\beta)\)。该范数次乘，矩阵半次幂和负半次幂的二项级数都收敛。对 J 每个商空间系数先选支撑内的代表，再减真空均值，其一致范数至多为原商范数的两倍。与上述卷积合成时，将位移大于 \(R/2\) 的尾和、其余位移上局部支撑半径大于 \(R/2\) 的尾和分开求和，分别由卷积权和逐阶几何尾控制。每个新列的一致范数有界，截成半径 R 的局部词时一致范数尾至多 \(C e^{-cR}\)。可按每列减真空均值，保持截断的局部支撑。

定义无限格系数 \(\mathbf b\) 为 \(M_J(p)^{1/2}\widehat{\mathbf v}(p)\) 的逆 Fourier 变换。此符号在固定复条带内仍满足[第十四轮第 3.2 节](seed14-explore.md)的估计。故 \(|z|_\infty>T\) 的绝对和为 \(O(e^{-c_\beta T})\)，这里选择足够小的固定条带使 \(C_\beta T\delta^2-\delta T\le-\delta T/2\)，再用 (5)。有限 \(\mathbf b_N\) 与 \(\mathbf b\) 在中心盒的限制在二范数中相差指数小。在真实热圆的两片律中，
\[
      \left\|m_f-\sum_{|z|_\infty\le T,\alpha}
                  b_\alpha(z)J^\circ_{\alpha,z}(X_0)\right\|_2
                  =O(e^{-c_\beta T}).                             \tag{22}
\]
令 \(\mathcal K=S^{N/2}\)，有源臂 \(\mathcal A_f\) 用 \(S^{l_j}M_FS^{N/2-l_j}\) 按 \(\mathcal F\) 的系数组合。将两片变量乘 \(\mathcal K/\sqrt{\operatorname{Tr}S^N}\)，\(m_f\) 变为有源臂核除以同一标量。用[式 (7) 后的核误差](seed14-explore.md)，片函数端用 \(\mathcal K\) 与真空投影的距离。和式的一致范数至多 \(C T^{3/2}\)，因为保留的系数二范数有界。故这个替换对任何保留子和也成立，热圆上的子和内积与真空中正交内积只差指数小量。

写 \(P_h^{\rm pos}\) 为沿 x 留下 \(|z_1|\le h/2\) 的位置截断，实线和格点按上下文区分。任意固定 \(0<\eta<1/8\)，有
\[
 \begin{split}
   \|P^{\rm pos}_{(1-\eta)h}\mathbf b\|_2-o(T^{-m})
   &\le \sqrt{V_f}\\
   &\le \|P^{\rm pos}_{(1+\eta)h}\mathbf b\|_2+o(T^{-m})
                       \qquad\text{对每个固定 }m>0 .                \tag{23}
 \end{split}
\]
为证此式，先将每列截到半径 \(T^{1/4}\)。全部截断误差由 \(O(T^{3/2})\) 乘指数尾控制。内窗子和全部 Q 可测，且离旧半侧至少 \(c_\eta h\)。对每个中心化局部词，[钉住过去后的首达界](../../../../scalar/weighted_local_wilson_block.md)使旧条件均值至多 \(C T^{3/4}(9\beta)^{c_\eta h}\) 加热圆中心化误差。\(T^{3/4}\) 来自三维半径 \(T^{1/4}\) 的支撑。于是内窗子和经过 \(Q-P\) 后只差超多项式小量。令 g 为未截局部半径前的内窗子和，取 \(R_0=Q-P\)。由 \(V_f\ge2\operatorname{Re}\langle m_f,R_0g\rangle-\|g\|^2\)，代入 (22) 及 \(R_0g=g+o_{L^2}(T^{-2m})\)，再用不同列间的正交性，得下端。即使子和很小，也可先得 \(V_f\ge\|P_{(1-\eta)h}^{\rm pos}\mathbf b\|_2^2-o(T^{-2m})\) 再开方。

外窗之外的词可能已有一部分在旧信息里。给定相同旧坐标，比较两种新带取值，已钉的旧链接从自由图删去，余下每个目标坐标到新带仍至少 \(c_\eta h\) 步。行和至多 \(9\beta\) 的首达估计使单词的 \(Q-P\) 值超多项式小。完全落在旧信息中的词差为零。对余下的外窗内部用正交投影收缩即上端。任意压缩过的旧信息仍能用投影收缩控制内部词的旧预测，但外部条件比较只在钉住坐标时使用。

## 3　把第一轴单独变换，保留位置窗的相对精度

在固定小球内写 \(p=(p_1,p_\perp)\)。改用下面的三角变量变换，横向两维**不依赖** \(p_1\)，
\[
 q_\perp=p_\perp\sqrt{\frac{\omega(0,p_\perp)}
                                {\kappa|p_\perp|^2}},\qquad
 q_1=p_1\sqrt{\frac{\omega(p_1,p_\perp)-\omega(0,p_\perp)}
                                {\kappa p_1^2}} .
 \tag{24}
\]
零分母处按连续延拓。它在足够小邻域一一，\(\kappa|q|^2=\omega(p)\)。若球半径是 \(\delta\)，Jacobian 和 \(\partial q_1/\partial p_1\) 都是 \(1+O_\beta(\delta^2)\)。第二个根号内可用偶解析性先除掉 \(p_1^2\)，故每个固定阶的一轴导数都有界。横向变换在原点只需一阶连续，后面不对横向变量作高阶分部积分。

记 \(a_*=b_\beta\sigma_Z>0\)。用小球内固定光滑截断乘最高投影，(10) 的正交坐标符号变为
\[
             \widehat{\mathbf b}(p)
             =\chi_\delta(p)\,B(p) A_f(q(p))
                         +O_{L^2}(e^{-c_{\beta,\delta}T}).
 \tag{25}
\]
其中 \(B(p)\) 是列向量，由 \(M_J^{1/2}\)、最高投影、\(C_0 e_1\)、垂差比 \((1-e^{-2ip_2})/(2ip_2)\) 及 \(p_2/q_2\) 相乘而得。最后一个比值按横向公共因子延拓。只需
\(\|B(p)\|=a_*+O_\beta(\delta)\) 及关于 \(p_1\) 的一致光滑性。所有被丢掉的部分由 (5) 和固定球外的谱隙指数压低。实线上的 \(A_f\) 在任何固定零点邻域外也指数小，这是 \(r_j\ge1/2\) 与 (5) 的直接结果。

令 \(\mathcal T\) 在动量空间将任意实线标量输入 a 送到 \(\chi_\delta B(a\circ q)\)，对应位置从 \(\mathbb R^3\) 到 \(\mathbb Z^3\)。其范数至多 \(a_*(1+C_\beta\delta)\)。反向算子 \(\mathcal S\) 取支撑更小、位于 \(\chi_\delta=1\) 内且零点附近为 1 的截断，乘 \(B^*/\|B\|^2\) 再作逆变量变换。范数至多 \(a_*^{-1}(1+C_\beta\delta)\)，且 \(\mathcal S\mathbf b\) 与 \(\check A_f\) 只差指数小量。这里两个范数估计都用 (24) 的 Jacobian。截断可选为模至多 1。

对固定 \(\eta>0\)，令 \(\delta\) 足够小。上述两个算子都满足
\[
     \|P^{\rm pos}_h \mathcal T (I-P^{\rm pos}_{(1+\eta)h})\|
     +\|P^{\rm pos}_h \mathcal S (I-P^{\rm pos}_{(1+\eta)h})\|
                          \le C_{\eta,\delta,m} h^{-m}               \tag{26}
\]
对任意固定 m。将横向坐标先作 Fourier 变换和 (24) 的横向换元，后者只付有界 Jacobian。每个固定横向频率下，第一轴的积分核为
\[
    \int e^{i(xp_1-yq_1(p_1,p_\perp))}\,
                           A(p_1,p_\perp)\,\frac{dp_1}{2\pi}.
\]
这里 \(x\in\mathbb Z,\ y\in\mathbb R\)，反向核交换角色并包含逆变换 Jacobian。振幅关于 \(p_1\) 光滑紧支撑，导数一致有界。在两窗相隔固定比例的区域，若任一坐标的模至多 \(h/2\)，另一至少 \((1+\eta)h/2\)，相位导数模至少 \(c_\eta(|x|+|y|)\)。任意高阶相位导数至多 \(C_{\beta,j}(|x|+|y|)\)。反复按相位导数积分分部给任意阶 \((1+|x|+|y|)^{-m-2}\) 上界。对整数变量求和、实变量积分后用 Schur 估计即得 (26)。这里不能用会随 \(p_1\) 改变横向频率的普通径向换元。

先用 \(\mathcal T\) 的上端，再用 \(\mathcal S\) 的上端反推下端，可得
\[
 \begin{split}
 a_*(1-C_\beta\delta)\|P^{\rm pos}_{(1-\eta)h}\check A_f\|_2
                       -O_{\eta,\delta,m}(h^{-m})
 &\le \|P_h^{\rm pos}\mathbf b\|_2\\
 &\le a_*(1+C_\beta\delta)\|P^{\rm pos}_{(1+\eta)h}\check A_f\|_2
                       +O_{\eta,\delta,m}(h^{-m}).
 \end{split}                                                       \tag{27}
\]
对应的实线窗平方范数恰为 \(d_\kappa\nu_f\) 在相应宽度的值。按[第十四轮第 2.1 节](seed14-explore.md)，取 \(\mu(w)=\tfrac12\min\{1,w/(4\sqrt{40\kappa})\}\)，\(\nu_f(h)\ge\mu(h/L)\ge c_{\beta,c}K^{-1/2}\)。而角份额函数 \(F_{\rm ang}(a)=(3a-a^3)/2\) 在 \([0,1]\) 上递增凹，过 1 后恒为 1。因此任意径向混合的 \(\nu_f\) 也递增凹，宽度乘 \(1\pm\eta\) 时相对变化至多 \(\eta\)。整数端点取整只多固定格误差，最终可归入这两个窗。

合并 (12)、(23)、(27)，先固定 \(\eta,\delta\) 再送 \(T\to\infty\)。由于 \(h\gtrsim\sqrt T\) 且 \(K=o(T)\)，任意次幂的余量可被目标下端吸收。再将 \(\delta,\eta\) 送零，得到 (21)。该证明保留了 x 薄带的相对精度。三维小球替代不了这里的一轴分部积分。

## 4　最坏常数

若 \(K\to\infty,\ K=o(T)\)，对全部整数时间表、方向及实际坐标前缀取下确界，记为 \(v_{\rm worst}\)。由 (21) 和 [WIDTH 第 3、4 节](../mirror-aperture/WIDTH.md) 的逐节点单调性及正交多项式外端渐近，
\[
 \boxed{\begin{array}{ll}
 h/\sqrt{KT}\to s>0&
 \displaystyle v_{\rm worst}\longrightarrow
              F_{\rm ang}\!\left(\frac{s}{4\sqrt{2\kappa}}\right),\\[3pt]
 h/\sqrt T\to s>0&
 \displaystyle v_{\rm worst}\sim\frac{3s}{8\sqrt{2\kappa K}} .
 \end{array}}                                                     \tag{28}
\]
具体地，\(\phi_f\) 的空间指数率由 \(t_i=l_i/n\in[1,2]\) 给出。最晚的 K 个不同格点 \(l_i=T-K+i\) 同时最大化每个时距。其径向最坏值被全部并到 \(2\) 及全部并到 \(2-2(K-1)/T\) 的两值夹住。后者趋于同一端点，宽度的相对变化为 \(1+o(1)\)，由凹性即得相同渐近。无需将越来越高的差商强行换成导数。若旧信息还允许任意压缩，(23) 的下端仍成立，空前缀可作上端，故共同最坏值不变。

## 5　来源与仍待核查的范围

* [第十三轮低带构造](seed13-explore.md)第 2–5 节提供局域商范数、协方差逐阶支撑、低带解析性、曲率和有源核的绝对误差。[同一热圆的两时距交乘](seed13-innovation.md)给出混合归一写法。[第十四轮](seed14-explore.md)第 2–3 节直接把这套输入用于增长点表。此处采用这些结果，未另行复证小耦合展开。
* [SLAB](../mirror-aperture/SLAB.md)第 1–2 节给出完整带条件投影的几何。首达估计采用[原 Wilson 作用的条件影响界](../../../../scalar/weighted_local_wilson_block.md)及其[钉住链接后的单边比较](../../../../scalar/mixed_paired_spatial_block_entropy.md#钉住已读链接后的首达概率)。本稿在 (22)–(23) 中改用正交列和相对内外窗，避免固定 K 的边界层误差。若只有逐时距的绝对误差，或只能读几把裸面试词，便不能据此推出 (21)。
* (24)–(27) 是联合极限新增的换元与窗间估计。式 (28) 另用 [WIDTH](../mirror-aperture/WIDTH.md) 第 2–4 节的连续径向比较与 Laguerre 外端估计，只调用该文的一维结论。若暂不采用这部分，仍可单独核对 (21)。[第十四轮的程序](seed14-explore.py)只复算该轮的矩与波形例子，不验证本稿的窗间算子估计。
* 这里没有证明 \(K/T\) 不趋零时的锐极限，也没有给出对随 T 变化的 \(\beta\) 一致的估计。三维截盒、任意压缩旧信息的逐前缀上端、同一规模下的裸面字典锐常数，都不在 (21) 的结论内。对生产耦合或连续格距族，尚缺统一的孤立低带和受钉条件影响界。
