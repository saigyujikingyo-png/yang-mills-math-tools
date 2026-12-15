# 原投影、时钟、标量与标签的核对表

十月审计对象为 `OpenAI-YM-20261028-3456e5e75cf8d4cd558955a5c7638fba2d68f464`，下表行号相对其 `YM/`。这些是纸面证明所用的输入和规范。本文不把随后的概率、几何结论归于原 Lean 证明。

## 1　所用版本和选择顺序

固定一套含 `RG.History.Selected` 且其层系满足 `OPE.Therm.Poetry` 的历史。这两项由十月独立构造的同一对象供给，链条如下。

1. Independent/ConstructionRun.lean 14–31 对任一 \(h_G:G.\mathrm{Simple}\)、\(h_\kappa:0<\kappa\)，把 \(\mathcal R=\mathrm{fundedRun}(h_G,h_\kappa)\) 定义为 constructionRun 的 choose。直接对该存在量使用 choose_spec，即有同一 \(\mathcal R\) 的 Campaign、惩罚系数等式和 Funded。
2. R2I/Campaign/Accepted.lean 60–73 的 Funded.stoves 就是 \(\mathrm{Poetry}(\mathcal R.\mathrm{family.path.levels})\)。FullVolume/Cross.lean 30–53 的 Run.makes 和 family 定义、Source/Construction.lean 38–45 的 Makes.wilson 给同一 \(\mathcal R.\mathrm{family.path.Selected}\)。原观测律直接使用其 \(\beta(N,p,N)\)。
3. Gauge/MatrixGroup.lean 20–26 定义紧闭矩阵群。Gauge/Lie.lean 178–182 的 Simple 要求非阿贝尔实单李代数，未额外要求连通。Gauge/Colors.lean 63–74、179–184，Gauge/Casimir.lean 174 给颜色内积和 \(c_G=11 C_A/(24\pi^2)>0\)。分支群情形由 [FILL §1](FILL.md) 处理。

下列断言对每套这样的历史成立，不要求能从任意仅满足 `Selected` 的对象反推时钟小量。

| 来源和行号 | 采用的事实 |
|---|---|
| Lattice/Scale.lean 28–81、99–128 | \(L_i\) 为奇数且 \(\ge3\)，\(R=\mathrm{period}(p)\) 是 4 的倍数，\(d_0=1,\ d_{i+1}=d_i L_i,\ a_i=d_i^{-1},\ n_i=R d_i\)，scale 为 \(\log d_i\)。四根轴同长，本文 \(R\) 用整边。 |
| Gauge/MatrixGroup.lean 99–148、183–215，Gauge/Colors.lean 46、160–173，Gauge/Curvature.lean 62–75，Wilson/Law.lean 29、55–87 | \(q=\|g-I\|_{\mathrm{Frob}}/\sqrt{\mathrm{repDim}}\)，\(s=q^2/2=1-\Re\operatorname{Tr}(g)/\mathrm{repDim}\in[0,2]\)。原密度为 \(e^{-\beta\sum_f s(U_f)}\)，对每条正边概率 Haar。颜色指数用原尺度，面颜色范数不超过 \(q\)。 |
| RG/History.lean 45–158 | 各层参数和一步核。\(J_{i+1}\le J_i+1\)，\(J_i\) 单调趋于无穷，原支持指数单调且正。每步联合密度对两层同步的带符号坐标置换、按比例嵌入的平移和规变有协变等式。 |
| RG/History.lean 165–250 | 对每个 \(N,p\) 和 \(i\le N\)，有合法表示和真带宽 \(\beta_i\in[b_i/2,2b_i]\)，\(b_i=\bar\beta+c_G\log d_i\)，\(c_G>0\) 为固定简单群斜率。顶层恰为原裸场。每步是函数逐点相等的原核推前，且 \(\beta_0=\bar\beta\)。共享路径项的量词在 \(N,i\) 固定后跨 \(p\)。 |
| Source/Construction.lean 45，FullVolume/Stage/Rods.lean 30–46，FullVolume/Shroud/Vigil.lean 54 起 | 源构造的 Wilson 条件是同一个 Selected。Rods 给出了 \(N,p\) 同时选择、逐层组装的一个入口，Vigil 给出另一个构造接口。本文对任何满足上述条件的选择适用。 |
| OPE/Therm/Request.lean 12–34 | Offstage、Poetry 及其延迟购买。对**每层** \(i\) 有 \(L_i\le\log b_i\)，\(J_i,\sigma_i^{-1},C_i,\lambda_i^{-1},a_i^{\rm rel},s_i^{\rm supp}\le C\log b_i\)。这里 \(\sigma_i\) 是 width，\(C_i\) 是 paths，\(\lambda_i\) 是 clip.linear，\(a_i^{\rm rel}\) 是 clip.relaxation，\(s_i^{\rm supp}\) 是 supportExponent。 |
| Integration/NativePreselectedPostnumericPeriodClock.lean 44–65、117–132、182–201，Integration/ChronPreconstruction/Clock.lean 27、63，Integration/RG05Preconstruction/PeriodClock.lean 31、77 | 这些时钟的结论已列出 Poetry，构造中在保护参数之后、实际 Bar 和 Wait 之前调用 poetry_delay。所用一步惩罚系数是预定的正数。未在看过场或选定 \(N,p\) 后加延迟。 |

下面省略 \(N,p\)，讨论从 \(j\ge1\) 到 \(j-1\) 的一步，写
\[
 b=b_j,\ n=n_j,\ L=L_{j-1},\ J=J_j,\quad x=b+\log(2R),\qquad
 M=e^{(\log\log b)^2},\quad B=\lceil(\log b)^2\rceil .
\]
格距的量词为 \(b\to\infty,\ \log(2R)\le b^K\)，\(K\ge1\) 预先固定。故 \(n\le e^{C x},\ n_{j-1}\gg x^A\) 对任意固定 \(A\) 成立，\(\log x=O_K(\log b)\)。一切下文的 \(\operatorname{polylog}(b)\) 指固定次幂的 \(1+\log b\)。原层参数为
\[
 t=b^{-1/2}M,\quad \delta=b^{-11/10},\quad w=e^{-M^{1/5}},
 \qquad \Lambda=2 M^{\theta(J)},\quad 0<\theta(J)\le 1/J .
\]
有 \(M=b^{o(1)}\)，\(\operatorname{polylog}(b)=M^{o(1)}\)，\(\Lambda=M^{o(1)}\)。由 clip.kink 与 metric_zero，\(16\lambda_j<\mathrm{direct}\le1\)。\(\beta_{j+1}=O(b)\) 在 \(j<N\) 时一致成立。

## 2　原核保留标签和 Haar

RG/Patch.lean 29–57、83–98、102–188 给出 \((J+3)L\) 半径、非负总和一的卷滚权、以中心为 1 的 frame 平均最小化、应急轴规标签、预测器和质量。RG/Block.lean 30–80、114–146、158–205 给出相邻 frame 间的 \(L\) 步直连、标签质量 \(p_z(U)\) 和条件密度
\[
 K_j(U,V)=\sum_z p_z(U)\prod_e
  \frac{\exp[-\beta_j\kappa s(V_e\widehat Q_e(U,z)^{-1})]}{z_j},
 \quad z_j=\int e^{-\beta_j\kappa s(g)}\,dg,\qquad
 p_z\ge0,\quad\sum_zp_z=1 .                                       \tag{P7}
\]
\(\kappa>0\) 固定。给定输入时，先独立取各站点 frame 标签，再给定它们独立取各边预测标签，最后各边独立加噪。一步粗边只读其两站点附近 \(O(J+1)\) 粗单位的细输入和局部标签。\(c b^{-\dim G/2}\le z_j\le1\)，左侧取单位附近半径 \(b^{-1/2}\) 的球即可。

RG/Push.lean 33–43 与 RG/History.lean 223–250 令真层密度
\[
 \rho_i(U)=(A.\mathrm{rep}(N,p,i)).\mathrm{eval}(U)/Z_N,\quad
 Z_N=e^{F(R)},\qquad \rho_{j-1}(V)=\int \rho_j(U)K_j(U,V)\,dU.
\]
每层均严格正。若 \(U,U'\) 只相差 \(l\) 条边，
\[
          |\log\rho_j(U)-\log\rho_j(U')|\le C b\,l.                 \tag{P8}
\]
顶层逐面计数。其余层用上一步 \(K_{j+1}\) 比较，每个固定输入和固定标签只改变这 \(l\) 条**输出**，对数比至多 \(2\kappa\beta_{j+1}l\)，再对相同的正权积分。这个估计不经假设的气体正下界。联合密度 \(\rho_j K_j\) 积掉标签后关于两层乘积 Haar 的对数绝对值至多 \(C b n^4\)。事实上 \(\rho_j\) 由 (P8) 与总质量给出，\(K_j\) 由 (P7) 直接给出。

## 3　场无关项和局部读数

RG/History.lean 176–183 及 FullVolume/Scalar.lean 87–100 给出
\[
 \rho_j=Z_N^{-1} e^{v_j n^4-\mathcal A_j}\mathcal G_j,\qquad
 \mathcal A_j=\mathrm{inChannels}+\mathrm{additive},\quad
 \mathcal G_j=\mathrm{gas}.
\]
UVNext/COUPLING_RESET/Reset.lean 50–51、80–96 取标量为平坦值的对数除以站点数。AnalyticBridge/VERIFIED_RESET_STEP/Evaluation.lean 26–30 的 vac 扣掉各平坦读数之和除以站点数。FullVolume/Scalar.lean 97–131 给出剥去标量后固定层的下端，以及固定 \(m,p\) 下 \(v_m\to-\infty\)。没有使用不同 \(p\) 下 \(v_j\) 相同的假设。实际的 \(\beta_N\) 也保留 \(N,p\) 两个下标的依赖。

* RG/PathActions.lean 38–58、84–110、139–190、210–244。带符号方向平均覆盖整个作用。每面有 clipped 价，近场 \(\mathrm{direct}\ q^2/2\)，远场 \(\lambda_j t q\)。kept 时另加 \(\|\ell\|^2/2\)。这两项及三、四次掩膜原子乘 \(\beta_j\)，二次 loop 不乘。行系数、三四次原子有 \(e^{\sigma_j\,\mathrm{length}}\) 加权绝对和预算 \(C_j\)，loop 同型预算为 \(\Lambda\)。kept 的读取半径不超过 \(1+a_j^{\rm rel}\log(2/t)\)，因为 \(q\le2\)。
* Lattice/Path.lean 192–197，Lattice/Site.lean 81，Lattice/Support.lean 43–76，RG/Masks.lean 29–43、70–110、117–168。面 \(q>t\) 才把四个角点全部标旗。健康指支集无旗。读取仅涉及两端在支集中的边，若再读旗则增加一层。记 \(m(P)\) 为由连通并的 \(B\) 球覆盖支集 \(P\) 所需最少球数，直径 \(\le(2B+1)m(P)\)。左导数测试至少包含每边范数 \(\le t\) 的所有方向。
* RG/Activities.lean 37–84、98–140。正则项在健康域光滑，有锚点和上界 \(c_i\)，每锚点的 \(\sum_i e^{s_j^{\rm supp}m(P_i)}c_i\le\delta\)，含零阶至二阶的测试。非健康时项直接置零。强制项有非空 inventory \(\subset P_i\)，非零必满足 \(P_i\cap\mathrm{flags}=\mathrm{inventory}_i\)。其绝对值上界 \(k_i\) 满足对每站点 \(y\)
\[
 \sum_{i:\ y\in P_i} e^{s_j^{\rm supp}m(P_i)} k_i\le w.               \tag{P9}
\]
气体按两两支集不交、inventory 恰好覆盖所有旗的有限集合求和，单项允许带符号。无旗时气体为 1。
* Vac/Caps.lean 37、58–121，Vac/Shelter.lean 19–48、69–90、98–140。原子在健康区每个面颜色范数 \(\le t\)，三四次和 loop 的总绝对费用按站点不超过 \(\beta_j C_j(t^3+t^4)+\Lambda t^2\)。原小球给剥去 \(v_j n^4\) 的积分下端。这些估计在 [CELLS](CELLS.md) 也直接重证。
