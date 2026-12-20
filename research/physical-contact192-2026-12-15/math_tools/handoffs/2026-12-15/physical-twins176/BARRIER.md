# 真实出发、首次过墙和去向必须在同一层

2026-12-17，TD44–56。下文给的是**上端**，与 [TD15](ENERGY.md) 的下端可同时用。固定 \(n\le C_0v_0\)，需要读 \(n=m_A\) 时显式加这一条件。采用 [TD31–43](CONTACT.md) 的几何，先设 \(R_c\le\sqrt X\)，用 \(\epsilon\) 预算覆盖两份、筛边、去向和首末硬号的全部例外。每层先确定该图再读下列单份量。

## 1　过墙时的作用

写 \(\rho\) 为原单份律，\(S_+=Y(U)+Y(Z)\)。令 \(\nu_j=Y_*(I_j\rho)\)，总质量 \(p_j\)。先定义不分起点方向的边测度
\[
 \begin{split}
 \alpha_{jk}
 &=Y_*\left[\left(L_{jk}^2+
       v_0\sum_C (L_{jk}-H_C L_{jk})^2\right)\rho\right],
              \quad\{j,k\}\in\mathcal E,\\
 \alpha_j&=\sum_{k:\{j,k\}\in\mathcal E}\alpha_{jk},
       \qquad \sum_j\|\alpha_j\|_{\rm mass}\le C .
 \end{split}\tag{TD44}
\]
其中 \(H_C\) 为 TD36 的单份整色完整热浴。上端逐边为 \(C Q_{jk}\)，用 TD35、36。只需要平衡场、外壁和同一场上的单色条件期望。这里没有用保和对的多步转移估算任何一张表。

对从 \(j,l\) 出发的有序对定义三份测度
\[
 \begin{split}
 \lambda_{jl}&=\nu_j*\nu_l,\\
 \eta_{jl}&=\sum_{\substack{k\in\mathcal R(j),\ r\in\mathcal R(l)\\
                               (k,r)\ne(j,l)}}\nu_k*\nu_r,\\
 \chi_{jl}&=\alpha_j*\nu_l+\nu_j*\alpha_l .
 \end{split}\tag{TD45}
\]
星号是未归一测度卷积。写 \({\rm ov}(\lambda,\eta,\chi)\) 为三者对其和的密度逐点取小再积分，零测度处取零。两份时也这样记。对任意给定 \(0<\epsilon<1\)，可选 TD41、42 的参数使
\[
 \boxed{\quad
 \mathcal L_n\le C(1+C_0)\sum_{j,l}{\rm ov}
                 (\lambda_{jl},\eta_{jl},\chi_{jl})+\epsilon .
 \quad}\tag{TD46}
\]
上端常数不随精度增长。真正给 \(\epsilon\) 选图时允许 \(C_0\) 固定在先，充分大的层可依赖这两者。

**证明。** 固定起号 \(j,l\)，首次出现一个不同于该侧起号的过半号。初始已经有多号过半的事件总量是 \(O(1/X)\)，用 TD35。去掉 TD38、41–43 中的例外，若末号对不同，这次首次出现一定存在。发生在第一份时，按 TD40 后的扣组论证，在紧前批端点有
\[
              L_{jk}(U)>1/4,\qquad F_l(Z)>1/2,
              \qquad \{j,k\}\in\mathcal E .\tag{TD47}
\]
第二份先变则交换两份。这个推理甚至容许同批两份都变。

给每个 \(j,l\) 任取总和的 Borel 集 \(B_{jl}\)，写 \(b={\bf1}_{B_{jl}}(S_+)\)。在 TD37 中用 \(b L_{jk}(U) F_l(Z)\)。每批严格保持 \(S_+\)，故 \(P_i\) 与 \(b\) 对易。以同一原场上的 \(b(H_C L_{jk})(U)(H_C F_l)(Z)\) 作条件域内的近似，单批误差至多
\[
 2E b\left[(L_{jk}-H_C L_{jk})^2(U) F_l^2(Z)
          +(H_C L_{jk})^2(U)(F_l-H_C F_l)^2(Z)\right] .
 \tag{TD48}
\]
完整热浴不保持 \(S_+\)，这里从未把 \(b\) 移进 \(H_C\)。沿 \(n\) 轮求和，第二项再对所有 \(j,k,l\) 求和，舍掉 \(b\) 后由 TD33、35、36 得 \(C C_0/X\)。第一项及 TD37 的初始项用 \(F_l^2\le 2 I_l+2|F_l-I_l|^2\)，误差总计至多 \(C(1+C_0)\zeta+o(1)\)。其余项先取产品原律，再读 \(S_+\)，恰由 TD44 卷积支付。故首末异号对事件在好路上的 \(S_+\) 测度 \(\mu_{jl}\) 满足
\[
 \begin{split}
 &\mu_{jl}\le\lambda_{jl},\qquad \mu_{jl}\le\eta_{jl},\\
 &\sum_{j,l}\mu_{jl}(B_{jl})\le
 C(1+C_0)\left[\sum_{j,l}\chi_{jl}(B_{jl})+\zeta\right]+o(1).
 \end{split}\tag{TD49}
\]
前两个支配各自在一端用平稳性和乘积律。给每行取 \(B_{jl}\) 为三者中 \(\chi\) 密度最小的部分，其余按另外两份较小者分，即有 TD46 的概率上端。最后用 \(\mathcal L_n\le C\Pr\{\text{首末有序号对不同}\}\)。这一式把 TD2 的全部楔积亏损写成首末向量平方差的一半，用 \(p_j\asymp M^{-1}\) 再除 \(\binom M2\)。没有把有序号对的变化一概按无序换号处理。

## 2　只删渐消比例的号，不限 \(c\) 的两份测度

若只需过墙与出发的重叠，TD32 中改用 [EC8](../physical-echo174/SETUP.md) 的 \(J=J_*\)，取 \(\eta=1/2\)。这只删 \(O(\sqrt X)\) 个号。令
\[
 \tilde\alpha_j=v_0 Y_*\left[\sum_C(F_j-H_C F_j)^2\rho\right].
 \tag{TD50}
\]
有 \(\sum_j\|\tilde\alpha_j\|_{\rm mass}\le C,\ \sum_j\|F_j-I_j\|^2=o(1)\)。误差由 EC4、14。对导数，源 \(h\) 外若所有组均报 \(j\) 且至少两票，则源导数为零。若有一组报别号或失败，用 EC13 和 EC8，求和至多 \(C\)。余下情形若其余全报 \(j\) 却不足两票，需在固定一批 24 组中有 23 组报 \(j\) 却无票。这里无需 PC63 的逐号 \(b_j\) 上端，理由另列如下。

令 \(d_j\) 为 EC8 的号错率，\(G_{hj}=J_{hj}{\bf1}_{w_{hj}<4/5}\)。保留号有 \(X d_j\le X^{-1/2}\) 且 \(b_t(J_{hj})\le X^{-1/2}\)，其中 \(t\) 为最外壁宽度。故
\[
 X_c E G_{hj}\le C X^{-1/4},\qquad
 \|K_{G_{hj}}\|_{\rm HS}^2\le C X^{-1/4} .
 \tag{TD51}
\]
第一式用 EC14 及 \(\gamma=1/4\)，第二式用 EC3。24 组仍取 TD32 原几何。按 PC70 以两个 Hilbert–Schmidt 范数及其余算子范数收迹，单号仅付 \(C X^{-23/8}\)，求和仍小。这样定义 TD50，无须 TD33 的覆盖项即可得到所用的两项上端。

现对任何 \(c\) 有
\[
 \boxed{\quad
 \mathcal L_n\le C(1+C_0)
 \sum_{j,l}{\rm ov}(\nu_j*\nu_l,\tilde\alpha_j*\nu_l)+o(1).
 \quad}\tag{TD52}
\]
直接在原整步的两端以 \(F_j(U) F_l(Z)\) 逼近起号对指示，平方误差对所有号求和为 \(o(1)\)。把每行任意 \(S_+\) 指示乘入，仍有此界。对这些带指示的读数，\(1-T^n\preceq n(1-T)\)。一次 \(T\) 内只走固定数目的投影，用平方三角和各步平稳性，再用 TD48，把 \(L_{jk}\) 改成 \(F_j\)。第一项如前，第二项在 \(H_C F_j\) 处用
\(\sum_j\|H_C F_j-I_j\|^2=o(1)\)，由 TD50 和逼近界相加。交换两份求和，在余集用起号质量取小。最后用 \(\min(a,b+c)\le\min(a,b)+\min(a,c)\) 得 TD52。TD50 的表使用本段筛号，TD52 的起始 \(\nu_j\) 始终取全体硬号。

## 3　可否证的两种极端

**出发总和与过墙总和错层。** 任取中心 \(a_j\in\mathbb R\) 与共同半宽 \(w>0\)，允许随层而变，写
\[
 e=\sum_j\nu_j\{|Y-a_j|>w\},\qquad
 b=\sum_j\tilde\alpha_j\{|Y-a_j|\le3w\}.
 \tag{TD53}
\]
则 \(\mathcal L_n\le C(1+C_0)(e+b)+o(1)\)。对起点卷积只需保留 \(|S_+-a_j-a_l|\le2w\)，舍弃质量总计至多 \(2e\)。余下若第二份也在本窗，则第一份距 \(a_j\) 至多 \(3w\)。以 \(\sum\|\tilde\alpha_j\|_{\rm mass}\le C\) 求和即可。即使大量不同号对的中心和严格相等，若两项同时消失，仍不能有固定下降。TD46 的边测度可作同样检验，须保留筛图精度误差。

**有限去向中的大量抵消。** 若 \(R_c=O(1)\) 且沿子列 \(\mathcal L_n\ge\delta>0\)，在该子列取 TD46 的 \(\epsilon<\delta/2\)，每行去向数至多固定 \(D_0\)。于是至少 \(\kappa M^2\) 个起号对各有一个不同的去向对满足
\[
 {\rm ov}(\nu_j*\nu_l,\nu_k*\nu_r,\chi_{jl})
                         \ge \kappa/M^2 .\tag{TD54}
\]
这里 \(\kappa=\kappa_{\delta,C_0}>0\) 也可依赖 \(R_c\) 上端。确实每行质量至多 \(C/M^2\)，每行 \(\eta\) 至多 \(D_0^2\) 项，逐点取小可先按去向分开求和。

再假设 TD53 的 \(e=o(1)\)。去向关系对称，故可同时舍去首末偏窗质量 \(O(D_0^2 e)\)。在尚有正量的一批起号对上，至少有一侧改号。交换两份后可令第一侧改号，且
\[
 k\ne j,\quad k\in\mathcal R(j),\quad r\in\mathcal R(l),\qquad
          |(a_k-a_j)+(a_r-a_l)|\le4w .
 \tag{TD55}
\]
从这么多起号对中固定一只 \(l\) 仍有 \(\kappa' M\) 个不同的 \(j\)，再固定一只 \(r\) 只损失有界倍。所得 \(j\to k\) 的入度、出度有界，贪心取不交边。因此有 \(\kappa''M\) 对**两两不共号**的有向改号同时满足
\[
             |a_k-a_j-d|\le4w,\qquad d=a_l-a_r .\tag{TD56}
\]
允许 \(d=0\)。若所有这种宽度的区间都装不下线性多条不交边，固定下降即被排除。反向不能从中心配平推出过墙测度重叠，更不能从重叠推出低费用的连通路径。TD46 所用的两份伙伴始终从一次独立启动向前，不提供任意按中心配对的自由。
