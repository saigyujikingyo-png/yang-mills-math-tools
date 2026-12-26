# 一次变号的样本究竟要和哪些普通样本混淆

沿 [CG1–18](PROBE.md)。以下所有估计在同一原普通圆 \(P\) 上解释，变号权 \(a_{ig}\) 仍按 [SS21](../physical-sheet186/RATES.md) 从相同几何的扭圆取。固定 \(g\ne0\)，令
\[
 D_g=\sum_{gi\ne i}a_{ig},\quad
 w_i={\bf1}_{gi=i}(-h_i)_+,\quad h_i=\mathcal X p_i-1.
 \tag{CG19}
\]
\(D=\sum_{g\ne0}D_g\)。不用 \(D_g\) 的正下端。\(Y\) 在四向有余隙的真盒内。可取完整盒内原边。简记 \(\sigma_i=P(Y\in\cdot\mid F_t=i)\)。

## 一　只收费给先验偏低的固定号

构造三张正测度
\[
  R=\sum_{gi\ne i}a_{ig}\sigma_i,\quad
  N=\sum_i w_i\sigma_i,\quad
  B=\sum_{gi=i}(h_i)_+\sigma_i.
\]
CG3 是 \(\|R+B-N\|_{\rm var}\le C_\eta\)。于是
\[
 \boxed{\quad D_g-C_\eta\le
 \inf_{0\le T\le1}\{R(1-T)+N(T)\}
 =\int\min(dR,dN)\le D_g .\quad}                                 \tag{CG20}
\]
确实，最优改进为 \(\int(dR-dN)_+\le C_\eta\)。这里 \(T\) 报告「会变号」。即使把整份 \(B\) 排除在假阳性费用之外，改进也至多常数。若 \(D_g\to\infty\)，按 \(R/D_g\) 作正例，按未重归的 \(N/D_g\) 收假阳性，任何检验的代价渐近至少一。**这不表示归一到相同总量的两类样本在 TV 下趋同。**

取一只公共记录 \(y\)，在 \(dR\wedge dN\) 下分别以后验 \(a_{ig}\,d\sigma_i/dR\)、\(w_j\,d\sigma_j/dN\) 独立给正负真号。积分得一张非负配对矩阵 \(m_{ij}\)，满足
\[
 \sum_jm_{ij}\le a_{ig},\qquad
 \sum_im_{ij}\le w_j,\qquad
 \sum_{ij}m_{ij}\ge D_g-C_\eta .                                  \tag{CG21}
\]
限 \(gi\ne i,\ gj=j,\ h_j<0\)。配对保留同一记录。当要求两个号各自满足某种依赖记录的条件时，只扣各侧的原加权失败量。数目的必要界也由此得到。任取正例号组 \(I\)，若能与之相配的负例只有 \(k\) 个，则
\[
       \sum_{i\in I}a_{ig}\le C_\eta+\sqrt{k}\,\|w\|_2 .          \tag{CG22}
\]
不需要预先知道哪一枚固定号吸收哪一项。取任意固定份数的 \(\sigma_i^{\otimes m}\) 亦成立，由 CG4。

## 二　只用普通圆的检验

给任意规则 \(T\)，令 \(e_i\) 为在行 \(i\) 上误判 \(gi=i\) 的概率。由 CG20 和 SS21–27 的平方和，
\[
 \begin{split}
 D_g&\le C+C\sqrt{\sum_i e_i^2}
     \le C_\eta\big(1+\sqrt{X\epsilon_g}\big),\\
 \epsilon_g&=\inf_T P\{T(Y)\text{ 误判 }gF_t=F_t\}\\
           &=E_P\min\{P(gF_t=F_t\mid Y),P(gF_t\ne F_t\mid Y)\}.
 \end{split}                                                      \tag{CG23}
\]
第一行第二个不等式对最优规则取值。因为 \(\sum h_i^2=O(1)\)，\(p_i<1/(2\mathcal X)\) 的号至多常数个，其余号上把 \(\sum e_i^2\) 换成 \(2\mathcal X\sum p_i e_i\)。取同一记录 \(Y\) 下的两个真实条件副本，记「是否固定」位的分歧率为 \(v_g\)。逐个后验概率 \(z\) 用 \(\min(z,1-z)\le2z(1-z)\le2\min(z,1-z)\)，得
\[
  \epsilon_g\le v_g\le2\epsilon_g,\qquad
              D^2\le C_\eta(1+X\sum_{g\ne0}v_g).                  \tag{CG24}
\]
从普通真实根出发，条件给 \(Y\) 后保持其余场的平衡律，任意同根两份独立分支的终位分歧率是 \(v_g\) 的**下端**。用这种数据直接上代 \(v_g\) 会反向。普通上端可用预定分类规则的真实误差，也可用后端的谱残差。

若一份试验给一组 \(e_i\)，按条件积作 \(2k-1\) 次多数，失败率至多 \(2^{2k-1}e_i^k\)。由 CG4，
\[
               D_g\le C_{\eta,k}\big(1+\sqrt{\sum_i e_i^{2k}}\big).
 \tag{CG25}
\]
例，除 \(b\) 个号外均能使 \(e_i\le X^{-\alpha}\)，\(\alpha>0\) 固定，则 \(D_g=O_{\eta,\alpha}(1+\sqrt b)\)。这里的多数是条件行的论证，实际观测的多段依赖已在 CG16 以前付过。它不要求原圆能并排容纳 \(2k-1\) 个同样宽的盒子。

## 三　按整张条件律配对

取原两片 \(-1/8,1/8\) 上的实测表 \(T_0\)，空间各轴仍有固定空隙。令 \(\nu_i=P(T_0\in\cdot\mid F_t=i)\)。任意固定 \(\delta,\kappa>0\)，存在不重用质量的配对，满足 CG21 的两项容量约束及
\[
 \boxed{\quad m_{ij}>0\Longrightarrow
  {\rm TV}(\nu_i,\nu_j)\le\delta,\qquad
  \sum m_{ij}\ge D_g-C_{\eta,\delta,\kappa} X^\kappa .\quad}      \tag{CG26}
\]
TV 在此取事件上确界。若 \(D_g\ge X^\epsilon\) 沿子列成立，取 \(0<\kappa<\epsilon\)。则有 \(\Omega(D_g^2)\) 个先验偏低的固定号，每个都接近某个变号号的整张局部条件表。正例端亦至少有同阶号数。更精细地，给定任意变号号集 \(I\)，令 \(N_\delta(I)\) 为可匹配的全部负例号，便有
\[
       \sum_{i\in I}a_{ig}
       \le\sum_{j\in N_\delta(I)}w_j+C_{\eta,\delta,\kappa}X^\kappa.
 \tag{CG27}
\]
全部 \(I\) 共用同一矩阵和同一误差。若多种读数能在相同两片同一开盒上合并，先取联合记录再投影即可。

证明用 [CL1–10](../physical-column184/CENSUS.md)，将其例外指数改成任意小的固定正数。\(M=X+O(1)\)。取 \(0<\theta<\min(1/2,2\kappa)\)，CL8 对 \(d_i^2\) 及每个固定端点误差平方均以 \(M^{-\theta}\) 作门槛。由 CL3–4、SP1，移出的号数至多 \(M^{\theta+o(1)}\)。取 \(\zeta=\delta/4\)，
\[
    t=\min(\zeta/16,\theta/8),\quad
    \eta_0\le t\zeta/16,\qquad \xi=t\zeta/2 .
 \tag{CG28}
\]
这里 \(\eta_0\) 是 [SP3–7](../physical-split182/AVOID.md) 的热根门槛。CL5–7 仍成立，CL9 换成
\[
  C_{\delta,\theta,h_0,I}
    (M^{-t\zeta}+M^{-\theta+2t})\le M^{-\xi}.
 \tag{CG29}
\]
先定奇数 \(h_0\) 使 \(\xi(h_0+1)/2\ge3\)。在固定开区间 \(I\Subset(0,1/32)\) 内沿时间平移读 \(O_{\delta,\theta,I}(\log M)\) 次。CL10 和换回原律仍只对整个失败事件使用一次 B18，因此总拒绝率为 \(O(1/X)\)。CL 所用远号与本页 \(F_t\) 若仅到 \(O(1/X)\) 错率相合，先将拒绝率加上该量，再按行剔除两张条件表相差超过 \(\delta/4\) 的号。两份联合律的总变差给额外常数个例外，并在 CL 以 \(\delta/2\) 起算。此时 CG28–29 相应代 \(\delta/2\)。

把全部平移记录作为 CG21 的一只真盒 \(Y\)。其四向仍有共同空隙，CG20 不按读数次数收费。移出号在正负两侧的质量至多 \(CM^{\theta/2+o(1)}\)，以平方和计。两端任一保留号被拒绝的总加权量至多常数，用 CG23 的同一换权。留下的配对共享同一条真实记录，两个号均未被拒绝，CL2 即给所需距离。证毕。

**量词限制。** CG26 尚容许比任何正次幂都慢的 \(D_g\) 发散。CG20–25 没有这项损失。CG26 按固定 \(\delta\) 控制整张局部条件律，不能自行推到在绕行带上改变中心标架后的条件律。单纯把同一开盒内的规范不变量读得更多，仍须证明其能判断稳定子。
