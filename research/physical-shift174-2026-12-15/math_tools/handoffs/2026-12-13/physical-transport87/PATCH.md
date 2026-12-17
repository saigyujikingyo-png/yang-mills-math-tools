# 时间段长度可以任选，按真实端点平均的有限谱检验

沿用 [SLICE](SLICE.md) 的整片原圆。以下 \(L\ge2\) 是固定时间段的内部整片数，\(n>2L+4\)。连续 \(L\) 个时点记作 \(J\)。给紧邻两端片后，内部的联合律按原 \(K\) 的 \(L+1\) 段连乘再除以 \(K^{L+1}\) 给出。对这一条件律记
\[
 \epsilon=E_{\rm 端点}
 \sup_{|f|\le1}\left[
       \gamma\operatorname{Var}(f)
          -\sum_{i\in J} E\operatorname{Var}
                   (f\mid X_{J\setminus i})\right],\qquad\gamma>0 .
                                                                    \tag{J23}
\]
只读 \(L+2\) 张片，端点按原有限圆的边缘平均。假设
\[
 \boxed{\quad
  \gamma>\frac{12}{(L+1)(L+2)},\qquad
   \lim_{R\to\infty}R^7\log^2(2+R)\limsup_N\epsilon=0 .
       \quad}                                                      \tag{J24}
\]
对每个充分大的固定 \(R\) 内极限为零也足够。则所有指定支撑相均有正隙。相邻两片有 [BRIDGE](BRIDGE.md) 更锐的专用常数。本页重要的是检验按**真实端点和有界测试**给出，允许消失概率的低局部谱。它只更新时间段，各时刻的空间片仍然完整。

## 1　有限原圆上的估计

令 \(H=\sum_i Q_i\)，\(p_j=j(L+1-j)/2\) 在 \(j=1,\ldots,L\)，其它位置为零。记
\(M=\sum p_j=L(L+1)(L+2)/12,\ D=\sum p_j^2\)，
\(\Gamma=(\gamma M^2/L-M)/D>0\)。
对 \(H_z=\sum_i p_{i-z}Q_i\)，有
\[
          \sum_z H_z^2\preceq D H^2+M H .
\]
如 [第 86 轮 PATCH §2](../physical-block86/PATCH.md)，非邻居投影对易，权的平移内积不超过 \(D\)。邻居反对易积不小于 \(-Q_i-Q_{i+1}\)，收费恰为 \(\sum_j(p_j-p_{j-1})^2=M\)。对模至多一的 \(f\)，置 \(E=\langle f,Hf\rangle\)。每个 \(H_z\) 杀死只读其段外的函数。将 \(f\) 先减去段外条件均值，再对所有 \(z\) 一起作 Cauchy。给全部外部后内部仍是同一条件律，故 (J23) 给
\[
 M^2 E^2\le\gamma^{-1}(LE+n\epsilon)(D\|Hf\|^2+M E).
\]
用 \(E^2/(LE+n\epsilon)\ge E/L-n\epsilon/L^2\)，得
\[
             \|Hf\|^2\ge\Gamma E-
                         \frac{\gamma M^2}{D L^2}n\epsilon .
\]
对固定支架且 \(|G|\le1\)，取 \(h(t)=e^{-tH}G\)。这是把均匀单片更新按均值 \(nt\) 的 Poisson 次数平均，仍保幅。对 \(E(t)=\langle h(t),Hh(t)\rangle\) 有 \(E'=-2\|Hh\|^2\)，于是
\[
           E(t)\le E(0)e^{-2\Gamma t}+C_{L,\gamma}n\epsilon ,
                \qquad E(0)\le|\operatorname{supp} G| .           \tag{J25}
\]
这里的支架大小按片数计。此式允许 \(H\) 的极限在零点还有非平凡核。

## 2　消去低速余项

在 [CLOCK (J17)](CLOCK.md) 的证明中，减去 \(E_0h\) 后遇到 \(j=\pm1\) 时，改减去覆盖 \(0,j\) 的一个 \(L\) 片段的段外条件均值。按 (J23)，代价至多
\(\ell_0(h)+\gamma^{-1/2}(\sqrt{E(t)}+\sqrt\epsilon)\)。
因此 (J17) 仍成立，括号里的 \(\sqrt\epsilon\) 换为常数倍的 \(\sqrt{E(t)}+\sqrt\epsilon\)。

取 \(t_*=B\log(2+R)\)，\(B\Gamma>12\)。Poisson 次数版本的传播路径界为
\(\ell_i(h(t))\le |{\rm supp}\,G|(2et/d)^d\)，其中 \(d\) 是离开 \(G\) 支架的片数距离。理由是 [CLOCK §3](CLOCK.md) 中二项式系数的均值改成 \((nt)^d/d!\)。在 \(t=t_*\) 时，除 \(O(\log R)\) 个近点外该上端合计为 \(O(R^{-10})\)。近点用 Cauchy 和 (J25)。于是
\[
       \sum_i\ell_i(h(t_*))
                      \le C\sqrt{\log(2+R)\,n\epsilon}+O(R^{-10}).
\]
按 (J24) 代回修改后的 (J17)，取 \(b=\lceil12\log_2(2+R)\rceil\)，得到
\(\langle(1-\tau_a)F,h(t_*)\rangle\to0\)，其中 \(F\) 和 \(G\) 仍取 [BRIDGE §4](BRIDGE.md) 的两端条件读数。

置 \(U=(1-\tau_a)F\)，在
\[
      \langle U,G\rangle
        =\langle U,h(t_*)\rangle
                  +\int_0^{t_*}\sum_i\langle Q_i U,Q_i h(t)\rangle\,dt
\]
中只有固定个 \(i\) 出现。设它们到 \(G\) 的最小片距为 \(d\)。固定 \(d\) 先取原极限。在 \(t\le d/(4e)\) 用传播路径上端 \(C 2^{-d}\)，在余段按 (J25) 用 \(C(e^{-\Gamma t}+\sqrt{n\epsilon})\)。积分中误差由 (J24) 消失。得到极限绝对值至多
\(C[(1+d)2^{-d}+e^{-\Gamma d/(4e)}]\)。
由 [BRIDGE §4](BRIDGE.md) 的物理正窗接口，
\[
           \Delta_\xi\ge a^{-1}\min(\log2,\Gamma/(4e))>0 .
\]
证明全程没有用指定真空的先验唯一性，也没有用全局均值零原更新的一致谱隙。

(J23) 的有界测试可逐格用原片边分箱计算至任意精度。若把联合律改动总变差 \(\eta\)，每个条件方差的平均值可写成用同一范围内任意预测函数的最小平方误差，变化不超过 \(4\eta\)。端点内的上确界等价于允许测试同时依赖外部两端。故缺额变化至多 \(4(\gamma+L)\eta\)。将整个取片的原联合密度按乘积 Haar 在箱中铺平，每边直径 \(\delta\) 给对数振幅 \(O_L(\beta(Rd_N)^3\delta)\)。附加独立的本地箱内噪声后，段内测试的噪声残差对单片方差和至少付一次，由乘积条件方差分解。均值部分照原箱号计算。所以当 \(\gamma\le1\) 时附加噪声不改变缺额。\(L=2\) 的阈值恰为一，使用专门的 (J6) 更合适。对 \(L\ge3\) 可把充分大的 \(\gamma\) 降到一以内，再按 [RECORD §1](RECORD.md) 在固定 \(R\) 用 \(L+2\) 条同一粗层窄带作双向比较。仍未证真实条件方差达到 (J24)。
