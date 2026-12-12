# 两个空间轴一起走的严格收益

## 1　结论

使用 [MARKS](MARKS.md) 的 \(p_n,\ d_\chi,\ T,\ \epsilon=h^{3/50}\)，真实 Wilson 价及真实 Gauss 投影。对任意两个非平凡中心特征标 \(\chi,\sigma\)，假定它们在三条空间轴上的非平凡支撑不交。设
\[
 S_\chi=\min_{i,z:\chi_i(z)\ne1}S_i(z),\qquad
             \Delta_{\chi,\sigma}=d_\chi+d_\sigma-d_{\chi\sigma}.
\]
则对所有充分小的 \(h\)，
\[
 \boxed{\displaystyle
 e^{-(S_\chi+S_\sigma-c L^{-3/2})/h}
       \ \le\ \Delta_{\chi,\sigma}\
       \le e^{-(\sqrt{S_\chi^2+S_\sigma^2}-C\epsilon)/h}.}            \tag{J1}
\]
特别 \(\Delta_{\chi,\sigma}>0\)，而且它严格超过 \(d_\chi d_\sigma\) 一个指数因子，仍比 \(\min(d_\chi,d_\sigma)\) 小一个指数因子。若用 \(\delta_\chi=1-e^{-d_\chi}\)，则
\[
 \delta_\chi+\delta_\sigma-\delta_{\chi\sigma}
    =\delta_\chi\delta_\sigma
       +e^{-d_{\chi\sigma}}(1-e^{-\Delta_{\chi,\sigma}}).
                                                                    \tag{J2}
\]
故 \(\delta\) 的加法修正同样为正，其主部由 \(\Delta_{\chi,\sigma}\) 给出。仅靠算子恒等式中正的 \(\delta_\chi\delta_\sigma\) 得不出 (J1)。

对任意两条不同轴 \(i,j\) 及任意非单位 \(z,w\)，令 \(\xi=\xi_i(z)\xi_j(w)\)，第三轴固定单位。每个固定 \(C_1>7/4\)，均匀于 \(n_0\le n\le h^{-C_1}\)，
\[
 \begin{split}
 p_n(\xi)&\ge \exp[-(S_i(z)+S_j(w)-c L^{-3/2})/h],\\
 \frac{p_n(\xi)}
      {p_n^{(i)}(z)p_n^{(j)}(w)}
                  &\ge\exp[c' L^{-3/2}/h].
 \end{split}                                                        \tag{J3}
\]
(J1)–(J3) 只需第 71 至 78 轮的输入。再用 [LIFT (L1)](LIFT.md) 后，(J3) 可将 \(n_0\) 降至 \(P_0(L)/h\)。这里用真实扭转概率。只在 (J1) 读角色组合的对数谱差，没有由 (J3) 断言每个混合位移的对数 Fourier 系数都正。

## 2　同时有根转动

取 \(z,w\) 的最短对数 \(a,b\)，都取在同一极大环面。可以使至少一根 \(\alpha\) 对它们的取值都非零。事实上先取 \(\alpha(a)\ne0\)。\(b\) 的 Weyl 轨道张成全空间。为见此，轨道张成空间 \(W\) 在所有根反射下不变，每个根向量或与 \(W\) 正交，或由反射差知属于 \(W\)。若 \(W\) 非零且非全，则根系可正交分解，与简单性矛盾。故可将 \(b\) 作 Weyl 变换满足要求。中心值不变，二者在该根上的值均为 \(\pm 2\pi\)。对任一中心商同样适用。

路径只在第 \(i,j\) 方向取常边
\(\exp(s a/L_i),\exp(t b/L_j)\)，其他方向取单位。它们交换，全时刻平坦。记 [第 76 轮 BLOCK](../small-bridge76/BLOCK.md) 的频率差在此路径上的值为 \(W_{ij}(s,t)\)，单向分别为 \(W_i(s),W_j(t)\)。对 \(r>0\) 置
\[
  F_l(r,\theta)=\sum_{p=0}^{L_l-1}
          e^{-r(2-2\cos((2\pi p+\theta)/L_l))},\qquad
  f(r)=\int_{-\pi}^{\pi}e^{-r(2-2\cos u)}\,\frac{du}{2\pi}.
\]
每个 \(F_l(r,\theta)\le F_l(r,0)\)，因
\(e^{-2r}\exp(r e^{\mathrm iu})\exp(r e^{-\mathrm iu})\)
的 Fourier 系数非负，求离散和后只留 \(L_l\) 的倍数。

按 [SPECTRAL §1](../small-flat71/SPECTRAL.md) 的 \(\omega\) 对数积分及
\(\log(1+\lambda/v)=\int_0^\infty e^{-rv}(1-e^{-r\lambda})\,dr/r\)，平坦表上逐根作空间 Fourier 分解，给出精确式
\[
 \begin{split}
 W_i(s)+W_j(t)-W_{ij}(s,t)
    =\sum_{\alpha}\int_0^\infty\!\frac{f(r)}{r}
       &\big[F_i(r,0)-F_i(r,s\alpha(a))\big]\\
       {}\cdot&\big[F_j(r,0)-F_j(r,t\alpha(b))\big]
                                        F_k(r,0)\,dr \ \ge0 .
 \end{split}                                                        \tag{J4}
\]
\(k\) 为余轴，根取正负两份，Cartan 模相消。每个 \(\omega\) 的积分本身有限，零本征值对应零。没有在一份空间面价上引入额外的 \(1/2\)。

当 \(s,t\in[1/4,3/4]\) 时，上段共同的根给出两个距整圈均至少 \(\pi/2\) 的相角。取 \(r\in[C_0 L^2,2C_0 L^2]\)。将 \(2\pi p+\theta\) 选到长度 \(2\pi L_l\) 的中心区间，由 \(2-2\cos x\ge4x^2/\pi^2\) 可将相应 \(F_l(r,\theta)\) 上界为
\(\sum_{p\in\mathbb Z}\exp[-4C_0(2\pi p+\theta)^2/\pi^2]\)。取 \(C_0\) 足够大即可小于 \(1/2\)。三个无角的 \(F_l\) 都至少一，且从 \(|u|\le r^{-1/2}\) 得 \(f(r)\ge c r^{-1/2}\)。故 (J4) 在这个中段至少 \(c/L\)。

## 3　实际路径及原核

把两份 [CENTRE (C2)](../small-bridge76/CENTRE.md) 的最优定时路径在 \(s=t=1/2\) 处对齐。端点沿中央平坦表停留，取覆盖两个时间区间的最短共同区间。各路径的参数速率
\[
  \dot s=\sqrt{2W_i(s)}/\ell_i,\qquad \ell_i=\sqrt V\,|a|/L_i
\]
至多 \(C\sqrt{L_i}\)，因 \(W_i\le CV/L_i\)。另一轴同理。故共同中段时间至少 \(c/\sqrt L\)。速度平方精确相加，(J4) 使总连续作用至多
\[
                 S_i(z)+S_j(w)-c_4 L^{-3/2}.                        \tag{J5}
\]
时长、弧长、最大速度至多 \(CL\)。端表的缝可同时用两份交换的逐点规变摊开。移动过程中无需穿过非平坦表。

以步 \(h\) 采样，末段停至整数步，再在两端各加一步原位。离散动能由 Cauchy 不增。频率和由 [BLOCK (B2)](../small-bridge76/BLOCK.md) 付 \(O_*(h)\) 的取样误差。对 \(X\in\mathcal H_1,Y\in\mathcal H_\xi\)，按 [CENTRE §2.1](../small-bridge76/CENTRE.md) 的两端规变球，有 \(R=O_*(h^{2/3})\)。用 (B1) 和块宽 \(\lceil h^{-1/2}\rceil\) 得作用的附加价 \(O_*(h^{1/3})\)，其中 \(R^2/h\) 已计，外面两份原位步消掉 \(R\sqrt{K/h}\)。将 \(\Lambda\) 换回真空首值只花 \(O_*(\kappa)\)，两端 \(\|\psi\|_\infty\) 的对数及规变球费用乘 \(h\) 都是 \(O_*(h)\)。记总步数为 \(b\le CL/h+4\)，由 (J5) 得
\[
 T^b(X,Y)\ge\psi(X)\psi(Y)
         \exp[-(S_i(z)+S_j(w)-\tfrac12 c_4 L^{-3/2})/h].
\]
于是 [RATES (F4)](RATES.md) 直接给 (J3) 第一行。分母为 \(m\operatorname{Tr}(T_1^n)\le 2m\)，这里 \(T_1\) 指全平凡扇区，\(n\ge P_0(L)/h\) 已足。第二行对 \(n\ge n_0\) 用 (F2) 的单轴上端，较短部分用 (L1)。因为
\(O_*(\kappa)+O(\epsilon)+O(h|\log h|)=o(L^{-3/2})\)，两行可统一缩小常数。

## 4　分离真实乘积项

空间反射可单独逆转任一轴。对边作反向取逆时平移缝的位置与原约定可能不同，两位置间相差一份中心顶点规变，在物理空间上相同。故真实物理谱在该轴特征取逆下相同。特别 \(d_{\chi\sigma}=d_{\chi\bar\sigma}\)。写 \(U=1-\operatorname{Re}\chi,\ W=1-\operatorname{Re}\sigma\)。由 [MARKS (M7)](MARKS.md)，
\[
 \mathbb E_{p_n}UW
     =(1-e^{-nd_\chi})(1-e^{-nd_\sigma})
         +e^{-nd_{\chi\sigma}}-e^{-n(d_\chi+d_\sigma)}
                    +O(e^{-c n\kappa}).                             \tag{J6}
\]
在 \(n=n_0\) 取分别实现 \(S_\chi,S_\sigma\) 的 \(i,z,j,w\)。它们是不同轴，(J3) 的缝上 \(UW\) 是固定正数。第一项至多 \(n_0^2e^{-(S_\chi+S_\sigma-C\epsilon)/h}\)，由 [TWIST (11)](../spatial-clock77/TWIST.md)。误差比 (J3) 更小。故两指数的差严格为正，且由中值定理至多 \(n_0\Delta_{\chi,\sigma}\)。缩小 \(c\) 给 (J1) 下端。上端用 (M1) 及反射得
\[
       \Delta_{\chi,\sigma}=\sum_{\eta\ne1}U(\eta)W(\eta)r_\eta .
\]
凡有贡献的 \(\eta\) 至少在两组互不相交的轴上分别被检测，故 \(D_\eta\ge\sqrt{S_\chi^2+S_\sigma^2}\)。由 (M3) 得证。

最后在所有整数 \(n\ge n_0\)，真实协方差满足
\[
   \operatorname{Cov}_{p_n}(U,W)
     = e^{-nd_{\chi\sigma}}(1-e^{-n\Delta_{\chi,\sigma}})
                            +O(e^{-c n\kappa})>0.                  \tag{J7}
\]
严格性在任意大 \(n\) 也保持，因 \(d_{\chi\sigma}=o(\kappa)\)，且
\(1-e^{-n\Delta}\ge c\min(1,n\Delta)\ge e^{-C L^2/h}\)，而 \(n_0\kappa\gg L^2/h\)。在 \(n_0\le n\le h^{-C_1}\) 内，(J6) 甚至给
\(\mathbb E_{p_n}UW=n\Delta_{\chi,\sigma}(1+O(e^{-c'L^{-3/2}/h}))\)。这些是绝对乘积近似中会消失的正关联。

