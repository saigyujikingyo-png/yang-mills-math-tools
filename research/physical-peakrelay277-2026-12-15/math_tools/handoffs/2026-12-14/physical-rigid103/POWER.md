# 一条相位倍乘同时保留所有重数

## 1　整块极小极大复核

本节是[第 87 轮 RANK (37)–(38)](../../2026-12-13/physical-shift87/RANK.md) 的独立复核。末段改用逐个有限平移群取限，对只读部分坐标也适用。§2 另给能窗内不同正标记之间的共同估计，和同轮 [PRODUCT](../physical-flataudit103/PRODUCT.md) 的重合部分只算一次。

固定第 89 轮[共同运行和两层表](../../2026-12-13/physical-seed89/SOURCES.md)。在任一固定空间上，给定一组同时可读的平移。可以只用某一根轴。记 \(E_{j,\chi}\) 为平移类型 \(\chi\) 中从小到大的第 \(j\) 个能量，减去同一截面的全体首能。重数在复空间中计，缺位为无穷。对每个正整数 \(k\) 有
\[
                  E_{j,\chi^k}\le k^2 E_{j,\chi}.                    \tag{1}
\]
这里 \(j\) 任意，\(k\) 可为偶数。对 \(k=0\) 不作此断言。上一条[单根比较 (43)](../../2026-12-13/physical-shear86/HARMONIC.md)给的是 \(j=1\)。

在每格取有限组平移生成的群。正转移 \(T\) 除以全体首值。令 \(\mathcal E(f)=\langle f,(I-T)f\rangle\)。面作用的保正性和实对称性给
\[
 \mathcal E(\Phi_k f)
 \le k^2 \mathcal E(f)-(k^2-1)\mathcal E(|f|),\qquad
 (\Phi_k f)(x)=|f(x)|e^{ik\arg f(x)} .                              \tag{2}
\]
零处取零。用点对上的 \(1-\cos k\theta\le k^2(1-\cos\theta)\) 即得。后项非正，\(\Phi_k\) 在 \(L^2\) 上保持模且为 Lipschitz 映射，保规范不变性，将 \(\chi\) 送至 \(\chi^k\)。

令 \(A\) 为 \(\chi\) 内前 \(j\) 根的张成空间，\(d=\sup_{\|f\|=1,f\in A}\mathcal E(f)\)。只须讨论 \(k^2d<1\)。取 \(B\) 为 \(\chi^k\) 内费用不超过 \(k^2d\) 的谱空间。它是有限维的，因为 \(T\) 紧。若 \(\dim B<j\)，则
\[
        f\longmapsto \Pi_B\Phi_k f
\]
是 \(S(A)\simeq S^{2j-1}\) 到 \(\mathbb C^{j-1}\setminus\{0\}\) 的连续映射，圆作用权为 \(k\)。确实投影为零会使 Rayleigh 费用严格超过 \(k^2d\)。

这里有个不用奇偶分类的证明。\(j=1\) 直接矛盾。其余情形先归一化到 \(S^{2j-3}\)，取充分小的光滑一致逼近，沿 \(e^{i\theta}\) 作用以权 \(e^{-ik\theta}\) 平均，再归一化，得到光滑同权映射 \(f\)。两球用各自的实 1-形式 \(\omega=\Im\sum\bar z_a\,dz_a\)。源球上 \(\alpha=f^*\omega/k\) 和 \(\omega\) 都旋转不变且在圆方向取 1。令 \(\alpha_t=(1-t)\omega+t\alpha\)，则
\[
 \frac d{dt}\int_{S^{2j-1}}\alpha_t\wedge(d\alpha_t)^{j-1}
       =j\int_{S^{2j-1}}(\alpha-\omega)\wedge(d\alpha_t)^{j-1}=0.
\]
第一步用 Stokes，第二步因各因子在圆方向为零，水平空间仅 \(2j-2\) 维。初值为正，由单位球体上 \(\int(d\omega)^j=(2\pi)^j\) 给出。末值为零，因 \(d\omega^{\vphantom j}\) 在目标球上取 \(j-1\) 次外幂已经超过维数。矛盾。

因此 \(1-e^{-aE_{j,\chi^k}}\le k^2(1-e^{-a E_{j,\chi}})\) 在有限格成立。先定有限平移子群，取极限时用原[共同扭迹和重数](../../2026-12-13/physical-shear86/SEAM.md)。在有限能段可先把上端稍放宽至非原子，逐个有限角色读重数，再撤去放宽。固定 \(j,k\)，由此得到 (1) 对有限限制的比较。取递增的有限平移群并穷尽有理平移，在固定有限能窗内只有有限个编号，限制为指定角色的谱空间递减，故维数下端传到交集。由[普通整数标记 (6)](../../2026-12-13/physical-shift87/INTEGER.md)可写成 \(\chi\leftrightarrow n\in\mathbb Z^d\)。末步不要求任一微观格上倍乘没有混叠。

## 2　正动量的点乘，窗口外至少一半

沿用 [ANGLE (1)–(7)](../physical-affinex103/ANGLE.md) 的低能窗、重数、实格乘积和极限规则。严格正标记的次序可以是三维字典序，也可以只比较一个整数投影，舍掉其核。原常数 \(c=1-1/\sqrt2\) 在全部七式可改成
\[
                            c=1/2.                                \tag{6}
\]
若窗内有 \(s\) 种不同的正标记，第一式还可用 \(c=(1+1/s)/2\)。

确实令 \(r\) 个正交输入 \(f_i\) 的标记为 \(n_i>0\)，
\(d=\sum |f_i|^2\)，\(d_a=\sum_{n_i=a}|f_i|^2\)。
固定共同分母使这些标记之间的加法等式在有限格不产生假重合。用同页 \(P,Q\)，有
\[
 \begin{split}
  \operatorname{Tr} P Q
     &=\sum_{l,i,j}|\langle f_l,f_i f_j/\sqrt d\rangle|^2\\
     &=\sum_{l,i:n_l>n_i}\sum_j
          |\langle f_l\bar f_i/\sqrt d,f_j\rangle|^2\\
     &\le\int\frac{\sum_{l,i:n_l>n_i}|f_l|^2|f_i|^2}{d}
       =\tfrac12\left(r-\int\frac{\sum_a d_a^2}{d}\right)
       \le\tfrac12(1-1/s)r .
 \end{split}
\]
只用窗内正动量正交系上的 Bessel 不等式。第三行仍以零延拓。对低能窗内外作极限与 ANGLE 相同。在单位圆取前 \(s\) 个正 Fourier 角色，\(d=s\)，每对 \(i+j\le s\) 贡献 \(1/s\)，故这个投影常数可达。

特别在第 102 轮同一空间，\(w_i=u_n E_i,\ w_i\ge0\)，
\(d=\log[K(1)/K(32)],\ \alpha=d/31\)，有
\[
 \boxed{\ 
 \frac{M(1)}{K(1)}
 \le\frac{2(1-e^{-J})}{(1-e^{-31v/2})^2}
                    (1+2e^{6\alpha+11v})\quad (v>0).
 \ }                                                             \tag{7}
\]
这里 \(M\) 计所有非零动量。右端不用无穷大长度的真空压力。此界和 [核行 (3)](ROWS.md) 可以取小，不能把同一激发重复计数。
