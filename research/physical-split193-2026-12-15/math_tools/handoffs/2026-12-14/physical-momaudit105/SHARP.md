# 有界能窗内的整数动量与逐动量最低能量

本页用 [WINDING (W1)](WINDING.md) 和 [审稿 §2–3](AUDIT.md) 回到物理谱。
固定任一形状正紧矩形 \(\mathcal A\)，设
\[
   a_{\mathbf a}(m)=2\pi\Big(\sum_i(m_i/a_i)^2\Big)^{1/2},
   \qquad M_H=H^{D/2}\ell^{\mathbf1_{D=3}} .
\]
以下所有结论都在 [总稿](README.md) 所列纸面输入下。
给任意固定有限 \(R\)，
\[
 \boxed{\ \sup_{\mathbf a\in\mathcal A}
           \sup_{j:w_j\le R} (a_{\mathbf a}(m_j)-w_j)_+\ \longrightarrow 0.\ } \tag{S1}
\]
给任意固定 \(m\in\mathbb Z^3,\ \xi>0\)，则一致于 \(\mathbf a\in\mathcal A\) 有
\[
 \#\{j:m_j=m,\ |w_j-a_{\mathbf a}(m)|\le\xi\}
                      \asymp_{m,\xi,\mathcal A} M_H .              \tag{S2}
\]
所以若 \(E_{m,h}\) 是标号 \(m\) 内计重的第 \(h\) 个能级，
对每个固定 \(m,h\)，以及整体的首个非零动量，均有
\[
 \boxed{\quad u E_{m,h}(u\mathbf a)=a_{\mathbf a}(m)+o(1),\qquad
          \inf_{m_j\ne0} w_j=\frac{2\pi}{\max_i a_i}+o(1) .\quad}    \tag{S3}
\]
这里的误差沿 \(u\downarrow0\)，不宣称在固定 \(u\) 有无误差的光锥不等式。
尤其没有把零动量扇区的能量放到这条下界上。

## 1　从离散空间平移恢复有界能窗内的所有整数

先固定有理形状。省略 \(a_{\mathbf a}(m)\) 的下标。
给 \(0<\xi<1\)，取固定 \(0<\delta<1/10,\ L\ge1,\ P>0\)，使
\[
 4\delta(R+\xi)<\xi/4,\qquad
  (3\xi/4)L>D/2+3,\qquad P>D/2+LR+3.
\]
取 \(k=\lceil L\ell\rceil\)。对 [AUDIT §2](AUDIT.md) 每个 \(q\le J\)
选一个原周期，用 [TRANSFER (18)](../physical-segments105/TRANSFER.md)
在全部整位移上取离散 Fourier 平均。
普通迹至多 \(H^{D/2+o(1)}\)，加性误差不因归一平均而放大。
按 [WINDING (W1)](WINDING.md) 得
\[
 \sum_{m_j\equiv\bar m\bmod(L_i)} e^{-k w_j}
   \ \le\ H^{D/2+o(1)}
      \big(\exp[-(1-4\delta) k a_{\mathcal B}(\bar m)]+H^{-P}\big)
             +\epsilon_\infty .                                   \tag{S4}
\]
具体用 \(e_0^k\mathcal Z_0=K_N(k;0)+O(\epsilon_\infty)\)，
对 \(\widehat{\mathcal Z}(\bar m)\) 取模上界。
每个 \(H\) 的 \(L_i\) 是有限整数，全部角 \(b_i/L_i\) 都与该中间格对齐。
[小盒稿 §18.1](../physical-curvature104/README.md) 的全三轴同格比较
把左端变成物理谱的余类质量，原表上的每个权非负。
若移位惯例反号，只换 \(\bar m\mapsto-\bar m\)，最小模相同。
各 \(q\) 在 \(H\) 固定后可分别取 \(N\to\infty\)。
若需回避 \(n\) 随 \(N\) 的选取，直接将 (S4) 左端沿
\(\bar m\bmod q\) 汇总，\(q\mid L_i\)，项数为 \(\ell^{O(1)}\)，
右端改用 \(q\mathbb Z^3\) 余类的最小模，仍有同一上界。
以下只使用这个较弱的 \(q\) 版本。

给 \(w_j\le R\)，取 \(m_j\bmod q\) 的最小模代表 \(b(q)\)。
若 \(a(b(q))\ge w_j+\xi\)，则
\((1-4\delta)a(b(q))\ge w_j+3\xi/4\)。
在 (S4) 乘 \(e^{k w_j}\) 后右端趋零，左端至少一，矛盾。
所以对所有 \(q\le J\)，
\[
        a(b(q))<w_j+\xi,\qquad |b(q)|_\infty\le C_{\mathcal A,R}.
\]
此处后一个常数可取 \(1+(R+1)\max_{\mathbf a\in\mathcal A,i}a_i/(2\pi)\)。
取固定整数 \(q_0>2 C_{\mathcal A,R}\)。
只用 \(q=q_0 t,\ 1\le t\le\lfloor J/q_0\rfloor\)，
各代表模 \(q_0\) 相同且差小于 \(q_0\)，故全部相同。
于是每个 \(m_{j,i}-b_i(q_0)\) 被
\(q_0\operatorname{lcm}(1,\ldots,\lfloor J/q_0\rfloor)\) 整除。
其对数至少 \(c_{\mathcal A,R}\ell^2\)，
而 [CHIRP 的推论 (A3)](AUDIT.md) 给 \(|m_j|_\infty\le H^{D+1}\)。
所以 \(m_j=b(q_0)\)。这就证明 (S1) 对每个固定有理形状成立。
共同因子 \(q_0\) 使各余类代表一致，单拿许多互素模数不足以推出此点。

## 2　固定有理角、固定整数时间的极限

为证另一方向，固定正有理形状和三元有理角 \(\sigma\)。
对每个固定整数 \(t\ge2\)，有
\[
 \begin{split}
 \lim_{u\downarrow0} M_H^{-1}K_u(t,\sigma)
      &= C_{\mathbf a,G} t^{-3D/2} \exp[D F_\sigma(t)],\\
 F_\sigma(t)&=-2\sum_{v\in\mathbb Z^3\setminus\{0\}}
           \log|1-e^{-t a(v)}e^{2\pi i v\cdot\sigma}|,
 \end{split}                                                       \tag{S5}
\]
其中 \(C_{\mathbf a,G}>0\) 与 \(t,\sigma\) 无关。
这只需 [小盒稿 §§3–4、18.1](../physical-curvature104/README.md)
的固定形状积分，不用其随 \(t\) 增长的误差或全角恢复。
下列说明为何适用。

* 取固定原周期使 \(n a_i\sigma_i\) 全为整数。
  由 (18) 及 \(K_N(t;0)\ge1\)，给定 \(t\) 上的迹比等于对应辅助积分之比加
  \(\epsilon_\infty\)。在 \(\chi\) 支集内可按 (A1) 去掉局部余项，
  只需相对 \(1+o(1)\)。用直接项和单位 Haar 上界如 [TREE (T6)](TREE.md)
  可将 \(\chi\) 换成 \(\max q_f\le\epsilon n^5\)。
  此时 \(T=nt,\ V=O_t(n^4)\)，丢弃尾的负对数至少
  \(c y^{-C}\min(n^{10},\ell^{2P_0})\)，大于 \(C_t V(1+\ell)\)，
  后者已是所有边在 \(H^{-1}\) 球内给出的负对数上端。
  因而两种缝均可作相对替换。
* 在形状为三轴长 \(\mathbf a\)、时间 \(t\) 和固定有理空间缝的四维周期格上，
  (8)、(10)、(11) 的基底只按实际周期矩阵改变。
  非零频率下端 \(c_{\mathbf a,t,\sigma}/n\)，树路与填充至多 \(C_{\mathbf a,t,\sigma}n^2\)。
  [R91 VOLUME §§2–3](../../2026-12-13/physical-renorm91/VOLUME.md)
  和小盒稿 (13)–(14) 给同体积比值的首项
  \((d_{t,\sigma}/d_{t,0})^D(1+o(1))\)。
  维数三时中心图的对数发散系数仍由 \(R(0)=1\) 给出，较低维图只影响常数项。
  \(D>3\) 时常值积分缩放后的质量集中在原点。
  同一体积的 \(F_V\)、精确 \(\beta\) 和群因子均相消。
* 对 (9) 的时间乘积，改相位为 \(2\pi v\cdot\sigma\)，
  删零空间模的非零时间乘积仍为 \((nt)^2\)，真空项在两式相同。
  固定 \(t\) 下非零空间波数的时间乘积有可和指数尾，
  故 \(\log(d_{t,\sigma}/d_{t,0})=F_\sigma(t)-F_0(t)\)。
  由 [R91 (T1)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md)
  的普通迹即得 (S5)。

## 3　每个固定动量的下端都有大量能级

固定 \(m,\xi\)，不妨 \(0<\xi<1\)。取有限 \(R>a(m)+2\)，
按 §1 选足够大的**固定** \(q\)，使
\(m'\equiv m\bmod q,\ a(m')\le R+1\) 蕴含 \(m'=m\)。
对 (S5) 在 \(q^{-1}\mathbb Z^3/\mathbb Z^3\) 上取 \(m\) 的离散系数。
由成对波数，
\[
 \exp[D F_\sigma(t)]
     =\prod_{v\ne0}(1-e^{-t a(v)}e^{2\pi i v\cdot\sigma})^{-2D}.
\]
绝对收敛展开的全部系数非负。取 \(v=m\) 的一次项，或 \(m=0\) 时取空项，
得
\[
 \liminf_{u\downarrow0}M_H^{-1}
       \sum_{m_j\equiv m\bmod q}e^{-t w_j}
             \ \ge\ C_{\mathbf a,G} t^{-3D/2} e^{-t a(m)} .
\]
另一方面 \(w_j>a(m)+\xi\) 的总热质量上端为
\(K_u(1;0)e^{-(t-1)(a(m)+\xi)}\)，且 \(K_u(1;0)\le C M_H\)。
先选一个足够大的固定整数 \(t\)，使这项除以 \(M_H\) 小于上式下端的一半，
再令 \(u\) 足够小。剩余状态必为精确标号 \(m\)，因为 §1 的 (S1)
已使 \(a(m_j)\le R+1\)。它们也有 \(w_j\ge a(m)-\xi\)。
每项热权至多一，故计数至少 \(c_{\mathbf a,G,m,\xi}M_H\)。
反向计数用 \(e^{a(m)+\xi}K_u(1;0)\) 即可。
此处没有假设任何一点处的谱在 \(u\) 上单调。

## 4　实形状和紧集一致性

先证 (S1)。在稍大正紧矩形取有理有限网，使
[总稿 (4)](README.md) 将任一 \(w_j\le R\) 的状态沿三根轴接续到某个网点，
能量变化小于 \(\xi/4\)。由网点的 (S1)，该处频率标号 \(m'\)
有 \(|m'|_\infty\le C\)，其中 \(C\) 只依赖较大矩形和 \(R\)。
网距可预先取到使所有 \(|m'|_\infty\le C\) 的 \(a_{\mathbf a}(m')\) 变化小于 \(\xi/4\)。
从起始标号 \(m\) 选 \(q>2(C+|m|_\infty)\)，带整个有限三轴角色接续；
网点的 \(m'\) 与 \(m\) 模 \(q\) 相同，故相等。
网点上按 \(\xi/4\) 的误差证明目标。此处定性延拓的分母可依赖实际能级，
(4) 的常数无此依赖。有限网所需的 \(u_0\) 可取共同值。

再从网点向任意形状传递 (S2)。先在网点用 \(\xi/4\) 取足够多的标号 \(m\) 的状态，
固定能窗包含这些状态和按 (4) 接续到目标处的状态。
在已证 (S1) 下，选一个足够大的分母就锁定该窗内的精确标号。
有限群角色在实支上带重数延续，交叉处按直和接续，
反向接续给同一计数，故已选的状态不会合并成较少的重数。
取网距小到能量和 \(a_{\mathbf a}(m)\) 的变化各小于 \(\xi/4\)，
下端常数取有限网的最小值。上端由 (T1) 在紧集上的一致性。
这证明 (S2)，第一条 (S3) 随即得到。

取三根单位向量中给最小 \(a_{\mathbf a}(m)\) 的一个，便得第二条 (S3) 的上端。
三根轴的上端在给定紧集有共同有限界，故 (S1) 可用这个界加一作为 \(R\)，
给全部非零动量统一下端。特别对任意固定 \(0<\xi<2\pi/\max_{\mathbf a\in\mathcal A,i}a_i\)，
充分小 \(u\) 时，对每个实 \(s\ge1\)，
\[
 \sum_{m_j\ne0} e^{-s w_j}
     \le C_{\mathcal A} M_H
           \exp\{-(s-1)(2\pi/\max_i a_i-\xi)\}.                    \tag{S6}
\]
在 (S6) 先固定 \(\xi\)，没有给 \(o(1)\) 随 \(s\) 的定量下降速度。
