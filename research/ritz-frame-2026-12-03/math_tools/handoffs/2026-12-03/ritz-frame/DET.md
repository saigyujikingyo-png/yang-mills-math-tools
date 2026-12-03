# 162 组原行列式、162 组真实本征等式与首系数改进

## 1　独立核查范围

[原 RITZ](../unfolded-cone/RITZ.md) 中 \(P\) 为归一时间转移，\(v=(U^h-U^{-h})F\)，\(\mu\) 为其 P 谱。采用固定有限 \(\beta\ge2\) 的普通各向同性 SU(2)，时间先真空、再扩三空间边。时间表 \(0,a,\ldots,da\)，\(n=d+1\)，压缩 \(P^b\)，\(a,b\ge1\)。令 \(t=\lambda^{1/b}\)，\(x=s^a\)，q 为相应首一 d 次 Ritz 多项式。保持上游记号
\[
 L_a=\sum_{i=0}^{a-1}s^{a-1-i}t^i,\quad d\eta_0=d\mu/L_a,\quad
 d\eta=L_b\,d\eta_0 .
\]
两测度均按 x 推前。\(t\) 是本征方程指定的量。

[determinants.py](determinants.py) 复用随机种子 2803 和完全相同的 162 组原支持点、权、a、b、t。原代码消元，独立版按子集求和
\[
 \det[m_{i+j+r}]_{i,j<n}
 =\sum_{|S|=n}\prod_{i\in S}(w_i x_i^r)
             \prod_{i<j\in S}(x_i-x_j)^2.
\]
所有链通过，54 组 b=1 的倾斜取等。两处秩边界均正确。原来的任意 t 比较能检验链条，但原随机 t 一般并非这张表的本征参数。

另构造 162 张精确满足本征方程的有理表。选 \(n+1\) 个点 \(s_i\)，让 \(t\) 与 q 的根在 s 坐标中合计每个空隙各占一个，取
\[
 \mu_i=\left[(s_i^b-t^b)q(x_i)\prod_{j\ne i}(x_i-x_j)\right]^{-1}.
\]
交错保证全正。Lagrange 插值最高次项给 \(\sum_i\mu_i x_i^k(s_i^b-t^b)q(x_i)=0\) 对 \(0\le k<n\)。另从两套矩解首一正交多项式，逐个核 \(\pi_\eta=(x-t^a)q\)、\(\det A_\eta=t^a|q(0)|\)、完整原链和新增系数比较。见[结果](determinants.json)。这些是有理有限谱，未假设它们来自 Wilson 测度。

## 2　首系数的逆矩法

记
\[
 C_0=\frac{\gamma^4(1-\rho^4)}{2A_0^6},\qquad J=2(N+A_0^2).
\]
用 [seed28-proof (6)](../corner-team/seed28-proof.md) 及[整线磁逆 (2)](../corner-team/seed27-explore.md) 得
\[
 \int |p(s^a)|^2d\mu\ge C_0\beta^{-2}\rho^{4an}|p|_2^2,\qquad
 \int s^{-1}d\mu\le J/\beta^2.                                      \tag{6}
\]
第一式用于次数至 n，第二式中两根系数分别为正负一，先付 \(s^{-1}-s\) 再加回 s。横差消去不变部分。N 须用真正适合全部系数的常数。

以 \(\pi_0\) 表示 \(\eta_0\) 的 n 次首一正交多项式，令 \(\psi=\pi_0/|\pi_0|_2,\ r=|\psi(0)|\)。原 RITZ 中的倾斜给出按次序的根只增。确实在每个多项式模平方加权后再以 \(L_b\) 倾斜，x 均值非减，再用最小最大原理。首一正交多项式的根即乘 x 的压缩特征值，除以一个根对应的线性因子就给本征向量。可对照 [NIST 正交多项式](https://dlmf.nist.gov/18.2)。正根 \(\xi_i\) 上，除以常数项后的绝对系数正是 \(1/\xi_i\) 的初等对称和，故各项都只减。又 q 系数交替，故
\[
 \frac{|q(0)|}{|q|_2}
 =\frac{|\pi_\eta(0)|}{|\pi_\eta|_2}
    \frac{|(x-t^a)q|_2}{t^a|q|_2}
 \ge \frac{\sqrt{1+t^{2a}}}{t^a}\,r.                               \tag{7}
\]
此处和下文 \(|\cdot|_2\) 均为系数范数。没有以函数空间的正交替代系数正交。

**单位步长。** \(a=1\) 时 \(\eta_0=\mu\)，直接以 \((\psi-\psi(0))/s\) 作低次测试，得
\(\int\psi^2/s=\psi(0)\int\psi/s\le r(\int\psi^2/s)^{1/2}(\int1/s)^{1/2}\)。
由 (6)–(7)，
\[
 \boxed{\quad |q(0)|\ \ge\ \frac{|q(0)|}{|q|_2}
      \ \ge\ \sqrt{2C_0/J}\,\rho^{2n} .\quad}                       \tag{8}
\]
改进同时覆盖任意 b、h。基本面 n=3 时[有理下端](budget.json)从原 \(5.85636\,10^{-53}\) 提到 \(6.73781\,10^{-27}\)。同一 \(\delta,M_F,M_Y\) 的连续宽度预算在取整前缩小超过 \(10^{13}\) 倍。实际支架仍可能极大，且没有与表长无关的下端。

**一般步长。** 不使用未知的 \(s^{-a}\) 逆矩。记 \(B=\psi(\psi-\psi(0))\)，由正交性 \(\int B/x\,d\eta_0=0\)。B 的负部仅在 \(|\psi|\le r\) 时非零。对 \(x\le r\)，系数 Cauchy 给 \(|\psi-\psi(0)|/x\le\sqrt{1-r^2}/\sqrt{1-x^2}\le1\)。另一方面 \(B_-\le r^2/4\) 处处成立，所以
\[
 B_-/x\le\min(r,r^2/(4x))\le r^{1+1/a}/s.
\]
用 \(\psi^2\le2B+r^2\)，\(\int B=\int(1-1/x)B\le\int B_-/x\)，得
\[
 \frac{C_0\rho^{4an}}{a\beta^2}\le\int\psi^2d\eta_0
       \le\frac{3J}{t^{a-1}\beta^2} r^{1+1/a}.
\]
代入 (7) 剩下的 t 因子为 \(\sqrt{1+t^{2a}}t^{-2a/(a+1)}\ge1\)，从而可用
\[
 \alpha_*=\left(\frac{C_0\rho^{4an}}{3aJ}\right)^{a/(a+1)}.
\]
与原 (11) 的严格输入取大即可。三式都要求起点为零。正起点的完整时间表见 [FRAME](FRAME.md)，那里另付逆逼近成本。
