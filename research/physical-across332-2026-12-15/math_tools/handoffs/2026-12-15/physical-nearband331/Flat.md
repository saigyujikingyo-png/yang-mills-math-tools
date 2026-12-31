# 第 496 号补充　允许平坦最低点的双侧计数

沿 [Scar](Scar.md) 的全部限序、记号及三类对照。仍在同一固定表的 \(B>0\) 分支，取 \(2\mu>M\)，**不用 (H)**。以普通表的有号和 \(A_t=e^{Mt}a_t\) 作如下检验
\[
                   0<A_{t/2}\le C A_t \qquad(t\gg1).              \tag{D}
\]
此条件允许 \(A_t\asymp t^{-\alpha}\)，\(0\le\alpha\le 1/2\)，包括 [Mass488 Models](Models.md) 的四次及更高偶数阶最低点。

仍用 [Scar §1](Scar.md) 的实际余类、双横空间缝和 \(j'\) 约定。有固定 \(C_1,c_1,C_0>0\)，使
\[
 \boxed{\begin{aligned}
 \#\{i\in I^\psi_{q,r}(S):|d_i^\psi(S)-M|\le\delta\}
    &\asymp \frac{S}{q} A_{1/\delta},
   && C_1(q/S)^2\le\delta\le c_1/\log^2 S,\\
 M-\frac{C}{S^2}\log^2(2+S A_{S^2})
       \le g^\psi_{q,r}(S)&\le M+C(q/S)^2,
   &&1\le q\le S/(C_0\log S).
 \end{aligned}}                                                    \tag{16}
\]
普通表在第一行允许的 \(q=1\) 窗内至少有 \(cS\sqrt\delta\) 个不同真纵整数。在 \(A_t\asymp t^{-\alpha}\) 时，固定充分大 \(a\) 的 \(M\pm a/S^2\) 窗内有 \(\asymp_a S^{1-2\alpha}\) 份。该双侧计数排除了窗外高能量对窗内读数的冒充，也排除了少量更低的根主导检验的可能。它不保证最小根都在此窗内。

## 1　正测度及其端点质量

[Scar §5](Scar.md) 中 \(2\mu>M\) 推出 \(\mathcal B\) 在 \(M\) 附近消失、\(\mathcal A\) 在该处为正测度、\((\chi\mathcal A)([M,M+\delta])\ge c\sqrt\delta\) 的三步均未使用 (H)。沿 \(d\mapsto d-M\) 推得有限正测度 \(\nu\)。令
\[
 W(v)=\nu([0,v]),\qquad L(t)=\int e^{-ty}d\nu(y).
\]
则 \(W(v)\ge c\sqrt v\) 于小正 \(v\) 成立。由 Mass488 (18)，\(L(t)=A_t+O_N(t^{-N})\) 对大实数 \(t\) 成立。于是 \(L(t)\asymp A_t\gtrsim t^{-1/2}\)，并且 \(L(t/2)\le C' L(t)\)。

取固定 \(R>1\) 使 \(C'e^{-R/2}<1/2\)。对 \(y\ge R/t\)，\(e^{-ty}\le e^{-R/2}e^{-ty/2}\)。故 \(W(R/t)\ge L(t)/2\)，而 \(W(1/t)\le e L(t)\)。将前式的 \(t\) 换为 \(Rt\)，用有限次倍比得 \(W(1/t)\asymp L(t)\)。逐次将 \(t\) 减半，得到某固定 \(D_0\ge1\) 使
\[
          W(v)\le C(v/u)^{D_0} W(u) \qquad(0<u\le v).
                                                                    \tag{17}
\]
这一式在大的 \(v\) 上只须再用有限总质量。

## 2　用三个次数分别压住两端

沿 Scar (6)–(7)，取整数 \(h>D_0+2\)。对 \(j=h,h+2,h+4\)，在 \(y=d-M\in[0,n^{-2}]\) 上 \(z^n K_n(z)^j\ge c_h\)。在 \(2^l/n^2\le y\le 2^{l+1}/n^2\) 且 \(y\le1\) 上，\(K_n(e^{-y})^j\le C_h 2^{-lj}\)。在 \(y\ge1\) 上直接用 \(z^n\le e^{-n}\)。以 (17) 求和，故
\[
  \mathsf A(z^n K_n^j)\asymp W(n^{-2})\asymp A_{n^2}.
\]
现在用 Scar (4)，该移动检验与 (H) 无关。固定 \(C_6\) 充分大、\(c_6\) 充分小，\(C_6\log S\le n\le c_6 S/q\) 时，
\[
       q U^\psi_{q,r}(j;n)\asymp S A_{n^2}
                \qquad(j=h,h+2,h+4).                             \tag{18}
\]
误差可吸收，因 \(S A_{n^2}\gtrsim S/n\)。

先取固定充分大 \(R'>1\)，令 \(n=\lceil R'/\sqrt\delta\rceil\)，再选 \(C_1,c_1\) 保证上述区间。若 \(d>M+\delta\)，则 \(K_n(z)\le C/(R')^2\)，中间次数的窗外贡献至多 \(C(R')^{-4}\) 倍的最低次数总和。若 \(d<M-\delta\)，则 \(K_n(z)\ge c(R')^2\)，中间次数的这部分至多 \(C(R')^{-4}\) 倍的最高次数总和。由 (18) 可使两项合计少于中间次数总和的一半。窗内 \(z^n K_n(z)^{h+2}\) 有只依赖 \(R',h\) 的正上下界。上端在 \(z>1\) 时用 \(\operatorname{arcosh}(z)\lesssim \sqrt\delta\) 和 \(k\le2n\) 即得。由固定倍比 \(A_{n^2}\asymp A_{1/\delta}\) 即证 (16) 第一行。取 \(\delta=C_1(q/S)^2\) 得第二行右端，再如 Scar §5 选一个 \(q\) 读出不同纵整数。

最后在每一空间先取 \(q=1\)，\(n=\lfloor c_6 S\rfloor\)。若有某一份 \(d<M\)，则原稿 Real (B) 保证 \(M-d=o(1)\)。写 \(z=\cosh v\)，\(v\asymp\sqrt{M-d}\)。在 (6) 的 \(F_k\) 余弦和中只取 \(k/3\le l\le k/2\) 的 \(T_l(z)\) 项，得 \(K_n(z)\ge c e^{c n v}\)。由一份整数权和 (18)，
\[
                e^{c n\sqrt{M-d}}\le C S A_{n^2}\le C' S A_{S^2}.
\]
得 (16) 的共同下端。若 \(S A_{S^2}=O(1)\)，该式与 Scar (1) 一致。在平坦最低点的例子中 \(S A_{S^2}\) 可无界。本文没有构造出低于 \(M-C/S^2\) 的实际根。
