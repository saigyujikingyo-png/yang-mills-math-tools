# 从二阶分部回到原力与同一张格动量表

2026-12-17。TT20–26。沿 [TT1–8](WINDOW.md)、[TT9–19](ROTATE.md)。令 \(d_*=\beta^{-3/2}\)。本页不改原律，对慢作用力和无层权试量分别证明
\[
 \boxed{\quad V^{-1}\|D e^{-tH_0}Y\|^2
                       \le C(t^{-2}+d_*),\qquad t\ge1,\quad}       \tag{TT20}
\]
\[
 \boxed{\quad \sum_{\theta\ne0}\omega_\theta^{-1}\|a_\theta\|^2
                         +L^2\|a_0\|^2\le C L^2 d_* .\quad}       \tag{TT21}
\]
TT21 取 [RT138–142](../physical-return171/PHASE.md) 的同一 \(W=W_m\)、粗格、酉归一和时长，即
\[
 W=\sqrt m\,D e^{-H_0}(1+mH_0)^{-1}h,\qquad
 a_\theta=M_0^{-1/2} f^\top P_\theta W,\qquad M_0=V/256 .
\]
\(h\) 是任意逐场列范数至多一的点规不变读数，\(L^2\le m\le e^{C_0\sqrt\beta L^3}\)，\(C_0\) 任意固定常数。\(P_\theta\) 在正边起点所在的粗胞 \(x\) 乘 \(e^{-{\rm i}\theta\cdot x}\)，\(\omega_\theta=4\sum\sin^2(\theta_\nu/2)\)。

## 1　先取常测试

设 \(\|u\|\le1\)，且 \(\|H_1u\|+\|D H_1u\|\le C/t\)。先看 \(t\ge\beta^{3/4}\)。在 TT11 取 \(P=I,\ \phi=1\)。第一项不超过 \(C\sqrt V/t\)，末行精确为零。\(q\) 用 TT16，\(\mathcal A_{\rm bad}\) 用 TT19 和 \(\|H\|\le C\)。双好项逐带用 TT17 和 TT2，合计至多
\[
 C\sqrt{V/\beta}\sum_{s=1,2,4,\ldots}
    e^{-c s/\beta^{1/4}}\min\{s/\sqrt\beta,\beta^{-1/4}\}
                    \le C\sqrt V\,\beta^{-3/4}.                  \tag{TT22}
\]
分界以下是几何和，分界以上指数可和。若放弃 TT8 的近距收益，直接用后一档就会多付一个对数。

取 \(u=e^{-tH_1}v,\ v=e^{-tH_1}f/\|e^{-tH_1}f\|\)，零时平凡。交织使 \(u\) 为点规不变标量的精确梯度，\(\|H_1u\|\le C/t\)。由 \(M\ge-C\)，
\(\|D H_1u\|^2\le\|H_1^{3/2}u\|^2+C\|H_1u\|^2\le C/t^2\)。
于是 \(\langle u,f\rangle=\|e^{-tH_1}f\|\) 给出 TT20 的这一段。

若 \(\sqrt\beta\le t\le\beta^{3/4}\)，TT6 仍成立，其右端不变。TT7 后估计中 \(D H_1u\) 项按 \(C/(tr)\) 支付，故 \(\mathcal E\le C(\beta^{-1}+(tr)^{-1})\)。TT22 的和可全部按 TT8 的 \(Cs\sqrt{\mathcal E}\) 计，因 \(\sum_s s e^{-cs/\beta^{1/4}}\le C\beta^{1/4}\)。除 \(\sqrt V\) 后的平方至多
\[
 C\beta^{-1/2}(\beta^{-1}+\beta^{-1/4}/t)
                  \le C'(d_*+t^{-2}).                             \tag{TT23}
\]
最后 \(1\le t\le\sqrt\beta\) 也可照用这一步。此时 TT6 改为 \(C(t^{-1}+r^{-2})\)。保留原 \(r\) 和 TT3，TT7 后各项依次至多
\[
 C/\beta,\quad C(r^{-2}t^{-1}+\beta^{-1}),\quad
 C(t^{-1}+\beta^{-1})t^{-1/2},\quad C\beta^{-1/2}\sqrt{\mathcal E}.
\]
于是 \(\mathcal E\le C(\beta^{-1}+t^{-3/2})\)，带和平方除体积后至多
\(C\beta^{-1/2}(\beta^{-1}+t^{-3/2})\le C'(d_*+t^{-2})\)。
所有坏项仍用不带 \(t\) 的 \(\|H\|\le C\)。这完成 TT20。特别 \(t=\sqrt\beta\) 得 \(C/\beta\)，保留原 \(t^{-2}\) 项很重要。

## 2　插入动量

令 \(w_\theta=\omega_\theta^{-1}\) 于非零频，\(w_0=L^2\)，
\(X_*=\sum_\theta w_\theta\|a_\theta\|^2\)。
\(\Xi\) 取 TT19。由 RT139，\(\|W\|_\infty\le C\sqrt m\)，\(\|H_1W\|+\|D H_1W\|\le C/\sqrt m\)（第二项同上从谱演算得到），故满足 TT1。按 TT11 取 \(u=W,\ H=DW,\ \phi=\Xi\overline{a_\theta},\ P=P_\theta\)，乘 \(w_\theta M_0^{-1/2}\) 后求和。左边为 \(2X_*+o(1)\)，因为 \(|a_\theta|\le C\sqrt{m\beta}\)，TT19 的尾吸收 \(m\) 及全部固定多项式。

对 \(D\phi\) 及 \(H^\top P b\)，按 RT140–142 与 RT145 前的锚点估计，
\[
 \sum_\theta w_\theta\left(\|D\phi\|^2+
                 M_0^{-1}\|H^\top P_\theta b\|^2\right)\le C\beta^2.
 \tag{TT24}
\]
其中 \(D\Xi\) 仅支撑于 \(\{\Xi\ne1\}\)。新项 \(C^\top P_\theta W\) 逐场用 \(\|C\|_{\rm op}\le C'\sqrt\beta\)，再用 \(\sum_\theta w_\theta/M_0\le C'\)。故第一行的全部 \(D\phi\) 项至多 \(C'\beta^2\)。TT11 末行依 RT143–144 的证明逐一按相位差分组，至多 \(C\beta\sqrt{X_*}\)，零频无贡献。这里 \(C\) 在范数内指 TT9 的矩阵，在估计系数处为绝对常数。

余下每个配对先对行作酉 Fourier，再给 \(\phi\) 留 \(\sqrt{X_*}\)。[RT136](../physical-return171/LOCAL.md) 的乘子界可直接扩成
\[
 \sum_\theta w_\theta |\widehat z(\theta)|^2
  \le C L^2(a+\beta^{-6})\sum_x |v_x|^2,
 \qquad |z_x|\le c_x |v_x|,\qquad
 \sum_{x\in\Lambda}c_x^2\le C v a,\quad c_x\le C\beta .          \tag{TT25}
\]
事实上 RT137 的近区贡献为 \(C\beta^2(L/\beta^4)^2\)，远区用盒均方，零频用全格 Cauchy。任意非负 \(a\) 均可用。把同粗胞内的固定几行先作欧氏合并。给 \(\Xi\) 乘入行系数后 TT15 的逐场版本正好可用。

* \(H_1W,b\) 和 \(W,q\) 分别付 \(CL\sqrt{X_*}/\sqrt m\) 和 \(CL\beta^{-3/4}\sqrt{X_*}\)。坏行列的 \(H,\mathcal A_{\rm bad}\) 付 \(CL\beta^{-3/2}\sqrt{X_*}\)，因为 \(\|H\|\le C\)。
* 双好部分逐带取 \(c_x\) 为该带 \(\Xi\mathcal A_s\) 的行范数，\(v_x\) 为该带双好项的 \(H\) 行范数。TT25、17、2 给 TT22 同一几何和，将 \(\sqrt V\) 换为 \(L\sqrt{X_*}\)。近区的 \(\beta^{-6}\) 要单独合计。可在 TT25 里把 \(\beta^{-6}\) 换成 \(C\beta^{-6}e^{-c s/\beta^{1/4}}\)，因为 TT17 的逐行上端也有该指数。于是这里没有随 \(L\) 增长的带数损失。

合并得
\[
 2X_*\le C\beta^2+C\sqrt{X_*}\left(\beta+
                   L/\sqrt m+L\beta^{-3/4}\right)+o(1).
 \tag{TT26}
\]
用 \(m\ge L^2,\ \beta=O(\log L)\) 即为 TT21。零频相应给出
\(V^{-1}\|f^\top W\|^2\le C d_*\)。
这个零频正是回到原动力学时守恒余差所需。没有对 [BT2](../physical-bath171/PIN.md) 的分层力使用 TT21；其 Hessian 多了长程的秩一项。
