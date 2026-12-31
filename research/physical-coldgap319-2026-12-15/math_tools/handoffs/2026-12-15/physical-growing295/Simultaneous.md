# 同一次补齐同时读全部深度

沿 [RT1–7](Tail.md)、[WR16–23](Reverse.md)、[WR24–30](Slab.md)。令 \(1\le n\le\beta^{1/8}\)。以下的最大值和最小值都在一份普通真场上逐深度计算。没有把来自不同条件桥的中间副本强行合并成联合样本。

## 同时误判

可以把 RT6 中 \(d/G_0\to0\) 的前提删掉。把 WR18 中的读数改为四元数实内积
\[
 f(a,H)=\sum_i\langle g_i-1,a_ip_i^{-1}\rangle,\qquad
 f(ga,H)-f(a,H)
 =\sum_i |g_i-1|^2(1-|a_i-p_i|^2/2).
                                                                    \tag{RT8}
\]
单键常数平方和 \(\le m\)。取 \(v_i=\rho |a_i-p_i|^2/d\)。由 GP6，这一权在 RB8 块上满足 WR3 且 \(b=1\)，例外统一 \(O_p(k^{-p})\)。因 \(G/E\le C_p\beta\)，有
\[
 \rho(f(ga,H)-f(a,H))\ge 4G/\pi^2-C_p d E(1+\log_+(G/E))
                       \ge 4G/\pi^2-C'_p d .
\]
故 \(G\ge C''_p d\) 时可用 RT6 原证。\(G_0<C''_p d\) 时 RT6 的右侧调常数即盖住一。

取 \(\lambda=1,2\) 分别指窄桥和整带。对给定墙假设 \(q,q'=S_g q\)，在同一原补齐上记 \(r_{\lambda,d,\pm}\) 为 WR19、WR28 的单臂比。定义
\[
 \begin{split}
 e_n(q,g)={}&P_q\{\exists\lambda,d\le n,\pm:\ r_{\lambda,d,\pm}\ge1\}\\
           &+P_{q'}\{\exists\lambda,d\le n,\pm:\ r_{\lambda,d,\pm}\le1\}.
 \end{split}
\]
上式与后文均表示 \(\lambda\in\{1,2\}\)、\(1\le d\le n\)。则
\[
 \boxed{\quad e_n\le 4\sqrt{2\,\widetilde h_n},\qquad
     \int_{B_{\rm wall}}e_n\,d\nu
       \le C_p\big[k^{-p/4}+e^{-c_pG_0/n^3}\big].\quad}             \tag{RT9}
\]
特别 \(n^3=o(G_0)\) 可取得任意慢，免深度并界。证明要用原全余场的嵌套关系。各臂 \(s=\pm\) 的资料 \(\mathcal G_{\lambda,d,s}\) 取对应未积分外部的**全部原键**并含对墙 \(W\)。不含被积中间变量。首墙固定。给 \(W\) 后两臂独立同律，臂的参考密度用墙的半权各一次。按臂积分，令
\[
 m(W)=\sqrt{dP_{q'}^W/dP_q^W},\qquad
 \frac{dP_{q'}^{\mathcal G_{\lambda,d,s}}}
      {dP_q^{\mathcal G_{\lambda,d,s}}}=m(W)r_{\lambda,d,s}.
\]
确实双臂比为 \(r_{\lambda,d,+}r_{\lambda,d,-}\)，正反臂热核对称，条件期望均为正，故任一臂的 \(r\) 在给 \(W\) 后期望就是 \(m(W)\)。单臂对墙前的内部积分只改开段，直路回运由 \(\mathcal G\) 中的法向键计算。上式同时说明将投影从 \(H\) 还原到对应余场未增加新的开段比。

随 \(d=n,\ldots,1\) 读每列资料，\(r\) 是 \(P_q\) 非负鞅，\(1/r\) 是 \(P_{q'}\) 非负鞅，因为 \(m(W)\) 已知。两条链都从共同的 \(\mathcal G_{2,n,s}\) 起，后者包含在每张对应余场内。无需压缩后的报告本身嵌套。给定该起点，任一链越过一的概率由非负鞅停时至多为起点值 \(r_{2,n,s}\)。两条链并界后用 \(\min(1,2r)\le\sqrt{2r}\)。两臂再求和，两假设换向，按 WR20 有
\(E_q\sqrt{r_{2,n,s}}, E_{q'}r_{2,n,s}^{-1/2}\le\sqrt{\widetilde h_n}\)。
最后对 \(\nu\) 积分用 RT6。

## 同一对补齐的均值

在 RT7 的相同子支用真场 \(X,X'\)，给 \(c,g\) 后这两份完整普通样本条件独立同律。令 \(M_{\lambda,d}(X)\) 是从 \(X\) 取相应报告得到的 WR22 或 WR30 条件均值。\(S,a_S,u_S\) 必须在 \(c,g\) 给定后确定。定义
\[
 J_{\rm all}=\int_{B_{\rm wall}}
 \Pr\{\exists s\in\{\pm1\}:\ \min_{\lambda,\,d\le n}
      s[M_{\lambda,d}(X)-M_{\lambda,d}(X')]\ge a_S/8\mid c,g\}
      \,P^\partial(dc)\Lambda_c(dg).
\]
则
\[
 \boxed{\quad \nu(B_{\rm wall})\le C_{p,\epsilon}
 \big[k^{-p/2}+e^{-c_{p,\epsilon}S^2/n^3}+\sqrt{J_{\rm all}}\big].\quad}
                                                                    \tag{RT10}
\]
若 \(B_{\rm wall}\) 被进一步限制，\(J_{\rm all}\) 取同一限制。将此费用代替单个 \(J_d\)，沿 [WR22 之后的归约](Reverse.md) 保留同格两词。

取共同最小资料 \((\widetilde O_n,g)\)。按两条资料链分别逐步增至完整场，每一项 \(M_{\lambda,d}-\widetilde M_n\) 是 \(Z=F-\widetilde M_n\) 的条件期望，末项为 \(Z\)。截去 \(|Z|\le a_S/32\) 的部分，剩余绝对值的条件期望为非负鞅。因此
\[
 \Pr\{\max_{\lambda,d\le n}|F-M_{\lambda,d}|>a_S/8\mid \widetilde O_n,g\}
 \le\frac{64}{a_S} E[|Z|1_{\{|Z|>a_S/32\}}\mid\widetilde O_n,g].
\]
确实若右侧涉及的两条鞅全程不超过 \(a_S/32\)，各项与末项的绝对值都至多 \(a_S/16\)。由 RT1 的二矩和尾界用 Cauchy，当 \(S^2\ge n^3\) 时在好报告上该概率至多
\(C_{p,\epsilon}(k^{-p}+e^{-c_{p,\epsilon}S^2/n^3})\)，预先加大概率幂。否则用一。把基底例外按普通圆平均。以上在 \(c,g\) 下作条件比较，用到原抽表只依赖未动控制。

按 IC7、IA2，除上界容许的源端例外，高费配对的 \(F\) 两端值相差 \(\ge3a_S/4\)。在 \(F\mid c,g\) 的同一中位数两边比较，至少一个端点距中位数 \(\ge3a_S/8\)。用两窗的单端 Cauchy 和另一份普通独立副本，\(\nu\) 质量受两份普通补齐 \(F\) 相差 \(\ge3a_S/8\) 的平均概率平方根的常数倍控制，另付 IA2 例外。两份各扣 \(a_S/8\)，除上式删掉的事件，所有后验均值都按同一方向相差 \(\ge a_S/8\)。此即 RT10。

因此若 \(S\to\infty\)，\(n^3=o(S^2)\) 且高费配对不消失，所需的分离可以选在同一对普通样本上，跨两类、全部深度和同一方向。原样本是按 \(c,g\) 条件独立的两份，不是先给同一个远墙的两份副本。
