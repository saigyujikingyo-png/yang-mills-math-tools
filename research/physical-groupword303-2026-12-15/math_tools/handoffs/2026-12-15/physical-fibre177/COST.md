# 逐号梯度费用与原格 Hodge 项

2026-12-17。沿 [FP1–10](RACE.md)。本页仍用原号 \(A\) 的硬报告。删去一行只从中间试函数删去，原量的求和保留全部行。

## 1　分别支付不同阈值

照 [CT46](../physical-contact176/MAJORITY.md) 定义
\[
 z_{hj}=[5w_{hj}-3]_0^1,\quad
 t_j=\left[\sum_{h=0}^{m-1}z_{hj}-(m-2n)\right]_0^1,\quad
 F^0=\sum_{j\in J}t_jv_j,\quad F=F^0+(1-\sum_{j\in J}t_j)\widehat v.
 \tag{FP11}
\]
至多一个 \(t_j\) 正。每个号同一组只有两种坏票。真的 \(B_h=j\) 却未满，或 \(B_h\ne j\) 有正票。按 [CT13](../physical-contact176/TEST.md) 第一种 HS 平方至多 \(C e^{s_j/2}b_j\)，第二种至多 \(C(b_j+b'_j)\)，因为 EC14 对虚票不用除小截断长度。首项 \(e^{s_j/2}b_j\le\sqrt{b_j}\)。所以同一行有至少 8 处坏票的事件对所有保留行取并，其质量（\(X_c\) 倍普通圆概率）至多
\[
 C\sum_{j\in J}\big(b_j^2+(b'_j)^4\big)
 \le C(e^{-B}+e^{-3B}).                                  \tag{FP12}
\]
实际传递顺序中取两个 HS 和六个算子范数，预定位置的选择仅常数多种。对各大组不一致用 EC4–6。再用 FP4，
\[
 E\|F-v_A\|^2+E\|F-F^0\|^2
             \le C e^{3B/2}/X.                             \tag{FP13}
\]
此式尚含删号数，不能在乘 \(X\) 后认为是有界量。

固定报告决定 \(\widehat v\) 微分记 \({\cal D}_0\)。对每个源组 \(h\)，
\[
 {\cal H}_{hj}=\{m-2n-1<\sum_{l\ne h} z_{lj}<m-2n+1\}
\]
只读源的最外壁以外，且 \(0<t_j<1\) 蕴涵此事件。用 [EC11–13](../physical-echo174/BRIDGE.md) 的热积分，同一后验每时至多一条 \(\pi_j>1/2\)，且第 \(j\) 条的
\(\int(1-t)|\psi'_j(t)|^2dt=2/s_j\)。
若平均后对 \(w_{hj}\) 微分，在导数能出现处至多一票超过 \(3/5\)。原号指示为 \(J_{hj}={\bf1}_{B_h=j}\)，于是
\[
 v_0 E\|{\cal D}_0F\|^2\le
 C X_c\sum_h\sum_{j\in J}{\ell\over s_j}
 E J_{hj}{\bf1}_{{\cal H}_{hj}}\|v_j-\widehat v\|^2,\qquad
 v_0=XL^2\ell.                                             \tag{FP14}
\]
这里常数独立于 \(\delta,A_\delta\) 和 \(r\)。外权不读源切口的任何变量。

## 2　只在实际异号事件上用精度

FP14 右侧先删 FP12，费用 \(O((\ell/B)e^{-B})\)，因为一个 \(h\) 在每个构形上至多一项。余下按 CT49，在源为 \(j\) 且 \({\cal H}_{hj}\) 成立时有一处 \(a\ne h\) 不报 \(j\)，全圈至多 \(3n-2\) 处不报 \(j\)。故右侧未乘 \(\ell/s_j\) 和距离平方时的质量总和有界。每半段有 \(4n\) 组，可在 \(h,a\) 所在段以外的至少 14 段各取内弧两侧都报 \(j\) 的组 \(l,l'\)。一切选择均可用有限并。

固定一段及 \(h,a,l,l'\)，把其两处 \(j\) 插入同时换为主项，读段内输出 \(Y_*=v_{k_*}\)。[CT11](../physical-contact176/INPUT.md) 与 CT50 给
\[
 X_c\sum_{j\in J}\Pr\{ B_h=B_l=B_{l'}=j,\ B_a\ne j,\
                       \|Y_*-v_j\|>2\epsilon_j\}
       \le C(e^{-B}+r e^{-B/2}+e^{-13B}).                 \tag{FP15}
\]
两处带权换项只用大组的 \(\sum_{j\in J}\operatorname{Tr}R_j\le C e^{-B}\)。主项把内弧分离，FP9 提供一致上端。外部总质量是去掉判别限制、换回插入后真实的 \(B_h\ne B_a\) 质量加换项误差。这里不除以异号事件的概率。若没有这些例外，FP10 给 \(\|v_j-\widehat v\|^2\le36\delta s_j/\ell\)，逐项抵消 FP14 的权。因此
\[
                v_0 E\|{\cal D}_0F\|^2\le C\delta+o(1).
 \tag{FP16}
\]
实际代价由可微票的阈值和硬决定的分辨率相乘给出。将 FP14 一律取 \(\ell/B\) 会失去本页的加强。

## 3　端点定理

报告 \(C\) 取 [CT30](../physical-contact176/PAIR.md) 的同一原轴几何，一条时间带交 \(k_0\) 条普通或允许的整斜横壁之并。置 \(W\) 为 CT30 的含边余量半宽，\(D_*=\log(\lfloor L/64\rfloor/W)\)。取 [CT26–28](../physical-contact176/PAIR.md) 的 Hodge 权 \(a\)，在所有 \(16r\) 份报告上为一，源切口上为零。外半径取内空隙固定小比例，以最大值合并重叠，故 \(D(a)\le C k_0 r/D_*\)。由平移平均损失 \(O(1/X)\)、FP13、FP16，和一次 Young，
\[
 \begin{split}
 &\sup_{0\le v\le C_0v_0}
  \sum_{j,k} w_{jk}(v)h^2(\mu_j,\mu_k)\\
 &\quad\le C(1+C_0)\delta
    +C(1+C_0)e^{3B/2}
       \left(X^{-1}+{k_0 r\ell\over D_*}\right)+o(1),\\
 & w_{jk}(v)=\Pr\{A(U_0)=j,\ A(U_v)=k\}.
 \end{split}                                              \tag{FP17}
\]
这里 \(U_v\) 为生成元 \(-H_0\) 的平稳辅助扩散。CT28 固定全部格上的 \(r\) 以后先在该格取光滑逼近极限，随后取层限，故不含 \(r\) 个判别器的梯度。层限后再令 \(\delta\downarrow0\) 得
\[
 \boxed{\quad
 {\log(D_*/k_0)\over(\log X)^{3/4}}\longrightarrow\infty
 \ \Longrightarrow\
 \sup_{0\le v\le C_0v_0}
  \sum_{j,k} w_{jk}(v)h^2(\mu_j,\mu_k)\longrightarrow0 .
 \quad}                                                   \tag{FP18}
\]
这里只用 CT1–2、上述同历史热迹和 B1、B12 包络，不加 CT3 的 \(c\) 负幂衰减。相同 B1、B12 口径下 CT61 的 \(6/7\) 可降到 \(3/4\)。例如 \(\log(D_*/k_0)=\ell^{4/5}\) 时 FP18 适用，CT61 的比值趋零。能够在固定物理层取极细裸格不保证任意给定的物理带宽符合 FP18。

逐对选取用 CT54 以 \(k_0 X\) 代 \(k_0\)，额外 \(\log\ell\) 由严格余量吸收。余维三、四的几何按 CT55 以 \(((w+4)/L)^{2-d}\) 代 \(D_*\)。若首达 \(m_A\le C_0v_0\)，按 CT32 有至少 \(M/8-o(M)\) 对不重叠异号在共同报告下距离趋零，按 NC19 可要求是真转移边。结论对全部读数一致，读数在见到扩散路径前指定。
