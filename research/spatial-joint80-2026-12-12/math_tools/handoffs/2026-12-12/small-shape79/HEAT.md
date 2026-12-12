# 任意紧连通群的环面热迹和有限中心余项

沿 [SECTOR (1412)–(1413)](SECTOR.md)，\(F=\pi_0 Z(H)\) 如 (1405)，\(T=Z(H)^\circ=\mathfrak t/\Gamma\)，\(\mathfrak k=[\mathfrak h,\mathfrak h]\)，\(\kappa=(h^2/V)^{1/3}\)。令
\[
    D_H(n;z)=\operatorname{Tr}_{\rm Gauss}
                    U_z (B_H/\lambda_H)^n,\qquad z\in Z(H)^3 ,
\]
其中 \(U_z f(X)=f(zX)\) 以三条末缝实现。\(n>0\) 可为实数，按真 Wilson 正半定谱取幂。记 \(\bar z\in F^3\) 为分支类。在 \(\bar z=1\) 时，将 \(z\) 视为 \(T^3\) 的元素。定义
\[
 \begin{split}
  \Theta_n(t)
    &=\sum_{\ell\in(\Gamma^*)^3}
       \exp\Big[-\frac{nh^2}{2V}\sum_i L_i^2|\ell_i|^2
                          +\mathrm i\sum_i \langle\ell_i,t_i\rangle\Big],
                               \qquad t\in T^3,\qquad \Theta_n=\Theta_n(0),\\
   R_F(n;\bar z)
    &=\sum_{\chi\in\widehat F^3}\chi(\bar z)\exp(-n\delta_{0,\chi}),\\
   {\cal Z}_{\mathfrak k}(s)
    &=\operatorname{Tr}_{\rm inv}\exp[-s(H_{\mathfrak k}-E_{\mathfrak k})].
 \end{split}                                                       \tag{1419}
\]
\(H_{\mathfrak k}\) 是各简单理想的三矩阵算子之和，限制到各自同时共轭不变空间，度量同 [VACUUM](VACUUM.md)。第三式为各因子迹的乘积。空半单时为一，空环面时 \(\Theta_n=1\)。若 \(F\) 平凡，则 \(R_F=1\)。\(\chi\) 在 \(R_F\) 中视为 \(Z_S^3\) 的拉回。以下出现的 \(1_{\{\bar z=1\}}\Theta_n(z)\) 在 \(\bar z\ne1\) 时整项按零取值。

对任意固定 \(s_0>0\)，一致于全部 \(n\kappa\ge s_0\) 及 \(z\)，
\[
 \boxed{\begin{split}
 D_H(n;z)={}&{\cal Z}_{\mathfrak k}(n\kappa)
       \left\{R_F(n;\bar z)+1_{\{\bar z=1\}} |F|^3
                                  \big(\Theta_n(z)-1\big)\right\}\\
        &\qquad+o_{s_0}(1)\Theta_n .
 \end{split}}                                                      \tag{1420}
\]
更具体，对每个固定 \(M>0\)，在 \(s_0/\kappa\le n\le h^{-M}\) 有
\[
  D_H(n;z)
      =1_{\{\bar z=1\}} |F|^3 {\cal Z}_{\mathfrak k}(n\kappa)\,
                                \Theta_n(z)+o_{s_0,M}(1)\Theta_n .
                                                                    \tag{1421}
\]
另一方面，对所有 \(n\ge h^{-1}\) 无上限，
\[
 \boxed{\quad
 D_H(n;z)=R_F(n;\bar z)+1_{\{\bar z=1\}}|F|^3
                 \big(\Theta_n(z)-1\big)
                  +O_*(h^2)\big(\Theta_{n/2}-1\big)
                  +O(e^{-c n\kappa}) .
 \quad}                                                            \tag{1422}
\]
误差表示绝对值上端，尤其不要求带中心插入的迹与无插入同阶。真实 \(R_F\) 在 (1422) 中没有被乘上 \(n\) 次方的近似误差。当 \(T\) 平凡时只剩有限中心项和指数小尾。

## 1　角色求和与格点控制

为每个 \(z\) 取任意提升 \((t,w)\in T^3\times Z_S^3\)。扇区 (1406) 中的插入相位为
\(e^{\mathrm i\sum_i\langle\ell_i,t_i\rangle}\chi(w)\)，与提升选择无关。固定 \(\ell\)，按 (1406) 的所有 \(\chi\) 求和，得到
\[
 \sum_{\chi:\,(\ell,\chi)\text{ 可下降}}
   e^{\mathrm i\sum_i\langle\ell_i,t_i\rangle}\chi(w)
       =1_{\{\bar z=1\}} |F|^3 e^{\mathrm i\sum_i\langle\ell_i,z_i\rangle}.
                                                                    \tag{1423}
\]
确实每份 \(\chi\) 与某个固定延拓的比遍历 \(\widehat F^3\)。若 \(\bar z=1\) 可直接选 \(w=1,\ t=z\)。若 \(\bar z\ne1\)，右端整项为零，未给非单位分支指定环面坐标。

对任意正定权格，\(\Theta_{n/2}\le 2^{3\dim T}\Theta_n\)。可按格模二分类，或直接以每个点乘自身再对两点和差换元证明。具体取 \(B(\ell)=n t_\ell\)，则
\[
    \Theta_{n/2}^2
       =\sum_{a,b} \exp[-B((a+b)/2)-B((a-b)/2)]
       =\sum_{\gamma\in(\tfrac12{\cal G})/{\cal G}}
                       \left(\sum_{u\in{\cal G}+\gamma} e^{-B(u)}\right)^2 ,
\]
其中 \({\cal G}=(\Gamma^*)^3\)。各移位和至多无移位和，因为把高斯按格周期化后 Fourier 系数是正的高斯积分，平移只乘相位。故上式甚至给 \(2^{3\dim T/2}\) 的倍数。另由 \(L_i\ge4,\ V\le L^3\)，在 \(n\kappa\ge s_0\) 时 \(\Theta_n\) 至多为 \(h^{-1}\) 的某个固定幂。可在格的任一固定基上用最小奇异值下端逐坐标求和。

## 2　长时间保留有限中心的真实分裂

固定 (1412) 的窗口 \(h|\xi|\le1\)。其外的谱由 (1413) 至少有固定损失，窗口内的次谱由 (1412) 至少损失 \(c\kappa\)。真转移除首值的二步迹至多
\[
                  \exp(CV(1+|\log h|)) .
\]
这是用原核 \(z_H^{-E}\) 作 Hilbert–Schmidt 上端，再用 (1400)。因 \(n\ge h^{-1}\) 时 \(n\kappa\gg V(1+|\log h|)\)，所有上述尾在迹中至多 \(O(e^{-c n\kappa})\)。对窗口内的 \(\ell=0\) 保留完整首值，得到 \(R_F\)。

对非零 \(\ell\)，(1377) 给 \(|\xi|^2\ge c/V\)。所以 (1412) 的 \(O(h^\infty)\) 可吸入 \(O_*(h^2)t_\ell\)，得到
\[
          |e^{-n\delta_{\ell,\chi}}-e^{-n t_\ell}|
                         \le O_*(h^2)e^{-n t_\ell/2}.
\]
这由中值定理及 \(\delta_{\ell,\chi}\ge 3t_\ell/4\) 得出，对 \(n\) 无上限。把高斯和补到窗口外时，那里 \(t_\ell>1/2\)，尾至多 \(e^{-n/4}\Theta_{n/2}\)。用 (1423) 及每个 \(\ell\) 的延拓数，得到 (1422)。由于 \({\cal Z}_{\mathfrak k}(s)=1+O(e^{-cs})\) 对 \(s\ge1\) 成立，乘回此因子给 (1420) 在长时间段的结论。此处用三矩阵各简单因子有正第一格隙和有限正时热迹，见 [SPECTRUM (18),(25)](../spatial-well71/SPECTRUM.md)。

## 3　在整个慢窗内控制迹的求和

现在设 \(s_0/\kappa\le n\le h^{-1}\)。先保留各简单因子的真实物理迹
\[
       d_{a,\chi_a}(n)=
          \operatorname{Tr}_{{\rm Gauss},\chi_a}
                           (B_{K_a}/\lambda_a)^n ,
\]
\(\chi_a\) 指 \(\chi\) 在第 \(a\) 个因子的限制。我们证明
\[
 \begin{split}
 D_H(n;z)
  ={}&\sum_{\ell,\chi\ {\rm 满足}\ (1406)}
        e^{-nt_\ell+\mathrm i\sum_i\langle\ell_i,t_i\rangle}
                            \chi(w)\prod_a d_{a,\chi_a}(n)\\
   &\quad+O_{*,s_0}(nh^2)\Theta_n+O_{s_0}(h^\infty) .
 \end{split}                                                       \tag{1424}
\]
所有幂估计都对真谱作，不对截断核的负值取非整数幂。

先说明简单因子迹有一致上端。按 [SPECTRUM (25)](../spatial-well71/SPECTRUM.md)，\(n\kappa\) 在固定正紧区间内时，各简单中心扇区归一真空后的迹有界且趋于相同的慢迹，时间参数按 [VACUUM 第 3 节](VACUUM.md) 缩放。具体每个简单扇区的收敛由 (19) 的固定号极限和 (24) 的计数支配给出。对更大时间先用正谱的单调性，于是
\(\sup_{n\kappa\ge s_0} d_{a,\chi_a}(n)<\infty\) 对小 \(h\) 成立。空积仍为一。

将原群 \(B_H/\lambda_H\) 和零磁通直积
\(\widehat B_1/(\lambda_T\prod_a\lambda_a)\) 在 (1406) 的每份物理特征上比较。按如下方式扩零，使极小极大可逐项使用。将原群的磁近域按各类等距搬到 (1403) 的像，磁远域原样留作另一直和。零磁通类的覆盖空间补上相容域以外的零空间，故直积算子可放在该整份覆盖群可下降扇区。取参考算子为这份直积，加上所有非零磁通类的 \(A_\tau/\lambda_H\)，其余为零。由 (1408) 的精确配对，(1409) 的范数差及 (1399) 的分母比较，该参考与原算子的范数差至多 \(\epsilon=O_*(h^2)\)，一致于所有扇区。同时全部参考块和真实块的 Hilbert–Schmidt 范数平方和至多 \(e^{CV(1+|\log h|)}\)。这是因为各 \(A_\tau\) 及直积核逐点不超过 \((C/h)^{C V}\)，总类数固定，所有特征的直和是正交分解。

在每个特征内将两者正值降序列为 \(p_j,q_j\)，缺项补零，\(q\) 为参考。于是 \(|p_j-q_j|\le\epsilon\)。对 \(q_j<1/2\)，两序列在这些号的 \(n\) 次幂的和至多
\(2(3/4)^{n-2}e^{CV(1+|\log h|)}=O_{s_0}(h^\infty)\)，已对全部特征求和。对 \(q_j\ge1/2\)，由 \(n\epsilon=o(1)\) 得
\[
             |p_j^n-q_j^n|\le 2n\epsilon e^{2n\epsilon}q_j^n .
\]
参考中非零磁通的正谱和由 (1410) 与二步迹压至
\(e^{-c n/L+CV(1+|\log h|)}=O_{s_0}(h^\infty)\)。直积中简单转移正半定，环面主角二次价格的正谱取 (1383)，其负值对乘积正谱没有贡献。由 \(1/L\) 的快隙、\(h|\xi|>1\) 的固定损失和同一二步迹上端，环面只需保留窗口内的第一支。各个该支的首值除 \(\lambda_T\) 后为 \(e^{-t_\ell}+O(h^\infty)\)。窗口内的 \(\ell\) 只有 \(h^{-1}\) 的多项式多个，因为 (1377) 给 \(|\ell_i|\le C\sqrt V/h\)，故 \(n\le h^{-1}\) 时换成高斯的总代价仍为超幂小。窗口外对应的高斯尾同第 2 节。这样参考正谱的 \(n\) 次幂总和至多 \(C_{s_0}\Theta_n\)，其加相位的和恰为 (1424) 的主项加超幂小量。代回上式证明 (1424)。

最后在这个窗口，\(\prod_a d_{a,\chi_a}(n)={\cal Z}_{\mathfrak k}(n\kappa)+o_{s_0}(1)\)，一致于 \(\chi\)。紧时间区间已说明，较大时间先固定一大常数 \(S\)，在 \(n\kappa\ge S\) 用单调性以上界控制于 \(S\) 的迹。下界只保留各扇区首值，按 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的任意固定阶同系数展开，或 (1412) 的纯简单群情形，这些首值相对真空为 \(1+O(h^\infty)\)，在本窗口的 \(n\) 次幂仍趋一。令 \(S\to\infty\) 便得一致结论。对 (1424) 用 (1423) 合并特征，得到 (1421) 在该窗口的式子。在任意固定多项式时间内，(1412) 的 \(\ell=0\) 部分给 \(R_F=1_{\{\bar z=1\}}|F|^3+O_M(h^\infty)\)，故 (1420)、(1421) 与长时间段衔接。

环面单独存在时，(1420) 为全物理电通量的格高斯和。纯半单时，(1422) 只保留可下降的离散中心特征。当两者共存，(1423) 的同一 \(F\) 因子只计一次，不能再乘有限覆盖核的阶数。
