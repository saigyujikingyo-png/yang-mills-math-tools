# 低激发的半单真空和读出时间

固定 \(SU(N)\) 及 [PAIR](PAIR.md) 的核和两个扇区，先取正值表。\(J\) 是 [BALL (B1)](BALL.md) 的基本中心方向。\(\mathfrak g=\mathfrak{su}(N)\)，\(\mathfrak k=\mathfrak{su}(N-1)\) 用原内积限制，\(N=2\) 时 \(E_{\mathfrak k}=0\)。定义
\[
     E=\kappa E_{\mathfrak g},\qquad
     E_{\rm eff}=\kappa(E_{\mathfrak g}-E_{\mathfrak k}),\qquad
     T_*=T_{i_*}(0),\qquad A_\chi=S_*(0)-E_{\rm eff}T_* .           \tag{B28}
\]
这里 \(0<E_{\rm eff}\le E\)，见 [第 78 轮 ORDER (D1)](../small-bridge78/ORDER.md)。记 \(P\) 是 \(L,1+|\log h|\) 的逐处可变固定多项式。以下取 \(L=h^{-o(1)}\)。
在 \(0\le w_j\le h^{1/2}\) 时有较强配对式
\[
 \boxed{\quad
    |p_j-q_j|\le
        \exp\left(\frac{-S_*(E_{\rm eff}+w_j)+P h^{7/10}}h\right)
      \le\exp\left(\frac{-A_\chi+w_j T_*+P h^{7/10}}h\right).
 \quad}                                                            \tag{B29}
\]
这里 \(p_j,q_j\) 按 [PAIR](PAIR.md) 的 \(\ell_0\) 归一。补回半单真空后，\(w_j\) 的系数仍是同一 \(T_*\)。

## 1　每个低阈值都用同一井宽

取任意非单位中心步 \(z^k=\exp(2\pi\mathrm i k/N)I,\ 1\le k<N\)。为避免混淆，令
\[
 Q_k=2k(N-k),\qquad
 \mathfrak k_k=\mathfrak{su}(k)\oplus\mathfrak{su}(N-k),\qquad
 E_{{\rm eff},k}=\kappa(E_{\mathfrak g}-E_{\mathfrak k_k}),\qquad
 c_i=\frac{\sqrt V}{m\sqrt{C_{\rm ad}}}.
\]
标记 \(J_k\) 的 \(N-k\) 个实角为 \(k/N\)，其余 \(k\) 个为 \(k/N-1\)。沿该直线弧元为 \(c_i\sqrt{Q_k}\,dt\)，势为 \(Q_k\Phi_i(t)\)。故零能作用为 \((Q_k/Q)S_i(0)\)，零能时间为 \(T_i(0)\)，后者与 \(k\) 无关。

固定 \(0\le w\le h^{1/2}\)。用 [第 79 轮 SLOPES (A7)](../small-coulomb79/SLOPES.md) 的 \(p_k\)，其中 \(Q,\mathfrak k\) 换成本节的 \(Q_k,\mathfrak k_k\)。唯一修改是
\[
   p_{k,w}(u)=p_k(u)+w/Q_k,\qquad
   v_{k,w}(u)=\gamma(d(u)/r_0)\sqrt{2(\Phi_i(u)-p_{k,w}(u))}
                                   \quad(d(u)>r_0).               \tag{B30}
\]
在 \(d\le r_0\) 令 \(v_{k,w}=0\)，其中 \(d(u)=\min(u,2\pi-u)\)，\(r_0=h^{7/15}\)。按 (A7)–(A16) 把单角斜率换为 \(v_{k,w}\)，得到一份全表权 \(\varphi\)。以下逐项检查使用这一替换时所需的精度。

* 对 \(d\ge r_0/4\)，\(P w/d\le4P h^{1/30}=o(1)\)。所以 \(|p_{k,w}|=o(\Phi_i)\) 仍成立，\(p_{k,w}\) 的正阶导数完全相同，(A7) 的导数上端和两端平台不变。于是 (A10)–(A11)、(A13)–(A14) 都保留。因 \(w\ge0\)，(A12) 的斜率平方粗上端不增，故 (A15) 及 (A19) 中粗误差仍为 \(P h^{2/3}\) 及其原有项。尤其不可改写为 \(P(h^{2/3}+w)\) 后再试图从此粗式读精确的 \(w\) 系数。
* 权在两端的差为
\[
  A_{i,k}(w)=c_iQ_k\int_0^{2\pi} v_{k,w}(u)\,du
       =\frac{Q_k}{Q}S_i(0)-(E_{{\rm eff},k}+w)T_i(0)
                                      +O(P h^{7/10}).              \tag{B31}
\]
与 (A9) 相比，线性项少积的两头至多 \(P w\sqrt{r_0}\)，二次余量中把 \((p_k+w/Q_k)^2\) 控为两倍平方和，多出至多 \(P w^2/\sqrt{r_0}\)。两者分别为 \(O(P h^{11/15})\)、\(O(P h^{23/30})\)。未改动的 \(r_0^{3/2}\)、\(\kappa\sqrt{h_0}\)、\(h^{47/50}/\sqrt{r_0}\) 均由 (A9) 控制，其中 \(h_0=h^{1/15}\)。所有中心井上的增量仍不超过 \(P d_\epsilon^{3/2}\)，由 [RETURN (A29)](../small-coulomb79/RETURN.md) 同一梯度证明。

取固定的共同井与补空间
\[
   \mathcal B_\epsilon=\{d_\epsilon\le r_0\},\qquad
       \mathcal D=\bigcup_\epsilon\mathcal B_\epsilon,\qquad
       \mathcal O=\mathcal D^c
\]
如 [OUTER (A17)](../small-coulomb79/OUTER.md)。\(T=\mathcal B/\ell_0\)，其中 \(\mathcal B\) 无下标时仍指转移核，记
\(T^\varphi=e^{\varphi/h}T e^{-\varphi/h}\)。则
\[
        \|1_{\mathcal O}T^{\pm\varphi}1_{\mathcal O}\|
                                  \le e^{-w-c h^{7/10}} .           \tag{B32}
\]

具体核验 (B32)。先对基准真核用 (A18)–(A24)，取 \(\eta=h^{2/5}\)，\(\rho\) 和 \(D\) 分别为主轴全部和内部根的最大绝对圆角。若 \(\rho<r_0/2\)，或 \(\rho\ge r_0/2,\ D\ge\rho/40\)，原两支在补空间的对数亏损均至少为 \(r_0/P\)，足以支付 \(E+w+c h^{7/10}\)。余支在 \(\rho\ge r_0/2,\ D<\rho/40\) 上用
\[
        v_{k,w}(u)^2\le 2\big(\Phi_i(u)-p_k(u)-w/Q_k\big)
                                     \qquad(d(u)\ge r_0/4).
\]
即使 \(\gamma<1\) 或 \(\gamma=0\) 也成立，因右侧非负。故 (A20) 和 (A24) **恰好多扣 \(w\)**，因为正负计重共有 \(Q_k\) 根。若 \(\rho\le h_0/2\)，仍在每根支付 \(E/Q_k\) 的区域。若 \(\rho>h_0/2\) 且 \(D\ge2\eta\)，再取一条内部根的费用 \(\eta/P\) 仅须支付半单减免，足够。

最后在 \(\rho\ge h_0/4,\ D\le4\eta\) 的内管中，原斜率上端变成
\[
   \tfrac{Q_k}2 v_{k,w}(t)^2
       \le Q_k\Phi_i(t)-E_{{\rm eff},k}-w-Q_k h^{7/10}.
\]
[ENTRY (1370)–(1371)](../small-shape79/ENTRY.md) 中影响倾斜的标量势上端减少 \(w\)。该势在左、右各出现一半，双线性型再对两侧各开平方，合计恰为 \(e^{-w}\)。全部导数上端保持原级，故 (1373) 仍为 \(O(P h^{11/15})\)，加性尾除以 \(\Lambda e^{-w}\) 后仍超幂小。由此 (1374) 多出 \(e^{-w}\) 因子。按 OUTER 第 4 节同一分割拼接，乘性误差至多 \(1+P h^{59/50}\)。比较核及首值的替换与 (B23) 相同，两方向分别用大步标记上端即可。于是 (B32) 成立，未在内管对横向两圈另加条件。

## 2　阈值处的首返

置 \(t=e^{-w}\)，在物理空间取
\[
 R(t)=T_{\mathcal D\mathcal D}
       +T_{\mathcal D\mathcal O}(t-T_{\mathcal O\mathcal O})^{-1}
                                             T_{\mathcal O\mathcal D}.
\]
由 (B32)，\(T_{\mathcal O\mathcal O}\) 与其有向共轭相似，且自伴，所以范数小于 \(t-c' h^{7/10}\)。有向共轭后的逆范数至多 \(C h^{-7/10}\)，全域 \(\|T^{\pm\varphi}\|\le e^P\) 由电半价吸收。对任意两井 \(\epsilon,\epsilon'\)，若相对标号在轴 \(i\) 为 \(z^k\ne1\)，按 [RETURN (A26)](../small-coulomb79/RETURN.md) 同时平移两井、共轭首返再撤权，得
\[
      \|1_{\mathcal B_{\epsilon'}}R(t)1_{\mathcal B_\epsilon}\|
       \le\exp\left(\frac{-A_{i,k}(w)+P h^{7/10}}h\right).          \tag{B33}
\]
由于井半径固定为 \(r_0\)，两端权误差为 \(P h^{7/10}\)，无 \(P w\) 损失。

若 \(\chi(\epsilon'/\epsilon)\ne1\)，必有一轴检测此中心步。该轴也检测生成元 \(z\)，故在 \(\mathcal I_\chi\) 内。若 \(k\ne1,N-1\)，则 \(Q_k>Q\)，零能作用大出至少 \(1/P\)。若 \(L_i<L_{i_*}\)，由 (B15) 也有至少 \(1/P\) 的额外作用。这些差都压过 \(P(E+w)\)。余下情形都是与 \(i_*,J\) 等价的几何和度量。故 (B31) 右端至少为
\[
         A_\chi-wT_*-P h^{7/10}
           \ge S_*(E_{\rm eff}+w)-P' h^{7/10},
\]
末步用 (B14) 和 \((E_{\rm eff}+w)^2=O(P h)\)。

取 \(w=w_j\)。将较大一侧前 \(j+1\) 维空间限制到 \(\mathcal D\)，因补空间范数严格低于 \(t\)，限制单射。限制后的每个向量 \(x\) 有
\(\langle x,(R(t)-t)x\rangle\ge0\)，因为固定 \(x\) 时将
\(\langle(x,y),(T-t)(x,y)\rangle\) 对 \(y\) 取最大值正得此式。按井的相对特征乘相位送至另一扇区，型的改变只来自 \(\chi(\epsilon'/\epsilon)\ne1\) 的井对，由 (B33) 的有限和控制。再按
\(y=(t-T_{\mathcal O\mathcal O})^{-1}T_{\mathcal O\mathcal D}x\)
延拓，利用 \(\|(x,y)\|\ge\|x\|\)，极小极大即得 (B29)。这一步是 [CENSOR 第 3 节](../spatial-centre79/CENSOR.md) 的计数论证，用了阈值处的首返，未以 \(t=1\) 的真空消元替代激发值的消元。

## 3　读出时间

取 \(\chi_0=1,\ \chi_1=\chi\ne1\)，任一固定 \(0<\tau<1/30\)。当
\[
                       nh\ge (1+h^\tau)T_*                         \tag{B34}
\]
时，所有本页所述核均有
\[
 \boxed{\quad
  0\le Z_\chi(\mathcal B)/\ell_0^n
              \le n\exp\left(\frac{-A_\chi+P h^{7/10}}h\right).
 \quad}                                                            \tag{B35}
\]
对未标记的真实 Wilson 核，或任何另具 [CENSOR (P9)](../spatial-centre79/CENSOR.md) 下端的本页比较核，设
\(\delta_\chi=-\log q_0\)，\(q_0\) 为 \(\chi\) 扇区归一首值。若 \(n\) 还不超过 \(1/h\) 的任一固定多项式，则对每个固定 \(M_0>0\) 有
\[
 \boxed{\qquad
       Z_\chi(\mathcal B)/Z_0(\mathcal B)
                    =n\delta_\chi\big(1+O_{M_0}(h^{M_0})\big).
 \qquad}                                                           \tag{B36}
\]

为证两式，取 (B27) 的同一配对和二步迹。除去正表首对，正表其余项有 \(w_j\ge c\kappa\)，负表所有项都满足 \(w_j>h^{1/2}\)，由 CENSOR 第 1 节的范数比较和 [SPECTRUM (19)](../spatial-well71/SPECTRUM.md)。对 \(w_j\le h^{1/2}\) 用 (B29)。若 \(h^{1/2}<w_j\le W_*\)，则 (B14) 和 (B24) 给
\[
  S_*(E+w_j)\ge A_\chi-w_j T_*-\kappa E_{\mathfrak k}T_*,
                  \qquad \kappa E_{\mathfrak k}=o(h^\tau w_j).
\]
所以在两段中，扣掉 \(e^{-(n-1)w_j}\) 后的作用都至少为
\(A_\chi+\tfrac12 h^\tau w_j T_*-P h^{7/10}\)。这里把 \(hW_*\) 吸收到余项。对 \(w_j> W_*\) 用二步迹，因
\(S_*(0)\le U_*(\pi)T_*\)，\(W_*\ge1+U_*(\pi)\)，其额外作用至少 \(T_*/2\)。故所有非首对之和的绝对值至多
\[
       n\exp\left(\frac{-A_\chi-c\kappa h^\tau T_*+P h^{7/10}}h\right).
                                                                    \tag{B37}
\]
由于 \(\kappa h^\tau T_*\ge h^{2/3+\tau}/P\gg P h^{7/10}\)，它相对 \(\exp((-A_\chi-P h^{7/10})/h)\) 具有超幂小的因子，除去已写明的 \(n\)。

正表首对满足 \(p_0=1\)。以 (B29) 控制 \(1-q_0^n\le n(1-q_0)\) 得 (B35)。未标记真实 Wilson 核由 [RETURN (A27)](../small-coulomb79/RETURN.md) 及 [SPLIT (S1)](../small-bridge78/SPLIT.md) 两向合并得到
\[
                1-q_0=\exp\left(\frac{-A_\chi+O_*(h^{7/10})}h\right).
\]
其他核用明确要求的 (P9) 及 (B29)。当 \(n\) 至多按固定幂增长时，
\(1-q_0^n=n\delta_\chi(1+O_{M_0}(h^{M_0}))\)。
平凡扇区归一迹由 \(n\kappa\ge h^{-1/3}/P\) 及二步迹为 \(1+O_{M_0}(h^{M_0})\)。再用 (B37) 得 (B36)。

(B34) 是足够的时间条件。这里没有证明低于它的某一时长一定不能恢复相对精度，亦未给出 (B27) 在全部短时间上的反向作用界。
