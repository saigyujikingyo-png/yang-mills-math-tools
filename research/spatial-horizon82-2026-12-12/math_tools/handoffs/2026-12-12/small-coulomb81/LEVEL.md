# 全部紧简单群的充分读出时间

## 1　结论和限序

固定李代数非阿贝尔简单的紧连通群 \(G\)，固定忠实酉表示给出的 Wilson 价，允许乘固定正数。保留 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的电归一和全部站点 Gauss 投影。取
\[
 h=\beta^{-1/2}\downarrow0,\quad
 4\le L_i\le L=h^{-o(1)},\qquad V=\prod_iL_i,\qquad
 \kappa=(h^2/V)^{1/3}.
\]
以下 \(P\) 是 \(L,1+|\log h|\) 的逐处可变固定正多项式。取非平凡中心特征 \(\chi\)。在单连通覆盖上用 \(\widehat\chi=\chi\circ\pi\)，每个非单位中心元用 [CONE (A2)](../small-coulomb79/CONE.md) 的标记 \(J\) 表示。对被检测的 \(i,J\)，置
\[
 \begin{split}
   Q_J&=C_{\rm ad}|J|^2,\qquad
      \mathfrak k_J=[\ker\operatorname{ad}J,\ker\operatorname{ad}J],\\
   S_{i,J}&=c_i Q_J J_{0,i},\qquad T_i=c_i T_{0,i},\\
   A_{i,J}&=S_{i,J}
       -\kappa(E_{\mathfrak g}-E_{\mathfrak k_J})T_i,\qquad
      A_\chi=\min_{\widehat\chi_i(\exp(2\pi J))\ne1}A_{i,J},\\
   S_i&=\min_{J:\widehat\chi_i(\exp(2\pi J))\ne1} S_{i,J},\qquad
   T_{\max}=\max_{i:\chi_i\ne1} T_i .
 \end{split}                                                       \tag{D41}
\]
单角积分和弧元常数如 [PRICE (D1)](PRICE.md)，慢能量均用原内积限制。\(T_i\) 在同轴不随标记改变。若无非平凡中心特征，本页没有待测对象。

记 \(\lambda_0,\lambda_\chi\) 为真空和指定中心扇区的物理首值，\(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)。用 [TWIST (12)](../spatial-clock77/TWIST.md) 的真实正路径积分，\(Z_\chi\) 的末缝权为 \(1-\operatorname{Re}\chi\)，\(Z_0\) 的末缝权为一。若
\[
                           nh\ge 2 T_{\max},                        \tag{D42}
\]
且 \(n\) 至多为 \(1/h\) 的任一固定多项式，则对任意固定 \(D>0\)，
\[
       \boxed{\qquad
       Z_\chi(B_h)/Z_0(B_h)=n\delta_\chi(1+O_D(h^D)).
       \qquad}                                                      \tag{D43}
\]
对 [FIELD (D28)](FIELD.md) 的 \(b>1\) 行，(D42) 可改为 \(nh\ge b T_{\max}\)，不加相对小幂。\(A_r\) 行可取 \(nh\ge(1+h^\tau)T_{\max}\)，任意固定 \(0<\tau<1/30\)。本页取所有检测轴时间的最大值，不要求预先判定不同方向间作用差的量级。

允许同一物理核乘 [TWIST (14)](../spatial-clock77/TWIST.md) 的大步标记，或在单连通层使用 [CENSOR](../spatial-centre79/CENSOR.md) 的同度量停用核。记相应核为 \(\mathcal B\)，物理首值为 \(\ell_0\)。取充分大的初始标记阈值如 [FIELD](FIELD.md)。在上述时间下总有
\[
       0\le Z_\chi(\mathcal B)/\ell_0^n
                      \le n\exp[(-A_\chi+P h^{7/10})/h].           \tag{D44}
\]
若另有 [CENSOR (P9)](../spatial-centre79/CENSOR.md) 的指定特征分裂下端，(D43) 也对相应真值成立。下层全部真实 Wilson 价无需附加这个假设。

## 2　低能窗的逐阈值估计

如 [FIELD 第 3 节](FIELD.md)，可先在任意不同的 \(\chi_0,\chi_1\) 间比较，令 \(\chi=\chi_1/\chi_0\)。两扇区中 \(\mathcal B/\ell_0\) 的正值自 \(j=0\) 起递减列为 \(p_j,q_j\)，补零并略去全零对。记 \(w_j=-\log\max(p_j,q_j)\)。则
\[
 \boxed{\quad
 |p_j-q_j|\le
    \exp\left(
       \frac{-A_\chi+w_j T_{\max}+P(h^{7/10}+w_j^{27/20})}{h}
                    \right)
                   \qquad(0\le w_j\le h^{1/8}).
 \quad}                                                            \tag{D45}
\]
先在单连通群上证明，可取至 \(2h^{1/8}\) 以备使用 [LIFT](LIFT.md)。

固定 \(w\in[0,2h^{1/8}]\)。对每个指定的 \(i,J\) 用 [第 79 轮 SLOPES (A7)–(A16)](../small-coulomb79/SLOPES.md) 的相应跨根权，只改两处
\[
    r_0\ \longmapsto\ R_w=\max(h^{7/15},w^{9/10}),\qquad
               p(u)\ \longmapsto\ p(u)+w/Q_J .                    \tag{D46}
\]
第一处同时作为所有中心井的统一半径，令
\(\mathcal D_\epsilon=\{d_\epsilon\le R_w\}\) 如 [ROOTS (1019)](../small-flat71/ROOTS.md)，
\(\mathcal D=\bigcup_\epsilon\mathcal D_\epsilon,\ \mathcal O=\mathcal D^c\)。这些井不交。内管参数仍是 \(h_0=h^{1/15},\ \eta=h^{2/5}\)。以下核对扩大窗需要的全部尺度。

* 有 \(R_w\le C h^{9/80}=o(h_0/P)\)，\(w/R_w\le w^{1/10}\le C h^{1/80}\)。在 \(d(u)\ge R_w/4\) 上，\(\Phi_i(u)\ge c' d(u)/L_i\)，故新 \(p\) 仍是 \(o(\Phi_i)\)。导数未变，\(h^{47/50}/R_w^2\le h^{1/150}\)，(A7) 的斜率及其前四阶导数上端成立。新增的常数为正，所以 (A12)、(A15)、(A19) 的粗梯度上端仍只付原来的 \(P h^{2/3}\) 及其原有余项。涉及平滑与导数的 \(1/\sqrt{r_0}\) 界只会改善。
* 记新权为 \(\varphi\)，按 (A8) 的两端落差为
\[
    A_{i,J}(w)=A_{i,J}-w T_i+O(P(h^{7/10}+w^{27/20})).               \tag{D47}
\]
确实在 (A9) 与 [第 80 轮 CORE (B31)](../small-coulomb80/CORE.md) 的端点积分中，丢掉的原作用、一次项、增加的二次余项依次至多为
\[
         P\big(R_w^{3/2}+(\kappa+w)\sqrt{R_w}+w^2/\sqrt{R_w}\big).
\]
若 \(R_w=h^{7/15}\)，则 \(w\le h^{14/27}\)，上式为 \(O(P h^{7/10})\)。若 \(R_w=w^{9/10}\)，则 \(\kappa\le w\)，三项依次为 \(O(Pw^{27/20}),\ O(Pw^{29/20}),\ O(Pw^{31/20})\)。其余端点项 \(\kappa\sqrt{h_0}\) 和 \(h^{47/50}/\sqrt{R_w}\) 未增加。所有井上的权增量至多 \(P R_w^{3/2}\)，由 [RETURN (A29)](../small-coulomb79/RETURN.md) 的同一梯度积分。
* 对应 [OUTER (A17)](../small-coulomb79/OUTER.md) 的补空间估计变为
\[
    \|1_{\mathcal O} e^{\pm\varphi/h}
        (\mathcal B/\ell_0)e^{\mp\varphi/h}1_{\mathcal O}\|
                               \le e^{-w-c' h^{7/10}} .            \tag{D48}
\]
在 (A18) 内，若主轴最大伴随角 \(\rho<R_w/2\)，则本行局部斜率为零，补空间迫使某一轴存在至少 \(R_w/P\) 的伴随角，由 (1020) 和 \(P\delta=o(R_w/P)\) 得到。若 \(\rho\ge R_w/2\) 但内部角 \(D\ge\rho/40\)，同一角价缺口也至少为 \(R_w/P\)。上述两支中的角价下端都大于 \(w+P h^{2/3}\)，并可吸收 (A22) 中丢小角的 \(P h^{12/25}\)、\(P h^{1/2}\) 及行误差 \(P h^{97/100}/R_w\)。在其余 \(\rho\ge R_w/2,\ D<\rho/40\) 支，跨根角的 \(d\) 均至少为 \(R_w/4\)，故每份斜率平方至多 \(2(\Phi_i-p-w/Q_J)\)，包括开启和零值段。于是 (A24) 准确多扣 \(w\)，半单减免仍在 \(\rho\le h_0/2\) 时关闭，在 \(D\ge2\eta\) 时由额外内部根支付。内管中 [ENTRY (1370)–(1374)](../small-shape79/ENTRY.md) 的标量上端也准确多扣 \(w\)，因为左右各付一半，几何和乘性对数误差仍为 \(O(P h^{11/15})\)。拼接误差仍为 \(P h^{59/50}\)。同度量比较核与标记的替换见 [CORE (B32)](../small-coulomb80/CORE.md) 的证明。这里没有向内管传入扩大后的井半径作额外的横向限制。

按 [CENSOR 第 3 节](../spatial-centre79/CENSOR.md) 在 \(t=e^{-w}\) 对共同补空间作真实首返。具体地，写 \(T_{\rm op}=\mathcal B/\ell_0\)，下标表示压缩，令
\[
   R(t)=T_{\mathcal D\mathcal D}
          +T_{\mathcal D\mathcal O}(t-T_{\mathcal O\mathcal O})^{-1}
                                                T_{\mathcal O\mathcal D}.
\]
由 (D48)，补块范数严格低于 \(t\)，两向共轭后的逆范数均至多 \(C h^{-7/10}\)。全域倾斜核范数至多 \(e^P\)，所以当两井在轴 \(i\) 上相差 \(\exp(2\pi J)\) 时，同时平移两井再用相应权撤去两端，得到
\[
   \|1_{\mathcal D_{\epsilon'}}R(t)1_{\mathcal D_\epsilon}\|
       \le\exp\left(
          \frac{-A_{i,J}+wT_i+P(h^{7/10}+w^{27/20})}h\right).
\]
取 \(w=w_j\)。将较大侧前 \(j+1\) 维子空间限制到 \(\mathcal D\)，限制单射且其像上 \(R(t)-t\) 非负，这是固定井分量后对补分量作二次型最大化。将各井分量按相对特征乘相位，只有被检测的井对才改变型，每对可选一条被检测轴。延拓到补空间时仍取上述二次型的最大点，范数只增。极小极大给 (D45)，保持所有重数。有限中心商再用 [LIFT (D37)–(D40)](LIFT.md)。其阈值变化和范数误差均至多 \(O(e^{-c h^{-4/3}})\)，可被 (D45) 吸收。

## 3　两窗合并

先假设 \(b>1\)，令 \(u=nh\ge bT_{\max}\)，并取 \(\chi_0=1,\ \chi_1=\chi\)。由 [CENSOR 第 1 节](../spatial-centre79/CENSOR.md) 的比较和 [SPECTRUM (19)](../spatial-well71/SPECTRUM.md)，正表 \(j\ge1\) 有 \(w_j\ge c'\kappa\)，负表全部 \(w_j> h^{1/8}\)。负表指 \(-T_{\rm op}\) 的两扇区正值。对任一对用
\[
         |p_j^n-q_j^n|\le n e^{-(n-1)w_j}|p_j-q_j| .
\]

* 若 \(c'\kappa\le w_j\le h^{1/8}\)，由 (D45)，作用下端为
\[
   A_\chi+(b-1)T_{\max}w_j-P(h^{7/10}+w_j^{27/20})-h w_j
                   \ \ge A_\chi+c''\kappa T_{\max}-P h^{7/10}.
\]
因 \(P w_j^{7/20}=o(1/P)\) 且 \(T_{\max}\ge1/P\)，这里 \(c''>0\) 可取固定数。
* 若 \(h^{1/8}\le w_j\le W\)，按 [FIELD (D36)](FIELD.md) 并入幂因子后，作用至少为
\[
        \min_i\{S_i+(u-bT_i)w_j\}+w_j^2/P-hW
                              \ge A_\chi+h^{1/4}/P' .
\]
这里 \(A_\chi\le \min_i S_i\) 由 [第 78 轮 ORDER (D1)](../small-bridge78/ORDER.md) 在每个标记上得到。负表也独立使用这一估计。
* 两步迹给 \(w_j\le W\) 的总数至多 \(e^P\)，在作用中花 \(P h\) 即可。其余尾表用两步迹乘 \(e^{-(n-2)W}\)。由 \(S_i\le Q_i\Phi_i(\pi)T_i,\ W\ge1+\max_i Q_i\Phi_i(\pi)\)，额外作用至少为 \(T_{\max}/2\)。

当 \(b=1\) 时只在 \(u\ge(1+h^\tau)T_{\max}\) 使用。高能两段同上。低段因 \(w_j^{7/20}\le h^{7/160}=o(h^\tau/P)\)，(D45) 的 \(w_j^{27/20}\) 余项可由 \(h^\tau T_{\max}w_j\) 吸收。低窗留下的净额为 \(c''\kappa h^\tau T_{\max}-P h^{7/10}\)，因 \(2/3+\tau<7/10\) 而为正并压过任意 \(P h^{7/10}\)。

由此，设 \(d_b=1\) 对 \(b>1\)，\(d_b=h^\tau\) 对 \(b=1\)，则除正表首对外所有项的绝对值之和至多
\[
        n\exp\left(
              \frac{-A_\chi-c''\kappa d_b T_{\max}+P h^{7/10}}h
             \right).                                              \tag{D49}
\]
正表首对为 \(p_0=1,\ w_0=0\)，由 (D45) 控制 \(1-q_0^n\le n(1-q_0)\) 即得 (D44)。非负性来自原路径表示。对未标记真核，单连通时由 [RETURN (A27)](../small-coulomb79/RETURN.md) 和 [SPLIT (S1)](../small-bridge78/SPLIT.md) 两向，有限中心商时再用 [COVER (Q1)](../spatial-centre79/COVER.md)，得到
\(1-q_0=\exp[(-A_\chi+O(P h^{7/10}))/h]\)。
若另取比较核则使用明列的 (P9)。故 (D49) 相对 \(n(1-q_0)\) 超幂小。对所取的多项式上限，\(1-q_0^n=n(-\log q_0)(1+O_D(h^D))\)，平凡扇区归一迹由两步迹及 \(n\kappa\ge h^{-1/3}/P\) 为 \(1+O_D(h^D)\)。这证明 (D43)。

另由 [第 80 轮 STATIC (B47)](../small-coulomb80/STATIC.md)，倍数二对所有群和尺寸统一时不能再减小。[ODD (D22)](ODD.md) 还给出了 \(B_r,\ r\ge5\) 在固定秩、全长宽比上的最优倍数。
