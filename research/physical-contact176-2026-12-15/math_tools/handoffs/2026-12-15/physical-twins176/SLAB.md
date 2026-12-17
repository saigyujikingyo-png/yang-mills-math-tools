# 整色每一批的外部权

2026-12-17，TD122–130。给下一页 [MATCH.md](MATCH.md) 的真实双份转移比较使用。需要先解决两个问题。整批重抽在外权下如何比较，低谱中六钉太小的例外能否在任意给定外场后继续控制。下面给出局部版本，任意外部场都成立。

## 1　带一圈邻边的自由根集合

\(\mathcal O\) 为任意非空的正边子集，外部正边任意固定，内部用原条件密度。令 \(D_{\mathcal O}\) 是自由根的缩放微分，\(H_{\mathcal O}=D_{\mathcal O}^*D_{\mathcal O}\)。\(\mathcal B\) 为同色的一批，满足
\[
                 e\in\mathcal B\quad\Longrightarrow\quad
       K_e=\{e\}\cup\{\text{十八根同面邻边}\}\subset\mathcal O .
       \tag{TD122}
\]
\(H_{\mathcal B}^{\rm hb}\) 为给定其余原边后完整重抽该批的条件期望。对充分大 \(\beta,L\)，有绝对常数
\[
 \boxed{\quad
     E_{\mathcal O}|(1-H_{\mathcal B}^{\rm hb})f|^2
           \le C E_{\mathcal O}|D_{\mathcal O} f|^2 .
 \quad}\tag{TD123}
\]
这一步若直接对每根套单球 Poincaré，只得到 \(C\beta\)，不能在下文的对数概率界使用。

**对 [PF5–13、19](../physical-force163/README.md) 的条件复核。** 记 \(B_{\mathcal O}\) 为原作用 \(S=Y/\beta\) 的协变 Hessian 在自由根的主块，\(\mathfrak h_{\mathcal O}\) 是条件一形式的 Hodge 型。势为 \(B_{\mathcal O}+2/\beta\)。所有局部矩阵范数和共面度上端仍成立。先证对某个固定 \(\tau>0\) 和任意一形式低谱列 \(u\) 有
\[
 E_{\mathcal O}\sum_{e\in\mathcal B}
        {\bf1}_{\{r_e<6/5\}}|u_e|^2
           \le C e^{-c\sqrt\beta} \|u\|_{\mathcal O}^2,\qquad
 u={\bf1}_{[0,\tau]}(H_{1,\mathcal O})u .
 \tag{TD124}
\]
\(r_e\) 为六钉长度。由 TD122 及 PF19，\(r_e<6/5\) 时六面半迹和也小于 \(6/5\)，\(B[K_e]\) 至少有两个本征值不超过 \(-s_0\)，\(s_0=1/300\)。

为核对外边界，固定一只这样的十九根集合 \(K\subset\mathcal O\)，记 \(a_i(S)\) 为 \(B[S]\) 第 \(i\) 小本征值的负部。对每根自由边 \(g\) 取
\(S_g=(B_R(g)\cap\mathcal O)\cup K\)，这里 \(B_R\) 是格距球，\(R\) 固定足够大。沿 PF5 使用全格上原有的位置分割，只让矩阵及向量取自由根。分割仍逐行平方和为一，每片支撑落在任一支撑内自由根的 \(S_g\)。因此
\[
 B_{\mathcal O}+\operatorname{diag}_g a_1(S_g)
                               \ \succeq\ -C R^{-2}I.
 \tag{TD125}
\]
在 PF6–7 的场分割中只分割 \(B_1(S_g)\cap\mathcal O\)，其他槽已固定。每片选择的至多两个特征方向均支撑在自由根，Haar 分部只沿这些根。矩阵变幅仍为 \(O(t)\)，固定的外边不贡献导数。故对任意一形式 \(v\)，
\[
 E_{\mathcal O}\sum_g a_2(S_g)|v_g|^2
 \le \mathfrak h_{\mathcal O}(v)+
 C\left[R^{-2}+t+\frac{1+R^4}{\beta t^2}\right]\|v\|_{\mathcal O}^2 .
 \tag{TD126}
\]
先定 \(R\) 大，再取分割宽 \(t\) 小，最后取 \(\beta\) 足够大。若 \(v\) 支撑在 \(a_2(K)\ge s_0/2\) 事件上，主块交错给
\(\mathfrak h_{\mathcal O}(v)\ge(s_0/4)\|v\|_{\mathcal O}^2\)。

在 PF12 逐位置取权 \(w_g^e=e^{-\omega\,{\rm dist}(g,e)}\)，\(\omega\) 小固定，仅对 \(e\in\mathcal B\) 求和。每个位置的事件为 \(a_2(K_e)\)，由矩阵 Lipschitz 上端，自由槽梯度不比全槽大。记
\[
 G(t)=\sup_{\|u\|_{\mathcal O}=1,\ u\ \text{在所列谱带}}
       \sum_{e\in\mathcal B}
       \left\|{\bf1}_{a_2(K_e)\ge t}\, w^e u\right\|_{\mathcal O}^2 .
\]
取谱带空时 \(G=0\)。位置权的平方和有常数上端。以从 \(t\) 到 \(t+\delta\) 线性上升的截断乘 \(w^e u\)，PF12 的共面位置差至多
\(C\omega^2\) 倍截后平方，可吸收。对谱项用 \(H_{1,\mathcal O}u\) 仍在同窗，故
\[
     G(t+\delta)\le C(\tau+1/(\beta\delta^2))G(t),
                 \quad t\ge s_0/2 . \tag{TD127}
\]
取 \(\tau\) 小，\(\delta=C_1/\sqrt\beta\)，每步至多一半。迭代到 \(s_0\)，每个 \(e\) 的本根权为一，得 TD124。全证只在 TD122 里的中心证书需要十八根同面邻边，不要求 \(\mathcal O\) 中所有根都有一圈余地。

在 \(H_{\mathcal O}\le\tau\) 上，梯度在同一一形式窗。按 [OD51](../physical-order166/README.md)，同色各根投影对易，整批亏损不超过逐根和。各根的真条件律仍为原倾斜三球，故低谱亏损至多
\[
 E_{\mathcal O}\sum_{e\in\mathcal B}
       \frac{\beta}{2+\beta r_e/2}|D_e f|^2
                    \le C E_{\mathcal O}|D_{\mathcal O} f|^2 .
 \tag{TD128}
\]
最后用 TD124。在 \(H_{\mathcal O}>\tau\) 上直接用恒等投影和谱上端 \(1\le x/\tau\)，对两部分用平方三角即得 TD123。对两份各给外部场后用同一证明，或用乘积条件投影的两项差，常数仍一致。

## 2　怎样在每一批外面留下确认

沿 [TD32、42](CONTACT.md)，\(m\le C_0 v_0,\ R_c=O(1)\)，固定任意小的精度，取对称有界去向 \(\mathcal R(j)\)，每行每列至多 \(D_0\) 个。对每一外壁带，连同该带所有被读根的一圈同面邻边一起作为第 \(h\) 批的位置域，其余作为第零批。每一原色照此预定切成不超过 \(257\) 批，仍为原色。各位置域再向外多留一圈作 TD122 的 \(\mathcal O_h\)，第零批同样处理。因外壁有固定比例的空隙，对于大格，\(\mathcal O_h\) 不碰 \(l\ne h\) 的被读根，第零批的 \(\mathcal O_0\) 不碰任何被读根。TD38–43 对此分法完全不变。此处把 \(256\) 个外壁编号为 \(1,\ldots,256\)。

设 \([x]=\min(1,\max(0,x))\)。在单份上取
\[
 F_{kh}^{\rm ext}=[2\sum_{l\ne h} z_{lk}],\qquad
 \psi_{jh}=\max_{k\in J\cap\mathcal R(j)} F_{kh}^{\rm ext},
               \qquad \max\varnothing=0 .
 \tag{TD129}
\]
它不读 \(\mathcal O_h\)。若有 \(k\in\mathcal R(j)\) 被确认，即 \(F_k>1/2\)，扣掉任意一组后仍有权重和大于 \(1/2\)。故对**所有** \(h\) 都有 \(\psi_{jh}=1\)。并且
\[
 \sum_j\left(E\psi_{jh}^2+mE|D\psi_{jh}|^2\right)\le C_{D_0,C_0}.
 \tag{TD130}
\]
平方和由每组至多一个正权和关系的列度数支付。微分 \(F_{kh}^{\rm ext}\) 时，若除源及所扣一组外已有一票，导数为零。按 PC71 的原证明用 EC13 换入源指示，取不含二者的另外 24 个连续组。若有一处不报 \(k\)，费用至多 \(C X d_k\)，否则用 PC70 的 23 组小量。按 EC8 及列度数求和得 TD130。这里确认函数本身与支付导数的外部函数可以不同。

因此对任一批投影 \(P_i\)，和仅依赖两份 \(\mathcal O_h\) 外部的有界 \(\Psi\)，有
\[
 \|(1-P_i)(\Psi f)\|^2
             \le C E\Psi^2(|D_1 f|^2+|D_2 f|^2).
\]
因为条件域包含两侧完整热浴的条件域，外权在本批前后相同。先在两份的内部条件律中用 TD123 再积外部即可。右边**没有** \(|D\Psi|^2|f|^2\) 项。这是用不同的外壁支付每一批的原因。
