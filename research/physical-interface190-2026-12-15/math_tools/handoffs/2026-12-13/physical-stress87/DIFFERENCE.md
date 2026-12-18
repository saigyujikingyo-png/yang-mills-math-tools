# 两个读数合并后，内球接触项按幂消失

## 1　可以在同一截断上比较时间和相

取固定十月提取。读数 \(p=(\xi,t)\) 可以取任一支撑相或原混合表。令
\[
 C_p=\langle D(te_0)D(0)\rangle_\xi,\qquad
 L_p=-t\,\partial_t\log C_p,\qquad D=J_{11}-J_{22}.
\]
\(C_p>0\) 由[真自旋二首项](../../2026-12-12/physical-ward83/ULTRAVIOLET.md)和正谱给出。取 [TRACE (17)](TRACE.md) 的几何，**全篇有限球取 \(c_t=0\)**，允许各读数各自选择 \(R_p>t/2\)。记
\[
 V_p(r)=\frac{I_r(t,R_p)-F_t(R_p)}{C_p},\qquad
 b_{pq}(r)=16\pi^2 r^{1-\gamma}\left(\frac1{C_p}+\frac1{C_q}\right).
\]
所有长度、场值和常数均按原表的固定物理单位。任意 \(t_0>0,\ 0<\gamma<1\)，对于所有充分小的 \(r>0\)，同时对 \(p,q\) 的两时距均不小于 \(t_0\)、\(r<R_p-t/2\) 及另一读数的相应限制，有
\[
 \boxed{\displaystyle
      |V_p(r)-V_q(r)-(L_p-L_q)|\ \le\ b_{pq}(r).}                  \tag{24}
\]
因此 \(V_p(r)-V_q(r)\) 有接触项已消的极限。对任意紧的正时间段收敛按幂且逐相一致。两端时间可以相差任意大。没有要求单独一个 \(V_p\) 收敛。

还可把两读数各自两端半径 \(t_0/4\) 的邻域，分别按相同位移 \(rn\) 配对。若在这些位移上先做坐标带符号置换群的有限平均，则**归一迹三点的差**在原点附近绝对可积。每对端点从 0 积到 \(r\) 的绝对值上界为
\[
 \frac{8\pi^2 r^{1-\gamma}}{1-\gamma}
       (C_p^{-1}+C_q^{-1}).                                      \tag{25}
\]
这里的平均只移动迹槽，端点和旁观者都保持原位。在球内作这一平均不改积分值。若再按 [TRACE §3](TRACE.md) 逐相中心化并在外部先作球平均，就得到对全空间积分的版本。此时 (24) 的极限须保留两份外通量之差 \(3\tau_p(\{0\})/C_p-3\tau_q(\{0\})/C_q\) 并按 \(V=I/C-F/C\) 的符号扣除。没有纵向光锥时该差为零。

## 2　四级商中只需一个有限群计算

令 \(U\) 为对角无迹矩阵组成的三维复空间，\(B_4\) 为四维带符号坐标置换群。对十月构造的四级共同物理商 \(\mathcal F_4\) 有
\[
       \dim\operatorname{Hom}_{B_4}(U,\mathcal F_4)=1 .            \tag{26}
\]
一个非零元为 \(A\mapsto J_A(0)=\sum_i A_{ii}J_{ii}(0)\)。较低三级同样的 Hom 空间为零。

证明可直接从十月固定提交的有限维资料读出。参考四级商的基由单位和六个无向坐标平面对应的 21 个无序平面对组成，见 [Size.lean 的 sectors、stand 和 four_size](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Size.lean#L56-L114)。在这组基中，[单轴翻转与置换作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Face.lean#L30-L50) 是两个二形式作用的对称积。存在到同一物理四级商的线性同构，交织真实旋转。此处只选一次充分小的固定半径，由 [Result.stress](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Endpoint.lean#L99-L109) 的非空性和 [FieldComparison.alignment](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Endpoint.lean#L36-L45) 取得。[Another.spun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Move.lean#L9-L12) 的 [AlignV](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Purse.lean#L44-L47) 包含 [AlignO.axis](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Aligned.lean#L35-L40)。各相保留这一商和旋转，见 [Selection.Certificate](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L146)。

\(U\) 在所有单轴翻转下不变。故像只能落入单位与六个相同平面的平方项中，因为两个不同平面的对称差中总有一根轴。单位的系数在全置换下不变，因无迹而为零。若 \(A=\operatorname{diag}(a_i)\)，平面 \(ij\) 的系数在其稳定子下不变，只可能为 \(c(a_i+a_j)\)，其余两轴之和已由此确定。全置换给同一常数 \(c\)。这给上界一。真剪切应力的非零性给等号。低于四级仅有单位，见 [Size.lean 的 just_one](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Size.lean#L24-L54)。本论证未让随尺度改变的同构作用于任何 OPE 余项。

## 3　逐个方向消去，OPE 系数无需积分

把考察的端点平移到 0，另一端 \(y=\pm te_0\)。令 \(M(n)\) 为 \(nn^\top\) 或 \(I_4\)，
\[
 T_{p,M}(r,n)=\frac1{|B_4|}\sum_{g\in B_4}
       \langle J_{M(gn)}(rgn)\,D(0)\,D(y)\rangle_\xi .
\]
对两个选择分别有
\[
 \left|\frac{T_{p,M}(r,n)}{C_p}
             -\frac{T_{q,M}(r,n)}{C_q}\right|
       \le 4r^{-3-\gamma}\left(\frac1{C_p}+\frac1{C_q}\right).    \tag{27}
\]

为证此式，先在两近槽 \((rn,0)\) 处固定标签 \(J_{ij},J_{kk}\)，用 [Core.point](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/Core.lean#L47-L63) 取截断 4、半径 \(r\)、几何常数 \(M_{\rm geom}=\eta=1\)、余项损失 \(\gamma/2\) 及旁观者间隔 \(t_0\)。[ClearOf](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Exchange/Regime.lean#L24-L30) 对一个旁观者没有距离上限。将 \(J_{kk}\) 线性组合成 \(J_A\)。每个坐标差的系数绝对值和为 2，每个 \(M(n)\) 的分量绝对值和至多 4。余项至多 \(8 r^{-3-\gamma/2}\)，当 \(r^{\gamma/2}\le1/2\) 时至多 \(4r^{-3-\gamma}\)。这只用了有限个固定标签，没有假定 OPE 本身的系数选择线性或协变。

对每个 \(r,n,M\)，以上近似给线性映射 \(E_{r,n,M}:U\to\bigoplus_{j=0}^4\mathcal F_j\)，系数与旁观者、相和时距无关。对 \(g\) 项整体转回 \(g^{-1}\) 的坐标，旁观者改为 \(J_{g^{-1}Ag}(g^{-1}y)\)。将原近似插入，再转回原坐标，平均后的映射为
\[
      A\longmapsto \frac1{|B_4|}\sum_g g\cdot
                            E_{r,n,M}(g^{-1}Ag).
\]
它严格交织 \(B_4\)。由 (26)，只能为某个 \(\alpha(r,n,M)J_A\)。故对每个读数 \(p\) 都有 \(|T_{p,M}-\alpha C_p|\le4r^{-3-\gamma}\)，从而得 (27)。这是逐个 \(n\) 的消去。实际被积函数连续，不需要选取关于 \(n\) 可测的 \(\alpha\)。

对 \(M=I_4\)，将 (27) 乘 \(r^3\) 后作球积分即得 (25)。对 \(M=nn^\top\)，归一后两份内球径向通量的差由 \(2\pi^2 r^4\) 乘 (27) 控制。每一端都成立。直接将 [TRACE §2](TRACE.md) 的散度定理用在两读数上，平移壳精确给出 \(-tC'_p/C_p=L_p\)，于是得到 (24)。这个相减的版本无需旋转壳，也无需对单个接触项的极限作判断。

## 4　一个无接触外推的长距检验

在混合表或任一固定相中，令 \(m=m_D\)，取 \(q=(\xi_*,t_*)\) 固定，允许 \(\xi_*\) 与所测读者不同。任选 \(\kappa>0\)，对 \(p=(\xi,t)\) 取 \(R_p=t,\ R_q=t_*,\ r_t=e^{-\kappa t}\)。有
\[
 \boxed{\displaystyle
 m\ \ge\ \min\left\{\kappa,\
       \limsup_{t\to\infty}\frac{V_p(r_t)-V_q(r_t)}t\right\}.}      \tag{28}
\]
若 \(m<\kappa\)，右侧的上极限是通常极限，恰好等于 \(m\)。这是因为 \(C_p=\exp[-mt+o(t)]\)，在 (24) 选 \(0<\gamma<1-m/\kappa\) 后误差按指数消失。\(m\ge\kappa\) 时结论直接成立。可只取任意预定无界列。在同一混合表的不同 \(t,2t\) 间比较，右侧第一项改为 \(\kappa/2\)，第二项改取 \([V_{2t}(r_t)-V_t(r_t)]/t\)，证明相同。

还可按原 \(C\) 自适应选取 \(r\)，例如 \(\gamma=1/2,\ r_t=(1+t)^{-4}(C_p/(C_p+C_q))^4\)。则 \(b_{pq}(r_t)\le16\pi^2 (1+t)^{-2}/C_q\)，不必预知 \(m\)，且 (28) 中第二项本身就收敛到 \(m\)。这些比较只用各次固定物理分离上的原读数。不能把尚随格距变化的 \(r_t\) 直接代入。

对二倍列可用完全有限区间的迹响应。记 \(v\) 为同一混合读者的时距，取 \(p(v)=(\mathrm{mix},v)\)，\(R_{p(v)}=v\)。令
\[
 Z_t(v)=V_{p(v)}(r_t)-V_q(r_t)+L_q-6,\qquad
 \mathcal T_t=2\int_t^{2t}Z_t(v)\frac{dv}v
                      -\int_{2t}^{4t}Z_t(v)\frac{dv}v .
\]
取任意 \(r_t\to0\) 即有
\[
 \left|\mathcal T_t-\log\frac{C(t)^2 C(4t)}{64 C(2t)^3}\right|
       \le 3\log2\cdot b_{p(4t),q}(r_t) .                         \tag{29}
\]
因 \(C\) 递减，右端使用最末一次即可。于是对混合表从某阶起若能控制 \(\mathcal T_t+3\log2\cdot b_{p(4t),q}(r_t)\le0\)，就由 [EXPOSED (10)–(12)](EXPOSED.md) 得所有相的共同正隙。一个不含接触项和无穷远项的待估对象由此明确。尚未从原 Wilson 动力学得到该符号。

