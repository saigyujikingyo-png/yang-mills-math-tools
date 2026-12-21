# 两种内源、四带真迹和逐号去权

2026-12-17，EZ17–26。接[逐面热桥](BRIDGE.md)。以下 \(\ell=\log X\)，与 EZ2 的 \(l\) 等阶。构造只对点规和全平移不变，保持原硬号的解释。最后一道平台前留出一次[局部换形](BOX.md)的余量。

## 1　将四带都放在一块短区间内

取 \(w=\max\{64^k:64^k\le L/2048,\ k\in\mathbb N\}\)，故 \(w\asymp L\)。四个中心 \(t_h=(2h-5)5w,\ h=1,\ldots,4\)，在 \(t_h\pm w\) 用 [B11](../physical-bands140/README.md) 的同一对称函数读 \(A_h\)。EZ4 取 \(i=2w\)，段外端再放到 \(t_h\pm4w\) 做真迹。四段各长 \(8w\)，间隔至少 \(2w\)，全体位于 \(|t|\le19w<L/64\)。这些长度除以 \(L\) 都有固定正下端，所用 B1、B12 对整步一致。不用短宽趋零的常数。

写 \(I_j^0={\bf1}_{A=j},\ I_j={\bf1}_{I=j},\ I_{hj}={\bf1}_{A_h=j}\)，\(I\) 为点规不变的平移多数。令 \(d_j\) 为六个指标 \(I_j^0,I_j,I_{1j},\ldots,I_{4j}\) 中两两平方差的期望之和，按 B12、FO1 有 \(\sum_j d_j\le C/X\)。记 \(s=8w/L\)，\(W=W_s,\ V=W_{1-s}\) 用 [EX98](../physical-press169/TRIPLE.md) 的完整 Gauss 正传递约定，\(X_{\rm cir}=\operatorname{Tr}W_1=X+O(1)\)。令 \(c_{hj}\) 为给本段两端完整空间片后 \(I_{hj}\) 的真条件概率，积分对片核底测度。取
\[
 e_j=X^{-2}+d_j+\frac1X\sum_h\iint(W-V)^2 c_{hj},\qquad
 \sum_j e_j\le C/X,\qquad
 \mathcal J=\{j:e_j\le X^{-3/2}\},\quad |\mathcal J^c|\le C\sqrt X .
 \tag{EZ17}
\]
总和界用 \(\sum_j c_{hj}=1\) 和 B1 的 \(\|W-V\|_{\rm HS}^2\le C\)。这次筛选完全先于优化。若只要删任意预定比例，可改取 \(e_j\le C_\omega/X^2\)。

每个 \(j\) 单独选宽度权 \(\lambda\)。对两个内源
\(J_{hj}^+=I_{hj},\ J_{hj}^-=1-I_{hj}\)
取 EZ4 的 \(u_{hj}^\pm=K^\lambda(J_{hj}^\pm)\)，\(\eta=1/100\)。各符号都用同一 \(a\)。令
\[
 B_{hj}^\pm=J_{hj}^\pm(1-u_{hj}^\pm)^2,\qquad
 T_{hj}^\pm=W\circ E[B_{hj}^\pm\mid\text{段两端片}].
\]
内源的后验只读桥，平均后只读本段原边。各弧在端点规变下同时作正交变换，故插入核可用 Gauss 片空间。给段两端的内桥律包含所有时间键。

## 2　补事件也只付一次核差

对正负两种 \(J=J_{hj}^\pm\)，另任一源 \(J_{kj}^\pm,\ k\ne h\) 可作桥外预测。因此对每个确定切口，\(E\pi(1-\pi)\le d_j\)。由 EZ5、\(a(p)\le p\)、\(1-a(p)\le (1-p)/(\epsilon l)\)，有
\[
 E(1-J)(u_{hj}^\pm)^2\le C d_j,\qquad
 E B_{hj}^\pm\le C d_j/\epsilon,\qquad
 E[B_{hj}^\pm\mid\text{段两端片}]\le C c_{hj}/\epsilon .
 \tag{EZ18}
\]
头两项先用有起伏及平分界两份平均，再给桥和外部数据，把 \(J\) 换为 \(\pi\)。第三项正号直接用 \(B^+\le I_{hj}\)。负号用 \(1-u^-\) 的 EZ5 上端，先放大 \(1-a(\pi)\)，再用 \(E[1-\pi\mid\text{两端}]=c_{hj}\)。关键是内源取补事件后，不能把 \(\sum_j(1-I_{hj})\) 当一。

由 \(W^2 b^2\le 2WVb+(W-V)^2 b\) 于 \(0\le b\le1\)，
\[
 \|T_{hj}^\pm\|_{\rm HS}^2\le C X e_j/\epsilon,\qquad
 E\prod_{k\ne h} B_{kj}^\pm
   \le \frac C X (X e_j/\epsilon)^{3/2}
   \le C e_j X^{-5/32}\quad(j\in\mathcal J).
 \tag{EZ19}
\]
第二式将三个核按时间次序插入真实闭环，空隙正核用算子范数，两核用 HS 迹配对，第三核用 HS 支付算子范数。末式由 \(\sqrt{Xe_j}\le X^{-1/4}\) 和 \(\epsilon^{-3/2}=X^{3/32}\)。这给每列统一上端，允许各列用不同分界律。

## 3　先保导数和方差，再防止任意两列重叠

定
\[
 F_j^\pm=1-\prod_{h=1}^4(1-u_{hj}^\pm),\qquad
 Z_j^\lambda=F_j^+(1-F_j^-).
 \tag{EZ20}
\]
比较 \(F_j^+\) 与 \(I_j\)、\(F_j^-\) 与 \(1-I_j\)。内源和目标不全一致时按 \(d_j\) 收。全零用 EZ18 第一项和平方和，全部为一时平方误差至多任取三带的 \(B\) 乘积。于是 \(E|Z_j^\lambda-I_j|^2\le C e_j\)。

导数在一带时，另三带给出外权 \(Y=\prod_{k\ne h}(1-u_{kj}^\pm)^2\)。小网盒只能读到一带的原边，另三带在两份条件场上完全相同，方差用同一外权。确实
\[
 0\le Y\le \sum_{k\ne h}(1-J_{kj}^\pm)+\prod_{k\ne h}B_{kj}^\pm,\qquad
 E_\rho Y J_{hj}^\pm\le C e_j .
 \tag{EZ21}
\]
EZ4 可直接用，连同两因子乘积差、振幅得
\[
 L^2\ell\|{\cal D}Z_j^\lambda\|^2+
 L^2\sum_{r,z}\lambda_r r^{-2}\|Q_{D_{2r}(z)}Z_j^\lambda\|^2\le C e_j,
 \qquad \operatorname{osc}_{D_R(x)}Z_j^\lambda\le CR/L .
 \tag{EZ22}
\]
同侧源没有被塞进外权。方差乘积差只在实际发生变化的那一带比较。

对每列按 [CF28–29](../physical-clock160/README.md) 去权。对有限维费用向量 \(v_r=r^{-2}\sum_z\|Q_D Z_j^\lambda\|^2\)，每份 \(\lambda\) 的上端有固定倍数余量，故概率单纯形可取有限子覆盖。若对应费用凸包不碰 \(v_r\le2C e_j/L^2\) 的闭下正交域，严格分离给非负法向，归一即与子覆盖矛盾。取相同有限凸组合于 \(Z_j^\lambda\)，记为 \(Z_j\)，保留误差、梯度、读区及振幅，EZ22 第二项可换为单档最大值。

**互斥性在不同权之间也成立。** 任意 \(j\ne k\)，在同带的共同平界上有
\(K_*(I_{hj})\le K_*(1-I_{hk})\)，因两内源逐点有序，后验在同一桥上取，\(a\) 单调。因此对任意两列和任意两份权，\(u_{hj}^+\le u_{hk}^-+2\eta\)。若 \(Z_j^\lambda\ge 19/20\)，由 \(F_j^+\le\sum_h u_{hj}^+\) 有某 \(u_{hj}^+\ge19/80\)。若 \(Z_k^{\lambda'}\ge19/20\)，则每带 \(u_{hk}^-\le1/20\)，矛盾。各列的有限凸组合超过或达到门槛，必各自有一个候选达到门槛。这一步使两列的优化权不必相同。

取固定光滑阶跃 \(\zeta\) 在 \(19/20\) 以下为零，\(49/50\) 以上为一，作用于 \(Z_j\)。正号和至多一。型域内先作此阶跃，再以各边相同的双不变球热核作任意短的乘积卷积，得光滑 \(V_j\)。该卷积只在这一步用于光滑逼近，取时依格。它保正、保和上端、保点规及原读区，振幅通过盒外相同随机数耦合保持。固定有限格 \(\rho\) 与 Haar 密度比有有限上下界，故型域和 \(L^2\) 均可任意逼近，全部有限个费用可同时保留固定倍数。这里不能对不保 \(\rho\) 的乘积卷积直接假设能量收缩。于是
\[
 \sum_{j\in\mathcal J}V_j\le1,\qquad
 E|V_j-I_j|^2+L^2\ell\|{\cal D}V_j\|^2+
     L^2\max_r r^{-2}\sum_z\|Q_{D_{2r}(z)}V_j\|^2\le C e_j .
 \tag{EZ23}
\]

## 4　全平移和平台余量

对任意 \(R\le w/8192\)，取刚大于等于 \(R\) 的二幂 \(r\)，用网盒覆盖。全格平移平均后每个网心至多用 \(Cr^4\) 次，再除 \(L^4\)。较大宽度 \(w/8192<R\le L/16\) 可用 \(E|V_j-I_j|^2\) 和 \(E|I_j-I_j^0\circ\tau|^2\le d_j\)，选一份避开盒的平移。故
\[
 E_\tau\|Q_{D_R(x)}(V_j\circ\tau)\|^2\le C e_j(R/L)^6 .
 \tag{EZ24}
\]
这里 \(I_j\) 对全格平移严格不变。

让 \(T_x\) 为把 \(x\) 的时间坐标移到离零超过 \(L/16+L/64+3\) 处的全平移。则 \(T_x\) 的每个读数都避开 \(D_{\lfloor L/16\rfloor}(x)\)，任意 \(T_x,T_y\) 交集的相对质量至少 \(\kappa=1/2\)。如 [CF32–36](../physical-clock160/README.md)，取
\[
 v_{jx}=\operatorname{avg}_{\tau\in T_x}V_j\circ\tau,\quad
 s_j=\omega^{-1}\log\!\left(L^{-4}\sum_x e^{\omega v_{jx}}\right),
 \quad\omega=100\log(L^4)/\kappa,\quad z_j=\varrho(s_j).
\]
\(\varrho\) 为从 \(1-\kappa/3\) 到 \(1-\kappa/16\) 的固定平滑升阶。\(s_j\) 在 \(\max_x v_{jx}\) 以下至多 \(\kappa/100\)。若两列都在阶跃门槛以上，分别选达到最大值的中心，在交集用 \(\sum_j V_j\le1\) 得两列的平均缺额和至少 \(\kappa\)，与上端 \(2\kappa/3\) 矛盾。故 \(\sum_j z_j\le1\)，闭正支撑互斥。\(s_j\) 的两点差和导数至多原平移平均绝对量乘 \(1/\kappa\)，无 \(\omega\) 损失。

定义 \(\Delta_j=E_\tau|V_j\circ\tau-I_j|^2\)。若 \(\sqrt{\Delta_j}\le \kappa^2/100\)，任意只改 \(D_{\lfloor L/16\rfloor}(x)\) 的场 \(U'\) 满足
\[
 z_j(U')=I_j(U).
 \tag{EZ25}
\]
\(I_j=1\) 时用 \(T_x\) 的未动读数，\(I_j=0\) 时对每个 \(y\) 用 \(T_x\cap T_y\) 的未动读数得 \(v_{jy}(U')\le1-\kappa+\kappa^2/100\)。由 Markov 及 EZ23–24，可取一次例外集 \(\mathcal N_j\) 使
\[
 \boxed{\begin{aligned}
 &\rho(\mathcal N_j)\le C e_j,\qquad
   U\notin\mathcal N_j\Longrightarrow
          I_j^0(U)=I_j(U),\ \text{且 EZ25 对全部上述盒成立},\\
 &L^2\ell\|{\cal D}z_j\|^2\le C e_j,\quad
 \|Q_{D_R(x)}z_j\|^2\le C e_j(R/L)^6,\quad
 \operatorname{osc}_{D_R(x)}z_j\le C R/L .
 \end{aligned}}\tag{EZ26}
\]
前两行的 \(z_j\) 是同一平移、点规不变光滑表。若直接对 \(z_j\) 过最后的平台，按 [FO17](../physical-fisher159/README.md) 即得原全宽度条件 KL 及 Fisher 的对数收益。再做[局部换形](BOX.md)能把一批真盒的条件 KL 和方差也除以 \(\log X\)。

