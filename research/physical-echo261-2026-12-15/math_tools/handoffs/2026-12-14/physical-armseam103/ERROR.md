# 保留几段频率、有限规变矩及有界的单圆作业

沿用 [ARM](ARM.md)。本页说的误差都相对于原格，不以高斯场替换 Wilson 权。

## 1　两端取轨道，直接读有界的整张频率表

设 \(p_d=k_d/\sum_C k_d\)，\(\widehat p(q)=\sum_d p_d e^{-2\pi iqd/m}\)。两端只须知道 \(k_d\) 的相对值。对任意频率集 \(I\) 定义
\[
 L_I(e)=\frac{\sum_{q\in I}|\widehat p(q)|^2}
                   {\sum_q|\widehat p(q)|^2},\qquad
 E L_I=\sum_{q\in I}w_q,\qquad 0\le 2L_{\rm odd}\le1.             \tag{E1}
\]
因为 \(L_I\) 在第二端平移下不变，把原端点密度 \(k_0^2/Z\) 在该轨道上平均，分母正好消去。末项由
\(1-2L_{\rm odd}=\sum_d k_d k_{d+h}/\sum_d k_d^2\ge0\)。
这是 [ARM (A4)](ARM.md) 最后一层有界亏量给两端平移轨道的条件均值。若把 \(p\) 改成带内部记录的 \(\eta\)，一般没有这个等式，因为给定记录和两端轨道后，位置 \(d\) 的实际权正比于 \(F_d k_d\)，并非 \(F_d^2\)。

频率在下文以有符号最短代表计。取 \(1\le K_1<K_2\le m/2\)。低频为 \(|q|<K_1\)，中频为 \(K_1\le|q|<K_2\)，两者都只取奇数。分别用 (E1) 或 [ARM (A9)](ARM.md) 证明质量上端 \(B_1,B_2\)。即使其它系数没有求出，(E1) 中用任意已验系数的平方和**下控分母**仍给上端，特别可只用零频的一。

尾频可以另取少数空间位移。令 \(\sigma\) 是独立均匀的 \(0,\ldots,L-1\) 中两个数之差，\(L=\lceil m/K_2\rceil\)。有
\[
 \widehat\sigma(q)=
 \frac{\sin^2(\pi L q/m)}{L^2\sin^2(\pi q/m)}
    \le\left(\frac{m}{2L|q|}\right)^2\le\frac14
       \qquad(|q|\ge K_2).
\]
零频取一。令 \(G(a)=E_{d\sim\sigma} E(1-W_{a+d})_+^2\)，只用 \(a=0,h\)，允许各次取不同合格切口。由 \(d\) 与 \(-d\) 同律，\(G(a)\ge 1-E_{d\sim\sigma}\rho(a+d)\)。因此
\[
 \boxed{\quad D\le 2(B_1+B_2)+\tfrac83 G(0),\qquad
                   D\le G(h)+G(0) .\quad}                        \tag{E2}
\]
前式尾频由 \(1-\widehat\sigma\ge3/4\) 得到。后式在精确端点读数时多付的恰是 \(2\sum_{q\ {\rm even}}(1-\widehat\sigma(q))w_q\)，故它也适用于任意对称 \(\sigma\)。可以先取围绕半移的小段位移，再以围绕恒等的小段支付差价。两种式子皆为格上有限恒等或单侧界，没有将格频延拓到连续轴。

## 2　臂内卷积的截频如何收费

记 \(A_d=m\eta(d)\)，\(\widehat\nu_i(q)=\sum_d\nu_i(d)e^{-2\pi iqd/m}\)。精确反演为
\[
      A_d=\sum_q e^{2\pi iqd/m}\prod_i\widehat\nu_i(q),\qquad
      E\frac1{A_0}=\frac1m\sum_d\rho(d)=w_0\le1.                    \tag{E3}
\]
第二式只是把 (A3) 对 \(d\) 平均。这一反分母的一阶矩对**任意切口数**相同。若只剩端点，还有 \(E A_0^{-2}=w_0\)，由 \(A_0^{-1}=\hat k(0)/k_0\)。保留内部记录时没有套用二阶等式。

保留共轭对称频率集 \(J\)，各保留项的乘积误差上端为 \(b_q\)，置
\[
 T_*=\sum_{q\notin J}\prod_i|\widehat\nu_i(q)|+\sum_{q\in J} b_q .
\]
所有实反演值 \(\widetilde A_d\) 同时满足绝对误差 \(\le T_*\)。尾项若分成几带，可每带用数量乘逐段上端的乘积。由 Parseval，也可任取两段 \(i,k\)，把该带尾和上控为
\[
 \left(\sum_{\rm band}|\widehat\nu_i|^2
            \sum_{\rm band}|\widehat\nu_k|^2\right)^{1/2}
       \prod_{j\ne i,k}\sup_{\rm band}|\widehat\nu_j| .
\]
单段的全平方和是 \(m\sum_d\nu_i(d)^2\)。各段近似频率投影回闭单位圆盘不会增大误差，乘积可按逐段望远镜求 \(b_q\)。

精确读数 \(H(A_d/A_0)\) 有逐样本下端
\[
          H\!\left(\frac{(\widetilde A_d-T_*)_+}
                             {(\widetilde A_0+T_*)_+}\right).
\]
分母不正时一律给零。若直接用近似比并将负分子取零、非正分母报零，所得 \(\widetilde H\) 满足
\[
      E|\widetilde H-H(W_d)|
       \le E\min(1,4T_*/A_0)
       \le 4t w_0+\Pr\{T_*>t\}\quad(t>0).                         \tag{E4}
\]
确实 \(r=\min(1,y/x)\) 对非负 \(x>0,y\) 满足
\(x|r-\widetilde r|\le|x-\widetilde x|+|y-\widetilde y|\)，可先改 \(y\) 再改 \(x\)。\(H=2r-r^2\) 的 Lipschitz 常数为二。最后按 \(T_*>t\) 拆开用 (E3)。没有把同一样本上的两个随机误差当独立。对高密切口，[LOCK (L8)](LOCK.md) 说明何时这种尾上端本身必然很差。

## 3　单个作业怎样消完公共规变

每段内部真实 Wilson 乘积可用 [MATRIX §4](../physical-tensor103/MATRIX.md) 的正截断。对每项系数 \(\lambda\le\beta\)，包括需要时的端片半磁权，令
\[
 w_\lambda(P)=e^{\lambda(p(P)-1)},\qquad
 \widetilde w_\lambda(P)=e^{-2\lambda}
       \sum_{j=0}^N \frac{[\lambda(1+p(P))]^j}{j!}.
\]
臂内共 \(F_*\) 项，令 \(\kappa=1-\epsilon\)，\(0<\epsilon<1\)。若
\(N+1\ge\max(4e\beta,\log_2(F_*/\epsilon))\)，由 Poisson 上尾和乘积下界，在所有场上总相对比例落在 \([\kappa,1]\)。与位移无关的公共因子可在各相对值中共同删掉。把每个时间键和内部空间边的**全部出现**放在同一个 Haar 矩中收缩。表示和共轭表示的各个张量积矩是到不变子空间的正交投影。若群连通，以李代数总生成元的共同核计算，若不连通还要施加分支代表。这里按每根真实键做一次，保留了共同规变。基本 \(SU(2)\) 可用四元数偶球矩。

正积分及正卷积给 \(\kappa F_d\le\widetilde F_d\le F_d\)，各个 \(d\) 同时成立。若先归一成各段概率再卷积，所有公共因子在比值中抵消。记 \(\widetilde W_d=\widetilde F_d/\widetilde F_0\)，则
\[
  H(\kappa\widetilde W_d)\ \le\ H(W_d)\
   \le H(\widetilde W_d/\kappa),\qquad
      \text{区间宽度}\ \le-\log\kappa .                           \tag{E5}
\]
由 \(0\le wH'(w)\le1/2\) 即得。若再截频，用近似面权得到的 \(A_d\) 做第 2 节的逐样本上下端，再乘 \(\kappa\) 或除 \(\kappa\)。该操作无须在两个精度预算之间假定独立性。

**按需精化的无偏有界票。** 给定原圆的同一份记录，另取 \(U\) 在 \([0,1]\) 均匀。按 \(\epsilon_j=2^{-j-2},\ j=0,1,\ldots\) 算 (E5) 两端，若 \(U\) 在下端以下就给一，超过上端就给零，否则精化。可同时取以往区间交。终止后的票是 \(1_{\{U<H(W_d)\}}\)，条件均值严格正确。到第 \(j\) 层后尚未决定的概率至多 \(-\log(1-\epsilon_j)\)，因此几乎必停。只留两端、\(d=h\) 时对真 \(\rho(h)\) 无偏。固定工作上限后把未定票作零仍给下端，遗漏质量有同一上界。这里的有界性指读数。确定性精度可直接取区间下端，通常比伯努利化方差小。

以上要求真实原圆初态、可算的表示、Haar 矩、裸值和样本词，数值积分或舍入需另供外包区间。对于固定有限格和精确四元数球矩，以形式实算术计，展开在固定数目的边坐标上，单变量次数 \(O(N)\)，单项式总数至多为 \(N+1\) 的某个**依赖格子**的幂乘常数。因此上述几何尾在这个模型下也给有限期望算术工作量。没有给加细一致的资源上端。未假设一次不带平衡误差证明的蒙特卡洛样本就是精确初态。

## 4　真矩的无比值版本和双向误差

全臂只留两端。若 \(\widetilde k_d\) 由上述截断所得，\(\widetilde Z=\int\widetilde k_0^2\)，定义
\(\widetilde D=2\|\Pi_{\rm odd}\widetilde k_0\|_2^2/\widetilde Z\)。则
\[
 \boxed{\quad
  (\kappa\sqrt{\widetilde D}-\sqrt2\,\epsilon)_+
       \le\sqrt D\le \sqrt{\widetilde D}+\sqrt2\,\epsilon .
 \quad}                                                          \tag{E6}
\]
这是 \(L^2(de)\) 正交投影与 \(\|k_0-\widetilde k_0\|_2\le\epsilon\sqrt Z\)、\(\kappa\sqrt Z\le\sqrt{\widetilde Z}\le\sqrt Z\)。若只算一个频带，去掉 \(\sqrt2\) 并把 \(D\) 换成频带质量。这里的 \(\widetilde Z\) 是两只截断臂的拼合，端点半磁权须在两臂各自截断。无需把两个半截误当整面的一次截断。

对 [ARM (A9)](ARM.md) 中的多项式试函数 \(u\)，用原臂密度 \(f_0\) 及截后密度 \(\widetilde f_0\)，记
\(\widetilde B=\int\widetilde f_0 u\,dz\)，其中 \(z\) 是全部隐藏原边。由条件 Cauchy，
\[
 \frac{\|\Pi_I B\|_2}{\sqrt Z}
       \le \frac{\|\Pi_I\widetilde B\|_2}{\sqrt{\widetilde Z}}
              +\epsilon\sqrt{E|u|^2}.                             \tag{E7}
\]
特别，若 \(u\) 是字典的线性组合，可在 \(\Pi_I\widetilde B=0\) 的多项式线性约束下最小化实平方，仍由 (E7) 控制真实残差。式中的两个原圆均方可用两只截断臂拼成的归一均方再除以 \(\kappa^2\) 上控。这样验收只需有限 Haar 矩，整个平方收缩前不对相消项各自假定相对误差。

## 5　有限统计报告和原极限

若独立原圆作业给 \([0,1]\) 值 \(Y_i\) 且 \(E Y_i\ge D\)，例如 \(1-H(\kappa\widetilde W_h)\)，则固定 \(t>0\)，以至少 \(1-\alpha\) 的概率，
\[
       D\le \frac{t\bar Y+\log(1/\alpha)/n}{1-e^{-t}} .
\]
来自 \(E e^{-tY_i}\le1-(1-e^{-t})E Y_i\) 和 Markov。若每份独立起始律到真律的总变差至多 \(\delta_i\)，在右端另加其算术平均。证书选择和 \(t\) 必须在验收前固定，或为选择另付同时覆盖费用。这里没有声称实际已获得这些独立样本。

对严格判据，只有已证明的 \(D_i\le U_i<1\) 才能直接给 \(b_i\le-\log(1-U_i)\)。按 [ONE (22)](../physical-turnaudit103/ONE.md) 的共同格、原两层及固定有限前缀限序，把各前缀上端代入其发散条件即可。单格有界读数和统计置信水平均不会自动证明该条件。
