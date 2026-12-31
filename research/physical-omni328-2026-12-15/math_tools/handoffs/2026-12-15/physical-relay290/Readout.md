# 单片小区与短弧似然的逐样本下端

沿 [Time](Time.md) 和 [Grid](Grid.md)。所有端片都在同一空间，位置 \(0,a,2a,3a,4a\) 预定。\(G_f\) 的筛选只用来证明哪些样本过线。读数的所有真实概率密度都用 [首页](Clockwork.md) 指定的未筛选原律。写 \(H_i=H_{0,4}(i)\)，其余记 \(H_*\)。\(\ell_i=\min(L,\log(1/p_i))\)，零权取 \(L\)。置 \(r_i=L-\ell_i,\ r_*=L\)。由 SR6、SR9 及 \(\mu(E)=1/2+o(1)\)，
\[
 P(H_*)=1-\theta+o(1),\qquad
 \sum_i\|P|_{H_i}-p_i\nu_{i,4}\|_1=o(1)                        \tag{SR17}
\]
其中只比较前四弧的原场。沿 \(P_+\) 同一位置，标号和前四弧原场到
\(\sum_i X^{-1}\delta_i\nu_{i,4}\)
的误差为 \(o(1)\)，用 \(Q_i^{n-4}=\rho_i^{n-4}G_i+Z_i^{n-4}\)，以及 \(\sup_K n d_i=O_\infty\)。在短圆 \(\mu_0\) 限制整八弧同色 \(i\) 的前四弧子测度 \(\zeta_i\) 满足
\[
 \sup_K \big\|X\zeta_i-\nu_{i,4}\big\|_1=o(1),\qquad
 1-\sum_i\zeta_i(1)\le X^{-1+o(1)}.                             \tag{SR18}
\]
第一式把补弧 \(Q_i^4\) 换成首项，余项与所见弧 \(Q_i^4\) 作 HS 配对，逐号相对误差 \(O(d_i+d_i^4+|F(8a)/X-1|)\)。第二式用 SR4 后的短圆估计。第一式的逐号口径对于集中先验是必要的。

## 1　为什么只用两个端点的似然比

令 \(D_0=\log(d\mu/d\mu_0)\) 限于所见四弧记录。给端片后这些弧的开桥完全相同，所以 \(D_0\) 精确等于首页 \(R\) 截断以前的值。记 \(r(H)\) 为实得类别的 \(r_i\) 或 \(r_*\)。由 Jensen，
\[
 E_\mu(r(H)-R)_+\le E_\mu\log(1+e^{r(H)-D_0})
 \le\log(1+E_{\mu_0}e^{r(H)})=o(L).                            \tag{SR19}
\]
最后用 \(e^{r_i}\le1+Xp_i\)，SR18 正常部分只付 \(O(1)\)，漏掉的部分最多 \(X\cdot X^{-1+o(1)}\)。这里没有把依场选出的稀有号与短圆上的均匀概率直接相除。

反向也有
\[
                  2E_\mu R=L-\mathcal H+o(L).                   \tag{SR20}
\]
下端用 SR17、SR19，在 \(P\) 下 \(E r(H)=L-\mathcal H+o(L)\)。上端先在 \(P_+\) 上看，SR18 与其弧律给 \(\operatorname{TV}(P_+,\mu_0)=o(1)\)，而 \(E_{\mu_0} R\le1\)。再在 SR17 的真实同号部分改用 \(Q=\sum_i p_i\nu_{i,4}\)。不同 \(i\) 的弧支持互斥。写 \(d\mu/dQ\) 只在 \(Q\) 的支持上定义，则 \(\int\log_+(d\mu/dQ)dQ\le1\)。由 SR18，\(\nu_{i,4}\) 下 \(d\mu_0/d\nu_{i,4}<1/(2X)\) 的概率统一为 \(o(1)\)。故
\[
 E_Q R\le\sum_i p_i r_i+o(L).
\]
这里 \(Q\) 未归一，阈值外的费用由 \(R\le L\) 支付。\(H_*\) 直接付 \(L\)。由两支权重得 SR20。特别，支撑在约 \(X^\alpha\) 个号上且在其上近均匀时，单片共同质量可以消失，\(\mathcal H/L\) 仍可以趋向 \(\alpha>0\)。

## 2　共同质量和相对中心号

记 \(M_0=\sum_i \min(p_i,1/X)\)。在单片上
\[
 1-\operatorname{TV}(P,P_+)=M_0+o(1)=\omega+o(1).              \tag{SR21}
\]
下端由 SR17 和 \(P_+\) 的弧比较后投到单片。上端，\(P\) 单片距 \(h^2dx\) 的一范误差 \(o(1)\)，由 SR5 裁回单点。\(P_+\) 距 \(\sum_i g_i^2dx/X\) 误差同阶。由 \(u^p Q_i^p h\le U_{pa}h\)，有
\[
 \Delta_i=\int g_i(h-\kappa_i g_i)_+
         =\int g_i(\kappa_i g_i-h)_+
 \le C(\lambda+\epsilon_L)\kappa_i+
       C\langle g_i,(U_{pa}h-h)_+\rangle+C d_i^p .
\]
所以 \(\sum_i\Delta_i^2=o(1)\)，用 SR4。函数 \(v\mapsto\min(v^2,g_i(x)^2/X)\) 在非负半轴的 Lipschitz 常数至多 \(2g_i(x)/\sqrt X\)。因而
\[
 \int\min(h^2,\sum_i g_i^2/X)
 \le\sum_i\int\min(h^2,g_i^2/X)
 \le M_0+4X^{-1/2}\sum_i\Delta_i=M_0+o(1).
\]
用 SR18 和 \(\mu(E)=1/2+o(1)\) 得第二个等号。跨圆 TV 与 \(R\) 都可用 [Loops](Loops.md) 的角变量消去法；\(R\) 还留三个位。

## 3　给端片后的真实小区

以下沿 \(\liminf\theta>0\)。令 \(Q_H=P(\cdot\mid H_*\text{ 不发生})\)。由 SR9，目标号 \(I\) 与 \(F=(x_a,x_{3a}),Y=x_{2a}\) 的联合在 \(Q_H\) 下到理想表
\[
 \pi=\sum_i b_i\delta_i\otimes \nu_i^{\otimes 3}
\]
的 TV 为 \(o(1)\)。两处小区 \(A,B\) 内各放一只 SR12 的柱底闭格，剩余中片记为 \(C\)。令 \(v^{A},v^{B}\) 为给 \(\pi\) 的号后，读缺 A 内该格或缺 B 内该格的单片时的 \(v_1\)。SR15 的上端对二者都成立。由 SR8、有限字母错位编码与数据处理，
\[
 H_\pi(I\mid ABC)+H_\pi(I\mid F)=o(L),\qquad
 I_\pi(I:AC)\le v^{B},\quad I_\pi(I:BC)\le v^{A}.              \tag{SR22}
\]
在理想表逐点写
\[
 i_\pi(A:B\mid C,I)=
 i_\pi(A:B\mid C)+i_\pi(I:ABC)+i_\pi(I:C)
                  -i_\pi(I:AC)-i_\pi(I:BC).
\]
各对数负部均值至多一，\(i_\pi(I:ABC)=-\log b_I+\log\pi(I\mid ABC)\)，
\(-\log b_i\ge\ell_i+\log\theta\)。给 \(I\) 后中片与 \(F\) 独立，故左边再给 \(F\) 不变。撤去 \(I\) 用同一恒等式在给 \(F\) 后逆向展开，新四项的绝对均值各至多 \(H_\pi(I\mid F)+2\)。于是
\[
 E_\pi(\ell_I-i_\pi(A:B\mid C,F))_+\le v^A+v^B+o(L).            \tag{SR23}
\]
目标亏损改用 \([i_\pi]_0^L\) 只会降低。

将 \(\pi\) 换为 \(\mu\) 的未筛选真打分。对任一所见边缘 \(D\)，令 \(r=d\pi_D/d\mu_D\)。在 \(Q_H\) 下
\[
 Q_H\{\log r>x\}\le C_\theta e^{-x},\quad
 Q_H\{\log r<-x\}\le e^{-x}+o(1).
\]
因为 \(Q_H\le C_\theta\mu\) 且 \(\pi,Q_H\) 在所见记录上的 TV 为 \(o(1)\)。对 \(ABCF,ACF,BCF,CF\) 四个边缘相减，截断以后期望差为 \(o(L)\)。最后给第一份场按 \(\mu\) 真分母重抽，交换损失至多三。故
\[
 E_P\sum_i{\bf1}_{H_i}(\ell_i-S)_+
              \le\theta(v^A+v^B)+o(L).                           \tag{SR24}
\]
同一式在 \(P_+\) 下以 \(W_+(G_f)\) 加权也成立。确实该加权号与三片的子律距
\(\sum_i\min(1/X,p_i)\delta_i\nu_i^{\otimes3}\)
为 \(o(1)\)，后者由 \(\theta\pi\) 支配。使用同一个按原场给定的重抽核，且该核只依赖 \(A,B,C,F\)。若重抽之间另有耦合，仍逐项可用。

## 4　合并

在 \(P\) 的每份样本上，\(H_i\) 发生时有
\[
 (L-R-S)_+\le (r_i-R)_++(\ell_i-S)_+ .
\]
若 \(H_*\) 发生只需第一项。对 \(P_+\) 的样本，\(H_{G_f}\) 必发生，且 \(0\le W_+\le1\)，故
\[
 (L W_+-R-S)_+\le (r_{G_f}-R)_+ + W_+(\ell_{G_f}-S)_+ .
\]
由 SR19、SR24 合计，再用 SR15 两次并除 \(L\)，得 [SR3](Clockwork.md)。当 \(\theta\to0\)，SR17 和 \(M_0\le\theta\) 直接处理第二项。改回 #277 的 \(G\) 只付错配 \(X^{-1+o(1)}\)。取均值，因 \(E_\mu W_+(G)=M_0/2+o(1)\)，得到 SR1。

要得 SR2，还需 \(W_+\) 权下几乎达到**整份** \(L\)。在 \(P_+\) 下
\[
 E_{P_+}W_+(G_f)\,(L-\ell_{G_f})
 \le X^{-1}\sum_{p_i>1/X}\log(Xp_i)+o(L)\le\theta+o(L).
\]
所以用 SR24 和 \(s_j=o(L^2)\) 得到 \(P_+\) 下 \(W_+\) 加权的 \(E(1-S/L)=o(1)\)，再与空号项用 Markov。若 \(E_\mu S=o(L)\)，则 \(M_0\to0\)，且 \(E_P(1-R/L)=o(1)\)。SR20 还给 \(\mathcal H=o(L)\)。

整个推论对每个预定起点有效。也可对整圈所有细网起点等权平均，得到 SR3 左边将 \(R,S\) 换为其平均时的版本。若按实得场对起点重加权，需另付相对均匀分布的选择代价；本稿没有将单点分母用于任意后选起点。
