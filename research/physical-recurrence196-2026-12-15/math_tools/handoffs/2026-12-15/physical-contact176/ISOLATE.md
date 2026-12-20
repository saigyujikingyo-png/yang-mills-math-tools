# 从一次固定长度失败核得到很短的单片隔离

2026-12-17。本页和 [MAJORITY](MAJORITY.md) 用 [CT1–2](INPUT.md)，**不加 CT3**，\(c=O(1)\) 即可。也不使用随 \(X\) 变短时长的热迹上端。用到真实短时正传递核及同一物理谱的幂关系。特别不能只给一张正矩阵和它的谱。

## 1　普通圆的逐号上端

预定 \(0<\eta<1\)，并取任意大的固定 \(D\ge 2\)。以下常数可依赖 \(\eta\) 及其他事前固定的数，不影响随后各层。取 \(n=\lceil 16/\eta\rceil+2,\ m=128n,\ \gamma=\eta/2\)（本篇沿用 CT4 的几何而改变判定规则）。各组长度 \(s\) 与空隙均取实际整步，16 处读数区各有一个长度趋于固定正数 \(\Delta\) 的子区间，处在中间三分之一，离其边界有固定正距。下文取
\[
         r=\lceil D\ell\rceil,\qquad
         b'={\lfloor\Delta L/r\rfloor\over L},
        \qquad \Delta/2\le rb'\le\Delta.
 \tag{CT34}
\]
每一小步在中心读原报告 \(C\) 的相应平移，半宽 \(w=o(L/\ell)\)，中心取下整。额外设一个可以很短但**固定物理宽度**的四胞组，记宽 \(q\)，按相同胞的规则选取
\[
               0<q< {\eta\Delta\over 256D}.
 \tag{CT35}
\]
可先取更小的固定正宽再向下整格。只需一个这样的尺度。它不必装在大组中。校验时可在大组的对径处插入它。

对 CT4 的大组 \(M_j=H_j^4\) 及短组 \(M'_j\)，分别用 CT6 的主项记号，短组对应的主向量记为 \(f'_j\)。两套均使用 [EC8、9](../physical-echo174/SETUP.md) 的分数，按 [PC62](../physical-count175/WALK.md) 加上 \(\|(W_{1/2}-I) f_j\|^2\) 与短组对应项。保留 CT7 中的虚票校验。再增加
\(X\Pr\{I_j\ne {\bf1}_{\text{短组报 }j}\}\)
及大组与固定的 \(A\) 两片不交的一个位置的逐号错率（仍乘 \(X\)）。再以所有平移共同的一项
\[
                   X\sup_\tau\Pr\{I_j=1,\ I_j\circ\tau=0\}
\]
支付下文所用移动。总和仍有界，因为在差事件中插入一次均匀平移，分成原位是 \(j\) 而中间不是、中间是 \(j\) 而末位不是，二者的总和对每个 \(j\) 都不超过该行均匀移位离开率的两倍。多个不同的固定组位可以按同一办法付。各处 \(q\) 固定，所用热迹常数仅要求对这个 \(q\) 有限。

保留总分 \(\le X^{-\eta}\) 的行 \(J\)。则
\[
 \begin{gathered}
 H=M-|J|=O_D(X^\eta),\quad
 \xi=X^{-\eta/2},\qquad
 \|R_j\|_1+\|R'_j\|_1=O_D(\xi^4),\\
 |\theta_j-1|+|\theta'_j-1|
   +\sup_{0\le t\le1}(\|(W_t-I) f_j\|+\|(W_t-I) f'_j\|)
                 \le C_D \xi,\qquad
 \sum_{j\in J}\operatorname{Tr} R_j=O_D(\xi^2).
 \end{gathered}                                          \tag{CT36}
\]
这里 \(\|\cdot\|_1\) 是迹范数，\(t\) 只取实际步，\(t=0\) 取恒等。证明同 CT6–8 的前三式。时长一致性由
\(\sup_{0<t\le1}|x^{2t}-1|\le C|x-1|\)
在 \(0\le x\le e^{c/2}\) 上成立。\(X_c\Pr(B_h=j)=1+O_D(\xi)\) 由主项和余项直接计算。另有
\[
                        \|f_j-f'_j\|\le C_D\sqrt{\xi}.     \tag{CT37}
\]
确实整圆大组、短组均报 \(j\) 的质量为 \(1+O_D(\xi)\)。传递迹把两端插入换主项后，由 CT36 等于
\(\langle f_j,f'_j\rangle^2+O_D(\xi)\)。两个向量逐点非负。没有假设不同短时本征向量天然对齐。

## 2　单片上分别截，允许截面相互重叠

在短组上置
\[
 D'_j=W_q-M'_j,\quad \tau=X^{-\eta/4},\qquad
 \Omega_j=\{x:f'_j(x)>0,\ D'_j f'_j(x)\le \tau f'_j(x)\},
 \quad R={\bf1}_{\Omega_j}.
\]
\(R\) 是乘法投影，仅在本页使用，与余项 \(R_j\) 不同。\(D'_j\) 逐元非负、对称。因 \(M'_j f'_j=\theta'_j f'_j\)，CT36 给
\[
 \|(I-R)f'_j\|\le C_D\xi/\tau,\qquad
                    \|R D'_j R\|\le\tau .                  \tag{CT38}
\]
第二式对任意 \(z\) 在 \(\Omega_j^2\) 上以
\(2|z(x)z(y)|\le z(x)^2 f'_j(y)/f'_j(x)+z(y)^2 f'_j(x)/f'_j(y)\)
积分。没有把失败核当正半定。特别对 \(z=Rz,\ z\perp f'_j\) 有
\[
  0\le\langle z,W_q z\rangle
       \le(\tau+C_D\xi^4)\|z\|^2,\qquad
  \langle z,W_{b'}z\rangle
       \le (2\tau)^{b'/q}\|z\|^2\le \|z\|^2/64 .           \tag{CT39}
\]
中间一步来自同一谱上 \(x^{b'/q}\) 的凹性，取充分晚的层有 \(0<b'<q\)。
由 \(r\le 2D\ell\) 及 CT35，
\((b'/q)\log(1/(2\tau))\ge(\Delta/(4D\ell q))\eta\ell/8>8\)。
大 \(X\) 时 \(q\) 还保有固定的正下端。这里取 \(D\) 再取 \(q\)，不能在一个已经固定的零件上把 \(D\) 送无穷。

令 \(a=1/64,\ S=R+\sqrt a(I-R),\ K=S W_{b'} S\)。对 \(R f'_j\) 的单位化向量试算，用 CT36、38 得主根 \(\kappa\ge1-o_D(1)\)，且 \(\kappa\le e^{cb'}\)。对正交于它的任意单位向量 \(z\)，
\[
 \langle z,Kz\rangle=\|W_{b'/2}S z\|^2
          \le (1/64+a e^{cb'})\|z\|^2\le3/64.
 \tag{CT40}
\]
这里 \(W_{b'/2}\) 只取算子正平方根，不用于插入。CT39 用于 \(Rz\)，其余块按算子范数，最后用两项 Cauchy。故 \(K\) 有非负单位主向量 \(u_j\)，余根均不超过 \(\kappa/2\)，且
\(\|u_j-f'_j\|=o_D(1)\)，一致于保留行。最后一条由试算的 Rayleigh 商趋一、次根界和非负定向得出。这个截面不要求是一组分割，更不要求在一个构形上识别所有号。只在给定行上为指数矩造一个乘子。

## 3　在两次同号大组之间估计一行

设 \(B_l=B_{l'}=j\in J\) 是一个读数区两侧的大组，中间空隙长 \(g\)，在内空隙置入 CT34 的 \(r\) 步。用 [CT21](READ.md) 的归一记录律，未知量不随这一条弧内另读的外事件而改变。把同一条件律延到整个内弧，仍记 \(\omega_j\)。每个 \(t\le g\) 的切片密度为
\[
   \frac{(W_t f_j)(W_{g-t}f_j)}{\langle f_j,W_g f_j\rangle},
 \qquad
   \sup_{0\le t\le g}\omega_j\{Z_t\notin\Omega_j\}
                          \le C_D(\xi+\xi^2/\tau^2).       \tag{CT41}
\]
取两端各自的 \(L^2\) 截断，应用 CT36–38。记 \(N_j\) 为沿短步的 \(r+1\) 个切片落在 \(\Omega_j\) 外的个数，故 \(\sup_j\omega_j\{N_j>0\}=o(1)\)。这里可对 \(r\) 求并，误差已是负幂，且只在该行的承诺下算。

记一步中心报告为 \(Y\)，真核为 \(W_{b'}(dy)\)。沿 [XD16–19](../physical-diagonal176/REPORTS.md) 取
\[
 T(dy)=\kappa^{-1} S W_{b'}(dy)S,\qquad
        \zeta_j(dy)=\langle u_j,T(dy)u_j\rangle .
\]
真实中心报告的条件律仍记 \(\mu_j=\mathcal L(C\mid A=j)\)。则
\[
                       \sup_{j\in J}h(\zeta_j,\mu_j)=o(1),
 \qquad h^2(P,Q)=\int(\sqrt{dP}-\sqrt{dQ})^2 .              \tag{CT42}
\]
确实 \(\|S u_j-f_j\|=o_D(1)\) 由 CT37–40；在测量核两端换成 \(f_j\) 只需此量乘 \(O(1)\)，对任意事件一致。再按 CT36 换成 \(\omega_j\) 的相应一步边缘。由 CT11，逐行与给两大组都报 \(j\) 的真律只差 \(O_D(\xi^4)\)。CT36 的校验及平移错率使后者与 \(\mu_j\) 的 TV 为 \(O_D(\xi^2)\)。最后用 \(h^2\le2{\rm TV}\)。

任取 \(|f|\le1,\ m_j(f)=\zeta_j(f-\zeta_j f)^2,\ 0\le\theta\le1/64\)，
\[
 E_{\omega_j}
   \left[{\bf1}_{N_j=0}
      \exp\left\{\theta\sum_{i=1}^r(f(Y_i)-\zeta_j f)
                    -17 r\theta^2m_j(f)\right\}\right]\le C.     \tag{CT43}
\]
在 \(r+1\) 个切片上，零漏出指示逐点不超过两端 \(S\) 与中间 \(S^2\) 的乘积。所有倾斜原核非负。照 XD17–19 对一步算子用 CT40，收下 \(\kappa^r\le e^{c\Delta}\)，两端向量 \(\|W_{t} f_j\|\le C\)，分母 \(1+o(1)\)。这里没有按 \(r\) 重复付单步 TV 误差，短步只用正性和算子范数。各处所用 \(b'\) 可相同，报告的相对读取位置也完全相同，故每步的 \(\zeta_j\) 和各段的 \(\zeta_j\) 相同。

## 4　同时防住所有错误候选

对每对 \(j,k\in J\)，令 \(f=(d\zeta_k-d\zeta_j)/(d\zeta_k+d\zeta_j)\)，分母为零时取零。记 \(d_{jk}'=(\zeta_k-\zeta_j) f\ge h^2(\zeta_j,\zeta_k)\)。检测方式为 \(r\) 份 \(f\) 的平均超过两期望中点时选 \(k\)，小于则选 \(j\)，平票事先选定。因 \(m_j(f)\le d_{jk}'\)，在 \(j\) 行，CT43 用 \(\theta=1/64\) 给
\[
   \omega_j\{N_j=0,\ k\text{ 获胜}\}
      \le C e^{-15r d_{jk}'/4096}.                         \tag{CT44}
\]
选定 \(0<\epsilon<1\)，取固定 \(D> 2\cdot4096/(15\epsilon^2)\)。则均匀于 \(j\)，以 \(1-o(1)\) 概率，本行战胜全部 \(h(\zeta_j,\zeta_k)\ge\epsilon\) 的对手。对零漏出事件只付一次例外，其余用 \(M=O(X)\) 的有限并。给每一候选计算击败它的最远对手距离，无对手时记零。取该值最小的号 \(k_*\)，同票取小。若本行只输给近对，则 \(h(\zeta_{k_*},\zeta_j)\le\epsilon\)，因为 \(j,k_*\) 的直接对局必有一败。由 CT42 得段输出
\[
 Y_*=v_{k_*},\qquad
 v_j=\sqrt{d\mu_j/d(\sum_i p_i\mu_i)},\qquad
       \sup_{j\in J}\omega_j\{\|Y_*-v_j\|>2\epsilon\}=o(1).
 \tag{CT45}
\]
这一步把预测条件从典型号平均改为对每个保留号一致。判别不接触原号，\(N_j\)、\(\Omega_j\) 都只在证明中出现。
