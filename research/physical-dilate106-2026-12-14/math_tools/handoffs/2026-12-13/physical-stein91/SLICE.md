# 只在锚端取一条边，另一端重抽一个固定物理段

本页的 (105) 是 [PRODUCT](PRODUCT.md) 的一种单侧加强。粗观测只放在锚端。用于相对检验的另一端是**原 Wilson 整片**。壳插值、锚宽、近对径误差都只改变相对收益，不再要求单步收益大过这些费用。输入只问给定两片后，物理厚度 \(2\tau\) 的真实内部能移动多大一部分预测。

## 1　宽锚的条件信息由精确的前后差分支付

取同一真圆 \(s=2n\tau,\ n\ge3,\ \tau\ge2\) 偶整数，\(2\le k<n\)。在 0 取锚带 \(B\)，全部读取和独立种子限于 \(\pm h,\ h\le\tau/4\)，这里 \(h\) 已向外取为整格步。另一端取 \(Y=X_k,\ Z=X_{k+1}\) 两张原片。令
\[
    J_k^B=I(B:Y,Z),\qquad
    Q_k^B=I(B:Y\mid Z)+I(B:Z\mid Y).
\]
仍用 (89) 的 \(\Delta_i,\Lambda_k,I_k\)。则有一对方向相反的比较
\[
 \begin{split}
     J_k^B&\ge\delta I_k-e,\qquad
           \delta=1-\alpha/\tau-\alpha'>0,\qquad
           e=\varepsilon_0+\alpha a\sup_{[s,s+2a]}S'',\\
     Q_k^B&\le\Lambda_k+(2h/\tau)\Delta_{k-1}.                  \tag{102}
 \end{split}
\]
上行只要求 \(I_k\le J_k^B+\alpha E_s+\alpha' S_s+\varepsilon_0\)，因 \(I_k\ge S_s,\ E_s\le I_k/\tau+a\sup S''\)。原空间用 [SUCCESS (25)](SUCCESS.md)，把 \(Y,Z\) **合起来**当作远端，\(\alpha'=0,\ \alpha\le e^{-c b_K},\ \varepsilon_0\le C V e^{-c'b_K^2}\)。辅助空间用 [RECTANGULAR (33)](RECTANGULAR.md)。全群可对锚保留 [RADIAL (39)](RADIAL.md) 末中点，数据处理不增此项费用。

下行直接开圆。给定 \(Z\) 后，锚带通过原片 \(X_{+h}\) 才到 \(Y\)。此处 \(+h\) 指物理时刻。反向给定 \(Y\) 后通过 \(X_{-h}\) 到 \(Z\)。从条件数据处理及 (68) 的非等距版本，得到
\[
 I(B:Y\mid Z)\le H(k\tau-h)-H((k+1)\tau-h)-A_{m-1}
                   \le\Delta_k+(h/\tau)\Delta_{k-1}.            \tag{103}
\]
其中 \(H(v)=h_{\rm thermal}(v)-S_s\)。最后一步把第一项按离散凸性用左侧两点插值上控。第二项用右侧整段斜率反向延伸，即
\(H((k+1)\tau-h)\ge A_{k+1}+(h/\tau)(A_{k+1}-A_{k+2})\)。
所以真正的修正至多 \((h/\tau)(\Delta_{k-1}-\Delta_{k+1})\)。反向取 \(i=m-k-1\) 代 \(k\)，有 \(i+2\le m-1,\ i-1\ge k-1\)。故两项相加给 (102)。这一步不要求 \(B\) 单独由一张原片生成，也没把它当作转移算子的新边界场。

## 2　可逐步相乘的真实更新比例

在 \(B\) 上照 [PREDICT §1](PREDICT.md) 抽一条边和观测 \(A\)。取同一 \(F,\ b,\ M,\ W\)，并令
\[
      u_k(A,Y)=E[F\mid A,Y]-E[F\mid A].
\]
此函数只用一个目标原片。任取保持给定 \(A,Z\) 的联合律的更新 \(P_k\)，包括只在 \(((k-1)\tau,(k+1)\tau)\) 内的一种或几种原 Wilson 条件更新。于是
\[
 \begin{split}
   \chi_k &=
      \frac{E|u_k(A,Y_1)-u_k(A,Y_2)|^2}
                 {2E|u_k(A,Y)|^2}\in[0,1],\\
   t_k&=1-\sqrt{1-\chi_k},\qquad Q_k^B\ge t_k J_k^B.             \tag{104}
 \end{split}
\]
两次独立更新均从同一真实状态出发，\(Y_i\) 为各自的末片。分母零时取 \(\chi_k=t_k=1\)。证明是 (95)–(99)，只换 \(C,D\) 为 \(Y,Z\)，因为锚端信息的径向或高斯积分不限制目标是什么。可用 (97)、(100) 的相对证书或任意较小的 \(t_k\)。若直接有 \(Q_k^B/J_k^B\) 下端，则 \(t_k\) 可增大到不超过一的任意此种下端。设置为零即完全跳过该处。

尤其可只重抽固定的原物理段。设 \(L=X_{k-1},\,Z=X_{k+1}\)，给定段外重抽中片的条件分布是
\[
          d\nu_{L,Z}(y)=
           K_\tau(L,y)K_\tau(y,Z)\,dy/K_{2\tau}(L,Z).
\]
这正是真实开桥，含原磁权及 Gauss。此时
\[
   \chi_k=
     \frac{E\operatorname{Var}_{\nu_{L,Z}}(u_k(A,\cdot))}
          {E|u_k(A,Y)|^2}.
\]
同一段内任意保持端点和段外的真条件更新所得 \(\chi_k\) 均不大于这一项，因完全条件重抽是正交投影。可以把 \(P_k\) 换为独立生成的原热浴路径，以后验核 \(K_Y\) 给 (100) 的分母和预测误差证书。\(P_k\) **不钉住 \(Y\)**，\(K_Y\) **钉住 \(Y\)**。二者的作用不同。

固定 \(0<\rho<1,\ 0\le\lambda<1,\ 2h/\tau\le\lambda\rho\)。令
\[
    c_1=0,\qquad c_k=\min\{1-\rho,(1-\lambda)\delta\, t_k\},
     \qquad w_0=\prod_{k=2}^{n-1}(1-c_k).
\]
则
\[
      \boxed{\displaystyle
            S_s\le w_0 S_\tau+(1-w_0)e/\delta.}                 \tag{105}
\]
这里零收益步不会收取 \(e\)。证明。置 \(r_k=1-c_k,\ w_k=\prod_{j>k}r_j\)（至 \(n-1\)），
\(\tilde t_k=c_k/((1-\lambda)\delta)\le t_k\)。
由 (102)–(104)，
\[
 \begin{split}
    \mathcal D_k(r_k)
       &=c_k I_k-\Lambda_k\\
       &\le c_k e/\delta
          +(1-\lambda)(2h/\tau)\Delta_{k-1}-\lambda\Delta_k .
 \end{split}
\]
\(k=1\) 直接用 \(-\Lambda_1\le-\lambda\Delta_1\)。逐项代入 (89)，用
\(w_{k-1}\ge\rho w_k\) 及 \(\sum w_k c_k=1-w_0\)，即得 (105)。

### 对指定相共同有效的输入

取 [PRODUCT §3](PRODUCT.md) 的层数和两个极限顺序之一。每个固定 \(0<\rho<1\) 可取 \(\lambda\to0\)，同时有 \(\delta\to1\)。由 (105) 和 [原锥回传](../../2026-12-12/physical-cone83/CONE.md)，
\[
 \boxed{\displaystyle
   \Delta_\xi\ \ge\
    \sup_{H>0}\limsup_n\limsup_R\limsup_N
       \frac1{4n\tau}\sum_{k=2}^{n-1}
                         \min\{H,-\log(1-\chi_k)\}.}             \tag{106}
\]
这是 (94) 的同一截断论证，用 \(\rho=e^{-H/2}\)。例如只须沿无界列对**均匀一个** \(k\) 有平均 \(\chi_k\ge c>0\)，便有共同下端 \(c/(4\tau)\)，因截到 \(H=1\) 后仍不小于 \(\chi_k\)。式 (106) 已不要求全体可测函数的块谱隙。对每个距离只用真实一条锚边的特定响应，并且每次物理段积分的厚度固定。另一选择是直接按 \(Q_k^B/J_k^B\) 作乘积，其截断公式恢复 (94) 的系数。

## 3　对任何近似算子的安全使用

给定 \(A,Y\) 更新时，可以把真实场其余部分视为一整条开臂，唯一的额外密度是锚端的观测权。设 \(z(A,Y)\) 是预测，\(|z|\le2b,\ |\phi(A)|\le b\)，
\[
       E_z=\|K_Y F-\phi-z\|^2,\quad H_z=\|z\|^2,\qquad
       L_{P,z}=\tfrac12 E|z(A,Y_1)-z(A,Y_2)|^2.
\]
(100) 给 \(\chi_k\ge(\sqrt{L_{P,z}}-\sqrt{E_z})_+^2/
(\sqrt{H_z}+\sqrt{E_z})^2\)。这里三个量可以在一只真圆上用有界读数，除 \(E_z\) 用 (42) 的两路条件更新，另外两个量均不需要打开对 \(A,Y\) 的后验。若 \(L_{P,z}\ge c H_z,\ E_z\le c H_z/4\)，则 \(\chi_k\ge c/9\)，\(0<c\le1\)。这组充分输入允许 \(H_z\) 自身很小。小量相对认证的困难依然存在。

还可用**线性**的有号不等式。给任意 \(0\le x\le1,\ \eta>0\)，
\[
      L_{P,u_k}-x\|u_k\|^2
       \ge (1-\eta)L_{P,z}-x(1+\eta)H_z
                   -[\eta^{-1}+x(1+\eta^{-1})]E_z .             \tag{107}
\]
左边 \(L_{P,u_k}\) 指 (104) 分子的二分之一。确实 \(P\) 的耗散半范数消去只依赖 \(A\) 的共同平移，所以将 \(u_k\) 换为 \(E[F\mid A,Y]-\phi\) 只使左边减少。再用两次平方的 Young 不等式与 Jensen 即得。右边为非负时就能用 \(\chi_k\ge x\)。因此判别某个固定收益不需要直接评价小分母，三个非独立的带符号读数亦可配合共同随机数。每一平方内部须遵守独立起点分支的规则。

本页没有在指定原格上证得正的平均 \(\chi_k\)。它把所欠估计移到**未改接的两单位原热臂**内，相关误差在 (105) 中作为乘积剩余比例出现。在噪声报告上只重抽末边而取得的变化，不能当成原 \(Y\) 上的这笔耗散。

