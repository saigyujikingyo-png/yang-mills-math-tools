# 小噪声的逐点后验不等式与任意时间的方向传播

取与 [CURVATURE (23)–(24)](../grid-innovation/CURVATURE.md) 相同的整张四维原格。所有原边同时独立加群热噪声，生成元为 \(\Delta/2\)。下文只用紧连通矩阵群的双不变度量、忠实酉表示及原 Wilson 作用。写 \(p_t\) 为原律加噪后的密度，\(\phi_t=\log p_t\)，\(P_t\) 为热半群。对 \(0\le s\le t\) 令
\[
     K_{s,t}f=p_t^{-1}P_{t-s}(p_s f),\qquad
     m_t=K_{0,t}F .
\]
这是同一加噪路径上给定 \(Y_t\) 的 \(Y_s\) 条件期望，\(Y_0=q\)。对任意函数 \(f\)，\(K_{u,t}K_{s,u}f=K_{s,t}f\)。

## 1　固定方向的原力与角导

在各边以固定左旋生成元的正交基 \(X_i\) 平凡化，\(X_v=\sum v_iX_i,\ D f=(X_i f)_i\)。各 \(X_i\) 生成等距变换，故与 \(\Delta\) 对易，并满足
\(X_i\langle\nabla f,\nabla g\rangle
=\langle\nabla X_i f,\nabla g\rangle+\langle\nabla f,\nabla X_i g\rangle\)。
令
\[
     \mathscr A_t=\partial_t-\Delta/2-\nabla\phi_t\cdot\nabla,\qquad
     (M_t)_{ji}=X_j X_i\phi_t .
\]
有逐点等式
\[
 \begin{split}
     \mathscr A_t m_t=0,\quad \mathscr A_t D\phi_t&=0,\qquad
     \mathscr A_t Dm_t=M_t^* Dm_t,\\
     \mathscr A_t M_t&=M_t^* M_t,\qquad
     \tfrac12(M_t+M_t^*)=\operatorname{Hess}\phi_t .                 \tag{37}
 \end{split}
\]
所有矩阵按实坐标写。首式由商法则，第二式由
\(\partial_t\phi_t=\Delta\phi_t/2+|\nabla\phi_t|^2/2\)。对每个标量方程再用 \(X_i\) 即得两个矩阵式。双不变度量下固定左旋场的自身协变导数为零，所以对称部分是真 Hessian。积分后特别有
\[
   M_t=K_{0,t} M_0+\int_0^t K_{s,t}(M_s^*M_s)\,ds
         =K_{0,t}M_0+\operatorname{Cov}(D\phi_0\mid Y_t).           \tag{38}
\]
第二个等号也可直接由 \(X_i\) 与 \(P_t\) 对易，对 \(\log p_t\) 微分得到。这里的矩阵积是所有方向的平方和，保留了角导不对易带来的反对称部分。

## 2　小噪声的后验常数

在原作用上有 \(\|M_0\|_{\mathrm{op}}\le24\beta\)。每个面的两次固定旋转导数，是在四个酉因子的有序积中插入两个 Lie 代数元。若两个插入在同一边，仍按导数顺序放置。归一迹的绝对值由 Hilbert–Schmidt Cauchy 上控为两个元的范数乘积，反向边同理。因此对两向量 \(u,v\)，除 \(\beta\) 后的总上端是
\[
      \sum_p\left(\sum_{e\subset p}|u_e|\right)
             \left(\sum_{e\subset p}|v_e|\right)\le24|u||v|.
\]
每边恰有六个邻面，每面四边。

令 \(m(t)=\sup_y\|M_t(y)\|_{\mathrm{op}}\)。由 (38) 和正的条件期望，
\(m(t)\le 24\beta+\int_0^t m(s)^2 ds\)，故
\[
               m(t)\le\frac{24\beta}{1-24\beta t}
                      \qquad (0\le t<1/(24\beta)).                \tag{39}
\]
无需对体积取导或估计最小热核密度。由 (37) 的 \(Dm_t\) 方程作迭代积分，利用 \(K\) 的复合律，
\[
     |D K_{0,t}F|\le e^{\int_0^t m(s)ds} K_{0,t}|DF|
                    \le\frac{K_{0,t}|DF|}{1-24\beta t}.            \tag{40}
\]
首个上界可取任意时间，最后一步用 (39)。

对每个观测点 \(y\)，真后验 \(P_y\) 满足
\[
 \begin{split}
    \operatorname{Var}_{P_y} F&\le
                      \frac{t}{1-24\beta t}E_{P_y}|DF|^2,\\
    \operatorname{Ent}_{P_y}(F^2)&\le
                       \frac{2t}{1-24\beta t}E_{P_y}|DF|^2 .         \tag{41}
 \end{split}
\]
确实对 \(G_s=K_{0,s}G\) 和凸函数 \(\Psi\)，
\[
      K_{0,t}\Psi(G)-\Psi(K_{0,t}G)
             =\tfrac12\int_0^t K_{s,t}\big(\Psi''(G_s)|D G_s|^2\big)\,ds.
\]
这是 \(\mathscr A_s\Psi(G_s)=-\Psi''(G_s)|D G_s|^2/2\) 的积分形式。先取 \(G=F,\ \Psi(x)=x^2\)，代入 (40) 后用 Jensen。再取 \(G=F^2+\delta,\ \Psi(x)=x\log x,\ \delta\downarrow0\)，利用
\((K_{0,s}|F DF|)^2\le K_{0,s}F^2\,K_{0,s}|DF|^2\)。两次都只需
\(\int_0^t(1-24\beta s)^{-2}ds=t/(1-24\beta t)\)。

## 3　同一物理块的早段与必要放大

采用 CURVATURE 的 \(F,\ D_{\rm phys}=C_0-C_b,\ b=\lfloor h/a\rfloor\)，令 \(I=E|Dm_t|^2,\ w=E|m_t|^2\)。由 (39) 和 (24)，任意 \(0<d<1\)，\(\tau=d/(24\beta)\)，有
\[
 \begin{split}
  \int_0^\tau[H_F(s)]_+\,ds&\le-\log(1-d),\\
  I(t)&\le I(0)/(1-24\beta t)\quad(0\le t\le\tau),\\
  w(0)-w(\tau)&\le \frac{-\log(1-d)}{6b^2}D_{\rm phys}.
 \end{split}                                                       \tag{42}
\]
最后一行用了 \(I(0)\le4\beta D_{\rm phys}/b^2\)。若 \(w(0)\ge C_b>0\) 且 \(D_{\rm phys}/C_b\) 一致有上端，首次半衰期必晚于 \(\tau\)。本段对 (27) 的贡献至多 \(-\log(1-d)/(24 b^2)\)。结合 [UNIFORM (22)–(23)](UNIFORM.md)，对任意 \(\alpha<1/3\) 的真实必要放大仍须在 \([\tau,t_*]\) 内出现，只损失常数 \(-\log(1-d)\)。

## 4　任意时间的方向传播

早段以外可把 (40) 的第一步换成一个只按**同一实际加噪路径**平均的矩阵。给定原场 \(q\)，让 \(Y_s\) 独立走各边群热核。令
\[
      J_0=I,\qquad \dot J_s=M_s(Y_s)^* J_s,\qquad
      Q_t(q)=E[J_t^*J_t\mid q].
\]
则
\[
       Dm_t=E[J_t DF(q)\mid Y_t],\qquad
       I(t)\le E_\mu\langle DF,Q_t DF\rangle .                      \tag{43}
\]
把 (37) 的 \(Dm_t\) 方程按 (38) 同样方法从零到 \(t\) 积分，再逐次代入右端。每一项的 \(K_{s,t}\) 正好给真实热路径沿各插入时刻的联合条件期望，矩阵按晚者在左的顺序乘。这是 \(J_t\) 的有序积分级数。对任一固定格和有界时段，系数光滑有界，级数绝对收敛。第二式由条件 Jensen 得出。沿每条路径的方向 \(v_s=J_s v_0\)，
\[
          \frac d{ds}|v_s|^2
                 =2\operatorname{Hess}\phi_s(v_s,v_s).
\]
式 (43) 的 \(Q_t\) 仅依赖真实原律和噪声，所取方向由物理块在原场的梯度指定。若能在这些方向独立上控 \(\int_0^{t_*} E_\mu\langle DF,Q_t DF\rangle dt\) 为 \(C b^2 I(0)/\beta\)，则从 \(w(0)/2=\int_0^{t_*} I\) 和原梯度估计得 \(C_b\le8C D_{\rm phys}\)。尚未在早段和大噪声尾段之间得到这一中间估计。最后一节的路径公式也没有把按终点作条件 Jensen 的损失忽略。
