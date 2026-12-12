# 真实电核的中点与二阶余项

沿用 [FRAME (1086)–(1089)](FRAME.md)。对任一小中点 \(w\in E\)，端点取 \(y=w-\tau v/2,\ y'=w+\tau v/2\)，\(v\in E\)。在 \(dv\) 测度下写电核密度，即未缩放核乘 \(\tau^{\dim E}\)。以
\[
  G(w;v)=\frac{\sqrt{\det g_w}}{(2\pi)^{\dim E/2}}
                          e^{-\langle v,g_w v\rangle/2}
\]
表示首项。记 \(K_w a=([w_e,a_e])_e\)，\(T,H_e\) 分别从顶点表取边起点、边终点值，\(\Delta_U=(D|_U)^* D|_U\)。有
\[
 \begin{split}
    g_w&=I-M(w)+O_L(\|w\|^3),\\
    M(w)&=(K_w|_E)^*(K_w|_E)/12+C_w^*\Delta_U^{-1}C_w,\qquad
    C_w=P_U(T+H_e)^*K_w|_E/2,\\
    M(\widehat q)&=M_0(q)\oplus M_h(q),\qquad
    M_0(q)=\tfrac1{12}\bigoplus_i(-\operatorname{ad}(q_i)^2).
 \end{split}                                                        \tag{1091}
\]
第一行仅用于读系数。第二行由 \(J_w^*J_w=I+K_w^2/12+\cdots\)、\(A_w^*J_w|_E=C_w+O(w^2)\) 及正交投影的 Gram 公式。常边输入下的 \(C_{\widehat q}I_0\) 为零，且 \(g_0(q)=I-M_0(q)+O(|q|^4)\) 为偶函数，因为 \(J_{\widehat q}I_0\) 仍是常边，完全垂直于 \(A_{\widehat q}U\)。这些等式与 [FREEZE (C13)–(C15)](../small-coulomb72/FREEZE.md) 一致。

## 1　额外的偶次电项

在保持 \(w\) 固定时，真实核有系数展开
\[
     G(w;v)\big(1+\tau^2 C_w^{\rm el}(v)+O_w(\tau^4)\big),
                   \qquad C_0^{\rm el}(v)=C^{\rm el}(v).           \tag{1092}
\]
此处 \(C_w^{\rm el}\) 是标量多项式，和 (1091) 中的线性算子 \(C_w\) 用上标区分。\(O_w\) 表固定格、固定小中点下的高阶系数，光滑依赖 \(w\)。剔除纯快和慢 Gaussian 后只会使用 \(C_0^{\rm el}\) 与一次导数的对称性。具体在零点
\[
 \begin{split}
     C^{\rm el}(v)
        &=\tfrac18(\log J_\perp)''_0[v,v]-3V c_z
            +\mathbb E_{b\sim N(0,\Delta_U^{-1})}
                       [j_2(b)-P_4(v,b)],\\
     P_4(v,b)
        &=[t^4]\tfrac12\sum_{e=(s,t')}
              |e^{-t v_e/2}-e^{t b_s}e^{t v_e/2}e^{-t b_{t'}}|^2 .
 \end{split}                                                        \tag{1093}
\]
这里 \(J_\perp(y)=|\det[A_y,J_y|_E]|\)，\(j_2(b)=[t^2]|\det(P_U J_{-tb}|_U)|\)。\(c_z\) 是单边电归一 \(z_\beta/(j_G(2\pi\tau^2)^{d/2})\) 的 \(\tau^2\) 系数，\(j_G=1/\operatorname{vol}G\)。显式地
\[
   c_z=\mathbb E_{X\sim N(0,I_{\mathfrak g})}
      \left[\frac{\operatorname{tr}(\operatorname{ad}X)^2}{24}
          +\frac{\operatorname{ReTr} X^4}{24\,\dim_{\mathbb C}\rho}\right].
\]
实高斯按给定李代数度量选。以上与 [同轮 KERNEL (E4)–(E7)](../small-coulomb73/KERNEL.md) 可独立核对。

证明 (1092) 时在 [ZERO (C4)](../small-coulomb72/ZERO.md) 置规变 \(\phi=\tau b\)。电价除 \(\tau^2\) 后首项为
\(\|J_w v+A_w b\|^2/2\)，其余是偶次项，因为交换两端且 \(b\) 取负保留原弦距。两份切片密度的几何均值和零均值规变 Haar 密度均为 \(\tau\) 的偶函数。Gaussian 积分消去 \(b\) 时 \(J_\perp(w)=\sqrt{\det(A_w^*A_w)\det g_w}\)，故留下恰为 \(G(w;v)\)。高次系数为有限阶多项式的条件 Gaussian 矩，条件均值线性依赖 \(v\)，协方差只依 \(w\)，系数均为 \(w\) 的光滑函数。固定格下读系数的可积性见 [FRAME §3](FRAME.md)。在 \(w=0\)，条件均值为零，直接读出 (1093)，端点密度的二阶系数来自 \(\frac12[\log J_\perp(-\tau v/2)+\log J_\perp(\tau v/2)]\)。

现把 \(w=\widehat q_m+\tau Z\) 代回。在 \(q_m=0\)，除去 \(G(0;v)\) 后的 \(\tau^2\) 系数恰为
\[
    \mathcal E(Z,v)=C^{\rm el}(v)
       +\tfrac12\left(\langle v,M(Z)v\rangle-\operatorname{Tr}M(Z)\right) .
                                                                    \tag{1094}
\]
\(g'_0=0\) 保证这里没有一次电项。对固定小 \(q_m\)，一次项只来自 \(G\) 对中点沿 \(Z\) 的微分。

## 2　哪些电项能影响动能对数

在 \(\psi(z)B(z,z')\psi(z')\,dz\,dz'\) 下，和、差坐标 \(Z,d_z\) 独立且为中心 Gaussian。在每个 \(p\ne0\)，
\[
 \begin{split}
  \operatorname{Cov}(Z)&=a_p I,\qquad a_p=1/[2(e^\omega-1)],\\
  \operatorname{Cov}(d_z)&=(1-t_p)I,\qquad t_p=\tanh(\omega/2).
 \end{split}                                                        \tag{1095}
\]
用正交振子坐标，联合精度是对角 \(e^\omega\)、非对角 \(-1\) 的二阶矩阵，反演即得。另取独立标准 \(\xi\)。设
\[
  \mathcal M_p(\zeta)=\operatorname{Tr}_{E_p} M_h(\zeta;p)
  = C_{\rm Ad}\left[
   \sum_i|\zeta_i|^2\left(\frac{1-\ell_i/\ell}{12}
                           +\frac{\cos^2(p_i/2)}{\ell}\right)
     -\frac{|\sum_i\sin p_i\,\zeta_i|^2}{\ell^2}\right].
                                                                    \tag{1096}
\]
这由 (1091) 在 \(E_p\) 投影求迹即得，亦见 [FREEZE (C15)](../small-coulomb72/FREEZE.md)。令 \(\zeta\) 是慢空间任意向量。则
\[
 \begin{split}
  V\mathbb E\left[((\zeta\cdot\xi)^2-|\zeta|^2)\mathcal E(Z,v)\right]
    &=\sum_{p\ne0} a_p\,\mathcal M_p(\zeta)+R_{\rm el}(\zeta),\\
 R_{\rm el}(\zeta)&=V\mathbb E[((\zeta\cdot\xi)^2-|\zeta|^2) C^{\rm el}(v)],
        \qquad |R_{\rm el}(\zeta)|\le C_{A,G} V|\zeta|^2 .
 \end{split}                                                        \tag{1097}
\]
等式对全部周期。末项上端取比例紧集。确实 \(\xi\) 四阶矩收缩后 (1094) 的度量项只剩 \(V\mathbb E\langle I_0\zeta,M(Z) I_0\zeta\rangle\)。由括号反对称，
\(K_Z I_0\zeta=-K_{\widehat\zeta}Z/\sqrt V,\ C_Z I_0\zeta=-C_{\widehat\zeta}Z/\sqrt V\)。
代入 (1091) 后正是 \(\mathbb E\langle Z,M_h(\zeta) Z\rangle\)。故使用 (1095) 给第一项。这一项来自**非常值的快中点**，全程把中点冻成常边会丢掉它。

估计 \(R_{\rm el}\) 时 (1093) 的常值部分消失。体积项的两根慢插入只需
\[
    |(\log J_\perp)''_0[I_0\zeta,I_0\zeta]|
                    \le C_G|\zeta|^2 V^{-1}(1+\sum_{p\ne0}\ell^{-1})
                    \le C_{A,G}|\zeta|^2 .
\]
在 \([A_y,J_y|_E]\) 取常值输入求导，逐个 Fourier 块的逆范数至多 \(C(1+\ell^{-1/2})\)，零块取 1。每阶导数范数至多 \(C_j(|\zeta|/\sqrt V)^j\)，由一次、二次对数行列式导数即证首界。比例紧集上 \(\sum\ell^{-1}\le C_A V\) 由居中整数动量的三维壳计数。对 \(P_4\)，每边只读 \(v_e,b_s,b_{t'}\)。这些变量的快部分和顶点部分有统一二阶矩上端，因为 \(d_z\) 的协方差至多一且 \(b\) 的逐点协方差为 \(V^{-1}\sum\ell^{-1}\)。乘 \((\zeta\cdot\xi)^2-|\zeta|^2\) 后对标准 \(\xi\) 两次分部积分，每次落在 \(v_e\) 都带 \(1/\sqrt V\)，每根边的费用至多 \(C_{A,G}|\zeta|^2/V\)。共 \(3V\) 根，最后乘外侧 \(V\)，得到 (1097)。
