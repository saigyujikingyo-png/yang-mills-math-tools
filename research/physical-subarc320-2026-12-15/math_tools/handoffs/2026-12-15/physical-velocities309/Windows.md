# 最大短窗、两个精确横零和硬窗撤权

采用 [首页](Velocity.md) 的同史输入与限序。[S8–9](../physical-axialband307/Seams.md) 的常数 \(\sigma,\epsilon,r_0>0\) 固定。以 \(\mu,k,l,p_x\) 为峰上换轴谱记号，\(P=2\pi k/T\)，\(A=1+\epsilon\le2\)，\(d=1/A\)。\(H\) 同时作为硬窗半宽上端与 \(|P|\) 的截断值。下文 \(C,c\) 可依赖这一套固定输入。

## 1　可给出的硬窗

取充分大常数 \(H_0\)，\(H_0\le H\le T\)，令
\[
 I(z,h)=[z-h,z+h],\qquad
 \mathcal B_r=\{\mu\in I(z,h),\ l=0,\ k\equiv r\ (Q)\}.
\]
以下三个场合都能选 \(z\) 及 \(H/2\le h\le H\)，同一对端点对全部 \(1\le Q\le T/H\) 和全部余类同时成立。第三个场合是原峰未倾斜概率。

1. [S22–27](../physical-axialband307/Windows.md) 的 T1 好点，\(x=1-\delta,\ \delta\in[\eta_n,2\eta_n]\)，\(R=\eta_nT,\ W=\sqrt{T\log T}\)。令 \(H\le c_m R\)，\(Tv\) 在 \(J_n\) 中间一半。能取 \(|z-Tv|\le C_m W+H/8\)，整个硬窗在 \(J_n\)。也可先固定充分小的 \(\eta\) 再升层。
2. [S28–30](../physical-axialband307/Windows.md) 的预定 \(C_m W\le R\le c_m T,\ H\le c'_mR,\ x=1-s_1/T,\ R\le s_1\le2R\)。窗可在 \([-D_m T,-B_nL-c_mR]\) 内。
3. 在 \(x=1\) 用 [S7](../physical-axialband307/Project.md)。任意固定 \(0<\alpha<1/6\)，
\[
        H_0\le H\le T^{1-\alpha}/\log T,\qquad
        I(z,h)\subset[-D_m T,-B_nL+C_m T^{1-\alpha}].
                                                                    \tag{V16}
\]
这里上端可能在 \(-B_nL\) 右边。没有把 S7 加强成深于 \(-B_nL\) 的多项式质量。

取 \(m_z=p_x\{\mu\in I(z,H/8),\,l=0\}\)。可使 \(m_z\ge T^{-4}\)，前两种可取 \(m_z\ge T^{-3}\)。给定任意足够小的 \(\lambda>0\)，可使
\[
 \begin{split}
       c m_z/Q\le p_x(\mathcal B_r)&\le C m_z/Q,\\
   p_x\{\mathcal B_r,\ |k|\ge c T H\}&\ge c m_z e^{-\lambda H}/Q. \tag{V17}
 \end{split}
\]
常数和 \(H_0\) 可依赖 \(\lambda\)。这里去掉了 S23 所需的 \(H\gtrsim\log T\) 下截。宽度有固定下端，不能直接据此约束趋零的能窗。还可取 \(h=H\) 使用 V17。

取 \(0<\gamma\le\gamma_0\) 足够小，\(\Gamma=\gamma H\) 充分大。令
\[
       M_x=E_{p_x}[\cosh(\gamma P_H)\mid\mathcal B_r].
\]
在这些硬窗上有 [V2](Strip.md) 的一致版
\[
                 \log M_x\ge c R_0(\Lambda),\qquad
 \Lambda=\gamma H e^{-\pi/(2A\gamma)},                            \tag{V18}
\]
其中 \(R_0\) 指 V2 的分段函数，避免同工作距离 \(R\) 混淆。在 \(\Lambda\to0\) 的列上，可先给定 \(\gamma\) 列，再选 \(h\)，使同一硬窗的全部余类有
\[
 D=1/A-(2\gamma/\pi)\log(\gamma H),\qquad
        \liminf (D/\gamma)^2\log M_x\ge\pi^2/2 .                  \tag{V19}
\]
V17 仍成立。若一批 \(\gamma\to0\) 的最大值也趋零，端点可按最大值选。V18 无需端点随 \(\gamma\) 改变。

在前两种场合撤回 \(x=1\) 时，逐项有
\[
                M_1-1\ge e^{-2(1-x)H}(M_x-1).                   \tag{V20}
\]
因此 \((1-x)H=o(1)\) 时 V19 原常数不变。例如 T1 慢列可取 \(H=\eta_n^{-1/2}\)，有 \(H\to\infty\)，所有 \(Q\le T/H\) 都可取，选 \(\gamma=\pi/(2A\log H)\) 得
\[
         \liminf (\log\log H)^2\log M_1\ge\pi^4/8.                \tag{V21}
\]
该例的带在 \(J_n\)，比 \(-B_nL\) 深至少 \(c_mR\)。另可用 V16 在原峰直接得到同一常数，无须控制 \((1-x)H\)。若要求未条件化的原热读数，V18–21 都要乘回真实带质量。

## 2　最大短窗的选择

在前两种场合选取 \(p_x\{l=0,\ \mu\in I(z,H/8)\}\) 的最大值，或上确界的一半以上。由 R5 有 \(p_x(l=0)\ge c/T\)。T1 在 \(Tv\pm C_mW\) 外的质量至多 \(T^{-6}\)。第二种由 [S28 证明](../physical-axialband307/Windows.md) 在 \(B_nL+\gamma_m R/2\le-\mu\le D_mT\) 外至多 \(2T^{-8}\)。两者各自用 \(O(T)\) 只短窗覆盖，最大值至少 \(c_m T^{-2}\)。所选短窗必碰目标段，给出所述位置。S8 的固定筛选核心包含所用整段及一小段固定比例的外扩，适当选小 \(c_m,c_m'\)。T1 中 \(Tv\) 的偏移项若要仅为 \(C_mW\)，可把最大窗中心投回 \(Tv\pm C_mW\)，再将内窗半宽改为 \(H/4\)，当 \(H\gg W\) 时也可直接用 \(z=Tv\)。

第三种令 \(I_0\) 为 S7 的原段，\(J=H+C_*\log T\)，\(C_*\) 充分大，按下节选取。对
\[
          e^{-\operatorname{dist}(z,I_0)/J}
                    p_1\{l=0,\ \mu\in I(z,H/8)\}
\]
取上确界一半以上。S7 与 \(O(T)\) 个中心在 \(I_0\) 的小窗覆盖给上确界至少 \(c T^{-2-2\alpha}\)，故 \(m_z\ge T^{-4}\)，中心距 \(I_0\) 至多 \(4J\log T\)。这给 V16。三种情形都满足
\[
    p_x\{l=0,\ \mu\in I(y,H/8)\}\le C m_z
                              \qquad (|y-z|\le 20J).             \tag{V22}
\]
确实第三种由惩罚因子的对数 Lipschitz 常数 \(1/J\) 得到。

## 3　逐余类支付硬窗外泄漏

写 \(F_T\) 为 S8 的筛选，定义 \(\mu\) 边缘测度
\[
   d\rho={\bf1}_{l=0} F_T(\mu/T)\,dp_x,\qquad
   d\rho_r=Q{\bf1}_{k\equiv r\ (Q)}\,d\rho .
\]
上式第二个等式按在原联合律中读标记后再取边缘理解。对 Fourier 支撑在 \([-r_0,r_0]\) 的任意测试 \(\psi\)，S9 给
\[
      \left|\int\psi\,d(\rho_r-\rho)\right|
                       \le CQe^{-\sigma T}\|\widehat\psi\|_1.     \tag{V23}
\]
各余类都用到同一 S8，因 \(Q\le T/H\)。所用核取固定小 \(0<\omega<r_0/32\)，定义
\[
  L_w(u)=\operatorname{sinc}^{2N_w}(\omega u/N_w),\qquad
       N_w=\lfloor\omega w/100\rfloor,\qquad
  K_{w,J}(u)=L_w(u)L_J(u)/\int L_w L_J .
\]
从现在起 \(H_0\) 使所有 \(N_w\) 充分大，\(w\le H/16\)。Fourier 支撑在 \([-4\omega,4\omega]\)，归一前积分在 \(|u|\le1\) 有共同正下端。由 \(|\operatorname{sinc} t|\le\min(1,|t|^{-1})\)，对 \(v\ge w\)
\[
        \int_{|u|\ge v}K_{w,J}(u)\,du
           \le C e^{-\kappa w}(1+v/w)^{-4}                       \tag{V24}
\]
且 \(v\ge J\) 时可把右端中的 \(w\) 换成 \(J\)。后一核供离开 V22 的远段使用。

对每个 \(|y-z|\le 8J\) 取
\[
        \psi=K_{H/16,J}*{\bf1}_{I(y,H/4)} .
\]
它在 \(I(y,H/8)\) 上至少 \(1/2\)，且 Fourier 一范为 \(O(H)\)。按宽 \(H/4\) 的格求和，用 V22、V24 得 \(\int\psi\,d\rho\le C m_z+C e^{-\kappa J}\)。确实离开 \(I(z,20J)\) 时卷积所用距离至少为 \(J\)，其内尾部按距离的四次幂求和。取 \(C_*\) 使 \(T e^{-\kappa J}\le T^{-8}e^{-\kappa H}\)。于是 V23 给
\[
             \rho_r(I(y,H/8))\le C m_z\qquad(|y-z|\le8J).        \tag{V25}
\]
所有这些窗都只用真实标记的 Fourier 反演，不需每只窗的端点同时避谱。

为证 V17、V18，先取 \(w=H/16\)，任取 \(H/2\le h\le H\)。置
\[
       g_\pm=K_{w,J}*{\bf1}_{I(z,h\pm w)},\quad
       m_-=\int g_-\,d\rho,\qquad d\nu=g_-\,d\rho/m_- ,
\]
其中 \(\nu\) 保留 \(k\)。因 \(g_-\) 在 \(I(z,H/8)\) 上至少 \(1-e^{-\kappa' w}\)，且 \(F_T\ge1-e^{-\kappa' T}\) 在核心上，故 \(m_-\ge m_z/2\)。V22 给 \(m_-\le C m_z\)。由 S9，\(\nu\) 满足 V1，常数仅需缩小一次，因 \(m_z^{-1}\) 和 Fourier 一范至多多项式。对 \(\rho_r\) 以 V25 重复 V24 的壳层求和，得到
\[
        \int_{I(z,h)^c}g_-\,d\rho_r
                    \le C m_z e^{-\kappa' w}.                    \tag{V26}
\]
远段只需 \(\rho_r(\mathbb R)\le Q\le T\) 和 \(e^{-\kappa J}\)。上式是去掉 \(H\gtrsim\log T\) 的关键，粗用全概率一会多付 \(Q/m_z\)。

V17 第一行由 V25、V26、\(Q\nu(k\equiv r)=1+O(Qe^{-cT})\) 和核心上的 \(F_T\) 得到。第二行用 [S16](../physical-axialband307/Angular.md) 于 \(\nu\)，取 \(\lambda<\kappa'/32\)，必要时缩小门槛常数。V18 使用 V2，先乘以 \(m_- Q\nu(k\equiv r)\)，对 \(\cosh(\gamma P_H)-1\) 而言，带外至多付 \(C m_z e^{-\kappa'w+\Gamma}\)。取 \(\gamma_0<\kappa'/32\)，该误差为 \(o(m_z R_0(\Lambda))\)，因为 \(R_0(\Lambda)\gtrsim\gamma^2\gtrsim H^{-2}\)。在带内去掉 \(g_-,F_T\) 两个不超过一的因子只增大读数。除以 \(Qp_x(\mathcal B_r)\le C m_z\) 即得 V18，可用 \(\log(1+c(e^u-1))\ge cu\) 于 \(0<c\le1,\ u\ge0\)。

## 4　保留锐常数

若 \(\Lambda\to0\)，则 \(\gamma\to0,\ H\to\infty\)。用
\[
         w=H\sqrt{\gamma+1/H}\le H/16
\]
重做最后一段。此时 \(w/H\to0,\ \Gamma+\log H=o(w)\)。在 \(h\in[H/2,H]\) 平均，选一对端点使两端各 \(3w\) 的邻域合计 \(\rho\) 质量至多 \(C(w/H)m_z\)，由 V22 即得。对 \(g_\pm\) 用 V24 及 V22 得
\[
        \int (g_+-g_-)\,d\rho=o(m_z).
\]
因为两端外距离至少 \(w\) 的部分已付 \(O(m_z e^{-\kappa'w})\)。在带内 \(g_+\ge1-e^{-\kappa' w}\)，带外 \(g_-\) 用 V26。故 V23 给
\[
           Q p_x(\mathcal B_r)=(1+o(1))m_-
                       \quad\text{逐余类一致}.                   \tag{V27}
\]
误差乘回 V8 类型的非负读数时，V26 的带外费用是 \(o(m_z H^{-2})\)。于是从 V3 得 V19。硬窗 V17 可在这同一对端点上另用 \(w=H/16\) 的核证明。端点允许小幅扰动，先在好端点平均时把 \(3w\) 换成 \(4w\)，即可留出 \(o(w)\) 的内外余量。

## 5　原概率和整数计重

第一种场合由 [S25–26](../physical-axialband307/Windows.md) 原撤权法，给 V17 的大整数事件至少
\[
          e^{-C_m(R^2/T+H)},\qquad X^{1+B_n} e^{c_mR}
\]
的原概率和计重。多出的中心偏移 \(H/8\) 并入 \(H\) 项，先缩小 \(H/R\) 的允许上端。第二种给 S28 的 \(e^{-C_mR}\) 和同一计重下端。两种情形都照原式选至少 \(c_m R/(H+W)\) 个不交带。第二种在 S30 的中点证明中只需把两个相交带的小窗放入长度 \(4H\) 的区间。第三种用 V17、V16、\(Z(T,1)\asymp_m X\)，下端分别为
\[
       cT^{-4}e^{-\lambda H}/Q,\qquad
                 X^{1+B_n}\exp(-C_m T^{1-\alpha}).
\]
这里不将三组选出的根相加。V20 来自同一带内撤权因子 \(e^{(1-x)\mu}\) 的最小与最大之比，适用于每个余类。V21 由 V6 得出。后一结论控制截断动量偏置，不给在 \(P\asymp T\) 上的固定线性率矛盾。
