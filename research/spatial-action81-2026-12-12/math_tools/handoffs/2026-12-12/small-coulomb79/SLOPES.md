# 一般根系的跨根权和壁上的平滑

沿用 [CONE](CONE.md) 的单连通 \(G,z,J,\Phi_0^+,\Phi_1^+,Q\) 及闭室坐标 \(x\)。取一轴 \(i\)，\(m=L_i,\ M=V/m,\ c_i=\sqrt V/(m\sqrt{C_{\rm ad}})\)，\(V=\prod_i L_i\)。\(h=\beta^{-1/2}\to0\)，三个空间周期为 \(4\le L_i\le L=h^{-o(1)}\) 的整数，\(\kappa=(h^2/V)^{1/3}\)。\(P\) 表 \(L\) 和 \(1+|\log h|\) 的正多项式上端，逐式可变。

## 1　单角斜率和两端

令 \(E_{\mathfrak g}\) 和 \(E_{\mathfrak k}\) 为对应李代数在同一原度量下的慢真空，见 [ORBITS (R2)](../small-bridge79/ORBITS.md)。取
\[
    r_0=h^{7/15},\quad h_0=h^{1/15},\quad \eta=h^{2/5},\quad
           \delta=h^{99/100},\quad \sigma=h^{49/50}.
\]
固定一个光滑非降截断 \(\gamma\)，\([0,1]\) 上为零，\([2,\infty)\) 上为一。对 \(0<u<2\pi\) 置
\[
 \begin{split}
 p(u)&=\frac{\kappa}{Q}
       \{E_{\mathfrak g}-E_{\mathfrak k}\gamma(d(u)/h_0)\}
                         +h^{7/10}+\frac{h^{47/50}}{2\sin(u/2)},\\
 w(u)&=\gamma(d(u)/r_0)\sqrt{2(\Phi_i(u)-p(u))}
                         \quad(d(u)> r_0),\\
 w(u)&=0\quad(d(u)\le r_0),\qquad
                \ell(u)=\int_0^u w(t)\,dt .
 \end{split}                                                       \tag{A7}
\]
将 \(w\) 在两端延为零，\(p\) 仅用于 \(d(u)>0\)。由 [第 78 轮 WEIGHT (W2)–(W3)](../small-coulomb78/WEIGHT.md) 和 [SCALE (P8)–(P9)](../small-coulomb78/SCALE.md)，这些一维估计与根系无关，
\[
   |p|=o(\Phi_i)\quad(d\ge r_0/4),\qquad
    |\ell^{(j)}(u)|\le P d(u)^{3/2-j}\quad(1\le j\le5).
\]
确实 \(\Phi_i(u)\ge c d(u)/m\)，\(h^{47/50}/r_0^2=h^{1/150}\)，且在较大的开启尺度上 \(\kappa/h_0\le h^{3/5}\)。
记
\[
 \begin{split}
 r(g)&=2c_i\sum_{\alpha\in\Phi_1^+}\ell(\alpha(x)),\qquad
 R_{\rm all}(g)=2c_i\sum_{\alpha\in\Phi^+}\ell(\alpha(x)),\\
 A_{i,J}&=c_i Q\ell(2\pi),\qquad
 S_{i,J}=c_iQ\int_0^{2\pi}\sqrt{2\Phi_i(u)}\,du,\qquad
 T_i^*=c_i\int_0^{2\pi}\frac{du}{\sqrt{2\Phi_i(u)}} .
 \end{split}                                                       \tag{A8}
\]
由同一端点积分有
\[
 A_{i,J}=S_{i,J}-\kappa(E_{\mathfrak g}-E_{\mathfrak k})T_i^*
                                +O(P h^{7/10}).                     \tag{A9}
\]
这里保留 \(Q\) 份一次项后，\(T_i^*\) 的前因子正好没有 \(Q\)。沿 \(X=tJ\) 的原弧元为 \(c_i\sqrt Q\,dt\)，势是 \(Q\Phi_i(t)\)。端点主损失 \(r_0^{3/2}\) 和关掉半单地板的费用 \(\kappa\sqrt{h_0}\) 都在 \(h^{7/10}\) 以内。奇异项的费用为 \(P h^{47/50}r_0^{-1/2}=P h^{53/75}\)。其余二次项见 [WEIGHT (W7)](../small-coulomb78/WEIGHT.md)。

有精确的移位式
\[
       2r(g)=R_{\rm all}(g)-R_{\rm all}(z^{-1}g)+A_{i,J}.
                                                                    \tag{A10}
\]
因为在 \(x-2\pi J\) 上，内部根值不变，跨根值由 \(u\) 改为 \(u-2\pi\)。全部根值绝对值都至多 \(2\pi\)，所以只需用普通 Weyl 群把 \(x-2\pi J\) 移到闭正腔，就已回到闭室。正根绝对值多重集经该操作不变。再用
\(\ell(2\pi-u)=\ell(2\pi)-\ell(u)\) 即得 (A10)。两侧的全根权都用当前 \(J\) 选定的单角函数。

尤其 \(0\le r\le A_{i,J},\ r(1)=0,\ r(z)=A_{i,J}\)。对另一中心 \(z'=\exp(2\pi J')\)，由根平方恒等式
\[
  r(z')=2c_i\ell(2\pi)\#\{\alpha:\alpha(J)=\alpha(J')=1\}
       =c_i\ell(2\pi) C_{\rm ad}\langle J,J'\rangle .               \tag{A11}
\]
若 \(J'=0\) 亦成立。在 \(\rho\le r_0/2\) 的每点附近，\(r\) 局部常值。这涵盖所有中间中心，不要求它们的值等于某个端点。

## 2　梯度与重根

置
\[
 U_i(g)=2\sum_{\alpha\in\Phi^+}\Phi_i(\alpha(x)),\qquad
 U_\times(g)=2\sum_{\alpha\in\Phi_1^+}\Phi_i(\alpha(x)).
\]
全局 Lipschitz 函数 \(r\) 在正则点的右平凡化梯度共轭于
\[
          2c_i\sum_{\alpha\in\Phi_1^+}w(\alpha(x))\,\alpha^\sharp .
\]
这由沿共轭轨道的导数为零，另在 Cartan 方向直接求导得到。因
\(\sum_{\alpha\in\Phi_1^+}\alpha\otimes\alpha\preceq C_{\rm ad}I/2\)
及 \(m c_i^2 C_{\rm ad}/M=1\)，有
\[
 \frac m{2M}\|\nabla r\|^2
   \le\sum_{\alpha\in\Phi_1^+}w(\alpha(x))^2
   \le U_\times+P h^{2/3},\qquad
                        U_i-U_\times\ge cD/m .                      \tag{A12}
\]
由 (A1) 或直接逐项比较，局部 Lipschitz 常数至多 \(P\sqrt\rho\)。

在 \(\rho>0,\ D\le\rho/4\) 上，尽管可能有多个内部重根，仍有
\[
           r\text{ 在该点附近光滑},\qquad
                       \|\nabla^2 r\|\le P/\sqrt\rho .             \tag{A13}
\]
给出不取内部谱隙倒数的验证。按 (A5) 先把 \(g\) 共轭成 \(C_t e^B\)，\(C_t=e^{tJ},\, B\in\mathfrak t\cap\mathfrak k\)。在 \(\mathfrak m_\mathbb C\) 取 \(\operatorname{ad}J\) 特征值为 \(\mathrm i\) 的空间 \(\mathfrak m_+\)。对邻近的 \(t,B\)，允许 \(B\) 在整个 \(\mathfrak k\) 内变动，考察
\[
         R(t,B)=2c_i\operatorname{Tr}_{\mathfrak m_+}
                    \ell(t I-\mathrm i\operatorname{ad}B).
                                                                    \tag{A14}
\]
\(B\) 可经 \(H\) 共轭到半单闭正腔。此操作在 \(\mathfrak m_+\) 上酉等距，故 (A14) 的本征值表为 \(t+\alpha(B)\)，\(\alpha\in\Phi_1^+\)。在所取邻域内，该表全部在 \((0,2\pi)\)，由 (A4) 可使各值到端点的距离介于 \(c\rho,C\rho\) 之间，并对它们的实凸包保持同一比较。后者因为这批数的总跨度至多 \(2D\) 加任意小量。内部简单根在选定正腔中非负，故 \(tJ+B\) 已在全群闭室，(A14) 给出 \(r(C_te^B)\)。矩阵迹的前两阶导数范数至多 \(P\sqrt\rho,P/\sqrt\rho\)。可先对多项式求导，再用标量差商，重节点处取连续极限，详见 [第 78 轮 WEIGHT (W6) 后](../small-coulomb78/WEIGHT.md)。同理得任意固定阶光滑性。

局部映射
\[
       (v,t,B)\longmapsto e^v C_t e^B e^{-v},
                 \qquad v\in\mathfrak m,\quad B\in\mathfrak k
\]
在 \(v=0\) 的三个右平凡化微分块为
\(I-\operatorname{Ad}_g\) 限于 \(\mathfrak m\)、\(J\) 和
\(\operatorname{dexp}_B=\int_0^1 e^{s\operatorname{ad}B}ds\) 限于 \(\mathfrak k\)。它们的像正交。第一块逆范数至多 \(C/\rho\) 由 (A4)，第三块逆及其关于 \(B\) 的一阶导数范数有固定上端，因为内部角实值皆不超过 \(\pi/4\) 且 \(B\) 落在固定紧集。因此这是局部坐标。在 \(v=0\) 处右平凡化梯度为
\[
 \frac{\partial_t R}{|J|^2}J+
         (\operatorname{dexp}_B^{-1})^*\nabla_B R\in\mathfrak h .
\]
在 \(v\ne0\) 处只需对同一公式作 \(\operatorname{Ad}_{e^v}\) 变换。故沿单位群速度微分，只在外共轭速度上付 \(C/\rho\)，乘的是已经有 \(P\sqrt\rho\) 上端的向量。另两参数速度有固定上端，由 (A14) 的二阶界得到 (A13)。平凡化与黎曼二阶导的差至多固定常数乘梯度。特别 (A12) 在本域按连续性成立。真正的跨壁均由 (A4) 排除在该域以外。

## 3　保留内域的平滑

存在光滑类函数 \(a\) 满足
\[
 \begin{split}
    &0\le a\le A_{i,J},\qquad
       a=r\quad\text{当 }D\le\rho/20\text{ 或 }\rho\le r_0/2,\\
    &\|\nabla a\|\le P\sqrt\rho,\qquad
      \|\nabla^2 a\|\le P h^{-1/100}/\sqrt{\max(\rho,r_0)},\\
    &\frac m{2M}\|\nabla a\|^2
          \le U_i(g)-cD/m+P h^{2/3}.
 \end{split}                                                       \tag{A15}
\]
使用 [第 78 轮 WALL (W8)–(W9)](../small-coulomb78/WALL.md) 的同一群上平均，把半径函数改记为
\(R_0(g)=\|\operatorname{Ad}_g-I\|_{\rm HS}\)。
由伴随角表，\(R_0\asymp\rho\)，其前两阶导数界是 \(C,C/\rho\)。记
\(\mathcal J_u r(g)=\int r(e^{uR_0(g)v}g)\nu(v)\,dv\)，\(\nu\) 为支于单位开球的光滑伴随不变概率密度。对 \(\rho>0\) 取
\(B_0=\mathcal J_{u_*}\xi(D/\rho)\)，其中 \(u_*>0\) 是小常数，\(\xi\) 在 \([0,1/12]\) 为零，\([1/8,\infty)\) 为一，在中间作光滑过渡。由 (A1) 得 \(B_0=0\) 在 \(D\le\rho/20\) 上，\(B_0=1\) 在 \(D\ge\rho/6\) 上。取
\[
      a=(1-B_0)r+B_0\mathcal J_b r,\qquad b=h^{1/100}.
\]
在中心按 \(a=r\) 延拓。在 \(\rho\le r_0/2\) 的邻域，所有积分中 \(r\) 都局部为同一常数。其余地方用 (A13) 及核微分的总变差界 \(C/(u\rho)^j,\ j=1,2\)，得到 (A15) 的前两行。对最后一行，在 \(D\ge\rho/20\) 的过渡或平滑段，原核位置偏移至多 \(Cb\rho\)，微分范数至多 \(1+Cb\)。按 (A12) 和 Jensen，卷积梯度平方的新增费用至多 \(P b\rho\)。额外项 \((\mathcal J_b r-r)\nabla B_0\) 的模至多 \(P b\sqrt\rho\)，平方展开的新增费用同阶。这里正则元素在 Haar 下满测，例如 \(\operatorname{Ad}_g-I\) 的秩小于一般值定义真解析零集，亦可由有限根壁的共轭参数计维。因 \(Pb=o(1)\)，误差由 \(c D/m\) 的一部分吸收，得 (A15)。
