# 固定小分母近邻的两横 Fourier 绝对和

2026-12-31。条件稿。采用 [#325 Three](../physical-twoarc325/Three.md) 页首的普通 S1 同史、原格正核、完整 Gauss 迹、真平移、整数重数与实际四体积共同减法。斜切使用同奇偶层的两步正核和半面高斯。各有限菜单先取相容有理参数、共同分母与偶步，沿原史加细、扩盒、取共同实表，再升物理层。以下不需要给有限能量极限指定速率。

写 \(a=A(1)\to1/m>0,\ Y/T\asymp1,\ x=1+v/T,\ |v|\le v_0,\ P=xY\)，固定充分大的 \(m\)。沿 [#325 Narrow §3](../physical-twoarc325/Narrow.md) 及 [#325 Quant Q7](../physical-twoarc325/Quant.md) 写
\[
 F(\theta,\omega)=e^{-aP}
   \left[\sum_i e^{x\mu_i(Y)}e(\theta k_i+\omega\cdot\ell_i)-h\right],
 \quad C=H(\sqrt P,\sqrt P),\quad e(t)=\exp(2\pi i t).
\]
即用同一实际面积归一。\(\|\cdot\|_{\rm A}\) 为两根横角的 Fourier 系数绝对和，有限群上的同一记号取归一平均作系数。给定 \(B,Z<\infty\)，存在 \(\delta>0\) 使
\[
 \boxed{\quad
 \max_{2\le q\le B,\ (p,q)=1}\
 \sup_{|z|\le Z}\|F(p/q+z/Y,\cdot)-C\|_{\rm A}
          =O(Y^{-\delta}).\quad}                                  \tag{N1}
\]
所有实 \(z\) 和两根实横角都包括在内。给定 \(q\) 的 \(z\) 与零点可在同一范数下直接相减。[Joint](Joint.md) 还给出与一张固定普通冷表的比较和三角度联合反演。特别要处理 \(q=2,z=0\) 附近的斜热时下端二。

## 1　两个共用上端

当 \(X\in[3/2,2B+1]\)，\(S=P/X\)，以 \(Z^\psi(X,S;\lambda)\) 表示普通热时 \(X\)、空间长列 \((S,\psi)\)、两根单位横列和时间缝列系数 \(\lambda\) 的迹。存在固定 \(0<\sigma\le1/4\)，一致于有理空间横移 \(\psi\) 有
\[
 |e^{-aP}(Z^\psi(X,S;0)-h)-C|+M^\psi(X,S)\le C_1Y^{-\sigma}.     \tag{N2}
\]
这里 \(M^\psi\) 取三个列平移群的全部非平凡角色的归一质量。先用 Quant Q1–2，\(\Delta T>\log^2T\) 时两边都足够小，小差层只须再比较 \(H(X,S)\) 与 \(C\)。取足够大的固定整数 \(N\)，由第一向插入 \(1/N\) 周换轴到 \(H(NX,S/N)\)，两处时间缝由 Q2 支付固定负幂。后者用 Q3。于是同一空间中，若 \(\lambda=\lambda_0+\rho(n)\) 且 \(\rho\) 是有限群至列平移的同态，则
\[
 \|e^{-aP}[Z^\psi(X,S;\lambda_0+\rho(\cdot))-h]-C\|_{\rm A}
             \le 3 C_1 Y^{-\sigma}.                              \tag{N3}
\]
每个非平凡副本的相位差是一个角色乘常数再减一，绝对和至多二。

取 Three §3 的无空间移斜表，置
\[
 B_\beta(t)=e^{-aP}(D^{\beta,t}(U,V)-h),\qquad
 L(\beta,t)=B_0(0)-\Re B_\beta(t),\qquad UV/2=P .
\]
若 \(V\asymp Y,\ 2-O(1/Y)\le U\le C_2\)，则 \(|B_0(0)|\le C_3\) 且
\[
       L(\gamma,0)\ll Y^{-1}+Y^3\gamma^2
       \qquad (Y^{3/2}|\gamma|\to0)                              \tag{N4}
\]
由 Three (4),(6)。对任意正整数 \(j\)，记 \(G_j=(j^{-1}\mathbb Z/\mathbb Z)^2\)。若 \(\sup_{G_j}|B_{\beta'}|=O(1)\)，则
\[
 \boxed{\quad
 \|B_\beta-B_{\beta'}\|_{{\rm A}(G_j)}
       \ll L(\beta-\beta',0)^{1/2}
       \quad\text{当 }L(\beta-\beta',0)\le1 .\quad}               \tag{N5}
\]
确实，将 \(L(\beta',t)\) 在 \(G_j\) 上平均，每份横限制非平凡者贡献自己全部归一质量，其余贡献非负。故这批的总质量有界。它们在差值中的绝对和由 Cauchy 至多为该质量平方根乘 \(\sqrt{2L(\beta-\beta',0)}\)。横限制平凡行只须再估差值在 \(t=0\) 的数值，由 Three (9) 和实核共轭配对得同阶上端，再减去已付的各行。此处没有用整张斜表的未扣迹控制误差。

## 2　令两个换基整数有一只大公因子

先取有理参数。同时变号两种角，取 \(0\le z\le Z\)，\(0<p<q\)。暂令 \(d\asymp Y^{1/2-\epsilon}\)，\(d\equiv1\pmod q\)，其中 \(0<\epsilon<1/4\) 待选。取 \(j\) 为满足
\[
       j\le Y/[q(x+z)],\qquad d\mid j,\qquad pj\equiv-1\pmod q
\]
的最大正整数。再取 \(M\) 为离 \(j/q\) 最近的 \(d\) 的整数倍。写
\[
 l=(pj+1)/q,\quad \theta'=l/j-x/Y,\quad U=Y/j,\quad V=2jx,
 \quad \beta=U/V-q/j,\quad \beta'=U/V-1/M .
\]
两个基本周期先用普通坐标 \(E=(x,Y\theta',\omega),\ F_0=(0,Y,0)\) 写。相邻可选 \(j\) 的步长为 \(qd\)，所以
\[
 j,M\asymp Y,\quad U\ge q(x+z)\ge2-O(1/Y),\qquad
 |\theta'-\theta|+|\beta'-\beta|\ll d/Y^2.                       \tag{N6}
\]
取 \(\omega\in G_j\)。在斜坐标 \((u,w)=(x'+Y',Y'-x')\) 下，整换基
\[
 qE-pF_0=(U,U-2qx,q\omega),\qquad
 -jE+lF_0=(0,V,-j\omega)\equiv(0,V,0).
\]
因 \(ql-pj=1\)，恰得 \(F(\theta',\omega)=B_\beta(q\omega)\)。将 \(\beta\) 改成 \(\beta'\) 后，回普通坐标，两列为
\[
 A'=(X,U-X,q\omega),\qquad C'=(-MX,MX,0),\qquad X=jx/M .
\]
取 \(A',MA'+C'\)，得
\[
  (X,U-X,q\omega),\qquad(0,S,qM\omega),\qquad S=MU,\quad XS=P.
\]
令 \(r=qM-j\)。在 \(G_j\) 上，末列可减去 \(j\omega\) 个横整周。因此记 \(\gamma=(U-X)/S\)，有
\[
 R(\omega):=B_{\beta'}(q\omega)
   =e^{-aP}\left[ Z^{r\omega}
           (X,S;(\gamma,q\omega-\gamma r\omega))-h\right].        \tag{N7}
\]
若再改空间横移代表元，需同步改变时间缝列系数。因 \(X=qx+O(d/Y)\)，晚层可用 (N2)。乘 \(q\) 置换 \(G_j\)，所以 \(B_{\beta'}\) 在该群有界，(N4)–(N6) 给
\[
          \|F(\theta',\cdot)-R\|_{{\rm A}(G_j)}
                    \ll (1+d)/\sqrt Y .                          \tag{N8}
\]
这一步先在整张网上付费。

对每个 \(G_d\) 陪集固定代表 \(t\in G_j\)。因 \(d\mid r\)，在 \(\omega=t+s,\ s\in G_d\) 上可以统一取空间横移 \(rt\)，时间缝改为 \((\gamma,qt-\gamma rt+qs)\)。因此由 (N3)，
\[
          \|R(t+\cdot)-C\|_{{\rm A}(G_d)}\ll Y^{-\sigma}.        \tag{N9}
\]
不同陪集可用不同的真实空间。从每个陪集回读 \(G_j\) 上的系数时，只对所需的低横整数作估计。

## 3　两次反演及恢复实参数

令 \(K=Y^{1/2+\epsilon}\)。若 \(b_L\) 是 \(R-C\) 在 \(G_j\) 上的系数，\(b_{t,u}\) 是其第 \(t\) 个陪集对 \(G_d\) 的系数，则
\[
 b_L=\mathbb E_{t\in G_j/G_d} e(-L\cdot t)b_{t,L\bmod d},
 \qquad
 \sum_{|L|_\infty\le K}|b_L|
       \le (1+2K/d)^2\,\mathbb E_t\sum_u|b_{t,u}|
       \ll Y^{4\epsilon-\sigma}.                                \tag{N10}
\]
原表由 [#308 Thermal I6](../physical-rootmarks308/Thermal.md) 得 \(|\ell|_\infty>K\) 的归一热权 \(O(Y^{-2\epsilon})\)，这里只用二阶，因为 \(A(x)=ax+O(1/Y)\)。内行在 \(G_j\) 上互异，每个外行最多污染一只内行。用 (N8) 和 (N10) 得原表整个横向 A 范数的界。改回 \(\theta\) 时，由 [#320 Full F1](../physical-subarc320/Full.md) 在 \(|k|\le Y^2\) 上对高斯尾积分，一次矩至多 \(CY^{3/2}\)，其外热权至多 \(Ce^{-cY}\)。纵零行在改角前后精确相同。故
\[
 \|F(\theta,\cdot)-C\|_{\rm A}
       \ll Y^{-2\epsilon}+Y^{-\epsilon}+Y^{4\epsilon-\sigma}.
\]
可取 \(\epsilon=\sigma/5\)。平台只在横纵全零行，以上估计未放大该行。

原表的实角由真实整数的绝对可和性逼近。实长先保持周数固定，稍放宽紧段，用 [#308 Transfer (6)](../physical-rootmarks308/Transfer.md) 在有限横群和有限纵群上的有序实径接续与稍短热时删尾；横二阶矩在任意增大的横群上控制混叠。故对每个有限横行清单先成立，再单调穷尽。也可对每个固定有限横群先取极限，再用原表实角绝对可和性令群阶增大。正方形的 \(C\) 用普通实径连续性。至此证明 (N1)。
