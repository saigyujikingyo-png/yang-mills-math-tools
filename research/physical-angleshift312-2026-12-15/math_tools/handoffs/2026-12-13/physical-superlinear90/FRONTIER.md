# 压力和后验读数的两处换算

这两项分别使用 [RAISE (R1)](RAISE.md)，可以独立检验。均保留[真表和限序](../physical-seed89/SOURCES.md)。

## 1　只看长时压力的版本

记 \(u=u_0e^x,\ b(x)=u^4P(\infty,u,u,u),\ I(X)=\int_0^X b\)。
在 \(b>0,\ b(x)\to0\) 的情况下设
\[
   D(X)=\max\left\{-\log\sup_{y\ge X-\log2} b(y),\
                         -\tfrac{17}{48}\log b(X)\right\}.
\]
下式足以给出所有支撑相的共同正隙。
\[
           \liminf_{X\to\infty} I(X)/D(X)<3/4+10^{-17}.          \tag{R7}
\]
确实若无共同正隙，以 \(K_X=\mathscr Z(u;u,u,u)\) 在
[伸盒 (20)](../physical-seed89/THREE.md) 取 \(m=b(X)^{-1/3}\)。
同一实表上 \(eK_X\ge\mathscr Z(u;mu,mu,mu)>m^{17/16}\)。
所以 \(\log K_X\ge-(17/48)\log b(X)-1\)。
另一项由 [ENVELOPE 第二节](../physical-uniform90/ENVELOPE.md) 的整数穿越，
合得 \(\log K_X\ge D(X)-O(1)\)。再用该页 (E1)。
若 \(b\) 在某个有限点为零，直接用 (20) 即可。
一个便于表述的充分条件为 \(b(x)\le x^{-1+o(1)}\) 且
\(\liminf I(X)/\log X<3/4+10^{-17}\)。全程没有假设 \(b\) 单调。

## 2　容许信息损失增长的后验版本

核对[分析侧的 TANGENT (U1),(U4)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13/math_tools/handoffs/2026-12-13/bridge-spectrum-analysis/TANGENT.md)
时，可以把有利事件上的真实损失直接保留。
写 \(P=P_{CD},R=P_C P_D\)，与 [POSTERIOR (26)](POSTERIOR.md) 同一对带、同一对径片。
设
\[
    d=D_{\rm KL}(P_{XY|CD}\Vert P_{X|C}P_{Y|D}),\qquad
    z=\mu R/(P+\mu R),\quad a=E_P z,\quad c_z=E_P(zd).
\]
这里 \(\mu>0\) 是自由阈值，允许与长宽比 \(m\) 不同。
在 \(a>0\) 时有
\[
  \log K(s,T)
     \le \log\mu-2\log(2a)+ c_z/a
       -2 E_{zP/a}\log\cosh\!\left(\tfrac12\log(\mu R/P)\right).
                                                                    \tag{R8}
\]
右端最后一项非正。证法是给定两带后的真实亲和度至少为 \(e^{-d/2}\)。
在两带下选择乘积试律，再忘记两带，得
\(1/\sqrt K\ge E_P[\sqrt{R/P}e^{-d/2}]\)。
用 \(\sqrt{\mu R/P}=2z\cosh(\frac12\log(\mu R/P))\) 及概率 \(zP/a\)
下的 Jensen 即得。各式先在有限格上写，有界的读数与费用可按同一列向上传。
此式只需 \(c_z\)，若手中只有 \(E_P d\le c\)，可代 \(c_z\le c\)。
此时另一种更细的放宽由 (U1) 给出。不得由总均费小直接假定 \(c_z/a\) 小。

特别取 \(\mu=m\)。由 (R1)，沿同一提取一列 \(m\to\infty\)，下式已足够
\[
        \liminf \frac{c_z/a+2\log(1/(2a))}{\log m}<\frac1{16}.    \tag{R9}
\]
因此 \(a\) 可趋零。如果只有总均费，应在 (R9) 以 \(c\) 替代 \(c_z\)。
例如 \(c\) 有共同上端且 \(a\log m\to\infty\) 便可。
若 \(c\le c_0\) 且 \(\liminf a\log m>16c_0\)，也可。
再如 \(c_z/a=o(\log m),\ a\ge m^{-1/32+\eta}\)，任何固定 \(\eta>0\) 均可。
反过来，若无共同隙且 \(c\le c_0\)，则
\(\limsup a\log m\le16c_0\)，因为超过该值的子列便满足 (R9)。
选择更大的 \(\mu=m^\alpha,\ 0<\alpha<17/16\) 时只须把右端 \(1/16\) 改为 \(17/16-\alpha\)。
这是同一谱列的方向性检验，实际四维原格上的 \(a,c\) 仍未知。

## 3　试验的一次读数

如只付总均费 \(c\)，可对 \(a\) 取任意下端。用同批 \(n\ge2\) 组独立真根，每组加末噪声前的
两端条件密度分别为 \(g_i,h_i\)，\(P_n=n^{-1}\sum g_i h_i\)，
\(R_n=[n(n-1)]^{-1}\sum_{i\ne j}g_i h_j\)。
按 \((\mu P_n+R_n)/(\mu+1)\) 只抽一份输出，读
\[
     W=\frac{(\mu+1)^2P_nR_n}{(\mu P_n+R_n)(P_n+\mu R_n)} .
\]
两分母乘积减去分子为 \(\mu(P_n-R_n)^2\)，故 \(0\le W\le1\)。
对抽样点积分，再用 \(xy/(x+\mu y)\) 的联合凹性，
得 \(\mu E W/(\mu+1)\le a\)。跨根和可正向递推两个有序前缀。
每批只给一个有界读数。小读数可能来自根数不足或报告无效。
实测若无平衡根、末级条件密度和总均费证书，不能据此给出谱断言。
