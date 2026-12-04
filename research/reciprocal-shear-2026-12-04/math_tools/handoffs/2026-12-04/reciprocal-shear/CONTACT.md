# 两根条件独立的中央边还能支付哪些方差

取第 43 轮的同一单位立方体，\(u,u'\) 和 \(v,v'\) 是对置的 xz、yz 面半迹，\(g=(1-u)(1-u')-(1-v)(1-v')\)。在普通各向同性 SU(2) Wilson、偶周期各至少四、\(\beta\ge2\) 上，\(Q=P_1-P_0\)。旧条件含两时间端片和旧空间前缀，两者都避开所选中央 x 边。新前缀能读出四张面。得到
\[
                 \|Qg\|^2\ \ge\ \frac{41}{2752704}\|g\|^2 .            \tag{1}
\]
常数是原 \(1/559872\) 的 8.33898 倍。有限热圆可逐构型条件化，同盒时间真空可沿相同局部条件传递。[原几何与端点](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aa8eab7acaa2d9b85268c60f5b92c165edb5b62a/research/shear-susceptibility-2026-12-04/math_tools/handoffs/2026-12-04/shear-susceptibility/CUBE.md)

**分子。** 钉住除两根中央边外的全部四维外部 \(\mathcal O\)。所选 x 边的 y、z 坐标都不同，任一原作用面至多触及其一。故 \(u,u'\) 条件独立，\(v,v'\) 对此两边恒定。记 \(m_i,V_i\) 为两边相应读数的条件均值、方差。完整条件方差为
\[
 V_1V_2+V_1(1-m_2)^2+V_2(1-m_1)^2 .
\]
这是乘积均值、两项一次中心分量和双中心分量的正交分解。\(P_1g=g\)，且旧信息包含于 \(\mathcal O\)，故三个正项的期望都下控在 \(\|Qg\|^2\) 内。若旧信息另含单边的观测，必须重查包含关系。

单边球面热浴沿任何单位方向 \(V_i\ge1/(36\beta^2)\)。若钉强为 \(x\le6\beta\)，方向均值最多为 \(r=I_2(x)/I_1(x)\)。沿外轴的方差为 \(r'=1-3r/x-r^2>0\)，故 \(1-r>3/(2x+3)\)，零外场直接给 \(r=0\)。这给 \(\beta(1-m_i)\ge\beta/(4\beta+1)\ge2/9\)。因此分子乘 \(\beta^4\) 至少为 \(1/36^2+(2/36)(2/9)^2\)。[Bessel 递推与导数](https://dlmf.nist.gov/10.29) · [单边协方差下端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5a96c19a0d2a25bcf927f210217d9e882537f7ea/research/propagated-inner-arms-2026-12-03/scalar/shear_temporal_noise.md)

**分母。** 原删面角色比较给单面耦合为 \(b>0\) 时 \(\mathbf E_b B\ge I_2(b)/I_1(b)\)，其余作用保持原样。孤立热浴中 \(x=1-B\) 的分布是 Gamma(shape \(3/2\), rate \(b\)) 乘递减权 \(\sqrt{(2-x)_+}\) 后归一化。因此 \(1-\mathbf E_b B\le3/(2b)\)。将 b 从 \((1-t)\beta\) 积到 \(\beta\)，得到 \(\mathbf E\exp(t\beta(1-B))\le(1-t)^{-3/2}\)。对 \(x^4e^{-tx}\) 取最大值，选 \(t=8/11\)，单面 \(\mathbf E[\beta^4(1-B)^4]\le (11/(2e))^4(11/3)^{3/2}<118\)。给 \(e\) 取下端 \(1957/720\) 即可用整数验证末式。亏量非负，用 Cauchy 分到每张面的第四矩，得到 \(\beta^4\|g\|^2\le236\)。与分子相除得 (1)。[原场删面比较式 (4)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aa8eab7acaa2d9b85268c60f5b92c165edb5b62a/research/shear-susceptibility-2026-12-04/scalar/shear_four_link_midpoint.md)

## 允许多少传播分量

在同盒时间真空中，若已知 \(\|Qg\|^2\ge\eta\|g\|^2\)，时间滤子 B 的谱在 \([u,v]\) 内，\(0<u\le v\)，令 \(\sigma=(v-u)/(v+u)\)。有
\[
 \frac{\|QBg\|^2}{\|Bg\|^2}
 \ge \left[\sqrt\eta\sqrt{1-\sigma^2}-\sqrt{1-\eta}\,\sigma\right]_+^2. \tag{2}
\]
对单位 g，Bg 位于以 \((u+v)g/2\) 为中心、半径 \((v-u)/2\) 的球。故两向量的夹角正弦不大于 \(\sigma\)。将 \(Qg/\|Qg\|\) 分解为沿 g 和正交部分，再用 Cauchy 给 (2)。这对有实谱的正滤子成立，包括 \(B=I-\lambda P^k\) 和任意 \(k\ge1\)。当 \(\lambda<2\sqrt\eta/(1+\sqrt\eta)\) 即有正量；代 (1) 阈值为 .00768899… 。取固定 \(\lambda=1/256\) 对所有 k 都给 \(>3.6\times10^{-6}\)。

仅给夹角与谱区间时，正号条件有二维端点反例。取 Q 为第二坐标投影，\(g=(\sqrt{1-\eta},\sqrt{\eta})\)，自伴正交反射 S 令 \(Sg=e_2\)。对 \(B=I-\sqrt\eta\,S\)，有 \(QBg=0\)，且谱端恰给 \(\sigma=\sqrt\eta\)。完全缓冲的原三时间磁剪切不带 (2) 所用的中央锚点。

## 对条件信息的复核

在原三步平稳链 \(X,Y,Z\) 上，\(\|Qf\|^2\le E\operatorname{Var}(f\mid X,Z)\le E\operatorname{Var}(f\mid X)\)。有限后验更新只须保持两端与旧前缀的真实条件律，才有 \(P_0 K=P_0\)。原式 (2) 的交叉成本来自 \(\langle P_0 f,P_0 g\rangle\)，不能只从新词的自配对估计。若用单边热浴的剩余得分 \(s=g-E[g\mid\mathcal O_e]\)，则其电钉可读时间邻片。它直接测试端点桥；要求同一空间带新增时要对 s 施加 \(P_1\) 并计算相应的配对。原六格 .0384061 是单列空间工作下端，原弱方向同批区间 \([-7.801,5.992]10^{-6}\) 含零。[原条件投影与反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aa8eab7acaa2d9b85268c60f5b92c165edb5b62a/research/shear-susceptibility-2026-12-04/math_tools/handoffs/2026-12-04/shear-susceptibility/CONDITIONING.md)
