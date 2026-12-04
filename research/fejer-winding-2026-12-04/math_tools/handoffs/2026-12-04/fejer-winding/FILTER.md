# 同端点立方体的正缓冲滤子

令 \(P\) 为有限空间盒中真空归一的原 Wilson 转移，\(\beta\ge2\)。旧信息给定同一两张时间端片和旧空间前缀，新信息再给中央三层。两条件期望之差记为 \(\Pi\)。第 \(i\) 个立方体的两个对置 \(xz\) 面半迹为 \(p,p'\)，另两个 \(yz\) 面为 \(q,q'\)，读者 \(g_i=(1-p)(1-p')-(1-q)(1-q')\)。取 \(g=\sum c_i g_i\)。要求各立方体边集互不相交，每只指定的两根私有边都在旧域外，全部私有边两两不共作用面。系数可为复数。

钉住其余全部链接，条件独立的两边给一个双中心和两个单中心分量。不同立方体的这些分量条件正交。冻结第 43 轮的完整方差与分母比较给
\[
 \beta^4\|\Pi g\|^2\ge \alpha\|c\|_2^2,\qquad
 \beta^4\|g\|^2\le236 r\|c\|_2^2,\qquad \alpha=41/11664 .
\]
后式用每个单面 \(Y=\beta(1-p)\) 的四阶矩小于 118，并对 \(r\) 只立方体用 Cauchy。[完整方差与单面矩](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e40a9aff5dbf0f0f78c348bab325c18bb552deb0/research/reciprocal-shear-2026-12-04/math_tools/handoffs/2026-12-04/reciprocal-shear/CONTACT.md) · [几何和高斯逆一步比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c19c058408f49024083aa59713a9dd502f848433/research/buffered-shear-2026-12-04/math_tools/handoffs/2026-12-04/wave44/README.md)

## 逆一步费用

令 \(u=1/\beta,\ \lambda=1-2u\)。将单面的四元数多线性延拓换成 \(p-\lambda\sum_{e\in p}(|u_e|^2-1)/2\)。它在原群上一致。令 \(d=1-\widetilde p\)，用 \(N(d)=\sum_{j\ge1}\|\nabla^jd\|_F^2/(j!\beta^j)\) 支付逆转移。下标 \(z\) 只保留多指标中每个导数都在该面两根 \(z\) 边上的项。逐面有
\[
 \beta^2N(d)=aY+C,\quad (a,C)=(8(1-2u),\,32+48u+96u^2),
\]
\[
 \beta^2N_z(d)=a_zY+C_z,\quad(a_z,C_z)=(4(1-2u),\,8-8u+16u^2).
\]
单边一阶乘 \(\beta^2\) 为 \(2\lambda Y+\beta(1-\lambda)^2\)。同边二阶的费用为 \(2\lambda^2\)，每对异边为 4，三、四边总费用分别为 \(64u,64u^2\)。第二式只有两根边、两项同边二阶和一项异边二阶。特别在 \(\beta=2\) 必须完整支付一阶径向误差。

对置面变量集不交，计入零阶的导数范数因子化。设 \(M_j\) 为单面 \(Y^j\) 的期望上端。由已冻结的 \(\mathbb E e^{tY}\le(1-t)^{-3/2}\) 得 \(M_1\le3/2\)。在 \(t=4/7,2/3\) 处分别估计 \(y^j e^{-ty}\)，得 \(M_2<6,M_3<24\)。用 Hölder 保留同一原场面间的相关，单个对置面乘积的正阶期望乘 \(\beta^4\) 至多
\[
 B(a,C)=48a+6(2C+a^2)+3aC+C^2.
\]
两个不同朝向的对置面乘积只在四根 \(z\) 边上有共同导数多指标。将这部分交叉费用用 Cauchy 上控，再加两项完整对角费用，得到 \(2[B(a,C)+B(a_z,C_z)]\)。该表达式和 15040 的差为
\[
 15040-2[B(a,C)+B(a_z,C_z)]
 =128(1-2u)(74u^3+68u^2+131u+63)\ge0 .
\]
不同立方体的正阶导数支撑不交。于是同一谱测度满足
\[
 \beta^4\int_{(0,1]} (s^{-1}-s)\,d\mu_g(s)\le15040\|c\|_2^2 .
\]
前述高斯逆一步比较及其形式域沿用固定稿。这里增强的是允许的多项式延拓与导数成本。

## 有理时间组合及系数代价

取 \(D=\lfloor3k/2\rfloor\)，令 \(K_n(s)=[1-T_n(1-2s)]/(2n^2s)\)，在零点取连续值，令 \(y=1-(1-s)K_n(s)\)，\(F(s)=\Pr\{\operatorname{Bin}(D,y)\ge k\}\)。几何和给 \(0\le K_n\le\min(1,1/(n^2s))\)。失败时至少有 \(D-k+1\) 次失败，故 \((1-F)^2\le3(s^{-1}-s)/n^2\)。选 \(n=\lceil\sqrt{12\cdot15040/\alpha}\rceil=7166\)。\(f=F(P)g\) 只用格时距 \(k,\ldots,7166D\)，上端至多 \(10749k\)。得
\[
 \|f-g\|\le\tfrac12\|\Pi g\|,\qquad
 \operatorname{Re}\langle f,\Pi g\rangle\ge\tfrac12\|\Pi g\|^2,\qquad
 \|\Pi f\|^2\ge \frac{41}{11010816r}\|f\|^2 .
\]
若沿用冻结的较宽逆预算 52900，直接联算给 \(n=13439\)，相对份额相同。与第 44 轮已发 \(1/(2239488r)\) 相比，比例为 \(492/59\)。[原 Fejér 时间窗](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c19c058408f49024083aa59713a9dd502f848433/research/buffered-shear-2026-12-04/math_tools/handoffs/2026-12-04/buffered-shear/BUFFER.md) · [Chebyshev 三角表示](https://dlmf.nist.gov/18.5)

令 \(v=(T_n(3)-1)/n^2-1\)。\(T_n(1+2x)\) 在零点的非零 Taylor 系数为正，因而 \(-y(-x)\) 是零常数项的非负系数多项式。二项尾在 \(-x\) 的各项同号，故 \(F(s)=\sum b_js^j\) 的原时距绝对费用有精确式
\[
 \sum|b_j|=\sum_{\ell=k}^D {D\choose\ell}{\ell-1\choose k-1}v^\ell .
\]
在本卡 \(n\) 下，\(k=1,2\) 的 \(\lfloor\log_{10}\sum|b_j|\rfloor\) 分别为 5477 和 16434。整数倍角递推和有理比较给出这两个整数。该费用衡量逐时距独立绝对误差的放大，同帧误差相关需要另算。取 \(k=\lceil\tau/a\rceil\) 保住正物理缓冲，原始系数预算随细化增长。到固定涂抹 Ward 源的匹配仍缺。
