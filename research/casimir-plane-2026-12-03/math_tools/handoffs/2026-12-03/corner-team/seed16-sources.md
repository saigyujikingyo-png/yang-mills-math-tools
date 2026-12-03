# 用一个单边边值问题控制整行面差

接 [forward-loss 第 1 节](../forward-loss/README.md)中随位置数增长的上端。四维各向同性 SU(2) Wilson，\(\beta>0\)，各轴偶周期至少四。令 \(p_i(y)\) 是起点 \((t,x,y,z)\) 的 \(yz\) 面半迹，\(i=(t,x,z)\)，令
\[
              \Delta_i=p_i(0)-p_i(-1),\qquad
              F_i(y)=(p_i(y)-p_i(y+2))/2.
\]
**严格结果。** 任意实或复系数、任意固定 y，有
\[
 \boxed{\quad E\left|\sum_i c_i F_i(y)\right|^2
       \le 2B_\beta\sum_i |c_i|^2,\qquad
 B_\beta=4+\left(1+\sqrt{1+15/(2\beta)}\right)^2
                          e^{(4+\sqrt{20})\beta} .\quad}               \tag{1}
\]
故固定 \(t,z\)，全部法向位移之和满足
\[
 0\le\sum_{x=0}^{L_x-1} E[F_0 F_x]
    =L_x^{-1} E\left|\sum_x F_x\right|^2\le 2B_\beta .
\]
可用第 2 节的原场局部量代替很大的 \(B_\beta\)。有限时间圆上直接成立，因而固定空间盒先送普通时间圆长到无限也成立。没有使用真空换轴、聚类、质量隙或小正耦合。显式上界随 \(\beta\) 指数增长，不给连续极限常数。

在原时间真空中还有
\[
 \boxed{\quad \left\|\sum_{x,j}c_{xj}P^{t_j} F_x\right\|^2
 \le 2B_\beta\sum_{x,j}|c_{xj}|^2\quad}
\]
对互异非负整数时刻成立。因为左边是普通欧氏词 \(A=\sum c_{xj} F_x(t_j)\) 的时间反射平方，由 Cauchy–Schwarz 至多 \(E|A|^2\)，而 (1) 已包含 t 方向。此处不付时间表的长度，也不丢 x 的零模。若把同一时刻、同一位置重复列入，应先合并系数。第 4 节还把 y 方向加入。上述结论只解决分母上端，尚需同样对位置数一致的损失下端。

## 1. 把另一臂的条件均值搬到这一臂

在 \(y=0\) 取同一根 z 链接 \(u\in SU(2)=S^3\)。它与两侧的补路 \(a,b\in S^3\) 给出 \(p_i(-1)=a\cdot u,\ p_i(0)=b\cdot u\)，补路方向均取与 u 同起终点。余下四个 \(xz,tz\) 面的补路和乘 \(\beta\) 记为 h，\(|h|\le4\beta\)。**h 全部在镜面内**。固定除 u 外的链接后，
\[
              d\mu(u)=Z(H)^{-1}e^{H\cdot u}du,\qquad
              H=h+\beta(a+b) .
\]
\(du\) 是归一球面积。以下只在一根边的四维实坐标单位球内解椭圆方程，不在时空格上求逆。

令 \(D_\beta g=\beta^{-1}\partial_n w|_{S^3}\)，其中
\((\Delta_{\mathbb R^4}-\beta^2)w=0,\ w|_{S^3}=g\)，外法向取正。光滑边值由椭圆 Dirichlet 问题或第 5 节的绝对收敛展开给出。Green 公式使 \(D_\beta\) 自伴。关键是对每个单位 b 有
\[
 D_\beta e^{\beta b\cdot u}=(b\cdot u)e^{\beta b\cdot u},              \tag{2}
\]
因为同一指数在整个球内是方程的解。记 \(g_z(u)=e^{z\cdot u}\)，定义
\[
 R_i^-=\frac{D_\beta g_{h+\beta a}(u)}{g_{h+\beta a}(u)}-a\cdot u ,
 \qquad
 R_i^+=\frac{D_\beta g_{h+\beta b}(u)}{g_{h+\beta b}(u)}-b\cdot u .
\]
\(R^-\) 只读闭负半侧，\(R^+=\Theta_y R^-\) 只读闭正半侧。球的正交协变性保证二者规范不变。固定其余边，以 \(E_u\) 记条件均值，有
\[
              E_u R_i^-=E_u\Delta_i,\qquad
              E_u R_i^+=-E_u\Delta_i .                               \tag{3}
\]
确实第一式的首项乘回 \(Z(H)\) 后为
\(\int g_{\beta b}D_\beta g_{h+\beta a}\,du
 =\int (b\cdot u)g_H\,du\)，第二式交换 a,b。这里的负号是下面抵消的来源。

## 2. 同色位置只留下对角

把 i 按 \(x+t\bmod2\) 分两色。同色不同 z 链接不共任何作用面，包括周期接缝。固定其余链接，同色各 u 的条件律为乘积，且每个局部式的 \(a,b,h\) 不用其余同色 u。于是同色 \(i\ne j\) 有
\[
                 E[R_i^- R_j^+]=-E[\Delta_i\Delta_j].               \tag{4}
\]
另一方面，y 站点反射固定 \(0,L_y/2\) 两片的全部切向链接。给定它们两半臂条件独立、反射等律，所以
\[
          G_{ij}=E[R_i^- R_j^+]\qquad\text{给出 }G\succeq0 .
\]
独立性在 (4) 中指同片单边重抽，在这里指两半圆，二者的条件信息不同。令 \(K_{ij}=E[\Delta_i\Delta_j]\)。每一色上有**精确对角式**
\[
       K+G=\operatorname{diag}(B_i),\qquad
       B_i=E[\Delta_i^2+R_i^-R_i^+]\ge0 .                            \tag{5}
\]
故 \(K\preceq\operatorname{diag}(B_i)\)。两色用平方三角界付因子 2。最后
\(F_i(y)=-(\Delta_i(y+1)+\Delta_i(y+2))/2\)，其中 \(\Delta_i(v)=p_i(v)-p_i(v-1)\)，再用凸性及平移不变。这就给出以 \(B_i\) 为常数的 (1)。特别是 \(\Delta\) 的邻层反差用**两个**相邻面得到，原两格差最后才取平均。

## 3. 单边代价不含体积

对实光滑 g 和第 1 节的 w，在单位球积以下向量场的散度
\[
       2(X\cdot\nabla w)\nabla w-X(|\nabla w|^2+\beta^2 w^2).
\]
体内为 \(-2|\nabla w|^2-4\beta^2 w^2\)，球面通量为
\((\partial_n w)^2-|\nabla_{S^3}g|^2-\beta^2 g^2\)。因而
\[
              \|D_\beta g\|_2^2\le\|g\|_2^2+
                                   \beta^{-2}\|\nabla_{S^3}g\|_2^2 .
\]
用 \(\Delta_{S^3}(z\cdot u)=-3z\cdot u\) 分部积分，
\(\|\nabla g_z\|_2^2=\tfrac32\int (z\cdot u)g_z^2du\le\tfrac32|z|\|g_z\|_2^2\)。
写 \(z_a=h+\beta a,\ z_b=h+\beta b\)，
\(L_a=D_\beta g_{z_a}-(a\cdot u)g_{z_a}\)，对 b 同理。因 \(|z_a|\le5\beta\)，
\(\|L_a\|_2\le(1+\sqrt{1+15/(2\beta)})Z(2z_a)^{1/2}\)。在真实条件律下
\[
 |E_u R_i^-R_i^+|
 =\frac{|\int e^{-h\cdot u} L_aL_b\,du|}{Z(H)}
 \le e^{|h|}\frac{\|L_a\|_2\|L_b\|_2}{Z(H)} .
\]
由 \(Z(v)/Z(H)\le e^{|v-H|}\)，指数中的新增项至多
\[
  \tfrac12(|h+\beta(a-b)|+|h-\beta(a-b)|)
              \le\sqrt{|h|^2+\beta^2|a-b|^2}\le\sqrt{20}\beta .
\]
再取 \(\Delta_i^2\le4\)，得到 (1) 的 \(B_\beta\)。此步只在 \(S^3\) 上使用二范数，没有假设整个场的逆转移有界。

## 4. 可选的全四维上端

令 \(N=L_y\)。对所有四维系数有
\[
 E\left|\sum_{i,y} c_{iy}F_i(y)\right|^2
             \le \frac{4N}{N-2}B_\beta\sum_{i,y}|c_{iy}|^2 .           \tag{6}
\]
沿 y 作单位 Fourier 分解。先固定任意实横截面权 \(v_i\)，令 \(B(y)=\sum_i v_i p_i(y)\)，\(C_j=E[B(0)B(j)]\)。在 y 转移中 B 是一个间隙插入，将该间隙的 Wilson 核乘上 B 并积掉法向链接。时间反射把两端交换且 B 不变，故核自伴。正转移谱两两配对，在 \(1\le j<N\) 给
\[
 C_j=\int_{[0,1]}(u^{j-1}+u^{N-j-1})\,d\nu(u)
\]
其中 \(\nu\) 非负。具体地，每对本征值按 \(s\ge s'\) 排，\(u=s'/s\)，系数为插入矩阵元模平方乘 \(s^{N-2}\) 除总迹，简并项按对称求和半权计。插入核被有限倍空转移核支配，故此和有限。**\(C_0\) 保留真实同面二次插入**，不延拓上式。

对周期频率 \(k\) 写 \(z=\cos k\)，\(\widehat C(k)=\sum_{j=0}^{N-1} C_j e^{ikj}\ge0\)。有限几何和以 \(\pi\) 频率为基准给
\[
 \begin{split}
 \widehat C(k)&=\widehat C(\pi)+
 \int\frac{2(1-u)(1-u^N)(1+z)}{(1+u)(1-2uz+u^2)}\,d\nu ,\\
 C_0-C_1&=\widehat C(\pi)+
 \int\frac{(1-u)(1-u^{N-2})}{1+u}\,d\nu .
 \end{split}
\]
第一式只需 \(k\ne0\bmod 2\pi\)，零频已被 y 差杀掉。用
\(1-z^2\le1-2uz+u^2\) 及 \(1-u^N\le N(1-u^{N-2})/(N-2)\)，得到
\[
  2(1-z)\widehat C(k)\le
                \frac{2N}{N-2}\, 2(C_0-C_1).
\]
右边的 \(2(C_0-C_1)\) 就是 \(\sum v_i\Delta_i\) 的方差，已由 (5) 两色上控 \(2B_\beta\sum |v_i|^2\)。矩阵核因 y 反射实对称，故同样适用复横截面权。两格半差频率平方为 \(1-z^2\le2(1-z)\)，Parseval 即得 (6)。这一步只用了电面插入的正谱和普通概率的 \(\pi\) 频率非负。

## 5. 原文、数值和风险

* [Lüscher 原文命题 1、2](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7)给出物理空间正转移和相关表示。[H. B. Meyer 式 (7)–(9)](https://bib-pubdb1.desy.de/record/80608/files/hmeyer1.pdf#page=3)区分片上磁面和核内电面。此处法向为 y，yz 面是电面。没有把相邻层插入矩阵元公式用于同一个间隙。
* [Girouard、Karpukhin、Levitin、Polterovich 定理 4.1](https://dms.umontreal.ca/~iossif/GKLP.pdf#page=13)给一般 Helmholtz 延拓的 Pohozaev 恒等式。本稿按 \(\Delta=\sum_j\partial_j^2\) 书写方程，它在零边值下是非正算子。对应原文非负 Laplacian 的参数 \(\mu=-\beta^2\)。第 3 节在单位球上直接展开，保留有利符号。
* [OpenAI 公开形式化的边界配对，第 82–101 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/MathematicalPhysics/Elasticity/Basic.lean#L82-L101)把弱解和任意第二个边值延拓的能量配对分开。这里用标量能量 \(\int(\nabla w\cdot\nabla v+\beta^2wv)\)，第二个延拓取平面指数，再交换两参数得到 (3)。该文件处理弹性系统的定义，不包含本 Wilson 恒等式。[Claude 参与、Alpöge 和 Furman 核验的正惯性拉回引理](https://arxiv.org/pdf/2608.13637v2#page=5)可检查 (5) 的任意颜色子表。若真实同色 \(K-\operatorname{diag}(B_i)\) 有正方向，就必须复查条件律、反射和式 (3) 的符号。有限样本出现这类方向仍需计抽样误差。
* 令 \(r=|z|,\ s=z\cdot u/r\)。球谐阶 j 上 \(D_\beta\) 的本征值是
\[
 d_j=j/\beta+I_{j+2}(\beta)/I_{j+1}(\beta).
\]
因为半径 \(\rho\) 的正则解为 \(I_{j+1}(\beta\rho)/(\rho I_{j+1}(\beta))\) 乘球谐，按 [Bessel 递推](https://dlmf.nist.gov/10.29#E2) 求导即得。用第二类 Chebyshev 多项式 \(U_j\)，
\[
 D_\beta g_z=\sum_{j\ge0}d_j\,2(j+1)I_{j+1}(r)U_j(s)/r .
\]
可用 \(s=\cos\theta\) 作半圆权积分并用 Bessel 三项递推得到系数。在 \(r=0\) 取连续值。有限半径上系数阶乘衰减，逐项运算合法。公式 (2) 只对单位补路成立，若把 \(D_\beta\) 换成点态径向导数，\(z=h+\beta a\) 一般长度不是 \(\beta\)，会破坏 (3)。

从项目根运行 [独立复算](seed16-sources.py)，需 NumPy、SciPy，不写文件。可选的旧档案缺失时只执行解析核验。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/corner-team/seed16-sources.py
~~~

在 \(\beta=.75,2.299188,4\) 的 60 组单边环境上，用两档 \(S^3\) 求积检验 (3)，最大绝对残差 \(2.63\cdot10^{-13}\)。另以分数核验 1050 组有限几何和差及上界。几何和化简后的有理式用余弦变量作代数核验，原 Fourier 求和只在真实周期频率成立。

读取第 265 阶段旧档 \(12^3\times6\) 的 8 链各两帧，合并 SHA-256 为
9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4。固定 yz 面方向，在所有起点平均。这里 \(\beta=2.299188\)。

| 普通热圆读数 | 样本均值 | 按 8 链的标准误差 |
|---|---:|---:|
| x 行方差除长度 | 0.049791 | 0.000578 |
| 一格反差平方 | 0.183285 | 0.000835 |
| \(E R^-R^+\) | 3.65857 | 1.62768 |
| 局部 \(B_i\) | 3.84186 | 1.62734 |
| (4) 移到同侧的残差，x=2 | −0.00636 | 0.00932 |
| x=4 | −0.00564 | 0.00812 |
| x=6 | 0.06787 | 0.05566 |

局部反射项波动很大，不能把表中 \(B_i\) 的均值乘二当成已认证上界。固定体积的样本也不是时间真空。解析式 (1) 有意使用保守的外场范围。这里获得体积一致性，没有取得随 \(\beta\) 可用的精度。
