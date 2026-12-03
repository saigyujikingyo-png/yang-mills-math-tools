# 两根带荷边的正下界与真空配对

2026 年 12 月 3 日。核读 [9d53eebd 的四钉合并式](../../../../scalar/shear_loop_score.md)。本文用半迹，普通周期四维 SU(2) Wilson，各轴偶数且至少 4。第 1 节只需正电耦合，后面的数字取各向同性 \(\beta\ge2\)。均为本轮解析推导。有限表示、区间和旧场的复算各有独立入口。

## 1. 在规范投影之前就有算子序

选一根中心边，以它的方向为传递方向。在相邻两片上，从中心点指向两个不同邻点 i、j 的横边为 \(x_i,x_j\) 和 \(y_i,y_j\)。可沿负轴取坐标，此时两片同时用逆。两根几何边必须不同。先用本步法向键把后一片搬到前一片的框。令
\[
 W(x)=x_j^{-1}x_i,\quad h_i=x_i y_i^{-1},\quad h_j=x_j y_j^{-1},\qquad
 r=I_2(\beta)/I_1(\beta).
\]
原两枚三边钉 \(V_i,V_j\) 的内积恰为
\[
 V_i\cdot V_j=W(x)\cdot W(y)=\operatorname{Re}(h_i\bar h_j)
       =p_i p_j+v_i\cdot v_j,\qquad h=(p,v).
\]
此处 \(\operatorname{Re}\) 取四元数实部。最后的加号来自共轭。记 \(T_0\) 为未投影的电核夹两片各自的磁半权，\(\Pi\) 为端点规范投影，\(T\) 为物理转移。令 \(K\) 为 \(T_0\) 的核乘上述内积，再双端压缩。则
\[
 \boxed{\quad K\ \succeq\ r^2 T,\qquad E(V_i\cdot V_j)\ge r^2 .\quad}       \tag{1}
\]
第二式适用于普通有限圆和固定空间的时间真空。它涵盖跨向钉、同轴对向钉。生产两档 \(r^2\) 分别大于 .229595457441、.258655756153。不能把它用在固定任意外场后的点态乘积上。

**两边卷积的证明。** 把两根横边从其余电核中分出。反向坐标既保 Haar 又保实内积。单边卷积 \(k(h)=e^{\beta p}\) 在次数 n 的不可约表示上是 \(t_n I,\ t_n=2I_{n+1}(\beta)/\beta\)，n 是两倍自旋。记 \(a_n=t_n'/t_n\)。在单位虚轴方向的表示微分写成 \(\mathrm i J_{n,\alpha}\)，J 为 Hermitian 矩阵，基本表示的特征值为 \(\pm1\)。用 \(\int D_\alpha(kD_n)=0\) 和 \(D_\alpha p=-v_\alpha\)，得到
\[
 \int k(h)\,p\,D_n(h)\,dh=t_n a_n I,\qquad
 \int k(h)\,v_\alpha D_n(h)\,dh
     =\mathrm i\,t_n J_{n,\alpha}/\beta .
\]
取逆作 Fourier 约定时两根边同时换号。两边插入核在 \(n,m\) 块除原系数 \(t_nt_m\) 后为
\[
 a_n a_m I-\beta^{-2}\sum_\alpha J_{n,\alpha}\otimes J_{m,\alpha}.
\]
和的最大特征值为 \(nm\)。可在 n、m 个基本表示的对称张量幂上验证。每一对基本槽有 \(\sum\sigma_\alpha\otimes\sigma_\alpha=2\,\mathrm{Swap}-I\preceq I\)，全同最高权向量取等。因此无需把三根轴分别取绝对值。

还需一个对所有电标签的标量比较。由 [Bessel 方程](https://dlmf.nist.gov/10.25)及[递推](https://dlmf.nist.gov/10.29)，
\[
 a_n=n/\beta+I_{n+2}/I_{n+1},\qquad
 a_n'=1+n(n+2)/\beta^2-3a_n/\beta-a_n^2,\qquad a_0=r.
\]
设 \(F=a_n^2-n^2/\beta^2-r^2\)。对 \(n>0\)，当 \(\beta\downarrow0\)，\(F\to n/(n+2)>0\)。在任何可能的零点有
\[
 F'=2(a_n-r)(1-r^2)+\frac{4n}{\beta^2}(a_n-n/\beta)>0 .
\]
这里 \(0<r<1\) 且零点上 \(a_n>r\)。故不可能有首个零点。由二维 Cauchy，
\[
 a_n a_m\ge\sqrt{r^2+(n/\beta)^2}\sqrt{r^2+(m/\beta)^2}
                 \ge r^2+nm/\beta^2.
\]
只有 \(n=m=0\) 取等。这给出了未加磁权、未压缩卷积的最佳常数。没有声称物理态仍取等。

**规范次序。** 未投影的插入也可写为 \(\sum_\alpha M_{W_\alpha}T_0 M_{W_\alpha}\)。共同顶点变换使 W 的两端同时作四维正交变换，坐标和与 \(\Pi\) 交换，单个坐标一般不交换。其余边张量、两侧同一个正磁乘法和最后的 \(\Pi\) 压缩均保留 (1)。原法向键积分在此正是末端的规范平均。与补弧 \(T^{L_\parallel-1}\) 配迹并除 \(\operatorname{Tr}T^{L_\parallel}\) 得原圆陈述。空间边作法向时，先在有限四维圆上换轴，再令原时间长增长。对额外的外部带源核，只有剩下的配对是同一框的正算子时才可沿用这个序。

[spin.py](spin.py) 用每边 6,144 点独立 Haar 求积直接重建矩阵，144 个低自旋块均符合，并用有理连分式另核 8,704 块。反向故障测试在 β=2、n=m=1 把两根轴中的一根换号，最小特征值降到约 −.09586。该测试检查共轭和坐标约定。

## 2. 重新给同点和跨片计费

令 \(M=V^{-1/2}\sum(P_{xz}-P_{yz})\)，V 是空间点数。x、y、z 边的钉和为 \((2,-2,0)/\sqrt V\)。[原勘误](../inverse-colour/ERRATUM.md)继续有效，未加径向项的全 β 一阶说法不使用。按上游两把试词
\[
 \mu=1-3/(2\beta),\quad \lambda_0=\beta\mu/(\beta+2),\quad
 \lambda_*=\beta\max(\mu,68/157)/(\beta+2)
\]
保留同边费用及 \(4/\beta\) 的反热修正。取单面共同上端 q、对向损失 D，
\[
 q=\sqrt{1+4/(9\beta^2)}-2/(3\beta),\qquad
 D(p)=3/[3+4\beta(p+q)/3].
\]
上游三边条件积分先给每对同轴相反钉 \(E(V_+\cdot V_-)\le1-D(p)\)。对 z 边的四个跨向项用 (1)，每项系数为 −2。令 \(p=(EP_{xz}+EP_{yz})/2\)，D 凸，一阶同点费用乘 \(\beta^2\) 后得到
\[
 G\le8\beta[2-D(p)-2\lambda p+\lambda^2-r^2].                         \tag{2}
\]
这里的跨向改进正好为 \(8\beta r^2\)。对 x、y 的两枚同号钉仍取上端。

弯六边的跨起点一对权 a 只需将两个单因子的二阶导各按 \(a^2q\) 计，混合导数按 \(2a^2\) 计。因为流的轴按原前缀确定，单因子二阶导确为原因子乘 \(-a^2\)。原总量因此可将 \(4a^2\) 换成 \(2(1+q)a^2\)，取 \(a=10q/(62q+2)\)。记
\[
 I=\beta[3q-100q^2/(62q+2)],\quad h=\sqrt{I/(3+I)},\quad
 s=I_2(6\beta)/I_1(6\beta).
\]
用 [带荷计数](../charged-inverse/CHARGES.md) 对未钉住的时间键作条件积分。一阶每一整根梯度只抽一个端点，同边二阶不收缩。不同边四对相邻、两对相对，三阶剩一张时间面，四阶为常数。以 (2) 右侧代 G 得
\[
 \begin{aligned}
 N_\lambda&\le G+16\lambda^2+48+128/\beta+128/\beta^2,\\
 B_\lambda&\le s G+16\lambda^2+32\min(h,s^2)+16s^2+128q/\beta+128/\beta^2 . \tag{3}
 \end{aligned}
\]
N 是 \(\beta^2 E J(X,X)\)，B 是 \(\beta^2 E J(X,\widetilde Y)\)。J 是[带荷逆矩稿](../../../../scalar/shear_charged_inverse.md)的交叉梯度和。同点与相邻片量在同一作用上分别使用。

## 3. 交替符号下的单一面向

[对角缝稿](SEAM.md)还要用一张实面表。以 y 为传递方向，取 xz 面，系数沿 x 交替、沿 z 不变，在原时间 t 可任意实加权并固定在各 y 截面。系数平方和归一为一。x 边的两钉同号，z 边两钉反号。记 \(p=E P_{xz}\)。x 一阶费用至多 \(\beta[4-2D(p)-8\lambda p+4\lambda^2]\)。z 两枚反号钉由 (1) 付 \(\beta(2-2r^2)\)。故
\[
 \begin{aligned}
 G_{\pi}&\le2\beta[3-D(p)-4\lambda p+2\lambda^2-r^2],\\
 C_\pi&\le s G_{\pi}+8\lambda^2+16\min(h,s^2)+8s^2+64q/\beta+64/\beta^2 .
 \end{aligned}                                                         \tag{4}
\]
\(C_\pi\) 是这个截面单词的跨片费用上端，含 \(\beta^2\)。反射两向相等的正方盒可交换 x,y。原时间 t 已属于横截面，(4) 没有跨 t 共用一根求导边。

**全参数证明。** [bounds.py](bounds.py) 仅用有理运算。\(I_{n+1}/I_n=\beta/[2(n+1)+\beta I_{n+2}/I_{n+1}]\)，末端取零后偶深度给下端，奇深度给上端。在区间 \([l,b]\) 上取 \(U=\max(\mu(l),r_{12}(l))\)，这里下标表示连分式深度。则 \(p,r\ge U\)，\(p\le Q\) 为 q(b) 的向上有理舍入。上游删面正型比较给 \(p\ge r\)。用
\[
 D_b(p)=3/[3+4b(p+Q)/3]
\]
在 U 处的下切线加 \(k\lambda(l)p\)，在 \([U,Q]\) 取较小端，分别用 \(k=2,4\)。\(s\) 用 \(6b\) 处 25 层上端及上游的 \(1-1/(4b)+1/(32b^2)\) 两者之小，b 大于 6 只用后者。弯六边上端随 q、β 非减，由对每组固定非负权的费用取最小可见。

[2,60] 共 4,750 个连续闭段。β≥60 时，取 \(p,r\ge\mu,\ D\ge9/(9+8\beta)\)，跨片费用可取同点上端。普通和交替的两条上端分别为
\[
 103+\frac{81}{8\beta+9}-\frac{98}{\beta+2}+\frac{110}{\beta}
       +\frac{128}{\beta^2}<106,\quad
 \frac{191}4+\frac{81}{4(8\beta+9)}-\frac{49}{\beta+2}
       +\frac{119}{2\beta}+\frac{64}{\beta^2}<49 .
\]
去掉负分式、对正分式代 60 已够。合并得两把 \(N<164,\ B<257/2\)，分别 \(N+B<293,292\)。单向用 \(\lambda_*\) 得 \(C_\pi<63.04\)。见[区间证书](bounds.json)。

## 4. 哪一侧用原时间真空

固定空间，P 为真空归一的物理转移，乘法 M 对最高态的向量仍记作 M。x、y 等长时均值为零。先在原圆限制交叉 J，再在[极分解不等式](../../../../scalar/shear_charged_inverse.md)中直接取最高态，得到
\[
 \beta^2 H_2(M)\le\beta^2\int(x^{-1}-x)d\mu_M(x)\le B_\lambda .
\]
最后一步只把有界插入 D 的配对送到最高态。没有把带无界逆的热迹与极限互换。令 \(f=P^dz\)，\(z\ne0\)，
\[
 \mathcal R=4d\beta^2|\langle f,(1-P^2)M\rangle|^2/\|z\|^2.
\]
在[真空双臂](../../../../scalar/shear_gaussian_innovation.md)中给定中央片，左右臂独立，同一把无偏试词的半差成本乘 \(\beta^2\) 恰为 \(\beta^2 H_2(M)+N_\lambda\)。完整物理积分另用
\((1-x^2)^2/[x(1-x)]=(1-x^2)+(x^{-1}-x)\)。所以
\[
 \boxed{\quad \mathcal Q_{\lambda_0}\ge\mathcal R/293,\qquad
 \mathcal Q_{\lambda_*}\ge\mathcal R/292,\qquad
 \frac{4d\langle f,P(I-P)f\rangle}{\|z\|^2}\ge\mathcal R/257.\quad}       \tag{5}
\]
分别取下端。没有可相加的三份能量。若用上游同一裸 M 的 \(\beta^2L_\beta\ge19/486\)，相对两步的半步比例至少 \(19/62470\)。此处 \(486\cdot257/2+19=62470\)。

| β | \(N_0+B_0\) 上端 | \(N_*+B_*\) 上端 | \(2B_*\) 上端 | 六层 \(W_1-W_3\) 下端 |
|---|---:|---:|---:|---:|
| 2.299188 | 270.624489 | 270.374154 | 240.621606 | .0000026108141708 |
| 2.510363 | 259.680744 | 259.574858 | 232.822069 | .0000023737087096 |

最后一列在原六层**有限圆**用[原反向跃迁配对](../charged-inverse/CIRCLE.md)，取 \(d_1(B_*/\beta^2+d_1)\ge L_\beta^2\) 的正根向下舍入。上表没有以有限圆的两臂代替真空独立臂，也没有测到晚阶 \(\mathcal R\) 的正下界。
