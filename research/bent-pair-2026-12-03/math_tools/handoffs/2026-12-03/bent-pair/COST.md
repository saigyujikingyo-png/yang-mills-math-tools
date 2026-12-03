# 同点、跨片与原两把径向试词

假设与[主控固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9d53eebdbf4a835d32f7e9a837ef99b23e2861e2/research/propagated-inner-arms-2026-12-03/scalar/shear_loop_score.md)相同。普通四维各向同性 SU(2) Wilson、半迹、\(\beta\ge2\)，各周期偶数至少四。记 \(V\) 为空间格点数，\(M=V^{-1/2}\sum(P_{xz}-P_{yz})\)。x、y、z 三向的有符号钉和 \(s_e\) 分别为 \(2,-2,0\) 乘 \(1/\sqrt V\)。保留 [50ab41f5 勘误](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/50ab41f504efc107ef05ef11df9b7ed7fd4af856/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md)。原多仿射在 \(\beta=32\) 的一阶反证 \(3721/16\) 不变，两档旧 \(24/\beta\) 途径另列。

## 一、保留试词和符号

同一原高斯半步用
\[
 A_\lambda=M(U)-\frac{\lambda}{2}\sum_e s_e(|U_e|^2-1-4/\beta),
 \quad U=X+\beta^{-1/2}Z,\quad
 \lambda_0=\frac{\beta\mu}{\beta+2},\quad
 \lambda_*=\frac{\beta\max(\mu,68/157)}{\beta+2},\quad
 \mu=1-\frac{3}{2\beta}.
\]
两个系数都没有用场调参。写 \(r(t)=I_2(t)/I_1(t)\)，\(v=r(\beta),\ r=r(6\beta)\)。[单面正型比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9d53eebdbf4a835d32f7e9a837ef99b23e2861e2/research/propagated-inner-arms-2026-12-03/scalar/shear_four_link_midpoint.md)给任一面均值至少 v。等价地，可将[两链接稿](PAIR.md)单个 \(S_n\ge S_0\) 的核比较直接用于一面。\(v\ge\mu\) 还可从 \(x=1-\operatorname{Re}U\) 的密度 \(e^{-\beta x}x^{1/2}(2-x)_+^{1/2}\) 与去掉末因子的 Gamma 密度比较得到。最后一个因子递减，故均值至多 \(3/(2\beta)\)。

令 \(G\) 为一阶同点代价乘 \(\beta^2\)。置 \(p=(p_{xz}+p_{yz})/2\)，沿用[跨起点稿](ROOT.md)的 \(c,q,D,h_6,\tau\)。x、y 各自的两钉平方读 \(4-2D(p_i)\)，径向减项合为 \(-16\lambda p+8\lambda^2\)。z 上分别是 x、y 的两对钉，四个跨向内积的系数均为 \(-2\)。由[双链接比较](PAIR.md)每个内积的期望至少 \(v^2\)。用 D 凸性，
\[
 G\le8\beta[2-D(p)-2\lambda p+\lambda^2-v^2]
 \le8\beta[2-D(v)-2\lambda v+\lambda^2-v^2].                         \tag{1}
\]
最后一步因 \(D(p)=1/(1+a(p+q))\)，\(a=4\beta/(3c)\)，
\(|D'(p)|\le1/[4(p+q)]<1/4\le2\lambda\)。
全段有 \(p\ge68/157,\ q>2/3\)。若上下游只用各自的单面下端，同一单调性均成立。新项 \(-8\beta v^2\) 来自 z 的四个负交叉，只能在这条未拆方向的一阶式中扣一次。

## 二、两类噪声的分母复核

记 \(N\) 为同点噪声乘 \(\beta^2\)，\(B\) 为相邻两片经时间键搬运的导数配对乘 \(\beta^2\)。下文的 B 是这个配对的上界，能支付逆矩。给定两片和另一奇偶类的时间键，一根单次端点键的条件均值模长至多 r，同类不同顶点条件独立。先合并一阶的所有钉再取范数。同边二阶为单位阵乘 \(-\lambda s_e\)，给出 \((4/2)\lambda^2\sum s_e^2=16\lambda^2\)，两种读数都要保留。

每张母面的 k 个不同链接导数张量范数平方为 \(4^{k-1}\)。二阶六对含四邻、两对边。给定母面半迹为 \(\operatorname{Re}(abcd)\)，二阶的叉乘收缩为 4 倍剩余两段对应内积之积。可在一条槽用四元数基的完备性，再用 \(\sum_{u=1,i,j,k}u x\bar u=4\operatorname{Re}x\)。相邻时留一条两步路径，对边留两个一步路径。三阶收缩为 16 倍单个时间面半迹，四阶为 64。以 \(\sum a_p^2=2\) 加权得到
\[
\begin{split}
 N &= G+16\lambda^2+48+128/\beta+128/\beta^2,\\
 B &\le rG+16\lambda^2+32\min(r^2,h_6)
  +16\min(r^2,q\sqrt{(1+3\tau)/4})+128q/\beta+128/\beta^2.           \tag{2}
\end{split}
\]
用 \(v^2\) 的扣除之前保持一阶整体。高斯 Wick 收缩与极分解沿用[逆半步定义域复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/fef83a673692f5c154ba6bbdd2d527ec8f63d245/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/INVERSE.md)。

固定空间取时间真空，用归一正转移 P，\(f=P^d z\)，\(d\ge1,\ z\ne0\)。沿用原试词的同一源、字典以及
\[
 \mathcal R=\frac{4d\beta^2|\langle f,(1-P^2)M\rangle|^2}{\|z\|^2},
 \qquad \mathcal I(f)=\langle f,P(1-P)f\rangle.
\]
原对称扇区解释需盒子允许相应坐标互换。长方盒的局部预算不需要该交换。记 \(H_2=\int(1-x^2)d\mu_M\)，\(J=\int(x^{-1}-x)d\mu_M\)。有 \(\beta^2H_2\le\beta^2J\le B\)。由反热条件均值和全方差，指定试词的分母是 \(\beta^2H_2+N\le B+N\)。完整物理配对用谱 Cauchy，其分母是
\[
 \beta^2\int\frac{(1-x^2)^2}{x(1-x)}\,d\mu_M=\beta^2(H_2+J)\le2B.
\]
在 \(x=1\) 按零延拓，零端由有限逆矩控制。后者不提供单个指定试词的成本。故
\[
 \boxed{\quad \mathcal Q_{\lambda_0}\ge\mathcal R/289,\qquad
 \mathcal Q_{\lambda_*}\ge\mathcal R/289,\qquad
 4d\,\mathcal I(f)/\|z\|^2\ge\mathcal R/250.\quad}                      \tag{3}
\]
同一损失上选择适用行，三项不可相加。由旧 \(\beta^2L_\beta\ge19/486\) 还得原裸 M 的传播比 \(\mathcal I(P^kM)/H_2(P^kM)\ge19/60769\)，这里 \(H_2\) 的自变量是传播后的同一态。原谱比较为两步能量加权下的 \(x/(1+x)\) 均值，随 k 单调不减，起点由上述 Cauchy 和 \(H_2(M)\ge L_\beta\) 给出。没有把分母换成 \(\|P^kM\|^2\)。

## 三、连续区间与同圆

[有理复算](cost.py)独立分 2960 个相邻闭区间覆盖 \([2,12]\)，两个版本各做一次。每段 \([l,b]\) 用 b 算 h 下端、q 上端、r 上端、\(\tau\) 上端。根号用整数平方检验。\(I_{j+1}/I_j\) 从阶 161 的 \([0,1]\) 用相邻比连分式向下作整区间运算。v 用 l 的下端，\(\lambda\) 的正项取 b，负项取 l，\(D(v)\) 依式 (1) 先把 \(D(p)+2\lambda p\) 在 p 的许可下端取值，再把 D 用 c 下端、b 和 q 上端包住。\(I_6\) 对每项正费用递增。所有负项留在完整一阶上端，倒数用 l。热圆下端另按有理夹根。

对主控原式，程序改用 \(c=3\)，原两种一阶上端取小者，跨根用总权，时间键收缩用原有理式。旧大耦合界在 \(\beta\ge12\) 取
\[
 136+184/(12\cdot14)+128/144-108\cdot12/(9+8\cdot12)=39577/315.
\]
这里合并 \(-98/(\beta+2)+92/\beta\) 后再放宽。新式在同段用 \(v\ge\mu,\ \lambda=\beta\mu/(\beta+2)\)，
\(G\le8\beta[2-2\mu^2+(\lambda-\mu)^2]\le48-4/\beta\)，故 \(B\le N\le112+128/12+128/144=1112/9<125\)。前一个不等号指交叉的实际配对被同点控制。

下表为 \([2,12]\) 的向上舍入，按列独立取最大。两把试词均保留自己的分母。

| 方案 | N | B | N+B | 2B |
|---|---:|---:|---:|---:|
| 原 \(\lambda_0\) |166.87663|131.43712|298.31375|262.87423|
| 原 \(\lambda_*\) |166.60767|131.25827|297.86593|262.51653|
| 加强 \(\lambda_0\) |163.66556|124.90424|288.56980|249.80848|
| 加强 \(\lambda_*\) |163.39659|124.72919|288.12577|249.45838|

对同一六层热圆的裸 M，用[两片条件方差及路径矩阵](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/fef83a673692f5c154ba6bbdd2d527ec8f63d245/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/CIRCLE-BLOCK.md)的 \(d_0=W_0-W_2\ge L,\ d_1=W_1-W_3,\ d_1(B/\beta^2+d_1)\ge L^2\)。这里选 \(\lambda_*\) 的 B。只替换一个逆矩上端。

| β | \(N+B\) 上端 | \(2B\) 上端 | L 下端 | \(d_1\) 下端 |
|---|---:|---:|---:|---:|
|2.299188|267.070774|234.416920|.010496140330|.000004968773145932|
|2.510363|256.538846|227.139103|.008819867427|.000004316533846530|

表中根按 [cost.json](cost.json) 的 B 十位单独上端算，不用展示的 \(2B\) 行反推。局部期望和六层热差都不能直接给迟时重整化源的相对下界。
