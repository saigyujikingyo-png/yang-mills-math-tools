# 把普通热圆与自由弧的两个切口都移入物理块内部

取空间 \(L^3=(2m)^3\)、偶数短圆长 \(m\)、四维各向同性 \(SU(2)\) Wilson 作用与归一 Haar 测度。记 \(K_j=T^j,\ Z_j=\operatorname{Tr}T^j,\ O_j=\langle f,T^jf\rangle,\ f=M1\)，其中 \(M\) 是空间磁权的平方根。\(O_j\) 有 \(j+1\) 张全磁权片。下列 \(q=O_{2m-1}/(O_{m-1}Z_m)\) 满足 \(p_m=Z_{2m}/Z_m^2\ge q^2\)。例如在 \(T\) 的本征基中，\(q\) 是热本征值 \(\lambda_i^m/Z_m\) 以 \(\lambda_i^{m-1}|f_i|^2\) 作权的平均。因而 \(q\) 至多为最大热本征值，后者的平方至多为 \(p_m\)。[此前的试探方向](mixed_paired_free_arc_overlap.md) · [公开 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L51)

## 相同的外端和真正动态的两座桥

D 由一条 \(m\) 步圆和一条 \(m-1\) 步自由弧组成，N 是一条 \(2m-1\) 步自由弧。在短弧两头各留 \(b=\lfloor(m-1-h)/2\rfloor,\ c=m-1-h-b\) 步。取 \(1\le h<m\)，把中段的 \(h\) 层和圆上的 \(h\) 层同时积分。四张内部端片的共同底权与两种剩余权为
\[
 G=K_{m-h}(X,Y)(T^bf)(U)(T^cf)(V),\qquad
 A=K_h(Y,X)K_h(U,V),\qquad B=K_h(Y,V)K_h(U,X).
\]
其中 \(h=m-1\) 时短弧的 \(U,V\) 正好是自由端。对所有 \(h\)，两种拓扑的两个物理自由端都保留在原处。沿 N 的长弧从左至右读到 \(U,X,Y,V\)，相邻三段长分别为 \(h,m-h,h\)。逐段相乘、积分就有 \(\int GB/\int GA=q\)。任意写成 \(K_h(x,y)=g(x)g(y)\widehat K_h(x,y)\) 的单端因素 \(g>0\)，都在 \(A/B\) 中精确抵消。秩一桥的交比恒为一。

写 \(\Omega_h=\log(A/B)\)，\(D_h,N_h\) 分别为 \(GA,GB\) 归一后的四端点律。有限格上有
\[
 \mathbb E_{N_h}\Omega_h\le-\log q\le{\cal I}_h=\mathbb E_{D_h}\Omega_h,\qquad
 {\cal I}_h=-\log q+D_{\rm KL}(D_h\Vert N_h),\qquad
 p_m\ge e^{-2{\cal I}_h}.                                                     \tag{1}
\]
左右两界来自两个方向相对熵的非负性。把两座桥向同侧共同扩大一步，可从旧端点向共同外部段各取下一张片，条件律由原共同的 \(G\) 决定。为了保持两头平衡，可交替扩大左右侧并同时平移圆的时间原点。因此两种新四端点律是同一个 Markov 核的像，数据处理给 \({\cal I}_{h+1}\le{\cal I}_h\)。同理令 \(j_h=E_{D_h}[B/(A+B)]\)，则 \(j_h\) 单调不减。后者也可把新的似然比认作旧似然比的条件均值，应用 \(u/(1+u)\) 的凹性。有限正矩阵逐个四元组的独立枚举核验了方向、归一及全部厚度。[核验程序与矩阵输入](mixed_paired_internal_kernel.py) · [逐厚度结果](mixed_paired_internal_bridges_data/kernel_checks.json)

## 一项只含两端连通关联的充分条件

对 \(h\ge2\)，在单座桥上用 \(s\) 将左端的 \(Y\) 改为 \(U\)，用 \(t\) 将右端的 \(X\) 改为 \(V\)。两种左电面各配独立时间链接，右端同样。分别以 \((1-s,s)\)、\((1-t,t)\) 乘电面，再取原 Wilson 指数权。内部空间与时间链接全部动态，内部所有面均取原裸耦合。剥去必定相消的端片磁半权。以 \(F(s,t)\) 为此正积分的对数，定义
\[
 S_L=\beta(W_U-W_Y),\qquad S_R=\beta(W_V-W_X),
\]
其中各 \(W\) 是对应一整层电面半迹的和。\(F_{00},F_{11},F_{01},F_{10}\) 的交差恰是 \(\Omega_h\)。有限体积的可微积分给
\[
 {\cal I}_h=\int_0^1\!\!\int_0^1
       \mathbb E_{D_h}\operatorname{Cov}_{s,t}(S_L,S_R\mid X,Y,U,V)\,ds\,dt.       \tag{2}
\]
只有两端得分的连通项进入。可用真正冻结中间空间片的左右多层积分计算。只要在原格族固定 \(\ell=am\) 的细化中，对某个厚度序列以严格余量证明 \(\limsup {\cal I}_h<0.02971286076\)，式 (1) 就跨过以 \(0.942305524\) 为基准的普通热纯度充分门槛。之后仍须依原序扩盒，传给已构造的纯相。[带极限次序的扩盒定理](mixed_paired_fractional_scale.md) · [构造实际使用的裸格族](mixed_paired_schedule.md) · [Lüscher–Weisz 的 Wilson 多层积分](https://arxiv.org/abs/hep-lat/0108014) · [固定边界的 Schrödinger functional](https://arxiv.org/abs/hep-lat/9207009)

## 两档四维原始格和一个可以按模式解的对照

在 \((m,\beta)=(6,2.299188),(12,2.510363)\) 上，分别用 12 条普通圆链、12 条短弧链和 12 条长弧链，读取每张片三种空间面的平均半迹，保留整条弧内的时间配对。热标定取 \(\ell T_c\simeq1.5\)。以六组独立链训练四端点二次判别函数，另六组验证，然后互换。任何固定判别函数的总体平方损失 \(E_D\phi^2+E_N(1-\phi)^2\) 是换接率的上界，常数 \(\phi=1/2\) 总给 \(0.5\)。普通圆与长弧的旧单端比较曾给 \(0.021153(454),0.001714(71)\)。改成上述四个端片后得到

| \(m\) | \(h\) | 主验证平方损失 | 互换训练与验证 |
|---:|---:|---:|---:|
| 6 | 3 | \(0.50131(117)\) | \(0.50129(89)\) |
| 12 | 6 | \(0.50115(74)\) | \(0.50202(148)\) |

括号为独立整链组的一个标准误。这四个标量在半圆厚度上已经失去旧端面所提供的判别力。换接率仍可能受其他自由度限制。三格厚粗格的独立内桥实测，给式 (2) 中点的有符号条件协方差 \(-12.90\pm12.45\)，误差单位是 12 个独立外根。使用同一批外根、全新内链和 48 轮缝内条件平均后，三格厚响应为 \(+3.51\pm3.37\)，五格厚为 \(-0.33\pm5.09\)。五格厚时两个短弧端片落到物理自由端。整个二维参数积分还须控制。[单片对照](mixed_paired_free_arc_boundary.md) · [四片读数、完整原始文件与参数](mixed_paired_internal_bridges_data/) · [真正内部条件协方差](mixed_paired_internal_response.md)

自由对照取三颜色、两个横向极化、所有非零空间格动量。在有质量和无质量测试里均去掉均匀模。令 \(x=M_{\rm test}\ell\)，\(\cosh E=1+[\lambda(\mathbf k)+(x/m)^2]/2,\ r_j=e^{-jE}\)。逐个独立实模有
\[
 J_h=\frac{\sinh E}{\sinh(hE)},\quad
 G_{\rm per}=\frac{r_h+r_{m-h}}{2\sinh E(1-r_m)},\quad
 G_{\rm open}=\frac{r_h+r_{2m-h}+r_{2b+h+1}+r_{2m-2b-h-1}}{2\sinh E(1-r_{2m})}.
\]
对数交比的 D 均值是 \(J_h(G_{\rm per}+G_{\rm open})\)，\(q_i=(1-r_m)/\sqrt{1+r_m^2}\)，\(p_i=(1-r_m)/(1+r_m)\)。直接消元的有限高斯矩阵、圆与开弧行列式均独立核对了公式。在 \(m=24,x=8\) 时真实对照纯度 \(0.9435393\)，\(h=8,12,16,20\) 所给下界依次为 \(0.0273445,0.8390578,0.9388062,0.9432730\)。同一 \(m\) 的零质量对照纯度仅为 \(0.0027419\)。\(M_{\rm test}\) 是对照模型的输入。有限四维非阿贝尔作用另有小 \(\beta\) 的均匀证明。[自由场和有限矩阵复算](mixed_paired_internal_kernel.py) · [四维强耦合的内部衰减](mixed_paired_internal_decay.md)

在项目根目录运行 `python3 -B scalar/mixed_paired_internal_kernel.py` 和 `python3 -B scalar/mixed_paired_internal_bridges.py` 可重算两张表。对两个全周期圆采用相隔半圆的双换接，还能直接研究整个 \(p_m\)。[普通热圆的反射相关](mixed_paired_reflected_path.md)
