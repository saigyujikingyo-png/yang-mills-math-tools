# 第二十四轮　先读远处半盒，新增双墙宽带能保留多少

在原普通 Wilson 圆上，对一个固定的物理时间差源，先读两张旧墙远侧接近一半的链接，再补读其余链接。按原细化、扩盒次序，**新增部分保留整个初始反射平方**。它也能测试任意完整时间组合。证明没有给出宽度固定的物理条带，文末把这一步留下的费用写成一个可复算的条件均方。

## 1　旧信息的空间反射上端

沿用[真实外移两墙](../moving-cut/ARC.md)。时间圆长 \(2N\) 格，初始墙在 \(0,N\)，\(\mathcal A_j\) 为新两墙与其间不经过源的补弧，递减。记 \(P_{\mathcal F}=E[\cdot\mid\mathcal F]\)，内积在第一位共轭。令
\[
 O=(I-\tau_t^h)w,\quad F_j=P_{\mathcal A_j}O,\quad
 H_j=\|F_j\|^2,\quad \delta_j=F_{j-1}-F_j,\quad d_j=\|\delta_j\|^2 .
\]
这里 \(h>0\) 为固定物理时间，\(\tau_t^h\) 平移整个词。两项都严格在开正半圆，按[分离词接口](../star-deletion/SOURCE.md)取同一标签与提取。令 Y 为两张旧墙的全部空间链接信息。由基本面作用的域 Markov 性，\(F_0=P_YO\)。在另一条空间轴 x 上平移坐标，使 w 的支架在一个固定正区间，离零有固定正缓冲。

令 P 为物理边长，\(R(P)\uparrow\infty,\ R(P)/P\to0\)。在两张旧墙先揭示 x 坐标落在
\[
             [-P/2,-R(P)]
\]
之内的全部空间链接，生成 \(\mathcal S\)。只算整条落入的边，越界边归下一批。新增 B 读完两张旧墙，宽度 \(P/2+R(P)+O(a)\)。对每个固定物理 \(r>0\)，P 充分大后，旧信息都在沿 x 的负半盒 \([-P/2-r,-r]\) 内。切面取最邻近格点，端点处法向边保持整条包含。令 \(K_r^{a,P}\) 为源 O 关于 \(x=-r\) 的空间反射平方，反射带真实标签及复共轭。原圆精确有
\[
 L=\|P_{\mathcal S}F_0\|^2=\|P_{\mathcal S}O\|^2
   \ \le\ \|P_{\text{空间负半盒}}O\|^2=K_r^{a,P}.
 \tag{1}
\]
最后一步是按 x 作时间轴，两空间切面固定后，另两侧独立且反射同律。前缀只含两墙上的一部分，故可用两个不同轴的塔性质。没有把不等长的臂替换成相同的臂。

固定 r，先细化再扩盒，右边是同一分离词的空间 OS 配对。沿用[空间切割及逐相唯一真空](../../../../scalar/neutral_momentum_transfer.md)的输入。原时间方向此时是横向平移，故 O 在每个相的真空均值为零。逐相谱定理与固定分离矩的支配收敛给 \(K_r\to0\)。如果再用逐相前锥，沿 x 量子化的联合谱记 \(d\nu_{x,w}(E,p)\)，已按相取混合，p 是原时间方向的动量，则有显式界
\[
 K_r=\int e^{-2rE}|1-e^{ihp}|^2\,d\nu_{x,w}
     \le {h^2\over e^2r^2}\,\|[w]\|_x^2.                         \tag{2}
\]
用 \(|p|\le E\) 和 \(\sup_{E\ge0}Ee^{-rE}=1/(er)\)。只取零极限时无需该数值界。这里先把 r 固定到原配对上，最后 r 增大，毋须在随 P 移动的标签上假定一致收敛。因此
\[
 \lim_{P}\limsup_{a}L=0,\qquad
 G=F_0-P_{\mathcal S}O,\qquad \|G\|^2=H_0-L .
 \tag{3}
\]
G 是补读 B 的条件预测增量，允许依赖先读的值。若先揭示 B 再补读远侧，或放开 B 同时固定所有其他时刻的链接，(1) 的信息关系会改变。结论不保证仅用 B 的无前缀预测也取回全量。

## 2　完整时间组合的下端与两个方向

任取格上确定的复系数，记
\[
 Z=\sum_j\lambda_j\delta_j,\qquad V=\sum_j|\lambda_j|^2d_j,\qquad
 s=\sum_j\lambda_j d_j.
\]
鞅差正交给 \(\|Z\|^2=V,\ \langle F_0,Z\rangle=s\)。写
\(\mathcal E=L^2(Y)\ominus L^2(\mathcal S)\)。则
\[
 |\langle G,Z\rangle-s|\le\sqrt{LV},\qquad
 \|\Pi_{\mathcal E}Z\|^2
 \ge\frac{(|s|-\sqrt{LV})_+^2}{H_0-L}.                            \tag{4}
\]
零分母只用平凡下界。更精细地把 \(P_\mathcal S F_0-(L/H_0)F_0\) 与 Z 各自正交于 \(F_0\) 的部分配对，得
\[
 |\langle G,Z\rangle-(1-L/H_0)s|^2
 \le L(1-L/H_0)(V-|s|^2/H_0).
\]
若 \(Z=F_0-F_m\)，则 \(s=V=D=H_0-H_m\)。在 \(H_0\) 有界、D 有正下端时，增益相对 D 至少是 \(D/H_0-o(1)\)。对从零起的整段，若 \([-m,N-m]\) 严格含 O，新补弧包含于此半圆的补半圆，故 \(H_m\le C(2ma)\)，这里 C 是同源的反射配对再增加相对时距。按原限序 \(ma\to u>0\) 时，D 的下极限至少为
\[
 \int(1-e^{-2uE})(1-e^{-hE})^2\,d\nu_{t,w}(E).
\]
若源有正能谱权则严格正。未给出各个正起点窗口的同样下界。

**两次平移同一源。** 取 \(O_i=\tau_t^{t_i}O,\ t_1\ne t_2\)，同一前缀和同一终点。用 H、D、L 分别表示两列 \(F_0^i,\ Z_i=F_0^i-F_m^i,\ P_{\mathcal S}O_i\) 的 Gram。由 (1) 各对角元趋零，故 \(L\to0\)。沿 D 的任一共同聚点，H 取其物理极限，有
\[
 H\succeq D\succeq M,\quad
 M_{ik}=\int e^{-(t_i+t_k)E}(1-e^{-2uE})(1-e^{-hE})^2d\nu_{t,w}(E).
 \tag{5}
\]
对每个线性组合用上述平移对跖切口即可。若谱中有两个不同的正能支撑点，两个指数函数在这两点的比值不同，故 \(M\succ0\)。两列 \(G_i\) 的成本为 \(H-L\)，和两列 \(Z_i\) 的配对趋 D。此时联合拟合的增益矩阵趋 \(DH^{-1}D\succeq\lambda_{\min}(M)^2 I/\|H\|\)。分母 D 下的最弱份额至少为 \(\lambda_{\min}(M)/\|H\|\)，由 \(D^{1/2}H^{-1}D^{1/2}\) 得出。这是同一终点的两个源平移，不要求 D 唯一收敛。不使用无序矩阵平方的单调性。

**同源、两种时间权。** 对 \(Z_l=\sum_j\lambda_{jl}\delta_j\)，以多个源 \(O_i\) 的 \(G_i\) 测试。真实配对矩阵和
\(R_{il}=\sum_j\lambda_{jl}\langle\delta_j^i,\delta_j\rangle\)
之差在任意两方向 b,c 上至多为 \(\sqrt{b^*Lb}\,\|\sum c_lZ_l\|\)。这是完整组合的估计。要得到两列下端仍需 R 在实际分母下不退化。即使 \(d_1,d_2>0\)，权 \((d_2,-d_1)\) 对单个 \(F_0\) 也给零配对。

若补读 B 时再把它按任意顺序拆开，令 \(g_k\) 是 O 的各次条件增量。则 \(G=\sum g_k,\ \sum\|g_k\|^2=H_0-L\)。只要保留全部 \(\langle g_k,Z\rangle=\sum_j\lambda_j\langle g_k,\delta_j\rangle\)，各 k 分开拟合不会比 (4) 弱。取两个独立公平自旋 x,y，\(F_0=x+y,F_1=y,F_2=0\)，先读 y 再读 x。交叉表是反对角单位阵，只取同编号两项的结果为零，完整组合 \(Z=x+y\) 的平方为 2。这里的揭示增量只满足相对各自前缀的零条件均值，不要求[外弧列](../moving-cut/OUTER.md)的全外部零均值。

## 3　若只补读固定物理宽度

把中央带以外的两旧墙链接拆成左右两部分 \(\mathcal L,\mathcal R\)，各自在一个空间负半盒内，选相反的空间正方向，离源有 r 的缓冲。令
\(l=P_\mathcal L O,\ q=P_\mathcal R O,\ m=P_{\mathcal L\vee\mathcal R}O\)。源因时间差已中心化。两边各自可由 (1) 上控。要在 (4) 用联合旧信息，精确需要
\[
 \|m\|^2=\|l-q\|^2+\|m-l-q\|^2 .                                  \tag{6}
\]
展开并用 \(\langle l,m\rangle=\|l\|^2,\ \langle q,m\rangle=\|q\|^2\) 即得。第二项可由四个条件乘积的期望复核，具体为
\(\|m\|^2-\|l\|^2-\|q\|^2+2\operatorname{Re}\langle l,q\rangle\)。前三项各给定相同已读信息放出两份独立的原场，最后一项在同一外根取左右信息，再各依自身信息独立放出一份。不能用同一条内轨迹自乘。两边单独小以后，最后待证的是第二项在原限序后随 r 增大消失。若能给它有效上端，可按 (4) 的预算直接选择有限带宽。

一个严格正的可逆正谱链能否定简单相加。取均匀二自旋，转移
\[
 T((x,y),(u,v))=(1+\alpha xu+\alpha yv+\gamma xyuv)/4,
 \qquad \alpha=1/3,\quad\gamma=1/100 .
\]
谱为 \(1,\alpha,\alpha,\gamma\)。在平稳双向链上取 \(O=x_0y_0\)，左右观察距中心 r 步的状态。两侧各自预测平方均为 \(\gamma^{2r}\)。但联合可用单位词 \(x_{-r}y_r\)，与 O 配对为 \(\alpha^{2r}\)，故联合预测平方至少为 \(\alpha^{4r}\)。与两单边之和的比值趋于无穷。这个模型中联合预测本身也趋零，反例只否定统一倍数及漏付交叉的论证。它没有模拟四维 Wilson 的物理极限。

## 4　原件与复算

* [Lüscher 与 Weisz §3.2–3.3](https://arxiv.org/pdf/hep-lat/0108014#page=5)给出纯 SU(3) 的整边界条件积分及归一。[Barca 等，Phys. Rev. D 110, 054515，§II A](https://bib-pubdb1.desy.de/record/619283/files/PhysRevD.110.054515.pdf?subformat=pdfa&version=1#page=3)在胶球计算中区分两个位置处于不同区域与同一区域。这里按纯 SU(2) 基本面作用直接验证两轴条件分解，(6) 的左右信息通常不切出独立两域，需另行条件复制。两篇均未提供本题的连续极限预测下端。
* [Chastaing、Gamboa、Prieur 引理 1、定理 1](https://arxiv.org/pdf/1112.1788#page=8)在密度条件下给依赖输入的分层正交分解。此处不引入格距一致的密度下界，(6) 中 \(m-l-q\) 一般不与两侧分别正交。最小反查是上面的四态链。
* [OpenAI 二维 O(3) 手稿](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L399-L462)先以迹界核对圆柱与周期极限，之后才用正谱和稠密族。本轮只迁移量词核查，空间旧信息用 (1) 回到固定分离，不借用其迹界或谱隙。[Anthropic 正式积分不等式源码](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/lattices/proof/QL/Analysis/Measure/Inequalities.lean#L39-L54)明确同一测度下两项二次可积。这里在未取极限的原圆作复内积估计，只传递投影后的界。[DeepMind 结果说明](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md#L22-L30)区分成功证明目录与完整尝试列表。原件均为阅读核对，未编译外部工程。
* 2026 年 12 月 3 日复算 48 小时缓存，GitHub、INSPIRE、arXiv 的扫描输出 SHA-256 仍为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。

从项目根运行[标准库复算](seed24-sources.py)，无写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed24-sources.py

枚举十步二态圆，核对 400 个时间组合、反射与两种揭示方向，另核对反对角表、七个两侧联合反例及 54 个双源行列式。全用有理数，无新增 Wilson 样本。没有得到物理固定宽度的统一下端或共同质量隙。
