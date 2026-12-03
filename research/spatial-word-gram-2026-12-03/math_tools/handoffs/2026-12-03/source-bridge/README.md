# 用空间 Wilson 环同时检验同一剪切的中片方差上下界

在各向同性 \(SU(2)\)、\(\beta=2.299188\) 的 \(4^3\) 和 \(6^3\) 周期空间盒，初始键心剪切 \(v\) 的整色条件方差占 \(\|v\|^2\) 的工作下端分别为 **0.19519525、0.17289605**。这一行只用两个空间词中的四边面差即可得到。传播并去掉已知方向后的 \(g_0,g_1,g_2\) 在相同中片、相同两端的工作区间均容许零。手稿给出可加入新空间词的有理判据，以及用真正的两端乘积从另一面检验同一目标的办法。[下端逐项读数](sources.json) · [同截面上、下端](endpoints.json)

## 整种颜色和空间词的联合检验

令 \(H\) 为平稳 Wilson 真空路径加一个独立均匀颜色的实 \(L^2\) 空间。中心在 \(t=0\)，取偶周期空间中 \(z\) 向键 \(x+y=c\bmod 2\)。给定颜色及全时空其余键的条件期望记作 \(Q\)，\(D=I-Q\)。选中的空间键两两不共基本面，在真实 Wilson 条件律下相互独立。对中心函数 \(f(X_0)\)，令 \(W=\|f\|^2>0\)，\(q=\|Df\|^2/W\)。因为给定的其余键包括两张端片，任意半臂 \(s\ge1\) 格步的完整桥方差 \(V_{sa}(f)=E\,\mathrm{Var}(f(X_0)\mid X_{-s},X_s)\) 满足 \(qW\le V_{sa}(f)\)。这里的 \(q\) 是两种颜色取平均的方差比例。[原 Wilson 整色分解](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/color-participation-2026-12-03)

取实中心空间词 \(h_i\)。记
\[
 E_{ij}=\langle Qh_i,Qh_j\rangle,\quad C_{ij}=\langle Dh_i,Dh_j\rangle,\quad b_i=\langle f,h_i\rangle .
\]
仅给这些数据时，某个 \(q\in[0,1]\) 能在抽象正交投影空间实现，当且仅当对每个实向量 \(t\) 有
\[
 |t^\top b|\ \le\ \sqrt W\left(\sqrt{q\,t^\top C t}+
                                   \sqrt{(1-q)t^\top E t}\right). \tag{1}
\]
必要性来自两个正交分量各自的 Cauchy–Schwarz。不妨以 \(C^{1/2},E^{1/2}\) 在两个正交空间实现词的 Gram 向量。给定两边范数预算时，可能的相关向量组成两个闭椭球的和。式 (1) 给出了它在每个方向的支撑函数，因此分离定理给出充分性。两空间各自可添一个正交方向补足指定范数。这个充分性所覆盖的是抽象 Gram 数据，实际 Wilson 律另受动力学约束。

对每个 \(0<\lambda<1\)，等价的矩阵条件是
\[
 bb^\top\ \preceq\ W\left(qC/\lambda+(1-q)E/(1-\lambda)\right). \tag{2}
\]
逐个方向对 \(\lambda\) 取下确界即回到 (1)。特别地，**存在强制正下界的空间词组合，当且仅当 \(WE-bb^\top\) 有负方向**，前提是 \(C,E\succeq0\)、\(W(C+E)\succeq bb^\top\)。程序可在奇异矩阵上用有理消元给出方向和可复核的正下端。两个独立等概率符号 \(X,Y\) 中，释放 \(X\)、固定 \(Y\)，取 \(h_1=(X+Y)/2,\ h_2=(Y-X)/2,\ f=X\)。每个单词都允许 \(q=0\)，而 \(h_1-h_2=f\) 给 \(q=1\)。[任意有限词组的有理入口](../../../../scalar/shear_word_gram.py) · [例子的输入](sign-example.json)

对单一方向，若 \(a\le|\langle f,h\rangle|/\sqrt W,\ \|Qh\|^2\le e,\ \|Dh\|^2\le c\)，则 \(a>\sqrt e\) 时有
\[
 q\ge\left(\frac{a^2-e}{a\sqrt c+\sqrt{e(c+e-a^2)}}\right)^2.
\]
这是从 (1) 得到的最小可行根。区间算法在低于阈值时返回零。精确有理程序接受精确的 Gram 数据，统计区间则按每项最不利方向估计。

**晚阶覆盖的必要检验。** 令 \(S_n=\mathrm{span}\{h_i^{(n)}\}\)，\(\alpha_n=\|\Pi_{S_n}f_n\|^2/\|f_n\|^2\)。只用这些 Gram 数据所能强制的 \(q\) 至多为 \(\alpha_n\)。保留 \(\Pi_{S_n}f_n\)，将剩余范数放在一个与所有词正交的外部方向，就给出这种抽象实现。若源谱顶无原子，归一化的普通高次幂弱趋零，扣除一个固定方向后仍然如此。证明可先避开谱顶一个小区间，在其补集上幂比指数趋零，再让该区间收缩。因此任一固定有限词组的强制下端趋零。实际用于推进的一条充分条件是，取 \(h=\Pi_{S_n}f_n/\|\Pi_{S_n}f_n\|\)，付出 \(r_n=\|Qh\|^2\) 后，若 \(\alpha_n>r_n\)，有
\[
 q_n\ge\left(\sqrt{\alpha_n(1-r_n)}-\sqrt{(1-\alpha_n)r_n}\right)^2. \tag{3}
\]
同一无界序列若有 \(\alpha_n-r_n\) 的统一正余量，即给持久的整色参与。这个量可以随 \(n\) 调整空间词支架，并检验投影稳定性。

## 原作用的单副本观测

中片的 \(h_1=M\) 为 \(xz-yz\) 基本面差，\(h_2=R\) 为沿 \(z\) 叠起两个面的六边矩形差。二者取空间平均，乘 \(\sqrt{|\Lambda|}\)。在逐项计算 \(Qh\) 时，对该色每根键 \(u\) 用真实条件均值
\[
 \bar u=H\frac{I_2(|H|)}{|H|I_1(|H|)},\qquad H=\beta\!\!\sum_{\text{六个邻面}}\!\! H_{\rm staple}
\]
代入，反向边用 \(\bar u\) 的四元数共轭。观察词中每条活键至多出现一次，条件独立与逐变量线性给出精确替换。含同一活键多次的词须另算该键的高阶矩。\(E\) 和 \(C\) 分别积预测量的乘积、预测残差的乘积。代码用正级数截断来算 Bessel 比，解析截断对体积缩放 Gram 元的误差小于 \(10^{-22}\)。双精度实现另用整张场和 SciPy 的 Bessel 函数逐列交叉重算。[整场复算](fixture.json) · [解析截断及反例](exact.json)

令 \(F_t=O_t-O_{t+1}\)，原键心 \(O_t\) 包含时间电面差和相邻两片磁面差的平均；\(v=E[F_0\mid X_0]\)，一格真空转移为 \(P\)。保持上面的体积归一。若 \(j=1+4n\)，本卡对 \(v,\ f_n=P^jv,\ g_n=(I-\Pi_w)f_n\) 分别读数，\(w=(I-P^2)v\)。用反射的两片插入，原矩为 \(W_j=\langle v,P^jv\rangle=-|\Lambda|E[F_{t-2}F_{t+j}]\)，空间配对为 \(B_{j,h}=\langle P^jv,h\rangle=|\Lambda|E[h_t(F_{t+j}-F_{t-j-2})]/2\)，右边写的是未乘体积因子的空间平均。令 \(d_j=W_j-W_{j+2},\ D_w=W_0-2W_2+W_4\)。对同一真空，
\[
 \|g_n\|^2=W_{2j}-d_j^2/D_w,\qquad
 \langle g_n,h\rangle=B_{j,h}-d_j(B_{0,h}-B_{2,h})/D_w .
\]
两个盒的 \(D_w\) 工作下端均为正。这些目标是时间真空上的波函数。有限热圆按两截面插入计算对应期望，再用各盒自己的热迹余项传入真空。

## 同两端的非加性预测上界

半臂为一个格步。沿用主控已发表的三片几何，在每个 \(xz,yz\) 放置中，把上方四边面 \(B\) 与六边矩形 \(C\) 分置两端，取交换对称乘积，两种放置取半差，空间平均并乘 \(\sqrt{|\Lambda|}\)，得到 \(G\)。令 \(G_\perp\) 为扣除所有两端加性函数后的剩余，\(A=(M_-+M_+)/2\)。设 \(K_i=\|h_i\|^2,\ d=\|G\|^2,\ k_i=\langle h_i,G_\perp\rangle\)。以下界代入
\[
 s_i=\frac{|\langle f,h_i\rangle|}{\sqrt{WK_i}},\qquad
 p_i=\frac{|k_i|}{\sqrt{K_i d}},\qquad
 \gamma_i=\big[s_i p_i-\sqrt{(1-s_i^2)(1-p_i^2)}\big]_+ .
\]
沿单位 \(h_i\) 正交分解 \(f/\sqrt W\) 和 \(G_\perp/\sqrt d\)，有 \(|\langle f,G_\perp\rangle|\ge\sqrt{Wd}\,\gamma_i\)。因 \(A\perp G_\perp,\ \|G_\perp\|^2\le d\)，得到同一目标的上界
\[
 \frac{V_a(f)}{W}\le 1-\frac{|\langle f,A\rangle|^2}{W\|A\|^2}-\max_i\gamma_i^2 . \tag{4}
\]
在 \(G_\perp=0\) 时最后一项按零计。\(k_i\) 由原三片方法和十二阶 Chebyshev 逆逼近直接在一条路径支付，每盒的确定性逼近误差至多 \(4|\Lambda|/768398401\)。\(\langle P^jv,A\rangle=B_{j+1,M}\)，从而 \(g_n\) 的加性配对也只用同一源的两截面量。式 (4) 对 \(g_n\) 的非加性项通过空间词间接给出，试词重叠和响应两者均须保住；这样不会把同一路径上的一臂误当成给定中心的独立第三臂。另以严格正三态可逆链枚举所有双端点并扣除全部加性函数，取得额外解释份额的有理下端 \(68607/277955584\)。[主控原推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52a9443731ce34d05236802b82dcc74865b1bc3b/research/whole-slice-bridge-2026-12-03/scalar/shear_three_slice.md) · [三态校准](exact.json)

## 两盒同帧结果及预算

两个时间圆均为 288 层，每盒沿用 12 条链、每链 64 帧。第一份设计在读出新 Gram 列前固定，第二份设计在第一份读数已知后固定，沿用主控原有端点乘积。首次重放将 31 列中的三个原矩逐帧回配前一公开包；第二次重放将 35 列中的两个配对逐帧回配首次档。两部分读取的是**同一批 1,536 个构型**。[设计](design.json) · [端点增补的冻结设计](endpoint-design.json)

| 中央目标 | \(4^3\) 全桥比例 | \(6^3\) 全桥比例 | 非加性乘积单独给出的额外解释份额下端 |
|---|---:|---:|---:|
| 初始 \(v\) | \([.19519525,\ .99882032]\) | \([.17289605,\ .99968221]\) | 两盒均为 0 |
| \(g_0,g_1,g_2\)，各自非零时 | \([0,1]\) | \([0,1]\) | 两盒各阶均为 0 |

上表的正下端来自整色重抽，上端中可识别的改善来自 \(A\)。两盒的 \(k_M,k_R\) 工作区间均跨零，无法识别产品超出加性预测的增益。每个 \(g_n\) 对两个空间词的配对矩形都包含原点，因此在这个放宽的矩形中，仅仅重新调两个词的系数也容许零。在冻结的六个候选中，初始源单用四边环在两盒均给出最高下端。上一公开包在普通 \(f_0\) 用另一整色试词给出了两盒正工作下端 .00114077 与 .00088286；本卡的 \(g_0\) 额外扣除 \(w\)。主控 \(4^3\times224\) 的 \(v,M\) 平方重叠下端 .93096213 也在其自身统计事件内。[前轮普通幂结果](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/color-participation-2026-12-03) · [224 层原档及固定空间格的时间连续证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52a9443731ce34d05236802b82dcc74865b1bc3b/research/whole-slice-bridge-2026-12-03/README.md)

第一份矩形用全链均值对 62 项同时分配双侧 .05。第二份以整链组成的两个非加性响应等 22 项额外分配双侧 .02。两个盒的既有纯度事件各支付单侧 .015，给 \(S_8=\sum_{\lambda\ne1}\lambda^8<.43\)。所有位移积分都是限定跨度的原圆插入。按 \(2^{16}\) 的统一插入算子上界，第一组热余项至多 \(2^{16}(.43^{33}+.43^{36})\)，第二组至多 \(2^{16}(.43^{32}+.43^{36})\)。后一常数覆盖逆多项式的绝对系数和与插入体积因子。只读下端的名义工作覆盖为 .92，联合表为 .90；这两者用 Student 与有限预热的工作假设，复用同一批数据，尚缺独立统计确认。[两盒的原纯度预算](../../2026-12-02/joint515-volume/volume.json)

下一项可检验的输入是沿传播阶增长的一族空间词，对同一 \(g_n\) 实测式 (3) 的余量。可在独立保留链上验收由有理消元选出的词，并同时检验同两端的式 (4)。格点关联矩阵的广义本征值方法提供怎样扩大具有相同对称性的词族的实例，分层抽样提供保持条件边界的实验方法，有限 \(N\) 的环方程可为付出这些 Gram 输入提供原作用约束。这里的尚缺结论是在固定物理时距、各向同性细化与扩盒后，沿无界阶得到共同正下界；全物理谱还需覆盖足够的源族。[Blossier 等](https://arxiv.org/abs/0902.1265) · [Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014) · [Kazakov 与 Zheng](https://arxiv.org/abs/2404.16925)

## 复算

在独立包根运行以下入口。数值计算使用 NumPy、SciPy 和 C++17；有理词组判据只用 Python 标准库。Lean 4.32 核验六项代数恒等式。条件期望、抽象实现、Wilson 积分和极限量词的论证在正文。

~~~sh
python3 -B -m scalar.shear_word_gram math_tools/handoffs/2026-12-03/source-bridge/sign-example.json
python3 -B -m scalar.shear_source_bridge_checks exact
python3 -B -m scalar.shear_source_bridge_checks fixture
python3 -B -m scalar.shear_source_bridge report
python3 -B -m scalar.shear_source_endpoints report
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/source-bridge/SourceBridge.lean
~~~

用 generate 及独立输出路径可重建两份原档；第二次须指向第一次重建的归档。

~~~sh
python3 -B -m scalar.shear_source_bridge generate --workers 5 --data /tmp/replay-source.npz
python3 -B -m scalar.shear_source_endpoints generate --workers 5 --sources /tmp/replay-source.npz --data /tmp/replay-ends.npz
~~~
