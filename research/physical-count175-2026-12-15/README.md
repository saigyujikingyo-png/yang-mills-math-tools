# 第 175 轮　同一短圆的频率、辅助扩散的去向和横向交区

2026-12-17。主控 PC1–81，另有三路独立稿。读 [原输入](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[EC1–9](math_tools/handoffs/2026-12-15/physical-echo174/SETUP.md)。工作方盒四向都长 \(16u_n\)，\(8\mid L,\ La_{\rm lat}=16u_n\)，保持普通 S1 无界支、原尾假设、同一历史及其指定相。\(X\) 取自 \(u_n(4,8,32)\) 的三维空间，\(c=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2)\) 在**工作方盒**读，\(T\) 是首根归零的物理传递，一周长一。按 [PC1–2](math_tools/handoffs/2026-12-15/physical-count175/COUNT.md) 先定物理前缀再取足够细原格。\(A\) 是 [B11](math_tools/handoffs/2026-12-15/physical-bands140/README.md) 的固定两片号，\(M=X+O(1)\)，\(m_A\) 是平稳辅助扩散前后 \(A\) 首次以至少四分之一概率不同的整数时长。辅助生成元为 \(-H_0\)。

**本轮的路径结论。** 在任意固定 \(C_0\) 和误差 \(\epsilon>0\) 下，可用一张预定无向图覆盖整个 \(0\le v\le C_0 XL^2\log X\) 的去向表。各时刻分别以至少 \(1-\epsilon\) 概率，起止号的图距不超过 \(D_{\epsilon,C_0}\)，最大度至多 \(D_{\epsilon,C_0}(1+Xc^2)^2\)。[PC61–75](math_tools/handoffs/2026-12-15/physical-count175/WALK.md) 由同一原圈的插入核控制整段路径上曾有两个号同时得到确认的概率。另用两条带正空隙的臂控制所有号都暂时失去确认的概率。有号间相遇，不要求号过程本身满足半群律。

**与 EX 路合用。** 若 \(m_A\le C_0 XL^2\log X\)，且 \(c=O(X^{-1/2})\)，则对 [EW89](math_tools/handoffs/2026-12-15/physical-correlation175/AUTONOMY.md) 允许的任一份共同交区报告，至少有 \(M/8-o(M)\) 对互不重叠的号，同对的条件分布在 TV 下任意接近。另付 EW97 的短时热尾时，可放宽到
\(\log(2+Xc^2)=o((\log X)^{1/3})\)。若报告能分开足够多的号，可在这一支排除上述时长饱和。精确量词见 [PC76–81](math_tools/handoffs/2026-12-15/physical-count175/WALLS.md)。该报告只读薄交区。原四维历史上能分开的号数仍待证明，[有理流对照](math_tools/handoffs/2026-12-15/physical-correlation175/FLUX.md) 说明只用普通轴热表不能补这一项。

**直接从原律事件恢复近零谱。** [PC50–60](math_tools/handoffs/2026-12-15/physical-count175/RECOVER.md) 只用整圆 64 个胞的两种事件。一种是全体同号，一种是从同号背景中指定三组连续例外并读中间的成功号。由一张实对称表恢复校准后的零空间动量谱，任意 \(h_X\to0\) 截幅后的有符号谱平方距离趋零。允许高峰层，允许 \(c\) 不趋零。这能在原圈概率上查零点二阶质量和 \(X^{-1/2}\) 尺度的谱分布。事件可以很稀有，未给有限经验表同一精度。

## 读数顺序

1. [PC1–17](math_tools/handoffs/2026-12-15/physical-count175/COUNT.md) 在饱和时查连续漏报长度 2、3、4 的三项差。有正余量时迫使一根正校准偏移的物理方向接触正比例的号。无正余量时，2 到 15 组的连续漏报在一批正比例号上有相同领先频率。「正偏移」用 PC2 的共同平移定义，不指负物理能量。
2. [PC18–29](math_tools/handoffs/2026-12-15/physical-count175/LIST.md)、[PC30–38](math_tools/handoffs/2026-12-15/physical-count175/MARGIN.md) 分开不同源的短名单和全局公共根。两端各留一段空弧，直接得 \(|D_{\rm run}|\le C_\omega(c+X^{-1/2})\)。[PC39–47](math_tools/handoffs/2026-12-15/physical-count175/RUNS.md) 在无公共根分支给出中段几乎全报同一个对手、以及随间距变化的二次关系。[PC48–49](math_tools/handoffs/2026-12-15/physical-count175/MODELS.md) 的严格正传递例可实现从固定对手到 \(X\) 个对手的任意中间阶。
3. [诺特 ED1–160](math_tools/handoffs/2026-12-15/physical-drift175/README.md) 给增长副本数下的原预解式路径检验，保留真动作和与随机配对。真实反对称亏损趋零会把改号信号推到高作用速度，允许沿每条路径选含改号的子区间。另有同一裸点的压强漂移矩检验。
4. [EX 爱因斯坦 EW1–100](math_tools/handoffs/2026-12-15/physical-correlation175/README.md) 将 64 胞双臂失败时的整片条件读数、交区报告和首达速度合用。两臂失败后对径片的平均亲和度若不趋零，则有正偏移公共根。EW93–100 是 PC77–80 所用的端点信息估计。
5. [狄拉克 JX1–131](math_tools/handoffs/2026-12-15/physical-coupled175/README.md) 沿原 (29) 固定两份，在 \(m_A\) 步用单份真扩散的端点及条件续段检验反对称亏损。长时大外出本身可由快分量造成，须同时计入末号预测的变化。固定两份与增长副本数的公式不能互用。

## 复算和限制

四个目录内分别运行 OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean。主控 [有限程序](math_tools/handoffs/2026-12-15/physical-count175/finite.py) 复算 4,696 个标量和布局、1,575 个原核与中段比较、24 组严格正表，最大号数 262,144，非枚举压缩。三种最大表在 \(2/\sqrt n\) 截幅后同一子空间顺序的平方距离开根分别为 .005690、.000986、.001962 以下。[新增检验](math_tools/handoffs/2026-12-15/physical-count175/check.py) 覆盖 567 组截幅、1,048,576 个取整位置、810 组有符号臂、1,512 组匹配表。[Lean](math_tools/handoffs/2026-12-15/physical-count175/Audit.lean) 只核有限标量，四路各 32、59、40、64 条，未形式化路径最大不等式、原热迹假设或物理结论。

本轮未开新链。与原三套底库、原七件快照物理隔离。匹配下界未排除真号全部难以区分，也没有给出真 \(m_A\) 的多项式上端。辅助扩散慢谱不等同于物理传递谱。紧 \(U(1)\)、三色 Maxwell、等比共形热表、固定临界横长及紫外对照见 [边界](math_tools/handoffs/2026-12-15/physical-count175/MODELS.md) 和三路各自末节。本轮没有从一次自由高斯抵消或裸格 \(1/\beta\) 项推出新物理正隙，也没有给 \(Y e_*\ge32\) 的原场下端。
