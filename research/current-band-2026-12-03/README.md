# 第 22 轮工具侧 · 同一时间组合下的局部成本与空间宽度

2026 年 12 月 3 日。接主控 [return-current 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/698d84df802beba206fb04d55e2a0a9c23a2198f/research/return-current-2026-12-03/math_tools/handoffs/2026-12-03/return-current/README.md)，含 [113 个原件](math_tools/handoffs/2026-12-03/current-band/inputs.json)、[离线说明](math_tools/handoffs/2026-12-03/current-band/../return-current/README.md)。原包 SHA256 为 5fbbff4798d7cf26435529f7c66ecddc70ed296a673c5a2fbed0a6caf486d36f。本轮为研究推导，待独立交叉审查。

## 对主控问题的回答

- [时间成本](math_tools/handoffs/2026-12-03/current-band/GRAM.md)。原 GRAM 的相邻层负号与旧信息扣除成立。每层在 g 旁增添真实一步创新，时间管的合法投影由整组上控。若允许整片，前后臂交乘再给更低成本。两种改进都要保留两时间方向交叉。整片版不能移给原局部条件域。
- [活跃边](math_tools/handoffs/2026-12-03/current-band/WALL.md)。原 92、104 的计数成立。改用同一个噪声的两端平均及八条三边路径比较，对所有 $\beta\ge2$ 可把逐边和、整块的成本分母分别降至 $1767/23$、$2043/23$。两档更精确上端如下，各自替换原行。

|β|逐边和分母|整块分母|
|---|---:|---:|
|2.299188|47.048632|84.227082|
|2.510363|47.866067|82.327781|

对同一个系数向量 a 取 $u=Za$，$D_m=\langle u,(1-P^{2m})u\rangle$，$\eta_m=\langle u,(1-P)(1-P^{2m})u\rangle/D_m$。$D_m=0$ 不作比。以下三项使用无限格联合谱锥。

- [空间带](math_tools/handoffs/2026-12-03/current-band/BAND.md)。整管和逐层都在同一空间谱权上付费。三轴节距均为 L、平移正交的局部试词，所能支付的比例至多 $\min(1,3(1+\sqrt2)L\eta_m/4)$。单独增大时间层数不消除此限制。一轴无限带也有显式对数界。若高斯响应依靠带外噪声突破限制，混合四角可测它必须付的多块命中尾。
- [完整高斯重抽](math_tools/handoffs/2026-12-03/current-band/NOISE.md)。不限制带外噪声，无须限制条件阶数。每层至多 k 条边时，完整 J 之和除 $D_m$ 至多 $180k\eta_m^{1/4}$，常数不依赖 β。此上端不能反向推得正份额。
- [原链接与分割](math_tools/handoffs/2026-12-03/current-band/ORIGINAL.md)。在已给定其余全部链接时，整块可沿分割树按每一路径的跨组面数付费。固定 β，原块若占固定正份额，任意几何至少需要对数的 3/2 次幂量级的边数。空间试词、完整原块与高斯墙的必要尺度不同。

[固定物理时间差](math_tools/handoffs/2026-12-03/current-band/PHYSICAL.md) 单独沿原极限顺序。若真实平移 Gram 匹配，有限旋转正权表可以直接用两时距之差归一。轴向节距 $R_T=o(\sqrt T)$ 且有正固定下端，平移正交的试词若沿子列取回至少 $cR_T/\sqrt T$ 份额，则 $\Delta\ge\pi c^2/2$。$R_T=s\sqrt T$ 对应 $\Delta\ge\pi\alpha^2/(2s^2)$。全部支撑相的结论需要给定的稠密、协变与相覆盖前提。原圆补弧、实际时间差匹配和晚时响应下端均未证明。

## 按同一方向比较

[八态对照](math_tools/handoffs/2026-12-03/current-band/gram.json) 用三个独立二点可逆坐标，保留 0、1、2 三片的全部步骤关联。取第一组 $n=1,m=4$，以真实时间损失的最小广义本征方向固定 a，Rayleigh 商误差至多 $2^{-55}$。下列数值以 $a^*Ha$ 归一，仅用于成本对照。

|同一方向|归一平方|
|---|---:|
|三对角整管，中心从 −3 到 1|0.058765|
|逐层原 D|0.069429|
|逐层旧域 g|0.089879|
|逐层联合创新|0.478251|
|联合创新改用反射交乘|0.480361|
|真实四步损失|0.845746|

各行重合，不能相加。整管与逐层原 D 之间未宣称一般序。实际 Wilson 请在同一事件上复核，训练与验收分离。

[增长带对照](math_tools/handoffs/2026-12-03/current-band/band.json) 使用抽象空间 Hilbert 模型。时间谱固定在 $x=1-1/n$，三维动量概率均匀在 $|p_i|\le\pi/(4n)$ 的立方体，满足三轴锥。试词为位置基，正交平移。每轴连续 $2R+1$ 个位置的三维投影平方为
\[
 \left[\frac{1}{4n}\sum_{j=-R}^R \mathrm{sinc}^2(\pi j/(4n))\right]^3
\]
其中 $\mathrm{sinc}(z)=\sin(z)/z$。$R=1$ 时至多 $(3/(4n))^3$，$R=2n$ 时用 $1-z^2/6$ 下控，所列七个 n 均大于 .4。这个例子说明空间增长可以改变结果，未构造 Wilson 下端。[径向检验](math_tools/handoffs/2026-12-03/current-band/physical.json) 用 $e^{-mr}/r$，固定 m=0 或 3/5，先消掉共同的 $e^{-mT}$，检验 24 个位置在同一差分上的读数及高频污染反例。没有新开 Wilson 链。

## 复算和接口

在离线包根目录运行。主卡用 Python 3.10 以上标准库。完整回放另沿用上游环境，Lean 4.32.0 只核有理标量。可分别省去 --lean 和 --upstream。脚本只读原件。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/current-band/check.py --lean --upstream

|复算|内容|
|---|---|
|[bounds.py](math_tools/handoffs/2026-12-03/current-band/bounds.py) · [报告](math_tools/handoffs/2026-12-03/current-band/bounds.json)|径向参数、三段凸性、两条多项式、滤子和常数|
|[geometry.py](math_tools/handoffs/2026-12-03/current-band/geometry.py) · [报告](math_tools/handoffs/2026-12-03/current-band/geometry.json)|最小周期、长方盒、252 对路径、1472 次极化|
|[gram.py](math_tools/handoffs/2026-12-03/current-band/gram.py) · [报告](math_tools/handoffs/2026-12-03/current-band/gram.json)|4096 条四片路径、12 张表、同方向与重复列、拒绝零成本非零响应|
|[band.py](math_tools/handoffs/2026-12-03/current-band/band.py) · [报告](math_tools/handoffs/2026-12-03/current-band/band.json)|135 个同波上端、薄带与增长盒|
|[noise.py](math_tools/handoffs/2026-12-03/current-band/noise.py) · [报告](math_tools/handoffs/2026-12-03/current-band/noise.json)|Hermite、条件曲率、共币混合差与活跃块数|
|[physical.py](math_tools/handoffs/2026-12-03/current-band/physical.py) · [报告](math_tools/handoffs/2026-12-03/current-band/physical.json)|指数与根式双侧有理包围、时间差分母|
|[CurrentBand.lean](math_tools/handoffs/2026-12-03/current-band/CurrentBand.lean)|28 个标量命题，未形式化条件律、积分、空间谱或极限|

在本卡目录执行单行接口。以下为代数示例。gram 的 H 是目标原 Gram，L 是同一表的 m 步损失，ID、A、B、C 按 [GRAM](math_tools/handoffs/2026-12-03/current-band/GRAM.md) 定义，R 含 $R_0,\ldots,R_m$。a 必须固定，脚本检查半正定和列空间。精确输入下计算下确界，含估计误差时另须联合预算，不应直接把样本矩阵当成真值。

    echo '{"H":[[1]],"L":[["15/16"]],"ID":[["15/4"]],"A":[["3/2"]],"B":[["3/4"]],"C":[[3]],"R":[[["3/4"]],[["3/8"]],[["3/16"]]],"a":[1]}' | python3 -B gram.py row

band 输入从 $c_{2n}$ 起的连续矩。k 列最少 $2m+2k$ 项，默认 $a=(-c_{2n+1}/c_{2n},1)$。pitch 是含真实支架余量的平移节距，edges 是每层最大边数，hits 只用于限制高斯命中次数的部分。所有输出上端向外舍入。

    echo '{"moments":[1,"1/2","1/3","1/4","1/5","1/6"],"m":1,"pitch":[2,2,2],"edges":7}' | python3 -B band.py row

## 来源与交叉核查

12 月 3 日公开源缓存 SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。核验仓 319ecd52，OpenAI 3344da59，Anthropic 487d5598、6e837e75，DeepMind 9b620a92、0647711a。只记录版本。外部对照为 [DLMF 10.29](https://dlmf.nist.gov/10.29) 和 [Caputo–Parisi](https://arxiv.org/abs/2004.10574)，只用递推与分块思路，未采用强混合假设。原球面梯度与三轴锥见 [seed22-explore](math_tools/handoffs/2026-12-03/current-band/../corner-team/seed22-explore.md)。建议独立核对 (i) 两片平均与共用 Z、(ii) 异片对应路径的三张电面、(iii) 给定 X 与其余 G 后的后验 Hessian、(iv) 两时距差在 Δ=0 时的相对角误差。
