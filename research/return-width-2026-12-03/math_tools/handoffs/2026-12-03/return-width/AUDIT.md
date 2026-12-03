# 两轮逐项复核和参考筛选

截至 2026 年 12 月 3 日。源文件均锁在 [inputs.sha256](inputs.sha256) 中。两个发行包分别从固定提交下载、验散列，在独立目录运行 `check.py --full --lean`。第 23 轮中包含了第 22 轮的全部 113 个同内容对象，合并保留 135 个不同路径。未打开生产链。

## 1　固定旧标签和全外部

[第 22 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/698d84df802beba206fb04d55e2a0a9c23a2198f/research/return-current-2026-12-03/math_tools/handoffs/2026-12-03/return-current/README.md) 的 [LABELS](../return-current/LABELS.md) 需要两次不同条件化。设 W 是中央 F 以外的空间边，Y 是过去，Z 是未来。固定 W,Y 后，在中央 x 与 \(x'\) 间比较 Z 的归一分布，变化因子是 \(\exp(\beta\sum(x_e-x'_e)\cdot Z_e)\) 除以其均值。磁面与过去抵消。给定整片后两臂独立，故这也是求 \(Pu(x)\) 的后验。似然比不超过 \(L=e^{4\beta k}\)。再给整个外部，包括真实未来，x 的原条件密度振幅至多 \(K=e^{12\beta k}\)。求导用的是前一个核，不拿已经冻结的 Z 样本作新抽样。

单边切向协方差界还能写为
\[
 |\nabla_F Pu|^2\le\beta^2 k[P|u|^2-|Pu|^2].
\]
右边括号在两个 x 间也满足因子 L 的比较，取另一点的最优均值当试常数即可。逐外部用 [原证明](../return-current/LABELS.md) 的压平函数，注意 \(t-\phi(t)\) 的整个振幅至多 \(2M\epsilon\)，标准差至多 \(M\epsilon\)。因此可用 \(\epsilon=\sqrt v/(2M)\)，得到
\[
 V'\ge \frac{3V^2}{16\beta^2 kM^2 K L\,(\|u\|^2-\|Pu\|^2)} .
\]
复值分开作最后一次 Cauchy，无需额外除四。若分母零，V 已为零。条件再含固定取向的所有平移符号时，x、y 边给位移 \(0,\pm e_z\)，z 边给 \(0,\pm e_x,\pm e_y,\pm(e_x-e_y)\)。并集九点。有限 β 条件律对 Haar 绝对连续，零面差为零测，故 M 至多 512。全外部不共面时可用 [LABEL (15)](LABEL.md)，没有指数振幅费。

## 2　残差顶端与根指数

[RESIDUAL](../return-current/RESIDUAL.md) 的正谱顶为 B，去掉 B 后第二支撑上端为 b。非孤立时 \(b=B\)。在 \(x>y>0\) 上用原谱的有序对，n 至少为二，有
\[
 C_{2n}\|r_n\|^2=\int (xy)^{2n}(x-y)^2,\qquad
 C_{2n}d_n=\int(x-y)x^{2n}y^{n-1}[1-y^2-(y/x)^{n+1}(1-x^2)].
\]
这里 \(d_n=\rho_n(C_{n-1}-C_{n+1})-(C_n-C_{n+2})\)，和热圆的步损失分用符号。括号介于 \(x^2-y^2\) 与 1 之间，故两处各取相应根都得到 b。下界需要两个互相分离且正质量的邻域，可依次逼近支撑端，不交换 n 与邻域半径的极限。孤立最高原子权 w 时 \(B-\rho_n\le B\|v\|^2(b/B)^{2n}/w\)。将 \(P^{n-2}(P-\rho_n)v\) 拆为最高原子和其余部分，前者范数 \(O((b^2/B)^n)\)，后者 \(O(b^n)\)。这就付出了回拉误差所需的两步。孤立顶为 1 也成立。单个正支撑点使余项完全消失。非孤立 1 时低于 \(1-\epsilon\) 的部分指数小，靠两个严格低于 1 的分离邻域使损失开根趋一。故 \(\eta\to0\)，与根指数保留并存。

## 3　Bochner、三轴锥和时间成本

在 [seed22-explore](../corner-team/seed22-explore.md) 给定 W,Y 时，球面混合的后验协方差确为条件于完整 X 的未来协方差。单球记 \(U=H\cdot x,\ Q=|\nabla U|^2\)。在 \(e^U\) 权下两次散度积分给 \(EQ=3EU,\ EQ^2=5E(UQ)\)，所以
\(E(Q-3U)^2=9EU^2-EQ^2/5\)。对混合密度 q，写 \(\ell=\log q,\ J=\Delta q/q\)。对 \(\Delta|\nabla\ell|^2/2\) 先换到 q，再把 \(\nabla\ell\cdot\nabla\Delta\ell\) 分部积分，得到
\[
 \int q(\|\operatorname{Hess}\ell\|^2+2|\nabla\ell|^2)
     =\int q(J^2-J|\nabla\ell|^2/2).
\]
用单分量界及 Jensen，右端不超过 \((9+3\sqrt{15}/2)M^{3/2}(6\beta)^2\)。与 \(f(Y)^2\) 合并前固定 W,Y，避免四阶波矩。每边至多 12 个共面邻边，13 色足够。三角窗三轴乘积的系数总绝对值至多 27，单项至多 \(t^3\)。层积分给 \(t^{3/4}\)，再用壳上 \(t^{-1/2}\) 得 \(t^{1/4}\)。这部分未发现影响原结论的错误。

同一思路的双臂加强与 [seed23-explore](../corner-team/seed23-explore.md) 第 2 节一致。平行边计数、辅助高斯式、差频与对偶层积分见 [ARMS](ARMS.md) 和 [WIDTH](WIDTH.md)。递归分割费用归于同时期工具侧 current-band/ORIGINAL，本文在 WIDTH 重给计数，复算不依赖未发行文件。原表 [GRAM](../return-current/GRAM.md) 的相邻交叉取负，非邻为零，投影前后差 \(I_D-I_g\) 只能扣一次。[WALL](../return-current/WALL.md) 中同边二阶按一次活跃边，三、四异边分别按三、四，故单边和的 92 与整块的 104 不能交换。

## 4　原热圆的实用边界

[第 23 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5b1429218fa537c0fdd69fa49bdeb550c87471d7/research/moving-cut-2026-12-03/math_tools/handoffs/2026-12-03/moving-cut/README.md) 的不等长两臂、球混合、等度连续的条件和新增格距幂均在 [CIRCLE](CIRCLE.md)。未发现需要撤回主结论的错误。分离源的极限是输入。上确界取在平均后。一条轴向直线的边互不共面，完整共面方管要另付相互作用。给定全程共同外部后两个端点对的最大相关可以按路径长度相乘，标量右端可改成有衰减的完整时间核。即使只保留两个窗，也须使用同一个 δ 表和 G 分母。

## 5　来源和复算边界

本轮 `python3 -B math_tools/tool.py feeds` 记录 SHA256 为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。沿用 48 小时更新机制。检查了公开 YM 校核仓、Gaugefields.jl、SDPB、arXiv 数学物理及格点、INSPIRE、OpenAI、Anthropic 和 DeepMind 的 11 路记录。没有选出足以直接替代真实 Wilson 传播估计的新命题。模型项目只使用公开可复算的方法。

* [Degond、Frouvelle、Liu 式 (3.26)](https://arxiv.org/pdf/1304.2929#page=22) 使用 von Mises–Fisher 平衡附近的加权 Poincaré 常数。可接单球条件律。其动力学及平衡稳定性假设不转给 Wilson 链。所需显式公共常数在 [SPHERE](SPHERE.md) 独立给出，以两条径向算子和正函数商为最小检查。
* [Milman 第 2 节](https://arxiv.org/pdf/0804.0453#page=8) 的扩散半群法将二阶估计转成一阶距离控制。这里只对光滑凸势乘积做这步，再以分位数传到球面。共面耦合的 Wilson 作用不直接满足所用假设。最小反查为均匀区间有限格标签和几何常数。
* [公开 YM 复核仓版本](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6) 用作版本跟踪。本文未将该版本的存在性或审稿状态作为新证明。没有用外部结论替代本轮同一时间表和同一分母的核验。
