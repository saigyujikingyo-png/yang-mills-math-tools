# 从原立方斜切到两个普通矩形盒

2026 年 12 月 3 日。四维各向同性纯 SU(2) Wilson，原格族，先细化再扩盒。这是一条**条件质量下界**。本轮消去了对热端总动量的额外假设。新的代价由同一个裸作用的普通矩形配分函数支付。尚未证明两项真实增长率。

以 \(P\) 为物理边长，\(N=P/a,\ L=1+P\)。\(Z_j\) 为同一 \(N^3\) 空间上 j 层时间圆的未归一配分，\(Z(u,v)\) 为 \((uN,vN,N,N)\) 四维盒的配分，\(Z=Z_N=Z(1,1)\)。取偶数 t，\(at\sim C\log L\)。定义
\[
 X=Z_tZ_{2N-t}/Z^2,\quad
 D=1-Z_{(N+t)/2}^2/(Z_tZ),\quad
 W=\left[Z(1/4,2)^4 Z(3,1)/Z^5\right]^{1/6}.
\]
若 \(1+\limsup_a\log W\le L^{\rho+o(1)}\) 且 \(0\le\rho<1\)，则有以下规则。

|额外的同空间输入|指定支撑相的局域质量隙下界|
|---|---|
|\(X\le L^{b+o(1)}\)，任一有限 b| \(3(1-\rho)/C\) |
|两种相对端片的 Hellinger 亏量 \(D\to0\)| \(3(1-\rho)/C\) |
|\(D\le L^{-d+o(1)},\ d>0\)| \([3(1-\rho)+d]/C\) |

例如 \(\log W=O(\log^2 L)\) 已足以取 \(\rho=0\)。若只能用同空间读数，\(\log W\le-\log(Z_{2t}/Z_t^2)\)。这允许短圆纯度低至 \(\exp(-\sqrt L)\) 时，配合 \(D\to0\) 仍得 \(3/(2C)\)。单独给这项纯度下界没有上述推论。

还有更靠近线性的情形。预先取 \(S(P)\ge1+\limsup_a\log W\)，只需 \(Q=L/S(P)\to\infty\)。把 t 改成 \(at\sim C\log Q\)，表中额外条件的 L 换成 Q，结论取 \(\rho=0\)。因为四词平方界直接是 \(O_k(Q^{-3k})\)，热端支付为 \(Q^{b+o(1)}\)，先固定簇数 k 完成两次极限，再令 k 增大即可。S 必须对全部词共同，不能随某个晚尺度的读数事后换源。

## 证明顺序

1. [四分之一圆与热端传递](GAP.md)中，算术几何平均将两组词从对径移到四分之一圆。一次反射只需处理同长度的斜圆。用重复空间反射和无孤点的森林计数，将三维增益扩为每 k 簇 \(3k\) 次。
2. [有扭转的对角缝和矩形比较](RECTANGLE.md)保留半周期切向平移，随后用稀疏分带将局域场矩铺回原立方。未知成本 W 与簇数无关。
3. [解析移位与实格的区别](DIAGONAL.md)用先细化的次序及半盘调和测度，使每阶导数只付 \(1+\log W\)。固定 P 的细化阈值不必对 P 一致。
4. [相对端片、Rényi 熵与反例](ENTROPY.md)列出原作用可测的另一组量、强耦合的真实四维校准和适用边界。第 265 阶段的交换亲和度与本轮两个时长的端片亲和度要分开。

独立审计给出[任意频率的低秩检验及另一种斜切](../corner-team/seed4-proof.md)、[四分之一圆、相反次序的矩形成本与实轴插值](../corner-team/seed4-explore.md)、[真实轴移 Ward 条件及局域反例](../corner-team/seed4-sources.md)。发散稿中的 \(Y_x\) 与本文 W 均上控同一个斜圆带源积分，可直接取较小者，权重不能相加。笔记分别保留原假设。

## 复核与可推翻性

在包根目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/diagonal-return/check.py --full --lean

Python 3.11 以上与 NumPy。省去 --full 只跑主线，省去 --lean 不需 Lean。主线用 36 组精确有理核及位置平均检验 108 个谱带和 324 个截断，另验 60 种分带、六个森林计数、32 个分层反例和四个强耦合预算。半盘的 9500 个点为浮点辅助核查。整数 Ising 方格每条同号边权 2、异号边权 1。把 n 层斜转移的真实扭转迹与轴迹逐整数核对，\(n=4,8\) 的无扭转迹比分别为 1.06967637、1.06903169。它们都严格大于一。Ising 只检验几何，未取代原 SU(2) 积分。18 条 Lean 声明仅核标量代数。无新生产链、无原盒工作区间合并。

若原族上证实任一无隙支撑相，且形状成本满足上述次线性条件，则沿保留该相读数的提取，每个 C 的 X 都必须超过任意固定幂，D 也不可能趋零。反过来，只见一个固定盒 X 很小或对角方向效果良好都不能定隙。优先验证 (19) 的三项相消与相对端片的未揭示条件方差。

## 来源与证据范围

原格代码核到固定提交 3456e5e 的[日程整除](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L54-L80)、[原场平移、反射及局域性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L68-L114)、[分离矩量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)及[实例](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L57-L64)。采用构造文稿给出的原提取与重构范围。该来源没有声称以上新增长界。

[Kazakov–Zheng §3.2](https://arxiv.org/pdf/2404.16925#page=20)给局部对角反射的背景，[Giusti–Meyer §§3–4](https://arxiv.org/pdf/1211.6669#page=7)明确了周期矩阵的换基问题。这里没有将连续旋转当成离散格上的任意变换。12 月 3 日项目外部扫描沿用 48 小时缓存，包含 OpenAI 数学仓 3344da59、Anthropic formal-math 487d5598、DeepMind superhuman 9b620a92 和 AlphaProof Nexus 0647711a 的索引记录。本轮未从这些索引另取动力学前提。附录所引的旧研究笔记只随附直接依赖，完整前一阶段可见[固定版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03)。
