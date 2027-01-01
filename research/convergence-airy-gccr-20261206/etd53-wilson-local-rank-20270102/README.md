# ETD53 · 同一删键记录的热迹，两个立方环面的真空常数

2027-01-02 · [ETD52](../etd52-dyadic-wilson-spectrum-20270101/README.md) · [55 份新稿与核读范围](OPENAI-MAP.md) · [11 月 Yang–Mills 原稿](COVER.md) · [障碍与来源](EVENT-LEDGER.md) · [复算](REPLAY.json)

**PROVED-DRAFT / CONDITIONAL，主门 OPEN。** 四维普通周期各向同性 SU(2) Wilson，概率 Haar，完整 Gauss 积分。同一格距的各盒使用同一裸参数。物理尺度问题取 $n=1/a,\ L_i\asymp n,\ V=\prod L_i,\ \beta\asymp\log n$。这些是待考察的序列条件，没有建立物理标尺。记完整时间周长为 s 格，首根归一正传递为 P（写为 Markov 核时用真空变换），能量以格单位计，重根和真空都保留。令
$$
 F(s)=\log\operatorname{Tr}P^s,\quad w_s=V/s^3,\quad
 \mathcal D(s)=2F(s)-F(2s),\quad A(s)=\mathcal D(s)/w_s .
$$
从 [DY](../etd52-dyadic-wilson-spectrum-20270101/DYAD.md) 的有界锚点加倍到 $s_M\asymp n$。目标是 $\mathcal P(A)=\sum_{i<M}[A(s_{i+1})-A(s_i)]_+=O(1)$，以及对每个固定 c 有 $N(c/n)=O_c(1)$。前者在锚点有界时蕴含后者，反向未证。

## 一条能同时检验两个目标的路线

[FL](FLOW.md) 在每个空间面最多选一条待删键。沿时间保留全部其他键和时间键。在真空平稳链上，用长 $t_i=O(\log s_i)$ 段的记录做条件期望 $C_i$，两份向外的记录隔开 $s_i/4$ 步，取
$$
 H_i=C_iP^{s_i/4}C_i^* .
$$
[RC1–3](RECORD.md) 给出下式。锚点及前两档归一热迹有界，$s_0\asymp H_+$ 为 4 的倍数。
$$
 \boxed{\quad
 \mathcal P(A)=O(1)\quad\Longleftrightarrow\quad
 \sum_{i=1}^M
 \frac{[\log\operatorname{Tr}H_i^4-\tfrac18\log\operatorname{Tr}H_i^2]_+}{w_{s_i}}
 =O(1).\quad}
$$
关键是时间反射后重抽两个端点，用同一算子的偶次迹比较闭圆，避免把逐根近似误差乘未知维数。该式右端只在各档内部比较，不要求跨档共用一个新传递算子。在末档，同一 H 的谱窗夹住原来的含重数计数，阈值宽 $O_c(\log n/n)$。它没有把有限条探针变成整个记录。若不能使用真空，FL1 另给保留全部正权的全圆删管，**一次**选取的整条加倍链总替换误差 $O(s_0^{-p})$。

[CC2–4](CAUSAL.md) 给投影乘积有效秩的检验；[RC4](RECORD.md) 将其用到 H。原投影的短窗反推显示 16 次在该种充分式中是临界的，绝不意味着真实场已经达到秩下界。[MP](MOMENTUM.md) 另给普通格局部跃迁的指数动量尾，须经斜格支付远镜代价。可见的跃迁不能代表所有态。

## 不经过真空波函数的第二条路线

1. [CB](CUBE.md) 取 $r\asymp n$ 不大于末档各边，$C_r=16\log Z(r^4)-\log Z((2r)^4)$。多轴正谱插值给
   $C_r/16\le r^4[p(r^4)-p_\infty]\le C_r$，其中 p 为每格点对数配分。故只须一对同裸参数的立方盒余量一致有界，就控制末档长方盒交换费和低能重数。对恰为立方的目标盒有 $\mathcal D(r)\le C_r/8$。CB4 给剔除整组重根的严格阈值。
2. [AR2–3](ARITHMETIC.md) 还需补上中间各档。只要末档有界，原正变差有界等价于 $[\mathcal D(s_i)-\mathcal D(2s_i)]/w_{s_i}$ 这串非负量的正变差有界。它只读三个周长，等于热能方差的三角权积分再归一。近简并正核展示漏掉末档会失败。另可用 [VA1–3](VARIATION.md) 把原盒换成局部盒，所需输入不同。
3. [RG3–5](COVER.md) 定位末档立方差。原稿 p.197 已有去掉实际常数后固定粗层的积分界。我们缺的是两个周期间带点数权重的真空标量差。即使大盒没有同参数的已认证轨道，仍可在反向试探路径下做单侧比较。[WD](WINDING.md) 支付共同模板下的平坦行列式尾，保留绕卷标签、条件指示与动能系数漂移的预算。

## 交给现场 Codex 的顺序

* 独立审 RC1 的条件纤维和 FL3–4 的反射标记。对同一原传递分别报告 $H_i$ 二、四次迹及联合误差，保留盲方向。不可直接用有限圆平稳片代替真空。若无真空数据，用 FL1 或 CB、AR 的原配分路线。
* 选共同的裸参数序列，报告 r、2r 及依次加倍四轴的配分，按 CB2 式 (5) 核对 8、4、2、1 系数。若已有共同网格的面元区间，调用 [budget.py](budget.py) 的 signed_pressure，输入平均亏损而非半迹。exclude_cube 使用配分比下端和 $e^{-rE}$ 下端，只有严格成立才排除。旧 $4^3,6^3$ 长条样本不能填作立方盒数据。
* 优先导出同层 (11.3)、(11.4)、p.186 的抽取项和未匹配的支持。小盒与大盒的耦合、层标签、选路历史必须一起记录。若按 WD3 放大后不收敛，查 RG5 的单侧残差和条件相对熵。尚无两盒的联合数值或解析上端。
* 阅读入口依次为 [388](NS388.md)、[390](CAUSAL.md)、[391](NEWTON.md)、[389](ARITHMETIC.md)。各文列原稿行号、适用条件及移植失败处。物理路线不以这些预印本主定理为前提。

## 回放

Python 3.10 以上和 NumPy，不关闭断言。在本目录执行

~~~sh
export OPENBLAS_NUM_THREADS=1
for f in arithmetic.py budget.py causal.py cover.py cube.py flow.py orbit.py record.py
do
  python3 -I -B "$f" || exit 1
done
~~~

八个程序在两个隔离目录重放一致。只检查有限模型、几何、代数和数值回归。没有新增四维 Wilson 采样、独立外审或 Lean 认证。两条路线都缺真实场一致估计，**均未证明物理质量隙、无限体积唯一性或主门 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**。
