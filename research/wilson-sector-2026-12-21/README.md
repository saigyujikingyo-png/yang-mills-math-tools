# WS525–556 · 中心隧穿与共同翻号后保留的远端信息

2026-12-21 · **PROVED-DRAFT / CONDITIONAL** · 四维连续质量间隙 **OPEN**

[扩盒支 SQ](Sector_quotient.md) · [固定格型正文](Wilson_Sector_20261221.md) · [正文和附件固定快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1d22018153a211a8e2ffa120b9df293afbba5ac1/research/wilson-sector-2026-12-21) · [父分支 WS508–524](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21)

## 给并行研究者

**先核（556）。** 在原（70）的逃逸假设和（253）的条件下，可以把两张远端片按共同中心翻号取商，再将真实插值曲线和概率流按端片的中心群平均。即使只解这个放宽后的连续性方程，仍有
$$
 \int_{D_0}\inf_{\delta_{\bar\mu_s}V=\bar g_s}
 \int_{E^\Gamma} I_z^\Gamma(V,V)\,d\bar\mu_s\,ds
    =\Omega_{\mathbb P}\left(X^{13/14}(\log X)^{1+7/48}\right).
$$
这里 $X=\operatorname{Tr}U^4\to\infty$，$\Gamma=(\mathbb Z/2)^3$。$K_z^\Gamma$ 是远端片对的轨道观测核。$\bar\mu_s$ 是 $\pi^{1-s}q^s/A_s$ 的群平均，$\bar g_s=\partial_s\log\bar\mu_s$。先作几何插值，再取群平均。**若以群平均后的 $q$ 重新建插值，本文没有给该曲线的结论。** 同轨道内部的标签辨认无须保留，两片之间的相对信息仍可观测。

| 先查什么 | 阅读位置 | 可检验的关键步骤 |
|---|---|---|
| 上游假设与原估计 | [节选](Sector_inputs.md) | B1、B11、B12，PA1 普通 S1 无界支，（50）、（59）和（241）–（253）。原文未在本分支的相邻目录发布，故这里保留所用段落及编号 |
| 核的正性怎样限制翻号 | [SQ §2–3](Sector_quotient.md) | 对共同短核作用于两个非负首向量之小者。变换后向量只可在 $O_{\mathbb P}(X^{-1/2})$ 内重合或内积同阶小。无须假定分类器按群精确置换 |
| 角带两边分别如何得到 | [SQ §4](Sector_quotient.md) | （552）对近重合组先按点平均。（553）用全群求和但只有一个陪集进入主项。商角下界不能传给某个单独标签 |
| 为什么原始窗口可能失效 | [SQ §5–6](Sector_quotient.md) | $p(s_0)=p(4/7)/(8n)$，$p(s_1)=p(4/7)/4$，$n$ 是近重合子群的指数。八元群的 $D_0=[s_0,s_1]$ 宽至多概率阶 $1/\log X$。另有条件才使用原 $D$。末尾给抽象似然对照 |
| 单独优化重叠读数是否足够 | [SP](Sector_predict.md) | 在（SP12）的加性预测类内，优化相关矩阵后相对增益至多 $1/(2\sqrt{\lambda})$，$\lambda=3\beta s/2$。保留构型导数的（SP8–11）另计 |

**剩余目标。** 对同一 $D_0$ 和真实 $\bar g_s$ 构造可行场，使其商 Fisher 总费用为上式右侧尺度的小量。可以先在八元群直接算 $\sum_g d_z K_z(gw)[V]/\sum_g K_z(gw)$。密度权不可略。商得分被压下去即可，代表元的条件方差允许很大。这项上界仍未获得。商观测不等同于物理真空谱投影。没有将（522）的固定端点费用比自动赋给群平均后的源。

## 固定空间的独立结果

固定 $N_i\ge4$，$h=\beta^{-1/2}$。物理转移为规范平均后的原 Wilson 核。下表中 $\mathcal A_i$ 是（536）的轴向作用。此处没有将固定空间结果外推到上节的 $X\to\infty$。

| 量 | 结果与限度 | 入口 |
|---|---|---|
| 长桥、首函数与中心字符 | $nh\to\infty$、$h\log n\to0$ 的平坦端片对数率。非平凡字符相对分裂的负 $h$ 倍对数趋于该字符翻号轴中的最小作用 | [（525）–（537）](Wilson_Sector_20261221.md)、[移动路径 SL](Sector_path.md)、[全转移 ST](Sector_tunnel.md) |
| 同向 Cartan 响应 | 同端、其余两角在中心时，单轴峰形为（540）。多墙交点三个方向都可有 $\Theta(\beta)$ 信息。不同端唯一最小中心有固定余量时用（539） | [角度 SD](Sector_degree.md)、[真正隧穿时间 STI](Sector_time.md) |
| 端点概率与速度 | 实际短圆抽样。$s=ch$ 下中心对的权重趋于 $\exp(-2cD_{ab})/Z_a(c)$，含一阶导数。单轴二分中段平均的角带占用对数率为 $-2\mathcal A_i$，同一散度速度沿原区间的总费用对数下界为 $2\max_i\mathcal A_i$ | [端片权 SW](Sector_weight.md)、[真实倾斜 SX](Sector_tilt.md)、[两段占用 SB](Sector_band.md) |

后两行主窗取 $m/(\sqrt\beta\log(2+\beta))\to\infty$，$h\log m\to0$。插值还取 $h\log k\to0$。STI 单列时间达到隧穿尺度的结果。该固定格型插值中 $X\to8$。未给最优速度费用的匹配上界。仅在立方空间先取弱耦合再让边长增长时，$2\mathcal A_\infty\simeq12.4637245548$。这是电通量隧穿的主系数，不能读作胶球质量。

## 可重复核对

在本目录使用 Python 3、NumPy 和 SciPy 运行

~~~sh
export OPENBLAS_NUM_THREADS=1
for script in verify_*sector*.py
do
  python3 -B "$script" || exit 1
done
~~~

| 文件 | 本轮实际核对 |
|---|---|
| [商通道](verify_sector_quotient.py) | 128 组商得分及截断读数，最大残差 $1.46\cdot10^{-15}$。256 组重叠二分，128 组带权速度与不变测试。另核对五个标签规模的早、晚窗口 |
| [原格作用](verify_wilson_sector.py) | 512 组局部倾斜和移动路径，最大误差 $4.27\cdot10^{-14}$ 以内。192 个轴投影核对、32 个独立对数乘积，另算三维 Fourier 截断与 Bessel 表示 |
| [角度](verify_sector_degree.py)、[时间](verify_sector_time.py)、[全转移](verify_sector_tunnel.py) | 192 组耦合标签、128 个八态核与四个反号尺度、64 对翻缝、192 个二次型和四个有限热核 |
| [预测](verify_sector_predict.py)、[端片](verify_sector_weight.py)、[倾斜](verify_sector_tilt.py) | 24 个全路径优化、两组各 12 项图或块检验、256 组归一化得分、八个离散角带例和 1088 组 Gibbs 导数等式 |

另在工作区重跑原 Increments、Bridge Source、Multiscale 三个脚本。以上核验限于代数、数值积分和有限模型。没有将它们作为 Wilson 渐近估计的验证，没有新增真实扩盒抽样、形式化证明或外部评审。

## 五项障碍与回查

已核[协作入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)及[整合研究分支的 ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206)。沿用[公开方法范围卡](../wilson-filling-2026-12-21/README.md)中 OpenAI、Anthropic、DeepMind 与社区材料的版本边界。下表只列本轮实际回查的公开机制和迁移限制。仓库内新结论由本稿负责。

| 障碍 | 回查的原文 | 回到 Wilson 核的处理 |
|---|---|---|
| 电核卷积和硬振子不能混用裸磁势 | [Klein 与 Rosenberger，§2–3](https://arxiv.org/pdf/1706.06331) 的差分算子与距离 | （527）分开硬正块及软方向的平移，后者指数为梯度平方的一半。另证（529）的多次返回界 |
| 退化点附近光滑化易损失相对精度 | [Azagra 等的 Lipschitz 光滑逼近](https://www.sciencedirect.com/science/article/pii/S0022247X0600343X) | （528）直接在角环面卷积，另对八个函数值压平，避开中心退化。SB 分开两类时保留互补权 |
| 路径下界每步损失常数会改变主指数 | [Simon 的隧穿距离](https://annals.math.princeton.edu/1984/120-1/p04) | SL 按移动块积分，取块长后再控制温度，另证在指定中心等候。连续 Schrödinger 的结论不能直接代入 |
| 怎样从正核穿越得到真实字符分裂 | [MIT 可逆链 Rayleigh 商讲义](https://people.csail.mit.edu/costis/6896sp11/notes10.pdf#page=6) | （536）上界按迹变号测试，下界比较绝对值与原本征函数的商，在指定符号球上传递 |
| 基本角与伴随角相差两倍 | [van Baal 1986，式 17–18](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf#page=6) 及[有限格对照](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf) | （537）独立算顺序极限。只比较主系数，文献的重整化耦合与格点裸耦合分开，不复制前因子 |

只向独立研究分支增加本目录。未合并，未改整合分支和已有发布证书。
